"""Gene loci: collapse overlapping protein alignments into one locus per gene.

Several reference proteins (isoforms, paralogs, family members) usually align to the same
gene. Counting each alignment as a gene inflates gene order and repeats the same gene in
downstream orthogroups, so alignments are collapsed first: the best-scoring alignment at a
position represents the locus and the others are kept as its alternative proteins.
"""
from __future__ import annotations

import bisect
import os
import pickle
import re
from dataclasses import dataclass, field
from urllib.parse import unquote


# Two alignments are the same gene when their coding bases overlap by at least half of the
# shorter one (same strand). Half is the majority rule: most of the smaller gene model lies
# inside the other.
MIN_CDS_OVERLAP = 0.5


@dataclass(slots=True)
class Locus:
    idx: int
    seq: str
    start: int
    end: int
    strand: str
    rep: int                                  # index of the representative model
    models: dict = field(default_factory=dict)  # protein -> model index (best per protein)


@dataclass
class Genome:
    gid: str
    seqs: list            # [(name, length)] in input order
    models: list          # list[Model]
    loci: list            # list[Locus], sorted by (sequence order, start)
    locus_of: list        # model index -> locus index
    names: list | None = None    # gene names, where they are not simply numbered
    recut: frozenset = frozenset()   # alignments that were split, cut or dropped, named as
                                     # they were read (lift.alignment_key)
    aside: tuple = ()     # (alignment, its --aln lines) of copies split off that score too low
                          # for the main search (copies.split_joined); the wider one takes them

    def gene_name(self, locus_idx: int) -> str:
        return self.names[locus_idx] if self.names else f"{self.gid}_g{locus_idx + 1:06d}"

    def save(self, path: str) -> None:
        with open(path + ".tmp", "wb") as out:
            pickle.dump(self, out, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(path + ".tmp", path)

    @staticmethod
    def load(path: str) -> "Genome":
        with open(path, "rb") as fh:
            return pickle.load(fh)


def _exon_overlap(a: tuple, b: tuple) -> int:
    i = j = tot = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if e > s:
            tot += e - s
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot


def build_loci(models: list, seq_order: dict, known: int = 0) -> tuple:
    """Greedy clustering in order of decreasing alignment score.

    The best-scoring model founds a locus. Each later model joins the locus whose
    representative it overlaps most (>= MIN_CDS_OVERLAP of the shorter coding length),
    or founds a new one. Clustering on representatives (not single linkage) stops chains
    of partial overlaps from fusing neighbouring genes. The first `known` models go before all
    others, so the loci they found stay exactly as they are whatever is added after them.
    """
    order = sorted(range(len(models)),
                   key=lambda i: (models[i].seq, models[i].strand, models[i].start))
    # overlapping same-strand model pairs by span (cheap pre-filter)
    neighbours: dict = {i: [] for i in range(len(models))}
    active: list = []
    key = None
    for i in order:
        m = models[i]
        if (m.seq, m.strand) != key:
            key, active = (m.seq, m.strand), []
        active = [j for j in active if models[j].end > m.start]
        for j in active:
            neighbours[i].append(j)
            neighbours[j].append(i)
        active.append(i)

    by_score = sorted(range(len(models)),
                      key=lambda i: (i >= known, -models[i].score, models[i].seq,
                                     models[i].start))
    locus_of: dict = {}
    reps: list = []
    for i in by_score:
        m = models[i]
        best, best_ov = None, 0
        for j in neighbours[i]:
            if locus_of.get(j) != j:         # j is not (yet) a representative
                continue
            ov = _exon_overlap(m.exons, models[j].exons)
            if ov >= MIN_CDS_OVERLAP * min(m.cds_len, models[j].cds_len) and ov > best_ov:
                best, best_ov = j, ov
        if best is None:
            locus_of[i] = i
            reps.append(i)
        else:
            locus_of[i] = best

    members: dict = {r: {} for r in reps}
    for i in by_score:                        # best score first: first seen per protein wins
        members[locus_of[i]].setdefault(models[i].protein, i)

    reps.sort(key=lambda r: (seq_order.get(models[r].seq, 1 << 30), models[r].seq,
                             models[r].start, models[r].end))
    loci = []
    rep_idx = {}
    for idx, r in enumerate(reps):
        m = models[r]
        rep_idx[r] = idx
        loci.append(Locus(idx=idx, seq=m.seq, start=m.start, end=m.end, strand=m.strand,
                          rep=r, models=members[r]))
    return loci, [rep_idx[locus_of[i]] for i in range(len(models))]


def cut_nested(models: list, seq_order: dict, known: int, fetch, origin: dict | None = None) -> tuple:
    """No alignment keeps an intron that holds a whole other gene.

    Such an intron is nearly always the aligner joining a gene to a piece of a neighbour or of
    a copy further along (see docs/methods.md), so the alignment is cut there. Of the pieces,
    the one that covers most of the protein is kept if it passes the filter every alignment
    passed (lift.MINIPROT_OUTC of the protein); otherwise the alignment is dropped. A cut can
    move another gene wholly into an intron, so genes are built and alignments cut until
    nothing changes; every round removes coding parts, so it ends. The first `known` models
    stay as they are. fetch(keys) gives the --aln lines of alignments (lift.alignments); one
    whose lines are missing or do not fit is left alone. `origin` carries what was cut over
    several calls: {alignment_key of a piece: (the whole alignment, its lines)}.

    Returns (models, alignments cut, alignments dropped); the last two are sets that name the
    alignments as they were read (lift.alignment_key).
    """
    from .lift import MINIPROT_OUTC, alignment_key, trim
    models = list(models)
    origin = {} if origin is None else origin
    src: list = [None] * len(models)          # (alignment as read, its lines) of a model that
    cut, dropped = set(), set()               # is being cut, or False: it cannot be cut
    while True:
        loci, locus_of = build_loci(models, seq_order, known)
        spans: dict = {}
        for loc in loci:
            spans.setdefault(loc.seq, []).append((loc.start, loc.end, loc.idx))
        starts = {}
        for seq, v in spans.items():
            v.sort()
            starts[seq] = [x[0] for x in v]
        todo = {}
        for i in range(known, len(models)):
            m = models[i]
            if len(m.exons) < 2 or src[i] is False:
                continue
            v, st = spans[m.seq], starts[m.seq]
            bad = []
            for x, (left, right) in enumerate(zip(m.exons, m.exons[1:])):
                s, e = left[1], right[0]
                j = bisect.bisect_left(st, s)
                while j < len(v) and v[j][0] < e:
                    if v[j][1] <= e and v[j][2] != locus_of[i]:
                        bad.append(x)
                        break
                    j += 1
            if bad:
                todo[i] = bad
        if not todo:
            return models, cut, dropped
        for i in todo:
            src[i] = src[i] or origin.get(alignment_key(models[i]))
        lines = fetch({alignment_key(models[i]) for i in todo if src[i] is None})
        gone = set()
        for i, bad in todo.items():
            if src[i] is None:
                got = lines.get(alignment_key(models[i]))
                src[i] = (models[i], got) if got else False
            if src[i] is False:
                continue
            whole, got = src[i]
            # models[i] may be what an earlier cut left of `whole`: find its coding parts
            # among those of `whole` by position
            at = [bisect.bisect_right([e[0] for e in whole.exons], e[0]) - 1
                  for e in models[i].exons]
            best, lo = None, 0
            try:
                for x in bad + [len(models[i].exons) - 1]:
                    piece = trim(whole, got, at[lo], at[x])
                    if piece is not None and (best is None or piece.pend - piece.pstart
                                              > best.pend - best.pstart):
                        best = piece
                    lo = x + 1
            except ValueError:                # the lines do not fit the model: leave it
                src[i] = False
                continue
            if best is not None and best.pend - best.pstart >= MINIPROT_OUTC * whole.plen:
                models[i] = best
                origin[alignment_key(best)] = src[i]
                cut.add(alignment_key(whole))
            else:
                gone.add(i)
                dropped.add(alignment_key(whole))
                cut.discard(alignment_key(whole))
        models = [m for i, m in enumerate(models) if i not in gone]
        src = [x for i, x in enumerate(src) if i not in gone]


def make_genome(gid: str, seqs: list, models: list, known: int = 0, recut=(), aside=()) -> Genome:
    seq_order = {name: i for i, (name, _) in enumerate(seqs)}
    loci, locus_of = build_loci(models, seq_order, known)
    return Genome(gid=gid, seqs=seqs, models=models, loci=loci, locus_of=locus_of,
                  recut=frozenset(recut), aside=tuple(aside))


# ------------------------------------------------------------------ gene models as GFF3

def _gff3_escape(text: str) -> str:
    """A value for the last GFF3 column: ; = & , %, tabs and control characters as %XX."""
    return re.sub(r"[;=&,%\x00-\x1f\x7f]", lambda m: f"%{ord(m.group()):02X}", text)


def write_gff3(g: Genome, path: str) -> None:
    """Every gene with its coding parts and all the proteins that matched it.

    GFF3 is 1-based and closed; everything else in PhyloWeave is 0-based and half-open.
    The coding parts are those of the gene's best alignment. `proteins` lists that protein
    first and the others by falling alignment score.
    """
    out = ["##gff-version 3"]
    out += [f"##sequence-region {name} 1 {n}" for name, n in g.seqs]
    for loc in g.loci:
        m = g.models[loc.rep]
        name = g.gene_name(loc.idx)
        others = sorted((p for p in loc.models if p != m.protein),
                        key=lambda p: (-g.models[loc.models[p]].score, p))
        head = f"{loc.seq}\tPhyloWeave\t{{}}\t{{}}\t{{}}\t.\t{loc.strand}\t{{}}\t{{}}"
        out.append(head.format("gene", loc.start + 1, loc.end, ".",
                               f"ID={name};proteins={','.join(_gff3_escape(p) for p in [m.protein] + others)}"))
        out.append(head.format("mRNA", loc.start + 1, loc.end, ".",
                               f"ID={name}.1;Parent={name}"))
        done = 0
        for s, e in (m.exons if loc.strand == "+" else reversed(m.exons)):
            out.append(head.format("CDS", s + 1, e, (3 - done % 3) % 3,
                                   f"ID={name}.cds;Parent={name}.1"))
            done += e - s
    with open(path + ".tmp", "w") as fh:
        fh.write("\n".join(out) + "\n")
    os.replace(path + ".tmp", path)


def read_gff3(path: str) -> tuple:
    """({sequence: length}, {gene: (exons, proteins)}) of a file written by write_gff3.

    Exons come back 0-based and half-open, sorted; proteins with the best one first.
    """
    seqs, genes, exons = {}, {}, {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("##sequence-region"):
                _, name, _, n = line.split()
                seqs[name] = int(n)
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            tags = dict(t.split("=", 1) for t in f[8].split(";"))
            if f[2] == "gene":
                genes[tags["ID"]] = [unquote(p) for p in tags.get("proteins", "").split(",")]
            elif f[2] == "CDS":
                exons.setdefault(tags["Parent"].rsplit(".", 1)[0], []).append(
                    (int(f[3]) - 1, int(f[4])))
    return seqs, {name: (tuple(sorted(exons.get(name, []))), prots)
                  for name, prots in genes.items()}
