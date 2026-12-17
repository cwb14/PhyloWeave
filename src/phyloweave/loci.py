"""Gene loci: collapse overlapping protein alignments into one locus per gene.

Several reference proteins (isoforms, paralogs, family members) usually align to the same
gene. Counting each alignment as a gene inflates gene order and repeats the same gene in
downstream orthogroups, so alignments are collapsed first: the best-scoring alignment at a
position represents the locus and the others are kept as its alternative proteins.
"""
from __future__ import annotations

import os
import pickle
from dataclasses import dataclass, field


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


def make_genome(gid: str, seqs: list, models: list, known: int = 0) -> Genome:
    seq_order = {name: i for i, (name, _) in enumerate(seqs)}
    loci, locus_of = build_loci(models, seq_order, known)
    return Genome(gid=gid, seqs=seqs, models=models, loci=loci, locus_of=locus_of)
