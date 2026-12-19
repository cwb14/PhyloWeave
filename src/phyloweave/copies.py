"""Two copies of a gene joined in one alignment.

Between two neighboring copies of a gene the aligner can start in one and end in the other.
The result looks like one gene with a long intron, and the copies it runs across are lost. Two
things tell it from a real long intron: the part of the protein on one side of the intron is
found a second time inside the intron, and two alignments that do not cross the intron, each a
gene of its own, score more together than the one that does. Both are read from the genome with
miniprot; no annotation is needed (see docs/methods.md).

Coordinates are 0-based half-open.
"""
from __future__ import annotations

import os
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace

from .lift import MINIPROT_OUTC, Model, alignment_key, alignments, parse_gff
from .loci import build_loci, cut_nested
from .util import read_fasta, which_or_die

# At least half of the coding part on one side of the intron must be found again inside it: the
# majority rule that loci.MIN_CDS_OVERLAP and lift.MINIPROT_OUTC also follow.
MIN_FOUND = 0.5
SEED = 5              # miniprot -k. Its default, 6, sets up a table sized for a whole genome in every
                      # run; a stretch of a few kb needs no seed that rare, and 5 is what miniprot
                      # itself uses when it looks again between the seeds it found (-l)
MAX_HITS = 100        # places listed per protein and stretch; a stretch is one gene long


def max_intron(genome_bp: int) -> int:
    """The intron limit miniprot -I sets for a genome of this size."""
    return min(300_000, max(10_000, int(3.6 * genome_bp ** 0.5 + 1)))


def read_spans(fasta: str, spans) -> dict:
    """{(sequence, start, end): bases} of a genome FASTA, read once, one sequence at a time."""
    by: dict = defaultdict(list)
    for name, s, e in spans:
        by[name].append((s, e))
    out: dict = {}
    if by:
        for name, seq in read_fasta(fasta):
            for s, e in by.pop(name, ()):
                out[name, s, e] = seq[s:e]
            if not by:
                break
    return out


def _long_introns(m: Model) -> list:
    """The introns long enough to hold what a second copy of the gene would need there, as
    (start, end, coding bases left of it, coding bases right of it)."""
    out, left, whole = [], 0, m.cds_len
    half = MINIPROT_OUTC * 3 * m.plen          # each copy covers at least this much (_two_copies)
    for (s, e), (s2, _) in zip(m.exons, m.exons[1:]):
        left += e - s
        right = whole - left
        need = max(half - left, 0) + max(half - right, 0)
        if s2 - e >= max(need, MIN_FOUND * min(left, right)):
            out.append((e, s2, left, right))
    return out


def _align(m: Model, protein: str, bases: str, stretches: dict, limit: int, options=()) -> dict:
    """{name of a stretch: [(alignment of the protein of m on the strand of m, its --aln lines)]},
    best first. stretches: {name: (start, end)} on the genome; `bases` starts at m.start."""
    with tempfile.TemporaryDirectory(prefix="phyloweave.") as tmp:
        ref, query, gff = (os.path.join(tmp, x) for x in ("ref.fa", "query.fa", "out.gff"))
        with open(ref, "w") as fh:
            for name, (s, e) in stretches.items():
                fh.write(f">{name}\n{bases[s - m.start:e - m.start]}\n")
        with open(query, "w") as fh:
            fh.write(f">{m.protein}\n{protein}\n")
        with open(gff, "w") as fh:
            p = subprocess.run([which_or_die("miniprot"), "-t", "1", "-k", str(SEED), "-G",
                                str(limit), "--gff", "--aln", *options, ref, query],
                               stdout=fh, stderr=subprocess.PIPE, text=True)
        if p.returncode:
            raise RuntimeError(f"miniprot failed on {m.protein} at {m.seq}:{m.start}-{m.end}: "
                               f"{p.stderr[-500:]}")
        hits = [h for h in parse_gff(gff) if h.strand == m.strand]
        lines = alignments(gff, {alignment_key(h) for h in hits})
    out: dict = defaultdict(list)
    for h in sorted(hits, key=lambda h: -h.score):
        at = stretches[h.seq][0]
        out[h.seq].append((replace(h, seq=m.seq, start=h.start + at, end=h.end + at,
                                   exons=tuple((s + at, e + at) for s, e in h.exons)),
                           lines[alignment_key(h)]))
    return out


def _two_copies(m: Model, introns: list, protein: str, bases: str, limit: int):
    """((copy, its --aln lines), (copy, its lines)), better one first, when the alignment m joins
    two copies of its gene across one of these introns; None when it does not. `bases` is the
    genome from m.start to m.end."""
    stretches = {}
    for k, (a, b, _, _) in enumerate(introns):
        stretches.update({f"{k}.left": (m.start, b), f"{k}.right": (a, m.end), f"{k}.in": (a, b)})
    n = str(MAX_HITS * len(stretches))
    hits = _align(m, protein, bases, stretches, limit,
                  ("-p", "0", "-N", n, "--outn", n, "--outs", "0", "--outc", "0"))
    best = None
    for k, (_, _, left, right) in enumerate(introns):
        first, last = (left, right) if m.strand != "-" else (right, left)
        turn = m.pstart + (m.pend - m.pstart) * first / (first + last)
        if not any(min(h.pend, e) - max(h.pstart, s) >= MIN_FOUND * (e - s)
                   for s, e in ((m.pstart, turn), (turn, m.pend)) for h, _ in hits[f"{k}.in"]):
            continue
        whole = [[x for x in hits[f"{k}.{side}"]
                  if x[0].pend - x[0].pstart >= MINIPROT_OUTC * m.plen] for side in ("left", "right")]
        for a in whole[0]:
            for b in whole[1]:
                if a[0].end <= b[0].start and a[0].score + b[0].score > m.score:
                    pair = sorted((a, b), key=lambda x: -x[0].score)
                    rank = tuple(x[0].score for x in pair)       # the best alignment leads, as
                    if best is None or rank > best[0]:           # it does in build_loci
                        best = rank, pair
    if best is None:
        return None
    # Listing every weak match, as above, can cost an alignment a short first or last coding part.
    # Each copy is aligned once more, the better one first, on the stretch the other leaves free.
    pair = best[1]
    for x in (0, 1):
        copy, other = pair[x][0], pair[1 - x][0]
        free = (m.start, other.start) if copy.start < other.start else (other.end, m.end)
        again = _align(m, protein, bases, {"free": free}, limit)["free"]
        if again and again[0][0].score > copy.score:
            pair[x] = again[0]
    return tuple(sorted(pair, key=lambda x: -x[0].score))


def splitter(fasta: str, proteins: str, genome_bp: int, margin: float, threads: int) -> tuple:
    """The `split` argument of settle for a genome FASTA and a protein FASTA."""
    return (dict(read_fasta(proteins)), lambda spans: read_spans(fasta, spans),
            max_intron(genome_bp), margin, threads)


def settle(models: list, seq_order: dict, known: int, fetch, split=None) -> tuple:
    """Genes free of joined copies and of introns that hold another gene.

    Joined copies are split first (split_joined, with its arguments after `known` up to `threads`
    in `split`; None leaves that out), then alignments are cut (loci.cut_nested). Either can
    change which alignment represents a gene, so both run until neither finds anything.

    Returns (models, split, cut, dropped, copies set aside); the sets name alignments as they
    were read (lift.alignment_key).
    """
    joined, cut, dropped, aside = set(), set(), set(), []
    own, origin, tested = {}, {}, set()       # the --aln lines of copies split off; see cut_nested

    def lines(keys):
        return {**fetch({k for k in keys if k not in own}), **{k: own[k] for k in keys if k in own}}
    while True:
        new, c, d = set(), set(), set()
        if split is not None:
            models, new, low, more = split_joined(models, seq_order, known, *split, tested=tested)
            aside += low
            own.update(more)
        models, c, d = cut_nested(models, seq_order, known, lines, origin)
        joined, cut, dropped = joined | new, cut | c, dropped | d
        if split is None or not (new or c or d):
            return models, joined, cut - dropped, dropped, aside


def split_joined(models: list, seq_order: dict, known: int, proteins: dict, read, limit: int,
                 margin: float, threads: int, tested: set | None = None) -> tuple:
    """The alignment that represents a gene is split when it joins two copies of the gene.

    The better copy takes its place and the other one is added. A split can bring up another
    alignment as the best of its gene, so genes are built and tested until nothing changes. Then
    an added copy that scores under `margin` of the best alignment of its protein is set aside:
    that is the filter (miniprot --outs) the search itself applied. The first `known` models stay
    as they are. read(spans) gives the bases of {(sequence, start, end)}; `tested` remembers what
    was tested, over several calls.

    Returns (models, the alignments split (lift.alignment_key), [(copy set aside, its --aln
    lines)], {copy: its --aln lines}).
    """
    models = list(models)
    tested = set() if tested is None else tested
    split, lines, added = set(), {}, {}        # added: place in models of a second copy -> lines
    held: dict = {}                            # bases around genes that were split: the next
    while True:                                # alignment to test there needs no second reading
        genes, locus_of = build_loci(models, seq_order, known)
        todo = []
        for loc in genes:
            m = models[loc.rep]
            if loc.rep < known or (alignment_key(m), m.exons) in tested:
                continue
            tested.add((alignment_key(m), m.exons))
            introns = _long_introns(m)
            if introns and m.protein in proteins:
                todo.append((loc.rep, introns))
        if not todo:
            break
        around = {locus_of[i]: [models[i].seq, models[i].start, models[i].end] for i, _ in todo}
        for m, at in zip(models, locus_of):
            if at in around:
                around[at][1:] = min(around[at][1], m.start), max(around[at][2], m.end)
        spans, missing = {}, set()
        for i, _ in todo:
            m = models[i]
            spans[i] = next((x for x in held if x[0] == m.seq and x[1] <= m.start and m.end <= x[2]),
                            None)
            if spans[i] is None:
                spans[i] = tuple(around[locus_of[i]])
                missing.add(spans[i])
        bases = {**held, **(read(missing) if missing else {})}

        def test(x):
            m, (seq, s, e) = models[x[0]], spans[x[0]]
            return _two_copies(m, x[1], proteins[m.protein],
                               bases[seq, s, e][m.start - s:m.end - s], limit)
        with ThreadPoolExecutor(max(1, threads)) as ex:
            found = list(ex.map(test, todo))
        for (i, _), pair in zip(todo, found):
            if pair is None:
                continue
            split.add(alignment_key(models[i]))
            held[spans[i]] = bases[spans[i]]
            (models[i], own), (copy, other) = pair
            lines[alignment_key(models[i])], lines[alignment_key(copy)] = own, other
            if i in added:
                added[i] = own
            added[len(models)] = other
            models.append(copy)
    best = best_scores(models, {loc.rep for loc in genes})
    low = {i for i in added if models[i].score < margin * best[models[i].protein]}
    return ([m for i, m in enumerate(models) if i not in low], split,
            [(models[i], added[i]) for i in sorted(low)], lines)


def best_scores(models: list, reps: set) -> dict:
    """{protein: its best score}. An alignment that represents no gene was not tested; one that
    could join two copies, and owe its score to that, does not count."""
    best: dict = defaultdict(int)
    for i, m in enumerate(models):
        if m.score > best[m.protein] and (i in reps or not _long_introns(m)):
            best[m.protein] = m.score
    return best
