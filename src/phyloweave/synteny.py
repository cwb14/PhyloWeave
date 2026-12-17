"""Syntenic orthologs between two genomes.

Homolog candidates are loci that carry an alignment of the same reference protein, so no
all-against-all protein search is needed. Candidates are scored by the residues they share
at the same reference positions, filtered to reciprocal best matches, and kept only where
neighbouring genes are neighbours in both genomes (collinearity).
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from .loci import Genome

# Fixed constants, each with its reason.
MIN_SHARED_POS = 30    # a pair must be compared at >= 30 reference residues; below that an
                       # identity is not meaningful (conventional minimum alignment length)
CSCORE = 0.99          # reciprocal-best filter: keep a pair scoring >= 99% of the best pair
                       # of either gene (ties survive); the conventional ortholog criterion
MAX_COPIES = 4         # a protein found at more than 4 loci in a genome is a multi-copy family
                       # (or transposon-derived) and is not used to pair genes; 4 still covers
                       # an octoploid given as one file
MAX_GENE_DIST = 20     # neighbouring anchors lie within 20 genes of each other in both genomes
MIN_BLOCK_ANCHORS = 4  # a block needs >= 4 anchors in distinct genes of both genomes
                       # (MAX_GENE_DIST and MIN_BLOCK_ANCHORS are MCScan's defaults)


@dataclass(slots=True)
class Anchor:
    a: int             # locus index in genome A
    b: int             # locus index in genome B
    matches: int       # identical residues at shared reference positions
    shared: int        # reference positions compared
    protein: str       # the reference protein both genes were compared through
    block: int = -1


@dataclass(slots=True)
class Block:
    bid: int
    seq_a: str
    start_a: int
    end_a: int
    seq_b: str
    start_b: int
    end_b: int
    orient: str        # '+' same order in both genomes, '-' reversed
    n: int             # anchors


class _UF:
    def __init__(self, n: int):
        self.p = list(range(n))

    def find(self, x: int) -> int:
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, a: int, b: int) -> None:
        self.p[self.find(a)] = self.find(b)


def _proteins(genome: Genome, max_copies: int) -> dict:
    """protein -> [locus idx], leaving out proteins with too many loci (repeat-like)."""
    by_p = defaultdict(list)
    for loc in genome.loci:
        for p in loc.models:
            by_p[p].append(loc.idx)
    return {p: v for p, v in by_p.items() if len(v) <= max_copies}


def candidates(ga: Genome, gb: Genome, max_copies: int = MAX_COPIES) -> dict:
    """{(locus_a, locus_b): (matches, shared, protein)} for loci sharing a reference protein."""
    pa, pb = _proteins(ga, max_copies), _proteins(gb, max_copies)
    out: dict = {}
    for p, la in pa.items():
        lb = pb.get(p)
        if not lb:
            continue
        refs_a = [np.frombuffer(ga.models[ga.loci[i].models[p]].ref, dtype=np.uint8) for i in la]
        refs_b = [np.frombuffer(gb.models[gb.loci[j].models[p]].ref, dtype=np.uint8) for j in lb]
        for i, ra in zip(la, refs_a):
            have_a = ra != 45
            for j, rb in zip(lb, refs_b):
                both = have_a & (rb != 45)
                shared = int(both.sum())
                if shared < MIN_SHARED_POS:
                    continue
                matches = int((both & (ra == rb)).sum())
                old = out.get((i, j))
                if old is None or matches > old[0]:
                    out[(i, j)] = (matches, shared, p)
    return out


def reciprocal_best(cand: dict) -> dict:
    best_a: dict = defaultdict(int)
    best_b: dict = defaultdict(int)
    for (i, j), (m, _, _) in cand.items():
        if m > best_a[i]:
            best_a[i] = m
        if m > best_b[j]:
            best_b[j] = m
    return {k: v for k, v in cand.items()
            if v[0] >= CSCORE * max(best_a[k[0]], best_b[k[1]])}


def _chain(points: list) -> list:
    """Single-linkage clusters of (x, y, key) points within MAX_GENE_DIST on both axes."""
    points.sort()
    n = len(points)
    uf = _UF(n)
    for i in range(n):
        xi, yi = points[i][0], points[i][1]
        for j in range(i - 1, -1, -1):
            if xi - points[j][0] > MAX_GENE_DIST:
                break
            if abs(yi - points[j][1]) <= MAX_GENE_DIST:
                uf.union(i, j)
    groups = defaultdict(list)
    for i in range(n):
        groups[uf.find(i)].append(points[i])
    return [g for g in groups.values()
            if min(len({p[0] for p in g}), len({p[1] for p in g})) >= MIN_BLOCK_ANCHORS]


def _ranks(used: set, genome: Genome) -> dict:
    """Rank of each used locus among the used loci of its sequence."""
    rank, count = {}, defaultdict(int)
    for loc in genome.loci:               # already in positional order
        if loc.idx in used:
            rank[loc.idx] = count[loc.seq]
            count[loc.seq] += 1
    return rank


def _orientation(pts: list) -> str:
    x = np.array([p[0] for p in pts], dtype=float)
    y = np.array([p[1] for p in pts], dtype=float)
    if x.std() == 0 or y.std() == 0:
        return "+"
    return "+" if np.corrcoef(x, y)[0, 1] >= 0 else "-"


def pair_synteny(ga: Genome, gb: Genome, max_copies: int = MAX_COPIES, rank_mode: str = "all",
                 merge: bool = True):
    """Return (anchors, blocks) for one genome pair."""
    cand = reciprocal_best(candidates(ga, gb, max_copies))
    if rank_mode == "shared":
        rank_a = _ranks({i for i, _ in cand}, ga)
        rank_b = _ranks({j for _, j in cand}, gb)
    else:
        rank_a = _ranks({l.idx for l in ga.loci}, ga)
        rank_b = _ranks({l.idx for l in gb.loci}, gb)
    seq_a = {l.idx: l.seq for l in ga.loci}
    seq_b = {l.idx: l.seq for l in gb.loci}
    by_seq = defaultdict(list)
    for (i, j) in cand:
        by_seq[(seq_a[i], seq_b[j])].append((rank_a[i], rank_b[j], (i, j)))
    groups = []
    for key in sorted(by_seq):
        groups.extend(_chain(by_seq[key]))
    if merge and groups:
        # Second pass: gene distance counted over anchor genes only. Blocks separated just
        # by genes that have no syntenic partner (lineage-specific genes, transposon-derived
        # or spurious gene models) are joined; no new anchor can be created here.
        keys = [k for g in groups for _, _, k in g]
        ra = _ranks({k[0] for k in keys}, ga)
        rb = _ranks({k[1] for k in keys}, gb)
        by_seq = defaultdict(list)
        for k in keys:
            by_seq[(seq_a[k[0]], seq_b[k[1]])].append((ra[k[0]], rb[k[1]], k))
        groups = []
        for key in sorted(by_seq):
            groups.extend(_chain(by_seq[key]))
    return _collect(groups, cand, ga, gb)


def _collect(groups: list, cand: dict, ga: Genome, gb: Genome) -> tuple:
    """Anchors and blocks of the chained groups."""
    anchors, blocks = [], []
    for group in groups:
        keys = [k for _, _, k in group]
        keys.sort(key=lambda k: (ga.loci[k[0]].start, gb.loci[k[1]].start))
        bid = len(blocks)
        la = [ga.loci[k[0]] for k in keys]
        lb = [gb.loci[k[1]] for k in keys]
        blocks.append(Block(bid, la[0].seq, min(l.start for l in la), max(l.end for l in la),
                            lb[0].seq, min(l.start for l in lb), max(l.end for l in lb),
                            _orientation([(l.start, m.start) for l, m in zip(la, lb)]),
                            len(keys)))
        for k in keys:
            m, sh, prot = cand[k]
            anchors.append(Anchor(k[0], k[1], m, sh, prot, bid))
    return anchors, blocks
