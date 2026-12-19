"""Duplicated genes: each genome compared with itself.

The protein search that finds the genes keeps only near-best matches, so a protein leads to
its gene and not to that gene's diverged copies. Here the proteins are aligned once more and
weaker matches are kept. Two genes that carry the same protein are copies of each other.
Copies in the same order in two places of the genome are the traces of a whole-genome (or
large segmental) duplication.
"""
from __future__ import annotations

import os
from collections import defaultdict

import numpy as np

from . import lift
from .copies import best_scores, settle, splitter
from .ks import pair_ks, peak, read_ks
from .loci import Genome, make_genome
from .synteny import (MAX_GENE_DIST, MIN_BLOCK_ANCHORS, _UF, _chain, _collect, _ranks,
                      candidates)
from .util import write_atomic

# Fixed constants, each with its reason.
WIDE_OUTS = 0.5        # keep matches scoring at least half of the protein's best (majority rule)
WIDE_CHAIN = 0.3       # miniprot's earlier cutoff on rough matches, set below WIDE_OUTS so that
                       # WIDE_OUTS decides
MAX_COPIES = 8         # copies left by three rounds of genome doubling; larger families are
                       # classified but not used to find blocks
CSCORE = 0.7           # a pair scores >= 70% of the best pair of either gene (the JCVI default):
                       # a genome can carry several rounds of duplication, and the 99% used
                       # between genomes would keep only the youngest
KINDS = ("syntenic", "tandem", "dispersed", "single")
CACHE_VERSION = 1


def widen(genome: Genome, wide_models, fetch=None, split=None) -> Genome:
    """The genome with the weaker matches added. Genes already known keep their name and place;
    a gene seen only here is named <genome>_d000001, ... With fetch (the --aln lines of the
    weaker matches, see loci.cut_nested) no added match keeps an intron that holds a whole
    other gene, known or new; with split (see copies.settle) none joins two copies of a gene."""
    models = list(genome.models)
    seen = {(m.protein, m.seq, m.start, m.end, m.strand) for m in models}
    seen |= genome.recut                  # found again here as they were before that
    best = best_scores(genome.models, {loc.rep for loc in genome.loci})
    wide_models = list(wide_models) + [m for m, _ in genome.aside
                                       if m.score >= WIDE_OUTS * best[m.protein]]
    models += [m for m in wide_models
               if (m.protein, m.seq, m.start, m.end, m.strand) not in seen]
    if fetch is not None:
        order = {name: i for i, (name, _) in enumerate(genome.seqs)}
        aside = {lift.alignment_key(m): lines for m, lines in genome.aside}
        models = settle(models, order, len(genome.models),
                        lambda keys: {**fetch({k for k in keys if k not in aside}),
                                      **{k: aside[k] for k in keys if k in aside}},
                        split)[0]
    out = make_genome(genome.gid, genome.seqs, models, known=len(genome.models))
    names: list = [None] * len(out.loci)
    for loc in genome.loci:
        names[out.locus_of[loc.rep]] = genome.gene_name(loc.idx)
    new = 0
    for k, name in enumerate(names):
        if name is None:
            new += 1
            names[k] = f"{genome.gid}_d{new:06d}"
    out.names = names
    return out


def classify(genome: Genome) -> tuple:
    """(kind of each gene before blocks are known, tandem group of each gene)."""
    carriers = defaultdict(list)
    for loc in genome.loci:
        for p in loc.models:
            carriers[p].append(loc.idx)
    seq = [loc.seq for loc in genome.loci]
    kind = ["single"] * len(genome.loci)
    uf = _UF(len(genome.loci))
    for idx in carriers.values():              # sorted by position
        if len(idx) < 2:
            continue
        for i in idx:
            if kind[i] == "single":
                kind[i] = "dispersed"
        for i, j in zip(idx, idx[1:]):
            if seq[i] == seq[j] and j - i <= MAX_GENE_DIST:
                kind[i] = kind[j] = "tandem"
                uf.union(i, j)
    return kind, [uf.find(i) for i in range(len(genome.loci))]


def self_synteny(genome: Genome, group: list, max_copies: int = MAX_COPIES,
                 cscore: float = CSCORE) -> tuple:
    """(anchors, blocks) of the genome against itself; every pair is listed once."""
    seq = [loc.seq for loc in genome.loci]
    cand = {(i, j): v for (i, j), v in candidates(genome, genome, max_copies).items()
            if i < j and not (seq[i] == seq[j] and j - i <= MAX_GENE_DIST)}
    best: dict = defaultdict(int)
    for (i, j), (m, _, _) in cand.items():     # a gene is first in some pairs, second in others
        best[i], best[j] = max(best[i], m), max(best[j], m)
    cand = {k: v for k, v in cand.items() if v[0] >= cscore * max(best[k[0]], best[k[1]])}

    def chain(keys, rank):
        by_seq = defaultdict(list)
        for i, j in keys:
            by_seq[(seq[i], seq[j])].append((rank[i], rank[j], (i, j)))
        return [g for key in sorted(by_seq) for g in _chain(by_seq[key])]

    groups = chain(cand, _ranks(set(range(len(seq))), genome))
    if groups:                                 # second pass, as between genomes
        keys = [k for g in groups for _, _, k in g]
        groups = chain(keys, _ranks({x for k in keys for x in k}, genome))
    # two tandem arrays of one family are one duplicated gene, not a block
    groups = [g for g in groups
              if min(len({group[k[0]] for _, _, k in g}),
                     len({group[k[1]] for _, _, k in g})) >= MIN_BLOCK_ANCHORS]
    return _collect(groups, cand, genome, genome)


def covered(blocks: list) -> int:
    """Bases that lie in at least one block."""
    by = defaultdict(list)
    for b in blocks:
        by[b.seq_a].append((b.start_a, b.end_a))
        by[b.seq_b].append((b.start_b, b.end_b))
    total = 0
    for spans in by.values():
        end = 0
        for s, e in sorted(spans):
            total += max(0, e - max(s, end))
            end = max(end, e)
    return total


def analyze(args) -> tuple:
    """Everything for one genome. Writes duplicates/<genome>.{genes,pairs,blocks}.tsv."""
    gid, pkl, gff, base, work, threads, cut_introns, split = args    # split: None or (genome
    main = Genome.load(pkl)                                           # FASTA, protein FASTA)
    genome = widen(main, lift.parse_gff(gff),
                   (lambda keys: lift.alignments(gff, keys)) if cut_introns else None,
                   split and splitter(*split, sum(n for _, n in main.seqs), WIDE_OUTS, threads))
    kind, group = classify(genome)
    anchors, blocks = self_synteny(genome, group)
    os.makedirs(work, exist_ok=True)
    wide_pkl, plain = os.path.join(work, "wide.pkl"), os.path.join(work, "anchors.tsv")
    genome.save(wide_pkl)
    name = genome.gene_name
    write_atomic(plain, "gene_a\tgene_b\tblock\tprotein\n" + "".join(
        f"{name(a.a)}\t{name(a.b)}\t{a.block + 1}\t{a.protein}\n" for a in anchors))
    ks_tsv = os.path.join(work, "ks.tsv")
    if anchors:
        pair_ks(wide_pkl, wide_pkl, plain, ks_tsv, work, threads)
        rates = {(a, b): (ka, ks) for a, b, _, ka, ks in read_ks(ks_tsv)}
    else:
        rates = {}

    copies = defaultdict(set)
    by_block = defaultdict(list)
    rows = ["gene_a\tseq_a\tstart_a\tend_a\tgene_b\tseq_b\tstart_b\tend_b\tblock\taa_identity"
            "\tKa\tKs"]
    for a in anchors:
        kind[a.a] = kind[a.b] = "syntenic"
        copies[a.a].add(a.b)
        copies[a.b].add(a.a)
        x, y = genome.loci[a.a], genome.loci[a.b]
        rate = rates.get((name(a.a), name(a.b)))
        if rate:
            by_block[a.block].append(rate[1])
        rows.append(f"{name(a.a)}\t{x.seq}\t{x.start}\t{x.end}\t{name(a.b)}\t{y.seq}\t{y.start}\t"
                    f"{y.end}\t{a.block + 1}\t{a.matches / a.shared:.4f}\t"
                    + (f"{rate[0]:.5f}\t{rate[1]:.5f}" if rate else "NA\tNA"))
    write_atomic(base + ".pairs.tsv", "\n".join(rows) + "\n")
    rows = ["block\tseq_a\tstart_a\tend_a\tseq_b\tstart_b\tend_b\torientation\tgene_pairs\tks_median"]
    for b in blocks:
        v = by_block.get(b.bid)
        rows.append(f"{b.bid + 1}\t{b.seq_a}\t{b.start_a}\t{b.end_a}\t{b.seq_b}\t{b.start_b}\t"
                    f"{b.end_b}\t{b.orient}\t{b.n}\t" + (f"{np.median(v):.5f}" if v else "NA"))
    write_atomic(base + ".blocks.tsv", "\n".join(rows) + "\n")
    rows = ["gene\tseq\tstart\tend\tstrand\tkind\tsyntenic_copies"]
    for loc in genome.loci:
        rows.append(f"{name(loc.idx)}\t{loc.seq}\t{loc.start}\t{loc.end}\t{loc.strand}\t"
                    f"{kind[loc.idx]}\t{','.join(name(i) for i in sorted(copies[loc.idx])) or '-'}")
    write_atomic(base + ".genes.tsv", "\n".join(rows) + "\n")
    all_ks = [ks for _, ks in rates.values()]
    stats = {k: kind.count(k) for k in KINDS}
    stats.update(compared=len(kind), pairs=len(anchors), blocks=len(blocks),
                 share=round(covered(blocks) / max(1, sum(n for _, n in genome.seqs)), 4),
                 ks_median=round(float(np.median(all_ks)), 5) if all_ks else None,
                 ks_peak=peak(all_ks))
    return gid, stats
