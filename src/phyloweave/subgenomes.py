"""A table for --subgenomes, suggested for an allopolyploid that was given as one file.

The tree step tells when the gene copies of a genome come from two ancestors and names the
relatives they sit next to (tree/duplicated_genes.tsv). A subgenome descends from one of those
relatives' lineages. Its genes are then closer to that relative than to the other (lower Ks),
and more of them pair with it: with the other relative a gene pairs only where its counterpart
in the other subgenome is not the better match. A sequence of such a genome is put with a
relative when both say so.
"""
from __future__ import annotations

import os
from collections import defaultdict

import numpy as np

from .util import write_atomic

SUGGESTED, EVIDENCE = "subgenomes_suggested.tsv", "subgenomes_evidence.tsv"


def _rows(path: str):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(header, line.rstrip("\n").split("\t")))


def two_ancestries(outdir: str, ids: list) -> dict:
    """{genome: [relatives]} for the genomes the tree step reports as carrying two ancestries,
    where the relatives named are at least two genomes of this run with one ancestry each."""
    from .tree import APART_MAJORITY
    path = os.path.join(outdir, "tree", "duplicated_genes.tsv")
    if not os.path.exists(path):
        return {}
    named = {}
    for r in _rows(path):
        if "apart_two_ancestries" not in r or "next_to" not in r:      # a table of an early version
            return {}
        if int(r["apart_two_ancestries"]) > APART_MAJORITY * int(r["gene_trees"]):
            named[r["genome"]] = list(dict.fromkeys(r["next_to"].split(" + ")))
    return {g: rel for g, rel in named.items()
            if g in ids and len(rel) >= 2 and all(x in ids and x not in named for x in rel)}


def suggest(outdir: str, ids: list) -> dict:
    """Write subgenomes_suggested.tsv (genome, sequence, subgenome: what --subgenomes reads) and
    subgenomes_evidence.tsv (per sequence and relative: gene pairs, median Ks, placed or not).
    A sequence is placed with the relative that has the most gene pairs with it, if that
    relative also has the lowest median Ks. A median counts with enough pairs to be steady
    (ks.MIN_PEAK, as for a Ks peak), and the relative a sequence goes with needs one. Returns
    {genome: (sequences placed, not placed)}; without such a genome nothing is written and
    tables of an earlier run are removed."""
    from .ks import MIN_PEAK
    found = two_ancestries(outdir, ids)
    table, evidence, done = [], [], {}
    for g in (x for x in ids if x in found):
        seq_of, order = {}, {}
        with open(os.path.join(outdir, "genes", g + ".bed")) as fh:
            for line in fh:
                f = line.split("\t")
                seq_of[f[3]] = f[0]
                order.setdefault(f[0], len(order))
        ks = {rel: defaultdict(list) for rel in found[g]}
        for rel in found[g]:
            for a, b, col in ((g, rel, "gene_a"), (rel, g, "gene_b")):
                path = os.path.join(outdir, "ks", f"{a}.vs.{b}.ks.tsv")
                if os.path.exists(path):
                    for r in _rows(path):
                        ks[rel][seq_of[r[col]]].append(float(r["Ks"]))
        placed = 0
        seqs = sorted({s for rel in ks for s in ks[rel]}, key=lambda s: order[s])
        for s in seqs:
            median = {rel: float(np.median(ks[rel][s])) for rel in found[g] if ks[rel][s]}
            steady = [rel for rel in median if len(ks[rel][s]) >= MIN_PEAK]
            most = max(len(ks[rel][s]) for rel in found[g])
            first = [rel for rel in steady if len(ks[rel][s]) == most]
            home = first[0] if len(first) == 1 and median[first[0]] == min(
                median[rel] for rel in steady) else None
            if home:
                placed += 1
                table.append(f"{g}\t{s}\t{home}")
            for rel in found[g]:
                evidence.append(f"{g}\t{s}\t{rel}\t{len(ks[rel][s])}\t"
                                + (f"{median[rel]:.5f}" if rel in median else "NA")
                                + f"\t{'yes' if rel == home else 'no'}")
        done[g] = (placed, len(seqs) - placed)
    for name in (SUGGESTED, EVIDENCE):
        if not table and os.path.exists(os.path.join(outdir, name)):
            os.remove(os.path.join(outdir, name))
    if not table:
        return {}
    head = ["# Suggested table for --subgenomes: " + (
                f"{next(iter(done))} looks like an allopolyploid given as one file."
                if len(done) == 1 else
                f"{', '.join(done)} look like allopolyploids, each given as one file."),
            "# Each sequence goes with the relative that has most of its syntenic gene pairs and "
            f"the lowest median Ks; the numbers are in {EVIDENCE}.",
            "# Sequences that are not listed could not be placed (too few gene pairs, or the two "
            "disagree), and --subgenomes leaves out what is not listed.",
            "# The third column names the subgenome: change it as you like (A, C, ...).",
            "genome\tsequence\tsubgenome"]
    write_atomic(os.path.join(outdir, SUGGESTED), "\n".join(head + table) + "\n")
    write_atomic(os.path.join(outdir, EVIDENCE),
                 "\n".join(["genome\tsequence\trelative\tgene_pairs\tks_median\tplaced"] + evidence)
                 + "\n")
    return done
