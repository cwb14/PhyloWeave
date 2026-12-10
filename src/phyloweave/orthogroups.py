"""Orthogroups: sets of syntenic orthologs across all genomes.

Genes joined by syntenic anchors (in any genome pair) form one orthogroup. An orthogroup
with at most one gene per genome is "single-copy" and can be used for the species tree;
one with two genes from the same genome mixes paralogs and is reported but not used.
"""
from __future__ import annotations

from collections import Counter, defaultdict


def build(genome_ids: list, anchor_pairs) -> list:
    """Connected components of the anchor graph.

    anchor_pairs yields (gene_a, gene_b); gene names start with '<genome id>_g'.
    Returns orthogroups sorted by size: each a dict genome id -> sorted gene list.
    """
    parent: dict = {}

    def find(x):
        root = x
        while parent[root] != root:
            root = parent[root]
        while parent[x] != root:
            parent[x], x = root, parent[x]
        return root

    for a, b in anchor_pairs:
        for g in (a, b):
            if g not in parent:
                parent[g] = g
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    # longest id first so 'Zm_B73' is not mistaken for genome 'Zm'
    ids_by_len = sorted(genome_ids, key=len, reverse=True)

    def genome_of(gene):
        stem = gene.rsplit("_g", 1)[0]
        if stem in known:
            return stem
        for gid in ids_by_len:
            if gene.startswith(gid + "_g"):
                return gid
        raise ValueError(f"gene {gene} does not belong to any input genome")

    known = set(genome_ids)
    comps = defaultdict(lambda: defaultdict(list))
    for gene in parent:
        comps[find(gene)][genome_of(gene)].append(gene)
    ogs = [{g: sorted(v) for g, v in comp.items()} for comp in comps.values()]
    ogs.sort(key=lambda og: (-len(og), -sum(len(v) for v in og.values()),
                             min(min(v) for v in og.values())))
    return ogs


def is_single_copy(og: dict) -> bool:
    return all(len(v) == 1 for v in og.values())


def write_table(path: str, genome_ids: list, ogs: list) -> None:
    width = len(str(len(ogs)))
    with open(path + ".tmp", "w") as out:
        out.write("orthogroup\tn_genomes\tsingle_copy\t" + "\t".join(genome_ids) + "\n")
        for k, og in enumerate(ogs, 1):
            out.write(f"OG{k:0{width}d}\t{len(og)}\t{'yes' if is_single_copy(og) else 'no'}\t"
                      + "\t".join(",".join(og.get(g, [])) for g in genome_ids) + "\n")
    import os
    os.replace(path + ".tmp", path)


def read_table(path: str):
    """Yield (og_id, single_copy, {genome: [genes]})."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ids = header[3:]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield f[0], f[2] == "yes", {g: v.split(",") for g, v in zip(ids, f[3:]) if v}


def summary(genome_ids: list, ogs: list) -> dict:
    n = len(genome_ids)
    sc = [og for og in ogs if is_single_copy(og)]
    occ = Counter(len(og) for og in sc)
    return {
        "orthogroups": len(ogs),
        "single_copy": len(sc),
        "single_copy_all_genomes": occ.get(n, 0),
        "single_copy_by_n_genomes": dict(sorted(occ.items())),
    }
