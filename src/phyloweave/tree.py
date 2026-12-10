"""Species tree from single-copy syntenic orthologs.

Per orthogroup: protein alignment (MAFFT), codon alignment trimmed with trimAl, gene tree
(IQ-TREE). Species tree: weighted ASTRAL on the gene trees. Branch lengths: maximum
likelihood on the fourfold-degenerate sites of all genes, on the ASTRAL topology.
"""
from __future__ import annotations

import hashlib
import math
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

from . import newick, orthogroups
from .lift import translate
from .loci import Genome
from .util import log, read_fasta, run_cmd, which_or_die, wrap, write_atomic

MIN_OCCUPANCY = 0.5    # an orthogroup is used when at least half of the genomes have it
                       # (majority rule), and never fewer than 4 genomes (3 if only 3 given)
MIN_CODONS = 50        # shortest trimmed codon alignment used
GENE_MODEL = "GTR+G"   # one general model for every gene tree; model testing per gene costs
                       # far more than it changes in a summary tree
# First two codon bases of the eight fourfold-degenerate codon families.
FOURFOLD = {"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"}


def min_genomes(n: int) -> int:
    return n if n <= 4 else max(4, math.ceil(MIN_OCCUPANCY * n))


def choose_sequences(cfg_ids: list, pkl_of: dict, og_table: str) -> dict:
    """{og: {genome: (gene, cds)}} for single-copy orthogroups with enough genomes.

    Every gene of an orthogroup is taken from the alignment of the same reference
    protein where possible (the protein found in most member genes), so that all members
    cover the same part of the gene.
    """
    need = min_genomes(len(cfg_ids))
    ogs = {og: {g: v[0] for g, v in members.items()}
           for og, single, members in orthogroups.read_table(og_table)
           if single and len(members) >= need}
    wanted = defaultdict(dict)                         # genome -> gene -> og
    for og, members in ogs.items():
        for g, gene in members.items():
            wanted[g][gene] = og
    votes = defaultdict(Counter)                       # og -> protein -> (n genes)
    for g in cfg_ids:
        genome = Genome.load(pkl_of[g])
        for loc in genome.loci:
            og = wanted[g].get(genome.gene_name(loc.idx))
            if og:
                votes[og].update(loc.models.keys())
        del genome
    best = {og: min(c.items(), key=lambda kv: (-kv[1], kv[0]))[0] for og, c in votes.items()}
    out = defaultdict(dict)
    for g in cfg_ids:
        genome = Genome.load(pkl_of[g])
        for loc in genome.loci:
            gene = genome.gene_name(loc.idx)
            og = wanted[g].get(gene)
            if og:
                m = genome.models[loc.models.get(best[og], loc.rep)]
                out[og][g] = (gene, m.cds)
        del genome
    return out


def fourfold_sites(codon_rows: dict) -> dict:
    """Third positions of codon columns that are fourfold degenerate in every sequence
    present (same first two bases everywhere, from a fourfold family)."""
    names = list(codon_rows)
    n = min(len(s) for s in codon_rows.values()) // 3 if names else 0
    keep = []
    for c in range(n):
        first = None
        ok = True
        for name in names:
            cod = codon_rows[name][3 * c:3 * c + 3]
            if "-" in cod or "N" in cod:
                continue
            if first is None:
                first = cod[:2]
            elif cod[:2] != first:
                ok = False
                break
        if ok and first in FOURFOLD:
            keep.append(c)
    return {name: "".join(codon_rows[name][3 * c + 2] for c in keep) for name in names}


TOOL_TRIES = 3    # a program that fails on one orthogroup is tried again before giving up


def _gene_job(args) -> tuple:
    """Align one orthogroup and build its gene tree.
    Returns (og, n, codons, newick|None, failed)."""
    og, seqs, aln_path, tmp, tools, want_tree = args
    if os.path.exists(aln_path) and os.path.exists(aln_path + ".done"):
        with open(aln_path + ".done") as fh:
            f = fh.read().rstrip("\n").split("\t")
        return og, int(f[0]), int(f[1]), (f[2] or None), False
    os.makedirs(tmp, exist_ok=True)
    pep, cds = os.path.join(tmp, "pep.fa"), os.path.join(tmp, "cds.fa")
    # the programs see neutral names (s0000, ...); genome IDs are put back afterwards
    alias = {f"s{i:04d}": g for i, g in enumerate(seqs)}
    with open(pep, "w") as p, open(cds, "w") as c:
        for a, g in alias.items():
            seq = seqs[g][1].upper()
            p.write(f">{a}\n{translate(seq).replace('*', 'X')}\n")
            c.write(f">{a}\n{seq}\n")
    aln = os.path.join(tmp, "pep.aln")
    codon = os.path.join(tmp, "codon.fa")
    rows, failed = {}, True
    for _ in range(TOOL_TRIES):
        with open(aln, "w") as out:
            r = subprocess.run([tools["mafft"], "--auto", "--anysymbol", "--thread", "1",
                                "--quiet", pep], stdout=out, stderr=subprocess.PIPE, text=True)
        if r.returncode != 0:
            continue
        if os.path.exists(codon):
            os.remove(codon)
        r = subprocess.run([tools["trimal"], "-in", aln, "-backtrans", cds, "-gappyout",
                            "-ignorestopcodon", "-fasta", "-out", codon],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if r.returncode == 0 and "ERROR" not in r.stderr:
            failed = False
            if os.path.exists(codon):       # no file: nothing was left after trimming
                rows = {alias[name]: seq.upper() for name, seq in read_fasta(codon)}
            break
    length = min((len(s) for s in rows.values()), default=0)
    # drop sequences that are all gaps after trimming
    rows = {k: v for k, v in rows.items() if v.strip("-N")}
    tree = None
    n = len(rows)
    if length >= 3 * MIN_CODONS and n >= 3:
        write_atomic(aln_path, "".join(f">{k}\n{wrap(v)}\n" for k, v in rows.items()))
        if want_tree and n >= 4:
            prefix = os.path.join(tmp, "g")
            r = subprocess.run([tools["iqtree"], "-s", aln_path, "-m", GENE_MODEL, "-T", "1",
                                "--abayes", "--prefix", prefix, "--quiet", "--redo",
                                "--seed", "1"],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            tf = prefix + ".treefile"
            if r.returncode == 0 and os.path.exists(tf):
                with open(tf) as fh:
                    # IQ-TREE writes a lone aBayes support as "/0.98"; keep the number
                    tree = re.sub(r"\)/([0-9.eE+-]+)", r")\1", fh.read().strip())
    else:
        length = 0
    shutil.rmtree(tmp, ignore_errors=True)
    if length:
        write_atomic(aln_path + ".done", f"{n}\t{length // 3}\t{tree or ''}\n")
    return og, n, length // 3, tree, failed


def _astral_supports(tree_text: str):
    """Parse a weighted-ASTRAL tree written with -u 2: per internal branch the local
    posterior probability (pp1) and the share of gene-tree quartets that agree (q1)."""
    root = newick.parse(tree_text)
    info = {}
    for side, node in newick.splits(root).items():
        pp = re.search(r"pp1=([0-9.eE+-]+)", node.note)
        q1 = re.search(r"q1=([0-9.eE+-]+)", node.note)
        info[side] = (float(pp.group(1)) if pp else node.support,
                      float(q1.group(1)) if q1 else None)
    for n in root.walk():
        n.note, n.support = "", None
        if n.parent is not None:
            n.length = None
    return root, info


def build(ids: list, pkl_of: dict, og_table: str, outdir: str, workdir: str, threads: int,
          outgroup: list, verbose: bool = False) -> dict:
    """Run the tree stage. Returns summary numbers; writes files under outdir."""
    n = len(ids)
    if n < 3:
        return {"status": "skipped", "reason": "a tree needs at least 3 genomes"}
    tools = {t: which_or_die(t, "Create the environment from environment.yml.")
             for t in ("mafft", "trimal", "iqtree")}
    astral = which_or_die("wastral", "Install with: mamba install -c bioconda aster") if n >= 4 else None
    os.makedirs(outdir, exist_ok=True)
    aln_dir = os.path.join(outdir, "alignments")
    # finished alignments are reused only for the very same orthogroup table and genome set
    with open(og_table, "rb") as fh:
        key = hashlib.blake2b(fh.read() + "\t".join(ids).encode(), digest_size=16).hexdigest()
    key_path = os.path.join(outdir, "alignments.key")
    old_key = open(key_path).read().strip() if os.path.exists(key_path) else None
    if old_key != key:
        shutil.rmtree(aln_dir, ignore_errors=True)
        shutil.rmtree(workdir, ignore_errors=True)
    os.makedirs(aln_dir, exist_ok=True)
    write_atomic(key_path, key + "\n")

    seqs = choose_sequences(ids, pkl_of, og_table)
    if not seqs:
        return {"status": "skipped",
                "reason": f"no single-copy orthogroup is present in >= {min_genomes(n)} genomes"}
    log(f"  aligning {len(seqs):,} single-copy orthogroups"
        + (" and building gene trees" if n >= 4 else ""), verbose)
    jobs = [(og, members, os.path.join(aln_dir, og + ".fa"), os.path.join(workdir, og),
             tools, n >= 4) for og, members in sorted(seqs.items())]
    results = []
    with ThreadPoolExecutor(max(1, threads)) as ex:
        for k, res in enumerate(ex.map(_gene_job, jobs), 1):
            results.append(res)
            if verbose and k % 1000 == 0:
                log(f"    {k:,} / {len(jobs):,} orthogroups", verbose)
    used = [(og, cnt, codons, tree) for og, cnt, codons, tree, _ in results if codons]
    n_failed = sum(1 for r in results if r[4])
    if n_failed:
        log(f"  warning: {n_failed:,} of {len(results):,} orthogroups were left out because the "
            f"alignment programs failed on them {TOOL_TRIES} times")
    if not used:
        return {"status": "skipped", "reason": "no orthogroup gave a usable alignment"}

    # fourfold-degenerate supermatrix
    parts = {g: [] for g in ids}
    total_codons = 0
    for og, _, codons, _ in used:
        rows = dict(read_fasta(os.path.join(aln_dir, og + ".fa")))
        four = fourfold_sites(rows)
        width = len(next(iter(four.values()))) if four else 0
        total_codons += codons
        for g in ids:
            parts[g].append(four.get(g, "-" * width))
    matrix = {g: "".join(v) for g, v in parts.items()}
    sites = len(next(iter(matrix.values())))
    present = {g: sum(1 for og in used if g in seqs[og[0]]) for g in ids}
    empty = [g for g in ids if not matrix[g].strip("-")]
    if empty:
        return {"status": "skipped",
                "reason": f"genome(s) {', '.join(empty)} have no gene in the tree set"}
    sm = os.path.join(outdir, "fourfold_sites.fa")
    write_atomic(sm, "".join(f">{g}\n{wrap(s)}\n" for g, s in matrix.items()))

    summary = {"status": "ok", "orthogroups_used": len(used), "orthogroups_failed": n_failed,
               "codons": total_codons,
               "fourfold_sites": sites, "genes_per_genome": present,
               "min_genomes_per_orthogroup": min_genomes(n)}
    topo_file = None
    supports = {}
    if n >= 4:
        gene_trees = [t for _, _, _, t in used if t]
        if len(gene_trees) < 1:
            return {"status": "skipped", "reason": "no gene tree could be built"}
        gt = os.path.join(outdir, "gene_trees.nwk")
        write_atomic(gt, "\n".join(gene_trees) + "\n")
        raw = os.path.join(workdir, "astral.nwk")
        # --mode 1: hybrid weighting (gene-tree branch support and length); -B: supports are
        # aBayes probabilities; -u 2: write quartet support per branch
        run_cmd([astral, "--mode", "1", "-B", "-u", "2", "-t", min(threads, 16), "-o", raw, gt],
                stderr_path=os.path.join(workdir, "astral.log"), verbose=verbose)
        with open(raw) as fh:
            topo, supports = _astral_supports(fh.read())
        topo_file = os.path.join(workdir, "topology.nwk")
        write_atomic(topo_file, newick.write(topo) + "\n")
        summary["gene_trees"] = len(gene_trees)

    prefix = os.path.join(workdir, "lengths")
    cmd = [tools["iqtree"], "-s", sm, "-m", GENE_MODEL, "-T", min(threads, 8), "--prefix", prefix,
           "--quiet", "--redo", "--seed", "1"]
    if topo_file:
        cmd += ["-te", topo_file]
    run_cmd(cmd, stderr_path=prefix + ".stderr", verbose=verbose)
    with open(prefix + ".treefile") as fh:
        tree = newick.parse(fh.read())

    for side, node in newick.splits(tree).items():
        if side in supports:
            node.support = supports[side][0]
    if outgroup:
        tree, mono = newick.root_on_outgroup(tree, outgroup)
        first = next(g for g in outgroup if g in ids)
        summary["root"] = "outgroup" if mono else f"outgroup (not one group; rooted on {first})"
    else:
        tree = newick.midpoint_root(tree)
        summary["root"] = "midpoint"
    newick.ladderize(tree)
    write_atomic(os.path.join(outdir, "species_tree.nwk"), newick.write(tree) + "\n")

    rows = ["clade\tsupport\tquartet_support\tbranch_length"]
    low = 0
    final = newick.splits(tree)
    for side, node in sorted(final.items(), key=lambda kv: (len(kv[0]), sorted(kv[0]))):
        pp, q1 = supports.get(side, (None, None))
        clade = set(node.leaf_names())
        rows.append(",".join(sorted(clade)) + "\t" + ("NA" if pp is None else f"{pp:.3f}") + "\t"
                    + ("NA" if q1 is None else f"{q1:.3f}") + "\t"
                    + ("NA" if node.length is None else f"{node.length:.6f}"))
        if pp is not None and round(pp, 3) < 0.95:
            low += 1
    write_atomic(os.path.join(outdir, "branch_support.tsv"), "\n".join(rows) + "\n")
    summary["internal_branches"] = len(final)
    summary["branches_below_0.95"] = low
    return summary
