"""Species tree from syntenic orthologs.

Per orthogroup: protein alignment (MAFFT), codon alignment trimmed with trimAl, gene tree
(IQ-TREE) whose tips are genes. Species tree: ASTRAL-Pro on the gene trees, which allows
several gene copies per genome. Branch lengths: maximum likelihood on the fourfold-degenerate
sites of the orthogroups in which one gene can stand for each genome, on that topology.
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
from .synteny import MAX_COPIES
from .util import log, read_fasta, run_cmd, which_or_die, wrap, write_atomic

MIN_OCCUPANCY = 0.5    # an orthogroup is used when at least half of the genomes have it
                       # (majority rule), and never fewer than 4 genomes (3 if only 3 given)
MIN_CODONS = 50        # shortest trimmed codon alignment used
GENE_MODEL = "GTR+G"   # one general model for every gene tree; model testing per gene costs
                       # far more than it changes in a summary tree
APART_MAJORITY = 0.5   # a genome is reported as carrying two ancestries when its gene copies
                       # sit apart in more than half of its gene trees (majority rule)
# First two codon bases of the eight fourfold-degenerate codon families.
FOURFOLD = {"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"}
CLADE_SUPPORT = 0.95   # where gene copies sit is read only from gene-tree branches with at
                       # least this support (the conventional level)
NO_RELATIVE = "no close relative"
CACHE_VERSION = "2"    # alignment files hold gene names since 1.1


def min_genomes(n: int) -> int:
    return n if n <= 4 else max(4, math.ceil(MIN_OCCUPANCY * n))


def choose_sequences(cfg_ids: list, pkl_of: dict, og_table: str) -> dict:
    """{og: {gene: (genome, cds)}} for orthogroups with enough genomes and at most MAX_COPIES
    genes in any genome.

    Every gene of an orthogroup is taken from the alignment of the same reference
    protein where possible (the protein found in most member genes), so that all members
    cover the same part of the gene.
    """
    need = min_genomes(len(cfg_ids))
    wanted = defaultdict(dict)                         # genome -> gene -> og
    for og, _, members in orthogroups.read_table(og_table):
        if len(members) >= need and max(len(v) for v in members.values()) <= MAX_COPIES:
            for g, genes in members.items():
                for gene in genes:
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
                out[og][gene] = (g, m.cds)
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
    og, seqs, aln_path, tmp, tools = args
    if os.path.exists(aln_path) and os.path.exists(aln_path + ".done"):
        with open(aln_path + ".done") as fh:
            f = fh.read().rstrip("\n").split("\t")
        return og, int(f[0]), int(f[1]), (f[2] or None), False
    os.makedirs(tmp, exist_ok=True)
    pep, cds = os.path.join(tmp, "pep.fa"), os.path.join(tmp, "cds.fa")
    # the programs see neutral names (s0000, ...); gene names are put back afterwards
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
        if n >= 4:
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


def _log_beta_lower(x: float, a: float, b: float) -> float:
    """log of the regularized incomplete beta function I_x(a, b), kept in logs so that it
    does not underflow for thousands of gene trees (continued fraction, modified Lentz)."""
    if x > (a + 1.0) / (a + b + 2.0):                  # the other tail converges
        return math.log1p(-math.exp(_log_beta_lower(1.0 - x, b, a)))
    tiny = 1e-300
    c, d = 1.0, 1.0 - (a + b) * x / (a + 1.0)
    d = 1.0 / (d if abs(d) > tiny else tiny)
    frac = d
    for m in range(1, 100000):
        for num in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)),
                    -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
            d = 1.0 + num * d
            d = 1.0 / (d if abs(d) > tiny else tiny)
            c = 1.0 + num / c
            c = c if abs(c) > tiny else tiny
            frac *= d * c
        if abs(d * c - 1.0) < 1e-14:
            break
    log_beta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
    return a * math.log(x) + b * math.log1p(-x) - log_beta - math.log(a) + math.log(frac)


def local_pp(f1: float, f2: float, f3: float) -> float:
    """ASTRAL's local posterior probability of a branch from the numbers of gene-tree
    quartets for it (f1) and for its two alternatives (Sayyari and Mirarab 2016, prior
    lambda = 1/2). Used where ASTRAL-Pro itself returns no number."""
    n = f1 + f2 + f3
    logs = []
    for f in (f1, f2, f3):
        a, b = f + 1.0, n - f + 1.0
        log_beta = math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)
        # the quartet frequency of the true branch is above 1/3: upper tail of the beta
        logs.append(f * math.log(2.0) + log_beta + _log_beta_lower(2.0 / 3.0, b, a))
    top = max(logs)
    return math.exp(logs[0] - top) / sum(math.exp(v - top) for v in logs)


def _astral_supports(tree_text: str):
    """Parse an ASTRAL-Pro tree written with -u 2: per internal branch the local
    posterior probability (pp1) and the share of gene-tree quartets that agree (q1)."""
    root = newick.parse(tree_text)
    info = {}
    for side, node in newick.splits(root).items():
        val = dict(re.findall(r"(\w+)=([^;\]]+)", node.note))
        pp = _number(val.get("pp1"))
        if pp is None and val:          # ASTRAL-Pro writes nan where its own arithmetic fails
            counts = [_number(val.get(k)) for k in ("f1", "f2", "f3")]
            pp = local_pp(*counts) if None not in counts else None
        info[side] = (node.support if not val else pp, _number(val.get("q1")))
    for n in root.walk():
        n.note, n.support = "", None
        if n.parent is not None:
            n.length = None
    return root, info


def _astral_alternatives(tree_text: str) -> dict:
    """The two other ways to join the four groups that meet at a branch, each with its share of
    the gene-tree quartets (ASTRAL-Pro's q2 and q3, written with -u 2).

    At a branch meet the two children of ASTRAL-Pro's node (first and second, in the order it
    writes them), the node's sister and the rest of the tree. q2 is the share for first with
    sister, q3 for second with sister. This was read off real runs by counting the three
    groupings in the gene trees themselves: it held on every branch whose two shares differ.
    Returns {branch: ((q2, grouping), (q3, grouping))}, branches and groupings named as
    newick.splits names them. A branch is left out when ASTRAL-Pro wrote no shares for it, or
    when its node does not have two children, one sister and a rest beyond them.
    """
    root = newick.parse(tree_text)
    names = frozenset(root.leaf_names())
    anchor = min(names)
    under = {}
    for n in reversed(list(root.walk())):
        under[id(n)] = (frozenset([n.name]) if n.is_leaf
                        else frozenset().union(*(under[id(c)] for c in n.children)))

    def side(group):
        return names - group if anchor in group else group

    out = {}
    for n in root.walk():
        up = n.parent
        if len(n.children) != 2 or up is None or up.parent is None or len(up.children) != 2:
            continue
        val = dict(re.findall(r"(\w+)=([^;\]]+)", n.note))
        q2, q3 = _number(val.get("q2")), _number(val.get("q3"))
        if q2 is None or q3 is None:
            continue
        first, second = (under[id(c)] for c in n.children)
        sister = next(under[id(c)] for c in up.children if c is not n)
        out[side(under[id(n)])] = ((q2, side(first | sister)), (q3, side(second | sister)))
    return out


def _alternative_clades(node, alternatives) -> list:
    """[(share, genomes)] for the branch above node, the more frequent grouping first. A
    grouping is written as the clade that would stand in the tree in place of node's: one
    child of node joined with node's sister. Where node hangs from the root, no side is the
    rest of the tree, and the smaller side of the grouping is written."""
    root = node
    while root.parent is not None:
        root = root.parent
    names = frozenset(root.leaf_names())
    rest = names - frozenset(node.parent.leaf_names()) if node.parent is not None else frozenset()
    out = []
    for share, group in alternatives:
        other = names - group
        if rest:
            clade = other if group & rest else group
        else:
            clade = min(group, other, key=lambda x: (len(x), sorted(x)))
        out.append((share, sorted(clade)))
    return sorted(out, key=lambda x: (-x[0], x[1]))


def add_alternatives(outdir: str, workdir: str) -> None:
    """Add the two other groupings of every branch to branch_support.tsv: four columns, the more
    frequent grouping first, NA where ASTRAL-Pro gave no shares. They are read from the finished
    tree and from ASTRAL-Pro's own tree in the work folder, so a tree built before these columns
    existed gets them without being built again. Without ASTRAL-Pro's tree (three genomes, or a
    work folder that is gone), and where the columns are there already, nothing is done."""
    table, raw = os.path.join(outdir, "branch_support.tsv"), os.path.join(workdir, "astral.nwk")
    if not os.path.exists(table) or not os.path.exists(raw):
        return
    with open(table) as fh:
        lines = fh.read().splitlines()
    if not lines or "alt1_clade" in lines[0].split("\t"):
        return
    with open(raw) as fh:
        alternatives = _astral_alternatives(fh.read())
    branch = {",".join(sorted(node.leaf_names())): (side, node) for side, node in
              newick.splits(newick.read_file(os.path.join(outdir, "species_tree.nwk"))).items()}
    out = [lines[0] + "\talt1_clade\talt1_quartet_support\talt2_clade\talt2_quartet_support"]
    for line in lines[1:]:
        side, node = branch.get(line.split("\t")[0], (None, None))
        other = _alternative_clades(node, alternatives.get(side, ())) if node is not None else []
        out.append(line + "\t" + "\t".join(
            [f"{','.join(names)}\t{share:.3f}" for share, names in other] or ["NA\tNA"] * 2))
    write_atomic(table, "\n".join(out) + "\n")


def _number(text):
    """A finite number, or None."""
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _links(root) -> dict:
    """Neighbours of every node of a tree taken as unrooted: id(node) -> [(node, length)]."""
    link = defaultdict(list)
    for n in root.walk():
        if n.parent is not None:
            link[id(n)].append((n.parent, n.length or 0.0))
            link[id(n.parent)].append((n, n.length or 0.0))
    return link


def _leaf_distances(start, link: dict, by_length: bool = True) -> dict:
    """Distance from one leaf to every other leaf: summed branch length, or number of branches
    (a node that joins only two branches, such as the root of a rooted tree, is not counted)."""
    out, stack, seen = {}, [(start, 0.0)], {id(start)}
    while stack:
        node, d = stack.pop()
        if node.is_leaf and node is not start:
            out[node.name] = d
            continue
        for other, length in link[id(node)]:
            if id(other) not in seen:
                seen.add(id(other))
                step = length if by_length else (0 if len(link[id(node)]) == 2 else 1)
                stack.append((other, d + step))
    return out


class GeneTree:
    """A gene tree taken as unrooted, with the questions asked of it here."""

    def __init__(self, text: str, genome_of: dict, min_support: float = 0.0):
        self.genome_of = genome_of
        full = newick.parse(text)                   # distances are measured on the tree as it is
        self._full = (_links(full), {leaf.name: leaf for leaf in full.leaves()})
        self.root = newick.parse(text)              # groups are read from supported branches
        for n in list(self.root.walk()):
            # a branch without support joins nothing: its children pass to the node above
            if n.parent is not None and n.children and (n.support or 0.0) < min_support:
                at = n.parent.children.index(n)
                for c in n.children:
                    c.parent = n.parent
                n.parent.children[at:at + 1] = n.children
        self.link = _links(self.root)
        self.leaf = {leaf.name: leaf for leaf in self.root.leaves()}
        self.clans = {}                             # genome -> its groups of copies
        self._side = {}

    def distances(self, gene: str) -> dict:
        link, leaf = self._full
        return _leaf_distances(leaf[gene], link)

    def side(self, a, b) -> frozenset:
        """Genes reached from node a through its neighbour b."""
        key = (id(a), id(b))
        if key not in self._side:
            self._side[key] = (frozenset([b.name]) if b.is_leaf else frozenset().union(
                *(self.side(b, c) for c, _ in self.link[id(b)] if c is not a)))
        return self._side[key]

    def closest(self, copies: list, targets: list):
        """(copy, target) with the shortest path between them, or None."""
        best = None
        for gene in sorted(copies):
            dist = self.distances(gene)
            for t in sorted(targets):
                if t in dist and (best is None or dist[t] < best[0]):
                    best = (dist[t], gene, t)
        return best[1:] if best else None

    def copy_pattern(self) -> dict:
        """For every genome with several genes in the tree: (state, next_to).

        together  its copies form one group, so they arose within its own lineage and any
                  one of them can stand for it
        two       its copies form groups that sit next to different genomes: the copies
                  have different ancestries (next_to lists, for each group of copies, the
                  genomes next to it, closest first)
        shared    its copies sit apart, next to the same genomes: a duplication those
                  genomes share, or copies whose place the tree does not resolve
        apart     its copies sit apart in a way that is neither
        """
        copies = defaultdict(set)
        for name in self.leaf:
            copies[self.genome_of[name]].add(name)
        out = {}
        for g, genes in copies.items():
            if len(genes) < 2:
                continue
            # the largest groups made of this genome's genes only
            sides = {}
            for a in self.root.walk():
                for b, _ in self.link[id(a)]:
                    s = self.side(a, b)
                    if s <= genes:
                        sides[s] = (a, b)
            clans = [s for s in sides if not any(s < t for t in sides)]
            if len(clans) == 1:
                out[g] = ("together", None)
                continue
            beside, state = [], None
            clans = sorted(clans, key=sorted)
            for clan in clans:
                a, b = sides[clan]
                while len(self.link[id(a)]) == 2:           # a node that joins nothing
                    a, b = next(c for c, _ in self.link[id(a)] if c is not b), a
                free = [self.side(a, c) for c, _ in self.link[id(a)]
                        if c is not b and not self.side(a, c) & genes]
                if len(free) != len(self.link[id(a)]) - 2:  # other copies on more than one side
                    state = "apart"
                    break
                dist = self.distances(min(clan))
                near = sorted((dist[x], self.genome_of[x]) for x in frozenset().union(*free))
                beside.append(tuple(dict.fromkeys(x for _, x in near)))
            if state is None:
                disjoint = all(not (set(beside[i]) & set(beside[j]))
                               for i in range(len(beside)) for j in range(i))
                state = "two" if disjoint else "shared"
            out[g] = (state, tuple(beside) if state == "two" else None)
            if state == "two":
                self.clans[g] = tuple(tuple(sorted(clan)) for clan in clans)
        return out


def _most_data(genes: list, rows: dict) -> str:
    return max(sorted(genes), key=lambda gene: len(rows[gene].replace("-", "").replace("N", "")))


def build(ids: list, pkl_of: dict, og_table: str, outdir: str, workdir: str, threads: int,
          outgroup: list, verbose: bool = False) -> dict:
    """Run the tree stage. Returns summary numbers; writes files under outdir."""
    n = len(ids)
    if n < 3:
        return {"status": "skipped", "reason": "a tree needs at least 3 genomes"}
    tools = {t: which_or_die(t, "Create the environment from environment.yml.")
             for t in ("mafft", "trimal", "iqtree")}
    astral = (which_or_die("astral-pro3", "Install with: mamba install -c bioconda aster")
              if n >= 4 else None)
    os.makedirs(outdir, exist_ok=True)
    aln_dir = os.path.join(outdir, "alignments")
    # finished alignments are reused only for the very same orthogroup table and genome set
    with open(og_table, "rb") as fh:
        key = hashlib.blake2b(fh.read() + "\t".join(ids + [CACHE_VERSION]).encode(),
                              digest_size=16).hexdigest()
    key_path = os.path.join(outdir, "alignments.key")
    old_key = open(key_path).read().strip() if os.path.exists(key_path) else None
    if old_key != key:
        shutil.rmtree(aln_dir, ignore_errors=True)
        shutil.rmtree(workdir, ignore_errors=True)
    os.makedirs(aln_dir, exist_ok=True)
    os.makedirs(workdir, exist_ok=True)
    write_atomic(key_path, key + "\n")

    seqs = choose_sequences(ids, pkl_of, og_table)
    if not seqs:
        return {"status": "skipped",
                "reason": f"no orthogroup is present in >= {min_genomes(n)} genomes"}
    log(f"  aligning {len(seqs):,} orthogroups and building gene trees", verbose)
    jobs = [(og, members, os.path.join(aln_dir, og + ".fa"), os.path.join(workdir, og), tools)
            for og, members in sorted(seqs.items())]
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

    # Per orthogroup: which genomes it holds and how the copies of each genome sit in its tree.
    present, in_trees = Counter(), Counter()
    copies = {g: Counter() for g in ids}        # genome -> together / two / shared / apart
    next_to = {g: Counter() for g in ids}       # genome -> genomes its copies sit next to
    groups, gene_trees, gene_map = [], [], []
    n_multi = 0
    for og, _, codons, tree in used:
        genome_of = {gene: g for gene, (g, _) in seqs[og].items()}
        by = defaultdict(list)
        for gene, _ in read_fasta(os.path.join(aln_dir, og + ".fa")):
            by[genome_of[gene]].append(gene)
        present.update(by.keys())
        if tree:
            in_trees.update(by.keys())
        if tree and n >= 4:
            gene_trees.append(tree)
            gene_map.extend(f"{gene}\t{genome_of[gene]}" for v in by.values() for gene in v)
        state = {g: "one" for g, v in by.items() if len(v) == 1}
        clans = {}
        if len(state) < len(by):
            n_multi += 1
            if tree:
                gene_tree = GeneTree(tree, genome_of, CLADE_SUPPORT)
                for g, (kind, beside) in gene_tree.copy_pattern().items():
                    state[g] = kind
                    copies[g][kind] += 1
                    if beside:
                        next_to[g][beside] += 1
                        clans[g] = tuple(zip(gene_tree.clans[g], beside))
        groups.append((og, codons, dict(by), state, tree, clans))

    summary = {"status": "ok", "orthogroups_used": len(used), "orthogroups_failed": n_failed,
               "orthogroups_with_copies": n_multi,
               "genes_per_genome": {g: present[g] for g in ids},
               "min_genomes_per_orthogroup": min_genomes(n)}
    topo_file = None
    topo = None
    supports = {}
    if n >= 4:
        if not gene_trees:
            return {"status": "skipped", "reason": "no gene tree could be built"}
        gt = os.path.join(outdir, "gene_trees.nwk")
        write_atomic(gt, "\n".join(gene_trees) + "\n")
        mapping = os.path.join(workdir, "gene_to_genome.tsv")
        write_atomic(mapping, "\n".join(gene_map) + "\n")
        raw = os.path.join(workdir, "astral.nwk")
        # -a: which genome each gene belongs to; -u 2: write quartet support per branch
        run_cmd([astral, "-a", mapping, "-u", "2", "-t", min(threads, 16), "--seed", "1",
                 "-o", raw, gt],
                stderr_path=os.path.join(workdir, "astral.log"), verbose=verbose)
        with open(raw) as fh:
            topo, supports = _astral_supports(fh.read())
        topo_file = os.path.join(workdir, "topology.nwk")
        write_atomic(topo_file, newick.write(topo) + "\n")
        summary["gene_trees"] = len(gene_trees)

    # A genome whose copies sit next to different genomes in most of its gene trees carries
    # two ancestries. Its one tip can stand for only one of them: the one of its nearest
    # relative in the species tree.
    two = [g for g in ids if copies[g]["two"] > APART_MAJORITY * in_trees[g]]
    # Each group of copies is named after the closest genome next to it that has one ancestry.
    # In a tree without a root, copies whose lineage has no relative among the other genomes
    # sit next to the outgroup: with --outgroup that is said instead of naming the outgroup.
    outside = set(outgroup) & set(ids)

    def name_of(near: tuple) -> str:
        if outside and all(x in outside for x in near):
            return NO_RELATIVE
        return next((x for x in near if x not in two), near[0])

    named = {g: Counter() for g in ids}
    for g in ids:
        for beside, k in next_to[g].items():
            named[g][tuple(sorted(name_of(near) for near in beside))] += k
    relative, notes = {}, []
    for g in two:
        steps = {x: 1 for x in ids if x != g}
        if topo is not None:
            leaf = next(x for x in topo.leaves() if x.name == g)
            steps = _leaf_distances(leaf, _links(topo), by_length=False)
        often = Counter()
        for beside, k in named[g].items():
            for x in set(beside):
                often[x] += k
        relative[g] = min(steps, key=lambda x: (steps[x], -often[x], x))
        beside = named[g].most_common(1)[0][0]
        stands = (f"the copies closest to {relative[g]}" if relative[g] not in outside
                  else "the copies that have no close relative in this run")
        notes.append(f"{g} looks like an allopolyploid or hybrid given as one file: its gene "
                     f"copies sit next to different genomes in {copies[g]['two']:,} of its "
                     f"{in_trees[g]:,} gene trees, most often {' and '.join(beside)}. One tip "
                     f"cannot show two ancestries (here it stands for {stands}), and such a tip "
                     f"can pull its parent lineages together in the tree. To place each "
                     f"subgenome, list them with --subgenomes or give them as separate files.")
    rows_out = ["genome\tgene_trees\twith_copies\ttogether\tapart_shared\tapart_two_ancestries\t"
                "apart_other\tnext_to\tnext_to_trees"]
    for g in ids:
        c = copies[g]
        top = named[g].most_common(1)
        beside, k = top[0] if top else (None, 0)
        rows_out.append(f"{g}\t{in_trees[g]}\t{sum(c.values())}\t{c['together']}\t{c['shared']}\t"
                        f"{c['two']}\t{c['apart']}\t{' + '.join(beside) if beside else 'NA'}\t{k}")
    write_atomic(os.path.join(outdir, "duplicated_genes.tsv"), "\n".join(rows_out) + "\n")
    summary["notes"] = notes

    # Fourfold-degenerate sites, one gene per genome and orthogroup. An orthogroup is used
    # when no genome has copies that sit apart, so that paralogs are never compared; copies
    # that sit together count as one gene (the copy with most data). A genome with two
    # ancestries is the exception: it is represented only where its copies sit apart, by the
    # copy closest to the gene that stands for its relative, among the copies that sit next
    # to that relative where the tree shows which ones do.
    parts = {g: [] for g in ids}
    total_codons = n_lengths = 0
    for og, codons, by, state, tree, clans in groups:
        if any(state.get(g) not in ("one", "together") for g in by if g not in relative):
            continue
        rows = dict(read_fasta(os.path.join(aln_dir, og + ".fa")))
        chosen = {g: _most_data(v, rows) for g, v in by.items() if g not in relative}
        wait = sorted(g for g in by if g in relative and state.get(g) in ("two", "shared", "apart")
                      and relative[g] in by)
        if wait:
            gene_tree = GeneTree(tree, {})
            while wait:
                ready = [g for g in wait if relative[g] in chosen]
                for g in ready:
                    beside = [x for clan, near in clans.get(g, ()) if relative[g] in near
                              for x in clan]
                    chosen[g] = gene_tree.closest(beside or by[g], [chosen[relative[g]]])[0]
                pair = next((g for g in wait if g not in ready and relative[g] in wait
                             and relative[relative[g]] == g), None)
                if not ready and pair:          # two such genomes, each the other's relative
                    chosen[pair], chosen[relative[pair]] = gene_tree.closest(by[pair],
                                                                            by[relative[pair]])
                elif not ready:
                    break
                wait = [g for g in wait if g not in chosen]
        if len(chosen) < 2:
            continue
        four = fourfold_sites({g: rows[gene] for g, gene in chosen.items()})
        width = len(next(iter(four.values())))
        total_codons += codons
        n_lengths += 1
        for g in ids:
            parts[g].append(four.get(g, "-" * width))
    matrix = {g: "".join(v) for g, v in parts.items()}
    sites = len(next(iter(matrix.values()))) if n_lengths else 0
    empty = [g for g in ids if not matrix[g].strip("-")]
    if empty:
        return {"status": "skipped",
                "reason": f"genome(s) {', '.join(empty)} have no gene in the tree set"}
    sm = os.path.join(outdir, "fourfold_sites.fa")
    write_atomic(sm, "".join(f">{g}\n{wrap(s)}\n" for g, s in matrix.items()))
    summary.update({"orthogroups_for_lengths": n_lengths, "codons": total_codons,
                    "fourfold_sites": sites})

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
    add_alternatives(outdir, workdir)
    summary["internal_branches"] = len(final)
    summary["branches_below_0.95"] = low
    return summary
