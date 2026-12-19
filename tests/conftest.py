"""Synthetic genomes with a known history, for tests.

Five genomes descend from one ancestor with 2 chromosomes x 40 genes along the tree
(((A,B),(C,D)),O). Planted features:
  * genome B carries an inversion of genes 12..27 of chr1 (a true rearrangement)
  * genome D carries an extra copy of gene 5 on chr2 (a decoy: a paralog out of place)
  * every genome has a gene-free sequence 'empty' (a true negative)
  * five reference proteins exist in no genome
"""
import os
import random
import shutil

import pytest

BASES = "ACGT"
AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
CODE = dict(zip(CODONS, AAS))
SYN = {}
for _c, _a in CODE.items():
    SYN.setdefault(_a, []).append(_c)
SENSE = [c for c in CODONS if CODE[c] != "*"]
COMP = str.maketrans("ACGT", "TGCA")

GENES_PER_CHROM = 40
N_CODONS = 160
TREE = {  # child: (parent, branch length in substitutions per synonymous site, roughly)
    "AB": ("root", 0.04), "CD": ("root", 0.04), "O": ("root", 0.12),
    "A": ("AB", 0.02), "B": ("AB", 0.02), "C": ("CD", 0.03), "D": ("CD", 0.03),
}
INVERSION = (12, 28)      # genes [12, 28) of chr1 are inverted in genome B
DECOY_GENE = 5            # gene 5 of chr1 is copied into chr2 of genome D


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def translate(cds: str) -> str:
    return "".join(CODE[cds[i:i + 3]] for i in range(0, len(cds), 3))


def _random_dna(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def _mutate_cds(rng, cds, d):
    """Synonymous changes at rate ~d per codon, amino-acid changes at d/6."""
    out = []
    for i in range(0, len(cds), 3):
        cod = cds[i:i + 3]
        r = rng.random()
        if r < d:
            alts = [c for c in SYN[CODE[cod]] if c != cod]
            if alts:
                cod = rng.choice(alts)
        elif r < d + d / 6:
            cod = rng.choice(SENSE)
        out.append(cod)
    return "".join(out)


def _mutate_dna(rng, seq, d):
    return "".join(rng.choice(BASES) if rng.random() < d else b for b in seq)


def _build(parts):
    """parts: list of ('gene', name, strand, cds) | ('spacer', seq) -> sequence, gene table"""
    seq, genes = [], []
    pos = 0
    for p in parts:
        if p[0] == "spacer":
            seq.append(p[1])
            pos += len(p[1])
        else:
            _, name, strand, cds = p
            body = cds + "TAA"
            body = body if strand == "+" else revcomp(body)
            genes.append((name, pos, pos + len(body), strand))
            seq.append(body)
            pos += len(body)
    return "".join(seq), genes


def make_dataset(seed=7):
    rng = random.Random(seed)
    ancestor = {}
    for chrom in ("chr1", "chr2"):
        parts = [("spacer", _random_dna(rng, 800))]
        for g in range(GENES_PER_CHROM):
            cds = "ATG" + "".join(rng.choice(SENSE) for _ in range(N_CODONS - 1))
            parts.append(("gene", f"{chrom}_g{g:02d}", rng.choice("+-"), cds))
            parts.append(("spacer", _random_dna(rng, rng.randint(500, 1200))))
        ancestor[chrom] = parts
    proteins = {p[1]: translate(p[3]) for parts in ancestor.values() for p in parts if p[0] == "gene"}
    for k in range(5):
        proteins[f"absent_{k}"] = translate("ATG" + "".join(rng.choice(SENSE) for _ in range(N_CODONS - 1)))

    def evolve(parts, d):
        out = []
        for p in parts:
            if p[0] == "spacer":
                out.append(("spacer", _mutate_dna(rng, p[1], min(0.75, 3 * d))))
            else:
                out.append(("gene", p[1], p[2], _mutate_cds(rng, p[3], d)))
        return out

    nodes = {"root": ancestor}
    for child in ("AB", "CD", "O", "A", "B", "C", "D"):
        parent, d = TREE[child]
        nodes[child] = {c: evolve(parts, d) for c, parts in nodes[parent].items()}

    genomes, truth = {}, {}
    for gid in "ABCDO":
        chroms = {c: list(parts) for c, parts in nodes[gid].items()}
        if gid == "B":                       # inversion: reverse the order and flip strands
            parts = chroms["chr1"]
            idx = [i for i, p in enumerate(parts) if p[0] == "gene"]
            lo, hi = idx[INVERSION[0]], idx[INVERSION[1] - 1] + 1
            seg = []
            for p in reversed(parts[lo:hi]):
                seg.append(("spacer", revcomp(p[1])) if p[0] == "spacer"
                           else ("gene", p[1], "-" if p[2] == "+" else "+", p[3]))
            chroms["chr1"] = parts[:lo] + seg + parts[hi:]
        if gid == "D":                       # decoy paralog at the end of chr2
            src = next(p for p in chroms["chr1"] if p[0] == "gene" and p[1] == f"chr1_g{DECOY_GENE:02d}")
            chroms["chr2"] = chroms["chr2"] + [("gene", "decoy", "+", src[3]),
                                               ("spacer", _random_dna(rng, 700))]
        seqs, table = {}, {}
        for c, parts in chroms.items():
            seqs[c], table[c] = _build(parts)
        seqs["empty"] = _random_dna(rng, 20000)
        genomes[gid] = seqs
        truth[gid] = table
    return genomes, proteins, truth


@pytest.fixture(scope="session")
def dataset(tmp_path_factory):
    """Paths of the synthetic genomes and proteins, plus the truth tables."""
    root = tmp_path_factory.mktemp("data")
    genomes, proteins, truth = make_dataset()
    paths = {}
    for gid, seqs in genomes.items():
        p = root / f"{gid}.fa"
        with open(p, "w") as out:
            for name, seq in seqs.items():
                out.write(f">{name} synthetic\n")
                for i in range(0, len(seq), 60):
                    out.write(seq[i:i + 60] + "\n")
        paths[gid] = str(p)
    pep = root / "proteins.faa"
    with open(pep, "w") as out:
        for name, seq in proteins.items():
            out.write(f">{name}\n{seq}\n")
    return {"genomes": paths, "proteins": str(pep), "truth": truth, "sequences": genomes,
            "protein_seqs": proteins}


def tools_available() -> bool:
    return all(shutil.which(t) for t in ("miniprot", "mafft", "trimal", "iqtree", "astral-pro3",
                                         "KaKs_Calculator", "minimap2"))


@pytest.fixture(scope="session")
def finished_run(dataset, tmp_path_factory):
    """One full pipeline run on the synthetic genomes (shared by the end-to-end tests)."""
    if not tools_available():
        pytest.skip("external programs not on PATH (create the environment from environment.yml)")
    from phyloweave.cli import main
    out = tmp_path_factory.mktemp("run") / "out"
    g = dataset["genomes"]
    main(["-g", g["A"], g["B"], g["C"], g["D"], g["O"], "-p", dataset["proteins"],
          "-o", str(out), "-t", "4", "--outgroup", "O", "--identity"])
    return str(out)


# ------------------------------------------------------------------ a finished run, by hand

def make_tiny_run(root) -> str:
    """The tables of a finished run of two genomes, written directly (no programs needed).

    A and B both call their chromosome chr1. A has 12 genes and one gene found only in the
    comparison with itself (A_d000001); B has 12 genes and no gene models (as a run made
    before 1.4 whose work/ folder is gone). Ten gene pairs in two blocks, the second inverted;
    one pair has no Ks. Coordinates are 0-based, half-open, as in every PhyloWeave table.
    """
    root = str(root)
    for sub in ("genes", "synteny", "ks", "duplicates", "tree"):
        os.makedirs(os.path.join(root, sub))

    def write(rel, lines):
        with open(os.path.join(root, rel), "w") as fh:
            fh.write("\n".join(lines) + "\n")

    write("genomes.tsv", ["genome\tsize_bp\tsequences\tgenes", "A\t32000\t2\t12", "B\t40000\t1\t12"])
    step = {"A": 1000, "B": 2000}
    for g in "AB":
        tsv = ["gene\tseq\tstart\tend\tstrand\tprotein\tidentity\tcoverage\tframeshifts\tstops\tn_proteins"]
        bed, dup = [], ["gene\tseq\tstart\tend\tstrand\tkind\tsyntenic_copies"]
        kinds = {2: "syntenic", 3: "syntenic", 11: "syntenic", 4: "tandem", 5: "dispersed"}
        for i in range(1, 13):
            s, strand = step[g] * i, "+-"[i % 2]
            name = f"{g}_g{i:06d}"
            tsv.append(f"{name}\tchr1\t{s}\t{s + 600}\t{strand}\tP{i}\t0.9\t1.000\t0\t0\t1")
            bed.append(f"chr1\t{s}\t{s + 600}\t{name}\t900\t{strand}")
            kind = kinds.get(i, "single") if g == "A" else "single"
            dup.append(f"{name}\tchr1\t{s}\t{s + 600}\t{strand}\t{kind}\t-")
        if g == "A":
            dup.append("A_d000001\tchr1\t15000\t15400\t+\tsyntenic\tA_g000003")
        write(f"genes/{g}.genes.tsv", tsv)
        write(f"genes/{g}.bed", bed)
        write(f"duplicates/{g}.genes.tsv", dup)
    gff = ["##gff-version 3", "##sequence-region chr1 1 30000", "##sequence-region scaf9 1 2000"]
    for i in range(1, 13):
        s, strand, name = 1000 * i, "+-"[i % 2], f"A_g{i:06d}"
        prots = f"P{i},Q{i}" if i <= 3 else f"P{i}"
        gff += [f"chr1\tPhyloWeave\tgene\t{s + 1}\t{s + 600}\t.\t{strand}\t.\tID={name};proteins={prots}",
                f"chr1\tPhyloWeave\tmRNA\t{s + 1}\t{s + 600}\t.\t{strand}\t.\tID={name}.1;Parent={name}",
                f"chr1\tPhyloWeave\tCDS\t{s + 1}\t{s + 200}\t.\t{strand}\t0\tID={name}.cds;Parent={name}.1",
                f"chr1\tPhyloWeave\tCDS\t{s + 301}\t{s + 600}\t.\t{strand}\t0\tID={name}.cds;Parent={name}.1"]
    write("genes/A.gff3", gff)
    pairs = [(i, i, 1) for i in range(1, 6)] + [(6 + k, 12 - k, 2) for k in range(5)]
    write("synteny/A.vs.B.anchors.tsv", ["gene_a\tgene_b\tblock\taa_identity\taa_compared\tprotein"] + [
        f"A_g{a:06d}\tB_g{b:06d}\t{blk}\t0.9\t200\tP{a}" for a, b, blk in pairs])
    write("ks/A.vs.B.ks.tsv", ["gene_a\tgene_b\tblock\tKa\tKs\tKa_Ks\taligned_bp"] + [
        f"A_g{a:06d}\tB_g{b:06d}\t{blk}\t0.01\t{a / 10:.5f}\t0.1\t600"
        for a, b, blk in pairs if a != 10])                       # the pair of A_g000010 has no Ks
    head = "gene_a\tseq_a\tstart_a\tend_a\tgene_b\tseq_b\tstart_b\tend_b\tblock\taa_identity\tKa\tKs"
    write("duplicates/A.pairs.tsv", [
        head, "A_g000002\tchr1\t2000\t2600\tA_g000011\tchr1\t11000\t11600\t1\t0.7\t0.2\t0.80000",
        "A_g000003\tchr1\t3000\t3600\tA_d000001\tchr1\t15000\t15400\t1\t0.6\t0.3\t0.90000"])
    write("duplicates/B.pairs.tsv", [head])
    write("tree/species_tree.nwk", ["(A:0.1,B:0.2);"])
    return root


@pytest.fixture
def tiny_run(tmp_path):
    return make_tiny_run(tmp_path / "tiny")


def make_long_run(root) -> str:
    """Two genomes whose shared order is broken: genes 0-249 of A (chr1) go with B's chr1, its
    genes 250-599 with B's chr2, 651 kb further along. One gene of 600 bp per kb, named
    <genome>_<index>; 0-based, half-open."""
    root = str(root)
    for sub in ("genes", "synteny"):
        os.makedirs(os.path.join(root, sub))

    def write(rel, lines):
        with open(os.path.join(root, rel), "w") as fh:
            fh.write("\n".join(lines) + "\n")

    places = {"A": [("chr1", 1000 * (k + 1)) for k in range(600)],
              "B": [("chr1", 1000 * (k + 1)) for k in range(250)] + [("chr2", 1000 * (k + 902)) for k in range(350)]}
    write("genomes.tsv", ["genome\tsize_bp\tsequences\tgenes", "A\t602000\t1\t600", "B\t1505000\t2\t600"])
    for g, genes in places.items():
        write(f"genes/{g}.genes.tsv", ["gene\tseq\tstart\tend\tstrand\tprotein\tidentity\tcoverage\tframeshifts\tstops\tn_proteins"] + [
            f"{g}_{k}\t{seq}\t{s}\t{s + 600}\t+\tP{k}\t0.9\t1.000\t0\t0\t1" for k, (seq, s) in enumerate(genes)])
        write(f"genes/{g}.bed", [f"{seq}\t{s}\t{s + 600}\t{g}_{k}\t900\t+" for k, (seq, s) in enumerate(genes)])
    write("synteny/A.vs.B.anchors.tsv", ["gene_a\tgene_b\tblock\taa_identity\taa_compared\tprotein"] + [
        f"A_{k}\tB_{k}\t{1 if k < 250 else 2}\t0.9\t200\tP{k}" for k in range(600)])
    return root


@pytest.fixture
def long_run(tmp_path):
    return make_long_run(tmp_path / "long")
