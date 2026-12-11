"""Synthetic genomes with a known history, for tests.

Five genomes descend from one ancestor with 2 chromosomes x 40 genes along the tree
(((A,B),(C,D)),O). Planted features:
  * genome B carries an inversion of genes 12..27 of chr1 (a true rearrangement)
  * genome D carries an extra copy of gene 5 on chr2 (a decoy: a paralog out of place)
  * every genome has a gene-free sequence 'empty' (a true negative)
  * five reference proteins exist in no genome
"""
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
