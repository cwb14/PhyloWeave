"""Command line for PhyloWeave."""
from __future__ import annotations

import argparse
import sys

from . import __version__
from .pipeline import Config, check_inputs, run_all
from .util import die, genome_id

DESCRIPTION = """\
PhyloWeave: synteny and species tree from genome assemblies, no gene annotation needed.

Give it genome FASTAs and the proteins of one related species. It finds the genes, the
syntenic orthologs between every pair of genomes, their divergence (Ks), a species tree,
and the duplicated genes inside each genome, and draws the tree next to the chromosomes
with synteny ribbons. One genome alone gives its duplicated genes.

example:
  phyloweave -g genomes/*.fa -p relative_proteins.faa -o results -t 32

Every run also writes microsynteny.html, a viewer for single genes and blocks; see
phyloweave view -h to rebuild it or to add your own tracks.
"""


def read_names(path: str) -> dict:
    names = {}
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                die(f"{path}: expected two tab-separated columns (genome ID, label): {line!r}")
            names[f[0]] = f[1]
    return names


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] == "view":              # phyloweave view OUTDIR: the microsynteny viewer
        from . import view
        return view.main(argv[1:])
    ap = argparse.ArgumentParser(prog="phyloweave", description=DESCRIPTION,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-g", "--genomes", nargs="+", required=True, metavar="FASTA",
                    help="genome assemblies, plain or gzip; the file name (minus .fa/.fasta) "
                         "is the genome ID. A polyploid can be one file or one file per "
                         "subgenome")
    ap.add_argument("-p", "--proteins", required=True, metavar="FASTA",
                    help="protein sequences of one annotated related species (or of one of "
                         "these genomes)")
    ap.add_argument("-o", "--outdir", default="phyloweave_out", metavar="DIR",
                    help="output directory (default: phyloweave_out); rerun to resume")
    ap.add_argument("-t", "--threads", type=int, default=8, metavar="N",
                    help="total CPU threads (default: 8)")
    ap.add_argument("--outgroup", metavar="ID[,ID]", default="",
                    help="genome ID(s) to root the tree on; without it the tree is "
                         "midpoint-rooted and says so")
    ap.add_argument("--names", metavar="TSV",
                    help="two columns (genome ID, display name) for figure labels")
    ap.add_argument("--subgenomes", metavar="TSV",
                    help="three columns (genome ID, sequence name, subgenome): divide a "
                         "polyploid given as one file into its subgenomes")
    ap.add_argument("--standardize", action="store_true",
                    help="also write a copy of every genome with its chromosomes named, "
                         "oriented and ordered like those of the first genome (standardized/)")
    ap.add_argument("--no-chr-labels", action="store_true",
                    help="leave the chromosome names off the main figure")
    ap.add_argument("--time-tree", metavar="TREE",
                    help="dated tree of the same genomes in million years, such as the "
                         "*.timetree.nex of IQ-TREE --date (see Dating the tree in "
                         "docs/methods.md), drawn in the main figure instead of the "
                         "substitution tree")
    ap.add_argument("--identity", action="store_true",
                    help="also align syntenic regions (minimap2) and plot nucleotide "
                         "identity along chromosomes; slow on large genomes")
    ap.add_argument("--force", action="store_true", help="recompute everything in --outdir")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="per-step progress and the commands run")
    ap.add_argument("--version", action="version", version=f"phyloweave {__version__}")
    a = ap.parse_args(argv)

    cfg = Config(genomes=[(genome_id(p), p) for p in a.genomes], proteins=a.proteins,
                 outdir=a.outdir, threads=max(1, a.threads),
                 outgroup=[x for x in a.outgroup.split(",") if x],
                 names=read_names(a.names) if a.names else {},
                 identity=a.identity, standardize=a.standardize,
                 subgenomes=a.subgenomes or "",
                 chr_labels=not a.no_chr_labels, time_tree=a.time_tree or "",
                 force=a.force,
                 verbose=a.verbose)
    check_inputs(cfg)
    run_all(cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
