"""Draw a dated tree (chronogram) from IQ-TREE's least-squares dating.

Reads the *.timetree.nex that IQ-TREE writes with --date, and draws every split at its
age with its 95% interval. See "Dating the tree" in docs/methods.md.

example:
  python -m phyloweave.chronogram dated.timetree.nex -o chronogram --dates splits.tsv
"""
from __future__ import annotations

import argparse
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import __version__, newick  # noqa: E402
from .plot import MM, WIDTH_MM, _save, _style, dated_tree, given_ages  # noqa: E402
from .util import die, log  # noqa: E402


def read(path: str):
    """The tree and, for every node, id(node) -> (age, interval low, interval high). Ages count
    back from the tips, in the unit of the dates given to IQ-TREE."""
    try:
        tree = newick.read_file(path)
        return tree, newick.ages(tree)
    except Exception as e:      # unreadable file, broken tree, or tips at different ages
        die(f"{path}: cannot be read as a dated tree ({e}); give the *.timetree.nex written "
            f"by IQ-TREE --date")


def read_dates(path: str) -> list:
    """Taxon lists of the splits in an IQ-TREE date file (taxon1,taxon2<TAB>date)."""
    out = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if f and not f[0].startswith("#") and "," in f[0]:
                out.append(f[0].split(","))
    return out


def draw(path: str, stem: str, dates: list | None = None, names: dict | None = None) -> dict:
    """Write stem.pdf and stem.png; return the numbers drawn."""
    tree, age = read(path)
    names = names or {}
    tips = tree.leaves()
    tip_names = {t.name for t in tips}
    fixed = given_ages(tree, age)
    for taxa in dates or []:
        unknown = [x for x in taxa if x not in tip_names]
        if unknown:
            die(f"--dates names {', '.join(unknown)}, which is not in the tree")
        fixed.add(id(newick.mrca(tree, taxa)))

    _style()
    labels = [names.get(t.name) or t.name.replace("_", " ") for t in tips]
    n = len(tips)
    h_mm = max(45.0, 4.2 * n + 16)
    label_mm = max(len(s) for s in labels) * 1.3 + 4       # 7 pt, about 1.3 mm per character
    fig = plt.figure(figsize=(WIDTH_MM * MM, h_mm * MM))
    ax = fig.add_axes([4 / WIDTH_MM, 12 / h_mm, 1 - (label_mm + 4) / WIDTH_MM, 1 - 15 / h_mm])
    y = {id(t): float(i) for i, t in enumerate(tips)}
    for node in reversed(list(tree.walk())):
        if node.children:
            ys = [y[id(c)] for c in node.children]
            y[id(node)] = (min(ys) + max(ys)) / 2
    dated_tree(ax, tree, age, y, fixed)
    ax.set_ylim(n - 0.5, -0.5)
    for t, text in zip(tips, labels):
        ax.annotate(text, (0, y[id(t)]), xytext=(3, 0), textcoords="offset points", va="center",
                    ha="left", annotation_clip=False)
    _save(fig, stem)
    splits = []        # each split named by one tip on either side, as in an IQ-TREE date file
    for node in tree.walk():
        if node.children:
            pair = f"{node.children[0].leaves()[0].name},{node.children[-1].leaves()[0].name}"
            lo, hi = age[id(node)][1:]
            splits.append((pair, age[id(node)][0], lo, hi, id(node) in fixed))
    return {"tips": n, "root_age": age[id(tree)][0], "fixed": len(fixed), "splits": splits}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m phyloweave.chronogram", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tree", metavar="NEXUS",
                    help="dated tree written by IQ-TREE --date (*.timetree.nex)")
    ap.add_argument("-o", "--out", default="chronogram", metavar="STEM",
                    help="writes STEM.pdf and STEM.png (default: chronogram)")
    ap.add_argument("--dates", metavar="TSV",
                    help="the date file given to IQ-TREE; its splits are marked with a diamond "
                         "(not needed for splits given one age: the tree shows those)")
    ap.add_argument("--names", metavar="TSV",
                    help="two columns (genome ID, display name) for the labels, as in phyloweave")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="also print the age and interval of every split")
    ap.add_argument("--version", action="version", version=f"phyloweave {__version__}")
    a = ap.parse_args(argv)
    from .cli import read_names
    info = draw(a.tree, a.out, read_dates(a.dates) if a.dates else None,
                read_names(a.names) if a.names else None)
    log(f"chronogram: {info['tips']} genomes, root {info['root_age']:.4g}, "
        f"{info['fixed']} split(s) with a given age; wrote {a.out}.pdf and {a.out}.png")
    if a.verbose:
        for pair, mid, lo, hi, fixed in sorted(info["splits"], key=lambda s: -s[1]):
            span = "given" if fixed else "no interval" if lo is None else f"{lo:.4g}-{hi:.4g}"
            log(f"  {mid:.4g}\t{span}\t{pair}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
