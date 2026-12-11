"""Draw a dated tree (chronogram) from IQ-TREE's least-squares dating.

Reads the *.timetree.nex that IQ-TREE writes with --date, and draws every split at its
age with its 95% interval. See "Dating the tree" in docs/methods.md.

example:
  python -m phyloweave.chronogram dated.timetree.nex -o chronogram --dates splits.tsv
"""
from __future__ import annotations

import argparse
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from . import __version__  # noqa: E402
from .plot import DARK, MM, OKABE_ITO, WIDTH_MM, _nice, _save, _style  # noqa: E402
from .util import die, log  # noqa: E402

_DATE = re.compile(r'(?<![A-Za-z_])date="?(-?[\d.eE+-]+)"?')
_CI = re.compile(r'CI_date="\{(-?[\d.eE+-]+),\s*(-?[\d.eE+-]+)\}"')


def read(path: str):
    """The tree and, for every node, (age, interval low, interval high). Ages count back from
    the youngest tip, in the unit of the dates given to IQ-TREE."""
    from Bio import Phylo
    try:
        tree = Phylo.read(path, "nexus")
    except Exception as e:      # not NEXUS, or not one tree
        die(f"{path}: cannot be read as a NEXUS tree ({e})")
    dates = {}
    for cl in tree.find_clades():
        c = cl.comment or ""
        d, ci = _DATE.search(c), _CI.search(c)
        if d is None:
            die(f"{path}: a node has no date; give the *.timetree.nex written by IQ-TREE --date")
        lo, hi = (float(ci.group(1)), float(ci.group(2))) if ci else (float(d.group(1)),) * 2
        dates[cl] = (float(d.group(1)), lo, hi)
    now = max(dates[t][0] for t in tree.get_terminals())
    return tree, {cl: (now - d, now - hi, now - lo) for cl, (d, lo, hi) in dates.items()}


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
    tips = tree.get_terminals()
    tip_names = {t.name for t in tips}
    fixed = set()
    for taxa in dates or []:
        unknown = [x for x in taxa if x not in tip_names]
        if unknown:
            die(f"--dates names {', '.join(unknown)}, which is not in the tree")
        fixed.add(tree.common_ancestor(*taxa))

    _style()
    labels = [names.get(t.name) or t.name.replace("_", " ") for t in tips]
    n = len(tips)
    root = age[tree.root][0]
    h_mm = max(45.0, 4.2 * n + 16)
    label_mm = max(len(s) for s in labels) * 1.3 + 4       # 7 pt, about 1.3 mm per character
    fig = plt.figure(figsize=(WIDTH_MM * MM, h_mm * MM))
    ax = fig.add_axes([4 / WIDTH_MM, 12 / h_mm, 1 - (label_mm + 4) / WIDTH_MM, 1 - 15 / h_mm])
    y = {t: float(i) for i, t in enumerate(tips)}
    for cl in tree.get_nonterminals(order="postorder"):
        ys = [y[c] for c in cl.clades]
        y[cl] = (min(ys) + max(ys)) / 2
    for cl in tree.find_clades():
        x = age[cl][0]
        for c in cl.clades:
            ax.plot([age[c][0], x], [y[c]] * 2, color=DARK, lw=0.8, solid_capstyle="butt")
        if cl.clades:
            ax.plot([x, x], [y[cl.clades[0]], y[cl.clades[-1]]], color=DARK, lw=0.8)
            lo, hi = age[cl][1], age[cl][2]
            if hi > lo:
                ax.plot([lo, hi], [y[cl]] * 2, color=OKABE_ITO[0], lw=3, alpha=0.35,
                        solid_capstyle="butt")
            if cl in fixed:
                ax.plot(x, y[cl], marker="D", color=OKABE_ITO[1], ms=3.5, zorder=5)
    for t, text in zip(tips, labels):
        ax.annotate(text, (0, y[t]), xytext=(3, 0), textcoords="offset points", va="center",
                    ha="left", annotation_clip=False)
    step = _nice(root / 4) or 1.0
    ticks = [i * step for i in range(int(root * 1.03 / step) + 1)]
    ax.set_xlim(root * 1.03, 0)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{v:g}" for v in ticks])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(0, max(ticks[-1], root))
    ax.set_xlabel("Million years ago")
    _save(fig, stem)
    splits = []        # each split named by one tip on either side, as in an IQ-TREE date file
    for cl in tree.get_nonterminals():
        pair = f"{cl.clades[0].get_terminals()[0].name},{cl.clades[-1].get_terminals()[0].name}"
        splits.append((pair, *age[cl], cl in fixed))
    return {"tips": n, "root_age": root, "fixed": len(fixed), "splits": splits}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m phyloweave.chronogram", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tree", metavar="NEXUS",
                    help="dated tree written by IQ-TREE --date (*.timetree.nex)")
    ap.add_argument("-o", "--out", default="chronogram", metavar="STEM",
                    help="writes STEM.pdf and STEM.png (default: chronogram)")
    ap.add_argument("--dates", metavar="TSV",
                    help="the date file given to IQ-TREE; its splits are marked with a diamond")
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
            log(f"  {mid:.4g}\t{'given' if fixed else f'{lo:.4g}-{hi:.4g}'}\t{pair}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
