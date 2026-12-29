"""Figures: the weave (tree + chromosomes + synteny ribbons), the circle (one genome against
itself), dotplots and Ks distributions.

Every figure is written as PDF (vector, editable text) and PNG (300 dpi).
"""
from __future__ import annotations

import colorsys
import math
import os
import re
from collections import Counter, defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
import numpy as np  # noqa: E402
import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.patheffects as pe  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.path import Path  # noqa: E402

from . import newick  # noqa: E402
from .ks import SATURATED, peak  # noqa: E402
from .util import MIN_SEQ_SHARE  # noqa: E402

MM = 1 / 25.4
WIDTH_MM = 180          # full page width of most journals
TREE_MM = 30            # width of the tree in the main figure
MAX_SEQS = 40           # at most 40 sequences per genome are drawn (the largest shares)
MIN_RUN = 4             # shortest run of anchors drawn as its own ribbon (= smallest block)
OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442"]
TOL_MUTED = ["#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677",
             "#882255", "#AA4499"]
GRAY = "#B8B8B8"
FURTHER = "#C2C2C2"     # dotplots: pairs reached through a duplicate, paler than pairs with a Ks
DARK = "#333333"
MAX_KS_ROWS = 28        # genome pairs drawn one per row (8 genomes); beyond that a matrix


def _style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
        "font.size": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "axes.spines.top": False, "axes.spines.right": False,
    })


def _save(fig, stem: str) -> None:
    fig.savefig(stem + ".pdf")
    fig.savefig(stem + ".png", dpi=300)
    plt.close(fig)


def palette(n: int) -> list:
    """n distinguishable colors: Okabe-Ito up to 7, Paul Tol's muted set up to 9 (both
    colorblind-safe), beyond that evenly spaced hues at two lightness levels."""
    if n <= len(OKABE_ITO):
        return OKABE_ITO[:n]
    if n <= len(TOL_MUTED):
        return TOL_MUTED[:n]
    out = []
    half = math.ceil(n / 2)
    for i in range(n):
        h = (i // 2) / half + (0.5 / half if i % 2 else 0.0)
        light, sat = (0.42, 0.75) if i % 2 == 0 else (0.65, 0.60)
        r, g, b = colorsys.hls_to_rgb(h % 1.0, light, sat)
        out.append("#%02x%02x%02x" % (int(r * 255), int(g * 255), int(b * 255)))
    return out


def short_names(names: list) -> dict:
    """Sequence labels without the prefix all of them share (chr01, chr02 -> 01, 02)."""
    if len(names) < 2:
        return {n: n for n in names}
    prefix = names[0]
    for other in names[1:]:
        while not other.startswith(prefix):
            prefix = prefix[:-1]
    prefix = re.sub(r"\d+$", "", prefix)        # never cut a number in half
    out = {n: n[len(prefix):] or n for n in names}
    out = {n: re.sub(r"^0+(?=\d)", "", v) for n, v in out.items()}
    return out


# ------------------------------------------------------------------ data access

class Run:
    """Reads the tables of a finished run directory."""

    def __init__(self, outdir: str, ids: list, names: dict):
        self.dir, self.ids, self.names = outdir, ids, names
        self._genes: dict = {}
        self._sizes: dict = {}

    def label(self, gid: str) -> str:
        return self.names.get(gid) or gid.replace("_", " ")

    def sizes(self, gid: str) -> dict:
        if gid not in self._sizes:
            d = {}
            with open(os.path.join(self.dir, "work", "genes", gid + ".sizes.tsv")) as fh:
                for line in fh:
                    name, n = line.rstrip("\n").split("\t")
                    d[name] = int(n)
            self._sizes[gid] = d
        return self._sizes[gid]

    def genes(self, gid: str) -> dict:
        """gene -> (seq, midpoint)"""
        if gid not in self._genes:
            d = {}
            with open(os.path.join(self.dir, "genes", gid + ".bed")) as fh:
                for line in fh:
                    f = line.split("\t")
                    d[f[3]] = (f[0], (int(f[1]) + int(f[2])) // 2)
            for f in self._own(gid, "genes"):       # with the copies only the wide search finds
                d.setdefault(f[0], (f[1], (int(f[2]) + int(f[3])) // 2))
            self._genes[gid] = d
        return self._genes[gid]

    def _own(self, gid: str, kind: str) -> list:
        """Rows of a table of duplicated genes (duplicates/)."""
        p = os.path.join(self.dir, "duplicates", f"{gid}.{kind}.tsv")
        if not os.path.exists(p):
            return []
        with open(p) as fh:
            fh.readline()
            return [line.rstrip("\n").split("\t") for line in fh]

    def own_ks(self, gid: str) -> np.ndarray:
        """Ks of the syntenic duplicates of one genome, each pair once."""
        return np.array([float(f[11]) for f in self._own(gid, "pairs") if f[11] != "NA"])

    def pair_file(self, a: str, b: str, kind: str):
        """(path, swapped) for a pair in either order."""
        sub = "ks" if kind == "ks" else "synteny"
        for x, y, sw in ((a, b, False), (b, a, True)):
            p = os.path.join(self.dir, sub, f"{x}.vs.{y}.{kind}.tsv")
            if os.path.exists(p):
                return p, sw
        return None, False

    def anchors(self, a: str, b: str) -> list:
        """[(gene_a, gene_b, block)] with a, b in the order asked for. A genome against itself
        gives every pair in both directions."""
        if a == b:
            rows = [(f[0], f[4], int(f[8])) for f in self._own(a, "pairs")]
            return rows + [(y, x, blk) for x, y, blk in rows]
        p, sw = self.pair_file(a, b, "anchors")
        out = []
        if p:
            with open(p) as fh:
                fh.readline()
                for line in fh:
                    f = line.split("\t")
                    out.append((f[1], f[0], int(f[2])) if sw else (f[0], f[1], int(f[2])))
        return out

    def ks(self, a: str, b: str) -> dict:
        """{(gene_a, gene_b): Ks} in the order asked for."""
        if a == b:
            one = {(f[0], f[4]): float(f[11]) for f in self._own(a, "pairs") if f[11] != "NA"}
            return {**one, **{(y, x): v for (x, y), v in one.items()}}
        p, sw = self.pair_file(a, b, "ks")
        out = {}
        if p:
            with open(p) as fh:
                fh.readline()
                for line in fh:
                    f = line.split("\t")
                    out[(f[1], f[0]) if sw else (f[0], f[1])] = float(f[4])
        return out

    def tree(self, path: str | None = None):
        p = path or os.path.join(self.dir, "tree", "species_tree.nwk")
        return newick.read_file(p) if os.path.exists(p) else None


# ------------------------------------------------------------------ weave

def _drawn_seqs(run: Run, gid: str, neighbours: list) -> list:
    """Sequences of a genome worth drawing: those holding >= 1% of its syntenic genes."""
    count: Counter = Counter()
    genes = run.genes(gid)
    for other in neighbours:
        for ga, _, _ in run.anchors(gid, other):
            count[genes[ga][0]] += 1
    total = sum(count.values())
    keep = [s for s, n in count.most_common(MAX_SEQS) if n >= MIN_SEQ_SHARE * total]
    if not keep and neighbours == [gid]:        # one genome in many small pieces
        keep = [s for s, _ in count.most_common(MAX_SEQS)]
    order = {s: i for i, s in enumerate(run.sizes(gid))}
    return sorted(keep, key=lambda s: order[s])


def _ribbon(ax, x0, x1, y_top, x2, x3, y_bot, color, alpha=0.55):
    """Band from [x0, x1] at y_top to [x2, x3] at y_bot with smooth sides."""
    ym = (y_top + y_bot) / 2
    verts = [(x0, y_top), (x0, ym), (x2, ym), (x2, y_bot), (x3, y_bot),
             (x3, ym), (x1, ym), (x1, y_top), (x0, y_top)]
    codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO,
             Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor=color, edgecolor="none",
                           linewidth=0, alpha=alpha, zorder=1))


def _tree_layout(tree, order: list):
    """x (depth) and y (row) for each node; rows follow the tip order."""
    row = {g: i for i, g in enumerate(order)}
    x, y = {}, {}
    for n in tree.walk():
        x[id(n)] = (x[id(n.parent)] + (n.length or 0.0)) if n.parent is not None else 0.0
    for n in reversed(list(tree.walk())):
        y[id(n)] = row[n.name] if n.is_leaf else sum(y[id(c)] for c in n.children) / len(n.children)
    return x, y


def _nice(v: float) -> float:
    """Largest of 1, 2, 5 x 10^k not above v."""
    if v <= 0:
        return 0.0
    k = math.floor(math.log10(v))
    for m in (5, 2, 1):
        if m * 10 ** k <= v:
            return m * 10 ** k
    return 10 ** k


def given_ages(tree, age: dict) -> set:
    """Splits whose age was given to the dating: those it wrote an interval of no width for."""
    return {id(n) for n in tree.walk()
            if n.children and age[id(n)][1] is not None and age[id(n)][2] <= age[id(n)][1]}


def dated_tree(ax, tree, age: dict, y: dict, given: set) -> None:
    """Draw a dated tree on a time axis: every split at its age, its interval as a pale bar,
    a diamond where the age was given. age is newick.ages(tree); y gives each node's row."""
    for node in tree.walk():
        x, lo, hi = age[id(node)]
        if node.parent is not None:
            ax.plot([age[id(node.parent)][0], x], [y[id(node)]] * 2, color=DARK, lw=0.8,
                    solid_capstyle="butt")
        if node.children:
            ys = [y[id(c)] for c in node.children]
            ax.plot([x, x], [min(ys), max(ys)], color=DARK, lw=0.8)
            if lo is not None and hi > lo:
                ax.plot([lo, hi], [y[id(node)]] * 2, color=OKABE_ITO[0], lw=3, alpha=0.35,
                        solid_capstyle="butt")
            if id(node) in given:
                ax.plot(x, y[id(node)], marker="D", color=OKABE_ITO[1], ms=3.5, zorder=5,
                        clip_on=False)
    root = age[id(tree)][0]
    oldest = max([root] + [hi for _, _, hi in age.values() if hi is not None])
    step = _nice(root / 4) or 1.0
    ticks = [i * step for i in range(int(oldest * 1.03 / step) + 1)]
    ax.set_xlim(oldest * 1.03, 0)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{v:g}" for v in ticks])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(0, max(ticks[-1], root))
    ax.set_xlabel("Million years ago")


def weave(run: Run, stem: str, chr_labels: bool = True, time_tree: str | None = None) -> dict:
    """Tree, chromosomes and synteny ribbons in one figure. The tree is the species tree, or
    a dated tree of the same genomes (time_tree, branch lengths in million years), drawn on
    a time axis with the interval of every split."""
    _style()
    tree = run.tree(time_tree)
    tree_unit = "million years" if time_tree else "subst. per site"
    ref = run.ids[0]
    if tree is not None:
        # rotate branches (this changes no relationship) so the first genome is the top row
        node = next(x for x in tree.leaves() if x.name == ref)
        while node.parent is not None:
            node.parent.children.remove(node)
            node.parent.children.insert(0, node)
            node = node.parent
    order = tree.leaf_names() if tree is not None else list(run.ids)
    n = len(order)
    seqs = {}
    for i, g in enumerate(order):
        nb = [order[j] for j in (i - 1, i + 1) if 0 <= j < n]
        seqs[g] = _drawn_seqs(run, g, nb)

    # colors: chromosomes of the top genome; every gene inherits the color of the top-genome
    # chromosome its syntenic partner lies on
    ref_cols = dict(zip(seqs[ref], palette(len(seqs[ref]))))
    gene_col = {ref: {gene: ref_cols.get(pos[0]) for gene, pos in run.genes(ref).items()}}
    for g in order[1:]:
        d = {}
        for ga, gb, _ in run.anchors(ref, g):
            c = gene_col[ref].get(ga)
            if c:
                d[gb] = c
        gene_col[g] = d

    # horizontal layout: one bp scale for all rows; order and orientation follow the row above
    gap_share = 0.012
    span = {g: sum(run.sizes(g)[s] for s in seqs[g]) for g in order}
    widest = max(span.values()) or 1
    max_gaps = max(len(seqs[g]) - 1 for g in order)
    scale = (1.0 - gap_share * max_gaps) / widest       # axis units per bp
    place = {}                                          # genome -> seq -> (x0, x1, flipped)
    pos_x = {}                                          # genome -> gene -> x

    def lay_out(g, ordered, flipped):
        total = span[g] * scale + gap_share * (len(ordered) - 1)
        x = (1.0 - total) / 2
        place[g] = {}
        for s in ordered:
            w = run.sizes(g)[s] * scale
            place[g][s] = (x, x + w, s in flipped)
            x += w + gap_share
        px = {}
        for gene, (s, mid) in run.genes(g).items():
            if s in place[g]:
                x0, x1, fl = place[g][s]
                frac = mid / run.sizes(g)[s]
                px[gene] = x1 - frac * (x1 - x0) if fl else x0 + frac * (x1 - x0)
        pos_x[g] = px

    lay_out(ref, seqs[ref], set())
    pair_anchors = {}
    for i in range(1, n):
        up, g = order[i - 1], order[i]
        anchors = [(a, b, blk) for a, b, blk in run.anchors(up, g)
                   if a in pos_x[up] and run.genes(g)[b][0] in set(seqs[g])]
        pair_anchors[(up, g)] = anchors
        xs, co = defaultdict(list), defaultdict(list)
        genes = run.genes(g)
        for a, b, _ in anchors:
            s, mid = genes[b]
            xs[s].append(pos_x[up][a])
            co[s].append((pos_x[up][a], mid))
        ordered = sorted(seqs[g], key=lambda s: (np.median(xs[s]) if xs[s] else 2.0))
        flipped = set()
        for s in ordered:
            if len(co[s]) >= 3:
                u, v = np.array(co[s]).T
                if np.std(u) > 0 and np.std(v) > 0 and np.corrcoef(u, v)[0, 1] < 0:
                    flipped.add(s)
        lay_out(g, ordered, flipped)

    # figure: one y unit is one row spacing (row_mm millimetres)
    row_mm = min(24.0, max(9.0, 200.0 / max(n, 1)))
    pad_mm, bottom_mm, top_mm = 5.0, 10.0 if time_tree else 9.0, 1.0
    height_mm = row_mm * (n - 1) + 2 * pad_mm + bottom_mm + top_mm
    fig = plt.figure(figsize=(WIDTH_MM * MM, height_mm * MM))
    label_w = max(len(run.label(g)) for g in order) * 1.25 + 3          # mm, 7 pt text
    # a dated tree is read against its axis, so it gets twice the room
    tree_w = 0.0 if tree is None else TREE_MM * 2 if time_tree else TREE_MM
    left = (tree_w + label_w + 3) / WIDTH_MM
    bottom, top = bottom_mm / height_mm, 1 - top_mm / height_mm
    ax = fig.add_axes([left, bottom, 1 - left - 0.01, top - bottom])
    ax.set_xlim(0, 1)
    ax.set_ylim(n - 1 + pad_mm / row_mm, -pad_mm / row_mm)
    ax.axis("off")
    bar_mm = 2.6
    bar_h = bar_mm / row_mm
    ax_w_mm = (1 - left - 0.01) * WIDTH_MM
    cap = (bar_mm / 2) / ax_w_mm                        # radius of a bar's round end, x units

    for i in range(1, n):
        up, g = order[i - 1], order[i]
        ribbons = []
        by_block = defaultdict(list)
        for a, b, blk in pair_anchors[(up, g)]:
            by_block[blk].append((pos_x[up][a], pos_x[g][b], gene_col[up].get(a)))
        for pts in by_block.values():
            pts.sort(key=lambda p: (p[0], p[1]))
            runs, cur = [], [pts[0]]
            for p in pts[1:]:
                if p[2] is None or p[2] == cur[-1][2] or cur[-1][2] is None:
                    cur.append(p)
                else:
                    runs.append(cur)
                    cur = [p]
            runs.append(cur)
            merged = []
            for r in runs:                               # absorb runs too short to stand alone
                if merged and len(r) < MIN_RUN:
                    merged[-1].extend(r)
                else:
                    merged.append(r)
            if len(merged) > 1 and len(merged[0]) < MIN_RUN:
                merged[1] = merged[0] + merged[1]
                merged = merged[1:]
            for r in merged:
                cols = [c for _, _, c in r if c]
                color = Counter(cols).most_common(1)[0][0] if cols else GRAY
                xa = [p[0] for p in r]
                xb = [p[1] for p in r]
                rising = len(r) < 2 or np.corrcoef(xa, xb)[0, 1] >= 0 if np.std(xb) > 0 else True
                b0, b1 = (min(xb), max(xb)) if rising else (max(xb), min(xb))
                ribbons.append((max(xa) - min(xa), min(xa), max(xa), b0, b1, color))
        for _, a0, a1, b0, b1, color in sorted(ribbons, reverse=True):     # wide ones first
            _ribbon(ax, a0, a1, i - 1 + bar_h / 2, b0, b1, i - bar_h / 2, color)

    # round-ended bars unless some chromosome is too short to hold the round ends
    spans = [x1 - x0 for g in order for x0, x1, _ in place[g].values()]
    pill = bool(spans) and min(spans) > 3 * cap
    n_labels = 0
    for i, g in enumerate(order):
        labels = short_names(list(place[g]))
        pts = bar_mm / 25.4 * 72
        last_right = -1.0
        for s, (x0, x1, fl) in sorted(place[g].items(), key=lambda kv: kv[1][0]):
            face = ref_cols.get(s, "#E6E6E6") if g == ref else "#E6E6E6"
            if pill:                                    # round ends inside the true span
                ends, style, edge = (x0 + cap, x1 - cap), "round", 0.0
            else:
                ends, style, edge = (x0, x1), "butt", 0.4 / 72 * 25.4 / ax_w_mm
            ax.plot(ends, [i, i], color=DARK, lw=pts, solid_capstyle=style, zorder=3)
            ax.plot([ends[0] + edge, ends[1] - edge], [i, i], color=face, lw=pts - 0.8,
                    solid_capstyle=style, zorder=3.1)
            if not chr_labels:
                continue
            text = labels[s] + ("*" if fl else "")
            width = len(text) * 0.95 / ax_w_mm           # 5 pt text, about 0.95 mm per character
            mid = (x0 + x1) / 2
            if width + (2.0 if pill else 0.6) / ax_w_mm <= x1 - x0:      # fits in the bar
                r_, g_, b_ = mcolors.to_rgb(face)
                dark_face = 0.299 * r_ + 0.587 * g_ + 0.114 * b_ < 0.55
                ax.text(mid, i, text, ha="center", va="center", fontsize=5,
                        color="white" if dark_face else DARK, zorder=4)
                n_labels += 1
            elif mid - width / 2 > last_right + 0.6 / ax_w_mm:   # else above it, if there is room
                ax.text(mid, i - bar_h / 2 - 0.3 / row_mm, text, ha="center", va="bottom",
                        fontsize=5, color=DARK, zorder=4,
                        path_effects=[pe.withStroke(linewidth=1.2, foreground="white")])
                last_right = mid + width / 2
                n_labels += 1

    # scale bar for chromosomes
    bar_bp = _nice(0.12 * widest)
    unit = ("Mb", 1e6) if bar_bp >= 1e6 else ("kb", 1e3)
    yb = n - 1 + (pad_mm + 2.0) / row_mm
    ax.plot([1 - bar_bp * scale, 1], [yb, yb], color=DARK, lw=0.8, clip_on=False)
    ax.text(1 - bar_bp * scale / 2, yb + 1.0 / row_mm, f"{bar_bp / unit[1]:g} {unit[0]}",
            ha="center", va="top", fontsize=6, clip_on=False)

    # genome labels and tree
    y0, y1 = ax.get_ylim()
    lab = fig.add_axes([0, bottom, left, top - bottom])
    lab.set_xlim(0, left * WIDTH_MM)
    lab.set_ylim(y0, y1)
    lab.axis("off")
    x_label = tree_w + 2.5
    for i, g in enumerate(order):
        lab.text(x_label, i, run.label(g), ha="left", va="center", fontsize=7)
    info = {"genomes": n, "reference": ref, "rows": order, "chromosome_labels": n_labels}
    if time_tree:
        _, ty = _tree_layout(tree, order)
        age = newick.ages(tree)
        given = given_ages(tree, age)
        # the tips, at age 0, end just before the genome labels
        tax = fig.add_axes([2.0 / WIDTH_MM, bottom, (x_label - 3.0) / WIDTH_MM, top - bottom])
        tax.patch.set_visible(False)
        dated_tree(tax, tree, age, ty, given)
        tax.set_ylim(y0, y1)
        for node in tree.walk():
            if node.children and node.parent is not None and node.support is not None \
                    and node.support < 0.95:
                tax.annotate(f"{node.support:.2f}" if node.support < 0.945
                             else f"{node.support:.3f}", (age[id(node)][0], ty[id(node)]),
                             xytext=(-1.2, 1.2), textcoords="offset points", ha="right",
                             va="bottom", fontsize=5, color="#B00020")
        info.update(tree_unit=tree_unit, root_age=age[id(tree)][0], given_ages=len(given),
                    intervals=sum(1 for _, lo, hi in age.values() if lo is not None and hi > lo))
    elif tree is not None:
        tx, ty = _tree_layout(tree, order)
        depth = max(tx.values()) or 1.0
        sx = (tree_w - 4.0) / depth

        def X(node):
            return 2.0 + tx[id(node)] * sx

        for node in tree.walk():
            if node.parent is not None:
                lab.plot([X(node.parent), X(node)], [ty[id(node)]] * 2, color=DARK, lw=0.8,
                         solid_capstyle="butt")
            if node.children:
                ys = [ty[id(c)] for c in node.children]
                lab.plot([X(node)] * 2, [min(ys), max(ys)], color=DARK, lw=0.8)
                if node.parent is not None and node.support is not None and node.support < 0.95:
                    lab.text(X(node) - 0.4, ty[id(node)] - 0.06, f"{node.support:.2f}" if node.support < 0.945 else f"{node.support:.3f}",
                             ha="right", va="bottom", fontsize=5, color="#B00020")
            else:
                lab.plot([X(node), x_label - 0.8], [ty[id(node)]] * 2, color=GRAY, lw=0.4,
                         ls=(0, (1, 2)))
        sb = _nice(depth * 0.4)
        lab.plot([2.0, 2.0 + sb * sx], [yb, yb], color=DARK, lw=0.8, clip_on=False)
        lab.text(2.0, yb + 1.0 / row_mm, f"{sb:g} {tree_unit}", ha="left", va="top",
                 fontsize=6, clip_on=False)
        info["tree_scale"], info["tree_unit"] = sb, tree_unit
    _save(fig, stem)
    info["drawn_sequences"] = {g: len(seqs[g]) for g in order}
    return info


# ------------------------------------------------------------------ circle

OLDER = 2               # a block at more than twice the Ks of the main round is an older one

def circle(run: Run, gid: str, stem: str, chr_labels: bool = True) -> None:
    """One genome against itself: chromosomes around a circle, a ribbon for every block of
    duplicated genes, in the color of the chromosome that comes first. Blocks much older than
    the main duplication (median Ks above OLDER times its level) lie beneath in gray, unless
    that limit is past saturation, where Ks no longer tells old from older."""
    _style()
    seqs = _drawn_seqs(run, gid, [gid])
    note = not seqs                             # nothing duplicated: the bare chromosomes
    if note:
        sizes = run.sizes(gid)
        big = sorted(sizes, key=lambda x: -sizes[x])[:MAX_SEQS]
        seqs = [x for x in sizes if x in big and sizes[x] >= MIN_SEQ_SHARE * sizes[big[0]]]
    size = {x: run.sizes(gid)[x] for x in seqs}
    gap = 0.015 * 2 * math.pi
    scale = (2 * math.pi - gap * len(seqs)) / sum(size.values())
    start, at = {}, gap / 2
    for x in seqs:
        start[x] = at
        at += size[x] * scale + gap
    cols = dict(zip(seqs, palette(len(seqs))))

    def xy(angle, radius):                      # clockwise from the top
        return radius * math.sin(angle), radius * math.cos(angle)

    def arc(a0, a1, radius):
        n = max(2, int(abs(a1 - a0) / 0.02) + 2)
        return [xy(a, radius) for a in np.linspace(a0, a1, n)]

    fig = plt.figure(figsize=(120 * MM, 120 * MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-1.2, 1.2)
    ax.set_ylim(-1.2, 1.2)
    ax.axis("off")
    genes = run.genes(gid)
    blocks = defaultdict(list)
    for a, b, blk in run.anchors(gid, gid):
        (sa, ma), (sb, mb) = genes[a], genes[b]
        if sa in start and sb in start and (start[sa], ma) < (start[sb], mb):
            blocks[(blk, sa, sb)].append((start[sa] + ma * scale, start[sb] + mb * scale))
    table = [(int(f[0]), int(f[8]), float(f[9])) for f in run._own(gid, "blocks") if f[9] != "NA"]
    level = peak([ks for _, n, ks in table for _ in range(n)])      # each gene pair counts once
    limit = OLDER * level if level and OLDER * level <= SATURATED else math.inf
    old = {blk for blk, _, ks in table if ks > limit}
    ribbons, n_old = [], 0
    for (blk, sa, _), pts in blocks.items():
        a, b = np.array(pts).T
        rising = len(a) < 2 or np.std(a) == 0 or np.std(b) == 0 or np.corrcoef(a, b)[0, 1] >= 0
        b0, b1 = (b.min(), b.max()) if rising else (b.max(), b.min())
        n_old += blk in old
        ribbons.append((blk in old, a.max() - a.min(), a.min(), a.max(), b0, b1,
                        "#DDDDDD" if blk in old else cols[sa]))
    inner = 0.95
    for _, _, a0, a1, b0, b1, color in sorted(ribbons, reverse=True):   # old, then wide first
        first, second = arc(a0, a1, inner), arc(b1, b0, inner)
        verts = first + [(0, 0), second[0]] + second[1:] + [(0, 0), first[0]]
        codes = ([Path.MOVETO] + [Path.LINETO] * (len(first) - 1) + [Path.CURVE3] * 2
                 + [Path.LINETO] * (len(second) - 1) + [Path.CURVE3] * 2)
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=color, edgecolor=color,
                               linewidth=0.2, alpha=0.55))
    labels = short_names(seqs)
    for x in seqs:
        a0, a1 = start[x], start[x] + size[x] * scale
        ax.add_patch(plt.Polygon(arc(a0, a1, 1.03) + arc(a1, a0, 0.97), closed=True,
                                 facecolor=cols[x], edgecolor=DARK, linewidth=0.5))
        if chr_labels:
            mid = (a0 + a1) / 2
            ax.text(*xy(mid, 1.09), labels[x], ha="center", va="center", fontsize=6.5)
    ax.text(-1.17, 1.15, run.label(gid), ha="left", va="top", fontsize=8)
    if n_old:
        ax.text(-1.17, -1.135, f"gray: older duplications (block median Ks > {limit:.2g})",
                ha="left", va="top", fontsize=6)
    if note:
        ax.text(0, 0, "no block of duplicated genes", ha="center", va="center", fontsize=7)
    bar = _nice(0.08 * sum(size.values()))
    unit = ("Mb", 1e6) if bar >= 1e6 else ("kb", 1e3)
    ax.plot([1.17 - bar * scale, 1.17], [-1.12] * 2, color=DARK, lw=0.8)
    ax.text(1.17 - bar * scale / 2, -1.135, f"{bar / unit[1]:g} {unit[0]}", ha="center", va="top",
            fontsize=6)
    _save(fig, stem)


# ------------------------------------------------------------------ dotplot

def further_pairs(run: Run, a: str, b: str) -> set:
    """Gene pairs of two genomes reached through a syntenic duplicate inside either genome:
    where x and y are a pair and y2 is a duplicate of y in its own genome, (x, y2) is a
    further pair. These are the other copies a duplication left, in the lineage of one genome
    or before the two split; the direct pairs are not among them."""
    direct = {(x, y) for x, y, _ in run.anchors(a, b)}
    copies = {}
    for g in {a, b}:
        copies[g] = defaultdict(set)
        for x, y, _ in run.anchors(g, g):           # every duplicate pair, in both directions
            copies[g][x].add(y)
    out = set()
    for x, y in direct:
        out.update((x, y2) for y2 in copies[b].get(y, ()))
        out.update((x2, y) for x2 in copies[a].get(x, ()))
    return out - direct


def dotplot(run: Run, a: str, b: str, stem: str) -> None:
    """Syntenic gene pairs of two genomes, colored by Ks. Between two genomes the pairs reached
    through a duplicate inside either of them (further_pairs) are drawn in gray beneath."""
    _style()
    sa, sb = _drawn_seqs(run, a, [b]), _drawn_seqs(run, b, [a])
    if not sa or not sb:
        return

    def offsets(g, seqs):
        off, x = {}, 0
        for s in seqs:
            off[s] = x
            x += run.sizes(g)[s]
        return off, x

    oa, la = offsets(a, sa)
    ob, lb = offsets(b, sb)
    ga, gb, ks = run.genes(a), run.genes(b), run.ks(a, b)
    xs, ys, cs = [], [], []
    for x, y, _ in run.anchors(a, b):
        (s1, m1), (s2, m2) = ga[x], gb[y]
        if s1 in oa and s2 in ob:
            xs.append(oa[s1] + m1)
            ys.append(ob[s2] + m2)
            cs.append(ks.get((x, y), np.nan))
    cs = np.array(cs, dtype=float)
    rot = max(len(v) for v in short_names(sa).values()) > 3
    fig = plt.figure(figsize=(120 * MM, 104 * MM))
    ax = fig.add_axes([0.13, 0.12, 0.70, 0.81])
    further = [(oa[ga[x][0]] + ga[x][1], ob[gb[y][0]] + gb[y][1])
               for x, y in (sorted(further_pairs(run, a, b)) if a != b else ())
               if ga[x][0] in oa and gb[y][0] in ob]
    if further:
        ax.scatter(*zip(*further), s=1.0, color=FURTHER, linewidths=0, rasterized=True)
        fig.add_artist(plt.Line2D([0.857], [0.50], marker="o", ms=2.2, color=FURTHER, lw=0,
                                  transform=fig.transFigure))
        fig.text(0.872, 0.50, "further\ncopies", fontsize=6, va="center", linespacing=1.0)
    have = ~np.isnan(cs)
    if (~have).any():
        ax.scatter(np.array(xs)[~have], np.array(ys)[~have], s=1.2, color=GRAY, linewidths=0,
                   rasterized=True)
    sc = None
    if have.any():
        vmax = float(np.percentile(cs[have], 95)) or 1.0
        sc = ax.scatter(np.array(xs)[have], np.array(ys)[have],
                        c=cs[have], s=1.6, cmap="viridis", vmin=0, vmax=vmax,
                        linewidths=0, rasterized=True)
    for off, total, seqs, axis in ((oa, la, sa, "x"), (ob, lb, sb, "y")):
        labels = short_names(seqs)
        ticks, names = [], []
        g = a if axis == "x" else b
        for s in seqs:
            if off[s] > 0:
                (ax.axvline if axis == "x" else ax.axhline)(off[s], color="#D0D0D0", lw=0.4, zorder=0)
            ticks.append(off[s] + run.sizes(g)[s] / 2)
            names.append(labels[s])
        if axis == "x":
            ax.set_xticks(ticks)
            ax.set_xticklabels(names, fontsize=5.5, rotation=90 if rot else 0)
            ax.set_xlim(0, total)
        else:
            ax.set_yticks(ticks)
            ax.set_yticklabels(names, fontsize=5.5)
            ax.set_ylim(0, total)
    ax.tick_params(length=0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(True)
    ax.set_xlabel(run.label(a), fontsize=8)
    ax.set_ylabel(run.label(b), fontsize=8)
    bar_bp = _nice(0.2 * la)
    unit = ("Mb", 1e6) if bar_bp >= 1e6 else ("kb", 1e3)
    ax.plot([0, bar_bp], [lb * 1.025] * 2, color=DARK, lw=0.8, clip_on=False)
    ax.text(bar_bp * 1.05, lb * 1.025, f"{bar_bp / unit[1]:g} {unit[0]}", ha="left", va="center",
            fontsize=6, clip_on=False)
    if sc is not None:
        cax = fig.add_axes([0.85, 0.12, 0.022, 0.32])
        cb = fig.colorbar(sc, cax=cax, extend="max")
        cb.set_label("Ks", fontsize=7)
        cb.ax.tick_params(labelsize=6, length=2)
        cb.outline.set_linewidth(0.5)
    _save(fig, stem)


# ------------------------------------------------------------------ Ks

BETWEEN, WITHIN = OKABE_ITO[0], OKABE_ITO[1]     # colors: genome pairs, duplicates of a genome
KS_COLUMNS = (22, 50)   # right edges of the two number columns, points from the axis
KS_RIGHT_MM = 20        # room for them


def _ks_page(rows: list):
    """A page with nothing but rows."""
    rows = sorted(rows, key=lambda r: _ks_age(r[1]))
    row_mm = min(11.0, 220.0 / len(rows))
    label_mm = max(len(label) for label, _, _ in rows) * 1.2 + 8
    w = min(WIDTH_MM, 98 + label_mm)
    h = row_mm * len(rows) + 18
    fig = plt.figure(figsize=(w * MM, h * MM))
    left = label_mm + 2
    ax = fig.add_axes([left / w, 10 / h, (w - left - KS_RIGHT_MM) / w, (h - 18) / h])
    _ks_rows(ax, rows, row_mm, _ks_limit([v for _, v, _ in rows]))
    if len({color for _, _, color in rows}) > 1:
        _ks_key(ax)
    return fig


def _ks_age(v):
    """Sort key, youngest first: the peak of the distribution, then its median."""
    top, mid = peak(v), float(np.median(v))
    return (mid if top is None else top, mid)


def _ks_limit(values: list) -> float:
    """End of the Ks axis for these distributions."""
    return min(SATURATED, max([float(np.percentile(v, 97.5)) for v in values if len(v)] + [1e-3]))


def _number(ax, x: float, y: float, number: int, **kwargs) -> None:
    """The number of a split in its circle."""
    ax.annotate(str(number), (x, y), ha="center", va="center", fontsize=5.5, color="white",
                bbox=dict(boxstyle="circle,pad=0.22", facecolor=BETWEEN, edgecolor="none"),
                zorder=5, annotation_clip=False, **kwargs)


def _ks_rows(ax, rows: list, row_mm: float, xmax: float) -> None:
    """One histogram per row, (label, values, color), from the top, its peak marked."""
    bins = np.linspace(0, xmax, 81)
    size = min(6.5, row_mm * 2.4)
    for r, (label, v, color) in enumerate(rows):
        base = len(rows) - 1 - r
        ax.text(-0.02 * xmax, base + 0.3, label, ha="right", va="center", fontsize=size,
                color=DARK if color == BETWEEN else color)
        top = peak(v) if len(v) else None
        if len(v):
            h, _ = np.histogram(v, bins=bins)
            h = h / h.max() * 0.85 if h.max() else h
            ax.fill_between(bins, base, base + np.r_[h, h[-1]], step="post", color=color,
                            alpha=0.75, linewidth=0)
        if top is not None:
            ax.plot([top, top], [base, base + 0.9], color=DARK, lw=0.7)
        for x, text in ((KS_COLUMNS[0], "–" if top is None else f"{top:.2f}"),
                        (KS_COLUMNS[1], f"{np.median(v):.2f}" if len(v) else "–")):
            ax.annotate(text, (1, (base + 0.3) / len(rows)), xycoords="axes fraction",
                        xytext=(x, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=size)
    for x, text in zip(KS_COLUMNS, ("peak", "median")):
        ax.annotate(text, (1, 1), xycoords="axes fraction", xytext=(x, 3),
                    textcoords="offset points", ha="right", va="bottom", fontsize=size)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, len(rows))
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Ks (substitutions per synonymous site)")


def _ks_key(ax) -> None:
    for x, color, text in ((0, BETWEEN, "between genomes"), (70, WITHIN, "within a genome")):
        ax.annotate(text, (0, 1), xycoords="axes fraction", xytext=(x, 9),
                    textcoords="offset points", fontsize=6.5, color=color)


def _ks_matrix(run: Run, order: list, data: dict):
    """Median Ks of every genome pair as a heatmap."""
    n = len(order)
    m = np.full((n, n), np.nan)
    for (a, b), v in data.items():
        i, j = order.index(a), order.index(b)
        m[i, j] = m[j, i] = float(np.median(v))
    lab_mm = max(len(run.label(g)) for g in order) * 1.15 + 3
    cell = min(7.0, (WIDTH_MM - lab_mm - 22) / n)
    w, h = lab_mm + cell * n + 22, lab_mm + cell * n + 4
    fig = plt.figure(figsize=(w * MM, h * MM))
    ax = fig.add_axes([lab_mm / w, 2 / h, cell * n / w, cell * n / h])
    im = ax.imshow(m, cmap="viridis")
    ax.set_xticks(range(n))
    ax.set_yticks(range(n))
    ax.set_xticklabels([run.label(g) for g in order], rotation=90, fontsize=6)
    ax.set_yticklabels([run.label(g) for g in order], fontsize=6)
    ax.xaxis.tick_top()
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if n <= 12:
        mid = (np.nanmin(m) + np.nanmax(m)) / 2
        for i in range(n):
            for j in range(n):
                if i != j and not np.isnan(m[i, j]):
                    ax.text(j, i, f"{m[i, j]:.2f}", ha="center", va="center", fontsize=4.5,
                            color="white" if m[i, j] < mid else "black")
    cax = fig.add_axes([(lab_mm + cell * n + 3) / w, 2 / h, 3 / w, min(30.0, cell * n) / h])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("median Ks", fontsize=7)
    cb.ax.tick_params(labelsize=6, length=2)
    cb.outline.set_linewidth(0.5)
    return fig


def _ks_splits(run: Run, order: list, data: dict, own: dict, tree):
    """Above: the species tree and, level with each tip, the Ks of the duplicates in that genome.
    Below, on the same axis: one row per split of the tree, youngest first, with the Ks of all
    genome pairs that the split separates. Splits carry the same number in the tree."""
    splits = []
    for node in tree.walk():
        groups = [c.leaf_names() for c in node.children]
        vals = [data[k] for i, x in enumerate(groups) for y in groups[i + 1:]
                for a in x for b in y for k in ((a, b), (b, a)) if k in data]
        if vals:
            splits.append((id(node), np.concatenate(vals), " | ".join(
                run.label(g[0]) + (f" +{len(g) - 1}" if len(g) > 1 else "") for g in groups)))
    splits.sort(key=lambda x: _ks_age(x[1]))
    number = {node: k for k, (node, _, _) in enumerate(splits, 1)}
    n, m = len(order), len(splits)
    row_mm = max(2.5, min(8.5, 200.0 / (n + m)))
    foot, gap, head = 10, 13, 8
    h = row_mm * (n + m) + foot + gap + head
    name_mm = max(len(run.label(g)) for g in order) * 1.15 + 3
    tree_w = 38.0
    left = tree_w + name_mm + 3
    fig = plt.figure(figsize=(WIDTH_MM * MM, h * MM))

    def axes(bottom, rows):
        return fig.add_axes([left / WIDTH_MM, bottom / h, (WIDTH_MM - left - KS_RIGHT_MM)
                             / WIDTH_MM, rows * row_mm / h])

    xmax = _ks_limit([v for _, v, _ in splits] + list(own.values()))
    tips_at = foot + m * row_mm + gap
    upper, lower = axes(tips_at, n), axes(foot, m)
    none = np.array([])
    _ks_rows(upper, [("", own.get(g, none), WITHIN) for g in order], row_mm, xmax)
    _ks_rows(lower, [("", v, BETWEEN) for _, v, _ in splits], row_mm, xmax)
    upper.set_xlabel("")
    upper.tick_params(labelbottom=False)
    for ax, color, text in ((upper, WITHIN, "within each genome"),
                            (lower, BETWEEN, "between genomes, per split")):
        ax.grid(axis="x", color="0.88", lw=0.4)
        ax.set_axisbelow(True)
        ax.annotate(text, (0, 1), xycoords="axes fraction", xytext=(0, 3),
                    textcoords="offset points", fontsize=6.5, color=color)
    size = min(6.5, row_mm * 2.4, (left - 12) / max(len(t) for _, _, t in splits) / 0.18)
    for k, (_, _, sides) in enumerate(splits, 1):
        y = (m - k + 0.3) / m
        _number(lower, 0, y, k, xycoords="axes fraction", xytext=(-9, 0),
                textcoords="offset points")
        lower.annotate(sides, (0, y), xycoords="axes fraction", xytext=(-18, 0),
                       textcoords="offset points", ha="right", va="center", fontsize=size)
    tx, ty = _tree_layout(tree, order)
    depth = max(tx.values()) or 1.0
    tax = fig.add_axes([2 / WIDTH_MM, tips_at / h, (tree_w + name_mm) / WIDTH_MM, n * row_mm / h])
    tax.set_xlim(-3, tree_w + name_mm - 3)
    tax.set_ylim(n - 0.7, -0.7)                 # tips level with the numbers of their row
    tax.axis("off")
    x = {k: v / depth * (tree_w - 5) for k, v in tx.items()}
    for node in tree.walk():
        if node.parent is not None:
            tax.plot([x[id(node.parent)], x[id(node)]], [ty[id(node)]] * 2, color=DARK, lw=0.8)
        if node.children:
            ys = [ty[id(c)] for c in node.children]
            tax.plot([x[id(node)]] * 2, [min(ys), max(ys)], color=DARK, lw=0.8)
        else:
            tax.plot([x[id(node)], tree_w - 4.5], [ty[id(node)]] * 2, color=GRAY, lw=0.4,
                     ls=(0, (1, 2)))
            tax.text(tree_w - 4, ty[id(node)], run.label(node.name), ha="left", va="center",
                     fontsize=6.5)
    # numbers are spread sideways where splits sit close together
    placed = []
    for node in tree.walk():
        if id(node) in number:
            px, py = x[id(node)], ty[id(node)]
            while any(abs(px - a) < 3.2 and abs(py - b) * row_mm < 3.2 for a, b in placed):
                px -= 0.4
            placed.append((px, py))
            _number(tax, px, py, number[id(node)])
    return fig


def ks_figure(run: Run, stem: str, order: list) -> None:
    """Ks of syntenic gene pairs. Up to 8 genomes: one row per genome pair, and one per genome
    for its own duplicates. More: a matrix of medians, then (second page of the PDF,
    ks_splits.png) the species tree beside the duplicates of each genome, over one row per split."""
    _style()
    data = {}
    for i, a in enumerate(order):
        for b in order[i + 1:]:
            v = np.array(list(run.ks(a, b).values()), dtype=float)
            if len(v):
                data[(a, b)] = v
    own = {g: v for g in order for v in [run.own_ks(g)] if len(v)}
    pages = []
    if len(data) > MAX_KS_ROWS:
        pages.append((_ks_matrix(run, order, data), stem))
        tree = run.tree()
        if tree is not None:
            for node in tree.walk():            # rows of the tree in the order of the matrix
                node.children.sort(key=lambda c: min(order.index(x) for x in c.leaf_names()))
            pages.append((_ks_splits(run, tree.leaf_names(), data, own, tree), stem + "_splits"))
        elif own:                               # no tree could be built
            rows = [(run.label(g), v, WITHIN) for g, v in own.items()]
            pages.append((_ks_page(rows), stem + "_splits"))
    elif data or own:
        rows = [(f"{run.label(a)} – {run.label(b)}", v, BETWEEN) for (a, b), v in data.items()]
        rows += [(run.label(g), v, WITHIN) for g, v in own.items()]
        pages.append((_ks_page(rows), stem))
    for old in (stem + ".pdf", stem + ".png", stem + "_splits.png"):   # of an earlier run
        if os.path.exists(old):
            os.remove(old)
    if not pages:
        return
    with PdfPages(stem + ".pdf") as pdf:
        for fig, path in pages:
            pdf.savefig(fig)
            fig.savefig(path + ".png", dpi=300)
            plt.close(fig)


# ------------------------------------------------------------------ identity

def identity_figure(run: Run, stem: str, ref: str, others: list) -> None:
    """Nucleotide identity of each genome to the reference, in windows along the
    reference chromosomes."""
    from .identity import MIN_ALIGNED_SHARE
    _style()
    seqs = [s for s in run.sizes(ref)]
    tracks = {}
    used = set()
    for g in others:
        p = os.path.join(run.dir, "identity", f"{ref}.vs.{g}.windows.tsv")
        if not os.path.exists(p):
            continue
        rows = defaultdict(list)
        with open(p) as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                start, end, aligned = int(f[1]), int(f[2]), int(f[3])
                ok = aligned >= MIN_ALIGNED_SHARE * (end - start)
                rows[f[0]].append(((start + end) / 2, float(f[7]) * 100 if ok else np.nan))
                if ok:
                    used.add(f[0])
        tracks[g] = rows
    seqs = [s for s in seqs if s in used]
    if not seqs:
        return
    off, x = {}, 0
    for s in seqs:
        off[s] = x
        x += run.sizes(ref)[s]
    fig = plt.figure(figsize=(WIDTH_MM * MM, 62 * MM))
    key_w = (max(len(run.label(g)) for g in tracks) * 1.2 + 4) / WIDTH_MM    # 6.5 pt labels
    ax = fig.add_axes([0.07, 0.17, 0.93 - key_w - 0.07, 0.70])
    cols = palette(len(tracks))
    for (g, rows), col in zip(tracks.items(), cols):
        for s in seqs:
            pts = sorted(rows.get(s, []))
            if pts:
                ax.plot([off[s] + p[0] for p in pts], [p[1] for p in pts], color=col, lw=0.7)
    ymin, ymax = ax.get_ylim()
    labels = short_names(seqs)
    for s in seqs:
        if off[s] > 0:
            ax.axvline(off[s], color="#D0D0D0", lw=0.4, zorder=0)
    ax.set_xticks([off[s] + run.sizes(ref)[s] / 2 for s in seqs])
    ax.set_xticklabels([labels[s] for s in seqs], fontsize=6)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(0, x)
    ax.set_xlabel(f"{run.label(ref)} chromosomes")
    ax.set_ylabel("nucleotide identity (%)")
    bar_bp = _nice(0.12 * x)
    unit = ("Mb", 1e6) if bar_bp >= 1e6 else ("kb", 1e3)
    across = ax.get_xaxis_transform()                    # x in bp, y in axes fractions
    ax.plot([0, bar_bp], [1.06, 1.06], color=DARK, lw=0.8, transform=across, clip_on=False)
    ax.text(bar_bp * 1.05, 1.06, f"{bar_bp / unit[1]:g} {unit[0]}", transform=across,
            ha="left", va="center", fontsize=6, clip_on=False)
    for i, (g, col) in enumerate(zip(tracks, cols)):
        fig.text(0.945 - key_w, 0.87 - i * 0.065, run.label(g), color=col, fontsize=6.5, va="top")
    _save(fig, stem)
