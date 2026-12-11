"""A small tree type: read and write Newick, root, ladderize, compare branches."""
from __future__ import annotations

import re


class Node:
    __slots__ = ("name", "length", "support", "children", "parent", "note")

    def __init__(self, name: str = "", length=None, support=None):
        self.name = name
        self.length = length
        self.support = support
        self.children: list = []
        self.parent: "Node | None" = None
        self.note = ""          # raw internal label when it is not a plain number

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def walk(self):
        """All nodes, parents before children."""
        stack = [self]
        while stack:
            n = stack.pop()
            yield n
            stack.extend(reversed(n.children))

    def leaves(self) -> list:
        return [n for n in self.walk() if n.is_leaf]

    def leaf_names(self) -> list:
        return [n.name for n in self.leaves()]


def parse(text: str) -> Node:
    """Parse one Newick tree. Internal labels that are numbers become branch support;
    other internal labels (for example ASTRAL's quoted annotations) are kept in .note."""
    text = text.strip()
    root = cur = Node()
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c == "(":
            child = Node()
            child.parent = cur
            cur.children.append(child)
            cur = child
            i += 1
        elif c == ",":
            sib = Node()
            sib.parent = cur.parent
            cur.parent.children.append(sib)
            cur = sib
            i += 1
        elif c == ")":
            cur = cur.parent
            i += 1
        elif c == ";":
            break
        elif c == ":":
            j = i + 1
            while j < n and text[j] not in ",();[":
                j += 1
            cur.length = float(text[i + 1:j])
            i = j
        elif c == "[":
            j = text.index("]", i)
            cur.note = text[i + 1:j]
            i = j + 1
        elif c == "'":
            j = text.index("'", i + 1)
            _label(cur, text[i + 1:j])
            i = j + 1
        elif c.isspace():
            i += 1
        else:
            j = i
            while j < n and text[j] not in ",():;[":
                j += 1
            _label(cur, text[i:j].strip())
            i = j
    return root


def read_file(path: str) -> Node:
    """The tree in a Newick file, or the first tree of a NEXUS file (such as the
    *.timetree.nex of IQ-TREE's dating, whose branch lengths are times)."""
    with open(path) as fh:
        text = fh.read()
    if text.lstrip().upper().startswith("#NEXUS"):
        m = re.search(r"^\s*tree\s[^=]*=\s*(?:\[&[RU]\]\s*)?([^;]*;)", text, re.I | re.M)
        if m is None:
            raise ValueError("no tree in the NEXUS file")
        text = m.group(1)
    return parse(text)


def tip_depths(root: Node) -> dict:
    """Sum of branch lengths from the root to every tip."""
    depth, out = {}, {}
    for n in root.walk():
        depth[id(n)] = (depth[id(n.parent)] if n.parent is not None else 0.0) + (n.length or 0.0)
        if n.is_leaf:
            out[n.name] = depth[id(n)]
    return out


SAME_AGE = 0.01        # tips of a dated tree end within 1% of its depth of one another
_DATE = re.compile(r'(?<![A-Za-z_])date="?(-?[\d.eE+-]+)"?')
_CI = re.compile(r'CI_date="?\{(-?[\d.eE+-]+),\s*(-?[\d.eE+-]+)\}"?')


def ages(root: Node) -> dict:
    """For every node of a dated tree, id(node) -> (age, interval low, interval high). Ages
    count back from the tips, in the unit of the branch lengths: they are the dates IQ-TREE's
    dating writes on the nodes, or else are measured along the branches. The interval is the
    one it writes with --date-ci (CI_date), or None, None."""
    nodes = list(root.walk())
    depth = {}
    for n in nodes:
        depth[id(n)] = (depth[id(n.parent)] if n.parent is not None else 0.0) + (n.length or 0.0)
    tips = [depth[id(n)] for n in nodes if n.is_leaf]
    if max(tips) <= 0 or max(tips) - min(tips) > SAME_AGE * max(tips):
        raise ValueError("the tips are not all at the same age")
    date = {id(n): float(m.group(1)) for n in nodes if (m := _DATE.search(n.note or ""))}
    now = max(date[id(n)] for n in nodes if n.is_leaf) if len(date) == len(nodes) else None
    out = {}
    for n in nodes:
        if n.is_leaf:
            out[id(n)] = (0.0, None, None)
            continue
        age = max(tips) - depth[id(n)] if now is None else now - date[id(n)]
        ci = _CI.search(n.note or "")
        if ci is None or id(n) not in date:
            out[id(n)] = (age, None, None)
        else:           # the interval is in dates; ages run the other way
            first, last = float(ci.group(1)), float(ci.group(2))
            out[id(n)] = (age, age - (last - date[id(n)]), age + (date[id(n)] - first))
    return out


def mrca(root: Node, names) -> Node:
    """The smallest clade that holds all the named tips."""
    return _mrca(root, set(names))[0]


def _label(node: Node, label: str) -> None:
    if node.children:
        try:
            node.support = float(label)
        except ValueError:
            node.note = label
    else:
        node.name = label


def write(root: Node, digits: int = 6, support_digits: int = 3) -> str:
    def fmt(n: Node) -> str:
        if n.children:
            s = "(" + ",".join(fmt(c) for c in n.children) + ")"
            if n.support is not None and n.parent is not None:
                s += f"{n.support:.{support_digits}f}".rstrip("0").rstrip(".")
        else:
            s = n.name
        if n.length is not None and n.parent is not None:
            s += f":{n.length:.{digits}f}"
        return s
    return fmt(root) + ";"


def reroot(root: Node, x: Node, dist_from_x=None) -> Node:
    """New root on the branch above x, dist_from_x away from x (default: the middle)."""
    if x.parent is None:
        return root
    full = x.length or 0.0
    here = full / 2 if dist_from_x is None else min(max(dist_from_x, 0.0), full)
    new_root = Node()
    carry_len, carry_sup = (full - here if x.length is not None else None), x.support
    cur = x.parent
    cur.children.remove(x)
    x.parent = new_root
    x.length = here if x.length is not None else None
    new_root.children.append(x)
    above = new_root
    while cur is not None:
        nxt, nxt_len, nxt_sup = cur.parent, cur.length, cur.support
        if nxt is not None:
            nxt.children.remove(cur)
        cur.parent = above
        above.children.append(cur)
        cur.length, cur.support = carry_len, carry_sup
        above, cur, carry_len, carry_sup = cur, nxt, nxt_len, nxt_sup
    old = above                              # the former root
    if len(old.children) == 1 and old.parent is not None:
        only = old.children[0]
        if only.length is not None or old.length is not None:
            only.length = (only.length or 0.0) + (old.length or 0.0)
        if only.support is None:
            only.support = old.support
        only.parent = old.parent
        old.parent.children[old.parent.children.index(old)] = only
    return new_root


def _mrca(root: Node, names: set):
    """Smallest clade holding all names, and whether it holds nothing else."""
    best, exact = None, False
    counts = {}
    for n in reversed(list(root.walk())):
        if n.is_leaf:
            counts[id(n)] = (1 if n.name in names else 0, 1)
        else:
            a = sum(counts[id(c)][0] for c in n.children)
            b = sum(counts[id(c)][1] for c in n.children)
            counts[id(n)] = (a, b)
        if best is None and counts[id(n)][0] == len(names):
            best, exact = n, counts[id(n)][1] == len(names)
    return best, exact


def root_on_outgroup(root: Node, outgroup: list) -> tuple:
    """Root on the branch separating the outgroup. Returns (root, monophyletic)."""
    all_names = set(root.leaf_names())
    og = set(outgroup) & all_names
    if not og or og == all_names:
        return root, False
    node, exact = _mrca(root, og)
    if exact and node.parent is not None:
        return reroot(root, node), True
    node, exact = _mrca(root, all_names - og)     # current root may sit inside the outgroup
    if exact and node.parent is not None:
        return reroot(root, node), True
    name = next(g for g in outgroup if g in og)         # not one group: the first one given
    return reroot(root, next(n for n in root.leaves() if n.name == name)), False


def midpoint_root(root: Node) -> Node:
    """Root halfway along the longest leaf-to-leaf path."""
    if len(root.leaves()) < 2:
        return root

    def hang_from(r: Node, leaf: Node):
        """Re-root at the inner end of leaf's branch; return (root, farthest other leaf,
        its distance from leaf)."""
        r = reroot(r, leaf, dist_from_x=leaf.length or 0.0)
        depth = {id(r): 0.0}
        best, best_d = None, -1.0
        for n in r.walk():
            if n.parent is not None:
                depth[id(n)] = depth[id(n.parent)] + (n.length or 0.0)
            if n.is_leaf and n is not leaf and depth[id(n)] > best_d:
                best, best_d = n, depth[id(n)]
        return r, best, best_d + (leaf.length or 0.0)

    root, a, _ = hang_from(root, root.leaves()[0])
    root, b, total = hang_from(root, a)
    half, walked, n = total / 2, 0.0, b
    while n.parent is not None:
        length = n.length or 0.0
        if walked + length >= half:
            return reroot(root, n, dist_from_x=half - walked)
        walked += length
        n = n.parent
    return reroot(root, a, dist_from_x=half)      # the midpoint lies on a's own branch


def ladderize(root: Node) -> None:
    size = {}
    for n in reversed(list(root.walk())):
        size[id(n)] = 1 if n.is_leaf else sum(size[id(c)] for c in n.children)
    for n in root.walk():
        n.children.sort(key=lambda c: (size[id(c)], min(c.leaf_names())))


def splits(root: Node) -> dict:
    """{bipartition: node} for internal branches. A bipartition is the side of the
    branch that does not contain the alphabetically first leaf."""
    all_names = frozenset(root.leaf_names())
    anchor = min(all_names)
    under, out = {}, {}
    for n in reversed(list(root.walk())):
        under[id(n)] = (frozenset([n.name]) if n.is_leaf
                        else frozenset().union(*(under[id(c)] for c in n.children)))
        if n.is_leaf or n.parent is None:
            continue
        side = under[id(n)]
        if anchor in side:
            side = all_names - side
        if 1 < len(side) < len(all_names) - 1:
            out.setdefault(side, n)
    return out
