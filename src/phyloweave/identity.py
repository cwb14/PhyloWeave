"""Nucleotide identity along chromosomes (opt-in, --identity).

The two regions of every syntenic block are aligned with minimap2. Alignments are kept
only where they agree with the gene order of the block, so repeats that align elsewhere do
not count. Identity is then summed in windows along the first genome of each pair.

Coordinates: 0-based half-open throughout; PAF coordinates are 0-based half-open as well.
"""
from __future__ import annotations

import bisect
import math
import os
import re
import shutil
import subprocess
from collections import defaultdict


from .util import die, open_maybe_gz, which_or_die, write_atomic

PRESET = "asm20"          # the most permissive minimap2 assembly preset: stricter presets align
                          # only the conserved part and so report a higher identity
QUERY_CHUNK = 1_000_000   # genome B is aligned in 1-Mb pieces so that all threads are used
WINDOWS_PER_GENOME = 500  # window size = genome size / 500, rounded down to 1, 2 or 5 x 10^k
MIN_WINDOW = 10_000       # never below 10 kb
MIN_ALIGNED_SHARE = 0.05  # a window with < 5% of its bases aligned is reported but not plotted
_CS = re.compile(r"(:\d+|\*[a-z]{2}|\+[a-z]+|-[a-z]+)")


class Fasta:
    """Random access to an uncompressed FASTA through a .fai-style index kept in workdir.
    A gzipped genome is unpacked into workdir once."""

    def __init__(self, gid: str, path: str, workdir: str):
        os.makedirs(workdir, exist_ok=True)
        with open(path, "rb") as fh:
            gz = fh.read(2) == b"\x1f\x8b"
        self.path = path
        if gz:
            self.path = os.path.join(workdir, gid + ".fa")
            if not os.path.exists(self.path):
                with open_maybe_gz(path, "rb") as src, open(self.path + ".tmp", "wb") as dst:
                    shutil.copyfileobj(src, dst, 1 << 24)
                os.replace(self.path + ".tmp", self.path)
        fai = os.path.join(workdir, gid + ".fai")
        if not os.path.exists(fai):
            self._build_index(fai)
        self.index = {}
        with open(fai) as fh:
            for line in fh:
                name, length, offset, bases, width = line.rstrip("\n").split("\t")
                self.index[name] = (int(length), int(offset), int(bases), int(width))
        self._fd = os.open(self.path, os.O_RDONLY)

    def _build_index(self, fai: str) -> None:
        rows, name, length, offset, bases, width = [], None, 0, 0, 0, 0
        pos = 0
        with open(self.path, "rb") as fh:
            for line in fh:
                if line.startswith(b">"):
                    if name is not None:
                        rows.append((name, length, offset, bases, width))
                    name = line[1:].split()[0].decode()
                    length, offset, bases, width = 0, pos + len(line), 0, 0
                else:
                    stripped = len(line.rstrip(b"\r\n"))
                    if bases == 0:
                        bases, width = stripped, len(line)
                    length += stripped
                pos += len(line)
        if name is not None:
            rows.append((name, length, offset, bases, width))
        write_atomic(fai, "".join("\t".join(map(str, r)) + "\n" for r in rows))

    def fetch(self, name: str, start: int, end: int) -> bytes:
        length, offset, bases, width = self.index[name]
        start, end = max(0, start), min(length, end)
        if end <= start or bases == 0:
            return b""
        first = offset + (start // bases) * width + start % bases
        last = offset + ((end - 1) // bases) * width + (end - 1) % bases + 1
        # pread: no shared file position, so threads can fetch at the same time
        return os.pread(self._fd, last - first, first).replace(b"\n", b"").replace(b"\r", b"")


def window_size(genome_bp: int) -> int:
    raw = max(genome_bp / WINDOWS_PER_GENOME, MIN_WINDOW)
    k = 10 ** math.floor(math.log10(raw))
    for m in (5, 2, 1):
        if m * k <= raw:
            return int(m * k)
    return int(k)


def _in_corridor(a_mid: int, b_mid: int, xs: list, ys: list) -> bool:
    """True when (a_mid, b_mid) lies between the syntenic genes around it: b_mid must fall
    in the range spanned by the two anchors on each side of a_mid."""
    k = bisect.bisect_left(xs, a_mid)
    lo, hi = max(0, k - 2), min(len(xs), k + 2)
    return min(ys[lo:hi]) <= b_mid <= max(ys[lo:hi])


def _tally(a_start: int, cs: str, win: int, stats: dict, seq: str, pieces=None) -> None:
    """Add one alignment's matches, mismatches and gap events to the windows it crosses.
    With pieces (sorted, disjoint [start, end) on genome A) only bases inside them count."""
    def add_run(lo: int, hi: int) -> None:
        while lo < hi:
            w = lo // win
            step = min(hi - lo, (w + 1) * win - lo)
            stats[(seq, w)][0] += step
            lo += step

    k = 0

    def inside(x: int) -> bool:
        nonlocal k
        if pieces is None:
            return True
        while k < len(pieces) and pieces[k][1] <= x:
            k += 1
        return k < len(pieces) and pieces[k][0] <= x

    pos = a_start
    for op in _CS.findall(cs):
        c = op[0]
        if c == ":":
            n = int(op[1:])
            if pieces is None:
                add_run(pos, pos + n)
            else:
                while k < len(pieces) and pieces[k][1] <= pos:
                    k += 1
                j = k
                while j < len(pieces) and pieces[j][0] < pos + n:
                    add_run(max(pos, pieces[j][0]), min(pos + n, pieces[j][1]))
                    j += 1
            pos += n
        elif c == "*":
            if inside(pos):
                stats[(seq, pos // win)][1] += 1
            pos += 1
        elif c == "-":                     # bases present in A only
            if inside(pos):
                stats[(seq, pos // win)][2] += 1
            pos += len(op) - 1
        else:                              # insertion: bases present in B only
            if inside(pos):
                stats[(seq, pos // win)][2] += 1


def _uncovered(done: list, a0: int, a1: int) -> list:
    """Parts of [a0, a1) not in done, a sorted list of disjoint [start, end) intervals."""
    out, x = [], a0
    i = bisect.bisect_left(done, (a0,))
    if i and done[i - 1][1] > a0:
        i -= 1
    while i < len(done) and done[i][0] < a1:
        s, e = done[i]
        if s > x:
            out.append((x, s))
        x = max(x, e)
        i += 1
    if x < a1:
        out.append((x, a1))
    return out


def _cover(done: list, a0: int, a1: int) -> None:
    """Add [a0, a1) to done, keeping it sorted and disjoint."""
    i = bisect.bisect_left(done, (a0,))
    if i and done[i - 1][1] >= a0:
        i -= 1
    j = i
    while j < len(done) and done[j][0] <= a1:
        a0, a1 = min(a0, done[j][0]), max(a1, done[j][1])
        j += 1
    done[i:j] = [(a0, a1)]


def _merge(intervals: list) -> list:
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def _write_regions(fa: Fasta, regions: dict, path: str, chunk: int = 0) -> int:
    """Write merged regions as FASTA records named '<seq>|<start>'; with chunk > 0 a region
    is cut into records of that size (so the aligner can work on them in parallel)."""
    total = 0
    with open(path, "wb") as out:
        for seq, ivs in regions.items():
            for s, e in _merge(ivs):
                step = chunk or (e - s)
                for x in range(s, e, step):
                    y = min(e, x + step)
                    out.write(f">{seq}|{x}\n".encode() + fa.fetch(seq, x, y) + b"\n")
                    total += y - x
    return total


def pair_identity(fa_a: Fasta, fa_b: Fasta, blocks_tsv: str, anchors_tsv: str, genes_a: dict,
                  genes_b: dict, out_tsv: str, tmp: str, threads: int) -> dict:
    """Windowed identity of genome A against genome B over their syntenic blocks."""
    exe = which_or_die("minimap2", "Install with: mamba install -c bioconda minimap2")
    os.makedirs(tmp, exist_ok=True)
    corridor = defaultdict(list)
    with open(anchors_tsv) as fh:
        fh.readline()
        for line in fh:
            f = line.split("\t")
            corridor[int(f[2])].append((genes_a[f[0]][1], genes_b[f[1]][1]))
    blocks = defaultdict(list)                        # (seq_a, seq_b) -> [(a0, a1, b0, b1, xs, ys)]
    reg_a, reg_b = defaultdict(list), defaultdict(list)
    with open(blocks_tsv) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            bid, sa, a0, a1, sb, b0, b1 = int(f[0]), f[1], int(f[2]), int(f[3]), f[4], int(f[5]), int(f[6])
            pts = sorted(corridor[bid])
            if not pts:
                continue
            blocks[(sa, sb)].append((a0, a1, b0, b1, [p[0] for p in pts], [p[1] for p in pts]))
            reg_a[sa].append((a0, a1))
            reg_b[sb].append((b0, b1))
    genome_bp = sum(v[0] for v in fa_a.index.values())
    win = window_size(genome_bp)
    if not blocks:
        write_atomic(out_tsv, "seq\tstart\tend\taligned_bp\tmatches\tmismatches\tgaps\tidentity\n")
        return {"identity": None, "aligned_bp": 0, "aligned_share": 0.0, "window": win}
    ta, tb, paf = os.path.join(tmp, "a.fa"), os.path.join(tmp, "b.fa"), os.path.join(tmp, "aln.paf")
    span_a = _write_regions(fa_a, reg_a, ta)
    _write_regions(fa_b, reg_b, tb, chunk=QUERY_CHUNK)
    with open(paf, "w") as out:
        p = subprocess.run([exe, "-x", PRESET, "-c", "--cs", "--secondary=no", "-t", str(threads),
                            ta, tb], stdout=out, stderr=subprocess.PIPE, text=True)
    if p.returncode != 0:
        die(f"minimap2 failed: {p.stderr[-500:]}")

    # pass 1: keep alignments that follow the gene order of a block; longest first. An
    # alignment at least half covered by longer ones on genome A is dropped; of the others
    # only the part not yet covered is counted, so every base of genome A counts once
    cand = []
    with open(paf) as fh:
        for n, line in enumerate(fh):
            f = line.split("\t", 12)
            sb, ob = f[0].rsplit("|", 1)
            sa, oa = f[5].rsplit("|", 1)
            a0, a1 = int(oa) + int(f[7]), int(oa) + int(f[8])
            b0, b1 = int(ob) + int(f[2]), int(ob) + int(f[3])
            am, bm = (a0 + a1) // 2, (b0 + b1) // 2
            for x0, x1, y0, y1, xs, ys in blocks.get((sa, sb), ()):
                if x0 <= am < x1 and y0 <= bm < y1 and _in_corridor(am, bm, xs, ys):
                    cand.append((a1 - a0, n, sa, a0, a1))
                    break
    cand.sort(reverse=True)
    covered, keep = {}, {}
    for _, n, sa, a0, a1 in cand:
        done = covered.setdefault(sa, [])
        free = _uncovered(done, a0, a1)
        if 2 * sum(e - b for b, e in free) <= a1 - a0:
            continue
        keep[n] = (sa, a0, None if free == [(a0, a1)] else free)
        _cover(done, a0, a1)
    # pass 2: tally the kept alignments
    stats = defaultdict(lambda: [0, 0, 0])            # (seq, window) -> matches, mismatches, gaps
    with open(paf) as fh:
        for n, line in enumerate(fh):
            if n in keep:
                cs = next((t[5:] for t in line.rstrip("\n").split("\t")[12:]
                           if t.startswith("cs:Z:")), "")
                _tally(keep[n][1], cs, win, stats, keep[n][0], keep[n][2])
    rows = ["seq\tstart\tend\taligned_bp\tmatches\tmismatches\tgaps\tidentity"]
    tot = [0, 0, 0]
    order = {s: i for i, s in enumerate(fa_a.index)}
    for (seq, w), (m, x, g) in sorted(stats.items(), key=lambda kv: (order[kv[0][0]], kv[0][1])):
        end = min((w + 1) * win, fa_a.index[seq][0])
        ident = m / (m + x + g) if m + x + g else float("nan")
        rows.append(f"{seq}\t{w * win}\t{end}\t{m + x}\t{m}\t{x}\t{g}\t{ident:.5f}")
        tot = [tot[0] + m, tot[1] + x, tot[2] + g]
    write_atomic(out_tsv, "\n".join(rows) + "\n")
    shutil.rmtree(tmp, ignore_errors=True)
    total = sum(tot)
    return {"identity": round(tot[0] / total, 5) if total else None,
            "aligned_bp": tot[0] + tot[1],
            "aligned_share": round((tot[0] + tot[1]) / span_a, 4) if span_a else 0.0,
            "window": win}
