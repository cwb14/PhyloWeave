"""Ks and Ka of syntenic gene pairs.

Each pair is aligned as protein, the alignment is threaded back onto the codons, and
KaKs_Calculator estimates Ka and Ks with the Yang & Nielsen (2000) method.
"""
from __future__ import annotations

import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from Bio import Align
from Bio.Align import substitution_matrices

from .lift import translate
from .loci import Genome
from .util import die, which_or_die, write_atomic

MIN_CODONS = 50        # pairs with fewer aligned codons give unstable Ks and are skipped
SATURATED = 2.0        # Ks above this is saturated: not used for the peak, not drawn
MIN_PEAK = 30          # a distribution of fewer pairs is too ragged to name its peak
CHUNK = 400            # pairs per KaKs_Calculator call

_ALIGNER = None


def _aligner():
    """Global protein alignment, BLOSUM62, gap open 10 / extend 0.5 (the EMBOSS needle
    defaults); end gaps are free because lifted gene models can be partial."""
    global _ALIGNER
    if _ALIGNER is None:
        a = Align.PairwiseAligner(mode="global")
        a.substitution_matrix = substitution_matrices.load("BLOSUM62")
        a.open_internal_gap_score = -10.0
        a.extend_internal_gap_score = -0.5
        a.open_end_gap_score = 0.0
        a.extend_end_gap_score = 0.0
        _ALIGNER = a
    return _ALIGNER


def codon_pair(cds_a: str, cds_b: str):
    """Aligned, gap-free codon strings for two in-frame coding sequences, or None."""
    pa, pb = translate(cds_a).replace("*", "X"), translate(cds_b).replace("*", "X")
    if len(pa) < MIN_CODONS or len(pb) < MIN_CODONS:
        return None
    aln = _aligner().align(pa, pb)[0]
    out_a, out_b = [], []
    for (sa, ea), (sb, _) in zip(*aln.aligned):
        for k in range(ea - sa):
            ca = cds_a[3 * (sa + k): 3 * (sa + k) + 3]
            cb = cds_b[3 * (sb + k): 3 * (sb + k) + 3]
            if "N" in ca or "N" in cb:
                continue
            out_a.append(ca)
            out_b.append(cb)
    if len(out_a) < MIN_CODONS:
        return None
    return "".join(out_a), "".join(out_b)


def _run_chunk(args) -> list:
    exe, axt, records = args
    with open(axt, "w") as out:
        for name, sa, sb in records:
            out.write(f"{name}\n{sa}\n{sb}\n\n")
    res = axt + ".kaks"
    p = subprocess.run([exe, "-i", axt, "-o", res, "-m", "YN"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if p.returncode != 0 or not os.path.exists(res):
        die(f"KaKs_Calculator failed on {axt}: {p.stderr[-500:]}")
    rows = []
    with open(res) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            # KaKs_Calculator prints NA for a rate when it counted no substitution of that
            # kind (f[11] synonymous, f[12] nonsynonymous): that is a rate of zero
            ka = "0" if f[2] == "NA" and len(f) > 12 and f[12] in ("NA", "0") else f[2]
            ks = "0" if f[3] == "NA" and len(f) > 12 and f[11] in ("NA", "0") else f[3]
            rows.append((f[0], ka, ks, f[6]))
    os.remove(axt)
    os.remove(res)
    return rows


def _num(x: str):
    try:
        v = float(x)
    except ValueError:
        return None
    return v if v == v else None


def pair_ks(pkl_a: str, pkl_b: str, anchors_tsv: str, out_tsv: str, tmp_dir: str,
            threads: int = 1) -> dict:
    """Ks for every anchor of one genome pair. Writes out_tsv and returns summary numbers."""
    exe = which_or_die("KaKs_Calculator", "Install with: mamba install -c bioconda kakscalculator2")
    ga, gb = Genome.load(pkl_a), Genome.load(pkl_b)
    idx_a = {ga.gene_name(l.idx): l for l in ga.loci}
    idx_b = {gb.gene_name(l.idx): l for l in gb.loci}
    os.makedirs(tmp_dir, exist_ok=True)
    records, meta, skipped = [], {}, 0
    with open(anchors_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            na, nb, prot = f[col["gene_a"]], f[col["gene_b"]], f[col["protein"]]
            ma = ga.models[idx_a[na].models[prot]]
            mb = gb.models[idx_b[nb].models[prot]]
            pair = codon_pair(ma.cds, mb.cds)
            if pair is None:
                skipped += 1
                continue
            key = f"{na}|{nb}"
            meta[key] = (na, nb, f[col["block"]])
            records.append((key, pair[0], pair[1]))
    del ga, gb
    chunks = [(exe, os.path.join(tmp_dir, f"c{k}.axt"), records[i:i + CHUNK])
              for k, i in enumerate(range(0, len(records), CHUNK))]
    rows = []
    with ThreadPoolExecutor(max(1, threads)) as ex:
        for part in ex.map(_run_chunk, chunks):
            rows.extend(part)
    lines = ["gene_a\tgene_b\tblock\tKa\tKs\tKa_Ks\taligned_bp"]
    ks_vals = []
    for key, ka, ks, length in rows:
        na, nb, block = meta[key]
        ka_v, ks_v = _num(ka), _num(ks)
        if ks_v is None or ka_v is None:      # saturated or not estimable
            skipped += 1
            continue
        ratio = f"{ka_v / ks_v:.4f}" if ks_v > 0 else "NA"
        lines.append(f"{na}\t{nb}\t{block}\t{ka_v:.5f}\t{ks_v:.5f}\t{ratio}\t{length}")
        ks_vals.append(ks_v)
    write_atomic(out_tsv, "\n".join(lines) + "\n")
    ks_vals.sort()
    n = len(ks_vals)

    def q(p):
        return round(ks_vals[min(n - 1, int(p * n))], 5) if n else None

    return {"pairs": n, "skipped": skipped, "ks_median": q(0.5), "ks_q25": q(0.25),
            "ks_q75": q(0.75)}


def peak(values) -> float | None:
    """Ks at the highest point of the distribution (Gaussian kernel density, Silverman's
    bandwidth, mirrored at zero). Older duplicates and fast genes form a long right tail that
    pulls the median up and leaves the peak in place. None with fewer than MIN_PEAK pairs."""
    v = np.asarray(values, dtype=float)
    v = v[v <= SATURATED]
    if len(v) < MIN_PEAK:
        return None
    q25, q75 = np.percentile(v, [25, 75])
    width = 0.9 * min(v.std(), (q75 - q25) / 1.34) * len(v) ** -0.2
    if width <= 0:                             # most pairs share one value
        return round(float(np.median(v)), 5)
    step = min(0.001, width / 5)
    n = int(SATURATED / step) + 2
    count = np.bincount((v / step).round().astype(int), minlength=n).astype(float)
    count[0] *= 2                              # pairs at zero are their own mirror image
    half = int(4 * width / step) + 1
    kernel = np.exp(-0.5 * (np.arange(-half, half + 1) * step / width) ** 2)
    padded = np.r_[count[half:0:-1], count, np.zeros(half)] if half < len(count) else count
    density = np.convolve(padded, kernel, mode="valid" if half < len(count) else "same")
    return round(float(density.argmax() * step), 5)


def read_ks(path: str):
    """Yield (gene_a, gene_b, block, Ka, Ks)."""
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield f[0], f[1], int(f[2]), float(f[3]), float(f[4])
