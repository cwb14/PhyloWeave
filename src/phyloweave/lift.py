"""Protein liftover: run miniprot and read its alignments.

One reference proteome is aligned to every genome with miniprot. Each alignment (a "model")
gives a gene position, an in-frame coding sequence and, per reference residue, the residue
the genome encodes there. Coordinates in this module are 0-based half-open (BED-like);
miniprot's GFF is 1-based closed and is converted on read.
"""
from __future__ import annotations

import gzip
import os
import re
import subprocess
from dataclasses import dataclass

from .util import log, run_cmd, which_or_die

# miniprot settings, each with its reason (see docs/methods.md).
MINIPROT_OUTS = 0.95   # keep alignments scoring >= 95% of the protein's best: near-equal copies
                       # (homeologs, recent duplicates) are reported, diverged paralogs are not
MINIPROT_OUTC = 0.5    # at least half of the protein must align: drops fragments and domain hits
MINIPROT_OUTN = 5      # report up to 5 loci per protein: one more than synteny.MAX_COPIES, so a
                       # protein at the limit is known to be multi-copy and is left out whole

_INTRON_SKIP = re.compile(r"~\d+~")
_STOPS = {"TAA", "TAG", "TGA"}


@dataclass(slots=True)
class Model:
    """One protein-to-genome alignment."""
    seq: str
    start: int
    end: int
    strand: str
    protein: str
    plen: int
    pstart: int
    pend: int
    score: int
    identity: float
    frameshifts: int
    stops: int
    rank: int             # miniprot's rank of this alignment among the protein's hits (1 = best)
    exons: tuple          # ((start, end), ...) coding intervals, sorted
    cds: str              # in-frame codons; frameshift bases and stop codons removed
    ref: bytes            # residue encoded at each reference position, b"-" where none

    @property
    def cds_len(self) -> int:
        return sum(e - s for s, e in self.exons)


def open_text(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def run_miniprot(genome: str, proteins: str, out_gff: str, threads: int,
                 outn: int = MINIPROT_OUTN, outs: float = MINIPROT_OUTS,
                 chain: float | None = None, verbose: bool = False) -> None:
    """Align proteins to one genome. Writes out_gff atomically; skips if it exists.
    chain is miniprot's -p (its own default when None); with it, no more candidate places are
    aligned than are reported."""
    if os.path.exists(out_gff) and os.path.getsize(out_gff) > 0:
        log(f"  {os.path.basename(out_gff)} exists, reusing", verbose)
        return
    exe = which_or_die("miniprot")
    # -I: intron size limit scaled to genome size (3.6*sqrt(genome length)), miniprot's own
    #     recommendation for non-human genomes; the fixed 200 kb default lets alignments
    #     chain across neighbouring genes in compact genomes.
    cmd = [exe, "-I", "--gff", "--aln", "-t", str(threads),
           f"--outn={outn}", f"--outs={outs}", f"--outc={MINIPROT_OUTC}"]
    if chain is not None:
        cmd += ["-p", str(chain), "-N", str(outn)]
    cmd += [genome, proteins]
    tmp = out_gff + ".tmp"
    with open(tmp, "w") as out:
        run_cmd(cmd, stdout=out, verbose=verbose)
    os.replace(tmp, out_gff)


def _parse_alignment(atn: str, ata: str, aqa: str, pstart: int, plen: int):
    """Codons and per-reference-residue calls from miniprot's --aln lines.

    The three lines are column-aligned. In ##ATA a residue letter sits on the first base
    of its codon and '.' on the other two; intron columns are blank; '-' marks a deletion
    in the genome. '!' is a frameshift base that uses up no reference residue; '$' is one
    (a one- or two-base stand-in for a codon) that does, and ##AQA shows that residue under
    it. ##AQA carries the reference residue on the same column ('-' for an insertion in
    the genome).
    """
    atn = _INTRON_SKIP.sub(lambda m: "~" * len(m.group(0)), atn)
    n = min(len(atn), len(ata), len(aqa))
    codons = []
    ref = bytearray(b"-" * plen)
    pos = pstart
    i = 0
    while i < n:
        a = ata[i]
        q = aqa[i]
        if a == " " or a == "!" or a == "$" or a == ".":
            if a == "$" and q != "-" and q != " ":     # frameshift standing in for a residue
                pos += 1
            i += 1
            continue
        ref_here = q != "-" and q != " "
        if a == "-":                      # deletion in the genome
            if ref_here:
                pos += 1
            i += 1
            continue
        # a residue (or '*'): gather its three bases, skipping intron columns
        bases = [atn[i]]
        j = i + 1
        while j < n and len(bases) < 3:
            if ata[j] == ".":
                bases.append(atn[j])
            elif ata[j] != " ":
                break
            j += 1
        codon = "".join(bases).upper()
        ok = len(codon) == 3 and codon.isalpha() and codon not in _STOPS and a != "*"
        if ok:
            codons.append(codon)
            if ref_here and pos < plen:
                ref[pos] = ord(a.upper())
        if ref_here:
            pos += 1
        i = j
    return "".join(codons), bytes(ref)


def parse_gff(path: str, min_cov: float = 0.0):
    """Yield a Model per mRNA in a miniprot GFF made with --gff --aln."""
    paf = atn = ata = aqa = None
    cur = None
    exons: list = []

    def finish():
        if cur is None:
            return None
        ex = tuple(sorted(exons))
        if not ex:
            return None
        cur.exons = ex
        return cur

    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                tag = line[:5]
                if tag == "##PAF":
                    done = finish()
                    if done is not None:
                        yield done
                    cur, exons = None, []
                    paf = line.rstrip("\n").split("\t")
                    atn = ata = aqa = None
                elif tag == "##ATN":
                    atn = line.rstrip("\n").split("\t", 1)[1]
                elif tag == "##ATA":
                    ata = line.rstrip("\n").split("\t", 1)[1]
                elif tag == "##AQA":
                    aqa = line.rstrip("\n").split("\t", 1)[1]
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] == "mRNA":
                if paf is None or atn is None or ata is None or aqa is None:
                    raise ValueError(
                        f"{path}: mRNA without alignment lines; the GFF must come from "
                        f"'miniprot --gff --aln'")
                plen, pstart, pend = int(paf[2]), int(paf[3]), int(paf[4])
                if (pend - pstart) / max(plen, 1) < min_cov:
                    cur = None
                    continue
                tags = {t[:2]: t[5:] for t in paf[13:] if len(t) > 5 and t[2] == ":"}
                cds, ref = _parse_alignment(atn, ata, aqa, pstart, plen)
                ident = re.search(r"Identity=([0-9.]+)", f[8])
                rank = re.search(r"Rank=(\d+)", f[8])
                cur = Model(seq=f[0], start=int(f[3]) - 1, end=int(f[4]), strand=f[6],
                            protein=paf[1], plen=plen, pstart=pstart, pend=pend,
                            score=int(float(f[5])),
                            identity=float(ident.group(1)) if ident else 0.0,
                            frameshifts=int(tags.get("fs", 0)), stops=int(tags.get("st", 0)),
                            rank=int(rank.group(1)) if rank else 1,
                            exons=(), cds=cds, ref=ref)
                exons = []
            elif f[2] == "CDS" and cur is not None:
                exons.append((int(f[3]) - 1, int(f[4])))
    done = finish()
    if done is not None:
        yield done


def alignment_key(m: Model) -> tuple:
    """What tells one alignment in a miniprot file from the others."""
    return m.protein, m.seq, m.start, m.end, m.strand


def alignments(path: str, keys) -> dict:
    """The --aln lines (##ATN, ##ATA, ##AQA) of the alignments in a miniprot GFF whose
    alignment_key is in keys. The file is read once and only those lines are kept."""
    out: dict = {}
    if not keys:
        return out
    paf = atn = ata = aqa = None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                tag = line[:5]
                if tag == "##PAF":
                    paf = line.rstrip("\n").split("\t")
                    atn = ata = aqa = None
                elif tag == "##ATN":
                    atn = line.rstrip("\n").split("\t", 1)[1]
                elif tag == "##ATA":
                    ata = line.rstrip("\n").split("\t", 1)[1]
                elif tag == "##AQA":
                    aqa = line.rstrip("\n").split("\t", 1)[1]
                continue
            if "\tmRNA\t" not in line or paf is None or atn is None or ata is None or aqa is None:
                continue
            f = line.split("\t", 7)
            key = (paf[1], f[0], int(f[3]) - 1, int(f[4]), f[6])
            if key in keys:
                out.setdefault(key, (atn, ata, aqa))
    return out


def trim(m: Model, lines: tuple, first: int, last: int) -> Model | None:
    """The alignment limited to its coding parts first..last (places in m.exons, both
    included), read again from its --aln lines. Only whole codons are kept: one that an intron
    at the edge of the kept part cuts in two is left out, and its bases with it. The score is
    scaled by the share of the alignment's identical residues that is kept; identity is
    counted as miniprot counts it (identical residues x 3 / aligned bases). None when no whole
    codon is left. ValueError when the lines do not divide at their introns into the coding
    parts of m."""
    atn, ata, aqa = lines
    atn = _INTRON_SKIP.sub(lambda x: "~" * len(x.group(0)), atn)
    n = min(len(atn), len(ata), len(aqa))

    def intron(c):
        return ata[c] == " " and atn[c] != "-"

    parts, at = [], None                      # column ranges between introns, in protein order
    for c in range(n + 1):
        gap = c == n or intron(c)
        if not gap and at is None:
            at = c
        elif gap and at is not None:
            parts.append((at, c))
            at = None
    k = len(m.exons)
    if len(parts) != k or not 0 <= first <= last < k:
        raise ValueError(f"the alignment lines of {m.protein} at {m.seq}:{m.start}-{m.end} do "
                         f"not divide into its {k} coding parts")
    a, b = (first, last) if m.strand != "-" else (k - 1 - last, k - 1 - first)
    c0, c1 = parts[a][0], parts[b][1]
    if a > 0:                                 # the end of a codon that began before the cut
        while c0 < c1 and (ata[c0] == "." or intron(c0)):
            c0 += 1
    while b < k - 1 and c1 > c0:              # the start of a codon that ends after the cut
        p, dots = c1 - 1, 0
        while p >= c0 and (ata[p] == "." or intron(p)):
            dots += ata[p] == "."
            p -= 1
        if p < c0 or dots >= 2 or not (ata[p].isalpha() or ata[p] == "*"):
            break
        c1 = p
    exons = []
    for q in range(a, b + 1):                 # what is left of each coding part, on the genome
        lo, hi = max(parts[q][0], c0), min(parts[q][1], c1)
        if lo >= hi:
            continue
        s, e = m.exons[q if m.strand != "-" else k - 1 - q]
        head, foot = lo - parts[q][0], parts[q][1] - hi
        exons.append((s + head, e - foot) if m.strand != "-" else (s + foot, e - head))
    if not exons:
        return None
    exons.sort()

    def named(lo, hi):                        # reference residues these columns use up
        return sum(1 for c in range(lo, hi) if aqa[c] != " " and aqa[c] != "-")

    def same(lo, hi):
        return sum(1 for c in range(lo, hi) if ata[c].isalpha() and ata[c].upper() == aqa[c].upper())

    pstart = m.pstart + named(0, c0)
    cds, ref = _parse_alignment(atn[c0:c1], ata[c0:c1], aqa[c0:c1], pstart, m.plen)
    # miniprot prints one codon past the end of the alignment, the stop codon if there is one.
    # It is no aligned base; a frameshift that stands in for a codon ($) counts as three.
    t = len(ata[:n].rstrip(" .")) - 1
    past = b == k - 1 and t >= 0 and aqa[t] == " " and (ata[t].isalpha() or ata[t] == "*")
    bases = (sum(1 for c in range(c0, c1) if not intron(c)) - 3 * past
             + sum(3 - len(x) for x in re.findall(r"\$+", ata[c0:c1])))
    kept, whole = same(c0, c1), same(0, n)
    return Model(seq=m.seq, start=m.start if exons[0][0] == m.exons[0][0] else exons[0][0],
                 end=m.end if exons[-1][1] == m.exons[-1][1] else exons[-1][1],
                 strand=m.strand, protein=m.protein, plen=m.plen, pstart=pstart,
                 pend=min(pstart + named(c0, c1), m.pend),
                 score=int(round(m.score * kept / whole)) if whole else 0,
                 identity=3 * kept / bases if bases > 0 else 0.0,
                 frameshifts=len(re.findall(r"[!$]+", ata[c0:c1])),
                 stops=ata[c0:c1].count("*") - (past and ata[t] == "*"), rank=m.rank,
                 exons=tuple(exons), cds=cds, ref=ref)


_CODON_TABLE = None


def translate(cds: str) -> str:
    """Standard-code translation of an in-frame sequence; unknown codons become X."""
    global _CODON_TABLE
    if _CODON_TABLE is None:
        bases = "TCAG"
        aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
        _CODON_TABLE = {a + b + c: aas[16 * i + 4 * j + k]
                        for i, a in enumerate(bases)
                        for j, b in enumerate(bases)
                        for k, c in enumerate(bases)}
    t = _CODON_TABLE
    return "".join(t.get(cds[i:i + 3], "X") for i in range(0, len(cds) - len(cds) % 3, 3))


def miniprot_version() -> str:
    exe = which_or_die("miniprot")
    return subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.strip()
