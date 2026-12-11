"""Match every chromosome to a chromosome of the reference genome (the first genome given),
and write copies of the genomes whose chromosomes are named, oriented and ordered like it.

Coordinates: BED and block tables are 0-based, half-open. In a reversed sequence of length L,
the base at 0-based position p of the original sits at position L - 1 - p.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
from collections import Counter, defaultdict
from statistics import median

from .util import MIN_SEQ_SHARE, open_maybe_gz, write_atomic

MAJORITY = 0.5      # a sequence is reversed when most of its syntenic bases run the other way
WRAP = 80           # line width of the sequences that are rewritten
GZIP_LEVEL = 1      # fastest; a 4-Gb genome is otherwise minutes of compression for 3% less space
COLUMNS = ("genome", "sequence", "length_bp", "standard_name", "reversed", "reference_sequence",
           "syntenic_genes", "match_share", "opposite_share")
_COMPLEMENT = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def revcomp(seq: str) -> str:
    """Reverse complement; keeps case (soft-masking) and ambiguity codes."""
    return seq.translate(_COMPLEMENT)[::-1]


def _suffix(k: int) -> str:
    """a, b, ..., z, aa, ab, ..."""
    out = ""
    k += 1
    while k:
        k, r = divmod(k - 1, 26)
        out = chr(97 + r) + out
    return out


def _sizes(outdir: str, gid: str) -> list:
    with open(os.path.join(outdir, "work", "genes", gid + ".sizes.tsv")) as fh:
        return [(f[0], int(f[1])) for f in (line.rstrip("\n").split("\t") for line in fh)]


def _genes(outdir: str, gid: str) -> dict:
    """gene -> (sequence, midpoint)"""
    out = {}
    with open(os.path.join(outdir, "genes", gid + ".bed")) as fh:
        for line in fh:
            f = line.split("\t")
            out[f[3]] = (f[0], (int(f[1]) + int(f[2])) // 2)
    return out


def match_genome(ref_seqs: list, ref_genes: dict, seqs: list, genes: dict, anchors, blocks) -> list:
    """Rows (dicts, COLUMNS without 'genome') for one genome, in standardized order.

    anchors: (reference gene, gene) pairs; blocks: (reference sequence, sequence, start, end,
    orientation) with start/end on this genome's sequence.
    """
    ref_rank = {name: i for i, (name, _) in enumerate(ref_seqs)}
    count = defaultdict(Counter)            # sequence -> reference sequence -> gene pairs
    ref_pos = defaultdict(list)             # (sequence, reference sequence) -> reference positions
    for ga, gb in anchors:
        (r, mid), s = ref_genes[ga], genes[gb][0]
        count[s][r] += 1
        ref_pos[(s, r)].append(mid)
    strand_bp = defaultdict(lambda: [0, 0])  # (sequence, reference sequence) -> [same, opposite]
    for r, s, start, end, orient in blocks:
        strand_bp[(s, r)][orient == "-"] += end - start
    total = {s: sum(c.values()) for s, c in count.items()}
    genome_total = sum(total.values())

    rows, groups = {}, defaultdict(list)
    for s, length in seqs:
        row = {"sequence": s, "length_bp": length, "standard_name": s, "reversed": "no",
               "reference_sequence": "NA", "syntenic_genes": total.get(s, 0),
               "match_share": "NA", "opposite_share": "NA", "placed": False}
        if total.get(s):
            best = min(count[s], key=lambda r: (-count[s][r], ref_rank[r]))
            same, opposite = strand_bp[(s, best)]
            row["reference_sequence"] = best
            row["match_share"] = round(count[s][best] / total[s], 4)
            row["opposite_share"] = round(opposite / max(1, same + opposite), 4)
            if total[s] >= MIN_SEQ_SHARE * genome_total:       # a chromosome, not a stray scaffold
                if opposite > MAJORITY * (same + opposite):
                    row["reversed"] = "yes"
                groups[best].append(s)
        rows[s] = row

    placed = []                             # standardized order: reference order, then the rest
    for r in sorted(groups, key=lambda name: ref_rank[name]):
        members = sorted(groups[r], key=lambda s: median(ref_pos[(s, r)]))
        for k, s in enumerate(members):
            rows[s]["standard_name"] = r if len(members) == 1 else f"{r}_{_suffix(k)}"
            rows[s]["placed"] = True
            placed.append(s)
    taken = {rows[s]["standard_name"] for s in placed}
    rest = [s for s, _ in seqs if s not in set(placed)]
    for s in rest:                          # an unplaced sequence that would share a new name
        if s in taken:
            rows[s]["standard_name"] = s + "_unmatched"
    return [rows[s] for s in placed + rest]


def table(outdir: str, ids: list) -> list:
    """Rows (dicts with COLUMNS) for every sequence of every genome of a run directory."""
    ref = ids[0]
    ref_seqs, ref_genes = _sizes(outdir, ref), _genes(outdir, ref)
    out = [{"genome": ref, "sequence": s, "length_bp": n, "standard_name": s, "reversed": "no",
            "reference_sequence": s, "syntenic_genes": "NA", "match_share": "NA",
            "opposite_share": "NA", "placed": False} for s, n in ref_seqs]
    for gid in ids[1:]:
        base = os.path.join(outdir, "synteny", f"{ref}.vs.{gid}")
        anchors, blocks = [], []
        with open(base + ".anchors.tsv") as fh:
            fh.readline()
            for line in fh:
                f = line.split("\t")
                anchors.append((f[0], f[1]))
        with open(base + ".blocks.tsv") as fh:
            fh.readline()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                blocks.append((f[1], f[4], int(f[5]), int(f[6]), f[7]))
        for row in match_genome(ref_seqs, ref_genes, _sizes(outdir, gid), _genes(outdir, gid),
                                anchors, blocks):
            out.append({"genome": gid, **row})
    return out


def write_table(path: str, rows: list) -> None:
    write_atomic(path, "\t".join(COLUMNS) + "\n"
                 + "".join("\t".join(str(r[c]) for c in COLUMNS) + "\n" for r in rows))


def write_genome(args) -> str:
    """Write the standardized copy of one genome: matched chromosomes first, in reference
    order, then every other sequence as it was. Streams the input and holds one chromosome
    in memory at a time. Returns the output path."""
    fasta, out_path, rows, tmp, key_path = args
    plan = {r["sequence"]: (r["standard_name"], r["reversed"] == "yes") for r in rows}
    first = [r["sequence"] for r in rows if r["placed"]]
    key = hashlib.blake2b(json.dumps([os.path.abspath(fasta), os.path.getsize(fasta),
                                      sorted(plan.items()), first]).encode(),
                          digest_size=16).hexdigest()
    if os.path.exists(out_path) and os.path.exists(key_path) \
            and open(key_path).read().strip() == key:
        return out_path
    os.makedirs(os.path.dirname(key_path), exist_ok=True)
    if out_path.endswith(".gz"):
        def opener(p):
            return gzip.open(p, "wt", compresslevel=GZIP_LEVEL)
    else:
        def opener(p):
            return open(p, "w")
    if not first and all(new == old for old, (new, _) in plan.items()):     # the reference
        with open_maybe_gz(fasta) as src, opener(out_path + ".tmp") as out:
            shutil.copyfileobj(src, out, 1 << 22)
    else:
        shutil.rmtree(tmp, ignore_errors=True)
        os.makedirs(tmp)
        slot = {s: os.path.join(tmp, f"{i}.fa") for i, s in enumerate(first)}
        rest_path = os.path.join(tmp, "rest.fa")

        def flush(name, chunks):
            new, rev = plan[name]
            seq = "".join(chunks)
            if rev:
                seq = revcomp(seq)
            with open(slot[name], "w") as fh:
                fh.write(f">{new} original={name} reversed={'yes' if rev else 'no'}\n")
                for i in range(0, len(seq), WRAP):
                    fh.write(seq[i:i + WRAP] + "\n")

        name, chunks = None, []
        with open_maybe_gz(fasta) as src, open(rest_path, "w") as rest:
            for line in src:
                if line.startswith(">"):
                    if name in slot:
                        flush(name, chunks)
                    name, chunks = line[1:].split()[0], []
                    if name not in slot:
                        new = plan[name][0]
                        rest.write(line if new == name else f">{new} original={name} reversed=no\n")
                elif name in slot:
                    chunks.append(line.strip())
                else:
                    rest.write(line if line.endswith("\n") else line + "\n")
            if name in slot:
                flush(name, chunks)
        with opener(out_path + ".tmp") as out:
            for p in [slot[s] for s in first] + [rest_path]:
                with open(p) as fh:
                    shutil.copyfileobj(fh, out, 1 << 22)
        shutil.rmtree(tmp, ignore_errors=True)
    os.replace(out_path + ".tmp", out_path)
    write_atomic(key_path, key + "\n")
    return out_path
