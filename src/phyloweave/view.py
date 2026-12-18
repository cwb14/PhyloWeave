"""The microsynteny viewer: one HTML file that holds a finished run.

The file is self-contained. It carries the genes, the syntenic gene pairs and the species
tree of the run as compressed tables, and the JavaScript in viewer/ that draws them. Nothing
is computed here that the run did not compute: this module only reads a run's tables.

All coordinates are 0-based and half-open, as in the run's tables.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import html
import json
import os
import re
import time

from . import __version__
from .util import die, log, open_maybe_gz, write_atomic

PACK_FORMAT = 1
KIND = {"syntenic": "s", "tandem": "t", "dispersed": "d", "single": "1"}
# the viewer's modules, in the order they are joined into one script
MODULES = ("coords", "metrics", "tree", "run", "regions", "tracks", "figure", "svg", "pdf",
           "viewcode", "app")
TRACK_FORMATS = {".bed": "bed", ".gff": "gff3", ".gff3": "gff3"}
_HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "viewer")
_META = re.compile(r'<script type="application/json" id="pw-meta">(.*?)</script>', re.S)
_CHUNK = re.compile(r'<script type="application/gzip" id="pw:([^"]+)">([^<]*)</script>')


def _rows(path: str):
    with open(path, newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)


def run_genomes(outdir: str) -> list:
    """The genomes of a finished run, in the order they were given."""
    path = os.path.join(outdir, "genomes.tsv")
    if not os.path.exists(path):
        die(f"{outdir} is not a finished PhyloWeave run (no genomes.tsv in it)")
    return [r["genome"] for r in _rows(path)]


def _models(outdir: str, gid: str):
    """(sequences, {gene: (exons, proteins)}) from genes/<gid>.gff3, or from the run's work
    folder for a run made before that file existed; (None, {}) when neither is there."""
    from . import loci
    gff = os.path.join(outdir, "genes", gid + ".gff3")
    if os.path.exists(gff):
        seqs, genes = loci.read_gff3(gff)
        return [[name, n] for name, n in seqs.items()], genes
    pkl = os.path.join(outdir, "work", "genes", gid + ".pkl")
    if os.path.exists(pkl):
        g = loci.Genome.load(pkl)
        genes = {}
        for loc in g.loci:
            lead = g.models[loc.rep]
            rest = sorted((p for p in loc.models if p != lead.protein),
                          key=lambda p: (-g.models[loc.models[p]].score, p))
            genes[g.gene_name(loc.idx)] = (tuple(lead.exons), [lead.protein] + rest)
        return [[name, n] for name, n in g.seqs], genes
    return None, {}


def _genes(outdir: str, gid: str, notes: list) -> tuple:
    """(sequences, columns) of one genome, genes sorted along the genome."""
    own = os.path.join(outdir, "duplicates", gid + ".genes.tsv")
    table = os.path.join(outdir, "genes", gid + ".genes.tsv")
    if not os.path.exists(table):
        die(f"{outdir} has no genes/{gid}.genes.tsv, the genes of {gid}: "
            f"is it the output directory of a finished PhyloWeave run?")
    lead = {r["gene"]: r for r in _rows(os.path.join(outdir, "genes", gid + ".genes.tsv"))}
    rows = list(_rows(own)) if os.path.exists(own) else list(lead.values())
    seqs, models = _models(outdir, gid)
    if seqs is None:
        notes.append(f"{gid}: no gene models found (genes/{gid}.gff3, written from PhyloWeave "
                     f"1.4 on), so its genes are drawn whole and only the best protein of each "
                     f"gene can be searched")
        ends: dict = {}
        for r in rows:
            ends[r["seq"]] = max(ends.get(r["seq"], 0), int(r["end"]))
        seqs = [[name, n] for name, n in ends.items()]
    order = {name: i for i, (name, _) in enumerate(seqs)}
    known = len(seqs)
    for r in rows:
        if r["seq"] not in order:                   # a sequence the gene models do not list
            order[r["seq"]] = len(seqs)
            seqs.append([r["seq"], 0])
        if order[r["seq"]] >= known:                # its length is not known: its last gene's end
            seqs[order[r["seq"]]][1] = max(seqs[order[r["seq"]]][1], int(r["end"]))
    rows.sort(key=lambda r: (order[r["seq"]], int(r["start"]), int(r["end"]), r["gene"]))
    cols = {k: [] for k in ("name", "seq", "start", "end", "prot", "ex")}
    strand, kind = [], []
    for r in rows:
        start = int(r["start"])
        exons, prots = models.get(r["gene"], ((), None))
        if prots is None:
            prots = [lead[r["gene"]]["protein"]] if r["gene"] in lead else []
        cols["name"].append(r["gene"])
        cols["seq"].append(order[r["seq"]])
        cols["start"].append(start)
        cols["end"].append(int(r["end"]))
        cols["prot"].append(",".join(prots))
        cols["ex"].append([x - start for e in exons for x in e] if exons else None)
        strand.append("-" if r["strand"] == "-" else "+")
        kind.append(KIND.get(r.get("kind", ""), "?"))
    cols["strand"], cols["kind"] = "".join(strand), "".join(kind)
    return seqs, cols


def _ks(value) -> int:
    try:
        return max(0, int(round(float(value) * 1000)))
    except (TypeError, ValueError):
        return -1


def _pairs(rows, index_a: dict, index_b: dict, ks: dict | None = None) -> dict:
    out = {"a": [], "b": [], "ks": [], "block": []}
    for r in rows:
        a, b = index_a.get(r["gene_a"]), index_b.get(r["gene_b"])
        if a is None or b is None:
            continue
        out["a"].append(a)
        out["b"].append(b)
        out["ks"].append(_ks(r.get("Ks")) if ks is None else ks.get((r["gene_a"], r["gene_b"]), -1))
        out["block"].append(int(r["block"]))
    return out


def collect(outdir: str, ids: list | None = None, names: dict | None = None) -> dict:
    """Read a finished run: {"meta": ..., "chunks": {name: table}}."""
    names = names or {}
    every = run_genomes(outdir)
    unknown = [g for g in ids or [] if g not in every]
    if unknown:
        die(f"genome '{unknown[0]}' is not in this run (its genomes: {', '.join(every)})")
    ids = [g for g in every if not ids or g in ids]
    notes, chunks, genomes, index = [], {}, [], {}
    for gid in ids:
        seqs, cols = _genes(outdir, gid, notes)
        chunks["genes:" + gid] = cols
        index[gid] = {name: i for i, name in enumerate(cols["name"])}
        genomes.append({"id": gid, "label": names.get(gid) or gid.replace("_", " "),
                        "seqs": seqs, "n": len(cols["name"])})
        own = os.path.join(outdir, "duplicates", gid + ".pairs.tsv")
        if os.path.exists(own):
            chunks["dups:" + gid] = _pairs(_rows(own), index[gid], index[gid])
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            for x, y in ((a, b), (b, a)):           # the file is named in the order of the run
                path = os.path.join(outdir, "synteny", f"{x}.vs.{y}.anchors.tsv")
                if os.path.exists(path):
                    break
            else:
                notes.append(f"{a} and {b}: no table of syntenic gene pairs was found, so no "
                             f"ribbons are drawn between them")
                continue
            ks_path = os.path.join(outdir, "ks", f"{x}.vs.{y}.ks.tsv")
            ks = {}
            if os.path.exists(ks_path):
                ks = {(r["gene_a"], r["gene_b"]): _ks(r["Ks"]) for r in _rows(ks_path)}
            chunks[f"pairs:{x}.vs.{y}"] = _pairs(_rows(path), index[x], index[y], ks)
    tree = os.path.join(outdir, "tree", "species_tree.nwk")
    meta = {"format": PACK_FORMAT, "version": __version__, "genomes": genomes,
            "tree": open(tree).read().strip() if os.path.exists(tree) else "",
            "tracks": [], "notes": notes}
    return {"meta": meta, "chunks": chunks}


def read_track(spec: str, pack: dict) -> dict:
    """A --track GENOME:LABEL=FILE as a chunk; stops on a file that cannot belong to GENOME."""
    m = re.match(r"^([^:=]+):([^=]+)=(.+)$", spec)
    if not m:
        die(f"--track {spec}: expected GENOME:LABEL=FILE, for example Brapa:Transposons=te.gff3")
    gid, label, path = m.groups()
    genome = next((g for g in pack["meta"]["genomes"] if g["id"] == gid), None)
    if genome is None:
        die(f"--track {spec}: genome '{gid}' is not in this viewer "
            f"(its genomes: {', '.join(g['id'] for g in pack['meta']['genomes'])})")
    if not os.path.exists(path):
        die(f"--track {spec}: {path} does not exist")
    base = path[:-3] if path.endswith(".gz") else path
    fmt = TRACK_FORMATS.get(os.path.splitext(base)[1].lower())
    if fmt is None:
        die(f"--track {spec}: {path} is not a .bed, .gff or .gff3 file (plain or .gz)")
    try:
        with open_maybe_gz(path) as fh:
            text = fh.read()
    except (UnicodeDecodeError, EOFError, OSError) as e:
        die(f"--track {spec}: {path} is not a text file that can be read as "
            f"{'BED' if fmt == 'bed' else 'GFF3'} ({type(e).__name__})")
    known = {name for name, _ in genome["seqs"]}
    seen, first_unknown = set(), None
    for line in text.splitlines():
        if line.startswith("##FASTA"):
            break
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        seq = line.split(None, 1)[0]                # BED may be separated by spaces
        seen.add(seq)
        if first_unknown is None and seq not in known:
            first_unknown = seq
    if not seen & known:
        die(f"--track {spec}: none of its sequences is a sequence of {gid}"
            + (f" (the first is '{first_unknown}'; {gid} has "
               f"{', '.join(sorted(known)[:5])}{', ...' if len(known) > 5 else ''})"
               if first_unknown else " (the file holds no features)"))
    if first_unknown:
        log(f"  note: track '{label}' has features on sequences that {gid} does not have "
            f"(such as '{first_unknown}'); they are not drawn")
    return {"genome": gid, "label": label, "format": fmt, "text": text}


def add_tracks(pack: dict, specs) -> None:
    """Store each --track file in the pack, as the text it holds; the page reads it."""
    for i, spec in enumerate(specs):
        chunk = read_track(spec, pack)
        pack["chunks"][f"track:{i}"] = chunk
        pack["meta"]["tracks"].append({"genome": chunk["genome"], "label": chunk["label"],
                                       "chunk": f"track:{i}"})


def _script() -> str:
    """The viewer's modules as one script: import lines dropped, `export` removed."""
    parts = []
    for name in MODULES:
        path = os.path.join(_HERE, name + ".mjs")
        if not os.path.exists(path):
            continue
        with open(path) as fh:
            body = "".join("" if line.startswith("import ") else
                           line[7:] if line.startswith("export ") else line for line in fh)
        if "</script" in body.lower():
            raise ValueError(f"viewer/{name}.mjs holds the text '</script', which would end "
                             f"the script it is embedded in")
        parts.append(f"// ---- {name}\n{body}")
    return "\n".join(parts)


def _page(pack: dict) -> str:
    def asset(name):
        path = os.path.join(_HERE, name)
        return open(path).read() if os.path.exists(path) else ""

    meta = json.dumps(pack["meta"], separators=(",", ":")).replace("<", "\\u003c")
    data = [f'<script type="application/json" id="pw-meta">{meta}</script>']
    for name, obj in pack["chunks"].items():
        raw = gzip.compress(json.dumps(obj, separators=(",", ":")).encode(), 6, mtime=0)
        data.append(f'<script type="application/gzip" id="pw:{name}">'
                    f'{base64.b64encode(raw).decode()}</script>')
    genomes = "<ul id=\"pw-genomes\">" + "".join(
        f"<li><i>{html.escape(g['label'])}</i>: {g['n']:,} genes</li>"
        for g in pack["meta"]["genomes"]) + "</ul>"
    page = asset("shell.html")
    for mark, text in (("/*PW:STYLE*/", asset("viewer.css")), ("<!--PW:GENOMES-->", genomes),
                       ("<!--PW:DATA-->", "\n".join(data)), ("/*PW:SCRIPT*/", _script())):
        if page.count(mark) != 1:
            raise ValueError(f"viewer/shell.html must hold {mark} exactly once")
        page = page.replace(mark, text)
    return page


def read_pack(html_path: str) -> dict:
    """What a viewer file holds, in the shape collect() returns."""
    with open(html_path) as fh:
        page = fh.read()
    meta = _META.search(page)
    if not meta:
        raise ValueError(f"{html_path} is not a PhyloWeave microsynteny file")
    chunks = {name: json.loads(gzip.decompress(base64.b64decode(blob)))
              for name, blob in _CHUNK.findall(page)}
    return {"meta": json.loads(meta.group(1)), "chunks": chunks}


def _labels_in(html_path: str) -> dict:
    try:
        with open(html_path) as fh:
            meta = json.loads(_META.search(fh.read()).group(1))
        return {g["id"]: g["label"] for g in meta["genomes"]}
    except (OSError, AttributeError, ValueError, KeyError):
        return {}


def build(outdir: str, out: str | None = None, names: dict | None = None, tracks=(),
          ids: list | None = None) -> dict:
    """Write the viewer of a finished run; returns its path, size and what it holds."""
    t0 = time.time()
    made = os.path.join(outdir, "microsynteny.html")
    out = out or made
    if os.path.isdir(outdir) and not os.path.isdir(os.path.dirname(os.path.abspath(out))):
        die(f"cannot write {out}: the folder {os.path.dirname(os.path.abspath(out))} does not exist")
    # a rebuild, or a copy written elsewhere, keeps the display names of the file it finds
    labels = {**_labels_in(made), **_labels_in(out), **(names or {})}
    pack = collect(outdir, ids, labels)
    add_tracks(pack, tracks)
    write_atomic(out, _page(pack))
    for note in pack["meta"]["notes"]:
        log("  note: " + note)
    return {"path": out, "bytes": os.path.getsize(out),
            "genes": sum(g["n"] for g in pack["meta"]["genomes"]),
            "pairs": sum(len(c["a"]) for n, c in pack["chunks"].items()
                         if n.startswith(("pairs:", "dups:"))),
            "seconds": round(time.time() - t0, 1)}


DESCRIPTION = """\
Write the microsynteny viewer of a finished PhyloWeave run: one HTML file to copy to your
own computer and open in a browser. Every run already writes it as microsynteny.html; use
this to make it for an older run, to save your own tracks in it, or to keep fewer genomes.

example:
  phyloweave view results --track Brapa:Transposons=brapa_te.gff3
"""


def main(argv: list) -> int:
    ap = argparse.ArgumentParser(prog="phyloweave view", description=DESCRIPTION,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir", metavar="OUTDIR", help="output directory of a finished run")
    ap.add_argument("-o", "--out", metavar="FILE",
                    help="the file to write (default: OUTDIR/microsynteny.html)")
    ap.add_argument("--track", action="append", default=[], metavar="GENOME:LABEL=FILE",
                    help="save a BED or GFF3 file (plain or gzip) of GENOME in the viewer as a "
                         "track called LABEL; repeat for more tracks")
    ap.add_argument("--genomes", metavar="ID[,ID]", default="",
                    help="keep only these genomes, for a smaller file (default: all)")
    ap.add_argument("--names", metavar="TSV",
                    help="two columns (genome ID, display name), as for the run")
    ap.add_argument("-v", "--verbose", action="store_true", help="say what was packed")
    a = ap.parse_args(argv)
    from .cli import read_names
    if a.names and not os.path.isfile(a.names):
        die(f"--names: {a.names} does not exist")
    info = build(a.outdir, a.out, read_names(a.names) if a.names else None, a.track,
                 [g.strip() for g in a.genomes.split(",") if g.strip()] or None)
    log(f"{info['path']}: {info['bytes'] / 1e6:.1f} MB, {info['genes']:,} genes, "
        f"{info['pairs']:,} gene pairs" + (f", {info['seconds']} s" if a.verbose else ""))
    return 0
