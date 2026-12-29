"""The PhyloWeave pipeline: stages, resume logic and output layout."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import shutil
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass, field
from itertools import combinations
from statistics import median

from . import copies, lift, newick, orthogroups, standardize, subgenomes
from .loci import Genome, make_genome, write_gff3
from .synteny import pair_synteny
from .util import (MemoryGate, available_memory, die, file_digest, log, open_maybe_gz,
                   path_is_gzip, read_fasta, scan_genome, wrap, write_atomic)

SAFE_ID = re.compile(r"^[A-Za-z0-9_.-]+$")     # genome IDs that every program leaves unchanged
RUN_DIRS = ("work", "genes", "synteny", "ks", "tree", "duplicates", "identity", "dotplots",
            "circles", "standardized")                     # made by a run

MINIPROT_BYTES_PER_BP = 14   # measured peak: 12.9 bytes per genome bp (4.4-Gb genome, miniprot 0.18)
MEMORY_SHARE = 0.8           # share of the free memory the protein alignments may plan for


@dataclass
class Config:
    genomes: list                       # [(genome id, fasta path)]
    proteins: str
    outdir: str
    threads: int = 8
    outgroup: list = field(default_factory=list)
    names: dict = field(default_factory=dict)   # genome id -> display label
    identity: bool = False
    standardize: bool = False           # write genomes renamed and oriented like the first one
    subgenomes: str = ""                # table: genome ID, sequence, subgenome
    split: dict = field(default_factory=dict)   # genome ID -> how its file is divided
    split_info: dict = field(default_factory=dict)  # input records kept until the split is done
    chr_labels: bool = True             # chromosome names on the main figure
    time_tree: str = ""                 # dated tree for the main figure (--time-tree)
    force: bool = False
    verbose: bool = False

    @property
    def ids(self) -> list:
        return [g for g, _ in self.genomes]

    def path(self, *parts) -> str:
        p = os.path.join(self.outdir, *parts)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        return p

    def pairs(self) -> list:
        return list(combinations(self.ids, 2))


def pair_name(a: str, b: str) -> str:
    return f"{a}.vs.{b}"


def check_inputs(cfg: Config) -> None:
    """Fail fast on bad input, before any compute."""
    if not cfg.genomes:
        die("give at least one genome (-g)")
    seen = {}
    for gid, path in cfg.genomes:
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            die(f"genome file missing or empty: {path}")
        if gid in seen:
            die(f"two genomes share the ID '{gid}' ({seen[gid]} and {path}); IDs come from "
                f"file names, so rename one file")
        if not SAFE_ID.match(gid):
            die(f"genome ID '{gid}' (from {path}) has a character that breaks tree files; "
                f"rename the file using only letters, digits, '_', '-' and '.'")
        seen[gid] = path
    if not os.path.isfile(cfg.proteins) or os.path.getsize(cfg.proteins) == 0:
        die(f"protein file missing or empty: {cfg.proteins}")
    final = list(cfg.genomes)           # after dividing the genomes named in --subgenomes
    if cfg.subgenomes:
        table = read_subgenomes(cfg.subgenomes)
        for gid in table:
            if gid not in seen:
                die(f"--subgenomes names genome '{gid}', which is not one of the genome IDs: "
                    f"{', '.join(seen)}")
        final = []
        for gid, path in cfg.genomes:
            if gid not in table:
                final.append((gid, path))
                continue
            ext = ".fa.gz" if path_is_gzip(path) else ".fa"
            parts = {}
            for label in dict.fromkeys(table[gid].values()):
                new = f"{gid}_{label}"
                if not SAFE_ID.match(new):
                    die(f"subgenome name '{label}' has a character that breaks tree files; use "
                        f"only letters, digits, '_', '-' and '.'")
                parts[label] = (new, os.path.join(cfg.outdir, "work", "subgenomes", new + ext))
                final.append(parts[label])
            cfg.split[gid] = {"path": path, "of": table[gid], "parts": parts}
        ids = [g for g, _ in final]
        twice = sorted({g for g in ids if ids.count(g) > 1})
        if twice:
            die(f"dividing the genomes gives the ID {twice[0]} twice; rename a file or a subgenome")
    for og in cfg.outgroup:
        if og not in [g for g, _ in final]:
            die(f"outgroup '{og}' is not one of the genome IDs: "
                f"{', '.join(g for g, _ in final)}")
    if cfg.time_tree:
        try:
            dated = newick.read_file(cfg.time_tree)
        except Exception as e:      # unreadable file or broken tree
            die(f"--time-tree {cfg.time_tree}: cannot be read as a Newick or NEXUS tree ({e})")
        tips = [x.name for x in dated.leaves()]
        ids = {g for g, _ in final}
        missing, extra = sorted(ids - set(tips)), sorted(set(tips) - ids)
        if missing or extra or len(tips) != len(set(tips)):
            die(f"--time-tree {cfg.time_tree} must hold each genome ID once"
                + (f"; missing: {', '.join(missing)}" if missing else "")
                + (f"; not a genome ID: {', '.join(extra)}" if extra else ""))
        try:
            newick.ages(dated)
        except ValueError:
            die(f"--time-tree {cfg.time_tree}: the tips are not all at the same age, so it is "
                f"not a dated tree; give the *.timetree.nex that IQ-TREE writes with --date")
    if cfg.force:                       # recompute everything: start from an empty run
        for sub in RUN_DIRS:
            shutil.rmtree(os.path.join(cfg.outdir, sub), ignore_errors=True)
    # one record of the inputs per output directory: results are never mixed across inputs.
    # A file is recognized by its content, so moving or touching it changes nothing.
    info = cfg.path("work", "run_info.json")
    old = {}
    if os.path.exists(info):
        with open(info) as fh:
            old = {k: v for k, v in json.load(fh).items() if isinstance(v, dict) and "digest" in v}
    files = {"proteins": cfg.proteins, **{"genome:" + g: p for g, p in cfg.genomes}}
    if cfg.subgenomes:
        files["subgenomes"] = cfg.subgenomes

    def fingerprint(item):
        key, path = item
        st, was = os.stat(path), old.get(key)
        if was and was["size"] == st.st_size and was["mtime"] == st.st_mtime_ns \
                and was["path"] == os.path.abspath(path):
            return key, was
        return key, {"path": os.path.abspath(path), "size": st.st_size,
                     "mtime": st.st_mtime_ns, "digest": file_digest(path)}

    with ThreadPoolExecutor(max(1, min(cfg.threads, 8))) as ex:
        now = dict(ex.map(fingerprint, files.items()))
    # a subgenome is recognized by the genome it is taken from and the sequences it holds
    late = {"subgenomes"}
    for gid, sp in cfg.split.items():
        for label, (new, path) in sp["parts"].items():
            names = sorted(seq for seq, lab in sp["of"].items() if lab == label)
            text = now["genome:" + gid]["digest"] + "\n" + "\n".join(names)
            now["genome:" + new] = {"path": os.path.abspath(path), "size": 0, "mtime": 0,
                                    "digest": hashlib.blake2b(text.encode(),
                                                              digest_size=16).hexdigest()}
            late.add("genome:" + new)
    changed = [k for k in now if k in old and old[k]["digest"] != now[k]["digest"]]
    if "proteins" in changed:
        die(f"{cfg.outdir} holds a run made with a different protein file "
            f"({old['proteins']['path']}). Use a new -o directory, or --force to start over.")
    if "subgenomes" in changed:
        die(f"{cfg.outdir} holds a run made with a different --subgenomes table. Use a new "
            f"-o directory, or --force to start over.")
    if changed:
        die(f"{cfg.outdir} holds a run made when genome(s) "
            f"{', '.join(k.split(':', 1)[1] for k in changed)} had other contents. Use a new "
            f"-o directory, or --force to start over.")
    # what --subgenomes adds is recorded only once the genomes have been divided, so that a
    # table with a mistake in it can be corrected and the run repeated
    cfg.split_info = {k: v for k, v in now.items() if k in late}
    write_atomic(info, json.dumps({**old, **{k: v for k, v in now.items() if k not in late}},
                                  indent=1) + "\n")
    cfg.genomes = final


def read_subgenomes(path: str) -> dict:
    """{genome ID: {sequence: subgenome}} from a three-column table (tab or spaces)."""
    if not os.path.isfile(path):
        die(f"--subgenomes file not found: {path}")
    out: dict = {}
    with open(path, encoding="utf-8-sig") as fh:
        for k, line in enumerate(fh, 1):
            f = line.split()
            if not f or f[0].startswith("#") or [x.lower() for x in f] == ["genome", "sequence", "subgenome"]:
                continue
            if len(f) != 3:
                die(f"{path}, line {k}: expected three columns (genome ID, sequence name, "
                    f"subgenome), found {len(f)}")
            gid, seq, label = f
            if out.setdefault(gid, {}).setdefault(seq, label) != label:
                die(f"{path}, line {k}: sequence {seq} of {gid} is given two subgenomes")
    if not out:
        die(f"--subgenomes file is empty: {path}")
    return out


def _split_job(args):
    """Write one FASTA per subgenome. Returns (genome ID, {label: sequences}, left out, problem)."""
    gid, path, of, parts, key_path, key = args
    outs = {label: p for label, (_, p) in parts.items()}
    if all(os.path.exists(p) for p in outs.values()) and os.path.exists(key_path):
        with open(key_path) as fh:
            old = json.load(fh)
        if old.get("key") == key:
            return gid, old["counts"], old["left_out"], None
    os.makedirs(os.path.dirname(key_path), exist_ok=True)
    gz = path_is_gzip(path)
    handles = {label: (gzip.open(p + ".tmp", "wt", compresslevel=1) if gz else open(p + ".tmp", "w"))
               for label, p in outs.items()}
    counts, left_out, seen, target = {label: 0 for label in outs}, 0, set(), None
    with open_maybe_gz(path) as src:
        for line in src:
            if line.startswith(">"):
                name = (line[1:].split() or [""])[0]
                if not name:
                    for h in handles.values():
                        h.close()
                    for p in outs.values():
                        os.remove(p + ".tmp")
                    return gid, counts, left_out, (f"genome '{gid}' ({path}): a sequence has no "
                                                   f"name (a '>' line is empty)")
                seen.add(name)
                label = of.get(name)
                target = handles[label] if label is not None else None
                if label is None:
                    left_out += 1
                else:
                    counts[label] += 1
            if target is not None:
                target.write(line if line.endswith("\n") else line + "\n")
    for h in handles.values():
        h.close()
    missing = [s for s in of if s not in seen]
    if missing:
        for p in outs.values():
            os.remove(p + ".tmp")
        return gid, counts, left_out, (f"--subgenomes lists {len(missing)} sequence(s) that are not "
                                       f"in genome '{gid}' ({path}), for example {missing[0]}")
    for p in outs.values():
        os.replace(p + ".tmp", p)
    write_atomic(key_path, json.dumps({"key": key, "counts": counts, "left_out": left_out}) + "\n")
    return gid, counts, left_out, None


def stage_subgenomes(cfg: Config) -> None:
    """Divide the genomes named in --subgenomes into one FASTA per subgenome. From here on
    each subgenome is a genome of its own, exactly as if it had been given as a separate file."""
    if not cfg.split:
        return
    log(f"Extra     subgenomes: dividing {len(cfg.split)} genome(s) as listed in {cfg.subgenomes}")
    with open(cfg.path("work", "run_info.json")) as fh:
        info = json.load(fh)
    jobs = []
    for gid, sp in cfg.split.items():
        key = [info["genome:" + gid]["digest"], sorted(map(list, sp["of"].items()))]
        jobs.append((gid, sp["path"], sp["of"], sp["parts"],
                     cfg.path("work", "subgenomes", gid + ".key"), key))
    with ProcessPoolExecutor(max(1, min(cfg.threads, len(jobs)))) as ex:
        done = list(ex.map(_split_job, jobs))
    problems = [p for _, _, _, p in done if p]
    if problems:
        die("; ".join(problems))
    for gid, counts, left_out, _ in done:
        named = ", ".join(f"{cfg.split[gid]['parts'][label][0]} ({n} sequences)"
                          for label, n in counts.items())
        log(f"  {gid}: {named}" + (f"; {left_out:,} other sequences left out" if left_out else ""))
    info_path = cfg.path("work", "run_info.json")
    with open(info_path) as fh:
        info = json.load(fh)
    write_atomic(info_path, json.dumps({**info, **cfg.split_info}, indent=1) + "\n")


def prepare_proteins(cfg: Config) -> str:
    """A clean copy of the protein file: first word as name, no trailing '*'. A stop
    character at the end would make every gene look as if it carried a premature stop."""
    out = cfg.path("work", "proteins.faa")
    if os.path.exists(out):
        return out
    seen, rows, letters, dna = set(), [], 0, 0
    for name, seq in read_fasta(cfg.proteins):
        seq = seq.rstrip("*.")
        if not name:
            die(f"a protein in {cfg.proteins} has no name")
        if name in seen:
            die(f"two proteins in {cfg.proteins} are named '{name}'; names must be unique")
        seen.add(name)
        if not seq:
            continue
        if len(seen) <= 200:
            letters += len(seq)
            dna += sum(seq.count(c) for c in "ACGTUNacgtun")
        rows.append(f">{name}\n{wrap(seq)}\n")
    if not rows:
        die(f"no protein sequence found in {cfg.proteins}")
    if dna > 0.9 * letters:
        die(f"{cfg.proteins} looks like nucleotide sequence; -p needs protein sequences")
    write_atomic(out, "".join(rows))
    return out


# ------------------------------------------------------------------ stage 1: genes

def _genome_pkl(cfg: Config, gid: str) -> str:
    return cfg.path("work", "genes", gid + ".pkl")


def _sizes(cfg: Config, gid: str) -> str:
    return cfg.path("work", "genes", gid + ".sizes.tsv")


def _scan_job(args):
    gid, fasta, out = args
    seqs, problem = scan_genome(fasta)
    if problem:
        return f"genome '{gid}' ({fasta}) cannot be used: {problem}"
    write_atomic(out, "".join(f"{name}\t{n}\n" for name, n in seqs))
    return None


def _build_genome(args) -> tuple:
    gid, sizes, gff, pkl, outdir, cut_introns, split = args    # split: None or (genome FASTA,
                                                               # protein FASTA, threads)
    with open(sizes) as fh:
        seqs = [(f[0], int(f[1])) for f in (line.rstrip("\n").split("\t") for line in fh)]
    models = list(lift.parse_gff(gff))
    kept, joined, cut, dropped, aside = models, (), (), (), ()
    if cut_introns:
        kept, joined, cut, dropped, aside = copies.settle(
            models, {name: i for i, (name, _) in enumerate(seqs)}, 0,
            lambda keys: lift.alignments(gff, keys),
            split and copies.splitter(split[0], split[1], sum(n for _, n in seqs),
                                      lift.MINIPROT_OUTS, split[2]))
    g = make_genome(gid, seqs, kept, recut={*joined, *cut, *dropped}, aside=aside)
    changed = {}                              # what the rules did, under the names of stats.json
    if cut_introns:
        changed.update(alignments_cut=len(cut), alignments_dropped=len(dropped))
    if split:
        changed.update(alignments_split=len(joined))
    g.save(pkl)
    bed, tsv, pep, cds = [], ["gene\tseq\tstart\tend\tstrand\tprotein\tidentity\tcoverage"
                              "\tframeshifts\tstops\tn_proteins"], [], []
    for loc in g.loci:
        m = g.models[loc.rep]
        name = g.gene_name(loc.idx)
        bed.append(f"{loc.seq}\t{loc.start}\t{loc.end}\t{name}\t{int(round(m.identity * 1000))}"
                   f"\t{loc.strand}")
        tsv.append(f"{name}\t{loc.seq}\t{loc.start}\t{loc.end}\t{loc.strand}\t{m.protein}\t"
                   f"{m.identity:.4f}\t{(m.pend - m.pstart) / m.plen:.3f}\t{m.frameshifts}\t"
                   f"{m.stops}\t{len(loc.models)}")
        pep.append(f">{name}\n{wrap(lift.translate(m.cds))}")
        cds.append(f">{name}\n{wrap(m.cds)}")
    base = os.path.join(outdir, "genes", gid)
    os.makedirs(os.path.dirname(base), exist_ok=True)
    write_atomic(base + ".bed", "\n".join(bed) + "\n")
    write_atomic(base + ".genes.tsv", "\n".join(tsv) + "\n")
    write_atomic(base + ".pep.fa", "\n".join(pep) + "\n")
    write_atomic(base + ".cds.fa", "\n".join(cds) + "\n")
    write_gff3(g, base + ".gff3")
    intact = sum(1 for loc in g.loci
                 if g.models[loc.rep].frameshifts == 0 and g.models[loc.rep].stops == 0)
    return gid, sum(n for _, n in seqs), len(seqs), len(models), len(g.loci), intact, changed


def _align_proteins(cfg: Config, proteins: str, todo: list, **options) -> None:
    """Run miniprot for every (genome ID, FASTA, output GFF), as many side by side as fit:
    16 threads each, or more when there are few genomes."""
    jobs = max(1, min(len(todo), cfg.threads // 16))
    per = max(1, cfg.threads // jobs)
    bp = {}
    for gid, _, _ in todo:
        with open(_sizes(cfg, gid)) as fh:
            bp[gid] = sum(int(line.split("\t")[1]) for line in fh)

    # miniprot holds an index of the whole genome in memory, so genomes are aligned side by
    # side only while their estimated needs fit in the memory that is free now
    free = available_memory()
    gate = MemoryGate(None if free is None else int(MEMORY_SHARE * free))
    need = {}
    for gid, fasta, gff in todo:
        need[gid] = 0 if os.path.exists(gff) else int(bp[gid] * MINIPROT_BYTES_PER_BP)
        if free is not None and need[gid] > free:
            log(f"  warning: aligning proteins to {gid} needs about {need[gid] / 1e9:.0f} GB of "
                f"memory and {free / 1e9:.0f} GB are free; it may fail")

    def run(t):
        gid, fasta, gff = t
        held = gate.acquire(need[gid])
        try:
            lift.run_miniprot(fasta, proteins, gff, per, verbose=cfg.verbose, **options)
        finally:
            gate.release(held)
        log(f"  {gid}: protein alignment done", cfg.verbose)

    with ThreadPoolExecutor(jobs) as ex:
        list(ex.map(run, sorted(todo, key=lambda t: -need[t[0]])))


def _gene_rules(stats: dict) -> tuple:
    """(whether the genes of this output directory are cut with loci.cut_nested, whether joined
    copies are split with copies.split_joined). All genes of a directory are built the same way:
    one begun before version 1.5 goes on without either, one begun with 1.5 without the second."""
    return tuple(all(key in s for s in stats.values())
                 for key in ("alignments_cut", "alignments_split"))


def stage_genes(cfg: Config) -> dict:
    """Align the proteins to every genome and collapse the alignments into gene loci."""
    log(f"Step 1/7  genes: aligning proteins to {len(cfg.genomes)} genome(s) (miniprot)")
    proteins = prepare_proteins(cfg)
    todo, scan = [], []
    for gid, fasta in cfg.genomes:
        todo.append((gid, fasta, cfg.path("work", "miniprot", gid + ".gff")))
        if not os.path.exists(_sizes(cfg, gid)):
            scan.append((gid, fasta, _sizes(cfg, gid)))
    if scan:                            # read every genome once: sizes, and a check of the file
        with ProcessPoolExecutor(min(cfg.threads, len(scan))) as ex:
            problems = [p for p in ex.map(_scan_job, scan) if p]
        if problems:
            die("; ".join(problems))
    _align_proteins(cfg, proteins, todo)

    stats_path = cfg.path("work", "genes", "stats.json")
    stats = {}
    if os.path.exists(stats_path) and not cfg.force:
        with open(stats_path) as fh:
            stats = json.load(fh)
    cut, split = _gene_rules(stats)
    if not split:
        log("  the genes in this directory were built before version "
            + ("1.5, which cuts an alignment at an intron that holds another gene, and 1.6, which"
               if not cut else "1.6, which")
            + " splits an alignment that joins two copies of a gene; they stay as they are "
              "(--force or a new -o directory builds them the new way)")
    build = [(gid, fasta, gff) for gid, fasta, gff in todo
             if gid not in stats or not os.path.exists(_genome_pkl(cfg, gid))]
    if build:
        per = max(1, cfg.threads // len(build))
        build = [(gid, _sizes(cfg, gid), gff, _genome_pkl(cfg, gid), cfg.outdir, cut,
                  (fasta, proteins, per) if split else None) for gid, fasta, gff in build]
        with ProcessPoolExecutor(min(cfg.threads, len(build))) as ex:
            for gid, bp, nseq, nmod, nloci, intact, changed in ex.map(_build_genome, build):
                stats[gid] = {"bp": bp, "sequences": nseq, "alignments": nmod,
                              "genes": nloci, "intact_genes": intact, **changed}
                did = [f"{changed[key]:,} {what}" for key, what in (
                    ("alignments_split", "split into two copies of a gene"),
                    ("alignments_cut", "cut at an intron that held another gene"),
                    ("alignments_dropped", "dropped")) if key in changed]
                note = f" ({', '.join(did)})" if did else ""
                log(f"  {gid}: {nloci:,} genes from {nmod:,} protein alignments{note}", cfg.verbose)
        write_atomic(stats_path, json.dumps(stats, indent=1) + "\n")
    for gid in cfg.ids:                 # a run made before 1.4 has the genes but not this file
        if not os.path.exists(cfg.path("genes", gid + ".gff3")):
            write_gff3(Genome.load(_genome_pkl(cfg, gid)), cfg.path("genes", gid + ".gff3"))
    for gid in cfg.ids:
        if stats[gid]["genes"] == 0:
            die(f"no protein aligned to genome '{gid}'. Is the protein file from a related "
                f"species, and is '{gid}' a nucleotide FASTA?")
    return {g: stats[g] for g in cfg.ids}


# ------------------------------------------------------------------ stage 2: synteny

def _synteny_pair(args) -> tuple:
    a, b, pkl_a, pkl_b, base = args
    ga, gb = Genome.load(pkl_a), Genome.load(pkl_b)
    anchors, blocks = pair_synteny(ga, gb)
    rows = ["gene_a\tgene_b\tblock\taa_identity\taa_compared\tprotein"]
    for an in anchors:
        rows.append(f"{ga.gene_name(an.a)}\t{gb.gene_name(an.b)}\t{an.block + 1}\t"
                    f"{an.matches / an.shared:.4f}\t{an.shared}\t{an.protein}")
    write_atomic(base + ".anchors.tsv", "\n".join(rows) + "\n")
    rows = ["block\tseq_a\tstart_a\tend_a\tseq_b\tstart_b\tend_b\torientation\tn_anchors"]
    for bl in blocks:
        rows.append(f"{bl.bid + 1}\t{bl.seq_a}\t{bl.start_a}\t{bl.end_a}\t{bl.seq_b}\t"
                    f"{bl.start_b}\t{bl.end_b}\t{bl.orient}\t{bl.n}")
    write_atomic(base + ".blocks.tsv", "\n".join(rows) + "\n")

    def covered(seq_of, start_of, end_of, genome):
        by = {}
        for bl in blocks:
            by.setdefault(seq_of(bl), []).append((start_of(bl), end_of(bl)))
        tot = 0
        for ivs in by.values():
            ivs.sort()
            cs, ce = ivs[0]
            for s, e in ivs[1:]:
                if s > ce:
                    tot += ce - cs
                    cs, ce = s, e
                else:
                    ce = max(ce, e)
            tot += ce - cs
        return tot / max(1, sum(n for _, n in genome.seqs))

    return (a, b, len(anchors), len(blocks),
            covered(lambda x: x.seq_a, lambda x: x.start_a, lambda x: x.end_a, ga),
            covered(lambda x: x.seq_b, lambda x: x.start_b, lambda x: x.end_b, gb))


def stage_synteny(cfg: Config) -> dict:
    pairs = cfg.pairs()
    log(f"Step 2/7  synteny: {len(pairs)} genome pair(s)")
    stats_path = cfg.path("work", "synteny_stats.json")
    stats = {}
    if os.path.exists(stats_path) and not cfg.force:
        with open(stats_path) as fh:
            stats = json.load(fh)
    todo = []
    for a, b in pairs:
        base = cfg.path("synteny", pair_name(a, b))
        if pair_name(a, b) in stats and os.path.exists(base + ".anchors.tsv"):
            continue
        todo.append((a, b, _genome_pkl(cfg, a), _genome_pkl(cfg, b), base))
    if todo:
        with ProcessPoolExecutor(min(cfg.threads, len(todo))) as ex:
            for a, b, n_anchor, n_block, cov_a, cov_b in ex.map(_synteny_pair, todo):
                stats[pair_name(a, b)] = {"anchors": n_anchor, "blocks": n_block,
                                          "coverage_a": round(cov_a, 4),
                                          "coverage_b": round(cov_b, 4)}
                log(f"  {a} vs {b}: {n_anchor:,} syntenic gene pairs in {n_block} blocks",
                    cfg.verbose)
        write_atomic(stats_path, json.dumps(stats, indent=1) + "\n")
    return {pair_name(a, b): stats[pair_name(a, b)] for a, b in pairs}


def read_anchors(path: str):
    """Yield (gene_a, gene_b, block, aa_identity) from an anchors table."""
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield f[0], f[1], int(f[2]), float(f[3])


# ------------------------------------------------------------------ stage 3: orthogroups

def stage_orthogroups(cfg: Config) -> dict:
    log("Step 3/7  orthogroups: joining syntenic gene pairs across genomes")
    out = cfg.path("orthogroups.tsv")

    def all_pairs():
        for a, b in cfg.pairs():
            for ga, gb, _, _ in read_anchors(cfg.path("synteny", pair_name(a, b) + ".anchors.tsv")):
                yield ga, gb

    ogs = orthogroups.build(cfg.ids, all_pairs())
    orthogroups.write_table(out, cfg.ids, ogs)
    return orthogroups.summary(cfg.ids, ogs)


# ------------------------------------------------------------------ stage 4: Ks

def _ks_pair(args) -> tuple:
    from .ks import pair_ks
    a, b, pkl_a, pkl_b, anchors, out, tmp, threads = args
    return a, b, pair_ks(pkl_a, pkl_b, anchors, out, tmp, threads)


def stage_ks(cfg: Config) -> dict:
    pairs = cfg.pairs()
    log(f"Step 4/7  Ks: synonymous divergence of syntenic gene pairs ({len(pairs)} genome pair(s))")
    stats_path = cfg.path("work", "ks_stats.json")
    stats = {}
    if os.path.exists(stats_path) and not cfg.force:
        with open(stats_path) as fh:
            stats = json.load(fh)
    todo = [(a, b) for a, b in pairs
            if pair_name(a, b) not in stats
            or not os.path.exists(cfg.path("ks", pair_name(a, b) + ".ks.tsv"))]
    if todo:
        outer = max(1, min(len(todo), cfg.threads))
        inner = max(1, cfg.threads // outer)
        jobs = [(a, b, _genome_pkl(cfg, a), _genome_pkl(cfg, b),
                 cfg.path("synteny", pair_name(a, b) + ".anchors.tsv"),
                 cfg.path("ks", pair_name(a, b) + ".ks.tsv"),
                 cfg.path("work", "ks", pair_name(a, b), "x")[:-2], inner) for a, b in todo]
        with ProcessPoolExecutor(outer) as ex:
            for a, b, st in ex.map(_ks_pair, jobs):
                stats[pair_name(a, b)] = st
                log(f"  {a} vs {b}: median Ks {st['ks_median']} from {st['pairs']:,} gene pairs",
                    cfg.verbose)
                write_atomic(stats_path, json.dumps(stats, indent=1) + "\n")
    for a, b in pairs:                          # tables of an older version: add the peak
        st = stats[pair_name(a, b)]
        if "ks_peak" not in st:
            from .ks import peak, read_ks
            st["ks_peak"] = peak([r[4] for r in read_ks(cfg.path("ks", pair_name(a, b) + ".ks.tsv"))])
    write_atomic(stats_path, json.dumps(stats, indent=1) + "\n")
    for a, b in pairs:
        add_block_ks(cfg.path("synteny", pair_name(a, b) + ".blocks.tsv"),
                     cfg.path("ks", pair_name(a, b) + ".ks.tsv"))
    return {pair_name(a, b): stats[pair_name(a, b)] for a, b in pairs}


def add_block_ks(blocks_tsv: str, ks_tsv: str) -> None:
    """Give every block of a genome pair the median Ks of its gene pairs, as the last column
    (ks_median; NA when no pair of the block has a Ks). Blocks are found before Ks is known,
    so the column is added here; a table that already says the same is not written again."""
    by = defaultdict(list)
    with open(ks_tsv) as fh:
        fh.readline()
        for line in fh:
            f = line.split("\t")
            by[f[2]].append(float(f[4]))
    with open(blocks_tsv) as fh:
        old = fh.read()
    lines = [line.split("\t") for line in old.splitlines()]
    if not lines:
        return
    width = len(lines[0]) - (lines[0][-1] == "ks_median")
    new = ["\t".join(lines[0][:width] + ["ks_median"])]
    for f in lines[1:]:
        new.append("\t".join(f[:width] + [f"{median(by[f[0]]):.5f}" if f[0] in by else "NA"]))
    if "\n".join(new) + "\n" != old:
        write_atomic(blocks_tsv, "\n".join(new) + "\n")


# ------------------------------------------------------------------ stage 5: tree

def stage_tree(cfg: Config) -> dict:
    import shutil
    from . import tree
    log("Step 5/7  tree: gene trees and species tree from syntenic orthologs")
    stats_path = cfg.path("work", "tree_stats.json")
    key = {"ids": cfg.ids, "outgroup": cfg.outgroup, "method": tree.CACHE_VERSION}
    if os.path.exists(stats_path) and not cfg.force:
        with open(stats_path) as fh:
            old = json.load(fh)
        if old.get("key") == key:
            tree.add_alternatives(os.path.join(cfg.outdir, "tree"),       # a tree built before 1.7
                                  os.path.join(cfg.outdir, "work", "tree"))
            return old["stats"]
        if old.get("key", {}).get("ids") != cfg.ids:      # genome set changed: start clean
            shutil.rmtree(os.path.join(cfg.outdir, "tree"), ignore_errors=True)
            shutil.rmtree(os.path.join(cfg.outdir, "work", "tree"), ignore_errors=True)
    stats = tree.build(cfg.ids, {g: _genome_pkl(cfg, g) for g in cfg.ids},
                       cfg.path("orthogroups.tsv"), os.path.join(cfg.outdir, "tree"),
                       os.path.join(cfg.outdir, "work", "tree"), cfg.threads, cfg.outgroup,
                       cfg.verbose)
    write_atomic(stats_path, json.dumps({"key": key, "stats": stats}, indent=1) + "\n")
    return stats


# ------------------------------------------------------------------ optional: identity

def stage_identity(cfg: Config) -> dict:
    from . import identity, plot
    pairs = cfg.pairs()
    log(f"Extra     identity: aligning syntenic regions of {len(pairs)} genome pair(s) (minimap2)")
    stats_path = cfg.path("work", "identity_stats.json")
    stats = {}
    if os.path.exists(stats_path) and not cfg.force:
        with open(stats_path) as fh:
            stats = json.load(fh)
    work = os.path.join(cfg.outdir, "work", "identity")
    paths = dict(cfg.genomes)
    run = plot.Run(cfg.outdir, cfg.ids, cfg.names)
    fastas = {}
    for a, b in pairs:
        name = pair_name(a, b)
        out = cfg.path("identity", name + ".windows.tsv")
        if name in stats and os.path.exists(out):
            continue
        for g in (a, b):
            if g not in fastas:
                fastas[g] = identity.Fasta(g, paths[g], work)
        stats[name] = identity.pair_identity(
            fastas[a], fastas[b], cfg.path("synteny", name + ".blocks.tsv"),
            cfg.path("synteny", name + ".anchors.tsv"), run.genes(a), run.genes(b), out,
            os.path.join(work, name), cfg.threads)
        log(f"  {a} vs {b}: identity {stats[name]['identity']} over "
            f"{stats[name]['aligned_bp']:,} aligned bp "
            f"({stats[name]['aligned_share']:.0%} of the syntenic regions)", cfg.verbose)
        write_atomic(stats_path, json.dumps(stats, indent=1) + "\n")
    return {pair_name(a, b): stats[pair_name(a, b)] for a, b in pairs}


# ------------------------------------------------------------------ stage 6: duplicated genes

def stage_duplicates(cfg: Config) -> dict:
    """Each genome against itself: duplicated genes, their blocks and their Ks."""
    from . import paralogs
    log("Step 6/7  duplicated genes: each genome against itself")
    stats_path = cfg.path("work", "duplicates_stats.json")
    stats = {}
    if os.path.exists(stats_path) and not cfg.force:
        with open(stats_path) as fh:
            old = json.load(fh)
        if old.get("version") == paralogs.CACHE_VERSION:
            stats = old["genomes"]

    def work(gid):                      # large files, deleted once the genome is finished
        return os.path.join(cfg.outdir, "work", "duplicates", gid)

    todo = []
    for gid, fasta in cfg.genomes:
        if gid in stats and all(os.path.exists(cfg.path("duplicates", f"{gid}.{t}.tsv"))
                                for t in ("genes", "pairs", "blocks")):
            shutil.rmtree(work(gid), ignore_errors=True)
        else:
            os.makedirs(work(gid), exist_ok=True)
            todo.append((gid, fasta, os.path.join(work(gid), "wide.gff")))
    if todo:
        _align_proteins(cfg, prepare_proteins(cfg), todo, outn=paralogs.MAX_COPIES + 1,
                        outs=paralogs.WIDE_OUTS, chain=paralogs.WIDE_CHAIN)
        outer = max(1, min(len(todo), cfg.threads))
        with open(cfg.path("work", "genes", "stats.json")) as fh:
            cut, split = _gene_rules(json.load(fh))
        proteins = prepare_proteins(cfg)
        jobs = [(gid, _genome_pkl(cfg, gid), gff, cfg.path("duplicates", gid),
                 work(gid), max(1, cfg.threads // outer), cut,
                 (fasta, proteins) if split else None) for gid, fasta, gff in todo]
        with ProcessPoolExecutor(outer) as ex:
            for gid, st in ex.map(paralogs.analyze, jobs):
                stats[gid] = st
                write_atomic(stats_path, json.dumps(
                    {"version": paralogs.CACHE_VERSION, "genomes": stats}, indent=1) + "\n")
                shutil.rmtree(work(gid), ignore_errors=True)
                log(f"  {gid}: {st['syntenic']:,} genes with a syntenic copy, {st['tandem']:,} "
                    f"tandem, {st['dispersed']:,} dispersed, {st['single']:,} single", cfg.verbose)
    return {g: stats[g] for g in cfg.ids}


# ------------------------------------------------------------------ stage 7: figures

MAX_GENOMES_ALL_DOTPLOTS = 8   # up to 8 genomes every pair gets a dotplot (28 figures);
                               # beyond that only genomes next to each other in the tree


def stage_chromosomes(cfg: Config) -> list:
    """chromosomes.tsv: every sequence matched to a chromosome of the first genome. With
    --standardize, also the genomes rewritten to those names, orientations and order."""
    rows = standardize.table(cfg.outdir, cfg.ids)
    standardize.write_table(cfg.path("chromosomes.tsv"), rows)
    if not cfg.standardize:
        return rows
    ref = cfg.ids[0]
    log(f"Extra     standardize: chromosomes named, oriented and ordered like those of {ref}")
    jobs = []
    for gid, fasta in cfg.genomes:
        mine = [r for r in rows if r["genome"] == gid]
        out = cfg.path("standardized", gid + (".fa.gz" if path_is_gzip(fasta) else ".fa"))
        jobs.append((fasta, out, mine, cfg.path("work", "standardize", gid + ".tmp"),
                     cfg.path("work", "standardize", gid + ".key")))
        if gid == ref:
            continue
        placed = [r for r in mine if r["placed"]]
        split = len({r["reference_sequence"] for r in placed})
        weak = sum(1 for r in placed if r["match_share"] < standardize.MAJORITY)
        log(f"  {gid}: {len(placed)} chromosome{'' if len(placed) == 1 else 's'} matched to "
            f"{split} of {ref}, "
            f"{sum(1 for r in placed if r['reversed'] == 'yes')} reversed"
            + (f"; {weak} with under half of their genes on the matched chromosome "
               f"(rearranged, see chromosomes.tsv)" if weak else ""))
    with ProcessPoolExecutor(max(1, min(cfg.threads, len(jobs)))) as ex:
        list(ex.map(standardize.write_genome, jobs))
    return rows


def _figure_job(args) -> None:
    """One dotplot or circle: the name of the function in plot, the run, its arguments."""
    from . import plot
    draw, run, rest = args
    getattr(plot, draw)(plot.Run(*run), *rest)


def stage_figures(cfg: Config) -> dict:
    from . import plot
    log("Step 7/7  figures")
    run = plot.Run(cfg.outdir, cfg.ids, cfg.names)
    if cfg.time_tree and len(cfg.ids) > 1:
        log(f"  main figure: dated tree {cfg.time_tree}")
    if len(cfg.ids) == 1:
        if cfg.time_tree or cfg.identity:
            log("  note: --time-tree and --identity need at least two genomes; ignored")
        plot.circle(run, cfg.ids[0], cfg.path("phyloweave"), chr_labels=cfg.chr_labels)
        info = {"rows": list(cfg.ids)}
    else:
        info = plot.weave(run, cfg.path("phyloweave"), chr_labels=cfg.chr_labels,
                          time_tree=cfg.time_tree or None)
    order = info["rows"]
    plot.ks_figure(run, cfg.path("ks"), order)
    if len(order) <= MAX_GENOMES_ALL_DOTPLOTS:
        pairs = [(a, b) for i, a in enumerate(order) for b in order[i + 1:]]
    else:
        pairs = list(zip(order, order[1:]))
    pairs += [(g, g) for g in order]
    here = (cfg.outdir, cfg.ids, cfg.names)
    jobs = [("dotplot", here, (a, b, cfg.path("dotplots", f"{a}.vs.{b}"))) for a, b in pairs]
    if len(order) > 1:                          # of one genome alone it is the main figure
        jobs += [("circle", here, (g, cfg.path("circles", g), cfg.chr_labels)) for g in order]
    with ProcessPoolExecutor(max(1, min(cfg.threads, len(jobs)))) as ex:
        list(ex.map(_figure_job, jobs))
    if cfg.identity and len(order) > 1:
        plot.identity_figure(run, cfg.path("identity"), cfg.ids[0],
                             [g for g in order if g != cfg.ids[0]])
    return info


def stage_viewer(cfg: Config) -> None:
    """The microsynteny viewer. It is an extra: a failure here never costs a finished run."""
    from . import view
    try:
        v = view.build(cfg.outdir, names=cfg.names)
        log(f"  microsynteny.html: {v['bytes'] / 1e6:.1f} MB, to open in a browser",
            cfg.verbose)
    except (Exception, SystemExit) as e:
        log(f"  warning: the microsynteny viewer could not be written "
            f"({type(e).__name__}: {e}). Every other result is complete. To try again: "
            f"phyloweave view {cfg.outdir}")


# ------------------------------------------------------------------ driver

def write_proteins(cfg: Config) -> dict:
    """proteins.tsv: every protein of the -p file with the genes it found in each genome.

    A protein found a gene when one of its alignments is among those kept for that gene
    (genes/<genome>.gff3 lists them). The description is the rest of the protein's FASTA
    header. Returns {genome: number of proteins that found a gene in it}."""
    from .loci import read_gff3
    names, text = [], {}
    with open_maybe_gz(cfg.proteins) as fh:
        for line in fh:
            if line.startswith(">"):
                f = line[1:].split(None, 1)
                if f and f[0] not in text:
                    names.append(f[0])
                    text[f[0]] = " ".join(f[1].split()) if len(f) > 1 else ""
    og_of = {}
    for og, _, members in orthogroups.read_table(cfg.path("orthogroups.tsv")):
        for group in members.values():
            for gene in group:
                og_of[gene] = og
    found = {}
    for g in cfg.ids:                       # genes are listed along the genome
        found[g] = defaultdict(list)
        for gene, (_, proteins) in read_gff3(cfg.path("genes", g + ".gff3"))[1].items():
            for p in proteins:
                found[g][p].append(gene)
    rows = ["protein\tdescription\tn_genomes\torthogroups\t" + "\t".join(cfg.ids)]
    for p in names:
        cells = [",".join(found[g].get(p, ())) for g in cfg.ids]
        ogs = sorted({og_of[x] for g in cfg.ids for x in found[g].get(p, ()) if x in og_of})
        rows.append(f"{p}\t{text[p]}\t{sum(1 for c in cells if c)}\t{','.join(ogs)}\t"
                    + "\t".join(cells))
    write_atomic(cfg.path("proteins.tsv"), "\n".join(rows) + "\n")
    return {g: len(found[g]) for g in cfg.ids}


def write_summary(cfg: Config, genes: dict, syn: dict, ks: dict, tr: dict, dup: dict,
                  ident=None, found=None) -> None:
    def na(v):
        return "NA" if v is None else v

    rows = ["genome\tsize_bp\tsequences\tgenes\tintact_genes\tgenes_in_tree\tgenes_compared_with_self"
            "\tsyntenic_duplicates\ttandem_duplicates\tdispersed_duplicates\tsingle_genes\tduplicated_share"
            "\tduplicate_ks_peak\tproteins_found"]
    in_tree = tr.get("genes_per_genome", {})
    for g in cfg.ids:
        s = genes[g]
        rows.append(f"{g}\t{s['bp']}\t{s['sequences']}\t{s['genes']}\t{s['intact_genes']}\t"
                    f"{in_tree.get(g, 'NA')}\t{dup[g]['compared']}\t{dup[g]['syntenic']}\t{dup[g]['tandem']}\t"
                    f"{dup[g]['dispersed']}\t{dup[g]['single']}\t{dup[g]['share']}\t"
                    f"{na(dup[g]['ks_peak'])}\t{na((found or {}).get(g))}")
    write_atomic(cfg.path("genomes.tsv"), "\n".join(rows) + "\n")
    rows = ["genome_a\tgenome_b\tsyntenic_gene_pairs\tblocks\tsyntenic_share_a\tsyntenic_share_b"
            "\tks_median\tks_q25\tks_q75\tks_peak" + ("\tnt_identity\tnt_aligned_bp\tnt_aligned_share" if ident else "")]
    for a, b in cfg.pairs():
        s, k = syn[pair_name(a, b)], ks[pair_name(a, b)]
        rows.append(f"{a}\t{b}\t{s['anchors']}\t{s['blocks']}\t{s['coverage_a']}\t"
                    f"{s['coverage_b']}\t{na(k['ks_median'])}\t{na(k['ks_q25'])}\t{na(k['ks_q75'])}"
                    f"\t{na(k['ks_peak'])}"
                    + (f"\t{na(ident[pair_name(a, b)]['identity'])}\t"
                       f"{ident[pair_name(a, b)]['aligned_bp']}\t"
                       f"{ident[pair_name(a, b)]['aligned_share']}" if ident else ""))
    write_atomic(cfg.path("pairs.tsv"), "\n".join(rows) + "\n")


def run_all(cfg: Config) -> None:
    from .util import set_log_file, tool_versions
    set_log_file(cfg.path("phyloweave.log"))
    log(f"PhyloWeave: {len(cfg.genomes)} genomes, {cfg.threads} threads, output in {cfg.outdir}")
    for tool, version in tool_versions().items():
        log(f"  {tool}: {version}", False)
    stage_subgenomes(cfg)
    genes = stage_genes(cfg)
    syn = stage_synteny(cfg)
    ogs = stage_orthogroups(cfg)
    ks = stage_ks(cfg)
    tr = stage_tree(cfg)
    dup = stage_duplicates(cfg)
    ident = stage_identity(cfg) if cfg.identity and cfg.pairs() else None
    write_summary(cfg, genes, syn, ks, tr, dup, ident, write_proteins(cfg))
    suggested = subgenomes.suggest(cfg.outdir, cfg.ids)
    stage_chromosomes(cfg)
    stage_figures(cfg)
    stage_viewer(cfg)
    for gid, s in genes.items():
        log(f"  {gid}: {s['genes']:,} genes", cfg.verbose)
    for pair, s in syn.items():
        log(f"  {pair}: {s['anchors']:,} syntenic gene pairs, {s['blocks']} blocks, "
            f"median Ks {ks[pair]['ks_median']}", cfg.verbose)
    for gid in cfg.ids if len(cfg.ids) > 1 else []:     # a genome mostly outside every block
        best = max([s["coverage_a"] if a == gid else s["coverage_b"]
                    for (a, b) in cfg.pairs() if gid in (a, b)
                    for s in [syn[pair_name(a, b)]]], default=0)
        if best < 0.5:
            log(f"  warning: only {best:.0%} of {gid} lies in a syntenic block with any other "
                f"genome (assembly too fragmented, or too distant); read its row of the figure "
                f"and its place in the tree with care")
    log(f"Orthogroups: {ogs['orthogroups']:,} ({ogs['single_copy']:,} single-copy)")
    if tr["status"] == "ok":
        log(f"Species tree: {tr['orthogroups_used']:,} genes, {tr['fourfold_sites']:,} fourfold "
            f"sites, rooted by {tr['root']}"
            + (f"; {tr['branches_below_0.95']} branch(es) with support < 0.95"
               if tr.get("branches_below_0.95") else ""))
        for note in tr.get("notes", []):
            log("  note: " + note)
        if suggested:
            log(f"  note: a table for --subgenomes is suggested in "
                f"{os.path.join(cfg.outdir, subgenomes.SUGGESTED)} ("
                + "; ".join(f"{g}: {n} sequences placed" + (f", {left} not" if left else "")
                            for g, (n, left) in suggested.items())
                + f"). Check it against {subgenomes.EVIDENCE} before you use it.")
    else:
        log(f"Species tree: not built ({tr['reason']})")
    viewer = os.path.join(cfg.outdir, "microsynteny.html")
    log(f"Done. Start with {os.path.join(cfg.outdir, 'phyloweave.pdf')}"
        + (f"; look up any gene in {viewer} (open it in a browser)" if os.path.exists(viewer) else ""))
