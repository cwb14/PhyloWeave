"""Small shared helpers: logging, subprocess, FASTA streaming, atomic writes."""
from __future__ import annotations

import gzip
import hashlib
import os
import shutil
import subprocess
import sys
import threading
import time
from typing import NoReturn

_T0 = time.time()
_LOG_FILE = None


def set_log_file(path: str) -> None:
    """Also append every log line (verbose ones included) to this file."""
    global _LOG_FILE
    _LOG_FILE = open(path, "a")


def log(msg: str, show: bool = True) -> None:
    m, s = divmod(int(time.time() - _T0), 60)
    h, m = divmod(m, 60)
    line = f"[{h:02d}:{m:02d}:{s:02d}] {msg}"
    if show:
        print(line, file=sys.stderr, flush=True)
    if _LOG_FILE is not None:
        _LOG_FILE.write(line + "\n")
        _LOG_FILE.flush()


def tool_versions() -> dict:
    """Version string of each external program (empty when it cannot be read)."""
    probes = {"miniprot": ["--version"], "mafft": ["--version"], "trimal": ["--version"],
              "iqtree": ["--version"], "astral-pro3": ["-h"], "KaKs_Calculator": ["-h"]}
    out = {}
    for tool, args in probes.items():
        exe = shutil.which(tool)
        if not exe:
            out[tool] = "not found"
            continue
        try:
            p = subprocess.run([exe] + args, capture_output=True, text=True, timeout=30)
            text = (p.stdout + "\n" + p.stderr)
        except (OSError, subprocess.SubprocessError):
            text = ""
        lines = [ln.strip() for ln in text.splitlines() if any(ch.isdigit() for ch in ln)]
        named = [ln for ln in lines if "ersion" in ln or " v" in ln.lower()]
        out[tool] = (named or lines or [""])[0]
    return out


def die(msg: str) -> NoReturn:
    if _LOG_FILE is not None:
        _LOG_FILE.write(f"error: {msg}\n")
        _LOG_FILE.flush()
    sys.exit(f"phyloweave: error: {msg}")


def which_or_die(tool: str, hint: str = "") -> str:
    path = shutil.which(tool)
    if not path:
        die(f"required program '{tool}' not found on PATH. {hint}".strip())
    return path


def run_cmd(cmd, stdout=None, stderr_path: str | None = None, verbose: bool = False,
            cwd: str | None = None) -> None:
    """Run a command; on failure stop with the command and the end of its stderr."""
    log("  $ " + " ".join(map(str, cmd)), verbose)
    err = open(stderr_path, "w") if stderr_path else subprocess.PIPE
    try:
        p = subprocess.run(list(map(str, cmd)), stdout=stdout, stderr=err, cwd=cwd, text=True)
    finally:
        if stderr_path:
            err.close()
    if p.returncode != 0:
        tail = ""
        if stderr_path and os.path.exists(stderr_path):
            with open(stderr_path) as fh:
                tail = "".join(fh.readlines()[-15:])
        elif p.stderr:
            tail = "\n".join(p.stderr.splitlines()[-15:])
        die(f"command failed (exit {p.returncode}): {' '.join(map(str, cmd))}\n{tail}")


def path_is_gzip(path: str) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_maybe_gz(path: str, mode: str = "rt"):
    if path_is_gzip(path):
        return gzip.open(path, mode)
    return open(path, mode)


def read_fasta(path: str):
    """Yield (name, sequence); name is the first word of the header. Streams the file."""
    name, buf = None, []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0] if len(line) > 1 else "", []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def fasta_lengths(path: str) -> list:
    """[(name, length)] in file order, streaming (never holds a sequence in memory)."""
    out, name, n = [], None, 0
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, n))
                name, n = line[1:].split()[0], 0
            else:
                n += len(line) - 1 if line.endswith("\n") else len(line)
    if name is not None:
        out.append((name, n))
    return out


def write_atomic(path: str, text: str) -> None:
    tmp = path + ".tmp"
    with open(tmp, "w") as out:
        out.write(text)
    os.replace(tmp, path)


def wrap(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


MIN_SEQ_SHARE = 0.01    # a sequence with < 1% of a genome's syntenic genes is a stray scaffold,
                        # not a chromosome: it is not drawn and not renamed

FASTA_SUFFIXES = (".fa", ".fasta", ".fna", ".fas", ".faa", ".pep")


def genome_id(path: str) -> str:
    """Genome ID = file name without compression and FASTA suffixes."""
    name = os.path.basename(path)
    for z in (".gz", ".bgz"):
        if name.endswith(z):
            name = name[: -len(z)]
    for s in FASTA_SUFFIXES:
        if name.lower().endswith(s):
            name = name[: -len(s)]
            break
    return name


def available_memory():
    """Bytes of memory free for new work (Linux MemAvailable), or None when unknown."""
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    return None


class MemoryGate:
    """Lets jobs start only while their summed memory estimates fit a budget (bytes).
    A job larger than the whole budget still runs, alone. budget=None means no limit."""

    def __init__(self, budget):
        self.budget = budget
        self.used = 0
        self._cond = threading.Condition()

    def acquire(self, need: int) -> int:
        if self.budget is None:
            return 0
        need = min(need, self.budget)
        with self._cond:
            self._cond.wait_for(lambda: self.used + need <= self.budget)
            self.used += need
        return need

    def release(self, held: int) -> None:
        if held:
            with self._cond:
                self.used -= held
                self._cond.notify_all()


def file_digest(path: str) -> str:
    """Content fingerprint of a file (streamed)."""
    h = hashlib.blake2b(digest_size=16)
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 23), b""):
            h.update(chunk)
    return h.hexdigest()


def scan_genome(path: str) -> tuple:
    """([(name, length)], problem) for a genome FASTA, streaming. problem is None or a
    sentence saying why the file cannot be used."""
    out, seen, name, n = [], set(), None, 0
    sampled = nucleotides = 0
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, n))
                words = line[1:].split()
                if not words:
                    return out, "a sequence has no name (a '>' line is empty)"
                name, n = words[0], 0
                if name in seen:
                    return out, f"two sequences are named '{name}'"
                seen.add(name)
            else:
                if name is None:
                    if line.strip():
                        return out, "it does not start with a '>' line, so it is not a FASTA file"
                    continue
                seq = line.rstrip("\r\n")
                n += len(seq)
                if sampled < 1_000_000:
                    sampled += len(seq)
                    nucleotides += sum(seq.count(c) for c in "ACGTNacgtn")
    if name is not None:
        out.append((name, n))
    if not out or sum(length for _, length in out) == 0:
        return out, "it holds no sequence"
    if nucleotides < 0.9 * sampled:
        return out, "it does not look like nucleotide sequence (is it a protein file?)"
    return out, None
