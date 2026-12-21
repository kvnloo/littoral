"""Regression tests for single-pass non-seekable FIFO inputs in StrictLineReader."""
from __future__ import annotations

import gzip
import os
import random
import subprocess
import threading
import time
from pathlib import Path

import pytest

import littoral


def _make_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=n))


def _make_reads_fastq(genome: str, n_reads: int = 120, read_len: int = 150) -> bytes:
    lines = []
    step = max(1, (len(genome) - read_len) // n_reads)
    qual = "I" * read_len
    for i in range(n_reads):
        pos = (i * step) % (len(genome) - read_len)
        seq = genome[pos : pos + read_len]
        lines.append(f"@r{i}\n{seq}\n+\n{qual}\n")
    return "".join(lines).encode("utf-8")


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="POSIX FIFO required")
@pytest.mark.parametrize("compressed", [False, True])
def test_profile_reads_non_seekable_fifo_matches_regular_file(tmp_path: Path, compressed: bool) -> None:
    core = str(littoral.get_binary())
    gseq = _make_seq(40_000, 31)
    ref_fa = tmp_path / "g1.fa"
    ref_fa.write_text(f">g1\n{gseq}\n", encoding="utf-8")
    manifest = tmp_path / "m.tsv"
    manifest.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{ref_fa}\t1001\t1001\t100\t10\tbacteria\t{len(gseq)}\tTest sp\n",
        encoding="utf-8",
    )
    tax = tmp_path / "t.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n10\t1\tfamily\tF\n100\t10\tgenus\tG\n1001\t100\tspecies\tTest sp\n",
        encoding="utf-8",
    )
    idx = tmp_path / "db.lit"
    r_build = subprocess.run(
        [core, "build", "--manifest", str(manifest), "--taxonomy", str(tax), "--out", str(idx), "--threads", "1"],
        capture_output=True, text=True,
    )
    assert r_build.returncode == 0, r_build.stderr

    raw_fq = _make_reads_fastq(gseq)
    payload = gzip.compress(raw_fq) if compressed else raw_fq
    suf = ".fq.gz" if compressed else ".fq"
    reg_fq = tmp_path / f"reads{suf}"
    reg_fq.write_bytes(payload)

    out_reg = tmp_path / "out_reg"
    r_reg = subprocess.run(
        [core, "profile", "--index", str(idx), "--r1", str(reg_fq), "--out-dir", str(out_reg), "--threads", "1"],
        capture_output=True, text=True,
    )
    assert r_reg.returncode == 0, r_reg.stderr

    fifo_fq = tmp_path / f"fifo{suf}"
    os.mkfifo(fifo_fq)

    def _writer() -> None:
        with open(fifo_fq, "wb", buffering=0) as w:
            # Drip 1 byte first to exercise short-read magic sniffing on pipes.
            w.write(payload[:1])
            time.sleep(0.01)
            w.write(payload[1:])

    th = threading.Thread(target=_writer, daemon=True)
    th.start()
    out_fifo = tmp_path / "out_fifo"
    try:
        r_fifo = subprocess.run(
            [core, "profile", "--index", str(idx), "--r1", str(fifo_fq), "--out-dir", str(out_fifo), "--threads", "1"],
            capture_output=True, text=True, timeout=30,
        )
    finally:
        th.join(timeout=5.0)
        assert not th.is_alive()

    assert r_fifo.returncode == 0, r_fifo.stderr
    reg_files = sorted(f.name for f in out_reg.iterdir() if f.is_file())
    fifo_files = sorted(f.name for f in out_fifo.iterdir() if f.is_file())
    assert fifo_files == reg_files and reg_files
    for name in reg_files:
        if name.endswith(".tsv"):
            assert (out_fifo / name).read_text(encoding="utf-8") == (out_reg / name).read_text(encoding="utf-8")
