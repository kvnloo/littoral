"""Regression tests for single-pass non-seekable FIFO inputs in StrictLineReader."""
from __future__ import annotations

import gzip
import json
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


def _build_tiny_index(tmp_path: Path) -> tuple[str, Path, str]:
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
    return core, idx, gseq


def _run_profile_via_fifo(
    core: str,
    idx: Path,
    fifo_fq: Path,
    out_dir: Path,
    payload: bytes,
    *,
    drip_first: bool = True,
) -> tuple[subprocess.CompletedProcess[str], list[BaseException], bool]:
    os.mkfifo(fifo_fq)
    write_errs: list[BaseException] = []
    stop_ev = threading.Event()

    def _writer() -> None:
        try:
            with open(fifo_fq, "wb", buffering=0) as w:
                if stop_ev.is_set() or not payload:
                    return
                if drip_first and len(payload) > 1:
                    w.write(payload[:1])
                    time.sleep(0.01)
                    w.write(payload[1:])
                else:
                    w.write(payload)
        except BrokenPipeError:
            return
        except BaseException as exc:  # pragma: no cover
            write_errs.append(exc)

    th = threading.Thread(target=_writer, daemon=True)
    th.start()
    try:
        res = subprocess.run(
            [core, "profile", "--index", str(idx), "--r1", str(fifo_fq), "--out-dir", str(out_dir), "--threads", "1"],
            capture_output=True, text=True, timeout=30,
        )
    finally:
        stop_ev.set()
        if th.is_alive():
            try:
                fd = os.open(fifo_fq, os.O_RDONLY | os.O_NONBLOCK)
                os.close(fd)
            except OSError:
                pass
        th.join(timeout=5.0)
    return res, write_errs, th.is_alive()


def _assert_matches_expected_profile(out_reg: Path, out_fifo: Path, expected_reads: int = 120) -> None:
    for out_dir in (out_reg, out_fifo):
        summary = json.loads((out_dir / "summary.json").read_text(encoding="utf-8"))
        assert summary["n_reads_input"] == expected_reads
        sp_lines = (out_dir / "species.tsv").read_text(encoding="utf-8").strip().splitlines()
        assert len(sp_lines) >= 2 and any("1001" in ln and "Test sp" in ln for ln in sp_lines[1:])

    reg_files = sorted(f.name for f in out_reg.iterdir() if f.is_file())
    fifo_files = sorted(f.name for f in out_fifo.iterdir() if f.is_file())
    assert fifo_files == reg_files and reg_files
    for name in reg_files:
        if name.endswith(".tsv"):
            assert (out_fifo / name).read_text(encoding="utf-8") == (out_reg / name).read_text(encoding="utf-8")


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="POSIX FIFO required")
@pytest.mark.parametrize("mode", ["plain", "gzip", "leading_crlf", "multi_member_gzip"])
def test_profile_reads_non_seekable_fifo_matches_regular_file(tmp_path: Path, mode: str) -> None:
    core, idx, gseq = _build_tiny_index(tmp_path)
    raw_fq = _make_reads_fastq(gseq, n_reads=120)

    if mode == "plain":
        payload, suf = raw_fq, ".fq"
    elif mode == "gzip":
        payload, suf = gzip.compress(raw_fq), ".fq.gz"
    elif mode == "leading_crlf":
        payload, suf = b"\r\n" + raw_fq, ".fq"
    else:
        lines = raw_fq.splitlines(keepends=True)
        half = (len(lines) // 8) * 4
        payload = gzip.compress(b"".join(lines[:half])) + gzip.compress(b"".join(lines[half:]))
        suf = ".fq.gz"

    reg_fq = tmp_path / f"reads_{mode}{suf}"
    reg_fq.write_bytes(payload)
    out_reg = tmp_path / f"out_reg_{mode}"
    r_reg = subprocess.run(
        [core, "profile", "--index", str(idx), "--r1", str(reg_fq), "--out-dir", str(out_reg), "--threads", "1"],
        capture_output=True, text=True,
    )
    assert r_reg.returncode == 0, r_reg.stderr

    out_fifo = tmp_path / f"out_fifo_{mode}"
    r_fifo, write_errs, still_alive = _run_profile_via_fifo(core, idx, tmp_path / f"fifo_{mode}{suf}", out_fifo, payload)
    assert r_fifo.returncode == 0, r_fifo.stderr
    assert not write_errs and not still_alive
    _assert_matches_expected_profile(out_reg, out_fifo, expected_reads=120)


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="POSIX FIFO required")
@pytest.mark.parametrize(
    ("name", "suf", "payload", "expect_zero"),
    [
        ("empty_plain", ".fq", b"", True),
        ("one_byte_plain", ".fq", b"X", False),
        ("bare_gz_magic", ".fq.gz", b"\x1f\x8b", False),
        ("truncated_gz", ".fq.gz", gzip.compress(b"@r0\nACGTACGT\n+\nIIIIIIII\n")[:-6], False),
    ],
)
def test_profile_fifo_edge_and_corrupt_streams(
    tmp_path: Path, name: str, suf: str, payload: bytes, expect_zero: bool
) -> None:
    core, idx, _ = _build_tiny_index(tmp_path)
    out_fifo = tmp_path / f"out_{name}"
    r_fifo, _, still_alive = _run_profile_via_fifo(
        core, idx, tmp_path / f"fifo_{name}{suf}", out_fifo, payload, drip_first=False
    )
    assert not still_alive
    if expect_zero:
        assert r_fifo.returncode == 0, r_fifo.stderr
        summary = json.loads((out_fifo / "summary.json").read_text(encoding="utf-8"))
        assert summary["n_reads_input"] == 0
    else:
        assert r_fifo.returncode == 2, f"expected EXIT_INPUT_ERR (2), got {r_fifo.returncode}: {r_fifo.stderr}"
