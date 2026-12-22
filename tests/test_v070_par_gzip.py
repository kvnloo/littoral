"""Regression tests for parallel Pass-3 gzip replay, per-block XXH64 integrity,
BGZF/symlink/FIFO/thread-degrade safety, and std::system_error clean exit-2 handling."""
from __future__ import annotations

import gzip
import json
import os
import platform
import random
import signal
import struct
import subprocess
import sys
import threading
import zlib
from pathlib import Path

import pytest

import littoral
from littoral import _backend

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome


def _native_dir() -> Path:
    return Path(littoral.__file__).resolve().parent / "_native"


def _make_gz_member(
    data: bytes,
    level: int = 6,
    strategy: int = zlib.Z_DEFAULT_STRATEGY,
    extra: bytes = b"",
    fname: bytes = b"",
    fcomment: bytes = b"",
    sync_flush: bool = False,
) -> bytes:
    co = zlib.compressobj(level, zlib.DEFLATED, -15, 8, strategy)
    if sync_flush and len(data) > 1000:
        mid = len(data) // 2
        body = (
            co.compress(data[:mid])
            + co.flush(zlib.Z_SYNC_FLUSH)
            + co.compress(data[mid:])
            + co.flush(zlib.Z_FINISH)
        )
    else:
        body = co.compress(data) + co.flush(zlib.Z_FINISH)
    flg = 0
    hdr = bytearray(struct.pack("<BBBBIBB", 0x1F, 0x8B, 8, 0, 0, 0, 3))
    if extra:
        flg |= 4
        hdr += struct.pack("<H", len(extra)) + extra
    if fname:
        flg |= 8
        hdr += fname + b"\x00"
    if fcomment:
        flg |= 16
        hdr += fcomment + b"\x00"
    hdr[3] = flg
    crc = zlib.crc32(data) & 0xFFFFFFFF
    isize = len(data) & 0xFFFFFFFF
    return bytes(hdr) + body + struct.pack("<II", crc, isize)


def _make_bgzf(raw: bytes, block_size: int = 65536) -> bytes:
    parts = []
    for off in range(0, len(raw), block_size):
        blk = raw[off : off + block_size]
        parts.append(_make_gz_member(blk, level=1, extra=b"BC\x02\x00\x00\x00"))
    return b"".join(parts)


def _build_multi_interval_fixture(tmp_path: Path) -> tuple[str, Path, bytes, bytes, Path, Path]:
    """Build a small 2-species index and > 1.2 MiB uncompressed FASTQ (>= 5 x 256 KiB checkpoints)."""
    core = str(littoral.get_binary())
    rng = random.Random(70011)
    g1 = make_random_genome(60_000, seed=70012)
    g2 = make_random_genome(60_000, seed=70013)
    f1 = tmp_path / "g1.fa"
    f2 = tmp_path / "g2.fa"
    f1.write_text(f">g1\n{g1}\n", encoding="utf-8")
    f2.write_text(f">g2\n{g2}\n", encoding="utf-8")
    mf = tmp_path / "m.tsv"
    mf.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{f1}\t101\t101\t10\t1\tbacteria\t{len(g1)}\tSp1\n"
        f"g2\t{f2}\t102\t102\t10\t1\tbacteria\t{len(g2)}\tSp2\n",
        encoding="utf-8",
    )
    tf = tmp_path / "t.tsv"
    tf.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tfamily\tFam\n10\t1\tgenus\tGen\n"
        "101\t10\tspecies\tSp1\n102\t10\tspecies\tSp2\n",
        encoding="utf-8",
    )
    idx = tmp_path / "db.lit"
    subprocess.run(
        [core, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(idx), "--threads", "2"],
        check=True,
        capture_output=True,
    )
    qual = "I" * 150
    r1_lines = []
    r2_lines = []
    # 4,200 x ~316 B = ~1.33 MiB raw -> 6 x 256 KiB intervals -> full 4-worker parallel Pass-3 replay
    for i in range(4200):
        g = g1 if (i % 2 == 0) else g2
        p = rng.randrange(0, len(g) - 400)
        r1_lines.append(f"@rd_{i:05d}/1\n{g[p:p+150]}\n+\n{qual}\n")
        r2_lines.append(f"@rd_{i:05d}/2\n{g[p+200:p+350]}\n+\n{qual}\n")
    r1_raw = "".join(r1_lines).encode("ascii")
    r2_raw = "".join(r2_lines).encode("ascii")
    r1_gz = tmp_path / "r1.fq.gz"
    r2_gz = tmp_path / "r2.fq.gz"
    r1_gz.write_bytes(gzip.compress(r1_raw, compresslevel=1))
    r2_gz.write_bytes(gzip.compress(r2_raw, compresslevel=1))
    return core, idx, r1_raw, r2_raw, r1_gz, r2_gz


def _assert_4tsv_identical(d1: Path, d2: Path, label: str) -> None:
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (d1 / fn).read_bytes() == (d2 / fn).read_bytes(), f"4-TSV mismatch ({label}) in {fn}"


def test_par_gzip_byte_exact_threads_bgzf_symlink_plain_and_omp_limit(tmp_path: Path) -> None:
    """Stream mode parallel Pass-3 replay is 100% 4-TSV byte-identical across 1t/2t/4t/8t,
    OMP_THREAD_LIMIT=2, BGZF multi-member, symlink, plain FASTQ, PE, and --emit-reads."""
    core, idx, r1_raw, r2_raw, r1_gz, r2_gz = _build_multi_interval_fixture(tmp_path)
    r1_fq = tmp_path / "r1.fq"
    r1_fq.write_bytes(r1_raw)
    r1_bgzf = tmp_path / "r1_bgzf.fq.gz"
    r1_bgzf.write_bytes(_make_bgzf(r1_raw))
    r1_sym = tmp_path / "r1_sym.fq.gz"
    r1_sym.symlink_to(r1_gz)

    def run(r1: Path, od: Path, threads: int, mode: str = "stream", r2: Path | None = None,
            extra: list[str] | None = None, env_extra: dict[str, str] | None = None) -> subprocess.CompletedProcess[str]:
        od.mkdir(parents=True, exist_ok=True)
        cmd = [core, "profile", "--index", str(idx), "--r1", str(r1), "--out-dir", str(od),
               "--threads", str(threads), "--index-mode", mode]
        if r2 is not None:
            cmd += ["--r2", str(r2)]
        if extra:
            cmd += extra
        env = dict(os.environ)
        if env_extra:
            env.update(env_extra)
        return subprocess.run(cmd, env=env, capture_output=True, text=True)

    ref_se = tmp_path / "ref_se_1t"
    assert run(r1_gz, ref_se, 1, "stream").returncode == 0
    for name, r1_p, th, md, env_e in [
        ("se_mmap_4t", r1_gz, 4, "mmap", None),
        ("se_2t", r1_gz, 2, "stream", None),
        ("se_3t", r1_gz, 3, "stream", None),
        ("se_4t", r1_gz, 4, "stream", None),
        ("se_8t", r1_gz, 8, "stream", None),
        ("se_omplim2", r1_gz, 8, "stream", {"OMP_THREAD_LIMIT": "2"}),
        ("se_bgzf_4t", r1_bgzf, 4, "stream", None),
        ("se_sym_4t", r1_sym, 4, "stream", None),
        ("se_plain_4t", r1_fq, 4, "stream", None),
    ]:
        od = tmp_path / name
        res = run(r1_p, od, th, md, env_extra=env_e)
        assert res.returncode == 0, f"{name} failed: {res.stderr}"
        _assert_4tsv_identical(ref_se, od, name)

    # PE parity (1t vs 2t vs 4t vs OMP_THREAD_LIMIT=2)
    ref_pe = tmp_path / "ref_pe_1t"
    assert run(r1_gz, ref_pe, 1, "stream", r2=r2_gz).returncode == 0
    for name, th, env_e in [("pe_2t", 2, None), ("pe_4t", 4, None), ("pe_omplim2", 8, {"OMP_THREAD_LIMIT": "2"})]:
        od = tmp_path / name
        res = run(r1_gz, od, th, "stream", r2=r2_gz, env_extra=env_e)
        assert res.returncode == 0, f"{name} failed: {res.stderr}"
        _assert_4tsv_identical(ref_pe, od, name)

    # --emit-reads / --emit-unclassified parity (1t serial vs 4t parallel Pass 3)
    em_1t = tmp_path / "em_1t"
    em_4t = tmp_path / "em_4t"
    assert run(r1_gz, em_1t, 1, "stream", extra=["--emit-reads", "--emit-unclassified"]).returncode == 0
    assert run(r1_gz, em_4t, 4, "stream", extra=["--emit-reads", "--emit-unclassified"]).returncode == 0
    _assert_4tsv_identical(em_1t, em_4t, "emit")
    assert (em_1t / "reads.tsv").read_bytes() == (em_4t / "reads.tsv").read_bytes()
    assert gzip.decompress((em_1t / "unclassified.fastq.gz").read_bytes()) == gzip.decompress(
        (em_4t / "unclassified.fastq.gz").read_bytes()
    )


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="POSIX FIFO required")
def test_par_gzip_fifo_fallback_stream_mode_byte_identical(tmp_path: Path) -> None:
    """Non-seekable gzipped FIFO in --index-mode stream falls back cleanly to serial streaming."""
    core, idx, _, _, r1_gz, _ = _build_multi_interval_fixture(tmp_path)
    out_reg = tmp_path / "out_reg"
    out_fifo = tmp_path / "out_fifo"
    subprocess.run(
        [core, "profile", "--index", str(idx), "--r1", str(r1_gz), "--out-dir", str(out_reg),
         "--threads", "4", "--index-mode", "stream"],
        check=True, capture_output=True, text=True,
    )
    fifo_p = tmp_path / "r1_fifo.fq.gz"
    os.mkfifo(fifo_p)
    payload = r1_gz.read_bytes()

    def _writer() -> None:
        try:
            with open(fifo_p, "wb", buffering=0) as w:
                w.write(payload)
        except BrokenPipeError:
            pass

    th = threading.Thread(target=_writer, daemon=True)
    th.start()
    res = subprocess.run(
        [core, "profile", "--index", str(idx), "--r1", str(fifo_p), "--out-dir", str(out_fifo),
         "--threads", "4", "--index-mode", "stream"],
        capture_output=True, text=True, timeout=60,
    )
    th.join(timeout=10)
    assert res.returncode == 0, res.stderr
    _assert_4tsv_identical(out_reg, out_fifo, "fifo_stream_4t")


def test_par_gzip_reusable_grid_and_corrupt_rejection(tmp_path: Path) -> None:
    """Direct C++ check: XXH64 test vectors, reusable const Grid across multiple replays,
    mid-interval cancellation, x==y zero-input intervals, and corrupt/truncated rejection."""
    cxx = _backend._pick_compiler()
    zng = _backend._detect_zlib_ng(cxx)
    if zng is not None:
        z_cflags, z_ldflags = zng
        z_defs = ["-DLITTORAL_USE_ZLIB_NG"]
    else:
        z_cflags, z_ldflags = _backend._detect_zlib_fallback()
        z_defs = []

    probe_cpp = tmp_path / "probe_grid.cpp"
    probe_cpp.write_text(
        r"""
#include <cstring>
#include <iostream>
#include <string>
#include <vector>
#include "io_util.hpp"

int main(int argc, char** argv) {
    if (lit::Xxh64::hash("", 0, 0) != 0xef46db3751d8e999ULL) return 10;
    const char* s = "Nobody inspects the spammish repetition";
    if (lit::Xxh64::hash(s, std::strlen(s), 0) != 0xfbcea83c8a378bf1ULL) return 11;
    if (argc < 3) return 0;
    const std::string mode = argv[1];
    const std::string path = argv[2];
    lit::StrictLineReader sr;
    std::string err;
    if (!sr.open(path, err)) return 2;
    lit::GzCheckpointGrid grid;
    if (!sr.enable_gzip_checkpointing(&grid, 4)) return 3;
    std::vector<char> p1;
    char buf[65536];
    while (!sr.is_eof()) {
        size_t got = 0;
        if (!sr.read_chunk(buf, sizeof(buf), got, err)) return 4;
        if (got > 0) p1.insert(p1.end(), buf, buf + got);
        if (got == 0 && sr.is_eof()) break;
    }
    sr.close();
    if (!grid.ready_for_parallel()) return 5;
    if (mode == "bitflip") {
        lit::ParallelGzReplay rep;
        bool mm = false;
        if (!rep.start(path, grid, 4, mm, err)) return 6;
        size_t delivered = 0;
        while (true) {
            size_t got = 0; bool eof = false;
            if (!rep.read_chunk(buf, sizeof(buf), got, eof, err)) {
                rep.stop_and_join();
                return 0; // refused cleanly with zero corrupted bytes delivered!
            }
            for (size_t i = 0; i < got; ++i) {
                if (delivered + i >= p1.size() || buf[i] != p1[delivered + i]) {
                    rep.stop_and_join();
                    return 21; // leaked corrupted byte!
                }
            }
            delivered += got;
            if (eof) break;
        }
        rep.stop_and_join();
        return 20; // failed to detect bit flip!
    }
    // Replay TWICE on the exact same const grid (reusability!) + cancel once mid-stream
    for (int r = 0; r < 2; ++r) {
        lit::ParallelGzReplay rep;
        bool mm = false;
        if (!rep.start(path, grid, 4, mm, err)) return 7;
        std::vector<char> p2;
        while (true) {
            size_t got = 0; bool eof = false;
            if (!rep.read_chunk(buf, sizeof(buf), got, eof, err)) return 8;
            if (got > 0) p2.insert(p2.end(), buf, buf + got);
            if (eof) break;
        }
        rep.stop_and_join();
        if (p2 != p1) return 9;
    }
    {
        lit::ParallelGzReplay rep;
        bool mm = false;
        if (!rep.start(path, grid, 4, mm, err)) return 12;
        size_t got = 0; bool eof = false;
        if (!rep.read_chunk(buf, sizeof(buf), got, eof, err)) return 13;
        rep.cancel();
        rep.stop_and_join();
    }
    return 0;
}
""",
        encoding="utf-8",
    )
    probe_exe = tmp_path / "probe_grid"
    subprocess.run(
        [cxx, "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-pthread",
         *z_defs, "-I", str(_native_dir()), *z_cflags, str(probe_cpp), *z_ldflags, "-o", str(probe_exe)],
        check=True, capture_output=True, text=True,
    )

    rng = random.Random(70021)
    # 1. Zero-input-consumed x==y (2 MiB zeros -> ~2 KiB gz)
    z2m = tmp_path / "zeros_2m.gz"
    z2m.write_bytes(gzip.compress(b"\x00" * (2 * 1024 * 1024), compresslevel=6))
    assert subprocess.run([str(probe_exe), "replay", str(z2m)], capture_output=True).returncode == 0

    # 2. Exact 512 KiB boundary + multi-member empty spans + huge FEXTRA
    rich = b"".join([
        _make_gz_member(b"", level=6),
        _make_gz_member(rng.randbytes(300_000), level=0, extra=b"E" * 16000),
        _make_gz_member(b"", level=1),
        _make_gz_member(rng.randbytes(300_000), level=6, sync_flush=True),
        _make_gz_member(b"", level=6),
    ])
    rich_p = tmp_path / "rich.gz"
    rich_p.write_bytes(rich)
    assert subprocess.run([str(probe_exe), "replay", str(rich_p)], capture_output=True).returncode == 0

    # 3. Corrupt / truncated / bad CRC / trailing junk rejected cleanly
    for name, bad in [
        ("trunc", rich[: len(rich) // 2]),
        ("bad_crc", rich[:-8] + bytes([rich[-8] ^ 1]) + rich[-7:]),
        ("trailing", rich + b"\x00"),
    ]:
        bp = tmp_path / f"bad_{name}.gz"
        bp.write_bytes(bad)
        assert subprocess.run([str(probe_exe), "replay", str(bp)], capture_output=True).returncode != 0


@pytest.mark.skipif(platform.system() != "Linux", reason="LD_PRELOAD pread bit-flip injection is Linux-specific")
def test_par_gzip_pass2_only_bitflip_zero_leak_on_linux(tmp_path: Path) -> None:
    """Pass-2-only bit flips in stored-block & level-6 gzip streams are 100% refused before
    delivering any corrupted byte, and littoral stream Pass 3 exits rc=2 with 0 leftover files."""
    core, idx, _, _, r1_gz, _ = _build_multi_interval_fixture(tmp_path)
    cc = _backend._pick_compiler()
    preload_c = tmp_path / "flip.c"
    preload_c.write_text(
        r"""
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

static atomic_long g_hits = 0;

static ssize_t hook_pread(const char* sym, int fd, void* buf, size_t count, off_t offset) {
    static ssize_t (*real_fn)(int, void*, size_t, off_t) = NULL;
    if (!real_fn) real_fn = (ssize_t(*)(int, void*, size_t, off_t))dlsym(RTLD_NEXT, sym);
    ssize_t r = real_fn(fd, buf, count, offset);
    const char* s_off = getenv("LIT_FLIP_OFF");
    const char* s_sz = getenv("LIT_FLIP_SIZE");
    if (r > 0 && s_off && s_sz) {
        long long tgt = atoll(s_off);
        long long sz = atoll(s_sz);
        struct stat st;
        if (tgt >= (long long)offset && tgt < (long long)offset + (long long)r &&
            fstat(fd, &st) == 0 && (long long)st.st_size == sz) {
            long c = atomic_fetch_add(&g_hits, 1) + 1;
            if (c >= 2) ((unsigned char*)buf)[tgt - offset] ^= 0x10;
        }
    }
    return r;
}

ssize_t pread(int fd, void* buf, size_t count, off_t offset) { return hook_pread("pread", fd, buf, count, offset); }
ssize_t pread64(int fd, void* buf, size_t count, off_t offset) { return hook_pread("pread64", fd, buf, count, offset); }
""",
        encoding="utf-8",
    )
    libflip = tmp_path / "libflip.so"
    subprocess.run([cc, "-x", "c", "-O2", "-shared", "-fPIC", str(preload_c), "-ldl", "-o", str(libflip)], check=True)

    # Also build stored-block gzip of the exact same FASTQ to test stored-block Pass-3 flips
    stored_gz = tmp_path / "r1_stored.fq.gz"
    stored_gz.write_bytes(_make_gz_member(gzip.decompress(r1_gz.read_bytes()), level=0))

    rng = random.Random(70031)
    for target in (r1_gz, stored_gz):
        sz = target.stat().st_size
        for trial in range(12):
            off = rng.randrange(32, sz - 32)
            od = tmp_path / f"od_{target.stem}_{trial}"
            od.mkdir()
            env = dict(os.environ)
            env["LD_PRELOAD"] = str(libflip)
            env["LIT_FLIP_OFF"] = str(off)
            env["LIT_FLIP_SIZE"] = str(sz)
            res = subprocess.run(
                [core, "profile", "--index", str(idx), "--r1", str(target),
                 "--out-dir", str(od), "--threads", "4", "--index-mode", "stream"],
                env=env, capture_output=True, text=True,
            )
            assert res.returncode == 2, f"Expected rc=2 on Pass-3 flip {target.name} off={off}, got {res.returncode}: {res.stderr}"
            assert list(od.iterdir()) == [], f"Leftover files on Pass-3 bit flip: {list(od.iterdir())}"


@pytest.mark.skipif(platform.system() != "Linux", reason="RLIMIT_AS enforcement on binary exec is Linux-specific")
def test_rlimit_as_multithread_system_error_no_sigabrt(tmp_path: Path) -> None:
    """Multi-thread (2t/4t) RLIMIT_AS sweep triggers std::system_error / std::bad_alloc cleanly
    with rc=2, 0 silent SIGABRTs, and 0 leftover files."""
    core, _, _, _, r1_gz, r2_gz = _build_multi_interval_fixture(tmp_path)
    # Add a 4 Mb host sequence so profile reliably exercises tight RLIMIT_AS ceilings
    host_fa = tmp_path / "host4m.fa"
    host_fa.write_text(f">h0\n{make_random_genome(4_000_000, seed=70041)}\n", encoding="utf-8")
    hidx = tmp_path / "hosted.lit"
    subprocess.run(
        [core, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
         "--host", str(host_fa), "--out", str(hidx), "--threads", "2"],
        check=True, capture_output=True,
    )
    cxx = _backend._pick_compiler()
    lim_cpp = tmp_path / "rlim_mt.cpp"
    lim_cpp.write_text(
        r"""
#include <cstdlib>
#include <cstdio>
#include <sys/resource.h>
#include <unistd.h>
int main(int argc, char** argv) {
    if (argc < 3) return 99;
    rlim_t lim = static_cast<rlim_t>(std::strtoull(argv[1], nullptr, 10));
    struct rlimit rl{lim, lim};
    if (setrlimit(RLIMIT_AS, &rl) != 0) { std::perror("setrlimit"); return 98; }
    execvp(argv[2], &argv[2]);
    std::perror("execvp");
    return 97;
}
""",
        encoding="utf-8",
    )
    lim_exe = tmp_path / "rlim_mt"
    subprocess.run([cxx, "-std=c++20", "-O2", str(lim_cpp), "-o", str(lim_exe)], check=True)

    base_mb = None
    for mb in range(16, 513, 4):
        if subprocess.run([str(lim_exe), str(mb * 1024 * 1024), core, "--version"], capture_output=True).returncode == 0:
            base_mb = mb
            break
    assert base_mb is not None

    clean_e2 = 0
    for th in (1, 2, 4):
        for mb in range(base_mb, base_mb + 200, 4):
            od = tmp_path / f"od_t{th}_{mb}"
            od.mkdir()
            pr = subprocess.run(
                [str(lim_exe), str(mb * 1024 * 1024), core, "profile",
                 "--index", str(hidx), "--r1", str(r1_gz), "--r2", str(r2_gz),
                 "--out-dir", str(od), "--threads", str(th), "--index-mode", "stream"],
                capture_output=True, text=True,
            )
            assert pr.returncode != -signal.SIGABRT and pr.returncode != 134, (th, mb, pr.stderr)
            if pr.returncode == 2:
                assert list(od.iterdir()) == [], f"Leftover files at th={th} mb={mb}: {list(od.iterdir())}"
                clean_e2 += 1
            elif pr.returncode == 0:
                break
    assert clean_e2 > 0
