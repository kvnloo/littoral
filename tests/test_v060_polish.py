"""Permanent regression tests for v0.6.0 polish: std::bad_alloc exit 2, --query-side-decoys help,
zlib-ng auto-detection/fallback, and forced-spill EFBIG clean exit."""
from __future__ import annotations

import os
import platform
import shutil
import signal
import subprocess
import sys
from pathlib import Path

import pytest

import littoral
from littoral import _backend

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz


def _native_dir() -> Path:
    return Path(littoral.__file__).resolve().parent / "_native"


def _build_mini_fixture(tmp_path: Path) -> tuple[Path, Path, Path, Path, Path]:
    g = make_random_genome(80_000, seed=6001)
    gfa = tmp_path / "g.fa"
    gfa.write_text(f">g\n{g}\n", encoding="utf-8")
    mf = tmp_path / "m.tsv"
    mf.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g\t{gfa}\t101\t101\t10\t1\tbacteria\t{len(g)}\tG\n",
        encoding="utf-8",
    )
    tf = tmp_path / "t.tsv"
    tf.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tfamily\tF\n10\t1\tgenus\tGen\n101\t10\tspecies\tG\n",
        encoding="utf-8",
    )
    idx = tmp_path / "mini.lit"
    bin_p = str(littoral.get_binary())
    subprocess.run(
        [bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(idx), "--threads", "2"],
        check=True,
        capture_output=True,
    )
    r1 = tmp_path / "r1.fq.gz"
    r2 = tmp_path / "r2.fq.gz"
    write_fq_gz(r1, sample_reads(g, 300, 150, seed=6002))
    write_fq_gz(r2, sample_reads(g, 300, 150, seed=6003))
    return idx, r1, r2, mf, tf


def test_query_side_decoys_help_documents_non_identity_and_mmap_stream_parity():
    """Both Python CLI --help and native binary --help note --query-side-decoys output parity clearly."""
    py_help = subprocess.run(
        [sys.executable, "-m", "littoral.cli", "--help"],
        capture_output=True,
        text=True,
        check=True,
    )
    bin_help = subprocess.run(
        [str(littoral.get_binary()), "build", "--help"],
        capture_output=True,
        text=True,
        check=True,
    )
    for out in (py_help.stdout, bin_help.stdout):
        assert "--query-side-decoys" in out
        assert "not" in out and "byte-identical" in out
        assert "mmap == stream" in out


def test_main_catches_std_bad_alloc_clean_exit_2_and_zero_leftovers(tmp_path: Path):
    """Portable (Linux & macOS) test: std::bad_alloc inside littoral exits cleanly with rc=2 and 0 leftovers."""
    idx, r1, r2, mf, tf = _build_mini_fixture(tmp_path)
    cxx = _backend._pick_compiler()
    hook_cpp = tmp_path / "oom_hook.cpp"
    hook_cpp.write_text(
        r"""
#include <cstdlib>
#include <new>

namespace {
size_t oom_threshold() noexcept {
    static const size_t lim = []() noexcept -> size_t {
        const char* s = std::getenv("LITTORAL_TEST_OOM_BYTES");
        if (!s || *s == '\0') return 0;
        return static_cast<size_t>(std::strtoull(s, nullptr, 10));
    }();
    return lim;
}
} // namespace

void* operator new(std::size_t n) {
    const size_t lim = oom_threshold();
    if (lim > 0 && n >= lim) throw std::bad_alloc();
    if (n == 0) n = 1;
    void* p = std::malloc(n);
    if (!p) throw std::bad_alloc();
    return p;
}

void* operator new[](std::size_t n) {
    return ::operator new(n);
}

void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
""",
        encoding="utf-8",
    )
    exe = tmp_path / "littoral_oom_test"
    z_cflags, z_ldflags = _backend._detect_zlib_fallback()
    cmd = [
        cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-pthread",
        "-I", str(_native_dir()), *z_cflags,
        str(_native_dir() / "main.cpp"), str(hook_cpp),
        *z_ldflags, "-o", str(exe),
    ]
    subprocess.run(cmd, check=True, capture_output=True, text=True)

    # 0. Profile mmap mode OOM (hits worker-thread arena alloc) -> clean exit 2, stderr message, 0 leftover TSVs
    od_m = tmp_path / "od_oom_mmap"
    od_m.mkdir()
    pr_m = subprocess.run(
        [str(exe), "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2),
         "--out-dir", str(od_m), "--threads", "1", "--index-mode", "mmap"],
        env=dict(os.environ, LITTORAL_TEST_OOM_BYTES="524288"),
        capture_output=True,
        text=True,
    )
    assert pr_m.returncode == 2, (pr_m.returncode, pr_m.stdout, pr_m.stderr)
    assert "out of memory" in pr_m.stderr.lower(), pr_m.stderr
    assert list(od_m.iterdir()) == [], f"Leftover files in out_dir on mmap bad_alloc: {list(od_m.iterdir())}"

    # 1. Profile stream mode OOM -> clean exit 2, stderr message, 0 leftover TSVs
    od_s = tmp_path / "od_oom_stream"
    od_s.mkdir()
    pr_s = subprocess.run(
        [str(exe), "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2),
         "--out-dir", str(od_s), "--threads", "1", "--index-mode", "stream"],
        env=dict(os.environ, LITTORAL_TEST_OOM_BYTES="1048576"),
        capture_output=True,
        text=True,
    )
    assert pr_s.returncode == 2, (pr_s.returncode, pr_s.stdout, pr_s.stderr)
    assert "out of memory" in pr_s.stderr.lower(), pr_s.stderr
    assert list(od_s.iterdir()) == [], f"Leftover files in out_dir on stream bad_alloc: {list(od_s.iterdir())}"

    # 2. Build mode OOM -> clean exit 2, stderr message, no output index created
    out_ix = tmp_path / "oom_build.lit"
    pr_b = subprocess.run(
        [str(exe), "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(out_ix), "--threads", "1"],
        env=dict(os.environ, LITTORAL_TEST_OOM_BYTES="1048576"),
        capture_output=True,
        text=True,
    )
    assert pr_b.returncode == 2, (pr_b.returncode, pr_b.stdout, pr_b.stderr)
    assert "out of memory" in pr_b.stderr.lower(), pr_b.stderr
    assert not out_ix.exists(), "Build OOM should not leave a finalized index file"


@pytest.mark.skipif(platform.system() != "Linux", reason="RLIMIT_AS enforcement on binary exec is Linux-specific")
def test_rlimit_as_oom_clean_exit_2_on_linux(tmp_path: Path):
    """On Linux, hitting an allocation failure under RLIMIT_AS exits cleanly with rc=2 (not SIGABRT) and 0 leftovers."""
    _, r1, r2, man, tax = _build_mini_fixture(tmp_path)
    # Build a hosted index (~4 Mb random host -> ~1 MiB Bloom + 8 MiB prefix) so `profile` reliably exceeds
    # minimal `--version` startup VmSize across both slim and container Linux hosts.
    host_fa = tmp_path / "host.fa"
    host_fa.write_text(f">h0\n{make_random_genome(4_000_000, seed=60601)}\n", encoding="utf-8")
    idx = tmp_path / "hosted.lit"
    bin_p = str(littoral.get_binary())
    subprocess.run(
        [bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax), "--host", str(host_fa), "--out", str(idx), "--threads", "2"],
        check=True,
        capture_output=True,
    )
    cxx = _backend._pick_compiler()
    lim_cpp = tmp_path / "rlim_exec.cpp"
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
    lim_exe = tmp_path / "rlim_exec"
    subprocess.run([cxx, "-std=c++20", "-O2", str(lim_cpp), "-o", str(lim_exe)], check=True)

    # Find the smallest 4 MiB step where `littoral --version` execs cleanly, then test `littoral profile`
    # across tight RLIMIT_AS caps above that startup floor (never SIGABRT, clean exit 2 on OOM).
    base_mb = None
    for mb in range(16, 513, 4):
        pr_v = subprocess.run(
            [str(lim_exe), str(mb * 1024 * 1024), bin_p, "--version"],
            capture_output=True,
            text=True,
        )
        if pr_v.returncode == 0:
            base_mb = mb
            break
    assert base_mb is not None, "Could not find minimal RLIMIT_AS for littoral --version"

    hit_clean_oom = False
    for mb in range(base_mb, base_mb + 200, 4):
        od = tmp_path / f"od_as_{mb}"
        od.mkdir()
        pr = subprocess.run(
            [str(lim_exe), str(mb * 1024 * 1024), bin_p, "profile",
             "--index", str(idx), "--r1", str(r1), "--r2", str(r2),
             "--out-dir", str(od), "--threads", "1", "--index-mode", "stream"],
            capture_output=True,
            text=True,
        )
        assert pr.returncode != -signal.SIGABRT, (mb, pr.stderr)
        if pr.returncode == 2 and "out of memory" in pr.stderr.lower():
            assert list(od.iterdir()) == [], f"Leftover files under RLIMIT_AS={mb} MiB: {list(od.iterdir())}"
            hit_clean_oom = True
            break
        if pr.returncode == 0:
            break
    assert hit_clean_oom, f"Expected RLIMIT_AS sweep from {base_mb} MiB to trigger clean exit-2 std::bad_alloc OOM"

def test_zlib_ng_detection_and_fallback_byte_identical(tmp_path: Path):
    """_backend.build_native builds cleanly with LITTORAL_NO_ZLIB_NG=1 (-lz) and default auto-detect,
    and both binaries produce byte-identical 4-TSV outputs on gzipped FASTQ."""
    idx, r1, r2, _, _ = _build_mini_fixture(tmp_path)
    bin_default = tmp_path / "lit_default"
    bin_nozng = tmp_path / "lit_nozng"

    old_env = os.environ.get("LITTORAL_NO_ZLIB_NG")
    try:
        os.environ.pop("LITTORAL_NO_ZLIB_NG", None)
        _backend.build_native(force=True, output_path=bin_default)
        os.environ["LITTORAL_NO_ZLIB_NG"] = "1"
        _backend.build_native(force=True, output_path=bin_nozng)
    finally:
        if old_env is None:
            os.environ.pop("LITTORAL_NO_ZLIB_NG", None)
        else:
            os.environ["LITTORAL_NO_ZLIB_NG"] = old_env

    o1 = tmp_path / "o_def"
    o2 = tmp_path / "o_nozng"
    subprocess.run([str(bin_default), "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o1), "--threads", "2", "--index-mode", "stream"], check=True, capture_output=True)
    subprocess.run([str(bin_nozng), "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o2), "--threads", "2", "--index-mode", "stream"], check=True, capture_output=True)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (o1 / fn).read_bytes() == (o2 / fn).read_bytes(), f"zlib vs default mismatch on {fn}"
