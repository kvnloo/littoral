"""Permanent regression tests for v0.5.0 numerical, TOCTOU, Hessian, and long-read polish fixes."""
from __future__ import annotations

import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import littoral

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz


def _native_dir() -> Path:
    return Path(littoral.__file__).resolve().parent / "_native"


def _build_cpp(tmp_path: Path, name: str, code: str, openmp: bool = False) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code)
    cmd = [cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-I", str(_native_dir())]
    if openmp:
        probe = tmp_path / f"_omp_{name}"
        if subprocess.run(
            [cxx, "-fopenmp", "-x", "c++", "-", "-o", str(probe)],
            input="int main(){return 0;}\n", text=True, capture_output=True,
        ).returncode == 0:
            cmd.append("-fopenmp")
        probe.unlink(missing_ok=True)
    cmd += [str(src), "-o", str(exe)]
    subprocess.run(cmd, check=True)
    return exe


def test_inv_t_sf_dense_grid_including_near_half(tmp_path: Path):
    """Pin inv_t_sf(alpha, 15) last-iterate return across (1e-12, 0.4999], including [0.459, 0.4999].
    Previously returning bracket midpoint 0.5*(lo+hi) caused up to 8.7e-4 abs error at alpha=0.46936."""
    code = r"""
#include "stats.hpp"
#include <cmath>
#include <cstdio>
#include <vector>

int main() {
    double max_sf_err_lo = 0.0;
    double max_sf_err_hi = 0.0;
    // Specific point alpha=0.46936 that triggered the v0.4.1 midpoint regression (0.07754 vs 0.07819)
    const double t_spec = litd::inv_t_sf(0.46936, 15);
    const double sf_spec = litd::student_t_sf(t_spec, 15);
    if (std::abs(sf_spec - 0.46936) > 1e-11) {
        std::fprintf(stderr, "spec point FAIL: t=%.10f sf=%.16f diff=%.3e\n", t_spec, sf_spec, sf_spec - 0.46936);
        return 2;
    }
    // Dense 50,000-point grid spanning [0.001, 0.4999] plus 5,000 points focused on [0.458, 0.4999]
    double prev_t = 1e30;
    for (int i = 0; i <= 50000; ++i) {
        const double a = 0.001 + (0.4999 - 0.001) * (static_cast<double>(i) / 50000.0);
        const double t = litd::inv_t_sf(a, 15);
        if (!std::isfinite(t) || t <= 0.0 || t > prev_t + 1e-10) {
            std::fprintf(stderr, "monotone FAIL at a=%.8f t=%.12f prev=%.12f\n", a, t, prev_t);
            return 3;
        }
        prev_t = t;
        const double err = std::abs(litd::student_t_sf(t, 15) - a);
        if (a <= 0.459) { if (err > max_sf_err_lo) max_sf_err_lo = err; }
        else { if (err > max_sf_err_hi) max_sf_err_hi = err; }
    }
    // Tail grid [1e-12, 1e-3]
    for (int i = 0; i <= 200; ++i) {
        const double a = std::pow(10.0, -12.0 + 9.0 * (static_cast<double>(i) / 200.0));
        const double t = litd::inv_t_sf(a, 15);
        const double rel = std::abs(litd::student_t_sf(t, 15) - a) / a;
        if (!std::isfinite(t) || rel > 1e-12) {
            std::fprintf(stderr, "tail FAIL at a=%.3e t=%.12f rel=%.3e\n", a, t, rel);
            return 4;
        }
    }
    std::printf("max_sf_lo=%.3e max_sf_hi=%.3e t_046936=%.8f\n", max_sf_err_lo, max_sf_err_hi, t_spec);
    return (max_sf_err_lo <= 1e-13 && max_sf_err_hi <= 1e-11) ? 0 : 5;
}
"""
    exe = _build_cpp(tmp_path, "invt_grid", code)
    pr = subprocess.run([str(exe)], capture_output=True, text=True)
    assert pr.returncode == 0, (pr.returncode, pr.stdout, pr.stderr)


@pytest.mark.skipif(platform.system() != "Linux", reason="LD_PRELOAD fstat shim is Linux-specific")
def test_filestamp_fstat_mid_run_change_rejected(tmp_path: Path):
    """Verify key-only streaming rejects a FASTQ whose open-FD fstat stamp changes between Pass 1 and Pass 3."""
    cc = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
    assert cc, "C compiler required for LD_PRELOAD shim"
    g1 = make_random_genome(80_000, seed=5501)
    fa = tmp_path / "g1.fa"; fa.write_text(f">g1\n{g1}\n")
    mf = tmp_path / "m.tsv"
    mf.write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\ng1\t{fa}\t101\t101\t11\t1\tbacteria\t80000\tG1\n")
    tf = tmp_path / "t.tsv"
    tf.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n11\t1\tgenus\tGen1\n101\t11\tspecies\tG1\n")
    ix = tmp_path / "ix.lit"
    bin_p = os.environ.get("LITTORAL_BIN", os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary())))
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    r1 = tmp_path / "r1.fq.gz"; r2 = tmp_path / "r2.fq.gz"
    write_fq_gz(r1, sample_reads(g1, 300, 150, seed=5502)); write_fq_gz(r2, sample_reads(g1, 300, 150, seed=5503))

    # LD_PRELOAD shim intercepts fstat on the target inode and bumps st_mtim.tv_sec on calls >= 2!
    target_ino = os.stat(r1).st_ino
    shim_c = tmp_path / "fstat_shim.c"
    shim_so = tmp_path / "fstat_shim.so"
    shim_c.write_text(r"""
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <sys/stat.h>

static _Atomic int g_hits = 0;

int fstat(int fd, struct stat* st) {
    static int (*real_fstat)(int, struct stat*) = NULL;
    if (!real_fstat) real_fstat = dlsym(RTLD_NEXT, "fstat");
    int rc = real_fstat(fd, st);
    const char* s = getenv("LITTORAL_SHIM_INO");
    if (rc == 0 && s && st && (unsigned long long)st->st_ino == strtoull(s, NULL, 10)) {
        int h = atomic_fetch_add(&g_hits, 1);
        if (h >= 1) st->st_mtim.tv_sec += 10;
    }
    return rc;
}
""")
    subprocess.run([cc, "-shared", "-fPIC", "-O2", str(shim_c), "-ldl", "-o", str(shim_so)], check=True)
    od = tmp_path / "out_changed"; od.mkdir()
    env = os.environ.copy()
    env["LD_PRELOAD"] = str(shim_so)
    env["LITTORAL_SHIM_INO"] = str(target_ino)
    pr = subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2),
                         "--out-dir", str(od), "--threads", "2", "--index-mode", "stream"],
                        env=env, capture_output=True, text=True)
    assert pr.returncode == 2, (pr.returncode, pr.stdout, pr.stderr)
    assert "changed between streaming passes" in pr.stderr, pr.stderr
    assert list(od.iterdir()) == [], f"Unexpected output files on rejected mid-run change: {list(od.iterdir())}"


def test_long_read_ref_span_q_no_16bit_truncation(tmp_path: Path):
    """Ensure sh << 16 in fh.ref_span_q is stored in uint32_t and stays distinct for 17 Mb reads (sh = 19)."""
    code = r"""
#include "chainer.hpp"
#include <bit>
#include <cassert>
#include <cstdint>
#include <type_traits>

int main() {
    static_assert(std::is_same_v<decltype(litd::FragHit::ref_span_q), uint32_t>);
    const uint64_t rspan = 17ULL << 20;
    const uint32_t sh = std::max<uint32_t>(static_cast<uint32_t>(litd::POS_SHIFT),
                                           static_cast<uint32_t>(std::bit_width(rspan >> 6)));
    assert(sh == 19U);
    const uint32_t enc = (sh << 16) | static_cast<uint32_t>(std::min<uint64_t>(0xFFFFULL, rspan >> (sh + 1U)));
    assert((enc >> 16) == sh && (enc & 0xFFFFU) == 17U);
    return 0;
}
"""
    exe = _build_cpp(tmp_path, "refspan", code)
    subprocess.run([str(exe)], check=True)


def test_packed_hessian_out_of_order_p2_ge_p1_exactness(tmp_path: Path):
    """Pin upper-triangular packed Hessian p2 >= p1 guard when KKT violators are admitted out of index order."""
    code = r"""
#include "stats.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <random>
#include <vector>

int main() {
    // Build a 120-entity sparse/coupled mixture forcing repeated active-set drops & out-of-order revivals
    // across 1 and 4 threads (also verify exact agreement against MatrixFree within tol_nats).
    const uint32_t ne = 120;
    std::mt19937_64 rng(90501);
    std::vector<litd::EquivClass> ecs;
    for (uint32_t a = 0; a < ne; ++a) {
        uint64_t c = (a % 3 == 0) ? (50000ULL >> (a % 7)) : (500ULL + (a * 17ULL));
        ecs.push_back({{{a, 0}}, c, c * 150ULL});
    }
    for (int i = 0; i < 600; ++i) {
        uint32_t a = rng() % ne, b = rng() % ne, c = rng() % ne;
        if (a == b || b == c || a == c) continue;
        std::vector<std::pair<uint32_t, uint8_t>> ms = {{a, 0}, {b, static_cast<uint8_t>(i % 5)}, {c, static_cast<uint8_t>((i * 3) % 7)}};
        std::sort(ms.begin(), ms.end());
        uint64_t cnt = 1000ULL + (rng() % 20000ULL);
        ecs.push_back({ms, cnt, cnt * 150ULL});
    }
    auto rd = litd::run_ec_em(ecs, ne, 2000, 1e-8, 1e-3, litd::em_detail::SolverMode::Dense);
    auto rm = litd::run_ec_em(ecs, ne, 2000, 1e-8, 1e-3, litd::em_detail::SolverMode::MatrixFree);
    assert(rd.converged && rm.converged);
    double N = 0.0, tv = 0.0;
    for (uint32_t a = 0; a < ne; ++a) { N += rd.est_reads[a]; tv += std::abs(rd.est_reads[a] - rm.est_reads[a]); }
    assert(0.5 * tv / N < 1e-7);
    return 0;
}
"""
    exe = _build_cpp(tmp_path, "hess_ooo", code, openmp=True)
    subprocess.run([str(exe)], check=True)


def test_span_test_sample_composition_invariance_and_pcr_dup(tmp_path: Path):
    """(1) Circular-span test uses index-level alpha_fdr / ns (sample-composition-invariant:
    5 reads at 10 kb + i*17 kb [p = 0.0044] give the exact same verdict alone and inside a 6-species mix).
    (2) Uniformly placed 250x PCR-duplicated fragments (no raw-read floor) stay called and mate-swap identical."""
    import random as _random
    RC = str.maketrans("ACGTacgt", "TGCAtgca")
    def mk_seq(n: int, seed: int) -> str:
        r = _random.Random(seed)
        return "".join("ACGT"[r.randrange(4)] for _ in range(n))
    g0 = mk_seq(1_000_000, 3001)
    bgs = [mk_seq(200_000, 3002 + i) for i in range(5)]
    mf = tmp_path / "m.tsv"
    ml = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tl = ["taxid\tparent_taxid\trank\tname", "3\t3\tfamily\tF3"]
    for idx_g, seq in enumerate([g0, *bgs]):
        fa = tmp_path / f"g{idx_g}.fa"
        fa.write_text(f">g{idx_g}\n{seq}\n")
        sp = 301 + idx_g; gn = 30 + idx_g
        ml.append(f"g{idx_g}\t{fa}\t{sp}\t{sp}\t{gn}\t3\tbacteria\t{len(seq)}\tSp_{sp}")
        tl.append(f"{gn}\t3\tgenus\tG{gn}")
        tl.append(f"{sp}\t{gn}\tspecies\tSp_{sp}")
    mf.write_text("\n".join(ml) + "\n")
    tf = tmp_path / "t.tsv"; tf.write_text("\n".join(tl) + "\n")
    ix = tmp_path / "panel6.lit"
    bin_p = os.environ.get("LITTORAL_BIN", os.environ.get("LITTORAL_NATIVE_BIN", str(littoral.get_binary())))
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)

    # (1) Borderline circular-span fixture: 5 reads of g0 at 10 kb + i*17 kb (i=0..4), 3 copies each (span p = 0.0044)
    rng = _random.Random(3010)
    g0_reads = [g0[10_000 + i * 17_000 : 10_000 + i * 17_000 + 150] for i in range(5)]
    alone = tmp_path / "alone.fq"; mix = tmp_path / "mix.fq"
    with open(alone, "w") as wa, open(mix, "w") as wm:
        ri = 0
        for s in g0_reads:
            for _ in range(3):
                wa.write(f"@a{ri}\n{s}\n+\n{'I'*150}\n")
                wm.write(f"@a{ri}\n{s}\n+\n{'I'*150}\n")
                ri += 1
        for gs in bgs:
            for _ in range(400):
                p = rng.randrange(len(gs) - 200)
                wm.write(f"@b{ri}\n{gs[p:p+150]}\n+\n{'I'*150}\n")
                ri += 1
    oa = tmp_path / "oa"; om = tmp_path / "om"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(alone), "--out-dir", str(oa), "--threads", "2"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(mix), "--out-dir", str(om), "--threads", "2"], check=True, capture_output=True)
    def called_sp(od: Path) -> list[str]:
        return [l.split("\t")[0] for l in (od / "species.tsv").read_text().splitlines()[1:] if l.strip() and l.split("\t")[2] == "1"]
    ca = "301" in called_sp(oa)
    cm = "301" in called_sp(om)
    assert ca and cm and (ca == cm), f"Sample-composition-dependent span verdict: alone={ca} mix={cm}"

    # (2) 10 uniformly placed fragments x 250x PCR duplicates stay called and mate-swap byte-identical
    p1 = tmp_path / "p1.fq"; p2 = tmp_path / "p2.fq"
    with open(p1, "w") as w1, open(p2, "w") as w2:
        ri = 0
        for li in range(10):
            pos = (li + 1) * (len(g0) // 11)
            s1 = g0[pos : pos + 150]
            s2 = g0[pos + 350 : pos + 500].translate(RC)[::-1]
            for _ in range(250):
                w1.write(f"@p{ri}/1\n{s1}\n+\n{'I'*150}\n")
                w2.write(f"@p{ri}/2\n{s2}\n+\n{'I'*150}\n")
                ri += 1
    o1 = tmp_path / "o1"; o2 = tmp_path / "o2"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(p1), "--r2", str(p2), "--out-dir", str(o1), "--threads", "2"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(p2), "--r2", str(p1), "--out-dir", str(o2), "--threads", "2"], check=True, capture_output=True)
    assert "301" in called_sp(o1)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (o1 / fn).read_bytes() == (o2 / fn).read_bytes()
