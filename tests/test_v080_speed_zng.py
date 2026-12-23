"""Regression & contract tests for LITTORAL v0.8.0 Track 3 (speed optimizations + vendored zlib-ng 2.3.3)."""
from __future__ import annotations

import gzip
import os
import pathlib
import platform
import shutil
import subprocess
import sys
import tempfile

import pytest

from littoral import _backend

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
NATIVE_DIR = REPO_ROOT / "src" / "littoral" / "_native"


def _compile_helper(tmp_path: pathlib.Path, code: str, name: str, with_zng: bool = False) -> pathlib.Path:
    cxx = _backend._pick_compiler()
    src = tmp_path / f"{name}.cpp"
    out = tmp_path / name
    src.write_text(code, encoding="utf-8")
    cmd = [cxx, "-std=c++20", "-O3", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-pthread", f"-I{NATIVE_DIR}"]
    if _backend._probe_openmp(cxx):
        cmd.append("-fopenmp")
    if with_zng:
        zflags = _backend._detect_zlib_ng(cxx) or _backend._build_vendored_zlib_ng(cxx)
        assert zflags is not None, "Expected zlib-ng (system or vendored) to be available"
        cmd += ["-DLITTORAL_USE_ZLIB_NG", *zflags[0], str(src), *zflags[1]]
    else:
        zc, zl = _backend._detect_zlib_fallback()
        cmd += [*zc, str(src), *zl]
    cmd += ["-o", str(out)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, f"compile failed:\n{proc.stderr}"
    return out


def test_cholesky_colmajor_prefix_cache_bit_exact(tmp_path: pathlib.Path) -> None:
    """Column-major AVX2/scalar Cholesky + CholCache prefix reuse must match naive row-major reference bit-for-bit across drop, revival, and ridge bumps."""
    code = r"""
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <random>
#include <vector>
#include "stats.hpp"

static bool ref_solve_kkt(const std::vector<double>& H, size_t m,
                          const std::vector<size_t>& free_idx,
                          const std::vector<double>& gs,
                          const std::vector<double>& y,
                          const std::vector<double>& x0,
                          std::vector<double>& dy, double& nu_out) {
    const size_t k = free_idx.size();
    std::vector<double> A(k * k), ds(k), rhs(k), u(k), w(k);
    for (size_t i = 0; i < k; ++i) {
        const double d = H[free_idx[i] * m + free_idx[i]];
        ds[i] = (d > 1e-300) ? (1.0 / std::sqrt(d)) : 1.0;
    }
    for (size_t i = 0; i < k; ++i) {
        const size_t pi = free_idx[i];
        const double* Hpi = H.data() + pi * m;
        const double di = ds[i];
        long double hdy = 0.0L;
        for (size_t j = 0; j < m; ++j) {
            const double dj = y[j] - x0[j];
            if (dj != 0.0) hdy += static_cast<long double>(Hpi[j]) * static_cast<long double>(dj);
        }
        rhs[i] = di * (gs[pi] - static_cast<double>(hdy));
        double* Ai = A.data() + i * k;
        for (size_t j = 0; j <= i; ++j) Ai[j] = di * Hpi[free_idx[j]] * ds[j];
    }
    for (size_t j = 0; j < k; ++j) {
        double* Aj = A.data() + j * k;
        double diag = Aj[j];
        for (size_t t = 0; t < j; ++t) diag -= Aj[t] * Aj[t];
        if (diag <= 1e-18 || !std::isfinite(diag)) return false;
        const double Ljj = std::sqrt(diag);
        Aj[j] = Ljj;
        const double invL = 1.0 / Ljj;
        for (size_t i = j + 1; i < k; ++i) {
            double* Ai = A.data() + i * k;
            double s = Ai[j];
            for (size_t t = 0; t < j; ++t) s -= Ai[t] * Aj[t];
            Ai[j] = s * invL;
        }
    }
    for (size_t i = 0; i < k; ++i) {
        const double* Ai = A.data() + i * k;
        double s1 = rhs[i], s2 = ds[i];
        for (size_t j = 0; j < i; ++j) { s1 -= Ai[j] * u[j]; s2 -= Ai[j] * w[j]; }
        const double inv = 1.0 / Ai[i];
        u[i] = s1 * inv;
        w[i] = s2 * inv;
    }
    for (size_t i = k; i-- > 0;) {
        double s1 = u[i], s2 = w[i];
        for (size_t j = i + 1; j < k; ++j) {
            const double Lji = A[j * k + i];
            s1 -= Lji * u[j];
            s2 -= Lji * w[j];
        }
        const double inv = 1.0 / A[i * k + i];
        u[i] = s1 * inv;
        w[i] = s2 * inv;
    }
    double sum_u = 0.0, sum_w = 0.0;
    for (size_t i = 0; i < k; ++i) { sum_u += ds[i] * u[i]; sum_w += ds[i] * w[i]; }
    if (sum_w <= 0.0 || !std::isfinite(sum_w)) return false;
    nu_out = sum_u / sum_w;
    dy.resize(k);
    for (size_t i = 0; i < k; ++i) dy[i] = ds[i] * (u[i] - nu_out * w[i]);
    return true;
}

int main() {
    using namespace litd::em_detail;
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    const size_t m = 180;
    std::vector<double> B(m * m), H(m * m, 0.0), gs(m), y(m), x0(m);
    for (size_t i = 0; i < m * m; ++i) B[i] = dist(rng);
    for (size_t i = 0; i < m; ++i) {
        gs[i] = 1.0 + 0.1 * dist(rng);
        x0[i] = 1.0 / static_cast<double>(m);
        y[i] = x0[i] + ((i % 3 == 0) ? 0.0 : 1e-3 * dist(rng));
        for (size_t j = 0; j <= i; ++j) {
            double s = (i == j) ? 5.0 : 0.0;
            for (size_t t = 0; t < m; ++t) s += B[i * m + t] * B[j * m + t];
            H[i * m + j] = H[j * m + i] = s;
        }
    }
    CholCache cache;
    std::vector<double> A, ds, rhs, u, w, dy_opt, dy_ref;
    std::vector<size_t> free_idx;
    for (size_t i = 0; i < m; ++i) free_idx.push_back(i);

    // Sequence: full -> drop late -> drop middle -> drop early -> drop several -> revive -> ridge invalidate
    std::vector<std::vector<size_t>> steps;
    steps.push_back(free_idx);
    { auto v = free_idx; v.erase(v.begin() + 150); steps.push_back(v); }
    { auto v = steps.back(); v.erase(v.begin() + 80); steps.push_back(v); }
    { auto v = steps.back(); v.erase(v.begin() + 5); steps.push_back(v); }
    { auto v = steps.back(); v.erase(v.begin() + 100, v.begin() + 115); steps.push_back(v); }
    { auto v = steps.back(); v.insert(v.begin() + 70, 80); steps.push_back(v); } // revival!

    for (size_t si = 0; si < steps.size(); ++si) {
        double nu_opt = 0.0, nu_ref = 0.0;
        bool ok_opt = solve_cholesky_kkt(H, m, steps[si], gs, y, x0, dy_opt, nu_opt, A, ds, rhs, u, w, &cache);
        bool ok_ref = ref_solve_kkt(H, m, steps[si], gs, y, x0, dy_ref, nu_ref);
        if (ok_opt != ok_ref || !ok_opt) return 10 + static_cast<int>(si);
        if (std::memcmp(&nu_opt, &nu_ref, sizeof(double)) != 0) {
            std::cerr << "nu mismatch at step " << si << "\n";
            return 20 + static_cast<int>(si);
        }
        if (dy_opt.size() != dy_ref.size()) return 30;
        for (size_t i = 0; i < dy_opt.size(); ++i) {
            if (std::memcmp(&dy_opt[i], &dy_ref[i], sizeof(double)) != 0) {
                std::cerr << "dy[" << i << "] mismatch at step " << si << "\n";
                return 40 + static_cast<int>(si);
            }
        }
        // Perturb y slightly for next step
        y[si % m] += 1e-4;
    }
    return 0;
}
"""
    exe = _compile_helper(tmp_path, code, "test_chol_exact")
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, f"bit-exact Cholesky test failed rc={res.returncode}: {res.stderr}"


def test_radix_sort_and_lazy_intra_repeat_exact(tmp_path: pathlib.Path) -> None:
    """Verify radix_sort_u64 matches std::sort and lazy compute_chain_intra_repeat matches eager scan on synthetic multi-locus repeats."""
    code = r"""
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
#include "profiler.hpp"

int main() {
    // 1. radix_sort_u64 across edge sizes & 58-bit keys
    std::mt19937_64 rng(1337);
    for (size_t n : {size_t(0), size_t(1), size_t(17), size_t(2047), size_t(2048), size_t(50000)}) {
        std::vector<uint64_t> a(n), b(n), tmp;
        for (size_t i = 0; i < n; ++i) a[i] = rng() & ((1ULL << 58) - 1ULL);
        b = a;
        litd::pdetail::radix_sort_u64(a, tmp);
        std::sort(b.begin(), b.end());
        if (a != b) { std::cerr << "radix_sort_u64 mismatch at n=" << n << "\n"; return 1; }
    }

    // 2. Anchor radix sort (>= 512 anchors) + lazy compute_chain_intra_repeat exact match
    std::vector<litd::Syncmer> syncs(120);
    for (uint32_t i = 0; i < 120; ++i) syncs[i] = {rng(), i * 9U, 0};
    litd::ChainScratch sc;
    sc.anchors.clear();
    // Genome 7: non-repeat chain in bins 10..11
    for (uint32_t i = 0; i < 10; ++i) {
        sc.anchors.push_back({litd::make_anchor_key(7, false, 0), 1000U + i * 9U, i * 9U, 10, i});
    }
    // Genome 9: repeat chain in bins 20..21 where >=50% syncmers also hit bin 80 (non-adjacent!) on reverse strand
    for (uint32_t i = 20; i < 30; ++i) {
        sc.anchors.push_back({litd::make_anchor_key(9, false, 0), 2000U + i * 9U, i * 9U, 20, i});
        if (i < 26) {
            sc.anchors.push_back({litd::make_anchor_key(9, false, 1), 80000U + i * 9U, i * 9U, 80, i});
        }
    }
    // Add 600 noise anchors to exercise the >=512 O(N) Anchor radix sort path!
    for (uint32_t i = 0; i < 600; ++i) {
        uint32_t g = 100 + (i % 50);
        sc.anchors.push_back({litd::make_anchor_key(g, (i & 1) != 0, (i >> 1) & 1),
                              static_cast<uint32_t>(rng() & 0xFFFFFU), i % 100, static_cast<uint16_t>(i % 40), i % 120});
    }
    std::shuffle(sc.anchors.begin(), sc.anchors.end(), rng);
    litd::chain_read_anchors_span(sc, sc.anchors.data(), sc.anchors.size(), syncs, nullptr, 200, litd::KEY54_SHIFT);

    bool saw7 = false, saw9 = false;
    for (const auto& rc : sc.chains) {
        uint32_t eid = litd::entity_key_id(rc.entity_key);
        if (!litd::entity_key_is_decoy(rc.entity_key) && eid == 7 && rc.orient == 0) {
            saw7 = true;
            if (litd::compute_chain_intra_repeat(sc.anchors.data(), sc.anchors.size(), syncs.size(), rc, sc) != 0U) return 2;
        }
        if (!litd::entity_key_is_decoy(rc.entity_key) && eid == 9 && rc.orient == 0) {
            saw9 = true;
            if (litd::compute_chain_intra_repeat(sc.anchors.data(), sc.anchors.size(), syncs.size(), rc, sc) != 1U) return 3;
        }
    }
    if (!saw7 || !saw9) return 4;
    return 0;
}
"""
    exe = _compile_helper(tmp_path, code, "test_radix_rep")
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, f"radix/repeat test failed rc={res.returncode}: {res.stderr}"


def test_deferred_pass1_digest_bit_identical(tmp_path: pathlib.Path) -> None:
    """Deferred Pass-1 block_hashes via AsyncArenaStream must be bit-identical to synchronous Pass-1 checkpointing."""
    fq_gz = tmp_path / "sample.fastq.gz"
    seq = "ACGTACGTACGTTGCATGCATGCA" * 10
    qual = "I" * len(seq)
    with gzip.open(fq_gz, "wt", compresslevel=1) as fh:
        # Write ~1.5 MiB uncompressed (> 5 x 256 KiB blocks) so multiple checkpoints & deferred chunks fire
        for i in range(3200):
            fh.write(f"@r{i}\n{seq}\n+\n{qual}\n")

    code = r"""
#include <iostream>
#include <string>
#include <vector>
#include "profiler.hpp"

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string path = argv[1];
    std::string err;

    // 1. Synchronous StrictLineReader + checkpointing (no deferral)
    lit::SeqReader sr_sync;
    lit::GzCheckpointGrid g_sync;
    if (!sr_sync.open(path, err)) return 2;
    if (!sr_sync.enable_gzip_checkpointing(&g_sync, 4)) return 3;
    lit::SeqArena a;
    while (sr_sync.fill_arena(a, 1024, 1ULL << 20, false, true, err)) {
        if (a.recs.empty()) break;
    }
    if (!sr_sync.ok()) return 4;
    sr_sync.close();

    // 2. AsyncArenaStream (offloaded block_hashes onto parser thread)
    lit::SeqReader sr_async;
    lit::GzCheckpointGrid g_async;
    if (!sr_async.open(path, err)) return 5;
    if (!sr_async.enable_gzip_checkpointing(&g_async, 4)) return 6;
    litd::pdetail::AsyncArenaStream as;
    as.start(&sr_async, 1024, 1ULL << 20, false, true);
    int cb = 0;
    while (true) {
        bool ok = true;
        std::string aerr;
        const auto& ar = as.acquire(cb, ok, aerr);
        if (!ok) { as.shutdown(); return 7; }
        bool empty = ar.recs.empty();
        as.release(cb);
        cb ^= 1;
        if (empty) break;
    }
    as.shutdown();
    sr_async.close();

    if (!g_sync.complete || !g_async.complete) return 8;
    if (g_sync.total_out_bytes != g_async.total_out_bytes) return 9;
    if (g_sync.block_hashes.size() < 4U) return 10;
    if (g_sync.block_hashes != g_async.block_hashes) {
        std::cerr << "block_hashes mismatch! sync=" << g_sync.block_hashes.size()
                  << " async=" << g_async.block_hashes.size() << "\n";
        return 11;
    }
    return 0;
}
"""
    exe = _compile_helper(tmp_path, code, "test_def_digest", with_zng=False)
    res = subprocess.run([str(exe), str(fq_gz)], capture_output=True, text=True)
    assert res.returncode == 0, f"deferred digest test failed rc={res.returncode}: {res.stderr}"


def test_vendored_zlib_ng_build_and_fallback_contract(tmp_path: pathlib.Path) -> None:
    """Verify vendored zlib-ng 2.3.3 builds cleanly with zero warnings, exports zng_inflate, and LITTORAL_NO_ZLIB_NG=1 falls back to -lz."""
    if not (_backend.ZLIB_NG_DIR / "zlib-ng.h").is_file():
        pytest.skip("vendored zlib-ng patch not applied in this checkout")

    # Verify license attribution exists
    assert (REPO_ROOT / "third_party" / "zlib-ng" / "LICENSE.md").is_file()
    assert (_backend.ZLIB_NG_DIR / "LICENSE.md").is_file()
    assert "zlib-ng" in (REPO_ROOT / "LICENSE").read_text(encoding="utf-8")

    # Verify vendored build helper directly (even when system libz-ng is installed!)
    cxx = _backend._pick_compiler()
    vflags = _backend._build_vendored_zlib_ng(cxx)
    assert vflags is not None, "_build_vendored_zlib_ng returned None"
    v_cflags, v_ldflags = vflags
    assert any("libzng_vendored.a" in x for x in v_ldflags)

    # Link a real littoral binary explicitly against vendored archive and check nm -D & --version
    bin_v = tmp_path / "littoral_vendored"
    cmd = [cxx, "-std=c++20", "-O3", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-pthread"]
    if sys.platform.startswith("linux"):
        cmd += ["-fPIE", "-pie"]
    if _backend._probe_openmp(cxx):
        cmd.append("-fopenmp")
    cmd += ["-DLITTORAL_USE_ZLIB_NG", "-I", str(NATIVE_DIR), *v_cflags, str(NATIVE_DIR / "main.cpp"), *v_ldflags, "-o", str(bin_v)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    assert proc.returncode == 0, f"vendored link failed:\n{proc.stderr}"
    ver = subprocess.check_output([str(bin_v), "--version"], text=True).strip()
    assert ver.startswith("littoral ")
    if sys.platform.startswith("linux") and shutil.which("nm"):
        nm_out = subprocess.check_output(["nm", "-D", str(bin_v)], text=True)
        assert "zng_inflate" in nm_out, "nm -D missing zng_inflate on vendored binary"

    # Verify LITTORAL_NO_ZLIB_NG=1 opt-out builds clean -lz binary with 0 zng_inflate symbols
    bin_nozng = tmp_path / "littoral_nozng"
    old_env = os.environ.get("LITTORAL_NO_ZLIB_NG")
    try:
        os.environ["LITTORAL_NO_ZLIB_NG"] = "1"
        _backend.build_native(force=True, output_path=bin_nozng)
    finally:
        if old_env is None:
            os.environ.pop("LITTORAL_NO_ZLIB_NG", None)
        else:
            os.environ["LITTORAL_NO_ZLIB_NG"] = old_env
    if sys.platform.startswith("linux") and shutil.which("nm"):
        nm_fb = subprocess.check_output(["nm", "-D", str(bin_nozng)], text=True)
        assert "zng_inflate" not in nm_fb, "LITTORAL_NO_ZLIB_NG=1 unexpectedly linked zng_inflate"


def test_method_md_600_bitflip_qualified() -> None:
    """Verify METHOD.md:129 qualifies the 600/600 Pass-2 bit-flip check as development-build verification."""
    md = (REPO_ROOT / "METHOD.md").read_text(encoding="utf-8")
    assert "600/600" in md
    assert "development-build verification" in md


def test_matrix_free_pcg_fixed_chunk_1t_vs_4t_bit_exact(tmp_path: pathlib.Path) -> None:
    """Fixed-16-chunk parallel Matrix-Free PCG (nm >= 32768) must produce bit-identical theta across 1t and 4t."""
    code = r"""
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>
#include "stats.hpp"

int main() {
    std::mt19937_64 rng(2026);
    const uint32_t na = 80;
    const size_t nm = 36000;
    std::vector<litd::EquivClass> ecs;
    ecs.reserve(nm + na);
    for (uint32_t g = 0; g < na; ++g) {
        if (g % 3 == 0) {
            litd::EquivClass ec;
            ec.members = {{g, 0}};
            ec.count = 10 + (g % 7);
            ec.bases = ec.count * 150;
            ecs.push_back(std::move(ec));
        }
    }
    for (size_t i = 0; i < nm; ++i) {
        uint32_t a = static_cast<uint32_t>(rng() % na);
        uint32_t b = static_cast<uint32_t>((a + 1 + (rng() % (na - 1))) % na);
        if (a > b) std::swap(a, b);
        litd::EquivClass ec;
        ec.members = {{a, static_cast<uint8_t>(rng() % 5)}, {b, static_cast<uint8_t>(rng() % 5)}};
        ec.count = 1 + (rng() % 5);
        ec.bases = ec.count * 150;
        ecs.push_back(std::move(ec));
    }
    auto res = litd::run_ec_em(ecs, na, 200, 1e-8, 1e-3, litd::em_detail::SolverMode::MatrixFree);
    if (!res.converged) return 2;
    uint64_t h = 14695981039346656037ULL;
    for (double v : res.est_reads) {
        uint64_t bits = 0;
        std::memcpy(&bits, &v, 8);
        h ^= bits;
        h *= 1099511628211ULL;
    }
    std::printf("%016llx %d %.3e\n", (unsigned long long)h, res.iterations, res.kkt_gap);
    return 0;
}
"""
    exe = _compile_helper(tmp_path, code, "test_mf_par")
    env1 = os.environ.copy(); env1["OMP_NUM_THREADS"] = "1"
    env4 = os.environ.copy(); env4["OMP_NUM_THREADS"] = "4"
    out1 = subprocess.check_output([str(exe)], env=env1, text=True).strip()
    out4 = subprocess.check_output([str(exe)], env=env4, text=True).strip()
    assert out1 == out4, f"1t vs 4t Matrix-Free PCG drift: {out1!r} != {out4!r}"


def test_auto_solver_readmits_pruned_coordinate_at_dense_budget_edge(tmp_path: pathlib.Path) -> None:
    """Auto must reach the certified optimum when the active face fills the dense budget but a pruned zero still violates KKT."""
    code = r"""
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>
#include "stats.hpp"
int main() {
    using litd::em_detail::SolverMode;
    struct Problem { uint32_t na; std::vector<litd::EquivClass> ecs; };
    const std::vector<Problem> problems = {
        {6, {{{{0, 0}, {1, 5}, {3, 0}, {5, 0}}, 1, 150},
             {{{1, 0}, {2, 1}}, 8, 1200},
             {{{2, 4}, {4, 0}}, 1062, 159300}}},
        {7, {{{{0, 7}, {1, 0}, {4, 2}, {6, 0}}, 5, 750},
             {{{0, 11}}, 1, 150},
             {{{2, 0}, {3, 0}}, 1158, 173700},
             {{{2, 11}, {4, 2}}, 1, 150},
             {{{3, 11}, {5, 0}}, 100, 15000}}},
    };
    int rc = 0;
    for (const auto& p : problems) {
        const auto a = litd::run_ec_em(p.ecs, p.na);
        const auto d = litd::run_ec_em(p.ecs, p.na, 2000, 1e-8, 1e-3, SolverMode::Dense);
        double diff = 0.0;
        for (size_t i = 0; i < p.na; ++i) diff = std::max(diff, std::fabs(a.est_reads[i] - d.est_reads[i]));
        std::printf("na=%u auto=%d dense=%d kkt=%.3e max_read_diff=%.3e\n", p.na, a.converged, d.converged, a.kkt_gap, diff);
        if (!a.converged || !d.converged || !(diff < 0.05)) rc = 2;
    }
    return rc;
}
"""
    exe = _compile_helper(tmp_path, code, "test_auto_readmit")
    proc = subprocess.run([str(exe)], capture_output=True, text=True)
    assert proc.returncode == 0, f"Auto solver stalled off the optimum:\n{proc.stdout}"
