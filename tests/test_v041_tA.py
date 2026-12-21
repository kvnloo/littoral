# Permanent regression tests for LITTORAL v0.4.1 v0.4.1 heap/spill/eviction (polish, heap compaction, spill reduction, fadvise).
from __future__ import annotations

import os
import platform
import resource
import signal
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import littoral

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, mutate_seq, sample_reads, write_fq_gz


def _native_dir() -> Path:
    return Path(littoral.__file__).resolve().parent / "_native"


def _build_cpp(tmp_path: Path, name: str, code: str, openmp: bool = False) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code, encoding="utf-8")
    cmd = [cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-I", str(_native_dir())]
    if openmp:
        probe = tmp_path / f"_omp_{name}"
        if subprocess.run(
            [cxx, "-fopenmp", "-x", "c++", "-", "-o", str(probe)],
            input="int main(){return 0;}\n", text=True, capture_output=True,
        ).returncode == 0:
            cmd.append("-fopenmp")
        probe.unlink(missing_ok=True)
    zng_inc = next(
        (str(p) for p in [os.environ.get("CONDA_PREFIX"), sys.prefix, Path(cxx).resolve().parent.parent]
         if p and (Path(p) / "include" / "zlib-ng.h").exists()),
        None,
    )
    if zng_inc:
        cmd += ["-DLITTORAL_USE_ZLIB_NG", "-I", str(Path(zng_inc) / "include"), str(src),
                "-L", str(Path(zng_inc) / "lib"), f"-Wl,-rpath,{Path(zng_inc) / 'lib'}", "-lz-ng", "-lpthread", "-o", str(exe)]
    else:
        cmd += [str(src), "-lz", "-lpthread", "-o", str(exe)]
    subprocess.run(cmd, check=True)
    return exe


def test_inv_t_sf_accuracy_and_jackknife_alpha_rank_wiring(tmp_path: Path):
    code = r'''
#include "stats.hpp"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <vector>

int main() {
    using namespace litd;
    struct Ref { double a; double ref; };
    const Ref refs[] = {
        {1e-10, 14.968364341187279},
        {1e-9,  12.692733381138854},
        {1e-8,  10.714732022790736},
        {1e-7,   8.986321108522462},
        {1e-6,   7.464384940096372},
        {1e-5,   6.108867895025443},
        {1e-4,   4.879998288424447},
        {1e-3,   3.732834425310900},
        {0.005,  2.946712883475239},
        {0.01,   2.602480295011123},
        {0.025,  2.131449545559776},
        {0.05,   1.753050355692573},
        {0.10,   1.340605607850456},
        {0.20,   0.866244973194952},
        {0.30,   0.535729132976048},
        {0.40,   0.257885300937261},
        {0.45,   0.127806258110730},
        {0.49,   0.025490186026046},
    };
    double max_err = 0.0;
    for (const auto& r : refs) {
        double got = inv_t_sf(r.a, 15);
        double err = std::fabs(got - r.ref);
        if (err > max_err) max_err = err;
        assert(err < 1e-12);
    }
    assert(std::fabs(inv_t_sf(0.05, 15) - 1.753050355692555) < 1e-12);
    assert(inv_t_sf(0.0, 15) == 0.0);
    assert(inv_t_sf(0.5, 15) == 0.0);
    assert(inv_t_sf(0.05, 0) == 0.0);

    std::vector<uint32_t> sk_h(256, 0U);
    std::vector<uint8_t> sk_b(256, 0U);
    for (uint32_t i = 0; i < 256; ++i) {
        sk_b[i] = static_cast<uint8_t>(i % 16U);
        sk_h[i] = (i % 4U == 0U) ? 0U : (2U + (i % 3U));
    }
    AniJack j05 = estimate_ani_jack(sk_h.data(), sk_b.data(), 256U, 0.0, 23, 0.01, 0.05);
    AniJack j01 = estimate_ani_jack(sk_h.data(), sk_b.data(), 256U, 0.0, 23, 0.01, 0.01);
    AniJack j20 = estimate_ani_jack(sk_h.data(), sk_b.data(), 256U, 0.0, 23, 0.01, 0.20);
    assert(j05.has_jack && j01.has_jack && j20.has_jack);
    assert(j01.ani_jack_hi > j05.ani_jack_hi && j05.ani_jack_hi > j20.ani_jack_hi);
    assert(j01.ani_jack_lo < j05.ani_jack_lo && j05.ani_jack_lo < j20.ani_jack_lo);
    std::printf("MAX_ERR=%.3e\n", max_err);
    return 0;
}
'''
    exe = _build_cpp(tmp_path, "test_inv_t_sf", code, openmp=False)
    out = subprocess.check_output([str(exe)], text=True)
    assert "MAX_ERR=" in out


@pytest.mark.skipif(platform.system() != "Linux", reason="POSIX_FADV_DONTNEED LD_PRELOAD check is Linux-specific")
def test_fadvise_page_aligned_zero_skipped_complete_pages(tmp_path: Path):
    cc = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
    assert cc, "C compiler required for LD_PRELOAD shim"
    shim_c = tmp_path / "fadv_shim.c"
    shim_so = tmp_path / "fadv_shim.so"
    shim_c.write_text(r'''
#define _GNU_SOURCE
#include <dlfcn.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <unistd.h>

static pthread_mutex_t g_mu = PTHREAD_MUTEX_INITIALIZER;
static FILE* g_log = NULL;
static uint64_t g_dev = 0, g_ino = 0;
static int g_init = 0;

static void ensure_init(void) {
    if (g_init) return;
    g_init = 1;
    const char* lp = getenv("LITTORAL_FADV_LOG");
    if (lp && lp[0]) g_log = fopen(lp, "a");
    const char* tp = getenv("LITTORAL_FADV_TARGET");
    if (tp && tp[0]) {
        struct stat st;
        if (stat(tp, &st) == 0) { g_dev = (uint64_t)st.st_dev; g_ino = (uint64_t)st.st_ino; }
    }
}

static int is_tgt(int fd) {
    if (fd < 0 || g_ino == 0) return 0;
    struct stat st;
    if (fstat(fd, &st) != 0) return 0;
    return ((uint64_t)st.st_dev == g_dev && (uint64_t)st.st_ino == g_ino);
}

static void log_ev(const char* op, int fd, int tgt, off_t off, off_t len) {
    pthread_mutex_lock(&g_mu);
    ensure_init();
    if (g_log) {
        fprintf(g_log, "%s %d %d %lld %lld\n", op, fd, tgt, (long long)off, (long long)len);
        fflush(g_log);
    }
    pthread_mutex_unlock(&g_mu);
}

int posix_fadvise(int fd, off_t offset, off_t len, int advice) {
    static int (*real_fn)(int, off_t, off_t, int) = NULL;
    if (!real_fn) real_fn = dlsym(RTLD_NEXT, "posix_fadvise");
    pthread_mutex_lock(&g_mu); ensure_init(); pthread_mutex_unlock(&g_mu);
    if (advice == POSIX_FADV_DONTNEED) log_ev("FADV", fd, is_tgt(fd), offset, len);
    return real_fn(fd, offset, len, advice);
}

int posix_fadvise64(int fd, off64_t offset, off64_t len, int advice) {
    static int (*real_fn)(int, off64_t, off64_t, int) = NULL;
    if (!real_fn) real_fn = dlsym(RTLD_NEXT, "posix_fadvise64");
    pthread_mutex_lock(&g_mu); ensure_init(); pthread_mutex_unlock(&g_mu);
    if (advice == POSIX_FADV_DONTNEED) log_ev("FADV", fd, is_tgt(fd), (off_t)offset, (off_t)len);
    return real_fn(fd, offset, len, advice);
}

ssize_t pread(int fd, void* buf, size_t count, off_t offset) {
    static ssize_t (*real_fn)(int, void*, size_t, off_t) = NULL;
    if (!real_fn) real_fn = dlsym(RTLD_NEXT, "pread");
    ssize_t r = real_fn(fd, buf, count, offset);
    pthread_mutex_lock(&g_mu); ensure_init(); pthread_mutex_unlock(&g_mu);
    if (r > 0 && is_tgt(fd)) log_ev("PREAD", fd, 1, offset, (off_t)r);
    return r;
}

ssize_t pread64(int fd, void* buf, size_t count, off64_t offset) {
    static ssize_t (*real_fn)(int, void*, size_t, off64_t) = NULL;
    if (!real_fn) real_fn = dlsym(RTLD_NEXT, "pread64");
    ssize_t r = real_fn(fd, buf, count, offset);
    pthread_mutex_lock(&g_mu); ensure_init(); pthread_mutex_unlock(&g_mu);
    if (r > 0 && is_tgt(fd)) log_ev("PREAD", fd, 1, (off_t)offset, (off_t)r);
    return r;
}
''', encoding="utf-8")
    subprocess.run([cc, "-shared", "-fPIC", "-O2", str(shim_c), "-ldl", "-lpthread", "-o", str(shim_so)], check=True)

    g1 = make_random_genome(220_000, seed=4101)
    g2 = make_random_genome(220_000, seed=4102)
    host = make_random_genome(120_000, seed=4103)
    for fn, seq in [("g1.fa", g1), ("g2.fa", g2), ("h.fa", host)]:
        (tmp_path / fn).write_text(f">{fn[:-3]}\n{seq}\n", encoding="utf-8")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{tmp_path/'g1.fa'}\t101\t101\t10\t1\tbacteria\t{len(g1)}\tG1\n"
        f"g2\t{tmp_path/'g2.fa'}\t102\t102\t20\t2\tbacteria\t{len(g2)}\tG2\n",
        encoding="utf-8",
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n2\t2\tfamily\tF2\n"
        "10\t1\tgenus\tG1\n20\t2\tgenus\tG2\n101\t10\tspecies\tS1\n102\t20\tspecies\tS2\n",
        encoding="utf-8",
    )
    ix = tmp_path / "fadv.lit"
    littoral.build_index(tmp_path / "m.tsv", tmp_path / "t.tsv", ix, host=tmp_path / "h.fa", threads=2)
    fq = tmp_path / "r.fq.gz"
    write_fq_gz(fq, sample_reads(g1, 1000, 150, seed=4104) + sample_reads(host, 200, 150, seed=4105))

    log_p = tmp_path / "fadv.log"
    od = tmp_path / "od_fadv"
    env = os.environ.copy()
    env["LD_PRELOAD"] = str(shim_so)
    env["LITTORAL_FADV_LOG"] = str(log_p)
    env["LITTORAL_FADV_TARGET"] = str(ix)
    bin_p = os.environ.get("LITTORAL_BIN", os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary())))
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od),
                    "--threads", "2", "--index-mode", "stream"], env=env, check=True, capture_output=True)

    ps = os.sysconf("SC_PAGESIZE")
    fadv_calls = 0
    unaligned = 0
    pread_spans = []
    advised_pages = set()
    for ln in log_p.read_text(encoding="utf-8").splitlines():
        op, _fd, is_t, off_s, len_s = ln.split()
        off, length, is_t = int(off_s), int(len_s), int(is_t)
        if op == "FADV":
            fadv_calls += 1
            if off % ps != 0 or length % ps != 0 or length <= 0:
                unaligned += 1
            if is_t:
                for p in range((off + ps - 1) // ps, (off + length) // ps):
                    advised_pages.add(p)
        elif op == "PREAD" and is_t:
            pread_spans.append((off, off + length))
    assert fadv_calls > 0
    assert unaligned == 0, f"Found {unaligned}/{fadv_calls} unaligned POSIX_FADV_DONTNEED calls!"
    pread_spans.sort()
    merged = []
    for a, b in pread_spans:
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    complete_pages = set()
    for a, b in merged:
        for p in range((a + ps - 1) // ps, b // ps):
            complete_pages.add(p)
    skipped = complete_pages - advised_pages
    assert len(skipped) == 0, f"Skipped {len(skipped)}/{len(complete_pages)} complete .lit pages!"


def test_shared_species_deferred_spool_and_efbig_clean_exit(tmp_path: Path):
    g1 = make_random_genome(150_000, seed=4201)
    g2 = mutate_seq(g1, 0.03, seed=4202)
    host = make_random_genome(120_000, seed=4203)
    for fn, seq in [("g1.fa", g1), ("g2.fa", g2), ("h.fa", host)]:
        (tmp_path / fn).write_text(f">{fn[:-3]}\n{seq}\n", encoding="utf-8")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"s1\t{tmp_path/'g1.fa'}\t101\t101\t10\t1\tbacteria\t{len(g1)}\tSis one\n"
        f"s2\t{tmp_path/'g2.fa'}\t102\t102\t10\t1\tbacteria\t{len(g2)}\tSis two\n",
        encoding="utf-8",
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tG1\n101\t10\tspecies\tSis one\n102\t10\tspecies\tSis two\n",
        encoding="utf-8",
    )
    ix = tmp_path / "sis.lit"
    littoral.build_index(tmp_path / "m.tsv", tmp_path / "t.tsv", ix, host=tmp_path / "h.fa", threads=2)
    r1 = sample_reads(g1, 2500, 150, seed=4210) + sample_reads(g2, 800, 150, seed=4211) + sample_reads(host, 400, 150, seed=4212)
    r2 = sample_reads(g1, 2500, 150, seed=4220) + sample_reads(g2, 800, 150, seed=4221) + sample_reads(host, 400, 150, seed=4222)
    fq1, fq2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    write_fq_gz(fq1, r1)
    write_fq_gz(fq2, r2)

    o_m = tmp_path / "o_mmap"
    o_s = tmp_path / "o_stream"
    sm_m = littoral.profile(ix, fq1, o_m, r2=fq2, threads=4, emit_reads=True, emit_unclassified=True, index_mode="mmap")
    sm_s = littoral.profile(ix, fq1, o_s, r2=fq2, threads=4, emit_reads=True, emit_unclassified=True, index_mode="stream")
    assert sm_m["version"] == littoral.__version__
    assert sm_s["version"] == littoral.__version__
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv", "reads.tsv"):
        assert (o_m / fn).read_bytes() == (o_s / fn).read_bytes(), f"mmap != stream on {fn}"

    harness = r'''
#include "profiler.hpp"
#include <cstdlib>
int main(int argc, char** argv) {
    if (argc < 6) return 99;
    litd::ProfileConfig cfg;
    cfg.index_path = argv[1];
    cfg.r1_path = argv[2];
    cfg.r2_path = argv[3];
    cfg.out_dir = argv[4];
    cfg.threads = 2;
    cfg.index_mode = litd::IndexMode::STREAM;
    cfg.stripe_ram_budget = static_cast<size_t>(std::strtoull(argv[5], nullptr, 10));
    return litd::profile_reads(cfg);
}
'''
    exe = _build_cpp(tmp_path, "efbig_harness", harness, openmp=True)
    sp_dir = tmp_path / "sp_efbig"
    sp_dir.mkdir()
    od_ef = tmp_path / "od_efbig"

    def _set_fsize():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (16384, 16384))

    env = os.environ.copy()
    env["TMPDIR"] = str(sp_dir)
    r_ef = subprocess.run(
        [str(exe), str(ix), str(fq1), str(fq2), str(od_ef), str(1 << 20)],
        env=env, preexec_fn=_set_fsize, capture_output=True, text=True,
    )
    assert r_ef.returncode == 2, (r_ef.returncode, r_ef.stderr)
    assert list(sp_dir.iterdir()) == [], f"Leftover temp files after EFBIG: {list(sp_dir.iterdir())}"


def test_deferred_post_em_spool_multichunk_roundtrip(tmp_path: Path):
    code = r'''
#include "profiler.hpp"
#include <cassert>
#include <cstdint>
#include <cstdio>

int main() {
    litd::pdetail::DeferredPostEmSpool sp;
    uint64_t exp_n = 0, exp_y4 = 0, exp_sk = 0;
    // Write ~150,000 varint OoaAcc records (> 2.5 MiB) to span multiple 1 MiB read chunks & exact boundaries.
    constexpr uint32_t N = 150000U;
    for (uint32_t i = 0; i < N; ++i) {
        litd::pdetail::OoaAcc a{};
        a.n = (i % 7U) + 1U;
        a.y4 = (i * 13U) % 4000U;
        a.e4 = a.y4 + (i % 19U);
        a.nd = (a.e4 + 2U) / 4U;
        a.sum_n = (i % 23U) + 2U;
        a.sum_e = a.sum_n + 5U;
        a.n_chains = 1U;
        a.sk_bases = 300U;
        assert(sp.write_acc(i % 1024U, i % 512U, a));
        exp_n += a.n;
        exp_y4 += a.y4;
        exp_sk += a.sk_bases;
    }
    assert(sp.finish_writes());
    assert(sp.acc_off > (2ULL << 20));
    uint64_t got_cnt = 0, got_n = 0, got_y4 = 0, got_sk = 0;
    assert(sp.read_all_acc([&](uint32_t, uint32_t, const litd::pdetail::OoaAcc& a) {
        ++got_cnt;
        got_n += a.n;
        got_y4 += a.y4;
        got_sk += a.sk_bases;
    }));
    assert(got_cnt == N && got_n == exp_n && got_y4 == exp_y4 && got_sk == exp_sk);
    std::printf("OK acc_off=%llu cnt=%llu\n", (unsigned long long)sp.acc_off, (unsigned long long)got_cnt);
    return 0;
}
'''
    exe = _build_cpp(tmp_path, "test_spool_multichunk", code, openmp=False)
    env = os.environ.copy()
    env["TMPDIR"] = str(tmp_path)
    out = subprocess.check_output([str(exe)], env=env, text=True)
    assert "OK acc_off=" in out


def test_em_packed_csr_and_parallel_hessian_kkt_violator_exactness(tmp_path: Path):
    code = r'''
#include "stats.hpp"
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

int main() {
    using namespace litd;
    // Construct >= 33,000 multi-ECs over 32 entities so parallel H_PAR_CHUNKS=16 Hessian assembly
    // triggers AND early zeroed coordinates get re-admitted as KKT violators (yielding p2 < p1 in lrow).
    constexpr uint32_t NG = 32;
    std::vector<EquivClass> ecs;
    ecs.reserve(34000);
    // Strong singletons on entities 8..15, tiny counts on 0..7 so 0..7 drop to 0 then revive as violators.
    for (uint32_t g = 8; g < 16; ++g) {
        ecs.push_back({{{g, 0}}, 50000ULL, 50000ULL * 300ULL});
    }
    for (uint32_t i = 0; i < 33500U; ++i) {
        uint32_t a = i % 8U;
        uint32_t b = 8U + ((i / 8U) % 16U);
        uint32_t c = 24U + ((i / 128U) % 8U);
        uint8_t qa = static_cast<uint8_t>((i % 5U) * 2U);
        uint8_t qb = static_cast<uint8_t>(((i + 2U) % 5U) * 2U);
        uint8_t qc = static_cast<uint8_t>(((i + 3U) % 5U) * 2U);
        ecs.push_back({{{a, qa}, {b, qb}, {c, qc}}, (i % 3U) + 1ULL, ((i % 3U) + 1ULL) * 300ULL});
    }
    EmResult r = run_ec_em(ecs, NG, 2000, 1e-8);
    assert(r.converged);
    assert(r.kkt_gap < 1e-8);
    assert(r.nats_gap < 1e-3);
    double sum_r = 0.0;
    for (double v : r.est_reads) {
        assert(std::isfinite(v) && v >= 0.0);
        sum_r += v;
    }
    double exp_tot = 0.0;
    for (const auto& e : ecs) exp_tot += static_cast<double>(e.count);
    assert(std::fabs(sum_r - exp_tot) < 1e-3);
    std::printf("OK iters=%d kkt=%.3e nats=%.3e\n", r.iterations, r.kkt_gap, r.nats_gap);
    return 0;
}
'''
    exe = _build_cpp(tmp_path, "test_em_hc_viol", code, openmp=True)
    out = subprocess.check_output([str(exe)], text=True)
    assert "OK iters=" in out
