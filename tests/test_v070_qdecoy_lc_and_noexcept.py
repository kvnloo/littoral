"""Regression tests for --query-side-decoys low-complexity PE mates and syncmer exception safety."""
from __future__ import annotations

import json, os, random, subprocess, sys, threading
from pathlib import Path
import littoral
from littoral import _backend

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_TABLES = ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def _assert_tables_eq(a: Path, b: Path, label: str) -> None:
    for fn in _TABLES:
        assert (a / fn).read_bytes() == (b / fn).read_bytes(), f"{label} mismatch on {fn}"


def test_qdecoy_low_complexity_pe_mate_symmetry_and_species_call(tmp_path: Path):
    """Low-complexity PE mates must be skipped for query-side decoys across mmap, stream, host-filter, FIFO, and threads."""
    rng_g = make_random_genome(60_000, seed=7071)
    non_lc_ref = make_random_genome(15_000, seed=7079)
    host_g = make_random_genome(40_000, seed=7081)
    amr_g = make_random_genome(2_400, seed=7082)
    # 20 kb ~90% T region: every 150 bp complement is ~90% A (>0.85 -> LC) yet has distinct 31-mer syncmers.
    rng = random.Random(7075)
    lc_ref = "".join("T" if rng.random() < 0.90 else rng.choice("ACG") for _ in range(20_000))
    genome = rng_g + lc_ref + non_lc_ref
    gfa, hfa, afa = tmp_path / "g.fa", tmp_path / "host.fa", tmp_path / "amr.fa"
    mf, tf = tmp_path / "m.tsv", tmp_path / "t.tsv"
    gfa.write_text(f">g1\n{genome}\n", encoding="utf-8")
    hfa.write_text(f">h1\n{host_g}\n", encoding="utf-8")
    afa.write_text(f">AMR001|a|b|c|blaLC\n{amr_g}\n", encoding="utf-8")
    mf.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{gfa}\t101\t101\t10\t1\tbacteria\t{len(genome)}\tSp alpha\n", encoding="utf-8",
    )
    tf.write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tFam\n10\t1\tgenus\tGen\n101\t10\tspecies\tSp alpha\n",
        encoding="utf-8",
    )
    bin_p = _bin()
    idx_sd, idx_qd = tmp_path / "sd.lit", tmp_path / "qd.lit"
    for flag, out_idx in (([], idx_sd), (["--query-side-decoys"], idx_qd)):
        subprocess.run(
            [bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf),
             "--host", str(hfa), "--amr", str(afa), *flag, "--out", str(out_idx), "--threads", "2"],
            check=True, capture_output=True, text=True,
        )

    real_reads = sample_reads(rng_g, 250, 150, seed=7072)
    lc_reads = [(f"@lc_{i}", lc_ref[i * 70 : i * 70 + 150].translate(_COMP), "I" * 150) for i in range(250)]
    host_r1 = sample_reads(host_g, 80, 150, seed=7083)
    host_lc_r2 = [(f"@hlc_{i}", lc_ref[i * 70 : i * 70 + 150].translate(_COMP), "I" * 150) for i in range(80)]
    amr_r1 = sample_reads(amr_g, 40, 150, seed=7084)
    amr_lc_r2 = [(f"@alc_{i}", lc_ref[i * 70 : i * 70 + 150].translate(_COMP), "I" * 150) for i in range(40)]
    all_r1 = real_reads + host_r1 + amr_r1
    all_r2 = lc_reads + host_lc_r2 + amr_lc_r2

    r1, r2, rc1, rc2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz", tmp_path / "rc1.fq.gz", tmp_path / "rc2.fq.gz"
    write_fq_gz(r1, all_r1)
    write_fq_gz(r2, all_r2)
    write_fq_gz(rc1, [(nm, s.translate(_COMP)[::-1], q[::-1]) for nm, s, q in all_r1])
    write_fq_gz(rc2, [(nm, s.translate(_COMP)[::-1], q[::-1]) for nm, s, q in all_r2])

    outs: dict[str, Path] = {}
    for name, idx_p, f1, f2, mode, thr in (
        ("sd_mmap", idx_sd, r1, r2, "mmap", "2"),
        ("qd_mmap", idx_qd, r1, r2, "mmap", "2"),
        ("qd_mmap_1t", idx_qd, r1, r2, "mmap", "1"),
        ("qd_mmap_4t", idx_qd, r1, r2, "mmap", "4"),
        ("qd_stream_1t", idx_qd, r1, r2, "stream", "1"),
        ("qd_stream_4t", idx_qd, r1, r2, "stream", "4"),
        ("qd_swap", idx_qd, r2, r1, "mmap", "2"),
        ("qd_rc", idx_qd, rc1, rc2, "mmap", "2"),
    ):
        od = tmp_path / name
        subprocess.run(
            [bin_p, "profile", "--index", str(idx_p), "--r1", str(f1), "--r2", str(f2),
             "--out-dir", str(od), "--index-mode", mode, "--threads", thr],
            check=True, capture_output=True, text=True,
        )
        sm = json.loads((od / "summary.json").read_text(encoding="utf-8"))
        assert sm["n_called_species"] == 1 and sm["decoy_uniq_fragments"] == 0.0, (name, sm)
        assert sm["n_reads_host"] >= 70, (name, sm)
        outs[name] = od

    for name in ("sd_mmap", "qd_mmap_1t", "qd_mmap_4t", "qd_stream_1t", "qd_stream_4t", "qd_swap", "qd_rc"):
        _assert_tables_eq(outs[name], outs["qd_mmap"], name)

    # Non-seekable paired FIFO case with host-filtered + LC-mate reads exercises stream-spool & host-mask paths.
    if hasattr(os, "mkfifo"):
        fifo1, fifo2 = tmp_path / "in1.fq.gz", tmp_path / "in2.fq.gz"
        os.mkfifo(fifo1); os.mkfifo(fifo2)
        b1, b2 = r1.read_bytes(), r2.read_bytes()
        od_fifo = tmp_path / "qd_fifo"
        def _feed(p: Path, data: bytes) -> None:
            with open(p, "wb") as fh:
                fh.write(data)
        t1 = threading.Thread(target=_feed, args=(fifo1, b1), daemon=True)
        t2 = threading.Thread(target=_feed, args=(fifo2, b2), daemon=True)
        t1.start(); t2.start()
        subprocess.run(
            [bin_p, "profile", "--index", str(idx_qd), "--r1", str(fifo1), "--r2", str(fifo2),
             "--out-dir", str(od_fifo), "--index-mode", "stream", "--threads", "2"],
            check=True, capture_output=True, text=True, timeout=60,
        )
        t1.join(timeout=15); t2.join(timeout=15)
        _assert_tables_eq(od_fifo, outs["qd_mmap"], "qd_fifo")

    # Positive control: non-LC complemented mate still registers query-side decoys identically in mmap & stream.
    decoy_r2 = tmp_path / "decoy_r2.fq.gz"
    write_fq_gz(decoy_r2, [(nm, s.translate(_COMP), q) for nm, s, q in sample_reads(non_lc_ref, 250, 150, seed=7080, err=0.0)])
    r1_real = tmp_path / "r1_real.fq.gz"
    write_fq_gz(r1_real, real_reads)
    od_pm, od_ps = tmp_path / "pos_m", tmp_path / "pos_s"
    for mode, od in (("mmap", od_pm), ("stream", od_ps)):
        subprocess.run(
            [bin_p, "profile", "--index", str(idx_qd), "--r1", str(r1_real), "--r2", str(decoy_r2),
             "--out-dir", str(od), "--index-mode", mode, "--threads", "2"],
            check=True, capture_output=True, text=True,
        )
    assert json.loads((od_pm / "summary.json").read_text(encoding="utf-8"))["decoy_uniq_fragments"] > 50.0
    _assert_tables_eq(od_pm, od_ps, "pos_mmap_vs_stream")


def test_syncmer_helpers_propagate_bad_alloc_without_terminate(tmp_path: Path):
    """Allocating/callback syncmer helpers must propagate std::bad_alloc instead of calling std::terminate."""
    cxx = _backend._pick_compiler()
    z_cflags, z_ldflags = _backend._detect_zlib_fallback()
    native_dir = Path(littoral.__file__).resolve().parent / "_native"
    cpp = tmp_path / "syncmer_exc_test.cpp"
    hook_cpp = tmp_path / "syncmer_exc_hook.cpp"
    exe = tmp_path / "syncmer_exc_test"
    hook_cpp.write_text(
        r"""
#include <atomic>
#include <cstdlib>
#include <new>
std::atomic<bool> g_fail_alloc{false};
volatile const void* g_obs_ptr = nullptr;
volatile std::size_t g_obs_size = 0;
volatile unsigned char g_obs_byte = 0;
void observe_alloc(const void* p, std::size_t n) noexcept {
    g_obs_ptr = p;
    g_obs_size = n;
    if (p && n > 0) g_obs_byte = *static_cast<const unsigned char*>(p);
}
void* operator new(std::size_t n) {
    if (g_fail_alloc.load(std::memory_order_seq_cst)) throw std::bad_alloc();
    if (n == 0) n = 1;
    void* p = std::malloc(n);
    if (!p) throw std::bad_alloc();
    return p;
}
void* operator new[](std::size_t n) { return ::operator new(n); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
""",
        encoding="utf-8",
    )
    cpp.write_text(
        r"""
#include <atomic>
#include <cstdio>
#include <new>
#include <string>
#include <vector>
#include "types.hpp"
extern std::atomic<bool> g_fail_alloc;
extern void observe_alloc(const void* p, std::size_t n) noexcept;
int main() {
    std::string seq = "ACGTACGTTAGCTAGCTAGGCCTTAAGGCCGGTTAAACCGGTTTAAACCCGGGTTTACGTACGTTGCATGCATGCAATCGGCTAGCTGATCGATCGTAGCTAGCTAGCATGCATGCATGCTAGCTAGC";
    auto throw_cb = [](uint32_t, bool, uint64_t) { throw std::bad_alloc(); };
    std::vector<litd::Syncmer> sv, cv;
    std::vector<uint8_t> hv, chv;
    static_assert(!noexcept(litd::extract_open_syncmers(seq.data(), seq.size(), throw_cb)));
    static_assert(!noexcept(litd::extract_open_syncmers_reversed(seq.data(), seq.size(), throw_cb)));
    static_assert(!noexcept(litd::extract_open_syncmers_complemented(seq.data(), seq.size(), cv)));
    static_assert(!noexcept(litd::mirror_host_mask_to_comp(sv, hv, cv, chv)));
    unsigned mask = 0;
    try { litd::extract_open_syncmers(seq.data(), seq.size(), throw_cb); } catch (const std::bad_alloc&) { mask |= 1U; }
    try { litd::extract_open_syncmers_reversed(seq.data(), seq.size(), throw_cb); } catch (const std::bad_alloc&) { mask |= 2U; }
    g_fail_alloc.store(true, std::memory_order_seq_cst);
    try {
        litd::extract_open_syncmers_complemented(seq.data(), seq.size(), cv);
        observe_alloc(cv.data(), cv.size());
    } catch (const std::bad_alloc&) { mask |= 4U; }
    g_fail_alloc.store(false, std::memory_order_seq_cst);
    litd::extract_open_syncmers_complemented(seq.data(), seq.size(), cv);
    observe_alloc(cv.data(), cv.size());
    if (cv.empty()) { std::fprintf(stderr, "cv empty\n"); return 2; }
    chv.clear(); chv.shrink_to_fit();
    g_fail_alloc.store(true, std::memory_order_seq_cst);
    try {
        litd::mirror_host_mask_to_comp(sv, hv, cv, chv);
        observe_alloc(chv.data(), chv.size());
    } catch (const std::bad_alloc&) { mask |= 8U; }
    g_fail_alloc.store(false, std::memory_order_seq_cst);
    if (mask != 15U) {
        std::fprintf(stderr, "missed bad_alloc checks: mask=0x%x (expected 0xf)\n", mask);
        return 1;
    }
    return 0;
}
""",
        encoding="utf-8",
    )
    comp = subprocess.run(
        [
            cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-pthread",
            "-I", str(native_dir), *z_cflags, str(cpp), str(hook_cpp), *z_ldflags, "-o", str(exe),
        ],
        capture_output=True,
        text=True,
    )
    assert comp.returncode == 0, f"Compile failed (rc={comp.returncode}):\n{comp.stderr}"
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, (res.returncode, res.stderr)
