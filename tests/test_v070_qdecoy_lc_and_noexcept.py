"""Regression tests for --query-side-decoys low-complexity PE mates and syncmer exception safety."""
from __future__ import annotations

import json, os, random, subprocess, sys
from pathlib import Path
import littoral
from littoral import _backend

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def test_qdecoy_low_complexity_pe_mate_symmetry_and_species_call(tmp_path: Path):
    """Low-complexity PE mates must be skipped for query-side decoys just like forward extraction."""
    rng_g = make_random_genome(60_000, seed=7071)
    non_lc_ref = make_random_genome(15_000, seed=7079)
    # 20 kb ~90% T region: every 150 bp complement is ~90% A (>0.85 -> LC) yet has distinct 31-mer syncmers.
    rng = random.Random(7075)
    lc_ref = "".join("T" if rng.random() < 0.90 else rng.choice("ACG") for _ in range(20_000))
    genome = rng_g + lc_ref + non_lc_ref
    gfa, mf, tf = tmp_path / "g.fa", tmp_path / "m.tsv", tmp_path / "t.tsv"
    gfa.write_text(f">g1\n{genome}\n", encoding="utf-8")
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
        subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), *flag, "--out", str(out_idx), "--threads", "2"], check=True, capture_output=True)

    real_reads = sample_reads(rng_g, 250, 150, seed=7072)
    lc_reads = [(f"@lc_{i}", lc_ref[i * 70 : i * 70 + 150].translate(_COMP), "I" * 150) for i in range(250)]
    r1, r2, rc1, rc2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz", tmp_path / "rc1.fq.gz", tmp_path / "rc2.fq.gz"
    write_fq_gz(r1, real_reads)
    write_fq_gz(r2, lc_reads)
    write_fq_gz(rc1, [(nm, s.translate(_COMP)[::-1], q[::-1]) for nm, s, q in real_reads])
    write_fq_gz(rc2, [(nm, s.translate(_COMP)[::-1], q[::-1]) for nm, s, q in lc_reads])

    outs: dict[str, Path] = {}
    for name, idx_p, f1, f2, mode in (
        ("sd_mmap", idx_sd, r1, r2, "mmap"),
        ("qd_mmap", idx_qd, r1, r2, "mmap"),
        ("qd_stream", idx_qd, r1, r2, "stream"),
        ("qd_swap", idx_qd, r2, r1, "mmap"),
        ("qd_rc", idx_qd, rc1, rc2, "mmap"),
    ):
        od = tmp_path / name
        subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(f1), "--r2", str(f2), "--out-dir", str(od), "--index-mode", mode, "--threads", "2"], check=True, capture_output=True)
        sm = json.loads((od / "summary.json").read_text(encoding="utf-8"))
        assert sm["n_called_species"] == 1 and sm["decoy_uniq_fragments"] == 0.0, (name, sm)
        outs[name] = od

    ref_sp, ref_st = (outs["qd_mmap"] / "species.tsv").read_bytes(), (outs["qd_mmap"] / "strains.tsv").read_bytes()
    for name in ("sd_mmap", "qd_stream", "qd_swap", "qd_rc"):
        assert (outs[name] / "species.tsv").read_bytes() == ref_sp and (outs[name] / "strains.tsv").read_bytes() == ref_st

    # Positive control: non-LC complemented mate still registers query-side decoys identically in mmap & stream.
    decoy_r2 = tmp_path / "decoy_r2.fq.gz"
    write_fq_gz(decoy_r2, [(nm, s.translate(_COMP), q) for nm, s, q in sample_reads(non_lc_ref, 250, 150, seed=7080, err=0.0)])
    od_pm, od_ps = tmp_path / "pos_m", tmp_path / "pos_s"
    for mode, od in (("mmap", od_pm), ("stream", od_ps)):
        subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(r1), "--r2", str(decoy_r2), "--out-dir", str(od), "--index-mode", mode, "--threads", "2"], check=True, capture_output=True)
    assert json.loads((od_pm / "summary.json").read_text(encoding="utf-8"))["decoy_uniq_fragments"] > 50.0
    assert (od_pm / "species.tsv").read_bytes() == (od_ps / "species.tsv").read_bytes()


def test_syncmer_helpers_propagate_bad_alloc_without_terminate(tmp_path: Path):
    """Allocating/callback syncmer helpers must propagate std::bad_alloc instead of calling std::terminate."""
    cxx = _backend._pick_compiler()
    z_cflags, _ = _backend._detect_zlib_fallback()
    native_dir = Path(littoral.__file__).resolve().parent / "_native"
    cpp, exe = tmp_path / "syncmer_exc_test.cpp", tmp_path / "syncmer_exc_test"
    cpp.write_text(
        r"""
#include <cstdlib>
#include <new>
#include <string>
#include <vector>
#include "types.hpp"
static volatile bool g_fail_alloc = false;
void* operator new(std::size_t n) { if (g_fail_alloc) throw std::bad_alloc(); void* p = std::malloc(n ? n : 1); if (!p) throw std::bad_alloc(); return p; }
void* operator new[](std::size_t n) { return ::operator new(n); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
int main() {
    std::string seq = "ACGTACGTTAGCTAGCTAGGCCTTAAGGCCGGTTAAACCGGTTTAAACCCGGGTTTACGTACGTTGCATGCATGCAATCGGCTAGCTGATCGATCGTAGCTAGCTAGCATGCATGCATGCTAGCTAGC";
    auto throw_cb = [](uint32_t, bool, uint64_t) { throw std::bad_alloc(); };
    std::vector<litd::Syncmer> sv, cv;
    std::vector<uint8_t> hv, chv;
    static_assert(!noexcept(litd::extract_open_syncmers(seq.data(), seq.size(), throw_cb)));
    static_assert(!noexcept(litd::extract_open_syncmers_reversed(seq.data(), seq.size(), throw_cb)));
    static_assert(!noexcept(litd::extract_open_syncmers_complemented(seq.data(), seq.size(), cv)));
    static_assert(!noexcept(litd::mirror_host_mask_to_comp(sv, hv, cv, chv)));
    int caught = 0;
    try { litd::extract_open_syncmers(seq.data(), seq.size(), throw_cb); } catch (const std::bad_alloc&) { ++caught; }
    try { litd::extract_open_syncmers_reversed(seq.data(), seq.size(), throw_cb); } catch (const std::bad_alloc&) { ++caught; }
    g_fail_alloc = true;
    try { litd::extract_open_syncmers_complemented(seq.data(), seq.size(), cv); } catch (const std::bad_alloc&) { ++caught; }
    g_fail_alloc = false;
    litd::extract_open_syncmers_complemented(seq.data(), seq.size(), cv);
    if (cv.empty()) return 2;
    chv.clear(); chv.shrink_to_fit();
    g_fail_alloc = true;
    try { litd::mirror_host_mask_to_comp(sv, hv, cv, chv); } catch (const std::bad_alloc&) { ++caught; }
    g_fail_alloc = false;
    return caught == 4 ? 0 : 1;
}
""",
        encoding="utf-8",
    )
    subprocess.run([cxx, "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-I", str(native_dir), *z_cflags, str(cpp), "-o", str(exe)], check=True, capture_output=True, text=True)
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, (res.returncode, res.stderr)
