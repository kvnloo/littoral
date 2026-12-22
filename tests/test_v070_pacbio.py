"""Regression and adversarial tests for block-free circular NB occupancy and DTNB GLRT."""
from __future__ import annotations

import os
import random
import shutil
import subprocess
from pathlib import Path

import pytest

import littoral


def _mk_seq(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=length))


def _rev_seq(s: str) -> str:
    return s[::-1]


def _read_tsv(path: Path) -> list[dict[str, str]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) <= 1:
        return []
    hdr = lines[0].split("\t")
    return [dict(zip(hdr, ln.split("\t"))) for ln in lines[1:] if ln.strip()]


def _write_fq(path: Path, reads: list[str]) -> None:
    with path.open("w", encoding="utf-8") as f:
        for i, seq in enumerate(reads):
            f.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")


def _sample_distinct_bin_reads(
    seq: str, bin_start: int, count: int, base_len: int = 150
) -> list[str]:
    """Generate `count` distinct-signature reads centered inside the 1 kb bin starting at `bin_start`."""
    out: list[str] = []
    g_len = len(seq)
    center = bin_start + 500
    for k in range(count):
        # 8 bp quantization in ref_start_q -> stride 12 bp across 40 offsets * varying read lengths
        off = (k % 40) * 12 - 240
        rlen = base_len + (k // 40) * 16
        st = max(0, min(g_len - rlen - 1, center - rlen // 2 + off))
        out.append(seq[st : st + rlen])
    return out


def test_dtnb_continuity_and_circular_half_dispersion_unit(tmp_path: Path):
    """Unified DTNB occupancy GLRT is continuous at phi -> 0+ (zero estimator switch),
    preserves hotspot immunity for all phi >= 0, and circular_half_within_dispersion is
    strictly invariant to circular rotation and genome reversal while returning 0 on
    constant-depth and <= 50%-localized inputs."""
    nat = Path(littoral.__file__).resolve().parent / "_native"
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
    assert cxx is not None, "C++ compiler required"
    src = tmp_path / "t2v3_unit.cpp"
    src.write_text(
        "#include <cassert>\n"
        "#include <cmath>\n"
        "#include <cstdint>\n"
        "#include <vector>\n"
        "#include \"stats.hpp\"\n"
        "#include \"types.hpp\"\n"
        "int main() {\n"
        "  using namespace litd;\n"
        "  const double alpha0 = std::pow(SPECIES_ANI_CUTOFF, static_cast<double>(K_MER));\n"
        "  const double b0 = alpha0 * 4096.0;\n"
        "  auto chk_cont = [&](std::vector<uint32_t> c, double b_in) {\n"
        "    auto c0 = c, c1 = c;\n"
        "    double g0 = dtnb_occupancy_log_glrt(c0, b_in, 0.0, ALPHA_FDR);\n"
        "    double g1 = dtnb_occupancy_log_glrt(c1, b_in, 1e-11, ALPHA_FDR);\n"
        "    assert(std::isfinite(g0) && std::isfinite(g1));\n"
        "    assert(std::fabs(g0 - g1) <= 1e-5 * std::max(1.0, std::fabs(g0)));\n"
        "  };\n"
        "  // 1. Sparse genome + 3 hot bins: continuous at phi -> 0+ and immune at phi > 0.\n"
        "  { std::vector<uint32_t> c(30, 1U); c.push_back(100U); c.push_back(100U); c.push_back(100U);\n"
        "    chk_cont(c, b0);\n"
        "    auto c0 = c, c1 = c, c2 = c;\n"
        "    assert(dtnb_occupancy_log_glrt(c0, b0, 0.0, ALPHA_FDR) == 0.0);\n"
        "    assert(dtnb_occupancy_log_glrt(c1, b0, 1e-11, ALPHA_FDR) == 0.0);\n"
        "    assert(dtnb_occupancy_log_glrt(c2, b0, 5.0, ALPHA_FDR) == 0.0); }\n"
        "  // 2. Localized Poisson, saturated island, all-2s boundary: continuous at phi -> 0+.\n"
        "  { std::vector<uint32_t> c; c.insert(c.end(), 95, 1U); c.insert(c.end(), 18, 2U);\n"
        "    c.insert(c.end(), 6, 3U); c.push_back(4U); chk_cont(c, b0); }\n"
        "  { std::vector<uint32_t> c(10, 5000U); chk_cont(c, b0); }\n"
        "  { std::vector<uint32_t> c(5, 2U); chk_cont(c, b0); }\n"
        "  // 3. nb_occupancy_moments continuous as psi -> 0+.\n"
        "  { double eu0 = 0.0, v0 = 0.0, eu1 = 0.0, v1 = 0.0;\n"
        "    nb_occupancy_moments(500.0, 2000U, 0.0, eu0, v0);\n"
        "    nb_occupancy_moments(500.0, 2000U, 1e-12, eu1, v1);\n"
        "    assert(std::fabs(eu0 - eu1) < 1e-8); }\n"
        "  // 4. circular_half_within_dispersion: rotation & reversal invariant (odd and even nb),\n"
        "  //    0 on constant counts and on <= 50%-localized bursty islands.\n"
        "  { std::vector<uint32_t> b = {10, 50, 200, 500, 1000, 1200, 1800, 2200, 2600, 3000, 3400, 3800};\n"
        "    std::vector<uint32_t> c = {1, 25, 2, 40, 1, 30, 3, 50, 1, 20, 2, 35};\n"
        "    for (uint32_t nb : {4095U, 4096U}) {\n"
        "      double p0 = circular_half_within_dispersion(b.data(), c.data(), b.size(), nb);\n"
        "      assert(p0 > 0.5);\n"
        "      std::vector<uint32_t> brot(b.size()), brev(b.size());\n"
        "      for (size_t i = 0; i < b.size(); ++i) {\n"
        "        brot[i] = (b[i] + 1337U) % nb;\n"
        "        brev[i] = nb - 1U - b[i];\n"
        "      }\n"
        "      assert(std::fabs(p0 - circular_half_within_dispersion(brot.data(), c.data(), b.size(), nb)) < 1e-12);\n"
        "      assert(std::fabs(p0 - circular_half_within_dispersion(brev.data(), c.data(), b.size(), nb)) < 1e-12);\n"
        "    }\n"
        "    std::vector<uint32_t> cconst(b.size(), 20U);\n"
        "    assert(circular_half_within_dispersion(b.data(), cconst.data(), b.size(), 4096U) == 0.0);\n"
        "    std::vector<uint32_t> b_isl = {10, 50, 100, 200, 500, 1000, 1500, 1900};\n"
        "    std::vector<uint32_t> c_isl = {1, 100, 2, 200, 1, 150, 3, 250};\n"
        "    assert(circular_half_within_dispersion(b_isl.data(), c_isl.data(), b_isl.size(), 4096U) == 0.0); }\n"
        "  return 0;\n"
        "}\n",
        encoding="utf-8",
    )
    exe = tmp_path / "t2v3_unit"
    subprocess.run(
        [cxx, "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-I", str(nat), str(src), "-o", str(exe)],
        check=True,
    )
    subprocess.run([str(exe)], check=True)


def test_burst_recovery_and_localized_island_rejection(tmp_path: Path):
    """Genome-wide overdispersed coverage skew (~20% breadth, e.g. target-enriched CCS) is recovered cleanly in
    both mmap and stream modes, while a localized bursty island occupying <= 50% of the
    genome and a constant-depth tiled amplicon produce 0 species and 0 taxonomy calls."""
    bin_p = str(littoral.get_binary())
    g_len = 2_000_000  # 2000 bins of 1 kb
    seq = _mk_seq(g_len, 42001)
    fa = tmp_path / "g.fa"
    fa.write_text(f">g1\n{seq}\n", encoding="utf-8")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{fa}\t9201\t9201\t920\t92\tbacteria\t{g_len}\tBursty sp\n",
        encoding="utf-8",
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n92\t1\tfamily\tBFam\n920\t92\tgenus\tBGen\n9201\t920\tspecies\tBursty sp\n",
        encoding="utf-8",
    )
    idx = tmp_path / "idx.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"],
        check=True,
    )

    # 1. Genome-wide bursty coverage: 480 bins (~24% breadth) evenly spaced across full genome
    #    with PacBio-scale 2.5 kb CCS reads and heavy-tailed bin counts (plain Poisson unif ~0.24, NB unif > 0.45).
    reads_gw: list[str] = []
    pattern = [1, 1, 2, 5, 45]
    for i in range(480):
        b = (i * 2000) // 480
        cnt = pattern[i % len(pattern)]
        reads_gw.extend(_sample_distinct_bin_reads(seq, b * 1000, cnt, base_len=2500))
    fq_gw = tmp_path / "gw_burst.fq"
    _write_fq(fq_gw, reads_gw)
    sm_mm = littoral.profile(idx, fq_gw, tmp_path / "o_mm", threads=4, index_mode="mmap")
    sm_st = littoral.profile(idx, fq_gw, tmp_path / "o_st", threads=4, index_mode="stream")
    assert sm_mm["n_called_species"] == 1, f"Genome-wide bursty species not called (mmap): {sm_mm}"
    assert sm_st["n_called_species"] == 1, f"Genome-wide bursty species not called (stream): {sm_st}"
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (tmp_path / "o_mm" / fn).read_bytes() == (tmp_path / "o_st" / fn).read_bytes()

    # 2. Localized bursty island covering <= 40% of chromosome (bins 100..900 only): MUST yield 0 calls!
    reads_isl: list[str] = []
    for i in range(200):
        b = 100 + i * 4
        cnt = pattern[i % len(pattern)]
        reads_isl.extend(_sample_distinct_bin_reads(seq, b * 1000, cnt))
    fq_isl = tmp_path / "isl_burst.fq"
    _write_fq(fq_isl, reads_isl)
    sm_isl = littoral.profile(idx, fq_isl, tmp_path / "o_isl", threads=4)
    assert sm_isl["n_called_species"] == 0, f"Localized bursty island falsely called: {sm_isl}"
    assert len(_read_tsv(tmp_path / "o_isl" / "taxonomy.tsv")) == 0

    # 3. Constant-depth tiled amplicon (16 evenly spaced loci x 30 reads): MUST yield 0 calls!
    reads_amp: list[str] = []
    for i in range(16):
        b = i * 125
        reads_amp.extend(_sample_distinct_bin_reads(seq, b * 1000, 30))
    fq_amp = tmp_path / "tiled_amp.fq"
    _write_fq(fq_amp, reads_amp)
    sm_amp = littoral.profile(idx, fq_amp, tmp_path / "o_amp", threads=4)
    assert sm_amp["n_called_species"] == 0
    assert len(_read_tsv(tmp_path / "o_amp" / "taxonomy.tsv")) == 0


def test_sparse_bimodal_spike_zero_species_and_zero_taxonomy(tmp_path: Path):
    """Adversarial sparse bimodal spike probe (4.096 Mb genome, k_blk in {8, 9, 10, 12} blocks
    with 4 bins of counts (1, 1, 1, 120), 1.22%-1.46% breadth) must produce 0 species calls
    AND 0 taxonomy rows across every k_blk and both contiguous and evenly spaced layouts."""
    bin_p = str(littoral.get_binary())
    g_len = 4_096_000
    seq = _mk_seq(g_len, 77012)
    fa = tmp_path / "g.fa"
    fa.write_text(f">g1\n{seq}\n", encoding="utf-8")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{fa}\t9301\t9301\t930\t93\tbacteria\t{g_len}\tSparse spike sp\n",
        encoding="utf-8",
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n93\t1\tfamily\tSpFam\n930\t93\tgenus\tSpGen\n9301\t930\tspecies\tSparse spike sp\n",
        encoding="utf-8",
    )
    idx = tmp_path / "idx.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"],
        check=True,
    )
    for layout in ("contig", "even"):
        for k_blk in (8, 9, 10, 12):
            reads: list[str] = []
            for b_i in range(k_blk):
                blk_base = (b_i * 256_000) if layout == "contig" else ((b_i * g_len) // k_blk)
                for j, cnt in enumerate((1, 1, 1, 120)):
                    bin_pos = (blk_base + j * 10_000) % (g_len - 2000)
                    reads.extend(_sample_distinct_bin_reads(seq, bin_pos, cnt))
            fq = tmp_path / f"spike_{layout}_{k_blk}.fq"
            _write_fq(fq, reads)
            od = tmp_path / f"o_{layout}_{k_blk}"
            sm = littoral.profile(idx, fq, od, threads=4)
            assert sm["n_called_species"] == 0, f"Spike ({layout}, k={k_blk}) leaked species: {sm}"
            tx = _read_tsv(od / "taxonomy.tsv")
            assert len(tx) == 0, f"Spike ({layout}, k={k_blk}) leaked taxonomy rows: {tx}"


def test_best_tier_breadth_monotonicity_across_020_to_045(tmp_path: Path):
    """When use_spu == false (dominant strain shares all reads with a sister species while
    a minor conspecific strain supplies sp_uniq reads), NB-overdispersed calls must remain
    strictly monotone across [0.20, 0.45] breadth with zero [0.25, 0.40) dead band."""
    bin_p = str(littoral.get_binary())
    g_len = 1_000_000  # 1000 bins
    # Strain 1 of SpA (10011) is identical to sister SpB (10021) so all its reads are shared (g_raw_sp_uniq == 0).
    # Strain 2 of SpA (10012) is an independent sequence supplying 20 sp_uniq reads for SpA.
    s_shared = _mk_seq(g_len, 55001)
    s_minor = _mk_seq(g_len, 55002)
    f1 = tmp_path / "a1.fa"; f1.write_text(f">a1\n{s_shared}\n", encoding="utf-8")
    f2 = tmp_path / "a2.fa"; f2.write_text(f">a2\n{s_minor}\n", encoding="utf-8")
    f3 = tmp_path / "b1.fa"; f3.write_text(f">b1\n{s_shared}\n", encoding="utf-8")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"a1\t{f1}\t10011\t1001\t100\t10\tbacteria\t{g_len}\tSpA strain 1\n"
        f"a2\t{f2}\t10012\t1001\t100\t10\tbacteria\t{g_len}\tSpA strain 2\n"
        f"b1\t{f3}\t10021\t1002\t100\t10\tbacteria\t{g_len}\tSpB sister\n",
        encoding="utf-8",
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n10\t1\tfamily\tMFam\n100\t10\tgenus\tMGen\n"
        "1001\t100\tspecies\tSpA\n10011\t1001\tstrain\tSpA strain 1\n10012\t1001\tstrain\tSpA strain 2\n"
        "1002\t100\tspecies\tSpB\n10021\t1002\tstrain\tSpB sister\n",
        encoding="utf-8",
    )
    idx = tmp_path / "idx.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"],
        check=True,
    )
    # Minor strain supplies 20 widely spaced sp_uniq reads for SpA
    minor_reads: list[str] = []
    for k in range(20):
        minor_reads.extend(_sample_distinct_bin_reads(s_minor, k * 48_000 + 5_000, 1))

    pattern = [1, 1, 2, 5, 45]
    for frac in (0.22, 0.28, 0.34, 0.42):
        n_occ = int(round(frac * 1000))
        reads = list(minor_reads)
        for i in range(n_occ):
            b = (i * 1000) // n_occ
            cnt = pattern[i % len(pattern)]
            reads.extend(_sample_distinct_bin_reads(s_shared, b * 1000, cnt, base_len=2500))
        fq = tmp_path / f"mono_{int(frac * 100)}.fq"
        _write_fq(fq, reads)
        od = tmp_path / f"o_mono_{int(frac * 100)}"
        littoral.profile(idx, fq, od, threads=4)
        rows = {r["species_taxid"]: r for r in _read_tsv(od / "species.tsv")}
        assert "1001" in rows and rows["1001"]["called"] == "1", (
            f"Dead-band drop at frac={frac}: row={rows.get('1001')}"
        )


def test_decoy_nb_occupancy_symmetry(tmp_path: Path):
    """Targets and decoys apply the exact same circular NB dispersion occupancy rule:
    a bursty genome-wide decoy at ~20% breadth passes decoy occupancy symmetrically with
    a bursty target, enters decoy_scores, and raises target-decoy q_val on a lower-BF target."""
    bin_p = str(littoral.get_binary())
    g_len = 2_000_000
    seq_a = _mk_seq(g_len, 88001)
    seq_b = _mk_seq(g_len, 88002)
    fa_a = tmp_path / "a.fa"; fa_a.write_text(f">a\n{seq_a}\n", encoding="utf-8")
    fa_b = tmp_path / "b.fa"; fa_b.write_text(f">b\n{seq_b}\n", encoding="utf-8")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"a\t{fa_a}\t9401\t9401\t940\t94\tbacteria\t{g_len}\tDecoyHost sp\n"
        f"b\t{fa_b}\t9402\t9402\t941\t94\tbacteria\t{g_len}\tRealLowBF sp\n",
        encoding="utf-8",
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n94\t1\tfamily\tDFam\n940\t94\tgenus\tDGenA\n941\t94\tgenus\tDGenB\n"
        "9401\t940\tspecies\tDecoyHost sp\n9402\t941\tspecies\tRealLowBF sp\n",
        encoding="utf-8",
    )
    idx = tmp_path / "idx.lit"
    subprocess.run(
        [bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx), "--threads", "4"],
        check=True,
    )
    # 3,600 uniform reads across SpB (9402): stays well above r_bg_decoy (~2,160) so SpB has
    # log10_bf >> 3.0 and q_BH ~ 0, isolating the target-decoy FDR (decoy_scores) occupancy gate!
    reads_b: list[str] = []
    for b in range(1800):
        reads_b.extend(_sample_distinct_bin_reads(seq_b, b * 1000, 2, base_len=1200))
    fq_b = tmp_path / "b_only.fq"
    _write_fq(fq_b, reads_b)
    od_b = tmp_path / "o_b"
    littoral.profile(idx, fq_b, od_b, threads=4)
    rows_b = {r["species_taxid"]: r for r in _read_tsv(od_b / "species.tsv")}
    assert rows_b["9402"]["called"] == "1", f"Baseline SpB should be called: {rows_b}"

    # Add genome-wide bursty reads reversed (matching reverse-decoy of SpA 9401, NOT forward target!)
    # ~20% breadth (400/2000 bins), heavy-tailed counts -> ~4,320 unique decoy reads (> SpB's 3,600),
    # plain Poisson unif ~0.20 (fails v0.6.0 Poisson decoy occupancy), NB unif > 0.45 (passes symmetric NB!).
    reads_mix = list(reads_b)
    pattern = [1, 1, 2, 5, 45]
    for i in range(400):
        b = i * 5
        cnt = pattern[i % len(pattern)]
        for s in _sample_distinct_bin_reads(seq_a, b * 1000, cnt):
            reads_mix.append(_rev_seq(s))
    fq_mix = tmp_path / "b_plus_bursty_decoy_a.fq"
    _write_fq(fq_mix, reads_mix)
    od_mix = tmp_path / "o_mix"
    littoral.profile(idx, fq_mix, od_mix, threads=4)
    rows_mix = {r["species_taxid"]: r for r in _read_tsv(od_mix / "species.tsv")}
    # SpB retains huge BF (> 100) above r_bg_decoy, yet symmetric NB decoy SpA enters decoy_scores
    # with higher BF, forcing q_TD(9402) == 1.0 and suppressing 9402!
    assert float(rows_mix["9402"]["log10_bf"]) > 50.0, f"SpB BF should remain > 50: {rows_mix.get('9402')}"
    assert rows_mix["9402"]["called"] == "0", f"Bursty decoy failed symmetric occupancy check: {rows_mix.get('9402')}"
    assert float(rows_mix["9402"]["q_value"]) >= 0.99
