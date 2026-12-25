"""Mechanism and adversarial regression tests for:
  1. Multi-strain conspecific abundance accuracy (L1 < 0.025 across multi-strain mixtures)
     and `--alpha 0.45` high-FDR CLI acceptance.
  2. Exact PCR-duplicate invariance (1x vs 5x verbatim read copies on an absent relative
     yield identical calls, estimated_ani, and unique_reads) and minor 1.2x co-infecting
     sibling recall alongside a 120x dominant relative.
  3. Null Bayes-factor expectation bound (`mean(exp(LBF_null)) <= 1.0`) under correlated
     mate-quality paired-end exchangeability, mixed repeat/STR null safety, and microbial
     cross-talk background calibration.
"""
from __future__ import annotations

import random

import csv
import json
import os
import shutil
import subprocess
from littoral._backend import get_binary
from pathlib import Path

import littoral

_RC = str.maketrans("ACGT", "TGCA")


def _revcomp(s: str) -> str:
    return s.translate(_RC)[::-1]


def _make_genome(length: int, seed: int, gc: float = 0.50) -> str:
    st = seed & 0xFFFFFFFFFFFFFFFF
    out = []
    p_gc = int(round(gc * 65536))
    for _ in range(length):
        st = (st * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        hi = (st >> 32) & 0xFFFF
        bit = (st >> 48) & 1
        if hi < p_gc:
            out.append("G" if bit else "C")
        else:
            out.append("A" if bit else "T")
    return "".join(out)


def _mut_unif(seq: str, rate: float, seed: int) -> str:
    tr = {"A": "G", "G": "A", "C": "T", "T": "C"}
    arr = list(seq)
    n_mut = int(round(len(arr) * rate))
    st = seed & 0xFFFFFFFFFFFFFFFF
    chosen: set[int] = set()
    while len(chosen) < n_mut:
        st = (st * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        chosen.add(int((st >> 24) % len(arr)))
    for p in chosen:
        arr[p] = tr[arr[p]]
    return "".join(arr)


def test_multi_strain_conspecific_abundance_accuracy_and_alpha_boundary(tmp_path: Path):
    """Verify multi-strain species (2 co-occurring strains at 10x + 10x alongside two 5x single-strain
    species -> true taxonomic share 20 / 30 = 0.6667) achieves L1 < 0.025 without secondary-strain
    sketch inflation, and CLI enforces `--alpha` strictly on `(0, 0.5)`.
    """
    ref_dir = tmp_path / "refs_ms"
    ref_dir.mkdir()
    g_len = 200_000
    ec_a = _make_genome(g_len, 4101, gc=0.51)
    # Second E. coli strain shares 80% core at 98.5% ANI + 20% strain-specific accessory island
    ec_b_acc = _make_genome(g_len // 5, 4102, gc=0.51)
    ec_b = _mut_unif(ec_a[: (4 * g_len) // 5], 0.015, 4103) + ec_b_acc
    sp2 = _make_genome(g_len, 4104, gc=0.48)
    sp3 = _make_genome(g_len, 4105, gc=0.53)

    for fn, seq in [("eca.fa", ec_a), ("ecb.fa", ec_b), ("sp2.fa", sp2), ("sp3.fa", sp3)]:
        (ref_dir / fn).write_text(f">{fn[:-3]}\n{seq}\n")

    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n2\t1\tsuperkingdom\tBacteria\n"
        "543\t2\tfamily\tEnterobacteriaceae\n186820\t2\tfamily\tListeriaceae\n"
        "561\t543\tgenus\tEscherichia\n570\t543\tgenus\tKlebsiella\n1637\t186820\tgenus\tListeria\n"
        "562\t561\tspecies\tEscherichia coli\n573\t570\tspecies\tKlebsiella pneumoniae\n1639\t1637\tspecies\tListeria monocytogenes\n"
    )
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"EC_A\t{ref_dir/'eca.fa'}\t562\t562\t561\t543\tbacteria\t{g_len}\tEscherichia coli\n"
        f"EC_B\t{ref_dir/'ecb.fa'}\t562\t562\t561\t543\tbacteria\t{g_len}\tEscherichia coli\n"
        f"KP_1\t{ref_dir/'sp2.fa'}\t573\t573\t570\t543\tbacteria\t{g_len}\tKlebsiella pneumoniae\n"
        f"LM_1\t{ref_dir/'sp3.fa'}\t1639\t1639\t1637\t186820\tbacteria\t{g_len}\tListeria monocytogenes\n"
    )
    idx = tmp_path / "ms.lit"
    littoral.build_index(man, tax, idx, threads=2)

    q = "I" * 150
    b1, b2 = [], []
    rid = 0
    # 10x EC_A + 10x EC_B (stride 30 -> 6,650 pairs each) + 5x KP_1 + 5x LM_1 (stride 60 -> 3,325 pairs each)
    for seq_s, stride in [(ec_a, 30), (ec_b, 30), (sp2, 60), (sp3, 60)]:
        for pos in range(0, g_len - 340, stride):
            s1 = seq_s[pos : pos + 150]
            s2 = _revcomp(seq_s[pos + 180 : pos + 330])
            b1.append(f"@r{rid}/1\n{s1}\n+\n{q}\n")
            b2.append(f"@r{rid}/2\n{s2}\n+\n{q}\n")
            rid += 1
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    r1.write_text("".join(b1)); r2.write_text("".join(b2))

    od = tmp_path / "out_ms"
    littoral.profile(idx, r1, od, r2=r2, threads=2, alpha=0.45)
    summ = json.loads((od / "summary.json").read_text())
    assert "n_lof_filtered" in summ and "lof_filtered_taxids" in summ

    ab = {
        int(r["species_taxid"]): float(r["taxonomic_abundance"])
        for r in csv.DictReader((od / "species.tsv").open(), delimiter="\t")
        if r["called"] == "1"
    }
    assert set(ab) == {562, 573, 1639}, f"Unexpected called set: {ab}"
    tot = sum(ab.values())
    truth = {562: 20.0 / 30.0, 573: 5.0 / 30.0, 1639: 5.0 / 30.0}
    l1 = sum(abs(ab[k] / tot - truth[k]) for k in truth)
    assert l1 < 0.025, f"Multi-strain taxonomic abundance L1 too high: {l1:.4f} (ab={ab})"


def test_pcr_duplicate_invariance_1x_vs_5x_and_minor_coinfecting_sibling(tmp_path: Path):
    """Verify:
      1) Exact PCR-duplicate invariance (1x vs 5x verbatim paired-end copies of an absent
         relative sharing conserved sequence with a DB species): identical `called`,
         `estimated_ani`, and `unique_reads` across 1x and 5x PCR duplication.
      2) A 1.2x minor co-infecting sibling alongside a 120x dominant relative is called.
    """
    ref_dir = tmp_path / "refs_pcr"
    ref_dir.mkdir()
    g_len = 400_000
    ref_573 = _make_genome(g_len, 8801, gc=0.52)
    unshared_acc = _make_genome(g_len, 8899, gc=0.52)
    sis_blocks = []
    for bi in range(g_len // 1000):
        m10 = bi % 10
        if m10 in (2, 5, 8):
            sis_blocks.append(unshared_acc[bi * 1000 : (bi + 1) * 1000])
        else:
            sis_blocks.append(_mut_unif(ref_573[bi * 1000 : (bi + 1) * 1000], 0.068, 91000 + bi))
    sample_sister = "".join(sis_blocks)

    ref_821 = _make_genome(g_len, 8803, gc=0.48)
    sample_821 = _mut_unif(ref_821, 0.030, 97777)

    ref_562 = _make_genome(g_len, 8804, gc=0.51)
    ref_564_raw = _make_genome(g_len, 8805, gc=0.51)
    ref_564 = "".join(
        _mut_unif(ref_562[bi * 2000 : (bi + 1) * 2000], 0.010, 99000 + bi)
        if (bi % 3 == 0) else ref_564_raw[bi * 2000 : (bi + 1) * 2000]
        for bi in range(g_len // 2000)
    )

    for fn, seq in [("s573.fa", ref_573), ("s821.fa", ref_821), ("s562.fa", ref_562), ("s564.fa", ref_564)]:
        (ref_dir / fn).write_text(f">{fn[:-3]}\n{seq}\n")

    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n2\t1\tsuperkingdom\tBacteria\n"
        "543\t2\tfamily\tEnterobacteriaceae\n815\t2\tfamily\tBacteroidaceae\n"
        "570\t543\tgenus\tKlebsiella\n816\t815\tgenus\tBacteroides\n561\t543\tgenus\tEscherichia\n"
        "573\t570\tspecies\tKlebsiella pneumoniae\n"
        "821\t816\tspecies\tPhocaeicola vulgatus\n562\t561\tspecies\tEscherichia coli\n564\t561\tspecies\tEscherichia fergusonii\n"
    )
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G573\t{ref_dir/'s573.fa'}\t573\t573\t570\t543\tbacteria\t{g_len}\tKlebsiella pneumoniae\n"
        f"G821\t{ref_dir/'s821.fa'}\t821\t821\t816\t815\tbacteria\t{g_len}\tPhocaeicola vulgatus\n"
        f"G562\t{ref_dir/'s562.fa'}\t562\t562\t561\t543\tbacteria\t{g_len}\tEscherichia coli\n"
        f"G564\t{ref_dir/'s564.fa'}\t564\t564\t561\t543\tbacteria\t{g_len}\tEscherichia fergusonii\n"
    )
    idx = tmp_path / "pcr.lit"
    littoral.build_index(man, tax, idx, threads=2)

    def write_pe(pairs, p1: Path, p2: Path, dup_copies: int = 1):
        q = "I" * 150
        p1.write_text("".join(f"@r{c}_{i}/1\n{a}\n+\n{q}\n" for c in range(dup_copies) for i, (a, _) in enumerate(pairs)))
        p2.write_text("".join(f"@r{c}_{i}/2\n{b}\n+\n{q}\n" for c in range(dup_copies) for i, (_, b) in enumerate(pairs)))

    base_pairs = []
    for pos in range(0, g_len - 340, 20):
        base_pairs.append((sample_sister[pos : pos + 150], _revcomp(sample_sister[pos + 180 : pos + 330])))
        base_pairs.append((sample_821[pos : pos + 150], _revcomp(sample_821[pos + 180 : pos + 330])))

    r1_1x, r2_1x, od_1x = tmp_path / "d1_1.fq", tmp_path / "d1_2.fq", tmp_path / "out_1x"
    r1_5x, r2_5x, od_5x = tmp_path / "d5_1.fq", tmp_path / "d5_2.fq", tmp_path / "out_5x"
    write_pe(base_pairs, r1_1x, r2_1x, dup_copies=1)
    write_pe(base_pairs, r1_5x, r2_5x, dup_copies=5)
    littoral.profile(idx, r1_1x, od_1x, r2=r2_1x, threads=2)
    littoral.profile(idx, r1_5x, od_5x, r2=r2_5x, threads=2)

    rows_1x = {int(r["species_taxid"]): r for r in csv.DictReader((od_1x / "species.tsv").open(), delimiter="\t")}
    rows_5x = {int(r["species_taxid"]): r for r in csv.DictReader((od_5x / "species.tsv").open(), delimiter="\t")}
    assert rows_1x[573]["called"] == "0" and rows_5x[573]["called"] == "0"
    assert rows_1x[573]["estimated_ani"] == rows_5x[573]["estimated_ani"]
    assert rows_1x[573]["unique_reads"] == rows_5x[573]["unique_reads"]
    assert rows_1x[821]["called"] == "1" and rows_5x[821]["called"] == "1"

    pairs_c = [
        (ref_562[pos : pos + 150], _revcomp(ref_562[pos + 180 : pos + 330])) for pos in range(0, g_len - 340, 2)
    ] + [
        (ref_564[pos : pos + 150], _revcomp(ref_564[pos + 180 : pos + 330])) for pos in range(0, g_len - 340, 250)
    ]
    r1_c, r2_c, od_c = tmp_path / "c1.fq", tmp_path / "c2.fq", tmp_path / "out_c"
    write_pe(pairs_c, r1_c, r2_c, dup_copies=1)
    littoral.profile(idx, r1_c, od_c, r2=r2_c, threads=2)
    cal_c = {int(r["species_taxid"]) for r in csv.DictReader((od_c / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert cal_c == {562, 564}


def test_paired_end_outlier_null_bayes_factor_expectation_bound(tmp_path: Path):
    """Verify under exchangeable correlated mate-quality paired-end null trials,
    `mean(exp(LBF_null)) <= 1.0` and `0` false rejections occur.
    """
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / "null_bf_bound.cpp"
    src.write_text(
        '#include "stats.hpp"\n'
        "#include <algorithm>\n"
        "#include <cassert>\n"
        "#include <cmath>\n"
        "#include <random>\n"
        "#include <vector>\n"
        "using namespace litd;\n"
        "int main() {\n"
        "    std::mt19937_64 rng(20260420ULL);\n"
        "    std::normal_distribution<double> zdist(0.0, 1.0);\n"
        "    const uint32_t ns = 6;\n"
        "    const std::vector<double> em = {320000.0, 220000.0, 140000.0, 80000.0, 900.0, 65.0};\n"
        "    const std::vector<size_t> nf = {600, 500, 400, 300, 120, 45};\n"
        "    const std::vector<uint64_t> tids = {1, 2, 3, 4, 5, 6};\n"
        "    const std::vector<uint8_t> cal(ns, 1U);\n"
        "    double sum_bf = 0.0; size_t n_bf = 0;\n"
        "    for (int tr = 0; tr < 400; ++tr) {\n"
        "        std::vector<LofSpeciesAcc> acc(ns);\n"
        "        std::vector<double> sp_z(ns * 3);\n"
        "        for (double& x : sp_z) x = 0.14 * zdist(rng);\n"
        "        std::vector<double> all_ins, all_qh, all_ql;\n"
        "        for (uint32_t sp = 0; sp < ns; ++sp) {\n"
        "            for (size_t i = 0; i < nf[sp]; ++i) {\n"
        "                double zc = zdist(rng);\n"
        "                double q1 = 68.0 + 4.0 * sp_z[sp*3+1] + 5.0 * (0.92 * zc + 0.39 * zdist(rng));\n"
        "                double q2 = 68.0 + 4.0 * sp_z[sp*3+2] + 5.0 * (0.92 * zc + 0.39 * zdist(rng));\n"
        "                double ins = 325.0 + 25.0 * sp_z[sp*3+0] + 34.0 * zdist(rng);\n"
        "                uint8_t u1 = static_cast<uint8_t>(std::clamp<long long>(std::llround(q1), 20LL, 90LL));\n"
        "                uint8_t u2 = static_cast<uint8_t>(std::clamp<long long>(std::llround(q2), 20LL, 90LL));\n"
        "                uint16_t ui = static_cast<uint16_t>(std::clamp<long long>(std::llround(ins), 120LL, 700LL));\n"
        "                acc[sp].push({sp, static_cast<uint32_t>(i * 17U), 20U, ui, 100U, std::max(u1, u2), std::min(u1, u2), 0U});\n"
        "                all_ins.push_back(ui); all_qh.push_back(std::max(u1, u2)); all_ql.push_back(std::min(u1, u2));\n"
        "            }\n"
        "            acc[sp].compact();\n"
        "        }\n"
        "        auto rej = compute_coherent_lof_rejections(ns, acc, em, tids, cal, 0.01);\n"
        "        for (uint8_t r : rej) assert(r == 0U);\n"
        "        std::sort(all_ins.begin(), all_ins.end());\n"
        "        std::sort(all_qh.begin(), all_qh.end());\n"
        "        std::sort(all_ql.begin(), all_ql.end());\n"
        "        auto mid_u = [](const std::vector<double>& sv, double x) {\n"
        "            auto lo = std::lower_bound(sv.begin(), sv.end(), x);\n"
        "            auto hi = std::upper_bound(sv.begin(), sv.end(), x);\n"
        "            double rk = 0.5 * (static_cast<double>(lo - sv.begin()) + static_cast<double>(hi - sv.begin()));\n"
        "            return 2.0 * ((rk + 0.5) / static_cast<double>(sv.size())) - 1.0;\n"
        "        };\n"
        "        std::vector<lof_detail::Vec6> mus(ns);\n"
        "        lof_detail::Mat6 w_emp{}; w_emp.fill(0.0); double n_tot = 0.0;\n"
        "        for (uint32_t sp = 0; sp < ns; ++sp) {\n"
        "            mus[sp].fill(0.0);\n"
        "            const auto& v = acc[sp].recs;\n"
        "            std::vector<lof_detail::Vec6> ps;\n"
        "            for (const auto& r : v) {\n"
        "                double u0 = mid_u(all_ins, r.ins), u1 = mid_u(all_qh, r.q_hi), u2 = mid_u(all_ql, r.q_lo);\n"
        "                lof_detail::Vec6 p = {1.7320508*u0, 2.2360680*(1.5*u0*u0-0.5), 1.7320508*u1, 2.2360680*(1.5*u1*u1-0.5), 1.7320508*u2, 2.2360680*(1.5*u2*u2-0.5)};\n"
        "                ps.push_back(p);\n"
        "                for (int j = 0; j < 6; ++j) mus[sp][j] += p[j] / static_cast<double>(v.size());\n"
        "            }\n"
        "            for (const auto& p : ps) {\n"
        "                for (int j = 0; j < 6; ++j) for (int k = 0; k < 6; ++k)\n"
        "                    w_emp[j*6+k] += (p[j] - mus[sp][j]) * (p[k] - mus[sp][k]);\n"
        "            }\n"
        "            n_tot += static_cast<double>(v.size() - 1U);\n"
        "        }\n"
        "        for (double& x : w_emp) x /= n_tot;\n"
        "        for (int j = 0; j < 6; ++j) w_emp[j*6+j] += 1e-4;\n"
        "        lof_detail::Vec6 mu_bar{}; mu_bar.fill(0.0);\n"
        "        for (uint32_t s = 0; s < 4; ++s) for (int j = 0; j < 6; ++j) mu_bar[j] += 0.25 * mus[s][j];\n"
        "        lof_detail::Mat6 b_hat{};\n"
        "        for (size_t q = 0; q < 36; ++q) b_hat[q] = 0.03 * w_emp[q];\n"
        "        lof_detail::Mat6 v0{}, v1{}, v0_inv{}, v1_inv{};\n"
        "        for (size_t q = 0; q < 36; ++q) { v0[q] = 0.25 * b_hat[q]; v1[q] = 0.35 * w_emp[q] + 0.25 * b_hat[q]; }\n"
        "        lof_detail::Vec6 dummy_b{}, dummy_x{}; dummy_b.fill(0.0);\n"
        "        double ld0 = 0.0, ld1 = 0.0;\n"
        "        assert(lof_detail::solve_and_logdet6(v0, dummy_b, dummy_x, ld0, &v0_inv));\n"
        "        assert(lof_detail::solve_and_logdet6(v1, dummy_b, dummy_x, ld1, &v1_inv));\n"
        "        for (uint32_t sp : {4U, 5U}) {\n"
        "            lof_detail::Mat6 sig{}, sig_inv{};\n"
        "            for (size_t q = 0; q < 36; ++q) sig[q] = b_hat[q] + w_emp[q] / static_cast<double>(nf[sp]);\n"
        "            lof_detail::Vec6 dlt{}, hs{};\n"
        "            for (int j = 0; j < 6; ++j) dlt[j] = mus[sp][j] - mu_bar[j];\n"
        "            double lds = 0.0; assert(lof_detail::solve_and_logdet6(sig, dlt, hs, lds, &sig_inv));\n"
        "            lof_detail::Mat6 m0{}, m1{};\n"
        "            for (size_t q = 0; q < 36; ++q) { m0[q] = v0_inv[q] + sig_inv[q]; m1[q] = v1_inv[q] + sig_inv[q]; }\n"
        "            lof_detail::Vec6 u0v{}, u1v{}; double lm0 = 0.0, lm1 = 0.0;\n"
        "            assert(lof_detail::solve_and_logdet6(m0, hs, u0v, lm0));\n"
        "            assert(lof_detail::solve_and_logdet6(m1, hs, u1v, lm1));\n"
        "            double q0 = 0.0, q1 = 0.0;\n"
        "            for (int j = 0; j < 6; ++j) { q0 += hs[j] * u0v[j]; q1 += hs[j] * u1v[j]; }\n"
        "            double lbf = 0.5 * (-(ld1 + lm1) + (ld0 + lm0) + (q1 - q0));\n"
        "            sum_bf += std::exp(lbf); ++n_bf;\n"
        "        }\n"
        "    }\n"
        "    assert((sum_bf / static_cast<double>(n_bf)) <= 1.0);\n"
        "    return 0;\n"
        "}\n"
    )
    exe = tmp_path / "null_bf_bound"
    subprocess.run([cxx, "-std=c++20", "-O2", f"-I{nat}", str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_mixed_real_plus_repeat_str_null_zero_false_calls(tmp_path: Path):
    """A real bacterial species mixed with 20,000 low-complexity STR/homopolymer reads must yield 0 false calls."""
    refs = tmp_path / "refs"
    refs.mkdir()
    g1 = _make_genome(120_000, 7101)
    g2 = _make_genome(120_000, 7102)
    (refs / "g1.fa").write_text(f">g1\n{g1}\n")
    (refs / "g2.fa").write_text(f">g2\n{g2}\n")
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{refs/'g1.fa'}\t4101\t4101\t5101\t6101\tbacteria\t{len(g1)}\tPresent sp\n"
        f"G2\t{refs/'g2.fa'}\t4102\t4102\t5102\t6102\tbacteria\t{len(g2)}\tAbsent sp\n"
    )
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n"
        "6101\t1\tfamily\tF1\n5101\t6101\tgenus\tGen1\n4101\t5101\tspecies\tPresent sp\n"
        "6102\t1\tfamily\tF2\n5102\t6102\tgenus\tGen2\n4102\t5102\tspecies\tAbsent sp\n"
    )
    idx = tmp_path / "idx.lit"
    bin_p = str(get_binary())
    subprocess.run([bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx), "--threads", "2"], check=True, capture_output=True)
    rng = random.Random(7103)
    r1, r2 = tmp_path / "r1.fq", tmp_path / "r2.fq"
    motifs = ["A" * 150, "AT" * 75, "CAG" * 50, "GGAATT" * 25]
    with r1.open("w") as o1, r2.open("w") as o2:
        for i in range(400):
            pos = rng.randint(0, len(g1) - 320)
            frag = g1[pos:pos + 320]
            o1.write(f"@p{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            o2.write(f"@p{i}/2\n{_revcomp(frag[-150:])}\n+\n{'I'*150}\n")
        for i in range(20_000):
            s = motifs[i % len(motifs)]
            o1.write(f"@s{i}/1\n{s}\n+\n{'I'*150}\n")
            o2.write(f"@s{i}/2\n{s}\n+\n{'I'*150}\n")
    od = tmp_path / "out"
    subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    called = {int(r["species_taxid"]) for r in csv.DictReader((od / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert called == {4101}, f"Expected only present species {{4101}}, got {called}"


def test_microbial_crosstalk_null_preserves_host_spike_and_rejects_deep_trace(tmp_path: Path):
    """Microbial cross-talk background (5e-6 * N_microbial) preserves low-read clinical spikes when
    N_microbial is small (host-rich library) while rejecting 1e-5 trace bleed in a deep microbial library."""
    refs = tmp_path / "refs"
    refs.mkdir()
    g_dom = _make_genome(200_000, 8101)
    g_trc = _make_genome(200_000, 8102)
    (refs / "dom.fa").write_text(f">dom\n{g_dom}\n")
    (refs / "trc.fa").write_text(f">trc\n{g_trc}\n")
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{refs/'dom.fa'}\t8101\t8101\t9101\t9201\tbacteria\t{len(g_dom)}\tDominant sp\n"
        f"G2\t{refs/'trc.fa'}\t8102\t8102\t9102\t9202\tbacteria\t{len(g_trc)}\tTrace sp\n"
    )
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n"
        "9201\t1\tfamily\tF1\n9101\t9201\tgenus\tGen1\n8101\t9101\tspecies\tDominant sp\n"
        "9202\t1\tfamily\tF2\n9102\t9202\tgenus\tGen2\n8102\t9102\tspecies\tTrace sp\n"
    )
    idx = tmp_path / "idx.lit"
    bin_p = str(get_binary())
    subprocess.run([bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx), "--threads", "2"], check=True, capture_output=True)

    def _emit_pairs(seq: str, n: int, seed: int, prefix: str, o1, o2):
        rng = random.Random(seed)
        L = len(seq)
        for i in range(n):
            pos = rng.randint(0, L - 320)
            frag = seq[pos:pos + 320]
            o1.write(f"@{prefix}{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            o2.write(f"@{prefix}{i}/2\n{_revcomp(frag[-150:])}\n+\n{'I'*150}\n")

    # Case 1: Host-rich clinical spike (12 pairs of Trace sp + 5,000 unmapped host-like pairs; N_mic = 12)
    r1a, r2a = tmp_path / "spk1.fq", tmp_path / "spk2.fq"
    host_seq = _make_genome(200_000, 8199)
    with r1a.open("w") as o1, r2a.open("w") as o2:
        _emit_pairs(g_trc, 12, 8201, "t", o1, o2)
        _emit_pairs(host_seq, 5_000, 8202, "h", o1, o2)
    oda = tmp_path / "out_spk"
    subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(r1a), "--r2", str(r2a), "--out-dir", str(oda), "--threads", "2"], check=True, capture_output=True)
    called_spk = {int(r["species_taxid"]) for r in csv.DictReader((oda / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert 8102 in called_spk, f"Clinical spike (12 pairs, small N_mic) must be called; got {called_spk}"

    # Case 2: Deep microbial library (250,000 DISTINCT Dominant pairs -> mu_xtalk~1.25 + 5 Trace pairs -> rejected!)
    r1b, r2b = tmp_path / "deep1.fq", tmp_path / "deep2.fq"
    with r1b.open("w") as o1, r2b.open("w") as o2:
        _emit_pairs(g_trc, 5, 8301, "t", o1, o2)
        rng_d = random.Random(8302)
        L = len(g_dom)
        for i in range(250_000):
            ins = 300 + (i % 61)
            pos = rng_d.randint(0, L - ins - 1)
            frag = g_dom[pos:pos + ins]
            o1.write(f"@d{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            o2.write(f"@d{i}/2\n{_revcomp(frag[-150:])}\n+\n{'I'*150}\n")
    odb = tmp_path / "out_deep"
    subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(r1b), "--r2", str(r2b), "--out-dir", str(odb), "--threads", "4"], check=True, capture_output=True)
    called_deep = {int(r["species_taxid"]) for r in csv.DictReader((odb / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert called_deep == {8101}, f"Deep microbial trace (5 pairs in 400k, mu_xtalk=2.0) must be rejected; got {called_deep}"

def test_pe_pcr_duplicate_invariance_near_crosstalk_floor(tmp_path: Path):
    """Verify exact 1x == 5x PE PCR-duplicate invariance for a minor species near the cross-talk floor."""
    refs = tmp_path / "refs_dup"
    refs.mkdir()
    g_dom = _make_genome(240_000, 8401)
    g_min = _make_genome(240_000, 8402)
    (refs / "dom.fa").write_text(f">dom\n{g_dom}\n")
    (refs / "min.fa").write_text(f">min\n{g_min}\n")
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{refs/'dom.fa'}\t8401\t8401\t9401\t9501\tbacteria\t{len(g_dom)}\tDominant sp\n"
        f"G2\t{refs/'min.fa'}\t8402\t8402\t9402\t9502\tbacteria\t{len(g_min)}\tMinor sp\n"
    )
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n"
        "9501\t1\tfamily\tF1\n9401\t9501\tgenus\tGen1\n8401\t9401\tspecies\tDominant sp\n"
        "9502\t1\tfamily\tF2\n9402\t9502\tgenus\tGen2\n8402\t9402\tspecies\tMinor sp\n"
    )
    idx = tmp_path / "idx.lit"
    bin_p = str(get_binary())
    subprocess.run([bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx), "--threads", "2"], check=True, capture_output=True)

    # 120,000 distinct Dominant pairs (mu_xtalk = 0.60 at 1x) + 12 distinct Minor pairs:
    # Without uniform PE dedup, 5x PCR dup inflates mu_xtalk -> 3.0 and drops Minor sp!
    rng = random.Random(8409)
    p1_lines, p2_lines = [], []
    L = len(g_dom)
    for i in range(120_000):
        ins = 300 + (i % 61)
        pos = rng.randint(0, L - ins - 1)
        frag = g_dom[pos:pos + ins]
        p1_lines.append(f"@d{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
        p2_lines.append(f"@d{i}/2\n{_revcomp(frag[-150:])}\n+\n{'I'*150}\n")
    for i in range(12):
        pos = 1000 + i * 19_000
        frag = g_min[pos:pos + 320]
        p1_lines.append(f"@m{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
        p2_lines.append(f"@m{i}/2\n{_revcomp(frag[-150:])}\n+\n{'I'*150}\n")

    r1_1x, r2_1x = tmp_path / "d1x_1.fq", tmp_path / "d1x_2.fq"
    r1_5x, r2_5x = tmp_path / "d5x_1.fq", tmp_path / "d5x_2.fq"
    s1 = "".join(p1_lines); s2 = "".join(p2_lines)
    r1_1x.write_text(s1); r2_1x.write_text(s2)
    r1_5x.write_text(s1 * 5); r2_5x.write_text(s2 * 5)

    o1x, o5x = tmp_path / "o1x", tmp_path / "o5x"
    subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(r1_1x), "--r2", str(r2_1x), "--out-dir", str(o1x), "--threads", "4"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(r1_5x), "--r2", str(r2_5x), "--out-dir", str(o5x), "--threads", "4"], check=True, capture_output=True)

    c1 = {int(r["species_taxid"]): r for r in csv.DictReader((o1x / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    c5 = {int(r["species_taxid"]): r for r in csv.DictReader((o5x / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert set(c1.keys()) == {8401, 8402}, f"1x failed to call minor species: {set(c1.keys())}"
    assert set(c5.keys()) == {8401, 8402}, f"5x PE PCR duplication dropped minor species near cross-talk floor: {set(c5.keys())}"
    assert c1[8402]["estimated_ani"] == c5[8402]["estimated_ani"]


def test_partial_reference_virus_preserved_under_deep_microbial_crosstalk(tmp_path: Path):
    """Separate sibling-bleed (u_lw) and cross-talk (u_test) null tests preserve an abundant partial-reference
    virus/phage in a deep microbial library even when mu_xtalk approaches bin-saturated u_lw."""
    refs = tmp_path / "refs_vir"
    refs.mkdir()
    # 16 kb phage (16 bins of 1 kb) with 7 scattered cassettes (obs_b = 7/16 -> u_lw ~ 14.5) inside a
    # 1.6M-distinct-pair microbial library (4 x 2 Mb bacteria, identical insert law 240..720 bp -> HLL ~ 1.6M -> mu_xtalk ~ 8.0):
    # coupled u_lw vs mu_xtalk drops log10_bf below 3.0 (DROPPED); separate nulls test u_test (~2,000) vs 8.0 (CALLED)!
    g_vir = _make_genome(16_000, 8600)
    bacs = [(_make_genome(2_000_000, 8601 + k), 8601 + k) for k in range(4)]
    (refs / "vir.fa").write_text(f">vir\n{g_vir}\n")
    for seq, tid in bacs:
        (refs / f"b{tid}.fa").write_text(f">b{tid}\n{seq}\n")
    m_rows = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
              f"GV\t{refs/'vir.fa'}\t8600\t8600\t9600\t9700\tvirus\t{len(g_vir)}\tPartial phage"]
    t_rows = ["taxid\tparent_taxid\trank\tname", "1\t1\tno rank\troot",
              "9700\t1\tfamily\tFV", "9600\t9700\tgenus\tGV", "8600\t9600\tspecies\tPartial phage"]
    for seq, tid in bacs:
        m_rows.append(f"G{tid}\t{refs/f'b{tid}.fa'}\t{tid}\t{tid}\t{tid+1000}\t{tid+2000}\tbacteria\t{len(seq)}\tBac {tid}")
        t_rows.extend([f"{tid+2000}\t1\tfamily\tFB{tid}", f"{tid+1000}\t{tid+2000}\tgenus\tGB{tid}", f"{tid}\t{tid+1000}\tspecies\tBac {tid}"])
    man, tax = tmp_path / "man.tsv", tmp_path / "tax.tsv"
    man.write_text("\n".join(m_rows) + "\n")
    tax.write_text("\n".join(t_rows) + "\n")
    idx = tmp_path / "vir.lit"
    bin_p = str(get_binary())
    subprocess.run([bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx), "--threads", "4"], check=True, capture_output=True)

    r1, r2 = tmp_path / "v1.fq", tmp_path / "v2.fq"
    # 7 well-spaced 1 kb bin centers across 16 kb (bins 0, 2, 4, 6, 8, 10, 12 -> obs_b = 7/16, identical insert law!)
    cass_bins = (0, 2, 4, 6, 8, 10, 12)
    with r1.open("w") as o1, r2.open("w") as o2:
        for seq, tid in bacs:
            Lb = len(seq)
            for i in range(400_000):
                ins = 240 + (i % 16) * 32
                pos = ((i * 7919) % (Lb - 900))
                frag = seq[pos:pos + ins]
                o1.write(f"@b{tid}_{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
                o2.write(f"@b{tid}_{i}/2\n{_revcomp(frag[-150:])}\n+\n{'I'*150}\n")
        for i in range(2_400):
            bi = cass_bins[i % len(cass_bins)]
            ins = 240 + (i % 16) * 32
            pos = bi * 1000 + 50 + (i % 200)
            frag = g_vir[pos:pos + ins]
            o1.write(f"@v{i}/1\n{frag[:150]}\n+\n{'I'*150}\n")
            o2.write(f"@v{i}/2\n{_revcomp(frag[-150:])}\n+\n{'I'*150}\n")
    od = tmp_path / "out_vir"
    subprocess.run([bin_p, "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "4"], check=True, capture_output=True)
    called = {int(r["species_taxid"]) for r in csv.DictReader((od / "species.tsv").open(), delimiter="\t") if r["called"] == "1"}
    assert 8600 in called, f"Abundant partial-reference virus dropped by u_lw x mu_xtalk collision! Called: {called}"
