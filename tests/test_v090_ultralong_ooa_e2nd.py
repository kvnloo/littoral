"""Regression tests for PR #20 follow-up: uncapped nd_raw in ooa_e2nd16_weight
and exact var_bin = p*(1-p)*e2nd/(se*se) on ultra-long (>60 kb / 200 kb) reads."""
from __future__ import annotations

import os
from pathlib import Path
import random
import subprocess


def _bin_path() -> str:
    env_b = os.environ.get("LITTORAL_BIN")
    if env_b and Path(env_b).is_file():
        return env_b
    import littoral
    return str(littoral.build_native(force=False))


def _mut(seq: str, rate: float, rng: random.Random) -> str:
    alph = "ACGT"
    return "".join(alph[(alph.index(c) + rng.randrange(1, 4)) & 3] if rng.random() < rate else c for c in seq)


def test_ultralong_200kb_uncapped_nd_preserves_jensen_and_ani(tmp_path: Path):
    """200 kb reads exceed C32_OOA_TRIAL_CAP=4096 by ~5x. On non-overlapping 0.48x
    coverage with clean SpB anchoring eps_hat ~ 0.5%, uncapped nd_raw + half-up y4 +
    exact var_bin must call clean SpB (ANI >= 0.99) and reject a heterogeneous 0.93-ANI
    200 kb sister SpA (which v0.8.0 leaked via the independent 4096 clamp)."""
    rng = random.Random(20920)
    sp_a = "".join(rng.choices("ACGT", k=5_000_000))
    sp_b = "".join(rng.choices("ACGT", k=5_000_000))
    fa = tmp_path / "sp_a.fa"; fa.write_text(f">spA\n{sp_a}\n")
    fb = tmp_path / "sp_b.fa"; fb.write_text(f">spB\n{sp_b}\n")
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n"
        "10\t1\tfamily\tFamA\n100\t10\tgenus\tGenA\n1001\t100\tspecies\tSpA\n"
        "20\t1\tfamily\tFamB\n200\t20\tgenus\tGenB\n2001\t200\tspecies\tSpB\n"
    )
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"gA\t{fa}\t1001\t1001\t100\t10\tbacteria\t{len(sp_a)}\tSpA\n"
        f"gB\t{fb}\t2001\t2001\t200\t20\tbacteria\t{len(sp_b)}\tSpB\n"
    )
    ix = tmp_path / "ul.lit"
    bin_p = _bin_path()
    res = subprocess.run([bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax),
                          "--out", str(ix), "--threads", "2"], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr

    recs = []
    # 12 non-overlapping 200 kb reads across 5 Mb (0.48x depth -> OOA ANI governs!)
    for i in range(12):
        o = i * 400_000 + 50_000
        s = _mut(sp_b[o:o+200_000], 0.005, rng)
        recs.append(f"@b{i}\n{s}\n+\n{'I'*len(s)}\n")
    for i in range(12):
        o = i * 400_000 + 50_000
        rate = 0.015 if i < 2 else 0.075
        s = _mut(sp_a[o:o+200_000], rate, rng)
        recs.append(f"@a{i}\n{s}\n+\n{'I'*len(s)}\n")
    q = tmp_path / "ul200k.fq"; q.write_text("".join(recs))
    od = tmp_path / "out_ul"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(q), "--out-dir", str(od), "--threads", "2"],
                   check=True, capture_output=True)
    rows = {l.split("\t")[0]: l.split("\t") for l in (od / "species.tsv").read_text().splitlines()[1:]}
    assert rows["2001"][2] == "1" and float(rows["2001"][10]) >= 0.990, rows
    assert "1001" not in rows or rows["1001"][2] == "0", f"Heterogeneous 200 kb sister leaked: {rows}"



def test_cpp_uncapped_nd_halfup_y4_and_exact_var_bin_kills_parent(tmp_path: Path):
    """Direct C++ unit test verifying v0.9.0 PR #20 follow-up (half-up y4, uncapped nd_raw,
    no !is_pe 4*e4 shortcut in ooa_e2nd16_weight, and exact var_bin = p*(1-p)*e2nd/(se*se)).
    Fails on parent commit 23d66b08 and passes on v0.9.0."""
    import shutil
    cxx = shutil.which("g++") or shutil.which("clang++")
    assert cxx, "C++20 compiler required"
    nat = Path(__file__).resolve().parents[1] / "src/littoral/_native"
    src = tmp_path / "u_ooa.cpp"
    src.write_text(r"""
#include <cmath>
#include <cstdint>
#include <cstdio>
#include "profiler.hpp"
using namespace litd;
int main() {
    // 1. Half-up y4 rounding & uncapped nd_raw above 4096:
    //    e4 = 20000, nd = 5000, y4 = 15003 -> half-up y4 = (15003*4096 + 10000)/20000 = 3073 (vs trunc 3072)
    uint64_t y4 = 15003ULL, e4 = 20000ULL, nd = 5000ULL;
    pdetail::cap_ooa_evidence(y4, e4, nd);
    if (y4 != 3073ULL || e4 != 4096ULL || nd != 5000ULL) {
        std::fprintf(stderr, "FAIL cap: y4=%llu e4=%llu nd=%llu\n",
                     (unsigned long long)y4, (unsigned long long)e4, (unsigned long long)nd);
        return 1;
    }
    // 2. Unified ooa_e2nd16_weight without !is_pe 4*e4 shortcut:
    //    e4 = 4096, nd = 5000 -> ceil(4096^2 / 5000) = 3356 (parent 23d66b08 returned 4*4096 = 16384)
    uint64_t w_se = pdetail::ooa_e2nd16_weight(e4, nd, false);
    uint64_t w_pe = pdetail::ooa_e2nd16_weight(e4, nd, true);
    if (w_se != 3356ULL || w_pe != 3356ULL) {
        std::fprintf(stderr, "FAIL e2nd16: w_se=%llu w_pe=%llu\n",
                     (unsigned long long)w_se, (unsigned long long)w_pe);
        return 2;
    }
    // 3. Exact weighted-mean var_bin = p*(1-p)*e2nd/(se*se) on heterogeneous fragment weights:
    //    se = 1100, e2nd = 600 -> exact n_tr = se^2 / e2nd = 2016.67 (vs parent sum_nd = 2100.0)
    uint64_t s_e4 = 4400ULL, s_y4 = 2200ULL;
    uint64_t s_yy16 = 200ULL*200ULL + 2000ULL*2000ULL;
    uint64_t s_ye16 = 200ULL*400ULL + 2000ULL*4000ULL;
    uint64_t s_ee16 = 400ULL*400ULL + 4000ULL*4000ULL;
    uint64_t s_e2nd16 = 9600ULL;
    auto est = estimate_ani_ooa_raw(s_y4, s_e4, s_yy16, s_ye16, s_ee16, 2ULL, 1.0, 0.0, 0.0, 0.0, K_MER, 1.96, 2100ULL, s_e2nd16);
    if (std::fabs(est.n_eff - (1100.0 * 1100.0 / 600.0)) > 1.0) {
        std::fprintf(stderr, "FAIL var_bin n_eff: got=%.3f expected=%.3f\n",
                     est.n_eff, 1100.0 * 1100.0 / 600.0);
        return 3;
    }
    return 0;
}
""")
    exe = tmp_path / "u_ooa"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(src), "-lz", "-pthread", "-o", str(exe)], check=True)
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr


def test_cpp_format_v2_pos_shift_radix_gather_dispatch(tmp_path: Path):
    """Direct C++ unit test verifying explicit Format-v2 (is_v2=true, has_qd=false, has_ps=true)
    dispatch in execute_batched_radix_gather (which accessed nullptr rev_mask on parent 23d66b08)."""
    import shutil
    cxx = shutil.which("g++") or shutil.which("clang++")
    assert cxx, "C++20 compiler required"
    nat = Path(__file__).resolve().parents[1] / "src/littoral/_native"
    src = tmp_path / "u_v2disp.cpp"
    src.write_text(r"""
#include <cstdint>
#include <vector>
#include "chainer.hpp"
using namespace litd;
int main() {
    std::vector<uint32_t> pref((1U << 4) + 1U, 1U);
    pref[0] = 0U;
    uint32_t suf[1] = {0U};
    uint64_t val[1] = {pack_posting_v2(0U, false, false, 100U, 0U)};
    uint8_t pshifts[1] = {2U};
    RadixTableView tbl{};
    tbl.prefix32 = pref.data();
    tbl.prefix64 = nullptr;
    tbl.key_suf = suf;
    tbl.val = val;
    tbl.overflow = nullptr;
    tbl.rev_mask = nullptr; // has_qd == false!
    tbl.format_version = 2U;
    tbl.prefix_bits = 4U;
    tbl.key_shift = 50;
    tbl.valid = true;
    std::vector<RadixQueryItem> items(2);
    items[0] = {}; items[0].sync_idx = 5U; items[0].is_qdecoy = 0U;
    items[1] = {}; items[1].sync_idx = 7U; items[1].is_qdecoy = 1U; // skipped iff HasQDecoy == false!
    uint32_t max_q[2] = {1U, 0U};
    uint32_t out_off[3] = {0U, 0U, 0U};
    std::vector<Anchor> out_pool;
    std::vector<uint32_t> hit_idx;
    std::vector<uint64_t> hit_val;
    uint64_t dirty = execute_batched_radix_gather(
        items, max_q, 2U, out_pool, out_off, tbl, hit_idx, hit_val, pshifts, 1U);
    if (dirty != 1ULL || out_pool.size() != 1U || out_pool[0].ref_pos != (100U << 2U) || anchor_is_decoy(out_pool[0].key) || out_pool[0].sync_idx != 5U) return 1;
    return 0;
}
""")
    exe = tmp_path / "u_v2disp"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(src), "-pthread", "-o", str(exe)], check=True)
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
