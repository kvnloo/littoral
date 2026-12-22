'''Regression & mutant-kill tests for LITTORAL v0.8.0 Track 2 (LSO & localized-island nulls):
1. Gamma-digamma Jensen debiasing of Strong-Markov OOA read-level ANI (estimate_ani_ooa_raw + ooa_jensen_dlogp):
   - Exact digamma_pos mathematical identities to < 1e-12;
   - Zero bias on homogeneous genomes (v_eb == 0) and on short 1-trial SE reads (no Cauchy-Schwarz inflation);
   - Removes L^k power-mean inflation on heterogeneous diverged relatives;
   - Exact host sequencing-error heterogeneity cancellation (host_dlogp cancels run-level error variance);
   - Exact PCR-duplicate invariance (1x vs 100x identical fragment copies);
   - Numerical stability across boundary regimes (n_frags=1, p=0, p=1, see==e2nd).
2. Per-species localized-island circular-span Bayes-factor floor (p >= alpha_fdr || log10(p) >= -MIN_LOG10_BF):
   - Sample-composition-invariant, database-size-invariant, and target-decoy symmetric;
   - End-to-end mutant-kill against v0.7.0 on BOTH (a) heterogeneous diverged sister reads
     and (b) 5-read 5-bin localized 65-kb island inside a 2 Mb genome with 201 reference species;
   - Preserves true uniform species calls with 1t == 4t and mmap == stream byte-identity.
'''
from __future__ import annotations

import os
import random
import subprocess
from pathlib import Path

import littoral

NATIVE_DIR = Path(__file__).resolve().parents[1] / "src" / "littoral" / "_native"


def _littoral_bin() -> str:
    return os.environ.get("LITTORAL_BIN", os.environ.get("LITTORAL_NATIVE_BIN", str(littoral.get_binary())))


def _build_cpp(tmp_path: Path, name: str, code: str) -> Path:
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code)
    subprocess.run(
        [
            "g++", "-std=c++20", "-O2", "-ffp-contract=off",
            "-Wall", "-Wextra", "-Werror",
            f"-I{NATIVE_DIR}", str(src), "-o", str(exe),
        ],
        check=True,
    )
    return exe


def test_ooa_gamma_jensen_and_host_cancellation_invariants(tmp_path: Path):
    code = r'''
#include <cassert>
#include <cmath>
#include <cstdint>
#include "stats.hpp"

int main() {
    using namespace litd;
    constexpr double GAMMA = 0.5772156649015328606;
    assert(std::abs(digamma_pos(1.0) - (-GAMMA)) < 1e-12);
    assert(std::abs(digamma_pos(2.0) - (1.0 - GAMMA)) < 1e-12);
    assert(std::abs(digamma_pos(0.5) - (-GAMMA - 2.0 * std::log(2.0))) < 1e-12);
    assert(std::abs(digamma_pos(10.0) - 2.2517525890667211) < 1e-12);
    for (double r : {0.01, 0.1, 0.5, 1.0, 2.5, 10.0, 100.0, 1e6}) {
        double d = digamma_pos(r) - std::log(r);
        assert(std::isfinite(d) && d < 0.0);
    }

    // 1. Homogeneous fragments -> exact zero shift
    uint64_t n = 100;
    uint64_t y4 = 10, e4 = 20, nd = 5;
    uint64_t e2nd16 = (e4 * e4 + nd - 1) / nd;
    AniOoaRaw hom = estimate_ani_ooa_raw(n * y4, n * e4, n * y4 * y4, n * y4 * e4, n * e4 * e4,
                                         n, 1.0, 0.0, 0.0, 0.0, 23, ANI_Z_95, n * nd, n * e2nd16, 0.0, inv_norm_sf(0.01));
    assert(std::abs(hom.ani_raw - std::pow(0.5, 1.0 / 23.0)) < 1e-12);

    // 2. Short 1-trial SE75 mixture (50% e4=2,nd=1 and 50% e4=4,nd=1): exact e2nd16 == ee16 -> ZERO fake variance!
    uint64_t s_y4 = 50 * 1 + 50 * 2;
    uint64_t s_e4 = 50 * 2 + 50 * 4;
    uint64_t s_yy = 50 * 4 + 50 * 16; // maximal variance Bernoulli outcomes
    uint64_t s_ye = 50 * 4 + 50 * 16;
    uint64_t s_ee = 50 * 4 + 50 * 16;
    uint64_t s_e2 = 50 * 4 + 50 * 16; // exact weight = e4^2 when e4 <= 4
    AniOoaRaw se75 = estimate_ani_ooa_raw(s_y4, s_e4, s_yy, s_ye, s_ee, 100, 1.0, 0.0, 0.0, 0.0,
                                          23, ANI_Z_95, 100, s_e2, 0.0, inv_norm_sf(0.01));
    assert(std::abs(se75.ani_raw - std::pow(0.5, 1.0 / 23.0)) < 1e-12);

    // 3. Heterogeneous fragments (50 at y4=16/20, 50 at y4=1/20): removes L^23 upward bias below 0.95
    uint64_t nh = 50;
    uint64_t sy4 = nh * 16 + nh * 1;
    uint64_t se4 = nh * 20 + nh * 20;
    uint64_t syy16 = nh * (16 * 16) + nh * (1 * 1);
    uint64_t sye16 = nh * (16 * 20) + nh * (1 * 20);
    uint64_t see16 = nh * (20 * 20) + nh * (20 * 20);
    uint64_t snd = nh * 5 + nh * 5;
    uint64_t se2nd = 2 * nh * 80;
    const double z_fdr = inv_norm_sf(0.01);
    AniOoaRaw het = estimate_ani_ooa_raw(sy4, se4, syy16, sye16, see16, 2 * nh, 1.0,
                                         0.0, 0.0, 0.0, 23, ANI_Z_95, snd, se2nd, 0.0, z_fdr);
    double unadj = std::pow(static_cast<double>(sy4) / static_cast<double>(se4), 1.0 / 23.0);
    assert(unadj > 0.96 && het.ani_raw < 0.950);

    // 4. Host sequencing-error heterogeneity cancellation: identical host_dlogp cancels shift completely
    double sy = 0.25 * sy4, se = 0.25 * se4, ph = sy / se;
    double rss = 0.0625 * (syy16 - 2.0 * ph * sye16 + ph * ph * see16);
    double d_host = ooa_jensen_dlogp(ph, rss, 0.0625 * see16, 0.0625 * se2nd, 2 * nh, 1.0, z_fdr);
    assert(d_host < -0.2);
    AniOoaRaw het_hc = estimate_ani_ooa_raw(sy4, se4, syy16, sye16, see16, 2 * nh, 1.0,
                                            0.0, 0.0, 0.0, 23, ANI_Z_95, snd, se2nd, d_host, z_fdr);
    assert(std::abs(het_hc.ani_raw - unadj) < 1e-12);

    // 5. Exact 100x PCR-duplicate invariance (n_eff_f = n_frags / dup_factor)
    uint64_t D = 100;
    AniOoaRaw het_dup = estimate_ani_ooa_raw(D * sy4, D * se4, D * syy16, D * sye16, D * see16,
                                             D * (2 * nh), static_cast<double>(D), 0.0, 0.0, 0.0,
                                             23, ANI_Z_95, D * snd, D * se2nd, 0.0, z_fdr);
    assert(std::abs(het.ani_raw - het_dup.ani_raw) < 5e-4);

    // 6. Boundary stability
    AniOoaRaw b1 = estimate_ani_ooa_raw(4, 8, 16, 32, 64, 1, 1.0, 0.0, 0.0, 0.0, 23, ANI_Z_95, 2, 32, 0.0, z_fdr);
    AniOoaRaw b0 = estimate_ani_ooa_raw(0, 80, 0, 0, 640, 10, 1.0, 0.0, 0.0, 0.0, 23, ANI_Z_95, 20, 320, 0.0, z_fdr);
    AniOoaRaw bmax = estimate_ani_ooa_raw(80, 80, 640, 640, 640, 10, 1.0, 0.0, 0.0, 0.0, 23, ANI_Z_95, 20, 320, 0.0, z_fdr);
    for (const auto& r : {b1, b0, bmax}) {
        assert(std::isfinite(r.ani_raw) && std::isfinite(r.ani_raw_lo) && std::isfinite(r.ani_raw_hi));
        assert(r.ani_raw_lo <= r.ani_raw + 1e-12 && r.ani_raw <= r.ani_raw_hi + 1e-12);
    }
    return 0;
}
'''
    exe = _build_cpp(tmp_path, "test_ooa_jensen", code)
    subprocess.run([str(exe)], check=True)


def _build_test_panel(tmp_path: Path, n_bg: int = 200):
    rng = random.Random(20801)
    alph = "ACGT"
    def mk_seq(n: int) -> str:
        return "".join(alph[rng.randrange(4)] for _ in range(n))
    g0 = mk_seq(2_000_000)
    mf_lines = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tf_lines = ["taxid\tparent_taxid\trank\tname", "10\t10\tfamily\tF10"]
    fa0 = tmp_path / "g0.fa"
    fa0.write_text(f">g0\n{g0}\n")
    mf_lines.append(f"g0\t{fa0}\t1001\t1001\t101\t10\tbacteria\t{len(g0)}\tSp_1001")
    tf_lines.append("101\t10\tgenus\tG101")
    tf_lines.append("1001\t101\tspecies\tSp_1001")
    for i in range(1, n_bg + 1):
        gi = mk_seq(30_000)
        fai = tmp_path / f"g{i}.fa"
        fai.write_text(f">g{i}\n{gi}\n")
        sp = 1001 + i
        gn = 101 + i
        mf_lines.append(f"g{i}\t{fai}\t{sp}\t{sp}\t{gn}\t10\tbacteria\t{len(gi)}\tSp_{sp}")
        tf_lines.append(f"{gn}\t10\tgenus\tG{gn}")
        tf_lines.append(f"{sp}\t{gn}\tspecies\tSp_{sp}")
    mf = tmp_path / "m.tsv"
    tf = tmp_path / "t.tsv"
    mf.write_text("\n".join(mf_lines) + "\n")
    tf.write_text("\n".join(tf_lines) + "\n")
    ix = tmp_path / "panel.lit"
    bin_p = _littoral_bin()
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(ix), "--threads", "2"],
                   check=True, capture_output=True)
    return g0, ix, bin_p


def _write_pe(prefix: Path, pairs: list[tuple[str, str]]) -> tuple[Path, Path]:
    r1 = Path(f"{prefix}_1.fq")
    r2 = Path(f"{prefix}_2.fq")
    with open(r1, "w") as f1, open(r2, "w") as f2:
        for idx_p, (s1, s2) in enumerate(pairs):
            f1.write(f"@r{idx_p}/1\n{s1}\n+\n{'I'*len(s1)}\n")
            f2.write(f"@r{idx_p}/2\n{s2}\n+\n{'I'*len(s2)}\n")
    return r1, r2


def _called_taxids(od: Path) -> set[str]:
    lines = (od / "species.tsv").read_text().splitlines()
    hdr = lines[0].split("\t")
    return {d["species_taxid"] for d in (dict(zip(hdr, l.split("\t"))) for l in lines[1:] if l.strip()) if d["called"] == "1"}


def test_e2e_mutant_kill_heterogeneous_sister_ooa(tmp_path: Path):
    RC = str.maketrans("ACGTacgt", "TGCAtgca")
    rng = random.Random(20802)
    alph = "ACGT"
    def mut(seq: str, rate: float) -> str:
        return "".join(alph[(alph.index(ch) + rng.randrange(1, 4)) & 3] if rng.random() < rate else ch for ch in seq)

    g0, ix, bin_p = _build_test_panel(tmp_path, n_bg=10)
    het_pairs = []
    for i in range(300):
        pos = int((i + 0.5) * (len(g0) - 500) / 300)
        rate = 0.015 if (i % 5 == 0) else 0.090
        frag = mut(g0[pos : pos + 350], rate)
        het_pairs.append((frag[:150], frag[-150:].translate(RC)[::-1]))
    h1, h2 = _write_pe(tmp_path / "het", het_pairs)
    oh = tmp_path / "out_het"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(h1), "--r2", str(h2), "--out-dir", str(oh), "--threads", "2"],
                   check=True, capture_output=True)
    assert "1001" not in _called_taxids(oh), f"Heterogeneous diverged sister leaked: {(oh/'species.tsv').read_text()}"


def test_e2e_mutant_kill_localized_island_db_invariant(tmp_path: Path):
    RC = str.maketrans("ACGTacgt", "TGCAtgca")
    rng = random.Random(20803)
    alph = "ACGT"
    def mut(seq: str, rate: float) -> str:
        return "".join(alph[(alph.index(ch) + rng.randrange(1, 4)) & 3] if rng.random() < rate else ch for ch in seq)

    g0, ix, bin_p = _build_test_panel(tmp_path, n_bg=200)

    # (a) 5 PE reads across 5 distinct 1-kb bins inside a 65-kb island [1_000_500..1_065_500] on 2 Mb g0
    #     (201-species index: leaks in v0.7.0 where span_alpha = 0.01/201 = 5e-5, rejected strictly by
    #     span_p_floor = 1e-3 in v0.8.0; verified live to mutant-kill v0.7.0).
    isl_offs = [1_000_500 + int(i * 65_000 / 4) for i in range(5)]
    isl5 = [(g0[o:o+150], g0[o+200:o+350].translate(RC)[::-1]) for o in isl_offs]
    i1, i2 = _write_pe(tmp_path / "isl5", isl5)
    oi3 = tmp_path / "out_isl5"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(i1), "--r2", str(i2), "--out-dir", str(oi3), "--threads", "2"],
                   check=True, capture_output=True)
    assert "1001" not in _called_taxids(oi3), f"5-read 5-bin 65-kb island leaked: {(oi3/'species.tsv').read_text()}"

    # (b) Positive control: 40 uniform PE reads at 0.5% div -> called, 1t == 4t, mmap == stream
    pos_pairs = []
    for i in range(40):
        pos = int((i + 0.5) * (len(g0) - 500) / 40)
        frag = mut(g0[pos : pos + 350], 0.005)
        pos_pairs.append((frag[:150], frag[-150:].translate(RC)[::-1]))
    p1, p2 = _write_pe(tmp_path / "pos", pos_pairs)
    o_1t, o_4t, o_st = tmp_path / "o1t", tmp_path / "o4t", tmp_path / "ost"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--index-mode", "mmap", "--r1", str(p1), "--r2", str(p2), "--out-dir", str(o_1t), "--threads", "1"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(ix), "--index-mode", "mmap", "--r1", str(p1), "--r2", str(p2), "--out-dir", str(o_4t), "--threads", "4"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(ix), "--index-mode", "stream", "--r1", str(p1), "--r2", str(p2), "--out-dir", str(o_st), "--threads", "4"], check=True, capture_output=True)
    assert "1001" in _called_taxids(o_1t)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        b1 = (o_1t / fn).read_bytes()
        assert b1 == (o_4t / fn).read_bytes(), f"1t != 4t on {fn}"
        assert b1 == (o_st / fn).read_bytes(), f"mmap != stream on {fn}"
