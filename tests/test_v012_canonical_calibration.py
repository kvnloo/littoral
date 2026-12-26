from __future__ import annotations

import csv
import json
import random
import subprocess
from pathlib import Path

import littoral


def _revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _make_genome(length: int, seed: int, gc: float = 0.50) -> str:
    bases_at = ("A", "T")
    bases_gc = ("G", "C")
    gc_thr = int(round(gc * 65536))
    st = seed & 0xFFFFFFFFFFFFFFFF
    out = []
    for _ in range(length):
        st = (st * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        pick_gc = ((st >> 32) & 0xFFFF) < gc_thr
        bit = (st >> 48) & 1
        out.append(bases_gc[bit] if pick_gc else bases_at[bit])
    return "".join(out)


def _mutate(seq: str, rate: float, rng: random.Random) -> str:
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    return "".join(rng.choice(alts[c]) if rng.random() < rate else c for c in seq)


def _sim_pe(seq: str, cov: float, err: float, rng: random.Random, b1: list[str], b2: list[str],
            pfx: str, rl: int = 150, ins: int = 330) -> None:
    n_pairs = max(1, int(round(cov * len(seq) / (2.0 * rl))))
    q = "I" * rl
    lim = len(seq) - ins
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    for i in range(n_pairs):
        p = rng.randint(0, lim)
        r1 = seq[p : p + rl]
        r2 = _revcomp(seq[p + ins - rl : p + ins])
        if err > 0.0:
            r1 = "".join(rng.choice(alts[c]) if rng.random() < err else c for c in r1)
            r2 = "".join(rng.choice(alts[c]) if rng.random() < err else c for c in r2)
        b1.append(f"@{pfx}_{i}/1\n{r1}\n+\n{q}\n")
        b2.append(f"@{pfx}_{i}/2\n{r2}\n+\n{q}\n")


def _load_sp(out_dir: Path) -> dict[int, dict[str, str]]:
    res: dict[int, dict[str, str]] = {}
    with open(out_dir / "species.tsv", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row.get("called", "1") == "1":
                res[int(row["species_taxid"])] = row
    return res


def test_trunc_pois_iqm_core_convexity_linear_lof_and_retired_cliffs(tmp_path: Path) -> None:
    hdr_dir = Path(littoral.__file__).resolve().parent / "_native"
    cpp = tmp_path / "check_v012_math.cpp"
    exe = tmp_path / "check_v012_math"
    cpp.write_text('\n#include <cmath>\n#include <cstdint>\n#include <iostream>\n#include <random>\n#include <vector>\n#include "stats.hpp"\n\nusing namespace litd;\n\nint main() {\n    // (A) Exact trunc_pois_iqm unbiasedness under Poisson coverage across 0.75x, 1.5x, 3.0x, 10.0x\n    const uint32_t n_slots = 4096U;\n    std::mt19937_64 rng(42ULL);\n    for (double lam_true : {0.75, 1.5, 3.0, 10.0}) {\n        std::poisson_distribution<uint32_t> pois(lam_true);\n        std::vector<uint32_t> u_s(n_slots, 0U), r_s(n_slots, 0U);\n        for (uint32_t i = 0; i < n_slots; ++i) {\n            uint32_t c = pois(rng);\n            u_s[i] = c;\n            r_s[i] = c * 3U;\n        }\n        auto bc = estimate_bulk_cov_sat(u_s.data(), r_s.data(), n_slots, 0.001, 0.01);\n        double ratio = bc.cov / (lam_true * 3.0);\n        if (!(ratio > 0.94 && ratio < 1.06)) {\n            std::cerr << "FAIL A lam=" << lam_true << " ratio=" << ratio << "\\n";\n            return 1;\n        }\n    }\n\n    // (A2) Bonferroni repeat-spike clean_frac: 80 high-copy (60x) repeat slots + 4016 2x chromosomal slots\n    {\n        std::vector<uint32_t> u_sp(n_slots, 2U), r_sp(n_slots, 2U);\n        for (uint32_t i = 0; i < 80U; ++i) { u_sp[i] = 60U; r_sp[i] = 60U; }\n        auto bc_sp = estimate_bulk_cov_sat(u_sp.data(), r_sp.data(), n_slots, 0.001, 0.01);\n        // True chromosomal mass share = (4016 * 2) / (4016 * 2 + 80 * 60) = 8032 / 12832 = 0.626\n        if (!(bc_sp.clean_frac > 0.55 && bc_sp.clean_frac < 0.72)) {\n            std::cerr << "FAIL A2 clean_frac=" << bc_sp.clean_frac << "\\n";\n            return 9;\n        }\n    }\n\n    // (B) Core-conditioned convexity debiasing\n    {\n        AniOoaRaw raw{};\n        raw.p_hat = std::pow(0.988, 23.0);\n        raw.ani_raw = 0.988; raw.ani_raw_lo = 0.986; raw.ani_raw_hi = 0.990;\n        raw.se_log_lo = 0.0005; raw.se_log_hi = 0.0005;\n        AniJack jk{};\n        jk.has_jack = true;\n        jk.ani_jack = 0.953; jk.se_jack = 0.0008;\n        jk.ani_jack_lo = 0.9515; jk.ani_jack_hi = 0.9545;\n        jk.se_log_fish = 0.0006; jk.f_ge2 = 1.0; jk.k_mer_used = 23; jk.med_u = 10U;\n        auto ad = finalize_ani_dual(raw, jk, 0.001, 0.0002, 0.0002, ANI_Z_95, 4000U, 4096U);\n        if (!(ad.ani_hi_call < 0.950)) {\n            std::cerr << "FAIL B core_conv ani_hi_call=" << ad.ani_hi_call << "\\n";\n            return 2;\n        }\n    }\n\n    // (C) Wilks DTP minimum bulk bins derived from tail_alpha\n    if (!(dtp_min_bulk_bins(0.01) == 10U && dtp_min_bulk_bins(0.001) == 14U)) {\n        std::cerr << "FAIL C dtp_min_bulk_bins\\n";\n        return 3;\n    }\n\n    // (D1) Unbiased pre-thinning distinct_est() under deterministic reservoir thinning\n    {\n        LofSpeciesAcc acc;\n        for (uint32_t i = 0; i < 6000U; ++i) {\n            acc.push(LofFragRec{0U, i, 20U, static_cast<uint16_t>(330U + (i % 17U)), 100U, 72U, 70U, 0U});\n        }\n        acc.compact();\n        if (!(acc.distinct_est() > 5000.0)) {\n            std::cerr << "FAIL D1 distinct_est=" << acc.distinct_est() << "\\n";\n            return 4;\n        }\n    }\n\n    // (D2) Zellner tau2 = 1 / d_act power on 6D shifted foreign species (tau2=1/6 detects; loose 0.35 misses)\n    {\n        const uint32_t ns = 6U;\n        std::vector<LofSpeciesAcc> acc(ns);\n        std::vector<double> em(ns, 20000.0);\n        std::vector<uint8_t> cand(ns, 1U);\n        std::vector<uint64_t> tids = {101, 102, 103, 104, 105, 999};\n        for (uint32_t s = 0; s < 5U; ++s) {\n            for (uint32_t i = 0; i < 1200U; ++i) {\n                acc[s].push(LofFragRec{s, i, 20U, static_cast<uint16_t>(330 + (i % 41) - 20),\n                                       static_cast<uint8_t>(96 + (i % 9)),\n                                       static_cast<uint8_t>(72 + (i % 7) - 3),\n                                       static_cast<uint8_t>(68 + ((i * 3) % 7) - 3), 0U});\n            }\n            acc[s].compact();\n        }\n        em[5] = 400.0;\n        for (uint32_t i = 0; i < 300U; ++i) {\n            acc[5].push(LofFragRec{5U, i, 20U, static_cast<uint16_t>(331 + (i % 41) - 20),\n                                   static_cast<uint8_t>(96 + (i % 9)),\n                                   static_cast<uint8_t>(70 + (i % 7) - 3),\n                                   static_cast<uint8_t>(66 + ((i * 3) % 7) - 3), 0U});\n        }\n        acc[5].compact();\n        auto rej = compute_coherent_lof_rejections(ns, acc, em, tids, cand, 0.01);\n        if (rej[5] != 1U) { std::cerr << "FAIL D2 foreign\\n"; return 5; }\n        for (uint32_t s = 0; s < 5U; ++s) { if (rej[s] != 0U) { std::cerr << "FAIL D2 native\\n"; return 6; } }\n    }\n\n    // (D3) Linear outlier anchor weight w_s = u_p * u_n preserves a native minor species in an imbalanced\n    //      1-dominant + 5-minor community where quadratic u_p^2 collapses onto the dominant anchor and falsely rejects it.\n    {\n        const uint32_t ns = 7U;\n        std::vector<LofSpeciesAcc> acc(ns);\n        std::vector<double> em = {82000.0, 3500.0, 3500.0, 3500.0, 3500.0, 3500.0, 500.0};\n        std::vector<uint8_t> cand(ns, 1U);\n        std::vector<uint64_t> tids = {101, 102, 103, 104, 105, 106, 107};\n        for (uint32_t s = 0; s < 7U; ++s) {\n            uint32_t nr = (s == 0U) ? 2000U : 600U;\n            int si = (s == 0U) ? 24 : ((s == 6U) ? -16 : (static_cast<int>(s) - 3) * 3);\n            int sq = (s == 0U) ? 2 : 0;\n            for (uint32_t i = 0; i < nr; ++i) {\n                acc[s].push(LofFragRec{s, i, 20U, static_cast<uint16_t>(330 + si + (i % 41) - 20),\n                                       100U, static_cast<uint8_t>(72 + sq + (i % 7) - 3),\n                                       static_cast<uint8_t>(68 + sq + ((i * 3) % 7) - 3), 0U});\n            }\n            acc[s].compact();\n        }\n        auto rej = compute_coherent_lof_rejections(ns, acc, em, tids, cand, 0.01);\n        if (rej[6] != 0U) { std::cerr << "FAIL D3 linear-LOF falsely rejected native\\n"; return 7; }\n    }\n    return 0;\n}\n')
    subprocess.run(["g++", "-std=c++20", "-O2", f"-I{hdr_dir}", str(cpp), "-o", str(exe)], check=True)
    res = subprocess.run([str(exe)], capture_output=True, text=True)
    assert res.returncode == 0, f"C++ math check failed rc={res.returncode}: {res.stderr}"


def test_clean_frac_mass_floor_renewal_bleed_and_host_bloom_guard(tmp_path: Path) -> None:
    rng = random.Random(20261225)
    hdr = "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"

    # 1. Renewal error-bleed thinning: 80 kb shared (200 kb genomes), 4,000 dominant + 210 minor 6%-err 1.5 kb reads
    sh_rn = _make_genome(80_000, 6101)
    g_dom = sh_rn + _make_genome(120_000, 6102)
    g_rel = sh_rn + _make_genome(120_000, 6103)
    fa_d, fa_r = tmp_path / "dom.fa", tmp_path / "rel.fa"
    fa_d.write_text(f">dom\n{g_dom}\n")
    fa_r.write_text(f">rel\n{g_rel}\n")
    man = tmp_path / "man.tsv"
    tax = tmp_path / "tax.tsv"
    man.write_text(hdr + f"dom\t{fa_d}\t562\t562\t561\t543\tbacteria\t{len(g_dom)}\tDomSp\n"
                       + f"rel\t{fa_r}\t564\t564\t561\t543\tbacteria\t{len(g_rel)}\tRelSp\n")
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "2\t1\tdomain\tBacteria\n"
        "543\t2\tfamily\tEnterobacteriaceae\n"
        "561\t543\tgenus\tEscherichia\n"
        "562\t561\tspecies\tDomSp\n"
        "564\t561\tspecies\tRelSp\n"
    )
    idx_ren = tmp_path / "ren.lit"
    littoral.build_index(man, tax, idx_ren, threads=2)
    rng_rn = random.Random(6200)
    tr_rn = {"A": "C", "C": "G", "G": "T", "T": "A"}
    q_lr = "5" * 1500
    lines_lr: list[str] = []
    for i in range(4000):
        p = rng_rn.randint(0, len(g_dom) - 1501)
        arr = list(g_dom[p : p + 1500])
        for j in range(1500):
            if rng_rn.random() < 0.06:
                arr[j] = tr_rn[arr[j]]
        lines_lr.append(f"@d{i}\n{''.join(arr)}\n+\n{q_lr}\n")
    for i in range(210):
        p = rng_rn.randint(0, len(g_rel) - 1501)
        arr = list(g_rel[p : p + 1500])
        for j in range(1500):
            if rng_rn.random() < 0.06:
                arr[j] = tr_rn[arr[j]]
        lines_lr.append(f"@r{i}\n{''.join(arr)}\n+\n{q_lr}\n")
    fq_ren = tmp_path / "ren_lr.fq"
    fq_ren.write_text("".join(lines_lr))
    od_ren = tmp_path / "od_ren"
    littoral.profile(idx_ren, fq_ren, od_ren, threads=4)
    sp_ren = _load_sp(od_ren)
    assert set(sp_ren) == {562, 564}, f"Renewal bleed failed to recover 564: {set(sp_ren)}"

    # 2. Host-Bloom calibration guard: hostless 3%-diverged bacterium sharing a 1.5 kb 2%-div chrM motif with host
    #    (n_reads_host ~ 100 is below (host_p0 + alpha_fdr) * n_reads_micro -> must NOT use host_ooa for eps calibration!)
    motif_chrm = _make_genome(1_500, 2001)
    g_bac = motif_chrm + _make_genome(398_500, 2002)
    g_host = _mutate(motif_chrm, 0.02, rng) + _make_genome(400_000, 2003)
    fa_b, fa_h = tmp_path / "bac.fa", tmp_path / "host.fa"
    fa_b.write_text(f">bac\n{g_bac}\n")
    fa_h.write_text(f">host\n{g_host}\n")
    man_h = tmp_path / "man_h.tsv"
    tax_h = tmp_path / "tax_h.tsv"
    man_h.write_text(hdr + f"bac\t{fa_b}\t562\t562\t561\t543\tbacteria\t{len(g_bac)}\tBac\n")
    tax_h.write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n2\t1\tdomain\tBacteria\n562\t2\tspecies\tBac\n")
    idx_h = tmp_path / "host_guard.lit"
    littoral.build_index(man_h, tax_h, idx_h, host=fa_h, threads=2)
    # Sample is 3.5%-diverged bacterial strain (so microbial OOA is noisy/untrusted) with 0.1% sequencing error:
    g_bac_sample = motif_chrm + _mutate(g_bac[1_500:], 0.035, rng)
    b1: list[str] = []
    b2: list[str] = []
    _sim_pe(g_bac_sample, 20.0, 0.001, rng, b1, b2, "bac")
    f1, f2 = tmp_path / "hg1.fq", tmp_path / "hg2.fq"
    f1.write_text("".join(b1))
    f2.write_text("".join(b2))
    od_hg = tmp_path / "od_hg"
    littoral.profile(idx_h, f1, od_hg, r2=f2, threads=2)
    summ = json.loads((od_hg / "summary.json").read_text())
    est_eps = float(summ.get("estimated_error_rate", 0.0))
    eps_src = str(summ.get("error_rate_source", ""))
    assert eps_src != "host" and est_eps < 0.005, f"Hostless chrM motif hijacked eps calibration: src={eps_src}, eps={est_eps:.5f}"

    # 3. Spike-cleaned chromosomal mass floor (clean_frac * ref_bases) anchoring PacBio indel+sub long-read abundance
    #    (3% 1-bp indels + 6% subs knock out syncmers far faster than substitution-only eps_hat predicts;
    #     bc.clean_frac * ref_bases anchors b_cov cleanly, lifting taxonomic_abundance vs unfloored cov!)
    g_rep = _make_genome(250_000, 3001)
    g_ctrl = _make_genome(250_000, 3002)
    fr1, fr2 = tmp_path / "rep.fa", tmp_path / "ctrl.fa"
    fr1.write_text(f">rep\n{g_rep}\n")
    fr2.write_text(f">ctrl\n{g_ctrl}\n")
    man_r = tmp_path / "man_r.tsv"
    tax_r = tmp_path / "tax_r.tsv"
    man_r.write_text(hdr + f"rep\t{fr1}\t562\t562\t561\t543\tbacteria\t{len(g_rep)}\tRepSp\n"
                         + f"ctrl\t{fr2}\t564\t564\t561\t543\tbacteria\t{len(g_ctrl)}\tCtrlSp\n")
    tax_r.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "2\t1\tdomain\tBacteria\n"
        "562\t2\tspecies\tRepSp\n"
        "564\t2\tspecies\tCtrlSp\n"
    )
    idx_r = tmp_path / "rep.lit"
    littoral.build_index(man_r, tax_r, idx_r, threads=2)
    def _mut_pb(s: str) -> str:
        alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
        out = []
        for c in s:
            u = rng.random()
            if u < 0.03:
                continue  # 3% 1-bp deletion (classic PacBio CLR subread indel error!)
            elif u < 0.09:
                out.append(rng.choice(alts[c]))
            else:
                out.append(c)
        return "".join(out)
    fq_pb = tmp_path / "pb_cf.fq"
    pb_l: list[str] = []
    # 10x depth of PacBio CLR (3% del + 6% sub) on 562 + 10x clean 4kb reads on 564 (true abundance = 0.50 / 0.50):
    for i in range(625):
        p = rng.randint(0, len(g_rep) - 4000)
        rd = _mut_pb(g_rep[p : p + 4000])
        pb_l.append(f"@p{i}\n{rd}\n+\n{'+'*len(rd)}\n")
    for i in range(625):
        p = rng.randint(0, len(g_ctrl) - 4000)
        rd = _mutate(g_ctrl[p : p + 4000], 0.005, rng)
        pb_l.append(f"@c{i}\n{rd}\n+\n{'I'*len(rd)}\n")
    fq_pb.write_text("".join(pb_l))
    od_rep = tmp_path / "od_rep"
    littoral.profile(idx_r, fq_pb, od_rep, threads=4)
    sp_rep = _load_sp(od_rep)
    assert set(sp_rep) == {562, 564}, f"Expected both species: {set(sp_rep)}"
    tax_ab_rep = float(sp_rep[562]["taxonomic_abundance"])
    assert tax_ab_rep > 0.35, f"PacBio CLR indel+sub taxonomic_abundance collapsed without clean_frac floor: {tax_ab_rep:.5f}"


def test_close_relative_coinfection_and_heterogeneous_lr_isolate_nonregression(tmp_path: Path) -> None:
    rng = random.Random(20261226)
    sh_200k = _make_genome(200_000, 4001)
    g_dom = sh_200k + _make_genome(800_000, 4002)
    g_min = sh_200k + _make_genome(800_000, 4003)
    fd, fm = tmp_path / "dom.fa", tmp_path / "min.fa"
    fd.write_text(f">dom\n{g_dom}\n")
    fm.write_text(f">min\n{g_min}\n")
    man = tmp_path / "man.tsv"
    tax = tmp_path / "tax.tsv"
    man.write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\ndom\t{fd}\t562\t562\t561\t543\tbacteria\t{len(g_dom)}\tDomSp\nmin\t{fm}\t623\t623\t561\t543\tbacteria\t{len(g_min)}\tMinSp\n")
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "2\t1\tdomain\tBacteria\n"
        "561\t2\tgenus\tEscherichia\n"
        "562\t561\tspecies\tDomSp\n"
        "623\t561\tspecies\tMinSp\n"
    )
    idx = tmp_path / "co.lit"
    littoral.build_index(man, tax, idx, threads=2)

    # 1. 20%-shared co-infection (30x 2%-diverged dominant + 2x minor)
    g_dom_div = _mutate(g_dom, 0.02, rng)
    b1: list[str] = []
    b2: list[str] = []
    _sim_pe(g_dom_div, 30.0, 0.002, rng, b1, b2, "dom")
    _sim_pe(g_min, 2.0, 0.002, rng, b1, b2, "min")
    c1, c2 = tmp_path / "co1.fq", tmp_path / "co2.fq"
    c1.write_text("".join(b1))
    c2.write_text("".join(b2))
    od_co = tmp_path / "od_co"
    littoral.profile(idx, c1, od_co, r2=c2, threads=2)
    sp_co = _load_sp(od_co)
    assert 562 in sp_co and 623 in sp_co, f"20%-shared co-infection dropped minor species: {list(sp_co)}"

    # 2. Single-species 97.5%-ANI heterogeneous Q27 (0.2%) + Q12 (6%) 2 kb long-read isolate
    g_het = _mutate(g_dom, 0.025, rng)
    fq_het = tmp_path / "het.fq"
    het_lines: list[str] = []
    for i in range(4_000):
        p = rng.randint(0, len(g_het) - 2000)
        er = 0.002 if (i % 2 == 0) else 0.06
        qch = "H" if (i % 2 == 0) else "-"
        het_lines.append(f"@h{i}\n{_mutate(g_het[p:p+2000], er, rng)}\n+\n{qch*2000}\n")
    fq_het.write_text("".join(het_lines))
    od_het = tmp_path / "od_het"
    littoral.profile(idx, fq_het, od_het, threads=2)
    sp_het = _load_sp(od_het)
    assert 562 in sp_het, f"97.5%-ANI heterogeneous LR isolate dropped: {list(sp_het)}"
    ani_het = float(sp_het[562]["estimated_ani"])
    assert ani_het >= 0.965, f"Heterogeneous LR isolate ANI over-penalized: {ani_het:.5f}"
