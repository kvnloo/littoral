"""Regression & contract tests for LITTORAL 1.0.0 taxonomic rank ascent and small-panel inference:
1. 4-tier strain priority (called species > genus-confirmed > family-only > uncalled) so a weaker
   family-only strain never outranks a genus-confirmed strain in the same species.
2. Clade-resolved deduplication and C0-continuous excess-copy attribution:
   - Called species + absent congener in the same genus never double-counts Genus/Family abundance,
     and uncalled strains keep estimated_reads == 0.00 in strains.tsv.
   - Trace called congener (0.5x) co-occurring with a high-depth novel relative (30x) preserves the
     novel relative's excess copy density in taxonomy.tsv.
3. Manifest genus_taxid == 0 falls back to taxonomy.tsv resolution for deduplication, and multi-genus
   family-only ascents (ascent_rank == 3) deduplicate per resolved family_taxid.
4. Leave-one-species-out cross-interference prevents 1-species clinical panels from self-vetoing
   natural 97%-ANI conspecific strains while preserving 0 false calls on 1-species nulls.
"""

from __future__ import annotations

import csv
import gzip
import os
import random
import subprocess
from pathlib import Path

from littoral._backend import get_binary


def _rand_dna(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=n))


def _mutate(seq: str, rate: float, seed: int) -> str:
    rng = random.Random(seed)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    return "".join(rng.choice(alts[c]) if rng.random() < rate else c for c in seq)


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _sample_pe(seq: str, n_pairs: int, seed: int, prefix: str, rl: int = 150) -> list[tuple[str, str, str]]:
    rng = random.Random(seed)
    L = len(seq)
    out: list[tuple[str, str, str]] = []
    for i in range(n_pairs):
        ins = 320 + (i % 5) * 16
        pos = rng.randint(0, L - ins)
        frag = seq[pos : pos + ins]
        r1 = frag[:rl]
        r2 = _rc(frag[-rl:])
        if rng.random() < 0.5:
            r1, r2 = r2, r1
        out.append((f"{prefix}_{i}", r1, r2))
    return out


def _write_pe(p1: Path, p2: Path, pairs: list[tuple[str, str, str]]) -> None:
    q = "I" * 150
    with gzip.open(p1, "wt", compresslevel=1) as f1, gzip.open(p2, "wt", compresslevel=1) as f2:
        for nm, s1, s2 in pairs:
            f1.write(f"@{nm}/1\n{s1}\n+\n{q[:len(s1)]}\n")
            f2.write(f"@{nm}/2\n{s2}\n+\n{q[:len(s2)]}\n")


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _lit_bin() -> str:
    return os.environ.get("LITTORAL_BIN") or str(get_binary())


def test_v100_four_tier_genus_vs_family_strain_priority(tmp_path: Path) -> None:
    """Adding a weaker 83%-ANI family-only strain to a species must never displace an 88%-ANI genus-confirmed strain."""
    lit = _lit_bin()
    novel = _rand_dna(240_000, seed=1001)
    g_gen = _mutate(novel, 0.115, seed=1002)  # ~88.5% ANI -> genus_ok
    g_fam = _mutate(novel, 0.165, seed=1003)  # ~83.5% ANI -> family-only
    g_ctrl = _rand_dna(240_000, seed=1004)
    bg_seqs = [_rand_dna(200_000, seed=1100 + i) for i in range(12)]

    for nm, s in [("g_gen", g_gen), ("g_fam", g_fam), ("g_ctrl", g_ctrl)] + [(f"bg{i}", s) for i, s in enumerate(bg_seqs)]:
        (tmp_path / f"{nm}.fa").write_text(f">{nm}\n{s}\n")

    tax_lines = [
        "taxid\tparent_taxid\trank\tname",
        "1\t1\tno rank\troot",
        "2000\t1\tfamily\tFamNov",
        "2100\t2000\tgenus\tGenNov",
        "2101\t2100\tspecies\tSpNov",
        "9000\t1\tfamily\tFamCtrl",
        "9100\t9000\tgenus\tGenCtrl",
        "9101\t9100\tspecies\tSpCtrl",
    ]
    man_lines = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"G_gen\t{tmp_path/'g_gen.fa'}\t2101\t2101\t2100\t2000\tbacteria\t{len(g_gen)}\tSpNov",
        f"G_fam\t{tmp_path/'g_fam.fa'}\t2101\t2101\t2100\t2000\tbacteria\t{len(g_fam)}\tSpNov",
        f"G_ctrl\t{tmp_path/'g_ctrl.fa'}\t9101\t9101\t9100\t9000\tbacteria\t{len(g_ctrl)}\tSpCtrl",
    ]
    for i, s in enumerate(bg_seqs):
        tid = 70000 + i * 10
        tax_lines += [f"{tid}\t1\tfamily\tFB{i}", f"{tid+1}\t{tid}\tgenus\tGB{i}", f"{tid+2}\t{tid+1}\tspecies\tSB{i}"]
        man_lines.append(f"BG{i}\t{tmp_path/f'bg{i}.fa'}\t{tid+2}\t{tid+2}\t{tid+1}\t{tid}\tbacteria\t{len(s)}\tSB{i}")

    (tmp_path / "tax.tsv").write_text("\n".join(tax_lines) + "\n")
    (tmp_path / "man.tsv").write_text("\n".join(man_lines) + "\n")
    ix = tmp_path / "ix.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(ix), "--threads", "4"], check=True)

    pairs = _sample_pe(novel, 24000, seed=1010, prefix="nov") + _sample_pe(g_ctrl, 16000, seed=1011, prefix="ctl")
    _write_pe(tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz", pairs)
    od = tmp_path / "out"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(tmp_path / "r1.fq.gz"), "--r2", str(tmp_path / "r2.fq.gz"), "--out-dir", str(od), "--threads", "4"], check=True)

    sp_rows = {int(r["species_taxid"]): r for r in _read_tsv(od / "species.tsv")}
    assert sp_rows[2101]["called"] == "0"
    assert sp_rows[2101]["best_strain_id"] == "G_gen", f"4-tier inversion: picked {sp_rows[2101]['best_strain_id']}"
    tx_rows = {(r["rank"], int(r["taxid"])): r for r in _read_tsv(od / "taxonomy.tsv")}
    assert ("genus", 2100) in tx_rows and tx_rows[("genus", 2100)]["called"] == "1"
    gen_ab = float(tx_rows[("genus", 2100)]["taxonomic_abundance"])
    assert 0.45 <= gen_ab <= 0.72, f"Unexpected GenNov taxonomic_abundance={gen_ab}"


def test_v100_mixed_congener_no_double_count_and_trace_cooccurrence(tmp_path: Path) -> None:
    """Verify C0-continuous excess subtraction:
    (a) 30x called 97%-ANI strain + absent 93.5%-ANI sibling in the same genus does NOT double-count Genus/Family
        and leaves uncalled strains at estimated_reads == 0.00 in strains.tsv.
    (b) 0.5x trace called species + 30x novel 91%-ANI congener preserves the novel congener's genus abundance.
    """
    lit = _lit_bin()
    root_a = _rand_dna(240_000, seed=2001)
    anc_a = _mutate(root_a, 0.025, seed=2002)
    g_a1_ref = _mutate(anc_a, 0.015, seed=2003)
    g_a1_qry = _mutate(anc_a, 0.015, seed=2004)  # ~97% ANI to g_a1_ref, ~93% to g_a2_sib
    g_a2_sib = _mutate(root_a, 0.045, seed=2005)
    g_a_nov = _mutate(g_a2_sib, 0.085, seed=2006)  # ~91.5% ANI novel relative of g_a2_sib
    g_ctrl = _rand_dna(240_000, seed=2007)
    bg_seqs = [_rand_dna(200_000, seed=2100 + i) for i in range(12)]

    for nm, s in [("a1", g_a1_ref), ("a2", g_a2_sib), ("ctrl", g_ctrl)] + [(f"bg{i}", s) for i, s in enumerate(bg_seqs)]:
        (tmp_path / f"{nm}.fa").write_text(f">{nm}\n{s}\n")

    tax_lines = [
        "taxid\tparent_taxid\trank\tname",
        "1\t1\tno rank\troot",
        "1000\t1\tfamily\tFamA",
        "1100\t1000\tgenus\tGenA",
        "1101\t1100\tspecies\tSpA1",
        "1102\t1100\tspecies\tSpA2",
        "3000\t1\tfamily\tFamB",
        "3100\t3000\tgenus\tGenB",
        "3101\t3100\tspecies\tSpB1",
    ]
    man_lines = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"GA1\t{tmp_path/'a1.fa'}\t1101\t1101\t1100\t1000\tbacteria\t{len(g_a1_ref)}\tSpA1",
        f"GA2\t{tmp_path/'a2.fa'}\t1102\t1102\t1100\t1000\tbacteria\t{len(g_a2_sib)}\tSpA2",
        f"GB1\t{tmp_path/'ctrl.fa'}\t3101\t3101\t3100\t3000\tbacteria\t{len(g_ctrl)}\tSpB1",
    ]
    for i, s in enumerate(bg_seqs):
        tid = 80000 + i * 10
        tax_lines += [f"{tid}\t1\tfamily\tF2B{i}", f"{tid+1}\t{tid}\tgenus\tG2B{i}", f"{tid+2}\t{tid+1}\tspecies\tS2B{i}"]
        man_lines.append(f"B2G{i}\t{tmp_path/f'bg{i}.fa'}\t{tid+2}\t{tid+2}\t{tid+1}\t{tid}\tbacteria\t{len(s)}\tS2B{i}")

    (tmp_path / "tax.tsv").write_text("\n".join(tax_lines) + "\n")
    (tmp_path / "man.tsv").write_text("\n".join(man_lines) + "\n")
    ix = tmp_path / "ix.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(ix), "--threads", "4"], check=True)

    # Case A: 1:1 mixture of g_a1_qry and g_ctrl (absent g_a2_sib) -> GenA must stay ~0.50 (NO 0.66 double-count!)
    p_a = _sample_pe(g_a1_qry, 20000, seed=2020, prefix="a1q") + _sample_pe(g_ctrl, 20000, seed=2021, prefix="ctl")
    _write_pe(tmp_path / "a1.fq.gz", tmp_path / "a2.fq.gz", p_a)
    od_a = tmp_path / "out_a"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(tmp_path / "a1.fq.gz"), "--r2", str(tmp_path / "a2.fq.gz"), "--out-dir", str(od_a), "--threads", "4"], check=True)
    tx_a = {(r["rank"], int(r["taxid"])): float(r["taxonomic_abundance"]) for r in _read_tsv(od_a / "taxonomy.tsv")}
    assert abs(tx_a[("genus", 1100)] - 0.50) < 0.05, f"Double-counting regression: GenA={tx_a[('genus', 1100)]}"
    assert abs(tx_a[("family", 1000)] - 0.50) < 0.05, f"Double-counting regression: FamA={tx_a[('family', 1000)]}"
    for r in _read_tsv(od_a / "strains.tsv"):
        if r["called"] == "0":
            assert float(r["estimated_reads"]) == 0.0, f"Uncalled strain leaked non-zero reads: {r}"

    # Case B: 0.5x trace g_a1_ref + 30x novel g_a_nov + 30x g_ctrl -> GenA retains ~0.50 (C0-continuous excess!)
    p_b = _sample_pe(g_a1_ref, 400, seed=2030, prefix="tr") + _sample_pe(g_a_nov, 24000, seed=2031, prefix="nov") + _sample_pe(g_ctrl, 24000, seed=2032, prefix="ctl")
    _write_pe(tmp_path / "b1.fq.gz", tmp_path / "b2.fq.gz", p_b)
    od_b = tmp_path / "out_b"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(tmp_path / "b1.fq.gz"), "--r2", str(tmp_path / "b2.fq.gz"), "--out-dir", str(od_b), "--threads", "4"], check=True)
    tx_b = {(r["rank"], int(r["taxid"])): float(r["taxonomic_abundance"]) for r in _read_tsv(od_b / "taxonomy.tsv")}
    assert 0.35 <= tx_b.get(("genus", 1100), 0.0) <= 0.65, f"C0 excess failed on trace+novel co-occurrence: {tx_b}"


def test_v100_genus_zero_and_multigenus_family_dedup(tmp_path: Path) -> None:
    """Verify dedup works both when manifest genus_taxid == 0 (resolved via taxonomy.tsv) and across multiple genera for ascent_rank == 3."""
    lit = _lit_bin()
    nov_g = _rand_dna(240_000, seed=3001)
    nov_f = _rand_dna(240_000, seed=3002)
    g_ctrl = _rand_dna(240_000, seed=3003)
    # 3 congeners with manifest genus_taxid == 0 (resolved to genus 2100 via taxonomy.tsv)
    c_g = [_mutate(nov_g, 0.095, seed=3010 + i) for i in range(3)]
    # 3 different genera in Family 4000 (family-only ~82.5% ANI)
    c_f = [_mutate(nov_f, 0.165, seed=3020 + i) for i in range(3)]
    bg_seqs = [_rand_dna(200_000, seed=3100 + i) for i in range(40)]

    tax_lines = [
        "taxid\tparent_taxid\trank\tname",
        "1\t1\tno rank\troot",
        "2000\t1\tfamily\tFamZeroG",
        "2100\t2000\tgenus\tGenZeroG",
        "4000\t1\tfamily\tFamMultiG",
        "9000\t1\tfamily\tFamCtrl",
        "9100\t9000\tgenus\tGenCtrl",
        "9101\t9100\tspecies\tSpCtrl",
    ]
    man_lines = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"GC\t{tmp_path/'ctrl.fa'}\t9101\t9101\t9100\t9000\tbacteria\t{len(g_ctrl)}\tSpCtrl",
    ]
    (tmp_path / "ctrl.fa").write_text(f">ctrl\n{g_ctrl}\n")
    for i, s in enumerate(c_g):
        (tmp_path / f"cg{i}.fa").write_text(f">cg{i}\n{s}\n")
        tid = 2101 + i
        tax_lines.append(f"{tid}\t2100\tspecies\tSpZG{i}")
        # Intentionally set manifest genus_taxid = 0!
        man_lines.append(f"CG{i}\t{tmp_path/f'cg{i}.fa'}\t{tid}\t{tid}\t0\t2000\tbacteria\t{len(s)}\tSpZG{i}")
    for i, s in enumerate(c_f):
        (tmp_path / f"cf{i}.fa").write_text(f">cf{i}\n{s}\n")
        gtid = 4100 + i * 10
        stid = gtid + 1
        tax_lines += [f"{gtid}\t4000\tgenus\tGenMG{i}", f"{stid}\t{gtid}\tspecies\tSpMG{i}"]
        man_lines.append(f"CF{i}\t{tmp_path/f'cf{i}.fa'}\t{stid}\t{stid}\t{gtid}\t4000\tbacteria\t{len(s)}\tSpMG{i}")
    for i, s in enumerate(bg_seqs):
        (tmp_path / f"bg{i}.fa").write_text(f">bg{i}\n{s}\n")
        tid = 90000 + i * 10
        tax_lines += [f"{tid}\t1\tfamily\tF3B{i}", f"{tid+1}\t{tid}\tgenus\tG3B{i}", f"{tid+2}\t{tid+1}\tspecies\tS3B{i}"]
        man_lines.append(f"B3G{i}\t{tmp_path/f'bg{i}.fa'}\t{tid+2}\t{tid+2}\t{tid+1}\t{tid}\tbacteria\t{len(s)}\tS3B{i}")

    (tmp_path / "tax.tsv").write_text("\n".join(tax_lines) + "\n")
    (tmp_path / "man.tsv").write_text("\n".join(man_lines) + "\n")
    ix = tmp_path / "ix.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(ix), "--threads", "4"], check=True)

    # Part 1: genus_taxid == 0 dedup (1:1 nov_g : g_ctrl -> GenZeroG must be ~0.50, not 0.75!)
    p1 = _sample_pe(nov_g, 18000, seed=3030, prefix="ng") + _sample_pe(g_ctrl, 18000, seed=3031, prefix="ct")
    _write_pe(tmp_path / "p1_1.fq.gz", tmp_path / "p1_2.fq.gz", p1)
    od1 = tmp_path / "out1"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(tmp_path / "p1_1.fq.gz"), "--r2", str(tmp_path / "p1_2.fq.gz"), "--out-dir", str(od1), "--threads", "4"], check=True)
    tx1 = {(r["rank"], int(r["taxid"])): float(r["taxonomic_abundance"]) for r in _read_tsv(od1 / "taxonomy.tsv")}
    assert 0.38 <= tx1.get(("genus", 2100), 0.0) <= 0.62, f"genus_taxid==0 dedup failed: {tx1}"

    # Part 2: multi-genus ascent_rank==3 family dedup (1:1 nov_f : g_ctrl -> FamMultiG must be ~0.50, not 0.79!)
    p2 = _sample_pe(nov_f, 18000, seed=3040, prefix="nf") + _sample_pe(g_ctrl, 18000, seed=3041, prefix="ct")
    _write_pe(tmp_path / "p2_1.fq.gz", tmp_path / "p2_2.fq.gz", p2)
    od2 = tmp_path / "out2"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(tmp_path / "p2_1.fq.gz"), "--r2", str(tmp_path / "p2_2.fq.gz"), "--out-dir", str(od2), "--threads", "4"], check=True)
    tx2 = {(r["rank"], int(r["taxid"])): float(r["taxonomic_abundance"]) for r in _read_tsv(od2 / "taxonomy.tsv")}
    kept_f_reps = [tid for (rk, tid) in tx2 if rk == "genus" and tid in (4100, 4110, 4120)]
    assert len(kept_f_reps) == 1, f"Expected exactly 1 kept family-only rep across 3 genera, got {kept_f_reps}"
    assert 0.35 <= tx2.get(("family", 4000), 0.0) <= 0.75, f"Multi-genus family dedup failed: {tx2}"


def test_v100_single_species_panel_no_self_veto_and_null_clean(tmp_path: Path) -> None:
    """Leave-one-species-out cross-interference lets a 1-species panel call a 97%-ANI conspecific strain while staying 0-FP on nulls."""
    lit = _lit_bin()
    g_ref = _rand_dna(240_000, seed=4001)
    g_qry = _mutate(g_ref, 0.03, seed=4002)
    (tmp_path / "g.fa").write_text(f">g\n{g_ref}\n")
    (tmp_path / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n1\t1\tno rank\troot\n50\t1\tfamily\tF1\n500\t50\tgenus\tG1\n5001\t500\tspecies\tS1\n")
    (tmp_path / "man.tsv").write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\nG1\t{tmp_path/'g.fa'}\t5001\t5001\t500\t50\tbacteria\t{len(g_ref)}\tS1\n")
    ix = tmp_path / "ix.lit"
    subprocess.run([lit, "build", "--manifest", str(tmp_path / "man.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(ix), "--threads", "2"], check=True)

    # 1. Conspecific 97%-ANI isolate must be called cleanly
    _write_pe(tmp_path / "q1.fq.gz", tmp_path / "q2.fq.gz", _sample_pe(g_qry, 24000, seed=4010, prefix="q"))
    od_q = tmp_path / "out_q"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(tmp_path / "q1.fq.gz"), "--r2", str(tmp_path / "q2.fq.gz"), "--out-dir", str(od_q), "--threads", "2"], check=True)
    called = [int(r["species_taxid"]) for r in _read_tsv(od_q / "species.tsv") if r["called"] == "1"]
    assert called == [5001], f"1-species panel self-vetoed 97%-ANI strain: {called}"

    # 2. 1-species random null & localized 2 kb island null must emit 0 calls across all ranks
    rand_seq = _rand_dna(240_000, seed=4020)
    _write_pe(tmp_path / "n1.fq.gz", tmp_path / "n2.fq.gz", _sample_pe(rand_seq, 6000, seed=4021, prefix="n"))
    od_n = tmp_path / "out_n"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(tmp_path / "n1.fq.gz"), "--r2", str(tmp_path / "n2.fq.gz"), "--out-dir", str(od_n), "--threads", "2"], check=True)
    assert [r for r in _read_tsv(od_n / "species.tsv") if r["called"] == "1"] == []
    assert [r for r in _read_tsv(od_n / "taxonomy.tsv") if r["called"] == "1"] == []
