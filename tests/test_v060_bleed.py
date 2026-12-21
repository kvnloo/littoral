"""Regression tests for mosaicism-aware cross-mapping bleed law (LITTORAL v0.6.0).

Covers:
1. Within-species minor-strain recovery (90/10 and 50/50 closely related strains sharing
   ~90% identical core) with zero ghost calls on 100/0 pure single-strain input.
2. Mosaic sister-species rejection: a clinical dominant strain matching its DB reference at
   high local OOA ANI (~0.999) while missing a mosaic fraction of the reference (measured
   by whole-genome containment jackknife ani_jack) and carrying alleles shared with an
   absent sister species does not falsely call the absent sister.
3. Low-depth noisy containment non-inflation: when a dominant species has low depth and
   noisy ani_jack (se_jack >= 1 - ani_jack), positive-part James-Stein shrinkage stays zero
   and universal conserved-region hits weighted by exp(-0.25 * qd_dom) do not drop genuine
   co-occurring low-abundance species.
4. Exact determinism: 1t == 4t, mmap == stream, SE reverse-complement, PE mate-swap,
   and read-order shuffle byte-exact parity across all 4 TSV outputs.
"""
from __future__ import annotations

import hashlib
import os
import random
import subprocess
from pathlib import Path

import littoral

ALT = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
RC = str.maketrans("ACGTacgt", "TGCAtgca")


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def _make_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq: str, rate: float, seed: int) -> str:
    if rate <= 0.0:
        return seq
    rng = random.Random(seed)
    return "".join(rng.choice(ALT[c]) if (c in ALT and rng.random() < rate) else c for c in seq)


def _build_panel(tmp_path: Path, genomes: list[tuple[str, str, int, int, int]]) -> Path:
    rows = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tax_rows = ["taxid\tparent_taxid\trank\tname"]
    seen = set()
    for gid, seq, sp, gn, fm in genomes:
        fa = tmp_path / f"{gid}.fa"
        fa.write_text(f">{gid}\n{seq}\n")
        rows.append(f"{gid}\t{fa}\t{sp}\t{sp}\t{gn}\t{fm}\tbacteria\t{len(seq)}\tSp_{sp}")
        for tid, pid, rk, nm in [
            (fm, fm, "family", f"F_{fm}"),
            (gn, fm, "genus", f"G_{gn}"),
            (sp, gn, "species", f"Sp_{sp}"),
        ]:
            if tid not in seen:
                seen.add(tid)
                tax_rows.append(f"{tid}\t{pid}\t{rk}\t{nm}")
    man = tmp_path / "manifest.tsv"
    tax = tmp_path / "taxonomy.tsv"
    man.write_text("\n".join(rows) + "\n")
    tax.write_text("\n".join(tax_rows) + "\n")
    ix = tmp_path / "panel.lit"
    subprocess.run(
        [_bin(), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(ix), "--threads", "2"],
        check=True,
        capture_output=True,
    )
    return ix


def _called_species(od: Path) -> list[str]:
    return sorted(
        ln.split("\t")[0]
        for ln in (od / "species.tsv").read_text().splitlines()[1:]
        if ln.split("\t")[2] == "1"
    )


def _called_strains(od: Path, sp: str | None = None) -> list[str]:
    lines = (od / "strains.tsv").read_text().splitlines()
    hdr = lines[0].split("\t")
    ci = hdr.index("called")
    si = hdr.index("species_taxid")
    return sorted(
        c[0]
        for ln in lines[1:]
        for c in [ln.split("\t")]
        if c[ci] == "1" and (sp is None or c[si] == sp)
    )


def _tsv_shas(od: Path) -> dict[str, str]:
    return {
        fn: hashlib.sha256((od / fn).read_bytes()).hexdigest()
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")
    }


def test_bleed_recovers_minor_strains_without_ghosts(tmp_path: Path):
    """90/10 and 50/50 closely related strains recover both strains cleanly; 100/0 calls 0 ghosts."""
    g_base = _make_seq(400_000, 2101)
    rng_m = random.Random(2102)

    def make_strain(mod_idx: int) -> str:
        parts = []
        for i in range(0, len(g_base), 1000):
            blk = g_base[i : i + 1000]
            if (i // 1000) % 25 == mod_idx:
                parts.append("".join(rng_m.choice(ALT[b]) if rng_m.random() < 0.025 else b for b in blk))
            else:
                parts.append(blk)
        return "".join(parts)

    g1 = make_strain(0)
    g2 = make_strain(1)
    g3 = make_strain(2)
    ix = _build_panel(tmp_path, [("st1", g1, 101, 10, 1), ("st2", g2, 101, 10, 1), ("st3", g3, 101, 10, 1)])

    def run_mix(tag: str, n1: int, n2: int) -> tuple[list[str], Path, Path, Path]:
        r1 = tmp_path / f"{tag}_1.fq"
        r2 = tmp_path / f"{tag}_2.fq"
        rng = random.Random(2103)
        with open(r1, "w") as w1, open(r2, "w") as w2:
            ri = 0
            for seq, n in ((g1, n1), (g2, n2)):
                for _ in range(n):
                    p = rng.randrange(len(seq) - 400)
                    s1 = _mutate(seq[p : p + 150], 0.002, 50000 + ri)
                    s2 = _mutate(seq[p + 200 : p + 350].translate(RC)[::-1], 0.002, 90000 + ri)
                    w1.write(f"@r{ri}/1\n{s1}\n+\n{'I'*150}\n")
                    w2.write(f"@r{ri}/2\n{s2}\n+\n{'I'*150}\n")
                    ri += 1
        od = tmp_path / f"od_{tag}"
        subprocess.run(
            [_bin(), "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "2"],
            check=True,
            capture_output=True,
        )
        return _called_strains(od, sp="101"), od, r1, r2

    st_90_10, od_m, r1_m, r2_m = run_mix("m90_10", 18000, 2000)
    assert st_90_10 == ["st1", "st2"], st_90_10
    st_50_50, _, _, _ = run_mix("m50_50", 10000, 10000)
    assert st_50_50 == ["st1", "st2"], st_50_50
    st_100_0, _, _, _ = run_mix("m100_0", 20000, 0)
    assert st_100_0 == ["st1"], st_100_0

    od_1t = tmp_path / "od_1t"
    od_4t = tmp_path / "od_4t"
    od_st = tmp_path / "od_st"
    od_sw = tmp_path / "od_sw"
    od_sh = tmp_path / "od_sh"
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(r1_m), "--r2", str(r2_m), "--out-dir", str(od_1t), "--threads", "1"], check=True, capture_output=True)
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(r1_m), "--r2", str(r2_m), "--out-dir", str(od_4t), "--threads", "4"], check=True, capture_output=True)
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(r1_m), "--r2", str(r2_m), "--out-dir", str(od_st), "--threads", "2", "--index-mode", "stream"], check=True, capture_output=True)
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(r2_m), "--r2", str(r1_m), "--out-dir", str(od_sw), "--threads", "2"], check=True, capture_output=True)

    l1 = r1_m.read_text().splitlines()
    l2 = r2_m.read_text().splitlines()
    idxs = list(range(len(l1) // 4))
    random.Random(99).shuffle(idxs)
    sh1, sh2 = tmp_path / "sh_1.fq", tmp_path / "sh_2.fq"
    sh1.write_text("\n".join(ln for i in idxs for ln in l1[4 * i : 4 * i + 4]) + "\n")
    sh2.write_text("\n".join(ln for i in idxs for ln in l2[4 * i : 4 * i + 4]) + "\n")
    subprocess.run([_bin(), "profile", "--index", str(ix), "--r1", str(sh1), "--r2", str(sh2), "--out-dir", str(od_sh), "--threads", "2"], check=True, capture_output=True)

    ref = _tsv_shas(od_m)
    assert _tsv_shas(od_1t) == ref
    assert _tsv_shas(od_4t) == ref
    assert _tsv_shas(od_st) == ref
    assert _tsv_shas(od_sw) == ref
    assert _tsv_shas(od_sh) == ref


def test_bleed_rejects_mosaic_sister_species(tmp_path: Path):
    """A mosaic dominant strain (high local OOA ANI ~0.999 to ref_A, but missing 45% of
    ref_A's accessory blocks and carrying mosaic islands shared with absent sister_B)
    must call ONLY species A and reject absent sister B."""
    core = _make_seq(700_000, 3101)
    acc_a_only = _make_seq(300_000, 3102)
    acc_b_shared_mosaic = _make_seq(12_000, 3103)
    acc_b_only = _make_seq(288_000, 3104)

    ref_a = core + acc_a_only
    bg_b = _mutate(core, 0.004, 3105) + acc_b_only
    chunks = []
    n_blk = 20
    step = len(bg_b) // n_blk
    mstep = len(acc_b_shared_mosaic) // n_blk
    for i in range(n_blk):
        chunks.append(bg_b[i * step : (i + 1) * step])
        chunks.append(acc_b_shared_mosaic[i * mstep : (i + 1) * mstep])
    ref_b = "".join(chunks)

    sample_a = core + acc_a_only[:20_000] + acc_b_shared_mosaic
    ix = _build_panel(tmp_path, [("spA", ref_a, 201, 20, 2), ("spB", ref_b, 202, 20, 2)])

    fq = tmp_path / "mosaic_se.fq"
    rng = random.Random(3106)
    with open(fq, "w") as w:
        for ri in range(2200):
            p = rng.randrange(len(sample_a) - 150)
            s = _mutate(sample_a[p : p + 150], 0.001, 70000 + ri)
            w.write(f"@r{ri}\n{s}\n+\n{'I'*150}\n")

    od = tmp_path / "od_mosaic"
    subprocess.run(
        [_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"],
        check=True,
        capture_output=True,
    )
    called = _called_species(od)
    assert called == ["201"], f"Expected only dominant species 201, got {called}"
    sp_rows = {ln.split("\t")[0]: ln.split("\t") for ln in (od / "species.tsv").read_text().splitlines()[1:] if ln.strip()}
    if "202" in sp_rows:
        bf_202 = float(sp_rows["202"][11])
        assert bf_202 < 3.0, f"Expected mosaic bleed to suppress 202 log10_bf < 3.0, got {bf_202}"

    fq_rc = tmp_path / "mosaic_se_rc.fq"
    lines = fq.read_text().splitlines()
    with open(fq_rc, "w") as w:
        for i in range(0, len(lines), 4):
            w.write(f"{lines[i]}\n{lines[i+1].translate(RC)[::-1]}\n+\n{lines[i+3][::-1]}\n")
    od_rc = tmp_path / "od_mosaic_rc"
    subprocess.run(
        [_bin(), "profile", "--index", str(ix), "--r1", str(fq_rc), "--out-dir", str(od_rc), "--threads", "2"],
        check=True,
        capture_output=True,
    )
    assert _tsv_shas(od_rc) == _tsv_shas(od)


def test_bleed_preserves_low_abundance_cooccurring_species(tmp_path: Path):
    """A genuine low-abundance species sharing a conserved operon with a higher-abundance
    species (and an unrelated low-ANI bystander) must remain called without bleed inflation."""
    conserved = _make_seq(5_000, 4101)
    g_dom = conserved + _make_seq(250_000, 4102)
    g_min = _mutate(conserved, 0.015, 4103) + _make_seq(250_000, 4104)
    g_mid = _mutate(conserved, 0.030, 4105) + _make_seq(250_000, 4106)

    ix = _build_panel(
        tmp_path,
        [("dom", g_dom, 301, 30, 3), ("min_sp", g_min, 302, 31, 3), ("mid_sp", g_mid, 303, 32, 3)],
    )

    fq = tmp_path / "cooccur.fq"
    rng = random.Random(4107)
    with open(fq, "w") as w:
        ri = 0
        for _ in range(400):
            p = rng.randrange(len(g_dom) - 150)
            s = _mutate(g_dom[p : p + 150], 0.004, 80000 + ri)
            w.write(f"@r{ri}\n{s}\n+\n{'I'*150}\n")
            ri += 1
        for _ in range(40):
            p = rng.randrange(len(conserved) - 150)
            s = _mutate(conserved[p : p + 150], 0.004, 85000 + ri)
            w.write(f"@r{ri}\n{s}\n+\n{'I'*150}\n")
            ri += 1
        for k in range(12):
            p = 15_000 + k * 19_000
            s = _mutate(g_min[p : p + 150], 0.004, 90000 + ri)
            w.write(f"@r{ri}\n{s}\n+\n{'I'*150}\n")
            ri += 1

    od = tmp_path / "od_cooccur"
    subprocess.run(
        [_bin(), "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"],
        check=True,
        capture_output=True,
    )
    called = _called_species(od)
    assert "301" in called and "302" in called, f"Expected 301 and 302 both called, got {called}"
