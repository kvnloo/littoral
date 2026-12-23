"""Mutant-killing regression tests for v0.9.0 Track 1 Part A:
1) Query-side decoy intragenomic multi-copy repeat exclusion symmetry (chainer.hpp + profiler.hpp).
2) Paired-end concordant repeat exclusion symmetry on --query-side-decoys.
3) Edge case where complemented read has MORE open syncmers than forward read (ctmp.size() > s1v.size()).
"""
from __future__ import annotations

import os
import random
import subprocess
from pathlib import Path

import littoral

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_TABLES = ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", os.environ.get("LITTORAL_BIN", str(littoral.get_binary())))


def _mk_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join("ACGT"[rng.randrange(4)] for _ in range(n))


def _called_species(od: Path) -> list[str]:
    return sorted(
        l.split("\t")[0]
        for l in (od / "species.tsv").read_text().splitlines()[1:]
        if l.strip() and l.split("\t")[2] == "1"
    )


def _assert_tables_eq(a: Path, b: Path, label: str) -> None:
    for fn in _TABLES:
        assert (a / fn).read_bytes() == (b / fn).read_bytes(), f"{label} mismatch on {fn}"


def _build_fixture(tmp_path: Path, seed_base: int):
    g_rep_list = list(_mk_seq(1_000_000, seed_base + 1))
    operon = list(_mk_seq(1500, seed_base + 2))
    op_positions = [50_000, 180_000, 320_000, 460_000, 610_000, 760_000, 910_000]
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}
    op_seqs = []
    for idx_c, pos in enumerate(op_positions):
        copy = operon.copy()
        copy[200 + idx_c * 70] = alt[copy[200 + idx_c * 70]]
        copy[900 + idx_c * 60] = alt[copy[900 + idx_c * 60]]
        g_rep_list[pos : pos + 1500] = copy
        op_seqs.append("".join(copy))
    g_rep = "".join(g_rep_list)
    g_true = _mk_seq(1_000_000, seed_base + 3)
    # 5 background genomes (10 Mb) keep global r_bg_decoy realistic so G_TRUE clears Poisson BF
    # while a spurious decoy_score from G_REP's 7-copy repeat dominates target-decoy FDR if unmasked.
    bg_paths = []
    for bi in range(5):
        bp = tmp_path / f"g_bg{bi}.fa"
        bp.write_text(f">g_bg{bi}\n{_mk_seq(2_000_000, seed_base + 10 + bi)}\n")
        bg_paths.append(bp)

    fa_rep = tmp_path / "g_rep.fa"
    fa_true = tmp_path / "g_true.fa"
    fa_rep.write_text(f">g_rep\n{g_rep}\n")
    fa_true.write_text(f">g_true\n{g_true}\n")

    rows = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"G_REP\t{fa_rep}\t9101\t9101\t911\t91\tbacteria\t{len(g_rep)}\tSp_rep",
        f"G_TRUE\t{fa_true}\t9102\t9102\t912\t92\tbacteria\t{len(g_true)}\tSp_true",
    ]
    trows = [
        "taxid\tparent_taxid\trank\tname",
        "1\t1\tother\troot",
        "91\t1\tfamily\tF91", "92\t1\tfamily\tF92",
        "911\t91\tgenus\tG911", "912\t92\tgenus\tG912",
        "9101\t911\tspecies\tSp_rep", "9102\t912\tspecies\tSp_true",
    ]
    for bi, bp in enumerate(bg_paths):
        spid = 9110 + bi
        gid = 920 + bi
        fid = 93 + bi
        rows.append(f"G_BG{bi}\t{bp}\t{spid}\t{spid}\t{gid}\t{fid}\tbacteria\t2000000\tSp_bg{bi}")
        trows.append(f"{fid}\t1\tfamily\tFbg{bi}")
        trows.append(f"{gid}\t{fid}\tgenus\tGbg{bi}")
        trows.append(f"{spid}\t{gid}\tspecies\tSp_bg{bi}")

    mf = tmp_path / "m.tsv"
    tf = tmp_path / "t.tsv"
    mf.write_text("\n".join(rows) + "\n")
    tf.write_text("\n".join(trows) + "\n")

    bin_p = _bin()
    idx_sd = tmp_path / "sd.lit"
    idx_qd = tmp_path / "qd.lit"
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(idx_sd), "--threads", "4"], check=True, capture_output=True)
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--query-side-decoys", "--out", str(idx_qd), "--threads", "4"], check=True, capture_output=True)
    return bin_p, idx_sd, idx_qd, g_true, op_seqs


def test_qdecoy_multicopy_repeat_decoy_symmetry_kills_v080(tmp_path: Path):
    """Complemented (decoy) reads from a 7-copy intragenomic repeat operon MUST be flagged as
    intragenomic repeats on --query-side-decoys just like on stored-decoy indexes, so they never
    enter dg_bins_nonrep / decoy_scores and suppress a genuine moderate-depth species call.

    With 14 unique decoy fragments across 7 repeat bins (unif_u ~ 7/13.9 = 0.50 >= 0.40) and
    8 unique target fragments on G_TRUE, an unmasked decoy repeat enters decoy_scores with
    log10_bf(14, mu) > log10_bf(8, mu), driving target-decoy q_val to 1.0 and dropping G_TRUE.
    On v0.8.0 this FAILS on --query-side-decoys; with the fix it PASSES and matches stored decoys.
    """
    bin_p, idx_sd, idx_qd, g_true, op_seqs = _build_fixture(tmp_path, 9100)

    fq = tmp_path / "mix.fq"
    fq_rc = tmp_path / "mix_rc.fq"
    with open(fq, "w") as w, open(fq_rc, "w") as wrc:
        # 8 single-copy reads from G_TRUE across 8 well-spaced bins (log10_bf ~ 6.5 >= 3.0)
        for i in range(8):
            p = 40_000 + i * 115_000
            s = g_true[p : p + 150]
            w.write(f"@t{i}\n{s}\n+\n{'I'*len(s)}\n")
            s_rc = s.translate(_COMP)[::-1]
            wrc.write(f"@t{i}\n{s_rc}\n+\n{'I'*len(s_rc)}\n")
        # 7 copies x 2 distinct offsets = 14 unique complemented decoy fragments (unif_u ~ 0.50 >= 0.40, log10_bf ~ 13.5 > 6.5)
        ri = 0
        for ci in range(7):
            op_c = op_seqs[ci].translate(_COMP)
            for off in (0, 200):
                sub = op_c[off : off + 1300]
                sub_rc = sub.translate(_COMP)[::-1]
                for _ in range(5):
                    w.write(f"@d{ri}\n{sub}\n+\n{'I'*len(sub)}\n")
                    wrc.write(f"@d{ri}\n{sub_rc}\n+\n{'I'*len(sub_rc)}\n")
                    ri += 1

    o_sd = tmp_path / "o_sd"
    subprocess.run([bin_p, "profile", "--index", str(idx_sd), "--r1", str(fq), "--out-dir", str(o_sd), "--threads", "2", "--index-mode", "mmap"], check=True, capture_output=True)
    assert _called_species(o_sd) == ["9102"], f"Stored-decoy baseline failed: {_called_species(o_sd)}"

    outs = {}
    for name, in_fq, mode, th in (
        ("qd_m1", fq, "mmap", "1"),
        ("qd_m4", fq, "mmap", "4"),
        ("qd_m16", fq, "mmap", "16"),
        ("qd_s1", fq, "stream", "1"),
        ("qd_s4", fq, "stream", "4"),
        ("qd_rc", fq_rc, "mmap", "2"),
    ):
        od = tmp_path / name
        subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(in_fq), "--out-dir", str(od), "--threads", th, "--index-mode", mode], check=True, capture_output=True)
        called = _called_species(od)
        assert called == ["9102"], (
            f"{name}: expected Sp_true ['9102'], got {called} "
            f"(query-side decoy 7-copy repeat bypassed compute_chain_intra_repeat and poisoned decoy_scores!)"
        )
        outs[name] = od

    for other in ("qd_m4", "qd_m16", "qd_s1", "qd_s4", "qd_rc"):
        _assert_tables_eq(outs["qd_m1"], outs[other], f"qd_m1 vs {other}")


def test_qdecoy_pe_repeat_and_target_zero_leak(tmp_path: Path):
    """Paired-end concordant complemented 7-copy repeat decoys AND forward 7-copy repeat targets
    both obey exact intragenomic repeat exclusion on --query-side-decoys (mmap == stream, mate-swap)."""
    bin_p, idx_sd, idx_qd, g_true, op_seqs = _build_fixture(tmp_path, 9200)

    # (a) Forward 7-copy repeat target reads -> 0 species calls on qd.lit
    fq_fwd = tmp_path / "fwd_rep.fq"
    with open(fq_fwd, "w") as w:
        for i in range(700):
            s = op_seqs[i % 7]
            w.write(f"@f{i}\n{s}\n+\n{'I'*len(s)}\n")
    for mode in ("mmap", "stream"):
        od = tmp_path / f"ofwd_{mode}"
        subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(fq_fwd), "--out-dir", str(od), "--threads", "2", "--index-mode", mode], check=True, capture_output=True)
        assert _called_species(od) == [], f"Forward repeat leaked on qd {mode}: {_called_species(od)}"

    # (b) Paired-end: 8 true fragments + 14 unique concordant complemented 7-copy repeat decoy fragments
    r1 = tmp_path / "pe_1.fq"
    r2 = tmp_path / "pe_2.fq"
    with open(r1, "w") as w1, open(r2, "w") as w2:
        for i in range(8):
            p = 40_000 + i * 115_000
            s1 = g_true[p : p + 150]
            s2 = g_true[p + 200 : p + 350].translate(_COMP)[::-1]
            w1.write(f"@pt{i}\n{s1}\n+\n{'I'*150}\n")
            w2.write(f"@pt{i}\n{s2}\n+\n{'I'*150}\n")
        ri = 0
        for ci in range(7):
            op = op_seqs[ci]
            for off in (50, 260):
                s1 = op[off : off + 300].translate(_COMP)
                s2 = op[off + 350 : off + 650][::-1]
                for _ in range(5):
                    w1.write(f"@pd{ri}\n{s1}\n+\n{'I'*300}\n")
                    w2.write(f"@pd{ri}\n{s2}\n+\n{'I'*300}\n")
                    ri += 1

    o_sd = tmp_path / "pe_sd"
    o_m = tmp_path / "pe_m"
    o_s = tmp_path / "pe_s"
    o_sw = tmp_path / "pe_sw"
    subprocess.run([bin_p, "profile", "--index", str(idx_sd), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o_sd), "--threads", "2", "--index-mode", "mmap"], check=True, capture_output=True)
    assert _called_species(o_sd) == ["9102"], f"PE stored-decoy baseline failed: {_called_species(o_sd)}"

    subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o_m), "--threads", "2", "--index-mode", "mmap"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(o_s), "--threads", "2", "--index-mode", "stream"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(r2), "--r2", str(r1), "--out-dir", str(o_sw), "--threads", "2", "--index-mode", "mmap"], check=True, capture_output=True)
    assert _called_species(o_m) == ["9102"], f"PE qdecoy repeat suppressed true species: {_called_species(o_m)}"
    _assert_tables_eq(o_m, o_s, "pe mmap vs stream")
    _assert_tables_eq(o_m, o_sw, "pe mate-swap")
