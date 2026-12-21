"""Regression tests for v0.6.0 zero-constant intragenomic multi-copy repeat exclusion and opt-in --min-raw-uniformity."""
from __future__ import annotations

import os
import random
import subprocess
from pathlib import Path

import littoral


def _bin() -> str:
    return os.environ.get("LITTORAL_BIN", os.environ.get("LITTORAL_NATIVE_BIN", str(littoral.get_binary())))


def _mk_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join("ACGT"[rng.randrange(4)] for _ in range(n))


def test_intragenomic_multicopy_repeat_rejected_and_single_copy_kept(tmp_path: Path):
    """A 7-copy intragenomic repeat operon (differing by 2 SNPs per copy across 7 bins) must produce 0 species calls
    while a single-copy 8-locus shotgun sample (even at 250x PCR duplication) stays called, and --min-raw-uniformity
    opt-in screens high-duplication panels cleanly while default 0.0 keeps them."""
    base_genome = list(_mk_seq(1_000_000, 6101))
    # Embed 7 copies of a 1,500 bp rRNA-like operon at 7 distinct bins across the 1 Mb genome, each with 2 unique SNPs
    operon = list(_mk_seq(1500, 6102))
    op_positions = [50_000, 180_000, 320_000, 460_000, 610_000, 760_000, 910_000]
    op_seqs = []
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}
    for idx_c, pos in enumerate(op_positions):
        copy = operon.copy()
        p1 = 200 + idx_c * 70
        p2 = 900 + idx_c * 60
        copy[p1] = alt[copy[p1]]
        copy[p2] = alt[copy[p2]]
        base_genome[pos : pos + 1500] = copy
        op_seqs.append("".join(copy))
    g_seq = "".join(base_genome)

    fa = tmp_path / "g0.fa"
    fa.write_text(f">g0\n{g_seq}\n")
    mf = tmp_path / "m.tsv"
    mf.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g0\t{fa}\t610\t610\t61\t6\tbacteria\t{len(g_seq)}\tSp_610\n"
    )
    tf = tmp_path / "t.tsv"
    tf.write_text("taxid\tparent_taxid\trank\tname\n6\t6\tfamily\tF6\n61\t6\tgenus\tG61\n610\t61\tspecies\tSp_610\n")
    ix = tmp_path / "rep7.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)

    # (1) Pure 7-operon 1.5 kb repeat amplicon: MUST yield 0 species calls in BOTH mmap & stream!
    fq_rep = tmp_path / "rrna_7op.fq"
    with open(fq_rep, "w") as w:
        for ri in range(700):
            s = op_seqs[ri % 7]
            w.write(f"@r{ri}\n{s}\n+\n{'I'*len(s)}\n")
    for mode in ("mmap", "stream"):
        od = tmp_path / f"o_rep_{mode}"
        subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq_rep), "--out-dir", str(od), "--threads", "2", "--index-mode", mode], check=True, capture_output=True)
        called = [l.split("\t")[0] for l in (od / "species.tsv").read_text().splitlines()[1:] if l.strip() and l.split("\t")[2] == "1"]
        assert called == [], f"7-copy repeat amplicon leaked in {mode}: {called}"
    assert (tmp_path / "o_rep_mmap/species.tsv").read_bytes() == (tmp_path / "o_rep_stream/species.tsv").read_bytes()

    # (2) 8 single-copy loci x 250x PCR dup: called under default (--min-raw-uniformity 0), rejected at --min-raw-uniformity 0.10!
    fq_sc = tmp_path / "sc_pcr.fq"
    with open(fq_sc, "w") as w:
        ri = 0
        for li in range(8):
            pos = 100_000 + li * 110_000
            s = g_seq[pos : pos + 150]
            for _ in range(250):
                w.write(f"@p{ri}\n{s}\n+\n{'I'*150}\n")
                ri += 1
    o_def = tmp_path / "o_sc_def"; o_opt = tmp_path / "o_sc_opt"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq_sc), "--out-dir", str(o_def), "--threads", "2"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq_sc), "--out-dir", str(o_opt), "--threads", "2", "--min-raw-uniformity", "0.10"], check=True, capture_output=True)
    c_def = [l.split("\t")[0] for l in (o_def / "species.tsv").read_text().splitlines()[1:] if l.strip() and l.split("\t")[2] == "1"]
    c_opt = [l.split("\t")[0] for l in (o_opt / "species.tsv").read_text().splitlines()[1:] if l.strip() and l.split("\t")[2] == "1"]
    assert c_def == ["610"], f"Single-copy 250x PCR-dup dropped under default: {c_def}"
    assert c_opt == [], f"Opt-in --min-raw-uniformity 0.10 failed to screen 250x panel: {c_opt}"

    # Invalid --min-raw-uniformity exits 2 cleanly
    bad = subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq_sc), "--out-dir", str(tmp_path / "o_bad"), "--min-raw-uniformity", "1.5"], capture_output=True, text=True)
    assert bad.returncode == 2


def test_decoy_nonrep_symmetry_prevents_repeat_decoy_killing_real_species(tmp_path: Path):
    """Symmetric dg_bins_nonrep gate: reversed repeat reads hitting only a decoy's 7-copy repeat
    must NOT enter decoy_scores and inflate q_TD to suppress a genuine co-occurring species."""
    alt = {"A": "C", "C": "G", "G": "T", "T": "A"}
    g1_list = list(_mk_seq(1_000_000, 9101))
    operon = list(_mk_seq(1500, 9102))
    op_pos = [50_000, 180_000, 320_000, 460_000, 610_000, 760_000, 910_000]
    rev_op_seqs = []
    for idx_c, pos in enumerate(op_pos):
        c = operon.copy()
        c[200 + idx_c * 60] = alt[c[200 + idx_c * 60]]
        c[900 + idx_c * 50] = alt[c[900 + idx_c * 50]]
        g1_list[pos : pos + 1500] = c
        rev_op_seqs.append("".join(c)[::-1])
    g1 = "".join(g1_list)
    g2 = _mk_seq(1_000_000, 9103)

    fa1 = tmp_path / "g1.fa"; fa1.write_text(f">g1\n{g1}\n")
    fa2 = tmp_path / "g2.fa"; fa2.write_text(f">g2\n{g2}\n")
    m_rows = [
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name",
        f"g1\t{fa1}\t9001\t9001\t901\t90\tbacteria\t{len(g1)}\tRepSp",
        f"g2\t{fa2}\t9002\t9002\t902\t90\tbacteria\t{len(g2)}\tRealSp",
    ]
    t_rows = [
        "taxid\tparent_taxid\trank\tname",
        "90\t90\tfamily\tF90", "901\t90\tgenus\tG901", "902\t90\tgenus\tG902",
        "9001\t901\tspecies\tRepSp", "9002\t902\tspecies\tRealSp",
    ]
    for fi in range(3, 21):
        gs = _mk_seq(1_000_000, 9200 + fi)
        fp = tmp_path / f"g{fi}.fa"; fp.write_text(f">g{fi}\n{gs}\n")
        m_rows.append(f"g{fi}\t{fp}\t{9000+fi}\t{9000+fi}\t{900+fi}\t90\tbacteria\t{len(gs)}\tBgSp{fi}")
        t_rows.append(f"{900+fi}\t90\tgenus\tG{900+fi}")
        t_rows.append(f"{9000+fi}\t{900+fi}\tspecies\tBgSp{fi}")
    mf = tmp_path / "m.tsv"; mf.write_text("\n".join(m_rows) + "\n")
    tf = tmp_path / "t.tsv"; tf.write_text("\n".join(t_rows) + "\n")
    ix = tmp_path / "sym.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)

    fq = tmp_path / "mix.fq"
    with open(fq, "w") as w:
        ri = 0
        for i in range(12):
            p = 40_000 + i * 75_000
            s = g2[p : p + 300]
            w.write(f"@real{ri}\n{s}\n+\n{'I'*len(s)}\n"); ri += 1
        for i in range(14):
            off = 60 + (i // 7) * 100
            s = rev_op_seqs[i % 7][off : off + 1100]
            w.write(f"@drep{ri}\n{s}\n+\n{'I'*len(s)}\n"); ri += 1

    for mode in ("mmap", "stream"):
        od = tmp_path / f"o_{mode}"
        subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--threads", "2", "--index-mode", mode], check=True, capture_output=True)
        rows = {l.split("\t")[0]: l.split("\t") for l in (od / "species.tsv").read_text().splitlines()[1:] if l.strip()}
        assert rows["9002"][2] == "1", f"RealSp suppressed by decoy repeat in {mode}: {rows['9002']}"
        assert rows.get("9001", ["", "", "0"])[2] == "0", f"RepSp leaked in {mode}: {rows.get('9001')}"
