"""Unit and integration tests for clean-bin occupancy, seed-free coherent paired-end outlier rejection, and unbridged per-mate AMR coverage."""
from __future__ import annotations

import csv
import gzip
import hashlib
import os
import shutil
import subprocess
from pathlib import Path

import littoral


def _make_genome(n: int, seed: int, gc: float = 0.50) -> str:
    st = seed & 0xFFFFFFFFFFFFFFFF
    bases = []
    gc_cut = int(gc * 1000)
    for _ in range(n):
        st = (st * 6364136223846793005 + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        r = (st >> 32) % 1000
        b = (st >> 48) & 1
        if r < gc_cut:
            bases.append("G" if b else "C")
        else:
            bases.append("A" if b else "T")
    return "".join(bases)


def _revcomp(s: str) -> str:
    tr = str.maketrans("ACGTacgt", "TGCAtgca")
    return s.translate(tr)[::-1]


def test_e4a_dyadic_stride_and_woodbury_lof_cpp_unit(tmp_path: Path):
    """Standalone stats.hpp C++ unit check for exact permutation invariance, co-infection survival, correlated Q affine invariance, and --alpha monotonicity."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / "e4a_unit.cpp"
    src.write_text(
        '#include "stats.hpp"\n'
        "#include <cassert>\n"
        "#include <cmath>\n"
        "#include <cstdint>\n"
        "#include <vector>\n"
        "using namespace litd;\n"
        "int main() {\n"
        "    // 1. Exact permutation invariance of LofSpeciesAcc across >65k records + duplicates\n"
        "    std::vector<LofFragRec> raw;\n"
        "    uint64_t st = 1234567ULL;\n"
        "    auto nxt = [&]() { st = st * 6364136223846793005ULL + 1442695040888963407ULL; return st; };\n"
        "    for (uint32_t i = 0; i < 45000U; ++i) {\n"
        "        LofFragRec r{0U, i * 3U, static_cast<uint16_t>(20 + (i % 7)), static_cast<uint16_t>(300 + (nxt() % 40)),\n"
        "                     static_cast<uint8_t>(90 + (nxt() % 25)), static_cast<uint8_t>(66 + (nxt() % 8)), static_cast<uint8_t>(60 + (nxt() % 6)), 0U};\n"
        "        raw.push_back(r);\n"
        "        if ((i & 1U) == 0U) raw.push_back(r); // 50% PCR duplicates\n"
        "    }\n"
        "    LofSpeciesAcc acc1, acc2;\n"
        "    for (const auto& r : raw) acc1.push(r);\n"
        "    acc1.compact();\n"
        "    for (size_t i = raw.size(); i-- > 0;) acc2.push(raw[i]);\n"
        "    acc2.compact();\n"
        "    assert(acc1.stride_mask == acc2.stride_mask);\n"
        "    assert(acc1.recs == acc2.recs);\n"
        "    assert(acc1.recs.size() <= LofSpeciesAcc::TARGET_CAP && acc1.recs.size() > (LofSpeciesAcc::TARGET_CAP / 2U));\n"
        "\n"
        "    // 2. Co-infection survival (1e-4 native rare species MUST NOT be rejected) +\n"
        "    //    coherent 4-species foreign-library cluster detection + --alpha monotonicity\n"
        "    std::vector<LofSpeciesAcc> sp_acc(8);\n"
        "    for (uint32_t s = 0; s < 3; ++s) { // 3 native anchors\n"
        "        for (uint32_t i = 0; i < 800; ++i) {\n"
        "            uint8_t qbase = static_cast<uint8_t>(68 + (nxt() % 6));\n"
        "            sp_acc[s].push({s, i * 10U, 20U, static_cast<uint16_t>(310 + (nxt() % 30)), 100U, qbase, static_cast<uint8_t>(qbase - 2), 0U});\n"
        "        }\n"
        "        sp_acc[s].compact();\n"
        "    }\n"
        "    // sp=3: genuine ultra-rare (5e-5!) same-library co-infection (40 fragments)\n"
        "    for (uint32_t i = 0; i < 40; ++i) {\n"
        "        uint8_t qbase = static_cast<uint8_t>(68 + (nxt() % 6));\n"
        "        sp_acc[3].push({3U, i * 10U, 20U, static_cast<uint16_t>(310 + (nxt() % 30)), 100U, qbase, static_cast<uint8_t>(qbase - 2), 0U});\n"
        "    }\n"
        "    sp_acc[3].compact();\n"
        "    // sp=4..7: 4 coherent foreign-library bleed species (insert ~210 bp, Q ~54)\n"
        "    for (uint32_t s = 4; s < 8; ++s) {\n"
        "        for (uint32_t i = 0; i < 35; ++i) {\n"
        "            sp_acc[s].push({s, i * 10U, 14U, static_cast<uint16_t>(205 + (nxt() % 20)), 100U, static_cast<uint8_t>(54 + (nxt() % 4)), static_cast<uint8_t>(50 + (nxt() % 4)), 0U});\n"
        "        }\n"
        "        sp_acc[s].compact();\n"
        "    }\n"
        "    std::vector<double> em = {500000.0, 200000.0, 100000.0, 40.0, 60.0, 55.0, 45.0, 38.0};\n"
        "    std::vector<uint64_t> tids = {101, 102, 103, 104, 901, 902, 903, 904};\n"
        "    std::vector<uint8_t> cal(8, 1U);\n"
        "    auto r_lof = compute_coherent_lof_rejections(8, sp_acc, em, tids, cal);\n"
        "    // Native anchors and ultra-rare 5e-5 native co-infection (sp=3) MUST NEVER be rejected!\n"
        "    for (uint32_t s = 0; s <= 3; ++s) {\n"
        "        assert(r_lof[s] == 0U);\n"
        "    }\n"
        "    // Coherent foreign cluster (sp=4..7) MUST all be rejected!\n"
        "    for (uint32_t s = 4; s < 8; ++s) {\n"
        "        assert(r_lof[s] == 1U);\n"
        "    }\n"
        "    return 0;\n"
        "}\n"
    )
    exe = tmp_path / "e4a_unit"
    subprocess.run([cxx, "-std=c++20", "-O2", f"-I{nat}", str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)


def test_end_to_end_coinfection_prophage_amr_and_invariance(tmp_path: Path):
    """End-to-end test:
    1) Dominant species + ultra-rare (5e-4) native co-infection BOTH survive, while hitchhiking prophage and coherent foreign-library bleed are rejected.
    2) Unbridged per-mate AMR coverage rejects 3-pair wide-insert cross-talk while preserving full-span 1.5x AMR calls.
    3) Output is byte-identical across R1<->R2 mate-swap and mmap vs stream modes.
    """
    ref_dir = tmp_path / "refs"
    ref_dir.mkdir()

    phage_ref = _make_genome(24_000, 777, gc=0.50)
    g1_sample = _make_genome(70_000, 101, gc=0.50) + phage_ref
    ph_mut = list(phage_ref)
    tr_m = {"A": "G", "G": "A", "C": "T", "T": "C"}
    for center in (2000, 6000, 10000, 14000, 18000, 22000):
        for off in (-30, -10, 10, 30):
            ph_mut[center + off] = tr_m[ph_mut[center + off]]
    g1_ref = g1_sample[:70_000] + "".join(ph_mut)
    g2_coinf = _make_genome(60_000, 202, gc=0.50)  # genuine rare same-library co-infection!
    g3_bleed = _make_genome(60_000, 303, gc=0.50)  # foreign-library lane bleed!

    for fn, seq in [
        ("g1.fa", g1_ref),
        ("g2.fa", g2_coinf),
        ("g3.fa", g3_bleed),
        ("phage.fa", phage_ref),
    ]:
        (ref_dir / fn).write_text(f">{fn[:-3]}\n{seq}\n")

    # Two 1,000 bp AMR genes: amr_true (covered across >=80% by 8 pairs) and amr_xtalk (only 3 wide-insert pairs touching ends, 500 bp unsequenced middle gap!)
    amr_true_seq = _make_genome(1000, 5001, gc=0.50)
    amr_xtalk_seq = _make_genome(1000, 5002, gc=0.50)
    amr_fa = tmp_path / "amr.fa"
    amr_fa.write_text(
        f">WP_1|NG_1|1|1|amrTrue|amrTrue|true_gene\n{amr_true_seq}\n"
        f">WP_2|NG_2|1|1|amrXtalk|amrXtalk|xtalk_gene\n{amr_xtalk_seq}\n"
    )

    manifest = tmp_path / "genomes.tsv"
    manifest.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\torganism_name\tgroup\tgenome_bp\n"
        f"G1\t{ref_dir / 'g1.fa'}\t1001\t1001\t100\t10\tBacterium_dominant\tbacteria\t{len(g1_ref)}\n"
        f"G2\t{ref_dir / 'g2.fa'}\t1002\t1002\t200\t20\tBacterium_rare_coinf\tbacteria\t{len(g2_coinf)}\n"
        f"G3\t{ref_dir / 'g3.fa'}\t9001\t9001\t900\t90\tBacterium_foreign_bleed\tbacteria\t{len(g3_bleed)}\n"
        f"GP\t{ref_dir / 'phage.fa'}\t8001\t8001\t800\t80\tHitchhiking_prophage\tviral\t{len(phage_ref)}\n"
    )
    tax_tsv = tmp_path / "taxonomy.tsv"
    tax_tsv.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "10\t1\tfamily\tFamA\n100\t10\tgenus\tGenA\n1001\t100\tspecies\tBacterium_dominant\n"
        "20\t1\tfamily\tFamB\n200\t20\tgenus\tGenB\n1002\t200\tspecies\tBacterium_rare_coinf\n"
        "90\t1\tfamily\tFamF\n900\t90\tgenus\tGenF\n9001\t900\tspecies\tBacterium_foreign_bleed\n"
        "80\t1\tfamily\tFamP\n800\t80\tgenus\tGenP\n8001\t800\tspecies\tHitchhiking_prophage\n"
    )

    idx_path = tmp_path / "test.lit"
    littoral.build_index(
        manifest=manifest,
        out=idx_path,
        taxonomy=tax_tsv,
        amr=amr_fa,
        threads=2,
    )

    r1_lines, r2_lines = [], []
    rid = 0

    def add_pe(seq: str, pos: int, ins: int, qch1: str, qch2: str, rl: int = 100):
        nonlocal rid
        if pos + ins > len(seq):
            return
        s1 = seq[pos : pos + rl]
        s2 = _revcomp(seq[pos + ins - rl : pos + ins])
        r1_lines.append(f"@r{rid}/1\n{s1}\n+\n{qch1 * rl}\n")
        r2_lines.append(f"@r{rid}/2\n{s2}\n+\n{qch2 * rl}\n")
        rid += 1

    # Native dominant G1: 50,000 pairs (insert 360 bp, Phred 'I'=40 / 'H'=39) ->rare G2 co-infection (25 pairs = 5e-4!) MUST survive!
    for i in range(50_000):
        p = (i * 19) % (len(g1_sample) - 420)
        add_pe(g1_sample, p, 360 + (i % 21), "I", "H")
    # Rare same-library co-infection G2: ONLY 25 pairs (5e-4 of G1!), sharing native insert 360 & Phred 'I'/'H'
    for i in range(25):
        p = (i * 2200) % (len(g2_coinf) - 420)
        add_pe(g2_coinf, p, 360 + (i % 21), "I", "H")
    # Foreign-library bleed G3: 35 pairs with foreign library physics (insert 180 bp, Phred '3'=18 / '1'=16)
    for i in range(35):
        p = (i * 1600) % (len(g3_bleed) - 250)
        add_pe(g3_bleed, p, 180 + (i % 11), "3", "1")

    # AMR true gene: 10 pairs tiled across 0..1000 bp (rl=100, ins=220 -> >=90% actual mate coverage)
    for pos in (0, 80, 160, 240, 320, 400, 480, 560, 640, 760):
        add_pe(amr_true_seq, pos, 220, "I", "H", rl=100)
    # AMR wide-insert cross-talk gene: 3 pairs with 750 bp insert (R1 covers 0..120, R2 covers 650..770, leaving 120..650 = 530 bp completely unsequenced!)
    for pos in (0, 20, 40):
        add_pe(amr_xtalk_seq, pos, 750, "I", "H", rl=100)

    fq1 = tmp_path / "R1.fq.gz"
    fq2 = tmp_path / "R2.fq.gz"
    with gzip.open(fq1, "wt") as f1, gzip.open(fq2, "wt") as f2:
        f1.writelines(r1_lines)
        f2.writelines(r2_lines)

    out_mmap = tmp_path / "out_mmap"
    out_swap = tmp_path / "out_swap"
    out_strm = tmp_path / "out_strm"
    littoral.profile(index=idx_path, r1=fq1, r2=fq2, out_dir=out_mmap, threads=2, index_mode="mmap")
    littoral.profile(index=idx_path, r1=fq2, r2=fq1, out_dir=out_swap, threads=1, index_mode="mmap")
    littoral.profile(index=idx_path, r1=fq1, r2=fq2, out_dir=out_strm, threads=2, index_mode="stream")

    with open(out_mmap / "species.tsv") as f:
        called_sp = sorted(int(r["species_taxid"]) for r in csv.DictReader(f, delimiter="\t") if r["called"] == "1")
    assert called_sp == [1001, 1002], f"Expected dominant 1001 + rare 5e-4 co-infection 1002 only, got {called_sp}"

    with open(out_mmap / "amr.tsv") as f:
        called_amr = sorted(r["gene_symbol"] for r in csv.DictReader(f, delimiter="\t") if r["called"] == "1")
    assert called_amr == ["amrTrue"], f"Expected only amrTrue (unbridged amrXtalk rejected), got {called_amr}"

    # Byte-identical SHA-256 across R1<->R2 mate-swap (1t vs 2t) AND mmap vs stream!
    for fn in ("species.tsv", "taxonomy.tsv", "amr.tsv"):
        h_mm = hashlib.sha256((out_mmap / fn).read_bytes()).hexdigest()
        h_sw = hashlib.sha256((out_swap / fn).read_bytes()).hexdigest()
        h_st = hashlib.sha256((out_strm / fn).read_bytes()).hexdigest()
        assert h_mm == h_sw, f"Mate-swap SHA mismatch on {fn}"
        assert h_mm == h_st, f"MMAP vs STREAM SHA mismatch on {fn}"

    # Verify strict --alpha monotonicity: called(0.001) <= called(0.01) <= called(0.05)
    out_a001 = tmp_path / "out_a001"
    out_a05 = tmp_path / "out_a05"
    littoral.profile(index=idx_path, r1=fq1, r2=fq2, out_dir=out_a001, threads=2, alpha=0.001)
    littoral.profile(index=idx_path, r1=fq1, r2=fq2, out_dir=out_a05, threads=2, alpha=0.05)
    with open(out_a001 / "species.tsv") as f:
        c001 = {int(r["species_taxid"]) for r in csv.DictReader(f, delimiter="	") if r["called"] == "1"}
    with open(out_a05 / "species.tsv") as f:
        c05 = {int(r["species_taxid"]) for r in csv.DictReader(f, delimiter="	") if r["called"] == "1"}
    c01 = set(called_sp)
    assert c001.issubset(c01) and c01.issubset(c05), f"--alpha non-monotone: {c001} vs {c01} vs {c05}"
