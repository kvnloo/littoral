"""Permanent regression tests for LITTORAL v0.3.1 (each verified to fail on the buggy version):
1. Depth-monotonicity ladder with 3'-trimmed PCR duplicates across 25..1,000 pairs
   (declared significance level: alpha = 0.01, one-sided 95% ANI bound z = 1.6448536).
   Fails on v0.3.0 (ANI collapses to 0.90799 at n=50); passes 9/9 at 1.00000 on v0.3.1.
2. Leave-species-out (LSO) sister-species containment isolation: single-anchor
   (n_seeds == 1) chains must not enter the ANI containment sketch and inflate an
   unindexed mosaic ~92.8%-ANI sister species (69% of 1-kb blocks at 10% div, 31% at 1% div,
   2x100 bp) across the 0.95 upper bound. Fails on v0.3.0 (called=1, 0.94840) AND when R5
   alone is undone (called=1, 0.94697); passes on v0.3.1 (called=0, 0.94436).
3. Discordant paired-end OOA denominator invariant (other_i >= 0): both fh.ani_y4 and
   fh.ani_e4 must scale op and oo identically (2U * (op + oo)), so ani_y4 <= ani_e4.
"""
from __future__ import annotations

import os
import random
import shutil
import subprocess
from pathlib import Path

import littoral

DECLARED_ALPHA = 0.01
ANI_Z_95 = 1.6448536269514722
ALPHABET = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
RC_TABLE = str.maketrans("ACGT", "TGCA")


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def _make_genome(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _mutate(seq: str, rate: float, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(ALPHABET[ch]) if rng.random() < rate else ch for ch in seq)


def _rc(s: str) -> str:
    return s.translate(RC_TABLE)[::-1]


def _write_single_genome_index(tmp_path: Path, seq: str, name: str, tid: int = 101) -> Path:
    fa = tmp_path / f"{name}.fa"
    fa.write_text(f">{name}\n{seq}\n")
    man = tmp_path / f"{name}_m.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"{name}\t{fa}\t{tid}\t{tid}\t11\t1\tbacteria\t{len(seq)}\t{name} sp\n"
    )
    tax = tmp_path / f"{name}_t.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "11\t1\tgenus\tTestGenus\n"
        f"{tid}\t11\tspecies\t{name} sp\n"
    )
    idx = tmp_path / f"{name}.lit"
    subprocess.run(
        [_bin(), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx), "--threads", "4"],
        check=True,
        capture_output=True,
    )
    return idx


def test_depth_monotonicity_ladder_with_pcr_dups(tmp_path: Path):
    """A true species called at depth d must remain called at every higher depth d' > d,
    and its estimated ANI must not collapse across 25..1,000 pairs under 30% 3'-trimmed
    PCR duplicates (declared error level alpha=0.01, z=1.6448536)."""
    nat = Path(littoral.__file__).resolve().parent / "_native"
    assert "TARGET_DYAD_SKETCH_SIZE" not in (nat / "types.hpp").read_text()
    assert "DYAD_SKETCH_BUDGET" not in (nat / "types.hpp").read_text()

    genome = _make_genome(1_000_000, seed=505)
    idx = _write_single_genome_index(tmp_path, genome, "mono_ref", tid=101)

    rng = random.Random(123)
    pool1: list[str] = []
    pool2: list[str] = []
    while len(pool1) < 1200:
        pos = rng.randrange(10, len(genome) - 400)
        ins = rng.randrange(220, 380)
        frag = genome[pos : pos + ins]
        a, b = frag[:150], _rc(frag[-150:])
        pool1.append(a)
        pool2.append(b)
        if rng.random() < 0.30:
            pool1.append(a[:138])
            pool2.append(b[:138])

    depths = (25, 50, 75, 100, 150, 200, 300, 500, 1000)
    was_called = False
    prev_ani: float | None = None
    history: list[tuple[int, int, float]] = []
    for n in depths:
        r1 = tmp_path / f"r{n}_1.fq"
        r2 = tmp_path / f"r{n}_2.fq"
        r1.write_text("".join(f"@d{i}/1\n{pool1[i]}\n+\n{'I' * len(pool1[i])}\n" for i in range(n)))
        r2.write_text("".join(f"@d{i}/2\n{pool2[i]}\n+\n{'I' * len(pool2[i])}\n" for i in range(n)))
        od = tmp_path / f"o_{n}"
        subprocess.run(
            [_bin(), "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "4"],
            check=True,
            capture_output=True,
        )
        rows = [l.split("\t") for l in (od / "species.tsv").read_text().splitlines()[1:] if l.split("\t")[0] == "101"]
        assert rows, f"Missing species row at depth {n}"
        called = int(rows[0][2])
        ani = float(rows[0][10])
        history.append((n, called, ani))
        if was_called:
            assert called == 1, f"Depth-monotonicity drop at n={n}: {history}"
        if called == 1:
            was_called = True
        assert ani >= 0.98, f"ANI collapsed at n={n} ({ani:.5f} < 0.98): {history}"
        if prev_ani is not None:
            assert ani >= prev_ani - 0.02, f"ANI dropped sharply at n={n}: {prev_ani:.5f} -> {ani:.5f} ({history})"
        prev_ani = ani
    assert was_called and history[-1][1] == 1


def test_lso_sister_species_no_single_seed_sketch_inflation(tmp_path: Path):
    """An unindexed mosaic ~92.8%-ANI sister species (69% of 1-kb blocks at 10% divergence,
    31% at 1% divergence; 2x100 bp reads, 36x depth) must not be falsely called at species
    rank by polluting the reference containment sketch with isolated single-anchor chains."""
    ref = _make_genome(1_000_000, seed=707)
    idx = _write_single_genome_index(tmp_path, ref, "sister_ref", tid=201)
    mrng = random.Random(708)
    parts: list[str] = []
    for b0 in range(0, len(ref), 1000):
        rr = 0.10 if mrng.random() < 0.69 else 0.01
        parts.append("".join(mrng.choice(ALPHABET[ch]) if mrng.random() < rr else ch for ch in ref[b0 : b0 + 1000]))
    sister = "".join(parts)

    rng = random.Random(709)
    r1s: list[str] = []
    r2s: list[str] = []
    for i in range(180_000):
        ins = rng.randrange(220, 360)
        pos = rng.randrange(0, len(sister) - ins)
        frag = sister[pos : pos + ins]
        r1s.append(f"@s{i}/1\n{frag[:100]}\n+\n{'I' * 100}\n")
        r2s.append(f"@s{i}/2\n{_rc(frag[-100:])}\n+\n{'I' * 100}\n")

    r1 = tmp_path / "sis_1.fq"
    r2 = tmp_path / "sis_2.fq"
    r1.write_text("".join(r1s))
    r2.write_text("".join(r2s))
    od = tmp_path / "o_sis"
    subprocess.run(
        [_bin(), "profile", "--index", str(idx), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "8"],
        check=True,
        capture_output=True,
    )
    rows = [l.split("\t") for l in (od / "species.tsv").read_text().splitlines()[1:] if l.split("\t")[0] == "201"]
    assert rows, "Expected sister_ref row in species.tsv"
    called = int(rows[0][2])
    ani = float(rows[0][10])
    assert called == 0, f"Unindexed mosaic ~92.8%-ANI sister falsely called at species rank (ani={ani:.5f})"
    # v0.3.2 F1 projects ani_ooa onto [ani_jack_lo, ani_jack_hi] (0.94436 -> 0.94836), still strictly < 0.95 (v0.3.0 & R5-undone trip called == 1).
    assert ani < 0.95, f"Sister ANI inflated at/above 0.95 boundary (ani={ani:.5f})"
    gen_rows = [l.split("\t") for l in (od / "taxonomy.tsv").read_text().splitlines()[1:] if l.split("\t")[0] == "genus" and l.split("\t")[3] == "1"]
    assert len(gen_rows) == 1, f"Expected genus-level ascent, got {gen_rows}"


def test_discordant_pe_ooa_numerator_le_denominator(tmp_path: Path):
    """On discordant paired-end fragments where both mates have chains (other_i >= 0),
    fh.ani_y4 must never exceed fh.ani_e4 (both scaled 2U * (op + oo))."""
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    if cxx is None:
        import pytest
        if os.environ.get("CI"):
            pytest.fail("No C++20 compiler found in CI")
        pytest.skip("No C++20 compiler available")
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / "disc_ooa.cpp"
    src.write_text(
        '#include "chainer.hpp"\n#include <cassert>\n#include <vector>\n'
        'int main(){\n'
        '  using namespace litd;\n'
        '  std::vector<Syncmer> s1, s2;\n'
        '  for (uint32_t i = 0; i < 4; ++i) {\n'
        '    s1.push_back({100ULL + i, i * 25U, 0});\n'
        '    if (i < 3) s2.push_back({200ULL + i, i * 25U, 0});\n'
        '  }\n'
        '  std::vector<uint8_t> h1(4, 0), h2(3, 0), dense(1, 1);\n'
        '  uint64_t ath[1] = {UINT64_MAX};\n'
        '  ChainScratch cs1, cs2;\n'
        '  for (uint32_t i = 0; i < 4; ++i) cs1.anchors.push_back({0U, (1000U + i*24U) & ~7U, i*25U, 0, (uint16_t)i});\n'
        '  for (uint32_t i = 0; i < 3; ++i) cs2.anchors.push_back({1U, (50000U + i*24U) & ~7U, i*25U, 0, (uint16_t)i});\n'
        '  chain_read_anchors(cs1, s1, ath, 1, KEY54_SHIFT, &h1, dense.data(), 180);\n'
        '  chain_read_anchors(cs2, s2, ath, 1, KEY54_SHIFT, &h2, dense.data(), 180);\n'
        '  std::vector<FragHit> tg, dc;\n'
        '  std::vector<uint32_t> tsk, hm;\n'
        '  uint32_t hg = 0;\n'
        '  combine_fragment_chains(cs1.chains, cs1.sketch_pool, cs2.chains, cs2.sketch_pool,\n'
        '                          true, 12, 12, dense.data(), tg, dc, tsk,\n'
        '                          &s1, &h1, &cs1.tb_sync_idx, &s2, &h2, &cs2.tb_sync_idx, &hm, &hg);\n'
        '  assert(tg.size() == 1 && !tg[0].concordant && tg[0].c1_idx == 0 && tg[0].c2_idx == 0);\n'
        '  assert(tg[0].ani_e4 > 0 && tg[0].ani_y4 <= tg[0].ani_e4);\n'
        '  assert(tg[0].ani_y4 == tg[0].ani_e4);\n'
        '}\n'
    )
    exe = tmp_path / "disc_ooa"
    subprocess.run([cxx, "-std=c++20", "-O2", "-I", str(nat), str(src), "-o", str(exe)], check=True)
    subprocess.run([str(exe)], check=True)
