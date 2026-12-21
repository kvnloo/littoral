"""Regression tests for AMR allele resolution (v0.5.0).

Sister AMR alleles differ by one or two bases, so most reads fit all of them equally well.
These tests pin down what a call means on synthetic samples with known content:

1. One molecule, one call: a sample carrying a single allele must not also report its sister
   allele, with or without sequencing errors.
2. Co-carriage: when two alleles that differ by one base are both present (100:100 and 100:20),
   both are called; at 100:0 only the present one is.
3. A sample allele that is new to the database, and sits between two database alleles, gets
   one label, not two.
4. A long fusion entry that contains a short gene cannot take the short gene's reads when the
   rest of the fusion is absent from the sample.
5. Calls do not depend on thread count or on how the index is loaded.
"""
from __future__ import annotations

import json
import os
import random
import subprocess
from pathlib import Path

import pytest

import littoral

ALT = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
RC = str.maketrans("ACGT", "TGCA")
FILES = ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")


def _bin() -> str:
    env_bin = os.environ.get("LITTORAL_TEST_BIN")
    return env_bin if env_bin else str(littoral.get_binary())


def _seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _snp(seq: str, pos: int) -> str:
    return seq[:pos] + ALT[seq[pos]][0] + seq[pos + 1:]


def _tile(mol: str, depth: int, tag: str, err: float = 0.0, seed: int = 0) -> list[tuple[str, str, str]]:
    """Paired 150-bp reads from 300-bp fragments tiled along `mol` at the given depth."""
    rng = random.Random(seed)
    out = []
    n_frag = max(1, (len(mol) - 300) * depth // 300)
    for i in range(n_frag):
        start = (i * (len(mol) - 300)) // n_frag
        r1 = mol[start:start + 150]
        r2 = mol[start + 150:start + 300].translate(RC)[::-1]
        if err > 0.0:
            r1 = "".join(rng.choice(ALT[c]) if rng.random() < err else c for c in r1)
            r2 = "".join(rng.choice(ALT[c]) if rng.random() < err else c for c in r2)
        out.append((f"{tag}_{i}", r1, r2))
    return out


def _write_pe(td: Path, name: str, reads: list[tuple[str, str, str]]) -> tuple[Path, Path]:
    f1, f2 = td / f"{name}_1.fq", td / f"{name}_2.fq"
    q = "I" * 150
    f1.write_text("".join(f"@{n}/1\n{a}\n+\n{q}\n" for n, a, _ in reads))
    f2.write_text("".join(f"@{n}/2\n{b}\n+\n{q}\n" for n, _, b in reads))
    return f1, f2


def _profile(ix: Path, r1: Path, r2: Path, od: Path, threads: int = 2, mode: str | None = None) -> dict:
    cmd = [_bin(), "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2),
           "--out-dir", str(od), "--threads", str(threads)]
    if mode is not None:
        cmd += ["--index-mode", mode]
    subprocess.run(cmd, check=True, capture_output=True)
    rows = [ln.split("\t") for ln in (od / "amr.tsv").read_text().splitlines()[1:]]
    return {
        "called": sorted(r[1] for r in rows if r[2] == "1"),
        "reads": {r[1]: float(r[5]) for r in rows},
        "summary": json.loads((od / "summary.json").read_text()),
    }


@pytest.fixture(scope="module")
def panel(tmp_path_factory: pytest.TempPathFactory) -> dict:
    td = tmp_path_factory.mktemp("lit_amr_alleles")
    genomes = {"g1": _seq(60_000, 101), "g2": _seq(60_000, 202)}
    a = _seq(900, 7)             # blaSYN-1
    b = _snp(a, 450)             # blaSYN-2: one base from blaSYN-1
    m = _seq(900, 8)             # mosA-1
    m2 = _snp(_snp(m, 250), 600) # mosA-2: two bases from mosA-1
    s = _seq(525, 9)             # short gene
    p1 = _seq(900, 11)           # parA
    q1 = _seq(900, 12)
    q1 = q1[:400] + p1[400:500] + q1[500:]  # parB: a different gene sharing one 100-bp block with parA
    e = _seq(980, 10)            # partner half of the fusion entry
    amr = {
        "WP_A1|NT_A1|1|1|blaSYN-1|blaSYN|synthetic_beta_lactamase": a,
        "WP_A2|NT_A2|1|1|blaSYN-2|blaSYN|synthetic_beta_lactamase": b,
        "WP_M1|NT_M1|1|1|mosA-1|mosA|synthetic_mosaic": m,
        "WP_M2|NT_M2|1|1|mosA-2|mosA|synthetic_mosaic": m2,
        "WP_S1|NT_S1|1|1|shortS|shortS|synthetic_short_gene": s,
        "WP_P1|NT_P1|1|1|parA|parA|synthetic_paralog": p1,
        "WP_Q1|NT_Q1|1|1|parB|parB|synthetic_paralog": q1,
        "WP_F1|NT_F1|1|1|fusES|fusES|synthetic_fusion": e + s,
    }
    (td / "amr.fa").write_text("".join(f">{k}\n{v}\n" for k, v in amr.items()))
    rows = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    tax = ["taxid\tparent_taxid\trank\tname", "1\t1\tno rank\troot"]
    for i, (gid, seq) in enumerate(genomes.items(), start=1):
        (td / f"{gid}.fa").write_text(f">{gid}\n{seq}\n")
        rows.append(f"{gid}\t{td / (gid + '.fa')}\t{1000 + i}\t{1000 + i}\t{100 + i}\t{10 + i}\tbacteria\t{len(seq)}\tSyn sp{i}")
        tax += [f"{10 + i}\t1\tfamily\tF{i}", f"{100 + i}\t{10 + i}\tgenus\tG{i}", f"{1000 + i}\t{100 + i}\tspecies\tSyn sp{i}"]
    (td / "genomes.tsv").write_text("\n".join(rows) + "\n")
    (td / "taxonomy.tsv").write_text("\n".join(tax) + "\n")
    ix = td / "panel.lit"
    subprocess.run([_bin(), "build", "--manifest", str(td / "genomes.tsv"), "--taxonomy", str(td / "taxonomy.tsv"),
                    "--amr", str(td / "amr.fa"), "--out", str(ix), "--threads", "2"], check=True, capture_output=True)
    fl, fr = _seq(400, 31), _seq(400, 32)
    return {"dir": td, "ix": ix, "g1": genomes["g1"], "a": a, "b": b, "m": m, "m2": m2, "s": s, "e": e, "p1": p1, "q1": q1,
            "ctx": lambda gene: fl + gene + fr}


def _sample(panel: dict, name: str, parts: list[tuple[str, int]], err: float = 0.0) -> tuple[Path, Path]:
    reads = _tile(panel["g1"], 10, "bg")
    for i, (mol, depth) in enumerate(parts):
        reads += _tile(mol, depth, f"m{i}", err=err, seed=1000 + i)
    return _write_pe(panel["dir"], name, reads)


@pytest.mark.parametrize("err", [0.0, 0.005])
def test_single_allele_gives_single_call(panel: dict, tmp_path: Path, err: float):
    """100:0 -- only the allele that is present is called, also with 0.5% base errors."""
    r1, r2 = _sample(panel, f"solo_{err}", [(panel["ctx"](panel["a"]), 100)], err=err)
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["blaSYN-1"], res["called"]


def test_summary_reports_amr_fit(panel: dict, tmp_path: Path):
    r1, r2 = _sample(panel, "fit", [(panel["ctx"](panel["a"]), 30)])
    sm = _profile(panel["ix"], r1, r2, tmp_path / "o")["summary"]
    assert sm["amr_em_converged"] is True
    assert sm["amr_em_passes"] >= 1
    assert sm["amr_em_iterations"] >= 1


@pytest.mark.parametrize("depth_b", [100, 20])
def test_two_alleles_one_base_apart_are_both_called(panel: dict, tmp_path: Path, depth_b: int):
    """100:100 and 100:20 co-carriage of alleles that differ at a single base."""
    r1, r2 = _sample(panel, f"co_{depth_b}", [(panel["ctx"](panel["a"]), 100), (panel["ctx"](panel["b"]), depth_b)])
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["blaSYN-1", "blaSYN-2"], res["called"]
    assert res["reads"]["blaSYN-1"] > 0.0 and res["reads"]["blaSYN-2"] > 0.0


def test_two_alleles_with_base_errors(panel: dict, tmp_path: Path):
    """100:20 co-carriage stays resolved when reads carry 0.5% base errors."""
    r1, r2 = _sample(panel, "co_err", [(panel["ctx"](panel["a"]), 100), (panel["ctx"](panel["b"]), 20)], err=0.005)
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["blaSYN-1", "blaSYN-2"], res["called"]


def test_allele_between_two_database_alleles_gets_one_label(panel: dict, tmp_path: Path):
    """The sample allele equals mosA-2 at one site and mosA-1 at the other: one molecule, one call."""
    novel = _snp(panel["m"], 250)
    r1, r2 = _sample(panel, "novel", [(panel["ctx"](novel), 100)])
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    fam = [c for c in res["called"] if c.startswith("mosA")]
    assert len(fam) == 1, res["called"]
    assert not [c for c in res["called"] if not c.startswith("mosA")], res["called"]


def test_short_gene_survives_fusion_entry(panel: dict, tmp_path: Path):
    """Only the short gene is present, with the fusion's junction upstream of it, so reads at
    the junction fit the fusion entry better; the fusion is two-thirds uncovered and cannot be
    called, and the short gene must still be reported with its reads."""
    mol = _seq(400, 41) + panel["e"][-60:] + panel["s"] + _seq(400, 42)
    r1, r2 = _sample(panel, "fusion", [(mol, 100)])
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["shortS"], res["called"]
    assert res["reads"]["shortS"] >= 100.0


@pytest.mark.parametrize("depth_q,div", [(100, 0.0), (10, 0.0), (100, 0.02)])
def test_paralogs_sharing_a_block_are_separate_genes(panel: dict, tmp_path: Path, depth_q: int, div: float):
    """Two different genes that share a conserved block are both called when both are present,
    at equal depth, at 10:1, and when the second one is 2% diverged from its database entry."""
    rng = random.Random(77)
    q = "".join(rng.choice(ALT[c]) if rng.random() < div else c for c in panel["q1"])
    r1, r2 = _sample(panel, f"par_{depth_q}_{div}", [(panel["ctx"](panel["p1"]), 100), (panel["ctx"](q), depth_q)])
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["parA", "parB"], res["called"]


def test_rare_paralog_next_to_abundant_one(panel: dict, tmp_path: Path):
    """A different gene at 1% of the depth of an abundant gene it shares a block with is still
    called: miscalled reads of the abundant gene cannot produce the rare gene's own sequence."""
    r1, r2 = _sample(panel, "par_rare", [(panel["ctx"](panel["p1"]), 1000), (panel["ctx"](panel["q1"]), 10)], err=0.003)
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["parA", "parB"], res["called"]


def test_abundant_single_allele_with_errors_gives_single_call(panel: dict, tmp_path: Path):
    """At 2000x with 0.5% base errors, miscalled reads recreate the sister allele's k-mers many
    times over; the sister must still not be called."""
    r1, r2 = _sample(panel, "solo_deep", [(panel["ctx"](panel["a"]), 2000)], err=0.005)
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["blaSYN-1"], res["called"]


def test_one_paralog_alone(panel: dict, tmp_path: Path):
    r1, r2 = _sample(panel, "par_solo", [(panel["ctx"](panel["p1"]), 100)])
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == ["parA"], res["called"]


def test_no_amr_reads_no_calls(panel: dict, tmp_path: Path):
    r1, r2 = _sample(panel, "none", [])
    res = _profile(panel["ix"], r1, r2, tmp_path / "o")
    assert res["called"] == [], res["called"]


def test_thread_count_and_index_mode_do_not_change_calls(panel: dict, tmp_path: Path):
    r1, r2 = _sample(panel, "det", [(panel["ctx"](panel["a"]), 100), (panel["ctx"](panel["b"]), 20),
                                    (panel["ctx"](_snp(panel["m"], 250)), 60)], err=0.003)
    ref = None
    for tag, threads, mode in [("t1", 1, None), ("t4", 4, None), ("mmap", 2, "mmap"), ("stream", 2, "stream")]:
        od = tmp_path / tag
        _profile(panel["ix"], r1, r2, od, threads=threads, mode=mode)
        cur = {fn: (od / fn).read_bytes() for fn in FILES}
        if ref is None:
            ref = cur
        else:
            for fn in FILES:
                assert cur[fn] == ref[fn], f"{fn} differs for {tag}"
    # Mate order is a property of the files, not of the sample.
    od = tmp_path / "swap"
    _profile(panel["ix"], r2, r1, od)
    for fn in FILES:
        assert (od / fn).read_bytes() == ref[fn], f"{fn} differs after mate swap"
    # Neither is the order of the read pairs in the files.
    l1, l2 = r1.read_text().splitlines(), r2.read_text().splitlines()
    idx = list(range(len(l1) // 4))
    random.Random(5).shuffle(idx)
    s1, s2 = panel["dir"] / "det_shuf_1.fq", panel["dir"] / "det_shuf_2.fq"
    s1.write_text("".join("\n".join(l1[4 * i:4 * i + 4]) + "\n" for i in idx))
    s2.write_text("".join("\n".join(l2[4 * i:4 * i + 4]) + "\n" for i in idx))
    od = tmp_path / "shuffle"
    _profile(panel["ix"], s1, s2, od, threads=4)
    for fn in FILES:
        assert (od / fn).read_bytes() == ref[fn], f"{fn} differs after shuffling the read pairs"
