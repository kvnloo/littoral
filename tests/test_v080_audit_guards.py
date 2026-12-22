"""Permanent v0.8.0 regression guards covering Round-1 audit findings:
1. Truncated gzip in --index-mode stream exits 2 cleanly with zero crash/race.
2. Staggered uneven-coverage (CV=0.5) mock abundances remain unbiased (zero NB-overdispersion distortion).
3. ARM64 vendored zlib-ng defines WITH_ALL_FALLBACKS + ARM_CRC32_INTRIN + generic fallback sources and zlib clause-2 alteration notices.
"""
from __future__ import annotations
from pathlib import Path

import gzip
import json
import os
import pathlib
import random
import subprocess
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]


def _bin() -> pathlib.Path:
    env_b = os.environ.get("LITTORAL_BIN")
    if env_b and pathlib.Path(env_b).is_file():
        return pathlib.Path(env_b)
    sys.path.insert(0, str(REPO_ROOT / "src"))
    import littoral
    return pathlib.Path(littoral.build_native(force=False))


def _rand_dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def _bin_path() -> str:
    env_b = os.environ.get("LITTORAL_BIN")
    if env_b and Path(env_b).is_file():
        return env_b
    import littoral
    return str(littoral.build_native(force=False))


def test_truncated_gzip_stream_exits_cleanly(tmp_path: pathlib.Path) -> None:
    exe = _bin()
    rng = random.Random(20260801)
    g1 = _rand_dna(rng, 120_000)
    fa = tmp_path / "g1.fa"
    fa.write_text(f">c1\n{g1}\n", encoding="utf-8")
    man = tmp_path / "m.tsv"
    tax = tmp_path / "t.tsv"
    man.write_text(
        f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{fa}\t1001\t1001\t2001\t3001\tbacteria\t120000\tAlpha one\n",
        encoding="utf-8",
    )
    tax.write_text("taxid\trank\tname\tparent_taxid\n1001\tspecies\tAlpha one\t2001\n2001\tgenus\tGen1\t3001\n3001\tfamily\tFam1\t0\n", encoding="utf-8")
    idx = tmp_path / "ix.lit"
    subprocess.run([str(exe), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx), "--threads", "2"], check=True, capture_output=True)

    full_gz = tmp_path / "full.fq.gz"
    with gzip.open(full_gz, "wt", encoding="utf-8") as w:
        for i in range(4000):
            p = rng.randrange(0, len(g1) - 150)
            w.write(f"@r{i}\n{g1[p:p+150]}\n+\n{'I'*150}\n")
    raw = full_gz.read_bytes()
    for frac in (0.35, 0.65, 0.90):
        trunc = tmp_path / f"trunc_{int(frac*100)}.fq.gz"
        trunc.write_bytes(raw[: int(len(raw) * frac)])
        r = subprocess.run(
            [str(exe), "profile", "--index", str(idx), "--r1", str(trunc), "--out-dir", str(tmp_path / f"o_{int(frac*100)}"), "--threads", "4", "--index-mode", "stream"],
            capture_output=True, text=True,
        )
        assert r.returncode == 2, f"Expected clean exit 2 on truncated gzip ({frac}), got {r.returncode}: {r.stderr}"


def test_uneven_coverage_staggered_abundance_unbiased(tmp_path: pathlib.Path) -> None:
    """Two species with genuine uneven genomic coverage (CV ~ 0.6) at staggered depth (90% / 10%)
    must keep unbiased relative sequence abundance (L1 < 0.04)."""
    exe = _bin()
    rng = random.Random(20260802)
    g1 = _rand_dna(rng, 200_000)
    g2 = _rand_dna(rng, 200_000)
    f1, f2 = tmp_path / "g1.fa", tmp_path / "g2.fa"
    f1.write_text(f">c1\n{g1}\n", encoding="utf-8")
    f2.write_text(f">c2\n{g2}\n", encoding="utf-8")
    man = tmp_path / "m.tsv"
    tax = tmp_path / "t.tsv"
    man.write_text(
        f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{f1}\t1001\t1001\t2001\t3001\tbacteria\t200000\tAlpha unev\n"
        f"G2\t{f2}\t1002\t1002\t2002\t3002\tbacteria\t200000\tBeta unev\n",
        encoding="utf-8",
    )
    tax.write_text(
        "taxid\trank\tname\tparent_taxid\n"
        "1001\tspecies\tAlpha unev\t2001\n2001\tgenus\tGen1\t3001\n3001\tfamily\tFam1\t0\n"
        "1002\tspecies\tBeta unev\t2002\n2002\tgenus\tGen2\t3002\n3002\tfamily\tFam2\t0\n",
        encoding="utf-8",
    )
    idx = tmp_path / "ix.lit"
    subprocess.run([str(exe), "build", "--manifest", str(man), "--taxonomy", str(tax), "--out", str(idx), "--threads", "2"], check=True, capture_output=True)

    # Gamma(shape=2.8) per-bin weights give CV ~ 0.60 uneven coverage across both genomes (90/10 split).
    fq = tmp_path / "unev.fq"
    with open(fq, "w", encoding="utf-8") as w:
        ri = 0
        for seq, n_tot in ((g1, 9000), (g2, 1000)):
            ws = [rng.gammavariate(2.8, 1.0) for _ in range(198)]
            sw = sum(ws)
            cdf = []
            acc = 0.0
            for x in ws:
                acc += x / sw
                cdf.append(acc)
            for _ in range(n_tot):
                u = rng.random()
                lo, hi = 0, len(cdf) - 1
                while lo < hi:
                    mid = (lo + hi) // 2
                    if cdf[mid] < u:
                        lo = mid + 1
                    else:
                        hi = mid
                p = lo * 1000 + rng.randrange(0, 800)
                w.write(f"@r{ri}\n{seq[p:p+150]}\n+\n{'I'*150}\n")
                ri += 1
    od = tmp_path / "out_unev"
    subprocess.run([str(exe), "profile", "--index", str(idx), "--r1", str(fq), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
    sm = json.loads((od / "summary.json").read_text(encoding="utf-8"))
    assert sm["em_converged"] is True
    rows = {l.split("\t")[0]: float(l.split("\t")[3]) for l in (od / "species.tsv").read_text(encoding="utf-8").splitlines()[1:] if l.split("\t")[2] == "1"}
    assert set(rows) == {"1001", "1002"}, rows
    l1 = abs(rows["1001"] - 0.90) + abs(rows["1002"] - 0.10)
    assert l1 < 0.04, f"Uneven coverage biased abundance: rows={rows}, L1={l1:.4f}"


def test_arm64_zng_config_and_zlib_clause2_notices() -> None:
    bp = (REPO_ROOT / "src/littoral/_backend.py").read_text(encoding="utf-8")
    cm = (REPO_ROOT / "CMakeLists.txt").read_text(encoding="utf-8")
    assert '"-DWITH_ALL_FALLBACKS"' in bp and '"-DARM_CRC32_INTRIN"' in bp
    assert "WITH_ALL_FALLBACKS" in cm and "ARM_CRC32_INTRIN" in cm
    assert "arch/generic/chunkset_c.c" in cm and "arch/generic/compare256_c.c" in cm
    lic = (REPO_ROOT / "third_party/zlib-ng/LICENSE.md").read_text(encoding="utf-8")
    assert "Modifications Notice" in lic
    for rel in (
        "src/littoral/_native/zlib_ng/functable.c",
        "src/littoral/_native/zlib_ng/arch/arm/arm_features.c",
        "src/littoral/_native/zlib_ng/arch/arm/arm_features.h",
        "src/littoral/_native/zlib_ng/arch/arm/arm_functions.h",
        "src/littoral/_native/zlib_ng/arch/generic/chunk_128bit_perm_idx_lut.h",
        "src/littoral/_native/zlib_ng/zconf-ng.h",
    ):
        head = (REPO_ROOT / rel).read_text(encoding="utf-8").splitlines()[0]
        assert "Modified for LITTORAL" in head, f"Missing zlib clause-2 header in {rel}"


def _build_host_and_microbe_panel(tmp_path: Path):
    """Small deterministic index with 1 host contig (300 kb) + 2 microbial species (600 kb each)."""
    rng = random.Random(20809)
    host_seq = "".join(rng.choices("ACGT", k=300_000))
    sp_a = "".join(rng.choices("ACGT", k=600_000))
    sp_b = "".join(rng.choices("ACGT", k=600_000))
    hf = tmp_path / "host.fa"; hf.write_text(f">chrH\n{host_seq}\n")
    fa = tmp_path / "sp_a.fa"; fa.write_text(f">spA\n{sp_a}\n")
    fb = tmp_path / "sp_b.fa"; fb.write_text(f">spB\n{sp_b}\n")
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tno rank\troot\n"
        "10\t1\tfamily\tFamA\n100\t10\tgenus\tGenA\n1001\t100\tspecies\tSpA\n"
        "20\t1\tfamily\tFamB\n200\t20\tgenus\tGenB\n2001\t200\tspecies\tSpB\n"
    )
    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"gA\t{fa}\t1001\t1001\t100\t10\tbacteria\t{len(sp_a)}\tSpA\n"
        f"gB\t{fb}\t2001\t2001\t200\t20\tbacteria\t{len(sp_b)}\tSpB\n"
    )
    ix = tmp_path / "panel.lit"
    bin_p = _bin_path()
    res = subprocess.run(
        [bin_p, "build", "--manifest", str(man), "--taxonomy", str(tax),
         "--host", str(hf), "--out", str(ix), "--threads", "2"],
        capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stderr
    return host_seq, sp_a, sp_b, ix, bin_p


def _mut_seq(seq: str, rate: float, rng: random.Random) -> str:
    alph = "ACGT"
    return "".join(alph[(alph.index(c) + rng.randrange(1, 4)) & 3] if rng.random() < rate else c for c in seq)


def test_pe_host_ooa_ignores_single_mate_cross_mapping(tmp_path: Path):
    """Single-mate bacterial cross-mappers mixed with 20 real host PE pairs must NOT
    corrupt host OOA error rate or suppress Gamma-digamma Jensen debiasing on a 0.925-ANI sister."""
    RC = str.maketrans("ACGTacgt", "TGCAtgca")
    rng = random.Random(20810)
    host_seq, sp_a, _sp_b, ix, bin_p = _build_host_and_microbe_panel(tmp_path)

    r1s, r2s = [], []
    # (a) 300 heterogeneous 0.925-ANI sister PE pairs from SpA (20% at 1.5% div, 80% at 9.0% div -> rejected by Jensen)
    for i in range(300):
        pos = int((i + 0.5) * (len(sp_a) - 500) / 300)
        rate = 0.015 if (i % 5 == 0) else 0.090
        frag = _mut_seq(sp_a[pos : pos + 350], rate, rng)
        r1s.append(f"@s{i}\n{frag[:150]}\n+\n{'I'*150}\n")
        r2s.append(f"@s{i}\n{frag[-150:].translate(RC)[::-1]}\n+\n{'I'*150}\n")
    # (b) 80 single-mate cross-mapping pairs (mate 1 has 150 bp host DNA, mate 2 is pure non-host random DNA)
    for i in range(80):
        pos = (i * 3000) % (len(host_seq) - 400)
        m1 = host_seq[pos : pos + 150]
        m2 = "".join(rng.choices("ACGT", k=150))
        r1s.append(f"@x{i}\n{m1}\n+\n{'I'*150}\n")
        r2s.append(f"@x{i}\n{m2}\n+\n{'I'*150}\n")
    # (c) 20 genuine clean both-mate host PE pairs (~0.2% error)
    for i in range(20):
        pos = (i * 12000 + 500) % (len(host_seq) - 500)
        frag = _mut_seq(host_seq[pos : pos + 400], 0.002, rng)
        r1s.append(f"@h{i}\n{frag[:150]}\n+\n{'I'*150}\n")
        r2s.append(f"@h{i}\n{frag[-150:].translate(RC)[::-1]}\n+\n{'I'*150}\n")

    q1 = tmp_path / "q1.fq"; q2 = tmp_path / "q2.fq"
    q1.write_text("".join(r1s)); q2.write_text("".join(r2s))
    od = tmp_path / "out_pe_host"
    res = subprocess.run(
        [bin_p, "profile", "--index", str(ix), "--r1", str(q1), "--r2", str(q2),
         "--out-dir", str(od), "--threads", "2"],
        capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stderr
    sm = json.loads((od / "summary.json").read_text())
    assert sm["estimated_error_rate"] < 0.015, f"Single-mate cross-mappers inflated host error rate: {sm}"
    called = {l.split("\t")[0] for l in (od / "species.tsv").read_text().splitlines()[1:] if l.split("\t")[2] == "1"}
    assert "1001" not in called, f"Single-mate cross-mappers suppressed debiasing & leaked 1001: {(od/'species.tsv').read_text()}"


def test_use_h_gate_zeros_host_dlogp_when_host_arm_rejected(tmp_path: Path):
    """When combine_eps rejects a contaminated host arm (error_rate_source == microbial),
    host_dlogp must be zeroed so microbial ANI matches the zero-host baseline exactly."""
    RC = str.maketrans("ACGTacgt", "TGCAtgca")
    rng = random.Random(20811)
    host_seq, sp_a, sp_b, ix, bin_p = _build_host_and_microbe_panel(tmp_path)

    base_r1, base_r2 = [], []
    # Clean high-depth SpB (0% error -> sets tight physical upper bound theta_ub_min ~ 0.002)
    for i in range(200):
        pos = int((i + 0.5) * (len(sp_b) - 500) / 200)
        frag = sp_b[pos : pos + 350]
        base_r1.append(f"@b{i}\n{frag[:150]}\n+\n{'I'*150}\n")
        base_r2.append(f"@b{i}\n{frag[-150:].translate(RC)[::-1]}\n+\n{'I'*150}\n")
    # Heterogeneous 0.925-ANI sister SpA (must be debiased identically regardless of rejected host reads)
    for i in range(300):
        pos = int((i + 0.5) * (len(sp_a) - 500) / 300)
        rate = 0.015 if (i % 5 == 0) else 0.090
        frag = _mut_seq(sp_a[pos : pos + 350], rate, rng)
        base_r1.append(f"@a{i}\n{frag[:150]}\n+\n{'I'*150}\n")
        base_r2.append(f"@a{i}\n{frag[-150:].translate(RC)[::-1]}\n+\n{'I'*150}\n")

    # Add 60 bimodal high-divergence both-mate host-like reads (20 at 0% + 40 at 10% -> high theta_host rejected by use_ub!)
    spiked_r1, spiked_r2 = list(base_r1), list(base_r2)
    for i in range(60):
        pos = (i * 4000 + 200) % (len(host_seq) - 500)
        rate = 0.0 if i < 20 else 0.075
        frag = _mut_seq(host_seq[pos : pos + 400], rate, rng)
        spiked_r1.append(f"@h{i}\n{frag[:150]}\n+\n{'I'*150}\n")
        spiked_r2.append(f"@h{i}\n{frag[-150:].translate(RC)[::-1]}\n+\n{'I'*150}\n")

    def run_set(tag, r1l, r2l):
        f1 = tmp_path / f"{tag}_1.fq"; f2 = tmp_path / f"{tag}_2.fq"; od = tmp_path / f"out_{tag}"
        f1.write_text("".join(r1l)); f2.write_text("".join(r2l))
        res = subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(f1), "--r2", str(f2),
                              "--out-dir", str(od), "--threads", "2"], capture_output=True, text=True)
        assert res.returncode == 0, res.stderr
        sm = json.loads((od / "summary.json").read_text())
        rows = {l.split("\t")[0]: l.split("\t") for l in (od / "species.tsv").read_text().splitlines()[1:]}
        return sm, rows

    sm0, rows0 = run_set("base", base_r1, base_r2)
    sm1, rows1 = run_set("spiked", spiked_r1, spiked_r2)
    assert sm1["error_rate_source"] not in ("host", "host+microbial"), f"Expected rejected host arm, got {sm1}"
    assert rows1["1001"][2] == "0", f"Rejected host arm leaked 1001: {rows1['1001']}"
    ani0 = float(rows0["1001"][10]); ani1 = float(rows1["1001"][10])
    assert abs(ani0 - ani1) < 1e-4, f"Rejected host arm shifted SpA ANI: {ani0} vs {ani1}"
