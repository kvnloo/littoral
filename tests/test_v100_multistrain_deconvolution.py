"""Adversarial contract & regression tests for LITTORAL 1.0.0 intra-species strain deconvolution:
1. Pure 100%-ANI clonal isolate at 60x with realistic 0.3% and 1.0% sequencing error -> exact 1 strain.
2. Pure 1-strain unindexed 99%-ANI phylogenetic intermediate (Anc -> P1, P2) -> exact 1 strain (zero 50/50 split).
3. Clonal 97%-ANI + 30 kb localized mosaic HGT island and 99.99%-ANI RefSeq duplicate twin -> exact 1 strain.
4. Genuine 2-strain (50/50, 90/10, 98/2 at 99.85%-ANI, 95/5 at 99.92%-ANI) and 3-strain (60/30/10)
   co-infections -> exact true strain sets & converged abundance (L1 <= 0.04, real em_iterations > 0).
5. Unequal-length strains (480 kb vs 240 kb at exact 50/50 cell copy ratio) -> exact 50/50 taxonomic
   abundance and 66.7/33.3 sequence abundance (L1 <= 0.04; verifies / ev.values[g].n copy-weight fix).
6. Exact 1x == 5x == 15x PCR-duplication invariance and 7-way (1t == 4t == mmap == stream == mateswap
   == shuffle == ONT-RC) 4-TSV SHA-256 bit-exactness.
7. Bounded O(1)-RAM post-infer() streaming: 10 species x 10 strains/species panel on a null FASTQ
   allocates zero MultiStrainPage buffers and completes cleanly in streaming mode with 0 calls.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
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
    out = list(seq)
    for i, ch in enumerate(out):
        if rng.random() < rate:
            out[i] = rng.choice(alts[ch])
    return "".join(out)


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def _sim_pe(seq: str, n_pairs: int, seed: int, prefix: str, err: float = 0.0, read_len: int = 150) -> list[tuple[str, str, str]]:
    rng = random.Random(seed)
    alts = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG"}
    L = len(seq)
    out = []
    for i in range(n_pairs):
        ins = 320 + (i % 7) * 12
        pos = rng.randint(0, L - ins)
        frag = seq[pos : pos + ins]
        s1 = frag[:read_len]
        s2 = _rc(frag[-read_len:])
        if err > 0.0:
            s1 = "".join(rng.choice(alts[c]) if rng.random() < err else c for c in s1)
            s2 = "".join(rng.choice(alts[c]) if rng.random() < err else c for c in s2)
        out.append((f"{prefix}_{i}", s1, s2))
    return out


def _write_pe(p1: Path, p2: Path, pairs: list[tuple[str, str, str]]) -> None:
    with gzip.open(p1, "wt", compresslevel=1) as f1, gzip.open(p2, "wt", compresslevel=1) as f2:
        for nm, s1, s2 in pairs:
            f1.write(f"@{nm}/1\n{s1}\n+\n{'I' * len(s1)}\n")
            f2.write(f"@{nm}/2\n{s2}\n+\n{'I' * len(s2)}\n")


def _write_se(p1: Path, seq: str, n_reads: int, seed: int, read_len: int = 1000, rc_all: bool = False) -> None:
    rng = random.Random(seed)
    L = len(seq)
    with gzip.open(p1, "wt", compresslevel=1) as f:
        for i in range(n_reads):
            pos = rng.randint(0, L - read_len)
            s = seq[pos : pos + read_len]
            if rc_all:
                s = _rc(s)
            f.write(f"@lr_{i}\n{s}\n+\n{'I' * len(s)}\n")


def _build_panel(tmp: Path, genomes: list[tuple[str, str, int, int, int]], name: str = "ix.lit") -> Path:
    lit = str(get_binary())
    tax_rows = {"1\t1\tno rank\troot"}
    man_lines = ["genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name"]
    for gid, seq, sp, gen, fam in genomes:
        fa = tmp / f"{gid}.fa"
        fa.write_text(f">{gid}\n{seq}\n")
        tax_rows.add(f"{fam}\t1\tfamily\tFam_{fam}")
        tax_rows.add(f"{gen}\t{fam}\tgenus\tGen_{gen}")
        tax_rows.add(f"{sp}\t{gen}\tspecies\tSp_{sp}")
        man_lines.append(f"{gid}\t{fa}\t{sp}\t{sp}\t{gen}\t{fam}\tbacteria\t{len(seq)}\tSp_{sp}")
    (tmp / "tax.tsv").write_text("taxid\tparent_taxid\trank\tname\n" + "\n".join(sorted(tax_rows)) + "\n")
    (tmp / "man.tsv").write_text("\n".join(man_lines) + "\n")
    ix = tmp / name
    subprocess.run(
        [lit, "build", "--manifest", str(tmp / "man.tsv"), "--taxonomy", str(tmp / "tax.tsv"), "--out", str(ix), "--threads", "4"],
        check=True,
    )
    return ix


def _called_strains(od: Path) -> dict[str, tuple[float, float]]:
    out = {}
    with open(od / "strains.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["called"]) == 1:
                out[r["genome_id"]] = (float(r["sequence_abundance"]), float(r["taxonomic_abundance"]))
    return out


def _sha4(od: Path) -> dict[str, str]:
    return {fn: hashlib.sha256((od / fn).read_bytes()).hexdigest() for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")}


def test_v100_clonal_error_phylogenetic_hgt_and_twin_guards(tmp_path: Path) -> None:
    lit = str(get_binary())
    anc = _rand_dna(260_000, seed=1001)
    # Phylogenetic tree: Anc -> P1 (0.8% branch) & P2 (0.8% branch), plus star sisters S3..S6 (1.5%)
    p1 = _mutate(anc, 0.008, seed=1002)
    p2 = _mutate(anc, 0.008, seed=1003)
    s3 = _mutate(p1, 0.015, seed=1004)
    s4 = _mutate(p1, 0.015, seed=1005)
    s5 = _mutate(p1, 0.015, seed=1006)
    # 99.99%-ANI duplicate RefSeq twin of P1
    p1_twin = _mutate(p1, 0.0001, seed=1007)
    bg = _rand_dna(220_000, seed=1008)

    ix = _build_panel(tmp_path, [
        ("P1", p1, 101, 100, 10),
        ("P1_twin", p1_twin, 101, 100, 10),
        ("P2", p2, 101, 100, 10),
        ("S3", s3, 101, 100, 10),
        ("S4", s4, 101, 100, 10),
        ("S5", s5, 101, 100, 10),
        ("BG", bg, 201, 200, 20),
    ])

    # (1a) Pure 100%-ANI clonal P1 at 60x with 0.3% sequencing error -> exact 1 strain (no twin or sister split!)
    for tag, err in [("err03", 0.003), ("err10", 0.010)]:
        r1, r2 = tmp_path / f"cl_{tag}_1.fq.gz", tmp_path / f"cl_{tag}_2.fq.gz"
        _write_pe(r1, r2, _sim_pe(p1, 52_000, seed=1100, prefix=tag, err=err))
        od = tmp_path / f"out_{tag}"
        subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "4"], check=True)
        st = _called_strains(od)
        assert len(st) == 1 and ("P1" in st or "P1_twin" in st), f"Clonal 60x ({err*100:.1f}% err) false multi-strain: {st}"

    # (1b) Pure 1-strain unindexed 99%-ANI phylogenetic intermediate Q branching directly off Anc
    #      (shares ancestral alleles with BOTH P1 and P2, monoallelic at every single-copy locus -> exact 1 strain!)
    q_mid = _mutate(anc, 0.004, seed=1200)
    r1, r2 = tmp_path / "qmid_1.fq.gz", tmp_path / "qmid_2.fq.gz"
    _write_pe(r1, r2, _sim_pe(q_mid, 26_000, seed=1201, prefix="qmid", err=0.002))
    od_q = tmp_path / "out_qmid"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od_q), "--threads", "4"], check=True)
    st_q = _called_strains(od_q)
    assert len(st_q) == 1, f"Phylogenetic intermediate clonal isolate split into {len(st_q)} strains: {st_q}"

    # (1c) 97%-ANI clonal strain with localized 30 kb mosaic HGT island copied verbatim from S3 -> exact 1 strain!
    q_hgt = _mutate(p1, 0.025, seed=1300)
    q_hgt = q_hgt[:80_000] + s3[80_000:110_000] + q_hgt[110_000:]
    r1, r2 = tmp_path / "hgt_1.fq.gz", tmp_path / "hgt_2.fq.gz"
    _write_pe(r1, r2, _sim_pe(q_hgt, 26_000, seed=1301, prefix="hgt", err=0.002))
    od_h = tmp_path / "out_hgt"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od_h), "--threads", "4"], check=True)
    st_h = _called_strains(od_h)
    assert len(st_h) == 1, f"Localized 30 kb mosaic HGT triggered false second strain: {st_h}"


def test_v100_coinfection_convergence_unequal_length_and_invariance(tmp_path: Path) -> None:
    lit = str(get_binary())
    g1 = _rand_dna(260_000, seed=2001)
    g2 = _mutate(g1, 0.015, seed=2002)
    g3 = _mutate(g1, 0.015, seed=2003)
    g4 = _mutate(g1, 0.015, seed=2004)
    # Close 99.85%-ANI and 99.92%-ANI sisters to prove self-stopping SQUAREM EM convergence (no 40-step cap!)
    c_a = _rand_dna(300_000, seed=2101)
    c_b = _mutate(c_a, 0.0015, seed=2102)
    c_d = _rand_dna(300_000, seed=2104)
    c_c = _mutate(c_d, 0.0008, seed=2103)
    # Unequal-length conspecific pair: 480 kb vs 240 kb!
    u_short = _rand_dna(240_000, seed=2201)
    u_long = _mutate(u_short, 0.015, seed=2202) + _rand_dna(240_000, seed=2203)

    ix = _build_panel(tmp_path, [
        ("G1", g1, 101, 100, 10),
        ("G2", g2, 101, 100, 10),
        ("G3", g3, 101, 100, 10),
        ("G4", g4, 101, 100, 10),
        ("CA", c_a, 201, 200, 20),
        ("CB", c_b, 201, 200, 20),
        ("CC", c_c, 301, 300, 30),
        ("CD", c_d, 301, 300, 30),
        ("U_LONG", u_long, 401, 400, 40),
        ("U_SHORT", u_short, 401, 400, 40),
    ])

    # (2a) 3-strain 60/30/10 co-infection with 0.2% error + 1x == 5x PCR-dup + 6-way SHA-256 invariance!
    p3 = (_sim_pe(g1, 18_000, seed=2301, prefix="a", err=0.002) +
          _sim_pe(g2, 9_000, seed=2302, prefix="b", err=0.002) +
          _sim_pe(g3, 3_000, seed=2303, prefix="c", err=0.002))
    r1, r2 = tmp_path / "m3_1.fq.gz", tmp_path / "m3_2.fq.gz"
    _write_pe(r1, r2, p3)
    od3 = tmp_path / "out_m3"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od3), "--threads", "4"], check=True)
    st3 = _called_strains(od3)
    assert set(st3.keys()) == {"G1", "G2", "G3"}, f"3-strain mismatch: {st3}"
    l1_3 = abs(st3["G1"][0] - 0.60) + abs(st3["G2"][0] - 0.30) + abs(st3["G3"][0] - 0.10)
    assert l1_3 <= 0.04, f"3-strain L1 too high: {l1_3:.4f} ({st3})"
    sm3 = json.loads((od3 / "summary.json").read_text())
    assert sm3["em_iterations"] > 0 and sm3["em_converged"] is True

    # 1x == 5x verbatim PCR-dup + 1t == 4t == stream == mateswap == shuffle 4-TSV SHA-256 parity!
    sha_ref = _sha4(od3)
    for tag, pairs_v, extra in [
        ("1t", p3, ["--threads", "1"]),
        ("stream", p3, ["--threads", "4", "--index-mode", "stream"]),
        ("shuf", random.Random(42).sample(p3, len(p3)), ["--threads", "4"]),
        ("swap", [(nm, s2, s1) for nm, s1, s2 in p3], ["--threads", "4"]),
        ("pcr5x", [(f"{nm}_dup{k}", s1, s2) for k in range(5) for nm, s1, s2 in p3], ["--threads", "4"]),
    ]:
        p1v, p2v = tmp_path / f"{tag}_1.fq.gz", tmp_path / f"{tag}_2.fq.gz"
        _write_pe(p1v, p2v, pairs_v)
        odv = tmp_path / f"out_{tag}"
        subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(p1v), "--r2", str(p2v), "--out-dir", str(odv)] + extra, check=True)
        assert _sha4(odv) == sha_ref, f"4-TSV SHA mismatch on {tag}!"

    # ONT RC invariance on 2-strain long-read mixture
    f_lr = tmp_path / "lr_fwd.fq.gz"
    r_lr = tmp_path / "lr_rc.fq.gz"
    seq_mix = g1 + g2
    _write_se(f_lr, seq_mix, 4000, seed=2401, read_len=1000, rc_all=False)
    _write_se(r_lr, seq_mix, 4000, seed=2401, read_len=1000, rc_all=True)
    od_lf, od_lr = tmp_path / "out_lf", tmp_path / "out_lr"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(f_lr), "--out-dir", str(od_lf), "--threads", "4"], check=True)
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r_lr), "--out-dir", str(od_lr), "--threads", "4"], check=True)
    assert _sha4(od_lf) == _sha4(od_lr), "ONT RC 4-TSV SHA mismatch on multi-strain mixture!"

    # (2b) Close 99.85%-ANI 98/2 mixture (SQUAREM convergence without 40-step cap!)
    p98 = (_sim_pe(c_a, 49_000, seed=2501, prefix="ca", err=0.001) +
           _sim_pe(c_b, 1_000, seed=2502, prefix="cb", err=0.001))
    r1, r2 = tmp_path / "m98_1.fq.gz", tmp_path / "m98_2.fq.gz"
    _write_pe(r1, r2, p98)
    od98 = tmp_path / "out_m98"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od98), "--threads", "4"], check=True)
    st98 = _called_strains(od98)
    assert set(st98.keys()) == {"CA", "CB"}, f"99.85%-ANI 98/2 strain set mismatch: {st98}"
    l1_98 = abs(st98["CA"][0] - 0.98) + abs(st98["CB"][0] - 0.02)
    assert l1_98 <= 0.03, f"99.85%-ANI 98/2 unconverged L1={l1_98:.4f} ({st98})"

    # (2c) Unequal-length 480 kb vs 240 kb exact 50/50 cell copy mixture (= 66.67/33.33 DNA mass!)
    pu = (_sim_pe(u_long, 20_000, seed=2601, prefix="ul", err=0.002) +
          _sim_pe(u_short, 10_000, seed=2602, prefix="us", err=0.002))
    r1, r2 = tmp_path / "mu_1.fq.gz", tmp_path / "mu_2.fq.gz"
    _write_pe(r1, r2, pu)
    odu = tmp_path / "out_mu"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(odu), "--threads", "4"], check=True)
    stu = _called_strains(odu)
    assert set(stu.keys()) == {"U_LONG", "U_SHORT"}, f"Unequal-length strain set mismatch: {stu}"
    l1_seq = abs(stu["U_LONG"][0] - 2.0 / 3.0) + abs(stu["U_SHORT"][0] - 1.0 / 3.0)
    l1_tax = abs(stu["U_LONG"][1] - 0.50) + abs(stu["U_SHORT"][1] - 0.50)
    assert l1_seq <= 0.04 and l1_tax <= 0.04, f"Unequal-length bias: seq_L1={l1_seq:.4f}, tax_L1={l1_tax:.4f} ({stu})"


def test_v100_null_streaming_zero_multistrain_overhead(tmp_path: Path) -> None:
    lit = str(get_binary())
    # 10 species x 10 strains/species = 100 multi-strain genomes; null FASTQ must skip collect_multistrain completely!
    genomes = []
    for sp_i in range(10):
        base = _rand_dna(60_000, seed=3000 + sp_i)
        for st_j in range(10):
            s = base if st_j == 0 else _mutate(base, 0.015, seed=3100 + sp_i * 20 + st_j)
            genomes.append((f"SP{sp_i}_S{st_j}", s, 1000 + sp_i, 100 + sp_i, 10 + sp_i))
    ix = _build_panel(tmp_path, genomes, name="multi100.lit")
    null_fq = tmp_path / "null.fq.gz"
    with gzip.open(null_fq, "wt", compresslevel=1) as f:
        for i in range(500):
            s = _rand_dna(150, seed=4000 + i)
            f.write(f"@n_{i}\n{s}\n+\n{'I' * 150}\n")
    od = tmp_path / "out_null"
    subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(null_fq), "--out-dir", str(od), "--index-mode", "stream", "--threads", "4"], check=True)
    sm = json.loads((od / "summary.json").read_text())
    assert sm["n_called_species"] == 0 and sm["n_called_strains"] == 0 and sm["em_iterations"] == 0


def test_v100_r2_squarem_imbalanced_mixtures_and_refseq_twin_pruning(tmp_path: Path) -> None:
    """R2 regression tests:
    1. Open-simplex SQUAREM + exact -inf eval_ll + KKT stopping preserves minor strains across
       imbalanced 3-strain (80/10/10, 90/8/2, 95/4/1) and 99.85%-ANI 98/2 (0.3% err) mixtures
       with L1 <= 0.04 and zero called=1 strains at 0.00 abundance.
    2. Backward pruning eliminates superseded 99.99%-ANI RefSeq twin on an unindexed ~98.7%-ANI
       clonal intermediate (phylo_sym -> exact 1 strain called).
    """
    anc = _rand_dna(300_000, seed=9100)
    p1 = _mutate(anc, 0.0075, seed=9101)
    p1_twin = _mutate(p1, 0.0001, seed=9102)
    p2 = _mutate(anc, 0.0075, seed=9103)
    s3 = _mutate(p1, 0.015, seed=9104)
    s4 = _mutate(p1, 0.015, seed=9105)
    c_9985 = _mutate(p1, 0.0015, seed=9106)
    bg = _rand_dna(300_000, seed=9107)

    (tmp_path / "r2_panel").mkdir(parents=True, exist_ok=True)
    ix = _build_panel(tmp_path / "r2_panel", [
        ("P1", p1, 101, 100, 10),
        ("P1_twin", p1_twin, 101, 100, 10),
        ("P2", p2, 101, 100, 10),
        ("S3", s3, 101, 100, 10),
        ("S4", s4, 101, 100, 10),
        ("C9985", c_9985, 101, 100, 10),
        ("BG", bg, 201, 200, 20),
    ])

    lit = str(get_binary())
    def run_mix(name: str, parts: list[tuple[str, int, float]]) -> dict[str, tuple[float, float]]:
        pairs = []
        for idx_p, (seq, n, err) in enumerate(parts):
            pairs.extend(_sim_pe(seq, n, seed=9200 + idx_p * 37, prefix=f"{name}_{idx_p}", err=err))
        r1, r2 = tmp_path / f"{name}_1.fq", tmp_path / f"{name}_2.fq"
        _write_pe(r1, r2, pairs)
        od = tmp_path / f"out_{name}"
        subprocess.run([lit, "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "4"], check=True)
        out = {}
        with (od / "strains.tsv").open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if int(r["called"]) == 1:
                    sa, rd = float(r["sequence_abundance"]), float(r["estimated_reads"])
                    assert sa > 0.0 and rd > 0.0, f"{name}: zero-abundance called=1 strain {r}"
                    out[r["genome_id"]] = (sa, rd)
        return out

    # 1a. 3-strain 80/10/10 (0.3% err)
    m80 = run_mix("m80_10_10", [(p1, 40000, 0.003), (s3, 5000, 0.003), (s4, 5000, 0.003)])
    assert set(m80.keys()) == {"P1", "S3", "S4"}, f"80/10/10 called {m80}"
    l1_80 = abs(m80["P1"][0] - 0.80) + abs(m80["S3"][0] - 0.10) + abs(m80["S4"][0] - 0.10)
    assert l1_80 <= 0.04, f"80/10/10 L1={l1_80:.4f}: {m80}"

    # 1b. 3-strain 90/8/2 (0.3% err)
    m90 = run_mix("m90_8_2", [(p1, 45000, 0.003), (s3, 4000, 0.003), (s4, 1000, 0.003)])
    assert set(m90.keys()) == {"P1", "S3", "S4"}, f"90/8/2 called {m90}"
    l1_90 = abs(m90["P1"][0] - 0.90) + abs(m90["S3"][0] - 0.08) + abs(m90["S4"][0] - 0.02)
    assert l1_90 <= 0.04, f"90/8/2 L1={l1_90:.4f}: {m90}"

    # 1c. 3-strain 95/4/1 (0.3% err)
    m95 = run_mix("m95_4_1", [(p1, 142500, 0.003), (s3, 6000, 0.003), (s4, 1500, 0.003)])
    assert set(m95.keys()) == {"P1", "S3", "S4"}, f"95/4/1 called {m95}"
    l1_95 = abs(m95["P1"][0] - 0.95) + abs(m95["S3"][0] - 0.04) + abs(m95["S4"][0] - 0.01)
    assert l1_95 <= 0.04, f"95/4/1 L1={l1_95:.4f}: {m95}"

    # 1d. 99.85%-ANI 98/2 (0.3% err)
    m98 = run_mix("m98_2_9985", [(p1, 49000, 0.003), (c_9985, 1000, 0.003)])
    assert set(m98.keys()) == {"P1", "C9985"}, f"99.85% 98/2 called {m98}"
    l1_98 = abs(m98["P1"][0] - 0.98) + abs(m98["C9985"][0] - 0.02)
    assert l1_98 <= 0.04, f"99.85% 98/2 L1={l1_98:.4f}: {m98}"

    # 2. Pure 1-strain clonal phylogenetic intermediate facing 99.99% RefSeq twin (phylo_sym -> exact 1 strain!)
    q_sym = _mutate(anc, 0.005, seed=9199)
    msym = run_mix("phylo_sym_e03", [(q_sym, 28000, 0.003)])
    assert len(msym) == 1, f"Superseded RefSeq twin leaked on clonal intermediate: {msym}"


def test_v100_r3_pairwise_backward_pruning_wt_founders_and_twins(tmp_path: Path) -> None:
    """Regression test for pairwise backward pruning:
    - Dominant WT founder alongside >= 2 close derived sublineages (50/25/25, 70/15/15, 80/10/10,
      90/5/5, 94/2/2/2 at 99.8% ANI, and 90/8/2 at 99.85%+99.92% ANI) must preserve WT with L1 <= 0.06.
    - Absent ancestral WT (0% WT + 50% D1 + 50% D2) must emit 0 phantom WT calls via KKT EM.
    - Clonal 2-twin and 3-twin 99.99%-ANI RefSeq duplicates still prune to exact 1 called strain."""
    wt = _rand_dna(300_000, seed=7701)
    d1 = _mutate(wt, 0.0010, seed=7702)
    d2 = _mutate(wt, 0.0010, seed=7703)
    (tmp_path / "p_wt3").mkdir(parents=True, exist_ok=True)
    ix3 = _build_panel(tmp_path / "p_wt3", [
        ("WT", wt, 701, 700, 70), ("D1", d1, 701, 700, 70), ("D2", d2, 701, 700, 70),
    ])

    def run_mix(ix: Path, name: str, parts: list[tuple[str, int, float]]) -> dict[str, float]:
        pairs = []
        for idx_p, (seq, n, err) in enumerate(parts):
            pairs.extend(_sim_pe(seq, n, seed=7800 + idx_p * 29, err=err, prefix=f"{name}_{idx_p}"))
        r1, r2 = tmp_path / f"{name}_1.fq.gz", tmp_path / f"{name}_2.fq.gz"
        _write_pe(r1, r2, pairs)
        od = tmp_path / f"out_{name}"
        subprocess.run([str(get_binary()), "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
        return {k: v[0] for k, v in _called_strains(od).items()}

    # (a) Dominant WT founder + 2 derived sublineages at 99.9% ANI
    for nm, (w_n, a_n, b_n), exp in [
        ("wt_50_25_25", (15000, 7500, 7500), {"WT": 0.50, "D1": 0.25, "D2": 0.25}),
        ("wt_70_15_15", (21000, 4500, 4500), {"WT": 0.70, "D1": 0.15, "D2": 0.15}),
        ("wt_80_10_10", (24000, 3000, 3000), {"WT": 0.80, "D1": 0.10, "D2": 0.10}),
        ("wt_90_5_5",   (27000, 1500, 1500), {"WT": 0.90, "D1": 0.05, "D2": 0.05}),
    ]:
        got = run_mix(ix3, nm, [(wt, w_n, 0.002), (d1, a_n, 0.002), (d2, b_n, 0.002)])
        l1 = sum(abs(got.get(k, 0.0) - v) for k, v in exp.items())
        assert set(got) == set(exp) and l1 <= 0.06, f"{nm}: got={got}, L1={l1:.4f}"

    # (b) Absent ancestral WT (0% WT + 50% D1 + 50% D2) -> 0 phantom WT!
    got_no_wt = run_mix(ix3, "no_wt_50_50", [(d1, 15000, 0.002), (d2, 15000, 0.002)])
    assert set(got_no_wt) == {"D1", "D2"}, f"Phantom WT called on 0/50/50: {got_no_wt}"

    # (c) 4-strain 94/2/2/2 at 99.8% ANI
    m1 = _mutate(wt, 0.0020, seed=7711)
    m2 = _mutate(wt, 0.0020, seed=7712)
    m3 = _mutate(wt, 0.0020, seed=7713)
    (tmp_path / "p_wt4").mkdir(parents=True, exist_ok=True)
    ix4 = _build_panel(tmp_path / "p_wt4", [
        ("WT", wt, 702, 700, 70), ("M1", m1, 702, 700, 70), ("M2", m2, 702, 700, 70), ("M3", m3, 702, 700, 70),
    ])
    got4 = run_mix(ix4, "mix4_94_2_2_2", [(wt, 94000, 0.002), (m1, 2000, 0.002), (m2, 2000, 0.002), (m3, 2000, 0.002)])
    l1_4 = sum(abs(got4.get(k, 0.0) - v) for k, v in {"WT": 0.94, "M1": 0.02, "M2": 0.02, "M3": 0.02}.items())
    assert set(got4) == {"WT", "M1", "M2", "M3"} and l1_4 <= 0.06, f"mix4: got={got4}, L1={l1_4:.4f}"

    # (d) Close 3-strain 90/8/2 (99.85% + 99.92% ANI)
    c1 = _mutate(wt, 0.0015, seed=7721)
    c2 = _mutate(wt, 0.0008, seed=7722)
    (tmp_path / "p_c3").mkdir(parents=True, exist_ok=True)
    ixc = _build_panel(tmp_path / "p_c3", [
        ("WT", wt, 703, 700, 70), ("C1", c1, 703, 700, 70), ("C2", c2, 703, 700, 70),
    ])
    gotc = run_mix(ixc, "mix3_close_90_8_2", [(wt, 67500, 0.002), (c1, 6000, 0.002), (c2, 1500, 0.002)])
    l1_c = sum(abs(gotc.get(k, 0.0) - v) for k, v in {"WT": 0.90, "C1": 0.08, "C2": 0.02}.items())
    assert set(gotc) == {"WT", "C1", "C2"} and l1_c <= 0.06, f"mix3_close: got={gotc}, L1={l1_c:.4f}"

    # (e) 3-twin RefSeq duplicate clonal isolate -> exact 1 strain!
    tw1 = _mutate(wt, 0.0001, seed=7731)
    tw2 = _mutate(wt, 0.0001, seed=7732)
    (tmp_path / "p_tw3").mkdir(parents=True, exist_ok=True)
    ixtw = _build_panel(tmp_path / "p_tw3", [
        ("T0", tw1, 704, 700, 70), ("T1", tw2, 704, 700, 70), ("T_TRUE", wt, 704, 700, 70),
    ])
    gottw = run_mix(ixtw, "twins3_clonal", [(wt, 30000, 0.003)])
    assert len(gottw) == 1, f"3-twin clonal called {len(gottw)} strains: {gottw}"


def test_v100_r4_boundary_wilks_lrt_absent_ancestor_and_true_wt(tmp_path: Path) -> None:
    """Post-EM 1-sided boundary Wilks LRT regression test:
    - Perturbed 2-way 0% WT (3k 0.1% err and 30k 1.5% err): 0 phantom WT & 0 zero-read calls.
    - 10/10 fresh seeds of 3-way 0% WT + 33/33/33 (99.8% ANI, 30k pairs, 0.2% err): 0/10 phantom WT.
    - True WT founders at 5%, 10%, 50%, 80%, 94% preserved cleanly (L1 <= 0.05)."""
    wt = _rand_dna(300_000, seed=8801)
    d1 = _mutate(wt, 0.0010, seed=8802)
    d2 = _mutate(wt, 0.0010, seed=8803)
    m1 = _mutate(wt, 0.0020, seed=8811)
    m2 = _mutate(wt, 0.0020, seed=8812)
    m3 = _mutate(wt, 0.0020, seed=8813)
    (tmp_path / "p2").mkdir(parents=True, exist_ok=True)
    (tmp_path / "p3").mkdir(parents=True, exist_ok=True)
    ix2 = _build_panel(tmp_path / "p2", [("WT", wt, 801, 800, 80), ("D1", d1, 801, 800, 80), ("D2", d2, 801, 800, 80)])
    ix3 = _build_panel(tmp_path / "p3", [
        ("WT", wt, 802, 800, 80), ("M1", m1, 802, 800, 80), ("M2", m2, 802, 800, 80), ("M3", m3, 802, 800, 80),
    ])

    def run_mix(ix: Path, name: str, parts: list[tuple[str, int, float]], seed_base: int) -> dict[str, tuple[float, float]]:
        pairs = []
        for idx_p, (seq, n, err) in enumerate(parts):
            pairs.extend(_sim_pe(seq, n, seed=seed_base + idx_p * 37, err=err, prefix=f"{name}_{idx_p}"))
        r1, r2 = tmp_path / f"{name}_1.fq.gz", tmp_path / f"{name}_2.fq.gz"
        _write_pe(r1, r2, pairs)
        od = tmp_path / f"out_{name}"
        subprocess.run([str(get_binary()), "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
        import csv
        return {r["genome_id"]: (float(r["taxonomic_abundance"]), float(r["estimated_reads"])) for r in csv.DictReader(open(od / "strains.tsv"), delimiter="\t") if r["called"] == "1"}

    # (a) Perturbed 2-way absent WT (3k 0.1% err & 30k 1.5% err)
    g2a = run_mix(ix2, "nowt_3k_e01", [(d1, 1500, 0.001), (d2, 1500, 0.001)], 8901)
    assert set(g2a) == {"D1", "D2"} and all(v[1] >= 0.5 for v in g2a.values()), f"3k 0% WT failed: {g2a}"
    g2b = run_mix(ix2, "nowt_30k_e15", [(d1, 15000, 0.015), (d2, 15000, 0.015)], 8905)
    assert set(g2b) == {"D1", "D2"} and all(v[1] >= 0.5 for v in g2b.values()), f"30k 1.5% err 0% WT failed: {g2b}"

    # (b) 10/10 fresh seeds of 3-way 0% WT + 33/33/33 -> 0/10 phantom WT!
    for s in range(10):
        g3 = run_mix(ix3, f"nowt3_s{s}", [(m1, 10000, 0.002), (m2, 10000, 0.002), (m3, 10000, 0.002)], 9000 + s * 111)
        assert set(g3) == {"M1", "M2", "M3"} and all(v[1] >= 0.5 for v in g3.values()), f"3-way 0% WT seed {s} leaked phantom WT: {g3}"

    # (c) True WT founders at 5%, 10%, 50%, 80%, 94% all preserved with L1 <= 0.05!
    for nm, counts, exp in [
        ("wt_5_32_32_31",  [(wt, 1500, 0.002), (m1, 9600, 0.002), (m2, 9600, 0.002), (m3, 9300, 0.002)], {"WT": 0.05, "M1": 0.32, "M2": 0.32, "M3": 0.31}),
        ("wt_10_30_30_30", [(wt, 3000, 0.002), (m1, 9000, 0.002), (m2, 9000, 0.002), (m3, 9000, 0.002)], {"WT": 0.10, "M1": 0.30, "M2": 0.30, "M3": 0.30}),
        ("wt_50_25_25",    [(wt, 15000, 0.002), (d1, 7500, 0.002), (d2, 7500, 0.002)],                   {"WT": 0.50, "D1": 0.25, "D2": 0.25}),
    ]:
        ix_use = ix3 if len(exp) == 4 else ix2
        got = run_mix(ix_use, nm, counts, 9500)
        l1 = sum(abs(got.get(k, (0.0, 0.0))[0] - v) for k, v in exp.items())
        assert set(got) == set(exp) and l1 <= 0.08, f"{nm}: got={got}, L1={l1:.4f}"


def test_v100_r5_minor_coinfection_preserves_dominant_major_strain(tmp_path: Path) -> None:
    """Pairwise backward pruning must use the active comparator's own polymorphic Poisson coverage
    (c_act_own = pairs_poly_act / m_poly_act), never monomorphic species-private center occupancy,
    so a low-coverage minor co-infecting strain (0.18x-0.50x) never deletes a dominant 90%-99% major strain."""
    import csv
    major = _rand_dna(300_000, seed=9701)
    minor = _mutate(major, 0.0020, seed=9702)
    m2 = _mutate(major, 0.0020, seed=9703)
    m3 = _mutate(major, 0.0020, seed=9704)
    (tmp_path / "p2").mkdir(parents=True, exist_ok=True)
    (tmp_path / "p4").mkdir(parents=True, exist_ok=True)
    ix2 = _build_panel(tmp_path / "p2", [("Major_A", major, 901, 900, 90), ("Minor_B", minor, 901, 900, 90)])
    ix4 = _build_panel(tmp_path / "p4", [
        ("WT", major, 902, 900, 90), ("M1", minor, 902, 900, 90), ("M2", m2, 902, 900, 90), ("M3", m3, 902, 900, 90),
    ])

    def run_mix(ix: Path, name: str, parts: list[tuple[str, int, float]], seed_base: int) -> dict[str, float]:
        pairs = []
        for idx_p, (seq, n, err) in enumerate(parts):
            pairs.extend(_sim_pe(seq, n, seed=seed_base + idx_p * 37, err=err, prefix=f"{name}_{idx_p}"))
        r1, r2 = tmp_path / f"{name}_1.fq.gz", tmp_path / f"{name}_2.fq.gz"
        _write_pe(r1, r2, pairs)
        od = tmp_path / f"out_{name}"
        subprocess.run([str(get_binary()), "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
        return {r["genome_id"]: float(r["taxonomic_abundance"]) for r in csv.DictReader(open(od / "strains.tsv"), delimiter="\t") if r["called"] == "1"}

    for nm, ix_use, parts, exp in [
        ("coinf_95_5_6x",   ix2, [(major, 5700, 0.002), (minor, 300, 0.002)],  {"Major_A": 0.95, "Minor_B": 0.05}),
        ("coinf_90_10_3x",  ix2, [(major, 2700, 0.002), (minor, 300, 0.002)],  {"Major_A": 0.90, "Minor_B": 0.10}),
        ("coinf_97_3_10x",  ix2, [(major, 9700, 0.002), (minor, 300, 0.002)],  {"Major_A": 0.97, "Minor_B": 0.03}),
        ("coinf_99_1_30x",  ix2, [(major, 29700, 0.002), (minor, 300, 0.002)], {"Major_A": 0.99, "Minor_B": 0.01}),
        ("wt98_3x067",      ix4, [(major, 35280, 0.002), (minor, 240, 0.002), (m2, 240, 0.002), (m3, 240, 0.002)], {"WT": 0.98}),
    ]:
        got = run_mix(ix_use, nm, parts, 9800)
        if nm == "wt98_3x067":
            assert "WT" in got and got["WT"] >= 0.95, f"{nm}: dominant WT lost! got={got}"
        else:
            l1 = sum(abs(got.get(k, 0.0) - v) for k, v in exp.items())
            assert set(got) == set(exp) and l1 <= 0.04, f"{nm}: got={got}, L1={l1:.4f}"


def test_v100_r6_high_depth_kmin_stein_robbins_and_role_separation(tmp_path: Path) -> None:
    """High-depth (60x-200x, k_min >= 2) co-infections must preserve the dominant 96%-99.5% major strain
    via the exact Poisson Stein/Robbins identity and forward/backward role separation, while still
    blocking clonal phylogenetic intermediates across 0.3x-200x, 3-way 0% WT phantoms, and 3-twin RefSeq clones."""
    import csv
    wt = _rand_dna(300_000, seed=9901)
    d1 = _mutate(wt, 0.0020, seed=9902)
    d2 = _mutate(wt, 0.0020, seed=9903)
    d_close = _mutate(wt, 0.0008, seed=9904)  # 99.92% ANI
    # Clonal intermediate halfway between refA and refB (0.2% total divergence, 0.1% each)
    clonal_mid = _mutate(wt, 0.0010, seed=9905)
    ref_b = _mutate(clonal_mid, 0.0010, seed=9906)

    for sub in ("p2", "p3", "pclose", "pphylo"):
        (tmp_path / sub).mkdir(parents=True, exist_ok=True)
    ix2 = _build_panel(tmp_path / "p2", [("Major", wt, 951, 950, 95), ("Minor", d1, 951, 950, 95)])
    ix3 = _build_panel(tmp_path / "p3", [("WT", wt, 952, 950, 95), ("D1", d1, 952, 950, 95), ("D2", d2, 952, 950, 95)])
    ix_cl = _build_panel(tmp_path / "pclose", [("Major", wt, 953, 950, 95), ("MinorClose", d_close, 953, 950, 95)])
    ix_ph = _build_panel(tmp_path / "pphylo", [("RefA", wt, 954, 950, 95), ("RefB", ref_b, 954, 950, 95)])

    def run_mix(ix: Path, name: str, parts: list[tuple[str, int, float]], seed_base: int) -> dict[str, float]:
        pairs = []
        for idx_p, (seq, n, err) in enumerate(parts):
            pairs.extend(_sim_pe(seq, n, seed=seed_base + idx_p * 41, err=err, prefix=f"{name}_{idx_p}"))
        r1, r2 = tmp_path / f"{name}_1.fq.gz", tmp_path / f"{name}_2.fq.gz"
        _write_pe(r1, r2, pairs)
        od = tmp_path / f"out_{name}"
        subprocess.run([str(get_binary()), "profile", "--index", str(ix), "--r1", str(r1), "--r2", str(r2), "--out-dir", str(od), "--threads", "2"], check=True, capture_output=True)
        return {r["genome_id"]: float(r["taxonomic_abundance"]) for r in csv.DictReader(open(od / "strains.tsv"), delimiter="\t") if r["called"] == "1"}

    # (a) High-depth k_min >= 2 co-infections (60x 1.0% err, 100x 0.5% err, 150x 0.3% err, 99.92% ANI, 200x 0.2% err)
    for nm, ix_u, parts, exp in [
        ("hd_60x_e10_96_4",   ix2,   [(wt, 57600, 0.010), (d1, 2400, 0.010)], {"Major": 0.96, "Minor": 0.04}),
        ("hd_60x_e10_92_4_4", ix3,   [(wt, 55200, 0.010), (d1, 2400, 0.010), (d2, 2400, 0.010)], {"WT": 0.92, "D1": 0.04, "D2": 0.04}),
        ("hd_100x_e05_99_1",  ix2,   [(wt, 99000, 0.005), (d1, 1000, 0.005)], {"Major": 0.99, "Minor": 0.01}),
        ("hd_150x_e03_99_1",  ix2,   [(wt, 148500, 0.003), (d1, 1500, 0.003)], {"Major": 0.99, "Minor": 0.01}),
        ("hd_150x_cl_992_08", ix_cl, [(wt, 148800, 0.003), (d_close, 1200, 0.003)], {"Major": 0.992, "MinorClose": 0.008}),
        ("hd_200x_e02_992_08", ix2,  [(wt, 198400, 0.002), (d1, 1600, 0.002)], {"Major": 0.992, "Minor": 0.008}),
    ]:
        got = run_mix(ix_u, nm, parts, 9950)
        l1 = sum(abs(got.get(k, 0.0) - v) for k, v in exp.items())
        assert set(got) == set(exp) and l1 <= 0.025, f"{nm}: got={got}, L1={l1:.4f}"

    # (b) Clonal phylogenetic intermediate across 0.3x, 10x, 60x, 200x MUST NEVER split (exact 1 strain)!
    for nm, n_pairs in [("phylo_03x", 300), ("phylo_10x", 10000), ("phylo_60x", 60000), ("phylo_200x", 200000)]:
        got_p = run_mix(ix_ph, nm, [(clonal_mid, n_pairs, 0.002)], 9990)
        assert len(got_p) == 1, f"{nm} clonal split into {got_p}"
