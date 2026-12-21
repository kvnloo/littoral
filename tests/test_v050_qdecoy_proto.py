'''Unit & integration tests for opt-in Format v3 --query-side-decoys prototype.'''
from __future__ import annotations

import hashlib
import json
import os
import random
import struct
import subprocess
import sys
from pathlib import Path

import littoral

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def test_qdecoy_opt_in_default_off_and_mmap_stream_parity(tmp_path: Path):
    '''Default build keeps stored decoys; --query-side-decoys halves keys, is canonical, and gives mmap == stream.'''
    g1 = make_random_genome(120_000, seed=8101)
    g2 = make_random_genome(120_000, seed=8102)
    host = make_random_genome(150_000, seed=8103)
    amr = make_random_genome(3_000, seed=8104)
    for fn, seq in [("g1.fa", g1), ("g2.fa", g2), ("host.fa", host)]:
        (tmp_path / fn).write_text(f">{fn[:-3]}\n{seq}\n")
    (tmp_path / "amr.fa").write_text(f">AMR001|a|b|c|blaKPC\n{amr}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{tmp_path/'g1.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(g1)}\tSp alpha\n"
        f"G2\t{tmp_path/'g2.fa'}\t1002\t1002\t2002\t3002\tbacteria\t{len(g2)}\tSp beta\n"
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tother\troot\n3001\t1\tfamily\tFamA\n3002\t1\tfamily\tFamB\n"
        "2001\t3001\tgenus\tGenA\n2002\t3002\tgenus\tGenB\n"
        "1001\t2001\tspecies\tSp alpha\n1002\t2002\tspecies\tSp beta\n"
    )
    bin_p = _bin()
    idx_sd = tmp_path / "sd.lit"
    idx_qd = tmp_path / "qd.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
                    "--host", str(tmp_path / "host.fa"), "--amr", str(tmp_path / "amr.fa"), "--out", str(idx_sd), "--threads", "2"], check=True)
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
                    "--host", str(tmp_path / "host.fa"), "--amr", str(tmp_path / "amr.fa"), "--query-side-decoys", "--out", str(idx_qd), "--threads", "2"], check=True)

    # Check header flags & ~2x key reduction
    def parse_hdr(p: Path):
        raw = p.read_bytes()
        ml = struct.unpack_from("<Q", raw, 16)[0]
        ho = ((24 + ml + 7) // 8) * 8
        w = struct.unpack_from("<14I32Q", raw, ho)
        return {"flags": w[12], "n_keys": w[22], "n_ov": w[23], "off_ov": w[37], "sz": len(raw)}

    hs, hq = parse_hdr(idx_sd), parse_hdr(idx_qd)
    assert (hs["flags"] & 2) == 0, "Default build MUST NOT set QUERY_SIDE_DECOYS"
    assert (hq["flags"] & 2) == 2, "--query-side-decoys must set QUERY_SIDE_DECOYS"
    assert 1.95 <= hs["n_keys"] / max(1, hq["n_keys"]) <= 2.05, (hs["n_keys"], hq["n_keys"])

    # Profile with mmap & stream + mate-swap invariance
    r1 = sample_reads(g1, 1200, 150, seed=11) + sample_reads(host, 400, 150, seed=12) + sample_reads(amr, 150, 150, seed=13)
    r2 = sample_reads(g1, 1200, 150, seed=21) + sample_reads(host, 400, 150, seed=22) + sample_reads(amr, 150, 150, seed=23)
    fq1, fq2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    write_fq_gz(fq1, r1); write_fq_gz(fq2, r2)

    om, os_, osw = tmp_path / "qd_m", tmp_path / "qd_s", tmp_path / "qd_sw"
    subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(fq1), "--r2", str(fq2), "--out-dir", str(om), "--index-mode", "mmap", "--threads", "2"], check=True)
    subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(fq1), "--r2", str(fq2), "--out-dir", str(os_), "--index-mode", "stream", "--threads", "2"], check=True)
    subprocess.run([bin_p, "profile", "--index", str(idx_qd), "--r1", str(fq2), "--r2", str(fq1), "--out-dir", str(osw), "--index-mode", "stream", "--threads", "2"], check=True)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (om / fn).read_bytes() == (os_ / fn).read_bytes(), f"qdecoy mmap != stream on {fn}"
        assert (om / fn).read_bytes() == (osw / fn).read_bytes(), f"qdecoy mate-swap mismatch on {fn}"
    sm_q = json.loads((om / "summary.json").read_text())
    assert sm_q["index_query_side_decoys"] is True and sm_q["n_called_species"] == 1

    # Bit-flip inside has_rev_target bitset must be refused in BOTH mmap and stream (0 outputs left!)
    off_rm = ((hq["off_ov"] + hq["n_ov"] * 8 + 7) // 8) * 8
    raw_q = bytearray(idx_qd.read_bytes())
    raw_q[off_rm] ^= 1
    dmg = tmp_path / "qd_dmg_rm.lit"
    dmg.write_bytes(raw_q)
    empty_fq = tmp_path / "empty.fq"; empty_fq.write_text("")
    for mode in ("mmap", "stream"):
        od = tmp_path / f"dmg_{mode}"; od.mkdir()
        r = subprocess.run([bin_p, "profile", "--index", str(dmg), "--r1", str(empty_fq), "--out-dir", str(od), "--index-mode", mode], capture_output=True)
        assert r.returncode == 2 and list(od.iterdir()) == []

    # Canonical build SHA-256 byte-identity under shuffle + RC
    rc = str.maketrans("ACGTacgt", "TGCAtgca")
    (tmp_path / "g1_rc.fa").write_text(f">x1\n{g1.translate(rc)[::-1]}\n")
    (tmp_path / "g2_rc.fa").write_text(f">x2\n{g2.translate(rc)[::-1]}\n")
    (tmp_path / "m_sh.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G2\t{tmp_path/'g2_rc.fa'}\t1002\t1002\t2002\t3002\tbacteria\t{len(g2)}\tSp beta\n"
        f"G1\t{tmp_path/'g1_rc.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(g1)}\tSp alpha\n"
    )
    idx_qd2 = tmp_path / "qd2.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m_sh.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
                    "--host", str(tmp_path / "host.fa"), "--amr", str(tmp_path / "amr.fa"), "--query-side-decoys", "--out", str(idx_qd2), "--threads", "4"], check=True)
    assert hashlib.sha256(idx_qd.read_bytes()).hexdigest() == hashlib.sha256(idx_qd2.read_bytes()).hexdigest()


def test_qdecoy_palindrome_zero_inflation_and_host_symmetry(tmp_path: Path):
    '''150-bp textual palindrome (pal == rev(pal)) produces 0 decoy hits under --query-side-decoys.'''
    rng = random.Random(9090)
    half = "".join(rng.choice("ACGT") for _ in range(75))
    pal = half + half[::-1]
    assert pal == pal[::-1]
    g_base = make_random_genome(60_000, seed=9091)
    # Plant the 150-bp textual palindrome inside g_base
    g_pal = g_base[:20_000] + pal + g_base[20_150:]
    (tmp_path / "g.fa").write_text(f">g\n{g_pal}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{tmp_path/'g.fa'}\t101\t101\t10\t1\tbacteria\t{len(g_pal)}\tPalBug\n"
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tG1\n101\t10\tspecies\tPalBug\n"
    )
    bin_p = _bin()
    idx_sd = tmp_path / "pal_sd.lit"
    idx_qd = tmp_path / "pal_qd.lit"
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--out", str(idx_sd)], check=True)
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"), "--query-side-decoys", "--out", str(idx_qd)], check=True)

    # Feed 200 copies of the 150-bp textual palindrome read (exact target sequence, non-low-complexity!)
    fq = tmp_path / "pal.fq"
    fq.write_text("".join(f"@p{i}\n{pal}\n+\n{'I'*150}\n" for i in range(200)))
    for tag, ix in [("sd", idx_sd), ("qd_mmap", idx_qd), ("qd_stream", idx_qd)]:
        mode = "stream" if tag == "qd_stream" else "mmap"
        od = tmp_path / f"o_{tag}"
        subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(od), "--index-mode", mode], check=True)
        sm = json.loads((od / "summary.json").read_text())
        assert sm["decoy_uniq_fragments"] == 0.0, f"{tag} had spurious palindrome decoy hits: {sm}"
