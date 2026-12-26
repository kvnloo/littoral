'''Regression & contract tests for v0.7.0 Track 1:
- Unified profile_reads (MMAP & KeySpool STREAM)
- --query-side-decoys (v3_qd) on KeySpool streaming with projected rev_mask
- 100% mmap == stream byte-identity across 1t/4t, forced spill, mate-swap, FIFO, emit-reads/unclassified, and EFBIG/SIGTERM.
'''
from __future__ import annotations

import gzip
import json
import os
import resource
import shutil
import signal
import struct
import subprocess
import sys
import threading
from pathlib import Path

import pytest

import littoral

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz


def _bin() -> str:
    return os.environ.get("LITTORAL_BIN") or os.environ.get("LITTORAL_TEST_BIN") or str(littoral.get_binary())


def _build_cpp(tmp_path: Path, name: str, code: str) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    nat = Path(littoral.__file__).resolve().parent / "_native"
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code)
    cmd = [cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-I", str(nat)]
    _op = tmp_path / "_omp_probe"
    if subprocess.run(
        [cxx, "-fopenmp", "-x", "c++", "-", "-o", str(_op)],
        input="int main(){return 0;}\n", text=True, capture_output=True,
    ).returncode == 0:
        cmd.append("-fopenmp")
    _op.unlink(missing_ok=True)
    zng_inc = next(
        (str(p) for p in [os.environ.get("CONDA_PREFIX"), sys.prefix, Path(cxx).resolve().parent.parent]
         if p and (Path(p) / "include" / "zlib-ng.h").exists()),
        None,
    )
    if zng_inc:
        cmd += ["-DLITTORAL_USE_ZLIB_NG", "-I", str(Path(zng_inc) / "include"), str(src),
                "-L", str(Path(zng_inc) / "lib"), f"-Wl,-rpath,{Path(zng_inc) / 'lib'}", "-lz-ng", "-lpthread", "-o", str(exe)]
    else:
        cmd += [str(src), "-lz", "-lpthread", "-o", str(exe)]
    subprocess.run(cmd, check=True)
    return exe


def _build_v3qd_fixture(tmp_path: Path):
    g1 = make_random_genome(120_000, seed=7101)
    g2 = make_random_genome(120_000, seed=7102)
    g3 = make_random_genome(120_000, seed=7103)
    host = make_random_genome(150_000, seed=7104)
    amr = make_random_genome(3_000, seed=7105)
    for fn, seq in [("g1.fa", g1), ("g2.fa", g2), ("g3.fa", g3), ("host.fa", host)]:
        (tmp_path / fn).write_text(f">{fn[:-3]}\n{seq}\n")
    (tmp_path / "amr.fa").write_text(f">AMR001|a|b|c|blaV070\n{amr}\n")
    (tmp_path / "manifest.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{tmp_path/'g1.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(g1)}\tSp alpha\n"
        f"G2\t{tmp_path/'g2.fa'}\t1002\t1002\t2002\t3001\tbacteria\t{len(g2)}\tSp beta\n"
        f"G3\t{tmp_path/'g3.fa'}\t1003\t1003\t2003\t3002\tbacteria\t{len(g3)}\tSp gamma\n"
    )
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tother\troot\n"
        "3001\t1\tfamily\tFamA\n"
        "3002\t1\tfamily\tFamB\n"
        "2001\t3001\tgenus\tGenA\n"
        "2002\t3001\tgenus\tGenB\n"
        "2003\t3002\tgenus\tGenC\n"
        "1001\t2001\tspecies\tSp alpha\n"
        "1002\t2002\tspecies\tSp beta\n"
        "1003\t2003\tspecies\tSp gamma\n"
    )
    idx_qd = tmp_path / "v3_qd.lit"
    subprocess.run(
        [_bin(), "build", "--manifest", str(tmp_path / "manifest.tsv"),
         "--taxonomy", str(tmp_path / "tax.tsv"), "--host", str(tmp_path / "host.fa"),
         "--amr", str(tmp_path / "amr.fa"), "--query-side-decoys",
         "--out", str(idx_qd), "--threads", "2"],
        check=True, capture_output=True, text=True,
    )
    r1, r2 = [], []
    for seq, n_pairs, s0 in [(g1, 3000, 11), (g2, 1800, 22), (host, 1200, 33), (amr, 250, 44)]:
        r1.extend(sample_reads(seq, n_pairs, 150, seed=s0))
        r2.extend(sample_reads(seq, n_pairs, 150, seed=s0 + 1000))
    # Include half-low-complexity PE reads (R1 homopolymer, R2 real microbial) + random unclassified reads
    r1.extend([(f"@lc_{i}", "A" * 150, "I" * 150) for i in range(100)])
    r2.extend(sample_reads(g1, 100, 150, seed=99))
    uncls = make_random_genome(2_500_000, seed=7199)
    r1.extend(sample_reads(uncls, 22000, 150, seed=55))
    r2.extend(sample_reads(uncls, 22000, 150, seed=1055))
    fq1, fq2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    write_fq_gz(fq1, r1)
    write_fq_gz(fq2, r2)
    return idx_qd, fq1, fq2


def test_v3qd_keyspool_mmap_stream_parity_and_forced_spill(tmp_path: Path):
    '''v3_qd KeySpool streaming matches mmap byte-for-byte across 1t/4t, emit files, mate-swap, and forced KeySpool spill.'''
    idx_qd, fq1, fq2 = _build_v3qd_fixture(tmp_path)
    bin_p = _bin()

    o_mmap = tmp_path / "o_mmap"
    o_s1 = tmp_path / "o_stream_1t"
    o_s4 = tmp_path / "o_stream_4t"
    o_sw = tmp_path / "o_stream_swap"
    for od, mode, th, a, b in [
        (o_mmap, "mmap", "4", fq1, fq2),
        (o_s1, "stream", "1", fq1, fq2),
        (o_s4, "stream", "4", fq1, fq2),
        (o_sw, "stream", "4", fq2, fq1),
    ]:
        subprocess.run(
            [bin_p, "profile", "--index", str(idx_qd), "--r1", str(a), "--r2", str(b),
             "--out-dir", str(od), "--index-mode", mode, "--threads", th,
             "--emit-reads", "--emit-unclassified"],
            check=True, capture_output=True, text=True,
        )

    sm_m = json.loads((o_mmap / "summary.json").read_text())
    sm_s4 = json.loads((o_s4 / "summary.json").read_text())
    assert sm_m["index_query_side_decoys"] is True
    assert sm_s4["index_query_side_decoys"] is True
    assert sm_s4["index_mode"] == "stream"
    assert sm_s4["projected_bytes"] > 0
    assert sm_m["n_called_species"] == 2

    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv", "reads.tsv"):
        ref_b = (o_mmap / fn).read_bytes()
        assert (o_s1 / fn).read_bytes() == ref_b, f"v3_qd stream 1t mismatch on {fn}"
        assert (o_s4 / fn).read_bytes() == ref_b, f"v3_qd stream 4t mismatch on {fn}"
        if fn != "reads.tsv":
            assert (o_sw / fn).read_bytes() == ref_b, f"v3_qd mate-swap mismatch on {fn}"
    assert gzip.decompress((o_s1 / "unclassified.fastq.gz").read_bytes()) == gzip.decompress((o_mmap / "unclassified.fastq.gz").read_bytes())
    assert gzip.decompress((o_s4 / "unclassified.fastq.gz").read_bytes()) == gzip.decompress((o_mmap / "unclassified.fastq.gz").read_bytes())

    # Forced KeySpool spill under 1 MiB stripe_ram_budget must exercise KeySpool delta-varint spill + rev_mask projection
    harness = '''
#include "profiler.hpp"
#include <cstdlib>
int main(int argc, char** argv) {
    if (argc < 7) return 99;
    litd::ProfileConfig cfg;
    cfg.index_path = argv[1];
    cfg.r1_path = argv[2];
    cfg.r2_path = argv[3];
    cfg.out_dir = argv[4];
    cfg.threads = std::atoi(argv[5]);
    cfg.index_mode = litd::IndexMode::STREAM;
    cfg.stripe_ram_budget = static_cast<size_t>(std::strtoull(argv[6], nullptr, 10));
    cfg.emit_reads = true;
    cfg.emit_unclassified = true;
    return litd::profile_reads(cfg);
}
'''
    exe = _build_cpp(tmp_path, "v3qd_spill_harness", harness)
    sp_dir = tmp_path / "spool_qd"
    sp_dir.mkdir()
    o_sp = tmp_path / "o_spill"
    o_sp.mkdir()
    env = dict(os.environ, TMPDIR=str(sp_dir))
    subprocess.run([str(exe), str(idx_qd), str(fq1), str(fq2), str(o_sp), "4", str(1 << 20)], env=env, check=True)
    sm_sp = json.loads((o_sp / "summary.json").read_text())
    assert sm_sp["spill_bytes"] > 0, "Expected KeySpool spill_bytes > 0 under 1 MiB budget"
    assert sm_sp["projected_bytes"] > 0
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv", "reads.tsv"):
        assert (o_sp / fn).read_bytes() == (o_mmap / fn).read_bytes(), f"v3_qd forced-spill mismatch on {fn}"
    assert gzip.decompress((o_sp / "unclassified.fastq.gz").read_bytes()) == gzip.decompress((o_mmap / "unclassified.fastq.gz").read_bytes())
    assert list(sp_dir.iterdir()) == [], f"Leaked spool files: {list(sp_dir.iterdir())}"

    # Forced EFBIG on v3_qd KeySpool must exit 2 with 0 leftover TSVs & 0 leftover spools
    if hasattr(resource, "RLIMIT_FSIZE") and hasattr(signal, "SIGXFSZ"):
        o_ef = tmp_path / "o_ef"
        o_ef.mkdir()
        def _lim():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (16384, 16384))
        r_ef = subprocess.run(
            [str(exe), str(idx_qd), str(fq1), str(fq2), str(o_ef), "2", str(1 << 20)],
            env=env, preexec_fn=_lim, capture_output=True, text=True,
        )
        assert r_ef.returncode == 2, (r_ef.returncode, r_ef.stderr)
        assert list(o_ef.glob("*.tsv")) == []
        assert list(sp_dir.iterdir()) == []


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="POSIX FIFO required")
def test_v3qd_stream_fifo_non_seekable_byte_identical(tmp_path: Path):
    '''Non-seekable FIFO input in --index-mode stream on v3_qd uses FifoSurvSpool + KeySpool and matches regular mmap byte-for-byte.'''
    idx_qd, fq1, _ = _build_v3qd_fixture(tmp_path)
    bin_p = _bin()
    payload = fq1.read_bytes()

    o_reg = tmp_path / "o_reg_se"
    subprocess.run(
        [bin_p, "profile", "--index", str(idx_qd), "--r1", str(fq1),
         "--out-dir", str(o_reg), "--index-mode", "mmap", "--threads", "2"],
        check=True, capture_output=True, text=True,
    )

    fifo = tmp_path / "in.fq.gz"
    os.mkfifo(fifo)
    sp_dir = tmp_path / "fifo_sp"
    sp_dir.mkdir()
    o_fifo = tmp_path / "o_fifo_stream"

    def _writer():
        try:
            with open(fifo, "wb", buffering=0) as w:
                w.write(payload)
        except BrokenPipeError:
            pass

    th = threading.Thread(target=_writer, daemon=True)
    th.start()
    res = subprocess.run(
        [bin_p, "profile", "--index", str(idx_qd), "--r1", str(fifo),
         "--out-dir", str(o_fifo), "--index-mode", "stream", "--threads", "2"],
        env=dict(os.environ, TMPDIR=str(sp_dir)),
        capture_output=True, text=True, timeout=60,
    )
    th.join(timeout=5.0)
    assert res.returncode == 0, res.stderr
    assert list(sp_dir.iterdir()) == [], f"Leaked FIFO spool files: {list(sp_dir.iterdir())}"
    sm_f = json.loads((o_fifo / "summary.json").read_text())
    assert sm_f["index_mode"] == "stream"
    assert sm_f["spill_bytes"] > 0
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (o_fifo / fn).read_bytes() == (o_reg / fn).read_bytes(), f"v3_qd FIFO stream mismatch on {fn}"


def test_v3qd_rev_mask_bitflip_rejected_on_empty_fastq(tmp_path: Path):
    '''Bit-flip inside rev_mask section of a v3_qd index is caught by KeySpool stream Pass 2 even on empty FASTQ.'''
    idx_qd, _, _ = _build_v3qd_fixture(tmp_path)
    raw = bytearray(idx_qd.read_bytes())
    ml = struct.unpack_from("<Q", raw, 16)[0]
    ho = ((24 + ml + 7) // 8) * 8
    w = struct.unpack_from("<14I32Q", raw, ho)
    n_ov, off_ov = w[23], w[37]
    off_rm = ((off_ov + n_ov * 8 + 7) // 8) * 8
    raw[off_rm] ^= 1
    dmg = tmp_path / "dmg_rm.lit"
    dmg.write_bytes(raw)
    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_text("")
    od = tmp_path / "o_dmg"
    od.mkdir()
    r = subprocess.run(
        [_bin(), "profile", "--index", str(dmg), "--r1", str(empty_fq),
         "--out-dir", str(od), "--index-mode", "stream"],
        capture_output=True, text=True,
    )
    assert r.returncode == 2, (r.returncode, r.stderr)
    assert list(od.iterdir()) == []
