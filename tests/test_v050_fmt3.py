'''Permanent regression & contract tests for LITTORAL FORMAT_VERSION = 3.

Covers:
1. Format v3 POD layout, 64-bit prefix, 24-bit entity_id, 47b/16b overflow, and adaptive prefix_bits.
2. 100% file-coverage checksum including [16..hdr_off) metadata JSON & alignment padding in BOTH mmap and stream modes.
3. Read-once stream boundary verification (0 second preads across all section edges via LD_PRELOAD shim on Linux).
4. Long read with syncmer position > 2^24 (17 Mb synthetic contig read) succeeding in stream & mmap with exact byte parity.
5. Per-genome pos_shift auto-widening (> 268.4 Mb virtual span) + LITTORAL_MAX_GENOME_VIRT_BP exit-2 guard.
6. Canonical v3 build SHA-256 byte-identity under shuffle + reverse complement, duplicate genome_id exit 2, capacity guards exit 2.
7. 100% backward-compatible Format v2 reader (mmap & stream) including pre-0.3.2 non-canonical warning.
'''
from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import struct
import subprocess
import sys
from pathlib import Path

import littoral

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_littoral_contract import make_random_genome, sample_reads, write_fq_gz


def _bin() -> str:
    return os.environ.get("LITTORAL_TEST_BIN", str(littoral.get_binary()))


def _native_dir() -> Path:
    return Path(littoral.__file__).resolve().parent / "_native"


def _build_cpp(tmp_path: Path, name: str, code: str, openmp: bool = False, extra_defs: list[str] | None = None) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx, "No C++20 compiler available"
    nat = _native_dir()
    src = tmp_path / f"{name}.cpp"
    exe = tmp_path / name
    src.write_text(code)
    cmd = [cxx, "-std=c++20", "-O2", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-I", str(nat)]
    if extra_defs:
        cmd.extend(extra_defs)
    if openmp:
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


def _build_mini_v3(tmp_path: Path):
    g1 = make_random_genome(120_000, seed=5101)
    g2 = make_random_genome(120_000, seed=5102)
    host = make_random_genome(150_000, seed=5103)
    amr = make_random_genome(3_000, seed=5104)
    for fn, seq in [("g1.fa", g1), ("g2.fa", g2), ("host.fa", host)]:
        (tmp_path / fn).write_text(f">{fn[:-3]}\n{seq}\n")
    (tmp_path / "amr.fa").write_text(f">AMR001|a|b|c|blaKPC\n{amr}\n")
    (tmp_path / "manifest.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{tmp_path/'g1.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(g1)}\tSp alpha\n"
        f"G2\t{tmp_path/'g2.fa'}\t1002\t1002\t2002\t3002\tbacteria\t{len(g2)}\tSp beta\n"
    )
    (tmp_path / "tax.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n"
        "1\t1\tother\troot\n3001\t1\tfamily\tFamA\n3002\t1\tfamily\tFamB\n"
        "2001\t3001\tgenus\tGenA\n2002\t3002\tgenus\tGenB\n"
        "1001\t2001\tspecies\tSp alpha\n1002\t2002\tspecies\tSp beta\n"
    )
    idx_p = tmp_path / "mini_v3.lit"
    subprocess.run(
        [_bin(), "build", "--manifest", str(tmp_path / "manifest.tsv"), "--taxonomy", str(tmp_path / "tax.tsv"),
         "--host", str(tmp_path / "host.fa"), "--amr", str(tmp_path / "amr.fa"), "--out", str(idx_p), "--threads", "2"],
        check=True, capture_output=True,
    )
    r1 = sample_reads(g1, 1500, 150, seed=11) + sample_reads(host, 500, 150, seed=12) + sample_reads(amr, 150, 150, seed=13)
    r2 = sample_reads(g1, 1500, 150, seed=21) + sample_reads(host, 500, 150, seed=22) + sample_reads(amr, 150, 150, seed=23)
    fq1, fq2 = tmp_path / "r1.fq.gz", tmp_path / "r2.fq.gz"
    write_fq_gz(fq1, r1)
    write_fq_gz(fq2, r2)
    return idx_p, fq1, fq2, g1, g2, host, amr


def test_fmt3_structs_24bit_entity_and_64bit_prefix_unit(tmp_path: Path):
    '''Verify v3 structs, 24-bit entity_id across postings/Anchor/ReadChain/BinEv, and 64-bit prefix > 2^32.'''
    code = r'''
#include "types.hpp"
#include "chainer.hpp"
#include "profiler.hpp"
#include <cassert>
#include <cstdint>
#include <vector>

int main() {
    using namespace litd;
    static_assert(sizeof(IndexHeaderDiskV2) == 264);
    static_assert(sizeof(IndexHeaderDiskV3) == 312);
    static_assert(sizeof(GenomeDiskV2) == 120);
    static_assert(sizeof(GenomeDiskV3) == 128);
    static_assert(sizeof(ChunkIndexEntryV3) == 48);
    static_assert(sizeof(pdetail::StripeQueryV3) == 20);
    static_assert(sizeof(pdetail::BinEv) == 12);
    static_assert(sizeof(pdetail::ShBinEv) == 16);

    // Adaptive prefix_bits curve: clamp(ceil(log2(max(1, n_keys)/128)), 20, 26)
    assert(adaptive_prefix_bits(0) == 20);
    assert(adaptive_prefix_bits(10000000ULL) == 20);
    assert(adaptive_prefix_bits(86179831ULL) == 20);
    assert(adaptive_prefix_bits(374131562ULL) == 22);
    assert(adaptive_prefix_bits(1000000000ULL) == 23);
    assert(adaptive_prefix_bits(3318799273ULL) == 25);
    assert(adaptive_prefix_bits(11000000000ULL) == 26);
    assert(adaptive_prefix_bits(50000000000ULL) == 26);

    // 24-bit entity_id (> 2^20) round-trip through v3 posting, Anchor::key, ReadChain::entity_key, BinEv
    const uint32_t big_eid = 0xABCDE1U; // 11,259,361 (> 1,048,575)
    const uint32_t pq = (1U << 25) - 7U;
    const uint32_t bid = 4091U;
    for (bool dec : {false, true}) {
        for (bool rev : {false, true}) {
            uint64_t p = pack_posting_v3(big_eid, dec, rev, pq, bid);
            assert((p & MULTI_BIT) == 0ULL);
            auto dp = decode_posting(3, p);
            assert(dp.entity_id == big_eid && dp.pos_q == pq && dp.bin_id == bid);
            assert((dp.is_rev != 0) == rev && (dp.is_decoy != 0) == dec);

            uint32_t ak = make_anchor_key(big_eid, dec, rev ? 1 : 0);
            assert(anchor_entity(ak) == big_eid && anchor_is_decoy(ak) == dec && anchor_orient(ak) == (rev ? 1 : 0));

            uint32_t ek = make_entity_key(big_eid, dec);
            assert(entity_key_id(ek) == big_eid && entity_key_is_decoy(ek) == dec);
        }
    }
    // Targets must sort before decoys for 24-bit entity_ids
    assert(make_anchor_key(big_eid, false, 1) < make_anchor_key(0, true, 0));
    assert(make_entity_key(big_eid, false) < make_entity_key(0, true));

    // 47-bit overflow offset (> 2^40) + 16-bit count round-trip
    const uint64_t big_off = (1ULL << 45) + 123456789ULL;
    const uint32_t big_cnt = 65000U;
    uint64_t ov = pack_overflow_v3(big_off, big_cnt);
    assert((ov & MULTI_BIT) != 0ULL);
    uint64_t goff = 0; uint32_t gcnt = 0;
    decode_overflow_hdr(3, ov, goff, gcnt);
    assert(goff == big_off && gcnt == big_cnt);

    // StripeQueryV3 with pos > 2^24 and sync_idx > 2^16 and 58-bit key (prefix_bits = 26)
    const uint64_t h = 0xFEDCBA9876543210ULL;
    const int kshift26 = 64 - (26 + 32);
    auto sq = pdetail::StripeQueryV3::pack(h, kshift26, 777U, 1U, 1U, 25000000U, 2500000U);
    assert(sq.key() == (h >> kshift26));
    assert(sq.frag_id == 777U && sq.pos == 25000000U && sq.sync_idx() == 2500000U);
    assert(sq.mate() == 1U && sq.is_rev() == 1U);

    // 64-bit prefix array validation past UINT32_MAX
    std::vector<uint64_t> p64 = {0ULL, (1ULL << 32) + 5ULL, (1ULL << 33) + 17ULL};
    assert(MappedIndex::validate_prefix_array(p64.data(), 2, (1ULL << 33) + 17ULL));
    assert(!MappedIndex::validate_prefix_array(p64.data(), 2, (1ULL << 33) + 16ULL));
    return 0;
}
'''
    exe = _build_cpp(tmp_path, "fmt3_unit", code)
    subprocess.run([str(exe)], check=True)


def test_fmt3_100pct_file_checksum_and_read_once_shim(tmp_path: Path):
    '''Every byte in [0..file_size) including [16..hdr_off) JSON & alignment padding is rejected in stream & mmap.'''
    idx_p, fq1, fq2, *_ = _build_mini_v3(tmp_path)
    raw = bytearray(idx_p.read_bytes())
    sz = len(raw)
    meta_len = struct.unpack_from("<Q", raw, 16)[0]
    hdr_off = ((24 + meta_len + 7) // 8) * 8
    fmt_ver = struct.unpack_from("<I", raw, hdr_off)[0]
    assert fmt_ver == 3
    w = struct.unpack_from("<14I32Q", raw, hdr_off)
    prefix_bits = w[10]
    assert prefix_bits == 20
    off_prefix, off_ks, off_val, off_ov, off_amr_pre = w[34], w[35], w[36], w[37], w[38]
    begin = hdr_off + 312
    end = sz - 16

    empty_fq = tmp_path / "empty.fq"
    empty_fq.write_text("")

    # Exhaustively probe [16..hdr_off) (meta_len, meta_json, ALL padding bytes) + section edges + body + tail!
    probes = sorted(set(
        [0, 15, 16, 17, 23, 24, 24 + meta_len // 2, 24 + meta_len - 1]
        + list(range(24 + meta_len, hdr_off))
        + [hdr_off, hdr_off + 40, hdr_off + 56, hdr_off + 303, hdr_off + 304, hdr_off + 311]
        + [begin, off_prefix, off_prefix + 8, off_ks, off_val, off_ov, off_amr_pre, end - 1, end, sz - 1]
    ))
    bin_p = _bin()
    for pos in probes:
        dmg = tmp_path / f"dmg_{pos}.lit"
        ba = bytearray(raw)
        ba[pos] ^= 1
        dmg.write_bytes(ba)
        for mode in ("stream", "mmap"):
            od = tmp_path / f"od_{mode}_{pos}"
            od.mkdir()
            r = subprocess.run(
                [bin_p, "profile", "--index", str(dmg), "--r1", str(empty_fq),
                 "--out-dir", str(od), "--index-mode", mode],
                capture_output=True, text=True,
            )
            assert r.returncode == 2, f"{mode} did not reject flip at offset {pos} (hdr_off={hdr_off}, meta_len={meta_len})"
            assert list(od.iterdir()) == [], f"{mode} left files for flip at {pos}: {list(od.iterdir())}"
        dmg.unlink()

    # Verify clean mmap == stream 4-TSV parity
    om, os_ = tmp_path / "clean_mmap", tmp_path / "clean_stream"
    subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(fq1), "--r2", str(fq2), "--out-dir", str(om), "--index-mode", "mmap", "--threads", "2"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(fq1), "--r2", str(fq2), "--out-dir", str(os_), "--index-mode", "stream", "--threads", "2"], check=True, capture_output=True)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (om / fn).read_bytes() == (os_ / fn).read_bytes()
    assert json.loads((om / "summary.json").read_text())["index_format_version"] == 3
    assert json.loads((os_ / "summary.json").read_text())["index_format_version"] == 3

    # On Linux, test LD_PRELOAD shim 2nd-read boundary probes at all 5 section cuts!
    if platform.system() == "Linux" and shutil.which("gcc"):
        shim_c = tmp_path / "shim.c"
        shim_so = tmp_path / "shim.so"
        shim_c.write_text(r'''
#define _GNU_SOURCE
#include <dlfcn.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdio.h>
#include <sys/types.h>
static int seen = 0;
static ssize_t (*real64)(int, void*, size_t, off_t) = 0;
static ssize_t doit(int fd, void* buf, size_t n, off_t off) {
    if (!real64) real64 = dlsym(RTLD_NEXT, "pread64");
    ssize_t r = real64(fd, buf, n, off);
    const char* t = getenv("FLIP_AT");
    const char* w = getenv("FLIP_ON");
    if (t && r > 0) {
        long long T = atoll(t);
        int which = w ? atoi(w) : 2;
        if (off <= T && T < off + r) {
            if (++seen == which) ((unsigned char*)buf)[T - off] ^= 1;
        }
    }
    return r;
}
ssize_t pread64(int fd, void* buf, size_t n, off_t off) { return doit(fd, buf, n, off); }
ssize_t pread(int fd, void* buf, size_t n, off_t off) { return doit(fd, buf, n, off); }
''')
        subprocess.run(["gcc", "-shared", "-fPIC", str(shim_c), "-ldl", "-o", str(shim_so)], check=True)
        for name, cut in [("prefix", off_prefix), ("key_suf", off_ks), ("val", off_val), ("overflow", off_ov), ("amr_tail", off_amr_pre)]:
            # 1st-read transient flip must be refused (exit 2, 0 output files)
            od1 = tmp_path / f"shim1_{name}"; od1.mkdir()
            env1 = dict(os.environ, LD_PRELOAD=str(shim_so), FLIP_AT=str(cut), FLIP_ON="1")
            r1 = subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(fq1), "--r2", str(fq2),
                                 "--out-dir", str(od1), "--index-mode", "stream", "--threads", "1"], env=env1, capture_output=True, text=True)
            assert r1.returncode == 2 and list(od1.iterdir()) == [], f"shim FLIP_ON=1 at {name} ({cut}) not rejected"
            # 2nd-read flip never triggers because ReadOnceAccounting reads every body byte ONCE!
            od2 = tmp_path / f"shim2_{name}"; od2.mkdir()
            env2 = dict(os.environ, LD_PRELOAD=str(shim_so), FLIP_AT=str(cut), FLIP_ON="2")
            r2 = subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(fq1), "--r2", str(fq2),
                                 "--out-dir", str(od2), "--index-mode", "stream", "--threads", "1"], env=env2, capture_output=True, text=True)
            assert r2.returncode == 0, f"shim FLIP_ON=2 at {name} failed: {r2.stderr}"
            for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
                assert (od2 / fn).read_bytes() == (om / fn).read_bytes()


def test_fmt3_long_read_gt_2p24_stream_and_mmap_parity(tmp_path: Path):
    '''A single 17 Mb (> 2^24 bp) contig read with syncmer pos > 16.77 Mb succeeds in v3 stream & mmap byte-identically.'''
    g1 = make_random_genome(80_000, seed=6101)
    g2 = make_random_genome(80_000, seed=6102)
    (tmp_path / "g1.fa").write_text(f">g1\n{g1}\n")
    (tmp_path / "g2.fa").write_text(f">g2\n{g2}\n")
    (tmp_path / "m.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{tmp_path/'g1.fa'}\t101\t101\t10\t1\tbacteria\t{len(g1)}\tSp1\n"
        f"G2\t{tmp_path/'g2.fa'}\t102\t102\t11\t2\tbacteria\t{len(g2)}\tSp2\n"
    )
    (tmp_path / "t.tsv").write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n2\t2\tfamily\tF2\n"
        "10\t1\tgenus\tG1\n11\t2\tgenus\tG2\n101\t10\tspecies\tSp1\n102\t11\tspecies\tSp2\n"
    )
    idx_p = tmp_path / "ix.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "m.tsv"), "--taxonomy", str(tmp_path / "t.tsv"),
                    "--out", str(idx_p), "--threads", "2"], check=True, capture_output=True)

    # Construct a 17,000,000 bp single FASTA read (> 2^24 = 16,777,216) whose final 50,000 bp come from g1
    filler_block = make_random_genome(50_000, seed=6109)
    long_seq = (filler_block * 339) + g1[:50_000]
    assert len(long_seq) == 17_000_000
    fa_long = tmp_path / "long17m.fa"
    fa_long.write_text(f">mega_read_17mb\n{long_seq}\n")

    om, os_ = tmp_path / "o_mmap", tmp_path / "o_stream"
    subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(fa_long), "--out-dir", str(om), "--index-mode", "mmap", "--threads", "2"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(idx_p), "--r1", str(fa_long), "--out-dir", str(os_), "--index-mode", "stream", "--threads", "2"], check=True, capture_output=True)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (om / fn).read_bytes() == (os_ / fn).read_bytes(), f"17 Mb read mmap != stream on {fn}"
    sm_s = json.loads((os_ / "summary.json").read_text())
    assert sm_s["n_reads_microbial"] == 1, sm_s


def test_fmt3_canonical_build_and_capacity_guards(tmp_path: Path):
    '''Format v3 build is 100% SHA-256 byte-identical under shuffle+RC and enforces duplicate & capacity guards.'''
    idx0, _, _, g1, g2, host, amr = _build_mini_v3(tmp_path)
    rc = str.maketrans("ACGTacgt", "TGCAtgca")
    (tmp_path / "g1_rc.fa").write_text(f">x1\n{g1.translate(rc)[::-1]}\n")
    (tmp_path / "g2_rc.fa").write_text(f">x2\n{g2.translate(rc)[::-1]}\n")
    (tmp_path / "host_rc.fa").write_text(f">xh\n{host.translate(rc)[::-1]}\n")
    (tmp_path / "amr_rc.fa").write_text(f">AMR001|a|b|c|blaKPC\n{amr.translate(rc)[::-1]}\n")
    (tmp_path / "manifest_shuf.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G2\t{tmp_path/'g2_rc.fa'}\t1002\t1002\t2002\t3002\tbacteria\t{len(g2)}\tSp beta\n"
        f"G1\t{tmp_path/'g1_rc.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(g1)}\tSp alpha\n"
    )
    tax_lines = (tmp_path / "tax.tsv").read_text().splitlines()
    body = tax_lines[1:][::-1]
    (tmp_path / "tax_shuf.tsv").write_text("\n".join([tax_lines[0]] + body) + "\n")

    idx1 = tmp_path / "mini_v3_shuf.lit"
    bin_p = _bin()
    subprocess.run(
        [bin_p, "build", "--manifest", str(tmp_path / "manifest_shuf.tsv"), "--taxonomy", str(tmp_path / "tax_shuf.tsv"),
         "--host", str(tmp_path / "host_rc.fa"), "--amr", str(tmp_path / "amr_rc.fa"), "--out", str(idx1), "--threads", "4"],
        check=True, capture_output=True,
    )
    assert hashlib.sha256(idx0.read_bytes()).hexdigest() == hashlib.sha256(idx1.read_bytes()).hexdigest()

    # Duplicate genome_id -> exit 2
    (tmp_path / "manifest_dup.tsv").write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"G1\t{tmp_path/'g1.fa'}\t1001\t1001\t2001\t3001\tbacteria\t{len(g1)}\tSp alpha\n"
        f"G1\t{tmp_path/'g2.fa'}\t1002\t1002\t2002\t3002\tbacteria\t{len(g2)}\tSp beta\n"
    )
    rdup = subprocess.run([bin_p, "build", "--manifest", str(tmp_path / "manifest_dup.tsv"),
                           "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(tmp_path / "dup.lit")],
                          capture_output=True, text=True)
    assert rdup.returncode == 2 and "duplicate genome_id" in rdup.stderr

    # Capacity guard (LITTORAL_MAX_GENOME_VIRT_BP) -> exit 2
    cap_exe = _build_cpp(tmp_path, "cap_vbp", '#include "main.cpp"\n', extra_defs=["-DLITTORAL_MAX_GENOME_VIRT_BP=50000ULL"])
    rcap = subprocess.run([str(cap_exe), "build", "--manifest", str(tmp_path / "manifest.tsv"),
                           "--taxonomy", str(tmp_path / "tax.tsv"), "--out", str(tmp_path / "cap.lit")],
                          capture_output=True, text=True)
    assert rcap.returncode == 2 and "pos_q limit" in rcap.stderr


def test_fmt3_backward_compat_v2_reader_and_pre032_warning(tmp_path: Path):
    '''v3 binary reads Format v2 indexes cleanly in both mmap and stream modes, preserving pre-0.3.2 warning.'''
    g1 = make_random_genome(60_000, seed=7101)
    g_file = tmp_path / "g1.fa"
    g_file.write_text(f">g1\n{g1}\n")
    reads = sample_reads(g1, 600, 150, seed=7102)
    fq = tmp_path / "r1.fq.gz"
    write_fq_gz(fq, reads)

    v2_writer = r'''
#include "types.hpp"
#include "io_util.hpp"
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <string>
#include <unistd.h>
#include <vector>

int main(int argc, char** argv) {
    using namespace litd;
    if (argc < 4) return 99;
    std::string fa_path = argv[1], out_path = argv[2];
    bool canonical = (std::string(argv[3]) == "1");
    lit::SeqReader sr; std::string err;
    if (!sr.open(fa_path, err)) return 10;
    lit::SeqRecord rec;
    if (!sr.next(rec, err)) return 11;
    std::string seq = rec.seq;

    std::vector<std::pair<uint64_t, uint64_t>> kv;
    uint32_t nb = compute_n_bins(seq.size());
    uint64_t sth = threshold_from_frac(FRAC_DENSE);
    extract_open_syncmers(seq.data(), seq.size(), [&](uint32_t pos, bool is_rev, uint64_t h) {
        if (h > sth) return;
        uint32_t bid = static_cast<uint32_t>(std::min<uint64_t>(nb - 1, (static_cast<uint64_t>(pos) * nb) / seq.size()));
        kv.push_back({h >> KEY54_SHIFT, pack_posting_v2(0, false, is_rev, pos >> POS_SHIFT, bid)});
    });
    extract_open_syncmers_reversed(seq.data(), seq.size(), [&](uint32_t pos, bool is_rev, uint64_t h) {
        if (h > sth) return;
        uint32_t bid = static_cast<uint32_t>(std::min<uint64_t>(nb - 1, (static_cast<uint64_t>(pos) * nb) / seq.size()));
        kv.push_back({h >> KEY54_SHIFT, pack_posting_v2(0, true, is_rev, pos >> POS_SHIFT, bid)});
    });
    std::sort(kv.begin(), kv.end());
    std::vector<uint32_t> prefix(PREFIX_SIZE + 1, 0), ks;
    std::vector<uint64_t> vl, ov;
    std::vector<uint32_t> sk;
    for (size_t i = 0; i < kv.size();) {
        size_t j = i + 1;
        while (j < kv.size() && kv[j].first == kv[i].first) ++j;
        std::vector<uint64_t> tp, dp;
        for (size_t u = i; u < j; ++u) {
            if (u > i && kv[u].second == kv[u - 1].second) continue;
            if (post_is_decoy_v2(kv[u].second)) dp.push_back(kv[u].second);
            else tp.push_back(kv[u].second);
        }
        const auto& src = tp.empty() ? dp : tp;
        uint32_t pre = static_cast<uint32_t>(kv[i].first >> 32);
        uint32_t suf = static_cast<uint32_t>(kv[i].first & 0xFFFFFFFFULL);
        prefix[pre + 1] += 1;
        ks.push_back(suf);
        if (src.size() == 1) vl.push_back(src[0]);
        else { vl.push_back(pack_overflow_v2(ov.size(), static_cast<uint32_t>(src.size()))); ov.insert(ov.end(), src.begin(), src.end()); }
        if (!tp.empty() && sk.size() < 4096) sk.push_back(suf);
        i = j;
    }
    for (uint32_t p = 1; p <= PREFIX_SIZE; ++p) prefix[p] += prefix[p - 1];
    std::sort(sk.begin(), sk.end()); sk.erase(std::unique(sk.begin(), sk.end()), sk.end());

    std::string spool = "G1Sp1Fam1Gen1";
    GenomeDiskV2 gd{};
    gd.genome_bp = seq.size(); gd.taxid = 101; gd.species_taxid = 101; gd.genus_taxid = 10; gd.family_taxid = 1;
    gd.sample_thresh = sth; gd.ani_sketch_thresh = UINT64_MAX; gd.sample_frac = 1.0;
    gd.species_idx = 0; gd.n_bins_total = nb; gd.n_bins_indexable = nb;
    gd.sketch_offset = 0; gd.sketch_size = static_cast<uint32_t>(sk.size());
    gd.gid_str_off = 0; gd.gid_str_len = 2; gd.name_str_off = 2; gd.name_str_len = 3;
    SpeciesDisk sd{}; sd.species_taxid = 101; sd.genus_taxid = 10; sd.family_taxid = 1; sd.rep_bp = seq.size(); sd.name_str_off = 2; sd.name_str_len = 3;
    std::vector<TaxonDisk> tx(3);
    tx[0] = {1, 1, 3, {0,0,0}, 5, 4, 0};
    tx[1] = {10, 1, 2, {0,0,0}, 9, 4, 0};
    tx[2] = {101, 10, 1, {0,0,0}, 2, 3, 0};

    std::string meta = canonical ? "{\"format_version\":2,\"canonical_contigs\":true}\n" : "{\"format_version\":2}\n";
    uint64_t cur = align_up(24ULL + meta.size(), 8ULL);
    uint64_t hdr_off = cur;
    cur += sizeof(IndexHeaderDiskV2);
    auto place = [&](uint64_t b, uint64_t a) { cur = align_up(cur, a); uint64_t o = cur; cur += b; return o; };
    IndexHeaderDiskV2 h{};
    h.format_version = 2; h.k_mer = K_MER; h.s_mer = S_MER; h.t_off = T_OFF;
    h.n_genomes = 1; h.n_species = 1; h.n_taxa = 3; h.n_amr = 0; h.has_host = 0; h.has_amr = 0;
    h.total_bp = seq.size(); h.total_decoy_bp = seq.size();
    h.str_pool_bytes = spool.size(); h.total_sketch_hashes = sk.size();
    h.n_keys = ks.size(); h.n_overflow = ov.size();
    h.off_genomes = place(sizeof(GenomeDiskV2), 8);
    h.off_species = place(sizeof(SpeciesDisk), 8);
    h.off_taxa = place(tx.size() * sizeof(TaxonDisk), 8);
    h.off_amr = place(0, 8);
    h.off_str_pool = place(spool.size(), 8);
    h.off_sketch_hashes = place(sk.size() * 4, 8);
    h.off_host_bloom = place(0, 64);
    h.off_prefix = place(prefix.size() * 4, 8);
    h.off_key_suf = place(ks.size() * 4, 8);
    h.off_val = place(vl.size() * 8, 8);
    h.off_overflow = place(ov.size() * 8, 8);
    uint64_t end_off = align_up(cur, 8ULL);
    h.total_file_bytes = end_off + 16;

    std::vector<uint8_t> img(static_cast<size_t>(h.total_file_bytes), 0);
    uint64_t ml = meta.size();
    std::memcpy(img.data(), IDX_MAGIC, 16);
    std::memcpy(img.data() + 16, &ml, 8);
    std::memcpy(img.data() + 24, meta.data(), meta.size());
    std::memcpy(img.data() + h.off_genomes, &gd, sizeof(gd));
    std::memcpy(img.data() + h.off_species, &sd, sizeof(sd));
    std::memcpy(img.data() + h.off_taxa, tx.data(), tx.size() * sizeof(TaxonDisk));
    std::memcpy(img.data() + h.off_str_pool, spool.data(), spool.size());
    if (!sk.empty()) std::memcpy(img.data() + h.off_sketch_hashes, sk.data(), sk.size() * 4);
    std::memcpy(img.data() + h.off_prefix, prefix.data(), prefix.size() * 4);
    std::memcpy(img.data() + h.off_key_suf, ks.data(), ks.size() * 4);
    std::memcpy(img.data() + h.off_val, vl.data(), vl.size() * 8);
    if (!ov.empty()) std::memcpy(img.data() + h.off_overflow, ov.data(), ov.size() * 8);
    std::memcpy(img.data() + end_off, IDX_END_MAGIC, 16);

    FILE* fp = std::fopen(out_path.c_str(), "wb");
    if (!fp) return 12;
    std::fwrite(img.data(), 1, img.size(), fp);
    std::fclose(fp);
    int fd = ::open(out_path.c_str(), O_RDWR);
    uint64_t bchk = 0;
    if (!fast_body_checksum_fd(fd, hdr_off + sizeof(IndexHeaderDiskV2), end_off - (hdr_off + sizeof(IndexHeaderDiskV2)), bchk)) return 13;
    h.body_checksum = bchk;
    h.header_checksum = 0;
    h.header_checksum = fnv1a_64(&h, sizeof(h));
    if (::pwrite(fd, &h, sizeof(h), static_cast<off_t>(hdr_off)) != sizeof(h)) return 14;
    ::close(fd);
    return 0;
}
'''
    wexe = _build_cpp(tmp_path, "write_v2", v2_writer)
    bin_p = _bin()
    for canon_flag, expect_warn in [("1", False), ("0", True)]:
        v2_lit = tmp_path / f"v2_c{canon_flag}.lit"
        subprocess.run([str(wexe), str(g_file), str(v2_lit), canon_flag], check=True)
        om = tmp_path / f"v2_m_{canon_flag}"
        os_ = tmp_path / f"v2_s_{canon_flag}"
        rm = subprocess.run([bin_p, "profile", "--index", str(v2_lit), "--r1", str(fq), "--out-dir", str(om), "--index-mode", "mmap", "--threads", "2"], check=True, capture_output=True, text=True)
        rs = subprocess.run([bin_p, "profile", "--index", str(v2_lit), "--r1", str(fq), "--out-dir", str(os_), "--index-mode", "stream", "--threads", "2"], check=True, capture_output=True, text=True)
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
            assert (om / fn).read_bytes() == (os_ / fn).read_bytes(), f"v2 compat mmap != stream on {fn}"
        sm = json.loads((om / "summary.json").read_text())
        assert sm["index_format_version"] == 2
        assert sm["n_called_species"] == 1
        assert sm["index_canonical_contigs"] is (not expect_warn)
        if expect_warn:
            assert "warning:" in rm.stderr.lower() and "warning:" in rs.stderr.lower()
        else:
            assert "warning:" not in rm.stderr.lower() and "warning:" not in rs.stderr.lower()


def test_fmt3_pos_shift_ge4_mmap_eq_stream(tmp_path: Path):
    """Regression test: Format v3 genome with pos_shift >= 4 (> 268.4 Mb virtual contig-padded length)
    must match byte-for-byte between --index-mode mmap and --index-mode stream (key-only Pass 3)."""
    import random as _random
    import struct as _st
    rng = _random.Random(50504)
    # 8,500 short 400-bp contigs (each padded to >= 32,768 virtual stride -> > 278 Mb virtual span -> pos_shift >= 4)
    fa = tmp_path / "bigvirt.fa"
    seqs = []
    with open(fa, "w") as w:
        for i in range(8500):
            s = "".join("ACGT"[rng.randrange(4)] for _ in range(400))
            w.write(f">c{i}\n{s}\n")
            if i < 40:
                seqs.append(s)
        for i in range(20):
            s = "".join("ACGT"[rng.randrange(4)] for _ in range(20_000))
            w.write(f">L{i}\n{s}\n")
            seqs.append(s)
    mf = tmp_path / "m.tsv"
    tot_bp = 8500 * 400 + 20 * 20_000
    mf.write_text(f"genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\nbig\t{fa}\t901\t901\t90\t9\tbacteria\t{tot_bp}\tBigVirt\n")
    tf = tmp_path / "t.tsv"
    tf.write_text("taxid\tparent_taxid\trank\tname\n9\t9\tfamily\tF\n90\t9\tgenus\tG\n901\t90\tspecies\tBigVirt\n")
    ix = tmp_path / "bigvirt.lit"
    bin_p = _bin()
    subprocess.run([bin_p, "build", "--manifest", str(mf), "--taxonomy", str(tf), "--out", str(ix), "--threads", "4"], check=True, capture_output=True)
    # Verify pos_shift >= 4 in GenomeDiskV3!
    raw = ix.read_bytes()
    mlen = _st.unpack("<Q", raw[16:24])[0]
    hoff = (24 + mlen + 7) // 8 * 8
    fmt_ver = _st.unpack("<I", raw[hoff:hoff+4])[0]
    assert fmt_ver == 3
    off_genomes = _st.unpack("<Q", raw[hoff+160:hoff+168])[0]
    pos_shift = raw[off_genomes + 120]
    assert pos_shift >= 4, f"Expected pos_shift >= 4, got {pos_shift}"
    fq = tmp_path / "r.fq"
    with open(fq, "w") as w:
        for i in range(300):
            s = seqs[rng.randrange(40, len(seqs))]
            p = rng.randrange(len(s) - 2000)
            w.write(f"@r{i}\n{s[p:p+2000]}\n+\n{'I'*2000}\n")
    om = tmp_path / "om"; os_ = tmp_path / "os"
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(om), "--threads", "4", "--index-mode", "mmap"], check=True, capture_output=True)
    subprocess.run([bin_p, "profile", "--index", str(ix), "--r1", str(fq), "--out-dir", str(os_), "--threads", "4", "--index-mode", "stream"], check=True, capture_output=True)
    for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv"):
        assert (om / fn).read_bytes() == (os_ / fn).read_bytes(), f"pos_shift>=4 mismatch on {fn}"
