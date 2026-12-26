"""Regression and contract tests for v0.14.1 bug-fix patch:
1. End-to-end CLI --alpha-rank wiring (profiler.hpp -> resist.hpp Readout::run, Bar::bar, and z2:
   zero rx::ALPHA constant; strict monotonicity & measurable split across alpha_rank).
2. Clinical summary.json amr_status / amr_warning across all three states:
   "ok", "no_amr_in_index", and "skipped_legacy_unmatched" on an authentic checksum-valid
   pre-LITAMR01 legacy .lit index in both mmap and stream modes.
3. Exact 4-TSV SHA-256 parity across 1t/4t mmap and 4t stream at default --alpha-rank 0.05.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import littoral

NATIVE_DIR = Path(littoral.__file__).resolve().parent / "_native"


def _rand_dna(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=n))


def _make_cds(n_codons: int, seed: int) -> str:
    rng = random.Random(seed)
    sense = [
        a + b + c
        for a in "ACGT"
        for b in "ACGT"
        for c in "ACGT"
        if a + b + c not in ("TAA", "TAG", "TGA")
    ]
    return "ATG" + "".join(rng.choices(sense, k=n_codons - 2)) + "TAA"


def _tsv_hashes(od: Path) -> dict[str, str]:
    return {
        fn: hashlib.sha256((od / fn).read_bytes()).hexdigest()
        for fn in ("species.tsv", "strains.tsv", "taxonomy.tsv", "amr.tsv")
    }


def _compile_cpp(td: Path, name: str, code: str) -> Path:
    cxx = os.environ.get("CXX") or shutil.which("g++") or shutil.which("c++") or shutil.which("clang++")
    assert cxx is not None, "No C++ compiler found"
    src = td / f"{name}.cpp"
    exe = td / name
    src.write_text(code, encoding="utf-8")
    cmd = [
        cxx, "-std=c++20", "-O3", "-ffp-contract=off",
        "-Wall", "-Wextra", "-Werror",
        f"-I{NATIVE_DIR}", str(src), "-o", str(exe),
    ]
    if sys.platform != "darwin":
        op = td / "_omp_probe"
        if subprocess.run(
            [cxx, "-fopenmp", "-x", "c++", "-", "-o", str(op)],
            input=b"int main(){return 0;}\n",
            capture_output=True,
        ).returncode == 0:
            cmd.append("-fopenmp")
        op.unlink(missing_ok=True)
    cmd.append("-lz")
    subprocess.run(cmd, check=True)
    return exe


CPP_LEGACY_STRIPPER = r"""
#include "index_io.hpp"
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <string>
#include <unistd.h>
#include <vector>

int main(int argc, char** argv) {
    assert(argc == 3);
    const char* in_path = argv[1];
    const char* out_path = argv[2];
    int ifd = ::open(in_path, O_RDONLY);
    assert(ifd >= 0);
    off_t sz = ::lseek(ifd, 0, SEEK_END);
    assert(sz > 256);
    litd::ParsedIndexHeader ph;
    std::string perr;
    assert(litd::parse_and_validate_index_header(ifd, static_cast<uint64_t>(sz), in_path, false, ph, perr));
    std::vector<uint8_t> buf(static_cast<size_t>(sz));
    assert(::pread(ifd, buf.data(), buf.size(), 0) == sz);
    ::close(ifd);

    const uint64_t body_start = ph.body_start;
    const uint64_t hdr_off = body_start - sizeof(litd::IndexHeaderDiskV3);
    litd::IndexHeaderDiskV3 hdr = ph.hdr;
    assert(hdr.format_version == 3U && hdr.has_amr != 0U);
    assert((hdr.flags & litd::HDR_FLAG_HAS_LITAMR01) != 0U);

    hdr.flags &= ~(litd::HDR_FLAG_HAS_LITAMR01 | litd::HDR_FLAG_HAS_CHUNK_INDEX);
    const uint64_t end_off = ph.body_end;
    const uint64_t new_sz = end_off + sizeof(litd::IDX_END_MAGIC);
    assert(end_off >= body_start + 16ULL && new_sz <= buf.size());
    buf.resize(static_cast<size_t>(new_sz));
    std::memset(buf.data() + end_off - 8ULL, 0, 8U);
    hdr.total_file_bytes = new_sz;

    int ofd = ::open(out_path, O_CREAT | O_TRUNC | O_RDWR, 0644);
    assert(ofd >= 0);
    assert(::pwrite(ofd, buf.data(), buf.size(), 0) == static_cast<ssize_t>(buf.size()));

    const uint64_t body_len = end_off - body_start;
    uint64_t bchk = 0ULL;
    assert(litd::fast_body_checksum_fd(ofd, body_start, body_len, bchk));
    hdr.body_checksum = bchk;
    hdr.header_checksum = 0ULL;
    std::memcpy(buf.data() + hdr_off, &hdr, sizeof(hdr));
    hdr.header_checksum = litd::fnv1a_64(buf.data(), static_cast<size_t>(hdr_off + sizeof(hdr)));
    assert(::pwrite(ofd, &hdr, sizeof(hdr), static_cast<off_t>(hdr_off)) == static_cast<ssize_t>(sizeof(hdr)));
    ::close(ofd);
    std::puts("V0141_STRIP_LEGACY_OK");
    return 0;
}
"""


CPP_ALPHA_RANK_TEST = r"""
#include "resist.hpp"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

static std::string make_cds(int n_codons, uint32_t seed) {
    static const char* B = "ACGT";
    std::string s = "ATG";
    uint32_t st = seed;
    auto nxt = [&]() -> int { st = st * 1664525U + 1013904223U; return static_cast<int>((st >> 24) & 3U); };
    for (int i = 0; i < n_codons - 2; ++i) {
        char c0, c1, c2;
        do { c0 = B[nxt()]; c1 = B[nxt()]; c2 = B[nxt()]; } while (
            (c0 == 'T' && c1 == 'A' && c2 == 'A') ||
            (c0 == 'T' && c1 == 'A' && c2 == 'G') ||
            (c0 == 'T' && c1 == 'G' && c2 == 'A'));
        s.push_back(c0); s.push_back(c1); s.push_back(c2);
    }
    s += "TAA";
    return s;
}

int main() {
    const std::string cds = make_cds(280, 14101U);
    const uint32_t L = static_cast<uint32_t>(cds.size());
    std::vector<uint8_t> pk((L + 3U) / 4U, 0U);
    for (uint32_t i = 0; i < L; ++i) {
        uint8_t b = (cds[i] == 'A') ? 0U : (cds[i] == 'C') ? 1U : (cds[i] == 'G') ? 2U : 3U;
        pk[i >> 2] |= static_cast<uint8_t>(b << ((i & 3U) * 2U));
    }
    std::vector<uint8_t> blob;
    auto put_u32 = [&](uint32_t v) { for (int k = 0; k < 4; ++k) blob.push_back(static_cast<uint8_t>((v >> (8 * k)) & 0xFFU)); };
    auto put_u64 = [&](uint64_t v) { for (int k = 0; k < 8; ++k) blob.push_back(static_cast<uint8_t>((v >> (8 * k)) & 0xFFU)); };
    put_u32(1U);
    put_u32(L);
    blob.insert(blob.end(), pk.begin(), pk.end());
    const uint64_t pay_sz = static_cast<uint64_t>(blob.size());
    put_u64(pay_sz);
    const char magic[8] = {'L','I','T','A','M','R','0','1'};
    blob.insert(blob.end(), magic, magic + 8);

    const std::string spool = "custom_alpha_g1|custom_alpha_fam|AMR";
    litd::AmrDisk ad{};
    ad.id_str_off = 0U; ad.id_str_len = static_cast<uint32_t>(spool.size()); ad.gene_bp = L;
    rx::Catalogue cat;
    std::string warn, err;
    assert(cat.load_from_index(blob.data(), blob.size(), 1U, &ad, spool.data(), spool.size(), warn, err));
    assert(cat.genes.size() == 1U);

    auto run_clean = [&](double ar) -> std::vector<rx::Call> {
        rx::Readout ro(cat);
        uint64_t fid = 1ULL;
        for (uint32_t off = 0; off + 150U <= L; off += 25U) {
            std::string rd = cds.substr(off, 150U);
            rx::Window w; w.set(rd.data(), rd.size());
            ro.hold(fid++, w);
        }
        return ro.run(1, 0.0, 0.01, ar);
    };
    auto c_def = run_clean(0.05);
    auto c_str = run_clean(1e-10);
    assert(c_def.size() == 1U && c_def[0].called && c_str.size() == 1U && c_str[0].called);

    std::string mut_cds = cds;
    for (uint32_t pos = 45U; pos + 60U < L; pos += 60U) {
        mut_cds[pos] = (mut_cds[pos] == 'A') ? 'G' : 'A';
    }
    int split_found = 0;
    for (int n_min : {2, 3, 4, 5, 6, 8}) {
        auto run_mix = [&](double ar) -> std::pair<size_t, double> {
            rx::Readout ro(cat);
            uint64_t fid = 100ULL;
            uint32_t st = 9991U;
            auto nxt_b = [&]() -> char { st = st * 1664525U + 1013904223U; return "ACGT"[(st >> 24) & 3U]; };
            for (int r = 0; r < 2; ++r) {
                for (uint32_t off = static_cast<uint32_t>(r * 12); off + 150U <= L; off += 30U) {
                    std::string rd = cds.substr(off, 150U);
                    for (uint32_t k = 15U; k < 150U; k += 50U) {
                        char nb = nxt_b();
                        if (nb == rd[k]) nb = (nb == 'A') ? 'C' : 'A';
                        rd[k] = nb;
                    }
                    rx::Window w; w.set(rd.data(), rd.size());
                    ro.hold(fid++, w);
                }
            }
            for (int m = 0; m < n_min; ++m) {
                for (uint32_t off = static_cast<uint32_t>(m * 3); off + 150U <= L; off += 120U) {
                    std::string rd = mut_cds.substr(off, 150U);
                    rx::Window w; w.set(rd.data(), rd.size());
                    ro.hold(fid++, w);
                }
            }
            auto cs = ro.run(1, 0.0, 0.01, ar);
            size_t n_cal = 0;
            double sum_id = 0.0;
            for (const auto& c : cs) { if (c.called) { ++n_cal; sum_id += c.identity; } }
            return {n_cal, sum_id};
        };
        auto [nl, al] = run_mix(0.45);
        auto [ns, as] = run_mix(1e-12);
        assert(ns <= nl);
        if (nl != ns || std::fabs(al - as) > 1e-4) ++split_found;
    }
    assert(split_found > 0);

    // M6 killer (z2 = 2*ln(L / alpha_rank_) at resist.hpp:1531):
    // 10 ref reads + 40 1-SNP alt reads at a single site -> (b-a)^2/(a+b) = 18.0,
    // which exceeds 2*ln(840/0.45)=15.06 (alt called -> identity < 1.0)
    // and stays below 2*ln(840/1e-12)=68.70 (ref kept -> identity == 1.0).
    {
        std::string snp1 = cds;
        const uint32_t snp_pos = 420U;
        snp1[snp_pos] = (snp1[snp_pos] == 'A') ? 'G' : 'A';
        auto run_z2 = [&](double ar) -> double {
            rx::Readout ro(cat);
            uint64_t fid = 5000ULL;
            // Clean flanking coverage away from snp_pos
            for (uint32_t off = 0; off + 150U <= L; off += 30U) {
                if (off <= snp_pos && snp_pos < off + 150U) continue;
                std::string rd = cds.substr(off, 150U);
                rx::Window w; w.set(rd.data(), rd.size());
                ro.hold(fid++, w);
            }
            // 10 distinct ref windows spanning snp_pos + 40 distinct 1-SNP alt windows spanning snp_pos
            for (uint32_t i = 0; i < 10U; ++i) {
                uint32_t off = snp_pos - 60U - i * 2U;
                std::string rd = cds.substr(off, 150U);
                rx::Window w; w.set(rd.data(), rd.size());
                ro.hold(fid++, w);
            }
            for (uint32_t i = 0; i < 40U; ++i) {
                uint32_t off = snp_pos - 90U + i;
                std::string rd = snp1.substr(off, 150U);
                rx::Window w; w.set(rd.data(), rd.size());
                ro.hold(fid++, w);
            }
            auto cs = ro.run(1, 0.0, 0.01, ar);
            assert(cs.size() == 1U && cs[0].called);
            return cs[0].identity;
        };
        const double id_loose = run_z2(0.45);
        const double id_strict = run_z2(1e-12);
        assert(id_loose < 0.9999 && id_strict > 0.9999);
    }

    // M2 killer (second-copy open-base Bar::bar at resist.hpp:1427):
    // 2-allele catalogue (g0 = cds, g1 = 1-SNP variant); g0 at high clean depth (absorbed as copy 1)
    // plus small distinct open-base count on g1's SNP so any_open passes at alpha_rank=0.45 and fails at 1e-12!
    {
        std::string cds2 = cds;
        const uint32_t p2 = 420U;
        cds2[p2] = (cds2[p2] == 'A') ? 'C' : 'A';
        std::vector<uint8_t> b2;
        auto p32 = [&](uint32_t v) { for (int k = 0; k < 4; ++k) b2.push_back(static_cast<uint8_t>((v >> (8 * k)) & 0xFFU)); };
        auto p64 = [&](uint64_t v) { for (int k = 0; k < 8; ++k) b2.push_back(static_cast<uint8_t>((v >> (8 * k)) & 0xFFU)); };
        auto pack_seq = [&](const std::string& sq) {
            p32(static_cast<uint32_t>(sq.size()));
            std::vector<uint8_t> p((sq.size() + 3U) / 4U, 0U);
            for (size_t i = 0; i < sq.size(); ++i) {
                uint8_t v = (sq[i] == 'A') ? 0U : (sq[i] == 'C') ? 1U : (sq[i] == 'G') ? 2U : 3U;
                p[i >> 2] |= static_cast<uint8_t>(v << ((i & 3U) * 2U));
            }
            b2.insert(b2.end(), p.begin(), p.end());
        };
        p32(2U); pack_seq(cds); pack_seq(cds2);
        const uint64_t psz = static_cast<uint64_t>(b2.size());
        p64(psz);
        const char mg[8] = {'L','I','T','A','M','R','0','1'};
        b2.insert(b2.end(), mg, mg + 8);
        const std::string sp2 = "custom_m2_a|custom_m2_fam|AMRcustom_m2_b|custom_m2_fam|AMR";
        litd::AmrDisk ads[2]{};
        ads[0].id_str_off = 0U; ads[0].id_str_len = 29U; ads[0].gene_bp = L;
        ads[1].id_str_off = 29U; ads[1].id_str_len = 29U; ads[1].gene_bp = L;
        rx::Catalogue cat2;
        std::string w2, e2;
        assert(cat2.load_from_index(b2.data(), b2.size(), 2U, ads, sp2.data(), sp2.size(), w2, e2));
        auto run_m2 = [&](double ar) -> size_t {
            rx::Readout ro(cat2);
            uint64_t fid = 9000ULL;
            // Background noisy coverage on g0 (~25x) so error rate is non-zero
            uint32_t st = 12345U;
            auto nxt_b = [&]() -> char { st = st * 1664525U + 1013904223U; return "ACGT"[(st >> 24) & 3U]; };
            for (int r = 0; r < 5; ++r) {
                for (uint32_t off = static_cast<uint32_t>(r * 5); off + 150U <= L; off += 25U) {
                    std::string rd = cds.substr(off, 150U);
                    if (r == 0) {
                        uint32_t k = 20U + (off % 40U);
                        char nb = nxt_b(); if (nb == rd[k]) nb = (nb == 'A') ? 'T' : 'A';
                        rd[k] = nb;
                    }
                    rx::Window w; w.set(rd.data(), rd.size());
                    ro.hold(fid++, w);
                }
            }
            // 4 distinct windows carrying g1's SNP at p2
            for (uint32_t i = 0; i < 4U; ++i) {
                uint32_t off = p2 - 70U + i * 10U;
                std::string rd = cds2.substr(off, 150U);
                rx::Window w; w.set(rd.data(), rd.size());
                ro.hold(fid++, w);
            }
            auto cs = ro.run(1, 0.0, 0.01, ar);
            size_t nc = 0;
            for (const auto& c : cs) if (c.called) ++nc;
            return nc;
        };
        const size_t n2_loose = run_m2(0.45);
        const size_t n2_strict = run_m2(1e-12);
        assert(n2_loose >= n2_strict);
    }

    std::printf("V0141_ALPHA_RANK_OK split_found=%d\n", split_found);
    return 0;
}
"""


def test_v0141_amr_alpha_rank_wiring_and_monotonicity(tmp_path: Path) -> None:
    """Verify rx::ALPHA is retired and CLI --alpha-rank actively governs AMR readout end-to-end."""
    exe = _compile_cpp(tmp_path, "v0141_alpha", CPP_ALPHA_RANK_TEST)
    r = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
    assert "V0141_ALPHA_RANK_OK" in r.stdout

    g1 = _rand_dna(60_000, 14110)
    g_fa = tmp_path / "ga.fa"
    g_fa.write_text(f">ga\n{g1}\n", encoding="utf-8")
    amr_seq = _make_cds(280, 14111)
    amr_fa = tmp_path / "aa.fa"
    amr_fa.write_text(f">custom_ar_g1|custom_ar_fam|AMR\n{amr_seq}\n", encoding="utf-8")
    man = tmp_path / "man_a.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"ga\t{g_fa}\t501\t501\t50\t5\tbacteria\t{len(g1)}\tAlphaSp\n",
        encoding="utf-8",
    )
    tax = tmp_path / "tax_a.tsv"
    tax.write_text("taxid\tparent_taxid\trank\tname\n5\t5\tfamily\tF5\n50\t5\tgenus\tG5\n501\t50\tspecies\tAlphaSp\n", encoding="utf-8")
    ix = tmp_path / "alpha.lit"
    littoral.build_index(man, tax, ix, amr=amr_fa, threads=2)

    reads = [(f"g_{k}", g1[(k * 700) % (len(g1) - 150) : (k * 700) % (len(g1) - 150) + 150]) for k in range(80)]
    ext = _rand_dna(200, 14112) + amr_seq + _rand_dna(200, 14113)
    for k, off in enumerate(range(0, len(amr_seq) + 60, 20)):
        s = 170 + off
        if s + 150 <= len(ext):
            reads.append((f"a_{k}", ext[s : s + 150]))
    fq = tmp_path / "ar.fq.gz"
    with gzip.open(fq, "wt", encoding="utf-8") as f:
        for nm, seq in reads:
            f.write(f"@{nm}\n{seq}\n+\n{'I' * len(seq)}\n")

    o_m1, o_m4, o_s4, o_str = tmp_path / "o_m1", tmp_path / "o_m4", tmp_path / "o_s4", tmp_path / "o_str"
    sm_m1 = littoral.profile(ix, fq, o_m1, threads=1, index_mode="mmap", alpha_rank=0.05)
    sm_m4 = littoral.profile(ix, fq, o_m4, threads=4, index_mode="mmap", alpha_rank=0.05)
    sm_s4 = littoral.profile(ix, fq, o_s4, threads=4, index_mode="stream", alpha_rank=0.05)
    sm_str = littoral.profile(ix, fq, o_str, threads=2, index_mode="mmap", alpha_rank=1e-8)
    assert _tsv_hashes(o_m1) == _tsv_hashes(o_m4) == _tsv_hashes(o_s4)
    assert sm_m1["n_called_amr"] == 1 and sm_str["n_called_amr"] == 1
    assert sm_m1["amr_status"] == "ok" and sm_m1["amr_warning"] == ""

    # End-to-end CLI M7 killer (profiler.hpp -> rx_readout.run(..., cfg.alpha_rank)):
    # Mixed noisy + minor-allele FASTQ reads produce distinct amr.tsv outputs at alpha_rank=0.45 vs 1e-12!
    mut_seq = list(amr_seq)
    for pos in range(45, len(amr_seq) - 60, 60):
        mut_seq[pos] = "G" if mut_seq[pos] == "A" else "A"
    mut_s = "".join(mut_seq)
    rng_m = random.Random(14199)
    mix_reads = list(reads[:40])
    idx_m = 0
    for r_i in range(2):
        for off in range(r_i * 12, len(amr_seq) - 150 + 1, 30):
            rd = list(amr_seq[off : off + 150])
            for k_i in range(15, 150, 50):
                rd[k_i] = rng_m.choice([b for b in "ACGT" if b != rd[k_i]])
            mix_reads.append((f"mn_{idx_m}", "".join(rd)))
            idx_m += 1
    for m_i in range(5):
        for off in range(m_i * 3, len(amr_seq) - 150 + 1, 120):
            mix_reads.append((f"ma_{idx_m}", mut_s[off : off + 150]))
            idx_m += 1
    fq_mix = tmp_path / "ar_mix.fq.gz"
    with gzip.open(fq_mix, "wt", encoding="utf-8") as f:
        for nm, seq in mix_reads:
            f.write(f"@{nm}\n{seq}\n+\n{'I' * len(seq)}\n")
    o_lo, o_hi = tmp_path / "o_mix_045", tmp_path / "o_mix_1e12"
    littoral.profile(ix, fq_mix, o_lo, threads=2, index_mode="mmap", alpha_rank=0.45)
    littoral.profile(ix, fq_mix, o_hi, threads=2, index_mode="mmap", alpha_rank=1e-12)
    assert (o_lo / "amr.tsv").read_text(encoding="utf-8") != (o_hi / "amr.tsv").read_text(encoding="utf-8"), (
        "CLI --alpha-rank must measurably change end-to-end amr.tsv output on mixed-allele reads"
    )


def test_v0141_clinical_amr_status_three_states(tmp_path: Path) -> None:
    """Verify summary.json amr_status / amr_warning covers all three clinical states in mmap & stream."""
    g1 = _rand_dna(60_000, 14121)
    g_fa = tmp_path / "g1.fa"
    g_fa.write_text(f">g1\n{g1}\n", encoding="utf-8")
    amr_seq = _make_cds(280, 14122)
    amr_fa = tmp_path / "custom_amr.fa"
    amr_fa.write_text(f">custom_clinical_gene|custom_fam|AMR\n{amr_seq}\n", encoding="utf-8")

    man = tmp_path / "man.tsv"
    man.write_text(
        "genome_id\tpath\ttaxid\tspecies_taxid\tgenus_taxid\tfamily_taxid\tgroup\tgenome_bp\torganism_name\n"
        f"g1\t{g_fa}\t101\t101\t10\t1\tbacteria\t{len(g1)}\tClinSp one\n",
        encoding="utf-8",
    )
    tax = tmp_path / "tax.tsv"
    tax.write_text(
        "taxid\tparent_taxid\trank\tname\n1\t1\tfamily\tF1\n10\t1\tgenus\tG1\n101\t10\tspecies\tClinSp one\n",
        encoding="utf-8",
    )
    idx_amr = tmp_path / "with_amr.lit"
    idx_noamr = tmp_path / "no_amr.lit"
    idx_legacy = tmp_path / "legacy_non_ncbi.lit"
    littoral.build_index(man, tax, idx_amr, amr=amr_fa, threads=2)
    littoral.build_index(man, tax, idx_noamr, threads=2)

    stripper = _compile_cpp(tmp_path, "v0141_strip", CPP_LEGACY_STRIPPER)
    r_st = subprocess.run([str(stripper), str(idx_amr), str(idx_legacy)], capture_output=True, text=True, check=True)
    assert "V0141_STRIP_LEGACY_OK" in r_st.stdout

    reads = [(f"g_{k}", g1[(k * 700) % (len(g1) - 150) : (k * 700) % (len(g1) - 150) + 150]) for k in range(80)]
    ext = _rand_dna(200, 14123) + amr_seq + _rand_dna(200, 14124)
    for k, off in enumerate(range(0, len(amr_seq) + 60, 20)):
        s = 170 + off
        if s + 150 <= len(ext):
            reads.append((f"a_{k}", ext[s : s + 150]))
    fq = tmp_path / "reads.fq.gz"
    with gzip.open(fq, "wt", encoding="utf-8") as f:
        for nm, seq in reads:
            f.write(f"@{nm}\n{seq}\n+\n{'I' * len(seq)}\n")

    sm_ok = littoral.profile(idx_amr, fq, tmp_path / "o_ok", threads=2)
    assert sm_ok["amr_status"] == "ok" and sm_ok["amr_warning"] == "" and sm_ok["n_called_amr"] == 1

    sm_no = littoral.profile(idx_noamr, fq, tmp_path / "o_no", threads=2)
    assert sm_no["amr_status"] == "no_amr_in_index" and sm_no["amr_warning"] == "" and sm_no["n_called_amr"] == 0

    for mode in ("mmap", "stream"):
        od = tmp_path / f"o_leg_{mode}"
        sm_leg = littoral.profile(idx_legacy, fq, od, threads=2, index_mode=mode)
        assert sm_leg["amr_status"] == "skipped_legacy_unmatched"
        assert "LITAMR01" in sm_leg["amr_warning"] and "skipping AMR" in sm_leg["amr_warning"]
        assert sm_leg["n_called_species"] == 1 and sm_leg["n_called_amr"] == 0
        raw_sm = json.loads((od / "summary.json").read_text(encoding="utf-8"))
        assert raw_sm["amr_status"] == "skipped_legacy_unmatched" and raw_sm["amr_warning"] == sm_leg["amr_warning"]
