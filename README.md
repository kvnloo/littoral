# LITTORAL

**Zero-tuning clinical metagenomics profiler with read-once low-RAM streaming, certified EM, pathogen detection, strain resolution, and AMR profiling.**

LITTORAL profiles paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads in one unified C++20/Python core. It pairs canonical open-syncmer indexing and built-in human host depletion with collinear chaining, certified active-set/matrix-free EM, 1:1 decoy FDR, and dual ANI estimation.

## What's new in 0.4.1 (vs. 0.4.0)

- **1.10–1.39 GiB peak RSS on 48.8 GB:** Packed 4-byte `(loc_a << 8) | q_dll` EM CSR (6x smaller), packed upper-triangular Hessian, lazy sketch arrays, unlinked varint post-EM spooling, and `malloc_trim(0)`. Cuts 48.8 GB `bb_refseq_8500` `stream` RSS from 1.57–3.65 GiB to **1.10–1.39 GiB**.
- **Up to 47.5x smaller streaming temp spill:** Key-only read-once streaming projection (regular seekable files, `FileStamp` verified between Pass 1 and Pass 3) spills only delta-varint distinct 54-bit keys instead of raw anchors. `D6300` spill drops from **24.01 GB to 0.505 GB** (47.5x); all 7 runs drop from 6.2–24.0 GB to **0.505–2.55 GB**.
- **Page-aligned `POSIX_FADV_DONTNEED`:** `stream::PageEvictor` aligns every eviction hint to `sysconf(_SC_PAGESIZE)`, retaining partial boundary stubs until closed (19/19 unaligned & 18 skipped complete pages in 0.4.0 -> **0 unaligned & 0 skipped**, 4,684/4,684 evicted).
- **100% byte-identical outputs:** All 4 TSVs match `v0.4.0` byte-for-byte (`cmp -s`) across 7/7 48.8 GB `bb_refseq_8500` runs (`mmap` and `stream`), 19/19 distinct `core305` mock/clinical runs, and 19/19 `bb_eval` datasets (`0/19` non-converged, exact same F1/L1). Zero index rebuilds (`FORMAT_VERSION = 2` unchanged; `index_io.hpp` 0 bytes changed).
- **Dynamic `--alpha-rank` jackknife quantile (`inv_t_sf`):** Replaced fixed `T_95_15 = 1.7530504` in `estimate_ani_jack` with regularized incomplete beta `inv_t_sf(alpha_rank, 15)` (`max_abs_err = 1.64e-14` vs. `scipy` for `alpha <= 0.45`; see Known issues), so `--alpha-rank` now governs both normal and 16-block jackknife rank bounds (17 open cliffs unchanged; 0 new cliffs).
- **Bounds safety & doc fixes:** Added `n_entities > 2^24` guard and widened `w_lut[256]` for packed CSR; fixed `CHANGELOG.md` 0.4.0 test count (61 -> 63), `METHOD.md` stale DL prose, and `README.md` `EFBIG`/long-read spill notes; added 5 tests (68/68 pytest).

## Known issues (0.4.1)

- **Prophage call on `zymo_d6331_hifi` (vs. 0.3.2):** Removing host–prophage junction reads lets *E. coli*'s real integrated prophage `Peduovirus P24E6b` (2844222) be called from clean interior reads (13/0/4 to 13/1/4; open eval mean mock F1 0.7521 to 0.7500).
- **Streaming spill, timing & FIFOs:** On `bb_refseq_8500`, `stream` writes 0.505–2.55 GB of unlinked temp files (`EFBIG` harness exits 2 as `ENOSPC` proxy). Pass-3 `zlib1g` re-inflate adds +14.8–58.7 s on 4 gzipped CAMI II runs (`mmap` +0.3%–29% on 6/7 single runs; `bb_eval` +8.2%). Plain/gzipped FIFOs work single-pass (chunked fallback in `stream`); `[16..hdr_off)` waits for v3.
- **Extreme `--alpha-rank` & `FileStamp` TOCTOU:** `inv_t_sf(alpha_rank, 15)` is accurate to 1.64e-14 for `alpha <= 0.45`; for `alpha in [0.459, 0.5)` the 64-step cap returns the bracket midpoint (up to 8.7e-4 abs error; last-iterate fix queued for 0.5.0). `FileStamp` stats by path rather than `fstat` on the open FD (narrow TOCTOU window; `fstat` queued for 0.5.0).
- **Remaining downstream heap on strain-rich 8,522-genome runs:** `stream` eliminates index `mmap` (adding ~32–180 MB), while end-to-end `stream` peak RSS is now 1.10–1.39 GiB across all 7 48.8 GB runs (Format v3 64-bit directory queued for 0.5.0).
- **Remaining LSO sister calls (2 of 8):** Held-out *K. variicola* (`DRR065636`) calls *K. pneumoniae* (573) and *S. mitis* (`ERR13316374`) calls *S. parapneumoniae* (2993430); both exceed 0.95 ANI on conserved core regions.
- **Extreme 100%-junction 10%-error HGT and clinical shifts:** Synthetic 4 kb reads that are 100% HGT junctions at 10% error (0% clean reads) drop 2 to 0 called (5/6 HGT controls stay 2/2). On `patmg`, retaining human host lifts calls 10 to 14 (+2 confirmed, +2 other-wins). HIV-1 in `SRR8580949` remains at genus rank (point ANI 0.953).
- **Single-sample global error rate:** 0.4.1 estimates one global error rate per sample (using whole-genome `ani_jack_lo` rescue on mixed-flowcell pools such as `ont_meta`). The v0.4.0 sealed aggregate refresh is queued alongside v0.5.0 (0.3.0 baseline below).

## Highlights

- **Zero dataset-specific tuning:** Only I/O paths, thread count, `--index-mode`, optional outputs, and the two declared statistical levels (`--alpha`, `--alpha-rank`) are exposed; unknown flags exit 2.
- **Drop-in Format v2 compatibility:** Reuses all v0.3.2 canonical `.lit` indexes (including 48.8 GB `bb_refseq_8500`) without rebuilding; 100% SHA-256 build invariance verified up to 2,506 genomes (14.75 GB).
- **Competitive clinical precision (8,821 genomes, `AS1 - AS2 >= 10`, `blen >= 40`):** CSF v1 rises from 79/91 (86.8%) to 81/93 (87.1%, 12 other-wins), CSF v3 from 38/43 (88.4%) to 39/44 (88.6%, 5 other-wins), and `patmg` from 8/10 to 10/14.
- **Stronger mock accuracy and abundance:** ATCC MSA-1003 recovers 1660 (0.905 to 0.930, 20/3/0); Zymo D6310 L1 is 0.037 (Sylph: 0.044); ATCC MSA-1002 even is 0.974 (0 FPs); Zymo D6300 1,005-gen is 1.000 (10/0/0, L1 0.105).
- **Adversarial streaming integrity:** 232/232 static bit-flips refused, 5/5 column-boundary `shim.c` probes verified read-once, `prefix[2^22] == n_keys` enforced on open in `mmap` and at end of directory pass in `stream`, forced-spill `EFBIG` harness exits 2 with 0 leftover files, and `mmap == stream` is byte-identical across all tested runs.
- **Strict determinism:** Zero RNG. All four TSVs are byte-identical across threads (1, 4, 16), GCC and Clang (0 FMA via `-ffp-contract=off`), `mmap` and `stream`, 10 read shuffles, full 8.79M-pair mate swaps, and SE reverse complements.
- **Optional novel-virus rescue:** Hands unclassified reads to PARALLAX (`littoral rescue`), recovering 6,633/9,914 reads across 5 held-out viruses (100% family purity; recorded in 0.2.0).

![Accuracy, retired-blind validation, and calibration](figures/fig1_accuracy_and_calibration.png)

*Figure 1 reflects the v0.3.1 benchmark suite; updated v0.4.1 numbers appear in the tables below and in `benchmarks/numbers.json`.*

## Installation

Requires Python 3.10+, a C++20 compiler (GCC 10+ or Clang 12+), and zlib (zlib-ng is auto-detected with automatic zlib fallback). Zero third-party Python runtime dependencies are required.

```bash
pip install littoral
```

For optional translated novel-virus rescue via PARALLAX:

```bash
pip install "littoral[rescue]"
```

Linux builds pass `-fPIE -pie` (`ET_DYN`) and `-ffp-contract=off` (zero FMA). Every OpenMP directive is guarded with `#ifdef _OPENMP` for Apple Clang on macOS. Rebuild pre-0.3.2 `.lit` indexes with `littoral build` to materialize canonical contig ordering (pre-0.3.2 indexes remain readable with a warning).

## Quick Start

```bash
# Build a compact canonical index with human host depletion and AMR genes
littoral build \
  --manifest genomes.tsv \
  --taxonomy taxonomy.tsv \
  --host GRCh38.fa.gz,chm13v2.0.fa.gz \
  --amr AMR_CDS.fa \
  --out clinical.lit \
  --threads 16

# Profile paired-end reads (use --r1 only for SE, HiFi, or ONT)
littoral profile \
  --index clinical.lit \
  --r1 sample_R1.fastq.gz \
  --r2 sample_R2.fastq.gz \
  --out-dir results/ \
  --index-mode auto \
  --emit-unclassified \
  --threads 16
# Optional flags: --index-mode auto|mmap|stream, --alpha 0.01, --alpha-rank 0.05
```

Each run writes `species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, and the output summary JSON atomically (`species.tsv` columns 0–15 are pinned by contract). Output paths refuse symlinks (exit 3); corrupt indexes, duplicate genome IDs, or format overflows exit 2.

```python
import littoral

summary = littoral.profile(
    index="clinical.lit",
    r1="sample_R1.fastq.gz",
    r2="sample_R2.fastq.gz",
    out_dir="results/",
    threads=16,
)
print(summary["n_called_species"], summary["estimated_error_rate"], summary["error_rate_source"])
```

## Method Overview

1. **Canonical indexing and open syncmers:** Target and AMR contigs are normalized to A/C/G/T/N, oriented to `min(seq, revcomp(seq))`, and sorted before extracting canonical open syncmers (k = 23, s = 15, t = 4, w = 9). Host FASTAs stream into the canonical Bloom filter (RC/order invariant).
2. **Host masking and 1:1 decoys:** A cache-line-blocked host Bloom filter (up to 512 MiB) masks host syncmers using 4 MiB overlapping chunks. Every target contig emits a GC-matched reversed decoy.
3. **Collinear chaining and exact EM:** Bounded-bandwidth integer DP chains anchors with `ref_start`/`ref_end` dedup and 1-seed inline OOA traceback (`sketch_pool` keeps `>= 2`-seed chains). Union-Find active-set Cholesky SQP + flop-cost matrix-free PCG targets KKT gap 1e-8 and `N * log1p(gap) < 1e-3` nats (0/19 open eval non-converged).
4. **Unified quality-free error rate:** Fast-path host OOA survival (`O(1/N)` sandwich variance) and microbial containment-vs-OOA gaps combine in log-survival space (Bonferroni `inv_norm_sf` host-vs-`theta_ub`, Cochran–Birge SE). Jensen-corrected Phred survival runs only when neither is identifiable (`quality_unverified`).
5. **Dual ANI and supported-rank calling:** Combines exact 50/50 Strong–Markov OOA survival (projected onto `[ani_jack_lo, ani_jack_hi]` when jackknife disagrees) with fixed 4,096-hash 16-block DTP jackknife containment. A rank (0.95 species, 0.86 genus, 0.78 family) is called only when lower bound, point estimate, and upper bound all clear its cutoff, plus the DTP occupancy GLRT at species rank.

See `METHOD.md` for equations, `CLAIM.md` for contracts and edge regimes, and `C3_CONSTANT_AUDIT.md` for the full 35-constant literal census and 0.5x/2x sweep.

## Benchmarks

### 8,522-Genome Streaming & Convergence (`bb_refseq_8500`, 48.8 GB, 16 threads)

Same-container paired runs on unmodified `bb_refseq_8500/littoral.lit` (48.8 GB, 16-core 128 GiB containers, matched local `st_dev`). Every `v0.4.1` run (`mmap` and `stream`) is 100% byte-identical (`cmp -s`, all 4 TSVs) to `v0.4.0 stream` with `em_converged = True` (0/7 in 0.3.2).

| Dataset (48.8 GB index, 16t) | v0.4.0 stream (RSS / spill / wall) | v0.4.1 stream (RSS / spill / wall) | Spill cut |
|---|---|---|---:|
| Zymo D6300 (8.79M PE) | 2.43 GiB / 24.006 GB / 102.9 s | 1.10 GiB / 0.505 GB / 93.4 s | 47.5x |
| CAMI II marine SR s0 | 1.83 GiB / 19.685 GB / 165.3 s | 1.31 GiB / 2.216 GB / 210.8 s | 8.9x |
| CAMI II marine SR s1 | 1.92 GiB / 20.029 GB / 231.0 s | 1.39 GiB / 2.307 GB / 245.7 s | 8.7x |
| CAMI II marine LR s0 | 1.57 GiB / 15.118 GB / 76.5 s | 1.19 GiB / 2.551 GB / 135.1 s | 5.9x |
| CAMI II strain SR s0 | 3.65 GiB / 16.999 GB / 124.7 s | 1.33 GiB / 1.283 GB / 123.3 s | 13.3x |
| CAMI II strain SR s1 | 3.43 GiB / 15.809 GB / 103.0 s | 1.23 GiB / 1.217 GB / 105.3 s | 13.0x |
| CAMI II strain LR s0 | 1.57 GiB / 6.205 GB / 38.2 s | 1.17 GiB / 1.053 GB / 53.0 s | 5.9x |

### Independent Open Eval Pack (v0.4.1 vs. v0.4.0, 16 CPU threads)

Paired runs on `bb_clinical_2500` (2,506 genomes, 15.3 GB) and `bb_clinical_lso` (2,498 genomes, 15.2 GB) using the frozen `run_eval.py --mode full` harness (19 datasets + nulls) on 16-core, 64 GiB RAM Linux containers (both v0.4.1 and v0.4.0 use the exact same canonical v0.3.2 `.lit` indexes; zero index rebuilds).

| Open Eval Dataset (16 threads) | v0.4.1 Metric | v0.4.0 Metric | v0.4.1 Wall (s) | v0.4.1 RSS (MB) | Notes |
|---|---|---|---|---|---|
| Mean mock F1 (7 mocks) | 0.7500 | 0.7500 | 572.3 | 15217.2 | v0.4.0 wall 528.8 s |
| Mean AMR+ family F1 (4 CDC/FDA) | 0.8862 | 0.8862 | — | — | Exact: 0.674–0.909 |
| ATCC MSA-1003 HiFi (bb2500) | 0.7778 | 0.7778 | 168.1 | 15217.2 | 14/2/6 |
| Zymo D6331 Illumina (bb2500) | 0.8000 | 0.8000 | 46.4 | 15089.5 | 12/1/5 |
| Zymo D6331 HiFi (bb2500) | 0.8387 | 0.8387 | 200.2 | 15135.5 | 13/1/4 (+prophage 2844222) |
| Zymo D6300 ONT (bb2500) | 1.0000 | 1.0000 | 6.6 | 14765.1 | 11/0/0 (L1 0.315) |
| Zymo D6310 PacBio (bb2500) | 0.3333 | 0.3333 | 6.0 | 14767.9 | 2/0/8 |
| LSO same-genus sister FPs (8) | 2 | 2 | — | — | *K. var.* -> 573; *S. mitis* -> 2993430 |
| LSO low-ANI (< 0.90) calls (8) | 0 | 0 | — | — | Zero across all runs |
| `titrate_10m_100p` (of 4) | 4 | 4 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p01pct` (100p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p05pct` (500p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.990 |
| `cami2_patmg_clinical` called | 14 | 14 | — | — | 10/14 confirmed as that species |

- **Nulls in open eval:** Random 100k PE is 0/1, ITS2 amplicon is 0/1, mate-swap is byte-identical. Random PE150 on `core305` gives 0 species, 0 genera, 0 families, and 0 AMR at 1k–250k pairs.
- **Chimeric 30-bp null (`core305`, 10k/100k/1M pairs):** Q40 first-40: 0/0/0 sp., 0/3/10 gen., 2/17/22 fam.; all-305: 0/0/0 sp., 0/0/6 gen., 0/0/34 fam. Q8 first-40: 0/0/0 sp., 0/10/21 gen., 2/19/22 fam.; all-305: 0/0/0 sp., 0/1/6 gen., 0/1/34 fam. (`all305` 1M reads 426,999 to 814).

### Reads Needed for a Species Call (v0.4.1 Supported-Rank Rule)

Minimum reads or pairs needed for a species call in at least 9 of 12 runs (75%; 6 seeds x 2 genomes: *E. coli* and 18.9 Mb *C. neoformans*, uniform divergence, 0 host reads, true qualities; PE150/SE75 at 0.5% error, ONT 2 kb at 10% error). Overall uniform size at true identity 0.94 or below: 1/1,512 (2/252 at exact 0.95).

| True Identity | PE150 (pairs) | SE75 (reads) | ONT 2 kb (10% err, 0 host) |
|---|---|---|---|
| 0.94 (null) | 0/84 | 1/84 | 0/84 |
| 0.96 | 100 (12/12) | 3,000 (11/12) | >10,000 (0/12) |
| 0.97 | 10 (9/12) | 1,000 (12/12) | >10,000 (0/12) |
| 0.98 | 10 (12/12) | 100 (9/12) | >10,000 (7/12) |
| 0.99 | 10 (12/12) | 30 (11/12) | 10,000 (11/12) |
| 1.00 | 10 (12/12) | 30 (12/12) | 10,000 (12/12) |

Without host reads or genome-level depth (`>= 3,000` reads), 10% unverified ONT error cannot be separated from a 90%-ANI relative, so `quality_unverified` widens the lower bound honestly and keeps real-ONT mutated-reference false calls at 0/30.

### Independent Sealed Evaluation (v0.3.0 Baseline, Aggregate-Only)

Measured on `littoral==0.3.0` (v0.4.0 sealed aggregate refresh and updated figure plates are queued alongside v0.5.0; zero dataset identifiers; paired taxonomic aggregate mixes species F1 on 7 datasets and family F1 on 3 lacking species truth; `tie_tol = 0.01`):

- **Matched-DB vs. Sylph (2,506-gen DB, n = 10):** 3W/4T/3L (mean F1 0.4759 vs. 0.4878, delta -0.0118, 95% CI -0.1092 to +0.1057; dropping 1 shared BioSample: 3W/3T/3L, -0.0131).
- **Matched-DB vs. Sylph (8,522-gen DB, n = 7):** 3W/2T/2L (mean F1 0.5610 vs. 0.5025, delta +0.0585, 95% CI -0.0541 to +0.2258).
- **Matched-DB vs. Kraken2 c = 0.1 (2,506-gen DB, n = 10, host excluded):** 7W/0T/3L (mean F1 0.4759 vs. 0.3657, delta +0.1103, 95% CI -0.0832 to +0.3087; drop shared BioSample: 6W/0T/3L, +0.0855).
- **Cross-DB marker-gene profilers (8,522-gen DB, n = 5):** 0W/0T/5L vs. MetaPhlAn4 (0.5854 vs. 0.7338, delta -0.1484, 95% CI -0.2063 to -0.0871) and 0W/1T/4L vs. mOTUs3 (0.5854 vs. 0.6681, delta -0.0827, 95% CI -0.1501 to -0.0297).
- **AMR and spike-in controls:** AMR (n = 4) trailed KMA on 3/4 for exact F1 (0.6538 vs. 0.6705; family F1 0.7838 vs. 0.7973, 1W/1T/2L). On a 99.9%-background spike, 2/2 targets with 0 non-bg FPs in 7.06 s (Sylph 2/2 in 9.51 s, Kraken2 2/2 + 1 FP in 32.83 s). Targeted-gene rejection: 2/3 zero-call (Sylph 3/3, Kraken2 0/3).

---

Paired warm-cache CPU runs used 16 threads on 16-core, 64 GiB RAM x86_64 Linux containers (GCC/zlib binary SHA-256 `07c1eee3697f3414...`; GCC/zlib-ng `b7083e4beb4ac87d...`; matched `st_dev = 19`, center-byte mmap probe 2.0 MB). LITTORAL includes GRCh38 + T2T-CHM13v2.0 (6.22 Gb); Sylph is microbe-only. Every value comes from `benchmarks/numbers.json`.

### Retired v0.3.0 Blind Cohort (Re-Evaluated in v0.4.1)

These 18 ENA WGS runs were evaluated once as a single-shot blind cohort in v0.3.0; v0.4.1 re-evaluates the now-retired cohort on canonical `.lit` indexes (not a fresh blind draw).

| Retired Cohort (305-gen DB, 16t) | v0.4.1 F1 / Confirmed | v0.4.1 Total / Calls | v0.4.1 L1 | v0.4.0 | v0.2.0 | Sylph (no host) |
|---|---|---|---|---|---|---|
| Miller 2019 CSF v3 (8 runs) | 39 | 44 | — | 39/44 | 53/53† | 21 |
| Langelier 2018 resp. TA.311 (1 run) | — | 4 | — | 4 | 5/5† | 2 |
| Gu 2021 Illumina body fluid (5 runs) | — | 3 | — | 3 | 7/9† | 0 |
| ATCC MSA-1003 HiFi (SRR9202034, 30k)*‡ | 0.923 | 18/1/2 | 0.102 | 0.923 (0.102) | 0.900 (0.101) | 0.824 |
| ATCC MSA-1002 rep 5 (`SRR11487905`, PE)‡ | 0.905 | 19/3/1 | 0.204 | 0.905 (0.204) | 0.905 (0.211) | 0.974 |
| Zymo rep 3 (`SRR11487944`, PE) | 0.857 | 9/2/1 | 0.291 | 0.857 (0.291) | 0.857 (0.289) | 0.947 |
| Zymo HMW R10.4 (`ERR7287988`, 50k)* | 0.857 | 6/0/2 | 0.706 | 0.857 (0.706) | 0.800 (0.702) | 0.933 |

- **Competitive clinical confirmation (CSF v3):** Against 8,821 genomes (`AS1 - AS2 >= 10`, `blen >= 40`, `>= 3` decisive reads), 39/44 CSF v3 calls are confirmed (median identity >= 0.95; 5 other species wins, 0 diverged < 0.95, 0 undetermined). `†`Earlier non-competitive >= 3 aligned reads counted relatives as confirmed.
- **Retired mocks (vs. 0.4.0):** ATCC MSA-1003 HiFi 30k holds 0.923 (0.3.1: 0.900); rep 5 is 0.905 (0.4.0: 0.905; 19/3/1, +*H. mulieris* 2885357); Zymo rep 3 holds 0.857; Zymo HMW R10.4 holds 0.857 (6/0/2, 0 FPs). `*`Prefix slices; `‡`copy-weighted taxonomic L1.

### Core and Prior Held-Out Mock Benchmarks

Interleaved 3-repeat paired warm-cache medians at 16 threads (matched `st_dev = 19`; Sylph column retained from prior 32-core host as reference `*`).

| Mock Benchmark (16 CPU threads) | v0.4.1 F1 | v0.4.1 L1 | v0.4.1 RSS (MB) | v0.4.1 Wall (s) | v0.4.0 Wall (s) | Sylph Wall (s)* |
|---|---|---|---|---|---|---|
| Zymo D6300 305-gen (8.79M PE, 9/0/1) | 0.947 | 0.273 | 1849.3 | 13.25 | 13.18 | 10.52 |
| Zymo D6300 1,005-gen (+*B. spiz.*, 10/0/0) | 1.000 | 0.105 | 5514.8 | 19.98 | 20.81 | — |
| Zymo D6310 staggered (47.8M PE, 7/0/3) | 0.824 | 0.037 | 1837.0 | 42.66 | 42.34 | 33.50 |
| ATCC MSA-1003 (5.0M PE, 20/3/0)† | 0.930 | 0.404 | 1811.9 | 4.85 | 4.91 | 6.31 |
| ATCC MSA-1002 even (20 sp., 19/0/1) | 0.974 | — | 1726.8 | 3.03 | 2.88 | 2.06 |
| Zymo alt MiSeq 305-gen (10 sp., 9/1/1) | 0.900 | 0.287 | 1716.3 | 2.08 | 2.06 | 1.43 |
| Zymo alt MiSeq 1,005-gen (10/1/0) | 0.952 | 0.181 | 5326.1 | 2.74 | 2.67 | — |
| HMP Mock B even SE (20 bact., 19/4/1) | 0.884 | — | 1712.7 | 5.37 | 5.54 | 4.79 |
| ONT mock metagenome (5/2/0) | 0.833 | 0.054 | 1954.9 | 5.26 | 5.42 | 3.58 |
| PacBio HiFi mock metagenome (2/0/0) | 1.000 | 0.040 | 1839.8 | 2.8 | 2.82 | 1.37 |

- **Zymo D6300 and D6310:** D6300 hits 10/0/0 on 1,005 genomes (L1 0.105 vs. 0.3.1 0.110). D6310 hits 7/0/3 with L1 0.037 (down from 0.3.1 0.044; Sylph 0.044). Zymo alt 1,005-gen rises from 0.870 to 0.952 (10/1/0, only PhiX extra).
- **ATCC MSA-1003 (`†`copy-number truth):** Copy-weighted taxonomic L1 is 0.0523 (vs. 0.3.1 0.0527); *S. odontolytica* (1660) is recovered in v0.4.0 (20/3/0, recall 1.0, F1 0.930 vs. 0.3.2 0.905).
- **Long-read mocks:** ONT L1 is 0.054 (0/5 FN; Sylph 0.400). HiFi L1 is 0.040 (2/0/0; Sylph 0.002).

### Ultra-Low-Abundance Clinical Spike-In Ladder (1M HG002 Pairs)

Equal pairs of real *S. pneumoniae*, *N. meningitidis*, and HSV-1 spiked into 1M real HG002 human pairs (16 CPU threads, warm cache, 3-repeat medians).

| Spike Level (pairs / pathogen) | v0.4.1 TP | v0.4.1 FP | v0.4.1 RSS (MB) | v0.4.1 Wall (s) | Sylph TP/FP | Kraken2 c=0.1 TP/FP |
|---|---|---|---|---|---|---|
| Spike 10 pairs (0.001%) | 3 | 0 | 1381.0 | 1.68 | 0/0 | 3/0 |
| Spike 25 pairs (0.0025%) | 3 | 0 | 1576.3 | 1.72 | 0/0 | 3/1 |
| Spike 100 pairs (0.01%) | 3 | 0 | 1656.8 | 1.6 | 1/0 | 3/2 |
| Spike 1000 pairs (0.1%) | 3 | 0 | 1680.6 | 1.71 | 3/0 | 3/5 |

On the 1,005-genome index, the 25-pair spike runs in 1.78 s warm cache (0.4.0 median 1.76 s) and 3372.6 MB RSS (3/3 TP, 0 FP).

### Null Controls, Depth Ladders, Prior Clinical Sets, Strains, and AMR

- **Host and adversarial nulls:** 0 algorithmic false species on all 9 controls (HG002 ILMN 99.995%, HiFi 100.0%, ONT 94.3%; HG008 96.5% with 1 confirmed *C. acnes*; random 50k; 10 kb island; ILMN/ONT 16S; 5 novel viruses).
- **Amplicon and rising-depth nulls:** Zymo ONT 16S (`SRR8029984`) gives 0 calls in 2.16 s. The 8-point rising-depth null (HG002 1k–500k, random DNA 1k–250k) gives 0 false species, 0 false genera, and 0 false AMR.
- **Sample-composition and PCR-dup host null:** Disjoint *K. pneumoniae* + *P. aeruginosa* 5k-pair union yields exact set equality (0 added, 0 lost); 100k Q40 noise pairs and 500k HG001 pairs leave `eps` undiluted; 10x PCR-duplicated host (500x10 vs. 5,000) shifts `eps_host` by 0.00020 (0.00188 vs. 0.00168).
- **Depth ladders (30–100k pairs, 37 runs each):** *E. coli* K-12 is 37/37. Absent *Salmonella* is 1/37 (1/22 at 1,000+); absent *L. innocua* is 11/37 (2/22 at 1,000+, 1/17 at 3,000+; unfiltered 28/37), down from 17/37 in 0.3.1.
- **Prior clinical cohorts (vs. 0.3.2 / 0.3.1):** CSF v1: 81/93 competitively confirmed (0.3.2: 79/91; 0.3.1: 96/156; non-comp. 93/93). CSF v2: 113/113 (0.3.2: 112/112; 0.3.1: 160/168). Gu ONT: 3/3 (0.3.2: 3/3; 0.3.1: 5/6).
- **AMR and PARALLAX rescue:** `SRR12707110` yields 58 AMR loci incl. *bla*KPC-3 in 1.59 s (0.4.0 median 1.6 s; KMA 52 in 5.07 s). Uniform full-file `SRR12707110` ladder (10–1,000 pairs) calls *K. pneumoniae* at 8/8 depths (ANI 0.996–0.999). PARALLAX rescue: 6,633/9,914 viral reads (0.2.0).

![Systems scaling, speedup, and ecosystem benchmarks](figures/fig2_systems_scaling_and_ecosystem.png)

*Figure 2 reflects the v0.3.1 scaling plate; see the 48.8 GB streaming table and paired tables for v0.4.1 speed, RSS, and spill.*

### Reference Build Scaling (16 CPU Threads)

Interleaved 3-repeat paired warm-cache builds on 16-core, 64 GiB RAM Linux containers (median shown; v0.4.1 leaves the v0.3.2/v0.4.0 canonical build path untouched; build timings come from v0.3.2 canonical builds). Incumbent rows (`*`) come from an earlier 32-core host.

| Reference Build (+GRCh38 + CHM13v2.0 = 6.22 Gb) | Build Wall (s) | Build RSS (MB) | Index (MB) |
|---|---|---|---|
| LITTORAL v0.4.1 — C. neoformans (18.9 Mb, no host) | 1.00 | 133.4 | — |
| LITTORAL v0.4.0 — *C. neoformans* (18.9 Mb, no host) | 1.00 | 133.4 | — |
| LITTORAL v0.4.1 — 30 gen. + AMR | 17.82 | 976.2 | 716.4 |
| LITTORAL v0.4.1 — 305 gen. + AMR | 35.30 | 1873.2 | 1694.5 |
| LITTORAL v0.4.1 — 1,005 gen. + AMR (9.87 Gb) | 96.30 | 1955.8 | 5455.1 |
| LITTORAL v0.4.0 — 30 gen. + AMR | 17.82 | 976.2 | 716.4 |
| LITTORAL v0.4.0 — 305 gen. + AMR | 35.30 | 1873.2 | 1694.5 |
| LITTORAL v0.4.0 — 1,005 gen. + AMR (9.87 Gb) | 96.30 | 1955.8 | 5455.1 |
| Kraken2* — 305 gen. (+host) | 1121.1 | 7353.5 | 6128.3 |
| Kraken2* — 1,005 gen. (+host) | 2029.6 | 11842.8 | 11032.9 |
| Sylph* — 1,005 gen. (no host) | 2.1 | 565.3 | 142.0 |
| Metabuli* — 305 gen. (no host) | 106.6 | 68096.9 | 4113.9 |

## Limitations

- **Zero tuning knobs, not zero constants:** 17 open constant-cliff rows remain across the 35-constant sweep (`MIN_UNIFORMITY_RAW`, `Z_99`, and `Z_99_HOST_GATE` removed in 0.4.0; `TOL_NATS` is 0/0/0/0 flat) plus 2 configurable declared levels: `--alpha` (0.01) and `--alpha-rank` (0.05; both normal and 16-block jackknife bounds scale dynamically via `inv_norm_sf` / `inv_t_sf`).
- **32-bit directory limit and per-genome build RAM:** `FORMAT_VERSION = 2` supports up to about 4.29B unique keys (exit 2 above limit; 64-bit Format v3 planned for 0.5.0). `build` holds one genome's contigs in RAM at a time to canonicalize and sort (18.9 Mb genome: 100.7 to 133.4 MB).
- **Mosaic / conserved-block relatives:** A genome sharing 31% of bins at 0.95 local identity (true containment ~0.903) can pass independent breadth and local identity gates at low-to-moderate depth because expected breadth scales by 0.95^23 = 0.307, until depth enables `ani_jack` rejection.
- **Unverified quality at low depth:** Without host reads or sufficient depth (`>= 1` jackknife genome), error rate falls back to `quality_unverified` and widens the lower bound back to zero error (limiting low-depth ONT sensitivity; see reads-needed table above).
- **Pre-0.3.2 indexes:** Indexes built before 0.3.2 remain readable (emitting a stderr warning and `index_canonical_contigs: false`) but stay contig-order and strand dependent until rebuilt.
- **Streaming spill & downstream heap:** `stream` mode uses 0.505–2.55 GB unlinked temp spill on 48.8 GB indexes and 1.10–1.39 GiB peak RSS; `stream` refuses reads with syncmer positions `>= 2^24` (see Known issues).
- **Cross-species collapse and saturation:** Keys shared by >512 postings collapse to one representative per species. `unique_reads` saturates near 786,432 fragments per genome. Reverse-decoy q-values are not real-world FDRs. No MAG binning.

## License

Apache-2.0. See `LICENSE` and `CITATION.cff`.
