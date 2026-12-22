# LITTORAL

**Zero-tuning clinical metagenomics profiler with read-once low-RAM streaming, certified EM, pathogen detection, strain resolution, and AMR profiling.**

LITTORAL profiles paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads in one unified C++20/Python core. It pairs canonical open-syncmer indexing and built-in human host depletion with collinear chaining, certified active-set/matrix-free EM, 1:1 decoy FDR, and dual ANI estimation.

## What's new in 0.7.0 (vs. 0.6.0)

- **Unified per-tile core & `v3_qd` `KeySpool`:** Collapsed triplicated `profile_reads` into one per-tile pipeline (-1,997 LOC before new features; -310 net vs. 0.6.0). Cuts 18.15 GB HiFi `stream` on 25.30 GB `--query-side-decoys` from 12.61 GiB / 939.7 s (0.5.0) to **1.68 GiB** / **456.7 s** (`zlib-ng` **398.8 s**, `cmp -s`).
- **Block-free NB occupancy (`dtnb_occupancy_log_glrt`):** Circular semicircular-arc dispersion (`OCC_NB_ARC_FRAC = 0.5`, 0/0/0/0 flat) + Picard LTV bound (0 species/taxonomy on sparse spikes) + symmetric target–decoy NB GLRT. Lifts `zymo_d6310_pacbio` 3/0 to **6/0 (0.750**, beats Sourmash 0.706) and open-eval mean mock F1 0.7683 to **0.8095** (0 added FPs; Sylph leads 7-mock mean at 0.842).
- **Parallel Pass-3 gzip replay:** Capped checkpoint grid (<=2,048, ~86 MiB) + XXH64/`zng_crc32_z` digests (600/600 dev-study bit-flips refused on both `zlib` & `zlib-ng`) speeds 6/7 48.8 GB `stream` runs (paired `marine_sr_s0` 211.1 to **160.8 s** `zlib` / 184.0 to **161.2 s** `zlib-ng`; HiFi 445.2 to **391.4 s**).
- **OOM safety, CI SHA-256 pin & 61-constant `C3`:** Catches `std::system_error` (0/81 aborts in dev `RLIMIT_AS` sweep), pins `zlib-ng` tarball SHA-256 in CI, expands `C3` to **61** constants across 20 inputs (20 open, 36 flat, 2 CLI, 3 rank), updates sealed metrics to 0.6.0 Slot 2/8, refreshes both plates, and passes **127/127** pytest.

## Known issues (0.7.0)

- **`zymo_d6310_pacbio` L1 (0.216 to 0.710):** Recovering *E. coli*, *S. enterica*, and *B. spizizenii* (6/0, F1 **0.750**) exposes SMRTbell subread stacking in `em_reads` (`minimap2` shares give L1 0.404; `sp_abund_scale` scales *L. monocytogenes*). All 18 other `bb_eval` datasets keep identical calls/scores (NB `breadth_exp`/`uniformity_ratio`).
- **Minor open 8,522 dip (-0.0042) vs. sealed 8,522 gain (+0.0021):** In independent 0.6.0 evaluation, open 8,522 moved 0.7557 to 0.7515 (0W/10T/2L: `zymo_d6331_ilmn` 0.9032 to 0.8750, `cami2_strain_sr_s1` 0.5789 to 0.5641, marine -0.0060/-0.0013) while sealed 8,522 rose 0.5722 to **0.5743** (+0.0718 over Sylph) and sealed strain mix jumped 0.6667 to **1.0000** (L1 0.400 to 0.113).
- **`D6331` HiFi Pass-1 inflate & FIFO `stream`:** Parallel Pass-3 eliminates 98% of Pass-3 stall on 18.15 GB HiFi while ~49 s stays in single-member Pass 1 (-53.8 s `zlib`, -11.7 s `zlib-ng`). Non-regular FIFO/pipe inputs in `stream` spill surviving fragments via unlinked `FifoSurvSpool` (`mmap` stays zero-spill).
- **`cdcfda_ec` naming & primer-fixed amplicons:** Two DB-symbol mismatches keep frozen-string `EC` at 0.783 exact / 0.826 family (diagnostic accession `EC` 0.851; sealed AMR exact beats KMA **0.7348 vs. 0.6705** 4W/0T/0L). Real (0/6), tiled (0/16), and rRNA operons (0/21) give 0 calls; non-homologous primer panels need opt-in `--min-raw-uniformity`.
- **Remaining LSO sister calls (2 of 8), prophage & HGT:** Held-out *K. variicola* calls *K. pneumoniae* (573) and *S. mitis* calls *S. parapneumoniae* (2993430; both >0.95 ANI). `zymo_d6331_hifi` calls *E. coli*'s prophage `Peduovirus P24E6b` (2844222). Synthetic 4 kb 100%-junction HGT at 10% error drops 2 to 0 (5/6 HGT stay 2/2).

## Highlights

- **Zero dataset-specific tuning:** Only I/O paths, thread count, `--index-mode`, opt-in `--query-side-decoys` (build), optional outputs, and declared statistical levels (`--alpha`, `--alpha-rank`, opt-in `--min-raw-uniformity` default 0) are exposed; unknown flags exit 2.
- **Drop-in Format v2 compatibility:** Reuses all v0.3.2 canonical `.lit` indexes (including 48.8 GB `bb_refseq_8500`) without rebuilding; 100% SHA-256 build invariance verified up to 2,506 genomes (15.01 GB Format v3).
- **Competitive clinical precision (8,821 genomes, `AS1 - AS2 >= 10`, `blen >= 40`):** CSF v1 holds 82/95 (86.3%, 13 other-wins), CSF v3 holds 41/47 (87.2%, 6 other-wins), and `patmg` holds 12/16 (up from 81/93, 39/44, and 10/14 in 0.5.0).
- **Stronger mock accuracy and abundance:** ATCC MSA-1003 recovers 1660 (0.905 to 0.930, 20/3/0); Zymo D6310 L1 is 0.037 (Sylph: 0.044); ATCC MSA-1002 even is 0.974 (19/0/1, 0 FPs); Zymo D6300 1,005-gen is 1.000 (10/0/0, L1 0.105).
- **Adversarial streaming integrity:** 156/156 Format v3 header/padding + 232/232 Format v2 static bit-flips refused, 5/5 column-boundary `shim.c` probes verified read-once, `prefix[2^b] == n_keys` enforced on open in `mmap` and at end of directory pass in `stream`, forced-spill `EFBIG` harness exits 2 with 0 leftover files, and `mmap == stream` is byte-identical across all tested runs.
- **Strict determinism:** Zero RNG. All four TSVs are byte-identical across threads (1, 4, 16), GCC and Clang (0 FMA via `-ffp-contract=off`), `mmap` and `stream`, 10 read shuffles, full 8.79M-pair mate swaps, and SE reverse complements.
- **Optional novel-virus rescue:** Hands unclassified reads to PARALLAX (`littoral rescue`), recovering 6,633/9,914 reads across 5 held-out viruses (100% family purity; recorded in 0.2.0).

![Accuracy, retired-blind validation, and calibration](figures/fig1_accuracy_and_calibration.png)

*Figure 1: LITTORAL v0.7.0 open benchmarks (Kraken2 at confidence 0.1), independent sealed Slot 2/8 (v0.6.0 baseline) accuracy, AMR exact-allele resolution, and 5-class null calibration — rendered directly from `benchmarks/numbers.json`.*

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

See `METHOD.md` for equations, `CLAIM.md` for contracts and edge regimes, and `C3_CONSTANT_AUDIT.md` for the full 61-constant C3 perturbation audit and 0.5x/2x sweep.

## Benchmarks

### 8,522-Genome Streaming & Convergence (`bb_refseq_8500`, 48.8 GB, 16 threads)

Same-container paired runs on unmodified `bb_refseq_8500/littoral.lit` (48.8 GB, 16-core 128 GiB containers, matched local `st_dev`). Every `v0.7.0 stream` run is 100% byte-identical (`cmp -s`, all 4 TSVs) to `v0.7.0 mmap` with `em_converged = True` (0/7 in 0.3.2).

| Dataset (48.8 GB index, 16t) | v0.6.0 stream (RSS / spill / wall) | v0.7.0 stream (RSS / spill / wall) | Spill cut |
|---|---|---|---:|
| Zymo D6300 (8.79M PE) | 1.10 GiB / 0.528 GB / 100.0 s | 1.27 GiB / 0.528 GB / 96.7 s | 1.0x |
| CAMI II marine SR s0 | 1.32 GiB / 2.243 GB / 220.9 s | 1.45 GiB / 2.243 GB / 168.6 s | 1.0x |
| CAMI II marine SR s1 | 1.44 GiB / 2.336 GB / 182.5 s | 1.58 GiB / 2.336 GB / 161.0 s | 1.0x |
| CAMI II marine LR s0 | 1.19 GiB / 2.552 GB / 134.5 s | 1.21 GiB / 2.552 GB / 104.4 s | 1.0x |
| CAMI II strain SR s0 | 1.22 GiB / 1.358 GB / 130.0 s | 1.33 GiB / 1.358 GB / 123.2 s | 1.0x |
| CAMI II strain SR s1 | 1.18 GiB / 1.280 GB / 106.9 s | 1.19 GiB / 1.280 GB / 107.3 s | 1.0x |
| CAMI II strain LR s0 | 1.18 GiB / 1.055 GB / 58.2 s | 1.18 GiB / 1.055 GB / 43.4 s | 1.0x |

### Independent Open Eval Pack (v0.7.0 vs. v0.6.0, 16 CPU threads)

Paired runs on `bb_clinical_2500` (2,506 genomes, 15.3 GB) and `bb_clinical_lso` (2,498 genomes, 15.2 GB) using the frozen `run_eval.py --mode full` harness (19 datasets + nulls) on 16-core, 64 GiB RAM Linux containers (both v0.7.0 and v0.6.0 use the exact same canonical v0.3.2 `.lit` indexes; zero index rebuilds).

| Open Eval Dataset (16 threads) | v0.7.0 Metric | v0.6.0 Metric | v0.7.0 Wall (s) | v0.7.0 RSS (MB) | Notes |
|---|---|---|---|---|---|
| Mean mock F1 (7 mocks) | 0.8095 | 0.7683 | 681.6 | 15285.5 | v0.6.0 wall 620.1 s |
| Mean AMR+ family F1 (4 CDC/FDA) | 0.8877 | 0.8877 | — | — | Exact: 0.765–0.938 (KMA 0.899 fam / 0.861 exact) |
| ATCC MSA-1003 HiFi (bb2500) | 0.7778 | 0.7778 | 203.6 | 15285.5 | 14/2/6 |
| Zymo D6331 Illumina (bb2500) | 0.8000 | 0.8000 | 51.3 | 15183.8 | 12/1/5 |
| Zymo D6331 HiFi (bb2500) | 0.8387 | 0.8387 | 235.5 | 15212.9 | 13/1/4 (+prophage 2844222) |
| Zymo D6300 ONT (bb2500) | 1.0000 | 1.0000 | 7.5 | 14796.7 | 11/0/0 (L1 0.315) |
| Zymo D6310 PacBio (bb2500) | 0.7500 | 0.4615 | 7.1 | 14813.2 | 6/0/4 (L1 0.710; beats Sourmash 0.706) |
| LSO same-genus sister FPs (8) | 2 | 2 | — | — | *K. var.* -> 573; *S. mitis* -> 2993430 |
| LSO low-ANI (< 0.90) calls (8) | 0 | 0 | — | — | Zero across all runs |
| `titrate_10m_100p` (of 4) | 4 | 4 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p01pct` (100p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p05pct` (500p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.990 |
| `cami2_patmg_clinical` called | 16 | 16 | — | — | 12/16 confirmed as that species |

- **Nulls in open eval:** Random 100k PE is 0/1, ITS2 amplicon is 0/1, mate-swap is byte-identical. Random PE150 on `core305` gives 0 species, 0 genera, 0 families, and 0 AMR at 1k–250k pairs.
- **Chimeric 30-bp null (`core305`, 10k/100k/1M pairs):** Q40 first-40: 0/0/0 sp., 0/3/10 gen., 2/17/22 fam.; all-305: 0/0/0 sp., 0/0/5 gen., 0/0/33 fam. Q8 first-40: 0/0/0 sp., 0/10/21 gen., 2/19/22 fam.; all-305: 0/0/0 sp., 0/1/5 gen., 0/1/33 fam. (`all305` 1M reads 426,999 to 814).

### Reads Needed for a Species Call (v0.7.0 Supported-Rank Rule)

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

### Independent Sealed Evaluation (0.6.0 Baseline, Slot 2/8, Aggregate-Only)

Measured on published `littoral==0.6.0` (slot 2/8, `PASS_NO_STRIKE`; 0.7.0 sealed evaluation pending; zero dataset identifiers; paired taxonomic aggregate mixes species F1 on 7 datasets and family F1 on 3 lacking species truth; `tie_tol = 0.01`):

- **Sealed AMR exact-allele F1 (n = 4):** **0.7348 vs. KMA 0.6705** (**4W/0T/0L**, delta **+0.0644**, 95% CI excludes 0; up from 0.6770 in 0.4.0 and 0.6538 in 0.3.0). Family F1 **0.7860** vs. KMA 0.7973 (0W/2T/2L, CI spans 0; up from 0.7773 in 0.4.0).
- **Sealed imbalanced 2-strain mixture (n = 1):** Within-species F1 **1.0000** (up from 0.6667 in 0.4.0 / Sylph) and L1 **0.1131** (3.5x lower than 0.4000 in 0.4.0 / Sylph).
- **Large-DB `KeySpool` `stream` (48.8 GB, n = 10):** **10/10** byte-identical to `mmap`; scored-community peak RSS **1.10–1.79 GiB** (vs. 45.73–48.80 GiB `mmap`), cutting worst-case all-10 peak RSS **8.0x** from 14.37 GiB (0.4.0) to **1.79 GiB**.
- **Matched-DB taxonomy:** 2,506-gen DB (n = 10): **0.5226** vs. Sylph 0.4878 (**3W/6T/1L**, +0.0349) and Kraken2 c = 0.1 0.3657 (**7W/1T/2L**, +0.1570). 8,522-gen DB (n = 7): **0.5743** (+0.0021 vs. 0.4.0) vs. Sylph 0.5025 (**4W/2T/1L**, +0.0718). Cross-DB marker profilers (n = 5): 0.5878 vs. MetaPhlAn4 0.7338 (0W/0T/5L) and mOTUs3 0.6681 (0W/1T/4L; reflects database size).
- **Controls & convergence:** **36/36** primary + **10/10** `stream` converged (0 cap hits, 0 NaN/Inf, **0** low-ANI <0.90), 5/5 nulls PASS (0/7 Class 5 on 48.8 GB), 99.9% spike **2/2 hits / 0 non-bg FP** (99.61% depletion), and targeted-gene rejection **2/3** on 2,506 & **2/3** on 8,522 (up from 1/3 in 0.4.0; Sylph 3/3; Kraken2 0/3).

---

Paired warm-cache CPU runs used 16 threads on 16-core, 64 GiB RAM Linux containers (GCC/zlib binary SHA-256 `a0fb59b57e5866d0...`; GCC/zlib-ng `9350c8609e55282f...`; matched `st_dev = 19`, center-byte mmap probe 2.0 MB). LITTORAL includes GRCh38 + T2T-CHM13v2.0 (6.22 Gb); Sylph is microbe-only. Every value comes from `benchmarks/numbers.json`.

### Retired v0.3.0 Blind Cohort (Re-Evaluated in v0.7.0)

These 18 ENA WGS runs were evaluated once as a single-shot blind cohort in v0.3.0; v0.7.0 re-evaluates the now-retired cohort on canonical `.lit` indexes (not a fresh blind draw).

| Retired Cohort (305-gen DB, 16t) | v0.7.0 F1 / Confirmed | v0.7.0 Total / Calls | v0.7.0 L1 | v0.6.0 | v0.2.0 | Sylph (no host) |
|---|---|---|---|---|---|---|
| Miller 2019 CSF v3 (8 runs) | 41 | 47 | — | 41/47 | 53/53† | 21 |
| Langelier 2018 resp. TA.311 (1 run) | — | 4 | — | 4 | 5/5† | 2 |
| Gu 2021 Illumina body fluid (5 runs) | — | 3 | — | 3 | 7/9† | 0 |
| ATCC MSA-1003 HiFi (SRR9202034, 30k)*‡ | 0.947 | 18/0/2 | 0.102 | 0.947 (0.102) | 0.900 (0.101) | 0.824 |
| ATCC MSA-1002 rep 5 (`SRR11487905`, PE)‡ | 0.905 | 19/3/1 | 0.204 | 0.905 (0.204) | 0.905 (0.211) | 0.974 |
| Zymo rep 3 (`SRR11487944`, PE) | 0.857 | 9/2/1 | 0.291 | 0.857 (0.291) | 0.857 (0.289) | 0.947 |
| Zymo HMW R10.4 (`ERR7287988`, 50k)* | 0.857 | 6/0/2 | 0.706 | 0.857 (0.706) | 0.800 (0.702) | 0.933 |

- **Competitive clinical confirmation (CSF v3):** Against 8,821 genomes (`AS1 - AS2 >= 10`, `blen >= 40`, `>= 3` decisive reads), 41/47 CSF v3 calls are confirmed (median identity >= 0.95; 6 other species wins, 0 diverged < 0.95, 0 undetermined). `†`Earlier non-competitive >= 3 aligned reads counted relatives as confirmed.
- **Retired mocks (vs. 0.6.0):** ATCC MSA-1003 HiFi 30k holds 0.947 (0.3.1: 0.900); rep 5 is 0.905 (0.6.0: 0.905; 19/3/1, +*H. mulieris* 2885357); Zymo rep 3 holds 0.857; Zymo HMW R10.4 holds 0.857 (6/0/2, 0 FPs). `*`Prefix slices; `‡`copy-weighted taxonomic L1.

### Core and Prior Held-Out Mock Benchmarks

Interleaved 3-repeat paired warm-cache medians at 16 threads (matched `st_dev = 19`; Sylph column retained from prior 32-core host as reference `*`).

| Mock Benchmark (16 CPU threads) | v0.7.0 F1 | v0.7.0 L1 | v0.7.0 RSS (MB) | v0.7.0 Wall (s) | v0.6.0 Wall (s) | Sylph Wall (s)* |
|---|---|---|---|---|---|---|
| Zymo D6300 305-gen (8.79M PE, 9/0/1) | 0.947 | 0.273 | 1886.9 | 12.41 | 11.66 | 10.52 |
| Zymo D6300 1,005-gen (+*B. spiz.*, 10/0/0) | 1.000 | 0.105 | 5559.5 | 18.0 | 18.75 | — |
| Zymo D6310 staggered (47.8M PE, 7/0/3) | 0.824 | 0.037 | 1886.8 | 36.78 | 40.25 | 33.50 |
| ATCC MSA-1003 (5.0M PE, 20/3/0)† | 0.930 | 0.404 | 1839.0 | 4.89 | 4.67 | 6.31 |
| ATCC MSA-1002 even (20 sp., 19/0/1) | 0.974 | — | 1761.6 | 2.75 | 2.75 | 2.06 |
| Zymo alt MiSeq 305-gen (10 sp., 9/1/1) | 0.900 | 0.287 | 1750.3 | 2.0 | 1.93 | 1.43 |
| Zymo alt MiSeq 1,005-gen (10/1/0) | 0.952 | 0.181 | 5361.3 | 2.55 | 2.44 | — |
| HMP Mock B even SE (20 bact., 19/4/1) | 0.884 | — | 1743.1 | 4.8 | 4.71 | 4.79 |
| ONT mock metagenome (5/2/0) | 0.833 | 0.054 | 2010.0 | 4.66 | 4.94 | 3.58 |
| PacBio HiFi mock metagenome (2/0/0) | 1.000 | 0.040 | 1894.5 | 2.57 | 2.43 | 1.37 |

- **Zymo D6300 and D6310:** D6300 hits 10/0/0 on 1,005 genomes (L1 0.105 vs. 0.3.1 0.110). D6310 hits 7/0/3 with L1 0.037 (down from 0.3.1 0.044; Sylph 0.044). Zymo alt 1,005-gen rises from 0.870 to 0.952 (10/1/0, only PhiX extra).
- **ATCC MSA-1003 (`†`copy-number truth):** Copy-weighted taxonomic L1 is 0.0523 (vs. 0.3.1 0.0527); *S. odontolytica* (1660) is recovered since v0.4.0 (20/3/0, recall 1.0, F1 0.930 vs. 0.3.2 0.905).
- **Long-read mocks:** ONT L1 is 0.054 (0/5 FN; Sylph 0.400). HiFi L1 is 0.040 (2/0/0; Sylph 0.002).

### Ultra-Low-Abundance Clinical Spike-In Ladder (1M HG002 Pairs)

Equal pairs of real *S. pneumoniae*, *N. meningitidis*, and HSV-1 spiked into 1M real HG002 human pairs (16 CPU threads, warm cache, 3-repeat medians).

| Spike Level (pairs / pathogen) | v0.7.0 TP | v0.7.0 FP | v0.7.0 RSS (MB) | v0.7.0 Wall (s) | Sylph TP/FP | Kraken2 c=0.1 TP/FP |
|---|---|---|---|---|---|---|
| Spike 10 pairs (0.001%) | 3 | 0 | 1431.6 | 1.52 | 0/0 | 3/0 |
| Spike 25 pairs (0.0025%) | 3 | 0 | 1627.2 | 1.65 | 0/0 | 3/1 |
| Spike 100 pairs (0.01%) | 3 | 0 | 1706.0 | 1.42 | 1/0 | 3/2 |
| Spike 1000 pairs (0.1%) | 3 | 0 | 1710.9 | 1.55 | 3/0 | 3/5 |

On the 1,005-genome index, the 25-pair spike runs in 1.59 s warm cache (0.6.0 median 1.61 s) and 3419.8 MB RSS (3/3 TP, 0 FP).

### Null Controls, Depth Ladders, Prior Clinical Sets, Strains, and AMR

- **Host and adversarial nulls:** 0 algorithmic false species on all 9 controls (HG002 ILMN 99.995%, HiFi 100.0%, ONT 94.3%; HG008 96.5% with 1 confirmed *C. acnes*; random 50k; 10 kb island; ILMN/ONT 16S; 5 novel viruses).
- **Amplicon and rising-depth nulls:** Zymo ONT 16S (`SRR8029984`) gives 0 calls in 2.11 s. The 8-point rising-depth null (HG002 1k–500k, random DNA 1k–250k) gives 0 false species, 0 false genera, and 0 false AMR.
- **Sample-composition and PCR-dup host null:** Disjoint *K. pneumoniae* + *P. aeruginosa* 5k-pair union yields exact set equality (0 added, 0 lost); 100k Q40 noise pairs and 500k HG001 pairs leave `eps` undiluted; 10x PCR-duplicated host (500x10 vs. 5,000) shifts `eps_host` by 0.00020 (0.00188 vs. 0.00168).
- **Depth ladders (30–100k pairs, 37 runs each):** *E. coli* K-12 is 37/37. Absent *Salmonella* is 1/37 (1/22 at 1,000+); absent *L. innocua* is 11/37 (2/22 at 1,000+, 1/17 at 3,000+; unfiltered 28/37), down from 17/37 in 0.3.1.
- **Prior clinical cohorts (vs. 0.3.2 / 0.3.1):** CSF v1: 82/95 competitively confirmed (0.3.2: 79/91; 0.3.1: 96/156; non-comp. 95/95). CSF v2: 112/112 (0.3.2: 112/112; 0.3.1: 160/168). Gu ONT: 3/3 (0.3.2: 3/3; 0.3.1: 5/6).
- **AMR and PARALLAX rescue:** `SRR12707110` yields 48 AMR loci incl. *bla*KPC-3 in 1.57 s (0.6.0 median 1.47 s; KMA 52 in 5.07 s). Uniform full-file `SRR12707110` ladder (10–1,000 pairs) calls *K. pneumoniae* at 8/8 depths (ANI 0.996–0.999). PARALLAX rescue: 6,633/9,914 viral reads (0.2.0).

![Systems scaling, speedup, and ecosystem benchmarks](figures/fig2_systems_scaling_and_ecosystem.png)

*Figure 2: LITTORAL v0.7.0 streaming RAM (`KeySpool` on 48.8 GB `v2` and 25.30 GB `v3_qd`), parallel Pass-3 gzip & `zlib-ng` speedups, and reference scaling — rendered directly from `benchmarks/numbers.json`.*

### Reference Build Scaling (16 CPU Threads)

Interleaved 3-repeat paired warm-cache builds on 16-core, 64 GiB RAM Linux containers comparing v0.6.0 vs. v0.7.0 (both Format v3); median shown. Incumbent rows (`*`) come from an earlier 32-core host.

| Reference Build (+GRCh38 + CHM13v2.0 = 6.22 Gb) | Build Wall (s) | Build RSS (MB) | Index (MB) |
|---|---|---|---|
| LITTORAL v0.7.0 — C. neoformans (18.9 Mb, no host) | 1.08 | 123.4 | — |
| LITTORAL v0.6.0 — *C. neoformans* (18.9 Mb, no host) | 1.03 | 123.5 | — |
| LITTORAL v0.7.0 — 30 gen. + AMR | 18.25 | 964.1 | 709.1 |
| LITTORAL v0.7.0 — 305 gen. + AMR | 33.10 | 1860.1 | 1687.2 |
| LITTORAL v0.7.0 — 1,005 gen. + AMR (9.87 Gb) | 94.76 | 1942.7 | 5506.5 |
| LITTORAL v0.6.0 — 30 gen. + AMR | 17.80 | 973.8 | 709.1 |
| LITTORAL v0.6.0 — 305 gen. + AMR | 34.12 | 1875.4 | 1687.2 |
| LITTORAL v0.6.0 — 1,005 gen. + AMR (9.87 Gb) | 94.61 | 1933.4 | 5506.5 |
| Kraken2* — 305 gen. (+host) | 1121.1 | 7353.5 | 6128.3 |
| Kraken2* — 1,005 gen. (+host) | 2029.6 | 11842.8 | 11032.9 |
| Sylph* — 1,005 gen. (no host) | 2.1 | 565.3 | 142.0 |
| Metabuli* — 305 gen. (no host) | 106.6 | 68096.9 | 4113.9 |

## Limitations

- **Zero dataset-specific tuning, not zero constants:** 20 open cliffs remain among 61 perturbed constants (plus 36 flat, 2 CLI levels, 3 rank cutoffs = 61; subset of 273 distinct C++ literals in `C3_CONSTANT_AUDIT.md`). 0.005 floor & `STRAIN_BLEED_CAP` were removed in 0.6.0; `--alpha` (0.01), `--alpha-rank` (0.05), and opt-in `--min-raw-uniformity` (0.0) are declared CLI levels.
- **Format v3 & per-genome build RAM:** `FORMAT_VERSION = 3` uses a 64-bit adaptive prefix directory (up to 16.78M genomes, 47-bit overflow, 32-bit read `pos`; v2 indexes remain readable). `build` holds one genome's contigs in RAM at a time to canonicalize and sort (18.9 Mb genome: 123.4 to 123.5 MB).
- **Mosaic / conserved-block relatives:** A genome sharing 31% of bins at 0.95 local identity (true containment ~0.903) can pass independent breadth and local identity gates at low-to-moderate depth because expected breadth scales by 0.95^23 = 0.307, until depth enables `ani_jack` rejection.
- **Unverified quality at low depth:** Without host reads or sufficient depth (`>= 1` jackknife genome), error rate falls back to `quality_unverified` and widens the lower bound back to zero error (limiting low-depth ONT sensitivity; see reads-needed table above).
- **Pre-0.3.2 indexes:** Indexes built before 0.3.2 remain readable (emitting a stderr warning and `index_canonical_contigs: false`) but stay contig-order and strand dependent until rebuilt.
- **Streaming spill & downstream heap:** `stream` mode uses 0.528–2.552 GB unlinked temp spill on 48.8 GB indexes and 1.18–1.58 GiB peak RSS; Format v3 `stream` supports full 32-bit read positions (past 16.77 Mb) (see Known issues).
- **Cross-species collapse and saturation:** Keys shared by >512 postings collapse to one representative per species. `unique_reads` saturates near 786,432 fragments per genome. Reverse-decoy q-values are not real-world FDRs. No MAG binning.

<details>
<summary>Fixed calling thresholds and internal edge-case behaviors</summary>

- **Species / strain presence floors:** `MIN_LOG10_BF = 3.0`, `MIN_UNIQUE_READS = 3`, `MIN_OBS_BINS = 3` (and `>= 3` non-repeat bins), `MIN_UNIFORMITY_UNIQ = 0.40`, `MIN_UNIFORMITY_BEST = 0.25`, `PE_MAX_INSERT = 2500`, `LCA_GENUS_MAJORITY = 0.75`.
- **Index sampling & posting caps:** Dense sampling (`FRAC_DENSE = 1.0`) for genomes `< 500 kb` (`SMALL_GENOME_BP = 500000`) vs. `FRAC_BASE = 0.5` otherwise; `MAX_OCC_PER_GENOME = 8`, `MAX_TOTAL_POSTINGS = 512`, `MAX_SPECIES_PER_KEY = 256`.
- **Read pre-filters & host depletion:** Low-complexity filter drops reads with length `< 16`, `< 50%` valid bases, `< 10` trimers, single-base fraction `> 0.85`, or Simpson index `> 0.14`; host Bloom filter (up to 512 MiB) uses fast-path exact stopping-time OOA (`host_gate_m`) plus host LLR / binomial fallback gates.
- **AMR calling & internal fallbacks:** `AMR_MIN_COV_FRAC = 0.70`, `AMR_MIN_DEPTH = 1.0`, `AMR_MIN_ANI = 0.90`, `AMR_MIN_READS = 3.0`, plus `amr_fully_seen` starved-EM admission.
- **Internal bounds & fallbacks:** Uncollapsed called species fall back to calling `best_g` if no strain clears BH-FDR; OOA trials cap at 4,096 per fragment; unverified-quality error defaults to 0.5% when neither host nor jackknife error is identifiable.

</details>

## License

Apache-2.0. See `LICENSE` and `CITATION.cff`.
