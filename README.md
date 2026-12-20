# LITTORAL

**Zero-tuning clinical metagenomics profiler (low build RAM; see Known issues for 8,522-genome query RAM), pathogen detector, strain resolver, and AMR profiler.**

LITTORAL profiles paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads in one unified C++20/Python core. It pairs open-syncmer indexing and built-in human host depletion with collinear chaining, competitive EM reassignment, 1:1 decoy FDR (declared error rate 0.01), and dual ANI estimation.

## Fixed in 0.3.1 (vs. 0.3.0)

- **Depth-band ANI collapse (~60 to 720 reads):** Reverted the 0.3.0 adaptive dyadic sketch (back to 4,096 hashes) and extrapolated dedup quantization (back to `ref_start`/`ref_end`). Independently confirmed on 0.3.1: `titrate_10m_100p` recovers 4/4 (*K. pneumoniae* ANI 1.000 vs. 0.860 drop), `hop_0p01pct` recovers 3/3, and `cami2_patmg_clinical` rises from 8 to 31 (31/31 confirmed).
- **Leave-species-out sister-species call (`lso_n_lactamica`):** Reverted single-anchor (`n_seeds == 1`) chain insertion into `sketch_pool` (keeping inline OOA traceback). Held-out *N. lactamica* (`ERR026502`) no longer calls *N. meningitidis* (487); same-genus LSO sister false positives drop from 3/8 to 2/8 on `bb_clinical_lso`, with 0 calls below 0.90 ANI.
- **Depth-ladder parity:** Restored the 0.2.0 discordant OOA denominator `2*(op.ooa2 + oe2)` and `Z_99` tail check in `estimate_ani_dual`. Absent *L. innocua* returns to 17/37 (0/17 at 3,000+ pairs) and absent *Salmonella* drops to 3/37. Permanent 25–1,000-pair monotonicity test (declared `alpha = 0.01`, `z = 1.6448536`, step guard 0.02) passes 9/9 at 1.00000.
- **Restored trace calls on mocks:** Zymo alt MiSeq recovers *C. sphaeroides* (1063; 119 competitive reads, 105 bins, median ID 0.977) and ATCC MSA-1002 even recovers *C. aerofaciens* (74426; 39 reads, 32 bins, median ID 0.954, already called in 0.2.0); both had collapsed in 0.3.0 (see `CLAIM.md`).

## Known issues (0.3.1)

- **Low-ANI species calls on unseen data (measured on 0.3.0; scheduled for 0.3.2):** Across 36 unseen runs in the sealed evaluation, v0.3.0 reported 6 species calls at estimated identity 0.549 to 0.731 (low read counts) in 3 of 36 runs. Those are false calls; the upper-bound ANI gate flaw is not yet resolved.
- **Error-rate collapse on a noisy synthetic community (measured on 0.3.0; scheduled for 0.3.2):** On a noisy, error-prone synthetic community, the error-rate estimate collapses to 0.000100 and recovers 0 species (0.000 F1, ascending to higher ranks), while k-mer and sketch baselines still recover species.
- **High low-depth call volume (measured on 0.3.0):** Two unscored complex clinical runs in the sealed evaluation exceeded 100 called species (over 55% under 50 estimated reads, vs. under 10 for Sylph).
- **Reverse-complement asymmetry (full reference FASTA, measured on 0.3.1):** SE read RC (`SRR172902`, 6.56M reads, 0/24 differ, measured on 0.3.0) and PE mate swap are byte-identical. Under full reference-FASTA RC (`dev30`, 30 genomes + 9,866 AMR CDS), Zymo D6300 has 0/9 species diffs (max seq diff 6.94e-5, ANI diff 1e-5) and 2/140 AMR diffs (140 vs. 138); `SRR12707110` has 0/1 and 0/57.
- **Contig-order sensitivity (reference FASTA, measured on 0.3.1):** Shuffling contig order within multi-contig `dev30` genomes (10 of 30) and AMR records shifts numeric rows without flipping calls: Zymo D6300 differs on 13 of 20 species rows (max seq diff 2.21e-6, reads 20.62, ANI 1.7e-4; 0 of 1,048 AMR rows) and `SRR12707110` on 4 of 18 (max reads 1.0).
- **EM non-convergence (persists from 0.2.0):** `em_converged = False` (hitting 2,000 iterations) on 22 of 51 (43.1%) comparable open runs (KKT gaps up to 3.08e-4), 4 of 19 in the frozen open eval pack, and 17 of 35 (48.6%) checked sealed runs.
- **Large-database query RAM and complex short-read speed (persists from 0.2.0):** Builds stay compact (8,522 genomes: 871.1 s, 5.38 GiB), but querying mmaps the full index (45.8–47.1 GiB RSS on 8,522 genomes in 0.3.0 vs. Sylph 1.51–2.75 GiB) and runs 18.0x–89.5x slower than Sylph on open complex communities (9.6x–45.0x on sealed).
- **Remaining LSO sister calls (2 of 8, unchanged from 0.2.0):** Held-out *K. variicola* calls *K. pneumoniae* (573, ANI 0.9531) and *S. mitis* calls *S. parapneumoniae* (2993430, ANI 0.9524).

## Highlights

- **Zero dataset-specific tuning:** Only I/O paths, thread count, and optional output flags are exposed; unknown threshold flags exit with code 2. Declared FDR level is 0.01 (0 false species on synthetic, hostile, and structureless nulls; 2/8 LSO sister calls).
- **2.1x–10.0x faster index builds vs. 0.2.0:** Streaming 4 MiB host Bloom builder builds 30-, 305-, and 1,005-genome indexes (+6.22 Gb host, 9,866 AMR genes) in 9.93 s, 23.94 s, and 83.38 s (paired 0.3.0 mean: 9.95 s, 24.27 s, 82.65 s).
- **Byte-identical indexes:** `FORMAT_VERSION = 2` `.lit` files match v0.2.0 and v0.3.0 byte-for-byte with zero extra disk space.
- **Faster queries and lower RAM:** Queries run 1.1x–1.8x faster than v0.2.0 with lower RSS on 11 of 12 benchmarked runs (up to 739 MB lower; +2 MB on 100-pair spike-in). Frozen open eval drops 1,220.1 s to 1,200.3 s and 15,432.8 to 15,344.1 MB vs. v0.3.0.
- **Mixed-mock abundance:** Zymo D6310 L1 is 0.044 (vs. v0.3.0 0.034, Sylph 0.044, v0.2.0 0.099) and 1,005-genome D6300 oracle L1 is 0.038 (vs. v0.2.0 0.062). Across all 12 measured mocks (truth-matched L1 vs. v0.2.0): 6 lower, 1 equal, 5 higher.
- **Clinical sensitivity:** Forward-search DTP occupancy lifts retired CSF v3 confirmed calls to 61/61 (vs. v0.2.0 53/53, v0.3.0 73/73), CSF v1 to 153/156 (unconfirmed 5 to 3 vs. v0.3.0), CSF v2 to 160/168, and Gu ONT to 5/6 (recovers *K. pneumoniae*).
- **Strict determinism:** Zero random numbers are drawn. All four TSVs are byte-identical across threads (1, 4, 16), GCC and Clang, zlib and zlib-ng, 10 read shuffles, full 8.79M-pair mate swaps, and SE reverse complements.
- **Optional novel-virus rescue:** Hands unclassified reads to PARALLAX (`littoral rescue`), recovering 6,633/9,914 reads across 5 held-out viruses (100% family purity; not re-measured in v0.3.1, rescue input unchanged).

![Accuracy, retired-blind validation, and calibration](figures/fig1_accuracy_and_calibration.png)

## Installation

Requires Python 3.10+, a C++20 compiler (GCC 10+ or Clang 12+), and zlib (zlib-ng is auto-detected with automatic zlib fallback). Zero third-party Python runtime dependencies are required.

```bash
pip install littoral
```

For optional translated novel-virus rescue via PARALLAX:

```bash
pip install "littoral[rescue]"
```

Linux builds pass `-fPIE -pie` for position-independent executables (`ET_DYN`). Every OpenMP directive is guarded with `#ifdef _OPENMP` for Apple Clang on macOS.

## Quick Start

```bash
# Build a compact index with human host depletion and AMR genes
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
  --emit-unclassified \
  --threads 16
```

Each run writes `species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, and `summary.json` atomically. Output paths refuse symlinks (exit 3); corrupt indexes or truncated gzip streams exit 2.

```python
import littoral

summary = littoral.profile(
    index="clinical.lit",
    r1="sample_R1.fastq.gz",
    r2="sample_R2.fastq.gz",
    out_dir="results/",
    threads=16,
)
print(summary["n_called_species"], summary["em_kkt_gap"])
```

## Method Overview

1. **Nested open syncmers:** Canonical, RC-invariant open syncmers (k = 23, s = 15, t = 4, w = 9) extracted via a branchless 9-register shift register fused with low-complexity screening (rate 1/9 under 500 kb and AMR, 1/18 above).
2. **Host masking and 1:1 decoys:** A cache-line-blocked host Bloom filter (up to 512 MiB), built in 4 MiB overlapping chunks with prefetched atomic batches, masks host syncmers. Every target contig emits GC-matched reversed decoys.
3. **Collinear chaining and exact EM:** Bounded-bandwidth integer DP chains anchors with 8/16-bp `ref_start`/`ref_end` dedup and 1-seed inline OOA traceback (`sketch_pool` keeps `>= 2`-seed chains).
   Active-set SQP targets KKT gap 1e-8 (hits 2,000 iterations on 22/51 open runs; see Known issues).
4. **Fixed 4,096-hash sketch and dual ANI:** Deferred events go to the highest-EM species, masking shared keys against outrankers in each genome's fixed 4,096-hash sketch (`TARGET_SKETCH_SIZE`).
   Dual ANI takes the tighter 95% bound of symmetric out-of-anchor survival (exact distinct trials, k-mer overlap check) (`2*(op.ooa2 + oe2)` on discordant pairs) and forward-search DTP containment (`Z_99` Fisher-SE tail check) with no-switch dual-Bonferroni error-slot filtering.
5. **Occupancy and abundance:** Presence requires Lander–Waterman uniformity, Stevens circular-span coverage, strictly monotone log10 BF at least 3.0, and combined BH/decoy q at most 0.01.
   Species rank requires ANI bound at least 0.95 and DTP occupancy GLRT below the Wilks tail (0.01 / species count) against 0.95^23 = 0.307. Abundance blends EM bases toward repeat-trimmed Horvitz–Thompson coverage, keeping strain ratios fixed.

See `METHOD.md` for equations, `CLAIM.md` for contracts, forensics, and edge regimes, and `C3_CONSTANT_AUDIT.md` for the full literal census and 0.5x/2x sweep.

## Benchmarks

### Independent Open Eval Pack (v0.3.1 vs. v0.3.0, 16 CPU threads)

Paired runs on `bb_clinical_2500` (2,506 genomes, 15.3 GB) and `bb_clinical_lso` (2,498 genomes, 15.2 GB) using the frozen read-only `run_eval.py --mode full` harness (19 datasets + nulls). Titration and hopping rows come from the independent open replay of v0.3.1 on cached mixes.

| Open Eval Dataset (16 threads) | v0.3.1 Metric | v0.3.0 Metric | v0.3.1 Wall (s) | v0.3.1 RSS (MB) | Notes |
|---|---|---|---|---|---|
| Mean mock F1 (7 mocks) | 0.7521 | 0.7609 | 1200.3 | 15344.1 | Total wall / peak RSS |
| Mean AMR+ family F1 (4 CDC/FDA) | 0.8828 | 0.8828 | — | — | Exact: 0.674–0.896 |
| ATCC MSA-1003 HiFi (`bb2500`) | 0.7647 | 0.7879 | 106.3 | 15344.1 | +1 *L. paragasseri* (matches 0.2.0) |
| Zymo D6331 Illumina (`bb2500`) | 0.8000 | 0.8387 | 671.8 | 15141.9 | -1 *E. faecalis* (0.001% truth) |
| Zymo D6331 HiFi (`bb2500`) | 0.8667 | 0.8667 | 120.2 | 15147.7 | 13/0/4 |
| Zymo D6300 ONT (`bb2500`) | 1.0000 | 1.0000 | 4.7 | 14804.5 | L1 0.315 vs. 0.316 |
| Zymo D6310 PacBio (`bb2500`) | 0.3333 | 0.3333 | 3.8 | 14803.1 | 2/0/8 |
| LSO same-genus sister FPs (8) | 2 | 3 | — | — | *N. lactamica* -> *N. men.* fixed |
| LSO low-ANI (< 0.90) calls (8) | 0 | 0 | — | — | Open LSO only (see Known issues) |
| `titrate_10m_100p` (of 4) | 4 | 3 | 7.63 | — | *K. pneumoniae* ANI 1.000 vs. 0.860 |
| `hop_0p01pct` (100p bleed, of 3) | 3 | 2 | 1.40 | — | *K. pneumoniae* ANI 1.000 vs. 0.855 |
| `cami2_patmg_clinical` confirmed | 31 | 8 | — | — | Real blood mNGS; 31/31 MQ>=10 |

- **Nulls in open eval:** Random 100k PE is 0/1, ITS2 amplicon is 0/1, mate-swap is byte-identical. Random PE150 on `bb_clinical_2500` gives 0 species and 0 AMR at 1k–250k pairs.
- **Chimeric 30-bp null (`core305`, 10k/100k/1M pairs):** 0 species at every size; on first 40 manifest genomes, 0/0/0 genera and 22/22/22 families; across all 305 genomes, 37/0/0 genera and 98/129/31 families (vs. 0.3.0: 38/1/0, 98/137/89).
- **10M HG001 host (independent replay):** 8.99 s in v0.3.1 (99.53% depletion, 0 algorithmic FPs; 1/4/16t, PE shuffle, and R1/R2 swap all byte-identical).

### Independent Sealed Evaluation (v0.3.0 Baseline, Aggregate-Only)

Measured on `littoral==0.3.0` (not yet re-run on v0.3.1; zero dataset identifiers; paired taxonomic aggregate mixes species F1 on 7 datasets and family F1 on 3 lacking species truth; `tie_tol = 0.01`):

- **Matched-DB vs. Sylph (2,506-gen DB, n = 10):** 3W/4T/3L (mean F1 0.4759 vs. 0.4878, delta -0.0118, 95% CI -0.1092 to +0.1057; dropping 1 shared BioSample: 3W/3T/3L, -0.0131).
- **Matched-DB vs. Sylph (8,522-gen DB, n = 7):** 3W/2T/2L (mean F1 0.5610 vs. 0.5025, delta +0.0585, 95% CI -0.0541 to +0.2258).
- **Matched-DB vs. Kraken2 c = 0.1 (2,506-gen DB, n = 10, host excluded):** 7W/0T/3L (mean F1 0.4759 vs. 0.3657, delta +0.1103, 95% CI -0.0832 to +0.3087; drop shared BioSample: 6W/0T/3L, +0.0855).
- **Cross-DB marker-gene profilers (8,522-gen DB, n = 5):** 0W/0T/5L vs. MetaPhlAn4 (0.5854 vs. 0.7338, delta -0.1484, 95% CI -0.2063 to -0.0871) and 0W/1T/4L vs. mOTUs3 (0.5854 vs. 0.6681, delta -0.0827, 95% CI -0.1501 to -0.0297).
- **AMR and spike-in controls:** AMR (n = 4) trailed KMA on 3/4 for exact F1 (0.6538 vs. 0.6705; family F1 0.7838 vs. 0.7973, 1W/1T/2L). On a 99.9%-background spike, 2/2 targets with 0 non-bg FPs in 7.06 s (Sylph 2/2 in 9.51 s, Kraken2 2/2 + 1 FP in 32.83 s). Targeted-gene rejection: 2/3 zero-call (Sylph 3/3, Kraken2 0/3).

---

Paired warm-cache CPU runs used 16 threads on a 32-core, 128 GiB RAM x86_64 Linux host (binary SHA-256 `d89bf582678f70e46820cff5f08247290f593ec9b48cb33493dd09daef707d38`). LITTORAL and Kraken2 include GRCh38 + T2T-CHM13v2.0 (6.22 Gb); Sylph, Bracken, and Metabuli are microbe-only. Every value comes from `benchmarks/numbers.json`.

### Retired v0.3.0 Blind Cohort (Re-Evaluated in v0.3.1)

These 18 ENA WGS runs were evaluated once as a single-shot blind cohort in v0.3.0; v0.3.1 re-evaluates the now-retired cohort under the same metrics (not a fresh blind draw).

| Retired Cohort (305-gen DB, 16t) | v0.3.1 F1 / Confirmed | v0.3.1 Total / Calls | v0.3.1 L1 | v0.3.0 | v0.2.0 | Sylph (no host) |
|---|---|---|---|---|---|---|
| Miller 2019 CSF v3 (8 runs) | 61 | 61 | — | 73/73 | 53/53 | 21 |
| Langelier 2018 resp. TA.311 (1 run) | 6 | 6 | — | 6/6 | 5/5 | 2 |
| Gu 2021 Illumina body fluid (5 runs) | 7 | 9 | — | 7/9 | 7/9 | 0 |
| ATCC MSA-1003 HiFi (`SRR9202034`, 30k)*† | 0.900 | 18/2/2 | 0.102 | 0.900 (0.102) | 0.900 (0.101) | 0.824 |
| ATCC MSA-1002 rep 5 (`SRR11487905`, PE)† | 0.905 | 19/3/1 | 0.205 | 0.884 (0.203) | 0.905 (0.211) | 0.974 |
| Zymo rep 3 (`SRR11487944`, PE) | 0.857 | 9/2/1 | 0.290 | 0.857 (0.296) | 0.857 (0.289) | 0.947 |
| Zymo HMW R10.4 (`ERR7287988`, 50k)* | 0.875 | 7/1/1 | 0.687 | 0.800 (0.702) | 0.800 (0.702) | 0.933 |

- **Clinical totals (14 runs):** 74/76 `minimap2`-confirmed detections (97.4%, at least 3 reads), up from 65/67 in v0.2.0 and down from 86/88 in v0.3.0 after reverting the dyadic sketch. Gu Illumina calls are identical to v0.3.0 (7/9 under the v0.3.0 filter).
- **Mock gains:** ATCC MSA-1002 rep 5 improves from 0.884 to 0.905 (drops the borderline *P. fluorescens* call). Zymo HMW R10.4 improves from 0.800 (6/1/2) to 0.875 (7/1/1, recovering *S. cerevisiae*). `*`Prefix slices; `†`copy-weighted taxonomic L1.

### Core and Prior Held-Out Mock Benchmarks

Paired warm-cache wall times and peak RSS at 16 threads on the same host (v0.3.0 shown as mean of 3 repeats). Across all 12 measured mocks (truth-matched L1), v0.3.1 is lower on 6, equal on 1, and higher on 5 vs. v0.2.0.

| Mock Benchmark (16 CPU threads) | v0.3.1 F1 | v0.3.1 L1 | v0.3.1 RSS (MB) | v0.3.1 Wall (s) | v0.3.0 Wall (s) | Sylph Wall (s) |
|---|---|---|---|---|---|---|
| Zymo D6300 305-gen (8.79M PE, 9/0/1) | 0.947 | 0.275 | 1834.7 | 8.37 | 8.54 | 10.52 |
| Zymo D6300 1,005-gen (+*B. spiz.*, 10/0/0) | 1.000 | 0.110 | 5515.0 | 8.90 | 9.71 | — |
| Zymo D6310 staggered (47.8M PE, 7/0/3) | 0.824 | 0.044 | 1822.3 | 24.52 | 24.81 | 33.50 |
| ATCC MSA-1003 (5.0M PE, 20/3/0)† | 0.930 | 0.404 | 1802.7 | 3.56 | 4.02 | 6.31 |
| ATCC MSA-1002 even (20 sp., 19/2/1) | 0.927 | — | 1727.9 | 1.93 | 2.21 | 2.06 |
| Zymo alt MiSeq 305-gen (10 sp., 9/3/1) | 0.818 | 0.286 | 1720.0 | 1.21 | 1.37 | 1.43 |
| Zymo alt MiSeq 1,005-gen (10/3/0) | 0.870 | 0.181 | 5343.9 | 1.63 | 1.77 | — |
| HMP Mock B even SE (20 bact., 19/5/1) | 0.864 | — | 1715.3 | 3.22 | 3.47 | 4.79 |
| ONT mock metagenome (5/2/0) | 0.833 | 0.055 | 1958.0 | 3.73 | 3.74 | 3.58 |
| PacBio HiFi mock metagenome (2/0/0) | 1.000 | 0.041 | 1846.9 | 2.07 | 2.08 | 1.37 |

- **Zymo D6300 and D6310:** D6300 calls 10/10 exact genera and 9/9 families on 305 genomes; on 1,005 genomes it hits 10/0/0 (oracle sequence L1 0.038 vs. v0.2.0 0.062). D6310 calls 7/0/3 with L1 0.044 (*L. monocytogenes* 0.880 vs. truth 0.891; Sylph 0.044).
- **ATCC MSA-1003 (`†`copy-number truth):** All 3 extra calls are confirmed (*S. cerevisiae* 5,328, *L. argentoratensis* 164, HHV-3 50). Copy-weighted L1 is 0.0527 (vs. v0.3.0 0.0514, v0.2.0 0.0595); table L1 compares sequence bases to copy-number truth.
- **Long-read mocks:** ONT L1 is 0.055 (ties v0.2.0 and v0.3.0; Sylph 0.400). HiFi L1 is 0.041 (vs. v0.3.0 0.040, v0.2.0 0.0195, Sylph 0.002) from asymmetric saturation scaling (scheduled for v0.4.0; see `CLAIM.md`).

### Ultra-Low-Abundance Clinical Spike-In Ladder (1M HG002 Pairs)

Equal pairs of real *S. pneumoniae*, *N. meningitidis*, and HSV-1 spiked into 1M real HG002 human pairs (16 CPU threads, warm cache).

| Spike Level (pairs / pathogen) | v0.3.1 TP | v0.3.1 FP | v0.3.1 RSS (MB) | v0.3.1 Wall (s) | Sylph TP/FP | Kraken2 c=0.1 TP/FP |
|---|---|---|---|---|---|---|
| Spike 10 pairs (0.001%) | 3 | 0 | 1685.0 | 1.06 | 0/0 | 3/0 |
| Spike 25 pairs (0.0025%) | 3 | 0 | 1685.5 | 1.06 | 0/0 | 3/1 |
| Spike 100 pairs (0.01%) | 3 | 0 | 1688.6 | 1.02 | 1/0 | 3/2 |
| Spike 1000 pairs (0.1%) | 3 | 0 | 1688.3 | 1.05 | 3/0 | 3/5 |

On the 1,005-genome index, the 25-pair spike runs in 1.12 s warm cache (v0.3.0 mean 1.10 s) and 5285.6 MB RSS (3/3 TP, 0 FP).

### Null Controls, Depth Ladders, Prior Clinical Sets, Strains, and AMR

- **Host and adversarial nulls:** 0 algorithmic false species on all 9 controls (HG002 ILMN 99.995%, HiFi 100.0%, ONT 94.3%; HG008 96.5% with 1 confirmed *C. acnes*; random 50k; 10 kb island; ILMN/ONT 16S; 5 novel viruses).
- **Amplicon and rising-depth nulls:** Zymo ONT 16S (`SRR8029984`) gives 0 calls in 2.38 s. The 8-point rising-depth null (HG002 1k–500k, random DNA 1k–250k) gives 0 false species, 0 false genera, and 0 false AMR.
- **Full-depth absent relatives:** *S. enterica* on the *Salmonella*-free DB gives 0 species calls (*Enterobacteriaceae*). *L. innocua* (`ERR10660307`) gives 0 *Listeria* species (genus *Listeria* + 1 verified SARS-CoV-2 carryover).
- **Depth ladders (30–100k pairs, 37 runs each):** *E. coli* K-12 is 37/37. Absent *Salmonella* is 3/37 (1/22 at 1,000+); absent *L. innocua* is 17/37 (2/22 at 1,000+, 0/17 at 3,000+; unfiltered 35/37), matching v0.2.0.
- **Prior clinical cohorts:** CSF v1 (8 DNA runs): 153/156 confirmed (v0.3.0 153/158, v0.2.0 148/152). CSF v2 (8 runs): 160/168 confirmed (v0.3.0 159/167). Gu 2021 ONT body fluid (6 runs): 5/6 confirmed (v0.3.0 4/5).
- **Two-strain *E. coli* (K-12 vs O157:H7):** Base-fraction L1 is 0.000, 0.060, 0.080, 0.045, and 0.000 across 100:0 to 0:100; 90:10 returns to 1 called species (*E. coli*, dropping the unindexed *Pseudomonas* call).
- **AMR and PARALLAX rescue:** `SRR12707110` yields 58 AMR loci incl. *bla*KPC-3 in 1.32 s paired warm cache (v0.3.0 mean 1.35 s; KMA 52 in 5.07 s). PARALLAX 0.7.1 rescues 6,633/9,914 viral reads in 145.2 s (not re-measured in v0.3.1).

![Systems scaling, speedup, and ecosystem benchmarks](figures/fig2_systems_scaling_and_ecosystem.png)

### Reference Build Scaling (16 CPU Threads)

Paired warm-cache builds on the same 32-core host (v0.3.0 and v0.2.0 shown as mean of 3 repeats). All three `.lit` files match v0.2.0 and v0.3.0 byte-for-byte. Incumbent rows (`*`) were recorded once on an earlier 32-core host.

| Reference Build (+GRCh38 + CHM13v2.0 = 6.22 Gb) | Build Wall (s) | Build RSS (MB) | Index (MB) |
|---|---|---|---|
| LITTORAL v0.3.1 — 30 gen. + AMR | 9.93 | 949.5 | 716.4 |
| LITTORAL v0.3.1 — 305 gen. + AMR | 23.94 | 1842.5 | 1694.5 |
| LITTORAL v0.3.1 — 1,005 gen. + AMR (9.87 Gb) | 83.38 | 1907.8 | 5455.1 |
| LITTORAL v0.3.0 — 30 gen. + AMR (mean of 3) | 9.95 | 941.4 | 716.4 |
| LITTORAL v0.3.0 — 305 gen. + AMR (mean of 3) | 24.27 | 1832.7 | 1694.5 |
| LITTORAL v0.3.0 — 1,005 gen. + AMR (mean of 3) | 82.65 | 1921.2 | 5455.1 |
| LITTORAL v0.2.0 — 30 gen. + AMR (mean of 3) | 99.7 | 1049.3 | 716.4 |
| LITTORAL v0.2.0 — 305 gen. + AMR (mean of 3) | 116.4 | 1832.5 | 1694.5 |
| LITTORAL v0.2.0 — 1,005 gen. + AMR (mean of 3) | 178.0 | 1922.0 | 5455.1 |
| Kraken2* — 305 gen. (+host) | 1121.1 | 7353.5 | 6128.3 |
| Kraken2* — 1,005 gen. (+host) | 2029.6 | 11842.8 | 11032.9 |
| Sylph* — 1,005 gen. (no host) | 2.1 | 565.3 | 142.0 |
| Metabuli* — 305 gen. (no host) | 106.6 | 68096.9 | 4113.9 |

## Limitations

- **Zero tuning knobs, not zero constants:** 9 open constant-cliff rows remain (dyadic sketch removed; discordant `(>=2,0)` OOA weight added back) plus 1 accepted error-rate level (0.01; `--alpha` CLI flag + `Z_99` update planned for v0.4.0).
- **Safety, RC, EM, and RAM:** See Known issues above (low-ANI calls, error-rate collapse, and ref-FASTA RC targeted for v0.3.2; EM convergence and large-DB RAM targeted for v0.4.0).
- **Abundance edge regimes:** Abundance is depth times reference length; asymmetric saturation scaling shifts HiFi *E. coli* +0.0105, and IQM-floor species skip error-survival correction.
- **Exact 0.950 boundary:** Restoring `2*(op.ooa2 + oe2)` shifts exact 0.950 true ANI from 0.951 (6/6 called) to 0.947 (0/6 called; v0.2.0 is 0.949, 0/6), while 0.960 stays 6/6 called (see `CLAIM.md`).
- **Low-depth absent relatives:** On 37-run ladders (excl. verified SARS-CoV-2 carryover), absent *Salmonella* triggers 3/37 and absent *L. innocua* triggers 17/37 (0/17 at 3,000+ pairs; unfiltered 35/37).
- **Cross-species collapse and saturation:** Keys shared by >512 postings collapse to one representative per species. `unique_reads` saturates near 786,432 fragments per genome.
- **Marginal bounds and scope:** Dual ANI is the minimum of two marginal 95% bounds. Reverse-decoy q-values are not real-world FDRs (3/156 unconfirmed CSF v1, 8/168 CSF v2, 0/61 retired CSF v3, 2/9 retired Gu ILMN). No MAG binning.

## License

Apache-2.0. See `LICENSE` and `CITATION.cff`.
