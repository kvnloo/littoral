# LITTORAL

**Zero-tuning clinical metagenomics profiler (low build RAM; see Known issues for 8,522-genome query RAM), pathogen detector, strain resolver, and AMR profiler.**

LITTORAL profiles paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads in one unified C++20/Python core. It pairs open-syncmer indexing and built-in human host depletion with collinear chaining, competitive EM reassignment, 1:1 decoy FDR (declared error rate 0.01), and dual ANI estimation.


## Known issues (0.3.0)

- **Species calls below 0.90 identity on unseen data (measured on 0.3.0):** Across 36 unseen runs in the sealed evaluation, v0.3.0 reported **6 species calls at estimated identity 0.549 to 0.731** (each from low read counts) in **3 of 36 runs**. A call that far below species-level identity is a false call and shows the upper-bound ANI gate flaw from 0.2.0 is not yet eliminated.
- **Error-rate collapse on a noisy synthetic community (measured on 0.3.0):** On a noisy, error-prone synthetic community, the error-rate estimate collapses to 0.000100 and no species are recovered (0.000 F1, ascending taxa to higher ranks), while k-mer and sketch baselines still recover species.
- **CRITICAL CLINICAL REGRESSION vs. 0.2.0 — Depth-band ANI collapse (~60 to 720 reads):** A species genuinely present at roughly 60 to 720 reads can be dropped even when called at lower depth. On the 10M-host *K. pneumoniae* (taxid 573) titration, v0.3.0 calls it at 10 and 25 pairs (ANI 1.000) but drops it at 100 pairs (96.4 est reads, q = 1.64e-269, uniformity 0.982; `estimated_ani` collapses to **0.85977**; independently reproduced at 100 bleed pairs with 94 est reads, ANI 0.855, recovering at 489+ reads). On `cami2_patmg_clinical`, called species fall from **18 (v0.2.0) to 8 (v0.3.0)** with identical estimated reads as 8 taxa (61–721 reads: *P. edaphica*, *M. nivoides*, *S. epidermidis*, *Aquirufa*, *S. aerolata*, *S. maltophilia*, *S. mutans*, *S. oralis*) collapse from 0.939–1.000 ANI in 0.2.0 to 0.765–0.860 ANI in 0.3.0 (plus 3 dropped by q-value 0.027–0.042).
- **CRITICAL CLINICAL SAFETY REGRESSION vs. 0.2.0 — False sister-species call when a close relative is absent:** When commensal *Neisseria lactamica* (ERR026502) is held out of the database, v0.3.0 falsely calls meningitis pathogen ***Neisseria meningitidis*** (taxid 487, **232,642 est reads, ANI 0.951**), raising same-genus leave-species-out (LSO) sister false positives from **2 of 8 (v0.2.0) to 3 of 8 (v0.3.0)** (the other two are *K. variicola* → *K. pneumoniae* at 784,208 est reads, ANI 0.954, and *S. mitis* → *S. parapneumoniae* at 128,814 est reads, ANI 0.954).
- **EM abundance step does not converge on 22 of 51 comparable runs (persists from 0.2.0):** `em_converged = False` (hitting `em_max_iterations = 2000`) on **22 of 51 (43.1%)** like-for-like runs (22 of 53 including 2 extra converged nulls), with KKT gaps up to 3.08e-4 on CAMI II Strain Madness (and 5.46e-8 to 1.65e-5 on CAMI II Marine, 3/3 HMP Toy sites, Zymo D6331 Illumina on both DBs, 3/8 LSO isolates, and 2 of 12 NTC runs).
- **Large-database query RAM and complex short-read speed (persists from 0.2.0):** While index builds remain fast and compact (8,522 genomes: 871.1 s, 5.38 GiB build RSS), querying mmaps the full index, using **45.8–47.1 GiB** RSS on the 8,522-genome database in v0.3.0 (46.4–49.4 GiB in v0.2.0; vs. Sylph 1.51–2.75 GiB) and running **18.0× to 89.5× slower** than Sylph on complex short-read communities (Zymo D6331 Illumina: 929.0 s vs. 51.6 s; CAMI II Strain Madness s0: 1,240.8 s vs. 13.9 s).
- *(Partially fixed in 0.3.0: `Rhizophagus irregularis` on `lso_s_epidermidis` no longer triggers across the 8 open LSO isolates, but 6 low-ANI calls at 0.549–0.731 recur on unseen sealed data as noted above.)*

- **Reverse-complement asymmetry (full reference FASTA):** Single-end read reverse complement (*SRR172902*, 6.56M reads; 0 of 24 species differ across all 4 TSVs) and paired-end mate swap are byte-identical. Under full reference-FASTA reverse complement (*Zymo D6300*, 8.79M PE, 30 genomes + 9,866 AMR CDS), 0 of 9 species differ (max abundance diff 7.5e-5, max ANI diff 1e-5), while 2 of 140 AMR calls differ (140 vs. 138).

## Highlights

- **Zero dataset-specific tuning:** Only I/O paths, thread count, and optional output flags are exposed; unknown threshold flags exit with code 2. The declared FDR level is 0.01 (0 false species on synthetic/hostile/structureless nulls; see Known issues for 3/8 LSO sister-species calls).
- **2.2x–9.8x faster index builds:** Streaming 4 MiB host Bloom construction builds 30-, 305-, and 1,005-genome indexes (+6.22 Gb host, 9,866 AMR genes) in 10.2 s, 23.7 s, and 82.1 s (paired warm-cache v0.2.0: 99.7 s, 116.4 s, 178.0 s).
- **Byte-identical indexes:** `FORMAT_VERSION = 2` `.lit` files match v0.2.0 byte-for-byte with zero extra disk space and comparable peak build memory (within 103 MB).
- **Faster queries, up to 681 MB lower RAM:** Zero-copy FASTQ arenas, decoupled gzip inflate, flat-arena EC tables, and early table release make v0.3.0 faster with 1–681 MB lower RSS across all 16 paired warm-cache runs (5 drop 400+ MB).
- **Mixed-mock abundance tradeoff:** Repeat-trimmed Horvitz–Thompson coverage cuts Zymo D6310 L1 from 0.099 to 0.034 (vs Sylph 0.044) and 1,005-genome D6300 oracle L1 from 0.062 to 0.038. Across all 12 measured mocks (truth-matched L1): 5 lower, 2 equal, 5 higher.
- **More confirmed clinical detections:** Forward-search doubly-truncated Poisson (DTP) occupancy (boundary 0.95^23 = 0.307, Wilks Bonferroni tail) raises single-shot blind CSF v3 confirmed detections from 53/53 to 73/73 (100.0% `minimap2`-confirmed).
- **Sharper taxonomy at depth:** Adaptive dyadic containment drops absent *L. innocua* ladder calls from 17/37 to 14/37 (0/22 at 1,000+ pairs vs 2/22) and yields 10/10 exact Zymo D6300 genera. Dual-Bonferroni filtering removes deep read-error ANI inflation.
- **Strict determinism:** Zero random numbers are drawn. All four TSVs are byte-identical across 1, 3, 4, and 16 threads, GCC and Clang, zlib and zlib-ng, read shuffles, full 8.79M-pair mate swaps, and SE reverse complements.
- **Optional novel-virus rescue:** Hands unclassified reads to PARALLAX (`littoral rescue`), recovering 6,633/9,914 reads across 5 held-out viruses (100% family purity; not re-measured, input byte-identical).

![Clinical accuracy, single-shot blind validation, and calibration](figures/fig1_accuracy_and_calibration.png)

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
3. **Collinear chaining and exact EM:** Bounded-bandwidth integer DP chains anchors with extrapolated 5'/3' coordinates (16 bp quantized), canonical tie-breakers, and single-anchor inline traceback. Active-set SQP targets KKT gap 1e-8 (hits the 2,000-iteration cap without converging on 22 of 51 comparable runs in the independent benchmark; see Known issues).
4. **Adaptive dyadic sketch and dual ANI:** Deferred events go to the highest-EM species, masking shared keys against outrankers in an order-invariant dyadic sketch (up to 16,384 hashes, halving to 4,096 at depth).
   Dual ANI takes the tighter 95% bound of symmetric out-of-anchor survival (exact distinct trials, k-mer overlap check) and forward-search DTP containment with no-switch dual-Bonferroni error-slot filtering.
5. **Occupancy and abundance:** Presence requires Lander–Waterman uniformity, Stevens circular-span coverage, strictly monotone log10 BF at least 3.0, and combined BH/decoy q at most 0.01.
   Species rank requires ANI bound at least 0.95 and DTP occupancy GLRT below the Wilks tail (0.01 / species count) against 0.95^23 = 0.307. Abundance blends EM bases toward repeat-trimmed Horvitz–Thompson coverage, keeping strain ratios fixed.

See `METHOD.md` for equations, `CLAIM.md` for contracts, forensics, and edge regimes, and `C3_CONSTANT_AUDIT.md` for the full literal census and 0.5x/2x sweep.

## Benchmarks

### Independent Open Benchmark (v0.3.0 beside v0.2.0, Audited)

Evaluated on two pure-RefSeq databases (`bb_clinical_2500`: 2,506 genomes; `bb_refseq_8500`: 8,522 genomes + GRCh38/CHM13v2.0 = 43.12 Gb) with zero CAMI II simulation source FASTAs (12–16 CPU threads; `MetaPhlAn4` and `mOTUs3` are cross-database comparisons):

- **Wins — Host-dominated speed & ultra-low-depth clinical sensitivity:** On 10M pure human HG001 pairs, v0.3.0 runs in **8.46 s** (1.78× faster than v0.2.0 15.03 s; 2.58× faster than Sylph 21.9 s; Kraken2 30.5 s; 0 algorithmic FPs). At 10 and 25 pairs per 10M real human pairs (1e-6), v0.3.0 detects 4/4 multi-kingdom pathogens (bacteria + fungus + CMV) in **6.8–8.8 s** (v0.2.0: 11.24 s at 10 pairs) with 0 non-background FPs vs. Sylph 0/4 and Kraken2 c=0.1 0/4 at >= 10 reads (3/4 at >= 3 reads, 1 FP); however, at 100 pairs v0.3.0 drops to **3/4** (missing *K. pneumoniae* due to the depth-band regression above; v0.2.0 and Kraken2 c=0.1 detect 4/4).
- **Wins — Synthetic, hostile, and structureless nulls:** **0 of 13** false calls in v0.3.0 across random DNA, reversed/dinucleotide-shuffled DNA, empty/homopolymer FASTQs, fungal ITS2 & ONT 16S amplicons, and 3 constant-density sizes (100k, 1M, 2M) on the 48.8 GB database (100% byte-exact determinism preserved).
- **Matched-DB vs. Sylph & Kraken2:** Beats Sylph on noisy PacBio CLR CAMI II Marine (v0.3.0 F1 0.710, v0.2.0 0.717 vs. Sylph 0.115; Kraken2 0.000) and ties/leads on Zymo D6300 ONT (1.000 in both v0.2.0 and v0.3.0) and D6331 (v0.3.0 8500-DB: Illumina F1 **0.875** vs. v0.2.0 0.903 and Sylph 0.867; HiFi F1 **0.903** vs. v0.2.0 0.938 and Sylph 0.867). Trails on Zymo D6310 Log PacBio (v0.3.0 F1 **0.333**, up from 0.182, vs. Sylph 0.462, Kraken2 0.583, Sourmash 0.706), ATCC MSA-1003 HiFi 8500 (0.950 in both v0.2.0 and v0.3.0 vs. Sylph 0.974; 2500-DB: 0.788 vs. v0.2.0 0.765), and *E. coli* 90:10 minor-strain recall (within-species F1 0.667 vs. Sylph 1.000).
- **Losses — Cross-DB marker-gene profilers on complex short-read communities:** Trails `mOTUs3` and `MetaPhlAn4` on CAMI II Marine (mOTUs3 0.864–0.877, MetaPhlAn4 0.793–0.798 vs. LITTORAL-8500 v0.2.0 0.731–0.735) and CAMI II Strain Madness (MetaPhlAn4 0.632–0.649, mOTUs3 0.595–0.700 vs. v0.3.0 s0 **0.541**, v0.2.0 0.526–0.564), partly confounded by RefSeq-2026 vs. CAMI-2019 taxonomy vintage. On 12 sterile-water/reagent NTC blanks, raw calls rose from 124 (v0.2.0, 3/12 zero-call) to 137 (v0.3.0, 2/12 zero-call), underscoring paired-NTC subtraction.

---


Paired warm-cache CPU runs used 16 threads on a 32-core, 128 GiB RAM x86_64 Linux host (binary SHA-256 `f35d5c1543862c76a0fff41949154d402331c0377248ad291ff2737ac60ce577`). LITTORAL and Kraken2 include GRCh38 + T2T-CHM13v2.0 (6.22 Gb); Sylph, Bracken, and Metabuli are microbe-only. Every value comes from `benchmarks/numbers.json`.


### Independent Sealed Evaluation (v0.3.0, Aggregate-Only)

Strictly aggregate results on the sealed benchmark suite (measured on `littoral==0.3.0`; zero dataset identifiers listed; paired taxonomic aggregate mixes species F1 on 7 datasets and family F1 on 3 datasets lacking species truth; `tie_tol = 0.01`):

- **Matched-DB vs. Sylph (2,506-genome DB, n = 10):** 3 wins, 4 ties, 3 losses (mean F1 0.4759 vs. 0.4878, delta −0.0118, 95% CI −0.1092 to +0.1057).
- **Matched-DB vs. Sylph (8,522-genome DB, n = 7):** 3 wins, 2 ties, 2 losses (mean F1 0.5610 vs. 0.5025, delta +0.0585, 95% CI −0.0541 to +0.2258).
- **Matched-DB vs. Kraken2 c = 0.1 (2,506-genome DB, n = 10, host taxid excluded):** 7 wins, 0 ties, 3 losses (mean F1 0.4759 vs. 0.3657, delta +0.1103, 95% CI −0.0832 to +0.3087).
- **Cross-DB marker-gene profilers (8,522-genome DB, n = 5):** 0 wins, 0 ties, 5 losses vs. MetaPhlAn4 (mean F1 0.5854 vs. 0.7338, delta −0.1484, 95% CI −0.2063 to −0.0871) and 0 wins, 1 tie, 4 losses vs. mOTUs3 (0.5854 vs. 0.6681, delta −0.0827, 95% CI −0.1501 to −0.0297).
- **Solver convergence & speed:** EM failed to converge (hitting max 2,000 iterations) on **17 of 35 checked runs (48.6%)**; complex-community queries on the 8,522-genome index ran **9.6× to 45.0× slower** than Sylph. Read-level AMR (n = 4 isolates) trailed KMA on 3 of 4 for exact-allele F1 (0.6538 vs. 0.6705; family F1 0.7838 vs. 0.7973, 1W/1T/2L).
- **High-background spike-in & controls:** On a 99.9%-background spike-in, LITTORAL 0.3.0 recovered 2 of 2 targets with 0 non-background FPs in 7.06 s (vs. Sylph 2/2 in 9.51 s, Kraken2 2/2 with 1 microbial FP in 32.83 s; 0 false calls on unspiked control). Targeted-gene rejection on 3 reclassified controls was 2/3 zero-call (Sylph 3/3, Kraken2 0/3).

### Single-Shot Blind Cohort (Added in v0.3.0)

Eighteen ENA-verified WGS runs across seven cohorts (21 FASTQ.gz files, sealed 2026-12-19) were run once on the locked v0.3.0 binary with zero subsequent source edits. Because v0.3.0 ran first against an uncached filesystem, warm-cache runtimes are shown in the paired table below instead.

| Blind Cohort (305-genome DB, 16 threads) | v0.3.0 F1 / Confirmed | v0.3.0 Total / Calls | v0.3.0 Blind L1 | v0.2.0 | Sylph 1.1.0 (no host) |
|---|---|---|---|---|---|
| Blind Miller 2019 CSF v3 (8 runs, 6 RNA + 2 DNA) | 73 | 73 | — | 53/53 | 21 |
| Blind Langelier 2018 respiratory TA.311 (1 run) | 6 | 6 | — | 5/5 | 2 |
| Blind Gu 2021 Illumina body fluid (5 runs) | 7 | 9 | — | 7/9 | 0 |
| Blind ATCC MSA-1003 HiFi (`SRR9202034`, 30k slice)*† | 0.900 | 18/2/2 | 0.102 | 0.900 (L1 0.101) | 0.824 (14/0/6) |
| Blind ATCC MSA-1002 rep 5 (`SRR11487905`, PE)† | 0.884 | 19/4/1 | 0.203 | 0.905 (L1 0.211) | 0.974 (19/0/1) |
| Blind Zymo rep 3 (`SRR11487944`, PE) | 0.857 | 9/2/1 | 0.296 | 0.857 (L1 0.289) | 0.947 (9/0/1) |
| Blind Zymo HMW R10.4 (`ERR7287988`, 50k slice)* | 0.800 | 6/1/2 | 0.702 | 0.800 (L1 0.702) | 0.933 (7/0/1) |

- **Clinical totals (14 runs):** v0.3.0 yields 86/88 `minimap2`-confirmed detections (97.7%, at least 3 reads), up from 65/67 in v0.2.0 (+21, +32.3%) and 23 total calls in Sylph.
- **CSF v3 (8 runs):** Confirmed detections rise from 53/53 to 73/73 (+37.7%, 0 unconfirmed) because RNA-seq mNGS pairs deep rRNA stacks with scattered single-copy transcripts.
- **ATCC MSA-1002 rep 5 extra call:** Competitive `minimap2 -c` gives 39 winning reads across 24/4,096 bins (12.8% rRNA, median identity 95.0%) for *P. fluorescens* — a borderline trace/relative, not high-identity DNA (see `CLAIM.md`).
- **Partial slices and truth:** `*`Long-read runs are prefix slices (50k ONT, 30k PacBio); Zymo HMW misses *B. spizizenii* (absent from 305-gen DB). `†`ATCC Blind L1 uses copy-weighted taxonomic L1 against copy-number truth (sequence L1s in `numbers.json`).

### Core and Prior Held-Out Mock Benchmarks

Paired warm-cache wall times and peak RSS were measured at 16 threads on the same host (v0.2.0 shown as mean of 3 repeats). Across all 12 measured mocks (truth-matched L1), v0.3.0 is lower on 5, equal on 2, and higher on 5 vs v0.2.0.

| Mock Benchmark (16 CPU threads) | v0.3.0 F1 | v0.3.0 L1 | v0.3.0 RSS (MB) | v0.3.0 Wall (s) | v0.2.0 Wall (s) | Sylph Wall (s) |
|---|---|---|---|---|---|---|
| Zymo D6300 305-gen (8.79M PE, 9/0/1) | 0.947 | 0.275 | 1898.6 | 8.81 | 12.43 | 10.52 |
| Zymo D6300 1,005-gen (+*B. spiz.*, 10/0/0) | 1.000 | 0.105 | 5572.8 | 9.74 | 13.99 | — |
| Zymo D6310 staggered (47.8M PE, 7/0/3) | 0.824 | 0.034 | 1871.9 | 24.94 | 32.69 | 33.50 |
| ATCC MSA-1003 (5.0M PE, 20/3/0)† | 0.930 | 0.405 | 1853.1 | 4.01 | 6.35 | 6.31 |
| ATCC MSA-1002 even (20 sp., 19/1/1) | 0.950 | — | 1771.8 | 2.10 | 2.44 | 2.06 |
| Zymo alt MiSeq 305-gen (10 sp., 9/2/1) | 0.857 | 0.288 | 1746.4 | 1.35 | 1.63 | 1.43 |
| Zymo alt MiSeq 1,005-gen (10/2/0) | 0.909 | 0.182 | 5381.2 | 1.79 | 2.40 | — |
| HMP Mock B even SE (20 bact., 19/5/1) | 0.864 | — | 1749.8 | 3.44 | 4.40 | 4.79 |
| ONT mock metagenome (5/2/0) | 0.833 | 0.055 | 1964.5 | 3.77 | 4.39 | 3.58 |
| PacBio HiFi mock metagenome (2/0/0) | 1.000 | 0.040 | 1853.0 | 2.08 | 2.20 | 1.37 |

- **Zymo D6300:** Calls 10/10 exact genera (down from 11; spurious *Shigella* removed) and 9/9 families on 305 genomes. On 1,005 genomes, *B. spizizenii* is recovered (10/0/0; oracle sequence L1 0.038 vs 0.062, copy L1 0.038 vs 0.080).
- **Zymo D6310:** Calls 7/0/3 (F1 0.824 vs Sylph 0.750, Kraken2 c=0.1 0.227) and lowers L1 from 0.099 to 0.034 (*L. monocytogenes* 0.885 vs truth 0.891; Sylph L1 0.044).
- **ATCC MSA-1003 (`†`copy-number truth):** All 3 extra calls are `minimap2`-confirmed (*S. cerevisiae* 5,328, *L. argentoratensis* 164, HHV-3 50). Copy-weighted L1 improves 0.0595 to 0.0514; table L1 (0.405 vs 0.374) compares sequence bases against copy-number truth.
- **ATCC-1002 and HMP Mock B:** ATCC-1002 improves 19/2/1 (0.927) to 19/1/1 (0.950). HMP shifts 19/4/1 (0.884) to 19/5/1 (0.864) by recovering genuine trace *S. cerevisiae* (108 competitive reads, 39 nuclear across all 16 chr at 100% median ID; see `CLAIM.md`).
- **Long-read mocks:** ONT L1 is 0.055 (ties v0.2.0 0.055; Sylph 0.400). HiFi L1 is 0.040 (vs v0.2.0 0.0195, Sylph 0.002): *E. coli* signed error is +0.0201 vs +0.0098 and *S. cerevisiae* is -0.0201 vs -0.0098 from asymmetric saturation scaling (see `CLAIM.md`).

### Ultra-Low-Abundance Clinical Spike-In Ladder (1M HG002 Pairs)

Equal pairs of real *S. pneumoniae*, *N. meningitidis*, and HSV-1 spiked into 1M real HG002 human pairs (16 CPU threads, warm cache).

| Spike Level (pairs / pathogen) | v0.3.0 TP | v0.3.0 FP | v0.3.0 RSS (MB) | v0.3.0 Wall (s) | Sylph TP/FP | Kraken2 c=0.1 TP/FP |
|---|---|---|---|---|---|---|
| Spike 10 pairs (0.001%) | 3 | 0 | 1685.7 | 1.04 | 0/0 | 3/0 |
| Spike 25 pairs (0.0025%) | 3 | 0 | 1683.0 | 1.10 | 0/0 | 3/1 |
| Spike 100 pairs (0.01%) | 3 | 0 | 1683.6 | 1.11 | 1/0 | 3/2 |
| Spike 1000 pairs (0.1%) | 3 | 0 | 1687.6 | 1.06 | 3/0 | 3/5 |

On the 1,005-genome index, the 25-pair spike runs in 1.15 s and 5285.7 MB RSS (3/3 TP, 0 FP; v0.2.0 1.43 s, 5315.3 MB).

### Null Controls, Depth Ladders, Prior Clinical Sets, Strains, and AMR

- **Host and adversarial nulls:** 0 algorithmic false species on all 9 controls (HG002 ILMN 99.995%, HiFi 100.0%, ONT 94.3%; HG008 96.5% with 1 confirmed *C. acnes*; random 50k; 10 kb island; ILMN/ONT 16S; 5 novel viruses).
- **Amplicon and rising-depth nulls:** Zymo ONT 16S (`SRR8029984`) gives 0 calls in 2.39 s. The 8-point rising-depth null (HG002 1k–500k pairs, random DNA 1k–250k pairs) gives 0 false species, 0 false genera, and 0 false AMR.
- **Full-depth absent relatives:** *S. enterica* on the *Salmonella*-free DB gives 0 species calls (*Enterobacteriaceae*). *L. innocua* (`ERR10660307`) gives 0 *Listeria* species (genus *Listeria* + 1 verified SARS-CoV-2 carryover).
- **Depth ladders (30–100k pairs, 37 runs each):** *E. coli* K-12 is 37/37. Absent *Salmonella* is 4/37; absent *L. innocua* drops 17/37 to 14/37 (0/22 at 1,000+ pairs vs 2/22 in v0.2.0; unfiltered 35/37 to 32/37).
- **Prior clinical cohorts:** CSF v1 (8 DNA runs): 153/158 confirmed (v0.2.0 148/152, Sylph 22). CSF v2 (8 runs): 159/167 confirmed (v0.2.0 157/166, Sylph 28). Gu 2021 ONT body fluid (6 runs): 4/5 confirmed (v0.2.0 4/5, Sylph 0).
- **Two-strain *E. coli* (K-12 vs O157:H7):** Base-fraction L1 is 0.000, 0.060, 0.080, 0.045, and 0.000 across 100:0 to 0:100 (Sylph collapses K-12 to 0 on all 3 mixes). On 90:10, an unindexed ~92%-ANI *Pseudomonas* relative enters as *P. fluorescens* at 0.03%.
- **AMR and PARALLAX rescue:** `SRR12707110` yields 58 AMR loci incl. *bla*KPC-3 in 1.36 s paired warm cache (v0.2.0 mean 2.14 s; KMA 52 in 5.07 s). PARALLAX 0.7.1 (1x H100) rescues 6,633/9,914 viral reads in 145.2 s (100% purity; not re-measured in v0.3.0, rescue input byte-identical).

![Systems scaling, speedup, and ecosystem benchmarks](figures/fig2_systems_scaling_and_ecosystem.png)

### Reference Build Scaling (16 CPU Threads)

LITTORAL v0.3.0 and v0.2.0 (mean of 3 repeats) are paired warm-cache builds on the same host (byte-identical `.lit` outputs). Incumbent rows (`*`) were recorded once on the earlier 32-core host in v0.2.0.

| Reference Build (+GRCh38 + CHM13v2.0 = 6.22 Gb) | Build Wall (s) | Build RSS (MB) | Index (MB) |
|---|---|---|---|
| LITTORAL v0.3.0 — 30 gen. + AMR | 10.2 | 946.6 | 716.4 |
| LITTORAL v0.3.0 — 305 gen. + AMR | 23.7 | 1837.6 | 1694.5 |
| LITTORAL v0.3.0 — 1,005 gen. + AMR (9.87 Gb) | 82.1 | 1921.7 | 5455.1 |
| LITTORAL v0.2.0 — 30 gen. + AMR (mean of 3) | 99.7 | 1049.3 | 716.4 |
| LITTORAL v0.2.0 — 305 gen. + AMR (mean of 3) | 116.4 | 1832.5 | 1694.5 |
| LITTORAL v0.2.0 — 1,005 gen. + AMR (mean of 3) | 178.0 | 1922.0 | 5455.1 |
| Kraken2* — 305 gen. (+host) | 1121.1 | 7353.5 | 6128.3 |
| Kraken2* — 1,005 gen. (+host) | 2029.6 | 11842.8 | 11032.9 |
| Sylph* — 1,005 gen. (no host) | 2.1 | 565.3 | 142.0 |
| Metabuli* — 305 gen. (no host) | 106.6 | 68096.9 | 4113.9 |

## Limitations

- **Zero tuning knobs, not zero constants:** `v0.3.0` removes the 3x winsorization cap, `Z_99`, and `COV_SHRINK_TAU`, leaving 9 open constant-cliff rows plus 1 accepted declared error-rate level (0.01, to be exposed as a default-0.01 flag in v0.3.1).
- **Borderline and unindexed relatives:** Removing the 3x cap lets real low-depth species with rDNA stacks pass, while also admitting a false *P. fluorescens* call on 90:10 from an unindexed ~92%-ANI relative and a borderline ~95% call on blind ATCC-1002 rep 5 (see `CLAIM.md`).
- **Abundance edge regimes:** Abundance is depth times reference length (missing 15%/30% of reference reads +2.75%/+17.0% vs raw bases). Asymmetric saturation scaling shifts HiFi *E. coli* +0.0103; IQM-floor species skip error-survival correction (~11% at 0.5% error).
- **Low-depth absent relatives:** On 37-run ladders (excl. verified SARS-CoV-2 carryover), absent *Salmonella* triggers 4/37 and absent *L. innocua* triggers 14/37 (0/22 at 1,000+ pairs; unfiltered 32/37).
- **Cross-species collapse and saturation:** Keys shared by >512 postings collapse to one representative per species (`best_strain_id = unresolved` at >=1% collapsed). `unique_reads` saturates near 786,432 fragments per genome.
- **Marginal bounds and scope:** Dual ANI is the minimum of two marginal 95% bounds. Reverse-decoy q-values are not real-world FDRs (5/158 unconfirmed CSF v1, 8/167 CSF v2, 0/73 blind CSF v3, 2/9 blind Gu ILMN). No MAG binning.

## License

Apache-2.0. See `LICENSE` and `CITATION.cff`.
