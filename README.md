# LITTORAL

**Zero-tuning clinical metagenomics profiler (low build RAM; see Known issues for 8,522-genome query RAM), pathogen detector, strain resolver, and AMR profiler.**

LITTORAL profiles paired-end, single-end, PacBio HiFi, and Oxford Nanopore reads in one unified C++20/Python core. It pairs canonical open-syncmer indexing and built-in human host depletion with collinear chaining, competitive EM reassignment, 1:1 decoy FDR (declared error rate 0.01), and dual ANI estimation.

## Fixed in 0.3.2 (vs. 0.3.1)

- **Low-ANI species calls eliminated:** Replaced the upper-bound-only rank gate with a unified supported-rank rule across species (0.95), genus (0.86), and family (0.78) requiring lower bound, point estimate, and upper bound to clear the cutoff. Zero called species report identity below 0.95; real ONT mutated-reference false calls at 0.90–0.94 ANI drop from 15/30 and 13/30 to 0/30 and 0/30.
- **Quality-free error-rate estimation:** Replaced Phred-only error estimation (and legacy 0.20/0.25 clamps) with a bidirectional, variance-weighted estimator in log-survival space capped at the Jukes–Cantor DNA ceiling (0.75). Across 10 real mocks (5 variants each) and 8 CSF v1 runs (3 variants each, up to 200k reads), species-call flips drop from 26 and 73 in 0.3.1 to 0 on every dataset.
- **Unbiased discordant PE OOA weighting:** Restored the exact 50/50 Strong–Markov stopping-order average on discordant paired-end hits, removing the discordant OOA weight from the open constant-cliff list. Absent *Salmonella* holds 3/37, absent *L. innocua* drops from 17/37 to 11/37, and *E. coli* K-12 holds 37/37.
- **Reference strand and order symmetry:** `littoral build` now normalizes contigs to A/C/G/T/N, stores each contig in canonical orientation, and sorts contigs, manifest rows (rejecting duplicate genome IDs), and taxonomy rows. Indexes match SHA-256 byte-for-byte under full shuffle and reverse complement across 30-, 305-, and 2,506-genome (14.75 GB) builds.
- **32-bit format capacity guards:** `littoral build` exits cleanly (code 2, removing temp files) before overflowing the 32-bit bucket directory (about 4.29B unique keys), 32-bit sketch offset, 40-bit overflow postings, 23-bit per-key postings, or 20-bit entity index. Pre-0.3.2 `.lit` indexes remain readable with a stderr warning (`index_canonical_contigs: false`).

## Known issues (0.3.2)

- **30-bp exact-slice chimeric reads (pre-existing, exposed by removing Q40 trust):** On 2x150 PE reads built by stitching five exact 30-bp slices from `core305`, 0.3.2 calls 0/0/17 species on the first 40 genomes and 0/17/66 across all 305 genomes at 10k/100k/1M pairs. On the same 10k reads labeled Q8, 0.3.1 already called 11 (smallest 15) and 36 (first 40) vs. 0.3.2's 11 and 0.
- **EM non-convergence (persists from 0.2.0):** `em_converged = False` (hitting 2,000 iterations) on 4 of 19 runs in the frozen open eval pack and 17 of 35 checked runs in the 0.3.0 sealed baseline (22/51 comparable open runs, KKT gaps up to 3.08e-4). Scheduled for 0.4.0.
- **Large-database query RAM and complex short-read speed (persists from 0.2.0):** Builds stay compact, but querying mmaps the full index (45.8–47.1 GiB RSS on 8,522 genomes in 0.3.0 vs. Sylph 1.51–2.75 GiB) and runs 18.0x–89.5x slower than Sylph on open complex communities (9.6x–45.0x on sealed). Scheduled for 0.4.0.
- **Remaining LSO sister calls (2 of 8, unchanged from 0.3.1):** Held-out *K. variicola* (`DRR065636`) calls *K. pneumoniae* (573) and *S. mitis* (`ERR13316374`) calls *S. parapneumoniae* (2993430); both exceed 0.95 ANI on conserved core regions.
- **High low-depth call volume (measured on 0.3.0 sealed baseline):** Two unscored complex clinical runs in the 0.3.0 sealed evaluation exceeded 100 called species (over 55% under 50 estimated reads, vs. under 10 for Sylph); not yet re-run on 0.3.2.
- **Lower clinical call volume (vs. 0.3.1):** Precision rises (+25 pp on CSF v1: 61.5% to 86.8%), while totals drop: CSF v1 156 to 91, CSF v2 168 to 112, CSF v3 61 to 43, `patmg` 31 to 10, Gu ILMN 9 to 3, Gu ONT 6 to 3, Langelier 6 to 4 (37/158 confirmed lost, 4 gained; strict 31/139).
- **VZV and HIV-1 in CSF v3 `SRR8580949` (vs. 0.3.1):** Varicella-zoster virus (3050294, 66/66 unique-best reads) drops because higher ANI (0.993 to 0.997) shifts `obs/exp` from 0.102 to 0.099 below `MIN_UNIFORMITY_RAW` (0.10, now open). HIV-1 (14,099 reads, 381/381 unique-best) ascends to genus (point ANI 0.953).
- **Single-sample global error rate:** 0.3.2 estimates one global error rate per sample (using error-immune whole-genome jackknife rescue when `ani_jack_lo` exceeds the OOA upper bound on mixed-flowcell pools such as `ont_meta`).

## Highlights

- **Zero dataset-specific tuning:** Only I/O paths, thread count, and optional output flags are exposed; unknown threshold flags exit with code 2. Declared FDR level is 0.01 (0 false species on synthetic, host, amplicon, and rising-depth random nulls; 2/8 LSO sister calls).
- **Same-speed canonical indexing:** 16-thread paired builds on 30, 305, and 1,005 genomes (+6.22 Gb host, 9,866 AMR genes) take 17.82 s, 35.30 s, and 96.30 s (0.3.1 median: 18.26 s, 34.32 s, 96.89 s), with 100% SHA-256 invariance up to 2,506 genomes.
- **Zero-overhead queries:** Across 17 paired warm-cache queries (matched filesystem layer, center-byte probe 2.0 MB), median wall times and peak RSS match 0.3.1 within measurement noise (within 0.4 s and 5 MB).
- **Stronger mock accuracy and abundance:** Zymo D6310 L1 improves to 0.037 (0.3.1: 0.044; Sylph: 0.044). ATCC MSA-1002 even rises from 0.927 to 0.974 (0 FPs), Zymo alt 305/1,005 from 0.818/0.870 to 0.900/0.952, and ATCC MSA-1002 rep 5 from 0.905 to 0.927.
- **Open eval parity plus AMR gain:** Mean reconciled mock F1 matches 0.3.1 exactly at 0.7521 (7/7 mocks identical TP/FP/FN), while mean AMR+ family F1 rises from 0.8828 to 0.8862.
- **Calibrated low-depth precision:** Against 8,821 genomes (`AS1 - AS2 >= 10`, `blen >= 40`), precision jumps on CSF v1 (96/156 to 79/91, 86.8%), CSF v3 (42/61 to 38/43, 88.4%), and `patmg` (20/31 to 8/10, 80.0%), cutting other-species wins 72–82%.
- **Strict determinism:** Zero random numbers are drawn. All four TSVs are byte-identical across threads (1, 4, 16), GCC and Clang (0 FMA via `-ffp-contract=off`), 10 read shuffles, full 8.79M-pair mate swaps, and SE reverse complements.
- **Optional novel-virus rescue:** Hands unclassified reads to PARALLAX (`littoral rescue`), recovering 6,633/9,914 reads across 5 held-out viruses (100% family purity; recorded in 0.2.0, rescue input contract unchanged).

![Accuracy, retired-blind validation, and calibration](figures/fig1_accuracy_and_calibration.png)

*Figure 1 reflects the v0.3.1 benchmark suite; updated v0.3.2 numbers appear in the tables below and in `benchmarks/numbers.json`.*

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
  --emit-unclassified \
  --threads 16
```

Each run writes `species.tsv`, `strains.tsv`, `taxonomy.tsv`, `amr.tsv`, and `summary.json` atomically (`species.tsv` columns 0–15 are pinned by contract). Output paths refuse symlinks (exit 3); corrupt indexes, duplicate genome IDs, or format overflows exit 2.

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
3. **Collinear chaining and exact EM:** Bounded-bandwidth integer DP chains anchors with `ref_start`/`ref_end` dedup and 1-seed inline OOA traceback (`sketch_pool` keeps `>= 2`-seed chains). Active-set SQP targets KKT gap 1e-8 (hits 2,000 iterations on 4/19 open eval runs; see Known issues).
4. **Unified quality-free error rate:** Fast-path host OOA survival (`O(1/N)` sandwich variance) and microbial containment-vs-OOA gaps combine in log-survival space (`Z_99` host-vs-`theta_ub`, `ANI_Z_95` `F3-dual`). Jensen-corrected Phred survival runs only when neither is identifiable (`quality_unverified`).
5. **Dual ANI and supported-rank calling:** Combines exact 50/50 Strong–Markov OOA survival (projected onto `[ani_jack_lo, ani_jack_hi]` when jackknife disagrees) with fixed 4,096-hash 16-block DTP jackknife containment. A rank (0.95 species, 0.86 genus, 0.78 family) is called only when lower bound, point estimate, and upper bound all clear its cutoff, plus the DTP occupancy GLRT at species rank.

See `METHOD.md` for equations, `CLAIM.md` for contracts and edge regimes, and `C3_CONSTANT_AUDIT.md` for the full 37-constant literal census and 0.5x/2x sweep.

## Benchmarks

### Independent Open Eval Pack (v0.3.2 vs. v0.3.1, 16 CPU threads)

Paired runs on `bb_clinical_2500` (2,506 genomes, 15.3 GB) and `bb_clinical_lso` (2,498 genomes, 15.2 GB) using the frozen `run_eval.py --mode full` harness (19 datasets + nulls) on 16-core, 64 GiB RAM Linux containers (v0.3.2 uses freshly built canonical `.lit` indexes; v0.3.1 uses pre-0.3.2 `.lit` indexes).

| Open Eval Dataset (16 threads) | v0.3.2 Metric | v0.3.1 Metric | v0.3.2 Wall (s) | v0.3.2 RSS (MB) | Notes |
|---|---|---|---|---|---|
| Mean mock F1 (7 mocks) | 0.7521 | 0.7521 | 1424.0 | 15268.3 | v0.3.1 wall 1546.5 s |
| Mean AMR+ family F1 (4 CDC/FDA) | 0.8862 | 0.8828 | — | — | Exact: 0.674–0.909 |
| ATCC MSA-1003 HiFi (bb2500) | 0.7647 | 0.7647 | 172.1 | 15268.3 | 13/1/7 |
| Zymo D6331 Illumina (bb2500) | 0.8000 | 0.8000 | 691.2 | 15112.0 | 12/1/5 |
| Zymo D6331 HiFi (bb2500) | 0.8667 | 0.8667 | 200.8 | 15178.1 | 13/0/4 |
| Zymo D6300 ONT (bb2500) | 1.0000 | 1.0000 | 8.0 | 14803.6 | 11/0/0 (L1 0.315) |
| Zymo D6310 PacBio (bb2500) | 0.3333 | 0.3333 | 7.0 | 14803.8 | 2/0/8 |
| LSO same-genus sister FPs (8) | 2 | 2 | — | — | *K. var.* -> 573; *S. mitis* -> 2993430 |
| LSO low-ANI (< 0.90) calls (8) | 0 | 0 | — | — | Zero across all runs |
| `titrate_10m_100p` (of 4) | 4 | 4 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p01pct` (100p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.988 |
| `hop_0p05pct` (500p bleed, of 3) | 3 | 3 | — | — | *K. pn.* ANI 0.990 |
| `cami2_patmg_clinical` called | 10 | 31 | — | — | 8/10 confirmed as that species |

- **Nulls in open eval:** Random 100k PE is 0/1, ITS2 amplicon is 0/1, mate-swap is byte-identical. Random PE150 on `core305` gives 0 species, 0 genera, 0 families, and 0 AMR at 1k–250k pairs.
- **Chimeric 30-bp null (`core305`, 10k/100k/1M pairs):** First 40 genomes yield 0/0/17 species; all 305 genomes yield 0/17/66 species (vs. 0.3.1 0/0/0 under Q40; see Known issues and `CLAIM.md` for the Q8 control).

### Reads Needed for a Species Call (v0.3.2 Supported-Rank Rule)

Minimum reads or pairs needed for a species call in at least 9 of 12 runs (75%; 6 seeds x 2 genomes: *E. coli* and 18.9 Mb *C. neoformans*, uniform divergence, 0 host reads, true qualities; PE150/SE75 at 0.5% error, ONT 2 kb at 10% error). Overall uniform size at true identity 0.94 or below: 1/1,512 (2/252 at exact 0.95).

| True Identity | PE150 (pairs) | SE75 (reads) | ONT 2 kb (10% err, 0 host) |
|---|---|---|---|
| 0.94 (null) | 0/12 at all depths | 1/84 (1/12 at 300) | 0/12 at all depths |
| 0.96 | 100 (12/12) | 3,000 (11/12) | >10,000 (0/12) |
| 0.97 | 10 (9/12) | 1,000 (12/12) | >10,000 (0/12) |
| 0.98 | 10 (12/12) | 100 (9/12) | >10,000 (7/12) |
| 0.99 | 10 (12/12) | 30 (11/12) | 10,000 (11/12) |
| 1.00 | 10 (12/12) | 30 (12/12) | 10,000 (12/12) |

Without host reads or genome-level depth (`>= 3,000` reads), 10% unverified ONT error cannot be separated from a 90%-ANI relative, so `quality_unverified` widens the lower bound honestly and keeps real-ONT mutated-reference false calls at 0/30.

### Independent Sealed Evaluation (v0.3.0 Baseline, Aggregate-Only)

Measured on `littoral==0.3.0` (not yet re-run on v0.3.1 or v0.3.2; zero dataset identifiers; paired taxonomic aggregate mixes species F1 on 7 datasets and family F1 on 3 lacking species truth; `tie_tol = 0.01`):

- **Matched-DB vs. Sylph (2,506-gen DB, n = 10):** 3W/4T/3L (mean F1 0.4759 vs. 0.4878, delta -0.0118, 95% CI -0.1092 to +0.1057; dropping 1 shared BioSample: 3W/3T/3L, -0.0131).
- **Matched-DB vs. Sylph (8,522-gen DB, n = 7):** 3W/2T/2L (mean F1 0.5610 vs. 0.5025, delta +0.0585, 95% CI -0.0541 to +0.2258).
- **Matched-DB vs. Kraken2 c = 0.1 (2,506-gen DB, n = 10, host excluded):** 7W/0T/3L (mean F1 0.4759 vs. 0.3657, delta +0.1103, 95% CI -0.0832 to +0.3087; drop shared BioSample: 6W/0T/3L, +0.0855).
- **Cross-DB marker-gene profilers (8,522-gen DB, n = 5):** 0W/0T/5L vs. MetaPhlAn4 (0.5854 vs. 0.7338, delta -0.1484, 95% CI -0.2063 to -0.0871) and 0W/1T/4L vs. mOTUs3 (0.5854 vs. 0.6681, delta -0.0827, 95% CI -0.1501 to -0.0297).
- **AMR and spike-in controls:** AMR (n = 4) trailed KMA on 3/4 for exact F1 (0.6538 vs. 0.6705; family F1 0.7838 vs. 0.7973, 1W/1T/2L). On a 99.9%-background spike, 2/2 targets with 0 non-bg FPs in 7.06 s (Sylph 2/2 in 9.51 s, Kraken2 2/2 + 1 FP in 32.83 s). Targeted-gene rejection: 2/3 zero-call (Sylph 3/3, Kraken2 0/3).

---

Paired warm-cache CPU runs used 16 threads on 16-core, 64 GiB RAM x86_64 Linux containers (GCC/zlib binary SHA-256 `4780fe0c41eb8944...`; GCC/zlib-ng `f3fe48e5f141f879...`; matched `st_dev = 19`, center-byte mmap probe 2.0 MB). LITTORAL includes GRCh38 + T2T-CHM13v2.0 (6.22 Gb); Sylph is microbe-only. Every value comes from `benchmarks/numbers.json`.

### Retired v0.3.0 Blind Cohort (Re-Evaluated in v0.3.2)

These 18 ENA WGS runs were evaluated once as a single-shot blind cohort in v0.3.0; v0.3.2 re-evaluates the now-retired cohort on canonical `.lit` indexes (not a fresh blind draw).

| Retired Cohort (305-gen DB, 16t) | v0.3.2 F1 / Confirmed | v0.3.2 Total / Calls | v0.3.2 L1 | v0.3.1 | v0.2.0 | Sylph (no host) |
|---|---|---|---|---|---|---|
| Miller 2019 CSF v3 (8 runs) | 38 | 43 | — | 42/61 | 53/53† | 21 |
| Langelier 2018 resp. TA.311 (1 run) | — | 4 | — | 6/6† | 5/5† | 2 |
| Gu 2021 Illumina body fluid (5 runs) | — | 3 | — | 7/9† | 7/9† | 0 |
| ATCC MSA-1003 HiFi (SRR9202034, 30k)*‡ | 0.923 | 18/1/2 | 0.102 | 0.900 (0.102) | 0.900 (0.101) | 0.824 |
| ATCC MSA-1002 rep 5 (`SRR11487905`, PE)‡ | 0.927 | 19/2/1 | 0.204 | 0.905 (0.205) | 0.905 (0.211) | 0.974 |
| Zymo rep 3 (`SRR11487944`, PE) | 0.857 | 9/2/1 | 0.290 | 0.857 (0.290) | 0.857 (0.289) | 0.947 |
| Zymo HMW R10.4 (`ERR7287988`, 50k)* | 0.857 | 6/0/2 | 0.702 | 0.875 (0.687) | 0.800 (0.702) | 0.933 |

- **Competitive clinical confirmation (CSF v3):** Against 8,821 genomes (`AS1 - AS2 >= 10`, `blen >= 40`, `>= 3` decisive reads), 38/43 CSF v3 calls are confirmed (median identity >= 0.95; 5 other species wins, 0 diverged < 0.95, 0 undetermined). `†`Earlier non-competitive >= 3 aligned reads counted relatives as confirmed.
- **Mock gains:** ATCC MSA-1003 HiFi 30k improves 0.900 to 0.923 and ATCC MSA-1002 rep 5 improves 0.905 to 0.927. Zymo HMW R10.4 drops its sole FP (7/1/1 to 6/0/2, F1 0.875 to 0.857). `*`Prefix slices; `‡`copy-weighted taxonomic L1.

### Core and Prior Held-Out Mock Benchmarks

Interleaved 3-repeat paired warm-cache medians at 16 threads (matched `st_dev = 19`; Sylph column retained from prior 32-core host as reference `*`).

| Mock Benchmark (16 CPU threads) | v0.3.2 F1 | v0.3.2 L1 | v0.3.2 RSS (MB) | v0.3.2 Wall (s) | v0.3.1 Wall (s) | Sylph Wall (s)* |
|---|---|---|---|---|---|---|
| Zymo D6300 305-gen (8.79M PE, 9/0/1) | 0.947 | 0.274 | 1832.6 | 10.46 | 10.51 | 10.52 |
| Zymo D6300 1,005-gen (+*B. spiz.*, 10/0/0) | 1.000 | 0.105 | 5510.3 | 11.9 | 11.27 | — |
| Zymo D6310 staggered (47.8M PE, 7/0/3) | 0.824 | 0.037 | 1832.2 | 32.98 | 32.2 | 33.50 |
| ATCC MSA-1003 (5.0M PE, 19/3/1)† | 0.905 | 0.404 | 1801.2 | 4.1 | 4.21 | 6.31 |
| ATCC MSA-1002 even (20 sp., 19/0/1) | 0.974 | — | 1727.9 | 2.63 | 2.72 | 2.06 |
| Zymo alt MiSeq 305-gen (10 sp., 9/1/1) | 0.900 | 0.287 | 1718.7 | 1.88 | 1.83 | 1.43 |
| Zymo alt MiSeq 1,005-gen (10/1/0) | 0.952 | 0.181 | 5342.8 | 2.51 | 2.56 | — |
| HMP Mock B even SE (20 bact., 19/4/1) | 0.884 | — | 1712.0 | 4.36 | 4.47 | 4.79 |
| ONT mock metagenome (5/2/0) | 0.833 | 0.055 | 1957.4 | 4.92 | 4.73 | 3.58 |
| PacBio HiFi mock metagenome (2/0/0) | 1.000 | 0.040 | 1847.8 | 3.03 | 2.74 | 1.37 |

- **Zymo D6300 and D6310:** D6300 hits 10/0/0 on 1,005 genomes (L1 0.105 vs. 0.3.1 0.110). D6310 hits 7/0/3 with L1 0.037 (down from 0.3.1 0.044; Sylph 0.044). Zymo alt 1,005-gen rises from 0.870 to 0.952 (10/1/0, only PhiX extra).
- **ATCC MSA-1003 (`†`copy-number truth):** Copy-weighted taxonomic L1 is 0.0524 (vs. 0.3.1 0.0527); *S. odontolytica* (1660, true RefSeq ANI 94.68%) ascends to genus rank under the 0.95 lower-bound gate.
- **Long-read mocks:** ONT L1 is 0.055 (0/5 FN; Sylph 0.400). HiFi L1 is 0.040 (2/0/0; Sylph 0.002).

### Ultra-Low-Abundance Clinical Spike-In Ladder (1M HG002 Pairs)

Equal pairs of real *S. pneumoniae*, *N. meningitidis*, and HSV-1 spiked into 1M real HG002 human pairs (16 CPU threads, warm cache, 3-repeat medians).

| Spike Level (pairs / pathogen) | v0.3.2 TP | v0.3.2 FP | v0.3.2 RSS (MB) | v0.3.2 Wall (s) | Sylph TP/FP | Kraken2 c=0.1 TP/FP |
|---|---|---|---|---|---|---|
| Spike 10 pairs (0.001%) | 3 | 0 | 1390.1 | 1.58 | 0/0 | 3/0 |
| Spike 25 pairs (0.0025%) | 3 | 0 | 1585.0 | 1.58 | 0/0 | 3/1 |
| Spike 100 pairs (0.01%) | 3 | 0 | 1664.2 | 1.45 | 1/0 | 3/2 |
| Spike 1000 pairs (0.1%) | 3 | 0 | 1683.1 | 1.5 | 3/0 | 3/5 |

On the 1,005-genome index, the 25-pair spike runs in 1.49 s warm cache (0.3.1 median 1.57 s) and 3392.1 MB RSS (3/3 TP, 0 FP).

### Null Controls, Depth Ladders, Prior Clinical Sets, Strains, and AMR

- **Host and adversarial nulls:** 0 algorithmic false species on all 9 controls (HG002 ILMN 99.995%, HiFi 100.0%, ONT 94.3%; HG008 96.5% with 1 confirmed *C. acnes*; random 50k; 10 kb island; ILMN/ONT 16S; 5 novel viruses).
- **Amplicon and rising-depth nulls:** Zymo ONT 16S (`SRR8029984`) gives 0 calls in 2.18 s. The 8-point rising-depth null (HG002 1k–500k, random DNA 1k–250k) gives 0 false species, 0 false genera, and 0 false AMR.
- **Sample-composition and PCR-dup host null:** Disjoint *K. pneumoniae* + *P. aeruginosa* 5k-pair union yields exact set equality (0 added, 0 lost); 100k Q40 noise pairs and 500k HG001 pairs leave `eps` undiluted; 10x PCR-duplicated host (500x10 vs. 5,000) shifts `eps_host` by 0.00020 (0.00188 vs. 0.00168).
- **Depth ladders (30–100k pairs, 37 runs each):** *E. coli* K-12 is 37/37. Absent *Salmonella* is 3/37 (3/22 at 1,000+); absent *L. innocua* is 11/37 (2/22 at 1,000+, 1/17 at 3,000+; unfiltered 28/37), down from 17/37 in 0.3.1.
- **Prior clinical cohorts (vs. 0.3.1):** CSF v1: 79/91 competitively confirmed (0.3.1: 96/156; non-comp. 91/91). CSF v2: 112/112 (0.3.1: 160/168). Gu ONT: 3/3 (0.3.1: 5/6).
- **AMR and PARALLAX rescue:** `SRR12707110` yields 58 AMR loci incl. *bla*KPC-3 in 1.43 s (0.3.1 median 1.38 s; KMA 52 in 5.07 s). Uniform full-file `SRR12707110` ladder (10–1,000 pairs) calls *K. pneumoniae* at 8/8 depths (ANI 0.996–0.999). PARALLAX rescue: 6,633/9,914 viral reads (0.2.0).

![Systems scaling, speedup, and ecosystem benchmarks](figures/fig2_systems_scaling_and_ecosystem.png)

*Figure 2 reflects the v0.3.1 scaling plate; v0.3.2 paired timings match within noise (see tables below).*

### Reference Build Scaling (16 CPU Threads)

Interleaved 3-repeat paired warm-cache builds on 16-core, 64 GiB RAM Linux containers (median shown; v0.3.2 canonical `.lit` files differ in bytes from v0.3.1 because contigs are oriented and sorted). Incumbent rows (`*`) come from an earlier 32-core host.

| Reference Build (+GRCh38 + CHM13v2.0 = 6.22 Gb) | Build Wall (s) | Build RSS (MB) | Index (MB) |
|---|---|---|---|
| LITTORAL v0.3.2 — C. neoformans (18.9 Mb, no host) | 1.00 | 133.4 | — |
| LITTORAL v0.3.1 — *C. neoformans* (18.9 Mb, no host) | 0.94 | 100.7 | — |
| LITTORAL v0.3.2 — 30 gen. + AMR | 17.82 | 976.2 | 716.4 |
| LITTORAL v0.3.2 — 305 gen. + AMR | 35.30 | 1873.2 | 1694.5 |
| LITTORAL v0.3.2 — 1,005 gen. + AMR (9.87 Gb) | 96.30 | 1955.8 | 5455.1 |
| LITTORAL v0.3.1 — 30 gen. + AMR | 18.26 | 940.2 | 716.4 |
| LITTORAL v0.3.1 — 305 gen. + AMR | 34.32 | 1835.1 | 1694.5 |
| LITTORAL v0.3.1 — 1,005 gen. + AMR (9.87 Gb) | 96.89 | 1923.2 | 5455.1 |
| Kraken2* — 305 gen. (+host) | 1121.1 | 7353.5 | 6128.3 |
| Kraken2* — 1,005 gen. (+host) | 2029.6 | 11842.8 | 11032.9 |
| Sylph* — 1,005 gen. (no host) | 2.1 | 565.3 | 142.0 |
| Metabuli* — 305 gen. (no host) | 106.6 | 68096.9 | 4113.9 |

## Limitations

- **Zero tuning knobs, not zero constants:** 18 open constant-cliff rows remain across the 37-constant sweep (discordant OOA weight removed; `MIN_UNIFORMITY_RAW` promoted from 22-clinical-run sweep) plus 2 accepted declared levels: `ALPHA_FDR = 0.01` and `ANI_Z_95 = 1.645` (5% one-sided; `--alpha` and `--alpha-rank` planned for 0.4.0).
- **32-bit directory limit and per-genome build RAM:** `FORMAT_VERSION = 2` supports up to about 4.29B unique keys (exit 2 above limit; 64-bit planned for 0.4.0). `build` holds one genome's contigs in RAM at a time to canonicalize and sort (18.9 Mb genome: 100.7 to 133.4 MB).
- **Mosaic / conserved-block relatives:** A genome sharing 31% of bins at 0.95 local identity (true containment ~0.903) can pass independent breadth and local identity gates at low-to-moderate depth because expected breadth scales by 0.95^23 = 0.307, until depth enables `ani_jack` rejection.
- **Unverified quality at low depth:** Without host reads or sufficient depth (`>= 1` jackknife genome), error rate falls back to `quality_unverified` and widens the lower bound back to zero error (limiting low-depth ONT sensitivity; see reads-needed table above).
- **Pre-0.3.2 indexes:** Indexes built before 0.3.2 remain readable (emitting a stderr warning and `index_canonical_contigs: false`) but stay contig-order and strand dependent until rebuilt.
- **Chimeric reads, EM, and RAM:** See Known issues above (30-bp exact-slice chimeras, EM 2,000-iteration cap, and 8,522-genome query RSS are targeted for 0.3.3/0.4.0).
- **Cross-species collapse and saturation:** Keys shared by >512 postings collapse to one representative per species. `unique_reads` saturates near 786,432 fragments per genome. Reverse-decoy q-values are not real-world FDRs. No MAG binning.

## License

Apache-2.0. See `LICENSE` and `CITATION.cff`.
