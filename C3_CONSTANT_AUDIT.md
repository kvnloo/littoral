# LITTORAL v0.3.0 — Constant-Cliff Audit (C3)

All 23 perturbation rows below were run directly on the exact released `v0.3.0` binary (SHA-256 `f35d5c1543862c76a0fff41949154d402331c0377248ad291ff2737ac60ce577`) across 16 diverse real inputs (ATCC MSA-1003, HMP Mock B, Zymo alt MiSeq, 2 Gu 2021 ONT body-fluid runs, 4 Miller 2019 CSF DNA runs, 10-pair clinical spike-in, 3 leave-species-out depth-ladder subsamples, PacBio HiFi mock, ONT mock, and *K. pneumoniae* AMR isolate `SRR12707110`, filtering `called == 1` on both `species.tsv` and `amr.tsv`).

## 1. Automated Literal Census (`src/littoral/`)
- **C++20 headers/sources (`src/littoral/_native/`):** 4,009 numeric literal occurrences (190 distinct tokens), 95 named `constexpr` constants.
- **Python modules (`src/littoral/*.py`):** 169 numeric AST literal occurrences (34 distinct tokens), 0 named statistical constants.
- **User-facing accuracy tuning knobs:** 0 (only I/O paths, `--threads`, and optional output-emission flags).

## 2. Constants Eliminated or Canonicalized in v0.3.0
- **Eliminated `ZIP_winsor_mult = 3` (`cap = max(2, 3 * median_nz)`):** Replaced by outlier-immune forward-search DTP occupancy GLRT (`dtp_occupancy_log_glrt`), reusing `dtp_tail_log_glrt` and `DTP_MIN_BULK_BINS = 8`.
- **Eliminated `Z_99 = 2.3263478740408408`:** Unified `estimate_ani_dual` onto the exact right-censored `dtp_tail_log_glrt` profile GLRT.
- **Decoupled `MIN_LOG10_BF = 3.0` from occupancy ascent:** Occupancy ascent now uses the exact one-sided Wilks Bonferroni tail `0.5 * erfc(sqrt(g_occ)) < ALPHA_FDR / ns` (`span_alpha`, reused from `circular_span_pvalue`).
- **Eliminated `COV_SHRINK_TAU = 0.10`:** Replaced by canonical unit-nat prior (`tau = 1.0`, `w = det_u^2 * occ_cons^2 / (1 + se_log^2 + se_err^2)`); the unit-nat exponents (`2`) on `det_u` and `occ_cons` are quadratic precision weights documented in Section 4.
- **Replaced empirical `0.40` inside occupancy GLRT:** Replaced by exact derived `occ_alpha0 = SPECIES_ANI_CUTOFF^K_MER = 0.95^23 = 0.307357`.

## 3. Perturbation Sweep (`0.5x / 2x`, exact `v0.3.0` binary)

| Constant | File | Value | Class | Low (`0.5x` or lower) | High (`2x` or higher) | Notes |
|---|---|---|---|---|---|---|
| `ALPHA_FDR` | `types.hpp` | 0.01 | DERIVED | sp +0/-0, amr +0/-0 | sp +0/-1, amr +0/-0 | Standard 1% FDR level; gates BH/TD presence FDR, DTP tail test, circular span, and Wilks Bonferroni `span_alpha = ALPHA_FDR / ns`. |
| `MIN_LOG10_BF` | `types.hpp` | 3.0 | CLIFF/HEURISTIC (ACCEPTED) | sp +13/-0, amr +0/-0 | sp +0/-33, amr +0/-0 | Jeffreys strong-evidence log10 Poisson GLRT (`~1000:1`). Decoupled from occupancy ascent in v0.3.0; now 100% strictly monotone (`+13/-0` at 1.5, `+0/-33` at 6.0). |
| `MIN_UNIQUE_READS` | `types.hpp` | 3 | CLIFF/HEURISTIC (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-9, amr +0/-0 | Minimum deduplicated species-unique fragments; strictly monotone, suppresses 1-2 read singleton noise. |
| `MIN_OBS_BINS` | `types.hpp` | 3 | CLIFF/HEURISTIC (ACCEPTED) | sp +2/-0, amr +0/-0 | sp +0/-9, amr +0/-0 | Minimum distinct occupied genomic bins; strictly monotone. |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | 0.40 | CLIFF/HEURISTIC (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-8, amr +0/-0 | Species-unique Lander-Waterman breadth ratio floor (retained after `z_lw` sweep showed no single-CV replacement). Occupancy GLRT replaced `0.40` with derived `0.95^23`. |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | 0.25 | CLIFF/HEURISTIC (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-4, amr +0/-0 | Best-tier / strain-level breadth ratio floor; protects shared-region strains. |
| `MIN_UNIFORMITY_RAW` | `types.hpp` | 0.10 | HARMLESS_FLAT | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Raw (pre-dedup) breadth floor against extreme PCR/amplicon stacks; `+0/-0` across 16 inputs. |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | 0.95 | DERIVED | sp +22/-0, amr +0/-0 | sp +0/-54, amr +0/-0 | Canonical prokaryotic species ANI boundary (Jain et al. 2018); strictly monotone. |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | 8 | INFRA/TILE (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Minimum bulk support (`J / 2` for `J = 16` genomic blocks) before applying `dtp_tail_log_glrt`; `+0/-0` flat on the 16 real inputs (note: in isolation, `3` hot bins + `7` singletons yields GLRT `~58,000` vs `+ 8` singletons yields `0`; the Lander–Waterman uniformity floor dominates such sparse inputs). |
| `TARGET_DYAD_SKETCH_SIZE` | `types.hpp` | 16384 | CLIFF/HEURISTIC (ACCEPTED) | sp +2/-2, amr +0/-0 | sp +0/-8, amr +0/-0 | Adaptive low-depth 54-bit sketch cap (`4 * TARGET_SKETCH_SIZE`); balances `LINN_LSO` sensitivity (`17->14/37`) vs clinical CSF recall (`153/158`). |
| `DYAD_SKETCH_BUDGET` | `types.hpp` | 65536 | INFRA/TILE (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Per-genome deduplicated event budget before dyadic halving down to `4,096`; `+0/-0` flat. |
| `CHAIN_LOOKBACK` | `types.hpp` | 16 | INFRA/TILE (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Bounded-bandwidth collinear chaining DP lookback; `+0/-0` flat. |
| `CHAIN_MAX_GAP` | `types.hpp` | 1000 | INFRA/TILE (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Maximum inter-anchor genomic gap (bp); `+0/-0` flat. |
| `CHAIN_BASE_INDEL` | `types.hpp` | 64 | INFRA/TILE (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Free indel slack (bp) in chaining DP; `+0/-0` flat. |
| `PE_MAX_INSERT` | `types.hpp` | 2500 | INFRA/TILE (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Maximum concordant FR insert size (bp); `+0/-0` flat. |
| `MAX_FRAG_CANDS` | `types.hpp` | 32 | INFRA/TILE (ACCEPTED) | sp +2/-0, amr +1/-1 | sp +1/-4, amr +2/-0 | Top-K fragment candidates retained (plus ALL near-tied hits with `q_dll <= 4`). |
| `AMR_MIN_COV_FRAC` | `types.hpp` | 0.70 | CLIFF/HEURISTIC (ACCEPTED) | sp +0/-0, amr +1/-0 | sp +0/-0, amr +0/-4 | Minimum AMR CDS breadth fraction; strictly monotone on called AMR genes (`+1/-0`, `+0/-4`). |
| `AMR_MIN_DEPTH` | `types.hpp` | 1.0 | HARMLESS_FLAT | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Minimum AMR CDS mean depth; `+0/-0`. |
| `AMR_MIN_ANI` | `types.hpp` | 0.90 | CLIFF/HEURISTIC (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-2 | Minimum AMR CDS ANI; strictly monotone (`+0/-0`, `+0/-2`). |
| `AMR_MIN_READS` | `types.hpp` | 3.0 | HARMLESS_FLAT | sp +0/-0, amr +0/-0 | sp +0/-0, amr +0/-0 | Minimum AMR CDS estimated reads; `+0/-0`. |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | 16 | CLIFF/HEURISTIC (ACCEPTED) | sp +6/-0, amr +0/-0 | sp +0/-2, amr +0/-0 | Shared-EC cross-species bleed tier (`4.0` nats). Smooth `exp(-0.25 * qd)` tested and rejected (double-penalized 1-4 nat gaps, adding `+4..5` `SALM_LSO` FPs and `+19..22` CSF calls). |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | 4 | CLIFF/HEURISTIC (ACCEPTED) | sp +2/-0, amr +0/-0 | sp +0/-2, amr +0/-0 | Species/strain-unique and multi-species EC tie tier (`1.0` nat). |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | 2 | CLIFF/HEURISTIC (ACCEPTED) | sp +0/-0, amr +0/-0 | sp +2/-1, amr +0/-0 | Best-tier OOA/sketch accumulation cutoff (`0.5` nat). |

## 4. Derived Mathematical Constants & Domain Clamps (Documented Exemptions)

| Constant / Bound | File | Value | Class | Justification |
|---|---|---|---|---|
| `ANI_Z_95` | `types.hpp` | 1.6448536269514722 | DERIVED | Exact one-sided standard normal quantile `Phi^{-1}(0.95)`. |
| `T_95_15` | `stats.hpp` | 1.753050355692555 | DERIVED | Exact one-sided Student-t quantile `t_{0.95, 15}` for `J = 16` genomic blocks. |
| `IQR_TO_SD` | `stats.hpp` | 1.3489795003921634 | DERIVED | Exact Gaussian IQR-to-SD factor `2 * Phi^{-1}(0.75)`. |
| `40.0` | `stats.hpp` | 40.0 | DERIVED | IEEE-754 double Poisson saturation (`exp(-40) < 2^{-53}`). |
| `0.5` ANI floor | `stats.hpp` | 0.5 | ACCEPTED | Consistent `[0.5, 1.0]` ANI reporting/domain floor across all ANI clamps (`estimate_ani_dual`, `stats.hpp`). |
| `0.01`, `0.9999` | `chainer.hpp` | 0.01, 0.9999 | ACCEPTED | Numerical survival-probability clamp avoiding `log(0)` and `log(1)` in fragment LLR. |
| `93` | `profiler.hpp` | 93 | DERIVED | Maximum FASTQ Phred+33 ASCII quality (`126 - 33 = 93`). |
| `0.2`, `0.25`, `0.002`, `0.005`, `1e-5`, `1e-4`, `0.99` | `profiler.hpp` | see code | ACCEPTED | Error-rate / host-FPR / bleed-rate numerical bounds (`[0, 0.25]` sequencing error ceiling, `[1e-4, 0.20]` host Bloom FPR clamp). |
| `0.05`, `1.0`, `32` | `profiler.hpp` | 0.05, 1.0, 32 | ACCEPTED | Minimum strain-accessible fraction (`5%`) and minimum effective bin floor (`32`). |
| `16`, `24`, `32`, `4096`, `1e-8`, `1e-12`, `1e-300`, `1e6` | `_native/*.hpp` | see code | INFRA/TILE | Block count `J = 16`, prefetch/tile widths, histogram cap `4096`, and IEEE-754 solver/bisection tolerances. |
| `occ_cons^2` | `profiler.hpp` | exponent 2 | ACCEPTED | Quadratic inverse-variance precision weights scaling shrinkage `w` smoothly to `0` at low deduplicated occupancy or incomplete coverage. |
| `0.25` (eps_eff domain clamp) | `stats.hpp` | `0.25` | ACCEPTED | Identical to the existing `eps_eff` upper bound in `estimate_ani_dual` (`stats.hpp`); `eps_eff` is the mean Phred per-base sequencing error probability (`< 0.01` for Illumina/HiFi, `~0.01–0.10` for ONT), and `0.25` is strictly bounded below the `0.75` uniform random DNA substitution rate so malformed Phred strings cannot overflow `error_slot_min_count`. |
| `/ 3.0`, `< 2U` (`error_slot_min_count`) | `stats.hpp` | `3.0`, `2U` | ACCEPTED | `3 = 4 - 1` DNA alphabet substitution count for 1-SNP back-mutation rate `med_u * eps / 3`; `< 2U` trivial guard (largest threshold relative to depth is `0.41 * median` at `median = 22` and `eps = 0.25`; `4/21` at `eps = 0.005`). |
| `z_bonf` (`estimate_bulk_cov_sat`) | `stats.hpp` | `sqrt(-2*log(alpha/n_slots))` | ACCEPTED | Exact Gaussian Bonferroni upper-tail z-score derived directly from `ALPHA_FDR / n_slots` (paired with `log_poisson_sf` at `ALPHA_FDR / n_slots` for repeat trimming of `mean_all`). |
