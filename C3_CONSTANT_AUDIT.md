# LITTORAL v0.3.1 — Constant-Cliff Audit (C3)

All 24 audited rows (21 retained + restored `Z_99` & `Z99_EXP_CAP` + `DISCORDANT_UNPAIRED_OOA_WEIGHT`; `TARGET_DYAD_SKETCH_SIZE` & `DYAD_SKETCH_BUDGET` removed) below were run directly on the exact released `v0.3.1` binary (SHA-256 `d89bf582678f70e46820cff5f08247290f593ec9b48cb33493dd09daef707d38`) across 16 diverse real inputs (ATCC MSA-1003, HMP Mock B, Zymo alt MiSeq, 2 Gu 2021 ONT body-fluid runs, 4 Miller 2019 CSF DNA runs, 10-pair clinical spike-in, 3 leave-species-out depth-ladder subsamples, PacBio HiFi mock, ONT mock, and *K. pneumoniae* AMR isolate `SRR12707110`, filtering `called == 1` on both `species.tsv` and `amr.tsv`).

## 1. Automated Literal Census (`src/littoral/`)
- **C++20 headers/sources (`src/littoral/_native/`):** 3,911 numeric literal occurrences (189 distinct tokens), 102 `constexpr` qualifiers.
- **Python modules (`src/littoral/*.py`):** 169 numeric AST literal occurrences (31 distinct tokens), 0 named statistical constants.
- **User-facing accuracy tuning knobs:** 0 (only I/O paths, `--threads`, and optional output-emission flags).

## 2. Constants Eliminated or Canonicalized in v0.3.0
- **Eliminated `ZIP_winsor_mult = 3` (`cap = max(2, 3 * median_nz)`):** Replaced by outlier-immune forward-search DTP occupancy GLRT (`dtp_occupancy_log_glrt`), reusing `dtp_tail_log_glrt` and `DTP_MIN_BULK_BINS = 8`.
- **`Z_99 = 2.3263478740408408` (eliminated in v0.3.0, restored in v0.3.1):** Restored in `estimate_ani_dual` (put-back R8) to keep absent-relative depth ladders at or below v0.2.0 (`dtp_tail_log_glrt` stays active in `dtp_occupancy_log_glrt`). Listed in Sections 3 and 4; scheduled to follow `--alpha` in v0.4.0.
- **Decoupled `MIN_LOG10_BF = 3.0` from occupancy ascent:** Occupancy ascent now uses the exact one-sided Wilks Bonferroni tail `0.5 * erfc(sqrt(g_occ)) < ALPHA_FDR / ns` (`span_alpha`, reused from `circular_span_pvalue`).
- **Eliminated `COV_SHRINK_TAU = 0.10`:** Replaced by canonical unit-nat prior (`tau = 1.0`, `w = det_u^2 * occ_cons^2 / (1 + se_log^2 + se_err^2)`); the unit-nat exponents (`2`) on `det_u` and `occ_cons` are quadratic precision weights documented in Section 4.
- **Replaced empirical `0.40` inside occupancy GLRT:** Replaced by exact derived `occ_alpha0 = SPECIES_ANI_CUTOFF^K_MER = 0.95^23 = 0.307357`.

## 3. Perturbation Sweep (`0.5x / 2x`, exact `v0.3.1` binary)

| Constant | File | Low sp | High sp | Low AMR | High AMR | Class |
|---|---|---|---|---|---|---|
| `ALPHA_FDR` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | ACCEPTED_LEVEL |
| `MIN_LOG10_BF` | `types.hpp` | `+14/-0` | `+0/-32` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `MIN_UNIQUE_READS` | `types.hpp` | `+0/-0` | `+0/-7` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `MIN_OBS_BINS` | `types.hpp` | `+2/-0` | `+0/-7` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | `+0/-0` | `+0/-12` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | `+0/-0` | `+0/-3` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `MIN_UNIFORMITY_RAW` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | `+24/-0` | `+0/-58` | `+0/-0` | `+0/-0` | DOMAIN_STD |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `CHAIN_LOOKBACK` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `CHAIN_MAX_GAP` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `CHAIN_BASE_INDEL` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `PE_MAX_INSERT` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `MAX_FRAG_CANDS` | `types.hpp` | `+4/-0` | `+1/-4` | `+1/-1` | `+2/-0` | CLIFF/HEURISTIC |
| `AMR_MIN_COV_FRAC` | `types.hpp` | `+0/-0` | `+0/-0` | `+1/-0` | `+0/-4` | CLIFF/HEURISTIC |
| `AMR_MIN_DEPTH` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `AMR_MIN_ANI` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-2` | CLIFF/HEURISTIC |
| `AMR_MIN_READS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | `+10/-0` | `+0/-1` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | `+4/-0` | `+0/-3` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `DISCORDANT_UNPAIRED_OOA_WEIGHT` | `chainer.hpp:979` | `17/37 -> 20/37` *L. inn.*, `3/37 -> 6/37` *Salm.* | `2U*(op+oe2)` (v0.2.0/v0.3.1) | `n/a` | `0/6 -> 6/6` at 0.950 | CLIFF/HEURISTIC |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | `+0/-0` | `+1/-0` | `+0/-0` | `+0/-0` | CLIFF/HEURISTIC |
| `Z_99` | `stats.hpp` | `+2/-0` | `+0/-0` | `+0/-0` | `+0/-0` | DERIVED_QUANTILE |
| `Z99_EXP_CAP` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | HARMLESS_FLAT |

*(Note on `DISCORDANT_UNPAIRED_OOA_WEIGHT`: restoring `chainer.hpp:979` from `v0.3.0`'s `2U * op.ooa2_e2 + oe2` back to `v0.2.0`'s `2U * (op.ooa2_e2 + oe2)` is counted as an open `CLIFF/HEURISTIC` because it was retained for the absent-relative ladder bar; replacing `TARGET_DYAD_SKETCH_SIZE` leaves **9 open constant-cliff rows** plus **1 accepted declared error-rate level** `ALPHA_FDR = 0.01`.)*

## 4. Derived Mathematical Constants & Domain Clamps (Documented Exemptions)

| Constant / Bound | File | Value | Class | Justification |
|---|---|---|---|---|
| `Z_99` | `stats.hpp` | 2.3263478740408408 | DERIVED | Restored in v0.3.1 (v0.2.0 put-back R8): exact one-sided normal quantile `Phi^{-1}(0.99)` inside `estimate_ani_dual`'s DTP tail check. **Hard-coded:** does not yet track `ALPHA_FDR`; will be updated to follow `--alpha` when exposed in v0.4.0. |
| `4.0` (`std::min(4.0, Z_99 * se_log_lam)`) | `stats.hpp` | 4.0 | DERIVED / FLAT | Restored in v0.3.1 (v0.2.0 put-back R8): overflow guard preventing `exp(Z_99 * se_log_lam)` from exceeding `exp(4) ~= 54.6` when bulk `se_log_lam` is huge (`HARMLESS_FLAT`: `0/0` across `2.0..8.0`). |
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
