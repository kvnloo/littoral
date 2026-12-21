# LITTORAL v0.3.2 — Constant-Cliff Audit (C3)

Verified against `v0.3.2` (`src/` tree `2dcdae490214bb9c59e793891fd02831484feb36`; Linux x86_64 GCC/zlib binary `4780fe0c41eb894433811bb5c4987c08548c1c01e013b27fa512885b8311588a`; Linux x86_64 GCC/zlib-ng binary `f3fe48e5f141f879958862f11d99fe9335975da3a7133bd87f099435bc4faa2e`).

## 1. Automated Literal Census (`src/littoral/`)

- **Python AST (`src/littoral/*.py`):** 169 numeric literal occurrences (34 distinct).
- **C++20 lexer (`src/littoral/_native/*.{hpp,cpp}`):** 4591 numeric literal occurrences (226 distinct; 107 `constexpr` declarations).

## 2. Constants Eliminated or Canonicalized through v0.3.2

- **`ZIP_winsor_mult = 3` (`profiler.hpp`):** Replaced in v0.3.0 by forward-search DTP tail GLRT (`dtp_tail_log_glrt` + `rtp_log_stats`).
- **`COV_SHRINK_TAU` (`profiler.hpp`):** Eliminated in v0.3.0.
- **`0.40` inside occupancy GLRT:** Replaced in v0.3.0 by exact `occ_alpha0 = SPECIES_ANI_CUTOFF^K_MER = 0.95^23 = 0.307357`.
- **`TARGET_DYAD_SKETCH_SIZE` / `DYAD_SKETCH_BUDGET` (`types.hpp`):** Removed in v0.3.1 (fixed 4,096-hash sketch restored).
- **`DISCORDANT_UNPAIRED_OOA_WEIGHT` (`chainer.hpp:979`):** **Eliminated in v0.3.2** — replaced by the exact 50/50 Strong–Markov stopping-order average `2U * op.ooa2_e2 + oe2` for discordant `other_i < 0` pairs (and exact symmetric 50/50 average for untied `other_i >= 0` pairs; `max |bias| = 0.00046` vs. `-0.01095`).
- **Legacy error-rate clamps `0.20` (host) and `0.25` (quality/ANI/bulk-cov/species-bleed):** **Replaced in v0.3.2** by the derived 4-letter DNA Jukes–Cantor ceiling `MAX_DNA_ERR_RATE = 0.75` (`MAX_DNA_THETA = log(4)`). *(Strain-bleed clamp `0.25` remains and is swept below as `STRAIN_BLEED_CAP`: `0/0/0/0` `HARMLESS_FLAT`.)*

## 3. Perturbation Sweep (`0.5x / 2x`, 37 Constants, 16-Input Corpus)

Build-time constants (`rebuild_idx = yes`) rebuild `core305.lit` for each perturbed binary. Every non-exempt constant with at least 1 species or AMR flip is classified `CLIFF/HEURISTIC` and tracked 1-to-1 as open (zero hidden rows). Both `ALPHA_FDR = 0.01` and `ANI_Z_95 = 1.6448536` (`Phi^{-1}(0.95)`) are accepted declared statistical operating-point levels (`--alpha` and `--alpha-rank` planned for v0.4.0); `Z_99 = 2.3263479 = Phi^{-1}(1 - ALPHA_FDR)` is derived directly from `ALPHA_FDR`.

| Constant | File | Rebuilds idx | Low sp | High sp | Low AMR | High AMR | Total flips | Class |
|---|---|---:|---|---|---|---|---:|---|
| `ALPHA_FDR` | `types.hpp` | no | `+1/-0` | `+0/-1` | `+0/-0` | `+0/-0` | 2 | DECLARED_LEVEL |
| `AMR_MIN_ANI` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-2` | 2 | CLIFF/HEURISTIC |
| `AMR_MIN_COV_FRAC` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+1/-0` | `+0/-2` | 3 | CLIFF/HEURISTIC |
| `AMR_MIN_DEPTH` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `AMR_MIN_READS` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `ANI_Z_95` | `types.hpp` | no | `+21/-1` | `+1/-23` | `+0/-0` | `+0/-0` | 46 | DECLARED_LEVEL |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | no | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `CHAIN_BASE_INDEL` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `CHAIN_LOOKBACK` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `CHAIN_MAX_GAP` | `types.hpp` | no | `+0/-1` | `+0/-0` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | no | `+0/-0` | `+0/-1` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `FAMILY_ANI_CUTOFF` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | DOMAIN_STD* |
| `GENUS_ANI_CUTOFF` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | DOMAIN_STD* |
| `MAX_AMR_POSTINGS` | `types.hpp` | yes | `+0/-0` | `+0/-0` | `+1/-1` | `+0/-0` | 2 | CLIFF/HEURISTIC |
| `MAX_FRAG_CANDS` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+1/-1` | `+2/-0` | 4 | CLIFF/HEURISTIC |
| `MAX_OCC_PER_AMR` | `types.hpp` | yes | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `MAX_OCC_PER_GENOME` | `types.hpp` | yes | `+0/-0` | `+0/-1` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `MAX_SPECIES_PER_KEY` | `types.hpp` | yes | `+2/-1` | `+0/-0` | `+0/-0` | `+0/-0` | 3 | CLIFF/HEURISTIC |
| `MAX_TOTAL_POSTINGS` | `types.hpp` | yes | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `MIN_LOG10_BF` | `types.hpp` | no | `+1/-0` | `+0/-11` | `+0/-0` | `+0/-0` | 12 | CLIFF/HEURISTIC |
| `MIN_OBS_BINS` | `types.hpp` | no | `+0/-1` | `+0/-4` | `+0/-0` | `+0/-0` | 5 | CLIFF/HEURISTIC |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | no | `+0/-0` | `+0/-2` | `+0/-0` | `+0/-0` | 2 | CLIFF/HEURISTIC |
| `MIN_UNIFORMITY_RAW` | `types.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 (10†) | CLIFF/HEURISTIC† |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | no | `+0/-0` | `+0/-12` | `+0/-0` | `+0/-0` | 12 | CLIFF/HEURISTIC |
| `MIN_UNIQUE_READS` | `types.hpp` | no | `+0/-0` | `+0/-4` | `+0/-0` | `+0/-0` | 4 | CLIFF/HEURISTIC |
| `PE_MAX_INSERT` | `types.hpp` | no | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `SIGMA_HOST_BIO` | `profiler.hpp` | no | `+0/-0` | `+0/-1` | `+0/-0` | `+0/-0` | 1 | CLIFF/HEURISTIC |
| `SIG_DIV_HALF` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | no | `+43/-0` | `+0/-46` | `+0/-0` | `+0/-0` | 89 | DOMAIN_STD |
| `STRAIN_BLEED_CAP` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | no | `+6/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 6 | CLIFF/HEURISTIC |
| `UNVERIFIED_Q_FLOOR_G` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `UNVERIFIED_Q_FLOOR_OUT` | `profiler.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `Z99_EXP_CAP` | `stats.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARMLESS_FLAT |
| `Z_99` | `stats.hpp` | no | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | 0 | HARDCODED_NORMAL_QUANTILE |
| `Z_99_HOST_GATE` | `profiler.hpp` | no | `+0/-1` | `+0/-0` | `+0/-0` | `+0/-0` | 1 | HARDCODED_NORMAL_QUANTILE |

*(Summary of 37 swept constants: **18 open `CLIFF/HEURISTIC` rows** [all non-exempt rows with >= 1 flip; exact 1:1 parity with `KEPT_CLIFFS.md`], **12 `HARMLESS_FLAT` rows** [incl. `SIG_DIV_HALF`, `BEST_QDLL_CUTOFF`, `UNVERIFIED_Q_FLOOR_{OUT,G}`, `STRAIN_BLEED_CAP`], **2 accepted declared operating-point levels** [`ALPHA_FDR = 0.01`, `ANI_Z_95 = 1.6448536`], **2 derived `Phi^-1(1 - ALPHA_FDR)` quantiles** [`Z_99`, `Z_99_HOST_GATE`], and **3 domain rank standards** [`SPECIES/GENUS/FAMILY_ANI_CUTOFF`]. `*``GENUS_ANI_CUTOFF` and `FAMILY_ANI_CUTOFF` report 0 flips because the 16-input C3 corpus tracks `species.tsv` and `amr.tsv`, not `taxonomy.tsv` genus/family ranks.)*

*(†`MIN_UNIFORMITY_RAW = 0.10` is `0/0/0/0` on the 16-input mock C3 corpus, but on the 22-run clinical corpus [CSF v1, CSF v3, Gu ONT] `0.05` adds **2** species calls [`+csf_v3_SRR8580949:3050294` VZV, `+csf_v3_SRR8580997:1282` *S. epidermidis*] and `0.20` removes **8** species calls [10 total flips; `paired_v031_arms_v032.json`]. Classified `CLIFF/HEURISTIC` [open] by the table's own rule and prioritized for v0.4.0.)*

*(Unswept auxiliary internal literals queued for v0.4.0 sweep: `4096` per-read host OOA sum cap, `trig_h[16]` duplicate-trigger ring size, `2.001` truncated-Binomial boundary epsilon, and legacy `host_gate_m` / fast-path host depletion constants `-11.5129`, `0.05`, `5.0`, `0.002` that now feed `accum_host_ooa`.)*

## 4. Declared Levels, Derived Constants & Domain Clamps

| Constant / Bound | File | Value | Class | Justification |
|---|---|---|---|---|
| `ALPHA_FDR` | `types.hpp` | 0.01 | DECLARED_LEVEL | Declared BH/decoy presence FDR (`+1/-0` lo, `+0/-1` hi); `--alpha` CLI flag planned for v0.4.0. |
| `ANI_Z_95` | `types.hpp` | 1.6448536269514722 | DECLARED_LEVEL | Declared one-sided 5% rank-confidence quantile `Phi^{-1}(0.95)` (`+21/-1` lo, `+1/-23` hi); governs supported-rank bounds, `theta_ub`, and `F3-dual`. `--alpha-rank` CLI flag planned for v0.4.0. |
| `Z_99` / `Z_99_HOST_GATE` | `stats.hpp`, `profiler.hpp` | 2.3263478740408408 | HARDCODED_NORMAL_QUANTILE | Exact one-sided normal quantile `Phi^{-1}(1 - ALPHA_FDR)` derived from `ALPHA_FDR = 0.01` (DTP tail check: `0/0/0/0`; host-vs-`theta_ub` gate: `+0/-1` lo, `0/0` hi). Will track `--alpha` dynamically in v0.4.0. |
| `T_95_15` | `stats.hpp` | 1.753050355692555 | DERIVED | Exact one-sided Student-t quantile `t_{0.95, 15}` for `J = 16` genomic blocks. |
| `IQR_TO_SD` | `stats.hpp` | 1.3489795003921634 | DERIVED | Exact Gaussian IQR-to-SD factor `2 * Phi^{-1}(0.75)`. |
| `MAX_DNA_ERR_RATE` | `stats.hpp` | 0.75 | DERIVED | 4-letter DNA Jukes–Cantor random-substitution ceiling (`MAX_DNA_THETA = log(4)`). |
| `40.0` | `stats.hpp` | 40.0 | DERIVED | IEEE-754 double Poisson saturation (`exp(-40) < 2^{-53}`). |
| `SPECIES/GENUS/FAMILY_ANI_CUTOFF` | `types.hpp` | 0.95 / 0.86 / 0.78 | DOMAIN_STD | Standard microbial ANI rank boundaries. |
| `0.5` ANI floor | `stats.hpp` | 0.5 | ACCEPTED | Consistent `[0.5, 1.0]` ANI reporting floor. |
