# LITTORAL v0.11.0 — Adversarial Constant-Cliff Audit (`C3`)

The main 62-constant baseline sweep table below is carried over from the audited `0.9.0` single-binary sweep (`143ab22724db2c125e76dd09f635ef51be40daa8e6ad2482c4d7a595de9bd0f8`, Linux x86_64 GCC vendored `zlib-ng 2.3.3`), paired with the unified `0.11.0` sweep (exact release binary, unified `0.8690` 3-mock baseline) at the bottom of this file. That baseline sweep covers **21 real/clinical/null/AMR/PacBio/rRNA/200kb-ultralong inputs** (16 core clinical/mock/ladder/AMR inputs + PacBio `zymo_d6310_pacbio` + 3 real multi-copy bacterial M16/M23 rRNA operon amplicon fixtures: *E. coli* 16S, *S. enterica* 23S, *B. subtilis* 5 kb operon + 1 synthetic 200 kb ultra-long fixture `UL200K_C3`). Covers all **61** active species/AMR-call constants (`C01–C33` plus `OCC_NB_ARC_FRAC`) plus **`e_max_host`** (`1 - AMR_MIN_ANI = 0.10`, AMR host-linkage off-host bleed ceiling) plus **10** `v0.10.0` coherent paired-end outlier constants (empirically swept at `0.5x`/`2.0x` across 3 real multi-platform vetted mocks: `ERR11422908` MiSeq Zymo10, `SRR12829161` HiSeq 4000 Zymo10, `SRR32629729` NextSeq 1000 D6331) plus **1** `v0.10.0` AMR mate-projection clamp width (`+-1 K_MER = 23 bp`) minus **1** retired `LOF_ANCHOR_MIN_SHARE` plus **10** `v0.11.0` audited constants (`RHO_XTALK`, `TARGET_CAP`, `AMR_BRIDGE_MAX_MISS`, `AMR_BRIDGE_MIN_CHROM_INS`, `AMR_INS_SD_FLOOR`, `LOF_N0_INFO`, `LOF_CAUCHY_DEADZONE`, `LOF_DOF_W_MIN`, `LOF_ALPHA_SCALE_MIN`, `LOF_MAX_MINORITY_SHARE`) = **82 audited constants**.

- **Open cliffs (`OPEN_CLIFF`):** **28** (`20` species/AMR-call cliffs + `1` AMR host-linkage ceiling `e_max_host = 0.10` + `5` empirically sensitive coherent-PE outlier constants [`ETA_0`, `NU_0`, `TAU2_0`, `LOF_LOO_MIN_LBF`, `TARGET_CAP = 4096`; `LOF_ANCHOR_MIN_SHARE` retired] + `1` AMR `+-1 K_MER = 23 bp` mate-projection clamp width + `1` microbial cross-talk rate `RHO_XTALK = 5e-6`; all tracked openly as canonicalization targets).
- **Harmless flat (`HARMLESS_FLAT`):** **49** (`36` carried from `v0.9.0` + `10` coherent-PE outlier constants [`TAU2_0` promoted to open; `LOF_N0_INFO`, `LOF_CAUCHY_DEADZONE`, `LOF_DOF_W_MIN`, `LOF_ALPHA_SCALE_MIN`, `LOF_MAX_MINORITY_SHARE` flat] + `3` PE AMR bridging constants [`AMR_BRIDGE_MAX_MISS = 2.0`, `AMR_BRIDGE_MIN_CHROM_INS = 64`, `AMR_INS_SD_FLOOR = 20.0`, all `0` flips] with `0.0000` F1 delta across both `0.5x` and `2.0x` on all 3 real mocks; (`0` species and `0` AMR flips across `0.5x`/`2x` perturbations on all 21 inputs — including `C32_OOA_TRIAL_CAP = 4096` exercised live on `UL200K_C3`, `OCC_NB_ARC_FRAC`, `INTRA_REPEAT_BIN_PAD`, and `INTRA_REPEAT_FRAC`).
- **Declared CLI levels (`DECLARED_CLI_LEVEL`):** **2** (`ALPHA_FDR`, `ALPHA_RANK`).
- **Taxonomic rank definitions (`RANK_DEFINITION`):** **3** (`SPECIES_ANI_CUTOFF`, `GENUS_ANI_CUTOFF`, `FAMILY_ANI_CUTOFF`).
- **C++ literal census (`src/littoral/_native/`):** 284 distinct numeric literals (173 `constexpr`) scanned across C++ headers/sources (the unswept remainder being bit-packing shifts, format magic/header sizes, hash/CRC polynomials, and numerical convergence guards).

| Constant | File | Rebuild? | Low (`+sp/-sp/+amr/-amr`) | High (`+sp/-sp/+amr/-amr`) | Classification |
|---|---|---|---:|---:|---|
| `ALPHA_FDR` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-0/+0/-0` | **DECLARED_CLI_LEVEL** |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-18/+0/-0` | **OPEN_CLIFF** |
| `FAMILY_ANI_CUTOFF` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **RANK_DEFINITION** |
| `CHAIN_BASE_INDEL` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `AMR_MIN_DEPTH` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | no | `+5/-0/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `ALPHA_RANK` | `types.hpp` | no | `+0/-9/+0/-0` | `+9/-6/+0/-0` | **DECLARED_CLI_LEVEL** |
| `AMR_BUBBLE_TOL` | `profiler.hpp` | no | `+0/-0/+0/-1` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `UNVERIFIED_Q_FLOOR_G` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_OCC_PER_AMR` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C04_CORE_COLLAPSE_PCT` | `index_io.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C09_PE_MIN_OVERLAP` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C14_HOST_FAST_FRAC` | `profiler.hpp` | no | `+0/-4/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C15_HOST_SOFT_LOGP` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C24_LCA_GENUS_MAJ` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C33_ABUND_VAR_OFFSET` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MIN_LOG10_BF` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-10/+0/-0` | **OPEN_CLIFF** |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-3/+0/-0` | **OPEN_CLIFF** |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-1/+0/-0` | **OPEN_CLIFF** |
| `PE_MAX_INSERT` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `AMR_MIN_ANI` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-2` | **OPEN_CLIFF** |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `INTRA_REPEAT_BIN_PAD` | `chainer.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `Z99_EXP_CAP` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_OCC_PER_GENOME` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_AMR_POSTINGS` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C07_LC_BASE_FRAC` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C11_CONC_PREF_FRAC` | `chainer.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C14_HOST_FAST_LOGP` | `profiler.hpp` | no | `+1/-3/+0/-0` | `+1/-0/+0/-0` | **OPEN_CLIFF** |
| `C17_UNVERIFIED_ERR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C25_STRAIN_FRAC_FLOOR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MIN_UNIQUE_READS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-5/+0/-0` | **OPEN_CLIFF** |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | no | `+41/-0/+0/-0` | `+0/-52/+0/-0` | **RANK_DEFINITION** |
| `CHAIN_LOOKBACK` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_FRAG_CANDS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-2/+0/-0` | **OPEN_CLIFF** |
| `AMR_MIN_READS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `SIG_DIV_HALF` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `INTRA_REPEAT_FRAC` | `chainer.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `SIGMA_HOST_BIO` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-1/+0/-0` | **OPEN_CLIFF** |
| `MAX_TOTAL_POSTINGS` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `OCC_NB_ARC_FRAC` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C07_LC_SIMPSON` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C11_DISCORD_PENALTY` | `chainer.hpp` | no | `+1/-0/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C15_HOST_SOFT_P` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C19_BG_FLOOR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C30_TRUNC_BINOM_E` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MIN_OBS_BINS` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-6/+0/-0` | **OPEN_CLIFF** |
| `GENUS_ANI_CUTOFF` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **RANK_DEFINITION** |
| `CHAIN_MAX_GAP` | `types.hpp` | no | `+0/-3/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `AMR_MIN_COV_FRAC` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+1/-3` | **OPEN_CLIFF** |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-1/+0/-0` | **OPEN_CLIFF** |
| `TOL_NATS` | `stats.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `AMR_LRT_GRID` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `UNVERIFIED_Q_FLOOR_OUT` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_SPECIES_PER_KEY` | `types.hpp` | yes | `+2/-1/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C01_SMALL_GENOME_BP` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C08_INDEL_PCT` | `chainer.hpp` | no | `+0/-1/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C12_MAX_DLL_KEEP` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C15_HOST_SOFT_LLR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C23_EFF_BIN_FLOOR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C32_OOA_TRIAL_CAP` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `e_max_host` (`1 - AMR_MIN_ANI`, standalone host-linkage sweep) | `profiler.hpp` | no | `D6300 bb2500 -13 (35 vs 48), core305 -12 (51 vs 63)` (`0.05`) | `D6300 bb2500 +13 (61 vs 48), core305 +13 (76 vs 63)` (`0.20`) | **OPEN_CLIFF** |


## v0.10.0 Coherent Paired-End Outlier Constant Perturbation Sweep (`stats.hpp`)

Empirical `0.5x` / `2.0x` single-constant perturbation sweep on 3 real multi-platform vetted mocks (baseline: `ERR11422908` F1 = `0.8000` [2 FP, 2 FN], `SRR12829161` F1 = `0.9524` [1 FP, 0 FN], `SRR32629729` F1 = `0.7647` [4 FP, 4 FN]):

| Constant | Default | `0.5x` (`ERR11422908` / `SRR12829161` / `SRR32629729`) | `2.0x` (`ERR11422908` / `SRR12829161` / `SRR32629729`) | Classification |
|---|---:|---|---|---|
| `LOF_ANCHOR_MIN_SHARE` *(retired in 0.11.0)* | `0.005` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.6957 (-10.4 pp)` / `0.9524` / `0.7647` | **RETIRED_0.11.0** |
| `ETA_0` | `0.03` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.6667 (-13.3 pp)` / `0.9524` / `0.7647` | **SUPERSEDED_0.11.0** |
| `NU_0` | `4.0` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.8000 (0.0 pp)` / `0.9524` / `0.7647` | **SUPERSEDED_0.11.0** |
| `LOF_LOO_MIN_LBF` | `ln(10)` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.8000 (0.0 pp)` / `0.9524` / `0.7647` | **SUPERSEDED_0.11.0** |
| `LOF_ANCHOR_MIN_FRAGS` | `256` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_STRATUM_MIN_RECS` | `64` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_CAND_MIN_FRAGS` | `16` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_CAND_SHARE_MULT` | `1.0` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_CAND_PRE_LBF` | `0.5` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `TAU2_0` *(re-swept in 0.11.0 below)* | `0.35` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **SUPERSEDED_0.11.0** |

## v0.10.0 AMR Mate-Projection Clamp Width (`profiler.hpp`)

Sensitivity sweep of the `+-1 K_MER` (`23 bp`) overhang clamp width in `project_amr_mate_bins` and `clamp_iv` across simulated NCBI AMR families (150 bp paired-end, 10x depth):

| Clamp width | 8% divergence, 10x recall | 60% truncated partial called | Classification |
|---|---:|---:|---|
| `0 bp` (`0x`) | `0.153` | `1.0%` | — |
| `11 bp` (`0.5x K_MER`) | `0.217` | `5.7%` | — |
| `23 bp` (`1.0x K_MER`, shipped) | `0.360` | `8.0%` | **OPEN_CLIFF** |
| `46 bp` (`2.0x K_MER`) | `0.597` | `27.0%` | — |

## v0.11.0 Unified Single-Binary Constant Sweep (`stats.hpp`, `profiler.hpp`)

All 14 `v0.11.0` new/modified/outlier/AMR-bridging constants were swept on the **exact shipped `v0.11.0` binary** (`0.5x / 1.0x / 2.0x`) against the unified canonical 3-mock baseline (`ERR11422908 = 0.8421`, `SRR12829161 = 0.9524`, `SRR32629729 = 0.8125`, mean `0.8690`) and the 4 real CDC/FDA Open-AMR isolates (`0` stitched baselines; the three carried `0.10.0` flat outlier constants `LOF_CAND_MIN_FRAGS`, `LOF_STRATUM_MIN_RECS`, and `LOF_CAND_PRE_LBF` were also verified `0.0000` flat at `0.8690` on `0.11.0`).

- **Retired:** `LOF_ANCHOR_MIN_SHARE = 0.005` (`0.5%` hard share cutoff retired by continuous Shannon-entropy weights `p_half = ETA_0 * exp(-H)`).
- **Structural / algorithmic constants (non-cliff):** `MIC_HLL_P = 14` (`16,384` `uint8_t` registers = `16 KB` global HyperLogLog, Flajolet 2007 asymptotic `alpha_m = 0.7213 / (1 + 1.079 / m)`), `1e-6` zero-variance constant-Phred floor (`stats.hpp`), `MAX_QDLL` / `w_post` exponent `2` / `2.0 * W_SYN` / `max(0.5, 1 - om_s)` (`0.0000` flat on 46 official tasks).

| Constant | File | Value | 0.5x | 1.0x (shipped) | 2.0x | Max delta / flips | Classification |
|---|---|---:|---:|---:|---:|---:|---|
| `RHO_XTALK` | `profiler.hpp` | `5e-6` | `0.8531` | `0.8690` | `0.8777` | `0.0159` (`4` flips) | **OPEN_CLIFF** |
| `TARGET_CAP` | `stats.hpp` | `4096` | `0.8550` | `0.8690` | `0.8690` | `0.0140` (`1` flips) | **OPEN_CLIFF** |
| `ETA_0` | `stats.hpp` | `0.03` | `0.8846` | `0.8690` | `0.8016` | `0.0674` (`7` flips) | **OPEN_CLIFF** |
| `NU_0` | `stats.hpp` | `4.0` | `0.8846` | `0.8690` | `0.8307` | `0.0383` (`4` flips) | **OPEN_CLIFF** |
| `TAU2_0` | `stats.hpp` | `0.35` | `0.8849` | `0.8690` | `0.8307` | `0.0383` (`4` flips) | **OPEN_CLIFF** |
| `LOF_LOO_MIN_LBF` | `stats.hpp` | `ln(10) = 2.3026` | `0.8690` | `0.8690` | `0.8550` | `0.0140` (`1` flips) | **OPEN_CLIFF** |
| `AMR_BRIDGE_MAX_MISS` | `profiler.hpp` | `2.0` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **HARMLESS_FLAT** |
| `AMR_BRIDGE_MIN_CHROM_INS` | `profiler.hpp` | `64` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **HARMLESS_FLAT** |
| `AMR_INS_SD_FLOOR` | `profiler.hpp` | `20.0` | `0` flips | `0` flips | `0` flips | `0` flips (4 CDC/FDA AMR isolates) | **HARMLESS_FLAT** |
| `LOF_N0_INFO` | `stats.hpp` | `256.0` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_CAUCHY_DEADZONE` | `stats.hpp` | `18.0` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_DOF_W_MIN` | `stats.hpp` | `32.0` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_ALPHA_SCALE_MIN` | `stats.hpp` | `0.1` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
| `LOF_MAX_MINORITY_SHARE` | `stats.hpp` | `0.50` | `0.8690` | `0.8690` | `0.8690` | `0.0000` (`0` flips) | **HARMLESS_FLAT** |
