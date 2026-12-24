# LITTORAL v0.10.0 — Adversarial Constant-Cliff Audit (`C3`)

The main 62-constant baseline sweep table below is carried over from the audited `0.9.0` single-binary sweep (`143ab22724db2c125e76dd09f635ef51be40daa8e6ad2482c4d7a595de9bd0f8`, Linux x86_64 GCC vendored `zlib-ng 2.3.3`), paired with the new `0.10.0` coherent paired-end outlier and AMR clamp-width sweeps at the bottom of this file. That baseline sweep covers **21 real/clinical/null/AMR/PacBio/rRNA/200kb-ultralong inputs** (16 core clinical/mock/ladder/AMR inputs + PacBio `zymo_d6310_pacbio` + 3 real multi-copy bacterial M16/M23 rRNA operon amplicon fixtures: *E. coli* 16S, *S. enterica* 23S, *B. subtilis* 5 kb operon + 1 synthetic 200 kb ultra-long fixture `UL200K_C3`). Covers all **61** active species/AMR-call constants (`C01–C33` plus `OCC_NB_ARC_FRAC`) plus **`e_max_host`** (`1 - AMR_MIN_ANI = 0.10`, AMR host-linkage off-host bleed ceiling) plus **10** `v0.10.0` coherent paired-end outlier constants (empirically swept at `0.5x`/`2.0x` across 3 real multi-platform vetted mocks: `ERR11422908` MiSeq Zymo10, `SRR12829161` HiSeq 4000 Zymo10, `SRR32629729` NextSeq 1000 D6331) plus **1** `v0.10.0` AMR mate-projection clamp width (`+-1 K_MER = 23 bp`) = **73 audited constants**.

- **Open cliffs (`OPEN_CLIFF`):** **26** (`20` species/AMR-call cliffs + `1` AMR host-linkage off-host bleed ceiling `e_max_host = 0.10` + `4` empirically sensitive `v0.10.0` coherent-PE outlier constants: `LOF_ANCHOR_MIN_SHARE`, `ETA_0`, `NU_0`, `LOF_LOO_MIN_LBF` + `1` empirically sensitive `v0.10.0` AMR mate-projection clamp width `+-1 K_MER = 23 bp`; all tracked openly as canonicalization targets).
- **Harmless flat (`HARMLESS_FLAT`):** **42** (`36` carried from `v0.9.0` + `6` `v0.10.0` coherent-PE outlier constants with `0.0000` F1 delta across both `0.5x` and `2.0x` on all 3 real mocks; (`0` species and `0` AMR flips across `0.5x`/`2x` perturbations on all 21 inputs — including `C32_OOA_TRIAL_CAP = 4096` exercised live on `UL200K_C3`, `OCC_NB_ARC_FRAC`, `INTRA_REPEAT_BIN_PAD`, and `INTRA_REPEAT_FRAC`).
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
| `LOF_ANCHOR_MIN_SHARE` | `0.005` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.6957 (-10.4 pp)` / `0.9524` / `0.7647` | **OPEN_CLIFF** |
| `ETA_0` | `0.03` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.6667 (-13.3 pp)` / `0.9524` / `0.7647` | **OPEN_CLIFF** |
| `NU_0` | `4.0` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.8000 (0.0 pp)` / `0.9524` / `0.7647` | **OPEN_CLIFF** |
| `LOF_LOO_MIN_LBF` | `ln(10)` | `0.8421 (+4.2 pp)` / `0.9524` / `0.7647` | `0.8000 (0.0 pp)` / `0.9524` / `0.7647` | **OPEN_CLIFF** |
| `LOF_ANCHOR_MIN_FRAGS` | `256` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_STRATUM_MIN_RECS` | `64` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_CAND_MIN_FRAGS` | `16` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_CAND_SHARE_MULT` | `1.0` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `LOF_CAND_PRE_LBF` | `0.5` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |
| `TAU2_0` | `0.35` | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | `0.8000` / `0.9524` / `0.7647` (`0.0000`) | **HARMLESS_FLAT** |

## v0.10.0 AMR Mate-Projection Clamp Width (`profiler.hpp`)

Sensitivity sweep of the `+-1 K_MER` (`23 bp`) overhang clamp width in `project_amr_mate_bins` and `clamp_iv` across simulated NCBI AMR families (150 bp paired-end, 10x depth):

| Clamp width | 8% divergence, 10x recall | 60% truncated partial called | Classification |
|---|---:|---:|---|
| `0 bp` (`0x`) | `0.153` | `1.0%` | — |
| `11 bp` (`0.5x K_MER`) | `0.217` | `5.7%` | — |
| `23 bp` (`1.0x K_MER`, shipped) | `0.360` | `8.0%` | **OPEN_CLIFF** |
| `46 bp` (`2.0x K_MER`) | `0.597` | `27.0%` | — |
