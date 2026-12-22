# LITTORAL v0.7.0 — Adversarial Constant-Cliff Audit (`C3`)

Verified single-binary sweep (`a0fb59b57e5866d05a4ca4861abc3b4157512dec89d96f6f2f5b598100ee45e2`) across **20 real/clinical/null/AMR/PacBio/rRNA inputs** (16 core clinical/mock/ladder/AMR inputs + PacBio `zymo_d6310_pacbio` + 3 real multi-copy bacterial M16/M23 rRNA operon amplicon fixtures: *E. coli* 16S, *S. enterica* 23S, *B. subtilis* 5 kb operon). Covers all **61** active statistical, alignment, host-filter, AMR, and build-time constants (expanding from 38 in `v0.6.0` to cover all 22 previously unswept static groups `C01–C33` plus `OCC_NB_ARC_FRAC`).

- **Open cliffs (`OPEN_CLIFF`):** **20** (15 carried from `v0.6.0` + 4 newly exposed from sweeping `C01–C33` + 1 [`BLEED_QD_CUTOFF`, also sensitive in `v0.6.0`] exposed by adding `zymo_d6310_pacbio` to the sweep panel; tracked honestly as open canonicalization targets).
- **Harmless flat (`HARMLESS_FLAT`):** **36** (`0` species and `0` AMR flips across `0.5x`/`2x` perturbations on all 20 inputs — including `OCC_NB_ARC_FRAC` [`0.25/0.50/0.75` on `zymo_d6310_pacbio`], `INTRA_REPEAT_BIN_PAD` [`0/1/2`], and `INTRA_REPEAT_FRAC` [`1/3, 1/2, 2/3`] with real rRNA operons in the panel).
- **Declared CLI levels (`DECLARED_CLI_LEVEL`):** **2** (`ALPHA_FDR`, `ALPHA_RANK`).
- **Taxonomic rank definitions (`RANK_DEFINITION`):** **3** (`SPECIES_ANI_CUTOFF`, `GENUS_ANI_CUTOFF`, `FAMILY_ANI_CUTOFF`).
- **C++ literal census (`src/littoral/_native/`):** 273 distinct numeric literals (163 `constexpr`) scanned across C++ headers/sources (the unswept remainder being bit-packing shifts, format magic/header sizes, hash/CRC polynomials, and numerical convergence guards).

| Constant | File | Rebuild? | Low (`+sp/-sp/+amr/-amr`) | High (`+sp/-sp/+amr/-amr`) | Classification |
|---|---|---|---:|---:|---|
| `ALPHA_FDR` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-0/+0/-0` | **DECLARED_CLI_LEVEL** |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-17/+0/-0` | **OPEN_CLIFF** |
| `FAMILY_ANI_CUTOFF` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **RANK_DEFINITION** |
| `CHAIN_BASE_INDEL` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `AMR_MIN_DEPTH` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | no | `+5/-0/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `ALPHA_RANK` | `types.hpp` | no | `+0/-8/+0/-0` | `+8/-4/+0/-0` | **DECLARED_CLI_LEVEL** |
| `AMR_BUBBLE_TOL` | `profiler.hpp` | no | `+0/-0/+0/-1` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `UNVERIFIED_Q_FLOOR_G` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MAX_OCC_PER_AMR` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C04_CORE_COLLAPSE_PCT` | `index_io.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C09_PE_MIN_OVERLAP` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C14_HOST_FAST_FRAC` | `profiler.hpp` | no | `+0/-1/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C15_HOST_SOFT_LOGP` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C24_LCA_GENUS_MAJ` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C33_ABUND_VAR_OFFSET` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `MIN_LOG10_BF` | `types.hpp` | no | `+1/-0/+0/-0` | `+0/-10/+0/-0` | **OPEN_CLIFF** |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-4/+0/-0` | **OPEN_CLIFF** |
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
| `SPECIES_ANI_CUTOFF` | `types.hpp` | no | `+39/-0/+0/-0` | `+0/-54/+0/-0` | **RANK_DEFINITION** |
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
| `MAX_SPECIES_PER_KEY` | `types.hpp` | yes | `+1/-1/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C01_SMALL_GENOME_BP` | `types.hpp` | yes | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C08_INDEL_PCT` | `chainer.hpp` | no | `+0/-1/+0/-0` | `+0/-0/+0/-0` | **OPEN_CLIFF** |
| `C12_MAX_DLL_KEEP` | `types.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C15_HOST_SOFT_LLR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C23_EFF_BIN_FLOOR` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
| `C32_OOA_TRIAL_CAP` | `profiler.hpp` | no | `+0/-0/+0/-0` | `+0/-0/+0/-0` | **HARMLESS_FLAT** |
