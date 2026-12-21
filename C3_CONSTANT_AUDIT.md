# LITTORAL v0.6.0 — C3 Constant-Cliff Audit

Audited on `v0.6.0` single locked Linux x86_64 GCC/zlib binary `e7001762849064d813025a6e743e37124bb25ff515b65ce9ba7f43883ce6465f` (local GCC/zlib-ng `6c81f48e8073f21008b3e596d71455eca1591323e113992063000232b09d9afb`). AST literal census across `src/`: **6,909 C++** (265 distinct, 154 `constexpr`) and **172 Python** (34 distinct) occurrences.

**Summary:** Across **38** perturbed constants (0.5x/2x or ±1 sweep; 37 from `v0.5.0` minus eliminated `STRAIN_BLEED_CAP`, plus 2 new `v0.6.0` constants `INTRA_REPEAT_BIN_PAD` and `INTRA_REPEAT_FRAC` — note this 38-constant perturbation panel is a subset of all 265 distinct C++ numeric literals in `src/`, with remaining unswept static groups tracked for `v0.7.0`):
- **15 open cliffs** (down from 17 in `v0.5.0`/`v0.4.1`, 18 in `v0.3.2`, and 21 in `v0.3.1`: `BLEED_QD_CUTOFF` and `MAX_OCC_PER_GENOME` became flat, and both new `v0.6.0` constants `INTRA_REPEAT_BIN_PAD` [0/1/2] and `INTRA_REPEAT_FRAC` [1/3, 1/2, 2/3] are `0/0/0/0` flat on the sweep panel and `0/48` flat across 16 bacterial species' rRNA operon amplicons).
- **18 flat constants** (`0` species or AMR flips across the sweep).
- **2 declared CLI levels:** `--alpha` (`ALPHA_FDR = 0.01`, 1 flips) and `--alpha-rank` (`ALPHA_RANK = 0.05`, 19 flips), plus opt-in `--min-raw-uniformity` (default `0.0` OFF).
- **3 taxonomic rank boundary definitions:** `SPECIES_ANI_CUTOFF = 0.95`, `GENUS_ANI_CUTOFF = 0.86`, `FAMILY_ANI_CUTOFF = 0.78` (`15 + 18 + 2 + 3 = 38`).
- **Eliminated constants (cumulative):** `0.005` bleed floor & `STRAIN_BLEED_CAP = 0.25` (`v0.6.0`), `T_95_15` (`v0.4.1`), `MIN_UNIFORMITY_RAW = 0.10`, `Z_99`, `Z_99_HOST_GATE`, `SQP_MAX_ACTIVE = 4096` / `na > 512` (`v0.4.0`).

| Constant | File | Lo sp (+/-) | Lo AMR (+/-) | Hi sp (+/-) | Hi AMR (+/-) | Total | Class |
|---|---|---:|---:|---:|---:|---:|---|
| `ALPHA_FDR` | `types.hpp` | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `1` | `DECLARED_CLI_LEVEL` |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-12` | `+0/-0` | `12` | `OPEN_CLIFF` |
| `FAMILY_ANI_CUTOFF` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `RANK_DEFINITION` |
| `CHAIN_BASE_INDEL` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `AMR_MIN_DEPTH` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | `+5/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `5` | `OPEN_CLIFF` |
| `ALPHA_RANK` | `types.hpp` | `+0/-8` | `+0/-0` | `+8/-3` | `+0/-0` | `19` | `DECLARED_CLI_LEVEL` |
| `AMR_BUBBLE_TOL` | `profiler.hpp` | `+0/-0` | `+0/-1` | `+0/-0` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `UNVERIFIED_Q_FLOOR_G` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_OCC_PER_AMR` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MIN_LOG10_BF` | `types.hpp` | `+1/-0` | `+0/-0` | `+0/-9` | `+0/-0` | `10` | `OPEN_CLIFF` |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-2` | `+0/-0` | `2` | `OPEN_CLIFF` |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `PE_MAX_INSERT` | `types.hpp` | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `AMR_MIN_ANI` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-2` | `2` | `OPEN_CLIFF` |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `INTRA_REPEAT_BIN_PAD` | `chainer.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `Z99_EXP_CAP` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_OCC_PER_GENOME` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_AMR_POSTINGS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MIN_UNIQUE_READS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-5` | `+0/-0` | `5` | `OPEN_CLIFF` |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | `+39/-0` | `+0/-0` | `+0/-49` | `+0/-0` | `88` | `RANK_DEFINITION` |
| `CHAIN_LOOKBACK` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_FRAG_CANDS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `AMR_MIN_READS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `SIG_DIV_HALF` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `INTRA_REPEAT_FRAC` | `chainer.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `SIGMA_HOST_BIO` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `MAX_TOTAL_POSTINGS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MIN_OBS_BINS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-5` | `+0/-0` | `5` | `OPEN_CLIFF` |
| `GENUS_ANI_CUTOFF` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `RANK_DEFINITION` |
| `CHAIN_MAX_GAP` | `types.hpp` | `+0/-1` | `+0/-0` | `+0/-0` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `AMR_MIN_COV_FRAC` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+1/-3` | `4` | `OPEN_CLIFF` |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `TOL_NATS` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `AMR_LRT_GRID` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `UNVERIFIED_Q_FLOOR_OUT` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_SPECIES_PER_KEY` | `types.hpp` | `+1/-1` | `+0/-0` | `+0/-0` | `+0/-0` | `2` | `OPEN_CLIFF` |

*Unswept infrastructure / derived / static groups:* Format v3 wire widths, `MAX_DNA_ERR_RATE = 0.75` (Jukes–Cantor 3/4), syncmer geometry (`k=23, s=15, t=4`), solver tolerances (`1e-8` KKT, `1e-13` tie revival, Lentz/Newton), low-complexity & host-depletion static thresholds, `500 kb` dense-sampling tier, and I/O buffer/flush sizes (remaining unswept static groups queued for `v0.7.0` full sweep).
