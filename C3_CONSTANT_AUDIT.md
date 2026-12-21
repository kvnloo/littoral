# LITTORAL v0.5.0 — C3 Constant-Cliff Audit

Audited on `v0.5.0` `src/` tree `f4f15d6feae80585e46d2aeb2da075f67eee3a09`, single locked Linux x86_64 GCC/zlib binary `652876de243402f97b96d911f2dbe075d960a858d14b1a9e3f4fdb8ed1a0a881` (local GCC/zlib-ng `12a41f5870fb9bb26fcc5c083782b93f053927628780236e3df3fc1724cd8308`). AST literal census across `src/`: **6,844 C++** (263 distinct, 152 `constexpr`) and **169 Python** (34 distinct) occurrences.

**Summary:** Across **37** swept constants (0.5x/2x or ±1 perturbation; 35 from `v0.4.1` plus new `AMR_LRT_GRID = 256` and `AMR_BUBBLE_TOL = 1`; `ALPHA_RANK` re-swept after `inv_t_sf` last-iterate integration):
- **17 open cliffs** (unchanged count vs. `v0.4.1`, down from 18 in `v0.3.2` and 21 in `v0.3.1`; `MAX_AMR_POSTINGS` became flat and `AMR_BUBBLE_TOL` entered with 1 AMR flip).
- **15 flat constants** (0 species or AMR flips across the sweep, including `TOL_NATS = 1e-3`, `AMR_LRT_GRID = 256`, `STRAIN_BLEED_CAP = 0.25`, `BEST_QDLL_CUTOFF = 2`, `MAX_AMR_POSTINGS = 1024`).
- **2 declared CLI levels:** `--alpha` (`ALPHA_FDR = 0.01`, 1 flip) and `--alpha-rank` (`ALPHA_RANK = 0.05`, 19 flips — confirming both normal and 16-block jackknife bounds scale dynamically via `inv_norm_sf` / `inv_t_sf`).
- **3 taxonomic rank boundary definitions:** `SPECIES_ANI_CUTOFF = 0.95`, `GENUS_ANI_CUTOFF = 0.86`, `FAMILY_ANI_CUTOFF = 0.78` (excluded from the open-cliff count identically to `v0.4.x`; `17 + 15 + 2 + 3 = 37`).
- **Eliminated constants (cumulative):** `MIN_UNIFORMITY_RAW = 0.10` (`v0.4.0`), `Z_99 = 2.3263479` (`v0.4.0`, replaced by `inv_norm_sf`), `Z_99_HOST_GATE = 2.3263479` (`v0.4.0`, replaced by Bonferroni `inv_norm_sf`), `SQP_MAX_ACTIVE = 4096` / `na > 512` (`v0.4.0`, replaced by exact per-iteration flop-cost routing), `T_95_15 = 1.753050355692555` (`v0.4.1`, replaced by dynamic `inv_t_sf(alpha_rank, 15)`).

| Constant | File | Lo sp (+/-) | Lo AMR (+/-) | Hi sp (+/-) | Hi AMR (+/-) | Total | Class |
|---|---|---:|---:|---:|---:|---:|---|
| `ALPHA_FDR` | `types.hpp` | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `1` | `DECLARED_CLI_LEVEL` |
| `MIN_UNIFORMITY_UNIQ` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-12` | `+0/-0` | `12` | `OPEN_CLIFF` |
| `FAMILY_ANI_CUTOFF` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `RANK_DEFINITION` |
| `CHAIN_BASE_INDEL` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `AMR_MIN_DEPTH` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `TIE_QDLL_CUTOFF` | `profiler.hpp` | `+5/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `5` | `OPEN_CLIFF` |
| `ALPHA_RANK` | `types.hpp` | `+0/-8` | `+0/-0` | `+8/-3` | `+0/-0` | `19` | `DECLARED_CLI_LEVEL` |
| `Z99_EXP_CAP` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_OCC_PER_GENOME` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `MAX_AMR_POSTINGS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MIN_LOG10_BF` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-12` | `+0/-0` | `12` | `OPEN_CLIFF` |
| `MIN_UNIFORMITY_BEST` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-2` | `+0/-0` | `2` | `OPEN_CLIFF` |
| `DTP_MIN_BULK_BINS` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `PE_MAX_INSERT` | `types.hpp` | `+1/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `AMR_MIN_ANI` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-2` | `2` | `OPEN_CLIFF` |
| `BEST_QDLL_CUTOFF` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `STRAIN_BLEED_CAP` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `SIGMA_HOST_BIO` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `MAX_TOTAL_POSTINGS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MIN_UNIQUE_READS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-5` | `+0/-0` | `5` | `OPEN_CLIFF` |
| `SPECIES_ANI_CUTOFF` | `types.hpp` | `+40/-0` | `+0/-0` | `+0/-49` | `+0/-0` | `89` | `RANK_DEFINITION` |
| `CHAIN_LOOKBACK` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_FRAG_CANDS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `AMR_MIN_READS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `SIG_DIV_HALF` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `AMR_LRT_GRID` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `UNVERIFIED_Q_FLOOR_OUT` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_SPECIES_PER_KEY` | `types.hpp` | `+2/-1` | `+0/-0` | `+0/-0` | `+0/-0` | `3` | `OPEN_CLIFF` |
| `MIN_OBS_BINS` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-5` | `+0/-0` | `5` | `OPEN_CLIFF` |
| `GENUS_ANI_CUTOFF` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `RANK_DEFINITION` |
| `CHAIN_MAX_GAP` | `types.hpp` | `+0/-1` | `+0/-0` | `+0/-0` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `AMR_MIN_COV_FRAC` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+1/-3` | `4` | `OPEN_CLIFF` |
| `BLEED_QD_CUTOFF` | `profiler.hpp` | `+1/-0` | `+0/-0` | `+0/-1` | `+0/-0` | `2` | `OPEN_CLIFF` |
| `TOL_NATS` | `stats.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `AMR_BUBBLE_TOL` | `profiler.hpp` | `+0/-0` | `+0/-1` | `+0/-0` | `+0/-0` | `1` | `OPEN_CLIFF` |
| `UNVERIFIED_Q_FLOOR_G` | `profiler.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |
| `MAX_OCC_PER_AMR` | `types.hpp` | `+0/-0` | `+0/-0` | `+0/-0` | `+0/-0` | `0` | `HARMLESS_FLAT` |

*Unswept infrastructure / derived constants:* Format v3 wire layout bit widths (`24b entity_id`, `25b pos_q`, `47b ov_off`, `16b ov_cnt`, adaptive `prefix_bits in [20, 26]`), `MAX_DNA_ERR_RATE = 0.75` (Jukes-Cantor 3/4), syncmer geometry (`k=23, s=15, t=4`), solver tolerances (`1e-8` KKT, `1e-13` tie revival, Lentz `200 / 3e-16 / 1e-300`, Newton `64 / 1.25 / 1e150`), and I/O buffer/flush sizes (`1 MiB` stream cursor, `2048..65536` key flush, `256 KiB` spool buffer).
