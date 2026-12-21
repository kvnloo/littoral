#pragma once
// LITTORAL: lightweight, strictly RC-invariant collinear seed chainer
// and paired-end concordant fragment scorer.
// Apache-2.0.

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <tuple>
#include <utility>
#include <vector>

#include "types.hpp"

namespace litd {

static constexpr uint32_t ANCHOR_DECOY_BIT = 1U << 31;
static constexpr uint32_t CHAIN_DECOY_BIT  = 1U << 31;
static constexpr uint32_t ANCHOR_EID_MASK  = 0x3FFFFFFFU; // 30-bit entity_id (> 24-bit v3 max)
static constexpr uint32_t CHAIN_EID_MASK   = 0x7FFFFFFFU;

inline uint32_t make_anchor_key(uint32_t eid, bool is_decoy, uint8_t orient) noexcept {
    return (is_decoy ? ANCHOR_DECOY_BIT : 0U) | ((eid & ANCHOR_EID_MASK) << 1) | (static_cast<uint32_t>(orient) & 1U);
}
inline bool anchor_is_decoy(uint32_t akey) noexcept { return (akey & ANCHOR_DECOY_BIT) != 0U; }
inline uint32_t anchor_entity(uint32_t akey) noexcept { return (akey >> 1) & ANCHOR_EID_MASK; }
inline uint8_t anchor_orient(uint32_t akey) noexcept { return static_cast<uint8_t>(akey & 1U); }

inline uint32_t make_entity_key(uint32_t eid, bool is_decoy) noexcept {
    return (is_decoy ? CHAIN_DECOY_BIT : 0U) | (eid & CHAIN_EID_MASK);
}
inline bool entity_key_is_decoy(uint32_t ek) noexcept { return (ek & CHAIN_DECOY_BIT) != 0U; }
inline uint32_t entity_key_id(uint32_t ek) noexcept { return ek & CHAIN_EID_MASK; }

struct Anchor {
    uint32_t key;      // (is_decoy << 31) | (entity_id << 1) | orient
    uint32_t ref_pos;  // bp when pos_shift <= 7; pos_q when pos_shift > 7
    uint32_t dir_q;    // oriented query pos: (orient==0) ? q_pos : (L - K_MER - q_pos)
    uint16_t bin_id;
    uint32_t sync_idx; // index into read's syncmer vector (UINT32_MAX = none)
};

struct ReadChain {
    uint32_t entity_key; // (is_decoy << 31) | entity_id
    uint8_t orient;      // 0=fwd, 1=rev
    uint8_t has_tb;      // 1 if multi-anchor target chain recorded traceback for lazy OOA
    uint8_t is_intra_repeat; // 1 if >= half of chain's syncmers also hit non-adjacent bin(s) on same genome
    uint16_t start_bin;
    uint16_t end_bin;
    uint16_t pad2;       // sketch count in sketch_pool
    int32_t score;
    uint32_t n_seeds;
    uint64_t ref_start;
    uint64_t ref_end;
    uint64_t ext_start;
    uint64_t ext_end;
    uint32_t q_span;
    uint32_t anchor_end_idx;
    uint32_t tb_begin;
    uint32_t tb_len;
};

struct ChainOoa {
    uint32_t ooa1_y2 = 0, ooa1_e2 = 0;
    uint32_t ooa2_y2 = 0, ooa2_e2 = 0;
    uint32_t all_y2 = 0, all_e2 = 0;
};

struct FragHit {
    uint32_t entity_id;
    bool is_decoy;
    bool concordant;
    uint8_t q_dll;
    uint16_t start_bin;
    uint16_t end_bin;
    uint16_t mid_bin;
    int32_t score;
    uint32_t n_seeds;
    uint32_t n_eligible;
    uint32_t ref_start_q;
    uint32_t ref_span_q;
    double dll;
    // Sketch-hit hashes collected from accepted chain anchors (for containment ANI).
    uint32_t sketch_begin;
    uint32_t sketch_end;
    uint32_t ani_y4;
    uint32_t ani_e4;
    uint32_t ani_nd;
    int32_t c1_idx;
    int32_t c2_idx;
    uint8_t pick_is_r1;
    uint8_t is_intra_repeat = 0;
};

struct ChainScratch {
    std::vector<Anchor> anchors;
    std::vector<int32_t> dp_score;
    std::vector<int32_t> dp_parent;
    std::vector<uint32_t> dp_seeds;
    std::vector<uint64_t> dp_start_r;
    std::vector<uint32_t> dp_start_q;
    std::vector<uint16_t> dp_start_bin;
    std::vector<ReadChain> chains;
    std::vector<uint32_t> chain_q;
    std::vector<uint32_t> sketch_pool; // stores (syncmer key suffix) for traceback
    std::vector<std::pair<uint32_t, uint32_t>> chain_anchor_spans; // indices into traceback
    std::vector<uint32_t> tb_sync_idx;
    std::vector<uint8_t> rep_mark;
    std::vector<uint32_t> rep_touched;
    std::vector<uint32_t> hit_mark;
    uint32_t hit_gen = 0;
};

inline bool chain_better(const ReadChain& a, const ReadChain& b) noexcept {
    if (a.score != b.score) return a.score > b.score;
    if (a.n_seeds != b.n_seeds) return a.n_seeds > b.n_seeds;
    if (a.ref_start != b.ref_start) return a.ref_start < b.ref_start;
    if (a.ref_end != b.ref_end) return a.ref_end < b.ref_end;
    if (a.q_span != b.q_span) return a.q_span > b.q_span;
    if (a.ext_start != b.ext_start) return a.ext_start < b.ext_start;
    if (a.ext_end != b.ext_end) return a.ext_end < b.ext_end;
    return a.orient < b.orient;
}

// Run bounded-bandwidth collinear DP over sorted anchors of one read.
// Emits at most 1 best chain per (is_decoy, entity_id, orient), sorted by (entity_key, orient).
// Also saves traceback sketch-hit hashes when entity is a target and hash <= ani_sketch_thresh.

inline uint32_t count_uncond_disjoint2(const std::vector<Syncmer>& syncs,
                                       const std::vector<uint8_t>& is_host,
                                       bool dense) noexcept {
    const uint64_t thresh_base = threshold_from_frac(FRAC_BASE);
    const size_t ns = syncs.size();
    uint32_t ef = 0, er = 0;
    int64_t last = -1000000;
    for (size_t u = 0; u < ns; ++u) {
        if (!is_host.empty() && is_host[u]) continue;
        if (!dense && syncs[u].hash > thresh_base) continue;
        int64_t p = static_cast<int64_t>(syncs[u].pos);
        if (p - last >= K_MER) { ++ef; last = p; }
    }
    last = 1000000000000LL;
    for (size_t u = ns; u > 0; --u) {
        size_t idx = u - 1;
        if (!is_host.empty() && is_host[idx]) continue;
        if (!dense && syncs[idx].hash > thresh_base) continue;
        int64_t p = static_cast<int64_t>(syncs[idx].pos);
        if (last - p >= K_MER) { ++er; last = p; }
    }
    return ef + er;
}

// Strong-Markov out-of-anchor K-disjoint syncmer counts (exact RC-invariant fwd + rev = 2x scaled).
// Conditioning on the first r matched anchors being a stopping time, only syncmers strictly AFTER
// (pos >= stop_pos + K_MER) in the forward pass — or strictly BEFORE (pos + K_MER <= stop_pos) in
// the reverse pass — are unbiasedly independent of the stopping time.
inline ChainOoa count_ooa_lazy(const std::vector<Syncmer>& syncs,
                               const std::vector<uint8_t>& is_host,
                               bool dense,
                               const uint32_t* tb_idx, uint32_t tb_len,
                               std::vector<uint32_t>& hit_mark, uint32_t& hit_gen) noexcept {
    ChainOoa out{};
    const size_t ns = syncs.size();
    if (ns == 0) return out;
    if (hit_mark.size() < ns) {
        hit_mark.assign(ns, 0U);
        hit_gen = 0;
    }
    if (++hit_gen == 0) {
        std::fill(hit_mark.begin(), hit_mark.end(), 0U);
        hit_gen = 1;
    }
    const uint32_t gen = hit_gen;
    // Find 2 smallest and 2 largest distinct syncmer positions on the chain in O(tb_len).
    uint32_t min1 = UINT32_MAX, min2 = UINT32_MAX;
    uint32_t max1 = 0, max2 = 0;
    uint32_t m_dist = 0;
    for (uint32_t t = 0; t < tb_len; ++t) {
        uint32_t si = tb_idx[t];
        if (si >= ns) continue;
        if (hit_mark[si] == gen) continue;
        hit_mark[si] = gen;
        uint32_t p = syncs[si].pos;
        if (m_dist == 0) {
            min1 = max1 = p;
        } else {
            if (p < min1) { min2 = min1; min1 = p; }
            else if (p < min2) { min2 = p; }
            if (p > max1) { max2 = max1; max1 = p; }
            else if (p > max2) { max2 = p; }
        }
        ++m_dist;
    }
    const uint64_t thresh_base = threshold_from_frac(FRAC_BASE);
    const bool check_host = !is_host.empty();
    const int64_t fmin1 = (m_dist >= 1) ? (static_cast<int64_t>(min1) + K_MER) : INT64_MAX;
    const int64_t fmin2 = (m_dist >= 2) ? (static_cast<int64_t>(min2) + K_MER) : INT64_MAX;
    const int64_t rmax1 = (m_dist >= 1) ? (static_cast<int64_t>(max1) - K_MER) : INT64_MIN;
    const int64_t rmax2 = (m_dist >= 2) ? (static_cast<int64_t>(max2) - K_MER) : INT64_MIN;

    int64_t lf_a = -1000000, lf_1 = -1000000, lf_2 = -1000000;
    uint32_t ya_f = 0, ea_f = 0, y1_f = 0, e1_f = 0, y2_f = 0, e2_f = 0;
    for (size_t u = 0; u < ns; ++u) {
        if (check_host && is_host[u]) continue;
        if (!dense && syncs[u].hash > thresh_base) continue;
        int64_t p = static_cast<int64_t>(syncs[u].pos);
        uint32_t hit = (hit_mark[u] == gen) ? 1U : 0U;
        if (p - lf_a >= K_MER) { ++ea_f; ya_f += hit; lf_a = p; }
        if (p >= fmin1 && p - lf_1 >= K_MER) { ++e1_f; y1_f += hit; lf_1 = p; }
        if (p >= fmin2 && p - lf_2 >= K_MER) { ++e2_f; y2_f += hit; lf_2 = p; }
    }
    int64_t lr_a = 1000000000000LL, lr_1 = 1000000000000LL, lr_2 = 1000000000000LL;
    uint32_t ya_r = 0, ea_r = 0, y1_r = 0, e1_r = 0, y2_r = 0, e2_r = 0;
    for (size_t u = ns; u > 0; --u) {
        size_t idx = u - 1;
        if (check_host && is_host[idx]) continue;
        if (!dense && syncs[idx].hash > thresh_base) continue;
        int64_t p = static_cast<int64_t>(syncs[idx].pos);
        uint32_t hit = (hit_mark[idx] == gen) ? 1U : 0U;
        if (lr_a - p >= K_MER) { ++ea_r; ya_r += hit; lr_a = p; }
        if (p <= rmax1 && lr_1 - p >= K_MER) { ++e1_r; y1_r += hit; lr_1 = p; }
        if (p <= rmax2 && lr_2 - p >= K_MER) { ++e2_r; y2_r += hit; lr_2 = p; }
    }
    out.all_y2 = ya_f + ya_r; out.all_e2 = ea_f + ea_r;
    out.ooa1_y2 = y1_f + y1_r; out.ooa1_e2 = e1_f + e1_r;
    out.ooa2_y2 = y2_f + y2_r; out.ooa2_e2 = e2_f + e2_r;
    return out;
}

inline void chain_read_anchors_span(ChainScratch& sc,
                                    Anchor* anc_data, size_t na,
                                    const std::vector<Syncmer>& syncs,
                                    const uint64_t* ani_thresh, // nullptr for AMR
                                    uint32_t n_targets,
                                    int key_shift,
                                    const std::vector<uint8_t>* is_host = nullptr,
                                    const uint8_t* is_dense_entity = nullptr,
                                    size_t read_len = 0,
                                    const uint8_t* pos_shifts = nullptr) {
    sc.chains.clear();
    sc.sketch_pool.clear();
    (void)is_host;
    sc.tb_sync_idx.clear();
    if (na == 0) return;

    if (na > 1) {
        std::sort(anc_data, anc_data + na, [](const Anchor& a, const Anchor& b) {
            uint64_t ka = (static_cast<uint64_t>(a.key) << 32) | a.ref_pos;
            uint64_t kb = (static_cast<uint64_t>(b.key) << 32) | b.ref_pos;
            if (ka != kb) return ka < kb;
            uint64_t qa = (static_cast<uint64_t>(a.dir_q) << 16) | a.bin_id;
            uint64_t qb = (static_cast<uint64_t>(b.dir_q) << 16) | b.bin_id;
            return qa < qb;
        });
    }

    size_t i = 0;
    while (i < na) {
        uint32_t key = anc_data[i].key;
        size_t j = i + 1;
        while (j < na && anc_data[j].key == key) ++j;
        size_t m = j - i;

        // Deduplicate exact same (ref_pos, dir_q) inside a group.
        // Fast path for single anchor (still emitted with n_seeds=1 for PE concordance rescue).
        const bool is_decoy = anchor_is_decoy(key);
        const uint32_t eid = anchor_entity(key);
        const uint8_t orient = anchor_orient(key);
        const uint32_t ekey = make_entity_key(eid, is_decoy);
        const uint8_t pshift = (pos_shifts != nullptr && eid < n_targets) ? pos_shifts[eid] : POS_SHIFT_MIN;
        const uint8_t extra_shift = (pshift > 7U) ? pshift : 0U;
        const int32_t quant_tol = static_cast<int32_t>(1U << pshift);

        if (m == 1) {
            const Anchor& a = anc_data[i];
            const uint64_t a_rpos = static_cast<uint64_t>(a.ref_pos) << extra_shift;
            ReadChain rc{};
            rc.entity_key = ekey;
            rc.orient = orient;
            rc.start_bin = a.bin_id;
            rc.end_bin = a.bin_id;
            rc.score = K_MER;
            rc.n_seeds = 1;
            rc.ref_start = a_rpos;
            rc.ref_end = a_rpos + static_cast<uint64_t>(K_MER);
            {
                int64_t mq = (read_len >= static_cast<size_t>(K_MER))
                    ? static_cast<int64_t>(read_len - static_cast<size_t>(K_MER))
                    : static_cast<int64_t>(a.dir_q);
                int64_t es = static_cast<int64_t>(a_rpos) - static_cast<int64_t>(a.dir_q);
                int64_t ee = static_cast<int64_t>(a_rpos) + static_cast<int64_t>(K_MER)
                           + std::max<int64_t>(0, mq - static_cast<int64_t>(a.dir_q));
                rc.ext_start = static_cast<uint64_t>(std::max<int64_t>(0, es));
                rc.ext_end = static_cast<uint64_t>(std::max<int64_t>(es, ee));
            }
            rc.q_span = static_cast<uint32_t>(K_MER);
            rc.anchor_end_idx = static_cast<uint32_t>(sc.sketch_pool.size());
            if (ani_thresh != nullptr && !is_decoy && eid < n_targets &&
                a.sync_idx != UINT32_MAX && a.sync_idx < syncs.size()) {
                if (is_dense_entity != nullptr) {
                    rc.has_tb = 2;
                    rc.tb_begin = a.sync_idx;
                    rc.tb_len = 1;
                }
            }
            sc.chains.push_back(rc);
            i = j;
            continue;
        }

        if (sc.dp_score.size() < m) {
            sc.dp_score.resize(m);
            sc.dp_parent.resize(m);
            sc.dp_seeds.resize(m);
            sc.dp_start_r.resize(m);
            sc.dp_start_q.resize(m);
            sc.dp_start_bin.resize(m);
        }

        size_t best_idx = 0;
        int32_t best_score = -1;
        for (size_t u = 0; u < m; ++u) {
            const Anchor& au = anc_data[i + u];
            const uint64_t au_rpos = static_cast<uint64_t>(au.ref_pos) << extra_shift;
            int32_t cur_s = K_MER;
            int32_t cur_p = -1;
            uint32_t cur_n = 1;
            uint64_t cur_sr = au_rpos;
            uint32_t cur_sq = au.dir_q;
            uint16_t cur_sb = au.bin_id;

            size_t look_lo = (u > static_cast<size_t>(CHAIN_LOOKBACK)) ? (u - static_cast<size_t>(CHAIN_LOOKBACK)) : 0;
            for (size_t v = u; v-- > look_lo;) {
                const Anchor& av = anc_data[i + v];
                const uint64_t av_rpos = static_cast<uint64_t>(av.ref_pos) << extra_shift;
                const uint64_t dr64 = au_rpos - av_rpos;
                if (dr64 > static_cast<uint64_t>(CHAIN_MAX_GAP)) break; // anchors sorted by ref_pos
                const uint32_t dr = static_cast<uint32_t>(dr64);
                if (au.dir_q <= av.dir_q) continue;
                uint32_t dq = au.dir_q - av.dir_q;
                if (dq > static_cast<uint32_t>(CHAIN_MAX_GAP)) continue;

                int32_t diff = static_cast<int32_t>(dr) - static_cast<int32_t>(dq);
                int32_t adiff = (diff < 0) ? -diff : diff;
                int32_t max_d = static_cast<int32_t>(std::max(dr, dq));
                int32_t max_indel = std::max(std::max(CHAIN_BASE_INDEL, quant_tol), (max_d * 3) / 20);
                if (adiff > max_indel) continue;

                int32_t gain = std::min<int32_t>(static_cast<int32_t>(dq), K_MER);
                int32_t pen = 0;
                if (adiff > quant_tol) {
                    int32_t ex = adiff - quant_tol;
                    pen = (ex >> 1) + (31 - std::countl_zero(static_cast<uint32_t>(ex)));
                }
                int32_t cand = sc.dp_score[v] + gain - pen;
                bool better = false;
                if (cand > cur_s) better = true;
                else if (cand == cur_s && sc.dp_seeds[v] + 1 > cur_n) better = true;
                else if (cand == cur_s && sc.dp_seeds[v] + 1 == cur_n && sc.dp_start_r[v] < cur_sr) better = true;
                if (better) {
                    cur_s = cand;
                    cur_p = static_cast<int32_t>(v);
                    cur_n = sc.dp_seeds[v] + 1;
                    cur_sr = sc.dp_start_r[v];
                    cur_sq = sc.dp_start_q[v];
                    cur_sb = sc.dp_start_bin[v];
                }
            }
            sc.dp_score[u] = cur_s;
            sc.dp_parent[u] = cur_p;
            sc.dp_seeds[u] = cur_n;
            sc.dp_start_r[u] = cur_sr;
            sc.dp_start_q[u] = cur_sq;
            sc.dp_start_bin[u] = cur_sb;

            if (cur_s > best_score ||
                (cur_s == best_score && cur_n > sc.dp_seeds[best_idx]) ||
                (cur_s == best_score && cur_n == sc.dp_seeds[best_idx] && cur_sr < sc.dp_start_r[best_idx])) {
                best_score = cur_s;
                best_idx = u;
            }
        }

        const Anchor& aend = anc_data[i + best_idx];
        const uint64_t aend_rpos = static_cast<uint64_t>(aend.ref_pos) << extra_shift;
        ReadChain rc{};
        rc.entity_key = ekey;
        rc.orient = orient;
        rc.start_bin = std::min(sc.dp_start_bin[best_idx], aend.bin_id);
        rc.end_bin = std::max(sc.dp_start_bin[best_idx], aend.bin_id);
        rc.score = best_score;
        rc.n_seeds = sc.dp_seeds[best_idx];
        rc.ref_start = sc.dp_start_r[best_idx];
        rc.ref_end = aend_rpos + static_cast<uint64_t>(K_MER);
        {
            int64_t mq = (read_len >= static_cast<size_t>(K_MER))
                ? static_cast<int64_t>(read_len - static_cast<size_t>(K_MER))
                : static_cast<int64_t>(aend.dir_q);
            int64_t es = static_cast<int64_t>(sc.dp_start_r[best_idx]) - static_cast<int64_t>(sc.dp_start_q[best_idx]);
            int64_t ee = static_cast<int64_t>(aend_rpos) + static_cast<int64_t>(K_MER)
                       + std::max<int64_t>(0, mq - static_cast<int64_t>(aend.dir_q));
            if (read_len >= static_cast<size_t>(K_MER)) {
                int64_t max_off = es, min_off = es;
                int32_t cur_o = static_cast<int32_t>(best_idx);
                while (cur_o >= 0) {
                    const Anchor& ac = anc_data[i + static_cast<size_t>(cur_o)];
                    int64_t off = static_cast<int64_t>(static_cast<uint64_t>(ac.ref_pos) << extra_shift) - static_cast<int64_t>(ac.dir_q);
                    if (off > max_off) max_off = off;
                    if (off < min_off) min_off = off;
                    cur_o = sc.dp_parent[static_cast<size_t>(cur_o)];
                }
                if (max_off - min_off <= static_cast<int64_t>(quant_tol)) {
                    es = max_off;
                    ee = max_off + static_cast<int64_t>(read_len);
                }
            }
            rc.ext_start = static_cast<uint64_t>(std::max<int64_t>(0, es));
            rc.ext_end = static_cast<uint64_t>(std::max<int64_t>(es, ee));
        }
        rc.q_span = aend.dir_q - sc.dp_start_q[best_idx] + static_cast<uint32_t>(K_MER);
        rc.anchor_end_idx = static_cast<uint32_t>(sc.sketch_pool.size());

        if (ani_thresh != nullptr && !is_decoy && eid < n_targets && rc.n_seeds >= 1) {
            uint64_t ath = ani_thresh[eid];
            rc.has_tb = (is_dense_entity != nullptr) ? 1 : 0;
            rc.tb_begin = static_cast<uint32_t>(sc.tb_sync_idx.size());
            int32_t cur = static_cast<int32_t>(best_idx);
            while (cur >= 0) {
                uint32_t si = anc_data[i + static_cast<size_t>(cur)].sync_idx;
                if (si != UINT32_MAX && si < syncs.size()) {
                    if (rc.has_tb) sc.tb_sync_idx.push_back(si);
                    uint64_t h = syncs[si].hash;
                    if ((h >> key_shift) <= (ath >> key_shift)) {
                        uint32_t suf = static_cast<uint32_t>((h >> key_shift) & 0xFFFFFFFFULL);
                        sc.sketch_pool.push_back(suf);
                    }
                }
                cur = sc.dp_parent[static_cast<size_t>(cur)];
            }
            rc.tb_len = static_cast<uint32_t>(sc.tb_sync_idx.size()) - rc.tb_begin;
            size_t cnt = sc.sketch_pool.size() - static_cast<size_t>(rc.anchor_end_idx);
            rc.pad2 = static_cast<uint16_t>(std::min<size_t>(cnt, 65535));
        }

        rc.is_intra_repeat = 0;
        sc.chains.push_back(rc);
        i = j;
    }

    // Zero-constant intragenomic multi-locus repeat detection (both strands of each genome):
    // A chain is an intragenomic multi-copy repeat iff >= half of the read's syncmers hitting
    // that genome inside [start_bin, end_bin] also hit a non-adjacent bin outside [start_bin-1, end_bin+1].
    if (!sc.chains.empty() && na >= 2) {
        if (sc.rep_mark.size() < syncs.size()) sc.rep_mark.assign(syncs.size(), 0U);
        size_t gi = 0, ci = 0;
        while (gi < na && ci < sc.chains.size()) {
            const uint32_t gk = anc_data[gi].key >> 1; // (is_decoy << 30) | eid (both strands adjacent)
            size_t gj = gi + 1;
            while (gj < na && (anc_data[gj].key >> 1) == gk) ++gj;
            while (ci < sc.chains.size()) {
                const uint32_t ceid = sc.chains[ci].entity_key & 0x7FFFFFFFU;
                const uint32_t cdec = sc.chains[ci].entity_key >> 31;
                const uint32_t cgk = (cdec << 30) | ceid;
                if (cgk < gk) { ++ci; continue; }
                if (cgk > gk) break;
                auto& rc = sc.chains[ci];
                constexpr uint32_t INTRA_REPEAT_BIN_PAD = 1U;
                const uint32_t blo = (rc.start_bin > INTRA_REPEAT_BIN_PAD) ? (rc.start_bin - INTRA_REPEAT_BIN_PAD) : 0U;
                const uint32_t bhi = static_cast<uint32_t>(rc.end_bin) + INTRA_REPEAT_BIN_PAD;
                bool has_out = false;
                for (size_t u = gi; u < gj; ++u) {
                    const uint32_t b = anc_data[u].bin_id;
                    if (b < blo || b > bhi) { has_out = true; break; }
                }
                if (has_out) {
                    sc.rep_touched.clear();
                    for (size_t u = gi; u < gj; ++u) {
                        const uint32_t si = anc_data[u].sync_idx;
                        if (si >= syncs.size()) continue;
                        const uint32_t b = anc_data[u].bin_id;
                        uint8_t bit = (b >= rc.start_bin && b <= rc.end_bin) ? 1U : ((b < blo || b > bhi) ? 2U : 0U);
                        if (bit != 0U) {
                            if (sc.rep_mark[si] == 0U) sc.rep_touched.push_back(si);
                            sc.rep_mark[si] |= bit;
                        }
                    }
                    uint32_t n_in = 0, n_both = 0;
                    for (uint32_t si : sc.rep_touched) {
                        const uint8_t m = sc.rep_mark[si];
                        if (m & 1U) { ++n_in; if (m & 2U) ++n_both; }
                        sc.rep_mark[si] = 0U;
                    }
                    constexpr double INTRA_REPEAT_FRAC = 0.5;
                    if (n_in > 0U && static_cast<double>(n_both) >= INTRA_REPEAT_FRAC * static_cast<double>(n_in)) rc.is_intra_repeat = 1U;
                }
                ++ci;
            }
            gi = gj;
        }
    }
}


inline void chain_read_anchors(ChainScratch& sc,
                               const std::vector<Syncmer>& syncs,
                               const uint64_t* ani_thresh,
                               uint32_t n_targets,
                               int key_shift,
                               const std::vector<uint8_t>* is_host = nullptr,
                               const uint8_t* is_dense_entity = nullptr,
                               size_t read_len = 0,
                               const uint8_t* pos_shifts = nullptr) {
    chain_read_anchors_span(sc, sc.anchors.data(), sc.anchors.size(), syncs,
                            ani_thresh, n_targets, key_shift, is_host, is_dense_entity, read_len, pos_shifts);
}

struct RadixQueryItem {
    uint64_t h;
    uint64_t lo;
    uint64_t hi;
    uint32_t suf;
    uint32_t pos;
    uint32_t sync_idx;
    uint8_t is_rev;
    uint8_t mate_slot; // (tile_k << 1) | mate
    uint8_t is_qdecoy = 0; // 1 for query-side complement-decoy lookup against target-only table
};

// 4-stage software-prefetched batch radix lookup for a list of query syncmers into per-mate anchor vectors.
// Produces anchors in exact input order for each mate_slot (100% deterministic, byte-identical to sequential lookup).
inline uint64_t execute_batched_radix_gather(std::vector<RadixQueryItem>& items,
                                             const uint32_t* max_q_per_slot,
                                             size_t n_slots,
                                             std::vector<Anchor>& out_pool,
                                             uint32_t* out_off,
                                             const RadixTableView& tbl,
                                             std::vector<uint32_t>& hit_idx,
                                             std::vector<uint64_t>& hit_val,
                                             const uint8_t* pos_shifts = nullptr,
                                             uint32_t n_entities = 0) {
    const size_t n = items.size();
    if (!tbl.valid || n == 0) return 0ULL;
    constexpr size_t PF = 24;
    const int kshift = tbl.key_shift;
    const uint32_t fmt_ver = tbl.format_version;

    // Stage 1: prefix[pre..pre+1] lookup with lookahead prefetch.
    for (size_t i = 0; i < std::min(n, PF); ++i) {
        tbl.prefetch_prefix(items[i].h);
    }
    for (size_t i = 0; i < n; ++i) {
        if (i + PF < n) tbl.prefetch_prefix(items[i + PF].h);
        if (items[i].is_qdecoy != 0U && tbl.rev_mask == nullptr) {
            items[i].lo = 0ULL;
            items[i].hi = 0ULL;
            items[i].suf = 0U;
            continue;
        }
        uint64_t key = items[i].h >> kshift;
        uint32_t pre = static_cast<uint32_t>(key >> 32);
        uint32_t suf = static_cast<uint32_t>(key & 0xFFFFFFFFULL);
        uint64_t lo = tbl.get_prefix(pre);
        uint64_t hi = tbl.get_prefix(pre + 1U);
        items[i].lo = lo;
        items[i].hi = hi;
        items[i].suf = suf;
    }

    // Stage 2: key_suf search (prefetching first cache line / midpoint ahead) -> compact hits.
    hit_idx.clear();
    for (size_t i = 0; i < std::min(n, PF); ++i) {
        uint64_t lo = items[i].lo, hi = items[i].hi;
        if (lo < hi) prefetch_r(tbl.key_suf + tbl.interp_pos(lo, hi, items[i].suf));
    }
    for (size_t i = 0; i < n; ++i) {
        if (i + PF < n) {
            uint64_t nlo = items[i + PF].lo, nhi = items[i + PF].hi;
            if (nlo < nhi) prefetch_r(tbl.key_suf + tbl.interp_pos(nlo, nhi, items[i + PF].suf));
        }
        uint64_t lo = items[i].lo, hi = items[i].hi;
        if (lo == hi) continue;
        uint64_t pos = tbl.find_in_bucket(lo, hi, items[i].suf);
        if (pos != UINT64_MAX) {
            if (items[i].is_qdecoy != 0U && tbl.has_rev_target(pos)) continue;
            items[i].lo = pos;
            hit_idx.push_back(static_cast<uint32_t>(i));
        }
    }

    const size_t nh = hit_idx.size();
    if (nh == 0) return 0ULL;

    // Stage 3: val[pos] fetch with prefetch ahead, and prefetch overflow for multi-posting hits.
    hit_val.resize(nh);
    for (size_t k = 0; k < std::min(nh, PF); ++k) {
        prefetch_r(tbl.val + items[hit_idx[k]].lo);
    }
    for (size_t k = 0; k < nh; ++k) {
        if (k + PF < nh) prefetch_r(tbl.val + items[hit_idx[k + PF]].lo);
        uint64_t v = tbl.val[items[hit_idx[k]].lo];
        hit_val[k] = v;
        if ((v & MULTI_BIT) != 0ULL) {
            uint64_t off = 0ULL;
            uint32_t cnt = 0U;
            decode_overflow_hdr(fmt_ver, v, off, cnt);
            prefetch_r(tbl.overflow + off);
        }
    }

    // Stage 4: 2-pass count + scatter into one flat anchor pool (zero per-slot vector bloat,
    // exact sync_idx order preserved within each mate_slot).
    uint32_t cur[64];
    for (size_t s = 0; s < n_slots; ++s) out_off[s] = 0U;
    uint64_t dirty_mask = 0ULL;
    for (size_t k = 0; k < nh; ++k) {
        uint8_t ms = items[hit_idx[k]].mate_slot;
        uint64_t v = hit_val[k];
        uint32_t cnt = 1U;
        if ((v & MULTI_BIT) != 0ULL) {
            uint64_t off = 0ULL;
            decode_overflow_hdr(fmt_ver, v, off, cnt);
        }
        out_off[ms] += cnt;
        dirty_mask |= (1ULL << ms);
    }
    uint32_t total = 0U;
    for (size_t s = 0; s < n_slots; ++s) {
        uint32_t c = out_off[s];
        out_off[s] = total;
        cur[s] = total;
        total += c;
    }
    out_off[n_slots] = total;
    out_pool.resize(total);
    Anchor* const dst_base = out_pool.data();
    for (size_t k = 0; k < nh; ++k) {
        const RadixQueryItem& it = items[hit_idx[k]];
        const uint64_t v = hit_val[k];
        Anchor* dst = dst_base + cur[it.mate_slot];
        const uint32_t max_q = max_q_per_slot[it.mate_slot];
        const uint32_t sidx = it.sync_idx;
        const uint64_t* ptr = &v;
        uint32_t cnt = 1;
        if ((v & MULTI_BIT) != 0ULL) {
            uint64_t off = 0ULL;
            decode_overflow_hdr(fmt_ver, v, off, cnt);
            ptr = tbl.overflow + off;
        }
        cur[it.mate_slot] += cnt;
        const bool qdec = (it.is_qdecoy != 0U);
        for (uint32_t c = 0; c < cnt; ++c) {
            const DecodedPosting dp = decode_posting(fmt_ver, ptr[c]);
            const uint8_t pshift = (pos_shifts != nullptr && dp.entity_id < n_entities) ? pos_shifts[dp.entity_id] : POS_SHIFT_MIN;
            const uint8_t orient = static_cast<uint8_t>(it.is_rev ^ dp.is_rev);
            const uint32_t rpos = (pshift <= 7U) ? static_cast<uint32_t>(dp.pos_q << pshift) : dp.pos_q;
            const uint32_t dq = (orient == 0) ? it.pos : (max_q - it.pos);
            dst[c] = Anchor{make_anchor_key(dp.entity_id, qdec || (dp.is_decoy != 0U), orient), rpos, dq, dp.bin_id, qdec ? UINT32_MAX : sidx};
        }
    }
    return dirty_mask;
}

// Compute anchors for one read against a RadixTableView (skipping host Bloom hits).
inline void gather_read_anchors(const std::vector<Syncmer>& syncs,
                                const std::vector<uint8_t>& is_host,
                                size_t read_len,
                                const RadixTableView& tbl,
                                std::vector<Anchor>& out_anchors,
                                bool collect_sync_idx,
                                const uint64_t* ani_thresh = nullptr,
                                uint32_t n_targets = 0,
                                const uint8_t* pos_shifts = nullptr) {
    (void)ani_thresh;
    out_anchors.clear();
    if (!tbl.valid || syncs.empty() || read_len < static_cast<size_t>(K_MER)) return;
    const uint32_t max_q = static_cast<uint32_t>(read_len - static_cast<size_t>(K_MER));
    const size_t ns = syncs.size();
    const uint32_t fmt_ver = tbl.format_version;
    constexpr size_t PF = 12;
    uint64_t inline_buf = 0;
    const uint64_t* ptr = nullptr;
    uint32_t cnt = 0;
    for (size_t si = 0; si < std::min(ns, PF); ++si) {
        if (is_host.empty() || !is_host[si]) tbl.prefetch_prefix(syncs[si].hash);
    }
    for (size_t si = 0; si < ns; ++si) {
        if (si + PF < ns && (is_host.empty() || !is_host[si + PF])) tbl.prefetch_prefix(syncs[si + PF].hash);
        if (!is_host.empty() && is_host[si]) continue;
        const Syncmer& sm = syncs[si];
        if (!tbl.lookup(sm.hash, ptr, cnt, inline_buf)) continue;
        const uint32_t sidx = (collect_sync_idx && si < UINT32_MAX) ? static_cast<uint32_t>(si) : UINT32_MAX;
        for (uint32_t c = 0; c < cnt; ++c) {
            const DecodedPosting dp = decode_posting(fmt_ver, ptr[c]);
            const uint8_t pshift = (pos_shifts != nullptr && dp.entity_id < n_targets) ? pos_shifts[dp.entity_id] : POS_SHIFT_MIN;
            const uint8_t orient = static_cast<uint8_t>(sm.is_rev ^ dp.is_rev);
            const uint32_t rpos = (pshift <= 7U) ? static_cast<uint32_t>(dp.pos_q << pshift) : dp.pos_q;
            const uint32_t dq = (orient == 0) ? sm.pos : (max_q - sm.pos);
            out_anchors.push_back(Anchor{make_anchor_key(dp.entity_id, dp.is_decoy != 0U, orient), rpos, dq, dp.bin_id, sidx});
        }
    }
}

inline bool is_concordant_fr(const ReadChain& a, const ReadChain& b) noexcept {
    if (a.orient == b.orient) return false;
    const ReadChain& fwd = (a.orient == 0) ? a : b;
    const ReadChain& rev = (a.orient == 0) ? b : a;
    int64_t span = static_cast<int64_t>(rev.ref_end) - static_cast<int64_t>(fwd.ref_start);
    return span >= PE_MIN_OVERLAP && span <= PE_MAX_INSERT;
}

// Compute smoothed binomial log-likelihood relative to p_best, scaled to e_ref so
// densely-sketched small genomes cannot beat sparsely-sketched large genomes on exact ties.
inline double compute_rel_ll(uint32_t n_hit, uint32_t n_elig, double p_best, double e_ref) noexcept {
    double e = static_cast<double>(std::max<uint32_t>(1, n_elig));
    double n = std::min(e, static_cast<double>(n_hit));
    double p_hat = (n + 0.5) / (e + 1.0);
    double pb = std::clamp(p_best, 0.01, 0.9999);
    if (p_hat >= pb) return 0.0;
    double scale = e_ref / e;
    return scale * (n * std::log(pb / p_hat) + (e - n) * std::log((1.0 - pb) / (1.0 - p_hat)));
}

// Merge R1 (and optional R2) chains into separate filtered target & decoy FragHit lists.
inline void combine_fragment_chains(const std::vector<ReadChain>& c1,
                                    const std::vector<uint32_t>& sk1,
                                    const std::vector<ReadChain>& c2,
                                    const std::vector<uint32_t>& sk2,
                                    bool is_pe,
                                    uint32_t n_elig_all,
                                    uint32_t n_elig_base,
                                    const uint8_t* is_dense_entity, // nullptr => all dense
                                    std::vector<FragHit>& out_targets,
                                    std::vector<FragHit>& out_decoys,
                                    std::vector<uint32_t>& out_sketches,
                                    const std::vector<Syncmer>* s1 = nullptr,
                                    const std::vector<uint8_t>* h1 = nullptr,
                                    const std::vector<uint32_t>* tb1 = nullptr,
                                    const std::vector<Syncmer>* s2 = nullptr,
                                    const std::vector<uint8_t>* h2 = nullptr,
                                    const std::vector<uint32_t>* tb2 = nullptr,
                                    std::vector<uint32_t>* hit_mark = nullptr,
                                    uint32_t* hit_gen = nullptr) {
    out_targets.clear();
    out_decoys.clear();
    out_sketches.clear();

    size_t i1 = 0, i2 = 0;
    const size_t n1 = c1.size(), n2 = c2.size();
    auto read_content_sig = [](const std::vector<Syncmer>* sv, const std::vector<uint8_t>* hv) noexcept {
        uint32_t n_syn = sv ? static_cast<uint32_t>(sv->size()) : 0U;
        uint64_t h_acc = 0x9e3779b97f4a7c15ULL;
        if (sv) {
            const size_t hsz = hv ? hv->size() : 0U;
            for (size_t u = 0; u < sv->size(); ++u) {
                if (u < hsz && (*hv)[u]) continue;
                h_acc = lit::splitmix64(h_acc ^ (*sv)[u].hash ^ (static_cast<uint64_t>((*sv)[u].pos) << 32));
            }
        }
        return std::make_pair(n_syn, h_acc);
    };
    bool sig_ready = false;
    std::pair<uint32_t, uint64_t> sig1{0U, 0ULL}, sig2{0U, 0ULL};
    auto ensure_sigs = [&]() noexcept {
        if (!sig_ready) { sig1 = read_content_sig(s1, h1); sig2 = read_content_sig(s2, h2); sig_ready = true; }
    };

    while (i1 < n1 || i2 < n2) {
        uint32_t ek = UINT32_MAX;
        if (i1 < n1) ek = std::min(ek, c1[i1].entity_key);
        if (i2 < n2) ek = std::min(ek, c2[i2].entity_key);

        size_t e1 = i1;
        while (e1 < n1 && c1[e1].entity_key == ek) ++e1;
        size_t e2 = i2;
        while (e2 < n2 && c2[e2].entity_key == ek) ++e2;

        bool is_decoy = entity_key_is_decoy(ek);
        uint32_t eid = entity_key_id(ek);

        int32_t best1_i = -1;
        for (size_t k = i1; k < e1; ++k) {
            if (best1_i < 0 || chain_better(c1[k], c1[best1_i])) best1_i = static_cast<int32_t>(k);
        }
        int32_t best2_i = -1;
        for (size_t k = i2; k < e2; ++k) {
            if (best2_i < 0 || chain_better(c2[k], c2[best2_i])) best2_i = static_cast<int32_t>(k);
        }

        int32_t conc1_i = -1, conc2_i = -1;
        int32_t conc_score = -1;
        if (is_pe && best1_i >= 0 && best2_i >= 0) {
            for (size_t a = i1; a < e1; ++a) {
                for (size_t b = i2; b < e2; ++b) {
                    if (is_concordant_fr(c1[a], c2[b])) {
                        int32_t sc = c1[a].score + c2[b].score + K_MER;
                        uint64_t rs = std::min(c1[a].ref_start, c2[b].ref_start);
                        uint64_t re = std::max(c1[a].ref_end, c2[b].ref_end);
                        uint64_t es = std::min(c1[a].ext_start, c2[b].ext_start);
                        uint64_t ee = std::max(c1[a].ext_end, c2[b].ext_end);
                        bool take = (conc1_i < 0 || sc > conc_score);
                        if (!take && sc == conc_score) {
                            auto ckey = [&](const ReadChain& x, const ReadChain& y) noexcept {
                                ensure_sigs();
                                const bool xf = (x.orient == 0);
                                const ReadChain& f = xf ? x : y; const ReadChain& r = xf ? y : x;
                                const auto& fs = xf ? sig1 : sig2; const auto& rs2 = xf ? sig2 : sig1;
                                return std::make_tuple(
                                    std::min(x.ref_start, y.ref_start), std::max(x.ref_end, y.ref_end),
                                    std::min(x.ext_start, y.ext_start), std::max(x.ext_end, y.ext_end),
                                    f.ref_start, f.ref_end, r.ref_start, r.ref_end,
                                    UINT32_MAX - f.n_seeds, UINT32_MAX - r.n_seeds,
                                    UINT32_MAX - f.q_span, UINT32_MAX - r.q_span,
                                    static_cast<uint16_t>(UINT16_MAX - f.pad2), static_cast<uint16_t>(UINT16_MAX - r.pad2),
                                    fs.first, fs.second, rs2.first, rs2.second);
                            };
                            (void)rs; (void)re; (void)es; (void)ee;
                            take = ckey(c1[a], c2[b]) < ckey(c1[conc1_i], c2[conc2_i]);
                        }
                        if (take) {
                            conc_score = sc;
                            conc1_i = static_cast<int32_t>(a);
                            conc2_i = static_cast<int32_t>(b);
                        }
                    }
                }
            }
        }

        FragHit fh{};
        fh.entity_id = eid;
        fh.is_decoy = is_decoy;
        fh.sketch_begin = static_cast<uint32_t>(out_sketches.size());
        fh.c1_idx = -1;
        fh.c2_idx = -1;

        auto append_sk = [&](const ReadChain& rc, const std::vector<uint32_t>& sk) {
            if (rc.pad2 > 0 && !sk.empty()) {
                for (uint16_t u = 0; u < rc.pad2; ++u) {
                    out_sketches.push_back(sk[rc.anchor_end_idx + u]);
                }
            }
        };

        if (conc1_i >= 0 && conc2_i >= 0) {
            const ReadChain& conc1 = c1[conc1_i];
            const ReadChain& conc2 = c2[conc2_i];
            uint32_t tot_seeds = conc1.n_seeds + conc2.n_seeds;
            if (tot_seeds >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
                fh.concordant = true;
                fh.score = conc_score;
                fh.n_seeds = tot_seeds;
                uint64_t rstart = std::min(conc1.ref_start, conc2.ref_start);
                uint64_t rend = std::max(conc1.ref_end, conc2.ref_end);
                fh.ref_start_q = static_cast<uint32_t>((rstart >> POS_SHIFT) & 0xFFFFFFFFULL);
                fh.ref_span_q = static_cast<uint32_t>(std::min<uint64_t>(0xFFFFFFFFULL, ((rend > rstart) ? (rend - rstart) : 0ULL) >> 4));
                fh.start_bin = std::min(conc1.start_bin, conc2.start_bin);
                fh.end_bin = std::max(conc1.end_bin, conc2.end_bin);
                fh.mid_bin = static_cast<uint16_t>((static_cast<uint32_t>(fh.start_bin) + fh.end_bin) >> 1);
                fh.c1_idx = conc1_i;
                fh.c2_idx = conc2_i;
                fh.is_intra_repeat = (conc1.is_intra_repeat && conc2.is_intra_repeat) ? 1U : 0U;
                if (!is_decoy) {
                    append_sk(conc1, sk1);
                    append_sk(conc2, sk2);
                }
            }
        } else {
            int32_t pick_i = -1;
            bool pick_is_r1 = true;
            if (best1_i >= 0 && best2_i >= 0) {
                if (chain_better(c2[best2_i], c1[best1_i])) { pick_i = best2_i; pick_is_r1 = false; }
                else if (chain_better(c1[best1_i], c2[best2_i])) { pick_i = best1_i; pick_is_r1 = true; }
                else {
                    ensure_sigs();
                    auto mkey = [](const ReadChain& x, const std::pair<uint32_t, uint64_t>& sg) noexcept {
                        return std::make_tuple(x.orient, x.start_bin, x.end_bin, x.pad2, sg.first, sg.second);
                    };
                    if (mkey(c2[best2_i], sig2) > mkey(c1[best1_i], sig1)) { pick_i = best2_i; pick_is_r1 = false; }
                    else { pick_i = best1_i; pick_is_r1 = true; }
                }
            } else if (best1_i >= 0) { pick_i = best1_i; pick_is_r1 = true; }
            else if (best2_i >= 0) { pick_i = best2_i; pick_is_r1 = false; }

            if (pick_i >= 0) {
                const ReadChain& pick = pick_is_r1 ? c1[pick_i] : c2[pick_i];
                if (pick.n_seeds >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
                    fh.concordant = false;
                    fh.score = pick.score;
                    fh.n_seeds = pick.n_seeds;
                    fh.ref_start_q = static_cast<uint32_t>((pick.ref_start >> POS_SHIFT) & 0xFFFFFFFFULL);
                    fh.ref_span_q = static_cast<uint32_t>(std::min<uint64_t>(0xFFFFFFFFULL, ((pick.ref_end > pick.ref_start) ? (pick.ref_end - pick.ref_start) : 0ULL) >> 4));
                    fh.start_bin = pick.start_bin;
                    fh.end_bin = pick.end_bin;
                    fh.mid_bin = static_cast<uint16_t>((static_cast<uint32_t>(fh.start_bin) + fh.end_bin) >> 1);
                    fh.c1_idx = best1_i;
                    fh.c2_idx = best2_i;
                    fh.pick_is_r1 = pick_is_r1 ? 1 : 0;
                    fh.is_intra_repeat = pick.is_intra_repeat;
                    if (!is_decoy) {
                        append_sk(pick, pick_is_r1 ? sk1 : sk2);
                    }
                }
            }
        }
        fh.sketch_end = static_cast<uint32_t>(out_sketches.size());

        if (fh.n_seeds >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
            bool dense = (is_dense_entity == nullptr) || (is_dense_entity[eid] != 0);
            fh.n_eligible = dense ? n_elig_all : n_elig_base;
            if (fh.n_eligible < fh.n_seeds) fh.n_eligible = fh.n_seeds;
            if (is_decoy) out_decoys.push_back(fh);
            else out_targets.push_back(fh);
        }

        i1 = e1;
        i2 = e2;
    }

    auto score_and_prune = [&](std::vector<FragHit>& hits) {
        if (hits.empty()) return;
        if (hits.size() == 1) {
            hits[0].dll = 0.0;
            hits[0].q_dll = 0;
            return;
        }
        bool any_conc = false;
        double best_p = 0.0;
        uint32_t min_elig = UINT32_MAX;
        for (const auto& h : hits) {
            if (h.concordant) any_conc = true;
            double ph = (static_cast<double>(h.n_seeds) + 0.5) / (static_cast<double>(h.n_eligible) + 1.0);
            if (ph > best_p) best_p = ph;
            if (h.n_eligible < min_elig) min_elig = h.n_eligible;
        }
        double best_p_conc = 0.0;
        if (any_conc) {
            for (const auto& h : hits) {
                if (h.concordant) {
                    double ph = (static_cast<double>(h.n_seeds) + 0.5) / (static_cast<double>(h.n_eligible) + 1.0);
                    if (ph > best_p_conc) best_p_conc = ph;
                }
            }
            if (best_p_conc >= best_p * 0.85) best_p = best_p_conc;
        }
        double e_ref = static_cast<double>(std::max<uint32_t>(1, min_elig));
        double max_dll = -1e30;
        for (auto& h : hits) {
            double dll = compute_rel_ll(h.n_seeds, h.n_eligible, best_p, e_ref);
            if (any_conc && !h.concordant) dll -= 1.0;
            h.dll = dll;
            if (dll > max_dll) max_dll = dll;
        }
        size_t w = 0;
        for (size_t r = 0; r < hits.size(); ++r) {
            double rel = hits[r].dll - max_dll; // <= 0
            if (rel >= -MAX_DLL_KEEP) {
                hits[r].dll = rel;
                int qd = static_cast<int>(std::llround(-rel * 4.0));
                hits[r].q_dll = static_cast<uint8_t>(std::clamp(qd, 0, static_cast<int>(MAX_QDLL)));
                hits[w++] = hits[r];
            }
        }
        hits.resize(w);
        std::sort(hits.begin(), hits.end(), [](const FragHit& a, const FragHit& b) {
            if (a.q_dll != b.q_dll) return a.q_dll < b.q_dll;
            return a.entity_id < b.entity_id;
        });
        if (hits.size() > MAX_FRAG_CANDS) {
            size_t keep = MAX_FRAG_CANDS;
            while (keep < hits.size() && hits[keep].q_dll <= 4) ++keep;
            hits.resize(keep);
        }
    };

    score_and_prune(out_targets);
    score_and_prune(out_decoys);

    // Lazily evaluate strong-Markov OOA disjoint syncmer counts strictly for tied-best target hits (q_dll <= 2).
    if (is_dense_entity != nullptr && s1 != nullptr && tb1 != nullptr && hit_mark != nullptr && hit_gen != nullptr && !out_targets.empty()) {
        static const std::vector<uint8_t> empty_h;
        static const std::vector<Syncmer> empty_s;
        const auto& hv1 = h1 ? *h1 : empty_h;
        const auto& hv2 = h2 ? *h2 : empty_h;
        const auto& sv2 = s2 ? *s2 : empty_s;
        int32_t uncond_e2[4] = {-1, -1, -1, -1}; // (mate << 1) | dense
        auto get_uncond = [&](int mate, bool dense) -> uint32_t {
            int key = (mate << 1) | (dense ? 1 : 0);
            if (uncond_e2[key] < 0) {
                uncond_e2[key] = static_cast<int32_t>(
                    (mate == 0) ? count_uncond_disjoint2(*s1, hv1, dense)
                                : count_uncond_disjoint2(sv2, hv2, dense));
            }
            return static_cast<uint32_t>(uncond_e2[key]);
        };
        auto eval_ooa = [&](const ReadChain& rc, int mate, bool dense) -> ChainOoa {
            if (!rc.has_tb) return ChainOoa{};
            const auto& sv = (mate == 0) ? *s1 : sv2;
            const auto& hv = (mate == 0) ? hv1 : hv2;
            if (rc.has_tb == 2) {
                uint32_t one = rc.tb_begin;
                return count_ooa_lazy(sv, hv, dense, &one, 1U, *hit_mark, *hit_gen);
            }
            const auto* tb = (mate == 0) ? tb1 : tb2;
            if (!tb) return ChainOoa{};
            const uint32_t* ptr = (rc.tb_len > 0) ? (tb->data() + rc.tb_begin) : nullptr;
            return count_ooa_lazy(sv, hv, dense, ptr, rc.tb_len, *hit_mark, *hit_gen);
        };
        for (auto& fh : out_targets) {
            if (fh.q_dll > 2) break;
            if (fh.is_decoy) continue;
            bool dense = (is_dense_entity[fh.entity_id] != 0);
            if (fh.concordant) {
                const ReadChain& conc1 = c1[fh.c1_idx];
                const ReadChain& conc2 = c2[fh.c2_idx];
                ChainOoa o1 = eval_ooa(conc1, 0, dense);
                ChainOoa o2 = eval_ooa(conc2, 1, dense);
                // Two mates can share a k-mer iff their extrapolated read extents overlap by at least K_MER bp.
                bool mates_ov = (conc1.ext_start + static_cast<uint32_t>(K_MER) <= conc2.ext_end)
                             && (conc2.ext_start + static_cast<uint32_t>(K_MER) <= conc1.ext_end);
                if (conc1.n_seeds == 1 && conc2.n_seeds == 1) {
                    if (mates_ov) {
                        // A 1+1 pair inside overlapping read extents can anchor on one shared k-mer (1 observation).
                        fh.ani_y4 = 0U; fh.ani_e4 = 0U; fh.ani_nd = 0U;
                    } else {
                        fh.ani_y4 = o1.ooa1_y2 + o2.ooa1_y2;
                        fh.ani_e4 = o1.ooa1_e2 + o2.ooa1_e2;
                        // Each non-anchor disjoint syncmer is visited once across (fwd, rev) for a single-anchor mate.
                        fh.ani_nd = fh.ani_e4;
                    }
                } else if (conc1.n_seeds >= 2 && conc2.n_seeds >= 2) {
                    if (mates_ov) {
                        fh.ani_y4 = 2U * (o1.ooa2_y2 + o2.ooa2_y2);
                        fh.ani_e4 = 2U * (o1.ooa2_e2 + o2.ooa2_e2);
                        fh.ani_nd = (fh.ani_e4 + 2U) / 4U;
                    } else {
                        fh.ani_y4 = (o1.ooa2_y2 + o2.all_y2) + (o2.ooa2_y2 + o1.all_y2);
                        fh.ani_e4 = (o1.ooa2_e2 + o2.all_e2) + (o2.ooa2_e2 + o1.all_e2);
                        fh.ani_nd = (fh.ani_e4 + 2U) / 4U;
                    }
                } else if (conc1.n_seeds >= 2) {
                    if (mates_ov) {
                        fh.ani_y4 = 2U * o1.ooa2_y2; fh.ani_e4 = 2U * o1.ooa2_e2;
                        fh.ani_nd = (fh.ani_e4 + 2U) / 4U;
                    } else {
                        fh.ani_y4 = (o1.ooa2_y2 + o2.all_y2) + o1.ooa1_y2;
                        fh.ani_e4 = (o1.ooa2_e2 + o2.all_e2) + o1.ooa1_e2;
                        fh.ani_nd = (o1.ooa2_e2 + o2.all_e2 + 1U) / 2U;
                    }
                } else {
                    if (mates_ov) {
                        fh.ani_y4 = 2U * o2.ooa2_y2; fh.ani_e4 = 2U * o2.ooa2_e2;
                        fh.ani_nd = (fh.ani_e4 + 2U) / 4U;
                    } else {
                        fh.ani_y4 = (o2.ooa2_y2 + o1.all_y2) + o2.ooa1_y2;
                        fh.ani_e4 = (o2.ooa2_e2 + o1.all_e2) + o2.ooa1_e2;
                        fh.ani_nd = (o2.ooa2_e2 + o1.all_e2 + 1U) / 2U;
                    }
                }
            } else {
                bool pick_is_r1 = (fh.pick_is_r1 != 0);
                const ReadChain& pick = pick_is_r1 ? c1[fh.c1_idx] : c2[fh.c2_idx];
                ChainOoa op = eval_ooa(pick, pick_is_r1 ? 0 : 1, dense);
                if (!is_pe) {
                    fh.ani_y4 = 2U * op.ooa2_y2; fh.ani_e4 = 2U * op.ooa2_e2;
                    fh.ani_nd = (fh.ani_e4 + 2U) / 4U;
                } else {
                    int32_t other_i = pick_is_r1 ? fh.c2_idx : fh.c1_idx;
                    if (other_i >= 0) {
                        const ReadChain& oth = pick_is_r1 ? c2[other_i] : c1[other_i];
                        ChainOoa oo = eval_ooa(oth, pick_is_r1 ? 1 : 0, dense);
                        // Exact 50/50 Strong-Markov average over (R1||R2) and (R2||R1) stopping orders
                        // (no conditioning on chain_better): when oth has >= 2 seeds both mates stop independently;
                        // when oth has 1 seed, (oth||pick) stops at pick's first anchor, leaving op.ooa1.
                        if (oth.n_seeds >= static_cast<uint32_t>(MIN_CHAIN_SEEDS)) {
                            uint32_t oea = (oo.all_e2 > 0) ? oo.all_e2 : get_uncond(pick_is_r1 ? 1 : 0, dense);
                            uint32_t pea = (op.all_e2 > 0) ? op.all_e2 : get_uncond(pick_is_r1 ? 0 : 1, dense);
                            fh.ani_y4 = (op.ooa2_y2 + oo.all_y2) + (oo.ooa2_y2 + op.all_y2);
                            fh.ani_e4 = (op.ooa2_e2 + oea) + (oo.ooa2_e2 + pea);
                            fh.ani_nd = (fh.ani_e4 + 2U) / 4U;
                        } else {
                            uint32_t oe2 = (oo.all_e2 > 0) ? oo.all_e2 : get_uncond(pick_is_r1 ? 1 : 0, dense);
                            fh.ani_y4 = (op.ooa2_y2 + oo.all_y2) + op.ooa1_y2;
                            fh.ani_e4 = (op.ooa2_e2 + oe2) + op.ooa1_e2;
                            fh.ani_nd = (op.ooa2_e2 + oe2 + 1U) / 2U;
                        }
                    } else {
                        // Exact 50/50 Strong-Markov average over (R1||R2) and (R2||R1) stopping orders:
                        // (op.ooa2 + oe2) + op.ooa2 = 2 * op.ooa2 + oe2.
                        uint32_t oe2 = get_uncond(pick_is_r1 ? 1 : 0, dense);
                        fh.ani_y4 = 2U * op.ooa2_y2;
                        fh.ani_e4 = 2U * op.ooa2_e2 + oe2;
                        fh.ani_nd = (op.ooa2_e2 + oe2 + 1U) / 2U;
                    }
                }
            }
        }
    }
}

} // namespace litd
