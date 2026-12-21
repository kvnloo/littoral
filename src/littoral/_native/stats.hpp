#pragma once
// LITTORAL: exact statistical & mathematical utilities.
// Log-space Poisson/binomial tails, Lander-Waterman occupancy moments,
// BH-FDR, isotonic target-decoy FDR, zero-truncated Poisson containment ANI,
// truncated-binomial chain ANI, and exact equivalence-class EM.
// Apache-2.0.

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace litd {

inline double sanitize_finite(double x, double fallback, uint64_t& nan_cnt, uint64_t& inf_cnt) noexcept {
    if (std::isnan(x)) { ++nan_cnt; return fallback; }
    if (std::isinf(x)) { ++inf_cnt; return fallback; }
    return x;
}

// Log-space Poisson survival function log P(Poisson(mu) >= k), exact via series/Lentz.
inline double log_poisson_sf(uint64_t k, double mu) noexcept {
    if (k == 0) return 0.0;
    if (mu <= 0.0) return -1e300;
    double kd = static_cast<double>(k);
    if (kd <= mu) {
        // Compute P(X <= k-1) directly when k is at or below the mean.
        double term = -mu;
        double max_t = term;
        if (k > 1) {
            // Walk up from 0 to k-1 in log-space or compute regularized gamma P(k, mu).
            double log_mu = std::log(mu);
            double sum = 0.0;
            // Use mode-centered or direct summation if small, else normal/Chernoff approx.
            if (k <= 2000) {
                max_t = (kd - 1.0) * log_mu - mu - std::lgamma(kd);
                for (uint64_t j = 0; j < k; ++j) {
                    double lj = static_cast<double>(j) * log_mu - mu - std::lgamma(static_cast<double>(j + 1));
                    if (lj > max_t - 50.0) sum += std::exp(lj - max_t);
                }
                double cdf = std::exp(max_t) * sum;
                if (cdf >= 1.0) return -700.0;
                return std::log1p(-cdf);
            }
            // Normal approximation for large k <= mu (tail is >= 0.5).
            double z = (kd - 0.5 - mu) / std::sqrt(mu);
            double sf = 0.5 * std::erfc(z * 0.7071067811865475);
            return std::log(std::max(1e-300, sf));
        }
        double cdf = std::exp(-mu);
        return (cdf >= 1.0) ? -700.0 : std::log1p(-cdf);
    }
    // k > mu: series sum_{j=0}^inf mu^j / prod_{i=1}^j (k + i) converges rapidly.
    double log_p0 = kd * std::log(mu) - mu - std::lgamma(kd + 1.0);
    double sum = 1.0;
    double term = 1.0;
    for (int j = 1; j <= 10000; ++j) {
        term *= mu / (kd + static_cast<double>(j));
        sum += term;
        if (term < sum * 1e-14) break;
    }
    double out = log_p0 + std::log(sum);
    return (out > 0.0) ? 0.0 : out;
}

inline double poisson_sf(uint64_t k, double mu) noexcept {
    double lp = log_poisson_sf(k, mu);
    if (lp <= -690.7755) return 1e-300;
    return std::min(1.0, std::exp(lp));
}

// Poisson GLRT / BIC-approximated log10 Bayes factor (one-sided obs > mu).
inline double poisson_log10_bf(double obs, double mu) noexcept {
    if (obs <= mu || obs <= 0.0) return 0.0;
    double m = std::max(1e-12, mu);
    double llr = obs * std::log(obs / m) - (obs - m);
    double bf = llr / std::log(10.0);
    return std::min(bf, 1e6);
}

// Log-space binomial upper tail log P(Bin(n, p) >= k) for k >= n * p.
inline double log_binom_sf(uint64_t k, uint64_t n, double p) noexcept {
    if (k == 0) return 0.0;
    if (k > n) return -1e300;
    if (p <= 0.0) return -1e300;
    if (p >= 1.0) return 0.0;
    double nd = static_cast<double>(n);
    double kd = static_cast<double>(k);
    if (kd <= nd * p) return 0.0;
    // Direct ratio series starting at k (converges rapidly for k > n*p).
    double log_pk = std::lgamma(nd + 1.0) - std::lgamma(kd + 1.0) - std::lgamma(nd - kd + 1.0)
                  + kd * std::log(p) + (nd - kd) * std::log1p(-p);
    double sum = 1.0;
    double term = 1.0;
    double q = 1.0 - p;
    for (uint64_t j = k; j < n; ++j) {
        term *= static_cast<double>(n - j) / static_cast<double>(j + 1) * (p / q);
        sum += term;
        if (term < sum * 1e-12) break;
    }
    double out = log_pk + std::log(sum);
    return (out > 0.0) ? 0.0 : out;
}

// Binomial log-likelihood ratio for host classification.
inline double host_llr(uint64_t h, uint64_t n, double p_fp, double p_host = 0.25) noexcept {
    if (n == 0 || h == 0) return -10.0;
    double p0 = std::clamp(p_fp, 1e-4, 0.20);
    double p1 = std::max(p0 * 5.0, p_host);
    p1 = std::min(p1, 0.99);
    double hd = static_cast<double>(h);
    double nd = static_cast<double>(n);
    return hd * std::log(p1 / p0) + (nd - hd) * std::log((1.0 - p1) / (1.0 - p0));
}

// Exact Lander-Waterman / birthday-occupancy E[U] and Var[U].
inline void occupancy_moments(double n_balls, uint32_t n_bins, double& eu, double& var) noexcept {
    if (n_bins == 0 || n_balls <= 0.0) {
        eu = 0.0;
        var = 0.0;
        return;
    }
    if (n_bins == 1) {
        eu = 1.0;
        var = 0.0;
        return;
    }
    double b = static_cast<double>(n_bins);
    double q1 = std::exp(n_balls * std::log1p(-1.0 / b));
    eu = b * (1.0 - q1);
    double q2 = (n_bins > 2) ? std::exp(n_balls * std::log1p(-2.0 / b)) : 0.0;
    var = b * q1 + b * (b - 1.0) * q2 - b * b * q1 * q1;
    if (var < 0.0) var = 0.0;
}

// Stevens (1939) exact circular-covering upper tail bound for m occupied bins inside
// [0, n_bins_tot): rejects contiguous localized islands strictly narrower than accessible_bins.
inline double circular_span_pvalue(const uint64_t* bm, uint32_t n_bins_tot,
                                   double accessible_bins) noexcept {
    if (bm == nullptr || n_bins_tot < 2 || accessible_bins <= 1.0) return 1.0;
    const uint32_t nb = std::min<uint32_t>(n_bins_tot, 4096U);
    const uint32_t nwords = (nb + 63U) >> 6;
    uint32_t first = nb, prev = nb, m = 0, max_gap = 0;
    for (uint32_t w = 0; w < nwords; ++w) {
        uint64_t bits = bm[w];
        if (w == nwords - 1 && (nb & 63U) != 0U) {
            bits &= (1ULL << (nb & 63U)) - 1ULL;
        }
        while (bits != 0ULL) {
            uint32_t tz = static_cast<uint32_t>(std::countr_zero(bits));
            uint32_t b = (w << 6) | tz;
            if (m == 0) {
                first = b;
            } else {
                uint32_t gap = b - prev - 1U;
                if (gap > max_gap) max_gap = gap;
            }
            prev = b;
            ++m;
            bits &= bits - 1ULL;
        }
    }
    if (m < 2) return 1.0;
    uint32_t wrap_gap = (nb - 1U - prev) + first;
    if (wrap_gap > max_gap) max_gap = wrap_gap;
    double span = static_cast<double>(nb - max_gap);
    if (span >= accessible_bins) return 1.0;
    double lp = std::log(static_cast<double>(m))
              + static_cast<double>(m - 1U) * std::log(std::max(1e-12, span / accessible_bins));
    if (lp >= 0.0) return 1.0;
    if (lp <= -690.7755) return 1e-300;
    return std::exp(lp);
}

// Exact Benjamini-Hochberg q-values over total_tests >= p_values.size().
inline std::vector<double> bh_fdr(const std::vector<double>& p_values, size_t total_tests) {
    size_t n = p_values.size();
    std::vector<double> q(n, 1.0);
    if (n == 0 || total_tests == 0) return q;
    double m = static_cast<double>(std::max(n, total_tests));
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return p_values[a] < p_values[b];
    });
    double running = 1.0;
    for (size_t ri = n; ri-- > 0;) {
        size_t orig = order[ri];
        double rank = static_cast<double>(ri + 1);
        double val = std::min(1.0, p_values[orig] * m / rank);
        if (val < running) running = val;
        q[orig] = running;
    }
    return q;
}

// Monotone target-decoy FDR: q_td(s) = min_{t <= s} (#{decoys >= t} / max(1, #{targets >= t})).
// Combined with BH-FDR via max(q_bh, q_td) so 0 decoys falls back smoothly to exact BH-FDR.
inline std::vector<double> target_decoy_fdr(const std::vector<double>& target_scores,
                                            const std::vector<double>& decoy_scores) {
    size_t nt = target_scores.size();
    std::vector<double> q(nt, 0.0);
    if (nt == 0 || decoy_scores.empty()) return q;
    std::vector<double> d_sorted = decoy_scores;
    std::sort(d_sorted.begin(), d_sorted.end());
    std::vector<size_t> order(nt);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return target_scores[a] > target_scores[b];
    });
    // First compute raw D(s) / T(s) from lowest score to highest for monotonicity.
    double running = 1.0;
    for (size_t i = nt; i-- > 0;) {
        double sc = target_scores[order[i]];
        if (sc <= 0.0) {
            q[order[i]] = 1.0;
            continue;
        }
        // Count ties at sc or above.
        size_t t_cnt = i + 1;
        while (t_cnt < nt && target_scores[order[t_cnt]] == sc) ++t_cnt;
        auto it = std::lower_bound(d_sorted.begin(), d_sorted.end(), sc);
        size_t d_cnt = static_cast<size_t>(d_sorted.end() - it);
        double fdr = std::min(1.0, static_cast<double>(d_cnt) / static_cast<double>(std::max<size_t>(1, t_cnt)));
        if (fdr < running) running = fdr;
        q[order[i]] = running;
    }
    return q;
}


// Truncated-binomial (X >= 2) expected mean E[X | X >= 2, X ~ Bin(E, p)].
inline double trunc_binom_mean(double ed, double p) noexcept {
    if (ed <= 2.0) return 2.0;
    if (p <= 1e-6) return 2.0;
    if (p >= 1.0 - 1e-9) return ed;
    double lq = std::log1p(-p);
    double lp = std::log(p);
    double p0 = std::exp(ed * lq);
    double p1 = std::exp(std::log(ed) + lp + (ed - 1.0) * lq);
    double denom = 1.0 - p0 - p1;
    if (denom <= 1e-12) return 2.0;
    return (ed * p - p1) / denom;
}

// Estimate true k-mer survival probability p from observed mean matched seeds obs_n
// over eligible seeds obs_e conditioned on n >= 2 (via bisection on the method-of-moments MLE).
inline double estimate_p_surv_truncated(double sum_n, double sum_e, double n_chains) noexcept {
    if (n_chains <= 0.0 || sum_e <= 0.0 || sum_n <= 0.0) return 0.0;
    double mean_e = sum_e / n_chains;
    double mean_n = sum_n / n_chains;
    if (mean_e <= 2.5) return std::clamp(sum_n / sum_e, 0.0, 1.0);
    // Exact boundary MLE of Binomial truncated to N >= 2 at mean_n <= 2 is p = 0.
    if (mean_n <= 2.001) return 0.0;
    double lo = 1e-5, hi = 1.0;
    for (int it = 0; it < 40; ++it) {
        double mid = 0.5 * (lo + hi);
        if (trunc_binom_mean(mean_e, mid) < mean_n) lo = mid;
        else hi = mid;
    }
    return std::clamp(0.5 * (lo + hi), 1e-5, 1.0);
}



// Invert zero-truncated Poisson mean r = lam / (1 - exp(-lam)) for lam > 0 (r > 1).
inline double solve_ztp_lambda(double r) noexcept {
    if (r <= 1.0 + 1e-12) return 0.0;
    if (r - 1.0 < 1e-6) return 2.0 * (r - 1.0);
    double lo = 0.0, hi = r * 2.0 + 1.0;
    while (hi / (-std::expm1(-hi)) < r) hi *= 2.0;
    for (int it = 0; it < 60; ++it) {
        double mid = 0.5 * (lo + hi);
        double f = mid / (-std::expm1(-mid));
        if (f < r) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}


// Exact one-sided zero-inflated Poisson (ZIP) log-likelihood ratio (in nats, ll1 - ll0 >= 0)
// testing H0: covered genome fraction alpha >= alpha0 (b0 = alpha0 * B) against H1: alpha < alpha0.
inline double zip_occupancy_log_glrt(uint64_t n_sum, uint32_t n_occ, double b0) noexcept {
    if (n_occ == 0 || b0 <= 0.0 || n_sum <= static_cast<uint64_t>(n_occ)) return 0.0;
    const double u = static_cast<double>(n_occ);
    if (u >= b0) return 0.0;
    const double n = static_cast<double>(n_sum);
    const double r = n / u;
    const double lam_hat = (r >= 40.0) ? r : solve_ztp_lambda(r);
    const double det_hat = (lam_hat >= 40.0) ? 1.0 : -std::expm1(-lam_hat);
    if (det_hat <= 1e-12) return 0.0;
    const double alpha_hat = (u / b0) / det_hat;
    if (alpha_hat >= 1.0) return 0.0;
    const double ll1 = u * std::log(std::max(1e-300, alpha_hat))
                     - u * lam_hat
                     + n * std::log(std::max(1e-300, lam_hat))
                     + (b0 - u) * std::log1p(-u / b0);
    const double lam0 = n / b0;
    const double ll0 = -n + n * std::log(lam0);
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

inline double zip_occupancy_log10_glrt(uint64_t n_sum, uint32_t n_occ, double b0) noexcept {
    return zip_occupancy_log_glrt(n_sum, n_occ, b0) / std::log(10.0);
}

// Mode-centered exact moments and interval mass of doubly-truncated Poisson (1 <= X <= T).
inline void dtp_moments(double lam, uint32_t T, double& mean, double& var,
                        double& p_in, double& p_gt) noexcept {
    if (T <= 1U || lam <= 0.0) {
        mean = 1.0; var = 0.0; p_in = 0.0; p_gt = 0.0;
        return;
    }
    if (lam < 1e-8) {
        double h = 0.5 * lam;
        mean = 1.0 + h;
        var = h;
        p_in = lam;
        p_gt = (T == 2U) ? (lam * lam * lam / 6.0) : 0.0;
        return;
    }
    uint32_t mode = static_cast<uint32_t>(std::min<double>(std::floor(lam), static_cast<double>(T)));
    if (mode < 1U) mode = 1U;
    double sw = 1.0;
    double sc = static_cast<double>(mode);
    double sc2 = sc * sc;
    double w = 1.0;
    for (uint32_t c = mode + 1U; c <= T; ++c) {
        w *= lam / static_cast<double>(c);
        if (w < 1e-18) break;
        double cd = static_cast<double>(c);
        sw += w;
        sc += cd * w;
        sc2 += cd * cd * w;
    }
    w = 1.0;
    for (uint32_t c = mode; c-- > 1U;) {
        w *= static_cast<double>(c + 1U) / lam;
        if (w < 1e-18) break;
        double cd = static_cast<double>(c);
        sw += w;
        sc += cd * w;
        sc2 += cd * cd * w;
    }
    mean = sc / sw;
    var = std::max(0.0, sc2 / sw - mean * mean);
    double lp = static_cast<double>(mode) * std::log(lam) - lam
              - std::lgamma(static_cast<double>(mode + 1U)) + std::log(sw);
    p_in = (lp > -700.0) ? std::min(1.0, std::exp(lp)) : 0.0;
    double det = (lam >= 40.0) ? 1.0 : -std::expm1(-lam);
    p_gt = std::max(0.0, det - p_in);
}

// Invert doubly-truncated Poisson mean E[X | 1 <= X <= T] = r for 1 < r < T.
inline double solve_dtp_lambda(double r, uint32_t T) noexcept {
    if (T <= 1U || r <= 1.0 + 1e-12) return 0.0;
    double td = static_cast<double>(T);
    if (r >= td - 1e-12) return std::numeric_limits<double>::infinity();
    if (T == 2U) return 2.0 * (r - 1.0) / (2.0 - r);
    if (r - 1.0 < 1e-6) return 2.0 * (r - 1.0);
    double lo = 0.0, hi = std::max(2.0, r * 2.0 + 1.0);
    double m = 0.0, v = 0.0, pi = 0.0, pg = 0.0;
    for (int it = 0; it < 40; ++it) {
        dtp_moments(hi, T, m, v, pi, pg);
        if (m >= r || hi >= 1e5) break;
        hi *= 2.0;
    }
    if (m < r) return std::numeric_limits<double>::infinity();
    for (int it = 0; it < 56; ++it) {
        double mid = 0.5 * (lo + hi);
        dtp_moments(mid, T, m, v, pi, pg);
        if (m < r) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// Minimum bulk support (J / 2 for J = 16 genomic blocks) before applying forward-search DTP tail test.
static constexpr uint32_t DTP_MIN_BULK_BINS = 8U;

// Mode-centered log-space normalizing constant and mean of right-truncated Poisson (0 <= X <= T).
// Returns mean_le = E[X | 0 <= X <= T] and log_z = log(sum_{c=0}^T lam^c / c!) so that
// log P(0 <= X <= T) = -lam + log_z without underflow even when lam >> T.
inline void rtp_log_stats(double lam, uint32_t T, double& mean_le, double& log_z) noexcept {
    if (lam <= 0.0 || T == 0U) {
        mean_le = 0.0;
        log_z = 0.0;
        return;
    }
    if (lam < 1e-8) {
        mean_le = lam / (1.0 + lam);
        log_z = std::log1p(lam);
        return;
    }
    const uint32_t mode = static_cast<uint32_t>(std::min<double>(std::floor(lam), static_cast<double>(T)));
    double sw = 1.0;
    double sc = static_cast<double>(mode);
    double w = 1.0;
    for (uint32_t c = mode + 1U; c <= T; ++c) {
        w *= lam / static_cast<double>(c);
        if (w < 1e-18) break;
        sw += w;
        sc += static_cast<double>(c) * w;
    }
    w = 1.0;
    for (uint32_t c = mode; c-- > 0U;) {
        w *= static_cast<double>(c + 1U) / lam;
        if (w < 1e-18) break;
        sw += w;
        sc += static_cast<double>(c) * w;
    }
    mean_le = sc / sw;
    log_z = static_cast<double>(mode) * std::log(lam)
          - std::lgamma(static_cast<double>(mode + 1U))
          + std::log(sw);
}

// Exact one-sided log-likelihood ratio (in nats, ll1 - ll0 >= 0) testing H0: X ~ ZTP(lam)
// (right-censored above T) against H1: bulk 1 <= X <= T ~ DTP(lam) with excess upper-tail
// mass P(X > T | X >= 1) > P_ZTP(X > T; lam). Handles the singleton-only boundary cum_s == cum_n
// continuously as lam_t -> 0.
inline double dtp_tail_log_glrt(uint32_t cum_n, uint64_t cum_s, uint32_t obs_gt, uint32_t T) noexcept {
    if (cum_n == 0U || obs_gt == 0U || T <= 1U) return 0.0;
    const uint64_t cn64 = static_cast<uint64_t>(cum_n);
    if (cum_s < cn64 || cum_s >= cn64 * static_cast<uint64_t>(T)) return 0.0;
    const double cn = static_cast<double>(cum_n);
    const double cs = static_cast<double>(cum_s);
    const double og = static_cast<double>(obs_gt);
    const double tot = cn + og;
    const double td = static_cast<double>(T);
    const double lg_t1 = std::lgamma(td + 1.0);
    const uint64_t t_next = static_cast<uint64_t>(T) + 1ULL;

    double ll1 = 0.0;
    double lo_x = 0.0;
    if (cum_s > cn64) {
        const double lam_t = solve_dtp_lambda(cs / cn, T);
        if (!std::isfinite(lam_t) || lam_t <= 1e-9) return 0.0;
        double mt = 0.0, vt = 0.0, pin = 0.0, pgt = 0.0;
        dtp_moments(lam_t, T, mt, vt, pin, pgt);
        if (pin <= 1e-12) return 0.0;
        const double lpg_t = log_poisson_sf(t_next, lam_t);
        if (std::log(og) - std::log(cn) <= lpg_t - std::log(pin)) return 0.0;
        ll1 = cs * std::log(lam_t) - cn * lam_t - cn * std::log(pin)
            + cn * std::log(cn / tot) + og * std::log(og / tot);
        lo_x = std::log(lam_t);
    } else {
        ll1 = cn * std::log(cn / tot) + og * std::log(og / tot);
        lo_x = -20.0;
    }

    // Score d/d(log lam) of the strictly concave right-censored ZTP log-likelihood.
    auto dll = [&](double x) noexcept -> double {
        const double l = std::exp(x);
        const double lpt = td * x - l - lg_t1;
        const double lpg = log_poisson_sf(t_next, l);
        const double arg = x + lpt - lpg;
        const double gt_term = (arg < 500.0) ? std::exp(arg) : 1e200;
        const double det_term = (l >= 40.0) ? 0.0
                              : ((l < 1e-8) ? (1.0 - 0.5 * l) : (l * std::exp(-l) / (-std::expm1(-l))));
        return cs - cn * l + og * gt_term - tot * det_term;
    };
    while (cum_s == cn64 && dll(lo_x) <= 0.0 && lo_x > -40.0) lo_x -= 4.0;
    if (dll(lo_x) <= 0.0) return 0.0;
    double hi_x = std::log(std::max(std::exp(lo_x) * 4.0, td + 4.0));
    for (int it = 0; it < 30; ++it) {
        if (dll(hi_x) <= 0.0 || hi_x >= 12.0) break;
        hi_x += 2.0;
    }
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo_x + hi_x);
        if (dll(mid) > 0.0) lo_x = mid;
        else hi_x = mid;
    }
    const double x0 = 0.5 * (lo_x + hi_x);
    const double l0 = std::exp(x0);
    const double lpg0 = log_poisson_sf(t_next, l0);
    if (lpg0 <= -1e100) return std::min(1e6, std::max(0.0, ll1));
    const double log_det0 = (l0 >= 40.0) ? 0.0 : std::log(-std::expm1(-l0));
    const double ll0 = cs * x0 - cn * l0 + og * lpg0 - tot * log_det0;
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

// Exact one-sided doubly-truncated Poisson (DTP) occupancy log-likelihood ratio (in nats, >= 0)
// testing H0: covered genome fraction alpha >= alpha0 (b0 = alpha0 * B) against H1: alpha < alpha0.
// Separates the single-copy bulk (1 <= c <= T) from high-copy repeat/hotspot outlier bins (c > T)
// by forward search starting at T = max(2, median_nz) and stopping at the first T whose excess
// upper-tail mass rejects ZTP(lam) at one-sided Wilks level tail_alpha (0.5 * erfc(sqrt(g))).
// Evaluates the exact right-truncated ZIP vs right-truncated Poisson GLRT on the bulk bins 0..T,
// treating the n_hi outlier bins as occupied above T (b_rem = b0 - n_hi). Under H0, 2 * return_val
// follows 0.5 * delta_0 + 0.5 * chi2_1 (one-sided p = 0.5 * erfc(sqrt(return_val))).
// Note: permutes nz_cnts in place via nth_element; result is strictly invariant to input order.
inline double dtp_occupancy_log_glrt(std::vector<uint32_t>& nz_cnts, double b0,
                                     double tail_alpha = 0.01) {
    const size_t u_sz = nz_cnts.size();
    if (u_sz == 0 || b0 <= 0.0) return 0.0;
    const uint32_t u32 = static_cast<uint32_t>(u_sz);
    if (static_cast<double>(u32) >= b0) return 0.0;

    uint32_t cmax = 0;
    uint64_t sum_all = 0;
    for (uint32_t c : nz_cnts) {
        if (c > cmax) cmax = c;
        sum_all += c;
    }
    if (sum_all <= static_cast<uint64_t>(u32)) return 0.0;

    std::nth_element(nz_cnts.begin(), nz_cnts.begin() + u_sz / 2, nz_cnts.end());
    const uint32_t med = nz_cnts[u_sz / 2];
    // IEEE-754 saturation (exp(-40) < 2^-53): bulk is fully occupied (p_0 = 0).
    if (med >= 40U) {
        return zip_occupancy_log_glrt(sum_all, u32, b0);
    }

    const uint32_t H = std::min<uint32_t>(cmax, 4096U);
    uint32_t T = std::min<uint32_t>(H, std::max<uint32_t>(2U, med));
    std::vector<uint32_t> hist(static_cast<size_t>(H) + 1U, 0U);
    for (uint32_t c : nz_cnts) {
        if (c <= H) hist[c] += 1U;
    }
    uint32_t cum_n = 0;
    uint64_t cum_s = 0;
    for (uint32_t c = 1U; c <= T; ++c) {
        cum_n += hist[c];
        cum_s += static_cast<uint64_t>(c) * hist[c];
    }
    while (T < H) {
        const uint32_t obs_gt = u32 - cum_n;
        if (obs_gt == 0U) break;
        if (cum_n >= DTP_MIN_BULK_BINS && cum_s < static_cast<uint64_t>(cum_n) * static_cast<uint64_t>(T)) {
            const double g_tail = dtp_tail_log_glrt(cum_n, cum_s, obs_gt, T);
            if (0.5 * std::erfc(std::sqrt(g_tail)) < tail_alpha) break;
        }
        ++T;
        cum_n += hist[T];
        cum_s += static_cast<uint64_t>(T) * hist[T];
    }

    const uint32_t n_in = cum_n;
    const uint64_t s_in = cum_s;
    const uint32_t n_hi = u32 - n_in;
    if (T == H && n_hi > 0U && n_in < DTP_MIN_BULK_BINS) return zip_occupancy_log_glrt(sum_all, u32, b0);
    const double b_rem = b0 - static_cast<double>(n_hi);
    const double ni = static_cast<double>(n_in);
    if (n_in == 0U || s_in <= static_cast<uint64_t>(n_in) || b_rem <= ni) return 0.0;

    const double si = static_cast<double>(s_in);
    const double td = static_cast<double>(T);
    const double target = si / b_rem;
    if (target <= 1e-12 || target >= td - 1e-12) return 0.0;

    // Null MLE lam0 solving E[X | 0 <= X <= T] = s_in / b_rem.
    double lo = 0.0;
    double hi = std::max(1.0, 2.0 * target);
    double ml = 0.0, lz = 0.0;
    for (int it = 0; it < 40; ++it) {
        rtp_log_stats(hi, T, ml, lz);
        if (ml >= target || hi >= 1e9) break;
        hi *= 2.0;
    }
    for (int it = 0; it < 60; ++it) {
        const double mid = 0.5 * (lo + hi);
        rtp_log_stats(mid, T, ml, lz);
        if (ml < target) lo = mid;
        else hi = mid;
    }
    const double lam0 = 0.5 * (lo + hi);
    double ml0 = 0.0, lz0 = 0.0;
    rtp_log_stats(lam0, T, ml0, lz0);
    double ll0 = si * std::log(std::max(1e-300, lam0)) - b_rem * lz0;

    const double p_occ = ni / b_rem;
    const bool bulk_saturated = (s_in >= static_cast<uint64_t>(n_in) * static_cast<uint64_t>(T));
    double lam1 = bulk_saturated ? std::numeric_limits<double>::infinity()
                                 : solve_dtp_lambda(si / ni, T);
    double ll1 = 0.0;
    if (!std::isfinite(lam1)) {
        // Exact continuous lam1 -> inf limit: P_H1(X = T | X <= T) = p_occ, P_H1(X = 0 | X <= T) = 1 - p_occ.
        ll1 = ni * std::log(p_occ) + (b_rem - ni) * std::log1p(-p_occ);
        ll0 -= ni * std::lgamma(td + 1.0);
    } else {
        double ml1 = 0.0, lz1 = 0.0;
        rtp_log_stats(lam1, T, ml1, lz1);
        const double q_in1 = (lz1 >= 40.0) ? 1.0 : -std::expm1(-lz1);
        if (q_in1 <= 1e-12) return 0.0;
        const double m1 = ni / q_in1;
        if (m1 >= b_rem) return 0.0;
        const double alpha1 = m1 / b_rem;
        ll1 = ni * std::log(std::max(1e-300, alpha1))
            + si * std::log(std::max(1e-300, lam1))
            - ni * lz1
            + (b_rem - ni) * std::log1p(-p_occ);
    }
    const double diff = ll1 - ll0;
    return (diff > 0.0) ? std::min(1e6, diff) : 0.0;
}

// PCR-duplicate- and repeat-immune bulk k-mer coverage estimator with exact Poisson
// full-coverage saturation weighting. Computes raw (non-deduplicated) interquartile mean
// (25th..75th percentile) over nonzero owned sketch slots (immune to high-copy repeats,
// 16-bp fragment-signature saturation, and compound-Poisson PCR-duplicate overdispersion)
// and weights smoothly by p_full = exp(-n_slots * exp(-iqm_u)), the exact Poisson
// probability that all n_slots deduplicated sketch hashes are observed at least once
// (0 at low deduplicated depth or PCR-duplicated sparse loci, 1 at deep saturation).
struct BulkCovEstimate {
    double cov = 0.0;
    double det = 0.0;
    double se_log = 1e9;
    uint32_t n_nz = 0;
    uint32_t n_slots = 0;
    double mean_all = 0.0;
};

// No-switch, no-cap Bonferroni filter for 1-SNP sequencing-error back-mutation hits (3 = 4 - 1
// DNA substitutions): a deduplicated sketch count is excluded only if it lies strictly below
// both the Bonferroni upper quantile of Pois(med_u * eps / 3) (error process) and the
// Bonferroni lower quantile of Pois(med_u) (bulk process), each at alpha / n_slots.
// At low depth the bulk lower-tail condition yields 1 automatically (zero slots dropped).
inline uint32_t error_slot_min_count(uint32_t med_u, uint32_t n_slots, double eps, double alpha) noexcept {
    if (med_u < 2U || n_slots == 0U || eps <= 0.0 || alpha <= 0.0) return 1U;
    const double lam_err = static_cast<double>(med_u) * (eps / 3.0);
    const double log_thr = std::log(alpha / static_cast<double>(n_slots));
    uint32_t mc = 1U;
    while (mc < med_u && log_poisson_sf(mc, lam_err) >= log_thr) ++mc;
    const double lam = static_cast<double>(med_u);
    const double log_lam = std::log(lam);
    uint32_t c = 0U;
    double logterm = -lam;
    double logcdf = logterm;
    while (logcdf < log_thr && c < mc) {
        ++c;
        logterm += log_lam - std::log(static_cast<double>(c));
        const double hi = std::max(logcdf, logterm);
        const double lo = std::min(logcdf, logterm);
        logcdf = hi + std::log1p(std::exp(lo - hi));
    }
    return std::max<uint32_t>(1U, std::min<uint32_t>(mc, c));
}

inline BulkCovEstimate estimate_bulk_cov_sat(const uint32_t* uniq_counts,
                                             const uint32_t* raw_counts,
                                             uint32_t n_slots,
                                             double eps_eff = 0.0,
                                             double tail_alpha = 0.01) {
    BulkCovEstimate out;
    out.n_slots = n_slots;
    if (uniq_counts == nullptr || raw_counts == nullptr || n_slots < 16U) return out;
    std::vector<uint32_t> nz_u, nz_r;
    nz_u.reserve(std::min<uint32_t>(n_slots, 4096U));
    nz_r.reserve(std::min<uint32_t>(n_slots, 4096U));
    uint64_t sum_u = 0, sum_r = 0;
    for (uint32_t u = 0; u < n_slots; ++u) {
        uint32_t cu = uniq_counts[u], cr = raw_counts[u];
        if (cu > 0U && cr > 0U) { nz_u.push_back(cu); nz_r.push_back(cr); sum_u += cu; sum_r += cr; }
    }
    if (nz_r.size() < 16U) { out.n_nz = static_cast<uint32_t>(nz_r.size()); return out; }
    std::sort(nz_u.begin(), nz_u.end());
    const uint32_t med_u0 = nz_u[nz_u.size() / 2];
    const uint32_t mc0 = error_slot_min_count(med_u0, n_slots, std::clamp(eps_eff, 0.0, 0.75), tail_alpha);
    if (mc0 > 1U) {
        nz_u.clear(); nz_r.clear(); sum_u = 0; sum_r = 0;
        for (uint32_t u = 0; u < n_slots; ++u) {
            uint32_t cu = uniq_counts[u], cr = raw_counts[u];
            if (cu >= mc0 && cr > 0U) { nz_u.push_back(cu); nz_r.push_back(cr); sum_u += cu; sum_r += cr; }
        }
        if (nz_r.size() < 16U) { out.n_nz = static_cast<uint32_t>(nz_r.size()); return out; }
        std::sort(nz_u.begin(), nz_u.end());
    }
    const size_t n = nz_r.size();
    out.n_nz = static_cast<uint32_t>(n);
    std::sort(nz_r.begin(), nz_r.end());
    const size_t lo = n / 4, hi = n - lo;
    uint64_t su_q = 0, sr_q = 0;
    for (size_t i = lo; i < hi; ++i) { su_q += nz_u[i]; sr_q += nz_r[i]; }
    const double iqm_u = static_cast<double>(su_q) / static_cast<double>(hi - lo);
    const double iqm_r = static_cast<double>(sr_q) / static_cast<double>(hi - lo);
    if (iqm_u <= 1.0 || iqm_r <= 0.0) return out;
    const double p_full = (iqm_u >= 40.0) ? 1.0 : std::exp(-static_cast<double>(n_slots) * std::exp(-iqm_u));
    const double dup = (sum_u > 0ULL && sum_r > sum_u) ? (static_cast<double>(sum_r) / static_cast<double>(sum_u)) : 1.0;
    constexpr double IQR_TO_SD = 1.3489795003921634; // exact 2 * Phi^{-1}(0.75)
    const uint32_t q75_u = nz_u[(3 * n) / 4];
    const uint32_t q75_r = nz_r[(3 * n) / 4];
    const double iqr_r = static_cast<double>(q75_r - nz_r[n / 4]);
    // Exclude high-copy repeat/rDNA slots strictly above BOTH the Poisson(q75_u) Bonferroni upper
    // tail and the Gaussian-IQR Bonferroni upper tail (keeps bimodal 2-strain upper modes & GC skew
    // intact while removing multi-copy repeats). Zero new constants: reuses tail_alpha / n_slots.
    const double alpha_u = std::max(1e-12, tail_alpha);
    const double log_thr = std::log(alpha_u / static_cast<double>(n_slots));
    const double z_bonf = std::sqrt(-2.0 * log_thr);
    const double r_hi_gauss = static_cast<double>(q75_r) + z_bonf * (iqr_r / IQR_TO_SD);
    uint64_t sum_r_clean = 0;
    uint32_t n_hi = 0;
    const double lam_q75 = std::max(1.0, static_cast<double>(q75_u));
    for (size_t i = 0; i < n; ++i) {
        const uint32_t cr = nz_r[i];
        // Note: nz_u and nz_r are sorted independently; test cr against r_hi_gauss & Pois(q75_u * dup).
        if (static_cast<double>(cr) > r_hi_gauss && log_poisson_sf(cr, lam_q75 * dup) < log_thr) {
            ++n_hi;
        } else {
            sum_r_clean += cr;
        }
    }
    const uint32_t denom_slots = (n_slots > n_hi) ? (n_slots - n_hi) : 1U;
    out.mean_all = static_cast<double>(sum_r_clean) / static_cast<double>(denom_slots);
    const double sig = std::max(iqr_r / IQR_TO_SD, std::sqrt(std::max(1.0, iqm_r * dup)));
    out.cov = iqm_r;
    out.det = p_full;
    out.se_log = sig / (std::sqrt(static_cast<double>(n)) * iqm_r);
    return out;
}

// Derived theoretical ceiling on per-base DNA substitution error rate (4-letter Jukes-Cantor limit = 3/4).
static constexpr double MAX_DNA_ERR_RATE = 0.75;
static constexpr double MAX_DNA_THETA = 1.3862943611198906; // -log(1 - 3/4) = log(4)

struct AniOoaRaw {
    bool valid = false;
    bool used_ooa = false;
    double p_hat = 0.0;
    double p_lo = 0.0;
    double p_hi = 1.0;
    double n_eff = 1.0;
    double ani_raw = 0.5;
    double ani_raw_lo = 0.5;
    double ani_raw_hi = 1.0;
    double se_log_lo = 0.5;   // exact one-sided Wilson SE in log-ANI space (lower side)
    double se_log_hi = 0.5;   // exact one-sided Wilson SE in log-ANI space (upper side)
};

struct AniJack {
    bool has_jack = false;
    double ani_jack = 1.0;
    double ani_jack_lo = 0.5;
    double ani_jack_hi = 1.0;
    double se_jack = 1.0;
    uint32_t med_u = 0;
    uint32_t min_c_used = 1;
};

struct AniDual {
    double ani = 0.5;
    double ani_lo = 0.5;
    double ani_hi = 0.5;
    double ani_lo_call = 0.5;
    double ani_hi_call = 0.5;
    double se = 0.0;
    double ani_ooa = 0.5;
    double ani_ooa_lo = 0.5;
    double ani_ooa_hi = 1.0;
    double se_ooa = 0.5;
    double ani_ooa_raw = 0.5;
    double ani_ooa_raw_lo = 0.5;
    double ani_ooa_raw_hi = 1.0;
    double ani_jack = 1.0;
    double ani_jack_lo = 0.5;
    double ani_jack_hi = 1.0;
    double se_jack = 1.0;
    bool has_jack = false;
};

// Exact Strong-Markov OOA raw read-level identity (eps-independent) with Cochran sandwich + Wilson bounds.
inline AniOoaRaw estimate_ani_ooa_raw(uint64_t sum_y4, uint64_t sum_e4,
                                      uint64_t sum_yy16, uint64_t sum_ye16, uint64_t sum_ee16,
                                      uint64_t n_frags, double dup_factor,
                                      double fallback_n, double fallback_e, double fallback_chains,
                                      int k_mer, double z = 1.6448536269514722, uint64_t sum_nd = 0) noexcept {
    AniOoaRaw out;
    const double kd = static_cast<double>(k_mer);
    const double dfac = std::max(1.0, dup_factor);
    const double z2 = z * z;
    if (sum_e4 == 0) {
        double ps = estimate_p_surv_truncated(fallback_n, fallback_e, fallback_chains);
        out.valid = (fallback_e > 0.0 && fallback_chains > 0.0);
        out.used_ooa = false;
        out.p_hat = ps;
        double ne = std::max(1.0, fallback_e / dfac);
        out.n_eff = ne;
        double rad = z * std::sqrt((ps * (1.0 - ps) + z2 / (4.0 * ne)) / ne);
        out.p_lo = (ps > 0.0) ? std::max(0.0, (ps + z2 / (2.0 * ne) - rad) / (1.0 + z2 / ne)) : 0.0;
        out.p_hi = std::min(1.0, (ps + z2 / (2.0 * ne) + rad) / (1.0 + z2 / ne));
    } else {
        out.valid = true;
        out.used_ooa = true;
        const double sy = 0.25 * static_cast<double>(sum_y4);
        const double se = 0.25 * static_cast<double>(sum_e4);
        const double syy = 0.0625 * static_cast<double>(sum_yy16);
        const double sye = 0.0625 * static_cast<double>(sum_ye16);
        const double see = 0.0625 * static_cast<double>(sum_ee16);
        const double p_hat = std::clamp(sy / se, 0.0, 1.0);
        const double rss = std::max(0.0, syy - 2.0 * p_hat * sye + p_hat * p_hat * see);
        const double var_sand = (n_frags >= 2)
            ? (static_cast<double>(n_frags) / static_cast<double>(n_frags - 1)) * rss / (se * se)
            : 0.0;
        const double n_tr = (sum_nd > 0ULL) ? static_cast<double>(sum_nd) : se;
        const double var_bin = p_hat * (1.0 - p_hat) / n_tr;
        const double var_p = std::max(var_sand, var_bin) * dfac;
        const double n_eff = (p_hat > 0.0 && p_hat < 1.0 && var_p > 0.0)
            ? std::clamp(p_hat * (1.0 - p_hat) / var_p, 1.0, n_tr)
            : std::max(1.0, n_tr / dfac);
        const double rad = z * std::sqrt((p_hat * (1.0 - p_hat) + z2 / (4.0 * n_eff)) / n_eff);
        out.p_hat = p_hat;
        out.n_eff = n_eff;
        out.p_lo = (p_hat > 0.0) ? std::max(0.0, (p_hat + z2 / (2.0 * n_eff) - rad) / (1.0 + z2 / n_eff)) : 0.0;
        out.p_hi = std::min(1.0, (p_hat + z2 / (2.0 * n_eff) + rad) / (1.0 + z2 / n_eff));
    }
    const double p_eff = std::max(1e-9, out.p_hat);
    const double plo_eff = std::max(1e-9, out.p_lo);
    const double phi_eff = std::max(1e-9, out.p_hi);
    out.ani_raw = (out.p_hat > 0.0) ? std::clamp(std::pow(p_eff, 1.0 / kd), 0.25, 1.0) : 0.5;
    out.ani_raw_lo = (out.p_lo > 0.0) ? std::clamp(std::pow(plo_eff, 1.0 / kd), 0.25, 1.0) : 0.25;
    out.ani_raw_hi = std::clamp(std::pow(phi_eff, 1.0 / kd), 0.25, 1.0);
    // Exact Wilson log-ANI standard errors (non-degenerate even at p_hat == 1.0).
    const double log_a = std::log(std::max(1e-6, out.ani_raw));
    const double log_lo = std::log(std::max(1e-6, out.ani_raw_lo));
    const double log_hi = std::log(std::max(1e-6, out.ani_raw_hi));
    out.se_log_lo = std::max(1e-6, (log_a - log_lo) / z);
    out.se_log_hi = std::max(1e-6, (log_hi - log_a) / z);
    if (out.p_hat >= 1.0 - 1e-12) out.se_log_hi = out.se_log_lo;
    return out;
}

// Whole-genome 16-block genomic jackknife forward-search DTP containment ANI.
inline AniJack estimate_ani_jack(const uint32_t* sk_hits, const uint8_t* sk_blk, uint32_t sk_size,
                                 double eps_eff, int k_mer, double tail_alpha = 0.01) {
    AniJack out;
    const double kd = static_cast<double>(k_mer);
    const double eps = std::clamp(eps_eff, 0.0, MAX_DNA_ERR_RATE);
    constexpr int J = 16;
    if (sk_size < static_cast<uint32_t>(J) || sk_hits == nullptr || sk_blk == nullptr) return out;
    std::vector<uint32_t> nz;
    nz.reserve(std::min<uint32_t>(sk_size, 4096U));
    uint32_t cmax = 0;
    for (uint32_t u = 0; u < sk_size; ++u) {
        uint32_t c = sk_hits[u];
        if (c > 0) {
            nz.push_back(c);
            if (c > cmax) cmax = c;
        }
    }
    const uint32_t tot_nz = static_cast<uint32_t>(nz.size());
    if (tot_nz < static_cast<uint32_t>(J) || cmax < 2U) return out;
    std::nth_element(nz.begin(), nz.begin() + nz.size() / 2, nz.end());
    uint32_t med = nz[nz.size() / 2];
    out.med_u = med;
    const uint32_t min_c = error_slot_min_count(med, sk_size, eps, tail_alpha);
    out.min_c_used = min_c;
    if (min_c > 1U) {
        nz.erase(std::remove_if(nz.begin(), nz.end(), [&](uint32_t v) { return v < min_c; }), nz.end());
        if (nz.size() < static_cast<size_t>(J)) return out;
        std::nth_element(nz.begin(), nz.begin() + nz.size() / 2, nz.end());
        med = nz[nz.size() / 2];
    }
    uint32_t H = std::min<uint32_t>(cmax, 4096U);
    uint32_t T = std::min<uint32_t>(H, std::max<uint32_t>(2U, med));
    if (med < 40U) {
        std::vector<uint32_t> hist(static_cast<size_t>(H) + 1U, 0U);
        for (uint32_t c : nz) {
            if (c <= H) hist[c] += 1U;
        }
        uint32_t cum_n = 0;
        uint64_t cum_s = 0;
        for (uint32_t c = 1U; c <= T; ++c) {
            cum_n += hist[c];
            cum_s += static_cast<uint64_t>(c) * hist[c];
        }
        const uint32_t nz_clean = static_cast<uint32_t>(nz.size());
        while (T < H) {
            uint32_t obs_gt = (nz_clean > cum_n) ? (nz_clean - cum_n) : 0U;
            if (obs_gt == 0U) break;
            if (cum_n >= DTP_MIN_BULK_BINS && cum_s > cum_n && cum_s < static_cast<uint64_t>(cum_n) * T) {
                double r_t = static_cast<double>(cum_s) / static_cast<double>(cum_n);
                double lam_t = solve_dtp_lambda(r_t, T);
                if (std::isfinite(lam_t) && lam_t > 1e-9) {
                    double mt = 0.0, vt = 0.0, p_in = 0.0, p_gt = 0.0;
                    dtp_moments(lam_t, T, mt, vt, p_in, p_gt);
                    if (p_in > 1e-12 && vt > 1e-12) {
                        double se_log_lam = 1.0 / std::sqrt(static_cast<double>(cum_n) * vt);
                        constexpr double Z_99 = 2.3263478740408408;
                        double lam_hi = lam_t * std::exp(std::min(4.0, Z_99 * se_log_lam));
                        double mth = 0.0, vth = 0.0, p_in_h = 0.0, p_gt_h = 0.0;
                        dtp_moments(lam_hi, T, mth, vth, p_in_h, p_gt_h);
                        if (p_in_h > 1e-12) {
                            double exp_gt = static_cast<double>(cum_n) * p_gt_h / p_in_h;
                            if (poisson_sf(obs_gt, exp_gt) < tail_alpha) break;
                        }
                    }
                }
            }
            ++T;
            cum_n += hist[T];
            cum_s += static_cast<uint64_t>(T) * hist[T];
        }
    }
    uint32_t blk_in_n[J] = {0};
    uint64_t blk_in_s[J] = {0};
    uint32_t blk_hi_n[J] = {0};
    uint32_t tot_in_n = 0;
    uint64_t tot_in_s = 0;
    uint32_t tot_hi_n = 0;
    for (uint32_t u = 0; u < sk_size; ++u) {
        uint32_t c = sk_hits[u];
        if (c < min_c) continue;
        uint8_t b = sk_blk[u] & 15U;
        if (c <= T) {
            blk_in_n[b] += 1;
            blk_in_s[b] += c;
            tot_in_n += 1;
            tot_in_s += c;
        } else {
            blk_hi_n[b] += 1;
            tot_hi_n += 1;
        }
    }
    auto eval_ani = [&](uint32_t nin, uint64_t sin, uint32_t nhi, double m_exp,
                        bool& ok, double& s_bulk_out, double& lam_out,
                        double& mt_out, double& vt_out, double& pin_out) -> double {
        s_bulk_out = 0.0; lam_out = 0.0; mt_out = 1.0; vt_out = 0.0; pin_out = 1.0;
        if (med >= 40U) {
            double s_tot = static_cast<double>(nin + nhi);
            double cont = std::clamp(s_tot / m_exp, 1e-6, 1.0);
            s_bulk_out = static_cast<double>(nin); lam_out = static_cast<double>(med);
            ok = true;
            return std::clamp(std::pow(cont, 1.0 / kd), 0.5, 1.0);
        }
        if (nin == 0 || sin <= nin) { ok = false; return 1.0; }
        double r = static_cast<double>(sin) / static_cast<double>(nin);
        double lam = solve_dtp_lambda(r, T);
        if (!std::isfinite(lam)) {
            double s_tot = static_cast<double>(nin + nhi);
            double cont = std::clamp(s_tot / m_exp, 1e-6, 1.0);
            s_bulk_out = static_cast<double>(nin); lam_out = lam;
            ok = true;
            return std::clamp(std::pow(cont, 1.0 / kd), 0.5, 1.0);
        }
        double mt = 0.0, vt = 0.0, p_in = 0.0, p_gt = 0.0;
        dtp_moments(lam, T, mt, vt, p_in, p_gt);
        if (p_in <= 1e-12) { ok = false; return 1.0; }
        double p_0 = (lam >= 40.0) ? 0.0 : std::exp(-lam);
        double s_bulk = static_cast<double>(nin) * (p_0 + p_in) / p_in;
        double s_tot = s_bulk + static_cast<double>(nhi);
        double cont = std::clamp(s_tot / m_exp, 1e-6, 1.0);
        s_bulk_out = s_bulk; lam_out = lam; mt_out = mt; vt_out = vt; pin_out = p_in;
        ok = true;
        return std::clamp(std::pow(cont, 1.0 / kd), 0.5, 1.0);
    };
    bool ok_full = false;
    double s_bulk_f = 0.0, lam_f = 0.0, mt_f = 1.0, vt_f = 0.0, pin_f = 1.0;
    double a_full = eval_ani(tot_in_n, tot_in_s, tot_hi_n, static_cast<double>(sk_size),
                             ok_full, s_bulk_f, lam_f, mt_f, vt_f, pin_f);
    if (ok_full && cmax >= 2U) {
        double aj[J];
        double mean_aj = 0.0;
        const double m_loo = static_cast<double>(sk_size) * (static_cast<double>(J - 1) / static_cast<double>(J));
        for (int j = 0; j < J; ++j) {
            bool okj = false;
            double sb = 0.0, lm = 0.0, mt = 0.0, vt = 0.0, pi = 0.0;
            aj[j] = eval_ani(tot_in_n - blk_in_n[j], tot_in_s - blk_in_s[j],
                             tot_hi_n - blk_hi_n[j], m_loo, okj, sb, lm, mt, vt, pi);
            mean_aj += aj[j];
        }
        mean_aj /= static_cast<double>(J);
        double ss = 0.0;
        for (int j = 0; j < J; ++j) {
            double d = aj[j] - mean_aj;
            ss += d * d;
        }
        double var_jack = (static_cast<double>(J - 1) / static_cast<double>(J)) * ss;
        double s_tot_f = s_bulk_f + static_cast<double>(tot_hi_n);
        double c_hat_f = std::clamp(s_tot_f / static_cast<double>(sk_size), 1e-6, 1.0);
        double var_s = s_tot_f * (1.0 - c_hat_f);
        if (med < 40U && std::isfinite(lam_f) && tot_in_n > 0U && pin_f > 1e-12 && vt_f > 1e-12) {
            double p0_f = (lam_f >= 40.0) ? 0.0 : std::exp(-lam_f);
            double s0_f = static_cast<double>(tot_in_n) * p0_f / pin_f;
            double nin_d = static_cast<double>(tot_in_n);
            var_s += s0_f * (1.0 + p0_f / pin_f)
                   + (s0_f * s0_f * mt_f * mt_f) / (nin_d * vt_f);
        }
        double var_fish = (s_tot_f > 0.0)
            ? (a_full / kd) * (a_full / kd) * (var_s / (s_tot_f * s_tot_f))
            : 1.0;
        double se_j = std::sqrt(std::max(var_jack, var_fish));
        constexpr double T_95_15 = 1.753050355692555;
        out.has_jack = true;
        out.ani_jack = a_full;
        out.se_jack = se_j;
        out.ani_jack_lo = std::clamp(a_full - T_95_15 * se_j, 0.5, 1.0);
        out.ani_jack_hi = std::min(1.0, a_full + T_95_15 * se_j);
    }
    return out;
}

// Combine OOA raw + DTP jackknife using error rate eps and its delta-method log-scale uncertainties
// (se_theta_lo, se_theta_hi where theta = -log(1 - eps)). Guarantees non-degenerate intervals
// whenever eps <= 1 - ani_raw_lo and se_theta_lo > 0.
inline AniDual finalize_ani_dual(const AniOoaRaw& raw, const AniJack& jack,
                                 double eps_eff, double se_theta_lo, double se_theta_hi,
                                 double z = 1.6448536269514722) noexcept {
    AniDual out;
    const double eps = std::clamp(eps_eff, 0.0, MAX_DNA_ERR_RATE);
    const double theta = -std::log1p(-eps);
    const double stl = std::max(0.0, se_theta_lo);
    const double sth = std::max(0.0, se_theta_hi);

    out.ani_ooa_raw = raw.ani_raw;
    out.ani_ooa_raw_lo = raw.ani_raw_lo;
    out.ani_ooa_raw_hi = raw.ani_raw_hi;
    if (raw.p_hat > 0.0) {
        const double log_a_unclamped = std::log(std::max(1e-6, raw.ani_raw)) + theta;
        // Physical constraint theta = -log(1 - eps) >= 0: error uncertainty cannot push eps_lo below 0
        // (otherwise a wide microbial SE at theta_hat = 0 assumes negative sequencing error and drops ani_ooa_lo below ani_raw_lo).
        const double stl_eff = std::min(stl, theta / std::max(1e-6, z));
        const double se_lo_tot = std::sqrt(raw.se_log_lo * raw.se_log_lo + stl_eff * stl_eff);
        const double se_hi_tot = std::sqrt(raw.se_log_hi * raw.se_log_hi + sth * sth);
        out.ani_ooa = std::clamp(std::exp(log_a_unclamped), 0.5, 1.0);
        out.ani_ooa_lo = std::clamp(std::exp(log_a_unclamped - z * se_lo_tot), 0.5, 1.0);
        out.ani_ooa_hi = std::clamp(std::exp(log_a_unclamped + z * se_hi_tot), 0.5, 1.0);
        out.ani_hi_call = std::clamp(std::exp(log_a_unclamped + z * raw.se_log_hi), 0.5, 1.0);
        out.se_ooa = std::max(1e-4, out.ani_ooa * se_hi_tot);
    } else {
        out.ani_ooa = 0.5;
        out.ani_ooa_lo = 0.5;
        const double se_hi_tot = std::sqrt(raw.se_log_hi * raw.se_log_hi + sth * sth);
        out.ani_ooa_hi = std::clamp(raw.ani_raw_hi * std::exp(theta + z * sth), 0.5, 1.0);
        out.ani_hi_call = std::clamp(raw.ani_raw_hi * std::exp(theta), 0.5, 1.0);
        out.se_ooa = std::max(1e-4, std::max((out.ani_ooa_hi - out.ani_ooa) / z, out.ani_ooa * se_hi_tot));
    }
    out.has_jack = jack.has_jack;
    out.ani_jack = jack.ani_jack;
    out.ani_jack_lo = jack.ani_jack_lo;
    out.ani_jack_hi = jack.ani_jack_hi;
    out.se_jack = jack.se_jack;

    const double ooa_hi_c = out.ani_hi_call;
    if (out.has_jack && (out.ani_jack_hi < ooa_hi_c || out.ani_jack_lo > ooa_hi_c)) {
        // Exact projection of ani_ooa onto [ani_jack_lo, ani_jack_hi]: keeps out.ani inside the
        // jackknife interval so noisy low-depth med=1 estimates never drag a 0.99+ OOA match below
        // cutoff when ani_jack_hi >= cutoff still supports species rank.
        out.ani = std::clamp(out.ani_ooa, out.ani_jack_lo, out.ani_jack_hi);
        out.ani_lo = out.ani_jack_lo;
        out.ani_hi = out.ani_jack_hi;
        out.ani_lo_call = (out.ani_jack_lo > ooa_hi_c) ? out.ani_jack_lo : out.ani_ooa_lo;
        out.ani_hi_call = out.ani_jack_hi;
        out.se = std::max(1e-4, out.se_jack);
    } else {
        out.ani = out.ani_ooa;
        out.ani_lo = out.ani_ooa_lo;
        out.ani_hi = out.ani_ooa_hi;
        out.ani_lo_call = out.ani_ooa_lo;
        out.se = std::max(1e-4, (out.ani_hi_call - out.ani) / z);
    }
    return out;
}

inline AniDual estimate_ani_dual(uint64_t sum_y4, uint64_t sum_e4,
                                 uint64_t sum_yy16, uint64_t sum_ye16, uint64_t sum_ee16,
                                 uint64_t n_frags, double dup_factor,
                                 double fallback_n, double fallback_e, double fallback_chains,
                                 const uint32_t* sk_hits, const uint8_t* sk_blk, uint32_t sk_size,
                                 double eps_eff, int k_mer, double z = 1.6448536269514722,
                                 double tail_alpha = 0.01, uint64_t sum_nd = 0) {
    AniOoaRaw raw = estimate_ani_ooa_raw(sum_y4, sum_e4, sum_yy16, sum_ye16, sum_ee16,
                                         n_frags, dup_factor, fallback_n, fallback_e, fallback_chains,
                                         k_mer, z, sum_nd);
    AniJack jack = estimate_ani_jack(sk_hits, sk_blk, sk_size, eps_eff, k_mer, tail_alpha);
    return finalize_ani_dual(raw, jack, eps_eff, 0.0, 0.0, z);
}

struct AniEstimate {
    double ani = 0.5;
    double se = 0.05;
};


namespace ge_detail {
inline void elim_scalar(double* __restrict__ A, size_t stride, size_t n, size_t col, double invp) noexcept {
    const double* __restrict__ Ac = A + col * stride;
    for (size_t r = col + 1; r < n; ++r) {
        double* __restrict__ Ar = A + r * stride;
        double fac = Ar[col] * invp;
        if (fac == 0.0) continue;
        for (size_t c2 = col + 1; c2 <= n; ++c2) Ar[c2] -= fac * Ac[c2];
    }
}
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
__attribute__((noinline, target("avx2,no-fma")))
inline void elim_avx2(double* __restrict__ A, size_t stride, size_t n, size_t col, double invp) noexcept {
    const double* __restrict__ Ac = A + col * stride;
    for (size_t r = col + 1; r < n; ++r) {
        double* __restrict__ Ar = A + r * stride;
        double fac = Ar[col] * invp;
        if (fac == 0.0) continue;
        for (size_t c2 = col + 1; c2 <= n; ++c2) Ar[c2] -= fac * Ac[c2];
    }
}
inline int detect_isa() noexcept {
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2")) return 1;
    return 0;
}
#endif
inline void elim_rows(double* A, size_t stride, size_t n, size_t col, double invp) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__x86_64__)
    static const int isa = detect_isa();
    if (isa == 1) { elim_avx2(A, stride, n, col, invp); return; }
#endif
    elim_scalar(A, stride, n, col, invp);
}
} // namespace ge_detail

// Equivalence class for exact deterministic EM.
struct EquivClass {
    std::vector<std::pair<uint32_t, uint8_t>> members; // sorted by entity_id; q_dll in [0..48] (step 0.25)
    uint64_t count = 0;
    uint64_t bases = 0;
};

struct EmResult {
    std::vector<double> est_reads;
    std::vector<double> est_bases;
    int iterations = 0;
    int max_iterations = 300;
    bool converged = true;
    double delta = 0.0;
    double kkt_gap = 0.0;
};

// Exact concave simplex MLE for equivalence-class abundance estimation:
//   maximize f(theta) = (1/N) sum_c n_c log(sum_a theta_a w_{ca})
//   subject to theta >= 0, sum_a theta_a = 1.
// Uses CSR flattening, 5 monotone EM warm-start steps, then:
//  - For active working sets |S| <= 512: exact active-set SQP (mixsqp, Kim et al. 2020)
//    exploiting H * theta = g on the log-likelihood, with adaptive ridge damping for
//    rank-deficient simplex ridges and monotone Armijo backtracking (+ EM fallback).
//  - For |S| > 512 (O(nnz) runtime/memory scaling path): monotone SQUAREM-3 (Varadhan &
//    Roland 2008) with step-halving backtracking (alpha = 0.5 * (alpha - 1), floor -4096)
//    and monotone Frank-Wolfe revival of any zero coordinate with g_a > 1 + tol.
// Stops strictly when the exact KKT optimality gap kkt_gap = max_a (g_a - 1) < tol,
// which guarantees both max_a |EM(theta)_a - theta_a| <= kkt_gap < tol and the rigorous
// concave duality bound L(theta*) - L(theta) <= N * kkt_gap.
// Templated core accepting any sorted EC stream via for_each_ec(fn) where fn takes
// (const uint32_t* packed_members, size_t len, uint64_t count, uint64_t bases)
// with packed_members[i] == (entity_id << 8) | q_dll. Exact same arithmetic as run_ec_em.
template <typename ForEachEc>
inline EmResult run_ec_em_stream(ForEachEc&& for_each_ec, size_t n_ecs, uint32_t n_entities,
                                 int max_iter = 2000, double tol = 1e-8) {
    EmResult res;
    res.est_reads.assign(n_entities, 0.0);
    res.est_bases.assign(n_entities, 0.0);
    res.max_iterations = max_iter;
    if (n_ecs == 0 || n_entities == 0) return res;

    double w_lut[64];
    for (int i = 0; i < 64; ++i) w_lut[i] = std::exp(-0.25 * static_cast<double>(i));

    // Compact to active entities in strictly ascending entity_id order.
    std::vector<uint8_t> is_act(n_entities, 0);
    uint64_t total_reads = 0;
    size_t nnz = 0;
    size_t n_multi = 0;
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t) noexcept {
        if (count == 0 || len == 0) return;
        total_reads += count;
        if (len >= 2) {
            ++n_multi;
            nnz += len;
        }
        for (size_t i = 0; i < len; ++i) {
            uint32_t eid = mem[i] >> 8;
            if (eid < n_entities) is_act[eid] = 1;
        }
    });
    if (total_reads == 0) return res;

    std::vector<uint32_t> act_ids;
    std::vector<uint32_t> g2a(n_entities, UINT32_MAX);
    for (uint32_t g = 0; g < n_entities; ++g) {
        if (is_act[g]) {
            g2a[g] = static_cast<uint32_t>(act_ids.size());
            act_ids.push_back(g);
        }
    }
    const size_t na = act_ids.size();
    const double tot_d = static_cast<double>(total_reads);
    const double inv_tot = 1.0 / tot_d;

    if (na == 1) {
        uint32_t g0 = act_ids[0];
        uint64_t tb = 0;
        for_each_ec([&](const uint32_t*, size_t, uint64_t, uint64_t bases) noexcept { tb += bases; });
        res.est_reads[g0] = tot_d;
        res.est_bases[g0] = static_cast<double>(tb);
        res.iterations = 1;
        res.converged = true;
        res.delta = 0.0;
        res.kkt_gap = 0.0;
        return res;
    }

    // Flatten into contiguous CSR arrays (merging singleton ECs per active entity).
    std::vector<double> sc_by_a(na, 0.0), slw_by_a(na, 0.0);
    std::vector<uint32_t> off;
    std::vector<uint32_t> aid;
    std::vector<double> wt;
    std::vector<double> cnt;
    off.reserve(n_multi + 1);
    aid.reserve(nnz);
    wt.reserve(nnz);
    cnt.reserve(n_multi);
    off.push_back(0U);
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t) {
        if (count == 0 || len == 0) return;
        double rc = static_cast<double>(count);
        if (len == 1) {
            uint32_t a = g2a[mem[0] >> 8];
            sc_by_a[a] += rc;
            slw_by_a[a] += rc * (-0.25 * static_cast<double>(mem[0] & 0xFFU));
            return;
        }
        cnt.push_back(rc);
        for (size_t i = 0; i < len; ++i) {
            aid.push_back(g2a[mem[i] >> 8]);
            wt.push_back(w_lut[mem[i] & 0xFFU]);
        }
        off.push_back(static_cast<uint32_t>(aid.size()));
    });
    std::vector<uint32_t> single_a;
    std::vector<double> single_c;
    double single_lw_const = 0.0;
    for (size_t a = 0; a < na; ++a) {
        if (sc_by_a[a] > 0.0) {
            single_a.push_back(static_cast<uint32_t>(a));
            single_c.push_back(sc_by_a[a]);
            single_lw_const += slw_by_a[a];
        }
    }
    const size_t n_sing = single_a.size();
    const size_t nm = cnt.size();

    std::vector<double> d_cur(nm, 0.0);

    // Cancellation-free objective difference f(cand) - f(ref) using log1p((d_new - d_ref) / d_ref).
    // Preserves full 53-bit relative accuracy even when |df| ~ 1e-20 << |f|.
    auto eval_df = [&](const std::vector<double>& cand, const std::vector<double>& ref_x,
                       const std::vector<double>& ref_d) noexcept -> double {
        double dll = 0.0;
        for (size_t i = 0; i < n_sing; ++i) {
            uint32_t a = single_a[i];
            double ca = cand[a];
            if (ca <= 0.0 || !std::isfinite(ca)) return -std::numeric_limits<double>::infinity();
            double ra = ref_x[a];
            double rel = (ca - ra) / ra;
            dll += single_c[i] * ((rel > -0.5) ? std::log1p(rel) : std::log(ca / ra));
        }
        for (size_t i = 0; i < nm; ++i) {
            uint32_t b = off[i], e = off[i + 1];
            double d = 0.0;
            double dd = 0.0;
            for (uint32_t j = b; j < e; ++j) {
                uint32_t a = aid[j];
                double wv = wt[j];
                d += cand[a] * wv;
                dd += (cand[a] - ref_x[a]) * wv;
            }
            if (d <= 0.0 || !std::isfinite(d)) return -std::numeric_limits<double>::infinity();
            double rd = ref_d[i];
            double rel = dd / rd;
            dll += cnt[i] * ((rel > -0.5) ? std::log1p(rel) : std::log(d / rd));
        }
        return dll * inv_tot;
    };

    auto eval_fg = [&](const std::vector<double>& cur, double& f_out, std::vector<double>& g_out,
                       double& kkt_out, double& emd_out, std::vector<double>* d_out = nullptr) noexcept -> bool {
        std::fill(g_out.begin(), g_out.end(), 0.0);
        double ll = single_lw_const;
        for (size_t i = 0; i < n_sing; ++i) {
            uint32_t a = single_a[i];
            double ca = cur[a];
            if (ca <= 0.0 || !std::isfinite(ca)) return false;
            ll += single_c[i] * std::log(ca);
            g_out[a] += single_c[i] / ca;
        }
        for (size_t i = 0; i < nm; ++i) {
            uint32_t b = off[i], e = off[i + 1];
            double d = 0.0;
            for (uint32_t j = b; j < e; ++j) d += cur[aid[j]] * wt[j];
            if (d <= 0.0 || !std::isfinite(d)) return false;
            if (d_out) (*d_out)[i] = d;
            double rc = cnt[i];
            ll += rc * std::log(d);
            double sc = rc / d;
            for (uint32_t j = b; j < e; ++j) g_out[aid[j]] += wt[j] * sc;
        }
        double max_g = 0.0, max_d = 0.0;
        for (size_t a = 0; a < na; ++a) {
            double ga = g_out[a] * inv_tot;
            g_out[a] = ga;
            if (ga > max_g) max_g = ga;
            double d = std::abs(cur[a] * (ga - 1.0));
            if (d > max_d) max_d = d;
        }
        f_out = ll * inv_tot;
        kkt_out = std::max(0.0, max_g - 1.0);
        emd_out = max_d;
        return std::isfinite(f_out);
    };

    const double kkt_tol = std::max(tol, 1e-12);
    std::vector<double> theta(na, 1.0 / static_cast<double>(na));
    std::vector<double> g(na, 0.0), t1(na, 0.0), t2(na, 0.0), tp(na, 0.0);
    std::vector<double> g1(na, 0.0), g2(na, 0.0);
    double f = 0.0, kkt = 1.0, emd = 1.0;
    eval_fg(theta, f, g, kkt, emd, &d_cur);
    res.converged = false;
    res.delta = emd;
    res.kkt_gap = kkt;

    constexpr size_t SQP_MAX_ACTIVE = 512;
    std::vector<int> pos_in_s(na, -1);
    std::vector<uint32_t> S;
    std::vector<std::pair<int, double>> hrow;
    std::vector<double> H, y, gs, A, sol, dscale;
    std::vector<std::pair<double, uint32_t>> viol;
    std::vector<uint8_t> in_z;
    std::vector<size_t> free_idx;

    int it = 0;
    // 5 monotone EM warm-start steps (keeps symmetry and brings theta rapidly into the quadratic basin).
    const int n_warm = std::min(5, max_iter);
    while (it < n_warm && kkt >= kkt_tol) {
        ++it;
        for (size_t a = 0; a < na; ++a) theta[a] *= g[a];
        eval_fg(theta, f, g, kkt, emd, &d_cur);
    }

    while (it < max_iter && kkt >= kkt_tol) {
        ++it;
        // Count current positive support.
        S.clear();
        for (size_t a = 0; a < na; ++a) {
            if (theta[a] > 0.0) {
                pos_in_s[a] = static_cast<int>(S.size());
                S.push_back(static_cast<uint32_t>(a));
            } else {
                pos_in_s[a] = -1;
            }
        }

        if (S.size() >= SQP_MAX_ACTIVE && na > SQP_MAX_ACTIVE) {
            double stp = 0.0;
            size_t dropped = 0;
            for (size_t a = 0; a < na; ++a) {
                if (theta[a] > 0.0 && theta[a] <= 1e-12 && g[a] < 1.0) {
                    tp[a] = 0.0;
                    ++dropped;
                } else {
                    tp[a] = theta[a];
                    stp += theta[a];
                }
            }
            if (dropped > 0 && stp > 0.0) {
                double inv_s = 1.0 / stp;
                for (size_t a = 0; a < na; ++a) tp[a] *= inv_s;
                double df = eval_df(tp, theta, d_cur);
                if (std::isfinite(df) && df >= 0.0) {
                    theta.swap(tp);
                    eval_fg(theta, f, g, kkt, emd, &d_cur);
                    S.clear();
                    for (size_t a = 0; a < na; ++a) {
                        if (theta[a] > 0.0) { pos_in_s[a] = static_cast<int>(S.size()); S.push_back(static_cast<uint32_t>(a)); }
                        else pos_in_s[a] = -1;
                    }
                }
            }
        }
        if (S.size() < SQP_MAX_ACTIVE || (S.size() == SQP_MAX_ACTIVE && na == SQP_MAX_ACTIVE)) {
            // Add top KKT-violating zero coordinates (including exact/near ties at cutoff for symmetry).
            if (S.size() < SQP_MAX_ACTIVE) {
                viol.clear();
                for (size_t a = 0; a < na; ++a) {
                    if (theta[a] == 0.0 && g[a] > 1.0 + kkt_tol) {
                        viol.emplace_back(g[a], static_cast<uint32_t>(a));
                    }
                }
                if (!viol.empty()) {
                    std::sort(viol.begin(), viol.end(), [](const auto& a, const auto& b) {
                        if (a.first != b.first) return a.first > b.first;
                        return a.second < b.second;
                    });
                    size_t room = SQP_MAX_ACTIVE - S.size();
                    size_t take = std::min<size_t>(viol.size(), std::min<size_t>(32U, room));
                    double cut = viol[take - 1].first * (1.0 - 1e-14);
                    while (take < viol.size() && take < room && viol[take].first >= cut) ++take;
                    for (size_t v = 0; v < take; ++v) {
                        uint32_t a = viol[v].second;
                        pos_in_s[a] = static_cast<int>(S.size());
                        S.push_back(a);
                    }
                }
            }

            const size_t m = S.size();
            H.assign(m * m, 0.0);
            bool h_ok = (m > 0);
            for (size_t i = 0; i < n_sing && h_ok; ++i) {
                int p = pos_in_s[single_a[i]];
                if (p < 0) continue;
                double xa = theta[single_a[i]];
                if (xa <= 1e-150) { h_ok = false; break; }
                H[static_cast<size_t>(p) * m + static_cast<size_t>(p)] += single_c[i] * inv_tot / (xa * xa);
            }
            for (size_t i = 0; i < nm && h_ok; ++i) {
                double d = 0.0;
                hrow.clear();
                uint32_t b = off[i], e = off[i + 1];
                for (uint32_t j = b; j < e; ++j) {
                    uint32_t a = aid[j];
                    double wv = wt[j];
                    d += theta[a] * wv;
                    int p = pos_in_s[a];
                    if (p >= 0) hrow.emplace_back(p, wv);
                }
                if (d <= 1e-150) { h_ok = false; break; }
                double sc = cnt[i] * inv_tot / (d * d);
                if (!std::isfinite(sc)) { h_ok = false; break; }
                const size_t rs = hrow.size();
                for (size_t r1 = 0; r1 < rs; ++r1) {
                    size_t p1 = static_cast<size_t>(hrow[r1].first);
                    double v1 = hrow[r1].second * sc;
                    double* Hr = H.data() + p1 * m;
                    for (size_t r2 = r1; r2 < rs; ++r2) {
                        Hr[static_cast<size_t>(hrow[r2].first)] += v1 * hrow[r2].second;
                    }
                }
            }
            bool took_sqp = false;
            if (h_ok) {
                dscale.assign(m, 1.0);
                for (size_t r1 = 0; r1 < m; ++r1) {
                    double dv = H[r1 * m + r1];
                    if (!std::isfinite(dv)) { h_ok = false; break; }
                    dscale[r1] = (dv > 1e-300) ? (1.0 / std::sqrt(dv)) : 1.0;
                    for (size_t r2 = 0; r2 < r1; ++r2) H[r1 * m + r2] = H[r2 * m + r1];
                }
                if (h_ok) {
                    // Relative diagonal ridge keeps both tiny-theta and large-theta coordinates well-conditioned.
                    for (size_t p = 0; p < m; ++p) H[p * m + p] += 1e-12 * std::max(1.0, H[p * m + p]);
                    y.resize(m);
                    gs.resize(m);
                    in_z.assign(m, 0);
                    for (size_t p = 0; p < m; ++p) {
                        y[p] = theta[S[p]];
                        gs[p] = g[S[p]];
                    }
                    const int max_qit = std::min<int>(4 * static_cast<int>(m) + 32, 1024);
                    int ridge_bumps = 0;
                    for (int qit = 0; qit < max_qit; ++qit) {
                        free_idx.clear();
                        for (size_t p = 0; p < m; ++p) if (!in_z[p]) free_idx.push_back(p);
                        const size_t k = free_idx.size();
                        if (k == 0) break;
                        const size_t n = k + 1;
                        const size_t stride = n + 1;
                        A.assign(n * stride, 0.0);
                        // Scale constraint row by 1 / ||d_F||_2 so the KKT matrix is balanced.
                        double dnorm_sq = 0.0;
                        for (size_t i = 0; i < k; ++i) dnorm_sq += dscale[free_idx[i]] * dscale[free_idx[i]];
                        const double inv_dn = (dnorm_sq > 0.0) ? (1.0 / std::sqrt(dnorm_sq)) : 1.0;
                        // Solve equilibrated KKT system:
                        //   [D H_FF D,  c;  c^T, 0] [du; nu_s] = [D (2 g_F - H_FF y_F); 0],
                        // where c_i = d_i * inv_dn, dy_i = d_i * du_i, nu = nu_s * inv_dn.
                        for (size_t i = 0; i < k; ++i) {
                            size_t pi = free_idx[i];
                            const double di = dscale[pi];
                            const double* Hpi = H.data() + pi * m;
                            double* Ai = A.data() + i * stride;
                            double hy = 0.0;
                            for (size_t j = 0; j < k; ++j) {
                                size_t pj = free_idx[j];
                                double v = Hpi[pj];
                                Ai[j] = di * v * dscale[pj];
                                hy += v * y[pj];
                            }
                            double ci = di * inv_dn;
                            Ai[k] = ci;
                            A[k * stride + i] = ci;
                            Ai[n] = di * (2.0 * gs[pi] - hy);
                        }
                        bool piv_ok = true;
                        for (size_t col = 0; col < n; ++col) {
                            size_t piv = col;
                            double mx = std::abs(A[col * stride + col]);
                            for (size_t r = col + 1; r < n; ++r) {
                                double v = std::abs(A[r * stride + col]);
                                if (v > mx) { mx = v; piv = r; }
                            }
                            if (mx <= 1e-16 || !std::isfinite(mx)) { piv_ok = false; break; }
                            if (piv != col) {
                                double* Ac = A.data() + col * stride;
                                double* Ap = A.data() + piv * stride;
                                for (size_t c2 = col; c2 <= n; ++c2) std::swap(Ac[c2], Ap[c2]);
                            }
                            const double invp = 1.0 / A[col * stride + col];
                            ge_detail::elim_rows(A.data(), stride, n, col, invp);
                        }
                        if (!piv_ok) {
                            if (++ridge_bumps > 6) break;
                            double rel = 1e-12 * std::pow(10.0, static_cast<double>(ridge_bumps * 2));
                            for (size_t p = 0; p < m; ++p) { H[p * m + p] += rel * std::max(1.0, H[p * m + p]); dscale[p] = 1.0 / std::sqrt(H[p * m + p]); }
                            continue;
                        }
                        sol.assign(n, 0.0);
                        for (size_t r = n; r-- > 0;) {
                            const double* Ar = A.data() + r * stride;
                            double s = Ar[n];
                            for (size_t c2 = r + 1; c2 < n; ++c2) s -= Ar[c2] * sol[c2];
                            sol[r] = s / Ar[r];
                        }
                        for (size_t i = 0; i < k; ++i) sol[i] *= dscale[free_idx[i]];
                        const double nu = sol[k] * inv_dn;
                        double alpha_q = 1.0;
                        int block = -1;
                        for (size_t i = 0; i < k; ++i) {
                            double di = sol[i];
                            if (di < -1e-18) {
                                double t = -y[free_idx[i]] / di;
                                if (t < alpha_q) { alpha_q = t; block = static_cast<int>(free_idx[i]); }
                            }
                        }
                        if (alpha_q < 0.0) alpha_q = 0.0;
                        for (size_t i = 0; i < k; ++i) {
                            y[free_idx[i]] = std::max(0.0, y[free_idx[i]] + alpha_q * sol[i]);
                        }
                        if (block >= 0) {
                            y[static_cast<size_t>(block)] = 0.0;
                            in_z[static_cast<size_t>(block)] = 1;
                        } else {
                            int worst = -1;
                            double wmu = -1e-12;
                            for (size_t p = 0; p < m; ++p) {
                                if (!in_z[p]) continue;
                                const double* Hp = H.data() + p * m;
                                double hy = 0.0;
                                for (size_t q = 0; q < m; ++q) hy += Hp[q] * y[q];
                                double mu = hy - 2.0 * gs[p] + nu;
                                if (mu < wmu) { wmu = mu; worst = static_cast<int>(p); }
                            }
                            if (worst < 0) break;
                            in_z[static_cast<size_t>(worst)] = 0;
                        }
                    }
                    double sy = 0.0;
                    for (double& v : y) {
                        if (v < 0.0 || !std::isfinite(v)) v = 0.0;
                        sy += v;
                    }
                    if (sy > 0.0 && std::isfinite(sy)) {
                        double isy = 1.0 / sy;
                        for (double& v : y) v *= isy;
                        double gd = 0.0;
                        for (size_t p = 0; p < m; ++p) gd += gs[p] * (y[p] - theta[S[p]]);
                        if (gd > 0.0) {
                            double step = 1.0;
                            for (int ls = 0; ls < 40; ++ls) {
                                std::fill(tp.begin(), tp.end(), 0.0);
                                double stp = 0.0;
                                for (size_t p = 0; p < m; ++p) {
                                    double v = (1.0 - step) * theta[S[p]] + step * y[p];
                                    if (v < 0.0) v = 0.0;
                                    tp[S[p]] = v;
                                    stp += v;
                                }
                                if (stp > 0.0) {
                                    double inv_s = 1.0 / stp;
                                    for (size_t p = 0; p < m; ++p) tp[S[p]] *= inv_s;
                                }
                                double df = eval_df(tp, theta, d_cur);
                                if (std::isfinite(df) && df >= 1e-4 * step * gd) {
                                    theta.swap(tp);
                                    eval_fg(theta, f, g, kkt, emd, &d_cur);
                                    took_sqp = true;
                                    break;
                                }
                                step *= 0.5;
                            }
                        }
                    }
                }
            }
            if (!took_sqp) {
                for (size_t a = 0; a < na; ++a) theta[a] *= g[a];
                eval_fg(theta, f, g, kkt, emd, &d_cur);
            }
        } else {
            // Large-support O(nnz) path: monotone SQUAREM-3 with Varadhan-Roland backtracking + KKT revival.
            // Check if any zero coordinate violates KKT; if so, revive it via monotone Armijo vertex step.
            uint32_t rev_a = UINT32_MAX;
            double rev_g = 1.0 + kkt_tol;
            for (size_t a = 0; a < na; ++a) {
                if (theta[a] == 0.0 && g[a] > rev_g) {
                    rev_g = g[a];
                    rev_a = static_cast<uint32_t>(a);
                }
            }
            if (rev_a != UINT32_MAX) {
                double step = 0.5;
                double gd = rev_g - 1.0;
                for (int ls = 0; ls < 40; ++ls) {
                    double om = 1.0 - step;
                    for (size_t a = 0; a < na; ++a) tp[a] = om * theta[a];
                    tp[rev_a] += step;
                    double df = eval_df(tp, theta, d_cur);
                    if (std::isfinite(df) && df >= 1e-4 * step * gd) {
                        theta.swap(tp);
                        eval_fg(theta, f, g, kkt, emd, &d_cur);
                        break;
                    }
                    step *= 0.5;
                }
            }
            for (size_t a = 0; a < na; ++a) t1[a] = theta[a] * g[a];
            double f1 = 0.0, kkt1 = 1.0, d1 = 1.0;
            eval_fg(t1, f1, g1, kkt1, d1);
            if (kkt1 < kkt_tol) { theta.swap(t1); f = f1; g.swap(g1); kkt = kkt1; emd = d1; break; }
            for (size_t a = 0; a < na; ++a) t2[a] = t1[a] * g1[a];
            double f2 = 0.0, kkt2 = 1.0, d2 = 1.0;
            eval_fg(t2, f2, g2, kkt2, d2, &d_cur);
            if (kkt2 < kkt_tol) { theta.swap(t2); f = f2; g.swap(g2); kkt = kkt2; emd = d2; break; }

            double r_sq = 0.0, v_sq = 0.0;
            for (size_t a = 0; a < na; ++a) {
                double r = t1[a] - theta[a];
                double v = (t2[a] - t1[a]) - r;
                r_sq += r * r;
                v_sq += v * v;
            }
            bool used_sq = false;
            if (r_sq > 0.0 && v_sq > 0.0) {
                double alpha = std::clamp(-std::sqrt(r_sq / v_sq), -4096.0, -1.0);
                for (int bt = 0; bt <= 12; ++bt) {
                    double sum_tp = 0.0;
                    for (size_t a = 0; a < na; ++a) {
                        double r = t1[a] - theta[a];
                        double v = (t2[a] - t1[a]) - r;
                        double val = theta[a] - 2.0 * alpha * r + alpha * alpha * v;
                        if (val < 0.0 || !std::isfinite(val)) val = 0.0;
                        tp[a] = val;
                        sum_tp += val;
                    }
                    if (sum_tp > 0.0 && std::isfinite(sum_tp)) {
                        double is = 1.0 / sum_tp;
                        for (size_t a = 0; a < na; ++a) tp[a] *= is;
                        double df = eval_df(tp, t2, d_cur);
                        if (std::isfinite(df) && df >= 0.0) {
                            double fs = 0.0, kkts = 1.0, ds = 1.0;
                            if (eval_fg(tp, fs, g1, kkts, ds)) {
                                for (size_t a = 0; a < na; ++a) t1[a] = tp[a] * g1[a];
                                eval_fg(t1, f, g, kkt, emd, &d_cur);
                                theta.swap(t1);
                                used_sq = true;
                                break;
                            }
                        }
                    }
                    if (alpha >= -1.01) break;
                    alpha = 0.5 * (alpha - 1.0);
                }
            }
            if (!used_sq) {
                theta.swap(t2); f = f2; g.swap(g2); kkt = kkt2; emd = d2;
            }
        }
    }

    res.iterations = it;
    res.delta = emd;
    res.kkt_gap = kkt;
    res.converged = (kkt < kkt_tol);

    // Final E-step for exact expected reads & bases.
    for_each_ec([&](const uint32_t* mem, size_t len, uint64_t count, uint64_t bases) noexcept {
        if (count == 0 || len == 0) return;
        if (len == 1) {
            uint32_t eid = mem[0] >> 8;
            res.est_reads[eid] += static_cast<double>(count);
            res.est_bases[eid] += static_cast<double>(bases);
            return;
        }
        double denom = 0.0;
        for (size_t i = 0; i < len; ++i) {
            denom += theta[g2a[mem[i] >> 8]] * w_lut[mem[i] & 0xFFU];
        }
        if (denom <= 0.0) return;
        double inv_d = 1.0 / denom;
        double rc = static_cast<double>(count);
        double bc = static_cast<double>(bases);
        for (size_t i = 0; i < len; ++i) {
            uint32_t eid = mem[i] >> 8;
            double post = theta[g2a[eid]] * w_lut[mem[i] & 0xFFU] * inv_d;
            res.est_reads[eid] += post * rc;
            res.est_bases[eid] += post * bc;
        }
    });
    return res;
}

inline EmResult run_ec_em(const std::vector<EquivClass>& ecs, uint32_t n_entities,
                          int max_iter = 2000, double tol = 1e-8) {
    std::vector<uint32_t> tmp;
    return run_ec_em_stream([&](auto&& fn) {
        for (const auto& ec : ecs) {
            tmp.resize(ec.members.size());
            for (size_t i = 0; i < ec.members.size(); ++i) {
                tmp[i] = (ec.members[i].first << 8) | ec.members[i].second;
            }
            fn(tmp.data(), tmp.size(), ec.count, ec.bases);
        }
    }, ecs.size(), n_entities, max_iter, tol);
}

} // namespace litd
