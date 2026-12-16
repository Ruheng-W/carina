#pragma once
#include "common.hpp"

namespace carina {

struct RegimeParams {
    int id = 0;
    int count = 0;
    double pi = 1.0;
    double mean_log_len = 3.0;
    double std_log_len = 0.1;
    double mean_len = 1000.0;
    double mean_q = 20.0;
    double std_q = 1.0;
    double eps_base = 0.01;     // base substitution+indel error
    double eps_rle = 0.005;     // RLE base error (much lower than base error for homopolymer-heavy regimes)
    double hp_sigma = 0.2;      // run-length error std
    double phi_bb = 0.01;       // Beta-Binomial overdispersion
    double eps_chim = 0.005;    // empirical chimera rate
    bool is_short = false;      // determined by geometric randstrobe span (605 bp)
};

struct RegimeMixture {
    int M = 1;
    std::vector<RegimeParams> regimes;
    double bic = 0.0;
};

// Unsupervised 2D diagonal Gaussian Mixture Model + BIC on (log10(L_i), mean_q_i)
static inline RegimeMixture fit_regime_mixture(std::vector<RawRead>& reads) {
    RegimeMixture best;
    int N = (int)reads.size();
    if (N == 0) return best;

    std::vector<double> x0(N), x1(N);
    for (int i = 0; i < N; ++i) {
        x0[i] = std::log10(std::max(10.0, (double)reads[i].seq.size()));
        x1[i] = reads[i].mean_q;
    }

    // Standardize features deterministically for numerical stability
    double m0 = 0, m1 = 0, s0 = 0, s1 = 0;
    for (int i = 0; i < N; ++i) { m0 += x0[i]; m1 += x1[i]; }
    m0 /= N; m1 /= N;
    for (int i = 0; i < N; ++i) { s0 += (x0[i]-m0)*(x0[i]-m0); s1 += (x1[i]-m1)*(x1[i]-m1); }
    s0 = std::sqrt(s0 / N + 1e-6);
    s1 = std::sqrt(s1 / N + 1e-6);

    // Deterministic candidate seeds via sorted quantiles on (x0, x1)
    // Sort indices by x0 then x1
    std::vector<int> idx(N);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int a, int b) {
        if (x0[a] != x0[b]) return x0[a] < x0[b];
        if (x1[a] != x1[b]) return x1[a] < x1[b];
        return a < b;
    });

    double best_bic = 1e300;
    std::vector<int> best_assign(N, 0);

    int max_M = std::min(4, std::max(1, N / 20));
    for (int M = 1; M <= max_M; ++M) {
        // Deterministic farthest-point initialization in standardized (x0, x1) space
        std::vector<double> mu0(M), mu1(M), v0(M, 0.05), v1(M, 0.5), pi(M, 1.0 / M);
        std::vector<int> centers;
        centers.push_back(idx[0]);
        for (int k = 1; k < M; ++k) {
            int far_i = idx[0];
            double far_d = -1.0;
            for (int i = 0; i < N; ++i) {
                double dmin = 1e300;
                for (int c : centers) {
                    double d0 = (x0[i] - x0[c]) / std::max(0.05, s0);
                    double d1 = (x1[i] - x1[c]) / std::max(0.5, s1);
                    double d = d0 * d0 + d1 * d1;
                    if (d < dmin) dmin = d;
                }
                if (dmin > far_d) { far_d = dmin; far_i = i; }
            }
            centers.push_back(far_i);
        }
        for (int k = 0; k < M; ++k) {
            mu0[k] = x0[centers[k]];
            mu1[k] = x1[centers[k]];
            v0[k] = std::max(0.02, 0.25 * s0 * s0);
            v1[k] = std::max(0.5, 0.25 * s1 * s1);
        }

        std::vector<std::vector<double>> resp(N, std::vector<double>(M, 1.0 / M));
        double prev_ll = -1e300;
        double ll = -1e300;
        const double min_v0 = 0.0025; // std >= 0.05 in log10(L)
        const double min_v1 = 0.25;   // std >= 0.5 in Phred Q

        for (int iter = 0; iter < 50; ++iter) {
            ll = 0.0;
            for (int i = 0; i < N; ++i) {
                double max_lp = -1e300;
                double lp[4];
                for (int k = 0; k < M; ++k) {
                    double d0 = x0[i] - mu0[k];
                    double d1 = x1[i] - mu1[k];
                    lp[k] = std::log(std::max(1e-12, pi[k]))
                            - 0.5 * (std::log(2.0 * M_PI * v0[k]) + d0 * d0 / v0[k])
                            - 0.5 * (std::log(2.0 * M_PI * v1[k]) + d1 * d1 / v1[k]);
                    if (lp[k] > max_lp) max_lp = lp[k];
                }
                double sum_e = 0.0;
                for (int k = 0; k < M; ++k) {
                    resp[i][k] = std::exp(std::max(-60.0, lp[k] - max_lp));
                    sum_e += resp[i][k];
                }
                ll += max_lp + std::log(sum_e);
                for (int k = 0; k < M; ++k) resp[i][k] /= sum_e;
            }
            if (std::abs(ll - prev_ll) < 1e-4 * std::max(1.0, (double)N)) break;
            prev_ll = ll;

            // M-step
            for (int k = 0; k < M; ++k) {
                double nk = 0.0, s_x0 = 0.0, s_x1 = 0.0;
                for (int i = 0; i < N; ++i) {
                    nk += resp[i][k];
                    s_x0 += resp[i][k] * x0[i];
                    s_x1 += resp[i][k] * x1[i];
                }
                if (nk < 1.0) {
                    pi[k] = 1e-6;
                    continue;
                }
                pi[k] = nk / N;
                mu0[k] = s_x0 / nk;
                mu1[k] = s_x1 / nk;
                double sv0 = 0.0, sv1 = 0.0;
                for (int i = 0; i < N; ++i) {
                    double d0 = x0[i] - mu0[k];
                    double d1 = x1[i] - mu1[k];
                    sv0 += resp[i][k] * d0 * d0;
                    sv1 += resp[i][k] * d1 * d1;
                }
                v0[k] = std::max(min_v0, sv0 / nk);
                v1[k] = std::max(min_v1, sv1 / nk);
            }
        }

        bool non_empty = true;
        for (int a = 0; a < M; ++a) {
            if (pi[a] * N < 10.0 && M > 1) non_empty = false;
        }
        if (!non_empty && M > 1) continue;

        int n_params = 5 * M - 1;
        // Plain standard BIC
        double bic = -2.0 * ll + (double)n_params * std::log((double)N);
        if (bic < best_bic) {
            best_bic = bic;
            best.M = M;
            best.bic = bic;
            best.regimes.clear();
            std::vector<int> perm(M);
            std::iota(perm.begin(), perm.end(), 0);
            std::sort(perm.begin(), perm.end(), [&](int a, int b) {
                if (mu0[a] != mu0[b]) return mu0[a] < mu0[b];
                return mu1[a] < mu1[b];
            });
            std::vector<int> inv_perm(M);
            for (int k = 0; k < M; ++k) inv_perm[perm[k]] = k;

            best.regimes.resize(M);
            for (int k = 0; k < M; ++k) {
                int ok = perm[k];
                auto& rp = best.regimes[k];
                rp.id = k;
                rp.pi = pi[ok];
                rp.mean_log_len = mu0[ok];
                rp.std_log_len = std::sqrt(v0[ok]);
                rp.mean_q = mu1[ok];
                rp.std_q = std::sqrt(v1[ok]);
                rp.count = 0;
                rp.mean_len = 0.0;
            }
            for (int i = 0; i < N; ++i) {
                int bk = 0;
                for (int k = 1; k < M; ++k) {
                    if (resp[i][k] > resp[i][bk]) bk = k;
                }
                int mk = inv_perm[bk];
                best_assign[i] = mk;
                best.regimes[mk].count++;
                best.regimes[mk].mean_len += (double)reads[i].seq.size();
            }
            for (int k = 0; k < M; ++k) {
                auto& rp = best.regimes[k];
                if (rp.count > 0) rp.mean_len /= rp.count;
                constexpr double STROBE_RAW_SPAN = 4.0 * (9.0 + 18.0 * 3.0) * (4.0 / 3.0); // ~336 bp geometric min for 4 independent order-2 RLE randstrobes
        rp.is_short = (rp.mean_len < 1.8 * STROBE_RAW_SPAN);
                // Prior error estimate from Phred Q (refined empirically from overlaps!)
                double q_err = std::pow(10.0, -rp.mean_q / 10.0);
                rp.eps_base = std::clamp(q_err, 0.001, 0.12);
                rp.eps_rle = std::clamp(0.45 * rp.eps_base, 0.0005, 0.06);
                rp.hp_sigma = std::clamp(0.15 + 6.0 * rp.eps_base, 0.15, 1.5);
                rp.phi_bb = std::clamp(0.005 + 0.5 * rp.eps_rle, 0.005, 0.05);
                rp.eps_chim = 0.005;
            }
        }
    }

    for (int i = 0; i < N; ++i) reads[i].regime = best_assign[i];
    return best;
}

} // namespace carina
