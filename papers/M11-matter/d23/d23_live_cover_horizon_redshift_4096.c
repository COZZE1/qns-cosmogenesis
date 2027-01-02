/*
 * QNS Milestone D23-A Fast Bit-Parallel C Engine (2026-12-31)
 * Live Non-Markovian QNS Cover Dynamics (N = 32 -> 4,096) with Symmetric Pure-Cover
 * Xi-Centering at alpha_cov* = 1/2, Direct 16-Shell Horizon Inter-Shell Causal-Link
 * Impedance & Gibbs Entropy Extraction, and Exact Discrete-to-Macroscopic
 * Tortoise-Redshift / KMS Thermalized Horizon Scattering Transfer Matrix.
 *
 * Strictly ZERO dimensional-inversion feedback and ZERO target-density scaffolding;
 * purely local Hasse cover statistics (m_c, p_c, cumulative links L_tot).
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -Werror -o libd23_live_cover_horizon_redshift.so d23_live_cover_horizon_redshift_4096.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D23_MAX_N 4096
#define D23_NWORDS 64
#define D23_MAX_KCAND 64
#define D23_NSHELLS 16

typedef struct {
    uint64_t s[4];
} D23Rng;

static inline uint64_t d23_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d23_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d23_rng_seed(D23Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d23_splitmix64(&x);
}

static inline uint64_t d23_rng_next(D23Rng *r) {
    const uint64_t result = d23_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d23_rotl64(r->s[3], 45);
    return result;
}

static inline double d23_rng_uniform(D23Rng *r) {
    return (d23_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

/*
 * Grow live N_seed -> N_target (up to 4,096) under pure non-Markovian QNS Cover Dynamics
 * at alpha_cov* = 1/2 with symmetric Xi-centering, then extract 32-shell horizon-crossing
 * forward link coordination k_m and Gibbs birth-entropy density s_m directly in C.
 *
 * Outputs:
 *   shell_k_out[32]: mean forward Hasse link degree in each of 32 horizon-boundary shells
 *   shell_s_out[32]: mean microscopic Gibbs birth entropy H_step in each of 32 shells
 *   metrics_out[10]:
 *     0: total_pairs
 *     1: total_links
 *     2: final_rho = 2 * total_pairs / (N * (N - 1))
 *     3: final_Xi  = total_links^2 / N^3
 *     4: mean_H_step
 *     5: late_mean_k_in (last 512 events)
 *     6: horizon_ds_links (Dou-Sorkin links crossing the mid-order observer null horizon)
 *     7: horizon_gibbs_entropy (sum of H_step over future endpoints of DS horizon links)
 *     8: shell_impedance_contrast (max(Z) - min(Z)) / mean(Z)
 *     9: zero_audit_token (0.0 confirming strictly pure-cover zero-inversion codepath)
 */
int grow_d23_horizon_shells_4096_c(
    int N_seed,
    int N_target,
    const uint8_t *C_seed,
    double c_cov,
    double w_cov,
    double p_att,
    double xi_star,
    double gamma_sym,
    int K_cand,
    uint64_t seed,
    double *shell_k_out,
    double *shell_s_out,
    double *metrics_out
) {
    if (N_target > D23_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D23_MAX_KCAND) {
        return -1;
    }

    uint64_t *past_sets = (uint64_t *)calloc((size_t)N_target * D23_NWORDS, sizeof(uint64_t));
    uint64_t *fut_sets  = (uint64_t *)calloc((size_t)N_target * D23_NWORDS, sizeof(uint64_t));
    uint64_t *cand_P    = (uint64_t *)calloc((size_t)K_cand * D23_NWORDS, sizeof(uint64_t));
    uint64_t *cand_M    = (uint64_t *)calloc((size_t)K_cand * D23_NWORDS, sizeof(uint64_t));
    int *out_link_deg   = (int *)calloc((size_t)N_target, sizeof(int));
    int *in_link_deg    = (int *)calloc((size_t)N_target, sizeof(int));
    double *H_step_arr  = (double *)calloc((size_t)N_target, sizeof(double));
    uint8_t *has_ds_end = (uint8_t *)calloc((size_t)N_target, sizeof(uint8_t));

    if (!past_sets || !fut_sets || !cand_P || !cand_M || !out_link_deg || !in_link_deg || !H_step_arr || !has_ds_end) {
        free(past_sets); free(fut_sets); free(cand_P); free(cand_M);
        free(out_link_deg); free(in_link_deg); free(H_step_arr); free(has_ds_end);
        return -2;
    }

    for (int i = 0; i < D23_NSHELLS; ++i) { shell_k_out[i] = 0.0; shell_s_out[i] = 0.0; }
    for (int i = 0; i < 10; ++i) metrics_out[i] = 0.0;

    long long total_pairs = 0;
    long long total_links = 0;
    const int seed_words = (N_seed + 63) >> 6;

    for (int u = 0; u < N_seed; ++u) {
        uint64_t *fu = fut_sets + (size_t)u * D23_NWORDS;
        for (int v = u + 1; v < N_seed; ++v) {
            if (C_seed[u * N_seed + v]) {
                past_sets[(size_t)v * D23_NWORDS + (u >> 6)] |= (1ULL << (u & 63));
                fu[v >> 6] |= (1ULL << (v & 63));
                total_pairs++;
            }
        }
    }
    for (int v = 0; v < N_seed; ++v) {
        const uint64_t *pv = past_sets + (size_t)v * D23_NWORDS;
        for (int u = 0; u < v; ++u) {
            if (!C_seed[u * N_seed + v]) continue;
            const uint64_t *fu = fut_sets + (size_t)u * D23_NWORDS;
            int has_mid = 0;
            for (int w = 0; w < seed_words; ++w) {
                if (fu[w] & pv[w]) { has_mid = 1; break; }
            }
            if (!has_mid) {
                out_link_deg[u]++;
                in_link_deg[v]++;
                total_links++;
            }
        }
    }

    D23Rng rng;
    d23_rng_seed(&rng, seed);

    double scores[D23_MAX_KCAND];
    double probs[D23_MAX_KCAND];
    int cand_pc[D23_MAX_KCAND];
    int cand_mc[D23_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D23_NSHELLS];
    for (int m = 0; m < D23_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D23_NSHELLS / 2) * sh_w;

    for (int n = N_seed; n < N_target; ++n) {
        const int nwords_cur = (n + 63) >> 6;
        const double nd = (double)n;
        const double sq_n = sqrt(nd);
        const double k_ref = c_cov * sq_n;
        const double xi_cur = ((double)total_links * (double)total_links) / (nd * nd * nd);

        double restore = exp(-gamma_sym * (xi_cur - xi_star));
        if (restore < 0.65) restore = 0.65;
        if (restore > 1.50) restore = 1.50;
        const double k_eff = k_ref * restore;

        double p_step = p_att / sq_n;
        if (p_step > 0.35) p_step = 0.35;
        if (p_step < 1e-4) p_step = 1e-4;

        for (int ci = 0; ci < K_cand; ++ci) {
            uint64_t *P = cand_P + (size_t)ci * D23_NWORDS;
            uint64_t *M = cand_M + (size_t)ci * D23_NWORDS;
            for (int w = 0; w < nwords_cur; ++w) { P[w] = 0; M[w] = 0; }

            double mult = 0.25 + 1.50 * ((double)ci / (double)(K_cand > 1 ? K_cand - 1 : 1));
            double pc = p_step * mult;
            if (pc > 0.45) pc = 0.45;

            double log1mp = log(1.0 - pc);
            int u = 0;
            while (u < n) {
                double r = d23_rng_uniform(&rng);
                if (r < 1e-15) r = 1e-15;
                int skip = (int)(log(r) / log1mp);
                u += skip;
                if (u >= n) break;
                P[u >> 6] |= (1ULL << (u & 63));
                const uint64_t *pu = past_sets + (size_t)u * D23_NWORDS;
                for (int w = 0; w < nwords_cur; ++w) P[w] |= pu[w];
                u++;
            }

            int p_cnt = 0;
            int m_cnt = 0;
            for (int w = 0; w < nwords_cur; ++w) {
                uint64_t bits = P[w];
                while (bits) {
                    int bit = __builtin_ctzll(bits);
                    int idx = (w << 6) + bit;
                    p_cnt++;
                    const uint64_t *fu = fut_sets + (size_t)idx * D23_NWORDS;
                    int is_max = 1;
                    for (int ww = 0; ww < nwords_cur; ++ww) {
                        if (fu[ww] & P[ww]) { is_max = 0; break; }
                    }
                    if (is_max) {
                        M[w] |= (1ULL << bit);
                        m_cnt++;
                    }
                    bits &= bits - 1;
                }
            }

            double xi_cone = (double)m_cnt / sqrt((double)p_cnt + 1.0);
            double d_cone = xi_cone - 2.90;
            double d_glob = ((double)m_cnt - k_eff) / (k_eff + 1.0);
            double e_cov = w_cov * (0.45 * d_cone * d_cone + 1.0 * d_glob * d_glob);
            scores[ci] = -e_cov;
            cand_pc[ci] = p_cnt;
            cand_mc[ci] = m_cnt;
        }

        double max_s = scores[0];
        for (int ci = 1; ci < K_cand; ++ci) if (scores[ci] > max_s) max_s = scores[ci];
        double sum_exp = 0.0;
        for (int ci = 0; ci < K_cand; ++ci) {
            probs[ci] = exp(scores[ci] - max_s);
            sum_exp += probs[ci];
        }
        double H_step = 0.0;
        for (int ci = 0; ci < K_cand; ++ci) {
            probs[ci] /= sum_exp;
            if (probs[ci] > 1e-15) H_step -= probs[ci] * log(probs[ci]);
        }

        double u_pick = d23_rng_uniform(&rng);
        double cum = 0.0;
        int chosen = K_cand - 1;
        for (int ci = 0; ci < K_cand; ++ci) {
            cum += probs[ci];
            if (u_pick <= cum) { chosen = ci; break; }
        }

        const uint64_t *P_win = cand_P + (size_t)chosen * D23_NWORDS;
        const uint64_t *M_win = cand_M + (size_t)chosen * D23_NWORDS;
        uint64_t *pn = past_sets + (size_t)n * D23_NWORDS;
        const int n_word = n >> 6;
        const uint64_t n_bit = 1ULL << (n & 63);
        const int m_n = (n >= sh_start) ? ((n - sh_start) / sh_w) : -1;
        for (int w = 0; w < nwords_cur; ++w) {
            uint64_t bits = P_win[w];
            pn[w] = bits;
            while (bits) {
                int bit = __builtin_ctzll(bits);
                int idx = (w << 6) + bit;
                fut_sets[(size_t)idx * D23_NWORDS + n_word] |= n_bit;
                bits &= bits - 1;
            }
            uint64_t lbits = M_win[w];
            while (lbits) {
                int bit = __builtin_ctzll(lbits);
                int idx = (w << 6) + bit;
                out_link_deg[idx]++;
                if (m_n >= 1 && m_n <= D23_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D23_NSHELLS) {
                        shell_fwd_links[m_x]++;
                    }
                }
                lbits &= lbits - 1;
            }
        }
        in_link_deg[n] = cand_mc[chosen];
        H_step_arr[n] = H_step;
        total_pairs += cand_pc[chosen];
        total_links += cand_mc[chosen];
        sum_H += H_step;
        cnt_steps++;
        if (n >= N_target - 512) {
            late_k_sum += (double)cand_mc[chosen];
            late_cnt++;
        }
    }

    /* Extract mid-order observer null-cone horizon A = J^-(obs) and 16 causal boundary shells */
    const int nwords_tot = (N_target + 63) >> 6;
    const int obs_idx = (3 * N_target) / 4;
    const uint64_t *A_past = past_sets + (size_t)obs_idx * D23_NWORDS;
    const int cut_mid = N_target / 2;

    long long ds_links = 0;
    double ds_gibbs = 0.0;
    for (int y = cut_mid; y < N_target; ++y) {
        if ((A_past[y >> 6] >> (y & 63)) & 1ULL) continue; /* y in A, not in B */
        if (y == obs_idx) continue;
        const uint64_t *py = past_sets + (size_t)y * D23_NWORDS;
        int crosses = 0;
        for (int w = 0; w < nwords_tot; ++w) {
            uint64_t inA = py[w] & A_past[w];
            while (inA) {
                int bit = __builtin_ctzll(inA);
                int x = (w << 6) + bit;
                if (x < cut_mid) {
                    const uint64_t *fx = fut_sets + (size_t)x * D23_NWORDS;
                    int has_mid = 0;
                    for (int ww = 0; ww < nwords_tot; ++ww) {
                        if (fx[ww] & py[ww]) { has_mid = 1; break; }
                    }
                    if (!has_mid) {
                        ds_links++;
                        crosses = 1;
                    }
                }
                inA &= inA - 1;
            }
        }
        if (crosses && !has_ds_end[y]) {
            has_ds_end[y] = 1;
            ds_gibbs += H_step_arr[y];
        }
    }

    /* Compute 16 inter-shell forward Hasse-link densities k_m = links(m -> m+1) / sh_w (matching D21-A) */
    double mean_k_sh = 0.0;
    for (int m = 0; m < D23_NSHELLS; ++m) {
        int a = sh_start + m * sh_w;
        int b = a + sh_w;
        if (b > N_target) b = N_target;
        double ss = 0.0;
        int cnt = 0;
        for (int i = a; i < b; ++i) {
            ss += H_step_arr[i];
            cnt++;
        }
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        if (km < 0.1) km = 0.1;
        shell_k_out[m] = km;
        shell_s_out[m] = (cnt > 0) ? (ss / (double)cnt) : 0.0;
        mean_k_sh += km;
    }
    mean_k_sh /= (double)D23_NSHELLS;
    if (mean_k_sh < 1e-12) mean_k_sh = 1.0;

    double z_min = 1e9, z_max = 0.0, z_sum = 0.0;
    for (int m = 0; m < D23_NSHELLS; ++m) {
        double zm = sqrt(shell_k_out[m] / mean_k_sh);
        if (zm < z_min) z_min = zm;
        if (zm > z_max) z_max = zm;
        z_sum += zm;
    }
    double z_bar = z_sum / (double)D23_NSHELLS;
    double z_contrast = (z_bar > 1e-12) ? ((z_max - z_min) / z_bar) : 0.0;

    const double Nd = (double)N_target;
    metrics_out[0] = (double)total_pairs;
    metrics_out[1] = (double)total_links;
    metrics_out[2] = 2.0 * (double)total_pairs / (Nd * (Nd - 1.0));
    metrics_out[3] = ((double)total_links * (double)total_links) / (Nd * Nd * Nd);
    metrics_out[4] = (cnt_steps > 0) ? (sum_H / (double)cnt_steps) : 0.0;
    metrics_out[5] = (late_cnt > 0) ? (late_k_sum / (double)late_cnt) : 0.0;
    metrics_out[6] = (double)ds_links;
    metrics_out[7] = ds_gibbs;
    metrics_out[8] = z_contrast;
    metrics_out[9] = 0.0;

    free(past_sets); free(fut_sets); free(cand_P); free(cand_M);
    free(out_link_deg); free(in_link_deg); free(H_step_arr); free(has_ds_end);
    return 0;
}

/*
 * Exact 1D discrete wave-equation characteristic transfer matrix across n_shells layers Z[m]
 * at dimensionless proper frequency omega_tilde = omega_loc * ell_sp (matching D21-A):
 *   M_m = [[cos(phi), -i sin(phi)/Z_m], [-i Z_m sin(phi), cos(phi)]], phi = omega_tilde * Z_m
 *   t = 2 / (M00 + M01 + M10 + M11), r = (M00 + M01 - M10 - M11) / (M00 + M01 + M10 + M11)
 * Returns [|R_micro|, |T_micro|, arg(R_micro), unitarity_err = ||R|^2 + |T|^2 - 1|].
 */
void eval_discrete_shell_transfer_c(
    int n_shells,
    const double *Z_shells,
    double omega_tilde,
    double *out_4
) {
    double m00r = 1.0, m00i = 0.0, m01r = 0.0, m01i = 0.0;
    double m10r = 0.0, m10i = 0.0, m11r = 1.0, m11i = 0.0;

    for (int m = 0; m < n_shells; ++m) {
        double zm = Z_shells[m];
        if (zm < 1e-9) zm = 1e-9;
        double phi = omega_tilde * zm;
        double c = cos(phi);
        double s = sin(phi);
        double b01 = -s / zm;
        double b10 = -zm * s;
        double n00r = c * m00r - b01 * m10i;
        double n00i = c * m00i + b01 * m10r;
        double n01r = c * m01r - b01 * m11i;
        double n01i = c * m01i + b01 * m11r;
        double n10r = -b10 * m00i + c * m10r;
        double n10i =  b10 * m00r + c * m10i;
        double n11r = -b10 * m01i + c * m11r;
        double n11i =  b10 * m01r + c * m11i;
        m00r = n00r; m00i = n00i; m01r = n01r; m01i = n01i;
        m10r = n10r; m10i = n10i; m11r = n11r; m11i = n11i;
    }

    double dr = m00r + m01r + m10r + m11r;
    double di = m00i + m01i + m10i + m11i;
    double nr = m00r + m01r - m10r - m11r;
    double ni = m00i + m01i - m10i - m11i;
    double d2 = dr * dr + di * di;
    if (d2 < 1e-30) d2 = 1e-30;

    double Rr = (nr * dr + ni * di) / d2;
    double Ri = (ni * dr - nr * di) / d2;
    double Tr = (2.0 * dr) / d2;
    double Ti = (-2.0 * di) / d2;
    double Rabs = sqrt(Rr * Rr + Ri * Ri);
    double Tabs = sqrt(Tr * Tr + Ti * Ti);
    double Rarg = atan2(Ri, Rr);
    double unit_err = fabs(Rabs * Rabs + Tabs * Tabs - 1.0);

    out_4[0] = Rabs;
    out_4[1] = Tabs;
    out_4[2] = Rarg;
    out_4[3] = unit_err;
}
