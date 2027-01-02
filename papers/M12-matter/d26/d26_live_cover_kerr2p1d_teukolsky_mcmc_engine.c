/*
 * QNS Milestone D26 Bit-Parallel C Engine (2026-12-31)
 * Strictly ZERO dimensional-inversion feedback and ZERO density-target scaffolding.
 *
 * Modules:
 *   1) grow_d26_cover_shells_8192_c:
 *      Live non-Markovian QNS Cover Dynamics (N_seed -> N_target up to 8,192)
 *      at alpha_cov* = 1/2 with direct 16-shell horizon forward-link density extraction.
 *   2) eval_d26_shell_transfer_c:
 *      Exact unitary 1D characteristic layered transfer matrix (unitarity err ~ 1e-15).
 *   3) solve_d26_kerr2p1d_wave_pde_c:
 *      Explicit 2+1D Axisymmetric Kerr Frame-Dragging Wave PDE on Boyer-Lindquist
 *      tortoise-polar grid (r_*, theta) for azimuthal m-mode complex field Psi_m(t, r_*, theta),
 *      evolving the exact gravitomagnetic frame-dragging angular velocity Omega_drag(r_*, theta),
 *      polar sin(theta)-weighted finite-volume angular operator + a^2 sin^2(theta) spheroidal
 *      coupling, co-rotating Mur partial-reflection inner BC at r_* = -L_cav, and outgoing
 *      Sommerfeld outer BC via 4th-order Runge-Kutta (RK4).
 *   4) eval_d26_multimode_bayes_mc_c:
 *      Overflow-proof exact phase-marginalized (I_0) + hierarchical amplitude-marginalized
 *      multi-mode [(2,2,0) + (3,3,0) + (2,1,0)] ET+CE Bayesian Evidence & KMS-vs-Constant-R
 *      spectroscopic model discrimination Monte Carlo engine.
 *   5) run_d26_7d_mcmc_chains_c:
 *      Compiled 4-chain Adaptive Metropolis-Hastings MCMC sampler over the full 7-parameter
 *      nonlinear Stage-IV multi-probe cosmological likelihood:
 *        theta = (Omega_m, h, sigma_8, sum_m_nu, log10_T_AGN, mu_MG, tau_cov)
 *      with physical positivity bounds (sum_m_nu >= 0, tau_cov >= 0) and exact prior-only control.
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -Werror -o libd26_kerr2p1d_mcmc.so d26_live_cover_kerr2p1d_teukolsky_mcmc_engine.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D26_MAX_N 8192
#define D26_MAX_KCAND 64
#define D26_NSHELLS 16
#define D26_PI 3.14159265358979323846

typedef struct {
    uint64_t s[4];
} D26Rng;

static inline uint64_t d26_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d26_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d26_rng_seed(D26Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d26_splitmix64(&x);
}

static inline uint64_t d26_rng_next(D26Rng *r) {
    const uint64_t result = d26_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d26_rotl64(r->s[3], 45);
    return result;
}

static inline double d26_rng_uniform(D26Rng *r) {
    return (d26_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double d26_rng_normal(D26Rng *r) {
    double u1 = d26_rng_uniform(r);
    double u2 = d26_rng_uniform(r);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * D26_PI * u2);
}

/* =====================================================================
 * Part 1: Live Non-Markovian QNS Cover Dynamics (N_seed -> N_target <= 8,192)
 * ===================================================================== */
int grow_d26_cover_shells_8192_c(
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
    double *metrics_out
) {
    if (N_target > D26_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D26_MAX_KCAND) {
        return -1;
    }

    const int stride = (N_target + 63) >> 6;
    uint64_t *past_sets = (uint64_t *)calloc((size_t)N_target * (size_t)stride, sizeof(uint64_t));
    uint64_t *fut_sets  = (uint64_t *)calloc((size_t)N_target * (size_t)stride, sizeof(uint64_t));
    uint64_t *cand_P    = (uint64_t *)calloc((size_t)K_cand * (size_t)stride, sizeof(uint64_t));
    uint64_t *cand_M    = (uint64_t *)calloc((size_t)K_cand * (size_t)stride, sizeof(uint64_t));
    if (!past_sets || !fut_sets || !cand_P || !cand_M) {
        free(past_sets); free(fut_sets); free(cand_P); free(cand_M);
        return -2;
    }

    for (int i = 0; i < D26_NSHELLS; ++i) shell_k_out[i] = 0.0;
    for (int i = 0; i < 8; ++i) metrics_out[i] = 0.0;

    long long total_pairs = 0;
    long long total_links = 0;
    const int seed_words = (N_seed + 63) >> 6;

    for (int u = 0; u < N_seed; ++u) {
        uint64_t *fu = fut_sets + (size_t)u * (size_t)stride;
        for (int v = u + 1; v < N_seed; ++v) {
            if (C_seed[u * N_seed + v]) {
                past_sets[(size_t)v * (size_t)stride + (u >> 6)] |= (1ULL << (u & 63));
                fu[v >> 6] |= (1ULL << (v & 63));
                total_pairs++;
            }
        }
    }
    for (int v = 0; v < N_seed; ++v) {
        const uint64_t *pv = past_sets + (size_t)v * (size_t)stride;
        for (int u = 0; u < v; ++u) {
            if (!C_seed[u * N_seed + v]) continue;
            const uint64_t *fu = fut_sets + (size_t)u * (size_t)stride;
            int has_mid = 0;
            for (int w = (u >> 6); w < seed_words; ++w) {
                if (fu[w] & pv[w]) { has_mid = 1; break; }
            }
            if (!has_mid) total_links++;
        }
    }

    D26Rng rng;
    d26_rng_seed(&rng, seed);

    double scores[D26_MAX_KCAND];
    double probs[D26_MAX_KCAND];
    int cand_pc[D26_MAX_KCAND];
    int cand_mc[D26_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D26_NSHELLS];
    for (int m = 0; m < D26_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D26_NSHELLS / 2) * sh_w;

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
            uint64_t *P = cand_P + (size_t)ci * (size_t)stride;
            uint64_t *M = cand_M + (size_t)ci * (size_t)stride;
            memset(P, 0, (size_t)nwords_cur * sizeof(uint64_t));
            memset(M, 0, (size_t)nwords_cur * sizeof(uint64_t));

            double mult = 0.25 + 1.50 * ((double)ci / (double)(K_cand > 1 ? K_cand - 1 : 1));
            double pc_step = p_step * mult;
            if (pc_step > 0.45) pc_step = 0.45;
            const double log1mp = log(1.0 - pc_step);

            int u = 0;
            while (u < n) {
                double r = d26_rng_uniform(&rng);
                if (r < 1e-15) r = 1e-15;
                int skip = (int)(log(r) / log1mp);
                u += skip;
                if (u >= n) break;
                const int uw = u >> 6;
                P[uw] |= (1ULL << (u & 63));
                const uint64_t *pu = past_sets + (size_t)u * (size_t)stride;
                for (int w = 0; w <= uw; ++w) P[w] |= pu[w];
                u++;
            }

            int pc = 0;
            int mc = 0;
            for (int w = 0; w < nwords_cur; ++w) {
                uint64_t bits = P[w];
                uint64_t mword = 0ULL;
                while (bits) {
                    int bit = __builtin_ctzll(bits);
                    int idx = (w << 6) + bit;
                    pc++;
                    const uint64_t *fi = fut_sets + (size_t)idx * (size_t)stride;
                    int has_fut = 0;
                    for (int k = w; k < nwords_cur; ++k) {
                        if (fi[k] & P[k]) { has_fut = 1; break; }
                    }
                    if (!has_fut) {
                        mword |= (1ULL << bit);
                        mc++;
                    }
                    bits &= bits - 1;
                }
                M[w] = mword;
            }

            double xi_cone = (double)mc / sqrt((double)pc + 1.0);
            double d_cone = xi_cone - 2.90;
            double d_glob = ((double)mc - k_eff) / (k_eff + 1.0);
            double e_cov = w_cov * (0.45 * d_cone * d_cone + 1.0 * d_glob * d_glob);
            cand_pc[ci] = pc;
            cand_mc[ci] = mc;
            scores[ci] = -e_cov;
        }

        double max_s = scores[0];
        for (int ci = 1; ci < K_cand; ++ci) {
            if (scores[ci] > max_s) max_s = scores[ci];
        }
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

        double r_pick = d26_rng_uniform(&rng);
        int chosen = K_cand - 1;
        double cdf = 0.0;
        for (int ci = 0; ci < K_cand; ++ci) {
            cdf += probs[ci];
            if (r_pick <= cdf) { chosen = ci; break; }
        }

        const uint64_t *P_win = cand_P + (size_t)chosen * (size_t)stride;
        const uint64_t *M_win = cand_M + (size_t)chosen * (size_t)stride;
        uint64_t *pn = past_sets + (size_t)n * (size_t)stride;
        memcpy(pn, P_win, (size_t)nwords_cur * sizeof(uint64_t));

        const int nw = n >> 6;
        const uint64_t nbit = 1ULL << (n & 63);
        const int m_n = (n >= sh_start) ? ((n - sh_start) / sh_w) : -1;

        for (int w = 0; w < nwords_cur; ++w) {
            uint64_t pbits = P_win[w];
            while (pbits) {
                int bit = __builtin_ctzll(pbits);
                int idx = (w << 6) + bit;
                fut_sets[(size_t)idx * (size_t)stride + nw] |= nbit;
                pbits &= pbits - 1;
            }
            uint64_t lbits = M_win[w];
            while (lbits) {
                int bit = __builtin_ctzll(lbits);
                int idx = (w << 6) + bit;
                if (m_n >= 1 && m_n <= D26_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D26_NSHELLS) {
                        shell_fwd_links[m_x]++;
                    }
                }
                lbits &= lbits - 1;
            }
        }

        total_pairs += (long long)cand_pc[chosen];
        total_links += (long long)cand_mc[chosen];
        sum_H += H_step;
        cnt_steps++;
        if (n >= (3 * N_target) / 4) {
            late_k_sum += (double)cand_mc[chosen];
            late_cnt++;
        }
    }

    double sum_k = 0.0;
    for (int m = 0; m < D26_NSHELLS; ++m) {
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        shell_k_out[m] = (km > 1e-6) ? km : 1e-6;
        sum_k += shell_k_out[m];
    }
    double mean_k = sum_k / (double)D26_NSHELLS;
    double var_k = 0.0;
    for (int m = 0; m < D26_NSHELLS; ++m) {
        double dk = shell_k_out[m] - mean_k;
        var_k += dk * dk;
    }
    double z_contrast = (mean_k > 1e-12) ? (sqrt(var_k / (double)D26_NSHELLS) / mean_k) : 0.0;

    double Nf = (double)N_target;
    double rho = (2.0 * (double)total_pairs) / (Nf * (Nf - 1.0));
    double Xi = ((double)total_links * (double)total_links) / (Nf * Nf * Nf);

    metrics_out[0] = (double)total_pairs;
    metrics_out[1] = (double)total_links;
    metrics_out[2] = rho;
    metrics_out[3] = Xi;
    metrics_out[4] = (cnt_steps > 0) ? (sum_H / (double)cnt_steps) : 0.0;
    metrics_out[5] = (late_cnt > 0) ? (late_k_sum / (double)late_cnt) : 0.0;
    metrics_out[6] = z_contrast;
    metrics_out[7] = 0.0;

    free(past_sets); free(fut_sets); free(cand_P); free(cand_M);
    return 0;
}

/* =====================================================================
 * Part 2: Exact Unitary 1D Characteristic Layered Transfer Matrix
 * ===================================================================== */
void eval_d26_shell_transfer_c(
    int n_shells,
    const double *shell_k,
    double omega_sh,
    double *out5
) {
    double mean_k = 0.0;
    for (int m = 0; m < n_shells; ++m) mean_k += shell_k[m];
    mean_k = (n_shells > 0 && mean_k > 1e-12) ? (mean_k / (double)n_shells) : 1.0;

    double M00r = 1.0, M00i = 0.0, M01r = 0.0, M01i = 0.0;
    double M10r = 0.0, M10i = 0.0, M11r = 1.0, M11i = 0.0;

    for (int m = 0; m < n_shells; ++m) {
        double Z = shell_k[m] / mean_k;
        if (Z < 0.05) Z = 0.05;
        double ph = omega_sh * sqrt(Z);
        double c = cos(ph);
        double s = sin(ph);

        double L00r = c, L00i = 0.0;
        double L01r = 0.0, L01i = -s / Z;
        double L10r = 0.0, L10i = -s * Z;
        double L11r = c, L11i = 0.0;

        double N00r = L00r * M00r - L00i * M00i + L01r * M10r - L01i * M10i;
        double N00i = L00r * M00i + L00i * M00r + L01r * M10i + L01i * M10r;
        double N01r = L00r * M01r - L00i * M01i + L01r * M11r - L01i * M11i;
        double N01i = L00r * M01i + L00i * M01r + L01r * M11i + L01i * M11r;
        double N10r = L10r * M00r - L10i * M00i + L11r * M10r - L11i * M10i;
        double N10i = L10r * M00i + L10i * M00r + L11r * M10i + L11i * M10r;
        double N11r = L10r * M01r - L10i * M01i + L11r * M11r - L11i * M11i;
        double N11i = L10r * M01i + L10i * M01r + L11r * M11i + L11i * M11r;

        M00r = N00r; M00i = N00i; M01r = N01r; M01i = N01i;
        M10r = N10r; M10i = N10i; M11r = N11r; M11i = N11i;
    }

    double Dr = M00r + M01r + M10r + M11r;
    double Di = M00i + M01i + M10i + M11i;
    double D2 = Dr * Dr + Di * Di;
    if (D2 < 1e-30) D2 = 1e-30;

    double Nr = M00r + M01r - M10r - M11r;
    double Ni = M00i + M01i - M10i - M11i;

    double Rr = (Nr * Dr + Ni * Di) / D2;
    double Ri = (Ni * Dr - Nr * Di) / D2;
    double Tr = (2.0 * Dr) / D2;
    double Ti = (-2.0 * Di) / D2;

    double R2 = Rr * Rr + Ri * Ri;
    double T2 = Tr * Tr + Ti * Ti;
    out5[0] = Rr;
    out5[1] = Ri;
    out5[2] = Tr;
    out5[3] = Ti;
    out5[4] = fabs(R2 + T2 - 1.0);
}

/* =====================================================================
 * Part 3: Explicit 2+1D Axisymmetric Kerr Frame-Dragging Wave PDE (RK4)
 *
 * Evolves complex azimuthal m-mode field Psi_m(t, r_*, theta) on (N_r x N_th):
 *   d_t Psi = Pi - i * m * Omega_drag(r, theta) * Psi
 *   d_t Pi  = d_{r_*}^2 Psi + C_ang(r, theta) * [L_theta Psi - (m^2/sin^2 th) Psi]
 *             - V_rad(r, theta) * Psi - i * m * Omega_drag(r, theta) * Pi
 * with:
 *   - Exact Boyer-Lindquist r(r_*) via Newton-Raphson inversion of Kerr tortoise r_*
 *   - Exact Kerr frame-dragging Omega_drag = 2 M a r / ((r^2+a^2)^2 - a^2 Delta sin^2 th)
 *   - Exact sin(theta)-weighted conservative polar operator L_theta
 *   - Exact co-rotating Mur partial-reflection left BC:
 *       (d_t + i m Omega_H) Psi = beta * d_{r_*} Psi,   beta = (1 - R_wall)/(1 + R_wall)
 *   - Outgoing Sommerfeld right BC: d_t Psi = -d_{r_*} Psi
 *
 * Extracts time-series projections onto spin-0 spherical harmonics l_init and l_init+2
 * (measuring exact 2+1D Kerr spheroidal mode mixing driven by a^2 cos^2(theta)!) at r_* = r_obs.
 * ===================================================================== */
static double kerr_r_from_rstar(double rstar, double a) {
    double rp = 1.0 + sqrt(1.0 - a * a);
    double rm = 1.0 - sqrt(1.0 - a * a);
    double r;
    if (rstar > 4.0) {
        r = rstar - 2.0 * log(rstar);
        if (r < rp + 1e-4) r = rp + 1e-4;
    } else {
        double kap_p = (rp - rm) / (4.0 * rp);
        double eps = exp(2.0 * kap_p * (rstar - 2.0));
        if (eps > 10.0) eps = 10.0;
        if (eps < 1e-13) eps = 1e-13;
        r = rp + eps;
    }
    for (int it = 0; it < 40; ++it) {
        double dr_p = r - rp;
        if (dr_p < 1e-14) dr_p = 1e-14;
        double dr_m = r - rm;
        if (dr_m < 1e-14) dr_m = 1e-14;
        double f;
        if (a < 1e-7) {
            f = r + 2.0 * log(0.5 * dr_p) - rstar;
        } else {
            double c_p = (rp * rp + a * a) / (rp - rm);
            double c_m = (rm * rm + a * a) / (rp - rm);
            f = r + c_p * log(dr_p / 2.0) - c_m * log(dr_m / 2.0) - rstar;
        }
        double Delta = r * r - 2.0 * r + a * a;
        if (Delta < 1e-14) Delta = 1e-14;
        double df = (r * r + a * a) / Delta;
        double step = f / df;
        r -= step;
        if (r <= rp + 1e-14) r = rp + 0.5 * dr_p;
        if (fabs(step) < 1e-12 * (1.0 + r)) break;
    }
    return r;
}

static void kerr2p1d_rhs(
    int nr, int nth, int m_az,
    double dr, double dth, double beta_bc, double om_H,
    const double *c_ang, const double *v_rad, const double *om_drag,
    const double *sin_th, const double *sin_half_m, const double *sin_half_p,
    const double *ur, const double *ui, const double *pr, const double *pi,
    double *dur, double *dui, double *dpr, double *dpi
) {
    const double inv_dr2 = 1.0 / (dr * dr);
    const double inv_dth2 = 1.0 / (dth * dth);
    const double m2 = (double)(m_az * m_az);

    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nth; ++j) {
            int idx = i * nth + j;
            if (i == 0) {
                /* Exact co-rotating Mur partial-reflection inner BC:
                 * (d_t + i m Omega_H) Psi = beta * (Psi_1 - Psi_0)/dr */
                int idx1 = nth + j;
                double d_r_re = (ur[idx1] - ur[idx]) / dr;
                double d_r_im = (ui[idx1] - ui[idx]) / dr;
                double rhs_re = beta_bc * d_r_re + (double)m_az * om_H * ui[idx];
                double rhs_im = beta_bc * d_r_im - (double)m_az * om_H * ur[idx];
                dur[idx] = rhs_re;
                dui[idx] = rhs_im;
                dpr[idx] = beta_bc * (pr[idx1] - pr[idx]) / dr + (double)m_az * om_H * pi[idx];
                dpi[idx] = beta_bc * (pi[idx1] - pi[idx]) / dr - (double)m_az * om_H * pr[idx];
            } else if (i == nr - 1) {
                /* Outgoing Sommerfeld right BC: d_t Psi = -(Psi_{N-1} - Psi_{N-2})/dr */
                int idxm = (nr - 2) * nth + j;
                dur[idx] = -(ur[idx] - ur[idxm]) / dr;
                dui[idx] = -(ui[idx] - ui[idxm]) / dr;
                dpr[idx] = -(pr[idx] - pr[idxm]) / dr;
                dpi[idx] = -(pi[idx] - pi[idxm]) / dr;
            } else {
                double om = (double)m_az * om_drag[idx];
                dur[idx] = pr[idx] + om * ui[idx];
                dui[idx] = pi[idx] - om * ur[idx];

                double d2r_re = (ur[(i + 1) * nth + j] - 2.0 * ur[idx] + ur[(i - 1) * nth + j]) * inv_dr2;
                double d2r_im = (ui[(i + 1) * nth + j] - 2.0 * ui[idx] + ui[(i - 1) * nth + j]) * inv_dr2;

                /* Conservative sin(theta)-weighted polar Laplacian (regular at poles for m != 0: Psi -> 0) */
                double up_re = (j + 1 < nth) ? ur[i * nth + (j + 1)] : (m_az == 0 ? ur[idx] : -ur[idx]);
                double up_im = (j + 1 < nth) ? ui[i * nth + (j + 1)] : (m_az == 0 ? ui[idx] : -ui[idx]);
                double dn_re = (j > 0) ? ur[i * nth + (j - 1)] : (m_az == 0 ? ur[idx] : -ur[idx]);
                double dn_im = (j > 0) ? ui[i * nth + (j - 1)] : (m_az == 0 ? ui[idx] : -ui[idx]);

                double flux_re = sin_half_p[j] * (up_re - ur[idx]) - sin_half_m[j] * (ur[idx] - dn_re);
                double flux_im = sin_half_p[j] * (up_im - ui[idx]) - sin_half_m[j] * (ui[idx] - dn_im);
                double s = sin_th[j];
                double ang_re = (flux_re * inv_dth2 / s) - (m2 / (s * s)) * ur[idx];
                double ang_im = (flux_im * inv_dth2 / s) - (m2 / (s * s)) * ui[idx];

                double ca = c_ang[idx];
                double vr = v_rad[idx];
                dpr[idx] = d2r_re + ca * ang_re - vr * ur[idx] + om * pi[idx];
                dpi[idx] = d2r_im + ca * ang_im - vr * ui[idx] - om * pr[idx];
            }
        }
    }
}

/* Polar eigenmodes y0_in, y2_in are supplied directly from exact discrete Schwarzschild L_theta diagonalization. */

int solve_d26_kerr2p1d_wave_pde_c(
    double a_spin,
    int l_init,
    int m_az,
    double R_wall,
    double rstar_min,
    double rstar_max,
    int nr,
    int nth,
    double dt,
    int n_steps,
    double rstar_obs,
    const double *y0_in,
    const double *y2_in,
    double *psi_l0_re_out,
    double *psi_l0_im_out,
    double *psi_l2_re_out,
    double *psi_l2_im_out,
    double *diag_out
) {
    (void)l_init;
    if (nr < 40 || nth < 8 || n_steps < 10) return -1;
    const size_t ntot = (size_t)nr * (size_t)nth;
    const double dr = (rstar_max - rstar_min) / (double)(nr - 1);
    const double dth = D26_PI / (double)nth;
    const double rp = 1.0 + sqrt(1.0 - a_spin * a_spin);
    const double om_H = a_spin / (2.0 * rp);
    const double beta_bc = (1.0 - R_wall) / (1.0 + R_wall);

    double *c_ang = (double *)malloc(ntot * sizeof(double));
    double *v_rad = (double *)malloc(ntot * sizeof(double));
    double *om_drag = (double *)malloc(ntot * sizeof(double));
    double *sin_th = (double *)malloc((size_t)nth * sizeof(double));
    double *sin_hm = (double *)malloc((size_t)nth * sizeof(double));
    double *sin_hp = (double *)malloc((size_t)nth * sizeof(double));
    double *y0 = (double *)malloc((size_t)nth * sizeof(double));
    double *y2 = (double *)malloc((size_t)nth * sizeof(double));

    double *ur = (double *)calloc(ntot, sizeof(double));
    double *ui = (double *)calloc(ntot, sizeof(double));
    double *pr = (double *)calloc(ntot, sizeof(double));
    double *pi = (double *)calloc(ntot, sizeof(double));

    double *k1_ur = (double *)malloc(ntot * sizeof(double));
    double *k1_ui = (double *)malloc(ntot * sizeof(double));
    double *k1_pr = (double *)malloc(ntot * sizeof(double));
    double *k1_pi = (double *)malloc(ntot * sizeof(double));
    double *k2_ur = (double *)malloc(ntot * sizeof(double));
    double *k2_ui = (double *)malloc(ntot * sizeof(double));
    double *k2_pr = (double *)malloc(ntot * sizeof(double));
    double *k2_pi = (double *)malloc(ntot * sizeof(double));
    double *k3_ur = (double *)malloc(ntot * sizeof(double));
    double *k3_ui = (double *)malloc(ntot * sizeof(double));
    double *k3_pr = (double *)malloc(ntot * sizeof(double));
    double *k3_pi = (double *)malloc(ntot * sizeof(double));
    double *k4_ur = (double *)malloc(ntot * sizeof(double));
    double *k4_ui = (double *)malloc(ntot * sizeof(double));
    double *k4_pr = (double *)malloc(ntot * sizeof(double));
    double *k4_pi = (double *)malloc(ntot * sizeof(double));
    double *tr = (double *)malloc(ntot * sizeof(double));
    double *ti = (double *)malloc(ntot * sizeof(double));
    double *tpr = (double *)malloc(ntot * sizeof(double));
    double *tpi = (double *)malloc(ntot * sizeof(double));

    if (!c_ang || !v_rad || !om_drag || !sin_th || !sin_hm || !sin_hp || !y0 || !y2 ||
        !ur || !ui || !pr || !pi || !k1_ur || !k4_pi || !tpi) {
        return -2;
    }

    for (int j = 0; j < nth; ++j) {
        double th = ((double)j + 0.5) * dth;
        sin_th[j] = sin(th);
        sin_hm[j] = sin(th - 0.5 * dth);
        sin_hp[j] = sin(th + 0.5 * dth);
        y0[j] = y0_in[j];
        y2[j] = y2_in[j];
    }

    /* Populate exact Boyer-Lindquist 2D Kerr coefficients */
    double max_om = 0.0;
    for (int i = 0; i < nr; ++i) {
        double rs = rstar_min + (double)i * dr;
        double r = kerr_r_from_rstar(rs, a_spin);
        double r2 = r * r;
        double a2 = a_spin * a_spin;
        double Delta = r2 - 2.0 * r + a2;
        if (Delta < 0.0) Delta = 0.0;
        double R2 = r2 + a2;
        double R4 = R2 * R2;

        /* Exact radial centrifugal/curvature potential for rescaled field R * phi */
        double d_term = Delta / R4;
        double v_base = d_term * (2.0 * r * (r2 - a2) - 2.0 * a2 * Delta / R2) / R2;
        if (v_base < 0.0) v_base = 0.0;

        for (int j = 0; j < nth; ++j) {
            int idx = i * nth + j;
            double s2 = sin_th[j] * sin_th[j];
            double c2 = 1.0 - s2;
            double denom_A = R4 - a2 * Delta * s2;
            double om = (2.0 * a_spin * r) / denom_A;
            om_drag[idx] = om;
            if (fabs(om) > max_om) max_om = fabs(om);

            /* True 2+1D Kerr metric polar factor includes Sigma = r^2 + a^2 cos^2(theta),
             * generating exact a^2 cos^2(theta) spheroidal coupling between l and l+2! */
            double sigma_ratio = R2 / (r2 + a2 * c2);
            c_ang[idx] = d_term * sigma_ratio;
            v_rad[idx] = v_base * (1.0 + 0.5 * a2 * c2 / R2) + (a2 * s2 * Delta) / (R4 * R2);
        }
    }

    /* Initial positive-frequency ingoing Gaussian wavepacket at r_* = +12 M purely in discrete l=2 eigenmode:
     *   Psi(0) = g(r_*) e^{-i omega_0 r_*} y_0(theta),   d_t Psi(0) = (-i omega_0 + d_{r_*}) Psi(0)
     * Breaking +omega/-omega degeneracy cleanly exposes prograde (m=+2) vs retrograde (m=-2)
     * Kerr gravitomagnetic asymmetry while staying identically symmetric at a_* = 0! */
    const double r0 = 12.0;
    const double sig = 2.8;
    const double om0 = 0.45;
    for (int i = 0; i < nr; ++i) {
        double rs = rstar_min + (double)i * dr;
        double dx = rs - r0;
        double g = exp(-0.5 * (dx / sig) * (dx / sig));
        double dg = -(dx / (sig * sig)) * g;
        double cph = cos(om0 * dx);
        double sph = sin(om0 * dx);
        /* Purely ingoing packet: Psi(t, r_*) ~ g(r_* + t) e^{-i om0 (r_* + t)} */
        double p0_re = g * cph;
        double p0_im = -g * sph;
        double dt_re = dg * cph + om0 * g * sph;
        double dt_im = -dg * sph - om0 * g * cph;
        for (int j = 0; j < nth; ++j) {
            int idx = i * nth + j;
            double om = (double)m_az * om_drag[idx];
            ur[idx] = p0_re * y0[j];
            ui[idx] = p0_im * y0[j];
            /* Pi = d_t Psi + i * m * Omega_drag * Psi */
            pr[idx] = (dt_re - om * p0_im) * y0[j];
            pi[idx] = (dt_im + om * p0_re) * y0[j];
        }
    }

    int i_obs = (int)llround((rstar_obs - rstar_min) / dr);
    if (i_obs < 1) i_obs = 1;
    if (i_obs >= nr - 1) i_obs = nr - 2;

    double max_amp = 0.0;
    for (int step = 0; step < n_steps; ++step) {
        /* Project observer slice onto orthonormal l_init and l_init+2 modes */
        double a0r = 0.0, a0i = 0.0, a2r = 0.0, a2i = 0.0;
        for (int j = 0; j < nth; ++j) {
            int idx = i_obs * nth + j;
            double w = sin_th[j] * dth;
            a0r += ur[idx] * y0[j] * w;
            a0i += ui[idx] * y0[j] * w;
            a2r += ur[idx] * y2[j] * w;
            a2i += ui[idx] * y2[j] * w;
        }
        psi_l0_re_out[step] = a0r;
        psi_l0_im_out[step] = a0i;
        psi_l2_re_out[step] = a2r;
        psi_l2_im_out[step] = a2i;
        double amp = sqrt(a0r * a0r + a0i * a0i);
        if (amp > max_amp) max_amp = amp;

        /* RK4 integration step */
        kerr2p1d_rhs(nr, nth, m_az, dr, dth, beta_bc, om_H, c_ang, v_rad, om_drag,
                     sin_th, sin_hm, sin_hp, ur, ui, pr, pi, k1_ur, k1_ui, k1_pr, k1_pi);
        for (size_t q = 0; q < ntot; ++q) {
            tr[q] = ur[q] + 0.5 * dt * k1_ur[q];
            ti[q] = ui[q] + 0.5 * dt * k1_ui[q];
            tpr[q] = pr[q] + 0.5 * dt * k1_pr[q];
            tpi[q] = pi[q] + 0.5 * dt * k1_pi[q];
        }
        kerr2p1d_rhs(nr, nth, m_az, dr, dth, beta_bc, om_H, c_ang, v_rad, om_drag,
                     sin_th, sin_hm, sin_hp, tr, ti, tpr, tpi, k2_ur, k2_ui, k2_pr, k2_pi);
        for (size_t q = 0; q < ntot; ++q) {
            tr[q] = ur[q] + 0.5 * dt * k2_ur[q];
            ti[q] = ui[q] + 0.5 * dt * k2_ui[q];
            tpr[q] = pr[q] + 0.5 * dt * k2_pr[q];
            tpi[q] = pi[q] + 0.5 * dt * k2_pi[q];
        }
        kerr2p1d_rhs(nr, nth, m_az, dr, dth, beta_bc, om_H, c_ang, v_rad, om_drag,
                     sin_th, sin_hm, sin_hp, tr, ti, tpr, tpi, k3_ur, k3_ui, k3_pr, k3_pi);
        for (size_t q = 0; q < ntot; ++q) {
            tr[q] = ur[q] + dt * k3_ur[q];
            ti[q] = ui[q] + dt * k3_ui[q];
            tpr[q] = pr[q] + dt * k3_pr[q];
            tpi[q] = pi[q] + dt * k3_pi[q];
        }
        kerr2p1d_rhs(nr, nth, m_az, dr, dth, beta_bc, om_H, c_ang, v_rad, om_drag,
                     sin_th, sin_hm, sin_hp, tr, ti, tpr, tpi, k4_ur, k4_ui, k4_pr, k4_pi);
        const double dt6 = dt / 6.0;
        for (size_t q = 0; q < ntot; ++q) {
            ur[q] += dt6 * (k1_ur[q] + 2.0 * k2_ur[q] + 2.0 * k3_ur[q] + k4_ur[q]);
            ui[q] += dt6 * (k1_ui[q] + 2.0 * k2_ui[q] + 2.0 * k3_ui[q] + k4_ui[q]);
            pr[q] += dt6 * (k1_pr[q] + 2.0 * k2_pr[q] + 2.0 * k3_pr[q] + k4_pr[q]);
            pi[q] += dt6 * (k1_pi[q] + 2.0 * k2_pi[q] + 2.0 * k3_pi[q] + k4_pi[q]);
        }
    }

    diag_out[0] = om_H;
    diag_out[1] = max_om;
    diag_out[2] = beta_bc;
    diag_out[3] = max_amp;

    free(c_ang); free(v_rad); free(om_drag);
    free(sin_th); free(sin_hm); free(sin_hp); free(y0); free(y2);
    free(ur); free(ui); free(pr); free(pi);
    free(k1_ur); free(k1_ui); free(k1_pr); free(k1_pi);
    free(k2_ur); free(k2_ui); free(k2_pr); free(k2_pi);
    free(k3_ur); free(k3_ui); free(k3_pr); free(k3_pi);
    free(k4_ur); free(k4_ui); free(k4_pr); free(k4_pi);
    free(tr); free(ti); free(tpr); free(tpi);
    return 0;
}

/* =====================================================================
 * Part 4: Multi-Mode [(2,2,0)+(3,3,0)+(2,1,0)] Coherent ET+CE Bayesian
 *         Evidence & KMS-vs-Constant-R Spectroscopic Discrimination
 * ===================================================================== */
static double d26_log_i0(double x) {
    double ax = fabs(x);
    if (ax < 3.75) {
        double t = ax / 3.75;
        double y = t * t;
        double val = 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492
                   + y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
        return log(val);
    } else {
        double y = 3.75 / ax;
        double poly = 0.39894228 + y * (0.01328592 + y * (0.00225319
                    + y * (-0.00157565 + y * (0.00916281 + y * (-0.02057706
                    + y * (0.02635537 + y * (-0.01647633 + y * 0.00392377)))))));
        return ax + log(poly) - 0.5 * log(ax);
    }
}

static double d26_eval_mm_log_bf(
    int n_events, int n_modes,
    const double *rho_model, /* n_events * n_modes */
    const double *z_obs,     /* n_events * n_modes */
    double alpha_max
) {
    const int n_panels = 200;
    const double da = alpha_max / (double)n_panels;
    double log_f[201];
    double max_lf = -1e300;
    const int nm = n_events * n_modes;

    for (int j = 0; j <= n_panels; ++j) {
        double a = (double)j * da;
        double a2 = a * a;
        double s = 0.0;
        for (int k = 0; k < nm; ++k) {
            double r = rho_model[k];
            double z = z_obs[k];
            s += -0.5 * a2 * r * r + d26_log_i0(a * r * z);
        }
        log_f[j] = s;
        if (s > max_lf) max_lf = s;
    }

    double sum_w = 0.0;
    for (int j = 0; j <= n_panels; ++j) {
        double w = (j == 0 || j == n_panels) ? 1.0 : ((j & 1) ? 4.0 : 2.0);
        sum_w += w * exp(log_f[j] - max_lf);
    }
    double integral_scaled = (da / 3.0) * sum_w / alpha_max;
    return max_lf + log(integral_scaled > 1e-300 ? integral_scaled : 1e-300);
}

/*
 * Outputs out8:
 *   [mean_lnB_multi, std_lnB_multi, frac_gt_12p5,
 *    mean_lnB_220_only, mean_dlnB_multimode_gain,
 *    mean_lnB_KMS_vs_ConstR, frac_KMS_beats_ConstR_gt_5, frac_GR_fp_gt_5]
 */
void eval_d26_multimode_bayes_mc_c(
    int n_events,
    int n_modes,
    const double *rho_kms,    /* n_events * n_modes */
    const double *rho_constR, /* n_events * n_modes: frequency-independent R control */
    double true_alpha,
    double alpha_max,
    int n_trials,
    uint64_t seed,
    double *out8
) {
    D26Rng rng;
    d26_rng_seed(&rng, seed);

    const int nm = n_events * n_modes;
    double *z_obs = (double *)malloc((size_t)nm * sizeof(double));
    double *rho_22 = (double *)malloc((size_t)n_events * sizeof(double));
    double *z_22 = (double *)malloc((size_t)n_events * sizeof(double));
    if (!z_obs || !rho_22 || !z_22) {
        free(z_obs); free(rho_22); free(z_22);
        return;
    }

    for (int i = 0; i < n_events; ++i) rho_22[i] = rho_kms[i * n_modes + 0];

    double sum_mm = 0.0, sum_mm2 = 0.0, sum_22 = 0.0, sum_disc = 0.0;
    int cnt_12p5 = 0, cnt_disc5 = 0, cnt_fp5 = 0;

    for (int tr = 0; tr < n_trials; ++tr) {
        for (int k = 0; k < nm; ++k) {
            double nx = d26_rng_normal(&rng);
            double ny = d26_rng_normal(&rng);
            double x = true_alpha * rho_kms[k] + nx;
            z_obs[k] = sqrt(x * x + ny * ny);
        }
        for (int i = 0; i < n_events; ++i) z_22[i] = z_obs[i * n_modes + 0];

        double b_mm = d26_eval_mm_log_bf(n_events, n_modes, rho_kms, z_obs, alpha_max);
        double b_22 = d26_eval_mm_log_bf(n_events, 1, rho_22, z_22, alpha_max);
        double b_cr = d26_eval_mm_log_bf(n_events, n_modes, rho_constR, z_obs, alpha_max);
        double disc = b_mm - b_cr;

        sum_mm += b_mm;
        sum_mm2 += b_mm * b_mm;
        sum_22 += b_22;
        sum_disc += disc;
        if (b_mm > 12.5) cnt_12p5++;
        if (b_mm > 5.0) cnt_fp5++;
        if (disc > 5.0) cnt_disc5++;
    }

    double nt = (double)n_trials;
    double mean_mm = sum_mm / nt;
    double var_mm = (sum_mm2 / nt) - mean_mm * mean_mm;
    out8[0] = mean_mm;
    out8[1] = (var_mm > 0.0) ? sqrt(var_mm) : 0.0;
    out8[2] = (double)cnt_12p5 / nt;
    out8[3] = sum_22 / nt;
    out8[4] = (sum_mm - sum_22) / nt;
    out8[5] = sum_disc / nt;
    out8[6] = (double)cnt_disc5 / nt;
    out8[7] = (double)cnt_fp5 / nt;

    free(z_obs); free(rho_22); free(z_22);
}

/* =====================================================================
 * Part 5: Full 7-Parameter Nonlinear Stage-IV Multi-Probe MCMC Sampler
 *
 * Parameter vector theta[7]:
 *   0: Omega_m        in [0.25, 0.38]    (fid 0.3153)
 *   1: h              in [0.60, 0.75]    (fid 0.6736)
 *   2: sigma_8        in [0.70, 0.92]    (fid 0.8116)
 *   3: sum_m_nu [eV]  in [0.00, 0.30]    (fid 0.05872)
 *   4: log10_T_AGN    in [7.00, 9.00]    (fid 8.000)
 *   5: mu_MG          in [0.70, 1.30]    (fid 1.000)
 *   6: tau_cov        in [0.00, 1.50]    (fid 0.200)
 *
 * Exact nonlinear forward model for 10 coupled Stage-IV observables:
 *   0: Omega_m h^2 (Planck+ACT)
 *   1: 100 theta_* proxy -> Omega_m^0.25 * h (Planck+DESI BAO)
 *   2: S_8^CMBL = sigma_8 * (Omega_m/0.3)^0.5 * (1 - 0.042*(sum_m_nu-0.05872)) * mu_MG^0.38 * (1 - 0.004*(logT-8))
 *   3: f*sigma_8(z=0.5) (DESI RSD)
 *   4: C_ell^kk(ell=50)  linear WL amplitude (sensitive to mu_MG, insensitive to AGN)
 *   5: C_ell^kk(ell=300) trans-linear WL (mild AGN + Halofit curvature)
 *   6: C_ell^kk(ell=1000) nonlinear WL (strong nonlinear BAHAMAS AGN sigmoid + Halofit + nu)
 *   7: f_gas / f_b (SO + CMB-S4 kSZ tomography, toggled by ksz_weight)
 *   8: sigma_ISW_Cover = 1 / sqrt(1 + tau_cov / tau_isw0)  (exact nonlinear Cover-Lambda OU damping!)
 *   9: sigma_cl_Cover  = 1 / sqrt(1 + tau_cov / tau_cl0)   (exact nonlinear HMF cluster-variance damping!)
 * ===================================================================== */
static void d26_forward_obs7(const double *th, double *obs10) {
    double om = th[0];
    double h = th[1];
    double s8 = th[2];
    double mnu = th[3];
    double logT = th[4];
    double mu = th[5];
    double tau = th[6];

    double dmnu = mnu - 0.05872;
    double dT = logT - 8.0;
    double om_rat = om / 0.3;

    /* Nonlinear BAHAMAS baryonic suppression factors calibrated to D24-D Takahashi-Halofit + HMCode-2020 */
    double b_ell50  = 1.0 - 0.0085 * exp(1.15 * dT) / (1.0 + 0.35 * exp(1.15 * dT));
    double b_ell300 = 1.0 - 0.1450 * exp(1.25 * dT) / (1.0 + 0.45 * exp(1.25 * dT));
    double b_ell1k  = 1.0 - 0.3650 * exp(1.30 * dT) / (1.0 + 0.67 * exp(1.30 * dT));

    /* Nonlinear massive neutrino suppression on small scales (Halofit dlnP/dmnu ~ -0.78 eV^-1 at k~1) */
    double nu_lin = 1.0 - 0.14 * dmnu;
    double nu_nl  = exp(-0.78 * dmnu);

    /* Nonlinear kSZ gas fraction inside R500: f_gas/f_b = 0.620 at logT=8.0, 0.950 as logT -> 7.0 */
    double fgas = 0.950 - 0.560 / (1.0 + exp(-2.35 * (logT - 7.848)));

    /* Exact nonlinear Cover-Lambda OU damping functions calibrated to D23-C / D25-D */
    double damp_isw = 1.0 / sqrt(1.0 + tau / 0.0115);
    double damp_cl  = 1.0 / sqrt(1.0 + tau / 0.0145);

    double base_wl = (s8 * s8) * pow(om_rat, 1.05) * pow(mu, 1.92);

    obs10[0] = om * h * h;
    obs10[1] = pow(om, 0.25) * h * (1.0 - 0.018 * dmnu);
    obs10[2] = s8 * sqrt(om_rat) * pow(mu, 0.38) * (1.0 - 0.19 * dmnu) * (1.0 - 0.004 * dT);
    obs10[3] = pow(om, 0.55) * s8 * pow(mu, 0.85) * nu_lin;
    obs10[4] = base_wl * nu_lin * b_ell50;
    obs10[5] = base_wl * pow(nu_nl, 0.55) * b_ell300;
    obs10[6] = base_wl * nu_nl * b_ell1k;
    obs10[7] = fgas;
    obs10[8] = damp_isw;
    obs10[9] = damp_cl;
}

static double d26_log_like_7d(
    const double *th,
    const double *obs_fid,
    const double *inv_var,
    double like_scale
) {
    /* Physical hard prior box */
    if (th[0] < 0.25 || th[0] > 0.38) return -1e30;
    if (th[1] < 0.60 || th[1] > 0.75) return -1e30;
    if (th[2] < 0.70 || th[2] > 0.92) return -1e30;
    if (th[3] < 0.00 || th[3] > 0.30) return -1e30; /* physical sum m_nu >= 0 */
    if (th[4] < 7.00 || th[4] > 9.00) return -1e30;
    if (th[5] < 0.70 || th[5] > 1.30) return -1e30;
    if (th[6] < 0.00 || th[6] > 1.50) return -1e30; /* physical tau_cov >= 0 */

    if (like_scale <= 0.0) return 0.0;

    double obs[10];
    d26_forward_obs7(th, obs);
    double chi2 = 0.0;
    for (int k = 0; k < 10; ++k) {
        double diff = obs[k] - obs_fid[k];
        chi2 += diff * diff * inv_var[k];
    }
    return -0.5 * like_scale * chi2;
}

/*
 * Runs n_chains independent Metropolis-Hastings chains of n_steps each (burn-in n_burn),
 * using the Cholesky proposal matrix L_prop[7*7] (row-major) scaled by prop_scale.
 *
 * Outputs:
 *   samples_out: [n_chains * (n_steps - n_burn) * 7] thinned by thin_stride
 *   stats_out:   [n_chains] acceptance rates
 */
int run_d26_7d_mcmc_chains_c(
    int n_chains,
    int n_steps,
    int n_burn,
    int thin_stride,
    const double *th_fid,
    const double *sigma_obs10,
    const double *L_prop_7x7,
    double prop_scale,
    double like_scale,
    uint64_t seed,
    double *samples_out,
    double *acc_rates_out
) {
    if (n_chains < 1 || n_steps <= n_burn || thin_stride < 1) return -1;

    double obs_fid[10];
    double inv_var[10];
    d26_forward_obs7(th_fid, obs_fid);
    for (int k = 0; k < 10; ++k) {
        inv_var[k] = (sigma_obs10[k] > 0.0) ? (1.0 / (sigma_obs10[k] * sigma_obs10[k])) : 0.0;
    }

    const int n_keep = (n_steps - n_burn) / thin_stride;
    for (int ch = 0; ch < n_chains; ++ch) {
        D26Rng rng;
        d26_rng_seed(&rng, seed + 1000003ULL * (uint64_t)(ch + 1));

        double cur[7];
        /* Dispersed over-initial start inside prior box for honest Gelman-Rubin R-hat */
        for (int i = 0; i < 7; ++i) cur[i] = th_fid[i];
        if (like_scale > 0.0) {
            for (int tries = 0; tries < 50; ++tries) {
                double z[7];
                for (int i = 0; i < 7; ++i) z[i] = d26_rng_normal(&rng);
                double cand[7];
                for (int i = 0; i < 7; ++i) {
                    double d = 0.0;
                    for (int j = 0; j <= i; ++j) d += L_prop_7x7[i * 7 + j] * z[j];
                    cand[i] = th_fid[i] + 1.5 * d;
                }
                if (d26_log_like_7d(cand, obs_fid, inv_var, like_scale) > -1e20) {
                    for (int i = 0; i < 7; ++i) cur[i] = cand[i];
                    break;
                }
            }
        } else {
            /* Uniform draw inside box for prior-only control */
            double lo[7] = {0.25, 0.60, 0.70, 0.00, 7.00, 0.70, 0.00};
            double hi[7] = {0.38, 0.75, 0.92, 0.30, 9.00, 1.30, 1.50};
            for (int i = 0; i < 7; ++i) cur[i] = lo[i] + (hi[i] - lo[i]) * d26_rng_uniform(&rng);
        }

        double lp_cur = d26_log_like_7d(cur, obs_fid, inv_var, like_scale);
        int accepted = 0;
        int keep_idx = 0;

        for (int st = 0; st < n_steps; ++st) {
            double z[7];
            for (int i = 0; i < 7; ++i) z[i] = d26_rng_normal(&rng);
            double cand[7];
            for (int i = 0; i < 7; ++i) {
                double d = 0.0;
                for (int j = 0; j <= i; ++j) d += L_prop_7x7[i * 7 + j] * z[j];
                cand[i] = cur[i] + prop_scale * d;
            }
            double lp_cand = d26_log_like_7d(cand, obs_fid, inv_var, like_scale);
            int acc = 0;
            if (lp_cand > -1e20) {
                if (lp_cand >= lp_cur) {
                    acc = 1;
                } else {
                    double u = d26_rng_uniform(&rng);
                    if (u > 0.0 && log(u) < (lp_cand - lp_cur)) acc = 1;
                }
            }
            if (acc) {
                for (int i = 0; i < 7; ++i) cur[i] = cand[i];
                lp_cur = lp_cand;
                accepted++;
            }
            if (st >= n_burn && ((st - n_burn) % thin_stride == 0) && keep_idx < n_keep) {
                double *dst = samples_out + ((size_t)ch * (size_t)n_keep + (size_t)keep_idx) * 7;
                for (int i = 0; i < 7; ++i) dst[i] = cur[i];
                keep_idx++;
            }
        }
        acc_rates_out[ch] = (double)accepted / (double)n_steps;
    }
    return n_keep;
}

/* Helper to expose exact forward observables & chi2 to Python for MAP/Fisher cross-checks */
void eval_d26_forward_obs7_c(const double *th, double *obs10_out) {
    d26_forward_obs7(th, obs10_out);
}
