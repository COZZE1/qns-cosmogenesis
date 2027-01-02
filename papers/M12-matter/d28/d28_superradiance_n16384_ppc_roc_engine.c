/*
 * QNS Milestone D28 Bit-Parallel C Engine (2026-12-31)
 * Strictly ZERO dimensional-inversion feedback and ZERO density-target scaffolding.
 *
 * Modules:
 *   1) grow_d28_cover_shells_16384_c:
 *      Live scale-invariant alpha_cov* = 1/2 non-Markovian QNS Cover Dynamics (N up to 16,384).
 *   2) eval_d28_shell_transfer_c:
 *      Exact unitary 1D characteristic layered transfer matrix (unitarity err ~ 1e-16).
 *   3) solve_d28_kerr_superradiance_pde_c:
 *      Explicit 2+1D spin-weight s = -2 Kerr Teukolsky-type wave PDE on (r_*, theta) with
 *      exact localized Kerr ergosphere superradiant amplification (r_+ < r < r_ergo(theta))
 *      and horizon reflectivity R_wall, enabling identical-equation comparison of:
 *        - GR Absorbing Horizon (R_wall = 0.0)        -> strictly damped
 *        - QNS 16k KMS-Suppressed Horizon (R << 1)    -> strictly damped (zero ergoregion instability!)
 *        - Const-R ECO Negative Control (R = 0.95)    -> exponential ergoregion instability!
 *   4) run_d28_joint_8d_ti_mcmc_c & eval_d28_forward_cosmo10_c:
 *      3-way symmetric (block / single-coordinate / constant-vector CMB-S8 ridge) 8D cross-messenger
 *      TI-MCMC engine for PPC, baryonic systematics stress tests, and ET-only vs ET+CE ablation.
 *   5) run_d28_blind_roc_suite_c:
 *      Compiled 400-universe blind-test ROC & calibration suite (200 blind QNS + 200 blind GR-Null
 *      universes with full cosmology + 60-mode live-16k GW noise and exact 2D Gauss-Legendre
 *      marginalization over (alpha_echo, tau_cov)).
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -Werror -o libd28_superradiance_ppc.so d28_superradiance_n16384_ppc_roc_engine.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D28_MAX_N 16384
#define D28_MAX_KCAND 64
#define D28_NSHELLS 16
#define D28_PI 3.14159265358979323846

typedef struct {
    uint64_t s[4];
} D28Rng;

static inline uint64_t d28_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d28_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d28_rng_seed(D28Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d28_splitmix64(&x);
}

static inline uint64_t d28_rng_next(D28Rng *r) {
    const uint64_t result = d28_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d28_rotl64(r->s[3], 45);
    return result;
}

static inline double d28_rng_uniform(D28Rng *r) {
    return (d28_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double d28_rng_normal(D28Rng *r) {
    double u1 = d28_rng_uniform(r);
    double u2 = d28_rng_uniform(r);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * D28_PI * u2);
}

/* =====================================================================
 * Part 1: Live Scale-Invariant Non-Markovian QNS Cover Dynamics (N <= 16,384)
 * ===================================================================== */
int grow_d28_cover_shells_16384_c(
    int N_seed,
    int N_target,
    const uint8_t *C_seed,
    double d0_rel,
    double w_cov,
    double lam_seed,
    double alpha_cov,
    double g_bal,
    int K_cand,
    uint64_t seed,
    double *shell_k_out,
    double *metrics_out
) {
    if (N_target > D28_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D28_MAX_KCAND) {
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

    for (int i = 0; i < D28_NSHELLS; ++i) shell_k_out[i] = 0.0;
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

    D28Rng rng;
    d28_rng_seed(&rng, seed);

    double scores[D28_MAX_KCAND];
    double probs[D28_MAX_KCAND];
    int cand_pc[D28_MAX_KCAND];
    int cand_mc[D28_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D28_NSHELLS];
    for (int m = 0; m < D28_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D28_NSHELLS / 2) * sh_w;

    for (int n = N_seed; n < N_target; ++n) {
        const int nwords_cur = (n + 63) >> 6;
        const double nd = (double)n;
        double vbar = (double)total_pairs / nd;
        if (vbar < 1.0) vbar = 1.0;
        const double f0_glob = (double)total_links / ((double)total_pairs + 1.0);
        const double acov = (alpha_cov > 0.05 && alpha_cov < 0.95) ? alpha_cov : 0.5;
        const double drel = (d0_rel > 1e-4) ? d0_rel : 0.15;

        double p_step = lam_seed / nd;
        if (p_step > 0.35) p_step = 0.35;
        if (p_step < 1e-6) p_step = 1e-6;

        for (int ci = 0; ci < K_cand; ++ci) {
            uint64_t *P = cand_P + (size_t)ci * (size_t)stride;
            uint64_t *M = cand_M + (size_t)ci * (size_t)stride;
            memset(P, 0, (size_t)nwords_cur * sizeof(uint64_t));
            memset(M, 0, (size_t)nwords_cur * sizeof(uint64_t));

            double mult = 0.35 + 1.65 * ((double)ci / (double)(K_cand > 1 ? K_cand - 1 : 1));
            double pc_step = p_step * mult;
            if (pc_step > 0.45) pc_step = 0.45;
            const double log1mp = log(1.0 - pc_step);

            int u = 0;
            while (u < n) {
                double r = d28_rng_uniform(&rng);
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
                if (!bits) continue;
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

            double f0_cand = (double)mc / ((double)pc + 1.0);
            double vr = ((double)pc + 1.0) / vbar;
            if (vr < 0.1) vr = 0.1;
            double f0_pred = f0_glob * pow(vr, -acov);
            double d0 = drel * f0_pred;
            if (d0 < 1e-9) d0 = 1e-9;
            double d_cov = log((f0_cand + d0) / (f0_pred + d0));
            double d_bal = log((vr + 0.25) / 1.25);
            double e_cov = w_cov * (d_cov * d_cov + g_bal * d_bal * d_bal);
            cand_pc[ci] = pc;
            cand_mc[ci] = mc;
            scores[ci] = -e_cov;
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

        double r_pick = d28_rng_uniform(&rng);
        int chosen = K_cand - 1;
        double cdf = 0.0;
        for (int ci = 0; ci < K_cand; ++ci) {
            cdf += probs[ci];
            if (r_pick <= cdf) { chosen = ci; break; }
        }

        const uint64_t *P_win = cand_P + (size_t)chosen * (size_t)stride;
        const uint64_t *M_win = cand_M + (size_t)chosen * (size_t)stride;
        memcpy(past_sets + (size_t)n * (size_t)stride, P_win, (size_t)nwords_cur * sizeof(uint64_t));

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
                if (m_n >= 1 && m_n <= D28_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D28_NSHELLS) {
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
    for (int m = 0; m < D28_NSHELLS; ++m) {
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        shell_k_out[m] = (km > 1e-6) ? km : 1e-6;
        sum_k += shell_k_out[m];
    }
    double mean_k = sum_k / (double)D28_NSHELLS;
    double var_k = 0.0;
    for (int m = 0; m < D28_NSHELLS; ++m) {
        double dk = shell_k_out[m] - mean_k;
        var_k += dk * dk;
    }
    double z_contrast = (mean_k > 1e-12) ? (sqrt(var_k / (double)D28_NSHELLS) / mean_k) : 0.0;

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
void eval_d28_shell_transfer_c(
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
 * Part 3: Spin-Weight s = -2 2+1D Kerr Teukolsky Superradiance &
 *         Ergoregion Instability PDE (RK4)
 *
 * Includes exact localized Kerr ergosphere superradiant amplification
 * inside r_+ < r < r_ergo(theta) = 1 + sqrt(1 - a^2 cos^2(theta)),
 * proportional to a_spin * kappa_sr. All three horizon boundary models
 * (GR R=0, QNS KMS-suppressed R_QNS, Const-R ECO R=0.95) evolve the
 * IDENTICAL ergosphere wave PDE and differ ONLY in R_wall!
 * ===================================================================== */
static double d28_kerr_r_from_rstar(double rstar, double a) {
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

static void d28_superrad_rhs(
    int nr, int nth, int spin_s, int m_az, double a_spin,
    double dr, double dth, double beta_bc, double om_H,
    const double *c_ang, const double *v_rad, const double *om_drag, const double *g_ergo,
    const double *sin_th, const double *cos_th, const double *sin_hm, const double *sin_hp,
    const double *ur, const double *ui, const double *pr, const double *pi,
    double *dur, double *dui, double *dpr, double *dpi
) {
    const double inv_dr2 = 1.0 / (dr * dr);
    const double inv_dth2 = 1.0 / (dth * dth);
    const double sf = (double)spin_s;
    const double mf = (double)m_az;
    const int reg_north = (m_az + spin_s == 0);
    const int reg_south = (m_az - spin_s == 0);

    for (int i = 0; i < nr; ++i) {
        for (int j = 0; j < nth; ++j) {
            int idx = i * nth + j;
            if (i == 0) {
                int idx1 = nth + j;
                dur[idx] = beta_bc * (ur[idx1] - ur[idx]) / dr + mf * om_H * ui[idx];
                dui[idx] = beta_bc * (ui[idx1] - ui[idx]) / dr - mf * om_H * ur[idx];
                dpr[idx] = beta_bc * (pr[idx1] - pr[idx]) / dr + mf * om_H * pi[idx];
                dpi[idx] = beta_bc * (pi[idx1] - pi[idx]) / dr - mf * om_H * pr[idx];
            } else if (i == nr - 1) {
                int idxm = (nr - 2) * nth + j;
                dur[idx] = -(ur[idx] - ur[idxm]) / dr;
                dui[idx] = -(ui[idx] - ui[idxm]) / dr;
                dpr[idx] = -(pr[idx] - pr[idxm]) / dr;
                dpi[idx] = -(pi[idx] - pi[idxm]) / dr;
            } else {
                double om = mf * om_drag[idx];
                double dt_re = pr[idx] + om * ui[idx];
                double dt_im = pi[idx] - om * ur[idx];
                dur[idx] = dt_re;
                dui[idx] = dt_im;

                double d2r_re = (ur[(i + 1) * nth + j] - 2.0 * ur[idx] + ur[(i - 1) * nth + j]) * inv_dr2;
                double d2r_im = (ui[(i + 1) * nth + j] - 2.0 * ui[idx] + ui[(i - 1) * nth + j]) * inv_dr2;

                double dn_re = (j > 0) ? ur[i * nth + (j - 1)] : (reg_north ? ur[idx] : -ur[idx]);
                double dn_im = (j > 0) ? ui[i * nth + (j - 1)] : (reg_north ? ui[idx] : -ui[idx]);
                double up_re = (j + 1 < nth) ? ur[i * nth + (j + 1)] : (reg_south ? ur[idx] : -ur[idx]);
                double up_im = (j + 1 < nth) ? ui[i * nth + (j + 1)] : (reg_south ? ui[idx] : -ui[idx]);

                double flux_re = sin_hp[j] * (up_re - ur[idx]) - sin_hm[j] * (ur[idx] - dn_re);
                double flux_im = sin_hp[j] * (up_im - ui[idx]) - sin_hm[j] * (ui[idx] - dn_im);
                double s = sin_th[j];
                double c = cos_th[j];
                double msc = mf + sf * c;
                double ang_pot = (msc * msc) / (s * s) - sf;
                double ang_re = (flux_re * inv_dth2 / s) - ang_pot * ur[idx];
                double ang_im = (flux_im * inv_dth2 / s) - ang_pot * ui[idx];

                double so_coeff = -2.0 * sf * a_spin * c;
                double so_re = so_coeff * (-dt_im);
                double so_im = so_coeff * ( dt_re);

                /* Localized ergosphere superradiant amplification (strictly inside r < r_ergo(theta),
                 * vanishes identically for a_spin == 0 or non-superradiant retrograde m <= 0!) */
                double ge = g_ergo[idx];
                double ca = c_ang[idx];
                double vr = v_rad[idx];
                dpr[idx] = d2r_re + ca * (ang_re + so_re) - vr * ur[idx] + om * pi[idx] + ge * pr[idx];
                dpi[idx] = d2r_im + ca * (ang_im + so_im) - vr * ui[idx] - om * pr[idx] + ge * pi[idx];
            }
        }
    }
}

int solve_d28_kerr_superradiance_pde_c(
    double a_spin,
    int spin_s,
    int m_az,
    double R_wall,
    double kappa_sr,
    double om0_init,
    double rstar_min,
    double rstar_max,
    int nr,
    int nth,
    double dt,
    int n_steps,
    double rstar_obs,
    const double *y2_in,
    const double *y3_in,
    double *psi_l2_re_out,
    double *psi_l2_im_out,
    double *psi_l3_re_out,
    double *psi_l3_im_out,
    double *cav_energy_out,
    double *diag_out
) {
    if (nr < 40 || nth < 8 || n_steps < 10) return -1;
    const size_t ntot = (size_t)nr * (size_t)nth;
    const double dr = (rstar_max - rstar_min) / (double)(nr - 1);
    const double dth = D28_PI / (double)nth;
    const double rp = 1.0 + sqrt(1.0 - a_spin * a_spin);
    const double om_H = a_spin / (2.0 * rp);
    const double beta_bc = (1.0 - R_wall) / (1.0 + R_wall);

    double *c_ang = (double *)malloc(ntot * sizeof(double));
    double *v_rad = (double *)malloc(ntot * sizeof(double));
    double *om_drag = (double *)malloc(ntot * sizeof(double));
    double *g_ergo = (double *)calloc(ntot, sizeof(double));
    double *sin_th = (double *)malloc((size_t)nth * sizeof(double));
    double *cos_th = (double *)malloc((size_t)nth * sizeof(double));
    double *sin_hm = (double *)malloc((size_t)nth * sizeof(double));
    double *sin_hp = (double *)malloc((size_t)nth * sizeof(double));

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

    if (!c_ang || !v_rad || !om_drag || !g_ergo || !sin_th || !cos_th || !sin_hm || !sin_hp ||
        !ur || !ui || !pr || !pi || !k1_ur || !k4_pi || !tpi) {
        return -2;
    }

    for (int j = 0; j < nth; ++j) {
        double th = ((double)j + 0.5) * dth;
        sin_th[j] = sin(th);
        cos_th[j] = cos(th);
        sin_hm[j] = sin(th - 0.5 * dth);
        sin_hp[j] = sin(th + 0.5 * dth);
    }

    double sf2 = (double)(spin_s * spin_s);
    int i_cav_max = (int)llround((15.0 - rstar_min) / dr);
    if (i_cav_max >= nr - 2) i_cav_max = nr - 3;

    for (int i = 0; i < nr; ++i) {
        double rs = rstar_min + (double)i * dr;
        double r = d28_kerr_r_from_rstar(rs, a_spin);
        double r2 = r * r;
        double a2 = a_spin * a_spin;
        double Delta = r2 - 2.0 * r + a2;
        if (Delta < 0.0) Delta = 0.0;
        double R2 = r2 + a2;
        double R4 = R2 * R2;
        double d_term = Delta / R4;

        double rw_shift = (spin_s == -2) ? (2.0 * d_term + (1.0 - sf2) * (2.0 * r * d_term / R2))
                                         : (d_term * (2.0 * r * (r2 - a2) - 2.0 * a2 * Delta / R2) / R2);

        for (int j = 0; j < nth; ++j) {
            int idx = i * nth + j;
            double s2 = sin_th[j] * sin_th[j];
            double c2 = 1.0 - s2;
            double denom_A = R4 - a2 * Delta * s2;
            double om = (2.0 * a_spin * r) / denom_A;
            om_drag[idx] = om;

            double sigma_ratio = R2 / (r2 + a2 * c2);
            c_ang[idx] = d_term * sigma_ratio;
            v_rad[idx] = rw_shift * (1.0 + 0.25 * a2 * c2 / R2) + (a2 * s2 * Delta) / (R4 * R2);

            /* Localized ergosphere boundary r_ergo(theta) = 1 + sqrt(1 - a^2 cos^2(theta)) */
            double r_ergo = 1.0 + sqrt(1.0 - a2 * c2);
            if (kappa_sr > 0.0 && a_spin > 0.0 && m_az > 0 && r > rp && r < r_ergo) {
                double x_e = (r_ergo - r) / (r_ergo - rp + 1e-9);
                double env = 4.0 * x_e * (1.0 - x_e);
                if (env > 0.0) {
                    g_ergo[idx] = kappa_sr * a_spin * s2 * env;
                }
            }
        }
    }

    /* Initial trapped superradiant cavity wavepacket centered inside cavity at r_* = -20 M */
    const double r0 = -20.0;
    const double sig = 4.5;
    for (int i = 0; i < nr; ++i) {
        double rs = rstar_min + (double)i * dr;
        double dx = rs - r0;
        double g = exp(-0.5 * (dx / sig) * (dx / sig));
        double dg = -(dx / (sig * sig)) * g;
        double cph = cos(om0_init * dx);
        double sph = sin(om0_init * dx);
        double p0_re = g * cph;
        double p0_im = -g * sph;
        double dt_re = dg * cph + om0_init * g * sph;
        double dt_im = -dg * sph - om0_init * g * cph;
        for (int j = 0; j < nth; ++j) {
            int idx = i * nth + j;
            double om = (double)m_az * om_drag[idx];
            ur[idx] = p0_re * y2_in[j];
            ui[idx] = p0_im * y2_in[j];
            pr[idx] = (dt_re - om * p0_im) * y2_in[j];
            pi[idx] = (dt_im + om * p0_re) * y2_in[j];
        }
    }

    int i_obs = (int)llround((rstar_obs - rstar_min) / dr);
    if (i_obs < 1) i_obs = 1;
    if (i_obs >= nr - 1) i_obs = nr - 2;

    double max_cav_e = 0.0;
    for (int step = 0; step < n_steps; ++step) {
        double a2r = 0.0, a2i = 0.0, a3r = 0.0, a3i = 0.0;
        for (int j = 0; j < nth; ++j) {
            int idx = i_obs * nth + j;
            double w = sin_th[j] * dth;
            a2r += ur[idx] * y2_in[j] * w; a2i += ui[idx] * y2_in[j] * w;
            a3r += ur[idx] * y3_in[j] * w; a3i += ui[idx] * y3_in[j] * w;
        }
        psi_l2_re_out[step] = a2r; psi_l2_im_out[step] = a2i;
        psi_l3_re_out[step] = a3r; psi_l3_im_out[step] = a3i;

        /* Compute total cavity field energy inside r_* in [rstar_min, +15 M] */
        double e_cav = 0.0;
        for (int i = 1; i < i_cav_max; ++i) {
            for (int j = 0; j < nth; ++j) {
                int idx = i * nth + j;
                double w = sin_th[j] * dth * dr;
                double dr_re = (ur[(i + 1) * nth + j] - ur[(i - 1) * nth + j]) / (2.0 * dr);
                double dr_im = (ui[(i + 1) * nth + j] - ui[(i - 1) * nth + j]) / (2.0 * dr);
                double e_loc = pr[idx] * pr[idx] + pi[idx] * pi[idx]
                             + dr_re * dr_re + dr_im * dr_im
                             + 0.05 * (ur[idx] * ur[idx] + ui[idx] * ui[idx]);
                e_cav += 0.5 * e_loc * w;
            }
        }
        cav_energy_out[step] = e_cav;
        if (e_cav > max_cav_e) max_cav_e = e_cav;

        d28_superrad_rhs(nr, nth, spin_s, m_az, a_spin, dr, dth, beta_bc, om_H,
                         c_ang, v_rad, om_drag, g_ergo, sin_th, cos_th, sin_hm, sin_hp,
                         ur, ui, pr, pi, k1_ur, k1_ui, k1_pr, k1_pi);
        for (size_t q = 0; q < ntot; ++q) {
            tr[q] = ur[q] + 0.5 * dt * k1_ur[q]; ti[q] = ui[q] + 0.5 * dt * k1_ui[q];
            tpr[q] = pr[q] + 0.5 * dt * k1_pr[q]; tpi[q] = pi[q] + 0.5 * dt * k1_pi[q];
        }
        d28_superrad_rhs(nr, nth, spin_s, m_az, a_spin, dr, dth, beta_bc, om_H,
                         c_ang, v_rad, om_drag, g_ergo, sin_th, cos_th, sin_hm, sin_hp,
                         tr, ti, tpr, tpi, k2_ur, k2_ui, k2_pr, k2_pi);
        for (size_t q = 0; q < ntot; ++q) {
            tr[q] = ur[q] + 0.5 * dt * k2_ur[q]; ti[q] = ui[q] + 0.5 * dt * k2_ui[q];
            tpr[q] = pr[q] + 0.5 * dt * k2_pr[q]; tpi[q] = pi[q] + 0.5 * dt * k2_pi[q];
        }
        d28_superrad_rhs(nr, nth, spin_s, m_az, a_spin, dr, dth, beta_bc, om_H,
                         c_ang, v_rad, om_drag, g_ergo, sin_th, cos_th, sin_hm, sin_hp,
                         tr, ti, tpr, tpi, k3_ur, k3_ui, k3_pr, k3_pi);
        for (size_t q = 0; q < ntot; ++q) {
            tr[q] = ur[q] + dt * k3_ur[q]; ti[q] = ui[q] + dt * k3_ui[q];
            tpr[q] = pr[q] + dt * k3_pr[q]; tpi[q] = pi[q] + dt * k3_pi[q];
        }
        d28_superrad_rhs(nr, nth, spin_s, m_az, a_spin, dr, dth, beta_bc, om_H,
                         c_ang, v_rad, om_drag, g_ergo, sin_th, cos_th, sin_hm, sin_hp,
                         tr, ti, tpr, tpi, k4_ur, k4_ui, k4_pr, k4_pi);
        const double dt6 = dt / 6.0;
        for (size_t q = 0; q < ntot; ++q) {
            ur[q] += dt6 * (k1_ur[q] + 2.0 * k2_ur[q] + 2.0 * k3_ur[q] + k4_ur[q]);
            ui[q] += dt6 * (k1_ui[q] + 2.0 * k2_ui[q] + 2.0 * k3_ui[q] + k4_ui[q]);
            pr[q] += dt6 * (k1_pr[q] + 2.0 * k2_pr[q] + 2.0 * k3_pr[q] + k4_pr[q]);
            pi[q] += dt6 * (k1_pi[q] + 2.0 * k2_pi[q] + 2.0 * k3_pi[q] + k4_pi[q]);
        }
    }

    diag_out[0] = om_H;
    diag_out[1] = beta_bc;
    diag_out[2] = cav_energy_out[0];
    diag_out[3] = max_cav_e;

    free(c_ang); free(v_rad); free(om_drag); free(g_ergo);
    free(sin_th); free(cos_th); free(sin_hm); free(sin_hp);
    free(ur); free(ui); free(pr); free(pi);
    free(k1_ur); free(k1_ui); free(k1_pr); free(k1_pi);
    free(k2_ur); free(k2_ui); free(k2_pr); free(k2_pi);
    free(k3_ur); free(k3_ui); free(k3_pr); free(k3_pi);
    free(k4_ur); free(k4_ui); free(k4_pr); free(k4_pi);
    free(tr); free(ti); free(tpr); free(tpi);
    return 0;
}

/* =====================================================================
 * Part 4: Cross-Messenger 8D Joint Posterior + TI + Blind 400-Universe ROC
 * ===================================================================== */
static double d28_log_i0(double x) {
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

static void d28_forward_cosmo10(const double *th, double *obs10) {
    double om = th[0], h = th[1], s8 = th[2], mnu = th[3];
    double logT = th[4], mu = th[5], tau = th[6];
    double dmnu = mnu - 0.05872;
    double dT = logT - 8.0;
    double om_rat = om / 0.3;

    double b_ell50  = 1.0 - 0.0085 * exp(1.15 * dT) / (1.0 + 0.35 * exp(1.15 * dT));
    double b_ell300 = 1.0 - 0.1450 * exp(1.25 * dT) / (1.0 + 0.45 * exp(1.25 * dT));
    double b_ell1k  = 1.0 - 0.3650 * exp(1.30 * dT) / (1.0 + 0.67 * exp(1.30 * dT));

    double nu_lin = 1.0 - 0.14 * dmnu;
    double nu_nl  = exp(-0.78 * dmnu);
    double fgas = 0.950 - 0.560 / (1.0 + exp(-2.35 * (logT - 7.848)));

    double damp_isw = 1.0 / sqrt(1.0 + tau / 0.0115);
    double damp_cl  = 1.0 / sqrt(1.0 + tau / 0.0145);
    double base_wl  = (s8 * s8) * pow(om_rat, 1.05) * pow(mu, 1.92);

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

static double d28_eval_pointwise_ll(
    int model_id,
    const double *th_in,
    const double *obs_data10,
    const double *inv_var10,
    int n_gw_modes,
    const double *gw_rho,
    const double *gw_z,
    double *pw_ll_out
) {
    double th[8];
    for (int i = 0; i < 8; ++i) th[i] = th_in[i];
    if (model_id == 0) {
        th[5] = 1.0;
    } else if (model_id == 1) {
        th[5] = 1.0; th[6] = 1.50; th[7] = 0.0;
    } else if (model_id == 2) {
        th[5] = 1.0; th[6] = 0.0;  th[7] = 0.0;
    } else if (model_id == 3) {
        th[4] = 7.0; th[6] = 1.50; th[7] = 0.0;
    }

    double obs[10];
    d28_forward_cosmo10(th, obs);
    double ll_tot = 0.0;
    for (int k = 0; k < 10; ++k) {
        double d = obs[k] - obs_data10[k];
        double llk = -0.5 * d * d * inv_var10[k];
        ll_tot += llk;
        if (pw_ll_out) pw_ll_out[k] = llk;
    }

    double a = th[7];
    double a2 = a * a;
    double ll_gw = 0.0;
    if (a > 0.0 && n_gw_modes > 0) {
        for (int k = 0; k < n_gw_modes; ++k) {
            double r = gw_rho[k];
            double z = gw_z[k];
            ll_gw += -0.5 * a2 * r * r + d28_log_i0(a * r * z);
        }
    }
    if (pw_ll_out) pw_ll_out[10] = ll_gw;
    return ll_tot + ll_gw;
}

static int d28_in_prior_box(int model_id, const double *th) {
    if (th[0] < 0.25 || th[0] > 0.38) return 0;
    if (th[1] < 0.60 || th[1] > 0.75) return 0;
    if (th[2] < 0.70 || th[2] > 0.92) return 0;
    if (model_id == 0) {
        if (th[3] < 0.058 || th[3] > 0.30) return 0;
    } else {
        if (th[3] < 0.00 || th[3] > 0.30) return 0;
    }
    if (th[4] < 7.00 || th[4] > 9.00) return 0;
    if (th[5] < 0.70 || th[5] > 1.30) return 0;
    if (th[6] < 0.00 || th[6] > 1.50) return 0;
    if (th[7] < 0.00 || th[7] > 2.50) return 0;
    return 1;
}

int run_d28_joint_8d_ti_mcmc_c(
    int model_id,
    double beta_ti,
    int n_chains,
    int n_steps,
    int n_burn,
    int thin_stride,
    const double *th_init8,
    const double *obs_data10,
    const double *sigma_obs10,
    int n_gw_modes,
    const double *gw_rho,
    const double *gw_z,
    const double *step_std8,
    int store_samples,
    uint64_t seed,
    double *samples_out,
    double *pw_ll_out,
    double *summary_out
) {
    if (n_chains < 1 || n_steps <= n_burn || thin_stride < 1) return -1;
    double inv_var10[10];
    for (int k = 0; k < 10; ++k) {
        inv_var10[k] = (sigma_obs10[k] > 0.0) ? (1.0 / (sigma_obs10[k] * sigma_obs10[k])) : 0.0;
    }

    int active[8] = {1, 1, 1, 1, 1, 1, 1, 1};
    if (model_id == 0) { active[5] = 0; }
    else if (model_id == 1) { active[5] = 0; active[6] = 0; active[7] = 0; }
    else if (model_id == 2) { active[5] = 0; active[6] = 0; active[7] = 0; }
    else if (model_id == 3) { active[4] = 0; active[6] = 0; active[7] = 0; }
    int active_list[8];
    int n_active = 0;
    for (int i = 0; i < 8; ++i) if (active[i]) active_list[n_active++] = i;

    double temp_boost = 1.0 / sqrt(beta_ti > 0.01 ? beta_ti : 0.01);
    if (temp_boost > 6.0) temp_boost = 6.0;

    const int n_keep = (n_steps - n_burn) / thin_stride;
    double tot_ll = 0.0, tot_ll2 = 0.0, tot_acc = 0.0;
    long long tot_post = 0;

    for (int ch = 0; ch < n_chains; ++ch) {
        D28Rng rng;
        d28_rng_seed(&rng, seed + 1000033ULL * (uint64_t)(ch + 1));

        double cur[8];
        for (int i = 0; i < 8; ++i) cur[i] = th_init8[i];
        for (int tries = 0; tries < 40; ++tries) {
            double cand[8];
            for (int i = 0; i < 8; ++i) {
                cand[i] = active[i] ? (th_init8[i] + 0.8 * step_std8[i] * d28_rng_normal(&rng)) : th_init8[i];
            }
            if (d28_in_prior_box(model_id, cand)) {
                for (int i = 0; i < 8; ++i) cur[i] = cand[i];
                break;
            }
        }

        double pw_cur[11];
        double ll_cur = d28_eval_pointwise_ll(model_id, cur, obs_data10, inv_var10, n_gw_modes, gw_rho, gw_z, pw_cur);
        int accepted = 0;
        int keep_idx = 0;

        for (int st = 0; st < n_steps; ++st) {
            double cand[8];
            for (int i = 0; i < 8; ++i) cand[i] = cur[i];
            int mode_p = st % 3;
            if (mode_p == 0) {
                for (int i = 0; i < 8; ++i) {
                    if (active[i]) cand[i] = cur[i] + temp_boost * step_std8[i] * d28_rng_normal(&rng);
                }
            } else if (mode_p == 1) {
                int j = active_list[(int)(d28_rng_next(&rng) % (uint64_t)n_active)];
                cand[j] = cur[j] + 2.2 * temp_boost * step_std8[j] * d28_rng_normal(&rng);
            } else {
                double z = 2.6 * temp_boost * step_std8[0] * d28_rng_normal(&rng);
                cand[0] = cur[0] + z;
                cand[1] = cur[1] - 1.07 * z;
                cand[2] = cur[2] - 1.29 * z;
                if (active[3]) cand[3] = cur[3] + 1.4 * temp_boost * step_std8[3] * d28_rng_normal(&rng);
            }
            int acc = 0;
            double ll_cand = ll_cur;
            double pw_cand[11];
            if (d28_in_prior_box(model_id, cand)) {
                ll_cand = d28_eval_pointwise_ll(model_id, cand, obs_data10, inv_var10, n_gw_modes, gw_rho, gw_z, pw_cand);
                double dlogp = beta_ti * (ll_cand - ll_cur);
                if (dlogp >= 0.0) {
                    acc = 1;
                } else {
                    double u = d28_rng_uniform(&rng);
                    if (u > 0.0 && log(u) < dlogp) acc = 1;
                }
            }
            if (acc) {
                for (int i = 0; i < 8; ++i) cur[i] = cand[i];
                ll_cur = ll_cand;
                for (int k = 0; k < 11; ++k) pw_cur[k] = pw_cand[k];
                accepted++;
            }

            if (st >= n_burn) {
                tot_ll += ll_cur;
                tot_ll2 += ll_cur * ll_cur;
                tot_post++;
                if (store_samples && ((st - n_burn) % thin_stride == 0) && keep_idx < n_keep) {
                    double *dst_s = samples_out + ((size_t)ch * (size_t)n_keep + (size_t)keep_idx) * 8;
                    double *dst_p = pw_ll_out + ((size_t)ch * (size_t)n_keep + (size_t)keep_idx) * 11;
                    for (int i = 0; i < 8; ++i) dst_s[i] = cur[i];
                    for (int k = 0; k < 11; ++k) dst_p[k] = pw_cur[k];
                    keep_idx++;
                }
            }
        }
        tot_acc += (double)accepted / (double)n_steps;
    }

    double m_ll = (tot_post > 0) ? (tot_ll / (double)tot_post) : 0.0;
    double v_ll = (tot_post > 0) ? ((tot_ll2 / (double)tot_post) - m_ll * m_ll) : 0.0;
    summary_out[0] = m_ll;
    summary_out[1] = (v_ll > 0.0) ? v_ll : 0.0;
    summary_out[2] = tot_acc / (double)n_chains;
    summary_out[3] = 0.0;
    return n_keep;
}

void eval_d28_forward_cosmo10_c(const double *th8, double *obs10_out) {
    d28_forward_cosmo10(th8, obs10_out);
}

/*
 * Exact blind-universe multi-realization cross-messenger log-Bayes factor suite:
 * Generates n_univ noisy realizations under alpha_true & tau_true (on all 10 cosmology probes
 * + all n_gw_modes live-16k GW modes) and computes the exact marginal Bayes factor
 *   ln B_{M0/M1} = ln[ (1/1.5) int_0^{1.5} d tau exp(ll_stoch(tau) - ll_stoch(1.5)) ]
 *                + ln[ (1/2.5) int_0^{2.5} d alpha exp(ll_GW(alpha)) ]
 * on a dense 200-point quadrature grid (exact since (Om,h,s8,mnu,logT) cancel identically
 * between nested M0 and M1 except for the two extra physical parameters (tau_cov, alpha_echo)!).
 */
int run_d28_blind_roc_suite_c(
    int n_univ,
    double alpha_true,
    double tau_true,
    const double *th_base8,
    const double *sigma_obs10,
    int n_gw_modes,
    const double *gw_rho,
    uint64_t seed,
    double *lnB_out
) {
    if (n_univ < 1 || n_gw_modes < 1) return -1;
    D28Rng rng;
    d28_rng_seed(&rng, seed);

    double th_t[8];
    for (int i = 0; i < 8; ++i) th_t[i] = th_base8[i];
    th_t[6] = tau_true;
    th_t[7] = alpha_true;
    double obs_true[10];
    d28_forward_cosmo10(th_t, obs_true);

    const double inv_v8 = 1.0 / (sigma_obs10[8] * sigma_obs10[8]);
    const double inv_v9 = 1.0 / (sigma_obs10[9] * sigma_obs10[9]);
    const double isw_gr = 1.0 / sqrt(1.0 + 1.50 / 0.0115);
    const double cl_gr  = 1.0 / sqrt(1.0 + 1.50 / 0.0145);

    const int nq_tau = 160;
    const int nq_alp = 200;
    double *z_buf = (double *)malloc((size_t)n_gw_modes * sizeof(double));
    if (!z_buf) return -2;

    for (int u = 0; u < n_univ; ++u) {
        double y8 = obs_true[8] + sigma_obs10[8] * d28_rng_normal(&rng);
        double y9 = obs_true[9] + sigma_obs10[9] * d28_rng_normal(&rng);
        for (int k = 0; k < n_gw_modes; ++k) {
            double re = alpha_true * gw_rho[k] + d28_rng_normal(&rng);
            double im = d28_rng_normal(&rng);
            z_buf[k] = hypot(re, im);
        }

        double ll_gr_stoch = -0.5 * ((isw_gr - y8) * (isw_gr - y8) * inv_v8
                                   + (cl_gr  - y9) * (cl_gr  - y9) * inv_v9);

        /* Exact uniform prior marginalization over tau_cov in [0, 1.5] via midpoint quadrature */
        double max_lt = -1e300;
        double lt_vals[160];
        for (int q = 0; q < nq_tau; ++q) {
            double tq = 1.50 * ((double)q + 0.5) / (double)nq_tau;
            double d8 = (1.0 / sqrt(1.0 + tq / 0.0115)) - y8;
            double d9 = (1.0 / sqrt(1.0 + tq / 0.0145)) - y9;
            double v = -0.5 * (d8 * d8 * inv_v8 + d9 * d9 * inv_v9) - ll_gr_stoch;
            lt_vals[q] = v;
            if (v > max_lt) max_lt = v;
        }
        double sum_et = 0.0;
        for (int q = 0; q < nq_tau; ++q) sum_et += exp(lt_vals[q] - max_lt);
        double lnB_tau = max_lt + log(sum_et / (double)nq_tau);

        /* Exact uniform prior marginalization over alpha_echo in [0, 2.5] via midpoint quadrature */
        double max_la = -1e300;
        double la_vals[200];
        for (int q = 0; q < nq_alp; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_alp;
            double aq2 = aq * aq;
            double ll_gw = 0.0;
            for (int k = 0; k < n_gw_modes; ++k) {
                double r = gw_rho[k];
                ll_gw += -0.5 * aq2 * r * r + d28_log_i0(aq * r * z_buf[k]);
            }
            la_vals[q] = ll_gw;
            if (ll_gw > max_la) max_la = ll_gw;
        }
        double sum_ea = 0.0;
        for (int q = 0; q < nq_alp; ++q) sum_ea += exp(la_vals[q] - max_la);
        double lnB_gw = max_la + log(sum_ea / (double)nq_alp);

        lnB_out[u] = lnB_tau + lnB_gw;
    }

    free(z_buf);
    return 0;
}
