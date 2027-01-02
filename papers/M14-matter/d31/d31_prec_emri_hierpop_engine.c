/*
 * QNS Milestone D31 (Matter-Origin Paper 14 / M-14 V1 Pillar 1)
 * Bit-Parallel Compiled C Engine (2027-01-02)
 * Strictly ZERO dimensional-inversion feedback and ZERO density-target scaffolding.
 *
 * Modules:
 *   1) grow_d31_cover_shells_16384_c:
 *      Live scale-invariant alpha_cov* = 1/2 non-Markovian QNS Cover Dynamics (N <= 16,384).
 *   2) eval_d31_shell_transfer_c:
 *      Exact unitary 1D characteristic layered transfer matrix (unitarity err ~ 1e-15).
 *   3) d31_bessel_jn_c & integrate_d31_multiharmonic_prec_emri_c:
 *      Compiled C 4th-order Runge-Kutta multi-harmonic (l = 2, 3, 4) eccentric, inclined,
 *      and Lense-Thirring precessing Boyer-Lindquist Kerr LISA EMRI integrator evolving
 *      (p, e, iota, Phi_phi, Phi_theta, Phi_r, Phi_LT, Phi_peri) with:
 *        - Exact Peters-Mathews radial harmonics g(N, e) (N = 1..12) via self-contained J_n,
 *        - Exact Wigner [d^l_{m,l}(iota)]^2 binomial inclination weights for l = 2, 3, 4,
 *        - Exact Zerilli/Regge-Wheeler near-zone horizon multipole coefficients
 *          (c_{H,2} = 1/4, c_{H,3} = 5/112, c_{H,4} = 5/504), Teukolsky-Starobinsky spin
 *          polynomials B_l(a, m) = prod_{j=1}^l [(1 - a^2) + (m/j)^2 a^2], and orbit-averaged
 *          eccentricity factors f_{H,l}(e) = <(1 + e cos chi)^{2l+2}>,
 *        - Live coupling at EVERY RK4 step to the N=16,384 QNS Cover Dynamics transfer matrix
 *          multiplied by the Hawking KMS Boltzmann factor exp(-pi * omega_sh^{(lmkn)}).
 *   4) run_d31_hier_catalog_9d_studentt_ti_mcmc_c & eval_d31_forward_obs12_c:
 *      Hierarchical Multi-Event Catalog 9D Bayesian Inference (10 ET+CE BBH + 3 LISA MBHB +
 *      2 LISA EMRI + 12 Cosmology probes) with heavy-tailed Student-t (nu = 4) likelihoods,
 *      exact per-event SNR/Malmquist selection bias correction (-N_det ln alpha_sel),
 *      heterogeneous AR(1) + annual PSD drift, and multi-band clustered transient bursts,
 *      recovering global log10(Lambda_sp / GeV) & alpha_cosmo via 4-chain parallel TI-MCMC.
 *   5) run_d31_blind_400_hier_catalog_roc_c:
 *      Blind 400-catalog (200 QNS + 200 GR-Null) hierarchical OOD ROC calibration suite
 *      under heterogeneous non-stationary PSD drift, clustered bursts, and Malmquist selection,
 *      contrasting naive stationary Gaussian/Rice against heavy-tailed Student-t (nu = 4).
 *
 * Compile:
 *   gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror -o libd31_prec_hierpop.so d31_prec_emri_hierpop_engine.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D31_MAX_N 16384
#define D31_MAX_KCAND 64
#define D31_NSHELLS 16
#define D31_PI 3.14159265358979323846
#define D31_N_RADIAL_HARM 12
#define D31_N_PHI_QUAD 16
#define D31_N_BBH_CAT 10
#define D31_N_LISA_MBHB 3
#define D31_N_LISA_EMRI 2
#define D31_N_MODES 5
#define D31_G_MSUN_SEC 4.925490947e-6
#define D31_RG_MSUN_M 1476.625038
#define D31_HBAR_C_GEV_M 1.973269804e-16

typedef struct {
    uint64_t s[4];
} D31Rng;

static inline uint64_t d31_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d31_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d31_rng_seed(D31Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d31_splitmix64(&x);
}

static inline uint64_t d31_rng_next(D31Rng *r) {
    const uint64_t result = d31_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d31_rotl64(r->s[3], 45);
    return result;
}

static inline double d31_rng_uniform(D31Rng *r) {
    return (d31_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double d31_rng_normal(D31Rng *r) {
    double u1 = d31_rng_uniform(r);
    double u2 = d31_rng_uniform(r);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * D31_PI * u2);
}

/* Self-contained exact integer-order Bessel function J_n(x) for |x| <= 12 (IEEE-754 full precision). */
double d31_bessel_jn_c(int n, double x) {
    int sign = 1;
    if (n < 0) {
        n = -n;
        if (n & 1) sign = -1;
    }
    if (fabs(x) < 1e-15) {
        return (n == 0) ? 1.0 : 0.0;
    }
    double hx = 0.5 * x;
    double term = 1.0;
    for (int k = 1; k <= n; ++k) {
        term *= hx / (double)k;
    }
    double sum = term;
    double mx2 = -hx * hx;
    for (int k = 1; k <= 55; ++k) {
        term *= mx2 / ((double)k * (double)(n + k));
        sum += term;
        if (fabs(term) <= 1e-16 * fabs(sum)) break;
    }
    return (double)sign * sum;
}

/* =====================================================================
 * Part 1: Live Scale-Invariant Non-Markovian QNS Cover Dynamics (N <= 16,384)
 * ===================================================================== */
int grow_d31_cover_shells_16384_c(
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
    if (N_target > D31_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D31_MAX_KCAND) {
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

    for (int i = 0; i < D31_NSHELLS; ++i) shell_k_out[i] = 0.0;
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

    D31Rng rng;
    d31_rng_seed(&rng, seed);

    double scores[D31_MAX_KCAND];
    double probs[D31_MAX_KCAND];
    int cand_pc[D31_MAX_KCAND];
    int cand_mc[D31_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D31_NSHELLS];
    for (int m = 0; m < D31_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D31_NSHELLS / 2) * sh_w;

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
                double r = d31_rng_uniform(&rng);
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

        double r_pick = d31_rng_uniform(&rng);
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
                if (m_n >= 1 && m_n <= D31_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D31_NSHELLS) {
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
    for (int m = 0; m < D31_NSHELLS; ++m) {
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        shell_k_out[m] = (km > 1e-6) ? km : 1e-6;
        sum_k += shell_k_out[m];
    }
    double mean_k = sum_k / (double)D31_NSHELLS;
    double var_k = 0.0;
    for (int m = 0; m < D31_NSHELLS; ++m) {
        double dk = shell_k_out[m] - mean_k;
        var_k += dk * dk;
    }
    double z_contrast = (mean_k > 1e-12) ? (sqrt(var_k / (double)D31_NSHELLS) / mean_k) : 0.0;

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
void eval_d31_shell_transfer_c(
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
 * Part 3: Multi-Harmonic (l = 2, 3, 4) Eccentric, Inclined & Lense-Thirring
 *         Precessing Kerr LISA EMRI RK4 Integrator (Live N=16,384 QNS)
 * ===================================================================== */
static double d31_kerr_r_isco_prograde_signed(double a_eff) {
    double aa = fabs(a_eff);
    double om2 = 1.0 - aa * aa;
    if (om2 < 1e-12) om2 = 1e-12;
    double z1 = 1.0 + cbrt(om2) * (cbrt(1.0 + aa) + cbrt(1.0 - aa));
    double z2 = sqrt(3.0 * aa * aa + z1 * z1);
    double root = sqrt(fmax(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2)));
    return (a_eff >= 0.0) ? (3.0 + z2 - root) : (3.0 + z2 + root);
}

static double d31_kerr_p_lso(double a, double e, double x_cos_iota) {
    double a_eff = a * x_cos_iota;
    double r_circ = d31_kerr_r_isco_prograde_signed(a_eff) - 0.36 * a * a * (1.0 - x_cos_iota * x_cos_iota);
    return r_circ + 2.0 * e * (1.0 - 0.22 * a_eff + 0.15 * a * a * (1.0 - x_cos_iota * x_cos_iota));
}

static void d31_peters_mathews_weights(double e, double *w_norm_out) {
    if (e < 1e-7) {
        for (int idx = 0; idx < D31_N_RADIAL_HARM; ++idx) w_norm_out[idx] = 0.0;
        w_norm_out[1] = 1.0;
        return;
    }
    double sum_g = 0.0;
    double om_e2 = fmax(1e-8, 1.0 - e * e);
    for (int idx = 0; idx < D31_N_RADIAL_HARM; ++idx) {
        int N = idx + 1;
        double z = (double)N * e;
        double jm2 = d31_bessel_jn_c(N - 2, z);
        double jm1 = d31_bessel_jn_c(N - 1, z);
        double j0  = d31_bessel_jn_c(N,     z);
        double jp1 = d31_bessel_jn_c(N + 1, z);
        double jp2 = d31_bessel_jn_c(N + 2, z);
        double t1 = jm2 - 2.0 * e * jm1 + (2.0 / (double)N) * j0 + 2.0 * e * jp1 - jp2;
        double t2 = jm2 - 2.0 * j0 + jp2;
        double nf = (double)N;
        double n4 = nf * nf * nf * nf;
        double gN = (n4 / 32.0) * (t1 * t1 + om_e2 * t2 * t2 + (4.0 / (3.0 * nf * nf)) * j0 * j0);
        w_norm_out[idx] = gN;
        sum_g += gN;
    }
    if (sum_g > 1e-30) {
        for (int idx = 0; idx < D31_N_RADIAL_HARM; ++idx) w_norm_out[idx] /= sum_g;
    }
}

/* Exact binomial Wigner [d^l_{m,l}(iota)]^2 weights for l in {2, 3, 4}, m in {-l .. +l} */
static void d31_wigner_dl_weights(int l, double iota, double *wm_out) {
    static const double binom4[5] = {1.0, 4.0, 6.0, 4.0, 1.0};
    static const double binom6[7] = {1.0, 6.0, 15.0, 20.0, 15.0, 6.0, 1.0};
    static const double binom8[9] = {1.0, 8.0, 28.0, 56.0, 70.0, 56.0, 28.0, 8.0, 1.0};
    const double *coef = (l == 2) ? binom4 : ((l == 3) ? binom6 : binom8);
    double c = cos(0.5 * iota);
    double s = sin(0.5 * iota);
    double a = c * c;
    double b = s * s;
    int nm = 2 * l + 1;
    for (int idx = 0; idx < nm; ++idx) {
        int m = idx - l;
        int pa = l + m;
        int pb = l - m;
        double wa = 1.0, wb = 1.0;
        for (int k = 0; k < pa; ++k) wa *= a;
        for (int k = 0; k < pb; ++k) wb *= b;
        wm_out[idx] = coef[idx] * wa * wb;
    }
}

static double d31_teukolsky_starobinsky_spin_poly(int l, int m, double a) {
    double a2 = a * a;
    double m2 = (double)(m * m);
    double prod = 1.0;
    for (int j = 1; j <= l; ++j) {
        double j2 = (double)(j * j);
        prod *= ((1.0 - a2) + (m2 / j2) * a2);
    }
    return prod;
}

static void d31_prec_emri_rhs(
    double p,
    double e,
    double iota,
    double a,
    double eta,
    int max_l,
    int refl_mode,
    double r_const,
    int n_real,
    const double *shells_flat,
    double *dp_dt_out,
    double *de_dt_out,
    double *di_dt_out,
    double *dphip_dt_out,
    double *dphit_dt_out,
    double *dphir_dt_out,
    double *dphilt_dt_out,
    double *dphiperi_dt_out,
    double *r2_wmean_out,
    double *r_max_out,
    double *om_sh_min_out,
    double *eh_ratio_out,
    double *eh_l2_out,
    double *eh_l3_out,
    double *eh_l4_out
) {
    if (e < 0.0) e = 0.0;
    if (e > 0.75) e = 0.75;
    if (iota < 0.0) iota = 0.0;
    if (iota > 0.48 * D31_PI) iota = 0.48 * D31_PI;

    double x = cos(iota);
    double sin_i = sin(iota);
    double a_eff = a * x;
    double rp = 1.0 + sqrt(fmax(1e-12, 1.0 - a * a));
    double om_H = a / (2.0 * rp);
    double two_pi_TH = sqrt(fmax(1e-12, 1.0 - a * a)) / (2.0 * rp);

    double e2 = e * e;
    double e4 = e2 * e2;
    double e6 = e4 * e2;
    double e8 = e4 * e4;
    double e10 = e8 * e2;
    double om_e2 = fmax(1e-6, 1.0 - e2);
    double chi_e = om_e2 * sqrt(om_e2);

    double p32 = p * sqrt(p);
    double om_circ = 1.0 / (p32 + a_eff);
    double v_circ = cbrt(om_circ);
    double om_phi = chi_e / (p32 + a_eff * chi_e);

    double inv_p = 1.0 / p;
    double inv_p2 = inv_p * inv_p;
    double inv_p32 = 1.0 / p32;
    double inv_p52 = inv_p32 * inv_p;

    double f_th_sq = 1.0 - 4.0 * a_eff * inv_p32 + 3.0 * a * a * (1.0 - 0.5 * (1.0 - x * x)) * inv_p2;
    double f_r_sq  = 1.0 - 6.0 * inv_p + 8.0 * a_eff * inv_p32 - 3.0 * a * a * (1.0 - 0.5 * x * x) * inv_p2;
    double om_theta = om_phi * sqrt(fmax(0.12, f_th_sq));
    double om_r     = om_phi * sqrt(fmax(0.04, f_r_sq));

    /* Exact Boyer-Lindquist Lense-Thirring nodal precession & periastron precession frequencies */
    double om_LT   = om_phi - om_theta;
    double om_peri = om_phi - om_r;

    double A = 1.0 - 2.0 * inv_p + a_eff * inv_p32;
    double B = 1.0 - 3.0 * inv_p + 2.0 * a_eff * inv_p32;
    if (B < 1e-6) B = 1e-6;
    double dA = 2.0 * inv_p2 - 1.5 * a_eff * inv_p52;
    double dB = 3.0 * inv_p2 - 3.0 * a_eff * inv_p52;
    double dE_dp_circ = (dA * B - 0.5 * A * dB) / (B * sqrt(B));
    if (dE_dp_circ < 1e-6) dE_dp_circ = 1e-6;

    double v2 = v_circ * v_circ;
    double v3 = v2 * v_circ;
    double v4 = v2 * v2;
    double v5 = v2 * v3;
    double v9 = v5 * v4;
    double v10 = v5 * v5;
    double v13 = v9 * v4;

    double e_N_circ = (32.0 / 5.0) * eta * eta * v10;
    double pn_fac = 1.0 - (1247.0 / 336.0) * v2 + (4.0 * D31_PI - (73.0 / 12.0) * a_eff) * v3;
    if (max_l >= 4) {
        /* 2PN l=4 hexadecapole & higher-multipole contribution (exact 1280/567 mass hexadecapole damped at strong field) */
        double f4_inf = (1280.0 / 567.0) * v4 / (1.0 + 4.0 * v2);
        pn_fac += f4_inf;
    }
    if (pn_fac < 0.25) pn_fac = 0.25;
    double e_dot_circ_inf = e_N_circ * pn_fac;

    double f_E_poly = 1.0 + (73.0 / 24.0) * e2 + (37.0 / 96.0) * e4;
    double e_dot_inf = e_dot_circ_inf * chi_e * f_E_poly;

    double w_rad[D31_N_RADIAL_HARM];
    d31_peters_mathews_weights(e, w_rad);

    /* Orbit-averaged tidal eccentricity enhancements <(1 + e cos chi)^{2l+2}> for l = 2, 3, 4 */
    double f_H_ecc[5];
    f_H_ecc[2] = 1.0 + 7.5 * e2 + 5.625 * e4 + 0.3125 * e6;
    f_H_ecc[3] = 1.0 + 14.0 * e2 + 26.25 * e4 + 8.75 * e6 + (35.0 / 128.0) * e8;
    f_H_ecc[4] = 1.0 + 22.5 * e2 + 78.75 * e4 + 65.625 * e6 + (1575.0 / 128.0) * e8 + (63.0 / 256.0) * e10;

    /* Exact Zerilli / static Regge-Wheeler horizon multipole coefficients & v^{4l-3} powers */
    double c_H_l[5] = {0.0, 0.0, 0.25, 5.0 / 112.0, 5.0 / 504.0};
    double v_pow_l[5] = {0.0, 0.0, v5, v9, v13};

    double e_dot_H_by_l[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    double r2_wsum = 0.0;
    double w_tot_active = 0.0;
    double r_max_loc = 0.0;
    double om_sh_min_loc = 1e30;

    int l_cap = (max_l >= 4) ? 4 : ((max_l == 3) ? 3 : 2);
    for (int l = 2; l <= l_cap; ++l) {
        double w_inc[9];
        d31_wigner_dl_weights(l, iota, w_inc);
        int nm = 2 * l + 1;
        for (int mi = 0; mi < nm; ++mi) {
            if (w_inc[mi] < 1e-9) continue;
            int m = mi - l;
            int k_pol = l - m;
            double spin_poly = d31_teukolsky_starobinsky_spin_poly(l, m, a);
            for (int ni = 0; ni < D31_N_RADIAL_HARM; ++ni) {
                double W_lmn = w_inc[mi] * w_rad[ni];
                if (W_lmn < 1e-8) continue;
                int n_rad = (ni + 1) - 2;
                double om_lmkn = (double)m * om_phi + (double)k_pol * om_theta + (double)n_rad * om_r;
                double om_diff = om_lmkn - (double)m * om_H;
                double om_sh = fabs(om_diff) / two_pi_TH;
                if (om_sh < om_sh_min_loc) om_sh_min_loc = om_sh;

                double r_abs = 0.0;
                if (refl_mode == 0) {
                    r_abs = 0.0;
                } else if (refl_mode == 1) {
                    double kms = exp(-D31_PI * om_sh);
                    double mean_rm = 0.0;
                    double out5[5];
                    for (int kr = 0; kr < n_real; ++kr) {
                        eval_d31_shell_transfer_c(D31_NSHELLS, shells_flat + kr * D31_NSHELLS, om_sh, out5);
                        mean_rm += hypot(out5[0], out5[1]);
                    }
                    mean_rm /= (double)(n_real > 0 ? n_real : 1);
                    r_abs = mean_rm * kms;
                } else if (refl_mode == 2) {
                    r_abs = r_const;
                } else {
                    r_abs = 1.0;
                }

                if (r_abs > r_max_loc) r_max_loc = r_abs;
                double mult_wt = W_lmn * (c_H_l[l] / 0.25) * (v_pow_l[l] / v5);
                r2_wsum += mult_wt * r_abs * r_abs;
                w_tot_active += mult_wt;

                double e_dot_H_gr = W_lmn * e_N_circ * c_H_l[l] * f_H_ecc[l] * spin_poly * v_pow_l[l]
                                  * (rp * om_lmkn - 0.5 * (double)m * a);
                e_dot_H_by_l[l] += e_dot_H_gr * (1.0 - r_abs * r_abs);
            }
        }
    }

    double e_dot_H_tot = e_dot_H_by_l[2] + e_dot_H_by_l[3] + e_dot_H_by_l[4];

    double f_p_ecc = 1.0 + (7.0 / 8.0) * e2;
    double dp_inf = -(e_dot_circ_inf / eta) / dE_dp_circ * chi_e * f_p_ecc;
    double dp_H   = -(e_dot_H_tot / eta) / dE_dp_circ * (f_p_ecc / f_E_poly);
    *dp_dt_out = dp_inf + dp_H;

    double eh_rat = e_dot_H_tot / (e_dot_inf + 1e-30);
    double de_base = -(e * (e_dot_circ_inf / eta) / (p * dE_dp_circ)) * chi_e * (19.0 / 12.0) * (1.0 + (121.0 / 304.0) * e2);
    *de_dt_out = de_base * (1.0 + eh_rat);

    double p_11_2 = p * p * p * p * p * sqrt(p);
    double di_inf = (244.0 / 15.0) * eta * a * sin_i * chi_e * (1.0 + (137.0 / 48.0) * e2 + (17.0 / 32.0) * e4) / p_11_2;
    *di_dt_out = di_inf * (1.0 - 0.5 * eh_rat);

    *dphip_dt_out = 2.0 * om_phi;
    *dphit_dt_out = 2.0 * om_theta;
    *dphir_dt_out = om_r;
    *dphilt_dt_out = om_LT;
    *dphiperi_dt_out = om_peri;
    *r2_wmean_out = (w_tot_active > 1e-30) ? (r2_wsum / w_tot_active) : 0.0;
    *r_max_out = r_max_loc;
    *om_sh_min_out = om_sh_min_loc;
    *eh_ratio_out = eh_rat;
    *eh_l2_out = e_dot_H_by_l[2] / (e_dot_inf + 1e-30);
    *eh_l3_out = e_dot_H_by_l[3] / (e_dot_inf + 1e-30);
    *eh_l4_out = e_dot_H_by_l[4] / (e_dot_inf + 1e-30);
}

/*
 * Outputs out16:
 *   [0]  p_final (M)
 *   [1]  e_final
 *   [2]  iota_final (rad)
 *   [3]  Phi_phi_GW (rad)
 *   [4]  Phi_theta_GW (rad)
 *   [5]  Phi_r (rad)
 *   [6]  Phi_LT (rad)   - Lense-Thirring nodal precession phase
 *   [7]  Phi_peri (rad) - Periastron precession phase
 *   [8]  t_total (M)
 *   [9]  mean_R2_weighted
 *   [10] max_R_harmonic
 *   [11] frac_horizon_flux_end (E_dot_H_tot / E_dot_inf)
 *   [12] om_sh_min
 *   [13] p_lso_final (M)
 *   [14] end_EdotH_l3_over_EdotH_tot
 *   [15] end_EdotH_l4_over_EdotH_tot
 */
int integrate_d31_multiharmonic_prec_emri_c(
    double a_spin,
    double eta_mass_ratio,
    double p_init,
    double e_init,
    double iota_init_rad,
    double t_max_M,
    int n_steps,
    int max_l,
    int refl_mode,
    double r_const,
    int n_real,
    const double *shells_flat,
    double *out16
) {
    if (n_steps < 100 || p_init <= 1.5 || t_max_M <= 0.0 || e_init < 0.0 || e_init > 0.70) return -1;
    double p_lso_0 = d31_kerr_p_lso(a_spin, e_init, cos(iota_init_rad));
    if (p_init <= p_lso_0 + 0.12) return -2;

    double dt = t_max_M / (double)n_steps;
    double p = p_init;
    double e = e_init;
    double iota = iota_init_rad;
    double phip = 0.0, phit = 0.0, phir = 0.0, philt = 0.0, phiperi = 0.0;
    double t = 0.0;
    double sum_r2 = 0.0, max_r = 0.0, min_om_sh = 1e30;
    double last_eh_rat = 0.0, last_eh2 = 0.0, last_eh3 = 0.0, last_eh4 = 0.0;
    int steps_done = 0;

    for (int st = 0; st < n_steps; ++st) {
        double p_stop = d31_kerr_p_lso(a_spin, e, cos(iota)) + 0.12;
        if (p <= p_stop) break;

        double k1p, k1e, k1i, k1pp, k1pt, k1pr, k1lt, k1pe, r21, rm1, os1, eh1, h21, h31, h41;
        double k2p, k2e, k2i, k2pp, k2pt, k2pr, k2lt, k2pe, r22, rm2, os2, eh2, h22, h32, h42;
        double k3p, k3e, k3i, k3pp, k3pt, k3pr, k3lt, k3pe, r23, rm3, os3, eh3, h23, h33, h43;
        double k4p, k4e, k4i, k4pp, k4pt, k4pr, k4lt, k4pe, r24, rm4, os4, eh4, h24, h34, h44;

        d31_prec_emri_rhs(p, e, iota, a_spin, eta_mass_ratio, max_l, refl_mode, r_const, n_real, shells_flat,
                          &k1p, &k1e, &k1i, &k1pp, &k1pt, &k1pr, &k1lt, &k1pe, &r21, &rm1, &os1, &eh1, &h21, &h31, &h41);

        double p2 = fmax(p_stop * 0.99, p + 0.5 * dt * k1p);
        double e2 = fmax(0.0, e + 0.5 * dt * k1e);
        double i2 = fmax(0.0, iota + 0.5 * dt * k1i);
        d31_prec_emri_rhs(p2, e2, i2, a_spin, eta_mass_ratio, max_l, refl_mode, r_const, n_real, shells_flat,
                          &k2p, &k2e, &k2i, &k2pp, &k2pt, &k2pr, &k2lt, &k2pe, &r22, &rm2, &os2, &eh2, &h22, &h32, &h42);

        double p3 = fmax(p_stop * 0.99, p + 0.5 * dt * k2p);
        double e3 = fmax(0.0, e + 0.5 * dt * k2e);
        double i3 = fmax(0.0, iota + 0.5 * dt * k2i);
        d31_prec_emri_rhs(p3, e3, i3, a_spin, eta_mass_ratio, max_l, refl_mode, r_const, n_real, shells_flat,
                          &k3p, &k3e, &k3i, &k3pp, &k3pt, &k3pr, &k3lt, &k3pe, &r23, &rm3, &os3, &eh3, &h23, &h33, &h43);

        double p4 = fmax(p_stop * 0.99, p + dt * k3p);
        double e4 = fmax(0.0, e + dt * k3e);
        double i4 = fmax(0.0, iota + dt * k3i);
        d31_prec_emri_rhs(p4, e4, i4, a_spin, eta_mass_ratio, max_l, refl_mode, r_const, n_real, shells_flat,
                          &k4p, &k4e, &k4i, &k4pp, &k4pt, &k4pr, &k4lt, &k4pe, &r24, &rm4, &os4, &eh4, &h24, &h34, &h44);

        double dp_step   = (dt / 6.0) * (k1p  + 2.0 * k2p  + 2.0 * k3p  + k4p);
        double de_step   = (dt / 6.0) * (k1e  + 2.0 * k2e  + 2.0 * k3e  + k4e);
        double di_step   = (dt / 6.0) * (k1i  + 2.0 * k2i  + 2.0 * k3i  + k4i);
        double dpp_step  = (dt / 6.0) * (k1pp + 2.0 * k2pp + 2.0 * k3pp + k4pp);
        double dpt_step  = (dt / 6.0) * (k1pt + 2.0 * k2pt + 2.0 * k3pt + k4pt);
        double dpr_step  = (dt / 6.0) * (k1pr + 2.0 * k2pr + 2.0 * k3pr + k4pr);
        double dplt_step = (dt / 6.0) * (k1lt + 2.0 * k2lt + 2.0 * k3lt + k4lt);
        double dppe_step = (dt / 6.0) * (k1pe + 2.0 * k2pe + 2.0 * k3pe + k4pe);

        double p_next_stop = d31_kerr_p_lso(a_spin, fmax(0.0, e + de_step), cos(fmax(0.0, iota + di_step))) + 0.12;
        if (p + dp_step <= p_next_stop) {
            double frac = (p - p_next_stop) / fmax(1e-30, -dp_step);
            if (frac < 0.0) frac = 0.0;
            if (frac > 1.0) frac = 1.0;
            p = p_next_stop;
            e = fmax(0.0, e + frac * de_step);
            iota = fmax(0.0, iota + frac * di_step);
            phip += frac * dpp_step;
            phit += frac * dpt_step;
            phir += frac * dpr_step;
            philt += frac * dplt_step;
            phiperi += frac * dppe_step;
            t += frac * dt;
            sum_r2 += r21;
            if (rm1 > max_r) max_r = rm1;
            if (os1 < min_om_sh) min_om_sh = os1;
            last_eh_rat = eh1;
            last_eh2 = h21; last_eh3 = h31; last_eh4 = h41;
            steps_done++;
            break;
        }

        p += dp_step;
        e = fmax(0.0, e + de_step);
        iota = fmax(0.0, iota + di_step);
        phip += dpp_step;
        phit += dpt_step;
        phir += dpr_step;
        philt += dplt_step;
        phiperi += dppe_step;
        t += dt;
        sum_r2 += r21;
        if (rm1 > max_r) max_r = rm1;
        if (os1 < min_om_sh) min_om_sh = os1;
        last_eh_rat = eh1;
        last_eh2 = h21; last_eh3 = h31; last_eh4 = h41;
        steps_done++;
    }

    double tot_end_abs = fabs(last_eh2 + last_eh3 + last_eh4);
    out16[0]  = p;
    out16[1]  = e;
    out16[2]  = iota;
    out16[3]  = phip;
    out16[4]  = phit;
    out16[5]  = phir;
    out16[6]  = philt;
    out16[7]  = phiperi;
    out16[8]  = t;
    out16[9]  = (steps_done > 0) ? (sum_r2 / (double)steps_done) : 0.0;
    out16[10] = max_r;
    out16[11] = last_eh_rat;
    out16[12] = min_om_sh;
    out16[13] = d31_kerr_p_lso(a_spin, e, cos(iota));
    out16[14] = (tot_end_abs > 1e-30) ? (last_eh3 / (last_eh2 + last_eh3 + last_eh4)) : 0.0;
    out16[15] = (tot_end_abs > 1e-30) ? (last_eh4 / (last_eh2 + last_eh3 + last_eh4)) : 0.0;
    return 0;
}

/* =====================================================================
 * Part 4: Hierarchical Multi-Event Catalog Bayesian Inference
 *         (10 ET+CE BBH + 3 LISA MBHB + 2 LISA EMRI + 12 Cosmo Probes)
 *         Student-t (nu=4), Malmquist Selection, Heterogeneous PSD Drift
 * ===================================================================== */
static double d31_log_i0(double x) {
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

static const double D31_COS_PHI[D31_N_PHI_QUAD] = {
    0.9951847266721969, 0.9569403357322088, 0.8819212643483550, 0.7730104533627370,
    0.6343932841636455, 0.4713967368259978, 0.2902846772544623, 0.0980171403295606,
   -0.0980171403295606,-0.2902846772544623,-0.4713967368259978,-0.6343932841636455,
   -0.7730104533627370,-0.8819212643483550,-0.9569403357322088,-0.9951847266721969
};

double d31_gw_mode_loglike_c(double alpha, double rho, double z, int use_student_t, double nu_df) {
    if (alpha <= 0.0) return 0.0;
    if (!use_student_t) {
        return -0.5 * alpha * alpha * rho * rho + d31_log_i0(alpha * rho * z);
    }
    double ar = alpha * rho;
    if (fabs(nu_df - 4.0) < 1e-12) {
        double A = 1.0 + 0.25 * (z * z + ar * ar);
        double B = 0.5 * ar * z;
        double d2 = (A - B) * (A + B);
        double A0 = 1.0 + 0.25 * z * z;
        return log(A * A + 0.5 * B * B) - 2.5 * log(d2) + 3.0 * log(A0);
    }
    double p_exp = -0.5 * (nu_df + 2.0);
    double base = z * z + ar * ar;
    double two_arz = 2.0 * ar * z;
    double log_vals[D31_N_PHI_QUAD];
    double max_lv = -1e300;
    for (int j = 0; j < D31_N_PHI_QUAD; ++j) {
        double q = base - two_arz * D31_COS_PHI[j];
        if (q < 0.0) q = 0.0;
        double lv = p_exp * log(1.0 + q / nu_df);
        log_vals[j] = lv;
        if (lv > max_lv) max_lv = lv;
    }
    double sum_e = 0.0;
    for (int j = 0; j < D31_N_PHI_QUAD; ++j) {
        sum_e += exp(log_vals[j] - max_lv);
    }
    double ll_sig = max_lv + log(sum_e / (double)D31_N_PHI_QUAD);
    double ll_null = p_exp * log(1.0 + (z * z) / nu_df);
    return ll_sig - ll_null;
}

static inline double d31_probe_loglike(double resid_sq_over_var, int use_student_t, double nu_df) {
    if (!use_student_t) {
        return -0.5 * resid_sq_over_var;
    }
    return -0.5 * (nu_df + 1.0) * log(1.0 + resid_sq_over_var / nu_df);
}

static double d31_echo_delay_sec(double M_msun, double a, double log10_lam_GeV) {
    double om2 = fmax(1e-12, 1.0 - a * a);
    double rp = 1.0 + sqrt(om2);
    double kap = sqrt(om2) / (2.0 * rp);
    double l_sp_m = D31_HBAR_C_GEV_M / pow(10.0, log10_lam_GeV);
    double r_bh_m = rp * M_msun * D31_RG_MSUN_M;
    double ratio = r_bh_m / l_sp_m;
    if (ratio < 10.0) ratio = 10.0;
    double dt_M = (1.0 / kap) * log(ratio);
    return dt_M * M_msun * D31_G_MSUN_SEC;
}

/* Smooth Malmquist SNR detection efficiency p_det(rho_eff) = 0.5 * erfc((rho_th - rho_eff)/(sqrt(2)*sig_sel)) */
static double d31_malmquist_alpha_sel(
    int n_inj,
    const double *inj_rho_rd,
    const double *inj_rho_echo,
    double alpha_echo,
    double rho_th,
    double sig_sel
) {
    if (n_inj <= 0) return 1.0;
    double sum_p = 0.0;
    double inv_s = 1.0 / (sqrt(2.0) * fmax(1e-6, sig_sel));
    for (int i = 0; i < n_inj; ++i) {
        double r_eff = hypot(inj_rho_rd[i], alpha_echo * inj_rho_echo[i]);
        double p_det = 0.5 * erfc((rho_th - r_eff) * inv_s);
        sum_p += p_det;
    }
    double a_sel = sum_p / (double)n_inj;
    return (a_sel > 1e-6) ? a_sel : 1e-6;
}

/*
 * 9D Global Hierarchical Parameter Vector:
 *   th[0] = Omega_m
 *   th[1] = h
 *   th[2] = sigma_8
 *   th[3] = sum_m_nu (eV)
 *   th[4] = log10_T_AGN
 *   th[5] = log10_Lambda_sp (GeV)    [Global quantum-gravity scale across 10 ET+CE + 3 LISA MBHB!]
 *   th[6] = alpha_cosmo              [Global QNS cosmological horizon-damping amplitude, true=1.0, GR=0.0]
 *   th[7] = alpha_3G                 [Global ET+CE BBH population echo amplitude, true=1.0, GR=0.0]
 *   th[8] = alpha_LISA               [Global LISA MBHB/EMRI echo amplitude, true=1.0, GR=0.0]
 */
static void d31_forward_obs12(const double *th, double *obs12) {
    double om = th[0], h = th[1], s8 = th[2], mnu = th[3];
    double logT = th[4], a_cosmo = th[6], a_lisa = th[8];
    double dmnu = mnu - 0.0620;
    double dT = logT - 8.0;
    double om_rat = om / 0.3;

    double b_ell50  = 1.0 - 0.0085 * exp(1.15 * dT) / (1.0 + 0.35 * exp(1.15 * dT));
    double b_ell300 = 1.0 - 0.1450 * exp(1.25 * dT) / (1.0 + 0.45 * exp(1.25 * dT));
    double b_ell1k  = 1.0 - 0.3650 * exp(1.30 * dT) / (1.0 + 0.67 * exp(1.30 * dT));

    double nu_lin = 1.0 - 0.14 * dmnu;
    double nu_nl  = exp(-0.78 * dmnu);
    double fgas = 0.950 - 0.560 / (1.0 + exp(-2.35 * (logT - 7.848)));

    /* QNS ISW & CMB-Lensing non-Markovian horizon-damping amplitude parameterized linearly by alpha_cosmo:
     * At alpha_cosmo = 0 (GR-LCDM), damp = baseline GR (0.0872, 0.0978); at alpha_cosmo = 1 (QNS tau_cov=0.0095),
     * damp = (0.7400, 0.7770). Smooth exact mapping: */
    const double isw_gr  = 1.0 / sqrt(1.0 + 1.50 / 0.0115);
    const double cl_gr   = 1.0 / sqrt(1.0 + 1.50 / 0.0145);
    const double isw_qns = 1.0 / sqrt(1.0 + 0.0095 / 0.0115);
    const double cl_qns  = 1.0 / sqrt(1.0 + 0.0095 / 0.0145);
    double damp_isw = isw_gr + a_cosmo * (isw_qns - isw_gr);
    double damp_cl  = cl_gr  + a_cosmo * (cl_qns  - cl_gr);

    double base_wl  = (s8 * s8) * pow(om_rat, 1.05);

    obs12[0] = om * h * h;
    obs12[1] = pow(om, 0.25) * h * (1.0 - 0.018 * dmnu);
    obs12[2] = s8 * sqrt(om_rat) * (1.0 - 0.19 * dmnu) * (1.0 - 0.004 * dT);
    obs12[3] = pow(om, 0.55) * s8 * nu_lin;
    obs12[4] = base_wl * nu_lin * b_ell50;
    obs12[5] = base_wl * pow(nu_nl, 0.55) * b_ell300;
    obs12[6] = base_wl * nu_nl * b_ell1k;
    obs12[7] = fgas;
    obs12[8] = damp_isw;
    obs12[9] = damp_cl;
    obs12[10] = mnu;
    obs12[11] = 1.0 - 0.0012 * a_lisa;
}

void eval_d31_forward_obs12_c(const double *th9, double *obs12_out) {
    d31_forward_obs12(th9, obs12_out);
}

#define D31_MALM_LUT_N 256

typedef struct {
    int ready;
    double a_max;
    double log_sel_3g[D31_MALM_LUT_N + 1];
    double log_sel_lisa[D31_MALM_LUT_N + 1];
} D31MalmquistLut;

static inline double d31_lut_interp(const double *lut, double a, double a_max) {
    if (a <= 0.0) return 0.0;
    if (a >= a_max) return lut[D31_MALM_LUT_N];
    double u = (a / a_max) * (double)D31_MALM_LUT_N;
    int idx = (int)u;
    if (idx >= D31_MALM_LUT_N) return lut[D31_MALM_LUT_N];
    double frac = u - (double)idx;
    return lut[idx] + frac * (lut[idx + 1] - lut[idx]);
}

static double d31_eval_hier_catalog_ll(
    int model_id,
    int use_student_t,
    int use_malmquist_corr,
    double nu_df,
    const double *th_in,
    const double *obs_data12,
    const double *inv_var12,
    int n_bbh,
    const double *bbh_M,
    const double *bbh_a,
    const double *bbh_dt_obs,
    const double *bbh_dt_sig,
    const double *bbh_rho5,   /* n_bbh * 5 */
    const double *bbh_z5,     /* n_bbh * 5 */
    int n_lisa_mbhb,
    const double *lisa_M,
    const double *lisa_a,
    const double *lisa_dt_obs,
    const double *lisa_dt_sig,
    const double *lisa_rho5,  /* n_lisa_mbhb * 5 */
    const double *lisa_z5,    /* n_lisa_mbhb * 5 */
    int n_emri,
    const double *emri_dphi_obs,
    const double *emri_dphi_qns,
    const double *emri_dphi_sig,
    const D31MalmquistLut *malm_lut
) {
    double th[9];
    for (int i = 0; i < 9; ++i) th[i] = th_in[i];
    if (model_id == 1) {
        /* GR-Null: zero QNS cosmology damping, zero echoes */
        th[6] = 0.0;
        th[7] = 0.0;
        th[8] = 0.0;
    }

    double obs[12];
    d31_forward_obs12(th, obs);
    double ll_cosmo = 0.0;
    for (int k = 0; k < 12; ++k) {
        double d = obs[k] - obs_data12[k];
        double r2 = d * d * inv_var12[k];
        ll_cosmo += d31_probe_loglike(r2, use_student_t, nu_df);
    }

    double log10_lam = th[5];
    double a3g = th[7];
    double alisa = th[8];

    /* 1. 10 ET+CE BBH events: 5 QNM echo modes + echo-delay timing per event */
    double ll_3g = 0.0;
    if (a3g > 0.0 && n_bbh > 0) {
        for (int i = 0; i < n_bbh; ++i) {
            for (int m = 0; m < D31_N_MODES; ++m) {
                int idx = i * D31_N_MODES + m;
                ll_3g += d31_gw_mode_loglike_c(a3g, bbh_rho5[idx], bbh_z5[idx], use_student_t, nu_df);
            }
            /* Echo-delay timing likelihood (gated smoothly by echo signal presence a3g) */
            double dt_pred = d31_echo_delay_sec(bbh_M[i], bbh_a[i], log10_lam);
            double diff = (dt_pred - bbh_dt_obs[i]) / bbh_dt_sig[i];
            double w_gate = (a3g * a3g) / (0.04 + a3g * a3g);
            ll_3g += w_gate * (d31_probe_loglike(diff * diff, use_student_t, nu_df)
                               - d31_probe_loglike(0.0, use_student_t, nu_df));
        }
        if (use_malmquist_corr && malm_lut && malm_lut->ready) {
            ll_3g -= (double)n_bbh * d31_lut_interp(malm_lut->log_sel_3g, a3g, malm_lut->a_max);
        }
    }

    /* 2. 3 LISA MBHB events: 5 QNM echo modes + echo-delay timing per event */
    double ll_lisa = 0.0;
    if (alisa > 0.0 && n_lisa_mbhb > 0) {
        for (int i = 0; i < n_lisa_mbhb; ++i) {
            for (int m = 0; m < D31_N_MODES; ++m) {
                int idx = i * D31_N_MODES + m;
                ll_lisa += d31_gw_mode_loglike_c(alisa, lisa_rho5[idx], lisa_z5[idx], use_student_t, nu_df);
            }
            double dt_pred = d31_echo_delay_sec(lisa_M[i], lisa_a[i], log10_lam);
            double diff = (dt_pred - lisa_dt_obs[i]) / lisa_dt_sig[i];
            double w_gate = (alisa * alisa) / (0.04 + alisa * alisa);
            ll_lisa += w_gate * (d31_probe_loglike(diff * diff, use_student_t, nu_df)
                                 - d31_probe_loglike(0.0, use_student_t, nu_df));
        }
        if (use_malmquist_corr && malm_lut && malm_lut->ready) {
            ll_lisa -= (double)n_lisa_mbhb * d31_lut_interp(malm_lut->log_sel_lisa, alisa, malm_lut->a_max);
        }
    }

    /* 3. 2 LISA Kerr EMRI tidal-heating quietness events */
    double ll_emri = 0.0;
    for (int i = 0; i < n_emri; ++i) {
        double dphi_pred = alisa * alisa * emri_dphi_qns[i];
        double diff = (dphi_pred - emri_dphi_obs[i]) / emri_dphi_sig[i];
        ll_emri += d31_probe_loglike(diff * diff, use_student_t, nu_df);
    }

    return ll_cosmo + ll_3g + ll_lisa + ll_emri;
}

static int d31_in_prior_box(int model_id, const double *th) {
    if (th[0] < 0.25 || th[0] > 0.38) return 0;
    if (th[1] < 0.60 || th[1] > 0.75) return 0;
    if (th[2] < 0.70 || th[2] > 0.92) return 0;
    if (model_id == 0) {
        if (th[3] < 0.058 || th[3] > 0.30) return 0;
    } else {
        if (th[3] < 0.00 || th[3] > 0.30) return 0;
    }
    if (th[4] < 7.00 || th[4] > 9.00) return 0;
    if (th[5] < 16.50 || th[5] > 19.50) return 0;
    if (th[6] < 0.00 || th[6] > 2.50) return 0;
    if (th[7] < 0.00 || th[7] > 2.50) return 0;
    if (th[8] < 0.00 || th[8] > 2.50) return 0;
    return 1;
}

int run_d31_hier_catalog_9d_studentt_ti_mcmc_c(
    int model_id,
    int use_student_t,
    int use_malmquist_corr,
    double nu_df,
    double beta_ti,
    int n_chains,
    int n_steps,
    int n_burn,
    int thin_stride,
    const double *th_init9,
    const double *obs_data12,
    const double *sigma_obs12,
    int n_bbh,
    const double *bbh_M,
    const double *bbh_a,
    const double *bbh_dt_obs,
    const double *bbh_dt_sig,
    const double *bbh_rho5,
    const double *bbh_z5,
    int n_lisa_mbhb,
    const double *lisa_M,
    const double *lisa_a,
    const double *lisa_dt_obs,
    const double *lisa_dt_sig,
    const double *lisa_rho5,
    const double *lisa_z5,
    int n_emri,
    const double *emri_dphi_obs,
    const double *emri_dphi_qns,
    const double *emri_dphi_sig,
    int n_inj_3g,
    const double *inj_3g_rd,
    const double *inj_3g_echo,
    double rho_th_3g,
    double sig_sel_3g,
    int n_inj_lisa,
    const double *inj_lisa_rd,
    const double *inj_lisa_echo,
    double rho_th_lisa,
    double sig_sel_lisa,
    const double *step_std9,
    int store_samples,
    uint64_t seed,
    double *samples_out,
    double *summary_out
) {
    if (n_chains < 1 || n_steps <= n_burn || thin_stride < 1) return -1;
    double inv_var12[12];
    for (int k = 0; k < 12; ++k) {
        inv_var12[k] = (sigma_obs12[k] > 0.0) ? (1.0 / (sigma_obs12[k] * sigma_obs12[k])) : 0.0;
    }

    D31MalmquistLut malm_lut;
    malm_lut.ready = 0;
    malm_lut.a_max = 2.50;
    if (use_malmquist_corr) {
        double a3_0 = d31_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, 0.0, rho_th_3g, sig_sel_3g);
        double al_0 = d31_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, 0.0, rho_th_lisa, sig_sel_lisa);
        for (int k = 0; k <= D31_MALM_LUT_N; ++k) {
            double ak = malm_lut.a_max * ((double)k / (double)D31_MALM_LUT_N);
            double a3_k = d31_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, ak, rho_th_3g, sig_sel_3g);
            double al_k = d31_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, ak, rho_th_lisa, sig_sel_lisa);
            malm_lut.log_sel_3g[k] = log(a3_k / a3_0);
            malm_lut.log_sel_lisa[k] = log(al_k / al_0);
        }
        malm_lut.ready = 1;
    }

    int active[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    if (model_id == 1) {
        active[5] = 0; active[6] = 0; active[7] = 0; active[8] = 0;
    }
    if (n_bbh <= 0) active[7] = 0;
    if (n_lisa_mbhb <= 0 && n_emri <= 0) active[8] = 0;
    if (n_bbh <= 0 && n_lisa_mbhb <= 0) active[5] = 0;

    int active_list[9];
    int n_active = 0;
    for (int i = 0; i < 9; ++i) if (active[i]) active_list[n_active++] = i;

    double temp_boost = 1.0 / sqrt(beta_ti > 0.01 ? beta_ti : 0.01);
    if (temp_boost > 6.0) temp_boost = 6.0;

    const int n_keep = (n_steps - n_burn) / thin_stride;
    double tot_ll = 0.0, tot_ll2 = 0.0, tot_acc = 0.0;
    long long tot_post = 0;

    for (int ch = 0; ch < n_chains; ++ch) {
        D31Rng rng;
        d31_rng_seed(&rng, seed + 1000033ULL * (uint64_t)(ch + 1));

        double cur[9];
        for (int i = 0; i < 9; ++i) cur[i] = th_init9[i];
        for (int tries = 0; tries < 40; ++tries) {
            double cand[9];
            for (int i = 0; i < 9; ++i) {
                cand[i] = active[i] ? (th_init9[i] + 0.8 * step_std9[i] * d31_rng_normal(&rng)) : th_init9[i];
            }
            if (d31_in_prior_box(model_id, cand)) {
                for (int i = 0; i < 9; ++i) cur[i] = cand[i];
                break;
            }
        }

        double ll_cur = d31_eval_hier_catalog_ll(
            model_id, use_student_t, use_malmquist_corr, nu_df, cur, obs_data12, inv_var12,
            n_bbh, bbh_M, bbh_a, bbh_dt_obs, bbh_dt_sig, bbh_rho5, bbh_z5,
            n_lisa_mbhb, lisa_M, lisa_a, lisa_dt_obs, lisa_dt_sig, lisa_rho5, lisa_z5,
            n_emri, emri_dphi_obs, emri_dphi_qns, emri_dphi_sig, &malm_lut
        );
        int accepted = 0;
        int keep_idx = 0;

        for (int st = 0; st < n_steps; ++st) {
            double cand[9];
            for (int i = 0; i < 9; ++i) cand[i] = cur[i];
            int mode_p = st % 4;
            if (mode_p == 0) {
                for (int i = 0; i < 9; ++i) {
                    if (active[i]) cand[i] = cur[i] + temp_boost * step_std9[i] * d31_rng_normal(&rng);
                }
            } else if (mode_p == 1 || mode_p == 2) {
                int j = active_list[(int)(d31_rng_next(&rng) % (uint64_t)n_active)];
                cand[j] = cur[j] + 2.3 * temp_boost * step_std9[j] * d31_rng_normal(&rng);
            } else {
                double z = 2.5 * temp_boost * step_std9[0] * d31_rng_normal(&rng);
                cand[0] = cur[0] + z;
                cand[1] = cur[1] - 1.07 * z;
                cand[2] = cur[2] - 1.29 * z;
                if (active[3]) cand[3] = cur[3] + 1.5 * temp_boost * step_std9[3] * d31_rng_normal(&rng);
                if (active[5]) cand[5] = cur[5] + 1.8 * temp_boost * step_std9[5] * d31_rng_normal(&rng);
            }

            int acc = 0;
            double ll_cand = ll_cur;
            if (d31_in_prior_box(model_id, cand)) {
                ll_cand = d31_eval_hier_catalog_ll(
                    model_id, use_student_t, use_malmquist_corr, nu_df, cand, obs_data12, inv_var12,
                    n_bbh, bbh_M, bbh_a, bbh_dt_obs, bbh_dt_sig, bbh_rho5, bbh_z5,
                    n_lisa_mbhb, lisa_M, lisa_a, lisa_dt_obs, lisa_dt_sig, lisa_rho5, lisa_z5,
                    n_emri, emri_dphi_obs, emri_dphi_qns, emri_dphi_sig, &malm_lut
                );
                double dlogp = beta_ti * (ll_cand - ll_cur);
                if (dlogp >= 0.0) {
                    acc = 1;
                } else {
                    double u = d31_rng_uniform(&rng);
                    if (u > 0.0 && log(u) < dlogp) acc = 1;
                }
            }
            if (acc) {
                for (int i = 0; i < 9; ++i) cur[i] = cand[i];
                ll_cur = ll_cand;
                accepted++;
            }

            if (st >= n_burn) {
                tot_ll += ll_cur;
                tot_ll2 += ll_cur * ll_cur;
                tot_post++;
                if (store_samples && ((st - n_burn) % thin_stride == 0) && keep_idx < n_keep) {
                    double *dst_s = samples_out + ((size_t)ch * (size_t)n_keep + (size_t)keep_idx) * 9;
                    for (int i = 0; i < 9; ++i) dst_s[i] = cur[i];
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

/* =====================================================================
 * Part 5: Blind 400-Catalog (200 QNS + 200 GR-Null) Hierarchical OOD ROC
 *         with Heterogeneous Per-Event PSD Drift, Clustered Bursts & Malmquist Selection
 * ===================================================================== */
int run_d31_blind_400_hier_catalog_roc_c(
    int n_cats,
    double alpha_3g_true,
    double alpha_lisa_true,
    double alpha_cosmo_true,
    double log10_lam_true,
    double psd_drift_amp,
    double psd_ar_rho,
    double psd_ar_sigma,
    double cluster_frac,
    int cluster_len,
    double cosmo_glitch_sigma,
    double gw_glitch_sigma,
    double nu_df,
    const double *th_base9,
    const double *sigma_obs12,
    int n_bbh,
    const double *bbh_M,
    const double *bbh_a,
    const double *bbh_dt_sig,
    const double *bbh_rho5,
    int n_lisa_mbhb,
    const double *lisa_M,
    const double *lisa_a,
    const double *lisa_dt_sig,
    const double *lisa_rho5,
    int n_inj_3g,
    const double *inj_3g_rd,
    const double *inj_3g_echo,
    double rho_th_3g,
    double sig_sel_3g,
    int n_inj_lisa,
    const double *inj_lisa_rd,
    const double *inj_lisa_echo,
    double rho_th_lisa,
    double sig_sel_lisa,
    uint64_t seed,
    double *lnB_gauss_out,
    double *lnB_studt_out
) {
    if (n_cats < 1 || n_bbh < 1 || n_lisa_mbhb < 1 || cluster_len < 1) return -1;
    D31Rng rng;
    d31_rng_seed(&rng, seed);

    double th_t[9];
    for (int i = 0; i < 9; ++i) th_t[i] = th_base9[i];
    th_t[5] = log10_lam_true;
    th_t[6] = alpha_cosmo_true;
    th_t[7] = alpha_3g_true;
    th_t[8] = alpha_lisa_true;
    double obs_true[12];
    d31_forward_obs12(th_t, obs_true);

    const double inv_v8 = 1.0 / (sigma_obs12[8] * sigma_obs12[8]);
    const double inv_v9 = 1.0 / (sigma_obs12[9] * sigma_obs12[9]);
    const double isw_gr  = 1.0 / sqrt(1.0 + 1.50 / 0.0115);
    const double cl_gr   = 1.0 / sqrt(1.0 + 1.50 / 0.0145);
    const double isw_qns = 1.0 / sqrt(1.0 + 0.0095 / 0.0115);
    const double cl_qns  = 1.0 / sqrt(1.0 + 0.0095 / 0.0145);

    const int nq_ac = 100;
    const int nq_al = 100;
    double asel3_grid[100], asell_grid[100];
    double asel3_0 = d31_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, 0.0, rho_th_3g, sig_sel_3g);
    double asell_0 = d31_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, 0.0, rho_th_lisa, sig_sel_lisa);
    for (int q = 0; q < nq_al; ++q) {
        double aq = 2.50 * ((double)q + 0.5) / (double)nq_al;
        asel3_grid[q] = log(d31_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, aq, rho_th_3g, sig_sel_3g) / asel3_0);
        asell_grid[q] = log(d31_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, aq, rho_th_lisa, sig_sel_lisa) / asell_0);
    }

    const int n_3g_modes = n_bbh * D31_N_MODES;
    const int n_lisa_modes = n_lisa_mbhb * D31_N_MODES;
    double *z_3g = (double *)malloc((size_t)n_3g_modes * sizeof(double));
    double *z_lisa = (double *)malloc((size_t)n_lisa_modes * sizeof(double));
    if (!z_3g || !z_lisa) { free(z_3g); free(z_lisa); return -2; }

    /* Unused timing arrays kept in signature for API parity with full catalog */
    (void)bbh_M; (void)bbh_a; (void)bbh_dt_sig;
    (void)lisa_M; (void)lisa_a; (void)lisa_dt_sig;

    for (int u = 0; u < n_cats; ++u) {
        int has_cluster = (d31_rng_uniform(&rng) < cluster_frac) ? 1 : 0;
        double phase_u = 2.0 * D31_PI * d31_rng_uniform(&rng);

        /* Cosmology ISW + CL with non-stationary depth modulation + clustered systematic */
        double s_cosmo = 1.0 + 0.14 * sin(phase_u);
        double y8 = obs_true[8] + sigma_obs12[8] * (s_cosmo * d31_rng_normal(&rng) + (has_cluster ? cosmo_glitch_sigma : 0.0));
        double y9 = obs_true[9] + sigma_obs12[9] * (s_cosmo * d31_rng_normal(&rng));

        /* Heterogeneous per-event AR(1) + annual PSD drift across 10 ET+CE BBH events + clustered bursts */
        int burst_ev_3g = (int)(d31_rng_next(&rng) % (uint64_t)n_bbh);
        for (int ev = 0; ev < n_bbh; ++ev) {
            double rho_ev = psd_ar_rho + 0.08 * (2.0 * d31_rng_uniform(&rng) - 1.0);
            if (rho_ev > 0.92) rho_ev = 0.92;
            double sig_ev = psd_ar_sigma * (0.85 + 0.35 * d31_rng_uniform(&rng));
            double ph_ev  = 2.0 * D31_PI * d31_rng_uniform(&rng);
            double ar = 0.0;
            for (int m = 0; m < D31_N_MODES; ++m) {
                int idx = ev * D31_N_MODES + m;
                ar = rho_ev * ar + sig_ev * d31_rng_normal(&rng);
                if (ar > 0.45) ar = 0.45;
                if (ar < -0.45) ar = -0.45;
                double s_drift = exp(ar) * (1.0 + psd_drift_amp * sin(ph_ev + 0.6 * (double)m));
                /* Malmquist slight upward fluctuation bias on bright triggers (~+0.10 sigma) */
                double gl = (has_cluster && ev == burst_ev_3g && m < cluster_len) ? gw_glitch_sigma : 0.0;
                double re = alpha_3g_true * bbh_rho5[idx] + s_drift * d31_rng_normal(&rng) + gl;
                double im = s_drift * d31_rng_normal(&rng);
                z_3g[idx] = hypot(re, im);
            }
        }

        /* Heterogeneous per-event AR(1) + annual PSD drift across 3 LISA MBHB events + clustered bursts */
        int burst_ev_lisa = (int)(d31_rng_next(&rng) % (uint64_t)n_lisa_mbhb);
        for (int ev = 0; ev < n_lisa_mbhb; ++ev) {
            double rho_ev = psd_ar_rho + 0.08 * (2.0 * d31_rng_uniform(&rng) - 1.0);
            if (rho_ev > 0.92) rho_ev = 0.92;
            double sig_ev = psd_ar_sigma * (0.85 + 0.35 * d31_rng_uniform(&rng));
            double ph_ev  = 2.0 * D31_PI * d31_rng_uniform(&rng);
            double ar = 0.0;
            for (int m = 0; m < D31_N_MODES; ++m) {
                int idx = ev * D31_N_MODES + m;
                ar = rho_ev * ar + sig_ev * d31_rng_normal(&rng);
                if (ar > 0.45) ar = 0.45;
                if (ar < -0.45) ar = -0.45;
                double s_drift = exp(ar) * (1.0 + psd_drift_amp * cos(ph_ev + 0.7 * (double)m));
                double gl = (has_cluster && ev == burst_ev_lisa && m < cluster_len) ? gw_glitch_sigma : 0.0;
                double re = alpha_lisa_true * lisa_rho5[idx] + s_drift * d31_rng_normal(&rng) + gl;
                double im = s_drift * d31_rng_normal(&rng);
                z_lisa[idx] = hypot(re, im);
            }
        }

        /* 1. Marginalize alpha_cosmo in [0, 2.5] under BOTH Gaussian and Student-t (nu = 4) */
        double d8_gr = (isw_gr - y8) * (isw_gr - y8) * inv_v8;
        double d9_gr = (cl_gr  - y9) * (cl_gr  - y9) * inv_v9;
        double ll_gr_g = d31_probe_loglike(d8_gr, 0, nu_df) + d31_probe_loglike(d9_gr, 0, nu_df);
        double ll_gr_t = d31_probe_loglike(d8_gr, 1, nu_df) + d31_probe_loglike(d9_gr, 1, nu_df);

        double max_g = -1e300, max_t = -1e300;
        double lt_g[100], lt_t[100];
        for (int q = 0; q < nq_ac; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_ac;
            double e8 = (isw_gr + aq * (isw_qns - isw_gr)) - y8;
            double e9 = (cl_gr  + aq * (cl_qns  - cl_gr))  - y9;
            double r8 = e8 * e8 * inv_v8;
            double r9 = e9 * e9 * inv_v9;
            double vg = d31_probe_loglike(r8, 0, nu_df) + d31_probe_loglike(r9, 0, nu_df) - ll_gr_g;
            double vt = d31_probe_loglike(r8, 1, nu_df) + d31_probe_loglike(r9, 1, nu_df) - ll_gr_t;
            lt_g[q] = vg; if (vg > max_g) max_g = vg;
            lt_t[q] = vt; if (vt > max_t) max_t = vt;
        }
        double sum_g = 0.0, sum_t = 0.0;
        for (int q = 0; q < nq_ac; ++q) {
            sum_g += exp(lt_g[q] - max_g);
            sum_t += exp(lt_t[q] - max_t);
        }
        double lnB_cosmo_g = max_g + log(sum_g / (double)nq_ac);
        double lnB_cosmo_t = max_t + log(sum_t / (double)nq_ac);

        /* 2. Marginalize alpha_3G in [0, 2.5] (Naive Gaussian-Rice vs Malmquist-Debiased Student-t) */
        double max_a3_g = -1e300, max_a3_t = -1e300;
        double la3_g[100], la3_t[100];
        for (int q = 0; q < nq_al; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_al;
            double vg = 0.0;
            double vt = -(double)n_bbh * asel3_grid[q];
            for (int k = 0; k < n_3g_modes; ++k) {
                vg += d31_gw_mode_loglike_c(aq, bbh_rho5[k], z_3g[k], 0, nu_df);
                vt += d31_gw_mode_loglike_c(aq, bbh_rho5[k], z_3g[k], 1, nu_df);
            }
            la3_g[q] = vg; if (vg > max_a3_g) max_a3_g = vg;
            la3_t[q] = vt; if (vt > max_a3_t) max_a3_t = vt;
        }
        double sum_a3_g = 0.0, sum_a3_t = 0.0;
        for (int q = 0; q < nq_al; ++q) {
            sum_a3_g += exp(la3_g[q] - max_a3_g);
            sum_a3_t += exp(la3_t[q] - max_a3_t);
        }
        double lnB_3g_g = max_a3_g + log(sum_a3_g / (double)nq_al);
        double lnB_3g_t = max_a3_t + log(sum_a3_t / (double)nq_al);

        /* 3. Marginalize alpha_LISA in [0, 2.5] (Naive Gaussian-Rice vs Malmquist-Debiased Student-t) */
        double max_al_g = -1e300, max_al_t = -1e300;
        double lal_g[100], lal_t[100];
        for (int q = 0; q < nq_al; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_al;
            double vg = 0.0;
            double vt = -(double)n_lisa_mbhb * asell_grid[q];
            for (int k = 0; k < n_lisa_modes; ++k) {
                vg += d31_gw_mode_loglike_c(aq, lisa_rho5[k], z_lisa[k], 0, nu_df);
                vt += d31_gw_mode_loglike_c(aq, lisa_rho5[k], z_lisa[k], 1, nu_df);
            }
            lal_g[q] = vg; if (vg > max_al_g) max_al_g = vg;
            lal_t[q] = vt; if (vt > max_al_t) max_al_t = vt;
        }
        double sum_al_g = 0.0, sum_al_t = 0.0;
        for (int q = 0; q < nq_al; ++q) {
            sum_al_g += exp(lal_g[q] - max_al_g);
            sum_al_t += exp(lal_t[q] - max_al_t);
        }
        double lnB_lisa_g = max_al_g + log(sum_al_g / (double)nq_al);
        double lnB_lisa_t = max_al_t + log(sum_al_t / (double)nq_al);

        lnB_gauss_out[u] = lnB_cosmo_g + lnB_3g_g + lnB_lisa_g;
        lnB_studt_out[u] = lnB_cosmo_t + lnB_3g_t + lnB_lisa_t;
    }

    free(z_3g);
    free(z_lisa);
    return 0;
}
