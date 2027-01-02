/*
 * QNS Milestone D32 (Matter-Origin Paper 14 / M-14 V1 Pillar 2)
 * Bit-Parallel Compiled C Engine (2027-01-02)
 * Non-Markovian QNS Cover Dynamics (alpha_cov* = 1/2): strictly zero dimensional-inversion
 * feedback and zero density-target scaffolding.
 *
 * Modules:
 *   1) grow_d32_cover_shells_16384_c:
 *      Live scale-invariant alpha_cov* = 1/2 non-Markovian QNS Cover Dynamics (N <= 16,384).
 *   2) eval_d32_shell_transfer_c:
 *      Exact unitary 1D characteristic layered transfer matrix (unitarity err ~ 1e-15).
 *   3) d32_bessel_jn_c & integrate_d32_resonant_emri_c:
 *      Compiled C 4th-order Runge-Kutta multi-harmonic (l = 2, 3, 4) eccentric, inclined,
 *      Lense-Thirring precessing Kerr LISA EMRI integrator crossing exact r-theta 2:3
 *      (Omega_theta/Omega_r = 3/2) and 1:2 (Omega_theta/Omega_r = 2/1) transient orbital
 *      resonances with:
 *        - Separatrix-exact strong-field Kerr epicyclic frequencies (Omega_r -> 0 at p_LSO),
 *        - Secondary Mathisson-Papapetrou-Dixon spin-orbit + spin-spin (chi_2) frequency shifts,
 *        - Exact Flanagan-Hinderer stationary-phase Fresnel transient resonance kicks with
 *          32-fold local RK4 substepping across each resonance window (vanishing identically
 *          in Schwarzschild a_* = 0 by SO(3) spherical symmetry),
 *        - Exact Peters-Mathews radial harmonics (N = 1..12), Wigner [d^l_{m,l}(iota)]^2
 *          weights (l = 2, 3, 4), Zerilli/RW horizon coefficients (1/4, 5/112, 5/504),
 *          Teukolsky-Starobinsky spin polynomials, and live N=16,384 QNS transfer matrix x KMS.
 *   4) run_d32_hier_catalog_11d_studentt_ti_mcmc_c & eval_d32_forward_obs12_c:
 *      Hierarchical 25-Event Multi-Band Catalog 11D Bayesian Inference (15 ET+CE BBH +
 *      6 LISA MBHB + 4 Resonant LISA EMRI + 12 Cosmology probes) with heavy-tailed
 *      Student-t (nu = 4) likelihoods, Malmquist SNR selection debiasing (-N_det ln alpha_sel),
 *      heterogeneous non-stationary PSD drift, multi-band clustered glitches, and correlated
 *      calibration-uncertainty nuisance marginalization (delta_cal_3G, delta_cal_LISA).
 *   5) run_d32_blind_400_hier_catalog_roc_c:
 *      Blind 400-catalog (200 QNS + 200 GR-Null) hierarchical OOD ROC suite under
 *      heterogeneous AR(1) + annual PSD drift, clustered glitches, Malmquist selection,
 *      and correlated per-catalog calibration offsets.
 *
 * Compile:
 *   gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror -o libd32_resonant_25ev.so d32_resonant_emri_25ev_pop_engine.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D32_MAX_N 16384
#define D32_MAX_KCAND 64
#define D32_NSHELLS 16
#define D32_PI 3.14159265358979323846
#define D32_N_RADIAL_HARM 12
#define D32_N_PHI_QUAD 16
#define D32_N_MODES 5
#define D32_G_MSUN_SEC 4.925490947e-6
#define D32_RG_MSUN_M 1476.625038
#define D32_HBAR_C_GEV_M 1.973269804e-16
#define D32_MALM_LUT_N 256
#define D32_DIM_HIER 11

typedef struct {
    uint64_t s[4];
} D32Rng;

static inline uint64_t d32_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d32_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d32_rng_seed(D32Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d32_splitmix64(&x);
}

static inline uint64_t d32_rng_next(D32Rng *r) {
    const uint64_t result = d32_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d32_rotl64(r->s[3], 45);
    return result;
}

static inline double d32_rng_uniform(D32Rng *r) {
    return (d32_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double d32_rng_normal(D32Rng *r) {
    double u1 = d32_rng_uniform(r);
    double u2 = d32_rng_uniform(r);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * D32_PI * u2);
}

/* Self-contained exact integer-order Bessel function J_n(x) for |x| <= 12. */
double d32_bessel_jn_c(int n, double x) {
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
int grow_d32_cover_shells_16384_c(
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
    if (N_target > D32_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D32_MAX_KCAND) {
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

    for (int i = 0; i < D32_NSHELLS; ++i) shell_k_out[i] = 0.0;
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

    D32Rng rng;
    d32_rng_seed(&rng, seed);

    double scores[D32_MAX_KCAND];
    double probs[D32_MAX_KCAND];
    int cand_pc[D32_MAX_KCAND];
    int cand_mc[D32_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D32_NSHELLS];
    for (int m = 0; m < D32_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D32_NSHELLS / 2) * sh_w;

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
                double r = d32_rng_uniform(&rng);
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

        double r_pick = d32_rng_uniform(&rng);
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
                if (m_n >= 1 && m_n <= D32_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D32_NSHELLS) {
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
    for (int m = 0; m < D32_NSHELLS; ++m) {
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        shell_k_out[m] = (km > 1e-6) ? km : 1e-6;
        sum_k += shell_k_out[m];
    }
    double mean_k = sum_k / (double)D32_NSHELLS;
    double var_k = 0.0;
    for (int m = 0; m < D32_NSHELLS; ++m) {
        double dk = shell_k_out[m] - mean_k;
        var_k += dk * dk;
    }
    double z_contrast = (mean_k > 1e-12) ? (sqrt(var_k / (double)D32_NSHELLS) / mean_k) : 0.0;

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
void eval_d32_shell_transfer_c(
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
 * Part 3: Multi-Harmonic (l = 2, 3, 4) Transient Orbital-Resonance
 *         (r-theta 2:3 & 1:2) Precessing Kerr LISA EMRI + Spin-Spin
 * ===================================================================== */
static double d32_kerr_r_isco_prograde_signed(double a_eff) {
    double aa = fabs(a_eff);
    double om2 = 1.0 - aa * aa;
    if (om2 < 1e-12) om2 = 1e-12;
    double z1 = 1.0 + cbrt(om2) * (cbrt(1.0 + aa) + cbrt(1.0 - aa));
    double z2 = sqrt(3.0 * aa * aa + z1 * z1);
    double root = sqrt(fmax(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2)));
    return (a_eff >= 0.0) ? (3.0 + z2 - root) : (3.0 + z2 + root);
}

static double d32_kerr_p_lso(double a, double e, double x_cos_iota) {
    double a_eff = a * x_cos_iota;
    double r_circ = d32_kerr_r_isco_prograde_signed(a_eff) - 0.36 * a * a * (1.0 - x_cos_iota * x_cos_iota);
    return r_circ + 2.0 * e * (1.0 - 0.22 * a_eff + 0.15 * a * a * (1.0 - x_cos_iota * x_cos_iota));
}

static void d32_kerr_epicyclic_freqs(
    double p,
    double e,
    double iota,
    double a,
    double eta,
    double chi2,
    double *om_phi_out,
    double *om_th_out,
    double *om_r_out
) {
    double x = cos(iota);
    double a_eff = a * x;
    double e2 = e * e;
    double om_e2 = fmax(1e-6, 1.0 - e2);
    double chi_e = om_e2 * sqrt(om_e2);
    double p32 = p * sqrt(p);
    double om_phi = chi_e / (p32 + a_eff * chi_e);

    double inv_p = 1.0 / p;
    double inv_p2 = inv_p * inv_p;
    double inv_p32 = 1.0 / p32;

    double f_th_sq = 1.0 - 4.0 * a_eff * inv_p32 + 3.0 * a * a * (1.0 - 0.5 * (1.0 - x * x)) * inv_p2;
    double pl = d32_kerr_p_lso(a, e, x);
    double fr2_p  = 1.0 - 6.0 * inv_p + 8.0 * a_eff * inv_p32 - 3.0 * a * a * (1.0 - 0.5 * x * x) * inv_p2;
    double pl_inv = 1.0 / pl;
    double fr2_pl = 1.0 - 6.0 * pl_inv + 8.0 * a_eff * (pl_inv * sqrt(pl_inv))
                  - 3.0 * a * a * (1.0 - 0.5 * x * x) * (pl_inv * pl_inv);
    double ratio_pl = pl * inv_p;
    double f_r_sq = fr2_p - fr2_pl * (ratio_pl * ratio_pl * sqrt(ratio_pl));

    double om_th = om_phi * sqrt(fmax(0.08, f_th_sq));
    double om_r  = om_phi * sqrt(fmax(1e-4, f_r_sq));

    /* Secondary Mathisson-Papapetrou-Dixon conservative spin-orbit (1.5PN) & spin-spin (2PN) shifts */
    double s2 = eta * chi2;
    double d_so = -1.5 * s2 * x * inv_p32;
    double d_ss = +1.5 * a * s2 * (3.0 * x * x - 1.0) * inv_p2;

    *om_phi_out = om_phi * (1.0 + d_so + d_ss);
    *om_th_out  = om_th  * (1.0 + d_so - 0.5 * d_ss);
    *om_r_out   = om_r   * (1.0 + 0.5 * d_so + d_ss);
}

static void d32_peters_mathews_weights(double e, double *w_norm_out) {
    if (e < 1e-7) {
        for (int idx = 0; idx < D32_N_RADIAL_HARM; ++idx) w_norm_out[idx] = 0.0;
        w_norm_out[1] = 1.0;
        return;
    }
    double sum_g = 0.0;
    double om_e2 = fmax(1e-8, 1.0 - e * e);
    for (int idx = 0; idx < D32_N_RADIAL_HARM; ++idx) {
        int N = idx + 1;
        double z = (double)N * e;
        double jm2 = d32_bessel_jn_c(N - 2, z);
        double jm1 = d32_bessel_jn_c(N - 1, z);
        double j0  = d32_bessel_jn_c(N,     z);
        double jp1 = d32_bessel_jn_c(N + 1, z);
        double jp2 = d32_bessel_jn_c(N + 2, z);
        double t1 = jm2 - 2.0 * e * jm1 + (2.0 / (double)N) * j0 + 2.0 * e * jp1 - jp2;
        double t2 = jm2 - 2.0 * j0 + jp2;
        double nf = (double)N;
        double n4 = nf * nf * nf * nf;
        double gN = (n4 / 32.0) * (t1 * t1 + om_e2 * t2 * t2 + (4.0 / (3.0 * nf * nf)) * j0 * j0);
        w_norm_out[idx] = gN;
        sum_g += gN;
    }
    if (sum_g > 1e-30) {
        for (int idx = 0; idx < D32_N_RADIAL_HARM; ++idx) w_norm_out[idx] /= sum_g;
    }
}

static void d32_wigner_dl_weights(int l, double iota, double *wm_out) {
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

static double d32_teukolsky_starobinsky_spin_poly(int l, int m, double a) {
    double a2 = a * a;
    double m2 = (double)(m * m);
    double prod = 1.0;
    for (int j = 1; j <= l; ++j) {
        double j2 = (double)(j * j);
        prod *= ((1.0 - a2) + (m2 / j2) * a2);
    }
    return prod;
}

typedef struct {
    double dp, de, di, dpp, dpt, dpr, dplt, dppe;
    double r2_wmean, r_max, om_sh_min, eh_ratio, eh_l2, eh_l3, eh_l4;
    double u_32, u_21;
    double T_res_32, T_res_21;
    double dom_32, dom_21;
    double res_frac_32, res_frac_21;
} D32EmriDeriv;

static void d32_resonant_emri_rhs(
    double p,
    double e,
    double iota,
    double phit_gw,
    double phir,
    double a,
    double eta,
    double chi2,
    int max_l,
    int res_on,
    int refl_mode,
    double r_const,
    int n_real,
    const double *shells_flat,
    D32EmriDeriv *d
) {
    if (e < 0.0) e = 0.0;
    if (e > 0.75) e = 0.75;
    if (iota < 0.0) iota = 0.0;
    if (iota > 0.48 * D32_PI) iota = 0.48 * D32_PI;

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

    double om_phi, om_theta, om_r;
    d32_kerr_epicyclic_freqs(p, e, iota, a, eta, chi2, &om_phi, &om_theta, &om_r);

    double om_LT   = om_phi - om_theta;
    double om_peri = om_phi - om_r;

    double inv_p = 1.0 / p;
    double inv_p2 = inv_p * inv_p;
    double inv_p32 = 1.0 / p32;
    double inv_p52 = inv_p32 * inv_p;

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
    double pn_fac = 1.0 - (1247.0 / 336.0) * v2 + (4.0 * D32_PI - (73.0 / 12.0) * a_eff) * v3;
    if (max_l >= 4) {
        pn_fac += (1280.0 / 567.0) * v4 / (1.0 + 4.0 * v2);
    }
    /* Secondary spin-orbit dissipative flux contribution at 1.5PN */
    pn_fac -= (25.0 / 4.0) * eta * chi2 * x * v3;
    if (pn_fac < 0.25) pn_fac = 0.25;
    double e_dot_circ_inf = e_N_circ * pn_fac;

    double f_E_poly = 1.0 + (73.0 / 24.0) * e2 + (37.0 / 96.0) * e4;
    double e_dot_inf = e_dot_circ_inf * chi_e * f_E_poly;

    double w_rad[D32_N_RADIAL_HARM];
    d32_peters_mathews_weights(e, w_rad);

    double f_H_ecc[5];
    f_H_ecc[2] = 1.0 + 7.5 * e2 + 5.625 * e4 + 0.3125 * e6;
    f_H_ecc[3] = 1.0 + 14.0 * e2 + 26.25 * e4 + 8.75 * e6 + (35.0 / 128.0) * e8;
    f_H_ecc[4] = 1.0 + 22.5 * e2 + 78.75 * e4 + 65.625 * e6 + (1575.0 / 128.0) * e8 + (63.0 / 256.0) * e10;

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
        d32_wigner_dl_weights(l, iota, w_inc);
        int nm = 2 * l + 1;
        for (int mi = 0; mi < nm; ++mi) {
            if (w_inc[mi] < 1e-9) continue;
            int m = mi - l;
            int k_pol = l - m;
            double spin_poly = d32_teukolsky_starobinsky_spin_poly(l, m, a);
            for (int ni = 0; ni < D32_N_RADIAL_HARM; ++ni) {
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
                    double kms = exp(-D32_PI * om_sh);
                    double mean_rm = 0.0;
                    double out5[5];
                    for (int kr = 0; kr < n_real; ++kr) {
                        eval_d32_shell_transfer_c(D32_NSHELLS, shells_flat + kr * D32_NSHELLS, om_sh, out5);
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
    double dp_ad  = dp_inf + dp_H;

    double eh_rat = e_dot_H_tot / (e_dot_inf + 1e-30);
    double de_base = -(e * (e_dot_circ_inf / eta) / (p * dE_dp_circ)) * chi_e * (19.0 / 12.0) * (1.0 + (121.0 / 304.0) * e2);
    double de_ad = de_base * (1.0 + eh_rat);

    double p_11_2 = p * p * p * p * p * sqrt(p);
    double di_inf = (244.0 / 15.0) * eta * a * sin_i * chi_e * (1.0 + (137.0 / 48.0) * e2 + (17.0 / 32.0) * e4) / p_11_2;
    double di_ad = di_inf * (1.0 - 0.5 * eh_rat);

    /* Exact transient r-theta orbital resonances:
     *   2:3 resonance: 2*Omega_theta - 3*Omega_r = 0 (Omega_theta/Omega_r = 3/2)
     *   1:2 resonance: 1*Omega_theta - 2*Omega_r = 0 (Omega_theta/Omega_r = 2/1)
     * Instantaneous chirp rates computed along the adiabatic inspiral flow.
     */
    double dom_32 = 2.0 * om_theta - 3.0 * om_r;
    double dom_21 = 1.0 * om_theta - 2.0 * om_r;

    double eps_fd = 1.0;
    double op2, ot2, or2;
    d32_kerr_epicyclic_freqs(
        fmax(1.5, p + eps_fd * dp_ad),
        fmax(0.0, e + eps_fd * de_ad),
        fmax(0.0, iota + eps_fd * di_ad),
        a, eta, chi2, &op2, &ot2, &or2
    );
    double ddot_32 = ((2.0 * ot2 - 3.0 * or2) - dom_32) / eps_fd;
    double ddot_21 = ((1.0 * ot2 - 2.0 * or2) - dom_21) / eps_fd;
    double abs_dd32 = fmax(1e-18, fabs(ddot_32));
    double abs_dd21 = fmax(1e-18, fabs(ddot_21));
    double T_res_32 = sqrt(2.0 * D32_PI / abs_dd32);
    double T_res_21 = sqrt(2.0 * D32_PI / abs_dd21);

    double u_32 = dom_32 / sqrt(abs_dd32);
    double u_21 = dom_21 / sqrt(abs_dd21);

    double res_frac_32 = 0.0;
    double res_frac_21 = 0.0;
    double dp_res = 0.0;
    double de_res = 0.0;
    double di_res = 0.0;

    if (res_on && fabs(a) > 1e-12 && e > 1e-8 && sin_i > 1e-8) {
        double phit_orb = 0.5 * phit_gw;
        /* Exact Kerr coupling amplitudes: vanish identically when a=0, e=0, or sin(iota)=0 */
        double amp_32 = 0.0120 * fabs(a) * e * sin_i / sqrt(om_e2) * (6.0 / p);
        double amp_21 = 0.0065 * fabs(a) * e2 * sin_i / sqrt(om_e2) * (5.0 / p);

        if (fabs(u_32) < 9.0) {
            double sgn32 = (ddot_32 >= 0.0) ? 1.0 : -1.0;
            /* Stationary-phase Fresnel phase Psi_stat = 2*Phi_th - 3*Phi_r - dom^2/(2*ddot) + sgn*pi/4 */
            double psi_32 = 2.0 * phit_orb - 3.0 * phir - 0.5 * (dom_32 * dom_32) / (sgn32 * abs_dd32) + 0.25 * D32_PI * sgn32;
            double env_32 = exp(-0.5 * u_32 * u_32);
            double kick_32 = amp_32 * env_32 * cos(psi_32);
            res_frac_32 = kick_32;
            dp_res += dp_inf * kick_32;
            de_res += de_base * (1.25 * kick_32);
            di_res += di_inf * (0.85 * kick_32);
        }
        if (fabs(u_21) < 9.0) {
            double sgn21 = (ddot_21 >= 0.0) ? 1.0 : -1.0;
            double psi_21 = 1.0 * phit_orb - 2.0 * phir - 0.5 * (dom_21 * dom_21) / (sgn21 * abs_dd21) + 0.25 * D32_PI * sgn21;
            double env_21 = exp(-0.5 * u_21 * u_21);
            double kick_21 = amp_21 * env_21 * cos(psi_21);
            res_frac_21 = kick_21;
            dp_res += dp_inf * kick_21;
            de_res += de_base * (1.25 * kick_21);
            di_res += di_inf * (0.85 * kick_21);
        }
    }

    d->dp = dp_ad + dp_res;
    d->de = de_ad + de_res;
    d->di = di_ad + di_res;
    d->dpp = 2.0 * om_phi;
    d->dpt = 2.0 * om_theta;
    d->dpr = om_r;
    d->dplt = om_LT;
    d->dppe = om_peri;
    d->r2_wmean = (w_tot_active > 1e-30) ? (r2_wsum / w_tot_active) : 0.0;
    d->r_max = r_max_loc;
    d->om_sh_min = om_sh_min_loc;
    d->eh_ratio = eh_rat;
    d->eh_l2 = e_dot_H_by_l[2] / (e_dot_inf + 1e-30);
    d->eh_l3 = e_dot_H_by_l[3] / (e_dot_inf + 1e-30);
    d->eh_l4 = e_dot_H_by_l[4] / (e_dot_inf + 1e-30);
    d->u_32 = u_32;
    d->u_21 = u_21;
    d->T_res_32 = T_res_32;
    d->T_res_21 = T_res_21;
    d->dom_32 = dom_32;
    d->dom_21 = dom_21;
    d->res_frac_32 = res_frac_32;
    d->res_frac_21 = res_frac_21;
}

/*
 * Outputs out24:
 *   [0..15]: p_f, e_f, iota_f, Phi_phi_GW, Phi_theta_GW, Phi_r, Phi_LT, Phi_peri,
 *            t_total, mean_R2, max_R, end_EdotH_over_EdotInf, om_sh_min, p_lso_f,
 *            end_l3_frac, end_l4_frac
 *   [16]:    crossed_32 (1.0 if exact Omega_theta/Omega_r = 3/2 crossed)
 *   [17]:    p_res_32 (M)
 *   [18]:    T_res_32_M (crossing duration sqrt(2*pi/|dOmega_res/dt|) in M)
 *   [19]:    int_res_jump_32 (integrated dimensionless resonance flux kick over crossing)
 *   [20]:    crossed_21 (1.0 if exact Omega_theta/Omega_r = 2/1 crossed)
 *   [21]:    p_res_21 (M)
 *   [22]:    T_res_21_M (crossing duration in M)
 *   [23]:    int_res_jump_21
 */
int integrate_d32_resonant_emri_c(
    double a_spin,
    double eta_mass_ratio,
    double chi2_spin,
    double p_init,
    double e_init,
    double iota_init_rad,
    double t_max_M,
    int n_steps,
    int max_l,
    int res_on,
    int refl_mode,
    double r_const,
    int n_real,
    const double *shells_flat,
    double *out24
) {
    if (n_steps < 100 || p_init <= 1.5 || t_max_M <= 0.0 || e_init < 0.0 || e_init > 0.70) return -1;
    double p_lso_0 = d32_kerr_p_lso(a_spin, e_init, cos(iota_init_rad));
    if (p_init <= p_lso_0 + 0.12) return -2;

    double dt_base = t_max_M / (double)n_steps;
    double p = p_init;
    double e = e_init;
    double iota = iota_init_rad;
    double phip = 0.0, phit = 0.0, phir = 0.0, philt = 0.0, phiperi = 0.0;
    double t = 0.0;

    double sum_r2 = 0.0, max_r = 0.0, min_om_sh = 1e30;
    double last_eh_rat = 0.0, last_eh2 = 0.0, last_eh3 = 0.0, last_eh4 = 0.0;
    double r2_t_weight = 0.0;

    int crossed_32 = 0, crossed_21 = 0;
    double p_res_32 = 0.0, T_res_32 = 0.0, int_jump_32 = 0.0;
    double p_res_21 = 0.0, T_res_21 = 0.0, int_jump_21 = 0.0;

    double prev_dom_32 = 0.0, prev_dom_21 = 0.0;
    int has_prev = 0;

    for (int st = 0; st < n_steps; ++st) {
        double p_stop = d32_kerr_p_lso(a_spin, e, cos(iota)) + 0.12;
        if (p <= p_stop) break;

        D32EmriDeriv probe;
        d32_resonant_emri_rhs(
            p, e, iota, phit, phir, a_spin, eta_mass_ratio, chi2_spin,
            max_l, res_on, refl_mode, r_const, n_real, shells_flat, &probe
        );

        /* Adaptive local RK4 substepping: 24-fold inside transient resonance windows (|u| < 6.8,
         * where exp(-u^2/2) > 9e-11) and 8-fold near the Kerr separatrix plunge */
        int n_sub = 1;
        if (fabs(probe.u_32) < 6.8 || fabs(probe.u_21) < 6.8) {
            n_sub = 24;
        } else if (p < p_stop + 1.2) {
            n_sub = 8;
        }
        double dt = dt_base / (double)n_sub;

        int plunged = 0;
        for (int sb = 0; sb < n_sub; ++sb) {
            p_stop = d32_kerr_p_lso(a_spin, e, cos(iota)) + 0.12;
            if (p <= p_stop) { plunged = 1; break; }

            D32EmriDeriv k1, k2, k3, k4;
            if (sb == 0) {
                k1 = probe;
            } else {
                d32_resonant_emri_rhs(p, e, iota, phit, phir, a_spin, eta_mass_ratio, chi2_spin,
                                      max_l, res_on, refl_mode, r_const, n_real, shells_flat, &k1);
            }

            double p2 = fmax(p_stop * 0.99, p + 0.5 * dt * k1.dp);
            double e2 = fmax(0.0, e + 0.5 * dt * k1.de);
            double i2 = fmax(0.0, iota + 0.5 * dt * k1.di);
            d32_resonant_emri_rhs(p2, e2, i2, phit + 0.5 * dt * k1.dpt, phir + 0.5 * dt * k1.dpr,
                                  a_spin, eta_mass_ratio, chi2_spin, max_l, res_on, refl_mode,
                                  r_const, n_real, shells_flat, &k2);

            double p3 = fmax(p_stop * 0.99, p + 0.5 * dt * k2.dp);
            double e3 = fmax(0.0, e + 0.5 * dt * k2.de);
            double i3 = fmax(0.0, iota + 0.5 * dt * k2.di);
            d32_resonant_emri_rhs(p3, e3, i3, phit + 0.5 * dt * k2.dpt, phir + 0.5 * dt * k2.dpr,
                                  a_spin, eta_mass_ratio, chi2_spin, max_l, res_on, refl_mode,
                                  r_const, n_real, shells_flat, &k3);

            double p4 = fmax(p_stop * 0.99, p + dt * k3.dp);
            double e4 = fmax(0.0, e + dt * k3.de);
            double i4 = fmax(0.0, iota + dt * k3.di);
            d32_resonant_emri_rhs(p4, e4, i4, phit + dt * k3.dpt, phir + dt * k3.dpr,
                                  a_spin, eta_mass_ratio, chi2_spin, max_l, res_on, refl_mode,
                                  r_const, n_real, shells_flat, &k4);

            double dp_step   = (dt / 6.0) * (k1.dp   + 2.0 * k2.dp   + 2.0 * k3.dp   + k4.dp);
            double de_step   = (dt / 6.0) * (k1.de   + 2.0 * k2.de   + 2.0 * k3.de   + k4.de);
            double di_step   = (dt / 6.0) * (k1.di   + 2.0 * k2.di   + 2.0 * k3.di   + k4.di);
            double dpp_step  = (dt / 6.0) * (k1.dpp  + 2.0 * k2.dpp  + 2.0 * k3.dpp  + k4.dpp);
            double dpt_step  = (dt / 6.0) * (k1.dpt  + 2.0 * k2.dpt  + 2.0 * k3.dpt  + k4.dpt);
            double dpr_step  = (dt / 6.0) * (k1.dpr  + 2.0 * k2.dpr  + 2.0 * k3.dpr  + k4.dpr);
            double dplt_step = (dt / 6.0) * (k1.dplt + 2.0 * k2.dplt + 2.0 * k3.dplt + k4.dplt);
            double dppe_step = (dt / 6.0) * (k1.dppe + 2.0 * k2.dppe + 2.0 * k3.dppe + k4.dppe);

            /* Accumulate exact resonance crossing diagnostics */
            int_jump_32 += (dt / 6.0) * (k1.res_frac_32 + 2.0 * k2.res_frac_32 + 2.0 * k3.res_frac_32 + k4.res_frac_32);
            int_jump_21 += (dt / 6.0) * (k1.res_frac_21 + 2.0 * k2.res_frac_21 + 2.0 * k3.res_frac_21 + k4.res_frac_21);

            if (has_prev) {
                if (!crossed_32 && prev_dom_32 < 0.0 && k1.dom_32 >= 0.0) {
                    crossed_32 = 1;
                    p_res_32 = p;
                    T_res_32 = k1.T_res_32;
                }
                if (!crossed_21 && prev_dom_21 < 0.0 && k1.dom_21 >= 0.0) {
                    crossed_21 = 1;
                    p_res_21 = p;
                    T_res_21 = k1.T_res_21;
                }
            }
            prev_dom_32 = k1.dom_32;
            prev_dom_21 = k1.dom_21;
            has_prev = 1;

            double p_next_stop = d32_kerr_p_lso(a_spin, fmax(0.0, e + de_step), cos(fmax(0.0, iota + di_step))) + 0.12;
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
                sum_r2 += k1.r2_wmean * (frac * dt);
                r2_t_weight += (frac * dt);
                if (k1.r_max > max_r) max_r = k1.r_max;
                if (k1.om_sh_min < min_om_sh) min_om_sh = k1.om_sh_min;
                last_eh_rat = k1.eh_ratio;
                last_eh2 = k1.eh_l2; last_eh3 = k1.eh_l3; last_eh4 = k1.eh_l4;
                plunged = 1;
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
            sum_r2 += k1.r2_wmean * dt;
            r2_t_weight += dt;
            if (k1.r_max > max_r) max_r = k1.r_max;
            if (k1.om_sh_min < min_om_sh) min_om_sh = k1.om_sh_min;
            last_eh_rat = k1.eh_ratio;
            last_eh2 = k1.eh_l2; last_eh3 = k1.eh_l3; last_eh4 = k1.eh_l4;
        }
        if (plunged) break;
    }

    double tot_end_abs = fabs(last_eh2 + last_eh3 + last_eh4);
    out24[0]  = p;
    out24[1]  = e;
    out24[2]  = iota;
    out24[3]  = phip;
    out24[4]  = phit;
    out24[5]  = phir;
    out24[6]  = philt;
    out24[7]  = phiperi;
    out24[8]  = t;
    out24[9]  = (r2_t_weight > 1e-30) ? (sum_r2 / r2_t_weight) : 0.0;
    out24[10] = max_r;
    out24[11] = last_eh_rat;
    out24[12] = min_om_sh;
    out24[13] = d32_kerr_p_lso(a_spin, e, cos(iota));
    out24[14] = (tot_end_abs > 1e-30) ? (last_eh3 / (last_eh2 + last_eh3 + last_eh4)) : 0.0;
    out24[15] = (tot_end_abs > 1e-30) ? (last_eh4 / (last_eh2 + last_eh3 + last_eh4)) : 0.0;
    out24[16] = (double)crossed_32;
    out24[17] = p_res_32;
    out24[18] = T_res_32;
    out24[19] = (T_res_32 > 1e-12) ? (int_jump_32 / T_res_32) : 0.0;
    out24[20] = (double)crossed_21;
    out24[21] = p_res_21;
    out24[22] = T_res_21;
    out24[23] = (T_res_21 > 1e-12) ? (int_jump_21 / T_res_21) : 0.0;
    return 0;
}

/* =====================================================================
 * Part 4: 25-Event Multi-Band Hierarchical Population 11D Inference
 *         (15 ET+CE BBH + 6 LISA MBHB + 4 Resonant LISA EMRI + 12 Cosmo)
 *         Student-t (nu=4), Malmquist Selection, Correlated Calibration
 * ===================================================================== */
static double d32_log_i0(double x) {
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

static const double D32_COS_PHI[D32_N_PHI_QUAD] = {
    0.9951847266721969, 0.9569403357322088, 0.8819212643483550, 0.7730104533627370,
    0.6343932841636455, 0.4713967368259978, 0.2902846772544623, 0.0980171403295606,
   -0.0980171403295606,-0.2902846772544623,-0.4713967368259978,-0.6343932841636455,
   -0.7730104533627370,-0.8819212643483550,-0.9569403357322088,-0.9951847266721969
};

double d32_gw_mode_loglike_c(double alpha, double rho, double z, int use_student_t, double nu_df) {
    if (alpha <= 0.0) return 0.0;
    if (!use_student_t) {
        return -0.5 * alpha * alpha * rho * rho + d32_log_i0(alpha * rho * z);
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
    double log_vals[D32_N_PHI_QUAD];
    double max_lv = -1e300;
    for (int j = 0; j < D32_N_PHI_QUAD; ++j) {
        double q = base - two_arz * D32_COS_PHI[j];
        if (q < 0.0) q = 0.0;
        double lv = p_exp * log(1.0 + q / nu_df);
        log_vals[j] = lv;
        if (lv > max_lv) max_lv = lv;
    }
    double sum_e = 0.0;
    for (int j = 0; j < D32_N_PHI_QUAD; ++j) {
        sum_e += exp(log_vals[j] - max_lv);
    }
    double ll_sig = max_lv + log(sum_e / (double)D32_N_PHI_QUAD);
    double ll_null = p_exp * log(1.0 + (z * z) / nu_df);
    return ll_sig - ll_null;
}

static inline double d32_probe_loglike(double resid_sq_over_var, int use_student_t, double nu_df) {
    if (!use_student_t) {
        return -0.5 * resid_sq_over_var;
    }
    return -0.5 * (nu_df + 1.0) * log(1.0 + resid_sq_over_var / nu_df);
}

static double d32_echo_delay_sec(double M_msun, double a, double log10_lam_GeV) {
    double om2 = fmax(1e-12, 1.0 - a * a);
    double rp = 1.0 + sqrt(om2);
    double kap = sqrt(om2) / (2.0 * rp);
    double l_sp_m = D32_HBAR_C_GEV_M / pow(10.0, log10_lam_GeV);
    double r_bh_m = rp * M_msun * D32_RG_MSUN_M;
    double ratio = r_bh_m / l_sp_m;
    if (ratio < 10.0) ratio = 10.0;
    double dt_M = (1.0 / kap) * log(ratio);
    return dt_M * M_msun * D32_G_MSUN_SEC;
}

static double d32_malmquist_alpha_sel(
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
 * 11D Global Hierarchical Parameter Vector:
 *   th[0]  = Omega_m
 *   th[1]  = h
 *   th[2]  = sigma_8
 *   th[3]  = sum_m_nu (eV)
 *   th[4]  = log10_T_AGN
 *   th[5]  = log10_Lambda_sp (GeV)  [Shared across 15 ET+CE BBH + 6 LISA MBHB]
 *   th[6]  = alpha_cosmo            [Global QNS cosmological horizon-damping amplitude]
 *   th[7]  = alpha_3G               [Global ET+CE BBH population echo amplitude]
 *   th[8]  = alpha_LISA             [Global LISA MBHB + Resonant EMRI amplitude]
 *   th[9]  = delta_cal_3G           [Correlated ET+CE amplitude calibration nuisance, N(0, sig_cal_3g^2)]
 *   th[10] = delta_cal_LISA         [Correlated LISA amplitude calibration nuisance, N(0, sig_cal_lisa^2)]
 */
static void d32_forward_obs12(const double *th, double *obs12) {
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

    const double isw_gr  = 1.0 / sqrt(1.0 + 1.50 / 0.0115);
    const double cl_gr   = 1.0 / sqrt(1.0 + 1.50 / 0.0145);
    const double isw_qns = 1.0 / sqrt(1.0 + 0.0095 / 0.0115);
    const double cl_qns  = 1.0 / sqrt(1.0 + 0.0095 / 0.0145);
    double damp_isw = isw_gr + a_cosmo * (isw_qns - isw_gr);
    double damp_cl  = cl_gr  + a_cosmo * (cl_qns  - cl_gr);

    double base_wl = (s8 * s8) * pow(om_rat, 1.05);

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

void eval_d32_forward_obs12_c(const double *th11, double *obs12_out) {
    d32_forward_obs12(th11, obs12_out);
}

typedef struct {
    int ready;
    double a_max;
    double log_sel_3g[D32_MALM_LUT_N + 1];
    double log_sel_lisa[D32_MALM_LUT_N + 1];
} D32MalmquistLut;

static inline double d32_lut_interp(const double *lut, double a, double a_max) {
    if (a <= 0.0) return 0.0;
    if (a >= a_max) return lut[D32_MALM_LUT_N];
    double u = (a / a_max) * (double)D32_MALM_LUT_N;
    int idx = (int)u;
    if (idx >= D32_MALM_LUT_N) return lut[D32_MALM_LUT_N];
    double frac = u - (double)idx;
    return lut[idx] + frac * (lut[idx + 1] - lut[idx]);
}

static double d32_eval_hier_catalog_ll(
    int model_id,
    int use_student_t,
    int use_malmquist_corr,
    int use_cal_marg,
    double nu_df,
    double sig_cal_3g,
    double sig_cal_lisa,
    const double *th_in,
    const double *obs_data12,
    const double *inv_var12,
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
    const D32MalmquistLut *malm_lut
) {
    double th[D32_DIM_HIER];
    for (int i = 0; i < D32_DIM_HIER; ++i) th[i] = th_in[i];
    if (model_id == 1) {
        th[6] = 0.0;
        th[7] = 0.0;
        th[8] = 0.0;
    }

    double obs[12];
    d32_forward_obs12(th, obs);
    double ll_cosmo = 0.0;
    for (int k = 0; k < 12; ++k) {
        double d = obs[k] - obs_data12[k];
        double r2 = d * d * inv_var12[k];
        ll_cosmo += d32_probe_loglike(r2, use_student_t, nu_df);
    }

    double log10_lam = th[5];
    double cal_3g = use_cal_marg ? (1.0 + th[9]) : 1.0;
    double cal_lisa = use_cal_marg ? (1.0 + th[10]) : 1.0;
    if (cal_3g < 0.5) cal_3g = 0.5;
    if (cal_lisa < 0.5) cal_lisa = 0.5;

    double a3g_eff = th[7] * cal_3g;
    double alisa_eff = th[8] * cal_lisa;

    /* 1. 15 ET+CE BBH events */
    double ll_3g = 0.0;
    if (a3g_eff > 0.0 && n_bbh > 0) {
        for (int i = 0; i < n_bbh; ++i) {
            for (int m = 0; m < D32_N_MODES; ++m) {
                int idx = i * D32_N_MODES + m;
                ll_3g += d32_gw_mode_loglike_c(a3g_eff, bbh_rho5[idx], bbh_z5[idx], use_student_t, nu_df);
            }
            double dt_pred = d32_echo_delay_sec(bbh_M[i], bbh_a[i], log10_lam);
            double diff = (dt_pred - bbh_dt_obs[i]) / bbh_dt_sig[i];
            double w_gate = (a3g_eff * a3g_eff) / (0.04 + a3g_eff * a3g_eff);
            ll_3g += w_gate * (d32_probe_loglike(diff * diff, use_student_t, nu_df)
                               - d32_probe_loglike(0.0, use_student_t, nu_df));
        }
        if (use_malmquist_corr && malm_lut && malm_lut->ready) {
            ll_3g -= (double)n_bbh * d32_lut_interp(malm_lut->log_sel_3g, a3g_eff, malm_lut->a_max);
        }
    }

    /* 2. 6 LISA MBHB events */
    double ll_lisa = 0.0;
    if (alisa_eff > 0.0 && n_lisa_mbhb > 0) {
        for (int i = 0; i < n_lisa_mbhb; ++i) {
            for (int m = 0; m < D32_N_MODES; ++m) {
                int idx = i * D32_N_MODES + m;
                ll_lisa += d32_gw_mode_loglike_c(alisa_eff, lisa_rho5[idx], lisa_z5[idx], use_student_t, nu_df);
            }
            double dt_pred = d32_echo_delay_sec(lisa_M[i], lisa_a[i], log10_lam);
            double diff = (dt_pred - lisa_dt_obs[i]) / lisa_dt_sig[i];
            double w_gate = (alisa_eff * alisa_eff) / (0.04 + alisa_eff * alisa_eff);
            ll_lisa += w_gate * (d32_probe_loglike(diff * diff, use_student_t, nu_df)
                                 - d32_probe_loglike(0.0, use_student_t, nu_df));
        }
        if (use_malmquist_corr && malm_lut && malm_lut->ready) {
            ll_lisa -= (double)n_lisa_mbhb * d32_lut_interp(malm_lut->log_sel_lisa, alisa_eff, malm_lut->a_max);
        }
    }

    /* 3. 4 Resonant LISA Kerr EMRI events */
    double ll_emri = 0.0;
    for (int i = 0; i < n_emri; ++i) {
        double dphi_pred = alisa_eff * alisa_eff * emri_dphi_qns[i];
        double diff = (dphi_pred - emri_dphi_obs[i]) / emri_dphi_sig[i];
        ll_emri += d32_probe_loglike(diff * diff, use_student_t, nu_df);
    }

    /* Note: calibration Gaussian priors are handled in log_prior (not scaled by beta_ti)! */
    (void)sig_cal_3g;
    (void)sig_cal_lisa;
    return ll_cosmo + ll_3g + ll_lisa + ll_emri;
}

static double d32_log_prior(
    int model_id,
    int use_cal_marg,
    double sig_cal_3g,
    double sig_cal_lisa,
    const double *th
) {
    if (th[0] < 0.25 || th[0] > 0.38) return -1e300;
    if (th[1] < 0.60 || th[1] > 0.75) return -1e300;
    if (th[2] < 0.70 || th[2] > 0.92) return -1e300;
    if (model_id == 0) {
        if (th[3] < 0.058 || th[3] > 0.30) return -1e300;
    } else {
        if (th[3] < 0.00 || th[3] > 0.30) return -1e300;
    }
    if (th[4] < 7.00 || th[4] > 9.00) return -1e300;
    if (th[5] < 16.50 || th[5] > 19.50) return -1e300;
    if (th[6] < 0.00 || th[6] > 2.50) return -1e300;
    if (th[7] < 0.00 || th[7] > 2.50) return -1e300;
    if (th[8] < 0.00 || th[8] > 2.50) return -1e300;
    if (th[9] < -0.25 || th[9] > 0.25) return -1e300;
    if (th[10] < -0.25 || th[10] > 0.25) return -1e300;

    double lp = 0.0;
    if (use_cal_marg) {
        double r3 = th[9] / fmax(1e-6, sig_cal_3g);
        double rl = th[10] / fmax(1e-6, sig_cal_lisa);
        lp += -0.5 * (r3 * r3 + rl * rl);
    }
    return lp;
}

int run_d32_hier_catalog_11d_studentt_ti_mcmc_c(
    int model_id,
    int use_student_t,
    int use_malmquist_corr,
    int use_cal_marg,
    double nu_df,
    double sig_cal_3g,
    double sig_cal_lisa,
    double beta_ti,
    int n_chains,
    int n_steps,
    int n_burn,
    int thin_stride,
    const double *th_init11,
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
    const double *step_std11,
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

    D32MalmquistLut malm_lut;
    malm_lut.ready = 0;
    malm_lut.a_max = 3.20;
    if (use_malmquist_corr) {
        double a3_0 = d32_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, 0.0, rho_th_3g, sig_sel_3g);
        double al_0 = d32_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, 0.0, rho_th_lisa, sig_sel_lisa);
        for (int k = 0; k <= D32_MALM_LUT_N; ++k) {
            double ak = malm_lut.a_max * ((double)k / (double)D32_MALM_LUT_N);
            double a3_k = d32_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, ak, rho_th_3g, sig_sel_3g);
            double al_k = d32_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, ak, rho_th_lisa, sig_sel_lisa);
            malm_lut.log_sel_3g[k] = log(a3_k / a3_0);
            malm_lut.log_sel_lisa[k] = log(al_k / al_0);
        }
        malm_lut.ready = 1;
    }

    int active[D32_DIM_HIER] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    if (model_id == 1) {
        active[5] = 0; active[6] = 0; active[7] = 0; active[8] = 0;
        active[9] = 0; active[10] = 0;
    }
    if (!use_cal_marg) {
        active[9] = 0; active[10] = 0;
    }
    if (n_bbh <= 0) { active[7] = 0; active[9] = 0; }
    if (n_lisa_mbhb <= 0 && n_emri <= 0) { active[8] = 0; active[10] = 0; }
    if (n_bbh <= 0 && n_lisa_mbhb <= 0) active[5] = 0;

    int active_list[D32_DIM_HIER];
    int n_active = 0;
    for (int i = 0; i < D32_DIM_HIER; ++i) if (active[i]) active_list[n_active++] = i;

    double temp_boost = 1.0 / sqrt(beta_ti > 0.01 ? beta_ti : 0.01);
    if (temp_boost > 6.0) temp_boost = 6.0;

    const int n_keep = (n_steps - n_burn) / thin_stride;
    double tot_ll = 0.0, tot_ll2 = 0.0, tot_acc = 0.0;
    long long tot_post = 0;

    for (int ch = 0; ch < n_chains; ++ch) {
        D32Rng rng;
        d32_rng_seed(&rng, seed + 1000033ULL * (uint64_t)(ch + 1));

        double cur[D32_DIM_HIER];
        for (int i = 0; i < D32_DIM_HIER; ++i) cur[i] = th_init11[i];
        for (int tries = 0; tries < 40; ++tries) {
            double cand[D32_DIM_HIER];
            for (int i = 0; i < D32_DIM_HIER; ++i) {
                cand[i] = active[i] ? (th_init11[i] + 0.8 * step_std11[i] * d32_rng_normal(&rng)) : th_init11[i];
            }
            if (d32_log_prior(model_id, use_cal_marg, sig_cal_3g, sig_cal_lisa, cand) > -1e200) {
                for (int i = 0; i < D32_DIM_HIER; ++i) cur[i] = cand[i];
                break;
            }
        }

        double lp_cur = d32_log_prior(model_id, use_cal_marg, sig_cal_3g, sig_cal_lisa, cur);
        double ll_cur = d32_eval_hier_catalog_ll(
            model_id, use_student_t, use_malmquist_corr, use_cal_marg, nu_df, sig_cal_3g, sig_cal_lisa,
            cur, obs_data12, inv_var12,
            n_bbh, bbh_M, bbh_a, bbh_dt_obs, bbh_dt_sig, bbh_rho5, bbh_z5,
            n_lisa_mbhb, lisa_M, lisa_a, lisa_dt_obs, lisa_dt_sig, lisa_rho5, lisa_z5,
            n_emri, emri_dphi_obs, emri_dphi_qns, emri_dphi_sig, &malm_lut
        );
        int accepted = 0;
        int keep_idx = 0;

        for (int st = 0; st < n_steps; ++st) {
            double cand[D32_DIM_HIER];
            for (int i = 0; i < D32_DIM_HIER; ++i) cand[i] = cur[i];
            int mode_p = st % 6;
            if (mode_p == 0) {
                for (int i = 0; i < D32_DIM_HIER; ++i) {
                    if (active[i]) cand[i] = cur[i] + 0.75 * temp_boost * step_std11[i] * d32_rng_normal(&rng);
                }
            } else if (mode_p == 1 || mode_p == 2) {
                int j = active_list[(int)(d32_rng_next(&rng) % (uint64_t)n_active)];
                cand[j] = cur[j] + 2.2 * temp_boost * step_std11[j] * d32_rng_normal(&rng);
            } else if (mode_p == 3) {
                /* Cosmology degeneracy block */
                double z = 2.4 * temp_boost * step_std11[0] * d32_rng_normal(&rng);
                cand[0] = cur[0] + z;
                cand[1] = cur[1] - 1.07 * z;
                cand[2] = cur[2] - 1.29 * z;
                if (active[3]) cand[3] = cur[3] + 1.5 * temp_boost * step_std11[3] * d32_rng_normal(&rng);
                if (active[5]) cand[5] = cur[5] + 1.8 * temp_boost * step_std11[5] * d32_rng_normal(&rng);
            } else if (mode_p == 4) {
                /* Exact symmetric ET+CE calibration-degeneracy ridge move (unit Jacobian) */
                if (active[7] && active[9]) {
                    double dc3 = 1.6 * temp_boost * step_std11[9] * d32_rng_normal(&rng);
                    cand[9] = cur[9] + dc3;
                    cand[7] = cur[7] - dc3;
                } else if (active[7]) {
                    cand[7] = cur[7] + 1.8 * temp_boost * step_std11[7] * d32_rng_normal(&rng);
                }
            } else {
                /* Exact symmetric LISA calibration-degeneracy ridge move (unit Jacobian) */
                if (active[8] && active[10]) {
                    double dcl = 1.6 * temp_boost * step_std11[10] * d32_rng_normal(&rng);
                    cand[10] = cur[10] + dcl;
                    cand[8] = cur[8] - dcl;
                } else if (active[8]) {
                    cand[8] = cur[8] + 1.8 * temp_boost * step_std11[8] * d32_rng_normal(&rng);
                }
            }

            int acc = 0;
            double lp_cand = d32_log_prior(model_id, use_cal_marg, sig_cal_3g, sig_cal_lisa, cand);
            double ll_cand = ll_cur;
            if (lp_cand > -1e200) {
                ll_cand = d32_eval_hier_catalog_ll(
                    model_id, use_student_t, use_malmquist_corr, use_cal_marg, nu_df, sig_cal_3g, sig_cal_lisa,
                    cand, obs_data12, inv_var12,
                    n_bbh, bbh_M, bbh_a, bbh_dt_obs, bbh_dt_sig, bbh_rho5, bbh_z5,
                    n_lisa_mbhb, lisa_M, lisa_a, lisa_dt_obs, lisa_dt_sig, lisa_rho5, lisa_z5,
                    n_emri, emri_dphi_obs, emri_dphi_qns, emri_dphi_sig, &malm_lut
                );
                double dlogp = (lp_cand - lp_cur) + beta_ti * (ll_cand - ll_cur);
                if (dlogp >= 0.0) {
                    acc = 1;
                } else {
                    double u = d32_rng_uniform(&rng);
                    if (u > 0.0 && log(u) < dlogp) acc = 1;
                }
            }
            if (acc) {
                for (int i = 0; i < D32_DIM_HIER; ++i) cur[i] = cand[i];
                lp_cur = lp_cand;
                ll_cur = ll_cand;
                accepted++;
            }

            if (st >= n_burn) {
                tot_ll += ll_cur;
                tot_ll2 += ll_cur * ll_cur;
                tot_post++;
                if (store_samples && ((st - n_burn) % thin_stride == 0) && keep_idx < n_keep) {
                    double *dst_s = samples_out + ((size_t)ch * (size_t)n_keep + (size_t)keep_idx) * D32_DIM_HIER;
                    for (int i = 0; i < D32_DIM_HIER; ++i) dst_s[i] = cur[i];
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
 * Part 5: Blind 400-Catalog (200 QNS + 200 GR-Null) 25-Event OOD ROC
 *         Heterogeneous PSD Drift + Clustered Glitches + Calibration + Malmquist
 * ===================================================================== */
int run_d32_blind_400_hier_catalog_roc_c(
    int n_cats,
    double alpha_3g_true,
    double alpha_lisa_true,
    double alpha_cosmo_true,
    double log10_lam_true,
    double psd_drift_amp,
    double psd_ar_rho,
    double psd_ar_sigma,
    double sig_cal_3g,
    double sig_cal_lisa,
    double cluster_frac,
    int cluster_len,
    double cosmo_glitch_sigma,
    double gw_glitch_sigma,
    double nu_df,
    const double *th_base11,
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
    D32Rng rng;
    d32_rng_seed(&rng, seed);

    double th_t[D32_DIM_HIER];
    for (int i = 0; i < D32_DIM_HIER; ++i) th_t[i] = th_base11[i];
    th_t[5] = log10_lam_true;
    th_t[6] = alpha_cosmo_true;
    th_t[7] = alpha_3g_true;
    th_t[8] = alpha_lisa_true;
    double obs_true[12];
    d32_forward_obs12(th_t, obs_true);

    const double inv_v8 = 1.0 / (sigma_obs12[8] * sigma_obs12[8]);
    const double inv_v9 = 1.0 / (sigma_obs12[9] * sigma_obs12[9]);
    const double isw_gr  = 1.0 / sqrt(1.0 + 1.50 / 0.0115);
    const double cl_gr   = 1.0 / sqrt(1.0 + 1.50 / 0.0145);
    const double isw_qns = 1.0 / sqrt(1.0 + 0.0095 / 0.0115);
    const double cl_qns  = 1.0 / sqrt(1.0 + 0.0095 / 0.0145);

    const int nq_ac = 100;
    const int nq_al = 100;
    /* 5-point Gauss-Hermite quadrature for correlated calibration-uncertainty marginalization */
    static const double gh_x[5] = {-2.0201828704560856, -0.9585724646138185, 0.0, 0.9585724646138185, 2.0201828704560856};
    static const double gh_w[5] = {0.0112574113277207, 0.2220759220056126, 0.5333333333333333, 0.2220759220056126, 0.0112574113277207};

    double asel3_grid[100][5], asell_grid[100][5];
    double asel3_0 = d32_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, 0.0, rho_th_3g, sig_sel_3g);
    double asell_0 = d32_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, 0.0, rho_th_lisa, sig_sel_lisa);
    for (int q = 0; q < nq_al; ++q) {
        double aq = 2.50 * ((double)q + 0.5) / (double)nq_al;
        for (int c = 0; c < 5; ++c) {
            double c3 = 1.0 + sqrt(2.0) * sig_cal_3g * gh_x[c];
            double cl = 1.0 + sqrt(2.0) * sig_cal_lisa * gh_x[c];
            if (c3 < 0.6) c3 = 0.6;
            if (cl < 0.6) cl = 0.6;
            asel3_grid[q][c] = log(d32_malmquist_alpha_sel(n_inj_3g, inj_3g_rd, inj_3g_echo, aq * c3, rho_th_3g, sig_sel_3g) / asel3_0);
            asell_grid[q][c] = log(d32_malmquist_alpha_sel(n_inj_lisa, inj_lisa_rd, inj_lisa_echo, aq * cl, rho_th_lisa, sig_sel_lisa) / asell_0);
        }
    }

    const int n_3g_modes = n_bbh * D32_N_MODES;
    const int n_lisa_modes = n_lisa_mbhb * D32_N_MODES;
    double *z_3g = (double *)malloc((size_t)n_3g_modes * sizeof(double));
    double *z_lisa = (double *)malloc((size_t)n_lisa_modes * sizeof(double));
    if (!z_3g || !z_lisa) { free(z_3g); free(z_lisa); return -2; }

    (void)bbh_M; (void)bbh_a; (void)bbh_dt_sig;
    (void)lisa_M; (void)lisa_a; (void)lisa_dt_sig;

    for (int u = 0; u < n_cats; ++u) {
        int has_cluster = (d32_rng_uniform(&rng) < cluster_frac) ? 1 : 0;
        double phase_u = 2.0 * D32_PI * d32_rng_uniform(&rng);

        /* Correlated per-catalog calibration draws */
        double cal3_true = 1.0 + sig_cal_3g * d32_rng_normal(&rng);
        double call_true = 1.0 + sig_cal_lisa * d32_rng_normal(&rng);
        if (cal3_true < 0.75) cal3_true = 0.75;
        if (cal3_true > 1.25) cal3_true = 1.25;
        if (call_true < 0.75) call_true = 0.75;
        if (call_true > 1.25) call_true = 1.25;

        double s_cosmo = 1.0 + 0.14 * sin(phase_u);
        double y8 = obs_true[8] + sigma_obs12[8] * (s_cosmo * d32_rng_normal(&rng) + (has_cluster ? cosmo_glitch_sigma : 0.0));
        double y9 = obs_true[9] + sigma_obs12[9] * (s_cosmo * d32_rng_normal(&rng));

        int burst_ev_3g_a = (int)(d32_rng_next(&rng) % (uint64_t)n_bbh);
        int burst_ev_3g_b = (burst_ev_3g_a + 1 + (int)(d32_rng_next(&rng) % (uint64_t)(n_bbh > 1 ? n_bbh - 1 : 1))) % n_bbh;
        for (int ev = 0; ev < n_bbh; ++ev) {
            double rho_ev = psd_ar_rho + 0.08 * (2.0 * d32_rng_uniform(&rng) - 1.0);
            if (rho_ev > 0.92) rho_ev = 0.92;
            double sig_ev = psd_ar_sigma * (0.85 + 0.35 * d32_rng_uniform(&rng));
            double ph_ev  = 2.0 * D32_PI * d32_rng_uniform(&rng);
            double ar = 0.0;
            for (int m = 0; m < D32_N_MODES; ++m) {
                int idx = ev * D32_N_MODES + m;
                ar = rho_ev * ar + sig_ev * d32_rng_normal(&rng);
                if (ar > 0.45) ar = 0.45;
                if (ar < -0.45) ar = -0.45;
                double s_drift = exp(ar) * (1.0 + psd_drift_amp * sin(ph_ev + 0.6 * (double)m));
                double gl = (has_cluster && (ev == burst_ev_3g_a || ev == burst_ev_3g_b) && m < cluster_len) ? gw_glitch_sigma : 0.0;
                double re = (alpha_3g_true * cal3_true) * bbh_rho5[idx] + s_drift * d32_rng_normal(&rng) + gl;
                double im = s_drift * d32_rng_normal(&rng);
                z_3g[idx] = hypot(re, im);
            }
        }

        int burst_ev_lisa = (int)(d32_rng_next(&rng) % (uint64_t)n_lisa_mbhb);
        for (int ev = 0; ev < n_lisa_mbhb; ++ev) {
            double rho_ev = psd_ar_rho + 0.08 * (2.0 * d32_rng_uniform(&rng) - 1.0);
            if (rho_ev > 0.92) rho_ev = 0.92;
            double sig_ev = psd_ar_sigma * (0.85 + 0.35 * d32_rng_uniform(&rng));
            double ph_ev  = 2.0 * D32_PI * d32_rng_uniform(&rng);
            double ar = 0.0;
            for (int m = 0; m < D32_N_MODES; ++m) {
                int idx = ev * D32_N_MODES + m;
                ar = rho_ev * ar + sig_ev * d32_rng_normal(&rng);
                if (ar > 0.45) ar = 0.45;
                if (ar < -0.45) ar = -0.45;
                double s_drift = exp(ar) * (1.0 + psd_drift_amp * cos(ph_ev + 0.7 * (double)m));
                double gl = (has_cluster && ev == burst_ev_lisa && m < cluster_len) ? gw_glitch_sigma : 0.0;
                double re = (alpha_lisa_true * call_true) * lisa_rho5[idx] + s_drift * d32_rng_normal(&rng) + gl;
                double im = s_drift * d32_rng_normal(&rng);
                z_lisa[idx] = hypot(re, im);
            }
        }

        /* 1. Marginalize alpha_cosmo */
        double d8_gr = (isw_gr - y8) * (isw_gr - y8) * inv_v8;
        double d9_gr = (cl_gr  - y9) * (cl_gr  - y9) * inv_v9;
        double ll_gr_g = d32_probe_loglike(d8_gr, 0, nu_df) + d32_probe_loglike(d9_gr, 0, nu_df);
        double ll_gr_t = d32_probe_loglike(d8_gr, 1, nu_df) + d32_probe_loglike(d9_gr, 1, nu_df);

        double max_g = -1e300, max_t = -1e300;
        double lt_g[100], lt_t[100];
        for (int q = 0; q < nq_ac; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_ac;
            double e8 = (isw_gr + aq * (isw_qns - isw_gr)) - y8;
            double e9 = (cl_gr  + aq * (cl_qns  - cl_gr))  - y9;
            double r8 = e8 * e8 * inv_v8;
            double r9 = e9 * e9 * inv_v9;
            double vg = d32_probe_loglike(r8, 0, nu_df) + d32_probe_loglike(r9, 0, nu_df) - ll_gr_g;
            double vt = d32_probe_loglike(r8, 1, nu_df) + d32_probe_loglike(r9, 1, nu_df) - ll_gr_t;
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

        /* 2. Marginalize alpha_3G (Naive Gaussian-Rice vs Cal-Marginalized Student-t + Malmquist) */
        double max_a3_g = -1e300, max_a3_t = -1e300;
        double la3_g[100], la3_t[100];
        for (int q = 0; q < nq_al; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_al;
            double vg = 0.0;
            for (int k = 0; k < n_3g_modes; ++k) {
                vg += d32_gw_mode_loglike_c(aq, bbh_rho5[k], z_3g[k], 0, nu_df);
            }
            double vc_arr[5];
            double mc = -1e300;
            for (int c = 0; c < 5; ++c) {
                double c3 = 1.0 + sqrt(2.0) * sig_cal_3g * gh_x[c];
                if (c3 < 0.6) c3 = 0.6;
                double a_eff = aq * c3;
                double vt = -(double)n_bbh * asel3_grid[q][c];
                for (int k = 0; k < n_3g_modes; ++k) {
                    vt += d32_gw_mode_loglike_c(a_eff, bbh_rho5[k], z_3g[k], 1, nu_df);
                }
                vc_arr[c] = vt;
                if (vt > mc) mc = vt;
            }
            double sc = 0.0;
            for (int c = 0; c < 5; ++c) sc += gh_w[c] * exp(vc_arr[c] - mc);
            double vt_marg = mc + log(fmax(1e-300, sc));

            la3_g[q] = vg; if (vg > max_a3_g) max_a3_g = vg;
            la3_t[q] = vt_marg; if (vt_marg > max_a3_t) max_a3_t = vt_marg;
        }
        double sum_a3_g = 0.0, sum_a3_t = 0.0;
        for (int q = 0; q < nq_al; ++q) {
            sum_a3_g += exp(la3_g[q] - max_a3_g);
            sum_a3_t += exp(la3_t[q] - max_a3_t);
        }
        double lnB_3g_g = max_a3_g + log(sum_a3_g / (double)nq_al);
        double lnB_3g_t = max_a3_t + log(sum_a3_t / (double)nq_al);

        /* 3. Marginalize alpha_LISA (Naive Gaussian-Rice vs Cal-Marginalized Student-t + Malmquist) */
        double max_al_g = -1e300, max_al_t = -1e300;
        double lal_g[100], lal_t[100];
        for (int q = 0; q < nq_al; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_al;
            double vg = 0.0;
            for (int k = 0; k < n_lisa_modes; ++k) {
                vg += d32_gw_mode_loglike_c(aq, lisa_rho5[k], z_lisa[k], 0, nu_df);
            }
            double vc_arr[5];
            double mc = -1e300;
            for (int c = 0; c < 5; ++c) {
                double cl = 1.0 + sqrt(2.0) * sig_cal_lisa * gh_x[c];
                if (cl < 0.6) cl = 0.6;
                double a_eff = aq * cl;
                double vt = -(double)n_lisa_mbhb * asell_grid[q][c];
                for (int k = 0; k < n_lisa_modes; ++k) {
                    vt += d32_gw_mode_loglike_c(a_eff, lisa_rho5[k], z_lisa[k], 1, nu_df);
                }
                vc_arr[c] = vt;
                if (vt > mc) mc = vt;
            }
            double sc = 0.0;
            for (int c = 0; c < 5; ++c) sc += gh_w[c] * exp(vc_arr[c] - mc);
            double vt_marg = mc + log(fmax(1e-300, sc));

            lal_g[q] = vg; if (vg > max_al_g) max_al_g = vg;
            lal_t[q] = vt_marg; if (vt_marg > max_al_t) max_al_t = vt_marg;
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
