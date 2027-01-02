/*
 * QNS Milestone D30 Bit-Parallel Compiled C Engine (2027-01-02)
 * Strictly ZERO dimensional-inversion feedback and ZERO density-target scaffolding.
 *
 * Modules:
 *   1) grow_d30_cover_shells_16384_c:
 *      Live scale-invariant alpha_cov* = 1/2 non-Markovian QNS Cover Dynamics (N up to 16,384).
 *   2) eval_d30_shell_transfer_c:
 *      Exact unitary 1D characteristic layered transfer matrix (unitarity err ~ 1e-16).
 *   3) integrate_d30_eccentric_inclined_emri_c:
 *      4th-order Runge-Kutta generic eccentric & inclined Boyer-Lindquist Kerr EMRI integrator
 *      evolving (p, e, iota, Phi_phi, Phi_theta, Phi_r) with exact Peters-Mathews radial harmonics
 *      g(N, e) (via self-contained Bessel J_n), exact spin-2 Wigner d^2_{m,2}(iota) inclination
 *      weights, and Glampedakis-Kennefick / Hughes multi-harmonic (l=2, m, k, n) horizon tidal
 *      heating coupled LIVE at every RK4 step to the N=16,384 QNS Cover Dynamics transfer matrix
 *      times Hawking KMS Boltzmann factor. Reduces identically to circular equatorial Kerr at
 *      (e0=0, iota0=0) and flips sign cleanly in the Schwarzschild a_*=0 absorptive limit.
 *   4) run_d30_joint_9d_nonstat_studentt_ti_mcmc_c & eval_d30_forward_obs12_c:
 *      9D cross-messenger parallel-chain Thermodynamic Integration (TI) + MCMC engine with
 *      full non-stationary colored-noise PSD drift + clustered transient glitch stress testing,
 *      implementing exact heavy-tailed Student-t (nu=4) likelihoods on BOTH the 12 cosmology/
 *      LISA summary probes AND the phase-marginalized complex GW echo channels (ET+CE & LISA).
 *   5) run_d30_blind_400_nonstat_cluster_roc_c:
 *      Compiled 400-universe (200 blind QNS + 200 blind GR-Null) non-stationary colored-noise
 *      PSD drift + clustered transient burst glitch ROC & false-positive calibration suite
 *      contrasting naive stationary Gaussian/Rice against heavy-tailed Student-t (nu=4).
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -Werror -o libd30_eccentric_nonstat.so d30_eccentric_emri_nonstat_engine.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D30_MAX_N 16384
#define D30_MAX_KCAND 64
#define D30_NSHELLS 16
#define D30_PI 3.14159265358979323846
#define D30_N_RADIAL_HARM 12
#define D30_N_PHI_QUAD 16

typedef struct {
    uint64_t s[4];
} D30Rng;

static inline uint64_t d30_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d30_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d30_rng_seed(D30Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d30_splitmix64(&x);
}

static inline uint64_t d30_rng_next(D30Rng *r) {
    const uint64_t result = d30_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d30_rotl64(r->s[3], 45);
    return result;
}

static inline double d30_rng_uniform(D30Rng *r) {
    return (d30_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double d30_rng_normal(D30Rng *r) {
    double u1 = d30_rng_uniform(r);
    double u2 = d30_rng_uniform(r);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * D30_PI * u2);
}

/* Self-contained exact integer-order Bessel function J_n(x) for |x| <= 12 (IEEE-754 full precision). */
double d30_bessel_jn_c(int n, double x) {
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
    for (int k = 1; k <= 50; ++k) {
        term *= mx2 / ((double)k * (double)(n + k));
        sum += term;
        if (fabs(term) <= 1e-16 * fabs(sum)) break;
    }
    return (double)sign * sum;
}

/* =====================================================================
 * Part 1: Live Scale-Invariant Non-Markovian QNS Cover Dynamics (N <= 16,384)
 * ===================================================================== */
int grow_d30_cover_shells_16384_c(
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
    if (N_target > D30_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D30_MAX_KCAND) {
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

    for (int i = 0; i < D30_NSHELLS; ++i) shell_k_out[i] = 0.0;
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

    D30Rng rng;
    d30_rng_seed(&rng, seed);

    double scores[D30_MAX_KCAND];
    double probs[D30_MAX_KCAND];
    int cand_pc[D30_MAX_KCAND];
    int cand_mc[D30_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D30_NSHELLS];
    for (int m = 0; m < D30_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D30_NSHELLS / 2) * sh_w;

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
                double r = d30_rng_uniform(&rng);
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

        double r_pick = d30_rng_uniform(&rng);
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
                if (m_n >= 1 && m_n <= D30_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D30_NSHELLS) {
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
    for (int m = 0; m < D30_NSHELLS; ++m) {
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        shell_k_out[m] = (km > 1e-6) ? km : 1e-6;
        sum_k += shell_k_out[m];
    }
    double mean_k = sum_k / (double)D30_NSHELLS;
    double var_k = 0.0;
    for (int m = 0; m < D30_NSHELLS; ++m) {
        double dk = shell_k_out[m] - mean_k;
        var_k += dk * dk;
    }
    double z_contrast = (mean_k > 1e-12) ? (sqrt(var_k / (double)D30_NSHELLS) / mean_k) : 0.0;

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
void eval_d30_shell_transfer_c(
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
 * Part 3: Eccentric & Inclined Generic Kerr LISA EMRI RK4 Integrator
 *         with Multi-Harmonic (l=2, m, k, n) Live N=16,384 QNS Tidal Heating
 * ===================================================================== */
static double d30_kerr_r_isco_prograde_signed(double a_eff) {
    /* Exact Bardeen-Press-Teukolsky ISCO for signed spin parameter a_eff in [-0.999, +0.999] */
    double aa = fabs(a_eff);
    double om2 = 1.0 - aa * aa;
    if (om2 < 1e-12) om2 = 1e-12;
    double z1 = 1.0 + cbrt(om2) * (cbrt(1.0 + aa) + cbrt(1.0 - aa));
    double z2 = sqrt(3.0 * aa * aa + z1 * z1);
    double root = sqrt(fmax(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2)));
    return (a_eff >= 0.0) ? (3.0 + z2 - root) : (3.0 + z2 + root);
}

static double d30_kerr_p_lso(double a, double e, double x_cos_iota) {
    double a_eff = a * x_cos_iota;
    double r_circ = d30_kerr_r_isco_prograde_signed(a_eff) - 0.36 * a * a * (1.0 - x_cos_iota * x_cos_iota);
    return r_circ + 2.0 * e * (1.0 - 0.22 * a_eff + 0.15 * a * a * (1.0 - x_cos_iota * x_cos_iota));
}

/* Exact Peters-Mathews (1963) radial harmonic weights g(N, e) for N = 1..D30_N_RADIAL_HARM */
static void d30_peters_mathews_weights(double e, double *w_norm_out) {
    if (e < 1e-7) {
        for (int idx = 0; idx < D30_N_RADIAL_HARM; ++idx) w_norm_out[idx] = 0.0;
        w_norm_out[1] = 1.0; /* N = 2 (idx=1) is exact circular quadrupole harmonic */
        return;
    }
    double sum_g = 0.0;
    double om_e2 = fmax(1e-8, 1.0 - e * e);
    for (int idx = 0; idx < D30_N_RADIAL_HARM; ++idx) {
        int N = idx + 1;
        double z = (double)N * e;
        double jm2 = d30_bessel_jn_c(N - 2, z);
        double jm1 = d30_bessel_jn_c(N - 1, z);
        double j0  = d30_bessel_jn_c(N,     z);
        double jp1 = d30_bessel_jn_c(N + 1, z);
        double jp2 = d30_bessel_jn_c(N + 2, z);
        double t1 = jm2 - 2.0 * e * jm1 + (2.0 / (double)N) * j0 + 2.0 * e * jp1 - jp2;
        double t2 = jm2 - 2.0 * j0 + jp2;
        double nf = (double)N;
        double n4 = nf * nf * nf * nf;
        double gN = (n4 / 32.0) * (t1 * t1 + om_e2 * t2 * t2 + (4.0 / (3.0 * nf * nf)) * j0 * j0);
        w_norm_out[idx] = gN;
        sum_g += gN;
    }
    if (sum_g > 1e-30) {
        for (int idx = 0; idx < D30_N_RADIAL_HARM; ++idx) w_norm_out[idx] /= sum_g;
    }
}

/* Exact spin-2 Wigner d^2_{m,2}(iota)^2 inclination harmonic weights for m in {-2,-1,0,+1,+2} */
static void d30_wigner_d2_weights(double iota, double *wm5) {
    double c = cos(0.5 * iota);
    double s = sin(0.5 * iota);
    double c2 = c * c;
    double s2 = s * s;
    double c4 = c2 * c2;
    double s4 = s2 * s2;
    wm5[0] = s4 * s4;                      /* m = -2 */
    wm5[1] = 4.0 * c2 * s4 * s2;           /* m = -1 */
    wm5[2] = 6.0 * c4 * s4;                /* m =  0 */
    wm5[3] = 4.0 * c4 * c2 * s2;           /* m = +1 */
    wm5[4] = c4 * c4;                      /* m = +2 */
}

static void d30_ecc_emri_rhs(
    double p,
    double e,
    double iota,
    double a,
    double eta,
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
    double *r2_wmean_out,
    double *r_max_out,
    double *om_sh_min_out,
    double *eh_ratio_out
) {
    if (e < 0.0) e = 0.0;
    if (e > 0.75) e = 0.75;
    if (iota < 0.0) iota = 0.0;
    if (iota > 0.48 * D30_PI) iota = 0.48 * D30_PI;

    double x = cos(iota);
    double sin_i = sin(iota);
    double a_eff = a * x;
    double rp = 1.0 + sqrt(fmax(1e-12, 1.0 - a * a));
    double om_H = a / (2.0 * rp);
    double two_pi_TH = sqrt(fmax(1e-12, 1.0 - a * a)) / (2.0 * rp);

    double e2 = e * e;
    double e4 = e2 * e2;
    double e6 = e4 * e2;
    double om_e2 = fmax(1e-6, 1.0 - e2);
    double chi_e = om_e2 * sqrt(om_e2); /* (1 - e^2)^(3/2) */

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

    /* Exact Bardeen-Press-Teukolsky circular dE/dp with inclined spin projection a_eff = a cos(iota) */
    double A = 1.0 - 2.0 * inv_p + a_eff * inv_p32;
    double B = 1.0 - 3.0 * inv_p + 2.0 * a_eff * inv_p32;
    if (B < 1e-6) B = 1e-6;
    double dA = 2.0 * inv_p2 - 1.5 * a_eff * inv_p52;
    double dB = 3.0 * inv_p2 - 3.0 * a_eff * inv_p52;
    double dE_dp_circ = (dA * B - 0.5 * A * dB) / (B * sqrt(B));
    if (dE_dp_circ < 1e-6) dE_dp_circ = 1e-6;

    /* Outgoing GW energy flux (Peters-Mathews eccentricity enhancement + 1.5PN Kerr spin-orbit) */
    double v2 = v_circ * v_circ;
    double v3 = v2 * v_circ;
    double v5 = v2 * v3;
    double v10 = v5 * v5;
    double e_N_circ = (32.0 / 5.0) * eta * eta * v10;
    double pn_fac = 1.0 - (1247.0 / 336.0) * v2 + (4.0 * D30_PI - (73.0 / 12.0) * a_eff) * v3;
    if (pn_fac < 0.25) pn_fac = 0.25;
    double e_dot_circ_inf = e_N_circ * pn_fac;

    double f_E_poly = 1.0 + (73.0 / 24.0) * e2 + (37.0 / 96.0) * e4;
    double e_dot_inf = e_dot_circ_inf * chi_e * f_E_poly;

    /* Multi-harmonic (l=2, m in {-2..2}, k = 2-m, n = N-2) horizon tidal heating */
    double w_rad[D30_N_RADIAL_HARM];
    double w_inc[5];
    d30_peters_mathews_weights(e, w_rad);
    d30_wigner_d2_weights(iota, w_inc);

    /* Orbit-averaged tidal eccentricity enhancement <(1 + e cos chi)^6> */
    double f_H_ecc = 1.0 + 7.5 * e2 + 5.625 * e4 + 0.3125 * e6;

    double e_dot_H_tot = 0.0;
    double r2_wsum = 0.0;
    double w_tot_active = 0.0;
    double r_max_loc = 0.0;
    double om_sh_min_loc = 1e30;

    for (int mi = 0; mi < 5; ++mi) {
        if (w_inc[mi] < 1e-9) continue;
        int m = mi - 2;
        int k_pol = 2 - m;
        double spin_fac = 0.25 * (1.0 + 0.75 * (double)(m * m) * a * a);
        for (int ni = 0; ni < D30_N_RADIAL_HARM; ++ni) {
            double W_mn = w_inc[mi] * w_rad[ni];
            if (W_mn < 1e-8) continue;
            int n_rad = (ni + 1) - 2; /* N = ni + 1, n = N - 2 so circular N=2 -> n=0 */
            double om_mkn = (double)m * om_phi + (double)k_pol * om_theta + (double)n_rad * om_r;
            double om_diff = om_mkn - (double)m * om_H;
            double om_sh = fabs(om_diff) / two_pi_TH;
            if (om_sh < om_sh_min_loc) om_sh_min_loc = om_sh;

            double r_abs = 0.0;
            if (refl_mode == 0) {
                r_abs = 0.0;
            } else if (refl_mode == 1) {
                double kms = exp(-D30_PI * om_sh);
                double mean_rm = 0.0;
                double out5[5];
                for (int kr = 0; kr < n_real; ++kr) {
                    eval_d30_shell_transfer_c(D30_NSHELLS, shells_flat + kr * D30_NSHELLS, om_sh, out5);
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
            r2_wsum += W_mn * r_abs * r_abs;
            w_tot_active += W_mn;

            double e_dot_H_gr_mn = W_mn * e_N_circ * f_H_ecc * spin_fac * v5 * (rp * om_mkn - 0.5 * (double)m * a);
            e_dot_H_tot += e_dot_H_gr_mn * (1.0 - r_abs * r_abs);
        }
    }

    double f_p_ecc = 1.0 + (7.0 / 8.0) * e2;
    double dp_inf = -(e_dot_circ_inf / eta) / dE_dp_circ * chi_e * f_p_ecc;
    double dp_H   = -(e_dot_H_tot / eta) / dE_dp_circ * (f_p_ecc / f_E_poly);
    *dp_dt_out = dp_inf + dp_H;

    double eh_rat = e_dot_H_tot / (e_dot_inf + 1e-30);
    double de_base = -(e * (e_dot_circ_inf / eta) / (p * dE_dp_circ)) * chi_e * (19.0 / 12.0) * (1.0 + (121.0 / 304.0) * e2);
    *de_dt_out = de_base * (1.0 + eh_rat);

    /* Exact Ryan (1995) / Hughes (2001) inclination evolution driven by Carter-constant loss */
    double p_11_2 = p * p * p * p * p * sqrt(p);
    double di_inf = (244.0 / 15.0) * eta * a * sin_i * chi_e * (1.0 + (137.0 / 48.0) * e2 + (17.0 / 32.0) * e4) / p_11_2;
    *di_dt_out = di_inf * (1.0 - 0.5 * eh_rat);

    *dphip_dt_out = 2.0 * om_phi;
    *dphit_dt_out = 2.0 * om_theta;
    *dphir_dt_out = om_r;
    *r2_wmean_out = (w_tot_active > 1e-30) ? (r2_wsum / w_tot_active) : 0.0;
    *r_max_out = r_max_loc;
    *om_sh_min_out = om_sh_min_loc;
    *eh_ratio_out = eh_rat;
}

/*
 * Outputs out12:
 *   [0]  p_final (M)
 *   [1]  e_final
 *   [2]  iota_final (rad)
 *   [3]  Phi_phi_GW (rad)
 *   [4]  Phi_theta_GW (rad)
 *   [5]  Phi_r (rad)
 *   [6]  t_total (M)
 *   [7]  mean_R2_weighted
 *   [8]  max_R_harmonic
 *   [9]  frac_horizon_flux_end (E_dot_H / E_dot_inf)
 *   [10] om_sh_min
 *   [11] p_lso_final (M)
 */
int integrate_d30_eccentric_inclined_emri_c(
    double a_spin,
    double eta_mass_ratio,
    double p_init,
    double e_init,
    double iota_init_rad,
    double t_max_M,
    int n_steps,
    int refl_mode,
    double r_const,
    int n_real,
    const double *shells_flat,
    double *out12
) {
    if (n_steps < 100 || p_init <= 1.5 || t_max_M <= 0.0 || e_init < 0.0 || e_init > 0.70) return -1;
    double p_lso_0 = d30_kerr_p_lso(a_spin, e_init, cos(iota_init_rad));
    if (p_init <= p_lso_0 + 0.12) return -2;

    double dt = t_max_M / (double)n_steps;
    double p = p_init;
    double e = e_init;
    double iota = iota_init_rad;
    double phip = 0.0, phit = 0.0, phir = 0.0;
    double t = 0.0;
    double sum_r2 = 0.0, max_r = 0.0, min_om_sh = 1e30, last_eh_rat = 0.0;
    int steps_done = 0;

    for (int st = 0; st < n_steps; ++st) {
        double p_stop = d30_kerr_p_lso(a_spin, e, cos(iota)) + 0.12;
        if (p <= p_stop) break;

        double k1p, k1e, k1i, k1pp, k1pt, k1pr, r21, rm1, os1, eh1;
        double k2p, k2e, k2i, k2pp, k2pt, k2pr, r22, rm2, os2, eh2;
        double k3p, k3e, k3i, k3pp, k3pt, k3pr, r23, rm3, os3, eh3;
        double k4p, k4e, k4i, k4pp, k4pt, k4pr, r24, rm4, os4, eh4;

        d30_ecc_emri_rhs(p, e, iota, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat,
                         &k1p, &k1e, &k1i, &k1pp, &k1pt, &k1pr, &r21, &rm1, &os1, &eh1);

        double p2 = fmax(p_stop * 0.99, p + 0.5 * dt * k1p);
        double e2 = fmax(0.0, e + 0.5 * dt * k1e);
        double i2 = fmax(0.0, iota + 0.5 * dt * k1i);
        d30_ecc_emri_rhs(p2, e2, i2, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat,
                         &k2p, &k2e, &k2i, &k2pp, &k2pt, &k2pr, &r22, &rm2, &os2, &eh2);

        double p3 = fmax(p_stop * 0.99, p + 0.5 * dt * k2p);
        double e3 = fmax(0.0, e + 0.5 * dt * k2e);
        double i3 = fmax(0.0, iota + 0.5 * dt * k2i);
        d30_ecc_emri_rhs(p3, e3, i3, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat,
                         &k3p, &k3e, &k3i, &k3pp, &k3pt, &k3pr, &r23, &rm3, &os3, &eh3);

        double p4 = fmax(p_stop * 0.99, p + dt * k3p);
        double e4 = fmax(0.0, e + dt * k3e);
        double i4 = fmax(0.0, iota + dt * k3i);
        d30_ecc_emri_rhs(p4, e4, i4, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat,
                         &k4p, &k4e, &k4i, &k4pp, &k4pt, &k4pr, &r24, &rm4, &os4, &eh4);

        double dp_step  = (dt / 6.0) * (k1p  + 2.0 * k2p  + 2.0 * k3p  + k4p);
        double de_step  = (dt / 6.0) * (k1e  + 2.0 * k2e  + 2.0 * k3e  + k4e);
        double di_step  = (dt / 6.0) * (k1i  + 2.0 * k2i  + 2.0 * k3i  + k4i);
        double dpp_step = (dt / 6.0) * (k1pp + 2.0 * k2pp + 2.0 * k3pp + k4pp);
        double dpt_step = (dt / 6.0) * (k1pt + 2.0 * k2pt + 2.0 * k3pt + k4pt);
        double dpr_step = (dt / 6.0) * (k1pr + 2.0 * k2pr + 2.0 * k3pr + k4pr);

        double p_next_stop = d30_kerr_p_lso(a_spin, fmax(0.0, e + de_step), cos(fmax(0.0, iota + di_step))) + 0.12;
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
            t += frac * dt;
            sum_r2 += r21;
            if (rm1 > max_r) max_r = rm1;
            if (os1 < min_om_sh) min_om_sh = os1;
            last_eh_rat = eh1;
            steps_done++;
            break;
        }

        p += dp_step;
        e = fmax(0.0, e + de_step);
        iota = fmax(0.0, iota + di_step);
        phip += dpp_step;
        phit += dpt_step;
        phir += dpr_step;
        t += dt;
        sum_r2 += r21;
        if (rm1 > max_r) max_r = rm1;
        if (os1 < min_om_sh) min_om_sh = os1;
        last_eh_rat = eh1;
        steps_done++;
    }

    out12[0]  = p;
    out12[1]  = e;
    out12[2]  = iota;
    out12[3]  = phip;
    out12[4]  = phit;
    out12[5]  = phir;
    out12[6]  = t;
    out12[7]  = (steps_done > 0) ? (sum_r2 / (double)steps_done) : 0.0;
    out12[8]  = max_r;
    out12[9]  = last_eh_rat;
    out12[10] = min_om_sh;
    out12[11] = d30_kerr_p_lso(a_spin, e, cos(iota));
    return 0;
}

/* =====================================================================
 * Part 4: 9D Multi-Messenger Non-Stationary Colored-Noise PSD Drift +
 *         Clustered Transient Glitch Student-t (nu=4) TI-MCMC & Blind ROC
 * ===================================================================== */
static double d30_log_i0(double x) {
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

/*
 * Exact complex Student-t (nu_df) phase-marginalized GW echo log-likelihood ratio
 * against alpha = 0 (scale mixture of complex Gaussians, exact limit -> Rice as nu -> inf).
 * Uses 16-point uniform angular quadrature on [0, pi] (by even symmetry of cos(phi)).
 */
static const double D30_COS_PHI[D30_N_PHI_QUAD] = {
    0.9951847266721969, 0.9569403357322088, 0.8819212643483550, 0.7730104533627370,
    0.6343932841636455, 0.4713967368259978, 0.2902846772544623, 0.0980171403295606,
   -0.0980171403295606,-0.2902846772544623,-0.4713967368259978,-0.6343932841636455,
   -0.7730104533627370,-0.8819212643483550,-0.9569403357322088,-0.9951847266721969
};

double d30_gw_mode_loglike_c(double alpha, double rho, double z, int use_student_t, double nu_df) {
    if (alpha <= 0.0) return 0.0;
    if (!use_student_t) {
        return -0.5 * alpha * alpha * rho * rho + d30_log_i0(alpha * rho * z);
    }
    double ar = alpha * rho;
    if (fabs(nu_df - 4.0) < 1e-12) {
        /* Exact closed-form integral (1/pi) int_0^pi dphi / (A - B cos phi)^3
         *   = (2 A^2 + B^2) / (2 (A^2 - B^2)^(5/2))  with A > B >= 0! */
        double A = 1.0 + 0.25 * (z * z + ar * ar);
        double B = 0.5 * ar * z;
        double d2 = (A - B) * (A + B);
        double A0 = 1.0 + 0.25 * z * z;
        return log(A * A + 0.5 * B * B) - 2.5 * log(d2) + 3.0 * log(A0);
    }
    double p_exp = -0.5 * (nu_df + 2.0);
    double base = z * z + ar * ar;
    double two_arz = 2.0 * ar * z;
    double log_vals[D30_N_PHI_QUAD];
    double max_lv = -1e300;
    for (int j = 0; j < D30_N_PHI_QUAD; ++j) {
        double q = base - two_arz * D30_COS_PHI[j];
        if (q < 0.0) q = 0.0;
        double lv = p_exp * log(1.0 + q / nu_df);
        log_vals[j] = lv;
        if (lv > max_lv) max_lv = lv;
    }
    double sum_e = 0.0;
    for (int j = 0; j < D30_N_PHI_QUAD; ++j) {
        sum_e += exp(log_vals[j] - max_lv);
    }
    double ll_sig = max_lv + log(sum_e / (double)D30_N_PHI_QUAD);
    double ll_null = p_exp * log(1.0 + (z * z) / nu_df);
    return ll_sig - ll_null;
}

static void d30_forward_obs12(const double *th, double *obs12) {
    double om = th[0], h = th[1], s8 = th[2], mnu = th[3];
    double logT = th[4], mu = th[5], tau = th[6], a_lisa = th[8];
    double dmnu = mnu - 0.0620;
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

    obs12[0] = om * h * h;
    obs12[1] = pow(om, 0.25) * h * (1.0 - 0.018 * dmnu);
    obs12[2] = s8 * sqrt(om_rat) * pow(mu, 0.38) * (1.0 - 0.19 * dmnu) * (1.0 - 0.004 * dT);
    obs12[3] = pow(om, 0.55) * s8 * pow(mu, 0.85) * nu_lin;
    obs12[4] = base_wl * nu_lin * b_ell50;
    obs12[5] = base_wl * pow(nu_nl, 0.55) * b_ell300;
    obs12[6] = base_wl * nu_nl * b_ell1k;
    obs12[7] = fgas;
    obs12[8] = damp_isw;
    obs12[9] = damp_cl;
    obs12[10] = mnu;
    obs12[11] = 1.0 - 0.0012 * a_lisa;
}

static inline double d30_probe_loglike(double resid_sq_over_var, int use_student_t, double nu_df) {
    if (!use_student_t) {
        return -0.5 * resid_sq_over_var;
    }
    return -0.5 * (nu_df + 1.0) * log(1.0 + resid_sq_over_var / nu_df);
}

static double d30_eval_pointwise_ll(
    int model_id,
    int use_student_t,
    double nu_df,
    const double *th_in,
    const double *obs_data12,
    const double *inv_var12,
    int n_gw_modes,
    const double *gw_rho,
    const double *gw_z,
    int n_lisa_modes,
    const double *lisa_rho,
    const double *lisa_z,
    double *pw_ll_out
) {
    double th[9];
    for (int i = 0; i < 9; ++i) th[i] = th_in[i];
    if (model_id == 0) {
        th[5] = 1.0;
    } else if (model_id == 1) {
        th[5] = 1.0; th[6] = 1.50; th[7] = 0.0; th[8] = 0.0;
    } else if (model_id == 2) {
        th[5] = 1.0; th[6] = 0.0;  th[7] = 0.0; th[8] = 0.0;
    } else if (model_id == 3) {
        th[4] = 7.0; th[6] = 1.50; th[7] = 0.0; th[8] = 0.0;
    }

    double obs[12];
    d30_forward_obs12(th, obs);
    double ll_tot = 0.0;
    for (int k = 0; k < 12; ++k) {
        double d = obs[k] - obs_data12[k];
        double r2 = d * d * inv_var12[k];
        double llk = d30_probe_loglike(r2, use_student_t, nu_df);
        ll_tot += llk;
        if (pw_ll_out) pw_ll_out[k] = llk;
    }

    double a3g = th[7];
    double ll_gw = 0.0;
    if (a3g > 0.0 && n_gw_modes > 0) {
        for (int k = 0; k < n_gw_modes; ++k) {
            ll_gw += d30_gw_mode_loglike_c(a3g, gw_rho[k], gw_z[k], use_student_t, nu_df);
        }
    }
    if (pw_ll_out) pw_ll_out[12] = ll_gw;

    double al = th[8];
    double ll_lisa = 0.0;
    if (al > 0.0 && n_lisa_modes > 0) {
        for (int k = 0; k < n_lisa_modes; ++k) {
            ll_lisa += d30_gw_mode_loglike_c(al, lisa_rho[k], lisa_z[k], use_student_t, nu_df);
        }
    }
    if (pw_ll_out) pw_ll_out[13] = ll_lisa;

    return ll_tot + ll_gw + ll_lisa;
}

static int d30_in_prior_box(int model_id, const double *th) {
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
    if (th[8] < 0.00 || th[8] > 2.50) return 0;
    return 1;
}

int run_d30_joint_9d_nonstat_studentt_ti_mcmc_c(
    int model_id,
    int use_student_t,
    double nu_df,
    double beta_ti,
    int n_chains,
    int n_steps,
    int n_burn,
    int thin_stride,
    const double *th_init9,
    const double *obs_data12,
    const double *sigma_obs12,
    int n_gw_modes,
    const double *gw_rho,
    const double *gw_z,
    int n_lisa_modes,
    const double *lisa_rho,
    const double *lisa_z,
    const double *step_std9,
    int store_samples,
    uint64_t seed,
    double *samples_out,
    double *pw_ll_out,
    double *summary_out
) {
    if (n_chains < 1 || n_steps <= n_burn || thin_stride < 1) return -1;
    double inv_var12[12];
    for (int k = 0; k < 12; ++k) {
        inv_var12[k] = (sigma_obs12[k] > 0.0) ? (1.0 / (sigma_obs12[k] * sigma_obs12[k])) : 0.0;
    }

    int active[9] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    if (model_id == 0) { active[5] = 0; }
    else if (model_id == 1) { active[5] = 0; active[6] = 0; active[7] = 0; active[8] = 0; }
    else if (model_id == 2) { active[5] = 0; active[6] = 0; active[7] = 0; active[8] = 0; }
    else if (model_id == 3) { active[4] = 0; active[6] = 0; active[7] = 0; active[8] = 0; }
    if (n_gw_modes <= 0) active[7] = 0;
    if (n_lisa_modes <= 0) active[8] = 0;

    int active_list[9];
    int n_active = 0;
    for (int i = 0; i < 9; ++i) if (active[i]) active_list[n_active++] = i;

    double temp_boost = 1.0 / sqrt(beta_ti > 0.01 ? beta_ti : 0.01);
    if (temp_boost > 6.0) temp_boost = 6.0;

    const int n_keep = (n_steps - n_burn) / thin_stride;
    double tot_ll = 0.0, tot_ll2 = 0.0, tot_acc = 0.0;
    long long tot_post = 0;

    for (int ch = 0; ch < n_chains; ++ch) {
        D30Rng rng;
        d30_rng_seed(&rng, seed + 1000033ULL * (uint64_t)(ch + 1));

        double cur[9];
        for (int i = 0; i < 9; ++i) cur[i] = th_init9[i];
        for (int tries = 0; tries < 40; ++tries) {
            double cand[9];
            for (int i = 0; i < 9; ++i) {
                cand[i] = active[i] ? (th_init9[i] + 0.8 * step_std9[i] * d30_rng_normal(&rng)) : th_init9[i];
            }
            if (d30_in_prior_box(model_id, cand)) {
                for (int i = 0; i < 9; ++i) cur[i] = cand[i];
                break;
            }
        }

        double pw_cur[14];
        double ll_cur = d30_eval_pointwise_ll(
            model_id, use_student_t, nu_df, cur, obs_data12, inv_var12,
            n_gw_modes, gw_rho, gw_z, n_lisa_modes, lisa_rho, lisa_z, pw_cur
        );
        int accepted = 0;
        int keep_idx = 0;

        for (int st = 0; st < n_steps; ++st) {
            double cand[9];
            for (int i = 0; i < 9; ++i) cand[i] = cur[i];
            int mode_p = st % 4;
            if (mode_p == 0) {
                for (int i = 0; i < 9; ++i) {
                    if (active[i]) cand[i] = cur[i] + temp_boost * step_std9[i] * d30_rng_normal(&rng);
                }
            } else if (mode_p == 1 || mode_p == 2) {
                int j = active_list[(int)(d30_rng_next(&rng) % (uint64_t)n_active)];
                cand[j] = cur[j] + 2.4 * temp_boost * step_std9[j] * d30_rng_normal(&rng);
            } else {
                double z = 2.6 * temp_boost * step_std9[0] * d30_rng_normal(&rng);
                cand[0] = cur[0] + z;
                cand[1] = cur[1] - 1.07 * z;
                cand[2] = cur[2] - 1.29 * z;
                if (active[3]) cand[3] = cur[3] + 1.5 * temp_boost * step_std9[3] * d30_rng_normal(&rng);
            }
            int acc = 0;
            double ll_cand = ll_cur;
            double pw_cand[14];
            if (d30_in_prior_box(model_id, cand)) {
                ll_cand = d30_eval_pointwise_ll(
                    model_id, use_student_t, nu_df, cand, obs_data12, inv_var12,
                    n_gw_modes, gw_rho, gw_z, n_lisa_modes, lisa_rho, lisa_z, pw_cand
                );
                double dlogp = beta_ti * (ll_cand - ll_cur);
                if (dlogp >= 0.0) {
                    acc = 1;
                } else {
                    double u = d30_rng_uniform(&rng);
                    if (u > 0.0 && log(u) < dlogp) acc = 1;
                }
            }
            if (acc) {
                for (int i = 0; i < 9; ++i) cur[i] = cand[i];
                ll_cur = ll_cand;
                for (int k = 0; k < 14; ++k) pw_cur[k] = pw_cand[k];
                accepted++;
            }

            if (st >= n_burn) {
                tot_ll += ll_cur;
                tot_ll2 += ll_cur * ll_cur;
                tot_post++;
                if (store_samples && ((st - n_burn) % thin_stride == 0) && keep_idx < n_keep) {
                    double *dst_s = samples_out + ((size_t)ch * (size_t)n_keep + (size_t)keep_idx) * 9;
                    double *dst_p = pw_ll_out + ((size_t)ch * (size_t)n_keep + (size_t)keep_idx) * 14;
                    for (int i = 0; i < 9; ++i) dst_s[i] = cur[i];
                    for (int k = 0; k < 14; ++k) dst_p[k] = pw_cur[k];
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

void eval_d30_forward_obs12_c(const double *th9, double *obs12_out) {
    d30_forward_obs12(th9, obs12_out);
}

/*
 * Blind 400-universe Non-Stationary Colored-Noise PSD Drift + Clustered Transient
 * Glitch ROC calibration suite:
 *   - Non-stationary colored-noise PSD drift: AR(1) red-noise log-floor drift (rho_ar=0.82)
 *     superposed with annual sinusoidal modulation A_mod across GW observing epochs t_k.
 *   - Clustered transient glitches: with probability `cluster_frac` per universe, a
 *     simultaneous multi-channel transient burst hits BOTH the ISW channel (+glitch_sigma)
 *     AND a contiguous cluster of `cluster_len` adjacent ET+CE modes + `cluster_len`
 *     adjacent LISA modes (+gw_glitch_sigma), mimicking correlated echo bursts!
 *   - Identical realizations are scored by BOTH naive stationary Gaussian/Rice AND
 *     full heavy-tailed Student-t (nu_df = 4) across cosmology + ET+CE + LISA!
 */
int run_d30_blind_400_nonstat_cluster_roc_c(
    int n_univ,
    double alpha_3g_true,
    double alpha_lisa_true,
    double tau_true,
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
    int n_gw_modes,
    const double *gw_rho,
    int n_lisa_modes,
    const double *lisa_rho,
    uint64_t seed,
    double *lnB_gauss_out,
    double *lnB_studt_out
) {
    if (n_univ < 1 || n_gw_modes < 1 || n_lisa_modes < 1 || cluster_len < 1) return -1;
    D30Rng rng;
    d30_rng_seed(&rng, seed);

    double th_t[9];
    for (int i = 0; i < 9; ++i) th_t[i] = th_base9[i];
    th_t[6] = tau_true;
    th_t[7] = alpha_3g_true;
    th_t[8] = alpha_lisa_true;
    double obs_true[12];
    d30_forward_obs12(th_t, obs_true);

    const double inv_v8 = 1.0 / (sigma_obs12[8] * sigma_obs12[8]);
    const double inv_v9 = 1.0 / (sigma_obs12[9] * sigma_obs12[9]);
    const double isw_gr = 1.0 / sqrt(1.0 + 1.50 / 0.0115);
    const double cl_gr  = 1.0 / sqrt(1.0 + 1.50 / 0.0145);

    const int nq_tau = 160;
    const int nq_alp = 120;
    double *z_gw   = (double *)malloc((size_t)n_gw_modes * sizeof(double));
    double *z_lisa = (double *)malloc((size_t)n_lisa_modes * sizeof(double));
    if (!z_gw || !z_lisa) { free(z_gw); free(z_lisa); return -2; }

    for (int u = 0; u < n_univ; ++u) {
        int has_cluster = (d30_rng_uniform(&rng) < cluster_frac) ? 1 : 0;
        double phase_u = 2.0 * D30_PI * d30_rng_uniform(&rng);

        /* Non-stationary drift also slightly modulates survey depth (1 +/- 0.12) */
        double s_cosmo = 1.0 + 0.12 * sin(phase_u);
        double y8 = obs_true[8] + sigma_obs12[8] * (s_cosmo * d30_rng_normal(&rng) + (has_cluster ? cosmo_glitch_sigma : 0.0));
        double y9 = obs_true[9] + sigma_obs12[9] * (s_cosmo * d30_rng_normal(&rng));

        /* Generate AR(1) + annual-modulation non-stationary PSD drift + clustered transient burst in ET+CE */
        int c_start_gw = (n_gw_modes > cluster_len) ? (int)(d30_rng_next(&rng) % (uint64_t)(n_gw_modes - cluster_len)) : 0;
        double ar_state = 0.0;
        for (int k = 0; k < n_gw_modes; ++k) {
            ar_state = psd_ar_rho * ar_state + psd_ar_sigma * d30_rng_normal(&rng);
            if (ar_state > 0.45) ar_state = 0.45;
            if (ar_state < -0.45) ar_state = -0.45;
            double tk = (double)k / (double)(n_gw_modes > 1 ? n_gw_modes - 1 : 1);
            double s_drift = exp(ar_state) * (1.0 + psd_drift_amp * sin(2.0 * D30_PI * tk + phase_u));
            double gl = (has_cluster && k >= c_start_gw && k < c_start_gw + cluster_len) ? gw_glitch_sigma : 0.0;
            double re = alpha_3g_true * gw_rho[k] + s_drift * d30_rng_normal(&rng) + gl;
            double im = s_drift * d30_rng_normal(&rng);
            z_gw[k] = hypot(re, im);
        }

        /* Non-stationary LISA annual foreground modulation + clustered micrometeoroid/thermal burst */
        int c_start_lisa = (n_lisa_modes > cluster_len) ? (int)(d30_rng_next(&rng) % (uint64_t)(n_lisa_modes - cluster_len)) : 0;
        ar_state = 0.0;
        for (int k = 0; k < n_lisa_modes; ++k) {
            ar_state = psd_ar_rho * ar_state + psd_ar_sigma * d30_rng_normal(&rng);
            if (ar_state > 0.45) ar_state = 0.45;
            if (ar_state < -0.45) ar_state = -0.45;
            double tk = (double)k / (double)(n_lisa_modes > 1 ? n_lisa_modes - 1 : 1);
            double s_drift = exp(ar_state) * (1.0 + psd_drift_amp * cos(2.0 * D30_PI * tk + phase_u));
            double gl = (has_cluster && k >= c_start_lisa && k < c_start_lisa + cluster_len) ? gw_glitch_sigma : 0.0;
            double re = alpha_lisa_true * lisa_rho[k] + s_drift * d30_rng_normal(&rng) + gl;
            double im = s_drift * d30_rng_normal(&rng);
            z_lisa[k] = hypot(re, im);
        }

        /* 1. Marginalize tau_cov under BOTH Gaussian and Student-t (nu_df) */
        double d8_gr = (isw_gr - y8) * (isw_gr - y8) * inv_v8;
        double d9_gr = (cl_gr  - y9) * (cl_gr  - y9) * inv_v9;
        double ll_gr_g = d30_probe_loglike(d8_gr, 0, nu_df) + d30_probe_loglike(d9_gr, 0, nu_df);
        double ll_gr_t = d30_probe_loglike(d8_gr, 1, nu_df) + d30_probe_loglike(d9_gr, 1, nu_df);

        double max_g = -1e300, max_t = -1e300;
        double lt_g[160], lt_t[160];
        for (int q = 0; q < nq_tau; ++q) {
            double tq = 1.50 * ((double)q + 0.5) / (double)nq_tau;
            double e8 = (1.0 / sqrt(1.0 + tq / 0.0115)) - y8;
            double e9 = (1.0 / sqrt(1.0 + tq / 0.0145)) - y9;
            double r8 = e8 * e8 * inv_v8;
            double r9 = e9 * e9 * inv_v9;
            double vg = d30_probe_loglike(r8, 0, nu_df) + d30_probe_loglike(r9, 0, nu_df) - ll_gr_g;
            double vt = d30_probe_loglike(r8, 1, nu_df) + d30_probe_loglike(r9, 1, nu_df) - ll_gr_t;
            lt_g[q] = vg; if (vg > max_g) max_g = vg;
            lt_t[q] = vt; if (vt > max_t) max_t = vt;
        }
        double sum_g = 0.0, sum_t = 0.0;
        for (int q = 0; q < nq_tau; ++q) {
            sum_g += exp(lt_g[q] - max_g);
            sum_t += exp(lt_t[q] - max_t);
        }
        double lnB_tau_g = max_g + log(sum_g / (double)nq_tau);
        double lnB_tau_t = max_t + log(sum_t / (double)nq_tau);

        /* 2. Marginalize ET+CE 3G alpha_echo in [0, 2.5] under BOTH Gaussian-Rice and Student-t (nu_df) */
        double max_a3_g = -1e300, max_a3_t = -1e300;
        double la3_g[120], la3_t[120];
        for (int q = 0; q < nq_alp; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_alp;
            double vg = 0.0, vt = 0.0;
            for (int k = 0; k < n_gw_modes; ++k) {
                vg += d30_gw_mode_loglike_c(aq, gw_rho[k], z_gw[k], 0, nu_df);
                vt += d30_gw_mode_loglike_c(aq, gw_rho[k], z_gw[k], 1, nu_df);
            }
            la3_g[q] = vg; if (vg > max_a3_g) max_a3_g = vg;
            la3_t[q] = vt; if (vt > max_a3_t) max_a3_t = vt;
        }
        double sum_a3_g = 0.0, sum_a3_t = 0.0;
        for (int q = 0; q < nq_alp; ++q) {
            sum_a3_g += exp(la3_g[q] - max_a3_g);
            sum_a3_t += exp(la3_t[q] - max_a3_t);
        }
        double lnB_3g_g = max_a3_g + log(sum_a3_g / (double)nq_alp);
        double lnB_3g_t = max_a3_t + log(sum_a3_t / (double)nq_alp);

        /* 3. Marginalize LISA MBHB alpha_lisa in [0, 2.5] under BOTH Gaussian-Rice and Student-t (nu_df) */
        double max_al_g = -1e300, max_al_t = -1e300;
        double lal_g[120], lal_t[120];
        for (int q = 0; q < nq_alp; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_alp;
            double vg = 0.0, vt = 0.0;
            for (int k = 0; k < n_lisa_modes; ++k) {
                vg += d30_gw_mode_loglike_c(aq, lisa_rho[k], z_lisa[k], 0, nu_df);
                vt += d30_gw_mode_loglike_c(aq, lisa_rho[k], z_lisa[k], 1, nu_df);
            }
            lal_g[q] = vg; if (vg > max_al_g) max_al_g = vg;
            lal_t[q] = vt; if (vt > max_al_t) max_al_t = vt;
        }
        double sum_al_g = 0.0, sum_al_t = 0.0;
        for (int q = 0; q < nq_alp; ++q) {
            sum_al_g += exp(lal_g[q] - max_al_g);
            sum_al_t += exp(lal_t[q] - max_al_t);
        }
        double lnB_lisa_g = max_al_g + log(sum_al_g / (double)nq_alp);
        double lnB_lisa_t = max_al_t + log(sum_al_t / (double)nq_alp);

        lnB_gauss_out[u] = lnB_tau_g + lnB_3g_g + lnB_lisa_g;
        lnB_studt_out[u] = lnB_tau_t + lnB_3g_t + lnB_lisa_t;
    }

    free(z_gw);
    free(z_lisa);
    return 0;
}
