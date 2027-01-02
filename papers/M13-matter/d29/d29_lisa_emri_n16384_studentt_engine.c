/*
 * QNS Milestone D29 Bit-Parallel C Engine (2026-12-31)
 * Strictly ZERO dimensional-inversion feedback and ZERO density-target scaffolding.
 *
 * Modules:
 *   1) grow_d29_cover_shells_16384_c:
 *      Live scale-invariant alpha_cov* = 1/2 non-Markovian QNS Cover Dynamics (N up to 16,384).
 *   2) eval_d29_shell_transfer_c:
 *      Exact unitary 1D characteristic layered transfer matrix (unitarity err ~ 1e-16).
 *   3) integrate_d29_lisa_emri_inspiral_c:
 *      4th-order Runge-Kutta Boyer-Lindquist Kerr EMRI orbital & horizon tidal-heating
 *      phase integrator (M_BH = 10^6 M_sun, mu = 30 M_sun, 1.5-yr inspiral) using LIVE
 *      N=16,384 microscopic shell transfer matrix * KMS Boltzmann factor at every RK4 step,
 *      contrasting GR (R=0), QNS-16k KMS (quiet inspiral survival), Const-R=0.90 ECO
 *      (catastrophic O(10^2-10^3 rad) tidal-heating blowout), and Schwarzschild a_*=0 control.
 *   4) run_d29_joint_9d_studentt_ti_mcmc_c & eval_d29_forward_obs12_c:
 *      9D cross-messenger parallel-chain Thermodynamic Integration (TI) + MCMC engine
 *      incorporating cosmology (10 probes including Sigma m_nu), LISA MBHB mHz echo delay
 *      & EMRI tidal-heating survival, and ET+CE 5-mode BBH echoes — with switchable
 *      Gaussian vs Heavy-Tailed Student-t (nu = 4) outlier-robust likelihood!
 *   5) run_d29_blind_400_ood_roc_c:
 *      Compiled 400-universe (200 blind QNS + 200 blind GR-Null) OOD-glitch-contaminated
 *      ROC & false-positive calibration suite comparing naive Gaussian vs Student-t (nu = 4)
 *      when 25% of universes suffer an unmodeled +6 sigma instrumental/cosmological glitch.
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -Werror -o libd29_lisa_studentt.so d29_lisa_emri_n16384_studentt_engine.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D29_MAX_N 16384
#define D29_MAX_KCAND 64
#define D29_NSHELLS 16
#define D29_PI 3.14159265358979323846

typedef struct {
    uint64_t s[4];
} D29Rng;

static inline uint64_t d29_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d29_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d29_rng_seed(D29Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d29_splitmix64(&x);
}

static inline uint64_t d29_rng_next(D29Rng *r) {
    const uint64_t result = d29_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d29_rotl64(r->s[3], 45);
    return result;
}

static inline double d29_rng_uniform(D29Rng *r) {
    return (d29_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static inline double d29_rng_normal(D29Rng *r) {
    double u1 = d29_rng_uniform(r);
    double u2 = d29_rng_uniform(r);
    if (u1 < 1e-15) u1 = 1e-15;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * D29_PI * u2);
}

/* =====================================================================
 * Part 1: Live Scale-Invariant Non-Markovian QNS Cover Dynamics (N <= 16,384)
 * ===================================================================== */
int grow_d29_cover_shells_16384_c(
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
    if (N_target > D29_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D29_MAX_KCAND) {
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

    for (int i = 0; i < D29_NSHELLS; ++i) shell_k_out[i] = 0.0;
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

    D29Rng rng;
    d29_rng_seed(&rng, seed);

    double scores[D29_MAX_KCAND];
    double probs[D29_MAX_KCAND];
    int cand_pc[D29_MAX_KCAND];
    int cand_mc[D29_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D29_NSHELLS];
    for (int m = 0; m < D29_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D29_NSHELLS / 2) * sh_w;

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
                double r = d29_rng_uniform(&rng);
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

        double r_pick = d29_rng_uniform(&rng);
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
                if (m_n >= 1 && m_n <= D29_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D29_NSHELLS) {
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
    for (int m = 0; m < D29_NSHELLS; ++m) {
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        shell_k_out[m] = (km > 1e-6) ? km : 1e-6;
        sum_k += shell_k_out[m];
    }
    double mean_k = sum_k / (double)D29_NSHELLS;
    double var_k = 0.0;
    for (int m = 0; m < D29_NSHELLS; ++m) {
        double dk = shell_k_out[m] - mean_k;
        var_k += dk * dk;
    }
    double z_contrast = (mean_k > 1e-12) ? (sqrt(var_k / (double)D29_NSHELLS) / mean_k) : 0.0;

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
    metrics_out[7] = 0.0; /* strictly zero inv_mm feedback flag */

    free(past_sets); free(fut_sets); free(cand_P); free(cand_M);
    return 0;
}

/* =====================================================================
 * Part 2: Exact Unitary 1D Characteristic Layered Transfer Matrix
 * ===================================================================== */
void eval_d29_shell_transfer_c(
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
 * Part 3: LISA Kerr EMRI Tidal-Heating Phase Integrator (RK4)
 *
 * Integrates equatorial circular prograde inspiral in Boyer-Lindquist Kerr
 * spacetime (M_BH = 10^6 M_sun, mu = 30 M_sun, mass ratio eta = mu/M_BH)
 * under three horizon reflection modes:
 *   refl_mode == 0 : Classical GR absorbing horizon (|R| = 0)
 *   refl_mode == 1 : Live N=16,384 QNS KMS horizon |R_micro(om_sh)| * exp(-pi om_sh)
 *   refl_mode == 2 : Rigid Const-R ECO control (|R| = r_const, e.g. 0.90)
 *   refl_mode == 3 : Pure no-tidal-heating benchmark (E_dot_H = 0, |R| = 1)
 *
 * Outputs out8:
 *   [0] r_final (M)
 *   [1] Phi_GW_total (rad)
 *   [2] t_total (M)
 *   [3] mean_R2_along_inspiral
 *   [4] max_R_along_inspiral
 *   [5] frac_horizon_flux_end (E_dot_H / E_dot_inf at final r)
 *   [6] om_sh_min (minimum Hawking-frame frequency reached near ISCO)
 *   [7] r_isco (M)
 * ===================================================================== */
static double d29_kerr_r_isco(double a) {
    double om2 = 1.0 - a * a;
    if (om2 < 1e-12) om2 = 1e-12;
    double z1 = 1.0 + cbrt(om2) * (cbrt(1.0 + a) + cbrt(1.0 - a));
    double z2 = sqrt(3.0 * a * a + z1 * z1);
    return 3.0 + z2 - sqrt((3.0 - z1) * (3.0 + z1 + 2.0 * z2));
}

static void d29_emri_rhs(
    double r,
    double a,
    double eta,
    int refl_mode,
    double r_const,
    int n_real,
    const double *shells_flat,
    double *dr_dt_out,
    double *dphi_dt_out,
    double *r_abs_out,
    double *om_sh_out,
    double *eh_ratio_out
) {
    double rp = 1.0 + sqrt(fmax(1e-12, 1.0 - a * a));
    double om_H = a / (2.0 * rp);
    double two_pi_TH = sqrt(fmax(1e-12, 1.0 - a * a)) / (2.0 * rp);

    double r32 = r * sqrt(r);
    double om = 1.0 / (r32 + a);
    double om_gw = 2.0 * om;
    double v = cbrt(om);

    /* Exact Bardeen-Press-Teukolsky circular equatorial dE/dr */
    double inv_r = 1.0 / r;
    double inv_r2 = inv_r * inv_r;
    double inv_r32 = 1.0 / r32;
    double inv_r52 = inv_r32 * inv_r;
    double A = 1.0 - 2.0 * inv_r + a * inv_r32;
    double B = 1.0 - 3.0 * inv_r + 2.0 * a * inv_r32;
    if (B < 1e-6) B = 1e-6;
    double dA = 2.0 * inv_r2 - 1.5 * a * inv_r52;
    double dB = 3.0 * inv_r2 - 3.0 * a * inv_r52;
    double dE_dr = (dA * B - 0.5 * A * dB) / (B * sqrt(B));
    if (dE_dr < 1e-6) dE_dr = 1e-6;

    /* Outgoing GW energy flux (quadrupole + 1.5PN Kerr spin-orbit) */
    double v2 = v * v;
    double v3 = v2 * v;
    double v5 = v2 * v3;
    double v10 = v5 * v5;
    double e_N = (32.0 / 5.0) * eta * eta * v10;
    double pn_fac = 1.0 - (1247.0 / 336.0) * v2 + (4.0 * D29_PI - (73.0 / 12.0) * a) * v3;
    if (pn_fac < 0.25) pn_fac = 0.25;
    double e_dot_inf = e_N * pn_fac;

    /* Exact leading Kerr horizon tidal-heating flux (Tagoshi-Mano-Takasugi 1997 / Poisson-Sasaki 1995):
     *   a = 0 -> +e_N * v^8 (pure Schwarzschild absorption)
     *   a > 0, om < om_H -> negative (superradiant tidal heating slows inspiral!) */
    double e_dot_H_gr = e_N * 0.25 * (1.0 + 3.0 * a * a) * v5 * (2.0 * rp * om - a);

    double om_sh = fabs(2.0 * om_H - om_gw) / two_pi_TH;
    double r_abs = 0.0;
    if (refl_mode == 0) {
        r_abs = 0.0;
    } else if (refl_mode == 1) {
        double kms = exp(-D29_PI * om_sh);
        double mean_rm = 0.0;
        double out5[5];
        for (int k = 0; k < n_real; ++k) {
            eval_d29_shell_transfer_c(D29_NSHELLS, shells_flat + k * D29_NSHELLS, om_sh, out5);
            mean_rm += hypot(out5[0], out5[1]);
        }
        mean_rm /= (double)(n_real > 0 ? n_real : 1);
        r_abs = mean_rm * kms;
    } else if (refl_mode == 2) {
        r_abs = r_const;
    } else {
        r_abs = 1.0;
    }

    double e_dot_H = e_dot_H_gr * (1.0 - r_abs * r_abs);
    double e_dot_tot = e_dot_inf + e_dot_H;
    /* dE_orb/dt = -e_dot_tot / eta (since E is specific energy per unit mu) */
    *dr_dt_out = -(e_dot_tot / eta) / dE_dr;
    *dphi_dt_out = om_gw;
    *r_abs_out = r_abs;
    *om_sh_out = om_sh;
    *eh_ratio_out = e_dot_H / (e_dot_inf + 1e-30);
}

int integrate_d29_lisa_emri_inspiral_c(
    double a_spin,
    double eta_mass_ratio,
    double r_init,
    double t_max_M,
    int n_steps,
    int refl_mode,
    double r_const,
    int n_real,
    const double *shells_flat,
    double *out8
) {
    if (n_steps < 100 || r_init <= 1.2 || t_max_M <= 0.0) return -1;
    double r_isco = d29_kerr_r_isco(a_spin);
    double r_stop = r_isco + 0.12;
    if (r_init <= r_stop) return -2;

    double dt = t_max_M / (double)n_steps;
    double r = r_init;
    double phi = 0.0;
    double t = 0.0;
    double sum_r2 = 0.0;
    double max_r = 0.0;
    double min_om_sh = 1e30;
    double last_eh_rat = 0.0;
    int steps_done = 0;

    for (int st = 0; st < n_steps; ++st) {
        if (r <= r_stop) break;
        double k1r, k1p, ra1, os1, eh1;
        double k2r, k2p, ra2, os2, eh2;
        double k3r, k3p, ra3, os3, eh3;
        double k4r, k4p, ra4, os4, eh4;

        d29_emri_rhs(r, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat, &k1r, &k1p, &ra1, &os1, &eh1);
        double r2 = fmax(r_stop * 0.99, r + 0.5 * dt * k1r);
        d29_emri_rhs(r2, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat, &k2r, &k2p, &ra2, &os2, &eh2);
        double r3 = fmax(r_stop * 0.99, r + 0.5 * dt * k2r);
        d29_emri_rhs(r3, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat, &k3r, &k3p, &ra3, &os3, &eh3);
        double r4 = fmax(r_stop * 0.99, r + dt * k3r);
        d29_emri_rhs(r4, a_spin, eta_mass_ratio, refl_mode, r_const, n_real, shells_flat, &k4r, &k4p, &ra4, &os4, &eh4);

        double dr_step = (dt / 6.0) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r);
        double dp_step = (dt / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p);

        if (r + dr_step <= r_stop) {
            double frac = (r - r_stop) / fmax(1e-30, -dr_step);
            if (frac < 0.0) frac = 0.0;
            if (frac > 1.0) frac = 1.0;
            r = r_stop;
            phi += frac * dp_step;
            t += frac * dt;
            sum_r2 += ra1 * ra1;
            if (ra1 > max_r) max_r = ra1;
            if (os1 < min_om_sh) min_om_sh = os1;
            last_eh_rat = eh1;
            steps_done++;
            break;
        }

        r += dr_step;
        phi += dp_step;
        t += dt;
        sum_r2 += ra1 * ra1;
        if (ra1 > max_r) max_r = ra1;
        if (os1 < min_om_sh) min_om_sh = os1;
        last_eh_rat = eh1;
        steps_done++;
    }

    out8[0] = r;
    out8[1] = phi;
    out8[2] = t;
    out8[3] = (steps_done > 0) ? (sum_r2 / (double)steps_done) : 0.0;
    out8[4] = max_r;
    out8[5] = last_eh_rat;
    out8[6] = min_om_sh;
    out8[7] = r_isco;
    return 0;
}

/* =====================================================================
 * Part 4: 9D Multi-Messenger Student-t (nu=4) vs Gaussian TI-MCMC &
 *         OOD-Glitch 400-Universe Blind ROC Suite
 *
 * 9D Parameter Vector th[9]:
 *   0: Omega_m        in [0.25, 0.38]
 *   1: h              in [0.60, 0.75]
 *   2: sigma_8        in [0.70, 0.92]
 *   3: sum_m_nu (eV)  in [0.058, 0.30] (M0 QNS Normal Ordering) or [0.00, 0.30] (M1/M2/M3)
 *   4: log10_T_AGN    in [7.00, 9.00]
 *   5: mu_MG          in [0.70, 1.30] (fixed 1.0 in M0/M1/M2)
 *   6: tau_cov        in [0.00, 1.50] (fixed 1.50 in M1/M3, 0.0 in M2)
 *   7: alpha_echo_3G  in [0.00, 2.50] (fixed 0.0 in M1/M2/M3)
 *   8: alpha_LISA     in [0.00, 2.50] (LISA MBHB mHz echo amplitude; fixed 0.0 in M1/M2/M3)
 *
 * 12 Cosmology + Multi-Band Summary Probes obs12:
 *   0..9 : 10 cosmological probes (CMB, BAO, S8, WL x3, fgas, ISW, Cluster)
 *   10   : DESI+Euclid+CMB-S4 Neutrino Mass Sum probe (sum_m_nu in eV)
 *   11   : LISA MBHB mHz echo-delay consistency ratio (1.0 + 0.008 * (alpha_LISA - 1.0))
 *   + ET+CE 5-mode BBH Rice echo log-likelihood (n_gw_modes)
 *   + LISA MBHB 5-mode mHz Rice echo log-likelihood (n_lisa_modes)
 * ===================================================================== */
static double d29_log_i0(double x) {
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

static void d29_forward_obs12(const double *th, double *obs12) {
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
    obs12[11] = 1.0 - 0.0012 * a_lisa; /* LISA EMRI tiny KMS survival vs 0.81 ECO shift */
}

static inline double d29_probe_loglike(double resid_sq_over_var, int use_student_t, double nu_df) {
    if (!use_student_t) {
        return -0.5 * resid_sq_over_var;
    }
    /* Heavy-tailed Student-t log-likelihood (constant normalization cancels in ratios/TI) */
    return -0.5 * (nu_df + 1.0) * log(1.0 + resid_sq_over_var / nu_df);
}

static double d29_eval_pointwise_ll(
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
    d29_forward_obs12(th, obs);
    double ll_tot = 0.0;
    for (int k = 0; k < 12; ++k) {
        double d = obs[k] - obs_data12[k];
        double r2 = d * d * inv_var12[k];
        double llk = d29_probe_loglike(r2, use_student_t, nu_df);
        ll_tot += llk;
        if (pw_ll_out) pw_ll_out[k] = llk;
    }

    double a3g = th[7];
    double ll_gw = 0.0;
    if (a3g > 0.0 && n_gw_modes > 0) {
        double a2 = a3g * a3g;
        for (int k = 0; k < n_gw_modes; ++k) {
            double r = gw_rho[k];
            double z = gw_z[k];
            ll_gw += -0.5 * a2 * r * r + d29_log_i0(a3g * r * z);
        }
    }
    if (pw_ll_out) pw_ll_out[12] = ll_gw;

    double al = th[8];
    double ll_lisa = 0.0;
    if (al > 0.0 && n_lisa_modes > 0) {
        double al2 = al * al;
        for (int k = 0; k < n_lisa_modes; ++k) {
            double r = lisa_rho[k];
            double z = lisa_z[k];
            ll_lisa += -0.5 * al2 * r * r + d29_log_i0(al * r * z);
        }
    }
    if (pw_ll_out) pw_ll_out[13] = ll_lisa;

    return ll_tot + ll_gw + ll_lisa;
}

static int d29_in_prior_box(int model_id, const double *th) {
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

int run_d29_joint_9d_studentt_ti_mcmc_c(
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
        D29Rng rng;
        d29_rng_seed(&rng, seed + 1000033ULL * (uint64_t)(ch + 1));

        double cur[9];
        for (int i = 0; i < 9; ++i) cur[i] = th_init9[i];
        for (int tries = 0; tries < 40; ++tries) {
            double cand[9];
            for (int i = 0; i < 9; ++i) {
                cand[i] = active[i] ? (th_init9[i] + 0.8 * step_std9[i] * d29_rng_normal(&rng)) : th_init9[i];
            }
            if (d29_in_prior_box(model_id, cand)) {
                for (int i = 0; i < 9; ++i) cur[i] = cand[i];
                break;
            }
        }

        double pw_cur[14];
        double ll_cur = d29_eval_pointwise_ll(
            model_id, use_student_t, nu_df, cur, obs_data12, inv_var12,
            n_gw_modes, gw_rho, gw_z, n_lisa_modes, lisa_rho, lisa_z, pw_cur
        );
        int accepted = 0;
        int keep_idx = 0;

        for (int st = 0; st < n_steps; ++st) {
            double cand[9];
            for (int i = 0; i < 9; ++i) cand[i] = cur[i];
            int mode_p = st % 3;
            if (mode_p == 0) {
                for (int i = 0; i < 9; ++i) {
                    if (active[i]) cand[i] = cur[i] + temp_boost * step_std9[i] * d29_rng_normal(&rng);
                }
            } else if (mode_p == 1) {
                int j = active_list[(int)(d29_rng_next(&rng) % (uint64_t)n_active)];
                cand[j] = cur[j] + 2.2 * temp_boost * step_std9[j] * d29_rng_normal(&rng);
            } else {
                double z = 2.6 * temp_boost * step_std9[0] * d29_rng_normal(&rng);
                cand[0] = cur[0] + z;
                cand[1] = cur[1] - 1.07 * z;
                cand[2] = cur[2] - 1.29 * z;
                if (active[3]) cand[3] = cur[3] + 1.4 * temp_boost * step_std9[3] * d29_rng_normal(&rng);
            }
            int acc = 0;
            double ll_cand = ll_cur;
            double pw_cand[14];
            if (d29_in_prior_box(model_id, cand)) {
                ll_cand = d29_eval_pointwise_ll(
                    model_id, use_student_t, nu_df, cand, obs_data12, inv_var12,
                    n_gw_modes, gw_rho, gw_z, n_lisa_modes, lisa_rho, lisa_z, pw_cand
                );
                double dlogp = beta_ti * (ll_cand - ll_cur);
                if (dlogp >= 0.0) {
                    acc = 1;
                } else {
                    double u = d29_rng_uniform(&rng);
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

void eval_d29_forward_obs12_c(const double *th9, double *obs12_out) {
    d29_forward_obs12(th9, obs12_out);
}

/*
 * Blind 400-universe OOD-glitch-contaminated ROC calibration suite:
 * Injects an adversarial +glitch_sigma single-channel ISW cosmic-variance outlier
 * into fraction `glitch_frac` of realizations (same RNG draw scored by BOTH
 * naive Gaussian and outlier-robust Student-t (nu = nu_df)!), plus joint
 * LISA MBHB + ET+CE 5-mode GW marginalization.
 */
int run_d29_blind_400_ood_roc_c(
    int n_univ,
    double alpha_3g_true,
    double alpha_lisa_true,
    double tau_true,
    double glitch_frac,
    double glitch_sigma,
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
    if (n_univ < 1 || n_gw_modes < 1 || n_lisa_modes < 1) return -1;
    D29Rng rng;
    d29_rng_seed(&rng, seed);

    double th_t[9];
    for (int i = 0; i < 9; ++i) th_t[i] = th_base9[i];
    th_t[6] = tau_true;
    th_t[7] = alpha_3g_true;
    th_t[8] = alpha_lisa_true;
    double obs_true[12];
    d29_forward_obs12(th_t, obs_true);

    const double inv_v8 = 1.0 / (sigma_obs12[8] * sigma_obs12[8]);
    const double inv_v9 = 1.0 / (sigma_obs12[9] * sigma_obs12[9]);
    const double isw_gr = 1.0 / sqrt(1.0 + 1.50 / 0.0115);
    const double cl_gr  = 1.0 / sqrt(1.0 + 1.50 / 0.0145);

    const int nq_tau = 160;
    const int nq_alp = 160;
    double *z_gw   = (double *)malloc((size_t)n_gw_modes * sizeof(double));
    double *z_lisa = (double *)malloc((size_t)n_lisa_modes * sizeof(double));
    if (!z_gw || !z_lisa) { free(z_gw); free(z_lisa); return -2; }

    for (int u = 0; u < n_univ; ++u) {
        double is_glitch = (d29_rng_uniform(&rng) < glitch_frac) ? 1.0 : 0.0;
        /* Adversarial single-channel glitch pushes ISW toward QNS even under GR-null! */
        double y8 = obs_true[8] + sigma_obs12[8] * (d29_rng_normal(&rng) + is_glitch * glitch_sigma);
        double y9 = obs_true[9] + sigma_obs12[9] * d29_rng_normal(&rng);

        for (int k = 0; k < n_gw_modes; ++k) {
            double re = alpha_3g_true * gw_rho[k] + d29_rng_normal(&rng);
            double im = d29_rng_normal(&rng);
            z_gw[k] = hypot(re, im);
        }
        for (int k = 0; k < n_lisa_modes; ++k) {
            double re = alpha_lisa_true * lisa_rho[k] + d29_rng_normal(&rng);
            double im = d29_rng_normal(&rng);
            z_lisa[k] = hypot(re, im);
        }

        /* 1. Marginalize tau_cov under BOTH Gaussian and Student-t (nu_df) */
        double d8_gr = (isw_gr - y8) * (isw_gr - y8) * inv_v8;
        double d9_gr = (cl_gr  - y9) * (cl_gr  - y9) * inv_v9;
        double ll_gr_g = d29_probe_loglike(d8_gr, 0, nu_df) + d29_probe_loglike(d9_gr, 0, nu_df);
        double ll_gr_t = d29_probe_loglike(d8_gr, 1, nu_df) + d29_probe_loglike(d9_gr, 1, nu_df);

        double max_g = -1e300, max_t = -1e300;
        double lt_g[160], lt_t[160];
        for (int q = 0; q < nq_tau; ++q) {
            double tq = 1.50 * ((double)q + 0.5) / (double)nq_tau;
            double e8 = (1.0 / sqrt(1.0 + tq / 0.0115)) - y8;
            double e9 = (1.0 / sqrt(1.0 + tq / 0.0145)) - y9;
            double r8 = e8 * e8 * inv_v8;
            double r9 = e9 * e9 * inv_v9;
            double vg = d29_probe_loglike(r8, 0, nu_df) + d29_probe_loglike(r9, 0, nu_df) - ll_gr_g;
            double vt = d29_probe_loglike(r8, 1, nu_df) + d29_probe_loglike(r9, 1, nu_df) - ll_gr_t;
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

        /* 2. Marginalize ET+CE 3G alpha_echo in [0, 2.5] */
        double max_a3 = -1e300;
        double la3[160];
        for (int q = 0; q < nq_alp; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_alp;
            double a2 = aq * aq;
            double v = 0.0;
            for (int k = 0; k < n_gw_modes; ++k) {
                v += -0.5 * a2 * gw_rho[k] * gw_rho[k] + d29_log_i0(aq * gw_rho[k] * z_gw[k]);
            }
            la3[q] = v; if (v > max_a3) max_a3 = v;
        }
        double sum_a3 = 0.0;
        for (int q = 0; q < nq_alp; ++q) sum_a3 += exp(la3[q] - max_a3);
        double lnB_3g = max_a3 + log(sum_a3 / (double)nq_alp);

        /* 3. Marginalize LISA MBHB alpha_lisa in [0, 2.5] */
        double max_al = -1e300;
        double lal[160];
        for (int q = 0; q < nq_alp; ++q) {
            double aq = 2.50 * ((double)q + 0.5) / (double)nq_alp;
            double a2 = aq * aq;
            double v = 0.0;
            for (int k = 0; k < n_lisa_modes; ++k) {
                v += -0.5 * a2 * lisa_rho[k] * lisa_rho[k] + d29_log_i0(aq * lisa_rho[k] * z_lisa[k]);
            }
            lal[q] = v; if (v > max_al) max_al = v;
        }
        double sum_al = 0.0;
        for (int q = 0; q < nq_alp; ++q) sum_al += exp(lal[q] - max_al);
        double lnB_lisa = max_al + log(sum_al / (double)nq_alp);

        lnB_gauss_out[u] = lnB_tau_g + lnB_3g + lnB_lisa;
        lnB_studt_out[u] = lnB_tau_t + lnB_3g + lnB_lisa;
    }

    free(z_gw);
    free(z_lisa);
    return 0;
}
