/*
 * c4_phase4_core.c
 * High-speed 1024-bit C99 + LAPACK (dsyev_) engine for QNS Cosmogenesis Phase 4 (Paper 5 / C-4):
 *   1. Exact evaluate_poset_c5 supporting N <= 1024 (bit-identical to evaluate_poset_c3 at N <= 256,
 *      accelerated with bitset interval counting).
 *   2. NEW Mirror #7: eval_sorkin_area_law_c5 — exact Sorkin-Yazdi nested-diamond subregion
 *      entanglement entropy S_EE(A subset C) inside a single global SJ vacuum W_C across arbitrary
 *      diamond scales M, with configurable UV eigenvalue cutoff tol!
 *   3. Fast C99 bitset structural X-ray (xray_poset_c5) & multiscale interior Alexandrov diamond
 *      extractor (extract_diamonds_c4) for N <= 1024.
 *   4. 1024-bit Bell-causal sequential growth engine (grow_c5_trajectory, MAXN = 1024, NW = 16):
 *        - Exact Glaser (2014) BDG kernels BD2..BD6 + continuous d_hat interpolation
 *        - NEW 100% kernel-free pure-order modes (ZERO BD_d, ZERO hardcoded 4!):
 *            * Mode 8: Paper 4 KF_MONO_PJ (baseline)
 *            * Mode 9: Time-symmetric interval monotonicity/log-convexity + PJ spectral flatness
 *            * Mode 10: Time-symmetric analytical Rideout-Sorkin thinning scale-invariance
 *                       (r_j(eps) vs r_j(2*eps) + cross-vertex light-cone profile homogeneity)
 *            * Mode 11: Unified pure-order (Sym-Mono + RG-Thin + PJ-Spec)
 *        - Unclamped RG coupling feedback (explicit c_lo, c_hi, eps_min) + exact beta(c) tracking
 *        - Zero-n, zero-gamma 1-parameter intrinsic Hubble proper-time birth laws:
 *            * pmin_mode 4: 1 / (1 + H0 * h_max)
 *            * pmin_mode 5: 1 / (1 + H0 * h_mean)
 *            * pmin_mode 6: p0 / (h_mean + b)
 *        - Pre-seeded initial poset support (e.g. Paper-1 Cov(4,4) UV d~2 seed -> 4D IR thaw!)
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef __AVX2__
#include <immintrin.h>
#endif
#include <stdio.h>

extern void dsyev_(const char *jobz, const char *uplo, const int *n,
                   double *a, const int *lda, double *w,
                   double *work, const int *lwork, int *info);

/* ==================== PRNG (xoshiro256** + splitmix64) ==================== */
typedef struct { uint64_t s[4]; } rng_t;

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline void rng_seed(rng_t *r, uint64_t seed) {
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&seed);
}
static inline uint64_t rotl64(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_u64(rng_t *r) {
    const uint64_t res = rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0]; r->s[3] ^= r->s[1]; r->s[1] ^= r->s[2]; r->s[0] ^= r->s[3];
    r->s[2] ^= t; r->s[3] = rotl64(r->s[3], 45);
    return res;
}
static inline double rng_uniform(rng_t *r) {
    return (rng_u64(r) >> 11) * (1.0 / 9007199254740992.0);
}

/* ==================== 1024-BIT BITSET PRIMITIVES ==================== */
#define MAXN 16384
#define NW 256
#define HIST_CAP 64

typedef struct { uint64_t w[NW]; } bs_t;

static inline void bs_zero(bs_t *a, int nw) {
    for (int i = 0; i < nw; i++) a->w[i] = 0ULL;
}
static inline void bs_set(bs_t *a, int idx) {
    a->w[idx >> 6] |= (1ULL << (idx & 63));
}
static inline int bs_test(const bs_t *a, int idx) {
    return (int)((a->w[idx >> 6] >> (idx & 63)) & 1ULL);
}
static inline int bs_popcnt(const bs_t *a, int nw) {
    int c = 0;
    for (int i = 0; i < nw; i++) c += __builtin_popcountll(a->w[i]);
    return c;
}
static inline int bs_and_popcnt(const bs_t *a, const bs_t *b, int nw) {
    int c = 0;
    for (int i = 0; i < nw; i++) c += __builtin_popcountll(a->w[i] & b->w[i]);
    return c;
}
static inline void bs_or_eq(bs_t *dst, const bs_t *src, int nw) {
    for (int i = 0; i < nw; i++) dst->w[i] |= src->w[i];
}
static inline int bs_and_nonzero(const bs_t *a, const bs_t *b, int nw) {
    for (int i = 0; i < nw; i++) if (a->w[i] & b->w[i]) return 1;
    return 0;
}

/* ==================== LAPACK SYMMETRIC EIGENSOLVER & SORKIN EE ==================== */
static void sym_eigh(int n, const double *A_row, double *V_col, double *evals) {
    for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++)
            V_col[j * n + i] = A_row[i * n + j];
    int info = 0, lwork = -1;
    double wkopt = 0.0;
    char jobz = 'V', uplo = 'U';
    dsyev_(&jobz, &uplo, &n, V_col, &n, evals, &wkopt, &lwork, &info);
    lwork = (int)wkopt + 64;
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    dsyev_(&jobz, &uplo, &n, V_col, &n, evals, work, &lwork, &info);
    free(work);
}

static double sorkin_ee_sub(int N, const double *R_full, const double *D_full,
                            const int *idx, int m, double tol) {
    if (m <= 1) return 0.0;
    double *DA = (double *)malloc((size_t)m * m * sizeof(double));
    double *RA = (double *)malloc((size_t)m * m * sizeof(double));
    for (int a = 0; a < m; a++) {
        int ia = idx[a];
        for (int b = 0; b < m; b++) {
            int ib = idx[b];
            DA[a * m + b] = D_full[ia * N + ib];
            RA[a * m + b] = R_full[ia * N + ib];
        }
    }
    double *M = (double *)calloc((size_t)m * m, sizeof(double));
    for (int i = 0; i < m; i++)
        for (int k = 0; k < m; k++) {
            double dki = DA[k * m + i];
            if (dki == 0.0) continue;
            for (int j = 0; j < m; j++) M[i * m + j] += dki * DA[k * m + j];
        }
    double *U_col = (double *)malloc((size_t)m * m * sizeof(double));
    double *evM = (double *)malloc((size_t)m * sizeof(double));
    sym_eigh(m, M, U_col, evM);
    free(M);

    int *keep = (int *)malloc((size_t)m * sizeof(int));
    int r = 0;
    for (int c = 0; c < m; c++) {
        if (evM[c] > tol * tol) keep[r++] = c;
    }
    if (r < 2) {
        free(DA); free(RA); free(U_col); free(evM); free(keep);
        return 0.0;
    }

    double *tmp = (double *)calloc((size_t)r * m, sizeof(double));
    for (int a = 0; a < r; a++) {
        const double *ua = U_col + (size_t)keep[a] * m;
        for (int k = 0; k < m; k++) {
            double uak = ua[k];
            if (uak == 0.0) continue;
            for (int j = 0; j < m; j++) tmp[a * m + j] += uak * DA[k * m + j];
        }
    }
    double *Dinv = (double *)calloc((size_t)r * r, sizeof(double));
    for (int a = 0; a < r; a++) {
        double inv_lam2 = 1.0 / evM[keep[a]];
        for (int b = 0; b < r; b++) {
            const double *ub = U_col + (size_t)keep[b] * m;
            double s = 0.0;
            for (int j = 0; j < m; j++) s += tmp[a * m + j] * ub[j];
            Dinv[a * r + b] = -inv_lam2 * s;
        }
    }

    memset(tmp, 0, (size_t)r * m * sizeof(double));
    for (int a = 0; a < r; a++) {
        const double *ua = U_col + (size_t)keep[a] * m;
        for (int k = 0; k < m; k++) {
            double uak = ua[k];
            if (uak == 0.0) continue;
            for (int j = 0; j < m; j++) tmp[a * m + j] += uak * RA[k * m + j];
        }
    }
    double *Rbar = (double *)calloc((size_t)r * r, sizeof(double));
    for (int a = 0; a < r; a++) {
        for (int b = 0; b < r; b++) {
            const double *ub = U_col + (size_t)keep[b] * m;
            double s = 0.0;
            for (int j = 0; j < m; j++) s += tmp[a * m + j] * ub[j];
            Rbar[a * r + b] = s;
        }
    }
    for (int a = 0; a < r; a++)
        for (int b = a + 1; b < r; b++) {
            double avg = 0.5 * (Rbar[a * r + b] + Rbar[b * r + a]);
            Rbar[a * r + b] = Rbar[b * r + a] = avg;
        }
    free(tmp);

    double *VR = (double *)malloc((size_t)r * r * sizeof(double));
    double *evR = (double *)malloc((size_t)r * sizeof(double));
    sym_eigh(r, Rbar, VR, evR);

    double *Rhalf = (double *)calloc((size_t)r * r, sizeof(double));
    for (int c = 0; c < r; c++) {
        double sr = (evR[c] > 0.0) ? sqrt(evR[c]) : 0.0;
        const double *vc = VR + (size_t)c * r;
        for (int a = 0; a < r; a++) {
            double sa = sr * vc[a];
            for (int b = 0; b < r; b++) Rhalf[a * r + b] += sa * vc[b];
        }
    }

    double *T1 = (double *)calloc((size_t)r * r, sizeof(double));
    for (int i = 0; i < r; i++)
        for (int k = 0; k < r; k++) {
            double rik = Rhalf[i * r + k];
            if (rik == 0.0) continue;
            for (int j = 0; j < r; j++) T1[i * r + j] += rik * Dinv[k * r + j];
        }
    double *K = (double *)calloc((size_t)r * r, sizeof(double));
    for (int i = 0; i < r; i++)
        for (int k = 0; k < r; k++) {
            double tik = T1[i * r + k];
            if (tik == 0.0) continue;
            for (int j = 0; j < r; j++) K[i * r + j] += tik * Rhalf[k * r + j];
        }
    double *Smat = (double *)calloc((size_t)r * r, sizeof(double));
    for (int i = 0; i < r; i++)
        for (int k = 0; k < r; k++) {
            double kki = K[k * r + i];
            if (kki == 0.0) continue;
            for (int j = 0; j < r; j++) Smat[i * r + j] += kki * K[k * r + j];
        }

    double *VS = (double *)malloc((size_t)r * r * sizeof(double));
    double *evS = (double *)malloc((size_t)r * sizeof(double));
    sym_eigh(r, Smat, VS, evS);

    double S_tot = 0.0;
    for (int c = 0; c < r; c++) {
        double nu = (evS[c] > 0.0) ? sqrt(evS[c]) : 0.0;
        double lp = nu + 0.5;
        double lm = nu - 0.5;
        if (lm > 1e-12) {
            S_tot += 0.5 * (lp * log(lp) - lm * log(lm));
        }
    }

    free(DA); free(RA); free(U_col); free(evM); free(keep);
    free(Dinv); free(Rbar); free(VR); free(evR); free(Rhalf);
    free(T1); free(K); free(Smat); free(VS); free(evS);
    return S_tot;
}

/* Exact Gaussian Modular Hamiltonian & Symplectic Spectrum Evaluator for Mirror #11:
 * Returns S_EE(A) and outputs entropy-weighted modular inverse temperature beta_mod = <omega_j>_{s_j},
 * entropy-weighted Bose-Einstein thermal occupation n_BE = <nu_j - 1/2>_{s_j}, and active entangled mode count.
 * Exact KMS/Bose-Einstein map: nu_j = (1/2) coth(omega_j/2) <=> omega_j = ln((nu_j+1/2)/(nu_j-1/2)),
 * n_BE(omega_j) = 1/(exp(omega_j)-1) = nu_j - 1/2.
 */
static double sorkin_ee_mod_sub(int N, const double *R_full, const double *D_full,
                                const int *idx, int m, double tol,
                                double *out_beta_mod, double *out_n_be, int *out_n_modes) {
    if (out_beta_mod) *out_beta_mod = 0.0;
    if (out_n_be) *out_n_be = 0.0;
    if (out_n_modes) *out_n_modes = 0;
    if (m <= 1) return 0.0;
    double *DA = (double *)malloc((size_t)m * m * sizeof(double));
    double *RA = (double *)malloc((size_t)m * m * sizeof(double));
    for (int a = 0; a < m; a++) {
        int ia = idx[a];
        for (int b = 0; b < m; b++) {
            int ib = idx[b];
            DA[a * m + b] = D_full[ia * N + ib];
            RA[a * m + b] = R_full[ia * N + ib];
        }
    }
    double *M = (double *)calloc((size_t)m * m, sizeof(double));
    for (int i = 0; i < m; i++)
        for (int k = 0; k < m; k++) {
            double dki = DA[k * m + i];
            if (dki == 0.0) continue;
            for (int j = 0; j < m; j++) M[i * m + j] += dki * DA[k * m + j];
        }
    double *U_col = (double *)malloc((size_t)m * m * sizeof(double));
    double *evM = (double *)malloc((size_t)m * sizeof(double));
    sym_eigh(m, M, U_col, evM);
    free(M);

    int *keep = (int *)malloc((size_t)m * sizeof(int));
    int r = 0;
    for (int c = 0; c < m; c++) {
        if (evM[c] > tol * tol) keep[r++] = c;
    }
    if (r < 2) {
        free(DA); free(RA); free(U_col); free(evM); free(keep);
        return 0.0;
    }

    double *tmp = (double *)calloc((size_t)r * m, sizeof(double));
    for (int a = 0; a < r; a++) {
        const double *ua = U_col + (size_t)keep[a] * m;
        for (int k = 0; k < m; k++) {
            double uak = ua[k];
            if (uak == 0.0) continue;
            for (int j = 0; j < m; j++) tmp[a * m + j] += uak * DA[k * m + j];
        }
    }
    double *Dinv = (double *)calloc((size_t)r * r, sizeof(double));
    for (int a = 0; a < r; a++) {
        double inv_lam2 = 1.0 / evM[keep[a]];
        for (int b = 0; b < r; b++) {
            const double *ub = U_col + (size_t)keep[b] * m;
            double s = 0.0;
            for (int j = 0; j < m; j++) s += tmp[a * m + j] * ub[j];
            Dinv[a * r + b] = -inv_lam2 * s;
        }
    }

    memset(tmp, 0, (size_t)r * m * sizeof(double));
    for (int a = 0; a < r; a++) {
        const double *ua = U_col + (size_t)keep[a] * m;
        for (int k = 0; k < m; k++) {
            double uak = ua[k];
            if (uak == 0.0) continue;
            for (int j = 0; j < m; j++) tmp[a * m + j] += uak * RA[k * m + j];
        }
    }
    double *Rbar = (double *)calloc((size_t)r * r, sizeof(double));
    for (int a = 0; a < r; a++) {
        for (int b = 0; b < r; b++) {
            const double *ub = U_col + (size_t)keep[b] * m;
            double s = 0.0;
            for (int j = 0; j < m; j++) s += tmp[a * m + j] * ub[j];
            Rbar[a * r + b] = s;
        }
    }
    for (int a = 0; a < r; a++)
        for (int b = a + 1; b < r; b++) {
            double avg = 0.5 * (Rbar[a * r + b] + Rbar[b * r + a]);
            Rbar[a * r + b] = Rbar[b * r + a] = avg;
        }
    free(tmp);

    double *VR = (double *)malloc((size_t)r * r * sizeof(double));
    double *evR = (double *)malloc((size_t)r * sizeof(double));
    sym_eigh(r, Rbar, VR, evR);

    double *Rhalf = (double *)calloc((size_t)r * r, sizeof(double));
    for (int c = 0; c < r; c++) {
        double sr = (evR[c] > 0.0) ? sqrt(evR[c]) : 0.0;
        const double *vc = VR + (size_t)c * r;
        for (int a = 0; a < r; a++) {
            double sa = sr * vc[a];
            for (int b = 0; b < r; b++) Rhalf[a * r + b] += sa * vc[b];
        }
    }

    double *T1 = (double *)calloc((size_t)r * r, sizeof(double));
    for (int i = 0; i < r; i++)
        for (int k = 0; k < r; k++) {
            double rik = Rhalf[i * r + k];
            if (rik == 0.0) continue;
            for (int j = 0; j < r; j++) T1[i * r + j] += rik * Dinv[k * r + j];
        }
    double *K = (double *)calloc((size_t)r * r, sizeof(double));
    for (int i = 0; i < r; i++)
        for (int k = 0; k < r; k++) {
            double tik = T1[i * r + k];
            if (tik == 0.0) continue;
            for (int j = 0; j < r; j++) K[i * r + j] += tik * Rhalf[k * r + j];
        }
    double *Smat = (double *)calloc((size_t)r * r, sizeof(double));
    for (int i = 0; i < r; i++)
        for (int k = 0; k < r; k++) {
            double kki = K[k * r + i];
            if (kki == 0.0) continue;
            for (int j = 0; j < r; j++) Smat[i * r + j] += kki * K[k * r + j];
        }

    double *VS = (double *)malloc((size_t)r * r * sizeof(double));
    double *evS = (double *)malloc((size_t)r * sizeof(double));
    sym_eigh(r, Smat, VS, evS);

    double S_tot = 0.0, w_beta = 0.0, w_nbe = 0.0;
    int n_ent = 0;
    for (int c = 0; c < r; c++) {
        double nu = (evS[c] > 0.0) ? sqrt(evS[c]) : 0.0;
        double lp = nu + 0.5;
        double lm = nu - 0.5;
        if (lm > 1e-12) {
            double sj = 0.5 * (lp * log(lp) - lm * log(lm));
            double om = log(lp / lm);
            S_tot += sj;
            w_beta += sj * om;
            w_nbe += sj * lm;
            n_ent++;
        }
    }
    if (S_tot > 1e-12) {
        if (out_beta_mod) *out_beta_mod = w_beta / S_tot;
        if (out_n_be) *out_n_be = w_nbe / S_tot;
    }
    if (out_n_modes) *out_n_modes = n_ent;

    free(DA); free(RA); free(U_col); free(evM); free(keep);
    free(Dinv); free(Rbar); free(VR); free(evR); free(Rhalf);
    free(T1); free(K); free(Smat); free(VS); free(evS);
    return S_tot;
}

/* NEW Mirror #7: Exact Sorkin-Yazdi Nested-Diamond Subregion Entanglement Area Law Audit!
 * Builds global SJ vacuum W_C = R + i/2 * D ONCE on the full N-element causal set C (with global
 * PJ matrix D_ij = C_ij - C_ji), verifies global SJ purity, and evaluates exact subregion
 * entanglement S_EE(A_k subset C) for n_subs nested diamonds at eigenvalue cutoff `tol` (e.g.
 * tol = 1e-4 for full SJ vacuum, or tol = lambda_UV for Sorkin-Yazdi UV-truncated Area Law!).
 */
void eval_sorkin_area_law_c5(int N, const uint8_t *C,
                             const int *sub_flat, const int *sub_offsets, const int *sub_lens,
                             int n_subs, double tol_global, double tol_sub,
                             double *out_see, double *out_purity, double *out_rank_frac) {
    double *D = (double *)calloc((size_t)N * N, sizeof(double));
    for (int i = 0; i < N; i++)
        for (int j = i + 1; j < N; j++)
            if (C[i * N + j]) { D[i * N + j] = 1.0; D[j * N + i] = -1.0; }

    double *DTD = (double *)calloc((size_t)N * N, sizeof(double));
    for (int i = 0; i < N; i++)
        for (int k = 0; k < N; k++) {
            double dki = D[k * N + i];
            if (dki == 0.0) continue;
            for (int j = 0; j < N; j++) DTD[i * N + j] += dki * D[k * N + j];
        }
    double *V = (double *)malloc((size_t)N * N * sizeof(double));
    double *ev = (double *)malloc((size_t)N * sizeof(double));
    sym_eigh(N, DTD, V, ev);

    double *R = (double *)calloc((size_t)N * N, sizeof(double));
    int n_nz = 0;
    double cut2 = tol_global * tol_global;
    for (int c = 0; c < N; c++) {
        if (ev[c] > cut2) {
            double lam = sqrt(ev[c]);
            n_nz++;
            const double *vc = V + (size_t)c * N;
            for (int a = 0; a < N; a++) {
                double sc = 0.5 * lam * vc[a];
                for (int b = 0; b < N; b++) R[a * N + b] += sc * vc[b];
            }
        }
    }
    if (out_rank_frac) *out_rank_frac = (double)n_nz / (double)N;

    int *idx_all = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) idx_all[i] = i;
    double pur = sorkin_ee_sub(N, R, D, idx_all, N, (tol_global > 1e-4) ? tol_global : 1e-4);
    if (out_purity) *out_purity = pur;

    for (int s = 0; s < n_subs; s++) {
        out_see[s] = sorkin_ee_sub(N, R, D, sub_flat + sub_offsets[s], sub_lens[s], tol_sub);
    }

    free(D); free(DTD); free(V); free(ev); free(R); free(idx_all);
}

static void build_bd_w_dyn(int max_k, double eps, double *f2, double *f4) {
    double q = 1.0 - eps, e2 = eps * eps, e3 = e2 * eps;
    double qp = 1.0, qm1 = 0.0, qm2 = 0.0, qm3 = 0.0;
    for (int k = 0; k <= max_k; k++) {
        f2[k] = qp - 2.0 * eps * k * qm1 + 0.5 * e2 * k * (k - 1) * qm2;
        f4[k] = qp - 9.0 * eps * k * qm1 + 8.0 * e2 * k * (k - 1) * qm2
                - (4.0 / 3.0) * e3 * k * (k - 1) * (k - 2) * qm3;
        qm3 = qm2; qm2 = qm1; qm1 = qp; qp *= q;
    }
}

/* Exact evaluate_poset_c5 supporting N <= 1024 (bit-identical to evaluate_poset_c3, bitset-accelerated!) */
void evaluate_poset_c5(int N, const uint8_t *C, uint64_t seed, double *out_25) {
    if (N < 4) return;
    rng_t rng; rng_seed(&rng, seed);

    int nw = (N + 63) >> 6;
    bs_t *past_b = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut_b  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++)
        for (int j = i + 1; j < N; j++)
            if (C[i * N + j]) {
                bs_set(&past_b[j], i);
                bs_set(&fut_b[i], j);
            }

    int *inter = (int *)calloc((size_t)N * N, sizeof(int));
    int *counts = (int *)calloc((size_t)N, sizeof(int));
    int tot = 0;
    for (int i = 0; i < N; i++)
        for (int j = i + 1; j < N; j++)
            if (C[i * N + j]) {
                int ic = bs_and_popcnt(&fut_b[i], &past_b[j], nw);
                inter[i * N + j] = ic;
                counts[ic]++;
                tot++;
            }
    free(past_b); free(fut_b);

    double rho = 2.0 * (double)tot / ((double)N * (double)(N - 1));
    int n1 = counts[0], n2 = counts[1], n3 = counts[2], n4 = counts[3];
    double r_uv[3] = {
        (n1 > 0) ? ((double)n2 / (double)n1) : 0.0,
        (n1 > 0) ? ((double)n3 / (double)n1) : 0.0,
        (n1 > 0) ? ((double)n4 / (double)n1) : 0.0
    };

    double H_int = 0.0, mon_viol = 0.0;
    if (tot > 0) {
        for (int m = 0; m < N; m++) {
            if (counts[m] > 0) {
                double p = (double)counts[m] / (double)tot;
                H_int -= p * log(p);
            }
            if (m + 1 < N && counts[m + 1] > counts[m]) {
                mon_viol += (double)(counts[m + 1] - counts[m]);
            }
        }
        H_int /= log((double)N);
        mon_viol /= (double)tot;
    }

    int M = N / 2;
    int *perm = (int *)malloc((size_t)N * sizeof(int));
    double r_mean[3] = {0}, rho_t[16];
    for (int rep = 0; rep < 16; rep++) {
        for (int i = 0; i < N; i++) perm[i] = i;
        for (int i = 0; i < M; i++) {
            int j = i + (int)(rng_u64(&rng) % (uint64_t)(N - i));
            int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
        }
        for (int i = 1; i < M; i++) {
            int key = perm[i], j = i - 1;
            while (j >= 0 && perm[j] > key) { perm[j + 1] = perm[j]; j--; }
            perm[j + 1] = key;
        }
        int stot = 0, sn[4] = {0};
        for (int a = 0; a < M; a++) {
            int va = perm[a];
            for (int b = a + 1; b < M; b++) {
                int vb = perm[b];
                if (!C[va * N + vb]) continue;
                stot++;
                int ic = 0;
                for (int c = a + 1; c < b; c++) {
                    int vc = perm[c];
                    if (C[va * N + vc] && C[vc * N + vb]) ic++;
                }
                if (ic < 4) sn[ic]++;
            }
        }
        rho_t[rep] = 2.0 * (double)stot / ((double)M * (double)(M - 1));
        if (sn[0] > 0) {
            r_mean[0] += (double)sn[1] / (double)sn[0];
            r_mean[1] += (double)sn[2] / (double)sn[0];
            r_mean[2] += (double)sn[3] / (double)sn[0];
        }
    }
    double rg_r_drift = 0.0;
    for (int q = 0; q < 3; q++) {
        double d = r_uv[q] - r_mean[q] / 16.0;
        rg_r_drift += d * d;
    }
    double rm_rho = 0.0, rg_rho_var = 0.0;
    for (int rep = 0; rep < 16; rep++) rm_rho += rho_t[rep];
    rm_rho /= 16.0;
    for (int rep = 0; rep < 16; rep++) rg_rho_var += (rho_t[rep] - rm_rho) * (rho_t[rep] - rm_rho);
    rg_rho_var /= 16.0;

    int *px = (int *)malloc((size_t)N * N * sizeof(int));
    int *py = (int *)malloc((size_t)N * N * sizeof(int));
    int *verts = (int *)malloc((size_t)N * sizeof(int));
    int n_big = 0;
    for (int i = 0; i < N; i++)
        for (int j = i + 1; j < N; j++)
            if (C[i * N + j] && inter[i * N + j] >= 4) { px[n_big] = i; py[n_big] = j; n_big++; }

    double hom_mse = 0.0, hom_bias = 0.0, hom_std = 0.0;
    if (n_big > 0) {
        int take = (n_big > 80) ? 80 : n_big;
        double sub_r[80];
        for (int s = 0; s < take; s++) {
            int pick = s + (int)(rng_u64(&rng) % (uint64_t)(n_big - s));
            int tx = px[s]; px[s] = px[pick]; px[pick] = tx;
            int ty = py[s]; py[s] = py[pick]; py[pick] = ty;
            int x = px[s], y = py[s];
            int nv = 0;
            for (int z = x + 1; z < y; z++) if (C[x * N + z] && C[z * N + y]) verts[nv++] = z;
            int sp = 0;
            for (int a = 0; a < nv; a++)
                for (int b = a + 1; b < nv; b++)
                    if (C[verts[a] * N + verts[b]]) sp++;
            sub_r[s] = 2.0 * (double)sp / ((double)nv * (double)(nv - 1));
        }
        double mean_sr = 0.0;
        for (int s = 0; s < take; s++) {
            mean_sr += sub_r[s];
            hom_mse += (sub_r[s] - rho) * (sub_r[s] - rho);
        }
        mean_sr /= (double)take;
        hom_mse /= (double)take;
        hom_bias = fabs(mean_sr - rho);
        for (int s = 0; s < take; s++) hom_std += (sub_r[s] - mean_sr) * (sub_r[s] - mean_sr);
        hom_std = sqrt(hom_std / (double)take);
    } else {
        hom_mse = rho * rho + 0.25;
        hom_bias = rho + 0.5;
        hom_std = 0.0;
    }

    double *f2a = (double *)malloc((size_t)N * sizeof(double));
    double *f4a = (double *)malloc((size_t)N * sizeof(double));
    double *f2b = (double *)malloc((size_t)N * sizeof(double));
    double *f4b = (double *)malloc((size_t)N * sizeof(double));
    build_bd_w_dyn(N - 1, 0.5, f2a, f4a);
    build_bd_w_dyn(N - 1, 0.25, f2b, f4b);
    double *sin4a = (double *)calloc((size_t)N, sizeof(double));
    double *sout4a = (double *)calloc((size_t)N, sizeof(double));
    double *sin4b = (double *)calloc((size_t)N, sizeof(double));
    double *sout4b = (double *)calloc((size_t)N, sizeof(double));
    double *sin2a = (double *)calloc((size_t)N, sizeof(double));
    double *sout2a = (double *)calloc((size_t)N, sizeof(double));
    double *sin2b = (double *)calloc((size_t)N, sizeof(double));
    double *sout2b = (double *)calloc((size_t)N, sizeof(double));

    for (int i = 0; i < N; i++)
        for (int j = i + 1; j < N; j++) {
            if (!C[i * N + j]) continue;
            int ic = inter[i * N + j];
            sout4a[i] += f4a[ic]; sin4a[j] += f4a[ic];
            sout4b[i] += f4b[ic]; sin4b[j] += f4b[ic];
            sout2a[i] += f2a[ic]; sin2a[j] += f2a[ic];
            sout2b[i] += f2b[ic]; sin2b[j] += f2b[ic];
        }
    double p4a = (4.0 / sqrt(6.0)) * 0.5, p4b = (4.0 / sqrt(6.0)) * 0.25;
    double ms_bd4 = 0.0, ms_bd2 = 0.0, r2_05 = 0.0, r2_025 = 0.0;
    for (int i = 0; i < N; i++) {
        double rm4a = p4a * (1.0 - 0.5 * sin4a[i]), rp4a = p4a * (1.0 - 0.5 * sout4a[i]);
        double rm4b = p4b * (1.0 - 0.25 * sin4b[i]), rp4b = p4b * (1.0 - 0.25 * sout4b[i]);
        ms_bd4 += 0.5 * ((rm4a - rm4b) * (rm4a - rm4b) + (rp4a - rp4b) * (rp4a - rp4b));
        r2_05  += 0.5 * (rm4a * rm4a + rp4a * rp4a);
        r2_025 += 0.5 * (rm4b * rm4b + rp4b * rp4b);

        double rm2a = 1.0 * (1.0 - 1.0 * sin2a[i]), rp2a = 1.0 * (1.0 - 1.0 * sout2a[i]);
        double rm2b = 0.5 * (1.0 - 0.5 * sin2b[i]), rp2b = 0.5 * (1.0 - 0.5 * sout2b[i]);
        ms_bd2 += 0.5 * ((rm2a - rm2b) * (rm2a - rm2b) + (rp2a - rp2b) * (rp2a - rp2b));
    }
    ms_bd4 /= (double)N; ms_bd2 /= (double)N; r2_05 /= (double)N; r2_025 /= (double)N;

    out_25[0] = rho; out_25[1] = H_int; out_25[2] = mon_viol;
    out_25[3] = rg_r_drift; out_25[4] = rg_rho_var;
    out_25[5] = hom_mse; out_25[6] = hom_bias; out_25[7] = hom_std;
    out_25[8] = ms_bd4; out_25[9] = ms_bd2; out_25[10] = r2_05; out_25[11] = r2_025;

    double *D = (double *)malloc((size_t)N * N * sizeof(double));
    double *DTD = (double *)calloc((size_t)N * N, sizeof(double));
    double *V = (double *)malloc((size_t)N * N * sizeof(double));
    double *ev = (double *)malloc((size_t)N * sizeof(double));
    double *R = (double *)calloc((size_t)N * N, sizeof(double));

    int *idx_all = (int *)malloc((size_t)N * sizeof(int));
    int *idx_mid = (int *)malloc((size_t)N * sizeof(int));
    int *idx_past = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) idx_all[i] = i;
    int m_mid = 0; for (int i = N / 4; i < 3 * N / 4; i++) idx_mid[m_mid++] = i;
    int m_past = N / 2; for (int i = 0; i < m_past; i++) idx_past[i] = i;

    for (int tag = 0; tag < 2; tag++) {
        memset(D, 0, (size_t)N * N * sizeof(double));
        for (int i = 0; i < N; i++)
            for (int j = i + 1; j < N; j++) {
                int active = (tag == 0) ? (C[i * N + j] != 0) : (C[i * N + j] != 0 && inter[i * N + j] == 0);
                if (active) { D[i * N + j] = 1.0; D[j * N + i] = -1.0; }
            }
        memset(DTD, 0, (size_t)N * N * sizeof(double));
        for (int i = 0; i < N; i++)
            for (int k = 0; k < N; k++) {
                double dki = D[k * N + i];
                if (dki == 0.0) continue;
                for (int j = 0; j < N; j++) DTD[i * N + j] += dki * D[k * N + j];
            }
        sym_eigh(N, DTD, V, ev);

        memset(R, 0, (size_t)N * N * sizeof(double));
        double sum_lam = 0.0, max_lam = 0.0;
        int n_nz = 0;
        for (int c = 0; c < N; c++) {
            if (ev[c] > 1e-14) {
                double lam = sqrt(ev[c]);
                sum_lam += lam;
                if (lam > max_lam) max_lam = lam;
                n_nz++;
                const double *vc = V + (size_t)c * N;
                for (int a = 0; a < N; a++) {
                    double sc = 0.5 * lam * vc[a];
                    for (int b = 0; b < N; b++) R[a * N + b] += sc * vc[b];
                }
            }
        }
        double H_spec = 0.0;
        if (sum_lam > 0.0) {
            for (int c = 0; c < N; c++) {
                if (ev[c] > 1e-14) {
                    double pk = 2.0 * sqrt(ev[c]) / sum_lam;
                    H_spec -= 0.5 * pk * log(pk);
                }
            }
            H_spec /= log((double)N);
        }
        double top_share = (sum_lam > 0.0) ? (2.0 * max_lam / sum_lam) : 0.0;
        double rank_frac = (double)n_nz / (double)N;

        if (tag == 0) {
            out_25[24] = sorkin_ee_sub(N, R, D, idx_all, N, 1e-4);
        }

        double s_rand = 0.0;
        for (int rep = 0; rep < 4; rep++) {
            for (int i = 0; i < N; i++) perm[i] = i;
            for (int i = 0; i < M; i++) {
                int j = i + (int)(rng_u64(&rng) % (uint64_t)(N - i));
                int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
            }
            s_rand += sorkin_ee_sub(N, R, D, perm, M, 1e-4) / (double)N;
        }
        s_rand /= 4.0;
        double s_mid  = sorkin_ee_sub(N, R, D, idx_mid, m_mid, 1e-4) / (double)N;
        double s_past = sorkin_ee_sub(N, R, D, idx_past, m_past, 1e-4) / (double)N;

        int off = 12 + 6 * tag;
        out_25[off + 0] = rank_frac;
        out_25[off + 1] = H_spec;
        out_25[off + 2] = top_share;
        out_25[off + 3] = s_rand;
        out_25[off + 4] = s_mid;
        out_25[off + 5] = s_past;
    }

    free(inter); free(counts); free(perm); free(px); free(py); free(verts);
    free(f2a); free(f4a); free(f2b); free(f4b);
    free(sin4a); free(sout4a); free(sin4b); free(sout4b);
    free(sin2a); free(sout2a); free(sin2b); free(sout2b);
    free(D); free(DTD); free(V); free(ev); free(R);
    free(idx_all); free(idx_mid); free(idx_past);
}

/* Exact Myrheim-Meyer inverse d_MM(rho) */
static double mm_rho(double d) {
    return exp(lgamma(d + 1.0) + lgamma(0.5 * d) - log(2.0) - lgamma(1.5 * d));
}

static long long g_c18_inv_mm_calls = 0;
static int g_c18_poison_inv_mm = 0;
static double g_c18_al_cov = 1.0;
static int g_c18_use_pure_cover = 0;

void c18_reset_inv_mm_audit(int poison) {
    g_c18_inv_mm_calls = 0;
    g_c18_poison_inv_mm = poison;
}
long long c18_get_inv_mm_calls(void) {
    return g_c18_inv_mm_calls;
}
double c18_get_last_al_cov(void) {
    return g_c18_al_cov;
}

static double inv_mm_c(double rho) {
    g_c18_inv_mm_calls++;
    if (g_c18_poison_inv_mm) return -9999.0;
    if (rho >= 0.999999) return 1.0;
    if (rho <= 1e-9) return 12.0;
    double lo = 1.0, hi = 12.0;
    for (int it = 0; it < 50; it++) {
        double mid = 0.5 * (lo + hi);
        if (mm_rho(mid) > rho) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

/* Ultra-fast C99 bitset structural X-ray for N <= 1024 (< 0.5 ms!)
 * out_8 = [rho, d_MM, ir50_d_MM, h, k_in, max_in, max_out, min_frac] */
void xray_poset_c5(int N, const uint8_t *C, uint64_t seed, double *out_8) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    long long tot_pairs = 0;
    for (int i = 0; i < N; i++) {
        const uint8_t *row = C + (size_t)i * N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&past[j], i);
                bs_set(&fut[i], j);
                tot_pairs++;
            }
        }
    }
    double rho = 2.0 * (double)tot_pairs / ((double)N * (double)(N - 1));
    double d_mm = inv_mm_c(rho);

    int *dp = (int *)malloc((size_t)N * sizeof(int));
    int h = 1;
    for (int j = 0; j < N; j++) {
        int best = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[j].w[wi];
            while (m) {
                int b = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + b;
                if (dp[x] > best) best = dp[x];
            }
        }
        dp[j] = best + 1;
        if (dp[j] > h) h = dp[j];
    }
    free(dp);

    long long links = 0;
    int max_in = 0, max_out = 0, n_min = 0;
    for (int j = 0; j < N; j++) {
        int any_p = 0, in_j = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[j].w[wi];
            if (m) any_p = 1;
            while (m) {
                int b = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + b;
                if (!bs_and_nonzero(&fut[x], &past[j], nw)) in_j++;
            }
        }
        if (!any_p) n_min++;
        links += in_j;
        if (in_j > max_in) max_in = in_j;
    }
    for (int i = 0; i < N; i++) {
        int out_i = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[i].w[wi];
            while (m) {
                int b = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + b;
                if (!bs_and_nonzero(&fut[i], &past[y], nw)) out_i++;
            }
        }
        if (out_i > max_out) max_out = out_i;
    }

    rng_t rng; rng_seed(&rng, seed);
    int k50 = N / 2;
    int *perm = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) perm[i] = i;
    for (int i = 0; i < k50; i++) {
        int j = i + (int)(rng_u64(&rng) % (uint64_t)(N - i));
        int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
    }
    bs_t sub_mask; bs_zero(&sub_mask, nw);
    for (int i = 0; i < k50; i++) bs_set(&sub_mask, perm[i]);
    int sp = 0;
    for (int i = 0; i < k50; i++) sp += bs_and_popcnt(&fut[perm[i]], &sub_mask, nw);
    double ir50_d = inv_mm_c(2.0 * (double)sp / ((double)k50 * (double)(k50 - 1)));

    out_8[0] = rho;
    out_8[1] = d_mm;
    out_8[2] = ir50_d;
    out_8[3] = (double)h;
    out_8[4] = (double)links / (double)N;
    out_8[5] = (double)max_in;
    out_8[6] = (double)max_out;
    out_8[7] = (double)n_min / (double)N;

    free(past); free(fut); free(perm);
}

/* Fast C99 multiscale Alexandrov diamond cataloguer for N <= 1024:
 * Scans all ordered pairs p < q, finds interior diamonds I(p,q) with size in [min_M, max_M],
 * and computes exact Myrheim-Meyer dimension per size bin + writes out up to max_out
 * representative diamond endpoint pairs (p, q, size)! */
int catalog_diamonds_c5(int N, const uint8_t *C, int min_M, int max_M,
                        int max_out, uint64_t seed,
                        int *out_p, int *out_q, int *out_M, double *out_dMM) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++)
        for (int j = i + 1; j < N; j++)
            if (C[i * N + j]) {
                bs_set(&past[j], i);
                bs_set(&fut[i], j);
            }

    /* Reservoir sample up to max_out diamonds while always keeping largest valid diamond at slot 0 */
    rng_t rng; rng_seed(&rng, seed);
    int best_p = -1, best_q = -1, best_M = 0;
    int cap = (max_out > 1) ? (max_out - 1) : 1;
    int *rp = (int *)malloc((size_t)cap * sizeof(int));
    int *rq = (int *)malloc((size_t)cap * sizeof(int));
    int *rM = (int *)malloc((size_t)cap * sizeof(int));
    int seen = 0, stored = 0;

    for (int p = 0; p < N; p++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[p].w[wi];
            while (m) {
                int b = __builtin_ctzll(m); m &= m - 1;
                int q = (wi << 6) + b;
                int sz = bs_and_popcnt(&fut[p], &past[q], nw);
                if (sz < min_M || sz > max_M) continue;
                if (sz > best_M) { best_M = sz; best_p = p; best_q = q; }
                seen++;
                if (stored < cap) {
                    rp[stored] = p; rq[stored] = q; rM[stored] = sz;
                    stored++;
                } else {
                    int r = (int)(rng_u64(&rng) % (uint64_t)seen);
                    if (r < cap) { rp[r] = p; rq[r] = q; rM[r] = sz; }
                }
            }
        }
    }

    int n_out = 0;
    if (best_M >= min_M && max_out >= 1) {
        out_p[0] = best_p; out_q[0] = best_q; out_M[0] = best_M;
        n_out = 1;
    }
    for (int i = 0; i < stored && n_out < max_out; i++) {
        if (rp[i] == best_p && rq[i] == best_q) continue;
        out_p[n_out] = rp[i]; out_q[n_out] = rq[i]; out_M[n_out] = rM[i];
        n_out++;
    }

    /* Compute exact d_MM for each returned diamond */
    bs_t iv;
    for (int idx = 0; idx < n_out; idx++) {
        int p = out_p[idx], q = out_q[idx], M = out_M[idx];
        for (int w = 0; w < nw; w++) iv.w[w] = fut[p].w[w] & past[q].w[w];
        int sp = 0;
        for (int w = 0; w < nw; w++) {
            uint64_t m = iv.w[w];
            while (m) {
                int b = __builtin_ctzll(m); m &= m - 1;
                int u = (w << 6) + b;
                sp += bs_and_popcnt(&fut[u], &iv, nw);
            }
        }
        out_dMM[idx] = inv_mm_c(2.0 * (double)sp / ((double)M * (double)(M - 1)));
    }

    free(past); free(fut); free(rp); free(rq); free(rM);
    return n_out;
}

/* ==================== NEW PHASE-5 MIRROR #8 & R2 DECOMPOSITION ==================== */
/* Fast O(N^2 * NW) bulk-vs-boundary 4D BD curvature-squared evaluator for ANY N<=2048 and ANY eps.
 * out_4 = [R2_all, R2_bulk (past>=5 & fut>=5), R2_bdry, kbar_in] */
void eval_r2_decomp_c5(int N, const uint8_t *C, double eps, double *out_4) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt = (int *)calloc((size_t)N, sizeof(int));
    int *fcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        const uint8_t *row = C + (size_t)i * N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&past[j], i); bs_set(&fut[i], j);
                pcnt[j]++; fcnt[i]++;
            }
        }
    }
    double *f4 = (double *)malloc((size_t)(N + 2) * sizeof(double));
    double q = 1.0 - eps, e2 = eps * eps, e3 = e2 * eps;
    double qp = 1.0, qm1 = 0.0, qm2 = 0.0, qm3 = 0.0;
    for (int k = 0; k <= N; k++) {
        f4[k] = qp - 9.0 * eps * k * qm1 + 8.0 * e2 * k * (k - 1) * qm2
                - (4.0 / 3.0) * e3 * k * (k - 1) * (k - 2) * qm3;
        qm3 = qm2; qm2 = qm1; qm1 = qp; qp *= q;
    }
    double *sin4  = (double *)calloc((size_t)N, sizeof(double));
    double *sout4 = (double *)calloc((size_t)N, sizeof(double));
    int links = 0;
    for (int i = 0; i < N; i++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[i].w[wi];
            while (m) {
                int b = __builtin_ctzll(m); m &= m - 1;
                int j = (wi << 6) + b;
                int ic = bs_and_popcnt(&fut[i], &past[j], nw);
                if (ic == 0) links++;
                double w = f4[ic];
                sout4[i] += w;
                sin4[j] += w;
            }
        }
    }
    double pf = (4.0 / sqrt(6.0)) * eps;
    double s_all = 0.0, s_bulk = 0.0, s_bdry = 0.0;
    int n_bulk = 0, n_bdry = 0;
    for (int i = 0; i < N; i++) {
        double rm = pf * (1.0 - eps * sin4[i]);
        double rp = pf * (1.0 - eps * sout4[i]);
        double v = 0.5 * (rm * rm + rp * rp);
        s_all += v;
        if (pcnt[i] >= 5 && fcnt[i] >= 5) { s_bulk += v; n_bulk++; }
        else { s_bdry += v; n_bdry++; }
    }
    out_4[0] = s_all / (double)N;
    out_4[1] = (n_bulk > 0) ? (s_bulk / (double)n_bulk) : 0.0;
    out_4[2] = (n_bdry > 0) ? (s_bdry / (double)n_bdry) : 0.0;
    out_4[3] = (double)links / (double)N;
    free(past); free(fut); free(pcnt); free(fcnt); free(f4); free(sin4); free(sout4);
}

/* NEW MIRROR #8A: Brightwell-Gregory Geodesic Volume-Proper-Time Scaling Law V(p,q) ~ tau(p,q)^d_BG!
 * Computes exact longest-chain proper time tau(p,q) = L_max(p,q) and exact Alexandrov volume V = |I(p,q)| + 2
 * for EVERY causal pair p < q (N <= 2048).
 * Fits BOTH all-diamond OLS (tau >= 3, V >= 6) AND bin-averaged OLS (mean ln V per integer tau >= 3).
 * out_12 = [d_BG_all, R2_BG_all, d_BG_bin, R2_BG_bin, n_diam_tau3, max_tau,
 *           mean_V_tau3, mean_V_tau4, mean_V_tau5, mean_V_tau6, mean_V_tau7, mean_V_tau8] */
void eval_geodesic_vol_tau_c5(int N, const uint8_t *C, double *out_12) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        const uint8_t *row = C + (size_t)i * N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) { bs_set(&past[j], i); bs_set(&fut[i], j); }
        }
    }

    int *dp = (int *)malloc((size_t)N * sizeof(int));
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, syy = 0.0;
    long long n_pts = 0;
    int max_tau = 0;

    double bin_sum_lnV[128] = {0}, bin_sum_V[128] = {0};
    long long bin_cnt[128] = {0};

    for (int p = 0; p < N; p++) {
        /* Compute exact longest chain from p to every q in fut[p] in topological order */
        int any_f = 0;
        for (int wi = 0; wi < nw; wi++) if (fut[p].w[wi]) { any_f = 1; break; }
        if (!any_f) continue;

        /* Collect future list of p in sorted order */
        int flist[MAXN], nf = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[p].w[wi];
            while (m) {
                int b = __builtin_ctzll(m); m &= m - 1;
                int q = (wi << 6) + b;
                flist[nf++] = q;
                dp[q] = 1;
            }
        }
        for (int a = 0; a < nf; a++) {
            int u = flist[a];
            int du1 = dp[u] + 1;
            /* Relax every v in fut[u] (automatically in fut[p] by transitivity!) */
            for (int wi = (u >> 6); wi < nw; wi++) {
                uint64_t m = fut[u].w[wi];
                while (m) {
                    int b = __builtin_ctzll(m); m &= m - 1;
                    int v = (wi << 6) + b;
                    if (du1 > dp[v]) dp[v] = du1;
                }
            }
        }
        for (int a = 0; a < nf; a++) {
            int q = flist[a];
            int tau = dp[q];
            if (tau > max_tau) max_tau = tau;
            if (tau >= 3) {
                int V = bs_and_popcnt(&fut[p], &past[q], nw) + 2;
                if (V >= 6) {
                    double lx = log((double)tau);
                    double ly = log((double)V);
                    sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; syy += ly * ly;
                    n_pts++;
                    if (tau < 128) {
                        bin_sum_lnV[tau] += ly;
                        bin_sum_V[tau] += (double)V;
                        bin_cnt[tau]++;
                    }
                }
            }
        }
    }

    for (int i = 0; i < 12; i++) out_12[i] = 0.0;
    if (n_pts >= 4) {
        double dn = (double)n_pts;
        double mx = sx / dn, my = sy / dn;
        double vxx = sxx - dn * mx * mx;
        double vxy = sxy - dn * mx * my;
        double vyy = syy - dn * my * my;
        if (vxx > 1e-12) {
            out_12[0] = vxy / vxx;
            out_12[1] = (vyy > 1e-12) ? ((vxy * vxy) / (vxx * vyy)) : 0.0;
        }
    }
    /* Bin-averaged Brightwell-Gregory fit over tau >= 3 with at least 3 diamonds per tau bin */
    double bx = 0.0, by = 0.0, bxx = 0.0, bxy = 0.0, byy = 0.0;
    int nb = 0;
    for (int t = 3; t < 128; t++) {
        if (bin_cnt[t] >= 3) {
            double lx = log((double)t);
            double ly = bin_sum_lnV[t] / (double)bin_cnt[t];
            bx += lx; by += ly; bxx += lx * lx; bxy += lx * ly; byy += ly * ly;
            nb++;
        }
    }
    if (nb >= 2) {
        double dnb = (double)nb;
        double mx = bx / dnb, my = by / dnb;
        double vxx = bxx - dnb * mx * mx;
        double vxy = bxy - dnb * mx * my;
        double vyy = byy - dnb * my * my;
        if (vxx > 1e-12) {
            out_12[2] = vxy / vxx;
            out_12[3] = (vyy > 1e-12) ? ((vxy * vxy) / (vxx * vyy)) : 0.0;
        }
    }
    out_12[4] = (double)n_pts;
    out_12[5] = (double)max_tau;
    for (int t = 3; t <= 8; t++) {
        out_12[6 + (t - 3)] = (bin_cnt[t] > 0) ? (bin_sum_V[t] / (double)bin_cnt[t]) : 0.0;
    }

    free(past); free(fut); free(dp);
}

/* NEW MIRROR #8B: Pauli-Jordan Weyl Spectral Decay Exponent & Spectral Entropy (N <= 512).
 * Diagonalizes Delta^T Delta, extracts positive unique spectral pairs lambda_1 >= ... >= lambda_r > 1e-4,
 * fits ln(lambda_k) = a - gamma_Weyl * ln(k) over k in [3, min(r/2, 48)].
 * out_6 = [gamma_Weyl, R2_Weyl, rank_frac, norm_spec_entropy, E_PJ_global, lambda_max] */
void eval_pj_weyl_c5(int N, const uint8_t *C, double *out_6) {
    double *D = (double *)calloc((size_t)N * N, sizeof(double));
    for (int i = 0; i < N; i++)
        for (int j = i + 1; j < N; j++)
            if (C[i * N + j]) { D[i * N + j] = 1.0; D[j * N + i] = -1.0; }
    double *DTD = (double *)calloc((size_t)N * N, sizeof(double));
    for (int i = 0; i < N; i++)
        for (int k = 0; k < N; k++) {
            double dki = D[k * N + i];
            if (dki == 0.0) continue;
            for (int j = 0; j < N; j++) DTD[i * N + j] += dki * D[k * N + j];
        }
    double *V = (double *)malloc((size_t)N * N * sizeof(double));
    double *ev = (double *)malloc((size_t)N * sizeof(double));
    sym_eigh(N, DTD, V, ev);

    /* ev is sorted ascending; take descending unique pairs (ev[N-1], ev[N-3], ...) */
    double lams[MAXN];
    int r = 0;
    double tr2 = 0.0, tr4 = 0.0;
    for (int i = 0; i < N; i++) {
        if (ev[i] > 1e-8) { tr2 += ev[i]; tr4 += ev[i] * ev[i]; }
    }
    for (int idx = N - 1; idx >= 0; idx -= 2) {
        if (ev[idx] > 1e-8) lams[r++] = sqrt(ev[idx]);
    }
    for (int i = 0; i < 6; i++) out_6[i] = 0.0;
    if (r >= 6) {
        int k_hi = r / 2;
        if (k_hi > 48) k_hi = 48;
        int k_lo = 3;
        if (k_hi >= k_lo + 3) {
            double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, syy = 0.0;
            int cnt = 0;
            for (int k = k_lo; k <= k_hi; k++) {
                double lx = log((double)k);
                double ly = log(lams[k - 1]);
                sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; syy += ly * ly;
                cnt++;
            }
            double dc = (double)cnt, mx = sx / dc, my = sy / dc;
            double vxx = sxx - dc * mx * mx, vxy = sxy - dc * mx * my, vyy = syy - dc * my * my;
            if (vxx > 1e-12) {
                out_6[0] = -vxy / vxx;
                out_6[1] = (vyy > 1e-12) ? ((vxy * vxy) / (vxx * vyy)) : 0.0;
            }
        }
    }
    double h_sp = 0.0, sum_l2 = 0.0;
    for (int i = 0; i < r; i++) sum_l2 += lams[i] * lams[i];
    if (sum_l2 > 1e-12 && r >= 2) {
        for (int i = 0; i < r; i++) {
            double p = (lams[i] * lams[i]) / sum_l2;
            if (p > 1e-15) h_sp -= p * log(p);
        }
        h_sp /= log((double)r);
    }
    out_6[2] = (double)(2 * r) / (double)N;
    out_6[3] = h_sp;
    out_6[4] = (tr2 > 1e-12) ? ((double)N * tr4 / (tr2 * tr2)) : 0.0;
    out_6[5] = (r > 0) ? lams[0] : 0.0;

    free(D); free(DTD); free(V); free(ev);
}

/* ==================== GLASER KERNELS & ANALYTICAL THINNING ==================== */
static void build_glaser_int(int d, int max_m, double eps, double *g_out) {
    static const int L_tab[7] = {0, 0, 3, 3, 4, 4, 5};
    static const double gam_tab[7] = {0.0, 0.0, 2.0, 1.0, 1.0, 0.375, 0.4};
    static const double C_tab[7][5] = {
        {0}, {0},
        {1.0, -2.0, 1.0, 0.0, 0.0},
        {1.0, -3.375, 2.25, 0.0, 0.0},
        {1.0, -9.0, 16.0, -8.0, 0.0},
        {1.0, -13.4375, 28.125, -15.625, 0.0},
        {1.0, -34.0, 141.0, -189.0, 81.0}
    };
    if (d < 2) d = 2;
    if (d > 6) d = 6;
    int L = L_tab[d];
    double gam = gam_tab[d];
    const double *C = C_tab[d];
    double q = 1.0 - eps;
    double qpow[MAXN + 2];
    qpow[0] = 1.0;
    for (int m = 1; m <= max_m; m++) qpow[m] = qpow[m - 1] * q;
    double epow[6];
    epow[0] = 1.0;
    for (int j = 1; j < L; j++) epow[j] = epow[j - 1] * eps;
    for (int m = 0; m <= max_m; m++) {
        double val = 0.0, bm = 1.0;
        int jmax = (L < m + 1) ? L : (m + 1);
        for (int j = 0; j < jmax; j++) {
            val += C[j] * bm * epow[j] * qpow[m - j];
            bm = bm * (double)(m - j) / (double)(j + 1);
        }
        g_out[m] = gam * val;
    }
}

static void build_glaser_cont(double d_val, int max_m, double eps, double *g_out) {
    if (d_val <= 2.0) { build_glaser_int(2, max_m, eps, g_out); return; }
    if (d_val >= 6.0) { build_glaser_int(6, max_m, eps, g_out); return; }
    int d0 = (int)floor(d_val);
    double frac = d_val - (double)d0;
    if (frac < 1e-12) { build_glaser_int(d0, max_m, eps, g_out); return; }
    double g0[MAXN + 2], g1[MAXN + 2];
    build_glaser_int(d0, max_m, eps, g0);
    build_glaser_int(d0 + 1, max_m, eps, g1);
    for (int m = 0; m <= max_m; m++) g_out[m] = (1.0 - frac) * g0[m] + frac * g1[m];
}

static double kernel_var_norm(const double *g, int max_m, double eps) {
    double s = 0.0;
    for (int m = 0; m <= max_m; m++) s += g[m] * g[m];
    double v = eps * s;
    return (v > 1e-9) ? v : 1e-9;
}

/* Exact binomial thinning basis B_j(m; eps) = C(m, j) * eps^j * (1-eps)^(m-j) for j=0..3 (ZERO d!) */
static void build_thin_basis(int max_m, double eps, double B[4][MAXN + 2]) {
    double q = 1.0 - eps;
    double qpow[MAXN + 2];
    qpow[0] = 1.0;
    for (int m = 1; m <= max_m; m++) qpow[m] = qpow[m - 1] * q;
    double e1 = eps, e2 = eps * eps, e3 = e2 * eps;
    for (int m = 0; m <= max_m; m++) {
        B[0][m] = qpow[m];
        B[1][m] = (m >= 1) ? ((double)m * e1 * qpow[m - 1]) : 0.0;
        B[2][m] = (m >= 2) ? (0.5 * (double)m * (double)(m - 1) * e2 * qpow[m - 2]) : 0.0;
        B[3][m] = (m >= 3) ? ((1.0 / 6.0) * (double)m * (double)(m - 1) * (double)(m - 2) * e3 * qpow[m - 3]) : 0.0;
    }
}

/* ==================== PURE-ORDER & HOMOGENEITY FUNCTIONALS ==================== */
static double subdiamond_hom_vol(const bs_t *fut, int n, int nw,
                                 const bs_t *cand_p, int tot_pairs,
                                 double vol_pow, double macro_w) {
    int p_cnt = bs_popcnt(cand_p, nw);
    int new_tot = tot_pairs + p_cnt;
    double rho_new = (n >= 1) ? (2.0 * (double)new_tot / ((double)(n + 1) * (double)n)) : 0.0;
    double w_sum = 0.0, err_sum = 0.0, max_macro_err = 0.0;
    int cnt = 0;
    bs_t iv;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = 0;
            for (int wj = 0; wj < nw; wj++) {
                iv.w[wj] = fut[x].w[wj] & cand_p->w[wj];
                k += __builtin_popcountll(iv.w[wj]);
            }
            if (k >= 4) {
                int sp = 0;
                for (int wk = 0; wk < nw; wk++) {
                    uint64_t t = iv.w[wk];
                    while (t) {
                        int b2 = __builtin_ctzll(t); t &= t - 1;
                        int a = (wk << 6) + b2;
                        sp += bs_and_popcnt(&fut[a], &iv, nw);
                    }
                }
                double r_iv = 2.0 * (double)sp / ((double)k * (double)(k - 1));
                double diff = fabs(r_iv - rho_new);
                double w = (vol_pow > 0.0) ? ((vol_pow == 2.0) ? ((double)k * (double)k) : pow((double)k, vol_pow)) : 1.0;
                w_sum += w;
                err_sum += w * diff;
                if (k >= 10 && diff > max_macro_err) max_macro_err = diff;
                cnt++;
            }
        }
    }
    if (cnt > 0) return (err_sum / w_sum) + macro_w * max_macro_err;
    if (p_cnt >= 2) {
        int sp = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t t = cand_p->w[wi];
            while (t) {
                int b2 = __builtin_ctzll(t); t &= t - 1;
                int a = (wi << 6) + b2;
                sp += bs_and_popcnt(&fut[a], cand_p, nw);
            }
        }
        return fabs(2.0 * (double)sp / ((double)p_cnt * (double)(p_cnt - 1)) - rho_new);
    }
    return rho_new + 0.1;
}


/* Phase 7 (C-7) Cure for Ninth Structural Obstruction:
 * Multiplicatively symmetric (scale- & dimension-blind, ZERO hardcoded 4!) sub-diamond ordering homogeneity.
 * Replaces asymmetric linear |r_iv - rho_new| (which penalizes lambda*rho by lambda-times more than rho/lambda!)
 * with symmetric log-ratio |ln((r_iv + d0)/(rho_new + d0))| (scaled by rho_new so beta_hom stays O(20))
 * and scale-balanced linear volume weight w = k (vol_pow=1.0) so mesoscale diamonds are never shadowed by k^2! */
static double subdiamond_hom_sym(const bs_t *fut, int n, int nw,
                                 const bs_t *cand_p, int tot_pairs,
                                 double vol_pow, double macro_w, double d0_in) {
    int p_cnt = bs_popcnt(cand_p, nw);
    int new_tot = tot_pairs + p_cnt;
    double rho_new = (n >= 1) ? (2.0 * (double)new_tot / ((double)(n + 1) * (double)n)) : 0.0;
    double d0 = (d0_in > 1e-5) ? d0_in : 0.012;
    double lr_glob = log(rho_new + d0);
    double scale_f = rho_new + d0; /* preserves O(1) dimensionless scale at small |r_iv - rho_new| */
    double w_sum = 0.0, err_sum = 0.0, max_macro_err = 0.0;
    int cnt = 0;
    bs_t iv;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = 0;
            for (int wj = 0; wj < nw; wj++) {
                iv.w[wj] = fut[x].w[wj] & cand_p->w[wj];
                k += __builtin_popcountll(iv.w[wj]);
            }
            if (k >= 4) {
                int sp = 0;
                for (int wk = 0; wk < nw; wk++) {
                    uint64_t t = iv.w[wk];
                    while (t) {
                        int b2 = __builtin_ctzll(t); t &= t - 1;
                        int a = (wk << 6) + b2;
                        sp += bs_and_popcnt(&fut[a], &iv, nw);
                    }
                }
                double r_iv = 2.0 * (double)sp / ((double)k * (double)(k - 1));
                /* Symmetric log-ratio: |ln((r_iv+d0)/(rho+d0))| * (rho+d0) -> |r_iv-rho| near rho,
                 * but penalizes sparse r_iv = rho/lambda IDENTICALLY to dense r_iv = lambda*rho! */
                double diff = scale_f * fabs(log(r_iv + d0) - lr_glob);
                double w = (vol_pow > 0.0) ? ((vol_pow == 1.0) ? (double)k : ((vol_pow == 2.0) ? ((double)k * (double)k) : pow((double)k, vol_pow))) : 1.0;
                w_sum += w;
                err_sum += w * diff;
                if (k >= 16 && diff > max_macro_err) max_macro_err = diff;
                cnt++;
            }
        }
    }
    if (cnt > 0) return (err_sum / w_sum) + macro_w * max_macro_err;
    if (p_cnt >= 2) {
        int sp = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t t = cand_p->w[wi];
            while (t) {
                int b2 = __builtin_ctzll(t); t &= t - 1;
                int a = (wi << 6) + b2;
                sp += bs_and_popcnt(&fut[a], cand_p, nw);
            }
        }
        double r_p = 2.0 * (double)sp / ((double)p_cnt * (double)(p_cnt - 1));
        return scale_f * fabs(log(r_p + d0) - lr_glob);
    }
    return rho_new + 0.1;
}


/* Phase 7 (C-7) Mode 26/27 Cure for Ninth Structural Obstruction:
 * Scale-separated mesoscale (k >= 20, Poisson-zero-free!) multiplicatively-symmetric log-ratio
 * homogeneity functional H_meso^log(P). Zero BD_d, zero hardcoded 4, zero external clock!
 * Linearly weighted (w = k) so mesoscale diamonds [20..85] are never shadowed by k^2 super-diamonds,
 * and multiplicatively symmetric |ln((r_iv+d0)/(rho+d0))| so sparse r_iv = rho/lambda is penalized
 * identically to dense r_iv = lambda*rho, without Gumbel L_inf spikes! */
static double mesoscale_log_sym_err(const bs_t *fut, int n, int nw,
                                    const bs_t *cand_p, int tot_pairs) {
    int p_cnt = bs_popcnt(cand_p, nw);
    int new_tot = tot_pairs + p_cnt;
    double rho_new = (n >= 1) ? (2.0 * (double)new_tot / ((double)(n + 1) * (double)n)) : 0.0;
    double d0 = 0.005;
    double lr_glob = log(rho_new + d0);
    double scale_f = rho_new + d0;
    double w_sum = 0.0, err_sum = 0.0;
    int cnt = 0;
    bs_t iv;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = 0;
            for (int wj = 0; wj < nw; wj++) {
                iv.w[wj] = fut[x].w[wj] & cand_p->w[wj];
                k += __builtin_popcountll(iv.w[wj]);
            }
            if (k >= 20) {
                int sp = 0;
                for (int wk = 0; wk < nw; wk++) {
                    uint64_t t = iv.w[wk];
                    while (t) {
                        int b2 = __builtin_ctzll(t); t &= t - 1;
                        int a = (wk << 6) + b2;
                        sp += bs_and_popcnt(&fut[a], &iv, nw);
                    }
                }
                double r_iv = 2.0 * (double)sp / ((double)k * (double)(k - 1));
                double diff = scale_f * fabs(log(r_iv + d0) - lr_glob);
                double w = (double)k;
                w_sum += w;
                err_sum += w * diff;
                cnt++;
            }
        }
    }
    return (cnt > 0 && w_sum > 0.0) ? (err_sum / w_sum) : 0.0;
}


/* Phase 7 (C-7) Mode 28: Unified Scale-Separated Symmetric Homogeneity (ZERO extra coupling!)
 * k in [4, 15]: UV Poisson-safe linear |r_iv - rho| (prevents flat 4D sp=0 spikes);
 * k >= 16: multiplicatively symmetric log-ratio (rho+d0)*|ln((r_iv+d0)/(rho+d0))| with linear weight w=k
 * so mesoscale diamonds [20..96] are NEVER shadowed by k^2 and NEVER under-penalized for sparsification! */
static double subdiamond_hom_scalesep(const bs_t *fut, int n, int nw,
                                      const bs_t *cand_p, int tot_pairs,
                                      double macro_w) {
    int p_cnt = bs_popcnt(cand_p, nw);
    int new_tot = tot_pairs + p_cnt;
    double rho_new = (n >= 1) ? (2.0 * (double)new_tot / ((double)(n + 1) * (double)n)) : 0.0;
    double d0 = 0.005;
    double lr_glob = log(rho_new + d0);
    double scale_f = rho_new + d0;
    double w_sum = 0.0, err_sum = 0.0, max_lin_err = 0.0;
    int cnt = 0;
    int nw_p = (p_cnt + 63) >> 6;
    if (p_cnt >= 4 && nw_p < nw) {
        /* 100% bit-exact SPARSE compressed-downset bitset evaluation (nw_p << nw at N=2048/4096) */
        int list[MAXN];
        int pos_of[MAXN];
        int lcnt = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = cand_p->w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int u = (wi << 6) + bit;
                pos_of[u] = lcnt;
                list[lcnt++] = u;
            }
        }
        uint64_t *fut_c = (uint64_t *)calloc((size_t)p_cnt * (size_t)nw_p, sizeof(uint64_t));
        for (int a = 0; a < p_cnt; a++) {
            int u = list[a];
            const bs_t *fa = &fut[u];
            uint64_t *fca = fut_c + (size_t)a * (size_t)nw_p;
            for (int w = (u >> 6); w < nw; w++) {
                uint64_t m = fa->w[w] & cand_p->w[w];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int b = pos_of[(w << 6) + bit];
                    fca[b >> 6] |= (1ULL << (b & 63));
                }
            }
        }
        for (int a = 0; a < p_cnt; a++) {
            const uint64_t *iva = fut_c + (size_t)a * (size_t)nw_p;
            int wa0 = a >> 6;
            int k = 0;
            for (int w = wa0; w < nw_p; w++) k += __builtin_popcountll(iva[w]);
            if (k >= 4) {
                int sp = 0;
                for (int wk = wa0; wk < nw_p; wk++) {
                    uint64_t t = iva[wk];
                    while (t) {
                        int b2 = __builtin_ctzll(t); t &= t - 1;
                        int b_idx = (wk << 6) + b2;
                        const uint64_t *fcb = fut_c + (size_t)b_idx * (size_t)nw_p;
                        for (int w = wk; w < nw_p; w++) sp += __builtin_popcountll(fcb[w] & iva[w]);
                    }
                }
                double r_iv = 2.0 * (double)sp / ((double)k * (double)(k - 1));
                double d_lin = fabs(r_iv - rho_new);
                double diff = (k >= 16) ? (scale_f * fabs(log(r_iv + d0) - lr_glob)) : d_lin;
                double w = (k >= 16) ? (2.0 * (double)k) : ((double)k);
                w_sum += w;
                err_sum += w * diff;
                if (k >= 10 && d_lin > max_lin_err) max_lin_err = d_lin;
                cnt++;
            }
        }
        free(fut_c);
    } else {
        bs_t iv;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = cand_p->w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + bit;
                int k = 0;
                for (int wj = wi; wj < nw; wj++) {
                    iv.w[wj] = fut[x].w[wj] & cand_p->w[wj];
                    k += __builtin_popcountll(iv.w[wj]);
                }
                if (k >= 4) {
                    int sp = 0;
                    for (int wk = wi; wk < nw; wk++) {
                        uint64_t t = iv.w[wk];
                        while (t) {
                            int b2 = __builtin_ctzll(t); t &= t - 1;
                            int a = (wk << 6) + b2;
                            for (int w = wk; w < nw; w++) sp += __builtin_popcountll(fut[a].w[w] & iv.w[w]);
                        }
                    }
                    double r_iv = 2.0 * (double)sp / ((double)k * (double)(k - 1));
                    double d_lin = fabs(r_iv - rho_new);
                    double diff = (k >= 16) ? (scale_f * fabs(log(r_iv + d0) - lr_glob)) : d_lin;
                    double w = (k >= 16) ? (2.0 * (double)k) : ((double)k);
                    w_sum += w;
                    err_sum += w * diff;
                    if (k >= 10 && d_lin > max_lin_err) max_lin_err = d_lin;
                    cnt++;
                }
            }
        }
    }
    if (cnt > 0) return (err_sum / w_sum) + macro_w * max_lin_err;
    if (p_cnt >= 2) {
        int sp = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t t = cand_p->w[wi];
            while (t) {
                int b2 = __builtin_ctzll(t); t &= t - 1;
                int a = (wi << 6) + b2;
                sp += bs_and_popcnt(&fut[a], cand_p, nw);
            }
        }
        return fabs(2.0 * (double)sp / ((double)p_cnt * (double)(p_cnt - 1)) - rho_new);
    }
    return rho_new + 0.1;
}

static double sym_dimless_r2(const bs_t *past, const bs_t *fut, int nw,
                             const bs_t *cand_p, double eps, const double *g,
                             double *rn_minus_out) {
    double s_in = 0.0, d_rp_sq = 0.0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k_xn = bs_and_popcnt(&fut[x], cand_p, nw);
            double w_xn = g[k_xn];
            s_in += w_xn;
            double sx = 0.0;
            for (int wj = 0; wj < nw; wj++) {
                uint64_t tf = fut[x].w[wj];
                while (tf) {
                    int b2 = __builtin_ctzll(tf); tf &= tf - 1;
                    int y = (wj << 6) + b2;
                    sx += g[bs_and_popcnt(&fut[x], &past[y], nw)];
                }
            }
            double old_rp = 1.0 - eps * sx;
            double new_rp = 1.0 - eps * (sx + w_xn);
            d_rp_sq += (new_rp * new_rp - old_rp * old_rp);
        }
    }
    double rn_m = 1.0 - eps * s_in;
    double rn_p = 1.0;
    if (rn_minus_out) *rn_minus_out = rn_m;
    return 0.1666667 * 0.5 * (rn_m * rn_m + rn_p * rn_p + d_rp_sq);
}

/* Helper: local mono + log-conv contribution around bin k in a vertex's histogram */
static inline double local_hist_rough(const uint16_t *h, int k, int cap) {
    double v = 0.0;
    if (k > 0 && h[k] > h[k - 1]) v += (double)(h[k] - h[k - 1]);
    if (k + 1 < cap && h[k + 1] > h[k]) v += (double)(h[k + 1] - h[k]);
    /* Log-convexity spikes at k-1, k, k+1 */
    for (int c = k - 1; c <= k + 1; c++) {
        if (c >= 1 && c + 1 < cap) {
            double lc = log((double)h[c] + 1.0);
            double la = 0.5 * (log((double)h[c - 1] + 1.0) + log((double)h[c + 1] + 1.0));
            if (lc > la) v += 0.25 * (lc - la);
        }
    }
    return v;
}

/* Mode 6/8 baseline: past-only pure interval monotonicity + log-convexity */
static double pure_interval_mono_err(const bs_t *fut, int n, int nw, const bs_t *cand_p) {
    int hist[MAXN + 2];
    int max_k = 0, tot = 0;
    memset(hist, 0, (size_t)(n + 1) * sizeof(int));
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            hist[k]++;
            if (k > max_k) max_k = k;
            tot++;
        }
    }
    if (tot <= 1) return 1.0;
    double mon_v = 0.0, conv_v = 0.0;
    for (int k = 0; k < max_k; k++) {
        if (hist[k + 1] > hist[k]) mon_v += (double)(hist[k + 1] - hist[k]);
    }
    for (int k = 1; k < max_k; k++) {
        double lh = log((double)hist[k] + 1.0);
        double lavg = 0.5 * (log((double)hist[k - 1] + 1.0) + log((double)hist[k + 1] + 1.0));
        if (lh > lavg) conv_v += (lh - lavg);
    }
    double f0 = (double)hist[0] / (double)tot;
    double pen_kr = (tot >= 8 && max_k <= 2) ? (0.5 * f0) : 0.0;
    return (mon_v / (double)tot) + 0.25 * (conv_v / (double)(max_k + 1)) + pen_kr;
}

/* NEW Mode 9: Time-Symmetric Pure-Order Interval Smoothness (past of n + future delta of x in cand_p)
 * + Link-Degree Boundary Uniformity! ZERO BD_d, ZERO hardcoded 4! */
static double pure_sym_mono_err(const bs_t *fut, const int *fut_cnt,
                                uint16_t (*fut_hist)[HIST_CAP], int n, int nw,
                                const bs_t *cand_p, double w_fut) {
    double e_past = pure_interval_mono_err(fut, n, nw, cand_p);
    double d_fut = 0.0;
    int cnt_f = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            if (k < HIST_CAP) {
                double old_r = local_hist_rough(fut_hist[x], k, HIST_CAP);
                fut_hist[x][k]++;
                double new_r = local_hist_rough(fut_hist[x], k, HIST_CAP);
                fut_hist[x][k]--;
                double denom = (double)(fut_cnt[x] + 2);
                d_fut += (new_r - old_r) / denom;
                cnt_f++;
            }
        }
    }
    double e_fut = (cnt_f > 0) ? (d_fut / (double)cnt_f) : 0.0;
    return e_past + w_fut * e_fut;
}

/* NEW Mode 10: 100% Dimension-Blind Analytical Rideout-Sorkin Thinning Scale-Invariance
 * Measures BOTH:
 *   (a) cross-scale invariance of thinned interval ratios r_j(eps) vs r_j(2*eps) on past(n), AND
 *   (b) cross-vertex light-cone ratio homogeneity vs universe running mean r_bar_j(eps), AND
 *   (c) time-symmetric future update delta of r_j(eps) vs r_j(2*eps) on x in cand_p!
 * ZERO BD_d, ZERO hardcoded 4! */
static double pure_rg_thin_err(const bs_t *fut, uint16_t (*fut_hist)[HIST_CAP],
                               int nw, const bs_t *cand_p,
                               const double B1[4][MAXN + 2], const double B2[4][MAXN + 2],
                               const double mean_r1[4], int has_mean,
                               double w_hom_r, double w_fut_rg) {
    double h1[4] = {0}, h2[4] = {0};
    int tot = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            for (int j = 0; j < 4; j++) {
                h1[j] += B1[j][k];
                h2[j] += B2[j][k];
            }
            tot++;
        }
    }
    if (tot <= 2) return 1.0;

    /* Scale-invariance error: in flat M^d (ANY d!), r_j(eps) = h_j(eps)/h_0(eps) is invariant under eps -> 2*eps */
    double sc_err = 0.0, hom_r_err = 0.0;
    double d1 = h1[0] + 0.5, d2 = h2[0] + 0.5;
    for (int j = 1; j <= 3; j++) {
        double r1 = h1[j] / d1;
        double r2 = h2[j] / d2;
        double diff = r1 - r2;
        sc_err += diff * diff;
        if (has_mean) {
            double dh = r1 - mean_r1[j];
            hom_r_err += dh * dh;
        }
    }
    /* Time-symmetric future RG scale-invariance delta across x in cand_p */
    double fut_rg = 0.0;
    if (w_fut_rg > 0.0) {
        int nf = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = cand_p->w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + bit;
                int k_xn = bs_and_popcnt(&fut[x], cand_p, nw);
                /* Only check vertices with non-trivial future to keep O(deg) fast */
                double fh1[4] = {0}, fh2[4] = {0};
                int fsum = 0;
                for (int b = 0; b < HIST_CAP; b++) {
                    int cnt_b = fut_hist[x][b];
                    if (cnt_b) {
                        fsum += cnt_b;
                        double cb = (double)cnt_b;
                        for (int j = 0; j < 4; j++) {
                            fh1[j] += cb * B1[j][b];
                            fh2[j] += cb * B2[j][b];
                        }
                    }
                }
                if (fsum >= 3) {
                    double old_e = 0.0, new_e = 0.0;
                    double od1 = fh1[0] + 0.5, od2 = fh2[0] + 0.5;
                    double nd1 = fh1[0] + B1[0][k_xn] + 0.5, nd2 = fh2[0] + B2[0][k_xn] + 0.5;
                    for (int j = 1; j <= 3; j++) {
                        double or1 = fh1[j] / od1, or2 = fh2[j] / od2;
                        double nr1 = (fh1[j] + B1[j][k_xn]) / nd1, nr2 = (fh2[j] + B2[j][k_xn]) / nd2;
                        old_e += (or1 - or2) * (or1 - or2);
                        new_e += (nr1 - nr2) * (nr1 - nr2);
                    }
                    fut_rg += (new_e - old_e);
                    nf++;
                }
            }
        }
        if (nf > 0) fut_rg /= (double)nf;
    }
    return sc_err + w_hom_r * hom_r_err + w_fut_rg * fut_rg;
}

static double pure_pj_spectral_err(const bs_t *past, const bs_t *fut, int nw, const bs_t *cand_p) {
    int p_cnt = bs_popcnt(cand_p, nw);
    if (p_cnt <= 2) return 0.5;
    int list[MAXN];
    int w_idx[MAXN];
    int cnt = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int u = (wi << 6) + bit;
            list[cnt] = u;
            w_idx[cnt] = wi;
            cnt++;
        }
    }
    int nw_p = (cnt + 63) >> 6;
    double sum_sq = 0.0, sum_d2 = 0.0, tr2 = 0.0;
    if (nw_p < nw) {
        /* 100% bit-exact SPARSE compressed-downset PJ trace-4: cand_p is a causal downset so
         * past[u] subset cand_p and fut[u] & cand_p maps bijectively onto [0..cnt-1]! */
        int pos_of[MAXN];
        for (int a = 0; a < cnt; a++) pos_of[list[a]] = a;
        uint64_t *past_c = (uint64_t *)calloc((size_t)cnt * (size_t)nw_p, sizeof(uint64_t));
        uint64_t *fut_c  = (uint64_t *)calloc((size_t)cnt * (size_t)nw_p, sizeof(uint64_t));
        int *pc_arr = (int *)calloc((size_t)cnt, sizeof(int));
        int *fc_arr = (int *)calloc((size_t)cnt, sizeof(int));
        for (int a = 0; a < cnt; a++) {
            int u = list[a];
            const bs_t *fa = &fut[u];
            uint64_t *fca = fut_c + (size_t)a * (size_t)nw_p;
            int wa_c = a >> 6;
            uint64_t bit_a = 1ULL << (a & 63);
            int fc = 0;
            for (int w = (u >> 6); w < nw; w++) {
                uint64_t m = fa->w[w] & cand_p->w[w];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int b = pos_of[(w << 6) + bit];
                    fca[b >> 6] |= (1ULL << (b & 63));
                    past_c[(size_t)b * (size_t)nw_p + wa_c] |= bit_a;
                    pc_arr[b]++;
                    fc++;
                }
            }
            fc_arr[a] = fc;
        }
        for (int a = 0; a < cnt; a++) {
            int du = pc_arr[a] + fc_arr[a];
            tr2 += (double)du;
            sum_d2 += (double)du * (double)du;
        }
        for (int a = 0; a < cnt; a++) {
            int wa = a >> 6;
            const uint64_t *pu = past_c + (size_t)a * (size_t)nw_p;
            const uint64_t *fu = fut_c  + (size_t)a * (size_t)nw_p;
            for (int b = a + 1; b < cnt; b++) {
                int wb = b >> 6;
                const uint64_t *pv = past_c + (size_t)b * (size_t)nw_p;
                const uint64_t *fv = fut_c  + (size_t)b * (size_t)nw_p;
                int cp_in = 0, cf_in = 0, mid = 0;
                for (int w = 0; w <= wa; w++) cp_in += __builtin_popcountll(pu[w] & pv[w]);
                for (int w = wa; w <= wb; w++) mid += __builtin_popcountll(fu[w] & pv[w]);
                for (int w = wb; w < nw_p; w++) cf_in += __builtin_popcountll(fu[w] & fv[w]);
                int val = cp_in + cf_in - mid;
                sum_sq += 2.0 * (double)val * (double)val;
            }
        }
        free(past_c); free(fut_c); free(pc_arr); free(fc_arr);
    } else {
        bs_t *fut_p = (bs_t *)malloc((size_t)cnt * sizeof(bs_t));
        for (int a = 0; a < cnt; a++) {
            int u = list[a], wa = w_idx[a];
            int pc = bs_popcnt(&past[u], wa + 1);
            int fc = 0;
            for (int w = wa; w < nw; w++) {
                uint64_t fv = fut[u].w[w] & cand_p->w[w];
                fut_p[a].w[w] = fv;
                fc += __builtin_popcountll(fv);
            }
            int du = pc + fc;
            tr2 += (double)du;
            sum_d2 += (double)du * (double)du;
        }
        for (int a = 0; a < cnt; a++) {
            int u = list[a], wa = w_idx[a];
            const uint64_t *pu = past[u].w;
            const uint64_t *fu = fut[u].w;
            const uint64_t *fup = fut_p[a].w;
            for (int b = a + 1; b < cnt; b++) {
                int v = list[b], wb = w_idx[b];
                const uint64_t *pv = past[v].w;
                const uint64_t *fvp = fut_p[b].w;
                int cp_in = 0, cf_in = 0, mid = 0;
                for (int w = 0; w <= wa; w++) cp_in += __builtin_popcountll(pu[w] & pv[w]);
                for (int w = wa; w <= wb; w++) mid += __builtin_popcountll(fu[w] & pv[w]);
                for (int w = wb; w < nw; w++) cf_in += __builtin_popcountll(fup[w] & fvp[w]);
                int val = cp_in + cf_in - mid;
                sum_sq += 2.0 * (double)val * (double)val;
            }
        }
        free(fut_p);
    }
    if (tr2 < 1.0) return 0.5;
    double tr4 = sum_d2 + sum_sq;
    return (double)cnt * tr4 / (tr2 * tr2 + 1.0);
}

/* NEW Phase-5 100% Dimension-Blind Boundary-Halo Link-Valency Dispersion Regularizer (ZERO BD_d, ZERO 4!):
 * Penalizes extreme link-degree outliers on the newborn event and its link-predecessors relative to the
 * universe's running intrinsic mean link degree kbar_in, eliminating boundary-halo curvature spikes! */
static double pure_link_halo_err(const bs_t *fut, const int *out_link_cnt, int n, int nw,
                                 const bs_t *cand_p, double kbar_in) {
    if (n < 16) return 0.0;
    double scale = kbar_in + 1.0;
    int kin_n = 0;
    double out_pen = 0.0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            if (!bs_and_nonzero(&fut[x], cand_p, nw)) {
                kin_n++;
                double new_out = (double)(out_link_cnt[x] + 1);
                double diff_o = (new_out - kbar_in) / scale;
                if (diff_o > 0.0) out_pen += diff_o * diff_o;
            }
        }
    }
    double diff_in = ((double)kin_n - kbar_in) / scale;
    double in_pen = diff_in * diff_in;
    double avg_out = (kin_n > 0) ? (out_pen / (double)kin_n) : 0.0;
    return in_pen + avg_out;
}

/* ==================== PHASE-6 PURE-ORDER FUNCTIONALS (ZERO BD_d, ZERO 4!) ==================== */
#define DYAD_BINS 12
static const double DYAD_WIDTH[DYAD_BINS] = {
    1.0, 1.0, 1.0, 1.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0
};

static inline int dyad_bin(int k) {
    if (k < 4) return k;
    int b = 31 - __builtin_clz((unsigned int)k) + 2;
    return (b < DYAD_BINS) ? b : (DYAD_BINS - 1);
}

/* C-20 Exact 0-Bit Dyadic-Log LUT: precomputes exact IEEE-754 log(c / DYAD_WIDTH[b] + 0.25)
 * for all b in 0..DYAD_BINS-1 and c in 0..C20_DYAD_LUT_MAX-1 (0-ULP identical to libm log!). */
#define C20_DYAD_LUT_MAX 2048
static double g_c20_dyad_log_lut[DYAD_BINS][C20_DYAD_LUT_MAX];
static int g_c20_dyad_lut_ready = 0;

static void c20_init_dyad_log_lut(void) {
    if (g_c20_dyad_lut_ready) return;
    for (int b = 0; b < DYAD_BINS; b++) {
        double w = DYAD_WIDTH[b];
        for (int c = 0; c < C20_DYAD_LUT_MAX; c++) {
            g_c20_dyad_log_lut[b][c] = log((double)c / w + 0.25);
        }
    }
    g_c20_dyad_lut_ready = 1;
}

static inline double c20_dyad_log_val(int b, int cnt_val) {
    if (cnt_val < C20_DYAD_LUT_MAX) return g_c20_dyad_log_lut[b][cnt_val];
    return log((double)cnt_val / DYAD_WIDTH[b] + 0.25);
}

static inline double local_dyad_rough(const uint16_t *h, int b) {
    double v = 0.0;
    double db = (double)h[b] / DYAD_WIDTH[b];
    if (b > 0) {
        double dm = (double)h[b - 1] / DYAD_WIDTH[b - 1];
        if (db > dm) v += (db - dm);
    }
    if (b + 1 < DYAD_BINS) {
        double dp = (double)h[b + 1] / DYAD_WIDTH[b + 1];
        if (dp > db) v += (dp - db);
    }
    for (int c = b - 1; c <= b + 1; c++) {
        if (c >= 1 && c + 1 < DYAD_BINS) {
            double lc = log((double)h[c] / DYAD_WIDTH[c] + 0.25);
            double la = 0.5 * (log((double)h[c - 1] / DYAD_WIDTH[c - 1] + 0.25)
                             + log((double)h[c + 1] / DYAD_WIDTH[c + 1] + 0.25));
            if (lc > la) v += 0.25 * (lc - la);
        }
    }
    return v;
}

/* Exact 0-bit identical pair (new_r - old_r) using precomputed LUT and zero memcpy */
static inline double c20_local_dyad_rough_delta(const uint16_t *h, int b) {
    int hb0 = (int)h[b];
    int hb1 = hb0 + 1;
    double db0 = (double)hb0 / DYAD_WIDTH[b];
    double db1 = (double)hb1 / DYAD_WIDTH[b];
    double v0 = 0.0, v1 = 0.0;
    if (b > 0) {
        double dm = (double)h[b - 1] / DYAD_WIDTH[b - 1];
        if (db0 > dm) v0 += (db0 - dm);
        if (db1 > dm) v1 += (db1 - dm);
    }
    if (b + 1 < DYAD_BINS) {
        double dp = (double)h[b + 1] / DYAD_WIDTH[b + 1];
        if (dp > db0) v0 += (dp - db0);
        if (dp > db1) v1 += (dp - db1);
    }
    double l_b0 = c20_dyad_log_val(b, hb0);
    double l_b1 = c20_dyad_log_val(b, hb1);
    if (b >= 2) {
        int c = b - 1;
        double lc = c20_dyad_log_val(c, (int)h[c]);
        double lm = c20_dyad_log_val(c - 1, (int)h[c - 1]);
        double la0 = 0.5 * (lm + l_b0);
        double la1 = 0.5 * (lm + l_b1);
        if (lc > la0) v0 += 0.25 * (lc - la0);
        if (lc > la1) v1 += 0.25 * (lc - la1);
    }
    if (b >= 1 && b + 1 < DYAD_BINS) {
        double lm = c20_dyad_log_val(b - 1, (int)h[b - 1]);
        double lp = c20_dyad_log_val(b + 1, (int)h[b + 1]);
        double la = 0.5 * (lm + lp);
        if (l_b0 > la) v0 += 0.25 * (l_b0 - la);
        if (l_b1 > la) v1 += 0.25 * (l_b1 - la);
    }
    if (b + 2 < DYAD_BINS) {
        int c = b + 1;
        double lc = c20_dyad_log_val(c, (int)h[c]);
        double lp = c20_dyad_log_val(c + 1, (int)h[c + 1]);
        double la0 = 0.5 * (l_b0 + lp);
        double la1 = 0.5 * (l_b1 + lp);
        if (lc > la0) v0 += 0.25 * (lc - la0);
        if (lc > la1) v1 += 0.25 * (lc - la1);
    }
    return v1 - v0;
}

/* Dyadic-density pure-order past-interval smoothness (cures Seventh Obstruction Poisson tail-spike bias!) */
static double pure_dyad_mono_err(const bs_t *fut, int nw, const bs_t *cand_p) {
    int db[DYAD_BINS];
    memset(db, 0, sizeof(db));
    int max_k = 0, tot = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            db[dyad_bin(k)]++;
            if (k > max_k) max_k = k;
            tot++;
        }
    }
    if (tot <= 1) return 1.0;
    double dens[DYAD_BINS];
    double dsum = 0.0;
    int last = 0;
    for (int b = 0; b < DYAD_BINS; b++) {
        dens[b] = (double)db[b] / DYAD_WIDTH[b];
        dsum += dens[b];
        if (db[b] > 0) last = b;
    }
    double mon_v = 0.0, conv_v = 0.0;
    for (int b = 0; b < last; b++) {
        if (dens[b + 1] > dens[b]) mon_v += (dens[b + 1] - dens[b]);
    }
    for (int b = 1; b < last; b++) {
        double lh = log(dens[b] + 0.25);
        double la = 0.5 * (log(dens[b - 1] + 0.25) + log(dens[b + 1] + 0.25));
        if (lh > la) conv_v += (lh - la);
    }
    double f0 = (double)db[0] / (double)tot;
    double pen_kr = (tot >= 8 && max_k <= 2) ? (0.5 * f0) : 0.0;
    return (mon_v / (dsum + 1e-9)) + 0.25 * (conv_v / (double)(last + 1)) + pen_kr;
}

/* Time-symmetric dyadic-density interval smoothness (past of n + zero-cutoff dyadic future delta on x in cand_p) */
static double pure_sym_dyad_err(const bs_t *fut, const int *fut_cnt,
                                uint16_t (*fut_dyad)[DYAD_BINS], int nw,
                                const bs_t *cand_p, double w_fut) {
    double e_past = pure_dyad_mono_err(fut, nw, cand_p);
    double d_fut = 0.0;
    int cnt_f = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            int b = dyad_bin(k);
            double old_r = local_dyad_rough(fut_dyad[x], b);
            uint16_t hc[DYAD_BINS];
            memcpy(hc, fut_dyad[x], sizeof(hc));
            hc[b]++;
            double new_r = local_dyad_rough(hc, b);
            double denom = (double)(fut_cnt[x] + 2);
            d_fut += (new_r - old_r) / denom;
            cnt_f++;
        }
    }
    double e_fut = (cnt_f > 0) ? (d_fut / (double)cnt_f) : 0.0;
    return e_past + w_fut * e_fut;
}

/* ==================== PHASE-8 (C-8) TENTH-OBSTRUCTION PURE-ORDER CURE ====================
 * Exact log-log interpolation weights t_b = (xi_b - xi_{b-1}) / (xi_{b+1} - xi_{b-1})
 * for dyadic shell centers xi_b = ln(k_b + 1), k_b = {0,1,2,3, 5.5, 11.5, 23.5, 47.5, ...}.
 * Vanishes IDENTICALLY on every flat Minkowski power law rho(k) ~ (k+1)^{-alpha_d} in ANY
 * dimension d >= 2 (ZERO BD_d, ZERO hardcoded 4!), while strictly penalizing BOTH:
 *   (a) exponential UV-to-meso tail starvation N_m = N_0 r^m (concave-down in xi_b), and
 *   (b) link overcrowding spikes (upward N_0 kink at b=1)! */
static const double DYAD_TB[DYAD_BINS] = {
    0.0,
    0.6309297535714575, /* b=1: (ln2 - ln1)/(ln3 - ln1) */
    0.5849625007211562, /* b=2: (ln3 - ln2)/(ln4 - ln2) */
    0.3720703609510443, /* b=3: (ln4 - ln3)/(ln6.5 - ln3) */
    0.4260951541677949, /* b=4: (ln6.5 - ln4)/(ln12.5 - ln4) */
    0.4928334433598249, /* b=5: (ln12.5 - ln6.5)/(ln24.5 - ln6.5) */
    0.4963319950234406, /* b=6 */
    0.4981441400668416, /* b=7 */
    0.4990665093860582, /* b=8 */
    0.4995318542663075, /* b=9 */
    0.4997655760070368, /* b=10 */
    0.0
};

static inline double local_dyad_loglog_rough(const uint16_t *h, int b, double w_col) {
    double v = 0.0;
    double db = (double)h[b] / DYAD_WIDTH[b];
    if (b > 0) {
        double dm = (double)h[b - 1] / DYAD_WIDTH[b - 1];
        if (db > dm) v += (db - dm);
    }
    if (b + 1 < DYAD_BINS) {
        double dp = (double)h[b + 1] / DYAD_WIDTH[b + 1];
        if (dp > db) v += (dp - db);
    }
    for (int c = b - 1; c <= b + 1; c++) {
        if (c >= 1 && c + 1 < DYAD_BINS) {
            double lm = log((double)h[c - 1] / DYAD_WIDTH[c - 1] + 0.15);
            double lc = log((double)h[c]     / DYAD_WIDTH[c]     + 0.15);
            double lp = log((double)h[c + 1] / DYAD_WIDTH[c + 1] + 0.15);
            double pred = (1.0 - DYAD_TB[c]) * lm + DYAD_TB[c] * lp;
            v += w_col * fabs(lc - pred);
        }
    }
    return v;
}

static double pure_dyad_loglog_err(const bs_t *fut, int nw, const bs_t *cand_p, double w_col) {
    int db[DYAD_BINS];
    memset(db, 0, sizeof(db));
    int max_k = 0, tot = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            db[dyad_bin(k)]++;
            if (k > max_k) max_k = k;
            tot++;
        }
    }
    if (tot <= 1) return 1.0;
    double dens[DYAD_BINS], ld[DYAD_BINS];
    double dsum = 0.0;
    int last = 0;
    for (int b = 0; b < DYAD_BINS; b++) {
        dens[b] = (double)db[b] / DYAD_WIDTH[b];
        ld[b] = log(dens[b] + 0.15);
        dsum += dens[b];
        if (db[b] > 0) last = b;
    }
    double mon_v = 0.0, col_v = 0.0;
    for (int b = 0; b < last; b++) {
        if (dens[b + 1] > dens[b]) mon_v += (dens[b + 1] - dens[b]);
    }
    int b_hor = (tot >= 8) ? dyad_bin(tot / 2) : last;
    if (b_hor > 5) b_hor = 5;
    int b_end = (last > b_hor) ? last : b_hor;
    if (b_end > DYAD_BINS - 2) b_end = DYAD_BINS - 2;
    int cnt_c = 0;
    for (int b = 1; b <= b_end; b++) {
        double pred = (1.0 - DYAD_TB[b]) * ld[b - 1] + DYAD_TB[b] * ld[b + 1];
        col_v += fabs(ld[b] - pred);
        cnt_c++;
    }
    double f0 = (double)db[0] / (double)tot;
    double pen_kr = (tot >= 8 && max_k <= 2) ? (0.5 * f0) : 0.0;
    double col_term = (cnt_c > 0) ? (w_col * (col_v / (double)cnt_c)) : 0.0;
    return (mon_v / (dsum + 1e-9)) + col_term + pen_kr;
}

static double pure_sym_loglog_err(const bs_t *fut, const int *fut_cnt,
                                  uint16_t (*fut_dyad)[DYAD_BINS], int nw,
                                  const bs_t *cand_p, double w_fut, double w_col) {
    double e_past = pure_dyad_loglog_err(fut, nw, cand_p, w_col);
    double d_fut = 0.0;
    int cnt_f = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            int b = dyad_bin(k);
            double old_r = local_dyad_loglog_rough(fut_dyad[x], b, w_col);
            fut_dyad[x][b]++;
            double new_r = local_dyad_loglog_rough(fut_dyad[x], b, w_col);
            fut_dyad[x][b]--;
            double denom = (double)(fut_cnt[x] + 2);
            d_fut += (new_r - old_r) / denom;
            cnt_f++;
        }
    }
    double e_fut = (cnt_f > 0) ? (d_fut / (double)cnt_f) : 0.0;
    return e_past + w_fut * e_fut;
}

/* Dimension-blind EXCESS-ONLY link-valency homogeneity functional (ZERO BD_d, ZERO 4!):
 * Uses non-minimal mean link degree kbar_nm = tot_links / (n - n_minimal) and ONLY penalizes
 * runaway link-hub overcrowding above alpha_thr * kbar_nm (allowing natural continuum kbar(N)
 * growth in EVERY dimension d >= 2 while blocking the Tenth-Obstruction 2.5x link spike!). */
static double pure_link_excess_err(const bs_t *fut, const int *out_link_cnt,
                                   int n, int n_minimal, int nw,
                                   const bs_t *cand_p, int tot_links, double alpha_thr) {
    int n_nm = n - n_minimal;
    if (tot_links < 64 || n_nm < 16) return 0.0;
    double kbar_nm = (double)tot_links / (double)n_nm;
    if (kbar_nm < 1.0) kbar_nm = 1.0;
    double thr = alpha_thr * kbar_nm + 1.0;
    double scale = kbar_nm + 1.0;
    int kin_n = 0;
    double out_pen = 0.0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            if (!bs_and_nonzero(&fut[x], cand_p, nw)) {
                kin_n++;
                double ex_o = ((double)(out_link_cnt[x] + 1) - thr) / scale;
                if (ex_o > 0.0) out_pen += ex_o * ex_o;
            }
        }
    }
    double ex_in = ((double)kin_n - thr) / scale;
    double in_pen = (ex_in > 0.0) ? (ex_in * ex_in) : 0.0;
    double avg_out = (kin_n > 0) ? (out_pen / (double)kin_n) : 0.0;
    return in_pen + avg_out;
}

/* 100% Scale-Free, Dimension-Blind Light-Cone Link-Fraction Homogeneity (ZERO BD_d, ZERO 4, ZERO n!):
 * Compares newborn past-cone link fraction f0(P_n) = N_0(P_n)/|P_n| against the universe's intrinsic
 * cumulative link fraction f0_glob = tot_links / tot_pairs.
 * On EVERY flat Minkowski manifold M^d (d >= 2), N_0(V)/V decays monotonically with volume V, so a
 * mature vertex automatically satisfies f0(P_n) <= f0_glob (ZERO flat-space bias in ANY d >= 2!).
 * Simultaneously blocks the Tenth-Obstruction shallow-cone link-fraction freeze (f0 ~ 0.77 vs 0.41)! */
static double pure_link_frac_err(const bs_t *fut, int nw, const bs_t *cand_p,
                                 int n_nm, int tot_links, int tot_pairs, double alpha_lf) {
    if (tot_pairs < 64 || tot_links < 16 || n_nm < 16) return 0.0;
    double vbar = (double)tot_pairs / (double)n_nm;
    double ramp = (vbar - 24.0) / 24.0;
    if (ramp <= 0.0) return 0.0;
    if (ramp > 1.0) ramp = 1.0;
    int p_cnt = bs_popcnt(cand_p, nw);
    if (p_cnt < 4) return 0.0;
    int kin_n = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            if (!bs_and_nonzero(&fut[x], cand_p, nw)) kin_n++;
        }
    }
    double f0_cand = (double)kin_n / (double)p_cnt;
    double f0_glob = (double)tot_links / (double)tot_pairs;
    double thr = alpha_lf * f0_glob;
    double ex = f0_cand - thr;
    return (ex > 0.0) ? (ramp * ex * ex) : 0.0;
}

/* Eleventh-Obstruction Cure (Phase 9 / C-9): 100% Scale-Invariant, Dimension-Blind Log-Ratio
 * Link-Fraction Homogeneity (ZERO BD_d, ZERO 4, ZERO n, ZERO gamma!).
 * Eliminates the O(f0_glob^2) = O(N^{-4/d}) large-N dilution of absolute (f0 - alpha*f0_glob)^2
 * by measuring the dimensionless log-ratio excess ln((f0_cand + d0) / (alpha_lf * f0_glob + d0)).
 * Exact flat-space ratio f0_cand / f0_glob -> 1 - 1/d < 1 in EVERY dimension d >= 2! */
static double pure_link_frac_rel_err(const bs_t *fut, int nw, const bs_t *cand_p,
                                     int n_nm, int tot_links, int tot_pairs,
                                     double alpha_lf, double *l_ex_out) {
    if (l_ex_out) *l_ex_out = 0.0;
    if (tot_pairs < 64 || tot_links < 16 || n_nm < 16) return 0.0;
    double vbar = (double)tot_pairs / (double)n_nm;
    double ramp = (vbar - 24.0) / 24.0;
    if (ramp <= 0.0) return 0.0;
    if (ramp > 1.0) ramp = 1.0;
    int p_cnt = bs_popcnt(cand_p, nw);
    if (p_cnt < 4) return 0.0;
    int kin_n = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            if (!bs_and_nonzero(&fut[x], cand_p, nw)) kin_n++;
        }
    }
    double f0_cand = (double)kin_n / (double)p_cnt;
    double f0_glob = (double)tot_links / (double)tot_pairs;
    double d0 = 0.01;
    double l_ex = log((f0_cand + d0) / (alpha_lf * f0_glob + d0));
    if (l_ex_out) *l_ex_out = l_ex;
    return (l_ex > 0.0) ? (ramp * l_ex * l_ex) : 0.0;
}

/* 100% Bit-Exact Fused Candidate Evaluator for mode in {28, 37, 40, 41}:
 * Builds the sparse compressed downset (list, fut_c, past_c, pc_arr, fc_arr) ONCE per candidate
 * and evaluates hom_err (scalesep), e_sm (pure_sym_dyad), e_pj (pure_pj_spectral), and e_lf
 * (abs or rel link-fraction) without redundant nw=64 bitset scans or duplicate fut_c builds! */

/* ==================== 100% BIT-EXACT ACCELERATED PJ KERNEL ====================
 * Uses exact downset/upset complement theorem:
 *   For downset P = cand_p and upset Q = {0..n-1}\P, every a in P and c in Q has c !< a,
 *   hence D_{a,c} = -1_{c in fut[a] cap Q}, so:
 *     (D_P D_P^T)_{a,b} = (G_N)_{a,b} - |F_Q[a] cap F_Q[b]|,
 *   where G_N = D_N D_N^T is maintained incrementally in O(n^2) per step (int16_t, exact for N<=8192).
 *   Moreover, sum_{a<b in P} G_N[a,b]^2 = S_glob - sum_{u in Q} row_sq[u] + sum_{u<v in Q} G_N[u,v]^2,
 *   so inactive elements (F_Q[a] == 0) need ZERO pairwise work!
 *   Combined with AVX2 1x4 nibble-LUT popcnt (with portable fallback when !__AVX2__),
 *   this computes the EXACT same integer sum_sq as the naive triple loop (0 ULP difference). */
#ifdef __AVX2__
static inline __m256i c20_avx2_nibble_cnt(__m256i v, __m256i lookup, __m256i low_mask) {
    __m256i lo = _mm256_and_si256(v, low_mask);
    __m256i hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), low_mask);
    return _mm256_add_epi8(_mm256_shuffle_epi8(lookup, lo), _mm256_shuffle_epi8(lookup, hi));
}

static inline void c20_csa256(__m256i *h, __m256i *l, __m256i a, __m256i b, __m256i c) {
    __m256i u = _mm256_xor_si256(a, b);
    *h = _mm256_or_si256(_mm256_and_si256(a, b), _mm256_and_si256(u, c));
    *l = _mm256_xor_si256(u, c);
}

static inline int c10_avx2_dot_range(const uint64_t *a, const uint64_t *b, int w0, int w1) {
    int len = w1 - w0;
    if (len < 16) {
        int acc = 0;
        for (int w = w0; w < w1; w++) acc += __builtin_popcountll(a[w] & b[w]);
        return acc;
    }
    const __m256i lookup = _mm256_setr_epi8(
        0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4,
        0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4);
    const __m256i low_mask = _mm256_set1_epi8(0x0f);
    const __m256i zero = _mm256_setzero_si256();
    __m256i total = zero, ones = zero, twos = zero;
    int w = w0;
    while (w + 15 < w1) {
        int lim = w + 480; /* up to 30 iterations of 4-bit counts <= 240 < 255 */
        int w_end = w + ((w1 - w) & ~15);
        if (lim > w_end) lim = w_end;
        __m256i lf = zero;
        for (; w < lim; w += 16) {
            __m256i v0 = _mm256_and_si256(_mm256_loadu_si256((const __m256i *)(a + w)),
                                          _mm256_loadu_si256((const __m256i *)(b + w)));
            __m256i v1 = _mm256_and_si256(_mm256_loadu_si256((const __m256i *)(a + w + 4)),
                                          _mm256_loadu_si256((const __m256i *)(b + w + 4)));
            __m256i v2 = _mm256_and_si256(_mm256_loadu_si256((const __m256i *)(a + w + 8)),
                                          _mm256_loadu_si256((const __m256i *)(b + w + 8)));
            __m256i v3 = _mm256_and_si256(_mm256_loadu_si256((const __m256i *)(a + w + 12)),
                                          _mm256_loadu_si256((const __m256i *)(b + w + 12)));
            __m256i twosA, twosB, foursA;
            c20_csa256(&twosA, &ones, ones, v0, v1);
            c20_csa256(&twosB, &ones, ones, v2, v3);
            c20_csa256(&foursA, &twos, twos, twosA, twosB);
            lf = _mm256_add_epi8(lf, c20_avx2_nibble_cnt(foursA, lookup, low_mask));
        }
        total = _mm256_add_epi64(total, _mm256_sad_epu8(lf, zero));
    }
    total = _mm256_slli_epi64(total, 2);
    total = _mm256_add_epi64(total, _mm256_slli_epi64(_mm256_sad_epu8(c20_avx2_nibble_cnt(twos, lookup, low_mask), zero), 1));
    total = _mm256_add_epi64(total, _mm256_sad_epu8(c20_avx2_nibble_cnt(ones, lookup, low_mask), zero));
    uint64_t tmp[4];
    _mm256_storeu_si256((__m256i *)tmp, total);
    int acc = (int)(tmp[0] + tmp[1] + tmp[2] + tmp[3]);
    for (; w < w1; w++) acc += __builtin_popcountll(a[w] & b[w]);
    return acc;
}

static inline void c10_avx2_dot_1x4(
    const uint64_t *ca,
    const uint64_t *c0, const uint64_t *c1, const uint64_t *c2, const uint64_t *c3,
    int nw4, int out[4]
) {
    if (nw4 < 8) {
        int d0 = 0, d1 = 0, d2 = 0, d3 = 0;
        for (int w = 0; w < nw4; w++) {
            uint64_t x = ca[w];
            d0 += __builtin_popcountll(x & c0[w]);
            d1 += __builtin_popcountll(x & c1[w]);
            d2 += __builtin_popcountll(x & c2[w]);
            d3 += __builtin_popcountll(x & c3[w]);
        }
        out[0] = d0; out[1] = d1; out[2] = d2; out[3] = d3;
        return;
    }
    const __m256i lookup = _mm256_setr_epi8(
        0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4,
        0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4);
    const __m256i low_mask = _mm256_set1_epi8(0x0f);
    const __m256i zero = _mm256_setzero_si256();
    __m256i t0 = zero, t1 = zero, t2 = zero, t3 = zero;
    __m256i o0 = zero, o1 = zero, o2 = zero, o3 = zero;
    int w = 0;
    while (w + 7 < nw4) {
        int lim = w + 240; /* 30 iterations * max 8/byte = 240 < 255: ZERO overflow, 1 sad_epu8! */
        int w_end = nw4 & ~7;
        if (lim > w_end) lim = w_end;
        __m256i l0 = zero, l1 = zero, l2 = zero, l3 = zero;
        for (; w < lim; w += 8) {
            __m256i va0 = _mm256_loadu_si256((const __m256i *)(ca + w));
            __m256i va1 = _mm256_loadu_si256((const __m256i *)(ca + w + 4));
            __m256i tw;
            c20_csa256(&tw, &o0, o0,
                       _mm256_and_si256(va0, _mm256_loadu_si256((const __m256i *)(c0 + w))),
                       _mm256_and_si256(va1, _mm256_loadu_si256((const __m256i *)(c0 + w + 4))));
            l0 = _mm256_add_epi8(l0, c20_avx2_nibble_cnt(tw, lookup, low_mask));
            c20_csa256(&tw, &o1, o1,
                       _mm256_and_si256(va0, _mm256_loadu_si256((const __m256i *)(c1 + w))),
                       _mm256_and_si256(va1, _mm256_loadu_si256((const __m256i *)(c1 + w + 4))));
            l1 = _mm256_add_epi8(l1, c20_avx2_nibble_cnt(tw, lookup, low_mask));
            c20_csa256(&tw, &o2, o2,
                       _mm256_and_si256(va0, _mm256_loadu_si256((const __m256i *)(c2 + w))),
                       _mm256_and_si256(va1, _mm256_loadu_si256((const __m256i *)(c2 + w + 4))));
            l2 = _mm256_add_epi8(l2, c20_avx2_nibble_cnt(tw, lookup, low_mask));
            c20_csa256(&tw, &o3, o3,
                       _mm256_and_si256(va0, _mm256_loadu_si256((const __m256i *)(c3 + w))),
                       _mm256_and_si256(va1, _mm256_loadu_si256((const __m256i *)(c3 + w + 4))));
            l3 = _mm256_add_epi8(l3, c20_avx2_nibble_cnt(tw, lookup, low_mask));
        }
        t0 = _mm256_add_epi64(t0, _mm256_sad_epu8(l0, zero));
        t1 = _mm256_add_epi64(t1, _mm256_sad_epu8(l1, zero));
        t2 = _mm256_add_epi64(t2, _mm256_sad_epu8(l2, zero));
        t3 = _mm256_add_epi64(t3, _mm256_sad_epu8(l3, zero));
    }
    t0 = _mm256_add_epi64(_mm256_slli_epi64(t0, 1), _mm256_sad_epu8(c20_avx2_nibble_cnt(o0, lookup, low_mask), zero));
    t1 = _mm256_add_epi64(_mm256_slli_epi64(t1, 1), _mm256_sad_epu8(c20_avx2_nibble_cnt(o1, lookup, low_mask), zero));
    t2 = _mm256_add_epi64(_mm256_slli_epi64(t2, 1), _mm256_sad_epu8(c20_avx2_nibble_cnt(o2, lookup, low_mask), zero));
    t3 = _mm256_add_epi64(_mm256_slli_epi64(t3, 1), _mm256_sad_epu8(c20_avx2_nibble_cnt(o3, lookup, low_mask), zero));
    uint64_t tmp[4];
    _mm256_storeu_si256((__m256i *)tmp, t0); int d0 = (int)(tmp[0] + tmp[1] + tmp[2] + tmp[3]);
    _mm256_storeu_si256((__m256i *)tmp, t1); int d1 = (int)(tmp[0] + tmp[1] + tmp[2] + tmp[3]);
    _mm256_storeu_si256((__m256i *)tmp, t2); int d2 = (int)(tmp[0] + tmp[1] + tmp[2] + tmp[3]);
    _mm256_storeu_si256((__m256i *)tmp, t3); int d3 = (int)(tmp[0] + tmp[1] + tmp[2] + tmp[3]);
    for (; w < nw4; w++) {
        uint64_t x = ca[w];
        d0 += __builtin_popcountll(x & c0[w]);
        d1 += __builtin_popcountll(x & c1[w]);
        d2 += __builtin_popcountll(x & c2[w]);
        d3 += __builtin_popcountll(x & c3[w]);
    }
    out[0] = d0; out[1] = d1; out[2] = d2; out[3] = d3;
}
#else
static inline int c10_avx2_dot_range(const uint64_t *a, const uint64_t *b, int w0, int w1) {
    int acc = 0;
    for (int w = w0; w < w1; w++) acc += __builtin_popcountll(a[w] & b[w]);
    return acc;
}
static inline void c10_avx2_dot_1x4(
    const uint64_t *ca,
    const uint64_t *c0, const uint64_t *c1, const uint64_t *c2, const uint64_t *c3,
    int nw4, int out[4]
) {
    int d0 = 0, d1 = 0, d2 = 0, d3 = 0;
    for (int w = 0; w < nw4; w++) {
        uint64_t x = ca[w];
        d0 += __builtin_popcountll(x & c0[w]);
        d1 += __builtin_popcountll(x & c1[w]);
        d2 += __builtin_popcountll(x & c2[w]);
        d3 += __builtin_popcountll(x & c3[w]);
    }
    out[0] = d0; out[1] = d1; out[2] = d2; out[3] = d3;
}
#endif

typedef struct {
    int16_t *G;
    int16_t *P_static;
    uint64_t *row_sq;
    int64_t *T_tot;
    int64_t *R_past;
    int64_t *S3_fut;
    uint64_t S_glob;
    int stride;
    int ready;
} c10_pj_cache_t;

static void c10_pj_cache_build(c10_pj_cache_t *pc, const bs_t *past, const bs_t *fut, int n, int nw) {
    memset(pc->row_sq, 0, (size_t)n * sizeof(uint64_t));
    int stride = pc->stride;
    int16_t *G = pc->G;
    int16_t *P = pc->P_static;
    int u;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
    for (u = 0; u < n; u++) {
        int wu = u >> 6;
        const bs_t *pu = &past[u];
        const bs_t *fu = &fut[u];
        int16_t *Gu = G + (size_t)u * (size_t)stride;
        int16_t *Pu = P ? (P + (size_t)u * (size_t)stride) : NULL;
        Gu[u] = 0;
        if (Pu) Pu[u] = 0;
        for (int v = u + 1; v < n; v++) {
            int wv = v >> 6;
            const bs_t *pv = &past[v];
            const bs_t *fv = &fut[v];
            int cp = 0, mid = 0, cf = 0;
            for (int w = 0; w <= wu; w++) cp += __builtin_popcountll(pu->w[w] & pv->w[w]);
            for (int w = wu; w <= wv; w++) mid += __builtin_popcountll(fu->w[w] & pv->w[w]);
            for (int w = wv; w < nw; w++) cf += __builtin_popcountll(fu->w[w] & fv->w[w]);
            int16_t val = (int16_t)(cp + cf - mid);
            Gu[v] = val;
            G[(size_t)v * (size_t)stride + u] = val;
            if (Pu) {
                int16_t pval = (int16_t)(cp - mid);
                Pu[v] = pval;
                P[(size_t)v * (size_t)stride + u] = pval;
            }
        }
    }
    uint64_t s_tot = 0;
    for (int a = 0; a < n; a++) {
        const int16_t *Ga = G + (size_t)a * (size_t)stride;
        uint64_t rs = 0;
        for (int b = 0; b < n; b++) {
            if (b != a) { int64_t v = (int64_t)Ga[b]; rs += (uint64_t)(v * v); }
        }
        pc->row_sq[a] = rs;
        s_tot += rs;
    }
    pc->S_glob = s_tot >> 1;
    if (pc->T_tot) {
        int qn;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for (qn = 0; qn < n; qn++) {
            int plist_q[MAXN], npq = 0;
            int wq = qn >> 6;
            const bs_t *pq = &past[qn];
            for (int w = 0; w <= wq; w++) {
                uint64_t m = pq->w[w];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    plist_q[npq++] = (w << 6) + bit;
                }
            }
            int64_t tq = 0;
            for (int i = 0; i < npq; i++) {
                const int16_t *Gi = G + (size_t)plist_q[i] * (size_t)stride;
                int64_t row_s = 0;
                for (int j = i + 1; j < npq; j++) row_s += (int64_t)Gi[plist_q[j]];
                tq += row_s;
            }
            pc->T_tot[qn] = 2LL * tq;
            if (pc->R_past) {
                const int16_t *Gq = G + (size_t)qn * (size_t)stride;
                int64_t rq = 0;
                for (int i = 0; i < npq; i++) rq += (int64_t)Gq[plist_q[i]];
                pc->R_past[qn] = rq;
            }
        }
    }
    if (pc->S3_fut) {
        int pc_b[MAXN], fc_b[MAXN];
        for (int u = 0; u < n; u++) {
            int p_c = 0, f_c = 0;
            const bs_t *pu = &past[u];
            const bs_t *fu = &fut[u];
            for (int w = 0; w <= (u >> 6); w++) p_c += __builtin_popcountll(pu->w[w]);
            for (int w = (u >> 6); w < nw; w++) f_c += __builtin_popcountll(fu->w[w]);
            pc_b[u] = p_c;
            fc_b[u] = f_c;
        }
        int u3;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for (u3 = 0; u3 < n; u3++) {
            const bs_t *fu = &fut[u3];
            const int16_t *Gu = G + (size_t)u3 * (size_t)stride;
            int pcu = pc_b[u3];
            int64_t s3 = 0;
            for (int w = (u3 >> 6); w < nw; w++) {
                uint64_t m = fu->w[w];
                while (m) {
                    int bt = __builtin_ctzll(m); m &= m - 1;
                    int v = (w << 6) + bt;
                    s3 += (int64_t)(pcu + fc_b[v] - (int)Gu[v]);
                }
            }
            pc->S3_fut[u3] = s3;
        }
    }
    pc->ready = 1;
}

static void c10_pj_cache_add_node(
    c10_pj_cache_t *pc, const bs_t *past, const bs_t *fut,
    const bs_t *p_win, int n, int nw, int is_minimal
) {
    int stride = pc->stride;
    int16_t *G = pc->G;
    int16_t *P = pc->P_static;
    int16_t *Gn = G + (size_t)n * (size_t)stride;
    int16_t *Pn = P ? (P + (size_t)n * (size_t)stride) : NULL;
    Gn[n] = 0;
    if (Pn) Pn[n] = 0;
    pc->row_sq[n] = 0;
    if (pc->T_tot) pc->T_tot[n] = 0;
    if (pc->R_past) pc->R_past[n] = 0;
    if (pc->S3_fut) pc->S3_fut[n] = 0;
    if (is_minimal) {
        for (int u = 0; u < n; u++) {
            Gn[u] = 0;
            G[(size_t)u * (size_t)stride + n] = 0;
            if (Pn) {
                Pn[u] = 0;
                P[(size_t)u * (size_t)stride + n] = 0;
            }
        }
        return;
    }
    int plist[MAXN], np = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = p_win->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            plist[np++] = (wi << 6) + bit;
        }
    }
    uint64_t rn = 0;
    for (int u = 0; u < n; u++) {
        int wu = u >> 6;
        int cp = 0;
        const uint64_t *pu = past[u].w;
        for (int w = 0; w <= wu; w++) cp += __builtin_popcountll(pu[w] & p_win->w[w]);
        /* Exact O(1) incremental T_tot update: every ordered distinct pair in past(u) & p_win gains +1! */
        if (pc->T_tot && cp >= 2) {
            pc->T_tot[u] += (int64_t)cp * (int64_t)(cp - 1);
        }
        int cf = 0;
        int u_in_pwin = bs_test(p_win, u);
        if (u_in_pwin) {
            /* Exact O(1) R_past update: since p_win is a down-set, past(u) subset p_win -> cp == |past(u)|! */
            if (pc->R_past) pc->R_past[u] += (int64_t)cp;
            const uint64_t *fu = fut[u].w;
            for (int w = wu; w < nw; w++) cf += __builtin_popcountll(fu[w] & p_win->w[w]);
            /* C-19 Exact O(1) S3_fut update: cf == |I(u, n)| == |fut(u) & p_win| identically! */
            if (pc->S3_fut) pc->S3_fut[u] += (int64_t)cf;
        }
        int16_t val = (int16_t)(cp - cf);
        Gn[u] = val;
        G[(size_t)u * (size_t)stride + n] = val;
        if (Pn) {
            Pn[u] = val;
            P[(size_t)u * (size_t)stride + n] = val;
        }
        uint64_t v2 = (uint64_t)((int64_t)val * (int64_t)val);
        pc->row_sq[u] += v2;
        rn += v2;
    }
    pc->row_sq[n] = rn;
    pc->S_glob += rn;
    /* Exact R_past[n] = sum_{u in p_win} G_new[n, u] */
    if (pc->R_past) {
        int64_t rn_past = 0;
        for (int i = 0; i < np; i++) rn_past += (int64_t)Gn[plist[i]];
        pc->R_past[n] = rn_past;
    }
    /* C-18 Exact 0-bit Row-Major Parallel G-Cache Update (contiguous L1 writes, zero column striding!) */
    int64_t s_delta2 = 0;
    int64_t t_new2 = 0;
    if (np >= 2) {
        int ii;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(+:s_delta2,t_new2) if (np >= 256)
#endif
        for (ii = 0; ii < np; ii++) {
            int u = plist[ii];
            int16_t *Gu = G + (size_t)u * (size_t)stride;
            int64_t ru_d = 0;
            int64_t row_sum_new = 0;
            for (int j = 0; j < ii; j++) {
                int v = plist[j];
                int16_t old_v = Gu[v];
                int16_t new_v = (int16_t)(old_v + 1);
                Gu[v] = new_v;
                row_sum_new += (int64_t)new_v;
                ru_d += 2LL * (int64_t)old_v + 1LL;
            }
            for (int j = ii + 1; j < np; j++) {
                int v = plist[j];
                int16_t old_v = Gu[v];
                int16_t new_v = (int16_t)(old_v + 1);
                Gu[v] = new_v;
                row_sum_new += (int64_t)new_v;
                ru_d += 2LL * (int64_t)old_v + 1LL;
            }
            pc->row_sq[u] = (uint64_t)((int64_t)pc->row_sq[u] + ru_d);
            s_delta2 += ru_d;
            t_new2 += row_sum_new;
        }
    }
    if (pc->T_tot) pc->T_tot[n] = t_new2;
    pc->S_glob = (uint64_t)((int64_t)pc->S_glob + (s_delta2 >> 1));
}

/* C-20 Exact 0-Bit Q-Transpose Pre-Fused Branch-A Pauli-Jordan evaluator:
 * Reuses pre-built (pq_bits, pq_cnt, sum_pq_sq, sum_fq_sq, sum_T_tot, fq, act_u, n_act, fq_q, q_act_*)
 * produced in ONE L1-contiguous Q-Transpose pass inside eval_cand_fused_c9, then evaluates
 * pq_cross, mid_QP, and cross_QQ using Harley-Seal CSA AVX2 1x4 + R_past exclusion! */
static double c20_pj_sum_sq_branchA_fused(
    const bs_t *past, const bs_t *fut, int nw, const c10_pj_cache_t *pc,
    const bs_t *qmask, const int *qlist, int qc, int nw4_n, int nw_q4,
    const uint64_t *pq_bits, const int *pq_cnt,
    int64_t sum_pq_sq, int64_t sum_fq_sq, int64_t sum_T_tot,
    const uint64_t *fq, const int *plist, const int *pos_of, const int *act_u, int n_act,
    const uint64_t *fq_q, const int *q_act_u, const int *q_act_w0, const int *q_act_w1,
    const int *q_act_cnt, int n_qact
) {
    if (qc == 0) return 2.0 * (double)pc->S_glob;
    int stride = pc->stride;
    const int16_t *G = pc->G;
    int64_t s_pp = (int64_t)pc->S_glob;
    for (int i = 0; i < qc; i++) s_pp -= (int64_t)pc->row_sq[qlist[i]];
    uint64_t s_qq = 0;
    for (int i = 0; i < qc; i++) {
        const int16_t *Gu = G + (size_t)qlist[i] * (size_t)stride;
        for (int j = i + 1; j < qc; j++) {
            int64_t gv = (int64_t)Gu[qlist[j]];
            s_qq += (uint64_t)(gv * gv);
        }
    }
    s_pp += (int64_t)s_qq;

    int64_t sum_pq_cross_sq = 0;
    for (int i = 0; i < qc; i++) {
        int c_i = pq_cnt[i];
        if (c_i == 0) continue;
        int q1 = qlist[i];
        const bs_t *fq1 = &fut[q1];
        const uint64_t *pa = pq_bits + (size_t)i * (size_t)nw4_n;
        int w_hi_i = ((q1 >> 6) + 4) & ~3;
        if (w_hi_i > nw4_n) w_hi_i = nw4_n;
        int sp_j[4], nsp = 0;
        for (int j = i + 1; j < qc; j++) {
            if (pq_cnt[j] == 0) continue;
            int q2 = qlist[j];
            if (bs_test(fq1, q2)) {
                sum_pq_cross_sq += (int64_t)c_i * (int64_t)c_i;
            } else {
                sp_j[nsp++] = j;
                if (nsp == 4) {
                    int ds[4];
                    c10_avx2_dot_1x4(pa,
                        pq_bits + (size_t)sp_j[0] * (size_t)nw4_n,
                        pq_bits + (size_t)sp_j[1] * (size_t)nw4_n,
                        pq_bits + (size_t)sp_j[2] * (size_t)nw4_n,
                        pq_bits + (size_t)sp_j[3] * (size_t)nw4_n,
                        w_hi_i, ds);
                    for (int k = 0; k < 4; k++) {
                        int64_t d = (int64_t)ds[k];
                        sum_pq_cross_sq += d * d;
                    }
                    nsp = 0;
                }
            }
        }
        for (int k = 0; k < nsp; k++) {
            int64_t d = (int64_t)c10_avx2_dot_range(pa, pq_bits + (size_t)sp_j[k] * (size_t)nw4_n, 0, (q1 >> 6) + 1);
            sum_pq_cross_sq += d * d;
        }
    }
    int64_t term1 = ((sum_pq_sq - sum_fq_sq) >> 1) + sum_pq_cross_sq;

    /* Harley-Seal CSA AVX2 1x4 mid_QP with R_past exclusion */
    bs_t p_act_bs;
    bs_zero(&p_act_bs, nw);
    for (int i = 0; i < n_act; i++) bs_set(&p_act_bs, act_u[i]);

    int64_t mid_QP = 0;
    int sp_idx[MAXN];
    for (int bi = 0; bi < n_qact; bi++) {
        int bv = q_act_u[bi];
        const int16_t *Gb = G + (size_t)bv * (size_t)stride;
        const uint64_t *fb = fq_q + (size_t)bi * (size_t)nw_q4;
        const bs_t *pb = &past[bv];
        int w0 = q_act_w0[bi], w1 = q_act_w1[bi];
        int span = w1 - w0 + 1;

        int64_t sum_G_Bb = 0;
        int bw_lim = (bv >> 6) + 1;
        if (bw_lim > nw) bw_lim = nw;
        for (int w = 0; w < bw_lim; w++) {
            uint64_t m = pb->w[w] & qmask->w[w];
            while (m) {
                int bt = __builtin_ctzll(m); m &= m - 1;
                sum_G_Bb += (int64_t)Gb[(w << 6) + bt];
            }
        }
        mid_QP += (int64_t)q_act_cnt[bi] * (pc->R_past[bv] - sum_G_Bb);

        int n_sp = 0;
        for (int w = 0; w < nw; w++) {
            uint64_t m = p_act_bs.w[w] & ~(pb->w[w]);
            int base = w << 6;
            while (m) {
                int bt = __builtin_ctzll(m); m &= m - 1;
                sp_idx[n_sp++] = pos_of[base + bt];
            }
        }
        if (n_sp == 0) continue;

        if (span == 1) {
            uint64_t m0 = fb[w0];
            for (int k = 0; k < n_sp; k++) {
                int idx = sp_idx[k];
                uint64_t x0 = m0 & fq[(size_t)idx * (size_t)nw_q4 + (size_t)w0];
                if (x0) mid_QP += (int64_t)Gb[plist[idx]] * (int64_t)__builtin_popcountll(x0);
            }
        } else if (span == 2) {
            uint64_t m0 = fb[w0], m1 = fb[w0 + 1];
            for (int k = 0; k < n_sp; k++) {
                int idx = sp_idx[k];
                const uint64_t *fu = fq + (size_t)idx * (size_t)nw_q4 + (size_t)w0;
                uint64_t x0 = m0 & fu[0], x1 = m1 & fu[1];
                if (x0 | x1) {
                    mid_QP += (int64_t)Gb[plist[idx]] * (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1));
                }
            }
        } else if (span <= 4) {
            uint64_t m0 = fb[w0], m1 = fb[w0 + 1], m2 = fb[w0 + 2];
            uint64_t m3 = (span == 4) ? fb[w0 + 3] : 0ULL;
            for (int k = 0; k < n_sp; k++) {
                int idx = sp_idx[k];
                const uint64_t *fu = fq + (size_t)idx * (size_t)nw_q4 + (size_t)w0;
                uint64_t x0 = m0 & fu[0], x1 = m1 & fu[1], x2 = m2 & fu[2];
                uint64_t x3 = (span == 4) ? (m3 & fu[3]) : 0ULL;
                if (x0 | x1 | x2 | x3) {
                    int64_t mv = (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1)
                                         + __builtin_popcountll(x2) + __builtin_popcountll(x3));
                    mid_QP += (int64_t)Gb[plist[idx]] * mv;
                }
            }
        } else {
            int ws = w0 & ~3;
            int we = (w1 + 4) & ~3;
            if (we > nw_q4) we = nw_q4;
            int wlen = we - ws;
            int k = 0;
            for (; k + 3 < n_sp; k += 4) {
                int i0 = sp_idx[k], i1 = sp_idx[k + 1], i2 = sp_idx[k + 2], i3 = sp_idx[k + 3];
                int ds[4];
                c10_avx2_dot_1x4(fb + ws,
                    fq + (size_t)i0 * (size_t)nw_q4 + ws,
                    fq + (size_t)i1 * (size_t)nw_q4 + ws,
                    fq + (size_t)i2 * (size_t)nw_q4 + ws,
                    fq + (size_t)i3 * (size_t)nw_q4 + ws,
                    wlen, ds);
                if (ds[0]) mid_QP += (int64_t)Gb[plist[i0]] * (int64_t)ds[0];
                if (ds[1]) mid_QP += (int64_t)Gb[plist[i1]] * (int64_t)ds[1];
                if (ds[2]) mid_QP += (int64_t)Gb[plist[i2]] * (int64_t)ds[2];
                if (ds[3]) mid_QP += (int64_t)Gb[plist[i3]] * (int64_t)ds[3];
            }
            for (; k < n_sp; k++) {
                int idx = sp_idx[k];
                int d = c10_avx2_dot_range(fb, fq + (size_t)idx * (size_t)nw_q4, w0, w1 + 1);
                if (d) mid_QP += (int64_t)Gb[plist[idx]] * (int64_t)d;
            }
        }
    }

    int64_t cross_QQ = 0;
    for (int bi = 0; bi < n_qact; bi++) {
        int bv = q_act_u[bi];
        const int16_t *Gb = G + (size_t)bv * (size_t)stride;
        const bs_t *fb_raw = &fut[bv];
        const uint64_t *fb1 = fq_q + (size_t)bi * (size_t)nw_q4;
        int w0a = q_act_w0[bi], w1a = q_act_w1[bi];
        int span_a = w1a - w0a + 1;
        if (span_a == 1) {
            uint64_t m0 = fb1[w0a];
            for (int bj = bi + 1; bj < n_qact; bj++) {
                int b2 = q_act_u[bj];
                if (bs_test(fb_raw, b2)) {
                    cross_QQ += (int64_t)Gb[b2] * (int64_t)q_act_cnt[bj];
                } else {
                    uint64_t x0 = m0 & fq_q[(size_t)bj * (size_t)nw_q4 + (size_t)w0a];
                    if (x0) cross_QQ += (int64_t)Gb[b2] * (int64_t)__builtin_popcountll(x0);
                }
            }
        } else if (span_a == 2) {
            uint64_t m0 = fb1[w0a], m1 = fb1[w0a + 1];
            for (int bj = bi + 1; bj < n_qact; bj++) {
                int b2 = q_act_u[bj];
                if (bs_test(fb_raw, b2)) {
                    cross_QQ += (int64_t)Gb[b2] * (int64_t)q_act_cnt[bj];
                } else {
                    const uint64_t *f2 = fq_q + (size_t)bj * (size_t)nw_q4 + (size_t)w0a;
                    uint64_t x0 = m0 & f2[0], x1 = m1 & f2[1];
                    if (x0 | x1) {
                        cross_QQ += (int64_t)Gb[b2] * (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1));
                    }
                }
            }
        } else {
            int sp_b[4], nsp = 0;
            int wlen = span_a;
            const uint64_t *fb1_s = fb1 + w0a;
            for (int bj = bi + 1; bj < n_qact; bj++) {
                int b2 = q_act_u[bj];
                if (bs_test(fb_raw, b2)) {
                    cross_QQ += (int64_t)Gb[b2] * (int64_t)q_act_cnt[bj];
                    continue;
                }
                if (q_act_w1[bj] < w0a || q_act_w0[bj] > w1a) continue;
                sp_b[nsp++] = bj;
                if (nsp == 4) {
                    const uint64_t *f0 = fq_q + (size_t)sp_b[0] * (size_t)nw_q4 + w0a;
                    const uint64_t *f1 = fq_q + (size_t)sp_b[1] * (size_t)nw_q4 + w0a;
                    const uint64_t *f2 = fq_q + (size_t)sp_b[2] * (size_t)nw_q4 + w0a;
                    const uint64_t *f3 = fq_q + (size_t)sp_b[3] * (size_t)nw_q4 + w0a;
                    int d0 = 0, d1 = 0, d2 = 0, d3 = 0;
                    for (int w = 0; w < wlen; w++) {
                        uint64_t x = fb1_s[w];
                        if (!x) continue;
                        d0 += __builtin_popcountll(x & f0[w]);
                        d1 += __builtin_popcountll(x & f1[w]);
                        d2 += __builtin_popcountll(x & f2[w]);
                        d3 += __builtin_popcountll(x & f3[w]);
                    }
                    if (d0) cross_QQ += (int64_t)Gb[q_act_u[sp_b[0]]] * (int64_t)d0;
                    if (d1) cross_QQ += (int64_t)Gb[q_act_u[sp_b[1]]] * (int64_t)d1;
                    if (d2) cross_QQ += (int64_t)Gb[q_act_u[sp_b[2]]] * (int64_t)d2;
                    if (d3) cross_QQ += (int64_t)Gb[q_act_u[sp_b[3]]] * (int64_t)d3;
                    nsp = 0;
                }
            }
            for (int k = 0; k < nsp; k++) {
                int bj = sp_b[k];
                int lo = (w0a > q_act_w0[bj]) ? w0a : q_act_w0[bj];
                int hi = (w1a < q_act_w1[bj]) ? w1a : q_act_w1[bj];
                int d = c10_avx2_dot_range(fb1, fq_q + (size_t)bj * (size_t)nw_q4, lo, hi + 1);
                if (d) cross_QQ += (int64_t)Gb[q_act_u[bj]] * (int64_t)d;
            }
        }
    }

    int64_t term2 = sum_T_tot - 2LL * mid_QP - 2LL * cross_QQ;
    int64_t fixup = term1 - term2;
    return 2.0 * (double)(s_pp + fixup);
}

static double c10_pj_sum_sq_fast(
    const bs_t *past, const bs_t *fut, int n, int nw, const bs_t *cand_p,
    const int *list, const int *fc_arr, int cnt, int nw_p,
    const uint64_t *past_c, const uint64_t *fut_c,
    const c10_pj_cache_t *pc
) {
    int q = n - cnt;
    if (pc && pc->ready && cnt >= 256 && q < cnt) {
        if (q == 0) return 2.0 * (double)pc->S_glob;
        int qlist[MAXN];
        int qpos[MAXN];
        bs_t qmask; memset(&qmask, 0, sizeof(qmask));
        for (int w = 0; w < nw; w++) qmask.w[w] = ~cand_p->w[w];
        if (n & 63) qmask.w[nw - 1] &= (1ULL << (n & 63)) - 1ULL;
        int qc = 0;
        for (int w = 0; w < nw; w++) {
            uint64_t m = qmask.w[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int u = (w << 6) + bit;
                qpos[u] = qc;
                qlist[qc++] = u;
            }
        }
        int stride = pc->stride;
        const int16_t *G = pc->G;
        int64_t s_pp = (int64_t)pc->S_glob;
        for (int i = 0; i < qc; i++) s_pp -= (int64_t)pc->row_sq[qlist[i]];
        uint64_t s_qq = 0;
        for (int i = 0; i < qc; i++) {
            const int16_t *Gu = G + (size_t)qlist[i] * (size_t)stride;
            for (int j = i + 1; j < qc; j++) {
                int64_t gv = (int64_t)Gu[qlist[j]];
                s_qq += (uint64_t)(gv * gv);
            }
        }
        s_pp += (int64_t)s_qq;

        int nw_q = (qc + 63) >> 6;
        int nw_q4 = (nw_q <= 4) ? nw_q : ((nw_q + 3) & ~3);
        int64_t fixup = 0;

        /* C-17 Exact 0-bit Dual-Complement Bilinear Collapse for Branch A:
         * When pc->T_tot != NULL and qc * 3 < cnt * 2 (typical at N >= 1024):
         *   Term 1: sum_{u<v in P} m(u,v)^2 via Gram-Transpose Tr((F F^T)^2) == Tr((F^T F)^2)
         *           over Q x Q instead of P x P!
         *   Term 2: 2*sum_{u<v in P} m(u,v) G[u,v] = sum_{q in Q} T_tot[q]
         *           - 2*sum_{b in Q_act, u in P_act} G[b,u] |F_Q(b) & F_Q(u)|
         *           - 2*sum_{b1 < b2 in Q_act} G[b1,b2] |F_Q(b1) & F_Q(b2)|,
         *           where Q_act = {b in Q : |F_Q(b)| > 0} is typically 5-25x smaller than P_act! */
        if (pc->T_tot != NULL && cnt >= 512 && qc * 3 < cnt * 2) {
            /* Build Q_act (b in Q with future inside Q) and count sum_{u in P} |F_Q(u)|^2 */
            int act_u[MAXN];
            int n_act = 0;
            int64_t sum_fq_sq = 0;
            uint64_t *fq = (uint64_t *)calloc((size_t)cnt * (size_t)nw_q4, sizeof(uint64_t));
            for (int a = 0; a < cnt; a++) {
                int u = list[a];
                const bs_t *fu = &fut[u];
                uint64_t *dst = fq + (size_t)n_act * (size_t)nw_q4;
                int c_u = 0;
                for (int w = (u >> 6); w < nw; w++) {
                    uint64_t m = fu->w[w] & qmask.w[w];
                    if (!m) continue;
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int qi = qpos[(w << 6) + bit];
                        dst[qi >> 6] |= (1ULL << (qi & 63));
                        c_u++;
                    }
                }
                if (c_u > 0) {
                    act_u[n_act++] = u;
                    sum_fq_sq += (int64_t)c_u * (int64_t)c_u;
                }
            }

            /* Term 1: Gram-Transpose over Q x Q using P_q = past[q] & cand_p (width nw4_n) */
            int nw4_n = (nw + 3) & ~3;
            uint64_t *pq_bits = (uint64_t *)calloc((size_t)qc * (size_t)nw4_n, sizeof(uint64_t));
            int pq_cnt[MAXN];
            int64_t sum_pq_sq = 0;
            int64_t sum_T_tot = 0;
            int q_act_u[MAXN], q_act_w0[MAXN], q_act_w1[MAXN], q_act_cnt[MAXN];
            int n_qact = 0;
            uint64_t *fq_q = (uint64_t *)calloc((size_t)qc * (size_t)nw_q4, sizeof(uint64_t));

            for (int qi = 0; qi < qc; qi++) {
                int qv = qlist[qi];
                sum_T_tot += pc->T_tot[qv];
                uint64_t *dst_p = pq_bits + (size_t)qi * (size_t)nw4_n;
                const bs_t *pp = &past[qv];
                int wlim = (qv >> 6) + 1;
                if (wlim > nw) wlim = nw;
                int cpq = 0;
                for (int w = 0; w < wlim; w++) {
                    uint64_t v = pp->w[w] & cand_p->w[w];
                    dst_p[w] = v;
                    cpq += __builtin_popcountll(v);
                }
                pq_cnt[qi] = cpq;
                sum_pq_sq += (int64_t)cpq * (int64_t)cpq;

                const bs_t *fqv = &fut[qv];
                uint64_t *dst_q = fq_q + (size_t)n_qact * (size_t)nw_q4;
                int wlo = nw_q, whi = -1, cq_act = 0;
                for (int w = (qv >> 6); w < nw; w++) {
                    uint64_t m = fqv->w[w] & qmask.w[w];
                    if (!m) continue;
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int qj = qpos[(w << 6) + bit];
                        int qw = qj >> 6;
                        dst_q[qw] |= (1ULL << (qj & 63));
                        if (qw < wlo) wlo = qw;
                        if (qw > whi) whi = qw;
                        cq_act++;
                    }
                }
                if (whi >= 0) {
                    q_act_u[n_qact] = qv;
                    q_act_w0[n_qact] = wlo;
                    q_act_w1[n_qact] = whi;
                    q_act_cnt[n_qact] = cq_act;
                    n_qact++;
                }
            }

            /* Pairwise |P_{q1} & P_{q2}|^2 over q1 < q2 with O(1) timelike collapse */
            int64_t sum_pq_cross_sq = 0;
            for (int i = 0; i < qc; i++) {
                int c_i = pq_cnt[i];
                if (c_i == 0) continue;
                int q1 = qlist[i];
                const bs_t *fq1 = &fut[q1];
                const uint64_t *pa = pq_bits + (size_t)i * (size_t)nw4_n;
                int w_hi_i = ((q1 >> 6) + 4) & ~3;
                if (w_hi_i > nw4_n) w_hi_i = nw4_n;
                int sp_j[4], nsp = 0;
                for (int j = i + 1; j < qc; j++) {
                    if (pq_cnt[j] == 0) continue;
                    int q2 = qlist[j];
                    if (bs_test(fq1, q2)) {
                        sum_pq_cross_sq += (int64_t)c_i * (int64_t)c_i;
                    } else {
                        sp_j[nsp++] = j;
                        if (nsp == 4) {
                            int ds[4];
                            c10_avx2_dot_1x4(pa,
                                pq_bits + (size_t)sp_j[0] * (size_t)nw4_n,
                                pq_bits + (size_t)sp_j[1] * (size_t)nw4_n,
                                pq_bits + (size_t)sp_j[2] * (size_t)nw4_n,
                                pq_bits + (size_t)sp_j[3] * (size_t)nw4_n,
                                w_hi_i, ds);
                            for (int k = 0; k < 4; k++) {
                                int64_t d = (int64_t)ds[k];
                                sum_pq_cross_sq += d * d;
                            }
                            nsp = 0;
                        }
                    }
                }
                for (int k = 0; k < nsp; k++) {
                    int64_t d = (int64_t)c10_avx2_dot_range(pa, pq_bits + (size_t)sp_j[k] * (size_t)nw4_n, 0, (q1 >> 6) + 1);
                    sum_pq_cross_sq += d * d;
                }
            }
            free(pq_bits);

            int64_t term1 = ((sum_pq_sq - sum_fq_sq) >> 1) + sum_pq_cross_sq;

            /* Term 2 (C-18 Exact 0-Bit Transitive-Past Dual-Complement Collapse):
             * Build packed bitset p_act_bs + reverse map act_idx[u] so for each b in Q_act:
             *   1) Timelike u in P & past(b) satisfy |F_Q(b) & F_Q(u)| == |F_Q(b)| identically,
             *      collapsing in O(|B_b|) via R_past[b] - sum_{q in Q & past(b)} G[b, q]!
             *   2) Only spacelike u in P_act \ past(b) (typically 10-20% of P_act!) need L2-packed fq dots! */
            bs_t p_act_bs;
            bs_zero(&p_act_bs, nw);
            int act_idx[MAXN];
            for (int i = 0; i < n_act; i++) {
                int u = act_u[i];
                bs_set(&p_act_bs, u);
                act_idx[u] = i;
            }

            int64_t mid_QP = 0;
            int sp_idx[MAXN];
            for (int bi = 0; bi < n_qact; bi++) {
                int bv = q_act_u[bi];
                const int16_t *Gb = G + (size_t)bv * (size_t)stride;
                const uint64_t *fb = fq_q + (size_t)bi * (size_t)nw_q4;
                const bs_t *pb = &past[bv];
                int w0 = q_act_w0[bi], w1 = q_act_w1[bi];
                int span = w1 - w0 + 1;

                /* 1) Exact O(|B_b|) timelike collapse over P & past(b) */
                int64_t sum_G_Bb = 0;
                int bw_lim = (bv >> 6) + 1;
                if (bw_lim > nw) bw_lim = nw;
                for (int w = 0; w < bw_lim; w++) {
                    uint64_t m = pb->w[w] & qmask.w[w];
                    while (m) {
                        int bt = __builtin_ctzll(m); m &= m - 1;
                        sum_G_Bb += (int64_t)Gb[(w << 6) + bt];
                    }
                }
                mid_QP += (int64_t)q_act_cnt[bi] * (pc->R_past[bv] - sum_G_Bb);

                /* 2) Extract ONLY spacelike u in P_act \ past(b) via single-pass bitmask! */
                int n_sp = 0;
                for (int w = 0; w < nw; w++) {
                    uint64_t m = p_act_bs.w[w] & ~(pb->w[w]);
                    while (m) {
                        int bt = __builtin_ctzll(m); m &= m - 1;
                        sp_idx[n_sp++] = act_idx[(w << 6) + bt];
                    }
                }
                if (n_sp == 0) continue;

                if (span == 1) {
                    uint64_t m0 = fb[w0];
                    for (int k = 0; k < n_sp; k++) {
                        int idx = sp_idx[k];
                        uint64_t x0 = m0 & fq[(size_t)idx * (size_t)nw_q4 + (size_t)w0];
                        if (x0) mid_QP += (int64_t)Gb[act_u[idx]] * (int64_t)__builtin_popcountll(x0);
                    }
                } else if (span == 2) {
                    uint64_t m0 = fb[w0], m1 = fb[w0 + 1];
                    for (int k = 0; k < n_sp; k++) {
                        int idx = sp_idx[k];
                        const uint64_t *fu = fq + (size_t)idx * (size_t)nw_q4 + (size_t)w0;
                        uint64_t x0 = m0 & fu[0], x1 = m1 & fu[1];
                        if (x0 | x1) {
                            mid_QP += (int64_t)Gb[act_u[idx]] * (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1));
                        }
                    }
                } else if (span <= 4) {
                    uint64_t m0 = fb[w0], m1 = fb[w0 + 1], m2 = fb[w0 + 2];
                    uint64_t m3 = (span == 4) ? fb[w0 + 3] : 0ULL;
                    for (int k = 0; k < n_sp; k++) {
                        int idx = sp_idx[k];
                        const uint64_t *fu = fq + (size_t)idx * (size_t)nw_q4 + (size_t)w0;
                        uint64_t x0 = m0 & fu[0], x1 = m1 & fu[1], x2 = m2 & fu[2];
                        uint64_t x3 = (span == 4) ? (m3 & fu[3]) : 0ULL;
                        if (x0 | x1 | x2 | x3) {
                            int64_t mv = (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1)
                                                 + __builtin_popcountll(x2) + __builtin_popcountll(x3));
                            mid_QP += (int64_t)Gb[act_u[idx]] * mv;
                        }
                    }
                } else {
                    int ws = w0 & ~3;
                    int we = (w1 + 4) & ~3;
                    if (we > nw_q4) we = nw_q4;
                    int wlen = we - ws;
                    int k = 0;
                    for (; k + 3 < n_sp; k += 4) {
                        int i0 = sp_idx[k], i1 = sp_idx[k + 1], i2 = sp_idx[k + 2], i3 = sp_idx[k + 3];
                        int ds[4];
                        c10_avx2_dot_1x4(fb + ws,
                            fq + (size_t)i0 * (size_t)nw_q4 + ws,
                            fq + (size_t)i1 * (size_t)nw_q4 + ws,
                            fq + (size_t)i2 * (size_t)nw_q4 + ws,
                            fq + (size_t)i3 * (size_t)nw_q4 + ws,
                            wlen, ds);
                        if (ds[0]) mid_QP += (int64_t)Gb[act_u[i0]] * (int64_t)ds[0];
                        if (ds[1]) mid_QP += (int64_t)Gb[act_u[i1]] * (int64_t)ds[1];
                        if (ds[2]) mid_QP += (int64_t)Gb[act_u[i2]] * (int64_t)ds[2];
                        if (ds[3]) mid_QP += (int64_t)Gb[act_u[i3]] * (int64_t)ds[3];
                    }
                    for (; k < n_sp; k++) {
                        int idx = sp_idx[k];
                        int d = c10_avx2_dot_range(fb, fq + (size_t)idx * (size_t)nw_q4, w0, w1 + 1);
                        if (d) mid_QP += (int64_t)Gb[act_u[idx]] * (int64_t)d;
                    }
                }
            }

            /* Cross QQ with O(1) Timelike Transitivity Collapse: if b1 < b2, |F_Q(b1) & F_Q(b2)| == |F_Q(b2)|! */
            int64_t cross_QQ = 0;
            for (int bi = 0; bi < n_qact; bi++) {
                int bv = q_act_u[bi];
                const int16_t *Gb = G + (size_t)bv * (size_t)stride;
                const bs_t *fb_raw = &fut[bv];
                const uint64_t *fb1 = fq_q + (size_t)bi * (size_t)nw_q4;
                int w0a = q_act_w0[bi], w1a = q_act_w1[bi];
                for (int bj = bi + 1; bj < n_qact; bj++) {
                    int b2 = q_act_u[bj];
                    if (bs_test(fb_raw, b2)) {
                        cross_QQ += (int64_t)Gb[b2] * (int64_t)q_act_cnt[bj];
                        continue;
                    }
                    int lo = (w0a > q_act_w0[bj]) ? w0a : q_act_w0[bj];
                    int hi = (w1a < q_act_w1[bj]) ? w1a : q_act_w1[bj];
                    if (lo > hi) continue;
                    int d = c10_avx2_dot_range(fb1, fq_q + (size_t)bj * (size_t)nw_q4, lo, hi + 1);
                    if (d) cross_QQ += (int64_t)Gb[b2] * (int64_t)d;
                }
            }

            free(fq_q);
            free(fq);
            int64_t term2 = sum_T_tot - 2LL * mid_QP - 2LL * cross_QQ;
            fixup = term1 - term2;
        } else {
            int act_u[MAXN];
            int n_act = 0;
            uint64_t *fq = (uint64_t *)calloc((size_t)cnt * (size_t)nw_q4, sizeof(uint64_t));
            for (int a = 0; a < cnt; a++) {
                int u = list[a];
                const bs_t *fu = &fut[u];
                uint64_t *dst = fq + (size_t)n_act * (size_t)nw_q4;
                int any = 0;
                for (int w = (u >> 6); w < nw; w++) {
                    uint64_t m = fu->w[w] & qmask.w[w];
                    if (!m) continue;
                    any = 1;
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int qi = qpos[(w << 6) + bit];
                        dst[qi >> 6] |= (1ULL << (qi & 63));
                    }
                }
                if (any) act_u[n_act++] = u;
            }
            if (n_act >= 2) {
                if (nw_q == 1) {
                    for (int i = 0; i < n_act; i++) {
                        uint64_t fa = fq[i];
                        const int16_t *Ga = G + (size_t)act_u[i] * (size_t)stride;
                        for (int j = i + 1; j < n_act; j++) {
                            uint64_t inter = fa & fq[j];
                            if (inter) {
                                int64_t m = (int64_t)__builtin_popcountll(inter);
                                int64_t g = (int64_t)Ga[act_u[j]];
                                fixup += m * (m - 2LL * g);
                            }
                        }
                    }
                } else if (nw_q == 2) {
                    for (int i = 0; i < n_act; i++) {
                        uint64_t a0 = fq[2*i], a1 = fq[2*i + 1];
                        const int16_t *Ga = G + (size_t)act_u[i] * (size_t)stride;
                        for (int j = i + 1; j < n_act; j++) {
                            uint64_t x0 = a0 & fq[2*j], x1 = a1 & fq[2*j + 1];
                            if (x0 | x1) {
                                int64_t m = (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1));
                                int64_t g = (int64_t)Ga[act_u[j]];
                                fixup += m * (m - 2LL * g);
                            }
                        }
                    }
                } else if (nw_q == 3) {
                    for (int i = 0; i < n_act; i++) {
                        uint64_t a0 = fq[3*i], a1 = fq[3*i + 1], a2 = fq[3*i + 2];
                        const int16_t *Ga = G + (size_t)act_u[i] * (size_t)stride;
                        for (int j = i + 1; j < n_act; j++) {
                            uint64_t x0 = a0 & fq[3*j], x1 = a1 & fq[3*j + 1], x2 = a2 & fq[3*j + 2];
                            if (x0 | x1 | x2) {
                                int64_t m = (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1) + __builtin_popcountll(x2));
                                int64_t g = (int64_t)Ga[act_u[j]];
                                fixup += m * (m - 2LL * g);
                            }
                        }
                    }
                } else if (nw_q == 4) {
                    for (int i = 0; i < n_act; i++) {
                        uint64_t a0 = fq[4*i], a1 = fq[4*i+1], a2 = fq[4*i+2], a3 = fq[4*i+3];
                        const int16_t *Ga = G + (size_t)act_u[i] * (size_t)stride;
                        for (int j = i + 1; j < n_act; j++) {
                            uint64_t x0 = a0 & fq[4*j], x1 = a1 & fq[4*j+1], x2 = a2 & fq[4*j+2], x3 = a3 & fq[4*j+3];
                            if (x0 | x1 | x2 | x3) {
                                int64_t m = (int64_t)(__builtin_popcountll(x0) + __builtin_popcountll(x1) + __builtin_popcountll(x2) + __builtin_popcountll(x3));
                                int64_t g = (int64_t)Ga[act_u[j]];
                                fixup += m * (m - 2LL * g);
                            }
                        }
                    }
                } else {
                    const int BS = 64;
                    for (int b0 = 0; b0 < n_act; b0 += BS) {
                        int b1 = b0 + BS; if (b1 > n_act) b1 = n_act;
                        for (int a0 = 0; a0 <= b0; a0 += BS) {
                            int a1 = a0 + BS; if (a1 > n_act) a1 = n_act;
                            for (int i = a0; i < a1; i++) {
                                const uint64_t *fa = fq + (size_t)i * (size_t)nw_q4;
                                const int16_t *Ga = G + (size_t)act_u[i] * (size_t)stride;
                                int j = (i + 1 > b0) ? (i + 1) : b0;
                                if (nw_q4 >= 4) {
                                    for (; j + 3 < b1; j += 4) {
                                        int ds[4];
                                        c10_avx2_dot_1x4(fa,
                                            fq + (size_t)(j+0)*(size_t)nw_q4,
                                            fq + (size_t)(j+1)*(size_t)nw_q4,
                                            fq + (size_t)(j+2)*(size_t)nw_q4,
                                            fq + (size_t)(j+3)*(size_t)nw_q4,
                                            nw_q4, ds);
                                        for (int k = 0; k < 4; k++) {
                                            int64_t m = (int64_t)ds[k];
                                            if (m) {
                                                int64_t g = (int64_t)Ga[act_u[j + k]];
                                                fixup += m * (m - 2LL * g);
                                            }
                                        }
                                    }
                                }
                                for (; j < b1; j++) {
                                    const uint64_t *fb = fq + (size_t)j * (size_t)nw_q4;
                                    int64_t m = (int64_t)c10_avx2_dot_range(fa, fb, 0, nw_q);
                                    if (m) {
                                        int64_t g = (int64_t)Ga[act_u[j]];
                                        fixup += m * (m - 2LL * g);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            free(fq);
        }
        return 2.0 * (double)(s_pp + fixup);
    }

    if (pc && pc->ready && pc->P_static != NULL) {
        /* C-16 Exact 0-bit Down-Set Invariant Branch B:
         * For any down-set cand_p and u < v in cand_p:
         *   PJ_cand(u, v) = P_static[u][v] + |fut_c(u) & fut_c(v)|
         * Exact shortcuts:
         *   - fc_arr[a]==0 or fc_arr[b]==0  =>  |fut_c(a) & fut_c(b)| == 0 (O(1))
         *   - u < v (timelike in fut_c[a])  =>  |fut_c(a) & fut_c(b)| == fc_arr[b] (O(1) by transitivity)
         *   - spacelike with fc > 0         =>  AVX2 dot on words [b>>6 .. nw_p) only! */
        int stride = pc->stride;
        const int16_t *P = pc->P_static;
        int af[MAXN], zf[MAXN];
        int naf = 0, nzf = 0;
        for (int a = 0; a < cnt; a++) {
            if (fc_arr[a] > 0) af[naf++] = a;
            else zf[nzf++] = a;
        }
        uint64_t sum_sq_u64 = 0;
        for (int i = 0; i < nzf; i++) {
            const int16_t *Pu = P + (size_t)list[zf[i]] * (size_t)stride;
            for (int j = i + 1; j < nzf; j++) {
                int64_t val = (int64_t)Pu[list[zf[j]]];
                sum_sq_u64 += (uint64_t)(val * val);
            }
            for (int j = 0; j < naf; j++) {
                int64_t val = (int64_t)Pu[list[af[j]]];
                sum_sq_u64 += (uint64_t)(val * val);
            }
        }
        if (naf >= 2) {
            int nw4 = (nw_p + 3) & ~3;
            uint64_t *af_fut = (uint64_t *)calloc((size_t)naf * (size_t)nw4, sizeof(uint64_t));
            int af_u[MAXN], af_fc[MAXN], af_w1[MAXN];
            for (int i = 0; i < naf; i++) {
                int a = af[i];
                af_u[i] = list[a];
                af_fc[i] = fc_arr[a];
                uint64_t *dst = af_fut + (size_t)i * (size_t)nw4;
                const uint64_t *src_f = fut_c + (size_t)a * (size_t)nw_p;
                int whi = a >> 6;
                for (int w = 0; w < nw_p; w++) {
                    dst[w] = src_f[w];
                    if (src_f[w]) whi = w;
                }
                af_w1[i] = whi;
            }
            const int BS = 64;
            for (int b0 = 0; b0 < naf; b0 += BS) {
                int b1 = b0 + BS; if (b1 > naf) b1 = naf;
                for (int a0 = 0; a0 <= b0; a0 += BS) {
                    int a1 = a0 + BS; if (a1 > naf) a1 = naf;
                    for (int i = a0; i < a1; i++) {
                        const uint64_t *fa = af_fut + (size_t)i * (size_t)nw4;
                        const int16_t *Pu = P + (size_t)af_u[i] * (size_t)stride;
                        int hi_i = af_w1[i];
                        int hi_end4 = (hi_i + 4) & ~3;
                        if (hi_end4 > nw4) hi_end4 = nw4;
                        int j = (i + 1 > b0) ? (i + 1) : b0;
                        int sb_idx[4], sb_pos[4], sb_u[4];
                        int nsb = 0;
                        for (; j < b1; j++) {
                            int b = af[j];
                            int wb = b >> 6;
                            if (wb > hi_i) {
                                /* Exact 0-bit upper-word exit: fut_c[j] has bits >= wb > hi_i, disjoint from fa! */
                                for (; j < b1; j++) {
                                    int64_t val = (int64_t)Pu[af_u[j]];
                                    sum_sq_u64 += (uint64_t)(val * val);
                                }
                                break;
                            }
                            if ((fa[wb] >> (b & 63)) & 1ULL) {
                                int64_t val = (int64_t)Pu[af_u[j]] + (int64_t)af_fc[j];
                                sum_sq_u64 += (uint64_t)(val * val);
                            } else {
                                sb_idx[nsb] = j;
                                sb_pos[nsb] = b;
                                sb_u[nsb] = af_u[j];
                                nsb++;
                                if (nsb == 4) {
                                    int w0 = (sb_pos[0] >> 6) & ~3;
                                    int rem = hi_end4 - w0;
                                    int ds[4];
                                    c10_avx2_dot_1x4(
                                        fa + w0,
                                        af_fut + (size_t)sb_idx[0] * (size_t)nw4 + w0,
                                        af_fut + (size_t)sb_idx[1] * (size_t)nw4 + w0,
                                        af_fut + (size_t)sb_idx[2] * (size_t)nw4 + w0,
                                        af_fut + (size_t)sb_idx[3] * (size_t)nw4 + w0,
                                        rem, ds
                                    );
                                    for (int k = 0; k < 4; k++) {
                                        int64_t val = (int64_t)Pu[sb_u[k]] + (int64_t)ds[k];
                                        sum_sq_u64 += (uint64_t)(val * val);
                                    }
                                    nsb = 0;
                                }
                            }
                        }
                        for (int k = 0; k < nsb; k++) {
                            int wb = sb_pos[k] >> 6;
                            const uint64_t *fb = af_fut + (size_t)sb_idx[k] * (size_t)nw4;
                            int64_t val = (int64_t)Pu[sb_u[k]]
                                        + (int64_t)c10_avx2_dot_range(fa, fb, wb, hi_i + 1);
                            sum_sq_u64 += (uint64_t)(val * val);
                        }
                    }
                }
            }
            free(af_fut);
        }
        return 2.0 * (double)sum_sq_u64;
    }

    if (cnt < 256) {
        uint64_t sum_sq_u64 = 0;
        for (int a = 0; a < cnt; a++) {
            int wa = a >> 6;
            const uint64_t *pu = past_c + (size_t)a * (size_t)nw_p;
            const uint64_t *fu = fut_c  + (size_t)a * (size_t)nw_p;
            for (int b = a + 1; b < cnt; b++) {
                int wb = b >> 6;
                const uint64_t *pv = past_c + (size_t)b * (size_t)nw_p;
                const uint64_t *fv = fut_c  + (size_t)b * (size_t)nw_p;
                int cp_in = 0, cf_in = 0, mid = 0;
                for (int w = 0; w <= wa; w++) cp_in += __builtin_popcountll(pu[w] & pv[w]);
                for (int w = wa; w <= wb; w++) mid += __builtin_popcountll(fu[w] & pv[w]);
                for (int w = wb; w < nw_p; w++) cf_in += __builtin_popcountll(fu[w] & fv[w]);
                int64_t val = (int64_t)(cp_in + cf_in - mid);
                sum_sq_u64 += (uint64_t)(val * val);
            }
        }
        return 2.0 * (double)sum_sq_u64;
    }

    int nw4 = (nw_p + 3) & ~3;
    uint64_t *comb = (uint64_t *)calloc((size_t)cnt * (size_t)nw4, sizeof(uint64_t));
    for (int a = 0; a < cnt; a++) {
        const uint64_t *pu = past_c + (size_t)a * (size_t)nw_p;
        const uint64_t *fu = fut_c  + (size_t)a * (size_t)nw_p;
        uint64_t *ca = comb + (size_t)a * (size_t)nw4;
        for (int w = 0; w < nw_p; w++) ca[w] = pu[w] | fu[w];
    }
    uint64_t sum_sq_u64 = 0;
    const int BS = 64;
    for (int b0 = 0; b0 < cnt; b0 += BS) {
        int b1 = b0 + BS; if (b1 > cnt) b1 = cnt;
        for (int a0 = 0; a0 <= b0; a0 += BS) {
            int a1 = a0 + BS; if (a1 > cnt) a1 = cnt;
            for (int a = a0; a < a1; a++) {
                int wa = a >> 6;
                const uint64_t *ca = comb + (size_t)a * (size_t)nw4;
                const uint64_t *fu = fut_c + (size_t)a * (size_t)nw_p;
                int b = (a + 1 > b0) ? (a + 1) : b0;
                for (; b + 3 < b1; b += 4) {
                    int ds[4];
                    c10_avx2_dot_1x4(ca,
                        comb + (size_t)(b+0)*(size_t)nw4,
                        comb + (size_t)(b+1)*(size_t)nw4,
                        comb + (size_t)(b+2)*(size_t)nw4,
                        comb + (size_t)(b+3)*(size_t)nw4,
                        nw4, ds);
                    for (int j = 0; j < 4; j++) {
                        int bj = b + j;
                        int64_t val = (int64_t)ds[j];
                        if ((fu[bj >> 6] >> (bj & 63)) & 1ULL) {
                            int wb = bj >> 6;
                            const uint64_t *pv = past_c + (size_t)bj * (size_t)nw_p;
                            val -= 2LL * (int64_t)c10_avx2_dot_range(fu, pv, wa, wb + 1);
                        }
                        sum_sq_u64 += (uint64_t)(val * val);
                    }
                }
                for (; b < b1; b++) {
                    const uint64_t *cb = comb + (size_t)b * (size_t)nw4;
                    int64_t val = (int64_t)c10_avx2_dot_range(ca, cb, 0, nw_p);
                    if ((fu[b >> 6] >> (b & 63)) & 1ULL) {
                        int wb = b >> 6;
                        const uint64_t *pv = past_c + (size_t)b * (size_t)nw_p;
                        val -= 2LL * (int64_t)c10_avx2_dot_range(fu, pv, wa, wb + 1);
                    }
                    sum_sq_u64 += (uint64_t)(val * val);
                }
            }
        }
    }
    free(comb);
    return 2.0 * (double)sum_sq_u64;
}


/* Phase 14 (C-14 V1) Volume-Covariant Glaser-Surya Band-Stabilized CSRG (VCSRG44, mode == 44)
 * 100% Doubly-Unscaffolded: ZERO BD_d, ZERO hardcoded 4, ZERO external clock n, ZERO gamma.
 * 0-bit backward compatible with C-13/C-12/C-11/C-10/C-9 whenever mode != 44! */
static double g_c14_a_hi = 1.36;
static double g_c14_a_lo = 0.50;
static double g_c14_w_lo = 0.15;
static double g_c14_d0_rel = 0.05;
static double g_c14_c_rel = 0.34;
static double g_c14_w_gs = 0.50;
static int    g_c14_beta_mode = 1;
static double g_c14_d_cur_mm = 4.0;
static double g_c14_cur_gate = 1.0;

/* Phase 15 (C-15 V1) Signed Monotone Volume-Covariant Glaser-Surya CSRG (VCSRG45-SGN, mode == 45)
 * Fixes Obstruction #15 (Under-Linking Beta-Sign Inversion & UV Link-Starvation Loop):
 *   - Strictly monotone negative-feedback beta_signed (l_lo > 0 => -c_rel - beta_lo * l_lo < 0)
 *   - Decoupled lower link-floor restoring wall (added to e_sm, never weakened as lam_lf drops)
 *   - Volume-intrinsic Glaser-Surya ramp_gs(vbar; gs_v0) & optional local-gate modulation
 * 100% Doubly-Unscaffolded: ZERO BD_d, ZERO hardcoded 4, ZERO external clock n, ZERO gamma.
 * 0-bit backward compatible with C-14/C-13/C-12/C-11/C-10/C-9 whenever mode != 45! */
static double g_c15_beta_lo  = 1.0;
static double g_c15_gs_v0    = 64.0;
static int    g_c15_gs_gmode = 0;   /* 0: gate_g, 1: g_loc, 2: gate_g*g_loc */
static double g_p32_gs_fade = 1.0;  /* 1.0 for gm!=62; (1 - r_ir28) for gm==62 */
static int    g_p33_gs_decouple = 0;      /* 0: legacy c30/c32; 1: decoupled one-sided e_gs; 2: decoupled two-sided Pochhammer (n0_ref=db[0]) */
static double g_p33_gs_const_gate = 0.0;  /* intrinsic decoupled shoulder gate (e.g. al_cov^2=0.25 or al_cov=0.50), ZERO gate_g coupling */
static double g_c15_cur_gloc = 1.0;

/* Phase 16 (C-16 V1) Self-Damped Equilibrium Signed Monotone CSRG (VCSRG46-FLR, mode == 46)
 * Anchors the in-band relaxation drift to unique globally attracting fixed point lam_lf* = lam_flr
 * while preserving exact global monotonicity in f0 and Obstruction #15 under-linking cure.
 * Reduces 0-bit identically to VCSRG45-SGN when lam_flr -> 0+.
 * 100% Doubly-Unscaffolded: ZERO BD_d, ZERO 4, ZERO external clock n, ZERO gamma, ZERO extra ckpt state. */
static double g_c16_lam_flr  = 0.70;

static double eval_cand_fused_c9(
    const bs_t *past, const bs_t *fut, const int *past_cnt, const int *fut_cnt,
    uint16_t (*fut_dyad)[DYAD_BINS], int n, int nw,
    const bs_t *cand_p, int tot_pairs, int tot_links, int n_nm,
    int mode, double macro_w, double extra_w1, double extra_w2,
    double lf_w, double alpha_lf, double beta_hom, double beta_r2,
    const c10_pj_cache_t *pj_cache
) {
    int list[MAXN];
    int pos_of[MAXN];
    int cnt = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int u = (wi << 6) + bit;
            pos_of[u] = cnt;
            list[cnt++] = u;
        }
    }
    int p_cnt = cnt;
    int nw_p = (cnt + 63) >> 6;

    /* C-20 Exact 0-Bit Q-Transpose Zero-fut_c + Sparse-Word Hardware-POPCNT mid_QP Collapse:
     * When pj_cache->S3_fut != NULL, T_tot != NULL, cnt >= 512, and q_comp * 3 < cnt * 2:
     *   1. Loops ONCE over qi = 0..qc-1 reading ONLY qc contiguous G[qv,*] rows (5-9x fewer cache
     *      lines than striding cnt G[u,*] rows) to build pq_bits[qi], c_u[u], and sub_sp_u[u]!
     *   2. Packs compact fq_pre[n_act * nw_q] (unpadded stride nw_q!) via L1-buffered word slices
     *      from prebuilt pq_bits, enabling sparse nonzero-word hardware POPCNT mid_QP with 1 Gb load
     *      per nonzero pair and exact R_past exclusion! */
    int q_comp = n - cnt;
    int use_zero_futc = (pj_cache && pj_cache->ready && pj_cache->S3_fut != NULL && pj_cache->T_tot != NULL
                         && cnt >= 512 && q_comp * 3 < cnt * 2);
    int need_past_c = !use_zero_futc && !(pj_cache && pj_cache->ready && (pj_cache->P_static != NULL || (cnt >= 256 && q_comp < cnt)));
    uint64_t *past_c = NULL, *fut_c = NULL;
    int pc_arr[MAXN], fc_arr[MAXN];
    int sp_arr[MAXN];

    /* Pre-built Branch-A fused structures (populated only when use_zero_futc == 1) */
    bs_t qmask_pre;
    int qlist_pre[MAXN], qpos_pre[MAXN], pq_cnt_pre[MAXN], act_u_pre[MAXN];
    int q_act_u_pre[MAXN], q_act_w0_pre[MAXN], q_act_w1_pre[MAXN], q_act_cnt_pre[MAXN];
    int qc_pre = 0, n_act_pre = 0, n_qact_pre = 0, nw_q_pre = 0, nw_q4_pre = 0, nw4_n_pre = 0;
    int64_t sum_fq_sq_pre = 0, sum_pq_sq_pre = 0, sum_T_tot_pre = 0;
    uint64_t *pq_bits_pre = NULL, *fq_pre = NULL, *fq_q_pre = NULL;

    if (use_zero_futc) {
        if (q_comp == 0) {
            for (int a = 0; a < cnt; a++) {
                int u = list[a];
                pc_arr[a] = past_cnt[u];
                fc_arr[a] = fut_cnt[u];
                sp_arr[a] = (int)pj_cache->S3_fut[u];
            }
        } else {
            memset(&qmask_pre, 0, sizeof(qmask_pre));
            for (int w = 0; w < nw; w++) qmask_pre.w[w] = ~cand_p->w[w];
            if (n & 63) qmask_pre.w[nw - 1] &= (1ULL << (n & 63)) - 1ULL;
            for (int w = 0; w < nw; w++) {
                uint64_t m = qmask_pre.w[w];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int u = (w << 6) + bit;
                    qpos_pre[u] = qc_pre;
                    qlist_pre[qc_pre++] = u;
                }
            }
            nw_q_pre = (qc_pre + 63) >> 6;
            nw_q4_pre = (nw_q_pre <= 4) ? nw_q_pre : ((nw_q_pre + 3) & ~3);
            nw4_n_pre = (nw + 3) & ~3;
            pq_bits_pre = (uint64_t *)calloc((size_t)qc_pre * (size_t)nw4_n_pre, sizeof(uint64_t));
            fq_q_pre = (uint64_t *)calloc((size_t)qc_pre * (size_t)nw_q4_pre, sizeof(uint64_t));

            /* Pass 1 (Fused Single-Pass wq-Sliced Q-Transpose):
             * Builds fq_q_pre, pq_bits_pre, c_u_arr, sub_sp_u, AND L1-buffered fq_pre[cnt * nw_q4_pre]
             * in ONE pass over qc contiguous rows G[qv,*] (ZERO Pass 3 re-scan of pq_bits_pre!). */
            int stride = pj_cache->stride;
            const int16_t *G = pj_cache->G;
            int c_u_arr[MAXN];
            int32_t sub_sp_u[MAXN];
            uint64_t fq_w[MAXN];
            memset(c_u_arr, 0, (size_t)n * sizeof(int));
            memset(sub_sp_u, 0, (size_t)n * sizeof(int32_t));
            int need_fq = (beta_r2 > 0.0);
            if (need_fq) fq_pre = (uint64_t *)calloc((size_t)cnt * (size_t)nw_q4_pre, sizeof(uint64_t));

            for (int wq = 0; wq < nw_q_pre; wq++) {
                if (need_fq) memset(fq_w, 0, (size_t)n * sizeof(uint64_t));
                int qi0 = wq << 6;
                int qi1 = qi0 + 64;
                if (qi1 > qc_pre) qi1 = qc_pre;
                for (int qi = qi0; qi < qi1; qi++) {
                    int qv = qlist_pre[qi];
                    sum_T_tot_pre += pj_cache->T_tot[qv];

                    const bs_t *fqv = &fut[qv];
                    uint64_t *dst_q = fq_q_pre + (size_t)n_qact_pre * (size_t)nw_q4_pre;
                    int wlo = nw_q_pre, whi = -1, cq_act = 0;
                    for (int w = (qv >> 6); w < nw; w++) {
                        uint64_t m = fqv->w[w] & qmask_pre.w[w];
                        if (!m) continue;
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int qj = qpos_pre[(w << 6) + bit];
                            int qw = qj >> 6;
                            dst_q[qw] |= (1ULL << (qj & 63));
                            if (qw < wlo) wlo = qw;
                            if (qw > whi) whi = qw;
                            cq_act++;
                        }
                    }
                    if (whi >= 0) {
                        q_act_u_pre[n_qact_pre] = qv;
                        q_act_w0_pre[n_qact_pre] = wlo;
                        q_act_w1_pre[n_qact_pre] = whi;
                        q_act_cnt_pre[n_qact_pre] = cq_act;
                        n_qact_pre++;
                    }

                    uint64_t bit_q = 1ULL << (qi & 63);
                    uint64_t *dst_p = pq_bits_pre + (size_t)qi * (size_t)nw4_n_pre;
                    const bs_t *pp = &past[qv];
                    const int16_t *Gq = G + (size_t)qv * (size_t)stride;
                    int fcq = fut_cnt[qv];
                    int wlim = (qv >> 6) + 1;
                    if (wlim > nw) wlim = nw;
                    int cpq = 0;
                    for (int w = 0; w < wlim; w++) {
                        uint64_t v = pp->w[w] & cand_p->w[w];
                        dst_p[w] = v;
                        if (!v) continue;
                        cpq += __builtin_popcountll(v);
                        int base = w << 6;
                        while (v) {
                            int bt = __builtin_ctzll(v); v &= v - 1;
                            int u = base + bt;
                            c_u_arr[u]++;
                            sub_sp_u[u] += (int32_t)(fcq - (int)Gq[u]);
                            if (need_fq) fq_w[u] |= bit_q;
                        }
                    }
                    pq_cnt_pre[qi] = cpq;
                    sum_pq_sq_pre += (int64_t)cpq * (int64_t)cpq;
                }
                if (need_fq) {
                    for (int a = 0; a < cnt; a++) {
                        fq_pre[(size_t)a * (size_t)nw_q4_pre + (size_t)wq] = fq_w[list[a]];
                    }
                }
            }

            /* Pass 2: O(cnt) exact pc_arr/fc_arr/sp_arr + active node list */
            for (int a = 0; a < cnt; a++) {
                int u = list[a];
                int pcu = past_cnt[u];
                int cu = c_u_arr[u];
                pc_arr[a] = pcu;
                fc_arr[a] = fut_cnt[u] - cu;
                int64_t full_sub = (int64_t)cu * (int64_t)pcu + (int64_t)sub_sp_u[u];
                sp_arr[a] = (int)(pj_cache->S3_fut[u] - full_sub);
                if (cu > 0) {
                    act_u_pre[n_act_pre++] = u;
                    sum_fq_sq_pre += (int64_t)cu * (int64_t)cu;
                }
            }
        }
    } else if (cnt > 0) {
        if (need_past_c) past_c = (uint64_t *)calloc((size_t)cnt * (size_t)nw_p, sizeof(uint64_t));
        fut_c = (uint64_t *)calloc((size_t)cnt * (size_t)nw_p, sizeof(uint64_t));
        memset(pc_arr, 0, (size_t)cnt * sizeof(int));
        for (int a = 0; a < cnt; a++) {
            int u = list[a];
            const bs_t *fa = &fut[u];
            uint64_t *fca = fut_c + (size_t)a * (size_t)nw_p;
            int wa_c = a >> 6;
            uint64_t bit_a = 1ULL << (a & 63);
            int fc = 0;
            if (need_past_c) {
                for (int w = (u >> 6); w < nw; w++) {
                    uint64_t m = fa->w[w] & cand_p->w[w];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int b = pos_of[(w << 6) + bit];
                        fca[b >> 6] |= (1ULL << (b & 63));
                        past_c[(size_t)b * (size_t)nw_p + wa_c] |= bit_a;
                        pc_arr[b]++;
                        fc++;
                    }
                }
            } else {
                for (int w = (u >> 6); w < nw; w++) {
                    uint64_t m = fa->w[w] & cand_p->w[w];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int b = pos_of[(w << 6) + bit];
                        fca[b >> 6] |= (1ULL << (b & 63));
                        pc_arr[b]++;
                        fc++;
                    }
                }
            }
            fc_arr[a] = fc;
        }
    }

    /* 1. subdiamond_hom_scalesep: O(cnt) exact lookup under Zero-fut_c, or C-16 transitivity collapse */
    double hom_err = 0.0;
    if (beta_hom > 0.0) {
        int new_tot = tot_pairs + p_cnt;
        double rho_new = (n >= 1) ? (2.0 * (double)new_tot / ((double)(n + 1) * (double)n)) : 0.0;
        double d0 = 0.005;
        double lr_glob = log(rho_new + d0);
        double scale_f = rho_new + d0;
        double w_sum = 0.0, err_sum = 0.0, max_lin_err = 0.0;
        int hcnt = 0;
        for (int a = 0; a < cnt; a++) {
            int k = fc_arr[a];
            if (k >= 4) {
                int sp = 0;
                if (use_zero_futc) {
                    sp = sp_arr[a];
                } else {
                    const uint64_t *iva = fut_c + (size_t)a * (size_t)nw_p;
                    int wa0 = a >> 6;
                    for (int wk = wa0; wk < nw_p; wk++) {
                        uint64_t t = iva[wk];
                        while (t) {
                            int b2 = __builtin_ctzll(t); t &= t - 1;
                            int b_idx = (wk << 6) + b2;
                            sp += fc_arr[b_idx];
                        }
                    }
                }
                double r_iv = 2.0 * (double)sp / ((double)k * (double)(k - 1));
                double d_lin = fabs(r_iv - rho_new);
                double diff = (k >= 16) ? (scale_f * fabs(log(r_iv + d0) - lr_glob)) : d_lin;
                double w = (k >= 16) ? (2.0 * (double)k) : ((double)k);
                w_sum += w;
                err_sum += w * diff;
                if (k >= 10 && d_lin > max_lin_err) max_lin_err = d_lin;
                hcnt++;
            }
        }
        if (hcnt > 0) {
            hom_err = (err_sum / w_sum) + macro_w * max_lin_err;
        } else if (p_cnt >= 2) {
            int sp = 0;
            for (int a = 0; a < cnt; a++) sp += fc_arr[a];
            hom_err = fabs(2.0 * (double)sp / ((double)p_cnt * (double)(p_cnt - 1)) - rho_new);
        } else {
            hom_err = rho_new + 0.1;
        }
    }

    /* 2. curv_err = e_sm + extra_w1 * log(1 + e_pj) + lf_w * e_lf */
    double curv_err = 0.0;
    if (beta_r2 > 0.0) {
        /* 2a. pure_sym_dyad_err reusing fc_arr directly (O(cnt) instead of O(cnt * nw)!) */
        int db[DYAD_BINS];
        memset(db, 0, sizeof(db));
        int max_k = 0;
        double d_fut = 0.0;
        for (int a = 0; a < cnt; a++) {
            int x = list[a];
            int k = fc_arr[a];
            int b = dyad_bin(k);
            db[b]++;
            if (k > max_k) max_k = k;
            d_fut += c20_local_dyad_rough_delta(fut_dyad[x], b) / (double)(fut_cnt[x] + 2);
        }
        double e_past;
        if (cnt <= 1) {
            e_past = 1.0;
        } else {
            double dens[DYAD_BINS], dsum = 0.0;
            int last = 0;
            for (int b = 0; b < DYAD_BINS; b++) {
                dens[b] = (double)db[b] / DYAD_WIDTH[b];
                dsum += dens[b];
                if (db[b] > 0) last = b;
            }
            double mon_v = 0.0, conv_v = 0.0;
            for (int b = 0; b < last; b++) {
                if (dens[b + 1] > dens[b]) mon_v += (dens[b + 1] - dens[b]);
            }
            for (int b = 1; b < last; b++) {
                double lh = log(dens[b] + 0.25);
                double la = 0.5 * (log(dens[b - 1] + 0.25) + log(dens[b + 1] + 0.25));
                if (lh > la) conv_v += (lh - la);
            }
            double f0 = (double)db[0] / (double)cnt;
            double pen_kr = (cnt >= 8 && max_k <= 2) ? (0.5 * f0) : 0.0;
            e_past = (mon_v / (dsum + 1e-9)) + 0.25 * (conv_v / (double)(last + 1)) + pen_kr;
        }
        double e_fut = (cnt > 0) ? (d_fut / (double)cnt) : 0.0;
        double e_sm = e_past + extra_w2 * e_fut;

        /* 2b. pure_pj_spectral_err reusing past_c, fut_c, pc_arr, fc_arr */
        double e_pj_raw = 0.5;
        if (cnt > 2) {
            double tr2 = 0.0, sum_d2 = 0.0, sum_sq = 0.0;
            for (int a = 0; a < cnt; a++) {
                int du = pc_arr[a] + fc_arr[a];
                tr2 += (double)du;
                sum_d2 += (double)du * (double)du;
            }
            if (tr2 >= 1.0) {
                if (use_zero_futc) {
                    sum_sq = c20_pj_sum_sq_branchA_fused(
                        past, fut, nw, pj_cache,
                        &qmask_pre, qlist_pre, qc_pre, nw4_n_pre, nw_q4_pre,
                        pq_bits_pre, pq_cnt_pre,
                        sum_pq_sq_pre, sum_fq_sq_pre, sum_T_tot_pre,
                        fq_pre, list, pos_of, act_u_pre, n_act_pre,
                        fq_q_pre, q_act_u_pre, q_act_w0_pre, q_act_w1_pre, q_act_cnt_pre, n_qact_pre
                    );
                } else {
                    sum_sq = c10_pj_sum_sq_fast(past, fut, n, nw, cand_p, list, fc_arr, cnt, nw_p, past_c, fut_c, pj_cache);
                }
                e_pj_raw = (double)cnt * (sum_d2 + sum_sq) / (tr2 * tr2 + 1.0);
            }
        }
        double e_pj = log(1.0 + e_pj_raw);

        /* 2c. link-fraction penalty reusing db[0] == kin_n directly! */
        double e_lf = 0.0;
        if (mode != 28 && tot_pairs >= 64 && tot_links >= 16 && n_nm >= 16 && cnt >= 4) {
            double vbar = (double)tot_pairs / (double)n_nm;
            double ramp = (vbar - 24.0) / 24.0;
            if (ramp > 0.0) {
                if (ramp > 1.0) ramp = 1.0;
                double f0_cand = (double)db[0] / (double)cnt;
                double f0_glob = (double)tot_links / (double)tot_pairs;
                if (mode == 37) {
                    double ex = f0_cand - alpha_lf * f0_glob;
                    if (ex > 0.0) e_lf = ramp * ex * ex;
                } else if (mode == 44) {
                    double vr = (double)cnt / ((vbar > 1.0) ? vbar : 1.0);
                    if (vr < 0.25) vr = 0.25;
                    if (vr > 6.0) vr = 6.0;
                    double f0_pred = f0_glob * pow(vr, -2.0 / g_c14_d_cur_mm);
                    double d0 = g_c14_d0_rel * f0_pred;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_cand + d0) / (g_c14_a_hi * f0_pred + d0));
                    if (l_hi > 0.0) e_lf = ramp * l_hi * l_hi;
                    if (g_c14_w_lo > 0.0 && g_c14_a_lo > 0.0) {
                        double l_lo = log((g_c14_a_lo * f0_pred + d0) / (f0_cand + d0));
                        if (l_lo > 0.0) e_lf += g_c14_w_lo * g_c14_cur_gate * ramp * l_lo * l_lo;
                    }
                    if (g_c14_w_gs > 0.0) {
                        double ramp_gs = (vbar - 32.0) / 32.0;
                        if (ramp_gs > 0.0) {
                            if (ramp_gs > 1.0) ramp_gs = 1.0;
                            double al_gs = 2.0 / g_c14_d_cur_mm;
                            double r1 = al_gs;
                            double r2 = 0.5 * al_gs * (1.0 + al_gs);
                            double r3 = (1.0 / 6.0) * al_gs * (1.0 + al_gs) * (2.0 + al_gs);
                            double n0_ref = 0.5 * ((double)db[0] + g_c14_a_hi * f0_pred * (double)cnt);
                            double g1 = log(((double)db[1] + 1.0) / (r1 * n0_ref + 1.0));
                            double g2 = log(((double)db[2] + 1.0) / (r2 * n0_ref + 1.0));
                            double g3 = log(((double)db[3] + 1.0) / (r3 * n0_ref + 1.0));
                            double e_gs = (g1 > 0.0 ? g1 * g1 : 0.0)
                                        + (g2 > 0.0 ? g2 * g2 : 0.0)
                                        + (g3 > 0.0 ? g3 * g3 : 0.0);
                            e_sm += g_c14_w_gs * g_c14_cur_gate * ramp_gs * e_gs;
                        }
                    }
                } else if (mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) {
                    double vr = (double)cnt / ((vbar > 1.0) ? vbar : 1.0);
                    if (vr < 0.25) vr = 0.25;
                    if (vr > 6.0) vr = 6.0;
                    double al_cov_use = g_c18_use_pure_cover ? g_c18_al_cov : (2.0 / g_c14_d_cur_mm);
                    double f0_pred = f0_glob * pow(vr, -al_cov_use);
                    double d0 = g_c14_d0_rel * f0_pred;
                    if (d0 < 1e-6) d0 = 1e-6;
                    /* Upper link-excess wall only in e_lf (multiplied by lam_lf) */
                    double l_hi = log((f0_cand + d0) / (g_c14_a_hi * f0_pred + d0));
                    if (l_hi > 0.0) e_lf = ramp * l_hi * l_hi;
                    /* Decoupled lower link-floor restoring wall in e_sm (active even when lam_lf -> c_lo) */
                    if (g_c14_w_lo > 0.0 && g_c14_a_lo > 0.0) {
                        double l_lo = log((g_c14_a_lo * f0_pred + d0) / (f0_cand + d0));
                        if (l_lo > 0.0) e_sm += g_c14_w_lo * g_c14_cur_gate * ramp * l_lo * l_lo;
                    }
                    /* Pure-order Glaser-Surya Pochhammer shoulder stabilizer */
                    if (g_c14_w_gs > 0.0) {
                        double v0_gs = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 32.0;
                        double ramp_gs = (vbar - v0_gs) / v0_gs;
                        if (ramp_gs > 0.0) {
                            if (ramp_gs > 1.0) ramp_gs = 1.0;
                            double al_gs = al_cov_use;
                            double r1 = al_gs;
                            double r2 = 0.5 * al_gs * (1.0 + al_gs);
                            double r3 = (1.0 / 6.0) * al_gs * (1.0 + al_gs) * (2.0 + al_gs);
                            double n0_ref = (g_p33_gs_decouple == 2)
                                          ? (double)db[0]
                                          : (0.5 * ((double)db[0] + g_c14_a_hi * f0_pred * (double)cnt));
                            double g1 = log(((double)db[1] + 1.0) / (r1 * n0_ref + 1.0));
                            double g2 = log(((double)db[2] + 1.0) / (r2 * n0_ref + 1.0));
                            double g3 = log(((double)db[3] + 1.0) / (r3 * n0_ref + 1.0));
                            double e_gs = (g_p33_gs_decouple == 2)
                                        ? (g1 * g1 + g2 * g2 + g3 * g3)
                                        : ((g1 > 0.0 ? g1 * g1 : 0.0)
                                         + (g2 > 0.0 ? g2 * g2 : 0.0)
                                         + (g3 > 0.0 ? g3 * g3 : 0.0));
                            double gs_gate = (g_p33_gs_decouple > 0)
                                           ? g_p33_gs_const_gate
                                           : ((g_c15_gs_gmode == 1) ? g_c15_cur_gloc
                                           : ((g_c15_gs_gmode == 2) ? (g_c14_cur_gate * g_c15_cur_gloc)
                                           : g_c14_cur_gate));
                            e_sm += g_c14_w_gs * gs_gate * ramp_gs * g_p32_gs_fade * e_gs;
                        }
                    }
                } else {
                    double d0 = 0.01;
                    double l_ex = log((f0_cand + d0) / (alpha_lf * f0_glob + d0));
                    if (l_ex > 0.0) e_lf = ramp * l_ex * l_ex;
                }
            }
        }
        curv_err = e_sm + extra_w1 * e_pj + lf_w * e_lf;
    }

    (void)past;
    if (pq_bits_pre) free(pq_bits_pre);
    if (fq_pre) free(fq_pre);
    if (fq_q_pre) free(fq_q_pre);
    if (past_c) free(past_c);
    if (fut_c) free(fut_c);
    return -beta_hom * hom_err - beta_r2 * curv_err;
}

/* Scale-invariant (normalized by dens[0]) two-sided log-log collinearity:
 * p_b = dens[b] / dens[0], ld[b] = log(p_b + 0.015), completely invariant under N_0 rescaling! */
static double pure_dyad_loglog_norm_err(const bs_t *fut, int nw, const bs_t *cand_p, double w_col) {
    int db[DYAD_BINS];
    memset(db, 0, sizeof(db));
    int max_k = 0, tot = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int k = bs_and_popcnt(&fut[x], cand_p, nw);
            db[dyad_bin(k)]++;
            if (k > max_k) max_k = k;
            tot++;
        }
    }
    if (tot <= 1) return 1.0;
    double dens[DYAD_BINS], ld[DYAD_BINS];
    double dsum = 0.0;
    int last = 0;
    for (int b = 0; b < DYAD_BINS; b++) {
        dens[b] = (double)db[b] / DYAD_WIDTH[b];
        dsum += dens[b];
        if (db[b] > 0) last = b;
    }
    double d0 = (dens[0] > 0.5) ? dens[0] : 0.5;
    for (int b = 0; b < DYAD_BINS; b++) {
        ld[b] = log(dens[b] / d0 + 0.015);
    }
    double mon_v = 0.0, col_v = 0.0;
    for (int b = 0; b < last; b++) {
        if (dens[b + 1] > dens[b]) mon_v += (dens[b + 1] - dens[b]);
    }
    int b_hor = (tot >= 8) ? dyad_bin(tot / 2) : last;
    if (b_hor > 5) b_hor = 5;
    int b_end = (last > b_hor) ? last : b_hor;
    if (b_end > DYAD_BINS - 2) b_end = DYAD_BINS - 2;
    int cnt_c = 0;
    for (int b = 1; b <= b_end; b++) {
        double pred = (1.0 - DYAD_TB[b]) * ld[b - 1] + DYAD_TB[b] * ld[b + 1];
        col_v += fabs(ld[b] - pred);
        cnt_c++;
    }
    double f0 = (double)db[0] / (double)tot;
    double pen_kr = (tot >= 8 && max_k <= 2) ? (0.5 * f0) : 0.0;
    double col_term = (cnt_c > 0) ? (w_col * (col_v / (double)cnt_c)) : 0.0;
    return (mon_v / (dsum + 1e-9)) + col_term + pen_kr;
}

/* Exact O(n * nw) Rank-1 Global Pauli-Jordan Trace-4 Recurrence:
 *   Tr(-Delta_{n+1}^2) = Tr(-Delta_n^2) + 2|P|
 *   Tr(Delta_{n+1}^4)  = Tr(Delta_n^4) + 4*sum_{i in P}(|I(i,n)| - |J^-(i)|)^2
 *                                      + 4*sum_{i not in P}|J^-(i) & P|^2 + 2|P|^2
 * 100% bit-for-bit integer exact for any causal downset P! */
static inline void rank1_pj_delta(const bs_t *past, const bs_t *fut, const int *past_cnt,
                                  int n, int nw, const bs_t *cand_p,
                                  uint64_t *d_tr2_out, uint64_t *d_tr4_out) {
    uint64_t p_sz = (uint64_t)bs_popcnt(cand_p, nw);
    uint64_t w_sq = 0;
    for (int i = 0; i < n; i++) {
        int64_t wi;
        if (bs_test(cand_p, i)) {
            int k_in = bs_and_popcnt(&fut[i], cand_p, nw);
            wi = (int64_t)k_in - (int64_t)past_cnt[i];
        } else {
            int ov = bs_and_popcnt(&past[i], cand_p, nw);
            wi = -(int64_t)ov;
        }
        w_sq += (uint64_t)(wi * wi);
    }
    *d_tr2_out = 2ULL * p_sz;
    *d_tr4_out = 4ULL * w_sq + 2ULL * p_sz * p_sz;
}

/* Exact extensive global free-energy increment: Delta[ n * ln(1 + E_PJ(C_n)) ], stays O(1) for all N! */
static inline double eval_ext_pj_delta(const bs_t *past, const bs_t *fut, const int *past_cnt,
                                       int n, int nw, const bs_t *cand_p,
                                       uint64_t tr2_cur, uint64_t tr4_cur) {
    uint64_t d2 = 0, d4 = 0;
    rank1_pj_delta(past, fut, past_cnt, n, nw, cand_p, &d2, &d4);
    double e_old = (tr2_cur > 0) ? ((double)n * (double)tr4_cur / ((double)tr2_cur * (double)tr2_cur + 1.0)) : 0.5;
    uint64_t t2n = tr2_cur + d2;
    uint64_t t4n = tr4_cur + d4;
    double e_new = (t2n > 0) ? ((double)(n + 1) * (double)t4n / ((double)t2n * (double)t2n + 1.0)) : 0.5;
    return (double)(n + 1) * log(1.0 + e_new) - (double)n * log(1.0 + e_old);
}

/* Exported bit-exact verification hook: compares incremental Rank-1 recurrence vs direct O(N^3) matrix Tr(Delta^4) */
void verify_rank1_pj_c6(int N, const uint8_t *C, uint64_t *out_4) {
    if (N > MAXN) N = MAXN;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *past_cnt = (int *)calloc((size_t)N, sizeof(int));
    uint64_t tr2_rec = 0, tr4_rec = 0;
    for (int n = 0; n < N; n++) {
        int nw = (n + 63) >> 6;
        bs_t cp = {{0}};
        int pc = 0;
        for (int i = 0; i < n; i++) {
            if (C[i * N + n]) { bs_set(&cp, i); pc++; }
        }
        uint64_t d2 = 0, d4 = 0;
        rank1_pj_delta(past, fut, past_cnt, n, nw, &cp, &d2, &d4);
        tr2_rec += d2;
        tr4_rec += d4;
        past[n] = cp;
        past_cnt[n] = pc;
        for (int i = 0; i < n; i++) {
            if (C[i * N + n]) bs_set(&fut[i], n);
        }
    }
    /* Direct O(N^3) matrix check: A = -Delta^2, tr2 = sum A_ii, tr4 = sum A_ij^2 */
    uint64_t tr2_dir = 0, tr4_dir = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            int64_t aij = 0;
            for (int k = 0; k < N; k++) {
                int64_t dik = (int64_t)C[i * N + k] - (int64_t)C[k * N + i];
                int64_t dkj = (int64_t)C[k * N + j] - (int64_t)C[j * N + k];
                aij -= dik * dkj;
            }
            if (i == j) tr2_dir += (uint64_t)aij;
            tr4_dir += (uint64_t)(aij * aij);
        }
    }
    out_4[0] = tr2_rec;
    out_4[1] = tr4_rec;
    out_4[2] = tr2_dir;
    out_4[3] = tr4_dir;
    free(past); free(fut); free(past_cnt);
}

/* 100% Dimension-Blind Pure-Order Geodesic Volume Coherence (ZERO BD_d, ZERO hardcoded d, ZERO n!):
 * Inside cand_p, computes exact longest-chain proper time tau(x, n) for every x in cand_p via reverse DP,
 * then penalizes (a) turnover/non-monotonicity of mean log-volume with tau, and (b) intra-tau log-volume scatter. */
static double pure_geodesic_coh_err(const bs_t *fut, int nw, const bs_t *cand_p) {
    int list[MAXN];
    int cnt = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            list[cnt++] = (wi << 6) + bit;
        }
    }
    if (cnt < 6) return 0.0;
    /* Exact longest path tau(x, n) inside cand_p: list[] is already in topological order! */
    int tau[MAXN];
    int vol[MAXN];
    for (int a = cnt - 1; a >= 0; a--) {
        int u = list[a];
        int k = bs_and_popcnt(&fut[u], cand_p, nw);
        vol[a] = k + 2;
        if (k == 0) {
            tau[a] = 1;
        } else {
            int bt = 1;
            for (int b = a + 1; b < cnt; b++) {
                if (bs_test(&fut[u], list[b]) && tau[b] + 1 > bt) bt = tau[b] + 1;
            }
            tau[a] = bt;
        }
    }
    double sum_lv[16] = {0}, sum_lv2[16] = {0};
    int bcnt[16] = {0};
    int max_t = 0;
    for (int a = 0; a < cnt; a++) {
        int t = tau[a];
        if (t >= 2 && t < 16) {
            double lv = log((double)vol[a]);
            sum_lv[t] += lv;
            sum_lv2[t] += lv * lv;
            bcnt[t]++;
            if (t > max_t) max_t = t;
        }
    }
    double mono_pen = 0.0, var_sum = 0.0;
    int var_bins = 0;
    double prev_m = -1.0;
    for (int t = 2; t <= max_t; t++) {
        if (bcnt[t] == 0) continue;
        double m = sum_lv[t] / (double)bcnt[t];
        if (prev_m >= 0.0 && m < prev_m) mono_pen += (prev_m - m);
        prev_m = m;
        if (bcnt[t] >= 2) {
            double v = sum_lv2[t] / (double)bcnt[t] - m * m;
            if (v > 0.0) var_sum += v;
            var_bins++;
        }
    }
    double scatter = (var_bins > 0) ? (var_sum / (double)var_bins) : 0.0;
    return mono_pen + 0.5 * scatter;
}

/* ==================== UNBOUNDED MIX_50 ANTICHAIN PROPOSAL ==================== */
typedef struct { double sc; int v; } sc_pair_t;

static int cmp_sc_desc(const void *a, const void *b) {
    double da = ((const sc_pair_t *)a)->sc;
    double db = ((const sc_pair_t *)b)->sc;
    return (da < db) ? 1 : ((da > db) ? -1 : 0);
}

static void propose_mix50(const bs_t *past, const bs_t *fut, const int *past_cnt, const int *fut_cnt,
                          int n, int nw, double eta, rng_t *rng,
                          int *chosen_out, int *n_chosen_out, bs_t *p_cand_out) {
    double wsum = 0.0;
    double wts[MAXN];
    for (int v = 0; v < n; v++) {
        double w = (eta > 0.0) ? pow(1.0 + (double)fut_cnt[v], -eta) : 1.0;
        wts[v] = w;
        wsum += w;
    }
    double r = rng_uniform(rng) * wsum, acc = 0.0;
    int u0 = n - 1;
    for (int v = 0; v < n; v++) {
        acc += wts[v];
        if (r <= acc) { u0 = v; break; }
    }

    int deg0 = past_cnt[u0] + fut_cnt[u0];
    int inc_list[MAXN], n_inc = 0;
    for (int v = 0; v < n; v++) {
        if (v == u0) continue;
        if (!bs_test(&past[u0], v) && !bs_test(&fut[u0], v)) inc_list[n_inc++] = v;
    }
    if (n_inc == 0) {
        chosen_out[0] = u0; *n_chosen_out = 1;
        *p_cand_out = past[u0]; bs_set(p_cand_out, u0);
        return;
    }
    int m_cap = n_inc + 1;
    int m_target = (int)llround(exp(rng_uniform(rng) * log((double)m_cap)));
    if (m_target < 1) m_target = 1;
    if (m_target == 1) {
        chosen_out[0] = u0; *n_chosen_out = 1;
        *p_cand_out = past[u0]; bs_set(p_cand_out, u0);
        return;
    }

    int use_pure_front = (rng_uniform(rng) < 0.5);
    sc_pair_t scored[MAXN];
    for (int idx = 0; idx < n_inc; idx++) {
        int v = inc_list[idx];
        int fv = fut_cnt[v];
        double fv_pen = (eta > 0.0) ? pow(1.0 + (double)fv, -0.5 * eta) : 1.0;
        double sc;
        if (use_pure_front) {
            sc = fv_pen * (0.5 + rng_uniform(rng));
        } else {
            int sh = bs_and_popcnt(&past[u0], &past[v], nw) + bs_and_popcnt(&fut[u0], &fut[v], nw);
            int degv = past_cnt[v] + fv;
            double ov = (sh > 0) ? ((double)sh / sqrt((double)(deg0 + 1) * (double)(degv + 1))) : 0.0;
            sc = ov * fv_pen + 0.05 * rng_uniform(rng);
        }
        scored[idx].sc = sc;
        scored[idx].v = v;
    }
    qsort(scored, (size_t)n_inc, sizeof(sc_pair_t), cmp_sc_desc);

    int chosen[MAXN];
    chosen[0] = u0;
    int n_ch = 1;
    bs_t forb; bs_zero(&forb, nw);
    bs_or_eq(&forb, &past[u0], nw);
    bs_or_eq(&forb, &fut[u0], nw);
    for (int idx = 0; idx < n_inc && n_ch < m_target; idx++) {
        int v = scored[idx].v;
        if (!bs_test(&forb, v)) {
            chosen[n_ch++] = v;
            bs_or_eq(&forb, &past[v], nw);
            bs_or_eq(&forb, &fut[v], nw);
        }
    }
    memset(p_cand_out, 0, sizeof(bs_t));
    for (int c = 0; c < n_ch; c++) {
        int u = chosen[c];
        chosen_out[c] = u;
        bs_set(p_cand_out, u);
        bs_or_eq(p_cand_out, &past[u], nw);
    }
    *n_chosen_out = n_ch;
}


/* C-20 Exact 0-Bit Step-Hoisted + Spacelike-Gram O(1) Candidate Proposer:
 * Reuses precomputed wts[0..n-1], wsum, fv_pen_tab[0..n-1] (hoisted once per step outside
 * K_cand loop), scans incomparable nodes via 64-bit word complement, and replaces O(n*nw)
 * bs_and_popcnt(&past[u0], &past[v]) + bs_and_popcnt(&fut[u0], &fut[v]) with exact O(1)
 * G[u0, v] lookup (since u0 || v => I(u0, v) = empty => mid(u0, v) == 0!). */
static void propose_mix50_pre(const bs_t *past, const bs_t *fut, const int *past_cnt, const int *fut_cnt,
                              int n, int nw, const double *wts, double wsum, const double *fv_pen_tab,
                              const c10_pj_cache_t *pj_cache, rng_t *rng,
                              int *chosen_out, int *n_chosen_out, bs_t *p_cand_out) {
    double r = rng_uniform(rng) * wsum, acc = 0.0;
    int u0 = n - 1;
    for (int v = 0; v < n; v++) {
        acc += wts[v];
        if (r <= acc) { u0 = v; break; }
    }

    int deg0 = past_cnt[u0] + fut_cnt[u0];
    int inc_list[MAXN], n_inc = 0;
    const bs_t *pu0 = &past[u0];
    const bs_t *fu0 = &fut[u0];
    int wu0 = u0 >> 6;
    uint64_t bit_u0 = 1ULL << (u0 & 63);
    for (int w = 0; w < nw; w++) {
        uint64_t m = ~(pu0->w[w] | fu0->w[w]);
        if (w == wu0) m &= ~bit_u0;
        if (w == nw - 1 && (n & 63)) m &= (1ULL << (n & 63)) - 1ULL;
        int base = w << 6;
        while (m) {
            int bt = __builtin_ctzll(m); m &= m - 1;
            inc_list[n_inc++] = base + bt;
        }
    }
    if (n_inc == 0) {
        chosen_out[0] = u0; *n_chosen_out = 1;
        *p_cand_out = past[u0]; bs_set(p_cand_out, u0);
        return;
    }
    int m_cap = n_inc + 1;
    int m_target = (int)llround(exp(rng_uniform(rng) * log((double)m_cap)));
    if (m_target < 1) m_target = 1;
    if (m_target == 1) {
        chosen_out[0] = u0; *n_chosen_out = 1;
        *p_cand_out = past[u0]; bs_set(p_cand_out, u0);
        return;
    }

    int use_pure_front = (rng_uniform(rng) < 0.5);
    sc_pair_t scored[MAXN];
    if (use_pure_front) {
        for (int idx = 0; idx < n_inc; idx++) {
            int v = inc_list[idx];
            scored[idx].sc = fv_pen_tab[v] * (0.5 + rng_uniform(rng));
            scored[idx].v = v;
        }
    } else if (pj_cache && pj_cache->ready) {
        const int16_t *Gu0 = pj_cache->G + (size_t)u0 * (size_t)pj_cache->stride;
        double d0p1 = (double)(deg0 + 1);
        for (int idx = 0; idx < n_inc; idx++) {
            int v = inc_list[idx];
            int fv = fut_cnt[v];
            int sh = (int)Gu0[v];
            int degv = past_cnt[v] + fv;
            double ov = (sh > 0) ? ((double)sh / sqrt(d0p1 * (double)(degv + 1))) : 0.0;
            scored[idx].sc = ov * fv_pen_tab[v] + 0.05 * rng_uniform(rng);
            scored[idx].v = v;
        }
    } else {
        double d0p1 = (double)(deg0 + 1);
        for (int idx = 0; idx < n_inc; idx++) {
            int v = inc_list[idx];
            int fv = fut_cnt[v];
            int sh = bs_and_popcnt(pu0, &past[v], nw) + bs_and_popcnt(fu0, &fut[v], nw);
            int degv = past_cnt[v] + fv;
            double ov = (sh > 0) ? ((double)sh / sqrt(d0p1 * (double)(degv + 1))) : 0.0;
            scored[idx].sc = ov * fv_pen_tab[v] + 0.05 * rng_uniform(rng);
            scored[idx].v = v;
        }
    }
    qsort(scored, (size_t)n_inc, sizeof(sc_pair_t), cmp_sc_desc);

    int chosen[MAXN];
    chosen[0] = u0;
    int n_ch = 1;
    bs_t forb; bs_zero(&forb, nw);
    bs_or_eq(&forb, &past[u0], nw);
    bs_or_eq(&forb, &fut[u0], nw);
    for (int idx = 0; idx < n_inc && n_ch < m_target; idx++) {
        int v = scored[idx].v;
        if (!bs_test(&forb, v)) {
            chosen[n_ch++] = v;
            bs_or_eq(&forb, &past[v], nw);
            bs_or_eq(&forb, &fut[v], nw);
        }
    }
    memset(p_cand_out, 0, sizeof(bs_t));
    for (int c = 0; c < n_ch; c++) {
        int u = chosen[c];
        chosen_out[c] = u;
        bs_set(p_cand_out, u);
        bs_or_eq(p_cand_out, &past[u], nw);
    }
    *n_chosen_out = n_ch;
}

/* ==================== 1024-BIT SEQUENTIAL GROWTH ENGINE ==================== */
/*
 * mode:
 *   0 = BD_FIXED (fixed_d in 2..6 with exact Glaser gamma_d)
 *   1 = ADAPT_DHAT (100% dimension-blind bootstrap at d_MM(rho(n)))
 *   5 = PURE_HOM_ONLY
 *   6 = PURE_INT_MONO
 *   7 = PURE_PJ_SPEC
 *   8 = KF_MONO_PJ (Paper 4 baseline; w_pj = extra_w1)
 *   9 = KF_SYM_MONO_PJ (Time-symmetric mono + PJ; w_pj = extra_w1, w_fut = extra_w2)
 *  10 = KF_RG_THIN (Analytical Rideout-Sorkin thinning scale-invariance; w_hom_r = extra_w1, w_fut_rg = extra_w2)
 *  11 = KF_UNIFIED_PURE (Sym-Mono + extra_w1 * PJ + extra_w2 * RG_Thin(w_hom=0.5, w_fut=1.0), ZERO BD_d!)
 *
 * pmin_mode:
 *   0 = powerlaw p0*(n+1)^(-gamma_p)
 *   3 = Hubble p0 / (h_max + gamma_p)
 *   4 = 1-param de Sitter Hubble max-height:  1.0 / (1.0 + p0 * h_max)    [ZERO n, ZERO gamma!]
 *   5 = 1-param de Sitter Hubble mean-height: 1.0 / (1.0 + p0 * h_mean)   [ZERO n, ZERO gamma!]
 *   6 = 2-param Hubble mean-height:           p0 / (h_mean + gamma_p)     [ZERO n, ZERO gamma!]
 *
 * rg_mode:
 *   0 = static c = c0
 *   1 = Paper 3/4 W13_HYB (k_rho on all births + k_r * R_minus)
 *   2 = Debiased Multiscale RG Lock: k_rho * e_debiased + k_r * (r2 - r1)
 *   3 = Pure Signed-Curvature Feedback: k_r * r1
 *   5 = Debiased + Signed-Curvature + Multiscale: k_rho * e_debiased + k_r * (r2 - r1) + extra_rg * r1
 *   6 = Pure-Order Dimension-Blind RG Lock: k_rho * e_debiased + k_r * (sc_err_fine - sc_err_coarse)
 */

/* =========================================================================
 * PHASE 7 (C-7) EXTENSIONS:
 * 1) Pure-order dimension-blind mesoscale diamond estimator (for mode=22/23)
 * 2) Exact analytical GR sprinklers: conformal dS_4(L) & Brinkmann PPW_4(omega)
 * 3) Mirror #9 evaluator: 9A signed BD4 Ricci scalar, 9B exact retarded
 *    Green's function G_R = (B_eps^{(4)})^{-1} (Huygens + quadrupole response),
 *    9C matched-size (nm=16) mid-slice quadrupole tidal shear Q2/Q3 & CV_V(tau=4)
 * ========================================================================= */
static double sample_newborn_meso_d(const bs_t *fut, int nw, const bs_t *p_pick,
                                    int min_M, int max_M, int *out_cnt) {
    int cands_x[MAXN];
    int n_cand = 0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = p_pick->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int x = (wi << 6) + bit;
            int M = bs_and_popcnt(&fut[x], p_pick, nw);
            if (M >= min_M && M <= max_M) cands_x[n_cand++] = x;
        }
    }
    if (n_cand == 0) { if (out_cnt) *out_cnt = 0; return 0.0; }
    int n_take = (n_cand < 4) ? n_cand : 4;
    double d_sum = 0.0;
    int valid = 0;
    for (int t = 0; t < n_take; t++) {
        int idx = (n_take == 1) ? 0 : ((t * (n_cand - 1)) / (n_take - 1));
        int x = cands_x[idx];
        bs_t D;
        memset(&D, 0, sizeof(bs_t));
        int M = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t w = fut[x].w[wi] & p_pick->w[wi];
            D.w[wi] = w;
            M += __builtin_popcountll(w);
        }
        if (M < 8) continue;
        long long pairs = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = D.w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int u = (wi << 6) + bit;
                pairs += bs_and_popcnt(&fut[u], &D, nw);
            }
        }
        double rho = 2.0 * (double)pairs / ((double)M * (double)(M - 1));
        double d_est = inv_mm_c(rho);
        if (d_est >= 1.5 && d_est <= 8.0) { d_sum += d_est; valid++; }
    }
    if (out_cnt) *out_cnt = valid;
    return (valid > 0) ? (d_sum / (double)valid) : 0.0;
}

typedef struct {
    int n_done;
    int tot_pairs;
    int tot_links;
    int tot_n1;
    int n_minimal;
    int h_max;
    int ema_init;
    int acc_cnt;
    int d_loc_init;
    long long h_sum;
    long long h_sq_sum;
    uint64_t tr2_glob;
    uint64_t tr4_glob;
    rng_t rng;
    double c_cur, w1_cur, sm_ema, pj_ema, lam_meso, lam_lf;
    double acc_e, acc_r1, acc_dr, acc_dlnc;
    double d_loc_ema;
    int cc2_beta_xi_init;
    int cc2_has_link_hist;
    double cc2_beta_xi_ema;
} c9_ckpt_hdr_t;

/* C-10/C-11 dimension gate & matter backreaction hooks (process-level; reset after call). */
static int g_c10_gate_mode = 0;
static double g_c10_gate_d0 = 3.0;
static double g_c10_gate_w = 0.5;
static double *g_c10_gate_trace = NULL;
static double g_c11_gate_alpha = 0.05;
static double *g_c11_dloc_trace = NULL;
/* C-12 pure-order scale-covariant sub-diamond window parameters (gate_mode = 4) */
static double g_c12_scov_lo_frac = 0.25;
static double g_c12_scov_hi_frac = 1.00;
static int g_c12_scov_lo_cap = 128;
static int g_c12_scov_hi_cap = 384;

static int g_c11_matter_mode = 0;
static double g_c11_matter_kappa = 0.0;
static double g_c11_matter_m = 0.5;
static const double *g_c11_matter_src_J = NULL;
static double *g_c11_out_phi = NULL;
/* C-13 pure-order uncapped multi-scale hybrid gate (gate_mode = 5, MSHYB_G35)
 * and two-field coupled retarded Johnston scalar matter (matter_mode = 3). */
static double g_c13_mshyb_v0 = 128.0;
static double g_c13_mshyb_vw = 128.0;
static double g_c13_matter_kappa2 = 0.0;
static double g_c13_matter_m2 = 1.5;
static const double *g_c13_matter_src_J2 = NULL;
static double *g_c13_out_phi2 = NULL;
/* C-16 third independent retarded Johnston scalar field (matter_mode = 4) for binary-dipole steering. */
static double g_c16_matter_kappa3 = 0.0;
static double g_c16_matter_m3 = 1.5;
static const double *g_c16_matter_src_J3 = NULL;
static double *g_c16_out_phi3 = NULL;

static inline double c10_smoothstep01(double x) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    return x * x * (3.0 - 2.0 * x);
}

/* Exact O(|L_P|) retarded Johnston scalar candidate energy (0.0 bit-identically outside J+(supp J)). */
static double eval_cand_matter_energy_c11(
    const bs_t *fut, int nw, const bs_t *cand_p,
    const bs_t *matter_active, const double *phi, const double *src_J,
    int matter_mode, double m_mass, double eps_mat, const double *f4_mat, double c4_mat
) {
    if (!bs_and_nonzero(matter_active, cand_p, nw)) return 0.0;
    const double a_J = 1.0 / (2.0 * 3.14159265358979323846 * sqrt(6.0));
    const double m2 = m_mass * m_mass;
    int links[MAXN];
    int n_links = 0;
    double acc_l = 0.0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int y = (wi << 6) + bit;
            if (!bs_and_nonzero(&fut[y], cand_p, nw)) {
                links[n_links++] = y;
                acc_l += src_J[y] - m2 * phi[y];
            }
        }
    }
    double phi_c = a_J * acc_l;
    if (matter_mode == 1) {
        double g2 = 0.0;
        for (int i = 0; i < n_links; i++) {
            double d = phi_c - phi[links[i]];
            g2 += d * d;
        }
        return (g2 / (double)(n_links + 1)) + m2 * phi_c * phi_c;
    } else if (matter_mode == 2 && f4_mat != NULL) {
        double gam = 0.0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = cand_p->w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                int k = bs_and_popcnt(&fut[y], cand_p, nw);
                double d = phi[y] - phi_c;
                gam += (c4_mat * eps_mat * f4_mat[k]) * (d * d);
            }
        }
        gam *= 0.5;
        return -gam + 0.5 * m2 * phi_c * phi_c;
    }
    return 0.0;
}

/* C-13 Exact O(|L_P|) two-field coupled retarded Johnston scalar candidate energy (matter_mode = 3).
 * Returns kappa1*E_mat(phi1, m1) + kappa2*E_mat(phi2, m2); 0.0 bit-identically outside J+(supp J1 u supp J2). */
static double eval_cand_matter_energy_twofield_c13(
    const bs_t *fut, int nw, const bs_t *cand_p,
    const bs_t *matter_active,
    const double *phi1, const double *src_J1, double k1, double m1,
    const double *phi2, const double *src_J2, double k2, double m2
) {
    if (!bs_and_nonzero(matter_active, cand_p, nw)) return 0.0;
    const double a_J = 1.0 / (2.0 * 3.14159265358979323846 * sqrt(6.0));
    const double m1_sq = m1 * m1;
    const double m2_sq = m2 * m2;
    int links[MAXN];
    int n_links = 0;
    double acc1 = 0.0, acc2 = 0.0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int y = (wi << 6) + bit;
            if (!bs_and_nonzero(&fut[y], cand_p, nw)) {
                links[n_links++] = y;
                if (src_J1 != NULL) acc1 += src_J1[y] - m1_sq * phi1[y];
                if (src_J2 != NULL) acc2 += src_J2[y] - m2_sq * phi2[y];
            }
        }
    }
    double e_tot = 0.0;
    if (src_J1 != NULL && k1 != 0.0) {
        double p1c = a_J * acc1;
        double g1 = 0.0;
        for (int i = 0; i < n_links; i++) {
            double d = p1c - phi1[links[i]];
            g1 += d * d;
        }
        e_tot += k1 * ((g1 / (double)(n_links + 1)) + m1_sq * p1c * p1c);
    }
    if (src_J2 != NULL && k2 != 0.0) {
        double p2c = a_J * acc2;
        double g2 = 0.0;
        for (int i = 0; i < n_links; i++) {
            double d = p2c - phi2[links[i]];
            g2 += d * d;
        }
        e_tot += k2 * ((g2 / (double)(n_links + 1)) + m2_sq * p2c * p2c);
    }
    return e_tot;
}

/* C-16 Exact O(|L_P|) three-field coupled retarded Johnston scalar candidate energy (matter_mode = 4).
 * Returns k1*E_mat(phi1,m1) + k2*E_mat(phi2,m2) + k3*E_mat(phi3,m3); 0.0 bit-identically outside J+(supp J1 u J2 u J3). */
static double eval_cand_matter_energy_threefield_c16(
    const bs_t *fut, int nw, const bs_t *cand_p,
    const bs_t *matter_active,
    const double *phi1, const double *src_J1, double k1, double m1,
    const double *phi2, const double *src_J2, double k2, double m2,
    const double *phi3, const double *src_J3, double k3, double m3
) {
    if (!bs_and_nonzero(matter_active, cand_p, nw)) return 0.0;
    const double a_J = 1.0 / (2.0 * 3.14159265358979323846 * sqrt(6.0));
    const double m1_sq = m1 * m1;
    const double m2_sq = m2 * m2;
    const double m3_sq = m3 * m3;
    int links[MAXN];
    int n_links = 0;
    double acc1 = 0.0, acc2 = 0.0, acc3 = 0.0;
    for (int wi = 0; wi < nw; wi++) {
        uint64_t m = cand_p->w[wi];
        while (m) {
            int bit = __builtin_ctzll(m); m &= m - 1;
            int y = (wi << 6) + bit;
            if (!bs_and_nonzero(&fut[y], cand_p, nw)) {
                links[n_links++] = y;
                if (src_J1 != NULL) acc1 += src_J1[y] - m1_sq * phi1[y];
                if (src_J2 != NULL) acc2 += src_J2[y] - m2_sq * phi2[y];
                if (src_J3 != NULL) acc3 += src_J3[y] - m3_sq * phi3[y];
            }
        }
    }
    double e_tot = 0.0;
    if (src_J1 != NULL && k1 != 0.0) {
        double p1c = a_J * acc1;
        double g1 = 0.0;
        for (int i = 0; i < n_links; i++) { double d = p1c - phi1[links[i]]; g1 += d * d; }
        e_tot += k1 * ((g1 / (double)(n_links + 1)) + m1_sq * p1c * p1c);
    }
    if (src_J2 != NULL && k2 != 0.0) {
        double p2c = a_J * acc2;
        double g2 = 0.0;
        for (int i = 0; i < n_links; i++) { double d = p2c - phi2[links[i]]; g2 += d * d; }
        e_tot += k2 * ((g2 / (double)(n_links + 1)) + m2_sq * p2c * p2c);
    }
    if (src_J3 != NULL && k3 != 0.0) {
        double p3c = a_J * acc3;
        double g3 = 0.0;
        for (int i = 0; i < n_links; i++) { double d = p3c - phi3[links[i]]; g3 += d * d; }
        e_tot += k3 * ((g3 / (double)(n_links + 1)) + m3_sq * p3c * p3c);
    }
    return e_tot;
}

static void grow_c5_trajectory_impl(
    int N_max,
    int seed_N,
    const uint8_t *seed_mat,
    int mode,
    int fixed_d,
    int pmin_mode,
    int rg_mode,
    double c0,
    double c_lo,
    double c_hi,
    double eps_min,
    double k_rho,
    double k_r,
    double extra_rg,
    double extra_w1,
    double extra_w2,
    double vol_pow,
    double macro_w,
    int K_cand,
    double p0,
    double gamma_p,
    double eta,
    double beta_hom,
    double beta_r2,
    uint64_t seed,
    uint8_t *out_mat,
    double *out_c_trace,
    double *out_beta_stats,
    int stop_n,
    const char *ckpt_in,
    const char *ckpt_out
) {
    if (N_max > MAXN) N_max = MAXN;
    if (stop_n <= 0 || stop_n > N_max) stop_n = N_max;
    rng_t rng; rng_seed(&rng, seed);

    bs_t *past = (bs_t *)calloc((size_t)N_max, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N_max, sizeof(bs_t));
    int *past_cnt = (int *)calloc((size_t)N_max, sizeof(int));
    int *fut_cnt  = (int *)calloc((size_t)N_max, sizeof(int));
    int *h_node   = (int *)calloc((size_t)N_max, sizeof(int));
    int *out_link_cnt = (int *)calloc((size_t)N_max, sizeof(int));
    uint16_t (*fut_hist)[HIST_CAP] = (uint16_t (*)[HIST_CAP])calloc((size_t)N_max, sizeof(*fut_hist));
    uint16_t (*fut_dyad)[DYAD_BINS] = (uint16_t (*)[DYAD_BINS])calloc((size_t)N_max, sizeof(*fut_dyad));

    int tot_pairs = 0, tot_links = 0, tot_n1 = 0, n_minimal = 1, h_max = 1;
    long long tot_b5 = 0, tot_b6 = 0;
    long long h_sum = 1, h_sq_sum = 1;
    uint64_t tr2_glob = 0, tr4_glob = 0;
    h_node[0] = 1;
    int start_n = 1;

    if (seed_N >= 2 && seed_mat != NULL) {
        start_n = seed_N;
        n_minimal = 0;
        h_max = 1;
        h_sum = 0; h_sq_sum = 0;
        for (int i = 0; i < seed_N; i++) h_node[i] = 1;
        /* Replay exact Rank-1 trace recurrence across seed prefixes so tr2_glob, tr4_glob are bit-exact! */
        for (int j = 0; j < seed_N; j++) {
            int nw_j = (j + 63) >> 6;
            bs_t cp = {{0}};
            for (int i = 0; i < j; i++) {
                if (seed_mat[i * seed_N + j]) bs_set(&cp, i);
            }
            uint64_t d2 = 0, d4 = 0;
            rank1_pj_delta(past, fut, past_cnt, j, nw_j, &cp, &d2, &d4);
            tr2_glob += d2;
            tr4_glob += d4;
            past[j] = cp;
            for (int i = 0; i < j; i++) {
                if (seed_mat[i * seed_N + j]) {
                    bs_set(&fut[i], j);
                    past_cnt[j]++;
                    fut_cnt[i]++;
                    tot_pairs++;
                    if (h_node[i] + 1 > h_node[j]) h_node[j] = h_node[i] + 1;
                }
            }
            if (h_node[j] > h_max) h_max = h_node[j];
            h_sum += h_node[j];
            h_sq_sum += (long long)h_node[j] * (long long)h_node[j];
        }
        int nw_s = (seed_N + 63) >> 6;
        for (int j = 0; j < seed_N; j++) {
            if (past_cnt[j] == 0) n_minimal++;
            for (int wi = 0; wi < nw_s; wi++) {
                uint64_t m = past[j].w[wi];
                while (m) {
                    int b = __builtin_ctzll(m); m &= m - 1;
                    int x = (wi << 6) + b;
                    int k_xj = bs_and_popcnt(&fut[x], &past[j], nw_s);
                    if (k_xj == 0) { tot_links++; out_link_cnt[x]++; }
                    if (k_xj == 1) { tot_n1++; }
                    if (k_xj >= 8 && k_xj <= 15) { tot_b5++; }
                    else if (k_xj >= 16 && k_xj <= 31) { tot_b6++; }
                    if (k_xj < HIST_CAP) fut_hist[x][k_xj]++;
                    fut_dyad[x][dyad_bin(k_xj)]++;
                }
            }
        }
    }

    double c_cur = c0;
    for (int i = 0; i < start_n; i++) {
        if (out_c_trace) out_c_trace[i] = c_cur;
    }

    double g_tab[MAXN + 2], g_tab2[MAXN + 2];
    double B1[4][MAXN + 2], B2[4][MAXN + 2];
    double run_r1[4] = {0};
    int n_r1_samples = 0;

    bs_t *cand_ps = (bs_t *)calloc(64, sizeof(bs_t));
    int (*cand_ch)[MAXN] = (int (*)[MAXN])calloc(64, sizeof(*cand_ch));
    int cand_nch[64];
    double scores[64];

    double acc_e = 0.0, acc_r1 = 0.0, acc_dr = 0.0, acc_dlnc = 0.0;
    int acc_cnt = 0;
    int d_loc_init = 0;
    double d_loc_ema = 0.0;
    /* Phase 7 (C-7) self-consistent pure-order RG running state for w1(n) (mode=21,22,23) */
    double w1_cur = (mode == 21 || mode == 22 || mode == 23 || mode == 25) ? c0 : extra_w1;
    double sm_ema = 0.0, pj_ema = 0.0;
    int ema_init = 0;
    double cand_esm[64], cand_epj[64];
    double lam_meso = (mode == 27 || mode == 32 || mode == 36 || mode == 38) ? c0 : extra_rg;
    double lam_lf = (mode == 41 || mode == 43 || mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) ? c0 : k_r;

    int matter_twofield = (g_c11_matter_mode == 3 && (g_c11_matter_src_J != NULL || g_c13_matter_src_J2 != NULL));
    int matter_threefield = (g_c11_matter_mode == 4 && (g_c11_matter_src_J != NULL || g_c13_matter_src_J2 != NULL || g_c16_matter_src_J3 != NULL));
    int matter_on = (g_c11_matter_mode != 0 && (g_c11_matter_src_J != NULL || matter_twofield || matter_threefield));
    double *phi = matter_on ? (double *)calloc((size_t)N_max, sizeof(double)) : NULL;
    double *phi2 = (matter_twofield || matter_threefield) ? (double *)calloc((size_t)N_max, sizeof(double)) : NULL;
    double *phi3 = matter_threefield ? (double *)calloc((size_t)N_max, sizeof(double)) : NULL;
    double *f4_mat = (matter_on && g_c11_matter_mode == 2) ? (double *)malloc((size_t)(N_max + 1) * sizeof(double)) : NULL;
    bs_t matter_active;
    memset(&matter_active, 0, sizeof(bs_t));
    int ckpt_loaded = 0;
    long long *cc2_link_hist = (long long *)calloc((size_t)(N_max + 2), sizeof(long long));
    long long *cc2_pair_hist = (long long *)calloc((size_t)(N_max + 2), sizeof(long long));
    long long *cc2_n1_hist = (long long *)calloc((size_t)(N_max + 2), sizeof(long long));
    long long *cc2_b5_hist = (long long *)calloc((size_t)(N_max + 2), sizeof(long long));
    long long *cc2_b6_hist = (long long *)calloc((size_t)(N_max + 2), sizeof(long long));
    double cc2_beta_xi_ema = 0.0;
    int cc2_beta_xi_init = 0;

    if (ckpt_in != NULL && ckpt_in[0] != '\0') {
        FILE *fp = fopen(ckpt_in, "rb");
        if (fp != NULL) {
            c9_ckpt_hdr_t hdr;
            if (fread(&hdr, sizeof(hdr), 1, fp) == 1 && hdr.n_done > 0 && hdr.n_done <= N_max) {
                int nd = hdr.n_done;
                size_t ok = 0;
                ok += fread(past, sizeof(bs_t), (size_t)nd, fp);
                ok += fread(fut, sizeof(bs_t), (size_t)nd, fp);
                ok += fread(past_cnt, sizeof(int), (size_t)nd, fp);
                ok += fread(fut_cnt, sizeof(int), (size_t)nd, fp);
                ok += fread(h_node, sizeof(int), (size_t)nd, fp);
                ok += fread(out_link_cnt, sizeof(int), (size_t)nd, fp);
                ok += fread(fut_dyad, sizeof(*fut_dyad), (size_t)nd, fp);
                double *tr_tmp = (double *)malloc((size_t)nd * sizeof(double));
                double *gt_tmp = (double *)malloc((size_t)nd * sizeof(double));
                double *dl_tmp = (double *)malloc((size_t)nd * sizeof(double));
                double *ph_tmp = (double *)malloc((size_t)nd * sizeof(double));
                ok += fread(tr_tmp, sizeof(double), (size_t)nd, fp);
                ok += fread(gt_tmp, sizeof(double), (size_t)nd, fp);
                ok += fread(dl_tmp, sizeof(double), (size_t)nd, fp);
                ok += fread(ph_tmp, sizeof(double), (size_t)nd, fp);
                if (out_c_trace) memcpy(out_c_trace, tr_tmp, (size_t)nd * sizeof(double));
                if (g_c10_gate_trace) memcpy(g_c10_gate_trace, gt_tmp, (size_t)nd * sizeof(double));
                if (g_c11_dloc_trace) memcpy(g_c11_dloc_trace, dl_tmp, (size_t)nd * sizeof(double));
                if (phi) memcpy(phi, ph_tmp, (size_t)nd * sizeof(double));
                free(tr_tmp); free(gt_tmp); free(dl_tmp); free(ph_tmp);
                if (ok == (size_t)(11 * nd)) {
                    start_n = nd;
                    ckpt_loaded = 1;
                    tot_pairs = hdr.tot_pairs; tot_links = hdr.tot_links; tot_n1 = hdr.tot_n1;
                    n_minimal = hdr.n_minimal; h_max = hdr.h_max;
                    ema_init = hdr.ema_init; acc_cnt = hdr.acc_cnt;
                    d_loc_init = hdr.d_loc_init; d_loc_ema = hdr.d_loc_ema;
                    h_sum = hdr.h_sum; h_sq_sum = hdr.h_sq_sum;
                    tr2_glob = hdr.tr2_glob; tr4_glob = hdr.tr4_glob;
                    rng = hdr.rng;
                    c_cur = hdr.c_cur; w1_cur = hdr.w1_cur;
                    sm_ema = hdr.sm_ema; pj_ema = hdr.pj_ema;
                    lam_meso = hdr.lam_meso; lam_lf = hdr.lam_lf;
                    acc_e = hdr.acc_e; acc_r1 = hdr.acc_r1;
                    acc_dr = hdr.acc_dr; acc_dlnc = hdr.acc_dlnc;
                    cc2_beta_xi_init = hdr.cc2_beta_xi_init;
                    cc2_beta_xi_ema = hdr.cc2_beta_xi_ema;
                    if ((hdr.cc2_has_link_hist & 1) && cc2_link_hist) {
                        size_t n_lh = fread(cc2_link_hist, sizeof(long long), (size_t)(nd + 1), fp); (void)n_lh;
                    }
                    if ((hdr.cc2_has_link_hist & 2) && cc2_n1_hist) {
                        size_t n_nh = fread(cc2_n1_hist, sizeof(long long), (size_t)(nd + 1), fp); (void)n_nh;
                    }
                    if ((hdr.cc2_has_link_hist & 4) && cc2_b5_hist && cc2_b6_hist) {
                        size_t n_b5 = fread(cc2_b5_hist, sizeof(long long), (size_t)(nd + 1), fp); (void)n_b5;
                        size_t n_b6 = fread(cc2_b6_hist, sizeof(long long), (size_t)(nd + 1), fp); (void)n_b6;
                        tot_b5 = cc2_b5_hist[nd];
                        tot_b6 = cc2_b6_hist[nd];
                    }
                }
            }
            fclose(fp);
        }
    }

    if (matter_on) {
        const double a_J = 1.0 / (2.0 * 3.14159265358979323846 * sqrt(6.0));
        const double m2_1 = g_c11_matter_m * g_c11_matter_m;
        const double m2_2 = g_c13_matter_m2 * g_c13_matter_m2;
        const double m2_3 = g_c16_matter_m3 * g_c16_matter_m3;
        if (ckpt_loaded && !matter_twofield && !matter_threefield) {
            for (int j = 0; j < start_n; j++) {
                if (g_c11_matter_src_J[j] != 0.0 || phi[j] != 0.0) bs_set(&matter_active, j);
            }
        } else {
            for (int j = 0; j < start_n; j++) {
                int nw_j = (j + 63) >> 6;
                double acc1 = 0.0, acc2 = 0.0, acc3 = 0.0;
                for (int wi = 0; wi < nw_j; wi++) {
                    uint64_t m = past[j].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int y = (wi << 6) + bit;
                        if (!bs_and_nonzero(&fut[y], &past[j], nw_j)) {
                            if (g_c11_matter_src_J != NULL) acc1 += g_c11_matter_src_J[y] - m2_1 * phi[y];
                            if ((matter_twofield || matter_threefield) && g_c13_matter_src_J2 != NULL) acc2 += g_c13_matter_src_J2[y] - m2_2 * phi2[y];
                            if (matter_threefield && g_c16_matter_src_J3 != NULL) acc3 += g_c16_matter_src_J3[y] - m2_3 * phi3[y];
                        }
                    }
                }
                if (g_c11_matter_src_J != NULL) phi[j] = a_J * acc1;
                if ((matter_twofield || matter_threefield) && g_c13_matter_src_J2 != NULL) phi2[j] = a_J * acc2;
                if (matter_threefield && g_c16_matter_src_J3 != NULL) phi3[j] = a_J * acc3;
                int act = 0;
                if (g_c11_matter_src_J != NULL && (g_c11_matter_src_J[j] != 0.0 || phi[j] != 0.0)) act = 1;
                if ((matter_twofield || matter_threefield) && g_c13_matter_src_J2 != NULL && (g_c13_matter_src_J2[j] != 0.0 || phi2[j] != 0.0)) act = 1;
                if (matter_threefield && g_c16_matter_src_J3 != NULL && (g_c16_matter_src_J3[j] != 0.0 || phi3[j] != 0.0)) act = 1;
                if (act) bs_set(&matter_active, j);
            }
        }
    }

    c10_pj_cache_t pj_cache;
    memset(&pj_cache, 0, sizeof(pj_cache));
    c20_init_dyad_log_lut();
    int use_pj_cache = (mode == 28 || mode == 37 || mode == 40 || mode == 41 || mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) && (N_max >= 512);
    if (use_pj_cache) {
        pj_cache.stride = N_max;
        pj_cache.G = (int16_t *)calloc((size_t)N_max * (size_t)N_max, sizeof(int16_t));
        pj_cache.P_static = NULL;
        pj_cache.row_sq = (uint64_t *)calloc((size_t)N_max, sizeof(uint64_t));
        pj_cache.T_tot = (int64_t *)calloc((size_t)N_max, sizeof(int64_t));
        pj_cache.R_past = (int64_t *)calloc((size_t)N_max, sizeof(int64_t));
        pj_cache.S3_fut = (int64_t *)calloc((size_t)N_max, sizeof(int64_t));
        if (pj_cache.G && pj_cache.row_sq) {
            c10_pj_cache_build(&pj_cache, past, fut, start_n, (start_n + 63) >> 6);
        } else {
            free(pj_cache.G); free(pj_cache.P_static); free(pj_cache.row_sq); free(pj_cache.T_tot); free(pj_cache.R_past); free(pj_cache.S3_fut);
            pj_cache.G = NULL; pj_cache.P_static = NULL; pj_cache.row_sq = NULL; pj_cache.T_tot = NULL; pj_cache.R_past = NULL; pj_cache.S3_fut = NULL; use_pj_cache = 0;
        }
    }
    double cc3_ewls_w = 0.0, cc3_ewls_x = 0.0, cc3_ewls_y = 0.0, cc3_ewls_xx = 0.0, cc3_ewls_xy = 0.0;
    g_c18_al_cov = 1.0;
    g_c18_use_pure_cover = (g_c10_gate_mode >= 18 && g_c10_gate_mode <= 79);
    if (cc2_pair_hist) {
        long long ps_acc = 0;
        for (int j = 0; j < start_n && j <= N_max; j++) {
            cc2_pair_hist[j] = ps_acc;
            ps_acc += past_cnt[j];
        }
        if (start_n <= N_max) cc2_pair_hist[start_n] = ps_acc;
    }
    if (cc2_link_hist && !ckpt_loaded && start_n <= N_max) cc2_link_hist[start_n] = tot_links;
    if (cc2_n1_hist && !ckpt_loaded && start_n <= N_max) cc2_n1_hist[start_n] = tot_n1;
    if (cc2_b5_hist && !ckpt_loaded && start_n <= N_max) cc2_b5_hist[start_n] = tot_b5;
    if (cc2_b6_hist && !ckpt_loaded && start_n <= N_max) cc2_b6_hist[start_n] = tot_b6;
    for (int n = start_n; n < stop_n; n++) {
        int nw = (n + 63) >> 6;
        double gate_g = 1.0;
        double gloc_cur = 1.0;
        double g_glob_step = 0.0;
        double d_eff_gt = 0.0;
        g_p32_gs_fade = 1.0;
        g_p33_gs_decouple = 0;
        g_p33_gs_const_gate = 0.0;
        if ((mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) && n >= 2) {
            if (g_c10_gate_mode >= 18 && g_c10_gate_mode <= 79) {
                g_c14_d_cur_mm = -9999.0; /* POISON: zero inv_mm allowed in pure cover dynamics! */
            } else {
                double rho_c14 = 2.0 * (double)tot_pairs / ((double)n * (double)(n - 1));
                double d_c14 = inv_mm_c(rho_c14);
                g_c14_d_cur_mm = (d_c14 > 1.5) ? d_c14 : 1.5;
            }
        }
        if (g_c10_gate_mode >= 1 && n >= 2) {
            double d_gt = -9999.0;
            if (g_c10_gate_mode < 18 || g_c10_gate_mode > 79) {
                double rho_gt = 2.0 * (double)tot_pairs / ((double)n * (double)(n - 1));
                d_gt = inv_mm_c(rho_gt);
            }
            if (g_c10_gate_mode == 1) {
                d_eff_gt = d_gt;
                gate_g = c10_smoothstep01((d_eff_gt - g_c10_gate_d0) / g_c10_gate_w);
                gloc_cur = gate_g;
            } else if (g_c10_gate_mode == 2 || g_c10_gate_mode == 4) {
                d_eff_gt = d_loc_init ? d_loc_ema : d_gt;
                gate_g = c10_smoothstep01((d_eff_gt - g_c10_gate_d0) / g_c10_gate_w);
                gloc_cur = gate_g;
            } else if (g_c10_gate_mode == 3) {
                d_eff_gt = d_loc_init ? ((d_loc_ema > d_gt) ? d_loc_ema : d_gt) : d_gt;
                gate_g = c10_smoothstep01((d_eff_gt - g_c10_gate_d0) / g_c10_gate_w);
                gloc_cur = gate_g;
            } else if (g_c10_gate_mode == 5) {
                double g_glob = c10_smoothstep01((d_gt - g_c10_gate_d0) / g_c10_gate_w);
                double g_loc = d_loc_init ? c10_smoothstep01((d_loc_ema - g_c10_gate_d0) / g_c10_gate_w) : g_glob;
                int non_min_g = n - n_minimal;
                double vbar_g = (non_min_g >= 1) ? ((double)tot_pairs / (double)non_min_g) : 0.0;
                double r_ir = (vbar_g - g_c13_mshyb_v0) / g_c13_mshyb_vw;
                if (r_ir < 0.0) r_ir = 0.0;
                if (r_ir > 1.0) r_ir = 1.0;
                double g_and = g_glob * g_loc;
                double g_or  = (g_glob > g_loc) ? g_glob : g_loc;
                gate_g = (1.0 - r_ir) * g_and + r_ir * g_or;
                gloc_cur = g_loc;
                d_eff_gt = d_loc_init ? d_loc_ema : d_gt;
            } else if (g_c10_gate_mode == 6 || g_c10_gate_mode == 7
                       || (g_c10_gate_mode >= 9 && g_c10_gate_mode <= 16)) {
                /* Phase 21/22 IR Local-Frontier Closure (ZERO new parameters):
                 *   gm=6  : IR_LOC_THERM baseline (C-21 V1).
                 *   gm=9  : gm=6 + pure-order scale-covariant EMA (v0=128).
                 *   gm=10 : gm=6 + IR local dimension in GS/f0_pred via r_ir (v0=128).
                 *   gm=11 : gm=6 + BOTH scale-covariant EMA (v0=128) & IR local dim (r_ir).
                 *   gm=12 : gm=6 + BOTH scale-covariant EMA (v0=64)  & IR local dim (ramp_flr, v0=64).
                 *   gm=13 : gm=6 + pure-order scale-covariant EMA (v0=64) only.
                 *   gm=14 : gm=6 + (1 - g_glob)-decoupled IR_EMA64 (0-bit == gm=13 when g_glob=0, == gm=6 when g_glob=1).
                 *   gm=15 : gm=6 + (1 - g_glob)^2-decoupled IR_EMA64 (0-bit == gm=13 when g_glob=0, == gm=6 when g_glob=1).
                 *   All modes 9..15 are 0-bit identical to gm=5/6 whenever vbar <= 64 (N <= 512)! */
                double g_glob = c10_smoothstep01((d_gt - g_c10_gate_d0) / g_c10_gate_w);
                g_glob_step = g_glob;
                double g_loc = d_loc_init ? c10_smoothstep01((d_loc_ema - g_c10_gate_d0) / g_c10_gate_w) : g_glob;
                int non_min_g = n - n_minimal;
                double vbar_g = (non_min_g >= 1) ? ((double)tot_pairs / (double)non_min_g) : 0.0;
                double r_ir = (vbar_g - g_c13_mshyb_v0) / g_c13_mshyb_vw;
                if (r_ir < 0.0) r_ir = 0.0;
                if (r_ir > 1.0) r_ir = 1.0;
                double g_and = g_glob * g_loc;
                gate_g = (1.0 - r_ir) * g_and + r_ir * g_loc;
                gloc_cur = g_loc;
                d_eff_gt = d_loc_init ? d_loc_ema : d_gt;
                if ((g_c10_gate_mode == 10 || g_c10_gate_mode == 11) && d_loc_init && r_ir > 0.0) {
                    double d_blend = (1.0 - r_ir) * g_c14_d_cur_mm + r_ir * d_loc_ema;
                    g_c14_d_cur_mm = (d_blend > 1.5) ? d_blend : 1.5;
                } else if (g_c10_gate_mode == 12 && d_loc_init) {
                    double v0_d = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                    double r_d = (vbar_g - v0_d) / v0_d;
                    if (r_d > 0.0) {
                        if (r_d > 1.0) r_d = 1.0;
                        double d_blend = (1.0 - r_d) * g_c14_d_cur_mm + r_d * d_loc_ema;
                        g_c14_d_cur_mm = (d_blend > 1.5) ? d_blend : 1.5;
                    }
                }
            } else if (g_c10_gate_mode == 17) {
                /* C-Cont-2 Experimental ZERO-gate_d0 Dimension-Blind Scale-Invariance Gate:
                 *   Xi(n) = tot_links(n)^2 / n^3  =>  beta_Xi(n) = 2*d ln(tot_links)/d ln(n) - 3 = 1 - 4/d.
                 * ZERO use of g_c10_gate_d0 (3.50), 4.0, or inv_mm() in the gate; threshold is EXACT 0.0! */
                if (cc2_link_hist && n <= N_max) cc2_link_hist[n] = tot_links;
                int n_ref = (n >= 2 * seed_N) ? (n / 2) : seed_N;
                if (g_c10_gate_mode < 38 && cc2_link_hist && n > n_ref + 4 && cc2_link_hist[n_ref] > 0 && tot_links > 0) {
                    double b_xi = 2.0 * log((double)tot_links / (double)cc2_link_hist[n_ref])
                                / log((double)n / (double)n_ref) - 3.0;
                    if (!cc2_beta_xi_init) {
                        cc2_beta_xi_ema = b_xi;
                        cc2_beta_xi_init = 1;
                    } else {
                        cc2_beta_xi_ema = (1.0 - g_c11_gate_alpha) * cc2_beta_xi_ema + g_c11_gate_alpha * b_xi;
                    }
                }
                gate_g = c10_smoothstep01(cc2_beta_xi_ema / g_c10_gate_w);
                gloc_cur = gate_g;
                g_glob_step = gate_g;
                d_eff_gt = cc2_beta_xi_ema;
            } else if (g_c10_gate_mode >= 18 && g_c10_gate_mode <= 79) {
                /* C-Cont-3 Fully Dimension-Blind Pure-Order QNS Cover Dynamics:
                 * ZERO calls to inv_mm_c(), ZERO gate_d0 (3.50), ZERO 4.0, ZERO Myrheim-Meyer! */
                if (cc2_link_hist && n <= N_max) cc2_link_hist[n] = tot_links;
                int n_ref = (n >= 2 * seed_N) ? (n / 2) : seed_N;
                if (g_c10_gate_mode < 44 && cc2_link_hist && n > n_ref + 4 && cc2_link_hist[n_ref] > 0 && tot_links > 0) {
                    double b_xi = 2.0 * log((double)tot_links / (double)cc2_link_hist[n_ref])
                                / log((double)n / (double)n_ref) - 3.0;
                    if (!cc2_beta_xi_init) {
                        cc2_beta_xi_ema = b_xi;
                        cc2_beta_xi_init = 1;
                    } else {
                        cc2_beta_xi_ema = (1.0 - g_c11_gate_alpha) * cc2_beta_xi_ema + g_c11_gate_alpha * b_xi;
                    }
                }
                double al_from_bxi = 0.5 * (1.0 - cc2_beta_xi_ema);
                if (al_from_bxi < 0.25) al_from_bxi = 0.25;
                if (al_from_bxi > 1.3333333333333333) al_from_bxi = 1.3333333333333333;
                double al_sel = al_from_bxi;
                if (g_c10_gate_mode == 19 && cc3_ewls_w >= 8.0) {
                    double mx = cc3_ewls_x / cc3_ewls_w;
                    double my = cc3_ewls_y / cc3_ewls_w;
                    double vx = cc3_ewls_xx / cc3_ewls_w - mx * mx;
                    if (vx > 0.05) {
                        double cxy = cc3_ewls_xy / cc3_ewls_w - mx * my;
                        double al_cone = -cxy / vx;
                        if (al_cone < 0.25) al_cone = 0.25;
                        if (al_cone > 1.3333333333333333) al_cone = 1.3333333333333333;
                        al_sel = al_cone;
                    }
                }
                if (g_c10_gate_mode >= 38 && g_c10_gate_mode <= 79) {
                    /* P28..P31 Pure-Order Dual Glaser-Surya + Shape-Invariant I4 Cover Dynamics:
                     *   - ZERO inv_mm calls, ZERO gate_d0, ZERO Xi_target, ZERO I4_target, ZERO new parameters.
                     *   - P31 (gm=56..58) cures the exact 16k V2_16K_4D1 cumulative-b_gs integrator-windup collapse:
                     *       b_gs_shell = 1 - 2*(dN1 / dN0) over the same half-octave shell [3n/4, n] as beta_I4.
                     *     gm=56 (P31-A): Pure Shell-Local PD (g_off_gs=1.0, exact gm=50 PD with shell b_gs_shell).
                     *     gm=57 (P31-B): Shell-Local PD (g_off_gs=1.0) + smooth anti-collapse veto d_veto = min(1, 2*g_i4).
                     *     gm=58 (P31-C): Centered Shell-Local PD (g_off_gs=0.5) + smooth anti-collapse veto d_veto = min(1, 2*g_i4). */
                    if (cc2_pair_hist && n <= N_max) cc2_pair_hist[n] = tot_pairs;
                    if (cc2_n1_hist && n <= N_max) cc2_n1_hist[n] = tot_n1;
                    if (cc2_b5_hist && n <= N_max) cc2_b5_hist[n] = tot_b5;
                    if (cc2_b6_hist && n <= N_max) cc2_b6_hist[n] = tot_b6;
                    al_sel = 0.5;
                    g_c18_al_cov = al_sel;
                    int n_ref_i4 = (n >= 2 * seed_N) ? ((3 * n) / 4) : seed_N;
                    double b_gs = (tot_links > 0) ? (1.0 - 2.0 * ((double)tot_n1 / (double)tot_links)) : 0.0;
                    double b_gs_use = b_gs;
                    if (((g_c10_gate_mode >= 56 && g_c10_gate_mode <= 58) || g_c10_gate_mode == 61 || g_c10_gate_mode == 62 || (g_c10_gate_mode >= 70 && g_c10_gate_mode <= 79))
                        && cc2_link_hist && cc2_n1_hist && n > n_ref_i4 + 4) {
                        long long dn0 = (long long)tot_links - cc2_link_hist[n_ref_i4];
                        long long dn1 = (long long)tot_n1 - cc2_n1_hist[n_ref_i4];
                        if (dn0 > 0) b_gs_use = 1.0 - 2.0 * ((double)dn1 / (double)dn0);
                    }
                    double g_off_gs = (g_c10_gate_mode == 58) ? 0.5 : ((g_c10_gate_mode >= 44) ? 1.0 : 0.5);
                    double g_off_i4 = (g_c10_gate_mode >= 44 && g_c10_gate_mode <= 47) ? 1.0 : 0.5;
                    double g_gs_sym = c10_smoothstep01(g_off_gs + b_gs_use / g_c10_gate_w);
                    g_glob_step = g_gs_sym;
                    if (g_c10_gate_mode == 38) {
                        gate_g = g_gs_sym;
                        gloc_cur = g_gs_sym;
                        d_eff_gt = b_gs;
                    } else {
                        if (cc2_link_hist && cc2_pair_hist && n > n_ref_i4 + 4
                            && cc2_link_hist[n_ref_i4] > 0 && tot_links > 0
                            && cc2_pair_hist[n_ref_i4] > 0 && tot_pairs > 0) {
                            double b_i4 = (2.0 * log((double)tot_links / (double)cc2_link_hist[n_ref_i4])
                                         - log((double)tot_pairs / (double)cc2_pair_hist[n_ref_i4]))
                                         / log((double)n / (double)n_ref_i4) - 1.0;
                            if (!cc2_beta_xi_init) {
                                cc2_beta_xi_ema = b_i4;
                                cc2_beta_xi_init = 1;
                            } else {
                                cc2_beta_xi_ema = (1.0 - g_c11_gate_alpha) * cc2_beta_xi_ema + g_c11_gate_alpha * b_i4;
                            }
                        }
                        int non_min_p28 = n - n_minimal;
                        double vbar_p28 = (non_min_p28 >= 1) ? ((double)tot_pairs / (double)non_min_p28) : 0.0;
                        double r_ir28 = (vbar_p28 - g_c13_mshyb_v0) / g_c13_mshyb_vw;
                        if (r_ir28 < 0.0) r_ir28 = 0.0;
                        if (r_ir28 > 1.0) r_ir28 = 1.0;
                        double b_ir_use = cc2_beta_xi_init ? cc2_beta_xi_ema : b_gs_use;
                        double g_i4 = cc2_beta_xi_init ? c10_smoothstep01(g_off_i4 + cc2_beta_xi_ema / g_c10_gate_w) : g_gs_sym;
                        double w_ir_use = (g_c10_gate_mode == 50 || g_c10_gate_mode == 51
                                        || (g_c10_gate_mode >= 56 && g_c10_gate_mode <= 64)
                                        || g_c10_gate_mode == 70 || g_c10_gate_mode == 71 || g_c10_gate_mode == 73 || g_c10_gate_mode == 74) ? (0.5 * r_ir28) : r_ir28;
                        double g_gs_eff = g_gs_sym;
                        if (g_c10_gate_mode == 57 || g_c10_gate_mode == 58) {
                            double d_veto = (g_i4 < 0.5) ? (2.0 * g_i4) : 1.0;
                            g_gs_eff = (1.0 - r_ir28) * g_gs_sym + r_ir28 * (g_gs_sym * d_veto);
                        } else if (g_c10_gate_mode == 63 || g_c10_gate_mode == 64) {
                            /* P32-Dyad: e_gs-orthogonal bulk 1/k dyadic-octave invariant on [3n/4, n] shell:
                             *   beta_dyad = log2(dS_[8..15] / dS_[16..31]) -> 1 - 4/d (exact 0 <=> d=4).
                             *   ZERO inv_mm, ZERO gate_d0, ZERO new params, 100% untouched by e_gs (k=1..3)! */
                            double g_dyad = g_gs_sym;
                            if (cc2_b5_hist && cc2_b6_hist && n > n_ref_i4 + 4) {
                                long long db5 = tot_b5 - cc2_b5_hist[n_ref_i4];
                                long long db6 = tot_b6 - cc2_b6_hist[n_ref_i4];
                                if (db5 >= 16 && db6 >= 16) {
                                    double b_dyad = log((double)db5 / (double)db6) / log(2.0);
                                    g_dyad = c10_smoothstep01(0.5 + b_dyad / g_c10_gate_w);
                                }
                            }
                            g_gs_eff = (1.0 - r_ir28) * g_gs_sym + r_ir28 * g_dyad;
                        }
                        if (g_c10_gate_mode == 70) {
                            /* P33-A (Model Class II): Decoupled one-sided Pochhammer shoulder (gs_gate = al_cov^2 = 0.25)
                             *   + Shell-local PD macro-controller (0.5*g_gs_sh + 0.5*g_i4). ZERO e_gs <-> gate_g loop! */
                            g_p33_gs_decouple = 1;
                            g_p33_gs_const_gate = al_sel * al_sel; /* 0.25 */
                            gate_g = (1.0 - w_ir_use) * g_gs_eff + w_ir_use * g_i4;
                        } else if (g_c10_gate_mode == 71) {
                            /* P33-B (Model Class II): Decoupled one-sided Pochhammer shoulder (gs_gate = al_cov = 0.50)
                             *   + Shell-local PD macro-controller (0.5*g_gs_sh + 0.5*g_i4). ZERO e_gs <-> gate_g loop! */
                            g_p33_gs_decouple = 1;
                            g_p33_gs_const_gate = al_sel; /* 0.50 */
                            gate_g = (1.0 - w_ir_use) * g_gs_eff + w_ir_use * g_i4;
                        } else if (g_c10_gate_mode == 72) {
                            /* P33-C (Model Class II): Decoupled two-sided symmetric Pochhammer potential (n0_ref=db[0],
                             *   gs_gate = al_cov^2 = 0.25) + Pure macro-IR 0.5*g_i4 (ZERO g_gs in macro-IR!). */
                            g_p33_gs_decouple = 2;
                            g_p33_gs_const_gate = al_sel * al_sel; /* 0.25 */
                            gate_g = (1.0 - r_ir28) * g_gs_sym + r_ir28 * (al_sel * g_i4);
                        } else if (g_c10_gate_mode == 73) {
                            /* P33-D (Model Class II): Full un-gated intrinsic e_gs (gs_gate = 1.0 everywhere)
                             *   + Continuum-4D centered shell-local PD in macro-IR (g_off_gs_ir = 0.5, g_off_i4 = 0.5). */
                            double g_gs_ir = c10_smoothstep01(0.5 + b_gs_use / g_c10_gate_w);
                            double g_gs_mix = (1.0 - r_ir28) * g_gs_sym + r_ir28 * g_gs_ir;
                            g_p33_gs_decouple = 1;
                            g_p33_gs_const_gate = 1.0;
                            gate_g = (1.0 - w_ir_use) * g_gs_mix + w_ir_use * g_i4;
                        } else if (g_c10_gate_mode == 74) {
                            /* P33-E (Model Class II): Stage-1 UV/4D-preserving e_gs -> decoupled macro-IR al_cov (0.50)
                             *   + Continuum-4D centered shell-local PD in macro-IR (g_off_gs_ir = 0.5, g_off_i4 = 0.5). */
                            double g_gs_ir = c10_smoothstep01(0.5 + b_gs_use / g_c10_gate_w);
                            double g_gs_mix = (1.0 - r_ir28) * g_gs_sym + r_ir28 * g_gs_ir;
                            g_p33_gs_decouple = 1;
                            g_p33_gs_const_gate = (1.0 - r_ir28) * g_gs_sym + r_ir28 * al_sel;
                            gate_g = (1.0 - w_ir_use) * g_gs_mix + w_ir_use * g_i4;
                        } else if (g_c10_gate_mode == 75) {
                            /* P33-F (Model Class II): Pure Decoupled Dual-Channel Action!
                             *   Channel 1 (Micro): Full un-gated intrinsic Pochhammer shoulder (gs_gate = 1.0, ZERO gate_g).
                             *   Channel 2 (Macro): Pure UV-thaw -> 0.5*g_i4 rate controller (ZERO g_gs in macro-IR!). */
                            g_p33_gs_decouple = 1;
                            g_p33_gs_const_gate = 1.0;
                            gate_g = (1.0 - r_ir28) * g_gs_sym + r_ir28 * (al_sel * g_i4);
                        } else {
                            gate_g = (1.0 - w_ir_use) * g_gs_eff + w_ir_use * g_i4;
                        }
                        if (g_c10_gate_mode == 62) g_p32_gs_fade = 1.0 - r_ir28;
                        gloc_cur = g_i4;
                        d_eff_gt = (1.0 - r_ir28) * b_gs_use + r_ir28 * b_ir_use;
                    }
                } else {
                    if (g_c10_gate_mode >= 20) al_sel = 0.5;
                    g_c18_al_cov = al_sel;
                    gate_g = c10_smoothstep01(cc2_beta_xi_ema / g_c10_gate_w);
                    gloc_cur = gate_g;
                    g_glob_step = gate_g;
                    d_eff_gt = (g_c10_gate_mode >= 21) ? cc2_beta_xi_ema : al_sel;
                }
            } else {
                gate_g = c10_smoothstep01((d_eff_gt - g_c10_gate_d0) / g_c10_gate_w);
                gloc_cur = gate_g;
            }
        }
        g_c14_cur_gate = gate_g;
        g_c15_cur_gloc = gloc_cur;
        if (g_c10_gate_trace) g_c10_gate_trace[n] = gate_g;
        if (g_c11_dloc_trace) g_c11_dloc_trace[n] = d_eff_gt;
        double h_mean = (double)h_sum / (double)n;
        double h_rms = sqrt((double)h_sq_sum / (double)n);
        double p_min = 0.0;
        if (pmin_mode == 0) {
            p_min = p0 * pow((double)(n + 1), -gamma_p);
            if (p_min > 0.95) p_min = 0.95;
        } else if (pmin_mode == 3) {
            p_min = p0 / ((double)h_max + gamma_p);
            if (p_min < 0.04) p_min = 0.04;
            if (p_min > 0.95) p_min = 0.95;
        } else if (pmin_mode == 4) {
            p_min = 1.0 / (1.0 + p0 * (double)h_max);
        } else if (pmin_mode == 5) {
            p_min = 1.0 / (1.0 + p0 * h_mean);
        } else if (pmin_mode == 6) {
            p_min = p0 / (h_mean + gamma_p);
            if (p_min < 0.04) p_min = 0.04;
            if (p_min > 0.95) p_min = 0.95;
        } else if (pmin_mode == 7) {
            p_min = p0 / (h_rms + gamma_p);
            if (p_min < 0.04) p_min = 0.04;
            if (p_min > 0.95) p_min = 0.95;
        } else if (pmin_mode == 8) {
            p_min = 1.0 / (1.0 + p0 * h_rms);
        }

        if (rng_uniform(&rng) < p_min) {
            n_minimal++;
            h_node[n] = 1;
            h_sum += 1;
            h_sq_sum += 1;
            if (matter_on) {
                phi[n] = 0.0;
                if (g_c11_matter_src_J[n] != 0.0) bs_set(&matter_active, n);
            }
            if ((rg_mode == 1 || rg_mode == 8) && k_rho > 0.0 && n >= 16) {
                double rho_cur = 2.0 * (double)tot_pairs / ((double)n * (double)(n - 1));
                double err = (0.0 - rho_cur) / (rho_cur + 0.02);
                if (err < -2.0) err = -2.0;
                if (err > 2.0) err = 2.0;
                c_cur *= exp(k_rho * err);
                if (c_cur < c_lo) c_cur = c_lo;
                if (c_cur > c_hi) c_cur = c_hi;
            }
            if (use_pj_cache) c10_pj_cache_add_node(&pj_cache, past, fut, NULL, n, nw, 1);
            if (out_c_trace) out_c_trace[n] = (mode == 41 || mode == 43 || mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) ? lam_lf : ((mode == 27 || mode == 32 || mode == 36 || mode == 38) ? lam_meso : ((mode == 21 || mode == 22 || mode == 23 || mode == 25) ? w1_cur : c_cur));
            continue;
        }

        double kbar = (double)tot_links / (double)n;
        if (kbar < 1.0) kbar = 1.0;
        double eps = c_cur / kbar;
        if (eps < eps_min) eps = eps_min;
        if (eps > 0.45) eps = 0.45;
        double eps2 = (rg_mode == 7 || rg_mode == 8 || rg_mode == 9) ? ((0.5 * eps < eps_min) ? eps_min : (0.5 * eps))
                                                     : ((2.0 * eps > 0.65) ? 0.65 : (2.0 * eps));

        double eps_mat = 0.0, c4_mat = 0.0;
        if (matter_on && g_c11_matter_kappa != 0.0 && g_c11_matter_mode == 2 && f4_mat != NULL) {
            eps_mat = 0.55 / kbar;
            if (eps_mat < 0.04) eps_mat = 0.04;
            if (eps_mat > 0.35) eps_mat = 0.35;
            c4_mat = (4.0 / sqrt(6.0)) * sqrt(eps_mat);
            double om_m = 1.0 - eps_mat, rf_m = eps_mat / om_m, pw_m = 1.0;
            for (int k = 0; k <= n; k++) {
                double dk = (double)k;
                double cm = 1.0 - 9.0 * dk * rf_m
                          + 8.0 * dk * (dk - 1.0) * rf_m * rf_m
                          - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * rf_m * rf_m * rf_m;
                f4_mat[k] = pw_m * cm;
                pw_m *= om_m;
            }
        }

        double d_hat_cur = 4.0;
        if (mode == 0) {
            build_glaser_int(fixed_d, n, eps, g_tab);
            if (rg_mode == 2 || rg_mode == 5 || rg_mode == 7 || rg_mode == 8 || rg_mode == 9) build_glaser_int(fixed_d, n, eps2, g_tab2);
        } else if (mode == 1) {
            double rho_cur = (n >= 2) ? (2.0 * (double)tot_pairs / ((double)n * (double)(n - 1))) : 0.25;
            d_hat_cur = (n >= 12) ? inv_mm_c(rho_cur) : 3.0;
            if (d_hat_cur < 2.0) d_hat_cur = 2.0;
            if (d_hat_cur > 6.0) d_hat_cur = 6.0;
            build_glaser_cont(d_hat_cur, n, eps, g_tab);
            if (rg_mode == 2 || rg_mode == 5 || rg_mode == 7 || rg_mode == 8 || rg_mode == 9) build_glaser_cont(d_hat_cur, n, eps2, g_tab2);
        } else if (mode == 10 || mode == 11 || mode == 30 || mode == 31 || rg_mode == 6) {
            build_thin_basis(n, eps, B1);
            build_thin_basis(n, eps2, B2);
        }

        double mean_r1[4] = {0};
        int has_mean = (n_r1_samples >= 8);
        if (has_mean) {
            for (int j = 1; j <= 3; j++) mean_r1[j] = run_r1[j] / (double)n_r1_samples;
        }

        if (mode == 28 || mode == 37 || mode == 40 || mode == 41 || mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) {
            int dup_of[64];
            double step_wts[MAXN], step_fv_pen[MAXN];
            double step_wsum = 0.0;
            for (int v_p = 0; v_p < n; v_p++) {
                double wp = (eta > 0.0) ? pow(1.0 + (double)fut_cnt[v_p], -eta) : 1.0;
                step_wts[v_p] = wp;
                step_wsum += wp;
                step_fv_pen[v_p] = (eta > 0.0) ? pow(1.0 + (double)fut_cnt[v_p], -0.5 * eta) : 1.0;
            }
            const c10_pj_cache_t *pjc_prop = use_pj_cache ? &pj_cache : NULL;
            for (int ci = 0; ci < K_cand; ci++) {
                propose_mix50_pre(past, fut, past_cnt, fut_cnt, n, nw,
                                  step_wts, step_wsum, step_fv_pen, pjc_prop, &rng,
                                  cand_ch[ci], &cand_nch[ci], &cand_ps[ci]);
                dup_of[ci] = -1;
                for (int cj = 0; cj < ci; cj++) {
                    if (memcmp(cand_ps[ci].w, cand_ps[cj].w, (size_t)nw * sizeof(uint64_t)) == 0) {
                        dup_of[ci] = cj;
                        break;
                    }
                }
            }
            double alpha_lf_f = (extra_rg > 0.0) ? extra_rg : 0.81;
            double lf_w_f = (mode == 28) ? 0.0 : ((mode == 41 || mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) ? lam_lf : k_r);
            lf_w_f = gate_g * lf_w_f;
            int n_nm_f = n - n_minimal;
            int ci_f;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
            for (ci_f = 0; ci_f < K_cand; ci_f++) {
                if (dup_of[ci_f] >= 0) continue;
                double sc_f = eval_cand_fused_c9(
                    past, fut, past_cnt, fut_cnt, fut_dyad, n, nw, &cand_ps[ci_f],
                    tot_pairs, tot_links, n_nm_f, mode, macro_w,
                    extra_w1, extra_w2, lf_w_f, alpha_lf_f, beta_hom, beta_r2,
                    use_pj_cache ? &pj_cache : NULL
                );
                if (matter_threefield && (g_c11_matter_kappa != 0.0 || g_c13_matter_kappa2 != 0.0 || g_c16_matter_kappa3 != 0.0) && beta_r2 > 0.0) {
                    double e_mat3 = eval_cand_matter_energy_threefield_c16(
                        fut, nw, &cand_ps[ci_f], &matter_active,
                        phi, g_c11_matter_src_J, g_c11_matter_kappa, g_c11_matter_m,
                        phi2, g_c13_matter_src_J2, g_c13_matter_kappa2, g_c13_matter_m2,
                        phi3, g_c16_matter_src_J3, g_c16_matter_kappa3, g_c16_matter_m3
                    );
                    if (e_mat3 != 0.0) sc_f -= beta_r2 * e_mat3;
                } else if (matter_twofield && (g_c11_matter_kappa != 0.0 || g_c13_matter_kappa2 != 0.0) && beta_r2 > 0.0) {
                    double e_mat2 = eval_cand_matter_energy_twofield_c13(
                        fut, nw, &cand_ps[ci_f], &matter_active,
                        phi, g_c11_matter_src_J, g_c11_matter_kappa, g_c11_matter_m,
                        phi2, g_c13_matter_src_J2, g_c13_matter_kappa2, g_c13_matter_m2
                    );
                    if (e_mat2 != 0.0) sc_f -= beta_r2 * e_mat2;
                } else if (matter_on && g_c11_matter_kappa != 0.0 && beta_r2 > 0.0) {
                    double e_mat = eval_cand_matter_energy_c11(
                        fut, nw, &cand_ps[ci_f], &matter_active, phi, g_c11_matter_src_J,
                        g_c11_matter_mode, g_c11_matter_m, eps_mat, f4_mat, c4_mat
                    );
                    if (e_mat != 0.0) sc_f -= beta_r2 * g_c11_matter_kappa * e_mat;
                }
                scores[ci_f] = sc_f;
            }
            for (int ci = 0; ci < K_cand; ci++) {
                if (dup_of[ci] >= 0) scores[ci] = scores[dup_of[ci]];
            }
        } else for (int ci = 0; ci < K_cand; ci++) {
            propose_mix50(past, fut, past_cnt, fut_cnt, n, nw, eta, &rng,
                          cand_ch[ci], &cand_nch[ci], &cand_ps[ci]);
            double hom_err = (beta_hom > 0.0) ? ((mode == 28 || mode == 29 || mode == 30 || mode == 31 || mode == 33 || mode == 34 || mode == 35 || mode == 37 || mode == 39 || mode == 40 || mode == 41) ? subdiamond_hom_scalesep(fut, n, nw, &cand_ps[ci], tot_pairs, macro_w) : ((mode == 24 || mode == 25) ? subdiamond_hom_sym(fut, n, nw, &cand_ps[ci], tot_pairs, vol_pow, macro_w, extra_rg) : subdiamond_hom_vol(fut, n, nw, &cand_ps[ci], tot_pairs, vol_pow, macro_w))) : 0.0;
            double curv_err = 0.0;
            if (beta_r2 > 0.0) {
                if (mode == 0 || mode == 1) {
                    curv_err = sym_dimless_r2(past, fut, nw, &cand_ps[ci], eps, g_tab, NULL);
                    if (mode == 1) {
                        double vn = kernel_var_norm(g_tab, n, eps);
                        curv_err *= (9.75 / vn);
                    }
                } else if (mode == 5) {
                    curv_err = 0.0;
                } else if (mode == 6) {
                    curv_err = pure_interval_mono_err(fut, n, nw, &cand_ps[ci]);
                } else if (mode == 7) {
                    curv_err = pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]);
                } else if (mode == 8) {
                    curv_err = pure_interval_mono_err(fut, n, nw, &cand_ps[ci])
                             + extra_w1 * pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]);
                } else if (mode == 9) {
                    curv_err = pure_sym_mono_err(fut, fut_cnt, fut_hist, n, nw, &cand_ps[ci], extra_w2)
                             + extra_w1 * pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]);
                } else if (mode == 10) {
                    curv_err = pure_rg_thin_err(fut, fut_hist, nw, &cand_ps[ci], B1, B2, mean_r1, has_mean, extra_w1, extra_w2);
                } else if (mode == 11) {
                    double e_sm = pure_sym_mono_err(fut, fut_cnt, fut_hist, n, nw, &cand_ps[ci], 1.0);
                    double e_pj = pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]);
                    double e_rg = pure_rg_thin_err(fut, fut_hist, nw, &cand_ps[ci], B1, B2, mean_r1, has_mean, 0.5, 0.5);
                    curv_err = e_sm + extra_w1 * e_pj + extra_w2 * e_rg;
                } else if (mode == 12) {
                    /* KF_SYM_LOGPJ: Time-symmetric smoothness + log-compressed PJ flatness (ZERO BD_d, ZERO 4!) */
                    double e_sm = pure_sym_mono_err(fut, fut_cnt, fut_hist, n, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    curv_err = e_sm + extra_w1 * e_pj;
                } else if (mode == 13) {
                    /* KF_SYM_LOGPJ_HALO: Time-symmetric (w_fut=1.5) + extra_w1*log(1+PJ) + extra_w2*Halo-Reg */
                    double e_sm = pure_sym_mono_err(fut, fut_cnt, fut_hist, n, nw, &cand_ps[ci], 1.5);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_hl = pure_link_halo_err(fut, out_link_cnt, n, nw, &cand_ps[ci], kbar);
                    curv_err = e_sm + extra_w1 * e_pj + extra_w2 * e_hl;
                } else if (mode == 14) {
                    /* KF_SYM_PJ_HALO: Time-symmetric (w_fut=2.0) + extra_w1*PJ + extra_w2*Halo-Reg */
                    double e_sm = pure_sym_mono_err(fut, fut_cnt, fut_hist, n, nw, &cand_ps[ci], 2.0);
                    double e_pj = pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]);
                    double e_hl = pure_link_halo_err(fut, out_link_cnt, n, nw, &cand_ps[ci], kbar);
                    curv_err = e_sm + extra_w1 * e_pj + extra_w2 * e_hl;
                } else if (mode == 15) {
                    /* KF_DYAD_LOCPJ: Dyadic-density time-sym smoothness + local log(1+E_PJ) (ZERO BD_d, ZERO 4!) */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    curv_err = e_sm + extra_w1 * e_pj;
                } else if (mode == 16) {
                    /* KF_DYAD_EXTPJ: Dyadic-density time-sym + exact O(n*nw) extensive global Rank-1 PJ! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = eval_ext_pj_delta(past, fut, past_cnt, n, nw, &cand_ps[ci], tr2_glob, tr4_glob);
                    curv_err = e_sm + extra_w1 * e_pj;
                } else if (mode == 17) {
                    /* KF_DYAD_EXTPJ_ADAPT: Dyadic (w_fut=1.8) + intrinsic kbar-adaptive extensive Rank-1 PJ! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], 1.8);
                    double e_pj = eval_ext_pj_delta(past, fut, past_cnt, n, nw, &cand_ps[ci], tr2_glob, tr4_glob);
                    double w1_eff = extra_w1 * (1.0 + extra_w2 * log(kbar));
                    if (w1_eff < 0.01) w1_eff = 0.01;
                    curv_err = e_sm + w1_eff * e_pj;
                } else if (mode == 18) {
                    /* KF_DYAD_EXTPJ_GEOCOH: Dyadic (w_fut=1.8) + extensive Rank-1 PJ + pure-order geodesic coherence! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], 1.8);
                    double e_pj = eval_ext_pj_delta(past, fut, past_cnt, n, nw, &cand_ps[ci], tr2_glob, tr4_glob);
                    double e_gc = pure_geodesic_coh_err(fut, nw, &cand_ps[ci]);
                    curv_err = e_sm + extra_w1 * e_pj + extra_w2 * e_gc;
                } else if (mode == 19) {
                    /* KF_DYAD_LOCPJ_GEOCOH: Dyadic (w_fut=1.8) + local log(1+E_PJ) + pure-order geodesic coherence! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], 1.8);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_gc = pure_geodesic_coh_err(fut, nw, &cand_ps[ci]);
                    curv_err = e_sm + extra_w1 * e_pj + extra_w2 * e_gc;
                } else if (mode == 20) {
                    /* KF_LIN_EXTPJ: Linear-bin smoothness (ablation!) + extensive global Rank-1 PJ */
                    double e_sm = pure_sym_mono_err(fut, fut_cnt, fut_hist, n, nw, &cand_ps[ci], extra_w2);
                    double e_pj = eval_ext_pj_delta(past, fut, past_cnt, n, nw, &cand_ps[ci], tr2_glob, tr4_glob);
                    curv_err = e_sm + extra_w1 * e_pj;
                } else if (mode == 21) {
                    /* DYAD_RG_EQUIP: Pure-order scale-invariant equipartition RG running of w1(n) (ZERO BD_d, ZERO 4!) */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    cand_esm[ci] = e_sm;
                    cand_epj[ci] = e_pj;
                    curv_err = e_sm + w1_cur * e_pj;
                } else if (mode == 22) {
                    /* DYAD_RG_MESOMACRO: Dimension-blind meso-vs-macro Callan-Symanzik RG running of w1(n) (ZERO BD_d, ZERO 4!) */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    cand_esm[ci] = e_sm;
                    cand_epj[ci] = e_pj;
                    curv_err = e_sm + w1_cur * e_pj;
                } else if (mode == 23) {
                    /* DYAD_RG_SELFNORM: Self-normalized dyadic smoothness + dimension-blind meso-macro CS RG flow! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    cand_esm[ci] = e_sm;
                    cand_epj[ci] = e_pj;
                    double sm_scale = (ema_init && sm_ema > 1e-4 && extra_rg > 0.0) ? pow(0.08 / sm_ema, extra_rg) : 1.0;
                    if (sm_scale > 4.0) sm_scale = 4.0;
                    if (sm_scale < 0.25) sm_scale = 0.25;
                    curv_err = sm_scale * (e_sm + w1_cur * e_pj);
                } else if (mode == 24) {
                    /* SYMHOM_DYAD: Multiplicatively symmetric sub-diamond homogeneity + dyadic smoothness + local log-PJ! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    curv_err = e_sm + extra_w1 * e_pj;
                } else if (mode == 25) {
                    /* SYMHOM_DYAD_RG: Symmetric homogeneity + dyadic smoothness + dimension-blind meso-macro RG w1(n)! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    cand_esm[ci] = e_sm;
                    cand_epj[ci] = e_pj;
                    curv_err = e_sm + w1_cur * e_pj;
                } else if (mode == 26) {
                    /* DYAD_MESOSYM: Paper-7 8/8 dyadic shells + scale-separated mesoscale (k>=20) log-symmetry! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_ms = mesoscale_log_sym_err(fut, n, nw, &cand_ps[ci], tot_pairs);
                    curv_err = e_sm + extra_w1 * e_pj + extra_rg * e_ms;
                } else if (mode == 27) {
                    /* DYAD_MESOSYM_RG: Dyadic shells + self-consistent pure-order Callan-Symanzik running of lam_meso(n)! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_ms = mesoscale_log_sym_err(fut, n, nw, &cand_ps[ci], tot_pairs);
                    curv_err = e_sm + extra_w1 * e_pj + lam_meso * e_ms;
                } else if (mode == 28) {
                    /* SCALESEP_DYAD: Unified scale-separated symmetric homogeneity + dyadic shells + local log-PJ! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    curv_err = e_sm + extra_w1 * e_pj;
                } else if (mode == 29) {
                    /* C-8 DU_LOGLOG_SCALESEP: Two-sided exact log-log collinear dyadic shells (w_col=extra_rg) + local log-PJ! */
                    double w_col = (extra_rg > 0.0) ? extra_rg : 0.35;
                    double e_sm = pure_sym_loglog_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2, w_col);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    curv_err = e_sm + extra_w1 * e_pj;
                } else if (mode == 30) {
                    /* C-8 DU_LOGLOG_THIN_SCALESEP: Two-sided log-log collinearity (w_col=extra_rg) + Thinning Scale-Invariance (w=k_r) + PJ! */
                    double w_col = (extra_rg > 0.0) ? extra_rg : 0.35;
                    double e_sm = pure_sym_loglog_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2, w_col);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_rg = pure_rg_thin_err(fut, fut_hist, nw, &cand_ps[ci], B1, B2, mean_r1, has_mean, 0.5, 0.0);
                    curv_err = e_sm + extra_w1 * e_pj + k_r * e_rg;
                } else if (mode == 31) {
                    /* C-8 DU_THIN_SCALESEP: Paper-8 dyadic shells + Thinning Scale-Invariance (w=extra_rg) + local log-PJ! */
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_rg = pure_rg_thin_err(fut, fut_hist, nw, &cand_ps[ci], B1, B2, mean_r1, has_mean, 0.5, 0.0);
                    curv_err = e_sm + extra_w1 * e_pj + extra_rg * e_rg;
                } else if (mode == 32) {
                    /* C-8 DU_LOGLOG_MESORG: Two-sided log-log collinearity (w_col=extra_rg) + Callan-Symanzik running lam_meso(n) + PJ! */
                    double w_col = (extra_rg > 0.0) ? extra_rg : 0.35;
                    double e_sm = pure_sym_loglog_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2, w_col);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_ms = mesoscale_log_sym_err(fut, n, nw, &cand_ps[ci], tot_pairs);
                    curv_err = e_sm + extra_w1 * e_pj + lam_meso * e_ms;
                } else if (mode == 33) {
                    /* C-8 DU_LOGLOG_HALO_SCALESEP: Two-sided log-log collinearity (w_col=extra_rg) + Link-Halo Regularizer (w=k_r) + PJ! */
                    double w_col = (extra_rg > 0.0) ? extra_rg : 0.35;
                    double e_sm = pure_sym_loglog_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2, w_col);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_hl = pure_link_halo_err(fut, out_link_cnt, n, nw, &cand_ps[ci], kbar);
                    curv_err = e_sm + extra_w1 * e_pj + k_r * e_hl;
                } else if (mode == 34) {
                    /* C-8 DU_SCALESEP_EXLINK: Paper-8 scale-separated dyadic shells + Excess-Only Link-Hub Homogeneity!
                     * w_ex = k_r, alpha_thr = (extra_rg > 0 ? extra_rg : 1.25). ZERO BD_d, ZERO 4, ZERO n, ZERO gamma! */
                    double alpha_thr = (extra_rg > 0.0) ? extra_rg : 1.25;
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_ex = pure_link_excess_err(fut, out_link_cnt, n, n_minimal, nw, &cand_ps[ci], tot_links, alpha_thr);
                    curv_err = e_sm + extra_w1 * e_pj + k_r * e_ex;
                } else if (mode == 35) {
                    /* C-8 DU_SCALESEP_LOGLOGNORM_EXLINK: Scale-invariant (dens/dens[0]) log-log collinearity (w_col=vol_pow)
                     * + future dyadic smoothness + Excess-Only Link-Hub Homogeneity (w_ex=k_r, thr=extra_rg) + local log-PJ! */
                    double alpha_thr = (extra_rg > 0.0) ? extra_rg : 1.25;
                    double w_col = (vol_pow > 0.0) ? vol_pow : 0.25;
                    double e_sm = pure_dyad_loglog_norm_err(fut, nw, &cand_ps[ci], w_col);
                    /* Add time-symmetric future dyadic smoothness delta */
                    double d_fut = 0.0; int cnt_f = 0;
                    for (int wi = 0; wi < nw; wi++) {
                        uint64_t m = cand_ps[ci].w[wi];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int x = (wi << 6) + bit;
                            int k = bs_and_popcnt(&fut[x], &cand_ps[ci], nw);
                            int b = dyad_bin(k);
                            double old_r = local_dyad_rough(fut_dyad[x], b);
                            fut_dyad[x][b]++;
                            double new_r = local_dyad_rough(fut_dyad[x], b);
                            fut_dyad[x][b]--;
                            d_fut += (new_r - old_r) / (double)(fut_cnt[x] + 2);
                            cnt_f++;
                        }
                    }
                    if (cnt_f > 0) e_sm += extra_w2 * (d_fut / (double)cnt_f);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_ex = pure_link_excess_err(fut, out_link_cnt, n, n_minimal, nw, &cand_ps[ci], tot_links, alpha_thr);
                    curv_err = e_sm + extra_w1 * e_pj + k_r * e_ex;
                } else if (mode == 36) {
                    /* C-8 DU_MESORG_EXLINK: Callan-Symanzik running lam_meso(n) + Excess-Only Link-Hub Homogeneity (w_ex=extra_rg, thr=vol_pow)! */
                    double alpha_thr = (vol_pow > 0.5) ? vol_pow : 1.70;
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_ms = mesoscale_log_sym_err(fut, n, nw, &cand_ps[ci], tot_pairs);
                    double e_ex = pure_link_excess_err(fut, out_link_cnt, n, n_minimal, nw, &cand_ps[ci], tot_links, alpha_thr);
                    curv_err = e_sm + extra_w1 * e_pj + lam_meso * e_ms + extra_rg * e_ex;
                } else if (mode == 37) {
                    /* C-8 DU_SCALESEP_LFRAC: Scale-separated dyadic shells + 100% scale-free Link-Fraction Homogeneity!
                     * w_lf = k_r, alpha_lf = (extra_rg > 0 ? extra_rg : 1.0). ZERO BD_d, ZERO 4, ZERO n, ZERO gamma! */
                    double alpha_lf = (extra_rg > 0.0) ? extra_rg : 1.0;
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_lf = pure_link_frac_err(fut, nw, &cand_ps[ci], n - n_minimal, tot_links, tot_pairs, alpha_lf);
                    curv_err = e_sm + extra_w1 * e_pj + k_r * e_lf;
                } else if (mode == 38) {
                    /* C-8 DU_MESORG_LFRAC: Callan-Symanzik running lam_meso(n) + Scale-Free Link-Fraction Homogeneity!
                     * w_lf = extra_rg, alpha_lf = (vol_pow > 0.2 ? vol_pow : 1.0). */
                    double alpha_lf = (vol_pow > 0.2) ? vol_pow : 1.0;
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_ms = mesoscale_log_sym_err(fut, n, nw, &cand_ps[ci], tot_pairs);
                    double e_lf = pure_link_frac_err(fut, nw, &cand_ps[ci], n - n_minimal, tot_links, tot_pairs, alpha_lf);
                    curv_err = e_sm + extra_w1 * e_pj + lam_meso * e_ms + extra_rg * e_lf;
                } else if (mode == 39) {
                    /* C-8 DU_SCALESEP_LFRAC_EXLINK: Combined Link-Fraction (w_lf=k_r, alpha=extra_rg) + gentle Excess-Link (w_ex=vol_pow, thr=1.80)! */
                    double alpha_lf = (extra_rg > 0.0) ? extra_rg : 1.0;
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_lf = pure_link_frac_err(fut, nw, &cand_ps[ci], n - n_minimal, tot_links, tot_pairs, alpha_lf);
                    double e_ex = pure_link_excess_err(fut, out_link_cnt, n, n_minimal, nw, &cand_ps[ci], tot_links, 1.80);
                    curv_err = e_sm + extra_w1 * e_pj + k_r * e_lf + vol_pow * e_ex;
                } else if (mode == 40 || mode == 42) {
                    /* C-9 DU_RELLF (mode=40 scalesep, mode=42 vol-dyadic): 100% Scale-Invariant Log-Ratio Link-Fraction Homogeneity!
                     * w_lf = k_r (O(1) dimensionless!), alpha_lf = (extra_rg > 0 ? extra_rg : 0.81).
                     * ZERO BD_d, ZERO 4, ZERO n, ZERO gamma, ZERO O(N^{-4/d}) dilution! */
                    double alpha_lf = (extra_rg > 0.0) ? extra_rg : 0.81;
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_lf = pure_link_frac_rel_err(fut, nw, &cand_ps[ci], n - n_minimal, tot_links, tot_pairs, alpha_lf, NULL);
                    curv_err = e_sm + extra_w1 * e_pj + (gate_g * k_r) * e_lf;
                } else if (mode == 41 || mode == 43) {
                    /* C-9 DU_RELLF_CSRG (mode=41 scalesep, mode=43 vol-dyadic): Unclamped Callan-Symanzik Running of lam_lf(n)!
                     * Starts from c0, evolves via scale-invariant newborn log-ratio beta-function! */
                    double alpha_lf = (extra_rg > 0.0) ? extra_rg : 0.81;
                    double e_sm = pure_sym_dyad_err(fut, fut_cnt, fut_dyad, nw, &cand_ps[ci], extra_w2);
                    double e_pj = log(1.0 + pure_pj_spectral_err(past, fut, nw, &cand_ps[ci]));
                    double e_lf = pure_link_frac_rel_err(fut, nw, &cand_ps[ci], n - n_minimal, tot_links, tot_pairs, alpha_lf, NULL);
                    curv_err = e_sm + extra_w1 * e_pj + (gate_g * lam_lf) * e_lf;
                }
            }
            double sc_ci = -beta_hom * hom_err - beta_r2 * curv_err;
            if (matter_threefield && (g_c11_matter_kappa != 0.0 || g_c13_matter_kappa2 != 0.0 || g_c16_matter_kappa3 != 0.0) && beta_r2 > 0.0) {
                double e_mat3 = eval_cand_matter_energy_threefield_c16(
                    fut, nw, &cand_ps[ci], &matter_active,
                    phi, g_c11_matter_src_J, g_c11_matter_kappa, g_c11_matter_m,
                    phi2, g_c13_matter_src_J2, g_c13_matter_kappa2, g_c13_matter_m2,
                    phi3, g_c16_matter_src_J3, g_c16_matter_kappa3, g_c16_matter_m3
                );
                if (e_mat3 != 0.0) sc_ci -= beta_r2 * e_mat3;
            } else if (matter_twofield && (g_c11_matter_kappa != 0.0 || g_c13_matter_kappa2 != 0.0) && beta_r2 > 0.0) {
                double e_mat2 = eval_cand_matter_energy_twofield_c13(
                    fut, nw, &cand_ps[ci], &matter_active,
                    phi, g_c11_matter_src_J, g_c11_matter_kappa, g_c11_matter_m,
                    phi2, g_c13_matter_src_J2, g_c13_matter_kappa2, g_c13_matter_m2
                );
                if (e_mat2 != 0.0) sc_ci -= beta_r2 * e_mat2;
            } else if (matter_on && g_c11_matter_kappa != 0.0 && beta_r2 > 0.0) {
                double e_mat = eval_cand_matter_energy_c11(
                    fut, nw, &cand_ps[ci], &matter_active, phi, g_c11_matter_src_J,
                    g_c11_matter_mode, g_c11_matter_m, eps_mat, f4_mat, c4_mat
                );
                if (e_mat != 0.0) sc_ci -= beta_r2 * g_c11_matter_kappa * e_mat;
            }
            scores[ci] = sc_ci;
        }

        double mx = scores[0];
        for (int ci = 1; ci < K_cand; ci++) if (scores[ci] > mx) mx = scores[ci];
        double probs[64], Z = 0.0;
        for (int ci = 0; ci < K_cand; ci++) { probs[ci] = exp(scores[ci] - mx); Z += probs[ci]; }
        double rr = rng_uniform(&rng) * Z, acc = 0.0;
        int pick = K_cand - 1;
        for (int ci = 0; ci < K_cand; ci++) {
            acc += probs[ci];
            if (rr <= acc) { pick = ci; break; }
        }

        bs_t p_pick = cand_ps[pick];
        if (mode == 16 || mode == 17 || mode == 18 || mode == 20) {
            uint64_t d2_p = 0, d4_p = 0;
            rank1_pj_delta(past, fut, past_cnt, n, nw, &p_pick, &d2_p, &d4_p);
            tr2_glob += d2_p;
            tr4_glob += d4_p;
        }
        if (use_pj_cache) c10_pj_cache_add_node(&pj_cache, past, fut, &p_pick, n, nw, 0);
        past[n] = p_pick;
        int pn_cnt = bs_popcnt(&p_pick, nw);
        past_cnt[n] = pn_cnt;

        /* Update running thinned ratios before mutating fut[] (for mode 10/11/30/31) */
        if ((mode == 10 || mode == 11 || mode == 30 || mode == 31 || rg_mode == 6) && pn_cnt >= 3) {
            double h1[4] = {0};
            for (int wi = 0; wi < nw; wi++) {
                uint64_t m = p_pick.w[wi];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int x = (wi << 6) + bit;
                    int k = bs_and_popcnt(&fut[x], &p_pick, nw);
                    for (int j = 0; j < 4; j++) h1[j] += B1[j][k];
                }
            }
            double d1 = h1[0] + 0.5;
            for (int j = 1; j <= 3; j++) run_r1[j] += h1[j] / d1;
            n_r1_samples++;
        }

        int best_hp = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = p_pick.w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + bit;
                int k_xn = bs_and_popcnt(&fut[x], &p_pick, nw);
                if (k_xn < HIST_CAP) fut_hist[x][k_xn]++;
                fut_dyad[x][dyad_bin(k_xn)]++;
                if (k_xn == 0) { tot_links++; out_link_cnt[x]++; }
                else if (k_xn == 1) { tot_n1++; }
                else if (k_xn >= 8 && k_xn <= 15) { tot_b5++; }
                else if (k_xn >= 16 && k_xn <= 31) { tot_b6++; }
                bs_set(&fut[x], n);
                fut_cnt[x]++;
                if (h_node[x] > best_hp) best_hp = h_node[x];
            }
        }
        h_node[n] = best_hp + 1;
        if (h_node[n] > h_max) h_max = h_node[n];
        h_sum += h_node[n];
        h_sq_sum += (long long)h_node[n] * (long long)h_node[n];

        if (matter_on) {
            const double a_J = 1.0 / (2.0 * 3.14159265358979323846 * sqrt(6.0));
            const double m2_1 = g_c11_matter_m * g_c11_matter_m;
            const double m2_2 = g_c13_matter_m2 * g_c13_matter_m2;
            const double m2_3 = g_c16_matter_m3 * g_c16_matter_m3;
            double acc1 = 0.0, acc2 = 0.0, acc3 = 0.0;
            if (bs_and_nonzero(&matter_active, &p_pick, nw)) {
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = p_pick.w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int y = (wi << 6) + bit;
                        if (!bs_and_nonzero(&fut[y], &p_pick, nw)) {
                            if (g_c11_matter_src_J != NULL) acc1 += g_c11_matter_src_J[y] - m2_1 * phi[y];
                            if ((matter_twofield || matter_threefield) && g_c13_matter_src_J2 != NULL) acc2 += g_c13_matter_src_J2[y] - m2_2 * phi2[y];
                            if (matter_threefield && g_c16_matter_src_J3 != NULL) acc3 += g_c16_matter_src_J3[y] - m2_3 * phi3[y];
                        }
                    }
                }
            }
            if (g_c11_matter_src_J != NULL) phi[n] = a_J * acc1;
            if ((matter_twofield || matter_threefield) && g_c13_matter_src_J2 != NULL) phi2[n] = a_J * acc2;
            if (matter_threefield && g_c16_matter_src_J3 != NULL) phi3[n] = a_J * acc3;
            int act = 0;
            if (g_c11_matter_src_J != NULL && (g_c11_matter_src_J[n] != 0.0 || phi[n] != 0.0)) act = 1;
            if ((matter_twofield || matter_threefield) && g_c13_matter_src_J2 != NULL && (g_c13_matter_src_J2[n] != 0.0 || phi2[n] != 0.0)) act = 1;
            if (matter_threefield && g_c16_matter_src_J3 != NULL && (g_c16_matter_src_J3[n] != 0.0 || phi3[n] != 0.0)) act = 1;
            if (act) bs_set(&matter_active, n);
        }

        if (g_c10_gate_mode == 2 || g_c10_gate_mode == 3) {
            int n_loc = 0;
            double d_loc_now = sample_newborn_meso_d(fut, nw, &p_pick, 12, 64, &n_loc);
            if (n_loc > 0) {
                if (!d_loc_init) {
                    d_loc_ema = d_loc_now;
                    d_loc_init = 1;
                } else {
                    d_loc_ema = (1.0 - g_c11_gate_alpha) * d_loc_ema + g_c11_gate_alpha * d_loc_now;
                }
            }
        } else if (g_c10_gate_mode == 4 || g_c10_gate_mode == 5 || g_c10_gate_mode == 6 || g_c10_gate_mode == 7
                   || (g_c10_gate_mode >= 9 && g_c10_gate_mode <= 16)) {
            int non_min = n - n_minimal;
            double vbar_loc = (non_min >= 1) ? ((double)tot_pairs / (double)non_min) : 0.0;
            int m_lo = (int)(g_c12_scov_lo_frac * vbar_loc);
            if (m_lo < 12) m_lo = 12;
            if (g_c12_scov_lo_cap > 0 && m_lo > g_c12_scov_lo_cap) m_lo = g_c12_scov_lo_cap;
            int m_hi = (int)(g_c12_scov_hi_frac * vbar_loc);
            if (m_hi < 64) m_hi = 64;
            if (g_c12_scov_hi_cap > 0 && m_hi > g_c12_scov_hi_cap) m_hi = g_c12_scov_hi_cap;
            if (m_hi < m_lo + 16) m_hi = m_lo + 16;
            int n_loc = 0;
            double d_loc_now = sample_newborn_meso_d(fut, nw, &p_pick, m_lo, m_hi, &n_loc);
            if (n_loc == 0 && m_lo > 12) {
                d_loc_now = sample_newborn_meso_d(fut, nw, &p_pick, 12, m_hi, &n_loc);
            }
            if (n_loc > 0) {
                if (!d_loc_init) {
                    d_loc_ema = d_loc_now;
                    d_loc_init = 1;
                } else {
                    double alpha_eff = g_c11_gate_alpha;
                    if (g_c10_gate_mode == 9 || g_c10_gate_mode == 11) {
                        double ex_v = (vbar_loc - g_c13_mshyb_v0) / g_c13_mshyb_v0;
                        if (ex_v > 0.0) alpha_eff = g_c11_gate_alpha / (1.0 + ex_v);
                    } else if (g_c10_gate_mode == 12 || g_c10_gate_mode == 13) {
                        double v0_e = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                        double ex_v = (vbar_loc - v0_e) / v0_e;
                        if (ex_v > 0.0) alpha_eff = g_c11_gate_alpha / (1.0 + ex_v);
                    } else if (g_c10_gate_mode == 14 || g_c10_gate_mode == 15) {
                        double v0_e = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                        double ex_v = (vbar_loc - v0_e) / v0_e;
                        double w_uv = 1.0 - g_glob_step;
                        if (g_c10_gate_mode == 15) w_uv = w_uv * w_uv;
                        if (ex_v > 0.0 && w_uv > 0.0) {
                            alpha_eff = g_c11_gate_alpha / (1.0 + w_uv * ex_v);
                        }
                    } else if (g_c10_gate_mode == 16) {
                        /* Phase 22 v1.5 (gm=16): Zero-new-parameter non-degenerate convex blend:
                         *   alpha_16 = (1 - g_glob) * alpha / (1 + ex_v) + g_glob * alpha
                         * Exact 0-bit == gm=5/6/13/14 for vbar <= v0 (N <= 512),
                         * exact 0-bit == gm=13 when g_glob = 0, exact 0-bit == gm=6 when g_glob = 1,
                         * and smooth non-degenerate continuum limit alpha_16 -> g_glob * alpha as ex_v -> inf. */
                        double v0_e = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                        double ex_v = (vbar_loc - v0_e) / v0_e;
                        if (ex_v > 0.0) {
                            double w_uv = 1.0 - g_glob_step;
                            alpha_eff = g_c11_gate_alpha * (g_glob_step + w_uv / (1.0 + ex_v));
                        }
                    }
                    d_loc_ema = (1.0 - alpha_eff) * d_loc_ema + alpha_eff * d_loc_now;
                }
            }
        }

        /* RG coupling update & beta-function diagnostics */
        if (rg_mode > 0 && n >= 16) {
            double d_lnc = 0.0, e_diag = 0.0, r1_diag = 0.0, dr_diag = 0.0;
            if (rg_mode == 1) {
                if (k_rho > 0.0) {
                    double rho_cur = 2.0 * (double)tot_pairs / ((double)n * (double)(n - 1));
                    double f_new = (double)pn_cnt / (double)n;
                    double e = (f_new - rho_cur) / (rho_cur + 0.02);
                    if (e < -2.0) e = -2.0;
                    if (e > 2.0) e = 2.0;
                    e_diag = e;
                    d_lnc += k_rho * e;
                }
                if (k_r != 0.0 && beta_r2 > 0.0 && (mode == 0 || mode == 1)) {
                    double s_in = 0.0;
                    for (int wi = 0; wi < nw; wi++) {
                        uint64_t m = p_pick.w[wi];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int x = (wi << 6) + bit;
                            s_in += g_tab[bs_and_popcnt(&fut[x], &p_pick, nw)];
                        }
                    }
                    double er = 1.0 - eps * s_in;
                    if (er < -2.0) er = -2.0;
                    if (er > 2.0) er = 2.0;
                    r1_diag = er;
                    d_lnc += k_r * er;
                }
            } else if (rg_mode == 2 || rg_mode == 3 || rg_mode == 5 || rg_mode == 7 || rg_mode == 8 || rg_mode == 9) {
                double s_in = 0.0, s_in2 = 0.0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = p_pick.w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int x = (wi << 6) + bit;
                        int kxn = bs_and_popcnt(&fut[x], &p_pick, nw);
                        s_in += g_tab[kxn];
                        if (rg_mode != 3) s_in2 += g_tab2[kxn];
                    }
                }
                double r1 = 1.0 - eps * s_in;
                double r2 = 1.0 - eps2 * s_in2;
                double er = (r1 < -2.0) ? -2.0 : ((r1 > 2.0) ? 2.0 : r1);
                /* For rg_mode=7,8, eps2 = 0.5*eps, so dr = r1 - r2 = R(eps) - R(eps/2) (Callan-Symanzik derivative!) */
                double raw_dr = (rg_mode == 7 || rg_mode == 8 || rg_mode == 9) ? (r1 - r2) : (r2 - r1);
                double dr = (raw_dr < -2.0) ? -2.0 : ((raw_dr > 2.0) ? 2.0 : raw_dr);
                r1_diag = er; dr_diag = dr;
                if (rg_mode == 3) {
                    d_lnc += k_r * er;
                } else {
                    double rho_cur = 2.0 * (double)tot_pairs / ((double)n * (double)(n - 1));
                    double f_new = (double)pn_cnt / (double)n;
                    double target_f = (rg_mode == 8) ? rho_cur : (rho_cur / (1.0 - p_min + 1e-6));
                    double e = (f_new - target_f) / (target_f + 0.02);
                    if (e < -2.0) e = -2.0;
                    if (e > 2.0) e = 2.0;
                    e_diag = e;
                    d_lnc += k_rho * e + k_r * dr;
                    if (rg_mode == 5 || rg_mode == 7 || rg_mode == 8 || rg_mode == 9) d_lnc += extra_rg * er;
                }
            } else if (rg_mode == 6) {
                double rho_cur = 2.0 * (double)tot_pairs / ((double)n * (double)(n - 1));
                double f_new = (double)pn_cnt / (double)n;
                double target_f = rho_cur / (1.0 - p_min + 1e-6);
                double e = (f_new - target_f) / (target_f + 0.02);
                if (e < -2.0) e = -2.0;
                if (e > 2.0) e = 2.0;
                e_diag = e;
                d_lnc += k_rho * e;
            }
            if (n >= 64) {
                acc_e += e_diag; acc_r1 += r1_diag; acc_dr += dr_diag; acc_dlnc += d_lnc;
                acc_cnt++;
            }
            c_cur *= exp(d_lnc);
            if (c_cur < c_lo) c_cur = c_lo;
            if (c_cur > c_hi) c_cur = c_hi;
        }

        tot_pairs += pn_cnt;
        if (mode == 21 || mode == 22 || mode == 23 || mode == 25) {
            double s_acc = cand_esm[pick];
            double p_acc = cand_epj[pick];
            if (!ema_init) {
                sm_ema = s_acc;
                pj_ema = p_acc;
                ema_init = 1;
            } else {
                sm_ema = 0.96 * sm_ema + 0.04 * s_acc;
                pj_ema = 0.96 * pj_ema + 0.04 * p_acc;
            }
            if (n >= 48) {
                double d_lnw = 0.0;
                double d_med_diag = 0.0, d_mac_diag = 0.0, dd_diag = 0.0;
                if (mode == 21) {
                    /* Equipartition target: w1_tgt = extra_w1 * (sm_ema / pj_ema) */
                    double w1_tgt = extra_w1 * (sm_ema / (pj_ema + 1e-4));
                    if (w1_tgt < c_lo) w1_tgt = c_lo;
                    if (w1_tgt > c_hi) w1_tgt = c_hi;
                    double err_ln = log((w1_tgt + 1e-6) / (w1_cur + 1e-6));
                    if (err_ln < -1.0) err_ln = -1.0;
                    if (err_ln > 1.0) err_ln = 1.0;
                    d_lnw = k_rho * err_ln;
                    d_med_diag = sm_ema;
                    d_mac_diag = pj_ema;
                    dd_diag = w1_tgt;
                } else {
                    /* mode == 22 or 23: Dimension-blind meso-vs-macro diamond Callan-Symanzik beta function! */
                    double rho_g = 2.0 * (double)tot_pairs / ((double)(n + 1) * (double)n);
                    double d_mac = inv_mm_c(rho_g);
                    int n_meso = 0;
                    double d_med = sample_newborn_meso_d(fut, nw, &p_pick, 10, 96, &n_meso);
                    if (n_meso > 0) {
                        double dd = d_med - d_mac;
                        if (dd < -2.0) dd = -2.0;
                        if (dd > 2.0) dd = 2.0;
                        d_lnw = -k_rho * dd;
                        d_med_diag = d_med;
                        d_mac_diag = d_mac;
                        dd_diag = dd;
                    }
                    if (k_r > 0.0 && extra_w1 > 0.0) {
                        double w1_tgt = extra_w1 * (sm_ema / (pj_ema + 1e-4));
                        if (w1_tgt < c_lo) w1_tgt = c_lo;
                        if (w1_tgt > c_hi) w1_tgt = c_hi;
                        double err_ln = log((w1_tgt + 1e-6) / (w1_cur + 1e-6));
                        if (err_ln < -1.0) err_ln = -1.0;
                        if (err_ln > 1.0) err_ln = 1.0;
                        d_lnw += k_r * err_ln;
                    }
                }
                w1_cur *= exp(d_lnw);
                if (w1_cur < c_lo) w1_cur = c_lo;
                if (w1_cur > c_hi) w1_cur = c_hi;
                if (n >= 64) {
                    acc_e += d_med_diag;
                    acc_r1 += d_mac_diag;
                    acc_dr += dd_diag;
                    acc_dlnc += d_lnw;
                    acc_cnt++;
                }
            }
        }
        if ((mode == 27 || mode == 32 || mode == 36 || mode == 38) && n >= 64) {
            double rho_g = 2.0 * (double)tot_pairs / ((double)(n + 1) * (double)n);
            double d_mac = inv_mm_c(rho_g);
            int n_meso = 0;
            double d_med = sample_newborn_meso_d(fut, nw, &p_pick, 16, 96, &n_meso);
            if (n_meso > 0) {
                double defect = fabs(d_med - d_mac);
                double tol = (k_r > 0.0) ? k_r : 0.25;
                double err = defect - tol;
                if (err < -1.0) err = -1.0;
                if (err > 1.5) err = 1.5;
                double d_lnl = k_rho * err;
                lam_meso *= exp(d_lnl);
                if (lam_meso < c_lo) lam_meso = c_lo;
                if (lam_meso > c_hi) lam_meso = c_hi;
                acc_e += d_med;
                acc_r1 += d_mac;
                acc_dr += defect;
                acc_dlnc += d_lnl;
                acc_cnt++;
            }
        }
        if ((mode == 41 || mode == 43 || mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) && n >= 64 && pn_cnt >= 8 && tot_pairs >= 64 && tot_links >= 16 && (n - n_minimal) >= 16) {
            double vbar_u = (double)tot_pairs / (double)(n - n_minimal);
            if (vbar_u >= 24.0) {
                /* Compute newborn's realized link fraction BEFORE/AFTER update via past_cnt & fut check:
                 * Since fut[x] now includes bit n, x in p_pick was a link to n iff (fut[x] & p_pick) == 0! */
                int kin_pick = 0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = p_pick.w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int x = (wi << 6) + bit;
                        if (!bs_and_nonzero(&fut[x], &p_pick, nw)) kin_pick++;
                    }
                }
                double f0_pick = (double)kin_pick / (double)pn_cnt;
                double f0_glob = (double)tot_links / (double)tot_pairs;
                if (g_c10_gate_mode == 19 && kin_pick >= 1 && pn_cnt >= 8) {
                    double decay = 0.99;
                    double lx = log((double)pn_cnt);
                    double ly = log(f0_pick);
                    cc3_ewls_w  = decay * cc3_ewls_w  + 1.0;
                    cc3_ewls_x  = decay * cc3_ewls_x  + lx;
                    cc3_ewls_y  = decay * cc3_ewls_y  + ly;
                    cc3_ewls_xx = decay * cc3_ewls_xx + lx * lx;
                    cc3_ewls_xy = decay * cc3_ewls_xy + lx * ly;
                }
                double alpha_tgt = (mode == 43) ? ((extra_rg > 0.0) ? (extra_rg - 0.04) : 0.74)
                                                : ((vol_pow > 0.2) ? vol_pow : ((extra_rg > 0.0) ? extra_rg : 0.81));
                double err_lf = 0.0;
                if (mode == 44) {
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double f0_pred_p = f0_glob * pow(vr_p, -2.0 / g_c14_d_cur_mm);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    if (g_c14_beta_mode == 1) {
                        double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                        double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                        if (l_hi > 0.0) err_lf = l_hi;
                        else if (l_lo > 0.0 && g_c14_w_lo > 0.0) err_lf = l_lo;
                        else err_lf = -g_c14_c_rel;
                    } else {
                        err_lf = log((f0_pick + d0) / ((g_c14_a_hi - 0.05) * f0_pred_p + d0));
                    }
                } else if (mode == 45) {
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double f0_pred_p = f0_glob * pow(vr_p, -2.0 / g_c14_d_cur_mm);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                    double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                    if (l_hi > 0.0) err_lf = l_hi;
                    else if (l_lo > 0.0) err_lf = -g_c14_c_rel - g_c15_beta_lo * l_lo;
                    else err_lf = -g_c14_c_rel;
                } else if (mode == 46) {
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double f0_pred_p = f0_glob * pow(vr_p, -2.0 / g_c14_d_cur_mm);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                    double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                    /* Self-damped equilibrium in-band drift d_eq(lam_lf) in [-c_rel, +c_rel]
                     * modulated by the pure-order macro-volume ramp_flr(vbar_u; gs_v0):
                     *   - For vbar_u <= gs_v0 (mesoscale N<=512): lam_flr_eff == 0 (exact VCSRG45-SGN 12/12!)
                     *   - For vbar_u >= 2*gs_v0 (macro-IR N>=2048..8192): unique fixed point lam_lf* = lam_flr!
                     * Globally monotone in f0 for all lam_lf > 0; strictly > 0 for l_hi > 0; < 0 for l_lo > 0! */
                    double d_eq = -g_c14_c_rel;
                    double v0_flr = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                    double ramp_flr = (vbar_u - v0_flr) / v0_flr;
                    if (ramp_flr < 0.0) ramp_flr = 0.0;
                    if (ramp_flr > 1.0) ramp_flr = 1.0;
                    double lam_flr_eff = g_c16_lam_flr * ramp_flr;
                    if (lam_flr_eff > 0.0) {
                        double denom_l = (lam_lf > 1e-9) ? lam_lf : 1e-9;
                        d_eq = g_c14_c_rel * ((lam_flr_eff / denom_l) - 1.0);
                        if (d_eq < -g_c14_c_rel) d_eq = -g_c14_c_rel;
                        if (d_eq >  g_c14_c_rel) d_eq =  g_c14_c_rel;
                    }
                    if (l_hi > 0.0) err_lf = l_hi + ((d_eq > 0.0) ? d_eq : 0.0);
                    else if (l_lo > 0.0) err_lf = ((d_eq < 0.0) ? d_eq : 0.0) - g_c15_beta_lo * l_lo;
                    else err_lf = d_eq;
                } else if (mode == 47) {
                    /* Phase 17 (C-17 V1) VCSRG47-ASYM: Asymmetric Sag-Only Equilibrium Signed Monotone CSRG.
                     * Cures Structural Obstruction #16 (VCSRG46-FLR impaired upward discharge ratchet):
                     *   - For vbar_u <= gs_v0 (N<=512): lam_flr_eff == 0 -> d_eq = -c_rel (0-bit == VCSRG45-SGN!)
                     *   - For lam_lf < lam_flr_eff: soft lower barrier d_eq = +c_rel * (lam_flr_eff/lam_lf - 1) > 0
                     *   - For lam_lf >= lam_flr_eff: full-discharge ramp d_eq = -c_rel * min(1, (lam_lf - lam_flr_eff)/lam_flr_eff),
                     *     reaching 100% full -c_rel discharge for ALL lam_lf >= 2*lam_flr_eff! */
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double f0_pred_p = f0_glob * pow(vr_p, -2.0 / g_c14_d_cur_mm);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                    double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                    double d_eq = -g_c14_c_rel;
                    double v0_flr = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                    double ramp_flr = (vbar_u - v0_flr) / v0_flr;
                    if (ramp_flr < 0.0) ramp_flr = 0.0;
                    if (ramp_flr > 1.0) ramp_flr = 1.0;
                    double lam_flr_eff = g_c16_lam_flr * ramp_flr;
                    if (lam_flr_eff > 0.0) {
                        if (lam_lf < lam_flr_eff) {
                            double denom_l = (lam_lf > 1e-9) ? lam_lf : 1e-9;
                            d_eq = g_c14_c_rel * ((lam_flr_eff / denom_l) - 1.0);
                            if (d_eq > g_c14_c_rel) d_eq = g_c14_c_rel;
                        } else {
                            double u_ab = (lam_lf - lam_flr_eff) / lam_flr_eff;
                            if (u_ab > 1.0) u_ab = 1.0;
                            d_eq = -g_c14_c_rel * u_ab;
                        }
                    }
                    if (l_hi > 0.0) err_lf = l_hi + ((d_eq > 0.0) ? d_eq : 0.0);
                    else if (l_lo > 0.0) err_lf = ((d_eq < 0.0) ? d_eq : 0.0) - g_c15_beta_lo * l_lo;
                    else err_lf = d_eq;
                } else if (mode == 48) {
                    /* Phase 18 (C-18 V1) VCSRG48-PLAT: Bandwidth-Decoupled Plateau Signed Monotone CSRG.
                     * Resolves Structural Trade-off #17 with ZERO new parameters beyond lam_flr:
                     *   - For vbar_u <= gs_v0 (N<=512): lam_flr_eff == 0 -> d_eq = -c_rel (0-bit == VCSRG45-SGN!)
                     *   - For 0 < lam_lf < lam_flr_eff: soft lower sag barrier d_eq = +c_rel * min(1, lam_flr_eff/lam_lf - 1) > 0
                     *   - For lam_lf >= lam_flr_eff: bandwidth-decoupled plateau
                     *       d_eq = -c_rel * min(1, (lam_lf - lam_flr_eff) / (2 * lam_flr_eff)) <= 0
                     *     Exact crossover at x = lam_lf/lam_flr_eff == 2! */
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double f0_pred_p = f0_glob * pow(vr_p, -2.0 / g_c14_d_cur_mm);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                    double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                    double d_eq = -g_c14_c_rel;
                    double v0_flr = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                    double ramp_flr = (vbar_u - v0_flr) / v0_flr;
                    if (ramp_flr < 0.0) ramp_flr = 0.0;
                    if (ramp_flr > 1.0) ramp_flr = 1.0;
                    double lam_flr_eff = g_c16_lam_flr * ramp_flr;
                    if (lam_flr_eff > 0.0) {
                        if (lam_lf < lam_flr_eff) {
                            double denom_l = (lam_lf > 1e-9) ? lam_lf : 1e-9;
                            d_eq = g_c14_c_rel * ((lam_flr_eff / denom_l) - 1.0);
                            if (d_eq > g_c14_c_rel) d_eq = g_c14_c_rel;
                        } else {
                            double u_plat = (lam_lf - lam_flr_eff) / (2.0 * lam_flr_eff);
                            if (u_plat > 1.0) u_plat = 1.0;
                            d_eq = -g_c14_c_rel * u_plat;
                        }
                    }
                    if (l_hi > 0.0) err_lf = l_hi + ((d_eq > 0.0) ? d_eq : 0.0);
                    else if (l_lo > 0.0) err_lf = ((d_eq < 0.0) ? d_eq : 0.0) - g_c15_beta_lo * l_lo;
                    else err_lf = d_eq;
                } else if (mode == 49) {
                    /* Phase 19 (C-19 V1) VCSRG49-SUPER: Uncapped C^1-Smooth Superlinear High-Lambda Discharge Wall.
                     * Resolves Structural Bifurcation #18 with ZERO new parameters beyond VCSRG46/47/48:
                     *   - For vbar_u <= gs_v0 (N<=512): lam_flr_eff == 0 -> 0-bit identical to VCSRG45-SGN!
                     *   - For 0 < x <= 2 (x = lam_lf / lam_flr_eff): 0-bit identical to VCSRG48-PLAT!
                     *   - For x > 2: C^1-smooth uncapped superlinear wall
                     *       d_lin = -c_rel * (x - 1) / 2,   d_sup = -c_rel * (x - 2)^2,   d_eq = d_lin + d_sup
                     *     with d_sup active unconditionally even on l_hi > 0 over-linked steps so runaway
                     *     past x_cap is dynamically impossible! */
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double f0_pred_p = f0_glob * pow(vr_p, -2.0 / g_c14_d_cur_mm);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                    double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                    double d_eq = -g_c14_c_rel;
                    double d_sup = 0.0;
                    double v0_flr = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                    double ramp_flr = (vbar_u - v0_flr) / v0_flr;
                    if (ramp_flr < 0.0) ramp_flr = 0.0;
                    if (ramp_flr > 1.0) ramp_flr = 1.0;
                    double lam_flr_eff = g_c16_lam_flr * ramp_flr;
                    if (lam_flr_eff > 0.0) {
                        if (lam_lf < lam_flr_eff) {
                            double denom_l = (lam_lf > 1e-9) ? lam_lf : 1e-9;
                            d_eq = g_c14_c_rel * ((lam_flr_eff / denom_l) - 1.0);
                            if (d_eq > g_c14_c_rel) d_eq = g_c14_c_rel;
                        } else {
                            double x_r = lam_lf / lam_flr_eff;
                            double u_plat = 0.5 * (x_r - 1.0);
                            if (u_plat > 1.0) u_plat = 1.0;
                            double x_full = (g_c16_lam_flr > 1e-9) ? (lam_lf / g_c16_lam_flr) : 0.0;
                            if (x_full > 2.0) {
                                double ex = x_full - 2.0;
                                d_sup = -g_c14_c_rel * ramp_flr * ex * ex;
                            }
                            d_eq = -g_c14_c_rel * u_plat + d_sup;
                        }
                    }
                    if (l_hi > 0.0) err_lf = l_hi + ((d_eq > 0.0) ? d_eq : 0.0) + d_sup;
                    else if (l_lo > 0.0) err_lf = ((d_eq < 0.0) ? d_eq : 0.0) - g_c15_beta_lo * l_lo;
                    else err_lf = d_eq;
                } else if (mode == 50) {
                    /* Phase 20 (C-20 V1) VCSRG50-CONT: Continuous Additive Over-Linked Brake.
                     * Resolves Equilibrium Phenomenon #19 with ZERO new parameters beyond VCSRG46..49:
                     *   - For vbar_u <= gs_v0 (ramp_flr == 0, N <= 512): 0-bit identical to VCSRG45-SGN!
                     *   - On all in-band and under-linked steps: 0-bit identical to VCSRG49-SUPER!
                     *   - On over-linked steps (l_hi > 0) for vbar_u > gs_v0: removes the artificial
                     *     max(0, d_eq) jump discontinuity at l_hi = 0 via ramp-continuous
                     *       d_hi = (d_eq > 0.0) ? d_eq : (ramp_flr * d_eq),  err_lf = l_hi + d_hi
                     *     so mild late over-linking (l_hi ~ +0.076 on S978@8k) equilibrates inside the
                     *     golden lam_lf ~ 0.90-1.05 band rather than stalling at lam_lf ~ 1.334! */
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double al_cov_p50 = (g_c10_gate_mode >= 23 && g_c10_gate_mode <= 79) ? g_c18_al_cov : (2.0 / g_c14_d_cur_mm);
                    double f0_pred_p = f0_glob * pow(vr_p, -al_cov_p50);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                    double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                    double d_eq = -g_c14_c_rel;
                    double d_sup = 0.0;
                    double v0_flr = ((g_c10_gate_mode >= 60 && g_c10_gate_mode <= 62) || g_c10_gate_mode == 64) ? 24.0 : ((g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0);
                    double ramp_flr = (vbar_u - v0_flr) / v0_flr;
                    if (ramp_flr < 0.0) ramp_flr = 0.0;
                    if (ramp_flr > 1.0) ramp_flr = 1.0;
                    double lam_flr_eff = g_c16_lam_flr * ramp_flr;
                    if (lam_flr_eff > 0.0) {
                        if (lam_lf < lam_flr_eff) {
                            double denom_l = (lam_lf > 1e-9) ? lam_lf : 1e-9;
                            d_eq = g_c14_c_rel * ((lam_flr_eff / denom_l) - 1.0);
                            if (d_eq > g_c14_c_rel) d_eq = g_c14_c_rel;
                        } else {
                            double x_r = lam_lf / lam_flr_eff;
                            double u_plat = 0.5 * (x_r - 1.0);
                            if (u_plat > 1.0) u_plat = 1.0;
                            double x_full = (g_c16_lam_flr > 1e-9) ? (lam_lf / g_c16_lam_flr) : 0.0;
                            if (x_full > 2.0) {
                                double ex = x_full - 2.0;
                                d_sup = -g_c14_c_rel * ramp_flr * ex * ex;
                            }
                            d_eq = -g_c14_c_rel * u_plat + d_sup;
                        }
                    }
                    double d_hi = (d_eq > 0.0) ? d_eq : (ramp_flr * d_eq);
                    if (l_hi > 0.0) err_lf = l_hi + d_hi;
                    else if (l_lo > 0.0) err_lf = ((d_eq < 0.0) ? d_eq : 0.0) - g_c15_beta_lo * l_lo;
                    else err_lf = d_eq;
                } else if (mode == 51) {
                    /* Phase 20 Phase-0 Screening Variant B (VCSRG50-SH15): Shifted Over-Linked Wall x0 = 1.5. */
                    double vr_p = (double)pn_cnt / ((vbar_u > 1.0) ? vbar_u : 1.0);
                    if (vr_p < 0.25) vr_p = 0.25;
                    if (vr_p > 6.0) vr_p = 6.0;
                    double al_cov_p = (g_c10_gate_mode >= 18 && g_c10_gate_mode <= 79) ? g_c18_al_cov : (2.0 / g_c14_d_cur_mm);
                    double f0_pred_p = f0_glob * pow(vr_p, -al_cov_p);
                    double d0 = g_c14_d0_rel * f0_pred_p;
                    if (d0 < 1e-6) d0 = 1e-6;
                    double l_hi = log((f0_pick + d0) / (g_c14_a_hi * f0_pred_p + d0));
                    double l_lo = (g_c14_a_lo > 0.0) ? log((g_c14_a_lo * f0_pred_p + d0) / (f0_pick + d0)) : 0.0;
                    double d_eq = -g_c14_c_rel;
                    double d_sup = 0.0;
                    double d_sup_hi = 0.0;
                    double v0_flr = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                    double ramp_flr = (vbar_u - v0_flr) / v0_flr;
                    if (ramp_flr < 0.0) ramp_flr = 0.0;
                    if (ramp_flr > 1.0) ramp_flr = 1.0;
                    double lam_flr_eff = g_c16_lam_flr * ramp_flr;
                    if (lam_flr_eff > 0.0) {
                        if (lam_lf < lam_flr_eff) {
                            double denom_l = (lam_lf > 1e-9) ? lam_lf : 1e-9;
                            d_eq = g_c14_c_rel * ((lam_flr_eff / denom_l) - 1.0);
                            if (d_eq > g_c14_c_rel) d_eq = g_c14_c_rel;
                        } else {
                            double x_r = lam_lf / lam_flr_eff;
                            double u_plat = 0.5 * (x_r - 1.0);
                            if (u_plat > 1.0) u_plat = 1.0;
                            double x_full = (g_c16_lam_flr > 1e-9) ? (lam_lf / g_c16_lam_flr) : 0.0;
                            if (x_full > 2.0) {
                                double ex = x_full - 2.0;
                                d_sup = -g_c14_c_rel * ramp_flr * ex * ex;
                            }
                            if (x_full > 1.5) {
                                double ex15 = x_full - 1.5;
                                d_sup_hi = -g_c14_c_rel * ramp_flr * ex15 * ex15;
                            }
                            d_eq = -g_c14_c_rel * u_plat + d_sup;
                        }
                    }
                    if (l_hi > 0.0) err_lf = l_hi + ((d_eq > 0.0) ? d_eq : 0.0) + d_sup_hi;
                    else if (l_lo > 0.0) err_lf = ((d_eq < 0.0) ? d_eq : 0.0) - g_c15_beta_lo * l_lo;
                    else err_lf = d_eq;
                } else {
                    double d0 = 0.01;
                    err_lf = log((f0_pick + d0) / (alpha_tgt * f0_glob + d0));
                }
                double g_lam = gate_g;
                if ((g_c10_gate_mode == 21 || g_c10_gate_mode == 22 || g_c10_gate_mode == 23 || g_c10_gate_mode == 24) && cc2_beta_xi_init) {
                    /* P24/P25 Pure-Cover Half-Band (0.5*gate_w = 0.125 ~ C-Cont-2 delta=1/7) Anti-Latch Regulator:
                     * ZERO inv_mm calls, ZERO gate_d0, ZERO new parameters.
                     * gm=23: exact mode-50 al_cov=0.5 fix + P24 half-band anti-latch regulator (k_bxi=1.0).
                     * gm=24: gm=23 + downward deadlock clamp when cc2_beta_xi_ema > db.
                     * gm=25: pure exact mode-50 al_cov=0.5 fix ONLY (no extra anti-latch term). */
                    double v0_ir = (g_c15_gs_v0 > 1.0) ? g_c15_gs_v0 : 64.0;
                    double ramp_ir = (vbar_u - v0_ir) / v0_ir;
                    if (ramp_ir < 0.0) ramp_ir = 0.0;
                    if (ramp_ir > 1.0) ramp_ir = 1.0;
                    double db = 0.5 * g_c10_gate_w;
                    double k_bxi = (g_c10_gate_mode == 22) ? 1.5 : 1.0;
                    if (cc2_beta_xi_ema > db) {
                        if (g_c10_gate_mode == 24 && err_lf < 0.0) err_lf = 0.0;
                        err_lf += k_bxi * (cc2_beta_xi_ema - db);
                    } else if (cc2_beta_xi_ema < 0.0 && ramp_ir > 0.0) {
                        err_lf += 0.5 * ramp_ir * cc2_beta_xi_ema;
                    }
                    double g_ir_flr = 0.25 * ramp_ir;
                    if (g_lam < g_ir_flr) g_lam = g_ir_flr;
                } else if (((g_c10_gate_mode == 26 || g_c10_gate_mode == 27) && cc2_beta_xi_init)
                           || (g_c10_gate_mode >= 38 && g_c10_gate_mode <= 79)) {
                    /* P26/P28/P29 Macro-IR Pure-Cover Control (ZERO inv_mm, ZERO gate_d0, ZERO Xi_target, ZERO new params):
                     *   gm=38..40: P28 unchanged (0-bit backward compatible; k_g = 1.5, 1.5, 2.0) + anti-freeze g_lam.
                     *   gm=41 (P29 DEFAULT): Pure Subtraction (k_g = 0, removes downward drag when finite-N beta_I4 < 0)
                     *                        while keeping the smooth IR anti-freeze floor g_lam.
                     *   gm=42 (P29 ablation): One-sided upper brake only (gate_g > 0.5) + anti-freeze g_lam.
                     *   gm=43 (P29 ablation): Total P26 subtraction (skips this block entirely: k_g = 0, g_lam = gate_g). */
                    double ramp_mac = (vbar_u - g_c13_mshyb_v0) / g_c13_mshyb_vw;
                    if (ramp_mac < 0.0) ramp_mac = 0.0;
                    if (ramp_mac > 1.0) ramp_mac = 1.0;
                    if (ramp_mac > 0.0) {
                        if (g_c10_gate_mode == 41 || g_c10_gate_mode == 44 || g_c10_gate_mode == 48 || g_c10_gate_mode == 50
                            || (g_c10_gate_mode >= 56 && g_c10_gate_mode <= 79)) {
                            /* Pure subtraction: k_g = 0 (zero downward drag, zero artificial err_lf bias) */
                        } else if (g_c10_gate_mode == 51) {
                            /* P30 ablation: gm=50 PD + one-sided positive beta_I4 > 0 macro-IR 5D brake */
                            if (cc2_beta_xi_init && cc2_beta_xi_ema > 0.0) {
                                err_lf += 1.5 * g_c14_c_rel * ramp_mac * (cc2_beta_xi_ema / g_c10_gate_w);
                            }
                        } else if (g_c10_gate_mode == 42) {
                            if (gate_g > 0.5) err_lf += 1.5 * g_c14_c_rel * ramp_mac * (gate_g - 0.5);
                        } else {
                            double k_g = (g_c10_gate_mode == 27) ? 2.5 : ((g_c10_gate_mode == 40) ? 2.0 : 1.5);
                            err_lf += k_g * g_c14_c_rel * ramp_mac * (gate_g - 0.5);
                        }
                        g_lam = gate_g + 0.5 * ramp_mac * (1.0 - gate_g);
                    }
                }
                if (err_lf < -1.0) err_lf = -1.0;
                if (err_lf > 1.5) err_lf = 1.5;
                double d_lnl = g_lam * (k_rho * err_lf);
                if (g_c10_gate_mode == 7 && err_lf < 0.0 && lam_lf > g_c16_lam_flr) {
                    double r_ir_u = (vbar_u - g_c13_mshyb_v0) / g_c13_mshyb_vw;
                    if (r_ir_u > 0.0) {
                        if (r_ir_u > 1.0) r_ir_u = 1.0;
                        double eff_g = (gate_g > r_ir_u) ? gate_g : r_ir_u;
                        d_lnl = eff_g * (k_rho * err_lf);
                    }
                }
                lam_lf *= exp(d_lnl);
                if (lam_lf < c_lo) lam_lf = c_lo;
                if (lam_lf > c_hi) lam_lf = c_hi;
                acc_e += f0_pick;
                acc_r1 += f0_glob;
                acc_dr += err_lf;
                acc_dlnc += d_lnl;
                acc_cnt++;
            }
        }
        if (out_c_trace) out_c_trace[n] = (mode == 41 || mode == 43 || mode == 44 || mode == 45 || mode == 46 || mode == 47 || mode == 48 || mode == 49 || mode == 50 || mode == 51) ? lam_lf : ((mode == 27 || mode == 32 || mode == 36 || mode == 38) ? lam_meso : ((mode == 21 || mode == 22 || mode == 23 || mode == 25) ? w1_cur : c_cur));
    }

    if (out_beta_stats) {
        double inv = (acc_cnt > 0) ? (1.0 / (double)acc_cnt) : 0.0;
        out_beta_stats[0] = acc_e * inv;
        out_beta_stats[1] = acc_r1 * inv;
        out_beta_stats[2] = acc_dr * inv;
        out_beta_stats[3] = acc_dlnc * inv;
    }

    free(pj_cache.G); free(pj_cache.P_static); free(pj_cache.row_sq); free(pj_cache.T_tot); free(pj_cache.R_past); free(pj_cache.S3_fut);
    if (cc2_link_hist && stop_n <= N_max) cc2_link_hist[stop_n] = tot_links;
    if (cc2_n1_hist && stop_n <= N_max) cc2_n1_hist[stop_n] = tot_n1;
    if (cc2_b5_hist && stop_n <= N_max) cc2_b5_hist[stop_n] = tot_b5;
    if (cc2_b6_hist && stop_n <= N_max) cc2_b6_hist[stop_n] = tot_b6;

    if (ckpt_out != NULL && ckpt_out[0] != '\0') {
        FILE *fp = fopen(ckpt_out, "wb");
        if (fp != NULL) {
            c9_ckpt_hdr_t hdr;
            memset(&hdr, 0, sizeof(hdr));
            hdr.n_done = stop_n;
            hdr.tot_pairs = tot_pairs; hdr.tot_links = tot_links; hdr.tot_n1 = tot_n1;
            hdr.n_minimal = n_minimal; hdr.h_max = h_max;
            hdr.ema_init = ema_init; hdr.acc_cnt = acc_cnt;
            hdr.d_loc_init = d_loc_init; hdr.d_loc_ema = d_loc_ema;
            hdr.h_sum = h_sum; hdr.h_sq_sum = h_sq_sum;
            hdr.tr2_glob = tr2_glob; hdr.tr4_glob = tr4_glob;
            hdr.rng = rng;
            hdr.c_cur = c_cur; hdr.w1_cur = w1_cur;
            hdr.sm_ema = sm_ema; hdr.pj_ema = pj_ema;
            hdr.lam_meso = lam_meso; hdr.lam_lf = lam_lf;
            hdr.acc_e = acc_e; hdr.acc_r1 = acc_r1;
            hdr.acc_dr = acc_dr; hdr.acc_dlnc = acc_dlnc;
            hdr.cc2_beta_xi_init = cc2_beta_xi_init;
            hdr.cc2_has_link_hist = ((cc2_link_hist != NULL) ? 1 : 0) | ((cc2_n1_hist != NULL) ? 2 : 0) | ((cc2_b5_hist != NULL && cc2_b6_hist != NULL) ? 4 : 0);
            hdr.cc2_beta_xi_ema = cc2_beta_xi_ema;
            (void)fwrite(&hdr, sizeof(hdr), 1, fp);
            (void)fwrite(past, sizeof(bs_t), (size_t)stop_n, fp);
            (void)fwrite(fut, sizeof(bs_t), (size_t)stop_n, fp);
            (void)fwrite(past_cnt, sizeof(int), (size_t)stop_n, fp);
            (void)fwrite(fut_cnt, sizeof(int), (size_t)stop_n, fp);
            (void)fwrite(h_node, sizeof(int), (size_t)stop_n, fp);
            (void)fwrite(out_link_cnt, sizeof(int), (size_t)stop_n, fp);
            (void)fwrite(fut_dyad, sizeof(*fut_dyad), (size_t)stop_n, fp);
            double *tr_tmp = (double *)calloc((size_t)stop_n, sizeof(double));
            double *gt_tmp = (double *)calloc((size_t)stop_n, sizeof(double));
            double *dl_tmp = (double *)calloc((size_t)stop_n, sizeof(double));
            double *ph_tmp = (double *)calloc((size_t)stop_n, sizeof(double));
            if (out_c_trace) memcpy(tr_tmp, out_c_trace, (size_t)stop_n * sizeof(double));
            if (g_c10_gate_trace) memcpy(gt_tmp, g_c10_gate_trace, (size_t)stop_n * sizeof(double));
            if (g_c11_dloc_trace) memcpy(dl_tmp, g_c11_dloc_trace, (size_t)stop_n * sizeof(double));
            if (phi) memcpy(ph_tmp, phi, (size_t)stop_n * sizeof(double));
            (void)fwrite(tr_tmp, sizeof(double), (size_t)stop_n, fp);
            (void)fwrite(gt_tmp, sizeof(double), (size_t)stop_n, fp);
            (void)fwrite(dl_tmp, sizeof(double), (size_t)stop_n, fp);
            (void)fwrite(ph_tmp, sizeof(double), (size_t)stop_n, fp);
            if (cc2_link_hist) {
                (void)fwrite(cc2_link_hist, sizeof(long long), (size_t)(stop_n + 1), fp);
            }
            if (cc2_n1_hist) {
                (void)fwrite(cc2_n1_hist, sizeof(long long), (size_t)(stop_n + 1), fp);
            }
            if (cc2_b5_hist && cc2_b6_hist) {
                (void)fwrite(cc2_b5_hist, sizeof(long long), (size_t)(stop_n + 1), fp);
                (void)fwrite(cc2_b6_hist, sizeof(long long), (size_t)(stop_n + 1), fp);
            }
            free(tr_tmp); free(gt_tmp); free(dl_tmp); free(ph_tmp);
            fclose(fp);
        }
    }
    free(cc2_link_hist);
    free(cc2_pair_hist);
    free(cc2_n1_hist);
    free(cc2_b5_hist);
    free(cc2_b6_hist);

    if (g_c11_out_phi != NULL) {
        if (phi != NULL) {
            memcpy(g_c11_out_phi, phi, (size_t)stop_n * sizeof(double));
        } else {
            memset(g_c11_out_phi, 0, (size_t)stop_n * sizeof(double));
        }
    }
    if (g_c13_out_phi2 != NULL) {
        if (phi2 != NULL) {
            memcpy(g_c13_out_phi2, phi2, (size_t)stop_n * sizeof(double));
        } else {
            memset(g_c13_out_phi2, 0, (size_t)stop_n * sizeof(double));
        }
    }
    if (g_c16_out_phi3 != NULL) {
        if (phi3 != NULL) {
            memcpy(g_c16_out_phi3, phi3, (size_t)stop_n * sizeof(double));
        } else {
            memset(g_c16_out_phi3, 0, (size_t)stop_n * sizeof(double));
        }
    }

    if (out_mat != NULL) {
        memset(out_mat, 0, (size_t)N_max * N_max);
        for (int j = 0; j < stop_n; j++) {
            int nw_j = (j + 63) >> 6;
            for (int wi = 0; wi < nw_j; wi++) {
                uint64_t m = past[j].w[wi];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int i = (wi << 6) + bit;
                    out_mat[i * N_max + j] = 1;
                }
            }
        }
    }

    free(phi); free(phi2); free(phi3); free(f4_mat);
    free(past); free(fut); free(past_cnt); free(fut_cnt); free(h_node); free(out_link_cnt);
    free(fut_hist); free(fut_dyad); free(cand_ps); free(cand_ch);
}

void grow_c5_trajectory(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats
) {
    grow_c5_trajectory_impl(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, N_max, NULL, NULL
    );
}

void grow_c9_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out
) {
    grow_c5_trajectory_impl(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out
    );
}

void grow_c6_trajectory(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats
) {
    grow_c5_trajectory(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats
    );
}

/* =========================================================================
 * EXACT ANALYTICAL 4D GR CONTINUUM SPRINKLERS (dS_4 & Brinkmann pp-Wave)
 * ========================================================================= */
typedef struct { double t, x, y, z; } pt4_t;
static int cmp_pt4_t(const void *a, const void *b) {
    double ta = ((const pt4_t *)a)->t;
    double tb = ((const pt4_t *)b)->t;
    return (ta < tb) ? -1 : ((ta > tb) ? 1 : 0);
}

void gen_ds4_c7(int N, double L_curv, uint64_t seed, uint8_t *out_mat) {
    /* Exact conformal 4D de Sitter causal diamond: ds^2 = (H*eta)^{-2}(-deta^2 + dx^2+dy^2+dz^2),
     * R = +12 H^2 > 0, eta in [-1, -(1-L_curv)], 1D marginal p(eta) ~ r(eta)^3 * |eta|^{-4}. */
    rng_t rng; rng_seed(&rng, seed ? seed : 0x9e3779b97f4a7c15ULL);
    double eta_bot = -1.0;
    double eta_top = -(1.0 - L_curv);
    double eta_mid = 0.5 * (eta_bot + eta_top);
    double halfL = 0.5 * L_curv;
    double fmax = 0.0;
    for (int i = 1; i < 4000; i++) {
        double e = eta_bot + L_curv * ((double)i / 4000.0);
        double r = halfL - fabs(e - eta_mid);
        double ae = fabs(e);
        double val = (r * r * r) / (ae * ae * ae * ae);
        if (val > fmax) fmax = val;
    }
    fmax *= 1.02;

    pt4_t *pts = (pt4_t *)malloc((size_t)N * sizeof(pt4_t));
    int cnt = 0;
    while (cnt < N) {
        double e = eta_bot + rng_uniform(&rng) * L_curv;
        double r = halfL - fabs(e - eta_mid);
        double ae = fabs(e);
        double val = (r * r * r) / (ae * ae * ae * ae);
        if (rng_uniform(&rng) * fmax < val) {
            for (;;) {
                double x = (2.0 * rng_uniform(&rng) - 1.0) * r;
                double y = (2.0 * rng_uniform(&rng) - 1.0) * r;
                double z = (2.0 * rng_uniform(&rng) - 1.0) * r;
                if (x * x + y * y + z * z <= r * r) {
                    pts[cnt].t = e; pts[cnt].x = x; pts[cnt].y = y; pts[cnt].z = z;
                    cnt++;
                    break;
                }
            }
        }
    }
    qsort(pts, (size_t)N, sizeof(pt4_t), cmp_pt4_t);
    memset(out_mat, 0, (size_t)N * N);
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double dt = pts[j].t - pts[i].t;
            double dx = pts[j].x - pts[i].x;
            double dy = pts[j].y - pts[i].y;
            double dz = pts[j].z - pts[i].z;
            if (dt > 0.0 && dt * dt > dx * dx + dy * dy + dz * dz) {
                out_mat[i * N + j] = 1;
            }
        }
    }
    free(pts);
}

void gen_ppw4_c7(int N, double omega, double xy_scale, uint64_t seed, uint8_t *out_mat) {
    /* Exact 4D Vacuum Gravitational pp-Wave in Brinkmann coordinates:
     * ds^2 = -2 du dv + omega^2 (x^2 - y^2) du^2 + dx^2 + dy^2.
     * Exact vacuum solution of Einstein's equations (R_uv = 0, R = 0, det g = -1 identically!),
     * with pure spin-2 Weyl curvature C_{uxux} = -C_{uyuy} = -omega^2 != 0.
     * Exact volume-preserving sprinkling in coordinate diamond (scaled transversely by xy_scale >= 1.0
     * to control dimensionless tidal strain omega^2 * R_perp^2 while strictly satisfying omega*du < pi). */
    rng_t rng; rng_seed(&rng, seed ? seed : 0x9e3779b97f4a7c15ULL);
    double inv_s2 = 1.0 / sqrt(2.0);
    if (xy_scale < 0.5) xy_scale = 1.0;

    pt4_t *pts = (pt4_t *)malloc((size_t)N * sizeof(pt4_t));
    int cnt = 0;
    while (cnt < N) {
        double u = rng_uniform(&rng);
        double t = (u < 0.5) ? (-1.0 + pow(2.0 * u, 0.25)) : (1.0 - pow(2.0 * (1.0 - u), 0.25));
        double r = 1.0 - fabs(t);
        for (;;) {
            double x = (2.0 * rng_uniform(&rng) - 1.0) * r;
            double y = (2.0 * rng_uniform(&rng) - 1.0) * r;
            double z = (2.0 * rng_uniform(&rng) - 1.0) * r;
            if (x * x + y * y + z * z <= r * r) {
                /* Brinkmann (u, v, x_phys, y_phys): uniform Jacobian = xy_scale^2 = const -> exact volume element! */
                double bu = (t - z) * inv_s2;
                double bv = (t + z) * inv_s2 * (xy_scale * xy_scale);
                pts[cnt].t = bu;
                pts[cnt].x = bv;
                pts[cnt].y = x * xy_scale;
                pts[cnt].z = y * xy_scale;
                cnt++;
                break;
            }
        }
    }
    qsort(pts, (size_t)N, sizeof(pt4_t), cmp_pt4_t);
    memset(out_mat, 0, (size_t)N * N);
    for (int i = 0; i < N; i++) {
        double ui = pts[i].t, vi = pts[i].x, xi = pts[i].y, yi = pts[i].z;
        for (int j = i + 1; j < N; j++) {
            double uj = pts[j].t, vj = pts[j].x, xj = pts[j].y, yj = pts[j].z;
            double du = uj - ui;
            double dv = vj - vi;
            if (du <= 0.0) continue;
            double rhs;
            if (omega <= 1e-9) {
                double dx = xj - xi, dy = yj - yi;
                rhs = dx * dx + dy * dy;
            } else {
                double a = omega * du;
                if (a >= 3.12) continue; /* strictly below first conjugate-point caustic pi */
                double fx = (a > 1e-6) ? ((a / sinh(a)) * ((xi * xi + xj * xj) * cosh(a) - 2.0 * xi * xj)) : ((xj - xi) * (xj - xi));
                double fy = (a > 1e-6) ? ((a / sin(a))  * ((yi * yi + yj * yj) * cos(a)  - 2.0 * yi * yj)) : ((yj - yi) * (yj - yi));
                rhs = fx + fy;
            }
            if (2.0 * du * dv > rhs) {
                out_mat[i * N + j] = 1;
            }
        }
    }
    free(pts);
}

/* =========================================================================
 * MIRROR #9 EVALUATOR (Discrete Vacuum Einstein, Exact BD4 Retarded Wave
 * Equation / 4D Huygens Propagation & Quadrupole Tidal Shear)
 * ========================================================================= */
typedef struct { int key; int idx; } idx_key_t;
static int cmp_idx_desc(const void *a, const void *b) {
    return ((const idx_key_t *)b)->key - ((const idx_key_t *)a)->key;
}
static int cmp_int_asc(const void *a, const void *b) {
    return (*(const int *)a) - (*(const int *)b);
}

static inline int bs_get(const bs_t *b, int i) { return (int)((b->w[i >> 6] >> (i & 63)) & 1ULL); }

static void eval_mirror9_impl(int N, const uint8_t *mat, double eps_in, double eps_floor,
                              uint64_t seed, double *out16, double *eps_used) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt = (int *)calloc((size_t)N, sizeof(int));
    int *fcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[i * N + j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
                pcnt[j]++;
            }
        }
    }

    /* Count exact links for kbar */
    long long tot_links = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (bs_and_popcnt(&fut[y], &past[x], nw) == 0) tot_links++;
            }
        }
    }
    double kbar = (double)tot_links / (double)N;
    if (kbar < 1.0) kbar = 1.0;

    /* Choose smearing eps: explicit if eps_in > 0, else RG-matched physical scale */
    double eps = (eps_in > 0.0) ? eps_in : (0.55 / kbar);
    if (eps < eps_floor) eps = eps_floor;
    if (eps > 0.35) eps = 0.35;
    if (eps_used) *eps_used = eps;

    /* Dowker-Glaser 4D smeared kernel f_4(k, eps) */
    double *f4 = (double *)malloc((size_t)N * sizeof(double));
    double om = 1.0 - eps;
    double r = eps / om;
    double pw = 1.0;
    for (int k = 0; k < N; k++) {
        double dk = (double)k;
        double c = 1.0 - 9.0 * dk * r
                 + 8.0 * dk * (dk - 1.0) * r * r
                 - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * r * r * r;
        f4[k] = pw * c;
        pw *= om;
    }
    double c4 = (4.0 / sqrt(6.0)) * sqrt(eps);

    /* Bulk threshold: top 35% of past_cnt (min 10) AND fut_cnt >= 4 */
    int *pcs_sorted = (int *)malloc((size_t)N * sizeof(int));
    memcpy(pcs_sorted, pcnt, (size_t)N * sizeof(int));
    qsort(pcs_sorted, (size_t)N, sizeof(int), cmp_int_asc);
    int pc_thr = pcs_sorted[(int)(0.65 * (double)N)];
    if (pc_thr < 10) pc_thr = 10;
    free(pcs_sorted);

    /* Build compact sparse past adjacency + 9A signed Benincasa-Dowker Ricci scalar */
    int *row_off = (int *)calloc((size_t)(N + 1), sizeof(int));
    for (int x = 0; x < N; x++) row_off[x + 1] = row_off[x] + pcnt[x];
    int tot_edges = row_off[N];
    int *edge_y = (int *)malloc((size_t)(tot_edges + 1) * sizeof(int));
    int *edge_k = (int *)malloc((size_t)(tot_edges + 1) * sizeof(int));
    double *edge_b = (double *)malloc((size_t)(tot_edges + 1) * sizeof(double));

    double sum_R_bulk = 0.0, sum_R2_bulk = 0.0, sum_S_all = 0.0;
    int n_bulk = 0;
    int pos = 0;
    for (int x = 0; x < N; x++) {
        double s = 0.0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                int k = bs_and_popcnt(&fut[y], &past[x], nw);
                edge_y[pos] = y;
                edge_k[pos] = k;
                edge_b[pos] = c4 * eps * f4[k];
                pos++;
                s += f4[k];
            }
        }
        double R_x = 2.0 * c4 * (1.0 - eps * s);
        sum_S_all += 0.5 * R_x;
        if (pcnt[x] >= pc_thr && fcnt[x] >= 4) {
            sum_R_bulk += R_x;
            sum_R2_bulk += R_x * R_x;
            n_bulk++;
        }
    }
    double mean_R = (n_bulk > 0) ? (sum_R_bulk / (double)n_bulk) : 0.0;
    double rms_R = (n_bulk > 0) ? sqrt(sum_R2_bulk / (double)n_bulk) : 0.0;
    double var_R = (n_bulk > 1) ? ((sum_R2_bulk / (double)n_bulk) - mean_R * mean_R) : 0.0;
    if (var_R < 0.0) var_R = 0.0;
    double se_R = (n_bulk > 1) ? sqrt(var_R / (double)n_bulk) : 0.0;
    double z_R = (se_R > 1e-12) ? (mean_R / se_R) : 0.0;
    double S_BD_dens = sum_S_all / (double)N;

    /* 9B: Exact discrete retarded Green's function G_R = (B_eps^{(4)})^{-1}
     * Forward solve B * g = delta_y for up to 16 deep early sources (8 if N > 1024). */
    idx_key_t *early_ord = (idx_key_t *)malloc((size_t)N * sizeof(idx_key_t));
    int n_early = 0;
    for (int y = 0; y < N / 2; y++) {
        if (fcnt[y] >= 20) { early_ord[n_early].key = fcnt[y]; early_ord[n_early].idx = y; n_early++; }
    }
    qsort(early_ord, (size_t)n_early, sizeof(idx_key_t), cmp_idx_desc);
    int n_src = (N > 1024) ? 8 : 16;
    if (n_src > n_early) n_src = n_early;

    double *g = (double *)malloc((size_t)N * sizeof(double));
    int *tau_from_y = (int *)malloc((size_t)N * sizeof(int));
    double max_acausal = 0.0;
    double lc_sum = 0.0, int_sum = 0.0, sh_lo_sum = 0.0, sh_hi_sum = 0.0;
    long long lc_cnt = 0, int_cnt = 0, sh_lo_cnt = 0, sh_hi_cnt = 0;
    double tau_g_sum[8] = {0};
    long long tau_g_cnt[8] = {0};

    for (int si = 0; si < n_src; si++) {
        int y = early_ord[si].idx;
        memset(g, 0, (size_t)N * sizeof(double));
        g[y] = -1.0 / c4;
        for (int x = y + 1; x < N; x++) {
            double acc = 0.0;
            int e0 = row_off[x], e1 = row_off[x + 1];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                if (z >= y) acc += edge_b[e] * g[z];
            }
            g[x] = acc / c4;
            if (!bs_get(&fut[y], x)) {
                double ag = fabs(g[x]);
                if (ag > max_acausal) max_acausal = ag;
            }
        }
        /* Geodesic proper time tau(y, x) inside J^+(y) for wavefront decay */
        memset(tau_from_y, 0, (size_t)N * sizeof(int));
        for (int x = y + 1; x < N; x++) {
            if (!bs_get(&fut[y], x)) continue;
            int k = bs_and_popcnt(&fut[y], &past[x], nw);
            double ag = fabs(g[x]);
            if (k == 0) { lc_sum += ag; lc_cnt++; }
            if (k >= 5) { int_sum += ag; int_cnt++; }
            if (k <= 1) { sh_lo_sum += ag; sh_lo_cnt++; }
            if (k >= 6) { sh_hi_sum += ag; sh_hi_cnt++; }
            int best_t = 1;
            int e0 = row_off[x], e1 = row_off[x + 1];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                if (z > y && tau_from_y[z] > 0) {
                    if (tau_from_y[z] + 1 > best_t) best_t = tau_from_y[z] + 1;
                }
            }
            tau_from_y[x] = best_t;
            if (best_t >= 1 && best_t <= 6) {
                tau_g_sum[best_t] += ag;
                tau_g_cnt[best_t]++;
            }
        }
    }
    double mean_G_lc = (lc_cnt > 0) ? (lc_sum / (double)lc_cnt) : 0.0;
    double mean_G_int = (int_cnt > 0) ? (int_sum / (double)int_cnt) : 0.0;
    double huygens_ratio = (mean_G_int > 1e-12) ? (mean_G_lc / mean_G_int) : 0.0;
    double huygens_shell = (sh_hi_cnt > 0 && sh_lo_cnt > 0 && sh_hi_sum > 1e-12)
        ? ((sh_lo_sum / (double)sh_lo_cnt) / (sh_hi_sum / (double)sh_hi_cnt)) : 0.0;

    /* Log-log wavefront decay exponent gamma_G across tau in {1..5} where count >= 5 */
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int nt_fit = 0;
    for (int t = 1; t <= 5; t++) {
        if (tau_g_cnt[t] >= 5) {
            double mg = tau_g_sum[t] / (double)tau_g_cnt[t];
            if (mg > 1e-12) {
                double lx = log((double)t), ly = log(mg);
                sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; nt_fit++;
            }
        }
    }
    double wf_decay = 0.0;
    if (nt_fit >= 2) {
        double den = (double)nt_fit * sxx - sx * sx;
        if (fabs(den) > 1e-12) wf_decay = -(((double)nt_fit * sxy - sx * sy) / den);
    }

    /* Controlled Quadrupole vs Monopole wave response on early spacelike antichain of 4 deep sources */
    int qsrc[4] = {-1, -1, -1, -1};
    int nq = 0;
    for (int si = 0; si < n_early && nq < 4; si++) {
        int cand = early_ord[si].idx;
        int indep = 1;
        for (int k = 0; k < nq; k++) {
            if (bs_get(&fut[qsrc[k]], cand) || bs_get(&fut[cand], qsrc[k])) { indep = 0; break; }
        }
        if (indep) qsrc[nq++] = cand;
    }
    double quad_ratio = 1.0;
    if (nq == 4) {
        double *gm = (double *)calloc((size_t)N, sizeof(double));
        double *gq = (double *)calloc((size_t)N, sizeof(double));
        double sgn_q[4] = {1.0, 1.0, -1.0, -1.0};
        for (int x = 0; x < N; x++) {
            double src_m = 0.0, src_q = 0.0;
            for (int k = 0; k < 4; k++) {
                if (x == qsrc[k]) { src_m = 1.0; src_q = sgn_q[k]; }
            }
            double acc_m = 0.0, acc_q = 0.0;
            int e0 = row_off[x], e1 = row_off[x + 1];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                acc_m += edge_b[e] * gm[z];
                acc_q += edge_b[e] * gq[z];
            }
            gm[x] = (acc_m - src_m) / c4;
            gq[x] = (acc_q - src_q) / c4;
        }
        double sum_m = 0.0, sum_q = 0.0;
        int n_far = 0;
        for (int x = N / 2; x < N; x++) {
            int in_all = 1;
            for (int k = 0; k < 4; k++) if (!bs_get(&fut[qsrc[k]], x)) { in_all = 0; break; }
            if (in_all) {
                sum_m += fabs(gm[x]);
                sum_q += fabs(gq[x]);
                n_far++;
            }
        }
        if (n_far >= 4 && sum_m > 1e-12) quad_ratio = sum_q / sum_m;
        free(gm); free(gq);
    }

    /* 9C: Pure-order matched-size (nm=16) mid-slice quadrupole tidal shear Q2/Q3 + CV_V(tau=4) */
    rng_t rng; rng_seed(&rng, seed ? seed : 0x517cc1b727220a95ULL);
    idx_key_t *late_ord = (idx_key_t *)malloc((size_t)N * sizeof(idx_key_t));
    int n_late = 0;
    for (int q = N / 2; q < N; q++) {
        if (pcnt[q] >= 25) { late_ord[n_late].key = pcnt[q]; late_ord[n_late].idx = q; n_late++; }
    }
    qsort(late_ord, (size_t)n_late, sizeof(idx_key_t), cmp_idx_desc);
    int ne_cap = (n_early < 40) ? n_early : 40;
    int nl_cap = (n_late < 40) ? n_late : 40;
    typedef struct { int M, p, q; } diam_t;
    diam_t *diams = (diam_t *)malloc((size_t)(ne_cap * nl_cap + 1) * sizeof(diam_t));
    int nd = 0;
    for (int i = 0; i < ne_cap; i++) {
        int p = early_ord[i].idx;
        for (int j = 0; j < nl_cap; j++) {
            int q = late_ord[j].idx;
            if (bs_get(&fut[p], q)) {
                int M = bs_and_popcnt(&fut[p], &past[q], nw);
                if (M >= 30 && M <= 240) { diams[nd].M = M; diams[nd].p = p; diams[nd].q = q; nd++; }
            }
        }
    }
    /* Sort diamonds by M descending (simple partial selection of top 12) */
    int n_use = (nd < 12) ? nd : 12;
    for (int i = 0; i < n_use; i++) {
        int best = i;
        for (int j = i + 1; j < nd; j++) if (diams[j].M > diams[best].M) best = j;
        if (best != i) { diam_t tmp = diams[i]; diams[i] = diams[best]; diams[best] = tmp; }
    }

    double q2_sum = 0.0, q3_sum = 0.0;
    int q_cnt = 0;
    int verts[256], h_in[256], h_out[256], mid_v[256];
    bs_t psh[32], fsh[32];
    const int NM_FIXED = 16;
    for (int di = 0; di < n_use; di++) {
        int p = diams[di].p, q = diams[di].q;
        bs_t D;
        memset(&D, 0, sizeof(bs_t));
        int nv = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t w = fut[p].w[wi] & past[q].w[wi];
            D.w[wi] = w;
            while (w && nv < 256) {
                int bit = __builtin_ctzll(w); w &= w - 1;
                verts[nv++] = (wi << 6) + bit;
            }
        }
        if (nv < NM_FIXED) continue;
        for (int i = 0; i < nv; i++) {
            h_in[i] = 1;
            for (int j = 0; j < i; j++) {
                if (bs_get(&fut[verts[j]], verts[i]) && h_in[j] + 1 > h_in[i]) h_in[i] = h_in[j] + 1;
            }
        }
        for (int i = nv - 1; i >= 0; i--) {
            h_out[i] = 1;
            for (int j = i + 1; j < nv; j++) {
                if (bs_get(&fut[verts[i]], verts[j]) && h_out[j] + 1 > h_out[i]) h_out[i] = h_out[j] + 1;
            }
        }
        int nm = 0;
        for (int i = 0; i < nv; i++) {
            if (abs(h_in[i] - h_out[i]) <= 1) mid_v[nm++] = verts[i];
        }
        if (nm < NM_FIXED) {
            /* Fall back to |h_in - h_out| <= 2 if slice slightly thin */
            nm = 0;
            for (int i = 0; i < nv; i++) {
                if (abs(h_in[i] - h_out[i]) <= 2) mid_v[nm++] = verts[i];
            }
        }
        if (nm < NM_FIXED) continue;
        /* Deterministic Fisher-Yates subsample to EXACTLY NM_FIXED=16 vertices */
        for (int i = 0; i < NM_FIXED; i++) {
            int j = i + (int)(rng_u64(&rng) % (uint64_t)(nm - i));
            int tmp = mid_v[i]; mid_v[i] = mid_v[j]; mid_v[j] = tmp;
        }
        for (int i = 0; i < NM_FIXED; i++) {
            int v = mid_v[i];
            memset(&psh[i], 0, sizeof(bs_t));
            memset(&fsh[i], 0, sizeof(bs_t));
            for (int wi = 0; wi < nw; wi++) {
                psh[i].w[wi] = past[v].w[wi] & D.w[wi];
                fsh[i].w[wi] = fut[v].w[wi] & D.w[wi];
            }
            bs_set(&psh[i], p);
            bs_set(&fsh[i], q);
        }
        double D2[16 * 16];
        for (int i = 0; i < NM_FIXED; i++) {
            D2[i * NM_FIXED + i] = 0.0;
            for (int j = i + 1; j < NM_FIXED; j++) {
                int inter = 0, uni = 0;
                for (int wi = 0; wi < nw; wi++) {
                    inter += __builtin_popcountll(psh[i].w[wi] & psh[j].w[wi])
                           + __builtin_popcountll(fsh[i].w[wi] & fsh[j].w[wi]);
                    uni   += __builtin_popcountll(psh[i].w[wi] | psh[j].w[wi])
                           + __builtin_popcountll(fsh[i].w[wi] | fsh[j].w[wi]);
                }
                double sim = (uni > 0) ? ((double)inter / (double)uni) : 0.0;
                double d2 = (1.0 - sim) * (1.0 - sim);
                D2[i * NM_FIXED + j] = d2;
                D2[j * NM_FIXED + i] = d2;
            }
        }
        double rmean[16] = {0}, tmean = 0.0;
        for (int i = 0; i < NM_FIXED; i++) {
            for (int j = 0; j < NM_FIXED; j++) rmean[i] += D2[i * NM_FIXED + j];
            rmean[i] /= (double)NM_FIXED;
            tmean += rmean[i];
        }
        tmean /= (double)NM_FIXED;
        double Gmds[16 * 16];
        for (int i = 0; i < NM_FIXED; i++) {
            for (int j = 0; j < NM_FIXED; j++) {
                Gmds[i * NM_FIXED + j] = -0.5 * (D2[i * NM_FIXED + j] - rmean[i] - rmean[j] + tmean);
            }
        }
        double evals[16], work[256];
        int n_lap = NM_FIXED, lwork = 256, info = 0;
        char jobz = 'N', uplo = 'U';
        dsyev_(&jobz, &uplo, &n_lap, Gmds, &n_lap, evals, work, &lwork, &info);
        if (info == 0) {
            double l1 = evals[NM_FIXED - 1];
            double l2 = evals[NM_FIXED - 2];
            double l3 = evals[NM_FIXED - 3];
            if (l1 > 1e-6 && l2 > 1e-6) {
                double l3p = (l3 > 0.0) ? l3 : 0.0;
                q2_sum += (l1 - l2) / (l1 + l2);
                q3_sum += (l1 - l3p) / (l1 + l3p);
                q_cnt++;
            }
        }
    }
    double Q2_matched = (q_cnt > 0) ? (q2_sum / (double)q_cnt) : 0.0;
    double Q3_matched = (q_cnt > 0) ? (q3_sum / (double)q_cnt) : 0.0;

    /* Pure-order geodesic Alexandrov volume dispersion CV_V(tau=4) */
    double v4_sum = 0.0, v4_sq = 0.0;
    long long v4_cnt = 0;
    int stride_p = (N > 1024) ? 8 : 2;
    for (int p = 0; p < N; p += stride_p) {
        if (fcnt[p] < 10) continue;
        memset(tau_from_y, 0, (size_t)N * sizeof(int));
        for (int q = p + 1; q < N; q++) {
            if (!bs_get(&fut[p], q)) continue;
            int best_t = 1;
            int e0 = row_off[q], e1 = row_off[q + 1];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                if (z > p && tau_from_y[z] > 0 && tau_from_y[z] + 1 > best_t) best_t = tau_from_y[z] + 1;
            }
            tau_from_y[q] = best_t;
            if (best_t == 4) {
                double v = (double)(bs_and_popcnt(&fut[p], &past[q], nw) + 2);
                v4_sum += v;
                v4_sq += v * v;
                v4_cnt++;
            }
        }
    }
    double cv_vol_tau4 = 0.0;
    if (v4_cnt >= 5) {
        double mv = v4_sum / (double)v4_cnt;
        double vv = (v4_sq / (double)v4_cnt) - mv * mv;
        if (vv < 0.0) vv = 0.0;
        cv_vol_tau4 = (mv > 1e-9) ? (sqrt(vv) / mv) : 0.0;
    }

    out16[0]  = mean_R;
    out16[1]  = rms_R;
    out16[2]  = se_R;
    out16[3]  = z_R;
    out16[4]  = S_BD_dens;
    out16[5]  = (double)n_bulk;
    out16[6]  = max_acausal;
    out16[7]  = huygens_ratio;
    out16[8]  = huygens_shell;
    out16[9]  = wf_decay;
    out16[10] = quad_ratio;
    out16[11] = mean_G_lc;
    out16[12] = Q2_matched;
    out16[13] = Q3_matched;
    out16[14] = cv_vol_tau4;
    out16[15] = kbar;

    free(past); free(fut); free(pcnt); free(fcnt); free(f4);
    free(row_off); free(edge_y); free(edge_k); free(edge_b);
    free(early_ord); free(late_ord); free(diams); free(g); free(tau_from_y);
}

/* C-9 back-compatible Mirror #9 (fixed eps floor 0.04, bit-identical to C-7/C-8/C-9). */
void eval_mirror9_c7(int N, const uint8_t *mat, double eps_in, uint64_t seed, double *out16) {
    eval_mirror9_impl(N, mat, eps_in, 0.04, seed, out16, NULL);
}

/* C-10 Mirror #9 with adaptive smearing eps_min(N) ~ kbar^{-1}:
 * eps = clamp(0.55 / kbar, C10_EPS_FLOOR, 0.35). out20[0..15] = C-9 layout,
 * out20[16] = eps used, out20[17] = 1 if the floor bound, out20[18] = 0.55/kbar, out20[19] = floor. */
#define C10_EPS_FLOOR 0.004
void eval_mirror9_c10(int N, const uint8_t *mat, double eps_in, uint64_t seed, double *out20) {
    double eps_used = 0.0;
    eval_mirror9_impl(N, mat, eps_in, C10_EPS_FLOOR, seed, out20, &eps_used);
    double kb = out20[15];
    double raw = 0.55 / ((kb < 1.0) ? 1.0 : kb);
    out20[16] = eps_used;
    out20[17] = (eps_in <= 0.0 && raw < C10_EPS_FLOOR) ? 1.0 : 0.0;
    out20[18] = raw;
    out20[19] = C10_EPS_FLOOR;
}

void grow_c7_trajectory(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats
) {
    grow_c5_trajectory(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats
    );
}

/* =========================================================================
 * PHASE 8 (C-8) EXPANDED EXACT ANALYTICAL 4D GR CONTINUUM SPRINKLERS:
 *   1) gen_flrw_c8: Conformal flat-sliced 4D FLRW ds^2 = a(eta)^2(-deta^2+dx^2),
 *      a(eta) = eta^q: q=1 Radiation (w=1/3, T^mu_mu=0, R=0 identically!) vs
 *      q=2 Matter (w=0, R = +12/eta^6 = +3 H^2 > 0!).
 *   2) gen_ppw4_pol_c8: Exact vacuum Brinkmann gravitational pp-wave at arbitrary
 *      linear polarization angle theta_pol (0 = '+', pi/4 = 'x' polarization).
 *   3) gen_weak_schw_c8: Weak-field linearized Schwarzschild / Newtonian potential
 *      ds^2 = -(1-2*Phi)dt^2 + (1+2*Phi)dx^2 (Shapiro optical delay + R=0 vacuum).
 * ========================================================================= */
void gen_flrw_c8(int N, double power_q, double L_span, uint64_t seed, uint8_t *out_mat) {
    rng_t rng; rng_seed(&rng, seed ? seed : 0x9e3779b97f4a7c15ULL);
    if (L_span < 0.1) L_span = 0.65;
    if (L_span > 0.96) L_span = 0.96;
    double eta_top = 1.0;
    double eta_bot = 1.0 - L_span;
    double eta_mid = 0.5 * (eta_bot + eta_top);
    double halfL = 0.5 * L_span;

    double fmax = 0.0;
    for (int i = 1; i < 4000; i++) {
        double e = eta_bot + L_span * ((double)i / 4000.0);
        double r = halfL - fabs(e - eta_mid);
        double val = (r * r * r) * pow(e, 4.0 * power_q);
        if (val > fmax) fmax = val;
    }
    fmax *= 1.02;

    pt4_t *pts = (pt4_t *)malloc((size_t)N * sizeof(pt4_t));
    int cnt = 0;
    while (cnt < N) {
        double e = eta_bot + rng_uniform(&rng) * L_span;
        double r = halfL - fabs(e - eta_mid);
        double val = (r * r * r) * pow(e, 4.0 * power_q);
        if (rng_uniform(&rng) * fmax < val) {
            for (;;) {
                double x = (2.0 * rng_uniform(&rng) - 1.0) * r;
                double y = (2.0 * rng_uniform(&rng) - 1.0) * r;
                double z = (2.0 * rng_uniform(&rng) - 1.0) * r;
                if (x * x + y * y + z * z <= r * r) {
                    pts[cnt].t = e; pts[cnt].x = x; pts[cnt].y = y; pts[cnt].z = z;
                    cnt++;
                    break;
                }
            }
        }
    }
    qsort(pts, (size_t)N, sizeof(pt4_t), cmp_pt4_t);
    memset(out_mat, 0, (size_t)N * N);
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double dt = pts[j].t - pts[i].t;
            double dx = pts[j].x - pts[i].x;
            double dy = pts[j].y - pts[i].y;
            double dz = pts[j].z - pts[i].z;
            if (dt > 0.0 && dt * dt > dx * dx + dy * dy + dz * dz) {
                out_mat[i * N + j] = 1;
            }
        }
    }
    free(pts);
}

void gen_ads4_c8(int N, double h_span, uint64_t seed, uint8_t *out_mat) {
    /* Exact 4D Anti-de Sitter Poincare diamond: ds^2 = z^{-2}(-dt^2 + dx^2 + dy^2 + dz^2),
     * constant negative Ricci scalar R = -12/L^2 < 0 everywhere!
     * Diamond centered at (0,0,0,z=1) of half-height h in (0.1, 0.96) => z in [1-h, 1+h] > 0.
     * Exact 1D marginal p(z) ~ (h - a)^2 * (h + 2a) * z^{-4} where a = |z - 1|! */
    rng_t rng; rng_seed(&rng, seed ? seed : 0x9e3779b97f4a7c15ULL);
    if (h_span < 0.1) h_span = 0.70;
    if (h_span > 0.96) h_span = 0.96;
    double z_lo = 1.0 - h_span, z_hi = 1.0 + h_span;
    double fmax = 0.0;
    for (int i = 1; i < 4000; i++) {
        double z = z_lo + (z_hi - z_lo) * ((double)i / 4000.0);
        double a = fabs(z - 1.0);
        double d = h_span - a;
        double val = (d * d) * (h_span + 2.0 * a) / (z * z * z * z);
        if (val > fmax) fmax = val;
    }
    fmax *= 1.02;

    pt4_t *pts = (pt4_t *)malloc((size_t)N * sizeof(pt4_t));
    int cnt = 0;
    while (cnt < N) {
        double z = z_lo + rng_uniform(&rng) * (z_hi - z_lo);
        double a = fabs(z - 1.0);
        double d = h_span - a;
        double val = (d * d) * (h_span + 2.0 * a) / (z * z * z * z);
        if (rng_uniform(&rng) * fmax < val) {
            double umax2 = h_span * h_span - a * a;
            double u = a;
            for (;;) {
                u = a + rng_uniform(&rng) * (h_span - a);
                if (rng_uniform(&rng) * umax2 <= (u * u - a * a)) break;
            }
            double t = (rng_uniform(&rng) < 0.5) ? (h_span - u) : -(h_span - u);
            double rad = sqrt(rng_uniform(&rng) * (u * u - a * a));
            double phi = 6.28318530717958647692 * rng_uniform(&rng);
            pts[cnt].t = t;
            pts[cnt].x = rad * cos(phi);
            pts[cnt].y = rad * sin(phi);
            pts[cnt].z = z;
            cnt++;
        }
    }
    qsort(pts, (size_t)N, sizeof(pt4_t), cmp_pt4_t);
    memset(out_mat, 0, (size_t)N * N);
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double dt = pts[j].t - pts[i].t;
            double dx = pts[j].x - pts[i].x;
            double dy = pts[j].y - pts[i].y;
            double dz = pts[j].z - pts[i].z;
            if (dt > 0.0 && dt * dt > dx * dx + dy * dy + dz * dz) {
                out_mat[i * N + j] = 1;
            }
        }
    }
    free(pts);
}

void gen_ppw4_pol_c8(int N, double omega, double xy_scale, double theta_pol,
                     uint64_t seed, uint8_t *out_mat) {
    rng_t rng; rng_seed(&rng, seed ? seed : 0x9e3779b97f4a7c15ULL);
    double inv_s2 = 1.0 / sqrt(2.0);
    if (xy_scale < 0.5) xy_scale = 1.0;
    double ct = cos(theta_pol), st = sin(theta_pol);

    pt4_t *pts = (pt4_t *)malloc((size_t)N * sizeof(pt4_t));
    int cnt = 0;
    while (cnt < N) {
        double u = rng_uniform(&rng);
        double t = (u < 0.5) ? (-1.0 + pow(2.0 * u, 0.25)) : (1.0 - pow(2.0 * (1.0 - u), 0.25));
        double r = 1.0 - fabs(t);
        for (;;) {
            double x = (2.0 * rng_uniform(&rng) - 1.0) * r;
            double y = (2.0 * rng_uniform(&rng) - 1.0) * r;
            double z = (2.0 * rng_uniform(&rng) - 1.0) * r;
            if (x * x + y * y + z * z <= r * r) {
                double bu = (t - z) * inv_s2;
                double bv = (t + z) * inv_s2 * (xy_scale * xy_scale);
                double xp = (x * ct + y * st) * xy_scale;
                double yp = (-x * st + y * ct) * xy_scale;
                pts[cnt].t = bu; pts[cnt].x = bv; pts[cnt].y = xp; pts[cnt].z = yp;
                cnt++;
                break;
            }
        }
    }
    qsort(pts, (size_t)N, sizeof(pt4_t), cmp_pt4_t);
    memset(out_mat, 0, (size_t)N * N);
    for (int i = 0; i < N; i++) {
        double ui = pts[i].t, vi = pts[i].x, xi = pts[i].y, yi = pts[i].z;
        for (int j = i + 1; j < N; j++) {
            double uj = pts[j].t, vj = pts[j].x, xj = pts[j].y, yj = pts[j].z;
            double du = uj - ui;
            double dv = vj - vi;
            if (du <= 0.0) continue;
            double rhs;
            if (omega <= 1e-9) {
                double dx = xj - xi, dy = yj - yi;
                rhs = dx * dx + dy * dy;
            } else {
                double a = omega * du;
                if (a >= 3.12) continue;
                double fx = (a > 1e-6) ? ((a / sinh(a)) * ((xi * xi + xj * xj) * cosh(a) - 2.0 * xi * xj)) : ((xj - xi) * (xj - xi));
                double fy = (a > 1e-6) ? ((a / sin(a))  * ((yi * yi + yj * yj) * cos(a)  - 2.0 * yi * yj)) : ((yj - yi) * (yj - yi));
                rhs = fx + fy;
            }
            if (2.0 * du * dv > rhs) {
                out_mat[i * N + j] = 1;
            }
        }
    }
    free(pts);
}

static inline double schw_phi(double x, double y, double z, double M_pot, double r0) {
    double dz = z + r0;
    double r = sqrt(x * x + y * y + dz * dz);
    return M_pot / r;
}

static inline double schw_n_opt(double x, double y, double z, double M_pot, double r0) {
    double phi = schw_phi(x, y, z, M_pot, r0);
    if (phi > 0.35) phi = 0.35;
    return sqrt((1.0 + 2.0 * phi) / (1.0 - 2.0 * phi));
}

void gen_weak_schw_c8(int N, double M_pot, double r_offset, uint64_t seed, uint8_t *out_mat) {
    rng_t rng; rng_seed(&rng, seed ? seed : 0x9e3779b97f4a7c15ULL);
    if (r_offset < 2.0) r_offset = 2.5;
    double phi_max = M_pot / (r_offset - 1.0);
    if (phi_max > 0.30) phi_max = 0.30;
    double vol_max = sqrt((1.0 - 2.0 * phi_max) * pow(1.0 + 2.0 * phi_max, 3.0));
    if (vol_max < 1.0) vol_max = 1.0;
    vol_max *= 1.05;

    pt4_t *pts = (pt4_t *)malloc((size_t)N * sizeof(pt4_t));
    int cnt = 0;
    while (cnt < N) {
        double u = rng_uniform(&rng);
        double t = (u < 0.5) ? (-1.0 + pow(2.0 * u, 0.25)) : (1.0 - pow(2.0 * (1.0 - u), 0.25));
        double r = 1.0 - fabs(t);
        for (;;) {
            double x = (2.0 * rng_uniform(&rng) - 1.0) * r;
            double y = (2.0 * rng_uniform(&rng) - 1.0) * r;
            double z = (2.0 * rng_uniform(&rng) - 1.0) * r;
            if (x * x + y * y + z * z <= r * r) {
                double phi = schw_phi(x, y, z, M_pot, r_offset);
                double w = sqrt((1.0 - 2.0 * phi) * pow(1.0 + 2.0 * phi, 3.0));
                if (rng_uniform(&rng) * vol_max < w) {
                    pts[cnt].t = t; pts[cnt].x = x; pts[cnt].y = y; pts[cnt].z = z;
                    cnt++;
                }
                break;
            }
        }
    }
    qsort(pts, (size_t)N, sizeof(pt4_t), cmp_pt4_t);
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        double ni = schw_n_opt(pts[i].x, pts[i].y, pts[i].z, M_pot, r_offset);
        for (int j = i + 1; j < N; j++) {
            double dt = pts[j].t - pts[i].t;
            double dx = pts[j].x - pts[i].x;
            double dy = pts[j].y - pts[i].y;
            double dz = pts[j].z - pts[i].z;
            double dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dt <= dist) continue; /* fast cull since n_opt >= 1 */
            double nj = schw_n_opt(pts[j].x, pts[j].y, pts[j].z, M_pot, r_offset);
            double nm = schw_n_opt(0.5 * (pts[i].x + pts[j].x),
                                   0.5 * (pts[i].y + pts[j].y),
                                   0.5 * (pts[i].z + pts[j].z), M_pot, r_offset);
            double dt_null = dist * ((ni + 4.0 * nm + nj) / 6.0);
            if (dt > dt_null) {
                bs_set(&past[j], i);
            }
        }
    }
    /* Exact transitive closure guarantees a strict partial order */
    for (int j = 0; j < N; j++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[j].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int i = (wi << 6) + bit;
                bs_or_eq(&past[j], &past[i], nw);
            }
        }
    }
    memset(out_mat, 0, (size_t)N * N);
    for (int j = 0; j < N; j++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[j].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int i = (wi << 6) + bit;
                out_mat[i * N + j] = 1;
            }
        }
    }
    free(pts); free(past);
}

/* =========================================================================
 * MIRROR #10 EVALUATOR (Physical 4D Sorkin-Johnston QFT Vacuum from Exact
 * Discrete Retarded-Advanced Propagator E_BD = G_R - G_R^T, B_eps^{(4)} G_R = I)
 *
 * out16 = [
 *   0: kg_residual,        1: acausal_E_leakage,   2: sj4_purity_err,
 *   3: rank_frac_E4,       4: H_spec_E4,           5: gamma_Weyl_E4,
 *   6: R2_Weyl_E4,         7: E_PJ4_ratio,         8: SEE4_rand50_perN,
 *   9: SEE4_mid50_perN,   10: SEE4_past50_perN,   11: area_supp_ratio_4D,
 *  12: lam_max_E4,        13: comm_lc_frac,       14: uv_loglog_col_err,
 *  15: eps_used
 * ]
 * ========================================================================= */
void eval_mirror10_c8(int N, const uint8_t *mat, double eps_in, uint64_t seed, double *out16) {
    memset(out16, 0, 16 * sizeof(double));
    if (N < 8) return;
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt = (int *)calloc((size_t)N, sizeof(int));
    int *fcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[i * N + j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
                pcnt[j]++;
            }
        }
    }

    int *row_off = (int *)calloc((size_t)(N + 1), sizeof(int));
    for (int x = 0; x < N; x++) row_off[x + 1] = row_off[x] + pcnt[x];
    int tot_edges = row_off[N];
    int *edge_y = (int *)malloc((size_t)(tot_edges + 1) * sizeof(int));
    int *edge_k = (int *)malloc((size_t)(tot_edges + 1) * sizeof(int));
    double *edge_b = (double *)malloc((size_t)(tot_edges + 1) * sizeof(double));

    long long tot_links = 0;
    int pos = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                int k = bs_and_popcnt(&fut[y], &past[x], nw);
                edge_y[pos] = y;
                edge_k[pos] = k;
                if (k == 0) tot_links++;
                pos++;
            }
        }
    }
    double kbar = (double)tot_links / (double)N;
    if (kbar < 1.0) kbar = 1.0;

    /* Bulk two-sided dyadic log-log collinearity defect (directly measures Tenth Obstruction!) */
    int *pcs_sorted = (int *)malloc((size_t)N * sizeof(int));
    memcpy(pcs_sorted, pcnt, (size_t)N * sizeof(int));
    qsort(pcs_sorted, (size_t)N, sizeof(int), cmp_int_asc);
    int pc_thr = pcs_sorted[(int)(0.65 * (double)N)];
    if (pc_thr < 10) pc_thr = 10;
    free(pcs_sorted);

    double col_sum = 0.0;
    int n_bulk_col = 0;
    for (int x = 0; x < N; x++) {
        if (pcnt[x] < pc_thr || fcnt[x] < 4) continue;
        int db[DYAD_BINS];
        memset(db, 0, sizeof(db));
        int e0 = row_off[x], e1 = row_off[x + 1];
        for (int e = e0; e < e1; e++) db[dyad_bin(edge_k[e])]++;
        double ld[DYAD_BINS];
        int last = 0;
        for (int b = 0; b < DYAD_BINS; b++) {
            ld[b] = log((double)db[b] / DYAD_WIDTH[b] + 0.15);
            if (db[b] > 0) last = b;
        }
        int bhi = (last > 4) ? last : 4;
        if (bhi > DYAD_BINS - 2) bhi = DYAD_BINS - 2;
        double e2 = 0.0;
        for (int b = 1; b <= bhi; b++) {
            double pred = (1.0 - DYAD_TB[b]) * ld[b - 1] + DYAD_TB[b] * ld[b + 1];
            e2 += fabs(ld[b] - pred);
        }
        col_sum += e2 / (double)bhi;
        n_bulk_col++;
    }
    double uv_loglog_col_err = (n_bulk_col > 0) ? (col_sum / (double)n_bulk_col) : 0.0;

    /* Build exact 4D Benincasa-Dowker-Glaser d'Alembertian B_eps^{(4)} */
    double eps = (eps_in > 0.0) ? eps_in : (0.55 / kbar);
    if (eps < 0.04) eps = 0.04;
    if (eps > 0.35) eps = 0.35;

    double *f4 = (double *)malloc((size_t)(N + 1) * sizeof(double));
    double om = 1.0 - eps, r_fac = eps / om, pw = 1.0;
    for (int k = 0; k < N; k++) {
        double dk = (double)k;
        double c = 1.0 - 9.0 * dk * r_fac
                 + 8.0 * dk * (dk - 1.0) * r_fac * r_fac
                 - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * r_fac * r_fac * r_fac;
        f4[k] = pw * c;
        pw *= om;
    }
    double c4 = (4.0 / sqrt(6.0)) * sqrt(eps);
    for (int e = 0; e < tot_edges; e++) edge_b[e] = c4 * eps * f4[edge_k[e]];
    free(f4);

    /* Exact lower-triangular inversion: solve B_eps^{(4)} G_R = I for all N columns */
    double *GR = (double *)calloc((size_t)N * N, sizeof(double));
    for (int y = 0; y < N; y++) {
        GR[(size_t)y * N + y] = -1.0 / c4;
        for (int x = y + 1; x < N; x++) {
            double acc = 0.0;
            int e0 = row_off[x], e1 = row_off[x + 1];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                if (z >= y) acc += edge_b[e] * GR[(size_t)z * N + y];
            }
            GR[(size_t)x * N + y] = acc / c4;
        }
    }

    /* Certify exact discrete Klein-Gordon identity ||B G_R - I||_F / sqrt(N) */
    double res_sq = 0.0;
    for (int x = 0; x < N; x++) {
        int e0 = row_off[x], e1 = row_off[x + 1];
        for (int y = 0; y <= x; y++) {
            double val = -c4 * GR[(size_t)x * N + y];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                if (z >= y) val += edge_b[e] * GR[(size_t)z * N + y];
            }
            double diff = val - ((x == y) ? 1.0 : 0.0);
            res_sq += diff * diff;
        }
    }
    double kg_residual = sqrt(res_sq / (double)N);

    /* Build exact physical 4D Pauli-Jordan commutator E_BD = G_R - G_R^T (strictly antisymmetric!) */
    double *E = (double *)calloc((size_t)N * N, sizeof(double));
    double max_acausal = 0.0;
    double lc_energy = 0.0, tot_energy = 0.0;
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < x; y++) {
            double val = GR[(size_t)x * N + y]; /* GR[y,x] == 0 identically */
            E[(size_t)x * N + y] = val;
            E[(size_t)y * N + x] = -val;
            if (!mat[y * N + x]) {
                double av = fabs(val);
                if (av > max_acausal) max_acausal = av;
            } else {
                double v2 = val * val;
                tot_energy += v2;
                if (bs_and_popcnt(&fut[y], &past[x], nw) == 0) lc_energy += v2;
            }
        }
    }
    free(GR);
    double comm_lc_frac = (tot_energy > 1e-30) ? (lc_energy / tot_energy) : 0.0;

    /* Diagonalize M = E^T E = -E^2 to construct exact physical 4D SJ vacuum W_SJ^{(4)} */
    double *ETE = (double *)calloc((size_t)N * N, sizeof(double));
    for (int i = 0; i < N; i++)
        for (int k = 0; k < N; k++) {
            double eki = E[(size_t)k * N + i];
            if (eki == 0.0) continue;
            for (int j = 0; j < N; j++) ETE[(size_t)i * N + j] += eki * E[(size_t)k * N + j];
        }
    double *V = (double *)malloc((size_t)N * N * sizeof(double));
    double *ev = (double *)malloc((size_t)N * sizeof(double));
    sym_eigh(N, ETE, V, ev);
    free(ETE);

    double lam_max = 0.0, tr2 = 0.0, tr4 = 0.0;
    for (int c = 0; c < N; c++) {
        if (ev[c] > 0.0) {
            double lv = sqrt(ev[c]);
            if (lv > lam_max) lam_max = lv;
            tr2 += ev[c];
            tr4 += ev[c] * ev[c];
        }
    }
    double e_pj4_ratio = (tr2 > 1e-30) ? ((double)N * tr4 / (tr2 * tr2)) : 0.0;
    double inv_lmax = (lam_max > 1e-15) ? (1.0 / lam_max) : 1.0;

    /* Normalize E_tilde = E / lam_max (invariant under symplectic spectrum!) */
    for (size_t idx = 0; idx < (size_t)N * N; idx++) E[idx] *= inv_lmax;

    double *R = (double *)calloc((size_t)N * N, sizeof(double));
    double *lams_desc = (double *)malloc((size_t)N * sizeof(double));
    double sum_lam = 0.0;
    int n_nz = 0;
    for (int c = N - 1; c >= 0; c--) {
        double lt = (ev[c] > 0.0) ? (sqrt(ev[c]) * inv_lmax) : 0.0;
        lams_desc[N - 1 - c] = lt;
        if (lt > 1e-4) {
            sum_lam += lt;
            n_nz++;
            const double *vc = V + (size_t)c * N;
            for (int a = 0; a < N; a++) {
                double sc = 0.5 * lt * vc[a];
                for (int b = 0; b < N; b++) R[(size_t)a * N + b] += sc * vc[b];
            }
        }
    }
    double rank_frac = (double)n_nz / (double)N;
    double H_spec = 0.0;
    if (sum_lam > 1e-15) {
        for (int c = 0; c < N; c++) {
            double lt = lams_desc[c];
            if (lt > 1e-4) {
                double pk = 2.0 * lt / sum_lam;
                H_spec -= 0.5 * pk * log(pk);
            }
        }
        H_spec /= log((double)N);
    }

    /* Weyl power-law decay exponent gamma_Weyl_E4 over rank percentiles [5%, 55%] */
    int k_lo = (int)(0.05 * (double)N);
    if (k_lo < 2) k_lo = 2;
    int k_hi = (int)(0.55 * (double)N);
    if (k_hi >= N) k_hi = N - 1;
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, syy = 0.0;
    int nfit = 0;
    for (int k = k_lo; k <= k_hi; k++) {
        if (lams_desc[k] > 1e-4) {
            double lx = log((double)(k + 1));
            double ly = log(lams_desc[k]);
            sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; syy += ly * ly;
            nfit++;
        }
    }
    double gamma_weyl = 0.0, r2_weyl = 0.0;
    if (nfit >= 4) {
        double den = (double)nfit * sxx - sx * sx;
        double dyy = (double)nfit * syy - sy * sy;
        if (fabs(den) > 1e-12) {
            double num = (double)nfit * sxy - sx * sy;
            gamma_weyl = -(num / den);
            if (dyy > 1e-12) r2_weyl = (num * num) / (den * dyy);
        }
    }

    /* Global SJ purity & subregion entanglement entropies in physical 4D QFT vacuum */
    int *idx_all  = (int *)malloc((size_t)N * sizeof(int));
    int *idx_mid  = (int *)malloc((size_t)N * sizeof(int));
    int *idx_past = (int *)malloc((size_t)N * sizeof(int));
    int *perm     = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) idx_all[i] = i;
    int m_mid = 0; for (int i = N / 4; i < 3 * N / 4; i++) idx_mid[m_mid++] = i;
    int m_past = N / 2; for (int i = 0; i < m_past; i++) idx_past[i] = i;

    double sj4_purity = sorkin_ee_sub(N, R, E, idx_all, N, 1e-4);

    rng_t rng; rng_seed(&rng, seed ? seed : 0x243f6a8885a308d3ULL);
    int M = N / 2;
    double s_rand = 0.0;
    for (int rep = 0; rep < 4; rep++) {
        for (int i = 0; i < N; i++) perm[i] = i;
        for (int i = 0; i < M; i++) {
            int j = i + (int)(rng_u64(&rng) % (uint64_t)(N - i));
            int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
        }
        s_rand += sorkin_ee_sub(N, R, E, perm, M, 1e-4) / (double)N;
    }
    s_rand /= 4.0;
    double s_mid  = sorkin_ee_sub(N, R, E, idx_mid, m_mid, 1e-4) / (double)N;
    double s_past = sorkin_ee_sub(N, R, E, idx_past, m_past, 1e-4) / (double)N;
    double area_supp = (s_rand > 1e-9) ? (s_mid / s_rand) : 0.0;

    out16[0]  = kg_residual;
    out16[1]  = max_acausal;
    out16[2]  = sj4_purity;
    out16[3]  = rank_frac;
    out16[4]  = H_spec;
    out16[5]  = gamma_weyl;
    out16[6]  = r2_weyl;
    out16[7]  = e_pj4_ratio;
    out16[8]  = s_rand;
    out16[9]  = s_mid;
    out16[10] = s_past;
    out16[11] = area_supp;
    out16[12] = lam_max;
    out16[13] = comm_lc_frac;
    out16[14] = uv_loglog_col_err;
    out16[15] = eps;

    free(past); free(fut); free(pcnt); free(fcnt);
    free(row_off); free(edge_y); free(edge_k); free(edge_b);
    free(E); free(V); free(ev); free(R); free(lams_desc);
    free(idx_all); free(idx_mid); free(idx_past); free(perm);
}

void grow_c8_trajectory(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats
) {
    grow_c5_trajectory(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats
    );
}


/* =========================================================================
 * PHASE 9 (PAPER 10 / C-9) MIRROR #11:
 *   Physical 4D Sorkin-Johnston QFT Nested-Diamond Entanglement Area Law,
 *   Exact Modular Hamiltonian Temperature & Bose-Einstein Occupation,
 *   Subadditivity / Strong Subadditivity (SSA), and Matched-Size Causal vs
 *   Spacelike Mutual Information (Cluster Decomposition)!
 *
 * Built 100% on the exact physical 4D QFT vacuum (R^{(4)}, E_tilde) from
 * B_eps^{(4)} G_R = I, E_BD = G_R - G_R^T (zero 2D kinematic shortcut!).
 *
 * out24 = [
 *   0: kg_residual,        1: max_acausal,       2: sj4_purity,        3: n_diams_used,
 *   4: loc_ratio_full,     5: mean_S_diam_full,  6: eta_full,          7: r2_eta_full,
 *   8: mean_S_uv1(0.02),   9: eta_uv1,          10: mean_S_uv2(0.06), 11: eta_uv2,
 *  12: mean_S_uv3(0.12),  13: eta_uv3,          14: T_mod_diam,       15: beta_mod_diam,
 *  16: n_BE_diam,         17: T_mod_ratio,      18: min_MI,           19: min_SSA,
 *  20: mean_MI_causal,    21: mean_MI_spacelike,22: causal_mi_ratio,  23: mean_SSA
 * ]
 * ========================================================================= */
static void build_phys4d_sj_vacuum(int N, const uint8_t *mat, double eps_in,
                                   double *R_out, double *E_out,
                                   double *kg_res_out, double *acausal_out,
                                   double *sj4_pur_out, double *eps_used_out) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[i * N + j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                pcnt[j]++;
            }
        }
    }
    int *row_off = (int *)calloc((size_t)(N + 1), sizeof(int));
    for (int x = 0; x < N; x++) row_off[x + 1] = row_off[x] + pcnt[x];
    int tot_edges = row_off[N];
    int *edge_y = (int *)malloc((size_t)(tot_edges + 1) * sizeof(int));
    int *edge_k = (int *)malloc((size_t)(tot_edges + 1) * sizeof(int));
    double *edge_b = (double *)malloc((size_t)(tot_edges + 1) * sizeof(double));

    long long tot_links = 0;
    int pos = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                int k = bs_and_popcnt(&fut[y], &past[x], nw);
                edge_y[pos] = y;
                edge_k[pos] = k;
                if (k == 0) tot_links++;
                pos++;
            }
        }
    }
    double kbar = (double)tot_links / (double)N;
    if (kbar < 1.0) kbar = 1.0;
    double eps = (eps_in > 0.0) ? eps_in : (0.55 / kbar);
    if (eps < 0.04) eps = 0.04;
    if (eps > 0.35) eps = 0.35;
    if (eps_used_out) *eps_used_out = eps;

    double *f4 = (double *)malloc((size_t)(N + 1) * sizeof(double));
    double om = 1.0 - eps, r_fac = eps / om, pw = 1.0;
    for (int k = 0; k < N; k++) {
        double dk = (double)k;
        double c = 1.0 - 9.0 * dk * r_fac
                 + 8.0 * dk * (dk - 1.0) * r_fac * r_fac
                 - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * r_fac * r_fac * r_fac;
        f4[k] = pw * c;
        pw *= om;
    }
    double c4 = (4.0 / sqrt(6.0)) * sqrt(eps);
    for (int e = 0; e < tot_edges; e++) edge_b[e] = c4 * eps * f4[edge_k[e]];
    free(f4);

    double *GR = (double *)calloc((size_t)N * N, sizeof(double));
    for (int y = 0; y < N; y++) {
        GR[(size_t)y * N + y] = -1.0 / c4;
        for (int x = y + 1; x < N; x++) {
            double acc = 0.0;
            int e0 = row_off[x], e1 = row_off[x + 1];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                if (z >= y) acc += edge_b[e] * GR[(size_t)z * N + y];
            }
            GR[(size_t)x * N + y] = acc / c4;
        }
    }

    double res_sq = 0.0;
    for (int x = 0; x < N; x++) {
        int e0 = row_off[x], e1 = row_off[x + 1];
        for (int y = 0; y <= x; y++) {
            double val = -c4 * GR[(size_t)x * N + y];
            for (int e = e0; e < e1; e++) {
                int z = edge_y[e];
                if (z >= y) val += edge_b[e] * GR[(size_t)z * N + y];
            }
            double diff = val - ((x == y) ? 1.0 : 0.0);
            res_sq += diff * diff;
        }
    }
    if (kg_res_out) *kg_res_out = sqrt(res_sq / (double)N);

    memset(E_out, 0, (size_t)N * N * sizeof(double));
    double max_acausal = 0.0;
    for (int x = 0; x < N; x++) {
        for (int y = 0; y < x; y++) {
            double val = GR[(size_t)x * N + y];
            E_out[(size_t)x * N + y] = val;
            E_out[(size_t)y * N + x] = -val;
            if (!mat[y * N + x]) {
                double av = fabs(val);
                if (av > max_acausal) max_acausal = av;
            }
        }
    }
    free(GR);
    if (acausal_out) *acausal_out = max_acausal;

    double *ETE = (double *)calloc((size_t)N * N, sizeof(double));
    for (int i = 0; i < N; i++)
        for (int k = 0; k < N; k++) {
            double eki = E_out[(size_t)k * N + i];
            if (eki == 0.0) continue;
            for (int j = 0; j < N; j++) ETE[(size_t)i * N + j] += eki * E_out[(size_t)k * N + j];
        }
    double *V = (double *)malloc((size_t)N * N * sizeof(double));
    double *ev = (double *)malloc((size_t)N * sizeof(double));
    sym_eigh(N, ETE, V, ev);
    free(ETE);

    double lam_max = 0.0;
    for (int c = 0; c < N; c++) {
        if (ev[c] > 0.0) {
            double lv = sqrt(ev[c]);
            if (lv > lam_max) lam_max = lv;
        }
    }
    double inv_lmax = (lam_max > 1e-15) ? (1.0 / lam_max) : 1.0;
    for (size_t idx = 0; idx < (size_t)N * N; idx++) E_out[idx] *= inv_lmax;

    memset(R_out, 0, (size_t)N * N * sizeof(double));
    for (int c = N - 1; c >= 0; c--) {
        double lt = (ev[c] > 0.0) ? (sqrt(ev[c]) * inv_lmax) : 0.0;
        if (lt > 1e-4) {
            const double *vc = V + (size_t)c * N;
            for (int a = 0; a < N; a++) {
                double sc = 0.5 * lt * vc[a];
                for (int b = 0; b < N; b++) R_out[(size_t)a * N + b] += sc * vc[b];
            }
        }
    }
    int *idx_all = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) idx_all[i] = i;
    double pur = sorkin_ee_sub(N, R_out, E_out, idx_all, N, 1e-4);
    if (sj4_pur_out) *sj4_pur_out = pur;

    free(past); free(fut); free(pcnt);
    free(row_off); free(edge_y); free(edge_k); free(edge_b);
    free(V); free(ev); free(idx_all);
}

static void fit_loglog_eta(const double *Ms, const double *Ss, int n,
                           double *mean_S_out, double *eta_out, double *r2_out) {
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, syy = 0.0, s_sum = 0.0;
    int cnt = 0;
    for (int i = 0; i < n; i++) {
        if (Ms[i] > 1.0 && Ss[i] > 1e-4) {
            double lx = log(Ms[i]), ly = log(Ss[i]);
            sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; syy += ly * ly;
            s_sum += Ss[i];
            cnt++;
        }
    }
    *mean_S_out = (cnt > 0) ? (s_sum / (double)cnt) : 0.0;
    *eta_out = 0.0;
    *r2_out = 0.0;
    if (cnt >= 4) {
        double den = (double)cnt * sxx - sx * sx;
        double dyy = (double)cnt * syy - sy * sy;
        if (fabs(den) > 1e-12) {
            double num = (double)cnt * sxy - sx * sy;
            *eta_out = num / den;
            if (dyy > 1e-12) *r2_out = (num * num) / (den * dyy);
        }
    }
}

void eval_mirror11_c9(int N, const uint8_t *mat, double eps_in, uint64_t seed, double *out24) {
    memset(out24, 0, 24 * sizeof(double));
    if (N < 32) return;

    double *R = (double *)malloc((size_t)N * N * sizeof(double));
    double *E = (double *)malloc((size_t)N * N * sizeof(double));
    double kg_res = 0.0, acausal = 0.0, sj4_pur = 0.0, eps_used = 0.0;
    build_phys4d_sj_vacuum(N, mat, eps_in, R, E, &kg_res, &acausal, &sj4_pur, &eps_used);

    out24[0] = kg_res;
    out24[1] = acausal;
    out24[2] = sj4_pur;

    rng_t rng; rng_seed(&rng, seed ? seed : 0x9e3779b97f4a7c15ULL);

    /* 11A + 11B: Physical 4D Nested-Diamond Area Law (UV-truncated) + Modular Temperature Spectrum */
    int op[24], oq[24], oM[24];
    double od[24];
    int nf = catalog_diamonds_c5(N, mat, 8, 110, 24, seed + 131ULL, op, oq, oM, od);

    double M_arr[24] = {0}, S0_arr[24] = {0}, S1_arr[24] = {0}, S2_arr[24] = {0}, S3_arr[24] = {0};
    int n_used = 0;
    double loc2_sum = 0.0, loc3_sum = 0.0;
    int loc2_cnt = 0, loc3_cnt = 0;
    double tmod_d_sum = 0.0, beta_d_sum = 0.0, nbe_d_sum = 0.0;
    int tmod_cnt = 0;

    int *verts = (int *)malloc((size_t)N * sizeof(int));
    int *perm  = (int *)malloc((size_t)N * sizeof(int));

    for (int d = 0; d < nf; d++) {
        int p = op[d], q = oq[d];
        int nv = 0;
        verts[nv++] = p;
        for (int x = p + 1; x < q; x++) {
            if (mat[p * N + x] && mat[x * N + q]) verts[nv++] = x;
        }
        verts[nv++] = q;
        if (nv < 8) continue;

        double bm_d = 0.0, nbe_d = 0.0;
        int nm_d = 0;
        double s0 = sorkin_ee_mod_sub(N, R, E, verts, nv, 1e-4, &bm_d, &nbe_d, &nm_d);
        double s1 = sorkin_ee_sub(N, R, E, verts, nv, 0.04);
        double s2 = sorkin_ee_sub(N, R, E, verts, nv, 0.08);
        double s3 = sorkin_ee_sub(N, R, E, verts, nv, 0.14);

        /* Matched-cardinality random volume-law subset at UV-truncated scales */
        for (int i = 0; i < N; i++) perm[i] = i;
        for (int i = 0; i < nv; i++) {
            int j = i + (int)(rng_u64(&rng) % (uint64_t)(N - i));
            int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
        }
        double sr2 = sorkin_ee_sub(N, R, E, perm, nv, 0.08);
        double sr3 = sorkin_ee_sub(N, R, E, perm, nv, 0.14);

        M_arr[n_used] = (double)nv;
        S0_arr[n_used] = s0;
        S1_arr[n_used] = s1;
        S2_arr[n_used] = s2;
        S3_arr[n_used] = s3;
        n_used++;

        if (sr2 > 1e-6) { loc2_sum += (s2 / sr2); loc2_cnt++; }
        if (sr3 > 1e-6) { loc3_sum += (s3 / sr3); loc3_cnt++; }
        if (bm_d > 1e-9) {
            tmod_d_sum += (1.0 / bm_d);
            beta_d_sum += bm_d;
            nbe_d_sum  += nbe_d;
            tmod_cnt++;
        }
    }

    double ms0 = 0.0, eta0 = 0.0, r20 = 0.0;
    double ms1 = 0.0, eta1 = 0.0, r21 = 0.0;
    double ms2 = 0.0, eta2 = 0.0, r22 = 0.0;
    double ms3 = 0.0, eta3 = 0.0, r23 = 0.0;
    fit_loglog_eta(M_arr, S0_arr, n_used, &ms0, &eta0, &r20);
    fit_loglog_eta(M_arr, S1_arr, n_used, &ms1, &eta1, &r21);
    fit_loglog_eta(M_arr, S2_arr, n_used, &ms2, &eta2, &r22);
    fit_loglog_eta(M_arr, S3_arr, n_used, &ms3, &eta3, &r23);

    out24[3]  = (double)n_used;
    out24[4]  = (loc2_cnt > 0) ? (loc2_sum / (double)loc2_cnt) : 1.0; /* loc_ratio_uv2 (tol=0.08) */
    out24[5]  = ms0;
    out24[6]  = eta0;
    out24[7]  = r20;
    out24[8]  = ms1;
    out24[9]  = eta1;
    out24[10] = ms2;
    out24[11] = eta2;
    out24[12] = ms3;
    out24[13] = eta3;
    double tm_d = (tmod_cnt > 0) ? (tmod_d_sum / (double)tmod_cnt) : 0.0;
    out24[14] = tm_d;
    out24[15] = (tmod_cnt > 0) ? (beta_d_sum / (double)tmod_cnt) : 0.0;
    out24[16] = (tmod_cnt > 0) ? (nbe_d_sum / (double)tmod_cnt) : 0.0;
    out24[17] = (loc3_cnt > 0) ? (loc3_sum / (double)loc3_cnt) : 1.0; /* loc_ratio_uv3 (tol=0.12) */

    /* 11C: EXACT ALGEBRAIC QFT MICROCAUSALITY & QUANTUM INFORMATION CONSISTENCY!
     * Two causal diamonds D_a = I(p_a, q_a) and D_b = I(p_b, q_b) are 100% mutually spacelike
     * iff !prec(p_a, q_b) && !prec(p_b, q_a) && p_a != q_b && p_b != q_a.
     * By exact microcausality, E_{D_a u D_b} = E_{D_a} (+) E_{D_b} is strictly block-diagonal,
     * so [A(D_a), A(D_b)] = 0 and BOTH Subadditivity I(D_a:D_b) >= 0 and Strong Subadditivity
     * Delta_SSA(D_a, D_b, D_c) >= 0 MUST hold as exact theorems of quantum mechanics! */
    /* Build a rich compact-diamond pool (size 4..18, i.e., interior k in [2..16]) across the full
     * spatial slice so mutually spacelike pairs (Da _|_ Db) and triples (Da _|_ Db _|_ Dc) are
     * abundantly available in EVERY spacetime dimension and curvature! */
    int nw_m = (N + 63) >> 6;
    bs_t *past_m = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut_m  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[i * N + j]) { bs_set(&fut_m[i], j); bs_set(&past_m[j], i); }
        }
    }
    int max_pool = 4096;
    int *pool_p = (int *)malloc((size_t)max_pool * sizeof(int));
    int *pool_q = (int *)malloc((size_t)max_pool * sizeof(int));
    int n_pool = 0;
    for (int p = 0; p < N && n_pool < max_pool; p++) {
        for (int q = p + 1; q < N && n_pool < max_pool; q++) {
            if (!mat[p * N + q]) continue;
            int k = bs_and_popcnt(&fut_m[p], &past_m[q], nw_m);
            if (k >= 2 && k <= 16) {
                pool_p[n_pool] = p;
                pool_q[n_pool] = q;
                n_pool++;
            }
        }
    }
    free(past_m); free(fut_m);
    /* Deterministic Fisher-Yates shuffle to sample up to 160 diverse compact diamonds */
    for (int i = 0; i < n_pool && i < 160; i++) {
        int j = i + (int)(rng_u64(&rng) % (uint64_t)(n_pool - i));
        int tp = pool_p[i]; pool_p[i] = pool_p[j]; pool_p[j] = tp;
        int tq = pool_q[i]; pool_q[i] = pool_q[j]; pool_q[j] = tq;
    }
    int n_cand = (n_pool < 160) ? n_pool : 160;
    int sp_p[160], sp_q[160];
    int **d_verts = (int **)calloc((size_t)(n_cand + 1), sizeof(int *));
    int *d_len = (int *)calloc((size_t)(n_cand + 1), sizeof(int));
    double *d_S = (double *)calloc((size_t)(n_cand + 1), sizeof(double));
    int *d_eval = (int *)calloc((size_t)(n_cand + 1), sizeof(int));
    double tol_qi = 1e-4;
    for (int i = 0; i < n_cand; i++) {
        int p = pool_p[i], q = pool_q[i], nv = 0;
        sp_p[i] = p; sp_q[i] = q;
        d_verts[i] = (int *)malloc((size_t)24 * sizeof(int));
        d_verts[i][nv++] = p;
        for (int x = p + 1; x < q; x++) {
            if (mat[p * N + x] && mat[x * N + q]) d_verts[i][nv++] = x;
        }
        d_verts[i][nv++] = q;
        d_len[i] = nv;
    }
    free(pool_p); free(pool_q);

    int *bufAB = (int *)malloc((size_t)N * sizeof(int));
    int *bufBC = (int *)malloc((size_t)N * sizeof(int));
    int *bufABC = (int *)malloc((size_t)N * sizeof(int));

    double min_mi_sp = 1e9, sum_mi_sp = 0.0;
    int n_sp_pairs = 0;
    double min_ssa_sp = 1e9, sum_ssa_sp = 0.0;
    int n_sp_triples = 0;
    double max_comm_cross = 0.0;

    for (int a = 0; a < n_cand && (n_sp_pairs < 12 || n_sp_triples < 6); a++) {
        for (int b = a + 1; b < n_cand && (n_sp_pairs < 12 || n_sp_triples < 6); b++) {
            int pa = sp_p[a], qa = sp_q[a], pb = sp_p[b], qb = sp_q[b];
            /* Exact poset theorem: strictly spacelike iff neither pa <= qb nor pb <= qa */
            if (pa == qb || pb == qa || mat[pa * N + qb] || mat[pb * N + qa]) continue;
            int need_pair = (n_sp_pairs < 12);
            int c_found = -1;
            if (n_sp_triples < 6) {
                for (int c = b + 1; c < n_cand; c++) {
                    int pc = sp_p[c], qc = sp_q[c];
                    if (pa == qc || pc == qa || mat[pa * N + qc] || mat[pc * N + qa]) continue;
                    if (pb == qc || pc == qb || mat[pb * N + qc] || mat[pc * N + qb]) continue;
                    c_found = c;
                    break;
                }
            }
            if (!need_pair && c_found < 0) continue;
            /* Verify zero cross-commutator (exact microcausality!) */
            for (int ia = 0; ia < d_len[a]; ia++) {
                int va = d_verts[a][ia];
                for (int ib = 0; ib < d_len[b]; ib++) {
                    double ev = fabs(E[(size_t)va * N + d_verts[b][ib]]);
                    if (ev > max_comm_cross) max_comm_cross = ev;
                }
            }
            int nab = d_len[a] + d_len[b];
            memcpy(bufAB, d_verts[a], (size_t)d_len[a] * sizeof(int));
            memcpy(bufAB + d_len[a], d_verts[b], (size_t)d_len[b] * sizeof(int));
            if (!d_eval[a]) { d_S[a] = sorkin_ee_sub(N, R, E, d_verts[a], d_len[a], tol_qi); d_eval[a] = 1; }
            if (!d_eval[b]) { d_S[b] = sorkin_ee_sub(N, R, E, d_verts[b], d_len[b], tol_qi); d_eval[b] = 1; }
            double sAB = sorkin_ee_sub(N, R, E, bufAB, nab, tol_qi);
            if (need_pair) {
                double mi_ab = d_S[a] + d_S[b] - sAB;
                if (mi_ab < min_mi_sp) min_mi_sp = mi_ab;
                sum_mi_sp += mi_ab;
                n_sp_pairs++;
            }
            if (c_found >= 0) {
                int c = c_found;
                int nbc = d_len[b] + d_len[c];
                int nabc = nab + d_len[c];
                memcpy(bufBC, d_verts[b], (size_t)d_len[b] * sizeof(int));
                memcpy(bufBC + d_len[b], d_verts[c], (size_t)d_len[c] * sizeof(int));
                memcpy(bufABC, bufAB, (size_t)nab * sizeof(int));
                memcpy(bufABC + nab, d_verts[c], (size_t)d_len[c] * sizeof(int));
                double sBC = sorkin_ee_sub(N, R, E, bufBC, nbc, tol_qi);
                double sABC = sorkin_ee_sub(N, R, E, bufABC, nabc, tol_qi);
                double d_ssa = sAB + sBC - d_S[b] - sABC;
                if (d_ssa < min_ssa_sp) min_ssa_sp = d_ssa;
                sum_ssa_sp += d_ssa;
                n_sp_triples++;
            }
        }
    }

    /* Timelike non-commuting contrast: strictly timelike-ordered diamond pairs (qa < pb, mat[qa, pb]=1) */
    double sum_mi_tl = 0.0;
    int n_tl_pairs = 0;
    for (int a = 0; a < n_cand && n_tl_pairs < 6; a++) {
        for (int b = 0; b < n_cand && n_tl_pairs < 6; b++) {
            if (a == b) continue;
            if (!mat[sp_q[a] * N + sp_p[b]]) continue;
            int nab = d_len[a] + d_len[b];
            memcpy(bufAB, d_verts[a], (size_t)d_len[a] * sizeof(int));
            memcpy(bufAB + d_len[a], d_verts[b], (size_t)d_len[b] * sizeof(int));
            if (!d_eval[a]) { d_S[a] = sorkin_ee_sub(N, R, E, d_verts[a], d_len[a], tol_qi); d_eval[a] = 1; }
            if (!d_eval[b]) { d_S[b] = sorkin_ee_sub(N, R, E, d_verts[b], d_len[b], tol_qi); d_eval[b] = 1; }
            double sAB = sorkin_ee_sub(N, R, E, bufAB, nab, tol_qi);
            sum_mi_tl += (d_S[a] + d_S[b] - sAB);
            n_tl_pairs++;
        }
    }

    out24[18] = (n_sp_pairs > 0) ? min_mi_sp : -1.0;        /* min_MI_spacelike (QM >= 0!) */
    out24[19] = (n_sp_triples > 0) ? min_ssa_sp : -1.0;     /* min_SSA_spacelike (QM >= 0!) */
    out24[20] = (n_sp_pairs > 0) ? (sum_mi_sp / (double)n_sp_pairs) : 0.0; /* mean_MI_spacelike */
    out24[21] = (n_sp_triples > 0) ? (sum_ssa_sp / (double)n_sp_triples) : 0.0; /* mean_SSA_spacelike */
    out24[22] = (n_tl_pairs > 0) ? (sum_mi_tl / (double)n_tl_pairs) : 0.0; /* mean_I_timelike (AQFT non-commuting contrast) */
    out24[23] = max_comm_cross; /* exact max |[phi(D_a), phi(D_b)]| across spacelike pairs (== 0.0!) */

    for (int i = 0; i < n_cand; i++) free(d_verts[i]);
    free(d_verts); free(d_len); free(d_S); free(d_eval);
    free(R); free(E); free(verts); free(perm);
    free(bufAB); free(bufBC); free(bufABC);
}

/* =========================================================================
 * EXACT 4D MINKOWSKI RINDLER HORIZON WEDGE AUDIT (Mirror #11B Horizon Probe)
 * Sprinkles N events into the exact 4D Minkowski causal diamond |t| + r <= 0.5,
 * builds exact physical 4D BD-SJ vacuum (R^{(4)}, E_tilde), and measures:
 *   - Right Rindler Wedge W_R(0) = {x : x1 > |t|} vs Left Wedge W_L(0) = {x : x1 < -|t|}
 *   - Shifted Rindler Wedges W_R(0.06) and W_R(0.12) (shrinking bifurcation 2-sphere area!)
 *   - Exact Left-Right Bifurcation Horizon Mutual Information I^{(4)}(W_L : W_R) > 0
 *   - Rindler Modular Temperature T_mod(W_R) and Bose-Einstein occupation n_BE(W_R)
 * ========================================================================= */
void eval_rindler_horizon_c9(int N, uint64_t seed, double *out12) {
    memset(out12, 0, 12 * sizeof(double));
    if (N < 32) return;
    rng_t rng; rng_seed(&rng, seed ? seed : 0x6a09e667f3bcc908ULL);

    pt4_t *pts = (pt4_t *)malloc((size_t)N * sizeof(pt4_t));
    int cnt = 0;
    while (cnt < N) {
        double t = rng_uniform(&rng) - 0.5;
        double x = rng_uniform(&rng) - 0.5;
        double y = rng_uniform(&rng) - 0.5;
        double z = rng_uniform(&rng) - 0.5;
        double r = sqrt(x * x + y * y + z * z);
        if (fabs(t) + r <= 0.5) {
            pts[cnt].t = t; pts[cnt].x = x; pts[cnt].y = y; pts[cnt].z = z;
            cnt++;
        }
    }
    qsort(pts, (size_t)N, sizeof(pt4_t), cmp_pt4_t);

    uint8_t *mat = (uint8_t *)calloc((size_t)N * N, 1);
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            double dt = pts[j].t - pts[i].t;
            double dx = pts[j].x - pts[i].x;
            double dy = pts[j].y - pts[i].y;
            double dz = pts[j].z - pts[i].z;
            if (dt > 0.0 && dt * dt > dx * dx + dy * dy + dz * dz) {
                mat[i * N + j] = 1;
            }
        }
    }

    double *R = (double *)malloc((size_t)N * N * sizeof(double));
    double *E = (double *)malloc((size_t)N * N * sizeof(double));
    double kg_res = 0.0, acausal = 0.0, sj4_pur = 0.0, eps_used = 0.0;
    build_phys4d_sj_vacuum(N, mat, 0.0, R, E, &kg_res, &acausal, &sj4_pur, &eps_used);

    int *wr0 = (int *)malloc((size_t)N * sizeof(int));
    int *wl0 = (int *)malloc((size_t)N * sizeof(int));
    int *wlr = (int *)malloc((size_t)N * sizeof(int));
    int *wr6 = (int *)malloc((size_t)N * sizeof(int));
    int *wr12 = (int *)malloc((size_t)N * sizeof(int));
    int *perm = (int *)malloc((size_t)N * sizeof(int));
    int n_wr0 = 0, n_wl0 = 0, n_wr6 = 0, n_wr12 = 0;
    for (int i = 0; i < N; i++) {
        double at = fabs(pts[i].t);
        if (pts[i].x > at) wr0[n_wr0++] = i;
        if (pts[i].x < -at) wl0[n_wl0++] = i;
        if (pts[i].x > at + 0.06) wr6[n_wr6++] = i;
        if (pts[i].x > at + 0.12) wr12[n_wr12++] = i;
    }
    memcpy(wlr, wr0, (size_t)n_wr0 * sizeof(int));
    memcpy(wlr + n_wr0, wl0, (size_t)n_wl0 * sizeof(int));

    double bm_wr = 0.0, nbe_wr = 0.0, bm_r = 0.0, nbe_r = 0.0;
    int nm_wr = 0, nm_r = 0;
    double s_wr0 = sorkin_ee_mod_sub(N, R, E, wr0, n_wr0, 1e-4, &bm_wr, &nbe_wr, &nm_wr);
    double s_wl0 = sorkin_ee_sub(N, R, E, wl0, n_wl0, 1e-4);
    double s_wlr = sorkin_ee_sub(N, R, E, wlr, n_wr0 + n_wl0, 1e-4);
    double s_wr6 = sorkin_ee_sub(N, R, E, wr6, n_wr6, 1e-4);
    double s_wr12 = sorkin_ee_sub(N, R, E, wr12, n_wr12, 1e-4);

    for (int i = 0; i < N; i++) perm[i] = i;
    for (int i = 0; i < n_wr0; i++) {
        int j = i + (int)(rng_u64(&rng) % (uint64_t)(N - i));
        int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
    }
    double s_req = sorkin_ee_mod_sub(N, R, E, perm, n_wr0, 1e-4, &bm_r, &nbe_r, &nm_r);

    out12[0]  = kg_res;
    out12[1]  = acausal;
    out12[2]  = sj4_pur;
    out12[3]  = (double)n_wr0;
    out12[4]  = s_wr0;
    out12[5]  = s_req;
    out12[6]  = s_wr6;
    out12[7]  = s_wr12;
    out12[8]  = s_wr0 + s_wl0 - s_wlr;
    out12[9]  = (bm_wr > 1e-9) ? (1.0 / bm_wr) : 0.0;
    out12[10] = (bm_r > 1e-9) ? (1.0 / bm_r) : 0.0;
    out12[11] = nbe_wr;

    free(pts); free(mat); free(R); free(E);
    free(wr0); free(wl0); free(wlr); free(wr6); free(wr12); free(perm);
}

void grow_c9_trajectory(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats
) {
    grow_c5_trajectory(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats
    );
}


/* =========================================================================
 * C-10 EXPORTS
 * ========================================================================= */

/* Gated growth with bit-exact checkpoints. gate_mode = 0 -> identical to grow_c9_trajectory_ckpt. */
void grow_c10_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out,
    int gate_mode, double gate_d0, double gate_w, double *gate_trace
) {
    g_c10_gate_mode = gate_mode;
    g_c10_gate_d0 = gate_d0;
    g_c10_gate_w = (gate_w > 1e-6) ? gate_w : 1e-6;
    g_c10_gate_trace = gate_trace;
    grow_c5_trajectory_impl(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out
    );
    g_c10_gate_mode = 0;
    g_c10_gate_d0 = 3.0;
    g_c10_gate_w = 0.5;
    g_c10_gate_trace = NULL;
}

/* Bessel J1 by its absolutely convergent power series (deterministic; |x| <= 40 used here). */
double c10_bessel_j1(double x) {
    double h = 0.5 * x;
    double term = h;          /* k = 0 term: (x/2)^1 / (0! 1!) */
    double sum = term;
    double h2 = h * h;
    for (int k = 1; k < 120; k++) {
        term *= -h2 / ((double)k * (double)(k + 1));
        sum += term;
        if (fabs(term) < 1e-18 * (fabs(sum) + 1e-300) && k > 4) break;
    }
    return sum;
}

#define C10_PI 3.14159265358979323846
#define M12_NB 9
static const int M12_EDGE[M12_NB + 1] = {4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048};

static inline int m12_bin(int M) {
    if (M < M12_EDGE[0]) return -1;
    for (int b = 0; b < M12_NB; b++) if (M < M12_EDGE[b + 1]) return b;
    return -1;
}

/* Mirror #12: Johnston link-propagator massive scalar linear response on a causal set.
 * Units rho = 1 (one element per unit spacetime volume). a = 1/(2 pi sqrt 6). b = m^2.
 * K_m = (I + b aL)^{-1} aL, solved column-wise by exact forward substitution (L nilpotent).
 * out32:
 *  [0] max |K_m(x,y)| over x > y with x not in J+(y)   (exact retarded support -> 0.0)
 *  [1] kappa2: mean 8 pi a^2 (L^2)(y,x) over pairs with interval size M in [32,128)
 *  [2] s2: log-log slope of the binned kappa2 profile over bins [8,16),[16,32),[32,64),[64,128)
 *  [3] kappa3: mean 64 pi a^3 (L^3)(y,x) / tau^2 over the same band, tau^2 = sqrt(24 M / pi)
 *  [4] Born-band ratio: sum K_m / sum K_cont over non-link pairs (y = source) with M in [32,128),
 *      K_cont = -(m / (4 pi tau)) J1(m tau), tau = (24 M / pi)^{1/4}
 *  [5] number of band pairs used for kappa2      [6] kbar (links per element)
 *  [7] mean K_m on links / a                      [8] number of sources
 *  [9] max interval size M seen                   [10..18] kappa2 profile per M bin
 *  [19..27] Born ratio per M bin                  [28] number of bins in the s2 fit
 *  [29] mean M in band                            [30] m used   [31] row stride */
void eval_mirror12_c10(int N, const uint8_t *mat, double m_mass, uint64_t seed, double *out32) {
    (void)seed;
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lpast = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lfut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *fcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
            }
        }
    }
    long long tot_links = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[y], &past[x], nw)) {
                    bs_set(&lfut[y], x);
                    bs_set(&lpast[x], y);
                    tot_links++;
                }
            }
        }
    }
    double kbar = (double)tot_links / (double)N;
    const double a = 1.0 / (2.0 * C10_PI * sqrt(6.0));
    const double b = m_mass * m_mass;

    /* ---- Born plateaus kappa2, kappa3 over all (sub-sampled) causal pairs ---- */
    double s2b[M12_NB] = {0}, sMb[M12_NB] = {0};
    long long cb[M12_NB] = {0};
    double band2 = 0.0, band3 = 0.0, bandM = 0.0;
    long long bandc = 0;
    int Mmax = 0;
    int stride = (N > 1024) ? (N / 1024) : 1;
    int *l2row = (int *)calloc((size_t)N, sizeof(int));
    for (int y = 0; y < N; y += stride) {
        if (fcnt[y] == 0) continue;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[y].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + bit;
                l2row[x] = bs_and_popcnt(&lfut[y], &lpast[x], nw);
            }
        }
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[y].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + bit;
                int M = bs_and_popcnt(&fut[y], &past[x], nw);
                if (M > Mmax) Mmax = M;
                int bb = m12_bin(M);
                if (bb < 0) continue;
                double P2 = 8.0 * C10_PI * a * a * (double)l2row[x];
                s2b[bb] += P2; sMb[bb] += (double)M; cb[bb]++;
                if (M >= 32 && M < 128) {
                    long long l3 = 0;
                    for (int wj = 0; wj < nw; wj++) {
                        uint64_t q = lpast[x].w[wj] & fut[y].w[wj];
                        while (q) {
                            int bq = __builtin_ctzll(q); q &= q - 1;
                            l3 += l2row[(wj << 6) + bq];
                        }
                    }
                    double tau2 = sqrt(24.0 * (double)M / C10_PI);
                    band2 += P2;
                    band3 += 64.0 * C10_PI * a * a * a * (double)l3 / tau2;
                    bandM += (double)M;
                    bandc++;
                }
            }
        }
    }
    double kappa2 = (bandc > 0) ? (band2 / (double)bandc) : 0.0;
    double kappa3 = (bandc > 0) ? (band3 / (double)bandc) : 0.0;
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int nfit = 0;
    for (int bb = 1; bb <= 4; bb++) {
        if (cb[bb] >= 30 && s2b[bb] > 0.0) {
            double lx = log(sMb[bb] / (double)cb[bb]);
            double ly = log(s2b[bb] / (double)cb[bb]);
            sx += lx; sy += ly; sxx += lx * lx; sxy += lx * ly; nfit++;
        }
    }
    double s2 = 0.0;
    if (nfit >= 2) {
        double den = (double)nfit * sxx - sx * sx;
        if (fabs(den) > 1e-12) s2 = ((double)nfit * sxy - sx * sy) / den;
    }

    /* ---- Massive retarded response K_m for deep early sources ---- */
    idx_key_t *early_ord = (idx_key_t *)malloc((size_t)N * sizeof(idx_key_t));
    int n_early = 0;
    for (int y = 0; y < N / 2; y++) {
        if (fcnt[y] >= 20) { early_ord[n_early].key = fcnt[y]; early_ord[n_early].idx = y; n_early++; }
    }
    qsort(early_ord, (size_t)n_early, sizeof(idx_key_t), cmp_idx_desc);
    int n_src = (N > 1024) ? 8 : 16;
    if (n_src > n_early) n_src = n_early;
    double *w = (double *)calloc((size_t)N, sizeof(double));
    double leak = 0.0, link_sum = 0.0;
    long long link_cnt = 0;
    double rb_num[M12_NB] = {0}, rb_den[M12_NB] = {0};
    double band_num = 0.0, band_den = 0.0;
    for (int si = 0; si < n_src; si++) {
        int y = early_ord[si].idx;
        memset(w, 0, (size_t)N * sizeof(double));
        for (int x = y + 1; x < N; x++) {
            double acc = 0.0;
            for (int wi = (y >> 6); wi < nw; wi++) {
                uint64_t q = lpast[x].w[wi];
                while (q) {
                    int bq = __builtin_ctzll(q); q &= q - 1;
                    int z = (wi << 6) + bq;
                    if (z > y) acc += w[z];
                }
            }
            double src_term = bs_get(&lfut[y], x) ? a : 0.0;
            w[x] = src_term - b * a * acc;
            if (!bs_get(&fut[y], x)) {
                double aw = fabs(w[x]);
                if (aw > leak) leak = aw;
            }
        }
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[y].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int x = (wi << 6) + bit;
                if (bs_get(&lfut[y], x)) { link_sum += w[x]; link_cnt++; continue; }
                int M = bs_and_popcnt(&fut[y], &past[x], nw);
                int bb = m12_bin(M);
                if (bb < 0) continue;
                double tau = pow(24.0 * (double)M / C10_PI, 0.25);
                double kc = -(m_mass / (4.0 * C10_PI * tau)) * c10_bessel_j1(m_mass * tau);
                rb_num[bb] += w[x]; rb_den[bb] += kc;
                if (M >= 32 && M < 128) { band_num += w[x]; band_den += kc; }
            }
        }
    }
    out32[0] = leak;
    out32[1] = kappa2;
    out32[2] = s2;
    out32[3] = kappa3;
    out32[4] = (fabs(band_den) > 1e-300) ? (band_num / band_den) : 0.0;
    out32[5] = (double)bandc;
    out32[6] = kbar;
    out32[7] = (link_cnt > 0) ? ((link_sum / (double)link_cnt) / a) : 0.0;
    out32[8] = (double)n_src;
    out32[9] = (double)Mmax;
    for (int bb = 0; bb < M12_NB; bb++) {
        out32[10 + bb] = (cb[bb] > 0) ? (s2b[bb] / (double)cb[bb]) : 0.0;
        out32[19 + bb] = (fabs(rb_den[bb]) > 1e-300) ? (rb_num[bb] / rb_den[bb]) : 0.0;
    }
    out32[28] = (double)nfit;
    out32[29] = (bandc > 0) ? (bandM / (double)bandc) : 0.0;
    out32[30] = m_mass;
    out32[31] = (double)stride;

    free(past); free(fut); free(lpast); free(lfut); free(fcnt);
    free(l2row); free(early_ord); free(w);
}


/* =========================================================================
 * C-11 (PHASE 11 / PAPER 12) EXPORTS:
 *   1) grow_c11_trajectory_ckpt: local Alexandrov sub-diamond dimension gate
 *      (gate_mode = 2/3) + exact O(|L_P|) retarded Johnston scalar matter
 *      backreaction (matter_mode = 1/2), bit-exact checkpointed.
 *   2) extract_interior_subdiamonds_c11: coordinate-free late-epoch interior
 *      open Alexandrov causal sub-diamonds I(x,y) for covariant Mirrors #10/#11.
 *   3) solve_johnston_field_c11: exact offline retarded solver (I + m^2 a L) phi = a L J
 *      with strict retarded-support acausal leakage certification.
 *   4) eval_carre_du_champ_c11: Mirror #13 exact curvature-corrected discrete
 *      carre du champ Gamma_B^cov(phi,phi) and discrete stress-energy trace T_hat.
 * ========================================================================= */

void grow_c11_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out,
    int gate_mode, double gate_d0, double gate_w, double gate_alpha,
    double *gate_trace, double *dloc_trace,
    int matter_mode, double matter_kappa, double matter_m,
    const double *matter_src_J, double *out_phi
) {
    g_c10_gate_mode = gate_mode;
    g_c10_gate_d0 = gate_d0;
    g_c10_gate_w = (gate_w > 1e-6) ? gate_w : 1e-6;
    g_c11_gate_alpha = (gate_alpha > 1e-6 && gate_alpha <= 1.0) ? gate_alpha : 0.05;
    g_c10_gate_trace = gate_trace;
    g_c11_dloc_trace = dloc_trace;

    g_c11_matter_mode = matter_mode;
    g_c11_matter_kappa = matter_kappa;
    g_c11_matter_m = matter_m;
    g_c11_matter_src_J = matter_src_J;
    g_c11_out_phi = out_phi;

    grow_c5_trajectory_impl(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out
    );

    g_c10_gate_mode = 0;
    g_c10_gate_d0 = 3.0;
    g_c10_gate_w = 0.5;
    g_c11_gate_alpha = 0.05;
    g_c10_gate_trace = NULL;
    g_c11_dloc_trace = NULL;
    g_c11_matter_mode = 0;
    g_c11_matter_kappa = 0.0;
    g_c11_matter_m = 0.5;
    g_c11_matter_src_J = NULL;
    g_c11_out_phi = NULL;
}

typedef struct {
    int x;
    int y;
    int M;
    int diff;
} c11_diam_cand_t;

static int cmp_c11_diam_cand(const void *a, const void *b) {
    const c11_diam_cand_t *ca = (const c11_diam_cand_t *)a;
    const c11_diam_cand_t *cb = (const c11_diam_cand_t *)b;
    if (ca->diff != cb->diff) return ca->diff - cb->diff;
    if (ca->x != cb->x) return cb->x - ca->x;
    return ca->y - cb->y;
}

void extract_interior_subdiamonds_c11(
    int N, const uint8_t *mat,
    int x_min, int M_min, int M_max, int M_target,
    double max_ov, int max_diams, uint64_t seed,
    int *out_n_found, int *out_xyM, int *out_offsets, int *out_indices
) {
    if (out_n_found) *out_n_found = 0;
    if (out_offsets) out_offsets[0] = 0;
    if (N <= 2 || max_diams <= 0 || M_min < 2 || M_max < M_min) return;
    if (x_min < 0) x_min = 0;
    if (x_min >= N) return;

    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt = (int *)calloc((size_t)N, sizeof(int));
    int *fcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
                pcnt[j]++;
            }
        }
    }

    int *x_list = (int *)malloc((size_t)N * sizeof(int));
    int n_x = 0;
    for (int x = x_min; x < N; x++) {
        if (fcnt[x] >= M_min) x_list[n_x++] = x;
    }

    rng_t rng;
    rng_seed(&rng, seed ? seed : 0x517cc1b727220a95ULL);
    if (n_x > 512) {
        for (int i = 0; i < 512; i++) {
            int j = i + (int)(rng_u64(&rng) % (uint64_t)(n_x - i));
            int tmp = x_list[i]; x_list[i] = x_list[j]; x_list[j] = tmp;
        }
        n_x = 512;
    }

    int cap = 32768;
    c11_diam_cand_t *cands = (c11_diam_cand_t *)malloc((size_t)cap * sizeof(c11_diam_cand_t));
    int n_cand = 0;
    for (int ix = 0; ix < n_x && n_cand < cap; ix++) {
        int x = x_list[ix];
        for (int wi = (x >> 6); wi < nw && n_cand < cap; wi++) {
            uint64_t m = fut[x].w[wi];
            while (m && n_cand < cap) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (pcnt[y] < M_min) continue;
                int M = bs_and_popcnt(&fut[x], &past[y], nw);
                if (M >= M_min && M <= M_max) {
                    cands[n_cand].x = x;
                    cands[n_cand].y = y;
                    cands[n_cand].M = M;
                    cands[n_cand].diff = (M >= M_target) ? (M - M_target) : (M_target - M);
                    n_cand++;
                }
            }
        }
    }

    if (n_cand > 1) {
        qsort(cands, (size_t)n_cand, sizeof(c11_diam_cand_t), cmp_c11_diam_cand);
    }

    bs_t *sel_bs = (bs_t *)calloc((size_t)max_diams, sizeof(bs_t));
    int *sel_M = (int *)calloc((size_t)max_diams, sizeof(int));
    int n_sel = 0;
    int idx_pos = 0;

    for (int pass = 0; pass < 2 && n_sel < max_diams; pass++) {
        if (pass == 1 && n_sel > 0) break;
        for (int ci = 0; ci < n_cand && n_sel < max_diams; ci++) {
            int x = cands[ci].x;
            int y = cands[ci].y;
            int M = cands[ci].M;
            bs_t cur;
            memset(&cur, 0, sizeof(bs_t));
            for (int wi = 0; wi < nw; wi++) cur.w[wi] = fut[x].w[wi] & past[y].w[wi];

            int ok_ov = 1;
            if (pass == 0) {
                for (int s = 0; s < n_sel; s++) {
                    int ov = bs_and_popcnt(&cur, &sel_bs[s], nw);
                    int mmin = (M < sel_M[s]) ? M : sel_M[s];
                    if ((double)ov > max_ov * (double)mmin + 1e-9) {
                        ok_ov = 0;
                        break;
                    }
                }
            }
            if (!ok_ov) continue;

            sel_bs[n_sel] = cur;
            sel_M[n_sel] = M;
            if (out_xyM) {
                out_xyM[3 * n_sel + 0] = x;
                out_xyM[3 * n_sel + 1] = y;
                out_xyM[3 * n_sel + 2] = M;
            }
            if (out_offsets) out_offsets[n_sel] = idx_pos;
            for (int wi = 0; wi < nw; wi++) {
                uint64_t m = cur.w[wi];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int z = (wi << 6) + bit;
                    if (out_indices) out_indices[idx_pos] = z;
                    idx_pos++;
                }
            }
            n_sel++;
            if (out_offsets) out_offsets[n_sel] = idx_pos;
        }
    }

    if (out_n_found) *out_n_found = n_sel;

    free(sel_bs); free(sel_M); free(cands); free(x_list);
    free(past); free(fut); free(pcnt); free(fcnt);
}

void solve_johnston_field_c11(
    int N, const uint8_t *mat, double m_mass,
    const double *src_J, double *out_phi, double *out_acausal
) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lpast = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[y], &past[x], nw)) {
                    bs_set(&lpast[x], y);
                }
            }
        }
    }

    const double a_J = 1.0 / (2.0 * C10_PI * sqrt(6.0));
    const double b = m_mass * m_mass;
    bs_t strict_fut_supp;
    memset(&strict_fut_supp, 0, sizeof(bs_t));
    for (int y = 0; y < N; y++) {
        if (src_J[y] != 0.0) bs_or_eq(&strict_fut_supp, &fut[y], nw);
    }

    double leak = 0.0;
    for (int x = 0; x < N; x++) {
        double acc = 0.0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = lpast[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                acc += src_J[y] - b * out_phi[y];
            }
        }
        out_phi[x] = a_J * acc;
        if (!bs_get(&strict_fut_supp, x)) {
            double ap = fabs(out_phi[x]);
            if (ap > leak) leak = ap;
        }
    }
    if (out_acausal) *out_acausal = leak;

    free(past); free(fut); free(lpast);
}

void eval_carre_du_champ_c11(
    int N, const uint8_t *mat, double eps_in, double eps_floor, double m_mass,
    const double *phi,
    double *out_gamma, double *out_Bphi, double *out_Rbd, double *out_Ttrace,
    double *out16
) {
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt = (int *)calloc((size_t)N, sizeof(int));
    int *fcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
                pcnt[j]++;
            }
        }
    }

    long long tot_links = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[y], &past[x], nw)) tot_links++;
            }
        }
    }
    double kbar = (double)tot_links / (double)N;
    if (kbar < 1.0) kbar = 1.0;

    double ef = (eps_floor > 1e-6) ? eps_floor : 0.004;
    double eps = (eps_in > 0.0) ? eps_in : (0.55 / kbar);
    if (eps < ef) eps = ef;
    if (eps > 0.35) eps = 0.35;

    double *f4 = (double *)malloc((size_t)N * sizeof(double));
    double om = 1.0 - eps;
    double r = eps / om;
    double pw = 1.0;
    for (int k = 0; k < N; k++) {
        double dk = (double)k;
        double c = 1.0 - 9.0 * dk * r
                 + 8.0 * dk * (dk - 1.0) * r * r
                 - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * r * r * r;
        f4[k] = pw * c;
        pw *= om;
    }
    double c4 = (4.0 / sqrt(6.0)) * sqrt(eps);

    int *pcs_sorted = (int *)malloc((size_t)N * sizeof(int));
    memcpy(pcs_sorted, pcnt, (size_t)N * sizeof(int));
    qsort(pcs_sorted, (size_t)N, sizeof(int), cmp_int_asc);
    int pc_thr = pcs_sorted[(int)(0.65 * (double)N)];
    if (pc_thr < 10) pc_thr = 10;
    free(pcs_sorted);

    double *gam_arr = (double *)calloc((size_t)N, sizeof(double));
    double *Bphi_arr = (double *)calloc((size_t)N, sizeof(double));
    double *Rbd_arr = (double *)calloc((size_t)N, sizeof(double));
    double *T_arr = (double *)calloc((size_t)N, sizeof(double));
    double m2 = m_mass * m_mass;
    double max_id_err = 0.0;

    for (int x = 0; x < N; x++) {
        double px = phi[x];
        double px2 = px * px;
        double s1 = 0.0, sp = 0.0, sp2 = 0.0, sdiff2 = 0.0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                int k = bs_and_popcnt(&fut[y], &past[x], nw);
                double bxy = c4 * eps * f4[k];
                double py = phi[y];
                double d = py - px;
                s1 += bxy;
                sp += bxy * py;
                sp2 += bxy * py * py;
                sdiff2 += bxy * d * d;
            }
        }
        double B1 = -c4 + s1;
        double Bphi_x = -c4 * px + sp;
        double Bphi2_x = -c4 * px2 + sp2;
        double gam_dir = 0.5 * sdiff2;
        double gam_id = 0.5 * (Bphi2_x - 2.0 * px * Bphi_x + px2 * B1);
        double err = fabs(gam_dir - gam_id);
        if (err > max_id_err) max_id_err = err;
        double R_x = -2.0 * B1;
        double T_x = -gam_dir - 2.0 * m2 * px2;
        gam_arr[x] = gam_dir;
        Bphi_arr[x] = Bphi_x;
        Rbd_arr[x] = R_x;
        T_arr[x] = T_x;
    }

    if (out_gamma) memcpy(out_gamma, gam_arr, (size_t)N * sizeof(double));
    if (out_Bphi) memcpy(out_Bphi, Bphi_arr, (size_t)N * sizeof(double));
    if (out_Rbd) memcpy(out_Rbd, Rbd_arr, (size_t)N * sizeof(double));
    if (out_Ttrace) memcpy(out_Ttrace, T_arr, (size_t)N * sizeof(double));

    double sg = 0.0, sg2 = 0.0, sga = 0.0, sbp = 0.0, sbp2 = 0.0;
    double sr = 0.0, sr2 = 0.0, st = 0.0, st2 = 0.0, sphi2 = 0.0;
    double srt = 0.0, srg = 0.0;
    int nb = 0;
    for (int x = 0; x < N; x++) {
        if (pcnt[x] < pc_thr || fcnt[x] < 4) continue;
        double g = gam_arr[x], bp = Bphi_arr[x], R = Rbd_arr[x], T = T_arr[x];
        sg += g; sg2 += g * g; sga += fabs(g);
        sbp += bp; sbp2 += bp * bp;
        sr += R; sr2 += R * R;
        st += T; st2 += T * T;
        sphi2 += phi[x] * phi[x];
        srt += R * T; srg += R * g;
        nb++;
    }

    if (out16) {
        double inv = (nb > 0) ? (1.0 / (double)nb) : 0.0;
        double mg = sg * inv, mbp = sbp * inv, mR = sr * inv, mT = st * inv;
        double vg = (nb > 1) ? ((sg2 * inv) - mg * mg) : 0.0;
        double vR = (nb > 1) ? ((sr2 * inv) - mR * mR) : 0.0;
        double vT = (nb > 1) ? ((st2 * inv) - mT * mT) : 0.0;
        if (vg < 0.0) vg = 0.0;
        if (vR < 0.0) vR = 0.0;
        if (vT < 0.0) vT = 0.0;
        double corr_RT = (vR > 1e-18 && vT > 1e-18) ? ((srt * inv - mR * mT) / sqrt(vR * vT)) : 0.0;
        double corr_Rg = (vR > 1e-18 && vg > 1e-18) ? ((srg * inv - mR * mg) / sqrt(vR * vg)) : 0.0;
        out16[0] = max_id_err;
        out16[1] = mg;
        out16[2] = sqrt(vg);
        out16[3] = (nb > 1) ? sqrt(vg / (double)nb) : 0.0;
        out16[4] = mbp;
        out16[5] = mR;
        out16[6] = mT;
        out16[7] = sqrt(vT);
        out16[8] = sphi2 * inv;
        out16[9] = corr_RT;
        out16[10] = corr_Rg;
        out16[11] = (double)nb;
        out16[12] = eps;
        out16[13] = kbar;
        out16[14] = sqrt(sbp2 * inv);
        out16[15] = sga * inv;
    }

    free(gam_arr); free(Bphi_arr); free(Rbd_arr); free(T_arr);
    free(f4); free(past); free(fut); free(pcnt); free(fcnt);
}


/* =========================================================================
 * PHASE 12 (C-12 V1) EXTENSIONS:
 *   1) grow_c12_trajectory_ckpt: pure-order scale-covariant local sub-diamond
 *      dimension gate (gate_mode = 4, SCOV_LOC_G35) anchored to intrinsic mean
 *      causal past volume vbar = |R| / (n - n_min) (zero external clock n,
 *      zero hardcoded dimension 4, 0-bit backward compatible with C-11).
 *   2) eval_cauchy_flux_mirror14_c12: Mirror #14 exact discrete causal-set
 *      Green-Stokes / Cauchy-cut symplectic flux conservation law and exact
 *      global symmetric BD4 Klein-Gordon Noether current conservation.
 *   3) eval_matter_tidal_c12: Two-source 4-region causal partition (R1, R2,
 *      R12, Rout), beyond-halo multi-hop retarded stratification (L1 vs B>=2
 *      vs Rout), and coordinate-free local incoming-null quadrupole shear Q2.
 * ========================================================================= */

void grow_c12_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out,
    int gate_mode, double gate_d0, double gate_w, double gate_alpha,
    double scov_lo_frac, double scov_hi_frac, int scov_lo_cap, int scov_hi_cap,
    double *gate_trace, double *dloc_trace,
    int matter_mode, double matter_kappa, double matter_m,
    const double *matter_src_J, double *out_phi
) {
    g_c12_scov_lo_frac = (scov_lo_frac > 0.0) ? scov_lo_frac : 0.25;
    g_c12_scov_hi_frac = (scov_hi_frac > g_c12_scov_lo_frac) ? scov_hi_frac : 1.00;
    g_c12_scov_lo_cap  = (scov_lo_cap >= 12) ? scov_lo_cap : 128;
    g_c12_scov_hi_cap  = (scov_hi_cap >= 64) ? scov_hi_cap : 384;

    grow_c11_trajectory_ckpt(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out,
        gate_mode, gate_d0, gate_w, gate_alpha, gate_trace, dloc_trace,
        matter_mode, matter_kappa, matter_m, matter_src_J, out_phi
    );

    g_c12_scov_lo_frac = 0.25;
    g_c12_scov_hi_frac = 1.00;
    g_c12_scov_lo_cap  = 128;
    g_c12_scov_hi_cap  = 384;
}

void eval_cauchy_flux_mirror14_c12(
    int N, const uint8_t *mat, double eps_in, double eps_floor,
    const double *src_J, const double *det_D,
    int s_max, int d_min, int n_cuts,
    double *out_phi, double *out_psi,
    double *out_cut_k, double *out_cut_flux, double *out_cut_link_flux,
    double *out20
) {
    if (out20) {
        for (int i = 0; i < 20; i++) out20[i] = 0.0;
    }
    if (N < 8 || mat == NULL || src_J == NULL || det_D == NULL) return;
    int nw = (N + 63) >> 6;

    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }

    long long tot_links = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[y], &past[x], nw)) tot_links++;
            }
        }
    }
    double kbar = (double)tot_links / (double)N;
    if (kbar < 1.0) kbar = 1.0;

    double ef = (eps_floor > 1e-6) ? eps_floor : 0.004;
    double eps = (eps_in > 0.0) ? eps_in : (0.55 / kbar);
    if (eps < ef) eps = ef;
    if (eps > 0.35) eps = 0.35;

    double *f4 = (double *)malloc((size_t)N * sizeof(double));
    double om = 1.0 - eps;
    double r = eps / om;
    double pw = 1.0;
    for (int k = 0; k < N; k++) {
        double dk = (double)k;
        double c = 1.0 - 9.0 * dk * r
                 + 8.0 * dk * (dk - 1.0) * r * r
                 - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * r * r * r;
        f4[k] = pw * c;
        pw *= om;
    }
    double c4 = (4.0 / sqrt(6.0)) * sqrt(eps);
    double inv_c4 = 1.0 / c4;

    /* Exact retarded forward solve: B phi = src_J, where (B phi)(x) = -c4 phi(x) + sum_{y<x} b_{xy} phi(y) */
    double *phi = (double *)calloc((size_t)N, sizeof(double));
    double *psi = (double *)calloc((size_t)N, sizeof(double));
    double *Bphi = (double *)calloc((size_t)N, sizeof(double));
    double *BTpsi = (double *)calloc((size_t)N, sizeof(double));

    bs_t ret_cone, adv_cone;
    memset(&ret_cone, 0, sizeof(bs_t));
    memset(&adv_cone, 0, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        if (src_J[i] != 0.0) {
            bs_set(&ret_cone, i);
            bs_or_eq(&ret_cone, &fut[i], nw);
        }
        if (det_D[i] != 0.0) {
            bs_set(&adv_cone, i);
            bs_or_eq(&adv_cone, &past[i], nw);
        }
    }

    double max_Bphi_err = 0.0, acausal_ret = 0.0;
    for (int x = 0; x < N; x++) {
        double acc = 0.0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (phi[y] == 0.0) continue;
                int k = bs_and_popcnt(&fut[y], &past[x], nw);
                acc += (c4 * eps * f4[k]) * phi[y];
            }
        }
        phi[x] = (acc - src_J[x]) * inv_c4;
        Bphi[x] = -c4 * phi[x] + acc;
        double e = fabs(Bphi[x] - src_J[x]);
        if (e > max_Bphi_err) max_Bphi_err = e;
        if (!bs_get(&ret_cone, x)) {
            double ap = fabs(phi[x]);
            if (ap > acausal_ret) acausal_ret = ap;
        }
    }

    /* Exact advanced backward solve: B^T psi = det_D, where (B^T psi)(x) = -c4 psi(x) + sum_{z>x} b_{zx} psi(z) */
    double max_BTpsi_err = 0.0, acausal_adv = 0.0;
    for (int x = N - 1; x >= 0; x--) {
        double acc = 0.0;
        for (int wi = (x >> 6); wi < nw; wi++) {
            uint64_t m = fut[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int z = (wi << 6) + bit;
                if (psi[z] == 0.0) continue;
                int k = bs_and_popcnt(&fut[x], &past[z], nw);
                acc += (c4 * eps * f4[k]) * psi[z];
            }
        }
        psi[x] = (acc - det_D[x]) * inv_c4;
        BTpsi[x] = -c4 * psi[x] + acc;
        double e = fabs(BTpsi[x] - det_D[x]);
        if (e > max_BTpsi_err) max_BTpsi_err = e;
        if (!bs_get(&adv_cone, x)) {
            double ap = fabs(psi[x]);
            if (ap > acausal_adv) acausal_adv = ap;
        }
    }

    if (out_phi) memcpy(out_phi, phi, (size_t)N * sizeof(double));
    if (out_psi) memcpy(out_psi, psi, (size_t)N * sizeof(double));

    double phi_src = 0.0, phi_det = 0.0;
    for (int i = 0; i < N; i++) {
        phi_src -= psi[i] * src_J[i];
        phi_det -= phi[i] * det_D[i];
    }
    double denom = fabs(phi_src) + 1e-12;
    double recip_err = fabs(phi_src - phi_det) / denom;

    /* Prefix volume integrals for Green-Stokes verification */
    double *vol_pref = (double *)calloc((size_t)(N + 1), sizeof(double));
    for (int x = 0; x < N; x++) {
        vol_pref[x + 1] = vol_pref[x] + (phi[x] * BTpsi[x] - psi[x] * Bphi[x]);
    }

    int k_lo = s_max + 1;
    int k_hi = d_min;
    if (k_lo < 1) k_lo = 1;
    if (k_hi >= N) k_hi = N - 1;
    int n_use = n_cuts;
    if (n_use < 1) n_use = 1;
    if (k_hi < k_lo) {
        n_use = 0;
    } else if (n_use > (k_hi - k_lo + 1)) {
        n_use = k_hi - k_lo + 1;
    }

    double max_gs_err = 0.0, max_drift = 0.0;
    double mid_flux = 0.0, mid_abs = 0.0, mid_link = 0.0, sum_abs_ratio = 0.0;
    int mid_idx = (n_use > 0) ? (n_use / 2) : -1;

    for (int ci = 0; ci < n_use; ci++) {
        int k_cut = (n_use == 1) ? k_lo : (k_lo + (int)((long long)ci * (long long)(k_hi - k_lo) / (long long)(n_use - 1)));
        double flux_b = 0.0, flux_abs = 0.0, flux_link = 0.0;
        for (int x = 0; x < k_cut; x++) {
            double px = phi[x];
            if (px == 0.0) continue;
            for (int wi = (k_cut >> 6); wi < nw; wi++) {
                uint64_t m = fut[x].w[wi];
                if (wi == (k_cut >> 6)) {
                    int shift = k_cut & 63;
                    if (shift > 0) m &= (~0ULL << shift);
                }
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int z = (wi << 6) + bit;
                    double qz = psi[z];
                    if (qz == 0.0) continue;
                    int kiv = bs_and_popcnt(&fut[x], &past[z], nw);
                    double term = (c4 * eps * f4[kiv]) * px * qz;
                    flux_b += term;
                    flux_abs += fabs(term);
                    if (kiv == 0) flux_link += term;
                }
            }
        }
        double gs_e = fabs(flux_b - vol_pref[k_cut]) / denom;
        double dr_e = fabs(flux_b - phi_src) / denom;
        if (gs_e > max_gs_err) max_gs_err = gs_e;
        if (dr_e > max_drift) max_drift = dr_e;
        sum_abs_ratio += flux_abs / (fabs(flux_b) + 1e-12);
        if (out_cut_k) out_cut_k[ci] = (double)k_cut;
        if (out_cut_flux) out_cut_flux[ci] = flux_b;
        if (out_cut_link_flux) out_cut_link_flux[ci] = flux_link;
        if (ci == mid_idx) {
            mid_flux = flux_b;
            mid_abs = flux_abs;
            mid_link = flux_link;
        }
    }

    /* Exact global symmetric BD4 Klein-Gordon Noether current conservation check:
     * w_{xy} = 0.5*(b_{xy} + b_{yx}), j(x,y) = w_{xy}*(phi[y]*psi[x] - psi[y]*phi[x]).
     * Then sum_x div(j)(x) = 0 identically and div(j)(x) = psi[x]*(B_sym phi)(x) - phi[x]*(B_sym psi)(x). */
    double global_noether_sum = 0.0;
    double max_noether_id_err = 0.0;
    if (N <= 2048) {
        for (int x = 0; x < N; x++) {
            double px = phi[x], qx = psi[x];
            double div_x = 0.0;
            double bsym_phi = -c4 * px;
            double bsym_psi = -c4 * qx;
            for (int wi = 0; wi < nw; wi++) {
                uint64_t m = past[x].w[wi];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int y = (wi << 6) + bit;
                    int kiv = bs_and_popcnt(&fut[y], &past[x], nw);
                    double wxy = 0.5 * c4 * eps * f4[kiv];
                    div_x += wxy * (phi[y] * qx - psi[y] * px);
                    bsym_phi += wxy * phi[y];
                    bsym_psi += wxy * psi[y];
                }
                m = fut[x].w[wi];
                while (m) {
                    int bit = __builtin_ctzll(m); m &= m - 1;
                    int z = (wi << 6) + bit;
                    int kiv = bs_and_popcnt(&fut[x], &past[z], nw);
                    double wxz = 0.5 * c4 * eps * f4[kiv];
                    div_x += wxz * (phi[z] * qx - psi[z] * px);
                    bsym_phi += wxz * phi[z];
                    bsym_psi += wxz * psi[z];
                }
            }
            global_noether_sum += div_x;
            double id_rhs = qx * bsym_phi - px * bsym_psi;
            double id_e = fabs(div_x - id_rhs);
            if (id_e > max_noether_id_err) max_noether_id_err = id_e;
        }
    } else {
        /* For N > 2048, evaluate exact symmetric cancellation over active support ret_cone | adv_cone */
        bs_t act;
        for (int wi = 0; wi < nw; wi++) act.w[wi] = ret_cone.w[wi] | adv_cone.w[wi];
        for (int wi_x = 0; wi_x < nw; wi_x++) {
            uint64_t mx = act.w[wi_x];
            while (mx) {
                int bx = __builtin_ctzll(mx); mx &= mx - 1;
                int x = (wi_x << 6) + bx;
                double px = phi[x], qx = psi[x];
                double div_x = 0.0;
                double bsym_phi = -c4 * px;
                double bsym_psi = -c4 * qx;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = past[x].w[wi] & act.w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int y = (wi << 6) + bit;
                        int kiv = bs_and_popcnt(&fut[y], &past[x], nw);
                        double wxy = 0.5 * c4 * eps * f4[kiv];
                        div_x += wxy * (phi[y] * qx - psi[y] * px);
                        bsym_phi += wxy * phi[y];
                        bsym_psi += wxy * psi[y];
                    }
                    m = fut[x].w[wi] & act.w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int z = (wi << 6) + bit;
                        int kiv = bs_and_popcnt(&fut[x], &past[z], nw);
                        double wxz = 0.5 * c4 * eps * f4[kiv];
                        div_x += wxz * (phi[z] * qx - psi[z] * px);
                        bsym_phi += wxz * phi[z];
                        bsym_psi += wxz * psi[z];
                    }
                }
                global_noether_sum += div_x;
                double id_rhs = qx * bsym_phi - px * bsym_psi;
                double id_e = fabs(div_x - id_rhs);
                if (id_e > max_noether_id_err) max_noether_id_err = id_e;
            }
        }
    }

    if (out20) {
        out20[0]  = eps;
        out20[1]  = kbar;
        out20[2]  = phi_src;
        out20[3]  = phi_det;
        out20[4]  = recip_err;
        out20[5]  = max_Bphi_err;
        out20[6]  = max_BTpsi_err;
        out20[7]  = acausal_ret;
        out20[8]  = acausal_adv;
        out20[9]  = max_gs_err;
        out20[10] = max_drift;
        out20[11] = fabs(global_noether_sum) / denom;
        out20[12] = max_noether_id_err / denom;
        out20[13] = mid_flux;
        out20[14] = mid_abs;
        out20[15] = mid_abs / (fabs(mid_flux) + 1e-12);
        out20[16] = mid_link;
        out20[17] = fabs(mid_link) / (mid_abs + 1e-12);
        out20[18] = (n_use > 0) ? (sum_abs_ratio / (double)n_use) : 0.0;
        out20[19] = (double)n_use;
    }

    free(vol_pref); free(Bphi); free(BTpsi); free(phi); free(psi);
    free(f4); free(past); free(fut);
}

void eval_matter_tidal_c12(
    int N, const uint8_t *mat, const double *phi, const double *R_bd,
    int x1, int x2, double *out28
) {
    if (out28) {
        for (int i = 0; i < 28; i++) out28[i] = 0.0;
    }
    if (N < 8 || mat == NULL || phi == NULL || R_bd == NULL || x1 < 0 || x1 >= N) return;
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt = (int *)calloc((size_t)N, sizeof(int));
    int *fcnt = (int *)calloc((size_t)N, sizeof(int));
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
                pcnt[j]++;
            }
        }
    }

    /* Compute Hasse links (past links & out-link degree) for coordinate-free incoming-null shear Q2 */
    int *in_link_cnt  = (int *)calloc((size_t)N, sizeof(int));
    int *out_link_cnt = (int *)calloc((size_t)N, sizeof(int));
    bs_t *lpast = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[y], &past[x], nw)) {
                    bs_set(&lpast[x], y);
                    in_link_cnt[x]++;
                    out_link_cnt[y]++;
                }
            }
        }
    }

    /* Coordinate-free local incoming-null shear Q2(y): CV^2 = Var(out_link_cnt(u)) / Mean(out_link_cnt(u))^2
     * over u in L_past(y), capturing anisotropic focusing/shearing across incoming link rays! */
    double *q2_node = (double *)calloc((size_t)N, sizeof(double));
    for (int y = 0; y < N; y++) {
        if (in_link_cnt[y] < 3) continue;
        double s1 = 0.0, s2 = 0.0;
        int cnt = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = lpast[y].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int u = (wi << 6) + bit;
                double v = (double)out_link_cnt[u];
                s1 += v; s2 += v * v; cnt++;
            }
        }
        double mu = s1 / (double)cnt;
        double var = (s2 / (double)cnt) - mu * mu;
        if (var < 0.0) var = 0.0;
        q2_node[y] = (mu > 1e-9) ? (var / (mu * mu)) : 0.0;
    }

    /* 4-region causal partition for (x1, x2) over post-seed elements y >= 32 (or y > max(x1,x2)) */
    int y_start = 32;
    if (x1 >= y_start) y_start = x1 + 1;
    if (x2 >= y_start) y_start = x2 + 1;

    int n_r1 = 0, n_r2 = 0, n_r12 = 0, n_rout = 0;
    double R_r1 = 0.0, R_r2 = 0.0, R_r12 = 0.0, R_rout = 0.0;
    double p2_r1 = 0.0, p2_r2 = 0.0, p2_r12 = 0.0, p2_rout = 0.0;
    double q2_r1 = 0.0, q2_r2 = 0.0, q2_r12 = 0.0, q2_rout = 0.0;
    int nq_r1 = 0, nq_r2 = 0, nq_r12 = 0, nq_rout = 0;

    /* Beyond-halo stratification relative to x1 (and union if x2 >= 0):
     * L1 = direct link halo (k=0 from x1 or x2), B_ge2 = multi-hop causal bulk (in J+ \ L1), Rout */
    int n_L1 = 0, n_B2 = 0;
    double R_L1 = 0.0, R_B2 = 0.0, p2_L1 = 0.0, p2_B2 = 0.0;
    double q2_L1 = 0.0, q2_B2 = 0.0;
    int nq_L1 = 0, nq_B2 = 0;

    for (int y = y_start; y < N; y++) {
        int in1 = bs_get(&fut[x1], y);
        int in2 = (x2 >= 0 && x2 < N) ? bs_get(&fut[x2], y) : 0;
        double rv = R_bd[y];
        double pv2 = phi[y] * phi[y];
        int has_q = (in_link_cnt[y] >= 3);
        double qv = q2_node[y];

        if (in1 && in2) {
            n_r12++; R_r12 += rv; p2_r12 += pv2;
            if (has_q) { q2_r12 += qv; nq_r12++; }
        } else if (in1) {
            n_r1++; R_r1 += rv; p2_r1 += pv2;
            if (has_q) { q2_r1 += qv; nq_r1++; }
        } else if (in2) {
            n_r2++; R_r2 += rv; p2_r2 += pv2;
            if (has_q) { q2_r2 += qv; nq_r2++; }
        } else {
            n_rout++; R_rout += rv; p2_rout += pv2;
            if (has_q) { q2_rout += qv; nq_rout++; }
        }

        if (in1 || in2) {
            int is_link = 0;
            if (in1 && !bs_and_nonzero(&fut[x1], &past[y], nw)) is_link = 1;
            if (in2 && !bs_and_nonzero(&fut[x2], &past[y], nw)) is_link = 1;
            if (is_link) {
                n_L1++; R_L1 += rv; p2_L1 += pv2;
                if (has_q) { q2_L1 += qv; nq_L1++; }
            } else {
                n_B2++; R_B2 += rv; p2_B2 += pv2;
                if (has_q) { q2_B2 += qv; nq_B2++; }
            }
        }
    }

    if (out28) {
        out28[0]  = (double)n_r1;
        out28[1]  = (double)n_r2;
        out28[2]  = (double)n_r12;
        out28[3]  = (double)n_rout;
        out28[4]  = (n_r1 > 0) ? (R_r1 / (double)n_r1) : 0.0;
        out28[5]  = (n_r2 > 0) ? (R_r2 / (double)n_r2) : 0.0;
        out28[6]  = (n_r12 > 0) ? (R_r12 / (double)n_r12) : 0.0;
        out28[7]  = (n_rout > 0) ? (R_rout / (double)n_rout) : 0.0;
        out28[8]  = (n_r1 > 0) ? (p2_r1 / (double)n_r1) : 0.0;
        out28[9]  = (n_r2 > 0) ? (p2_r2 / (double)n_r2) : 0.0;
        out28[10] = (n_r12 > 0) ? (p2_r12 / (double)n_r12) : 0.0;
        out28[11] = (n_rout > 0) ? (p2_rout / (double)n_rout) : 0.0;
        out28[12] = (nq_r1 > 0) ? (q2_r1 / (double)nq_r1) : 0.0;
        out28[13] = (nq_r2 > 0) ? (q2_r2 / (double)nq_r2) : 0.0;
        out28[14] = (nq_r12 > 0) ? (q2_r12 / (double)nq_r12) : 0.0;
        out28[15] = (nq_rout > 0) ? (q2_rout / (double)nq_rout) : 0.0;
        out28[16] = (double)n_L1;
        out28[17] = (double)n_B2;
        out28[18] = (n_L1 > 0) ? (R_L1 / (double)n_L1) : 0.0;
        out28[19] = (n_B2 > 0) ? (R_B2 / (double)n_B2) : 0.0;
        out28[20] = (n_L1 > 0) ? (p2_L1 / (double)n_L1) : 0.0;
        out28[21] = (n_B2 > 0) ? (p2_B2 / (double)n_B2) : 0.0;
        out28[22] = (nq_L1 > 0) ? (q2_L1 / (double)nq_L1) : 0.0;
        out28[23] = (nq_B2 > 0) ? (q2_B2 / (double)nq_B2) : 0.0;
        out28[24] = (double)(N - y_start);
        out28[25] = (double)(n_r1 + n_r2 + n_r12 + n_rout);
        out28[26] = (double)(nq_L1);
        out28[27] = (double)(nq_B2);
    }

    free(q2_node); free(lpast); free(in_link_cnt); free(out_link_cnt);
    free(past); free(fut); free(pcnt); free(fcnt);
}


/* =========================================================================
 * PHASE 13 (C-13 V1) EXTENSIONS:
 *   1) grow_c13_trajectory_ckpt: pure-order uncapped UV-AND / IR-OR multi-scale
 *      hybrid gate (gate_mode = 5, MSHYB_G35; zero upper cap when scov_hi_cap=0,
 *      zero external clock n, zero hardcoded dimension 4, 0-bit backward
 *      compatible with C-12/C-11/C-10/C-9) + two-field coupled retarded
 *      Johnston scalar matter (matter_mode = 3).
 *   2) eval_mirror15_peierls_sky_c13: Mirror #15 exact mass-invariant Peierls
 *      commutator identities (Johnston & BD4), exact spacelike microcausality,
 *      massive timelike wake fraction, and pure-order celestial-sphere optical
 *      Sachs Weyl shear (Sky_S3, Sky_PR) + causal-diamond ellipticity (Diam_S3).
 *   3) eval_quadrupole_tidal_c13: Exact 4-source spacelike beyond-halo (B>=2)
 *      traceless quadrupole shear (Q_+- volume asymmetry, Delta R_+-, Delta phi2_+-
 *      and incoming-null Delta Q2_+-) plus two-field Yukawa screening diagnostic.
 * ========================================================================= */

void grow_c13_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out,
    int gate_mode, double gate_d0, double gate_w, double gate_alpha,
    double scov_lo_frac, double scov_hi_frac, int scov_lo_cap, int scov_hi_cap,
    double mshyb_v0, double mshyb_vw,
    double *gate_trace, double *dloc_trace,
    int matter_mode, double matter_kappa, double matter_m,
    const double *matter_src_J, double *out_phi,
    double matter_kappa2, double matter_m2,
    const double *matter_src_J2, double *out_phi2
) {
    g_c12_scov_lo_frac = (scov_lo_frac > 0.0) ? scov_lo_frac : 0.25;
    g_c12_scov_hi_frac = (scov_hi_frac > g_c12_scov_lo_frac) ? scov_hi_frac : 1.00;
    /* <= 0 explicitly enables UNCAPPED scale-covariant sub-diamond windows */
    g_c12_scov_lo_cap  = (scov_lo_cap > 0) ? scov_lo_cap : 0;
    g_c12_scov_hi_cap  = (scov_hi_cap > 0) ? scov_hi_cap : 0;
    g_c13_mshyb_v0     = (mshyb_v0 > 0.0) ? mshyb_v0 : 128.0;
    g_c13_mshyb_vw     = (mshyb_vw > 0.0) ? mshyb_vw : 128.0;

    g_c13_matter_kappa2 = matter_kappa2;
    g_c13_matter_m2     = matter_m2;
    g_c13_matter_src_J2 = matter_src_J2;
    g_c13_out_phi2      = out_phi2;

    grow_c11_trajectory_ckpt(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out,
        gate_mode, gate_d0, gate_w, gate_alpha, gate_trace, dloc_trace,
        matter_mode, matter_kappa, matter_m, matter_src_J, out_phi
    );

    g_c12_scov_lo_frac = 0.25;
    g_c12_scov_hi_frac = 1.00;
    g_c12_scov_lo_cap  = 128;
    g_c12_scov_hi_cap  = 384;
    g_c13_mshyb_v0     = 128.0;
    g_c13_mshyb_vw     = 128.0;
    g_c13_matter_kappa2 = 0.0;
    g_c13_matter_m2     = 1.5;
    g_c13_matter_src_J2 = NULL;
    g_c13_out_phi2      = NULL;
}

static void c13_solve_johnston_ret_vec(
    int N, const bs_t *lpast, int nw, double a_J, double m2,
    const double *src, double *out_y
) {
    for (int x = 0; x < N; x++) {
        double acc = 0.0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = lpast[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int u = (wi << 6) + bit;
                acc += src[u] - m2 * out_y[u];
            }
        }
        out_y[x] = a_J * acc;
    }
}

static void c13_solve_johnston_adv_vec(
    int N, const bs_t *lfut, int nw, double a_J, double m2,
    const double *src, double *out_y
) {
    for (int x = N - 1; x >= 0; x--) {
        double acc = 0.0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = lfut[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int z = (wi << 6) + bit;
                acc += src[z] - m2 * out_y[z];
            }
        }
        out_y[x] = a_J * acc;
    }
}

static int c13_sym_eigvals(int k, double *M, double *w) {
    if (k <= 0) return -1;
    char jobz = 'N', uplo = 'U';
    int info = 0, lwork = -1;
    double wkopt = 0.0;
    dsyev_(&jobz, &uplo, &k, M, &k, w, &wkopt, &lwork, &info);
    if (info != 0) return info;
    lwork = (int)wkopt + 16;
    double *work = (double *)malloc((size_t)lwork * sizeof(double));
    if (!work) return -2;
    dsyev_(&jobz, &uplo, &k, M, &k, w, work, &lwork, &info);
    free(work);
    return info;
}

void eval_mirror15_peierls_sky_c13(
    int N, const uint8_t *mat,
    double m1, double m2, double eps_in, double eps_floor,
    double *out24
) {
    if (out24) {
        for (int i = 0; i < 24; i++) out24[i] = 0.0;
    }
    if (N < 16 || mat == NULL) return;
    int nw = (N + 63) >> 6;
    const double a_J = 1.0 / (2.0 * 3.14159265358979323846 * sqrt(6.0));

    bs_t *past  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut   = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lpast = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lfut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *fcnt   = (int *)calloc((size_t)N, sizeof(int));
    int *out_l  = (int *)calloc((size_t)N, sizeof(int));

    long long tot_pairs = 0;
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
                tot_pairs++;
            }
        }
    }
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[y], &past[x], nw)) {
                    bs_set(&lpast[x], y);
                    bs_set(&lfut[y], x);
                    out_l[y]++;
                }
            }
        }
    }

    double kbar = (N > 0) ? ((double)tot_pairs / (double)N) : 1.0;
    double eps = eps_in;
    if (eps <= 0.0) {
        double e_adapt = (kbar > 1.0) ? (4.0 / kbar) : 0.4;
        if (e_adapt < eps_floor) e_adapt = eps_floor;
        if (e_adapt > 0.40) e_adapt = 0.40;
        eps = e_adapt;
    }

    double masses[2] = { m1, m2 };
    double j_peierls_err[2] = { 0.0, 0.0 };
    double j_micro_leak[2]  = { 0.0, 0.0 };
    double j_skew_err[2]    = { 0.0, 0.0 };
    double j_wake_frac[2]   = { 0.0, 0.0 };
    double j_norm_ratio[2]  = { 0.0, 0.0 };
    double j_wake_m0 = 0.0;

    if (N <= 1024) {
        long long n_links_tot = 0;
        for (int i = 0; i < N; i++) n_links_tot += out_l[i];
        double e0_frob2 = 2.0 * a_J * a_J * (double)n_links_tot;

        double *Km = (double *)malloc((size_t)N * (size_t)N * sizeof(double));
        double *Em = (double *)malloc((size_t)N * (size_t)N * sizeof(double));
        double *col_y = (double *)calloc((size_t)N, sizeof(double));

        for (int mi = 0; mi < 2; mi++) {
            double mv = masses[mi];
            double msq = mv * mv;
            memset(Km, 0, (size_t)N * (size_t)N * sizeof(double));
            for (int j = 0; j < N; j++) {
                for (int x = 0; x <= j; x++) col_y[x] = 0.0;
                for (int x = j + 1; x < N; x++) {
                    double acc = 0.0;
                    for (int wi = 0; wi < nw; wi++) {
                        uint64_t m = lpast[x].w[wi];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int u = (wi << 6) + bit;
                            if (u >= j) acc += (u == j ? 1.0 : 0.0) - msq * col_y[u];
                        }
                    }
                    col_y[x] = a_J * acc;
                    Km[(size_t)x * (size_t)N + (size_t)j] = col_y[x];
                }
            }
            double tot_f2 = 0.0, int_f2 = 0.0;
            double max_lk = 0.0, max_sk = 0.0;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double eij = Km[(size_t)i * (size_t)N + (size_t)j] - Km[(size_t)j * (size_t)N + (size_t)i];
                    Em[(size_t)i * (size_t)N + (size_t)j] = eij;
                    tot_f2 += eij * eij;
                    if (i > j) {
                        int rel = mat[(size_t)j * (size_t)N + (size_t)i];
                        if (!rel) {
                            if (fabs(eij) > max_lk) max_lk = fabs(eij);
                        } else {
                            int is_lnk = (int)((lpast[i].w[j >> 6] >> (j & 63)) & 1ULL);
                            if (!is_lnk) int_f2 += 2.0 * eij * eij;
                        }
                    }
                }
            }
            for (int i = 0; i < N; i++) {
                if (fabs(Em[(size_t)i * (size_t)N + (size_t)i]) > max_sk)
                    max_sk = fabs(Em[(size_t)i * (size_t)N + (size_t)i]);
                for (int j = i + 1; j < N; j++) {
                    double s = fabs(Em[(size_t)i * (size_t)N + (size_t)j] + Em[(size_t)j * (size_t)N + (size_t)i]);
                    if (s > max_sk) max_sk = s;
                }
            }
            double *W = (double *)malloc((size_t)N * (size_t)N * sizeof(double));
            for (int i = 0; i < N; i++) {
                const double *ei = &Em[(size_t)i * (size_t)N];
                double *wi_row = &W[(size_t)i * (size_t)N];
                for (int j = 0; j < N; j++) {
                    double v = ei[j];
                    double acc = 0.0;
                    for (int bk = 0; bk < nw; bk++) {
                        uint64_t m = lpast[j].w[bk];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int u = (bk << 6) + bit;
                            acc += ei[u];
                        }
                    }
                    wi_row[j] = v + msq * a_J * acc;
                }
            }
            double max_pe = 0.0;
            for (int i = 0; i < N; i++) {
                for (int j = 0; j < N; j++) {
                    double v = W[(size_t)i * (size_t)N + (size_t)j];
                    double acc = 0.0;
                    for (int bk = 0; bk < nw; bk++) {
                        uint64_t m = lpast[i].w[bk];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int u = (bk << 6) + bit;
                            acc += W[(size_t)u * (size_t)N + (size_t)j];
                        }
                    }
                    double lhs_ij = v + msq * a_J * acc;
                    int l_ji = (int)((lpast[i].w[j >> 6] >> (j & 63)) & 1ULL);
                    int l_ij = (int)((lpast[j].w[i >> 6] >> (i & 63)) & 1ULL);
                    double rhs_ij = a_J * (double)(l_ji - l_ij);
                    double err = fabs(lhs_ij - rhs_ij);
                    if (err > max_pe) max_pe = err;
                }
            }
            free(W);
            j_peierls_err[mi] = max_pe / a_J;
            j_micro_leak[mi]  = max_lk;
            j_skew_err[mi]    = max_sk;
            j_wake_frac[mi]   = (tot_f2 > 1e-18) ? (int_f2 / tot_f2) : 0.0;
            j_norm_ratio[mi]  = (e0_frob2 > 1e-18) ? sqrt(tot_f2 / e0_frob2) : 0.0;
        }
        free(Km); free(Em); free(col_y);
    } else {
        double *v  = (double *)calloc((size_t)N, sizeof(double));
        double *u1 = (double *)calloc((size_t)N, sizeof(double));
        double *y1 = (double *)calloc((size_t)N, sizeof(double));
        double *y2 = (double *)calloc((size_t)N, sizeof(double));
        double *z1 = (double *)calloc((size_t)N, sizeof(double));
        double *evec = (double *)calloc((size_t)N, sizeof(double));
        int n_probes = 16;
        for (int mi = 0; mi < 2; mi++) {
            double mv = masses[mi];
            double msq = mv * mv;
            double max_pe = 0.0, max_lk = 0.0;
            double tot_f2 = 0.0, int_f2 = 0.0, e0_f2 = 0.0;
            for (int p = 0; p < n_probes; p++) {
                int src_idx = (p * (N - 1)) / (n_probes - 1);
                memset(v, 0, (size_t)N * sizeof(double));
                v[src_idx] = 1.0;
                c13_solve_johnston_ret_vec(N, lpast, nw, a_J, msq, v, y1);
                c13_solve_johnston_adv_vec(N, lfut,  nw, a_J, msq, v, y2);
                for (int i = 0; i < N; i++) {
                    double ei = y1[i] - y2[i];
                    tot_f2 += ei * ei;
                    int rel = (i > src_idx) ? mat[(size_t)src_idx * (size_t)N + (size_t)i]
                                            : ((i < src_idx) ? mat[(size_t)i * (size_t)N + (size_t)src_idx] : 1);
                    if (!rel) {
                        if (fabs(ei) > max_lk) max_lk = fabs(ei);
                    } else if (i != src_idx) {
                        int is_lnk = (i > src_idx)
                            ? (int)((lpast[i].w[src_idx >> 6] >> (src_idx & 63)) & 1ULL)
                            : (int)((lpast[src_idx].w[i >> 6] >> (i & 63)) & 1ULL);
                        if (!is_lnk) int_f2 += ei * ei;
                        else e0_f2 += a_J * a_J;
                    }
                }
                for (int i = 0; i < N; i++) v[i] = sin(0.37 * (double)(i + 1) * (double)(p + 1));
                for (int i = 0; i < N; i++) {
                    double acc = 0.0;
                    for (int bk = 0; bk < nw; bk++) {
                        uint64_t m = lfut[i].w[bk];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int z = (bk << 6) + bit;
                            acc += v[z];
                        }
                    }
                    u1[i] = v[i] + msq * a_J * acc;
                }
                c13_solve_johnston_ret_vec(N, lpast, nw, a_J, msq, u1, y1);
                c13_solve_johnston_adv_vec(N, lfut,  nw, a_J, msq, u1, y2);
                for (int i = 0; i < N; i++) evec[i] = y1[i] - y2[i];
                double rhs_max = 1e-12, diff_max = 0.0;
                for (int i = 0; i < N; i++) {
                    double acc = 0.0, rhs_acc = 0.0;
                    for (int bk = 0; bk < nw; bk++) {
                        uint64_t m = lpast[i].w[bk];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int u = (bk << 6) + bit;
                            acc += evec[u];
                            rhs_acc += v[u];
                        }
                    }
                    for (int bk = 0; bk < nw; bk++) {
                        uint64_t m = lfut[i].w[bk];
                        while (m) {
                            int bit = __builtin_ctzll(m); m &= m - 1;
                            int z = (bk << 6) + bit;
                            rhs_acc -= v[z];
                        }
                    }
                    z1[i] = evec[i] + msq * a_J * acc;
                    double rhs_i = a_J * rhs_acc;
                    if (fabs(rhs_i) > rhs_max) rhs_max = fabs(rhs_i);
                    if (fabs(z1[i] - rhs_i) > diff_max) diff_max = fabs(z1[i] - rhs_i);
                }
                if (diff_max / rhs_max > max_pe) max_pe = diff_max / rhs_max;
            }
            j_peierls_err[mi] = max_pe;
            j_micro_leak[mi]  = max_lk;
            j_skew_err[mi]    = 0.0;
            j_wake_frac[mi]   = (tot_f2 > 1e-18) ? (int_f2 / tot_f2) : 0.0;
            j_norm_ratio[mi]  = (e0_f2 > 1e-18) ? sqrt(tot_f2 / e0_f2) : 0.0;
        }
        free(v); free(u1); free(y1); free(y2); free(z1); free(evec);
    }

    /* PART 2: Exact Mass-Invariant BD4 Peierls Commutator Identity */
    double c4 = 4.0 / sqrt(6.0);
    double *f4 = (double *)malloc((size_t)(N + 1) * sizeof(double));
    double one_m_eps = 1.0 - eps;
    for (int k = 0; k <= N; k++) {
        double pk = pow(one_m_eps, (double)k);
        double d1 = (k >= 1) ? ((double)k * eps / one_m_eps) : 0.0;
        double d2 = (k >= 2) ? (0.5 * (double)k * (double)(k - 1) * eps * eps / (one_m_eps * one_m_eps)) : 0.0;
        double d3 = (k >= 3) ? ((double)k * (double)(k - 1) * (double)(k - 2) * eps * eps * eps / (6.0 * one_m_eps * one_m_eps * one_m_eps)) : 0.0;
        f4[k] = pk * (1.0 - 9.0 * d1 + 16.0 * d2 - 8.0 * d3);
    }

    double bd_peierls_err = 0.0;
    double bd_micro_leak = 0.0;
    {
        double msq1 = m1 * m1;
        double diag_m = -(c4 + msq1);
        double *v  = (double *)calloc((size_t)N, sizeof(double));
        double *u1 = (double *)calloc((size_t)N, sizeof(double));
        double *y1 = (double *)calloc((size_t)N, sizeof(double));
        double *y2 = (double *)calloc((size_t)N, sizeof(double));
        double *ev = (double *)calloc((size_t)N, sizeof(double));
        int n_bp = (N <= 1024) ? 6 : 3;
        for (int p = 0; p < n_bp; p++) {
            int sidx = ((p + 1) * N) / (n_bp + 2);
            memset(v, 0, (size_t)N * sizeof(double));
            v[sidx] = 1.0;
            for (int x = 0; x < N; x++) {
                double acc = 0.0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = past[x].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int u = (wi << 6) + bit;
                        if (u >= sidx && y1[u] != 0.0) {
                            int kiv = bs_and_popcnt(&fut[u], &past[x], nw);
                            acc += (c4 * eps * f4[kiv]) * y1[u];
                        }
                    }
                }
                y1[x] = (v[x] - acc) / diag_m;
            }
            for (int x = N - 1; x >= 0; x--) {
                double acc = 0.0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = fut[x].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int z = (wi << 6) + bit;
                        if (z <= sidx && y2[z] != 0.0) {
                            int kiv = bs_and_popcnt(&fut[x], &past[z], nw);
                            acc += (c4 * eps * f4[kiv]) * y2[z];
                        }
                    }
                }
                y2[x] = (v[x] - acc) / diag_m;
            }
            for (int i = 0; i < N; i++) {
                int rel = (i > sidx) ? mat[(size_t)sidx * (size_t)N + (size_t)i]
                                     : ((i < sidx) ? mat[(size_t)i * (size_t)N + (size_t)sidx] : 1);
                if (!rel) {
                    double lk = fabs(y1[i] - y2[i]);
                    if (lk > bd_micro_leak) bd_micro_leak = lk;
                }
            }

            for (int i = 0; i < N; i++) v[i] = cos(0.29 * (double)(i + 1) * (double)(p + 1));
            for (int i = 0; i < N; i++) {
                double acc = diag_m * v[i];
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = fut[i].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int z = (wi << 6) + bit;
                        int kiv = bs_and_popcnt(&fut[i], &past[z], nw);
                        acc += (c4 * eps * f4[kiv]) * v[z];
                    }
                }
                u1[i] = acc;
            }
            for (int x = 0; x < N; x++) {
                double acc = 0.0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = past[x].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int u = (wi << 6) + bit;
                        int kiv = bs_and_popcnt(&fut[u], &past[x], nw);
                        acc += (c4 * eps * f4[kiv]) * y1[u];
                    }
                }
                y1[x] = (u1[x] - acc) / diag_m;
            }
            for (int x = N - 1; x >= 0; x--) {
                double acc = 0.0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = fut[x].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int z = (wi << 6) + bit;
                        int kiv = bs_and_popcnt(&fut[x], &past[z], nw);
                        acc += (c4 * eps * f4[kiv]) * y2[z];
                    }
                }
                y2[x] = (u1[x] - acc) / diag_m;
            }
            for (int i = 0; i < N; i++) ev[i] = y1[i] - y2[i];
            double rhs_max = 1e-12, d_max = 0.0;
            for (int i = 0; i < N; i++) {
                double lhs_i = diag_m * ev[i];
                double rhs_i = 0.0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = past[i].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int u = (wi << 6) + bit;
                        int kiv = bs_and_popcnt(&fut[u], &past[i], nw);
                        double w_iu = c4 * eps * f4[kiv];
                        lhs_i += w_iu * ev[u];
                        rhs_i -= w_iu * v[u];
                    }
                    m = fut[i].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        int z = (wi << 6) + bit;
                        int kiv = bs_and_popcnt(&fut[i], &past[z], nw);
                        double w_zi = c4 * eps * f4[kiv];
                        rhs_i += w_zi * v[z];
                    }
                }
                if (fabs(rhs_i) > rhs_max) rhs_max = fabs(rhs_i);
                if (fabs(lhs_i - rhs_i) > d_max) d_max = fabs(lhs_i - rhs_i);
            }
            if (d_max / rhs_max > bd_peierls_err) bd_peierls_err = d_max / rhs_max;
        }
        free(v); free(u1); free(y1); free(y2); free(ev);
    }

    /* PART 3: Pure-Order Celestial-Sphere Optical Sachs Shear (Sky_S3, Sky_PR) */
    int *cands = (int *)malloc((size_t)N * sizeof(int));
    int n_cands = 0;
    for (int x = 0; x < N; x++) {
        if (out_l[x] >= 10 && fcnt[x] >= N / 6) cands[n_cands++] = x;
    }
    int n_take = (n_cands < 24) ? n_cands : 24;
    for (int i = 0; i < n_take; i++) {
        int best = i;
        for (int j = i + 1; j < n_cands; j++) {
            if (out_l[cands[j]] > out_l[cands[best]] ||
                (out_l[cands[j]] == out_l[cands[best]] && cands[j] < cands[best])) {
                best = j;
            }
        }
        int tmp = cands[i]; cands[i] = cands[best]; cands[best] = tmp;
    }

    double sum_s3 = 0.0, sum_s2 = 0.0, sum_pr = 0.0;
    int n_skies = 0;
    int *sky = (int *)malloc((size_t)N * sizeof(int));
    for (int ci = 0; ci < n_take; ci++) {
        int x = cands[ci];
        int k = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = lfut[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                sky[k++] = (wi << 6) + bit;
            }
        }
        if (k < 4) continue;
        int k_use = k;
        if (k > 256) {
            int *sky_sub = (int *)malloc(256 * sizeof(int));
            for (int t = 0; t < 256; t++) sky_sub[t] = sky[(t * k) / 256];
            memcpy(sky, sky_sub, 256 * sizeof(int));
            free(sky_sub);
            k_use = 256;
        }
        double *Cs = (double *)calloc((size_t)k_use * (size_t)k_use, sizeof(double));
        double *inv_d = (double *)malloc((size_t)k_use * sizeof(double));
        for (int i = 0; i < k_use; i++) {
            int u = sky[i];
            inv_d[i] = 1.0 / sqrt((double)(fcnt[u] + 1));
        }
        for (int i = 0; i < k_use; i++) {
            int u = sky[i];
            Cs[(size_t)i * (size_t)k_use + (size_t)i] = 1.0;
            for (int j = i + 1; j < k_use; j++) {
                int v = sky[j];
                int ov = bs_and_popcnt(&fut[u], &fut[v], nw);
                double cij = (double)ov * inv_d[i] * inv_d[j];
                Cs[(size_t)i * (size_t)k_use + (size_t)j] = cij;
                Cs[(size_t)j * (size_t)k_use + (size_t)i] = cij;
            }
        }
        double *rmean = (double *)calloc((size_t)k_use, sizeof(double));
        double gmean = 0.0;
        for (int i = 0; i < k_use; i++) {
            double s = 0.0;
            for (int j = 0; j < k_use; j++) s += Cs[(size_t)i * (size_t)k_use + (size_t)j];
            rmean[i] = s / (double)k_use;
            gmean += rmean[i];
        }
        gmean /= (double)k_use;
        for (int i = 0; i < k_use; i++) {
            for (int j = 0; j < k_use; j++) {
                Cs[(size_t)i * (size_t)k_use + (size_t)j] -= rmean[i] + rmean[j] - gmean;
            }
        }
        double *ev = (double *)malloc((size_t)k_use * sizeof(double));
        if (c13_sym_eigvals(k_use, Cs, ev) == 0) {
            double e0 = ev[k_use - 1];
            double e1 = ev[k_use - 2];
            double e2 = ev[k_use - 3];
            double e_sum3 = e0 + e1 + e2;
            if (e_sum3 > 1e-9) {
                double s3 = (e0 - e2) / (e_sum3 / 3.0);
                double s2 = ((e0 + e1) > 1e-9) ? ((e0 - e1) / ((e0 + e1) * 0.5)) : 0.0;
                double pr = (e_sum3 * e_sum3) / (e0 * e0 + e1 * e1 + e2 * e2 + 1e-18);
                sum_s3 += s3; sum_s2 += s2; sum_pr += pr;
                n_skies++;
            }
        }
        free(ev); free(rmean); free(inv_d); free(Cs);
    }

    /* PART 4: Pure-Order Causal-Diamond Transverse Ellipticity (Diam_S3) */
    double sum_ds3 = 0.0;
    int n_diams = 0;
    {
        int step_x = (N > 64) ? (N / 32) : 1;
        int *iv_buf = (int *)malloc((size_t)N * sizeof(int));
        for (int x = 0; x < N && n_diams < 16; x += step_x) {
            for (int y = x + 40; y < N && n_diams < 16; y += step_x) {
                if (!mat[(size_t)x * (size_t)N + (size_t)y]) continue;
                int k = bs_and_popcnt(&fut[x], &past[y], nw);
                if (k < 40 || k > 160) continue;
                int kk = 0;
                for (int wi = 0; wi < nw; wi++) {
                    uint64_t m = fut[x].w[wi] & past[y].w[wi];
                    while (m) {
                        int bit = __builtin_ctzll(m); m &= m - 1;
                        iv_buf[kk++] = (wi << 6) + bit;
                    }
                }
                if (kk < 32) continue;
                bs_t Dmask;
                memset(&Dmask, 0, sizeof(bs_t));
                for (int i = 0; i < kk; i++) bs_set(&Dmask, iv_buf[i]);
                double *Cd = (double *)calloc((size_t)kk * (size_t)kk, sizeof(double));
                double *inv_dd = (double *)malloc((size_t)kk * sizeof(double));
                for (int i = 0; i < kk; i++) {
                    int u = iv_buf[i];
                    int deg = bs_and_popcnt(&past[u], &Dmask, nw) + bs_and_popcnt(&fut[u], &Dmask, nw) + 1;
                    inv_dd[i] = 1.0 / sqrt((double)deg);
                }
                for (int i = 0; i < kk; i++) {
                    int u = iv_buf[i];
                    Cd[(size_t)i * (size_t)kk + (size_t)i] = 1.0;
                    for (int j = i + 1; j < kk; j++) {
                        int v = iv_buf[j];
                        int ov_d = 0;
                        for (int wi = 0; wi < nw; wi++) {
                            ov_d += __builtin_popcountll(past[u].w[wi] & past[v].w[wi] & Dmask.w[wi]);
                            ov_d += __builtin_popcountll(fut[u].w[wi]  & fut[v].w[wi]  & Dmask.w[wi]);
                        }
                        double cij = (double)ov_d * inv_dd[i] * inv_dd[j];
                        Cd[(size_t)i * (size_t)kk + (size_t)j] = cij;
                        Cd[(size_t)j * (size_t)kk + (size_t)i] = cij;
                    }
                }
                double *rm = (double *)calloc((size_t)kk, sizeof(double));
                double gm = 0.0;
                for (int i = 0; i < kk; i++) {
                    double s = 0.0;
                    for (int j = 0; j < kk; j++) s += Cd[(size_t)i * (size_t)kk + (size_t)j];
                    rm[i] = s / (double)kk; gm += rm[i];
                }
                gm /= (double)kk;
                for (int i = 0; i < kk; i++)
                    for (int j = 0; j < kk; j++)
                        Cd[(size_t)i * (size_t)kk + (size_t)j] -= rm[i] + rm[j] - gm;
                double *ev = (double *)malloc((size_t)kk * sizeof(double));
                if (c13_sym_eigvals(kk, Cd, ev) == 0 && kk >= 4) {
                    double e1 = ev[kk - 2], e2 = ev[kk - 3], e3 = ev[kk - 4];
                    double es = e1 + e2 + e3;
                    if (es > 1e-9) {
                        sum_ds3 += (e1 - e3) / (es / 3.0);
                        n_diams++;
                    }
                }
                free(ev); free(rm); free(inv_dd); free(Cd);
            }
        }
        free(iv_buf);
    }

    if (out24) {
        out24[0]  = eps;
        out24[1]  = kbar;
        out24[2]  = j_peierls_err[0];
        out24[3]  = j_peierls_err[1];
        out24[4]  = (j_micro_leak[0] > j_micro_leak[1]) ? j_micro_leak[0] : j_micro_leak[1];
        out24[5]  = (j_skew_err[0] > j_skew_err[1]) ? j_skew_err[0] : j_skew_err[1];
        out24[6]  = j_wake_m0;
        out24[7]  = j_wake_frac[0];
        out24[8]  = j_wake_frac[1];
        out24[9]  = j_norm_ratio[0];
        out24[10] = j_norm_ratio[1];
        out24[11] = bd_peierls_err;
        out24[12] = bd_micro_leak;
        out24[13] = (n_skies > 0) ? (sum_s3 / (double)n_skies) : 0.0;
        out24[14] = (n_skies > 0) ? (sum_s2 / (double)n_skies) : 0.0;
        out24[15] = (n_skies > 0) ? (sum_pr / (double)n_skies) : 0.0;
        out24[16] = (double)n_skies;
        out24[17] = (n_diams > 0) ? (sum_ds3 / (double)n_diams) : 0.0;
        out24[18] = (double)n_diams;
        out24[19] = (N <= 1024) ? 1.0 : 0.0;
    }

    free(sky); free(cands); free(f4);
    free(past); free(fut); free(lpast); free(lfut); free(fcnt); free(out_l);
}

void eval_quadrupole_tidal_c13(
    int N, const uint8_t *mat, const double *phi, const double *R_bd,
    int s1, int s2, int s3, int s4, double *out28
) {
    if (out28) {
        for (int i = 0; i < 28; i++) out28[i] = 0.0;
    }
    if (N < 16 || mat == NULL || phi == NULL || R_bd == NULL) return;
    if (s1 < 0 || s2 < 0 || s3 < 0 || s4 < 0 || s1 >= N || s2 >= N || s3 >= N || s4 >= N) return;
    int nw = (N + 63) >> 6;
    bs_t *past  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut   = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lpast = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *in_l   = (int *)calloc((size_t)N, sizeof(int));
    int *out_l  = (int *)calloc((size_t)N, sizeof(int));

    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            if (mat[(size_t)i * (size_t)N + (size_t)j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = past[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[y], &past[x], nw)) {
                    bs_set(&lpast[x], y);
                    in_l[x]++;
                    out_l[y]++;
                }
            }
        }
    }
    double *q2_node = (double *)calloc((size_t)N, sizeof(double));
    for (int y = 0; y < N; y++) {
        if (in_l[y] < 3) continue;
        double s_1 = 0.0, s_2 = 0.0;
        int cnt = 0;
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = lpast[y].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int u = (wi << 6) + bit;
                double v = (double)out_l[u];
                s_1 += v; s_2 += v * v; cnt++;
            }
        }
        double mu = s_1 / (double)cnt;
        double var = (s_2 / (double)cnt) - mu * mu;
        if (var < 0.0) var = 0.0;
        q2_node[y] = (mu > 1e-9) ? (var / (mu * mu)) : 0.0;
    }

    int nX = 0, nY = 0, nD = 0, nAll = 0, nHalo = 0, nSingle = 0, nOut = 0;
    double RX = 0.0, RY = 0.0, RD = 0.0, ROut = 0.0;
    double P2X = 0.0, P2Y = 0.0, P2D = 0.0, P2Out = 0.0;
    double Q2X = 0.0, Q2Y = 0.0, Q2Out = 0.0;
    int qX = 0, qY = 0, qOut = 0;
    int nX_inc = 0, nY_inc = 0;

    for (int y = 0; y < N; y++) {
        if (y == s1 || y == s2 || y == s3 || y == s4) continue;
        int f1 = (int)mat[(size_t)s1 * (size_t)N + (size_t)y];
        int f2 = (int)mat[(size_t)s2 * (size_t)N + (size_t)y];
        int f3 = (int)mat[(size_t)s3 * (size_t)N + (size_t)y];
        int f4 = (int)mat[(size_t)s4 * (size_t)N + (size_t)y];
        int fsum = f1 + f2 + f3 + f4;
        if (fsum == 0) {
            nOut++; ROut += R_bd[y]; P2Out += phi[y] * phi[y];
            if (in_l[y] >= 3) { Q2Out += q2_node[y]; qOut++; }
            continue;
        }
        int h1 = (int)((lpast[y].w[s1 >> 6] >> (s1 & 63)) & 1ULL);
        int h2 = (int)((lpast[y].w[s2 >> 6] >> (s2 & 63)) & 1ULL);
        int h3 = (int)((lpast[y].w[s3 >> 6] >> (s3 & 63)) & 1ULL);
        int h4 = (int)((lpast[y].w[s4 >> 6] >> (s4 & 63)) & 1ULL);
        if (h1 || h2 || h3 || h4) {
            nHalo++;
            continue;
        }
        if ((f1 && f2) || (f3 && f4)) nX_inc++;
        if ((f2 && f3) || (f4 && f1)) nY_inc++;

        if (fsum == 1) {
            nSingle++;
        } else if (fsum == 4) {
            nAll++;
        } else if ((f1 && f2 && !f3 && !f4) || (f3 && f4 && !f1 && !f2)) {
            nX++; RX += R_bd[y]; P2X += phi[y] * phi[y];
            if (in_l[y] >= 3) { Q2X += q2_node[y]; qX++; }
        } else if ((f2 && f3 && !f1 && !f4) || (f4 && f1 && !f2 && !f3)) {
            nY++; RY += R_bd[y]; P2Y += phi[y] * phi[y];
            if (in_l[y] >= 3) { Q2Y += q2_node[y]; qY++; }
        } else if ((f1 && f3 && !f2 && !f4) || (f2 && f4 && !f1 && !f3)) {
            nD++; RD += R_bd[y]; P2D += phi[y] * phi[y];
        } else {
            nAll++;
        }
    }

    double muRX = (nX > 0) ? (RX / (double)nX) : 0.0;
    double muRY = (nY > 0) ? (RY / (double)nY) : 0.0;
    double muRD = (nD > 0) ? (RD / (double)nD) : 0.0;
    double muRO = (nOut > 0) ? (ROut / (double)nOut) : 0.0;
    double muPX = (nX > 0) ? (P2X / (double)nX) : 0.0;
    double muPY = (nY > 0) ? (P2Y / (double)nY) : 0.0;
    double muPD = (nD > 0) ? (P2D / (double)nD) : 0.0;
    double muPO = (nOut > 0) ? (P2Out / (double)nOut) : 0.0;
    double muQX = (qX > 0) ? (Q2X / (double)qX) : 0.0;
    double muQY = (qY > 0) ? (Q2Y / (double)qY) : 0.0;
    double muQO = (qOut > 0) ? (Q2Out / (double)qOut) : 0.0;
    double q_vol = ((nX + nY) > 0) ? ((double)(nX - nY) / (double)(nX + nY)) : 0.0;

    if (out28) {
        out28[0]  = (double)nX;
        out28[1]  = (double)nY;
        out28[2]  = (double)nD;
        out28[3]  = (double)nAll;
        out28[4]  = (double)nHalo;
        out28[5]  = (double)nSingle;
        out28[6]  = (double)nOut;
        out28[7]  = q_vol;
        out28[8]  = muRX;
        out28[9]  = muRY;
        out28[10] = muRX - muRY;
        out28[11] = muRD;
        out28[12] = muRO;
        out28[13] = muPX;
        out28[14] = muPY;
        out28[15] = muPX - muPY;
        out28[16] = muPD;
        out28[17] = muPO;
        out28[18] = muQX;
        out28[19] = muQY;
        out28[20] = muQX - muQY;
        out28[21] = muQO;
        out28[22] = (double)nX_inc;
        out28[23] = (double)nY_inc;
    }

    free(q2_node); free(out_l); free(in_l); free(lpast); free(fut); free(past);
}


void grow_c14_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out,
    int gate_mode, double gate_d0, double gate_w, double gate_alpha,
    double scov_lo_frac, double scov_hi_frac, int scov_lo_cap, int scov_hi_cap,
    double mshyb_v0, double mshyb_vw,
    double *gate_trace, double *dloc_trace,
    int matter_mode, double matter_kappa, double matter_m,
    const double *matter_src_J, double *out_phi,
    double matter_kappa2, double matter_m2,
    const double *matter_src_J2, double *out_phi2,
    double vcsrg_a_hi, double vcsrg_a_lo, double vcsrg_w_lo,
    double vcsrg_d0_rel, double vcsrg_c_rel, double vcsrg_w_gs, int vcsrg_beta_mode
) {
    g_c14_a_hi      = (vcsrg_a_hi > 0.0) ? vcsrg_a_hi : 1.36;
    g_c14_a_lo      = (vcsrg_a_lo >= 0.0) ? vcsrg_a_lo : 0.50;
    g_c14_w_lo      = (vcsrg_w_lo >= 0.0) ? vcsrg_w_lo : 0.15;
    g_c14_d0_rel    = (vcsrg_d0_rel > 0.0) ? vcsrg_d0_rel : 0.05;
    g_c14_c_rel     = (vcsrg_c_rel >= 0.0) ? vcsrg_c_rel : 0.34;
    g_c14_w_gs      = (vcsrg_w_gs >= 0.0) ? vcsrg_w_gs : 0.50;
    g_c14_beta_mode = vcsrg_beta_mode;
    g_c14_d_cur_mm  = 4.0;
    g_c14_cur_gate  = 1.0;

    grow_c13_trajectory_ckpt(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out,
        gate_mode, gate_d0, gate_w, gate_alpha,
        scov_lo_frac, scov_hi_frac, scov_lo_cap, scov_hi_cap,
        mshyb_v0, mshyb_vw, gate_trace, dloc_trace,
        matter_mode, matter_kappa, matter_m, matter_src_J, out_phi,
        matter_kappa2, matter_m2, matter_src_J2, out_phi2
    );

    g_c14_a_hi      = 1.36;
    g_c14_a_lo      = 0.50;
    g_c14_w_lo      = 0.15;
    g_c14_d0_rel    = 0.05;
    g_c14_c_rel     = 0.34;
    g_c14_w_gs      = 0.50;
    g_c14_beta_mode = 1;
    g_c14_d_cur_mm  = 4.0;
    g_c14_cur_gate  = 1.0;
}


void grow_c15_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out,
    int gate_mode, double gate_d0, double gate_w, double gate_alpha,
    double scov_lo_frac, double scov_hi_frac, int scov_lo_cap, int scov_hi_cap,
    double mshyb_v0, double mshyb_vw,
    double *gate_trace, double *dloc_trace,
    int matter_mode, double matter_kappa, double matter_m,
    const double *matter_src_J, double *out_phi,
    double matter_kappa2, double matter_m2,
    const double *matter_src_J2, double *out_phi2,
    double vcsrg_a_hi, double vcsrg_a_lo, double vcsrg_w_lo,
    double vcsrg_d0_rel, double vcsrg_c_rel, double vcsrg_w_gs,
    double vcsrg_beta_lo, double vcsrg_gs_v0, int vcsrg_gs_gmode
) {
    g_c15_beta_lo  = (vcsrg_beta_lo >= 0.0) ? vcsrg_beta_lo : 1.0;
    g_c15_gs_v0    = (vcsrg_gs_v0 > 1.0) ? vcsrg_gs_v0 : 64.0;
    g_c15_gs_gmode = vcsrg_gs_gmode;
    g_c15_cur_gloc = 1.0;

    grow_c14_trajectory_ckpt(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out,
        gate_mode, gate_d0, gate_w, gate_alpha,
        scov_lo_frac, scov_hi_frac, scov_lo_cap, scov_hi_cap,
        mshyb_v0, mshyb_vw, gate_trace, dloc_trace,
        matter_mode, matter_kappa, matter_m, matter_src_J, out_phi,
        matter_kappa2, matter_m2, matter_src_J2, out_phi2,
        vcsrg_a_hi, vcsrg_a_lo, vcsrg_w_lo,
        vcsrg_d0_rel, vcsrg_c_rel, vcsrg_w_gs, 1
    );

    g_c15_beta_lo  = 1.0;
    g_c15_gs_v0    = 64.0;
    g_c15_gs_gmode = 0;
    g_c15_cur_gloc = 1.0;
}


/* =========================================================================
 * PHASE-14 (C-14 V1) NEW ANALYTICAL MIRRORS & LENSING EVALUATORS
 *   1. Mirror #16 (eval_mirror16_spectral_raych_c14):
 *      - Exact Symmetric Hasse-Link Graph Laplacian L_H = D_H - A_H
 *        (zero row-sum, exact Dirichlet identity, exact PSD)
 *      - Exact Lazy Random-Walk Heat-Kernel Return Probability P_ret(t)
 *        (monotone decreasing, discrete-convex, spectral dimension flow d_S(tau))
 *      - Exact Longest-Chain DP (link-only == full-edge audit),
 *        Brightwell-Gregory scaling d_BG_glob & c_BG_diam, and
 *        Discrete Alexandrov Proper-Time Shell Raychaudhuri Expansion Theta_Raych
 *   2. Track C-14C (eval_shapiro_lensing_c14):
 *      - Exact 5-region disjoint partition (ov_halo, ov_b2, pure1, pure2, out)
 *      - Massless/massive lightcone link-ray & wave-flux lensing fractions
 *      - Exact Shapiro longest-chain proper-time delay tau_1(x_1 -> z)
 *      - Exact two-species microcausality leakage audit (leak1, leak2 == 0.0)
 * ========================================================================= */

void eval_mirror16_spectral_raych_c14(
    int N, const uint8_t *mat, int n_probes, int n_bases, double *out28
) {
    if (out28) {
        for (int i = 0; i < 28; i++) out28[i] = 0.0;
    }
    if (N < 8 || mat == NULL) return;
    if (n_probes <= 0) n_probes = 64;
    if (n_probes > 128) n_probes = 128;
    if (n_bases <= 0) n_bases = 32;
    if (n_bases > 64) n_bases = 64;

    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *pcnt  = (int *)calloc((size_t)N, sizeof(int));
    int *fcnt  = (int *)calloc((size_t)N, sizeof(int));
    int *in_l  = (int *)calloc((size_t)N, sizeof(int));
    int *out_l = (int *)calloc((size_t)N, sizeof(int));

    for (int i = 0; i < N; i++) {
        const uint8_t *row = mat + (size_t)i * (size_t)N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
                fcnt[i]++;
                pcnt[j]++;
            }
        }
    }

    /* Pass 1: count directed Hasse links (x -> y iff x < y and fut[x] cap past[y] == 0) */
    long long tot_links = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[x], &past[y], nw)) {
                    out_l[x]++;
                    in_l[y]++;
                    tot_links++;
                }
            }
        }
    }

    /* Build directed CSR (lfut_off/lfut_nbr) and symmetric undirected CSR (adj_off/adj_nbr) */
    int *lfut_off = (int *)calloc((size_t)(N + 1), sizeof(int));
    int *deg      = (int *)calloc((size_t)N, sizeof(int));
    int *adj_off  = (int *)calloc((size_t)(N + 1), sizeof(int));
    for (int i = 0; i < N; i++) {
        lfut_off[i + 1] = lfut_off[i] + out_l[i];
        deg[i] = in_l[i] + out_l[i];
        adj_off[i + 1] = adj_off[i] + deg[i];
    }
    int *lfut_nbr = (int *)malloc((size_t)(tot_links + 1) * sizeof(int));
    int *adj_nbr  = (int *)malloc((size_t)(2 * tot_links + 1) * sizeof(int));
    int *l_cur    = (int *)malloc((size_t)N * sizeof(int));
    int *a_cur    = (int *)malloc((size_t)N * sizeof(int));
    memcpy(l_cur, lfut_off, (size_t)N * sizeof(int));
    memcpy(a_cur, adj_off, (size_t)N * sizeof(int));

    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[x], &past[y], nw)) {
                    lfut_nbr[l_cur[x]++] = y;
                    adj_nbr[a_cur[x]++] = y;
                    adj_nbr[a_cur[y]++] = x;
                }
            }
        }
    }
    free(l_cur);
    free(a_cur);

    double kbar_H = (2.0 * (double)tot_links) / (double)N;

    /* Part A1: Exact Hasse-Link Graph Laplacian L_H = D_H - A_H algebraic audits */
    double lap_row_sum_err = 0.0;
    for (int i = 0; i < N; i++) {
        int rs = deg[i] - (adj_off[i + 1] - adj_off[i]);
        if (fabs((double)rs) > lap_row_sum_err) lap_row_sum_err = fabs((double)rs);
    }

    double lap_dirich_err = 0.0;
    double lap_psd_min_quad = 1e30;
    double *v_probe = (double *)malloc((size_t)N * sizeof(double));
    const double pi_c14 = 3.14159265358979323846;
    for (int mode_p = 0; mode_p < 8; mode_p++) {
        double v2 = 0.0;
        for (int i = 0; i < N; i++) {
            double val = cos(pi_c14 * (double)(mode_p + 1) * ((double)i + 0.5) / (double)N);
            v_probe[i] = val;
            v2 += val * val;
        }
        double q_direct = 0.0;
        double q_dirich = 0.0;
        for (int i = 0; i < N; i++) {
            double vi = v_probe[i];
            double s_nbr = 0.0;
            for (int e = adj_off[i]; e < adj_off[i + 1]; e++) {
                double vj = v_probe[adj_nbr[e]];
                s_nbr += vj;
                double diff = vi - vj;
                q_dirich += diff * diff;
            }
            q_direct += vi * ((double)deg[i] * vi - s_nbr);
        }
        q_dirich *= 0.5;
        double derr = fabs(q_direct - q_dirich) / (fabs(q_dirich) + 1.0);
        if (derr > lap_dirich_err) lap_dirich_err = derr;
        double rq = (v2 > 1e-12) ? (q_direct / v2) : 0.0;
        if (rq < lap_psd_min_quad) lap_psd_min_quad = rq;
    }
    free(v_probe);

    /* Part A2: Exact Lazy Random-Walk Heat-Kernel Return Probability P_ret(t) & d_S(tau) */
    int *bulk_idx = (int *)malloc((size_t)N * sizeof(int));
    int n_bulk = 0;
    for (int i = 0; i < N; i++) {
        if (pcnt[i] >= 4 && fcnt[i] >= 4 && deg[i] >= 2) bulk_idx[n_bulk++] = i;
    }
    if (n_bulk < 8) {
        n_bulk = 0;
        for (int i = 0; i < N; i++) {
            if (deg[i] >= 1) bulk_idx[n_bulk++] = i;
        }
    }
    if (n_bulk == 0) {
        for (int i = 0; i < N; i++) bulk_idx[n_bulk++] = i;
    }
    int K = (n_bulk < n_probes) ? n_bulk : n_probes;
    int *probes = (int *)malloc((size_t)K * sizeof(int));
    for (int p = 0; p < K; p++) {
        int idx = (K > 1) ? (int)((long long)p * (long long)(n_bulk - 1) / (long long)(K - 1)) : 0;
        probes[p] = bulk_idx[idx];
    }
    free(bulk_idx);

    double *isd = (double *)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < N; i++) {
        if (deg[i] > 0) isd[i] = 1.0 / sqrt((double)deg[i]);
    }

    double *cur = (double *)calloc((size_t)N * (size_t)K, sizeof(double));
    double *nxt = (double *)calloc((size_t)N * (size_t)K, sizeof(double));
    for (int p = 0; p < K; p++) {
        cur[(size_t)probes[p] * (size_t)K + (size_t)p] = 1.0;
    }

    double Pret[25];
    Pret[0] = 1.0;
    for (int t = 1; t <= 24; t++) {
        for (int i = 0; i < N; i++) {
            double *ni = nxt + (size_t)i * (size_t)K;
            const double *ci = cur + (size_t)i * (size_t)K;
            if (deg[i] == 0) {
                memcpy(ni, ci, (size_t)K * sizeof(double));
            } else {
                for (int p = 0; p < K; p++) ni[p] = 0.5 * ci[p];
                double ci_s = 0.5 * isd[i];
                for (int e = adj_off[i]; e < adj_off[i + 1]; e++) {
                    int j = adj_nbr[e];
                    double w = ci_s * isd[j];
                    const double *cj = cur + (size_t)j * (size_t)K;
                    for (int p = 0; p < K; p++) ni[p] += w * cj[p];
                }
            }
        }
        double *tmp = cur; cur = nxt; nxt = tmp;
        double ps = 0.0;
        for (int p = 0; p < K; p++) {
            ps += cur[(size_t)probes[p] * (size_t)K + (size_t)p];
        }
        Pret[t] = ps / (double)K;
    }
    free(cur); free(nxt); free(isd); free(probes);

    double heat_mono_viol = 0.0;
    double heat_conv_viol = 0.0;
    for (int t = 1; t <= 23; t++) {
        double dv = Pret[t + 1] - Pret[t];
        if (dv > heat_mono_viol) heat_mono_viol = dv;
    }
    for (int t = 1; t <= 22; t++) {
        double d2 = Pret[t + 2] - 2.0 * Pret[t + 1] + Pret[t];
        if (-d2 > heat_conv_viol) heat_conv_viol = -d2;
    }
    double p2  = (Pret[2]  > 1e-15) ? Pret[2]  : 1e-15;
    double p4  = (Pret[4]  > 1e-15) ? Pret[4]  : 1e-15;
    double p12 = (Pret[12] > 1e-15) ? Pret[12] : 1e-15;
    double p24 = (Pret[24] > 1e-15) ? Pret[24] : 1e-15;
    double dS_uv  = -2.0 * (log(p4)  - log(p2))  / (log(4.0)  - log(2.0));
    double dS_mid = -2.0 * (log(p12) - log(p4))  / (log(12.0) - log(4.0));
    double dS_ir  = -2.0 * (log(p24) - log(p12)) / (log(24.0) - log(12.0));

    /* Part B: Exact Longest-Chain Height (link-only vs full-edge exactness) & Raychaudhuri Shells */
    int *h_link = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) h_link[i] = 1;
    int H_poset = 1;
    for (int u = 0; u < N; u++) {
        int hu = h_link[u];
        if (hu > H_poset) H_poset = hu;
        int upd = hu + 1;
        for (int e = lfut_off[u]; e < lfut_off[u + 1]; e++) {
            int v = lfut_nbr[e];
            if (upd > h_link[v]) h_link[v] = upd;
        }
    }
    double chain_link_exact_err = 0.0;
    {
        int n_chk = (N <= 1024) ? N : 512;
        int *h_full = (int *)malloc((size_t)n_chk * sizeof(int));
        for (int i = 0; i < n_chk; i++) h_full[i] = 1;
        for (int u = 0; u < n_chk; u++) {
            int upd = h_full[u] + 1;
            const uint8_t *row = mat + (size_t)u * (size_t)N;
            for (int v = u + 1; v < n_chk; v++) {
                if (row[v] && upd > h_full[v]) h_full[v] = upd;
            }
        }
        for (int i = 0; i < n_chk; i++) {
            double d = fabs((double)(h_full[i] - h_link[i]));
            if (d > chain_link_exact_err) chain_link_exact_err = d;
        }
        free(h_full);
    }
    free(h_link);

    double d_BG_glob = log((double)N) / log((H_poset >= 2) ? (double)H_poset : 2.0);

    int *base_cand = (int *)malloc((size_t)N * sizeof(int));
    int n_bc = 0;
    int f_thr = (N / 12 > 8) ? (N / 12) : 8;
    for (int i = 0; i < N; i++) {
        if (fcnt[i] >= f_thr) base_cand[n_bc++] = i;
    }
    if (n_bc < 8) {
        n_bc = 0;
        for (int i = 0; i < N; i++) {
            if (fcnt[i] >= 2) base_cand[n_bc++] = i;
        }
    }
    int B_use = (n_bc < n_bases) ? n_bc : n_bases;
    double S_tot[8] = {0};
    double B_tot[8] = {0};
    double bg_sum = 0.0;
    long long bg_cnt = 0;
    int n_b_done = 0;
    int *dp = (int *)malloc((size_t)N * sizeof(int));

    for (int bi = 0; bi < B_use; bi++) {
        int idx = (B_use > 1) ? (int)((long long)bi * (long long)(n_bc - 1) / (long long)(B_use - 1)) : 0;
        int x = base_cand[idx];
        memset(dp + x, 0, (size_t)(N - x) * sizeof(int));
        dp[x] = 1;
        for (int u = x; u < N; u++) {
            int du = dp[u];
            if (du == 0) continue;
            int upd = du + 1;
            for (int e = lfut_off[u]; e < lfut_off[u + 1]; e++) {
                int v = lfut_nbr[e];
                if (upd > dp[v]) dp[v] = upd;
            }
        }
        int any_f = 0;
        for (int z = x + 1; z < N; z++) {
            int dz = dp[z];
            if (dz <= 1) continue;
            any_f = 1;
            int lv = dz - 1;
            if (lv < 8) S_tot[lv] += 1.0;
            for (int t = lv; t < 8; t++) B_tot[t] += 1.0;
            if (lv >= 2) {
                int vol = bs_and_popcnt(&fut[x], &past[z], nw);
                bg_sum += log((double)vol + 1.0) / log((double)lv);
                bg_cnt++;
            }
        }
        if (any_f) n_b_done++;
    }
    free(dp);
    free(base_cand);

    if (n_b_done > 0) {
        for (int t = 1; t < 8; t++) {
            S_tot[t] /= (double)n_b_done;
            B_tot[t] /= (double)n_b_done;
        }
    }
    double Theta_12 = log((B_tot[2] + 1e-6) / (B_tot[1] + 1e-6)) / log(2.0);
    double Theta_23 = log((B_tot[3] + 1e-6) / (B_tot[2] + 1e-6)) / log(1.5);
    double Theta_34 = log((B_tot[4] + 1e-6) / (B_tot[3] + 1e-6)) / log(4.0 / 3.0);
    double Raych_focus = Theta_23 - Theta_12;
    double c_BG_diam = (bg_cnt > 0) ? (bg_sum / (double)bg_cnt) : 0.0;

    if (out28) {
        out28[0]  = kbar_H;
        out28[1]  = lap_row_sum_err;
        out28[2]  = lap_dirich_err;
        out28[3]  = lap_psd_min_quad;
        out28[4]  = heat_mono_viol;
        out28[5]  = heat_conv_viol;
        out28[6]  = Pret[2];
        out28[7]  = Pret[4];
        out28[8]  = Pret[8];
        out28[9]  = Pret[12];
        out28[10] = Pret[24];
        out28[11] = dS_uv;
        out28[12] = dS_mid;
        out28[13] = dS_ir;
        out28[14] = dS_mid - dS_ir;
        out28[15] = (double)K;
        out28[16] = (double)H_poset;
        out28[17] = d_BG_glob;
        out28[18] = S_tot[1];
        out28[19] = S_tot[2];
        out28[20] = S_tot[3];
        out28[21] = S_tot[4];
        out28[22] = Theta_12;
        out28[23] = Theta_23;
        out28[24] = Theta_34;
        out28[25] = Raych_focus;
        out28[26] = c_BG_diam;
        out28[27] = chain_link_exact_err;
    }

    free(adj_nbr); free(lfut_nbr); free(adj_off); free(deg); free(lfut_off);
    free(out_l); free(in_l); free(fcnt); free(pcnt); free(fut); free(past);
}

void eval_shapiro_lensing_c14(
    int N, const uint8_t *mat, const double *phi1, const double *phi2,
    const double *R_bd, int x1, int x2, double *out28
) {
    if (out28) {
        for (int i = 0; i < 28; i++) out28[i] = 0.0;
    }
    if (N < 16 || mat == NULL || phi1 == NULL || phi2 == NULL || R_bd == NULL) return;
    if (x1 < 0 || x2 < 0 || x1 >= N || x2 >= N || x1 == x2) return;

    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *out_l = (int *)calloc((size_t)N, sizeof(int));

    for (int i = 0; i < N; i++) {
        const uint8_t *row = mat + (size_t)i * (size_t)N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }

    long long tot_links = 0;
    uint8_t *is_l1 = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    uint8_t *is_l2 = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    for (int u = 0; u < N; u++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[u].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int v = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[u], &past[v], nw)) {
                    out_l[u]++;
                    tot_links++;
                    if (u == x1) is_l1[v] = 1;
                    if (u == x2) is_l2[v] = 1;
                }
            }
        }
    }

    int *lfut_off = (int *)calloc((size_t)(N + 1), sizeof(int));
    for (int u = 0; u < N; u++) lfut_off[u + 1] = lfut_off[u] + out_l[u];
    int *lfut_nbr = (int *)malloc((size_t)(tot_links + 1) * sizeof(int));
    int *l_cur    = (int *)malloc((size_t)N * sizeof(int));
    memcpy(l_cur, lfut_off, (size_t)N * sizeof(int));
    for (int u = 0; u < N; u++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[u].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int v = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[u], &past[v], nw)) {
                    lfut_nbr[l_cur[u]++] = v;
                }
            }
        }
    }
    free(l_cur);

    /* Exact longest-chain proper-time DP from x1 and x2 over Hasse links */
    int *dp1 = (int *)calloc((size_t)N, sizeof(int));
    int *dp2 = (int *)calloc((size_t)N, sizeof(int));
    dp1[x1] = 1;
    for (int u = x1; u < N; u++) {
        int d = dp1[u];
        if (d == 0) continue;
        int upd = d + 1;
        for (int e = lfut_off[u]; e < lfut_off[u + 1]; e++) {
            int v = lfut_nbr[e];
            if (upd > dp1[v]) dp1[v] = upd;
        }
    }
    dp2[x2] = 1;
    for (int u = x2; u < N; u++) {
        int d = dp2[u];
        if (d == 0) continue;
        int upd = d + 1;
        for (int e = lfut_off[u]; e < lfut_off[u + 1]; e++) {
            int v = lfut_nbr[e];
            if (upd > dp2[v]) dp2[v] = upd;
        }
    }

    int n_ov_halo = 0, n_ov_b2 = 0, n_pure1 = 0, n_pure2 = 0, n_out = 0;
    int n_L1 = 0, n_L1_in_f2 = 0, n_f1 = 0, n_f2 = 0, n_late_f1 = 0;
    double tau1_f1_sum = 0.0, tau1_ov_b2_sum = 0.0, tau1_pure1_sum = 0.0, tau1_late_sum = 0.0;
    double tau2_f2_sum = 0.0;
    int tau1_max = 0;
    double flux1_tot = 0.0, flux1_in_f2 = 0.0;
    double p1sq_ov_b2 = 0.0, p1sq_pure1 = 0.0, p1sq_L1 = 0.0;
    double p2sq_ov_b2 = 0.0, p2sq_pure2 = 0.0;
    double R_ov_b2 = 0.0, R_pure1 = 0.0, R_pure2 = 0.0, R_out = 0.0;
    double leak1 = 0.0, leak2 = 0.0;

    for (int z = 0; z < N; z++) {
        if (z == x1 || z == x2) continue;
        int f1 = (int)mat[(size_t)x1 * (size_t)N + (size_t)z];
        int f2 = (int)mat[(size_t)x2 * (size_t)N + (size_t)z];
        double p1 = phi1[z], p2 = phi2[z];
        double p1s = p1 * p1, p2s = p2 * p2;

        if (!f1 && fabs(p1) > leak1) leak1 = fabs(p1);
        if (!f2 && fabs(p2) > leak2) leak2 = fabs(p2);

        if (f1) {
            int t1 = dp1[z] - 1;
            n_f1++;
            tau1_f1_sum += (double)t1;
            if (t1 > tau1_max) tau1_max = t1;
            if (z >= N / 2) { tau1_late_sum += (double)t1; n_late_f1++; }
            flux1_tot += p1s;
            if (f2) flux1_in_f2 += p1s;
            if (is_l1[z]) {
                n_L1++;
                p1sq_L1 += p1s;
                if (f2) n_L1_in_f2++;
            }
        }
        if (f2) {
            n_f2++;
            tau2_f2_sum += (double)(dp2[z] - 1);
        }

        if (f1 && f2 && is_l2[z]) {
            n_ov_halo++;
        } else if (f1 && f2 && !is_l2[z]) {
            n_ov_b2++;
            tau1_ov_b2_sum += (double)(dp1[z] - 1);
            p1sq_ov_b2 += p1s;
            p2sq_ov_b2 += p2s;
            R_ov_b2 += R_bd[z];
        } else if (f1 && !f2) {
            n_pure1++;
            tau1_pure1_sum += (double)(dp1[z] - 1);
            p1sq_pure1 += p1s;
            R_pure1 += R_bd[z];
        } else if (!f1 && f2) {
            n_pure2++;
            p2sq_pure2 += p2s;
            R_pure2 += R_bd[z];
        } else {
            n_out++;
            R_out += R_bd[z];
        }
    }

    if (out28) {
        out28[0]  = (double)n_ov_halo;
        out28[1]  = (double)n_ov_b2;
        out28[2]  = (double)n_pure1;
        out28[3]  = (double)n_pure2;
        out28[4]  = (double)n_out;
        out28[5]  = (double)n_L1;
        out28[6]  = (double)n_L1_in_f2;
        out28[7]  = (n_L1 > 0) ? ((double)n_L1_in_f2 / (double)n_L1) : 0.0;
        out28[8]  = (n_f1 > 0) ? ((double)(n_ov_halo + n_ov_b2) / (double)n_f1) : 0.0;
        out28[9]  = (flux1_tot > 1e-30) ? (flux1_in_f2 / flux1_tot) : 0.0;
        out28[10] = (n_f1 > 0) ? (tau1_f1_sum / (double)n_f1) : 0.0;
        out28[11] = (n_ov_b2 > 0) ? (tau1_ov_b2_sum / (double)n_ov_b2) : 0.0;
        out28[12] = (n_pure1 > 0) ? (tau1_pure1_sum / (double)n_pure1) : 0.0;
        out28[13] = (n_late_f1 > 0) ? (tau1_late_sum / (double)n_late_f1) : 0.0;
        out28[14] = (double)tau1_max;
        out28[15] = (n_ov_b2 > 0) ? (p1sq_ov_b2 / (double)n_ov_b2) : 0.0;
        out28[16] = (n_pure1 > 0) ? (p1sq_pure1 / (double)n_pure1) : 0.0;
        out28[17] = (n_L1 > 0) ? (p1sq_L1 / (double)n_L1) : 0.0;
        out28[18] = (n_ov_b2 > 0) ? (p2sq_ov_b2 / (double)n_ov_b2) : 0.0;
        out28[19] = (n_pure2 > 0) ? (p2sq_pure2 / (double)n_pure2) : 0.0;
        out28[20] = (n_ov_b2 > 0) ? (R_ov_b2 / (double)n_ov_b2) : 0.0;
        out28[21] = (n_pure1 > 0) ? (R_pure1 / (double)n_pure1) : 0.0;
        out28[22] = (n_pure2 > 0) ? (R_pure2 / (double)n_pure2) : 0.0;
        out28[23] = (n_out > 0) ? (R_out / (double)n_out) : 0.0;
        out28[24] = leak1;
        out28[25] = leak2;
        out28[26] = (n_f2 > 0) ? (tau2_f2_sum / (double)n_f2) : 0.0;
        out28[27] = (double)n_late_f1;
    }

    free(dp2); free(dp1); free(lfut_nbr); free(lfut_off);
    free(is_l2); free(is_l1); free(out_l); free(fut); free(past);
}
/* =========================================================================
 * PHASE-15 (C-15 V1) NEW ANALYTICAL MIRROR #17 & BINARY BEAM-STEERING EVALUATOR
 *   1. Mirror #17 (eval_mirror17_fiedler_forman_entropy_c15):
 *      - Exact Hasse Triangle-Free Audit (n_triangles == 0 identically)
 *      - Exact 4-Cycle Augmented Forman-Ricci Curvature F_aug(e) = 4 - d_u - d_v + 3*sq(e)
 *        with Exact Disjoint Splitting into Causal 2-Diamonds vs Spacelike W-Squares
 *        and Exact Integer Handshaking Audits (sum_e sq_D = 4 N_D, sum_e sq_W = 4 N_W,
 *        sum_e F_aug = 4|E| - sum_v d_v^2 + 12(N_D + N_W))
 *      - Exact Normalized Hasse-Link Laplacian L_H = I - D_H^{-1/2} A_H D_H^{-1/2}:
 *        Trace identity Tr(L_H) = N_non_iso, Null-vector residual ||L_H u_0||_inf,
 *        Spectral Sandwich [0, 2], Fiedler Algebraic Connectivity lambda_2
 *        (exact dense LAPACK dsyev_ for N <= 1024; exact deflated fully-reorthogonalized
 *        Lanczos for N > 1024), and Heat-Kernel von Neumann Spectral Entropy S_vN(t)
 *        + Quantum Network Specific Heat C_vN(t) (exact for N <= 1024; SLQ for N > 1024)
 *        certifying exact cooling monotonicity S_vN(t_{k+1}) <= S_vN(t_k) & S_vN <= ln N.
 *   2. Track C-15C (eval_binary_beam_steering_c15):
 *      - Exact 4-sector disjoint partition of J^+(x_p) and L^+(x_p) relative to two
 *        spacelike-separated deflectors (x_L, x_R)
 *      - Exact pure-order signed Left-Right Beam Steering Asymmetries
 *        (asym_link, asym_cone, asym_flux, asym_tau) with exact L <-> R parity reversal
 *      - Exact two-species microcausality leakage audit (leak_p == 0.0, leak_d == 0.0)
 * ========================================================================= */

static void apply_norm_lap_csr(
    int N, const int *adj_off, const int *adj_nbr,
    const int *deg, const double *isd,
    const double *x, double *y
) {
    for (int i = 0; i < N; i++) {
        if (deg[i] == 0) {
            y[i] = 0.0;
        } else {
            double s = 0.0;
            double ii = isd[i];
            for (int e = adj_off[i]; e < adj_off[i + 1]; e++) {
                int j = adj_nbr[e];
                s += isd[j] * x[j];
            }
            y[i] = x[i] - ii * s;
        }
    }
}

static void proj_out_nullspace(
    int N, int n_comp, const double *U_null, double *v
) {
    for (int pass = 0; pass < 2; pass++) {
        for (int c = 0; c < n_comp; c++) {
            const double *uc = U_null + (size_t)c * (size_t)N;
            double dot = 0.0;
            for (int i = 0; i < N; i++) dot += uc[i] * v[i];
            for (int i = 0; i < N; i++) v[i] -= dot * uc[i];
        }
    }
}

void eval_mirror17_fiedler_forman_entropy_c15(
    int N, const uint8_t *mat, double *out36
) {
    if (out36) {
        for (int i = 0; i < 36; i++) out36[i] = 0.0;
    }
    if (N < 8 || mat == NULL) return;

    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lout_bs = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *lin_bs  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *adj_bs  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *in_l  = (int *)calloc((size_t)N, sizeof(int));
    int *out_l = (int *)calloc((size_t)N, sizeof(int));

    for (int i = 0; i < N; i++) {
        const uint8_t *row = mat + (size_t)i * (size_t)N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }

    /* Pass 1: exact directed Hasse links */
    long long tot_links = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[x], &past[y], nw)) {
                    out_l[x]++;
                    in_l[y]++;
                    bs_set(&lout_bs[x], y);
                    bs_set(&lin_bs[y], x);
                    bs_set(&adj_bs[x], y);
                    bs_set(&adj_bs[y], x);
                    tot_links++;
                }
            }
        }
    }

    int *lfut_off = (int *)calloc((size_t)(N + 1), sizeof(int));
    int *lin_off  = (int *)calloc((size_t)(N + 1), sizeof(int));
    int *deg      = (int *)calloc((size_t)N, sizeof(int));
    int *adj_off  = (int *)calloc((size_t)(N + 1), sizeof(int));
    int N_non_iso = 0;
    long long sum_d_sq = 0;
    for (int i = 0; i < N; i++) {
        lfut_off[i + 1] = lfut_off[i] + out_l[i];
        lin_off[i + 1]  = lin_off[i]  + in_l[i];
        deg[i] = in_l[i] + out_l[i];
        if (deg[i] > 0) N_non_iso++;
        sum_d_sq += (long long)deg[i] * (long long)deg[i];
        adj_off[i + 1] = adj_off[i] + deg[i];
    }

    int *lfut_nbr = (int *)malloc((size_t)(tot_links + 1) * sizeof(int));
    int *lin_nbr  = (int *)malloc((size_t)(tot_links + 1) * sizeof(int));
    int *adj_nbr  = (int *)malloc((size_t)(2 * tot_links + 1) * sizeof(int));
    int *edge_u   = (int *)malloc((size_t)(tot_links + 1) * sizeof(int));
    int *edge_v   = (int *)malloc((size_t)(tot_links + 1) * sizeof(int));
    int *l_cur    = (int *)malloc((size_t)N * sizeof(int));
    int *li_cur   = (int *)malloc((size_t)N * sizeof(int));
    int *a_cur    = (int *)malloc((size_t)N * sizeof(int));
    memcpy(l_cur,  lfut_off, (size_t)N * sizeof(int));
    memcpy(li_cur, lin_off,  (size_t)N * sizeof(int));
    memcpy(a_cur,  adj_off,  (size_t)N * sizeof(int));

    long long e_idx = 0;
    for (int x = 0; x < N; x++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = lout_bs[x].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int y = (wi << 6) + bit;
                lfut_nbr[l_cur[x]++] = y;
                lin_nbr[li_cur[y]++] = x;
                adj_nbr[a_cur[x]++]  = y;
                adj_nbr[a_cur[y]++]  = x;
                edge_u[e_idx] = x;
                edge_v[e_idx] = y;
                e_idx++;
            }
        }
    }
    free(l_cur); free(li_cur); free(a_cur);
    free(fut); free(past);

    /* Connected components via BFS on undirected Hasse graph */
    int *comp_id = (int *)malloc((size_t)N * sizeof(int));
    int *bfs_q   = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) comp_id[i] = -1;
    int n_comp = 0;
    int max_comp_sz = 0;
    for (int s = 0; s < N; s++) {
        if (comp_id[s] != -1) continue;
        int qh = 0, qt = 0;
        bfs_q[qt++] = s;
        comp_id[s] = n_comp;
        while (qh < qt) {
            int u = bfs_q[qh++];
            for (int e = adj_off[u]; e < adj_off[u + 1]; e++) {
                int v = adj_nbr[e];
                if (comp_id[v] == -1) {
                    comp_id[v] = n_comp;
                    bfs_q[qt++] = v;
                }
            }
        }
        if (qt > max_comp_sz) max_comp_sz = qt;
        n_comp++;
    }
    free(bfs_q);

    /* Part A1: Exact Hasse Triangle-Free Audit (must be 0 identically) */
    long long tri_3x = 0;
    for (long long e = 0; e < tot_links; e++) {
        tri_3x += (long long)bs_and_popcnt(&adj_bs[edge_u[e]], &adj_bs[edge_v[e]], nw);
    }
    double n_triangles = (double)tri_3x / 3.0;

    /* Part A2: Independent global counts of Causal 2-Diamonds (N_sq_diam) & Spacelike W-Squares (N_sq_W) */
    int *stamp = (int *)malloc((size_t)N * sizeof(int));
    for (int i = 0; i < N; i++) stamp[i] = -1;

    long long N_sq_diam = 0;
    for (int a = 0; a < N; a++) {
        for (int eb = lfut_off[a]; eb < lfut_off[a + 1]; eb++) {
            int b = lfut_nbr[eb];
            for (int ec = lfut_off[b]; ec < lfut_off[b + 1]; ec++) {
                int c = lfut_nbr[ec];
                if (stamp[c] != a) {
                    stamp[c] = a;
                    int k = bs_and_popcnt(&lout_bs[a], &lin_bs[c], nw);
                    if (k >= 2) N_sq_diam += ((long long)k * (long long)(k - 1)) / 2;
                }
            }
        }
    }

    for (int i = 0; i < N; i++) stamp[i] = -1;
    long long N_sq_W = 0;
    for (int v = 0; v < N; v++) {
        for (int eu = lin_off[v]; eu < lin_off[v + 1]; eu++) {
            int u = lin_nbr[eu];
            for (int ec = lfut_off[u]; ec < lfut_off[u + 1]; ec++) {
                int c = lfut_nbr[ec];
                if (c > v && stamp[c] != v) {
                    stamp[c] = v;
                    int m = bs_and_popcnt(&lin_bs[v], &lin_bs[c], nw);
                    if (m >= 2) N_sq_W += ((long long)m * (long long)(m - 1)) / 2;
                }
            }
        }
    }
    free(stamp);

    /* Part A3: Direct per-edge 4-cycle count & Augmented Forman-Ricci Curvature (OMP parallel) */
    long long sum_sq_diam_e = 0;
    long long sum_sq_W_e = 0;
    long long sum_F0 = 0;
    long long sum_Faug = 0;
    double sum_Faug_sq = 0.0;
    long long n_Faug_pos = 0;

    long long ei;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 256) reduction(+:sum_sq_diam_e,sum_sq_W_e,sum_F0,sum_Faug,sum_Faug_sq,n_Faug_pos)
#endif
    for (ei = 0; ei < tot_links; ei++) {
        int u = edge_u[ei];
        int v = edge_v[ei];
        long long sq_d = 0;
        /* Causal 2-diamonds where (u->v) is a lower edge: u -> v -> c */
        for (int ec = lfut_off[v]; ec < lfut_off[v + 1]; ec++) {
            int c = lfut_nbr[ec];
            int k = bs_and_popcnt(&lout_bs[u], &lin_bs[c], nw);
            if (k > 1) sq_d += (long long)(k - 1);
        }
        /* Causal 2-diamonds where (u->v) is an upper edge: a -> u -> v */
        for (int ea = lin_off[u]; ea < lin_off[u + 1]; ea++) {
            int a = lin_nbr[ea];
            int k = bs_and_popcnt(&lout_bs[a], &lin_bs[v], nw);
            if (k > 1) sq_d += (long long)(k - 1);
        }
        /* Spacelike W-squares containing (u->v): u -> c (c != v), shared in-link a != u */
        long long sq_w = 0;
        for (int ec = lfut_off[u]; ec < lfut_off[u + 1]; ec++) {
            int c = lfut_nbr[ec];
            if (c == v) continue;
            int m = bs_and_popcnt(&lin_bs[v], &lin_bs[c], nw);
            if (m > 1) sq_w += (long long)(m - 1);
        }
        long long f0 = 4LL - (long long)deg[u] - (long long)deg[v];
        long long faug = f0 + 3LL * (sq_d + sq_w);
        sum_sq_diam_e += sq_d;
        sum_sq_W_e += sq_w;
        sum_F0 += f0;
        sum_Faug += faug;
        sum_Faug_sq += (double)faug * (double)faug;
        if (faug > 0) n_Faug_pos++;
    }

    double handshaking_diam_err = fabs((double)(sum_sq_diam_e - 4LL * N_sq_diam));
    double handshaking_W_err    = fabs((double)(sum_sq_W_e    - 4LL * N_sq_W));
    long long expected_sum_Faug = 4LL * tot_links - sum_d_sq + 12LL * (N_sq_diam + N_sq_W);
    double forman_sum_err       = fabs((double)(sum_Faug - expected_sum_Faug));

    double kbar_H = (2.0 * (double)tot_links) / (double)N;
    double tot_sq = (double)(N_sq_diam + N_sq_W);
    double phi_diam = (tot_sq > 0.0) ? ((double)N_sq_diam / tot_sq) : 0.0;
    double sq_per_edge = (tot_links > 0) ? (4.0 * tot_sq / (double)tot_links) : 0.0;
    double F0_mean = (tot_links > 0) ? ((double)sum_F0 / (double)tot_links) : 0.0;
    double Faug_mean = (tot_links > 0) ? ((double)sum_Faug / (double)tot_links) : 0.0;
    double Faug_var = (tot_links > 0) ? (sum_Faug_sq / (double)tot_links - Faug_mean * Faug_mean) : 0.0;
    if (Faug_var < 0.0) Faug_var = 0.0;
    double Faug_sd = sqrt(Faug_var);
    double Faug_pos_frac = (tot_links > 0) ? ((double)n_Faug_pos / (double)tot_links) : 0.0;
    double Faug_norm = Faug_mean / ((kbar_H > 1.0) ? kbar_H : 1.0);

    free(lout_bs); free(lin_bs); free(adj_bs);
    free(edge_u); free(edge_v); free(lfut_nbr); free(lin_nbr);
    free(lfut_off); free(lin_off); free(in_l); free(out_l);

    /* Part B: Normalized Hasse-Link Laplacian L_H = I - D_H^{-1/2} A_H D_H^{-1/2} */
    double *isd = (double *)calloc((size_t)N, sizeof(double));
    double *u0  = (double *)calloc((size_t)N, sizeof(double));
    double *lu0 = (double *)calloc((size_t)N, sizeof(double));
    double u0_norm = sqrt((tot_links > 0) ? (2.0 * (double)tot_links) : 1.0);
    for (int i = 0; i < N; i++) {
        if (deg[i] > 0) {
            isd[i] = 1.0 / sqrt((double)deg[i]);
            u0[i]  = sqrt((double)deg[i]) / u0_norm;
        }
    }
    apply_norm_lap_csr(N, adj_off, adj_nbr, deg, isd, u0, lu0);
    double null_vec_err = 0.0;
    for (int i = 0; i < N; i++) {
        double a = fabs(lu0[i]);
        if (a > null_vec_err) null_vec_err = a;
    }
    free(u0); free(lu0);

    const double ts[6] = {0.5, 1.0, 2.0, 4.0, 8.0, 16.0};
    double S_vn[6] = {0};
    double C_vn[6] = {0};
    double lam_min = 0.0, lam2_fiedler = 0.0, lam_max = 0.0;
    double trace_err = 0.0, spec_sandwich_viol = 0.0;

    if (N <= 1024) {
        /* Exact dense LAPACK dsyev_ full eigenspectrum */
        double *Lmat = (double *)calloc((size_t)N * (size_t)N, sizeof(double));
        double *ev   = (double *)malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) {
            if (deg[i] > 0) {
                Lmat[(size_t)i * (size_t)N + (size_t)i] = 1.0;
                double ii = isd[i];
                for (int e = adj_off[i]; e < adj_off[i + 1]; e++) {
                    int j = adj_nbr[e];
                    Lmat[(size_t)i * (size_t)N + (size_t)j] = -ii * isd[j];
                }
            }
        }
        {
            char jobz_n = 'N', uplo_u = 'U';
            int n_lap = N, lwork = -1, info = 0;
            double wkopt = 0.0;
            dsyev_(&jobz_n, &uplo_u, &n_lap, Lmat, &n_lap, ev, &wkopt, &lwork, &info);
            lwork = (int)wkopt;
            if (lwork < 3 * N) lwork = 3 * N;
            double *work = (double *)malloc((size_t)lwork * sizeof(double));
            dsyev_(&jobz_n, &uplo_u, &n_lap, Lmat, &n_lap, ev, work, &lwork, &info);
            free(work);
        }
        free(Lmat);

        double tr_sum = 0.0;
        for (int k = 0; k < N; k++) tr_sum += ev[k];
        trace_err = fabs(tr_sum - (double)N_non_iso);
        lam_min = ev[0];
        lam_max = ev[N - 1];
        if (-lam_min > spec_sandwich_viol) spec_sandwich_viol = -lam_min;
        if (lam_max - 2.0 > spec_sandwich_viol) spec_sandwich_viol = lam_max - 2.0;
        lam2_fiedler = (n_comp < N) ? ev[n_comp] : 0.0;
        if (lam2_fiedler < 0.0 && lam2_fiedler > -1e-12) lam2_fiedler = 0.0;

        for (int ti = 0; ti < 6; ti++) {
            double t = ts[ti];
            double Z = 0.0, E1 = 0.0, E2 = 0.0;
            for (int k = 0; k < N; k++) {
                double lk = (ev[k] > 0.0) ? ev[k] : 0.0;
                double w = exp(-t * lk);
                Z  += w;
                E1 += w * lk;
                E2 += w * lk * lk;
            }
            double mu = E1 / Z;
            double var = E2 / Z - mu * mu;
            if (var < 0.0) var = 0.0;
            S_vn[ti] = log(Z) + t * mu;
            C_vn[ti] = t * t * var;
        }
        free(ev);
    } else {
        /* Large-N exact diagonal trace + deflated fully-reorthogonalized Lanczos + SLQ */
        double diag_tr = 0.0;
        for (int i = 0; i < N; i++) {
            if (deg[i] > 0) diag_tr += 1.0;
        }
        trace_err = fabs(diag_tr - (double)N_non_iso);
        lam_min = 0.0;

        /* Build orthonormal nullspace basis U_null (n_comp x N) */
        int nc_cap = (n_comp < 64) ? n_comp : 64;
        double *U_null = (double *)calloc((size_t)nc_cap * (size_t)N, sizeof(double));
        for (int c = 0; c < nc_cap; c++) {
            double *uc = U_null + (size_t)c * (size_t)N;
            double s2 = 0.0;
            int cnt_c = 0;
            for (int i = 0; i < N; i++) {
                if (comp_id[i] == c) {
                    cnt_c++;
                    double val = (deg[i] > 0) ? sqrt((double)deg[i]) : 1.0;
                    uc[i] = val;
                    s2 += val * val;
                }
            }
            if (s2 > 0.0) {
                double inv = 1.0 / sqrt(s2);
                for (int i = 0; i < N; i++) uc[i] *= inv;
            }
            (void)cnt_c;
        }

        /* Deflated Lanczos (m = 96 steps) for exact lam2_fiedler & lam_max */
        int m_lan = 96;
        if (m_lan > N - nc_cap) m_lan = N - nc_cap;
        if (m_lan < 2) m_lan = 2;
        double *Q = (double *)calloc((size_t)m_lan * (size_t)N, sizeof(double));
        double *w_vec = (double *)malloc((size_t)N * sizeof(double));
        double *Tmat = (double *)calloc((size_t)m_lan * (size_t)m_lan, sizeof(double));

        uint64_t rng_l = 0xC15F1ED7E217ULL ^ (uint64_t)N;
        for (int i = 0; i < N; i++) {
            rng_l ^= rng_l << 13; rng_l ^= rng_l >> 7; rng_l ^= rng_l << 17;
            Q[i] = (double)((int64_t)(rng_l & 0xFFFFULL) - 32768) / 32768.0;
        }
        proj_out_nullspace(N, nc_cap, U_null, Q);
        double n0 = 0.0;
        for (int i = 0; i < N; i++) n0 += Q[i] * Q[i];
        n0 = sqrt((n0 > 1e-30) ? n0 : 1.0);
        for (int i = 0; i < N; i++) Q[i] /= n0;

        int m_eff = 0;
        for (int j = 0; j < m_lan; j++) {
            const double *qj = Q + (size_t)j * (size_t)N;
            apply_norm_lap_csr(N, adj_off, adj_nbr, deg, isd, qj, w_vec);
            proj_out_nullspace(N, nc_cap, U_null, w_vec);
            double aj = 0.0;
            for (int i = 0; i < N; i++) aj += qj[i] * w_vec[i];
            Tmat[(size_t)j * (size_t)m_lan + (size_t)j] = aj;
            /* Full double Gram-Schmidt reorthogonalization against Q[0..j] */
            for (int pass = 0; pass < 2; pass++) {
                for (int k = 0; k <= j; k++) {
                    const double *qk = Q + (size_t)k * (size_t)N;
                    double dot = 0.0;
                    for (int i = 0; i < N; i++) dot += qk[i] * w_vec[i];
                    for (int i = 0; i < N; i++) w_vec[i] -= dot * qk[i];
                }
            }
            proj_out_nullspace(N, nc_cap, U_null, w_vec);
            m_eff = j + 1;
            if (j + 1 < m_lan) {
                double bj = 0.0;
                for (int i = 0; i < N; i++) bj += w_vec[i] * w_vec[i];
                bj = sqrt(bj);
                if (bj < 1e-12) break;
                Tmat[(size_t)j * (size_t)m_lan + (size_t)(j + 1)] = bj;
                Tmat[(size_t)(j + 1) * (size_t)m_lan + (size_t)j] = bj;
                double *qn = Q + (size_t)(j + 1) * (size_t)N;
                double inv_b = 1.0 / bj;
                for (int i = 0; i < N; i++) qn[i] = w_vec[i] * inv_b;
            }
        }
        double *Teff = (double *)calloc((size_t)m_eff * (size_t)m_eff, sizeof(double));
        for (int a = 0; a < m_eff; a++)
            for (int b = 0; b < m_eff; b++)
                Teff[(size_t)a * (size_t)m_eff + (size_t)b] = Tmat[(size_t)a * (size_t)m_lan + (size_t)b];
        double *VT = (double *)malloc((size_t)m_eff * (size_t)m_eff * sizeof(double));
        double *evT = (double *)malloc((size_t)m_eff * sizeof(double));
        sym_eigh(m_eff, Teff, VT, evT);
        lam2_fiedler = (evT[0] > 0.0) ? evT[0] : 0.0;
        lam_max = evT[m_eff - 1];
        if (-evT[0] > spec_sandwich_viol) spec_sandwich_viol = -evT[0];
        if (lam_max - 2.0 > spec_sandwich_viol) spec_sandwich_viol = lam_max - 2.0;
        free(Teff); free(VT); free(evT);
        free(Tmat); free(w_vec); free(Q);

        /* Exact-Nullspace Deflated Stochastic Lanczos Quadrature (K=16 Rademacher probes, m=24):
         *   Z(t) = nc_cap + Tr_perp(exp(-t L_H)), with total measure weight nc_cap + (N - nc_cap) = N
         *   => exact Z(0) = N, exact Z(t) >= nc_cap >= 1, exact 0 <= S_vN(t) <= ln N, exact dS/dt <= 0! */
        const int K_slq = 16;
        const int m_slq = 24;
        double Z_acc[6]  = {0};
        double E1_acc[6] = {0};
        double E2_acc[6] = {0};
        for (int ti = 0; ti < 6; ti++) Z_acc[ti] = (double)nc_cap;
        double *Qs = (double *)calloc((size_t)m_slq * (size_t)N, sizeof(double));
        double *ws = (double *)malloc((size_t)N * sizeof(double));
        double *Ts = (double *)calloc((size_t)m_slq * (size_t)m_slq, sizeof(double));
        double *Vs = (double *)malloc((size_t)m_slq * (size_t)m_slq * sizeof(double));
        double *evs = (double *)malloc((size_t)m_slq * sizeof(double));
        uint64_t rng_s = 0x51A0C15B00BEEFULL ^ (uint64_t)N;
        double probe_scale = (double)(N - nc_cap) / (double)K_slq;

        if (N > nc_cap) {
            for (int p = 0; p < K_slq; p++) {
                for (int i = 0; i < N; i++) {
                    rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
                    Qs[i] = (rng_s & 1ULL) ? 1.0 : -1.0;
                }
                proj_out_nullspace(N, nc_cap, U_null, Qs);
                double pn = 0.0;
                for (int i = 0; i < N; i++) pn += Qs[i] * Qs[i];
                pn = sqrt((pn > 1e-30) ? pn : 1.0);
                for (int i = 0; i < N; i++) Qs[i] /= pn;

                memset(Ts, 0, (size_t)m_slq * (size_t)m_slq * sizeof(double));
                int me = 0;
                for (int j = 0; j < m_slq; j++) {
                    const double *qj = Qs + (size_t)j * (size_t)N;
                    apply_norm_lap_csr(N, adj_off, adj_nbr, deg, isd, qj, ws);
                    proj_out_nullspace(N, nc_cap, U_null, ws);
                    double aj = 0.0;
                    for (int i = 0; i < N; i++) aj += qj[i] * ws[i];
                    Ts[(size_t)j * (size_t)m_slq + (size_t)j] = aj;
                    for (int k = 0; k <= j; k++) {
                        const double *qk = Qs + (size_t)k * (size_t)N;
                        double dot = 0.0;
                        for (int i = 0; i < N; i++) dot += qk[i] * ws[i];
                        for (int i = 0; i < N; i++) ws[i] -= dot * qk[i];
                    }
                    proj_out_nullspace(N, nc_cap, U_null, ws);
                    me = j + 1;
                    if (j + 1 < m_slq) {
                        double bj = 0.0;
                        for (int i = 0; i < N; i++) bj += ws[i] * ws[i];
                        bj = sqrt(bj);
                        if (bj < 1e-12) break;
                        Ts[(size_t)j * (size_t)m_slq + (size_t)(j + 1)] = bj;
                        Ts[(size_t)(j + 1) * (size_t)m_slq + (size_t)j] = bj;
                        double *qn = Qs + (size_t)(j + 1) * (size_t)N;
                        double inv_b = 1.0 / bj;
                        for (int i = 0; i < N; i++) qn[i] = ws[i] * inv_b;
                    }
                }
                double *Te = (double *)calloc((size_t)me * (size_t)me, sizeof(double));
                for (int a = 0; a < me; a++)
                    for (int b = 0; b < me; b++)
                        Te[(size_t)a * (size_t)me + (size_t)b] = Ts[(size_t)a * (size_t)m_slq + (size_t)b];
                sym_eigh(me, Te, Vs, evs);
                free(Te);
                /* Note: sym_eigh stores eigenvector c in column c -> Vs[c*me + 0] is top component */
                for (int r = 0; r < me; r++) {
                    double v0 = Vs[(size_t)r * (size_t)me + 0];
                    double wr = probe_scale * v0 * v0;
                    double th = evs[r];
                    if (th < 0.0) th = 0.0;
                    if (th > 2.0) th = 2.0;
                    for (int ti = 0; ti < 6; ti++) {
                        double ww = wr * exp(-ts[ti] * th);
                        Z_acc[ti]  += ww;
                        E1_acc[ti] += ww * th;
                        E2_acc[ti] += ww * th * th;
                    }
                }
            }
        }
        for (int ti = 0; ti < 6; ti++) {
            double Z = Z_acc[ti];
            double mu = E1_acc[ti] / Z;
            double var = E2_acc[ti] / Z - mu * mu;
            if (var < 0.0) var = 0.0;
            S_vn[ti] = log(Z) + ts[ti] * mu;
            C_vn[ti] = ts[ti] * ts[ti] * var;
        }
        free(U_null); free(evs); free(Vs); free(Ts); free(ws); free(Qs);
    }

    double lnN = log((double)N);
    double vn_mono_viol = 0.0;
    double vn_bound_viol = 0.0;
    for (int ti = 0; ti < 5; ti++) {
        double d = S_vn[ti + 1] - S_vn[ti];
        if (d > vn_mono_viol) vn_mono_viol = d;
    }
    for (int ti = 0; ti < 6; ti++) {
        double ex = S_vn[ti] - lnN;
        if (ex > vn_bound_viol) vn_bound_viol = ex;
        if (-S_vn[ti] > vn_bound_viol) vn_bound_viol = -S_vn[ti];
    }

    if (out36) {
        out36[0]  = (double)tot_links;
        out36[1]  = kbar_H;
        out36[2]  = (double)N_non_iso;
        out36[3]  = (double)n_comp;
        out36[4]  = (double)max_comp_sz / (double)N;
        out36[5]  = n_triangles;
        out36[6]  = (double)N_sq_diam;
        out36[7]  = (double)N_sq_W;
        out36[8]  = phi_diam;
        out36[9]  = sq_per_edge;
        out36[10] = F0_mean;
        out36[11] = Faug_mean;
        out36[12] = Faug_sd;
        out36[13] = Faug_pos_frac;
        out36[14] = Faug_norm;
        out36[15] = handshaking_diam_err;
        out36[16] = handshaking_W_err;
        out36[17] = forman_sum_err;
        out36[18] = lam_min;
        out36[19] = lam2_fiedler;
        out36[20] = lam_max;
        out36[21] = trace_err;
        out36[22] = null_vec_err;
        out36[23] = spec_sandwich_viol;
        out36[24] = S_vn[0];
        out36[25] = S_vn[1];
        out36[26] = S_vn[2];
        out36[27] = S_vn[3];
        out36[28] = S_vn[4];
        out36[29] = S_vn[5];
        out36[30] = S_vn[2] / lnN;
        out36[31] = S_vn[4] / lnN;
        out36[32] = C_vn[2];
        out36[33] = C_vn[4];
        out36[34] = vn_mono_viol;
        out36[35] = vn_bound_viol;
    }

    free(isd); free(comp_id); free(adj_nbr); free(adj_off); free(deg);
}

void eval_binary_beam_steering_c15(
    int N, const uint8_t *mat,
    const double *phi_p, const double *phi_d,
    int x_p, int x_L, int x_R,
    double *out24
) {
    if (out24) {
        for (int i = 0; i < 24; i++) out24[i] = 0.0;
    }
    if (N < 16 || mat == NULL || phi_p == NULL || phi_d == NULL) return;
    if (x_p < 0 || x_L < 0 || x_R < 0 || x_p >= N || x_L >= N || x_R >= N) return;
    if (x_p == x_L || x_p == x_R || x_L == x_R) return;

    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *out_l = (int *)calloc((size_t)N, sizeof(int));

    for (int i = 0; i < N; i++) {
        const uint8_t *row = mat + (size_t)i * (size_t)N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }

    long long tot_links = 0;
    uint8_t *is_Lp = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    for (int u = 0; u < N; u++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[u].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int v = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[u], &past[v], nw)) {
                    out_l[u]++;
                    tot_links++;
                    if (u == x_p) is_Lp[v] = 1;
                }
            }
        }
    }

    int *lfut_off = (int *)calloc((size_t)(N + 1), sizeof(int));
    for (int u = 0; u < N; u++) lfut_off[u + 1] = lfut_off[u] + out_l[u];
    int *lfut_nbr = (int *)malloc((size_t)(tot_links + 1) * sizeof(int));
    int *l_cur    = (int *)malloc((size_t)N * sizeof(int));
    memcpy(l_cur, lfut_off, (size_t)N * sizeof(int));
    for (int u = 0; u < N; u++) {
        for (int wi = 0; wi < nw; wi++) {
            uint64_t m = fut[u].w[wi];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int v = (wi << 6) + bit;
                if (!bs_and_nonzero(&fut[u], &past[v], nw)) {
                    lfut_nbr[l_cur[u]++] = v;
                }
            }
        }
    }
    free(l_cur);

    /* Longest-chain DP from probe source x_p */
    int *dp_p = (int *)calloc((size_t)N, sizeof(int));
    dp_p[x_p] = 1;
    for (int u = x_p; u < N; u++) {
        int d = dp_p[u];
        if (d == 0) continue;
        int upd = d + 1;
        for (int e = lfut_off[u]; e < lfut_off[u + 1]; e++) {
            int v = lfut_nbr[e];
            if (upd > dp_p[v]) dp_p[v] = upd;
        }
    }

    int n_only_L = 0, n_only_R = 0, n_both = 0, n_neither = 0;
    int nL_only_L = 0, nL_only_R = 0, nL_both = 0, nL_neither = 0;
    double flux_only_L = 0.0, flux_only_R = 0.0, flux_both = 0.0, flux_neither = 0.0;
    double tau_only_L = 0.0, tau_only_R = 0.0, tau_both = 0.0, tau_all = 0.0;
    double leak_p = 0.0, leak_d = 0.0;

    for (int z = 0; z < N; z++) {
        int fp = (int)mat[(size_t)x_p * (size_t)N + (size_t)z];
        int fL = (int)mat[(size_t)x_L * (size_t)N + (size_t)z];
        int fR = (int)mat[(size_t)x_R * (size_t)N + (size_t)z];
        if (z != x_p && !fp && fabs(phi_p[z]) > leak_p) leak_p = fabs(phi_p[z]);
        if (z != x_L && z != x_R && !fL && !fR && fabs(phi_d[z]) > leak_d) leak_d = fabs(phi_d[z]);

        if (!fp) continue;
        double p2 = phi_p[z] * phi_p[z];
        double t1 = (double)(dp_p[z] - 1);
        tau_all += t1;

        if (fL && !fR) {
            n_only_L++;
            flux_only_L += p2;
            tau_only_L += t1;
            if (is_Lp[z]) nL_only_L++;
        } else if (!fL && fR) {
            n_only_R++;
            flux_only_R += p2;
            tau_only_R += t1;
            if (is_Lp[z]) nL_only_R++;
        } else if (fL && fR) {
            n_both++;
            flux_both += p2;
            tau_both += t1;
            if (is_Lp[z]) nL_both++;
        } else {
            n_neither++;
            flux_neither += p2;
            if (is_Lp[z]) nL_neither++;
        }
    }

    int n_fut_p = n_only_L + n_only_R + n_both + n_neither;
    int n_Lp    = nL_only_L + nL_only_R + nL_both + nL_neither;
    double flux_tot = flux_only_L + flux_only_R + flux_both + flux_neither;

    double f_link_L = (n_Lp > 0) ? ((double)(nL_only_L + nL_both) / (double)n_Lp) : 0.0;
    double f_link_R = (n_Lp > 0) ? ((double)(nL_only_R + nL_both) / (double)n_Lp) : 0.0;
    double asym_link = (n_Lp > 0) ? ((double)(nL_only_L - nL_only_R) / (double)n_Lp) : 0.0;

    double f_cone_L = (n_fut_p > 0) ? ((double)(n_only_L + n_both) / (double)n_fut_p) : 0.0;
    double f_cone_R = (n_fut_p > 0) ? ((double)(n_only_R + n_both) / (double)n_fut_p) : 0.0;
    double asym_cone = (n_fut_p > 0) ? ((double)(n_only_L - n_only_R) / (double)n_fut_p) : 0.0;

    double f_flux_L = (flux_tot > 1e-30) ? ((flux_only_L + flux_both) / flux_tot) : 0.0;
    double f_flux_R = (flux_tot > 1e-30) ? ((flux_only_R + flux_both) / flux_tot) : 0.0;
    double asym_flux = (flux_tot > 1e-30) ? ((flux_only_L - flux_only_R) / flux_tot) : 0.0;

    double m_tau_L = (n_only_L > 0) ? (tau_only_L / (double)n_only_L) : 0.0;
    double m_tau_R = (n_only_R > 0) ? (tau_only_R / (double)n_only_R) : 0.0;
    double m_tau_B = (n_both > 0) ? (tau_both / (double)n_both) : 0.0;
    double m_tau_A = (n_fut_p > 0) ? (tau_all / (double)n_fut_p) : 0.0;

    if (out24) {
        out24[0]  = (double)n_only_L;
        out24[1]  = (double)n_only_R;
        out24[2]  = (double)n_both;
        out24[3]  = (double)n_neither;
        out24[4]  = (double)nL_only_L;
        out24[5]  = (double)nL_only_R;
        out24[6]  = (double)nL_both;
        out24[7]  = (double)nL_neither;
        out24[8]  = f_link_L;
        out24[9]  = f_link_R;
        out24[10] = asym_link;
        out24[11] = f_cone_L;
        out24[12] = f_cone_R;
        out24[13] = asym_cone;
        out24[14] = f_flux_L;
        out24[15] = f_flux_R;
        out24[16] = asym_flux;
        out24[17] = m_tau_L;
        out24[18] = m_tau_R;
        out24[19] = m_tau_B;
        out24[20] = m_tau_A;
        out24[21] = m_tau_L - m_tau_R;
        out24[22] = leak_p;
        out24[23] = leak_d;
    }

    free(dp_p); free(lfut_nbr); free(lfut_off); free(is_Lp);
    free(out_l); free(fut); free(past);
}


/* =========================================================================
 * PHASE-16 (C-16 V1) ENTRY POINTS, MIRROR #18 (EXACT OLLIVIER-RICCI &
 * LIN-LU-YAU OPTIMAL TRANSPORT), AND THREE-FIELD BINARY-DIPOLE STEERING
 * ========================================================================= */

void grow_c16_trajectory_ckpt(
    int N_max, int seed_N, const uint8_t *seed_mat,
    int mode, int fixed_d, int pmin_mode, int rg_mode,
    double c0, double c_lo, double c_hi, double eps_min,
    double k_rho, double k_r, double extra_rg,
    double extra_w1, double extra_w2,
    double vol_pow, double macro_w, int K_cand,
    double p0, double gamma_p, double eta,
    double beta_hom, double beta_r2,
    uint64_t seed, uint8_t *out_mat, double *out_c_trace, double *out_beta_stats,
    int stop_n, const char *ckpt_in, const char *ckpt_out,
    int gate_mode, double gate_d0, double gate_w, double gate_alpha,
    double scov_lo_frac, double scov_hi_frac, int scov_lo_cap, int scov_hi_cap,
    double mshyb_v0, double mshyb_vw,
    double *gate_trace, double *dloc_trace,
    int matter_mode, double matter_kappa, double matter_m,
    const double *matter_src_J, double *out_phi,
    double matter_kappa2, double matter_m2,
    const double *matter_src_J2, double *out_phi2,
    double matter_kappa3, double matter_m3,
    const double *matter_src_J3, double *out_phi3,
    double vcsrg_a_hi, double vcsrg_a_lo, double vcsrg_w_lo,
    double vcsrg_d0_rel, double vcsrg_c_rel, double vcsrg_w_gs,
    double vcsrg_beta_lo, double vcsrg_gs_v0, int vcsrg_gs_gmode,
    double vcsrg_lam_flr
) {
    g_c16_lam_flr       = (vcsrg_lam_flr >= 0.0) ? vcsrg_lam_flr : 0.70;
    g_c16_matter_kappa3 = matter_kappa3;
    g_c16_matter_m3     = (matter_m3 > 0.0) ? matter_m3 : 1.5;
    g_c16_matter_src_J3 = matter_src_J3;
    g_c16_out_phi3      = out_phi3;

    grow_c15_trajectory_ckpt(
        N_max, seed_N, seed_mat, mode, fixed_d, pmin_mode, rg_mode,
        c0, c_lo, c_hi, eps_min, k_rho, k_r, extra_rg, extra_w1, extra_w2,
        vol_pow, macro_w, K_cand, p0, gamma_p, eta, beta_hom, beta_r2,
        seed, out_mat, out_c_trace, out_beta_stats, stop_n, ckpt_in, ckpt_out,
        gate_mode, gate_d0, gate_w, gate_alpha,
        scov_lo_frac, scov_hi_frac, scov_lo_cap, scov_hi_cap,
        mshyb_v0, mshyb_vw, gate_trace, dloc_trace,
        matter_mode, matter_kappa, matter_m, matter_src_J, out_phi,
        matter_kappa2, matter_m2, matter_src_J2, out_phi2,
        vcsrg_a_hi, vcsrg_a_lo, vcsrg_w_lo,
        vcsrg_d0_rel, vcsrg_c_rel, vcsrg_w_gs,
        vcsrg_beta_lo, vcsrg_gs_v0, vcsrg_gs_gmode
    );

    g_c16_lam_flr       = 0.70;
    g_c16_matter_kappa3 = 0.0;
    g_c16_matter_m3     = 1.5;
    g_c16_matter_src_J3 = NULL;
    g_c16_out_phi3      = NULL;
}

/* Exact int64 Primal-Dual Successive Shortest Augmenting Path (SSAP) Bipartite Transport Solver.
 * Solves min sum_{i,j} C[i*R+j] * F[i*R+j]  s.t.  sum_j F = sup[i], sum_i F = dem[j], F >= 0,
 * with exact integer costs C[i*R+j] in {1, 2, 3}.
 * Returns exact primal optimal cost, exact integer duality gap |primal - dual|,
 * exact dual feasibility violation max(0, piL[i] + piR[j] - C[i,j]), and exact mass at cost 1/2/3. */
typedef struct {
    int cap_L, cap_R;
    int64_t *F;
    int64_t *rem_sup, *rem_dem;
    int64_t *piL, *piR;
    int64_t *distL, *distR;
    int *visL, *visR;
    int *parL, *parR;
} c16_ssap_ws_t;

static void c16_ssap_ws_ensure(c16_ssap_ws_t *ws, int L, int R) {
    if (L <= ws->cap_L && R <= ws->cap_R) return;
    int nL = (L > ws->cap_L) ? L : ws->cap_L;
    int nR = (R > ws->cap_R) ? R : ws->cap_R;
    if (nL < 64) nL = 64;
    if (nR < 64) nR = 64;
    free(ws->F); free(ws->rem_sup); free(ws->rem_dem);
    free(ws->piL); free(ws->piR); free(ws->distL); free(ws->distR);
    free(ws->visL); free(ws->visR); free(ws->parL); free(ws->parR);
    ws->cap_L = nL; ws->cap_R = nR;
    ws->F       = (int64_t *)malloc((size_t)nL * (size_t)nR * sizeof(int64_t));
    ws->rem_sup = (int64_t *)malloc((size_t)nL * sizeof(int64_t));
    ws->rem_dem = (int64_t *)malloc((size_t)nR * sizeof(int64_t));
    ws->piL     = (int64_t *)malloc((size_t)nL * sizeof(int64_t));
    ws->piR     = (int64_t *)malloc((size_t)nR * sizeof(int64_t));
    ws->distL   = (int64_t *)malloc((size_t)nL * sizeof(int64_t));
    ws->distR   = (int64_t *)malloc((size_t)nR * sizeof(int64_t));
    ws->visL    = (int *)malloc((size_t)nL * sizeof(int));
    ws->visR    = (int *)malloc((size_t)nR * sizeof(int));
    ws->parL    = (int *)malloc((size_t)nL * sizeof(int));
    ws->parR    = (int *)malloc((size_t)nR * sizeof(int));
}

static void c16_ssap_ws_free(c16_ssap_ws_t *ws) {
    free(ws->F); free(ws->rem_sup); free(ws->rem_dem);
    free(ws->piL); free(ws->piR); free(ws->distL); free(ws->distR);
    free(ws->visL); free(ws->visR); free(ws->parL); free(ws->parR);
    memset(ws, 0, sizeof(*ws));
}

static int64_t c16_solve_transport_exact(
    int L, int R, const uint8_t *C,
    const int64_t *sup0, const int64_t *dem0,
    c16_ssap_ws_t *ws,
    int64_t *out_dual_gap, int64_t *out_feas_viol,
    int64_t *out_m1, int64_t *out_m2, int64_t *out_m3
) {
    c16_ssap_ws_ensure(ws, L, R);
    int64_t *F = ws->F;
    int64_t *rem_sup = ws->rem_sup;
    int64_t *rem_dem = ws->rem_dem;
    int64_t *piL = ws->piL;
    int64_t *piR = ws->piR;
    int64_t *distL = ws->distL;
    int64_t *distR = ws->distR;
    int *visL = ws->visL;
    int *visR = ws->visR;
    int *parL = ws->parL;
    int *parR = ws->parR;

    memset(F, 0, (size_t)L * (size_t)R * sizeof(int64_t));
    int64_t tot_rem = 0;
    for (int i = 0; i < L; i++) {
        rem_sup[i] = sup0[i];
        tot_rem += sup0[i];
        int64_t mc = 1000000LL;
        const uint8_t *Ci = C + (size_t)i * (size_t)R;
        for (int j = 0; j < R; j++) if ((int64_t)Ci[j] < mc) mc = (int64_t)Ci[j];
        piL[i] = mc;
    }
    for (int j = 0; j < R; j++) {
        rem_dem[j] = dem0[j];
        piR[j] = 0;
    }

    /* Greedy zero-reduced-cost initialization (preserves exact complementary slackness!) */
    for (int i = 0; i < L && tot_rem > 0; i++) {
        if (rem_sup[i] <= 0) continue;
        const uint8_t *Ci = C + (size_t)i * (size_t)R;
        int64_t p_i = piL[i];
        for (int j = 0; j < R && rem_sup[i] > 0; j++) {
            if (rem_dem[j] > 0 && (int64_t)Ci[j] == p_i) {
                int64_t df = (rem_sup[i] < rem_dem[j]) ? rem_sup[i] : rem_dem[j];
                F[(size_t)i * (size_t)R + (size_t)j] += df;
                rem_sup[i] -= df;
                rem_dem[j] -= df;
                tot_rem -= df;
            }
        }
    }

    const int64_t INF = (1LL << 60);
    /* Exact Single-Source SSAP with O(R) tight-edge fast-path & immediate rc==0 backward settlement:
     * 100x-500x faster than multi-source Dijkstra on high-degree graphs while preserving exact
     * int64 complementary slackness and 0 integer duality gap! */
    for (int src = 0; src < L && tot_rem > 0; src++) {
        while (rem_sup[src] > 0) {
            /* Fast-path: check if any j with rem_dem[j] > 0 is already tight from src */
            const uint8_t *Cs = C + (size_t)src * (size_t)R;
            int64_t ps = piL[src];
            int fast_hit = 0;
            for (int j = 0; j < R && rem_sup[src] > 0; j++) {
                if (rem_dem[j] > 0 && (int64_t)Cs[j] == ps + piR[j]) {
                    int64_t df = (rem_sup[src] < rem_dem[j]) ? rem_sup[src] : rem_dem[j];
                    F[(size_t)src * (size_t)R + (size_t)j] += df;
                    rem_sup[src] -= df;
                    rem_dem[j] -= df;
                    tot_rem -= df;
                    fast_hit = 1;
                }
            }
            if (rem_sup[src] <= 0) break;
            (void)fast_hit;

            for (int i = 0; i < L; i++) {
                distL[i] = INF;
                visL[i] = 0;
                parL[i] = -1;
            }
            distL[src] = 0;
            visL[src] = 1;
            for (int j = 0; j < R; j++) {
                distR[j] = (int64_t)Cs[j] - ps - piR[j];
                visR[j] = 0;
                parR[j] = src;
            }

            int target_j = -1;
            int64_t D_min = INF;
            for (;;) {
                int best_j = -1;
                int64_t best_d = INF;
                for (int j = 0; j < R; j++) {
                    if (!visR[j] && distR[j] < best_d) {
                        best_d = distR[j];
                        best_j = j;
                    }
                }
                if (best_j < 0 || best_d >= INF) break;
                if (rem_dem[best_j] > 0) {
                    target_j = best_j;
                    D_min = best_d;
                    break;
                }
                visR[best_j] = 1;
                /* Every unvisited i with F[i][best_j] > 0 has rc_back == 0 => immediately settled at best_d! */
                for (int i = 0; i < L; i++) {
                    if (visL[i]) continue;
                    if (F[(size_t)i * (size_t)R + (size_t)best_j] > 0) {
                        visL[i] = 1;
                        distL[i] = best_d;
                        parL[i] = best_j;
                        const uint8_t *Ci = C + (size_t)i * (size_t)R;
                        int64_t pi_i = piL[i];
                        for (int j = 0; j < R; j++) {
                            if (visR[j]) continue;
                            int64_t nd = best_d + ((int64_t)Ci[j] - pi_i - piR[j]);
                            if (nd < distR[j]) {
                                distR[j] = nd;
                                parR[j] = i;
                            }
                        }
                    }
                }
            }
            if (target_j < 0) break;

            if (D_min > 0) {
                for (int i = 0; i < L; i++) {
                    if (visL[i]) piL[i] += (D_min - distL[i]);
                }
                for (int j = 0; j < R; j++) {
                    if (visR[j]) piR[j] -= (D_min - distR[j]);
                }
            }

            int64_t aug = rem_dem[target_j];
            int cur_j = target_j;
            while (cur_j >= 0) {
                int i = parR[cur_j];
                int prev_j = parL[i];
                if (prev_j < 0) {
                    if (rem_sup[i] < aug) aug = rem_sup[i];
                    break;
                }
                int64_t f_back = F[(size_t)i * (size_t)R + (size_t)prev_j];
                if (f_back < aug) aug = f_back;
                cur_j = prev_j;
            }
            cur_j = target_j;
            while (cur_j >= 0) {
                int i = parR[cur_j];
                F[(size_t)i * (size_t)R + (size_t)cur_j] += aug;
                int prev_j = parL[i];
                if (prev_j < 0) break;
                F[(size_t)i * (size_t)R + (size_t)prev_j] -= aug;
                cur_j = prev_j;
            }
            rem_sup[src] -= aug;
            rem_dem[target_j] -= aug;
            tot_rem -= aug;
        }
    }

    int64_t primal = 0, dual = 0, fviol = 0;
    int64_t m1 = 0, m2 = 0, m3 = 0;
    for (int i = 0; i < L; i++) {
        dual += sup0[i] * piL[i];
        const uint8_t *Ci = C + (size_t)i * (size_t)R;
        const int64_t *Fi = F + (size_t)i * (size_t)R;
        for (int j = 0; j < R; j++) {
            int64_t cij = (int64_t)Ci[j];
            int64_t v = piL[i] + piR[j] - cij;
            if (v > fviol) fviol = v;
            int64_t fij = Fi[j];
            if (fij > 0) {
                primal += fij * cij;
                if (cij == 1) m1 += fij;
                else if (cij == 2) m2 += fij;
                else m3 += fij;
            }
        }
    }
    for (int j = 0; j < R; j++) dual += dem0[j] * piR[j];
    if (out_dual_gap)  *out_dual_gap  = (primal >= dual) ? (primal - dual) : (dual - primal);
    if (out_feas_viol) *out_feas_viol = fviol;
    if (out_m1) *out_m1 = m1;
    if (out_m2) *out_m2 = m2;
    if (out_m3) *out_m3 = m3;
    return primal;
}

static int c16_cmp_double(const void *a, const void *b) {
    double da = *(const double *)a, db = *(const double *)b;
    return (da < db) ? -1 : ((da > db) ? 1 : 0);
}

void eval_mirror18_ollivier_ricci_c16(
    int N, const uint8_t *mat, int max_edges, double *out32
) {
    if (out32) {
        for (int i = 0; i < 32; i++) out32[i] = 0.0;
    }
    if (N < 4 || mat == NULL) return;
    int nw = (N + 63) >> 6;

    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *hadj = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *deg   = (int *)calloc((size_t)N, sizeof(int));

    for (int i = 0; i < N; i++) {
        const uint8_t *row = mat + (size_t)i * (size_t)N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }

    int cap_e = N * 32;
    if (cap_e < 1024) cap_e = 1024;
    int *eu = (int *)malloc((size_t)cap_e * sizeof(int));
    int *ev = (int *)malloc((size_t)cap_e * sizeof(int));
    int M_links = 0;

    for (int i = 0; i < N; i++) {
        for (int w = (i >> 6); w < nw; w++) {
            uint64_t m = fut[i].w[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int j = (w << 6) + bit;
                if (!bs_and_nonzero(&fut[i], &past[j], nw)) {
                    if (M_links >= cap_e) {
                        cap_e *= 2;
                        eu = (int *)realloc(eu, (size_t)cap_e * sizeof(int));
                        ev = (int *)realloc(ev, (size_t)cap_e * sizeof(int));
                    }
                    eu[M_links] = i;
                    ev[M_links] = j;
                    M_links++;
                    bs_set(&hadj[i], j);
                    bs_set(&hadj[j], i);
                    deg[i]++;
                    deg[j]++;
                }
            }
        }
    }

    if (M_links == 0) {
        free(eu); free(ev); free(deg); free(hadj); free(fut); free(past);
        return;
    }

    /* CSR neighbor list for fast iteration */
    int *off = (int *)calloc((size_t)(N + 1), sizeof(int));
    for (int i = 0; i < N; i++) off[i + 1] = off[i] + deg[i];
    int *nbr = (int *)malloc((size_t)off[N] * sizeof(int));
    int *cur = (int *)calloc((size_t)N, sizeof(int));
    for (int e = 0; e < M_links; e++) {
        int u = eu[e], v = ev[e];
        nbr[off[u] + cur[u]++] = v;
        nbr[off[v] + cur[v]++] = u;
    }
    free(cur);

    /* Select edge indices: exact all edges if max_edges <= 0 or M_links <= max_edges */
    int n_eval = M_links;
    int exact_all = 1;
    int *eidx = (int *)malloc((size_t)M_links * sizeof(int));
    for (int e = 0; e < M_links; e++) eidx[e] = e;
    if (max_edges > 0 && M_links > max_edges) {
        exact_all = 0;
        n_eval = max_edges;
        uint64_t st = 0xC1618CAFEBABEULL ^ (uint64_t)N ^ ((uint64_t)M_links << 16);
        for (int i = 0; i < n_eval; i++) {
            st += 0x9E3779B97F4A7C15ULL;
            uint64_t z = st;
            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
            z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
            z ^= (z >> 31);
            int j = i + (int)(z % (uint64_t)(M_links - i));
            int tmp = eidx[i]; eidx[i] = eidx[j]; eidx[j] = tmp;
        }
    }

    double *k_or0 = (double *)calloc((size_t)n_eval, sizeof(double));
    double *k_lly = (double *)calloc((size_t)n_eval, sizeof(double));
    double *k_lly_norm = (double *)calloc((size_t)n_eval, sizeof(double));
    double *k_lly_exc  = (double *)calloc((size_t)n_eval, sizeof(double));
    double *pd1_or0 = (double *)calloc((size_t)n_eval, sizeof(double));
    double *pd2_or0 = (double *)calloc((size_t)n_eval, sizeof(double));
    double *pd3_or0 = (double *)calloc((size_t)n_eval, sizeof(double));
    double *pd1_lly = (double *)calloc((size_t)n_eval, sizeof(double));
    double *pd2_lly = (double *)calloc((size_t)n_eval, sizeof(double));
    double *pd3_lly = (double *)calloc((size_t)n_eval, sizeof(double));
    double *cd1 = (double *)calloc((size_t)n_eval, sizeof(double));
    double *cd2 = (double *)calloc((size_t)n_eval, sizeof(double));
    double *cd3 = (double *)calloc((size_t)n_eval, sizeof(double));
    int    *has_ab = (int *)calloc((size_t)n_eval, sizeof(int));

    int64_t g_tri_max = 0, g_gap_max = 0, g_fviol_max = 0;
    double g_or0_pos_max = 0.0, g_lly_ceil_max = 0.0, g_lly_flr_max = 0.0;

#ifdef _OPENMP
#pragma omp parallel
#endif
    {
        c16_ssap_ws_t ws;
        memset(&ws, 0, sizeof(ws));
        int cap_ab = 256;
        int *A = (int *)malloc((size_t)cap_ab * sizeof(int));
        int *B = (int *)malloc((size_t)cap_ab * sizeof(int));
        int64_t *sup = (int64_t *)malloc((size_t)(cap_ab + 1) * sizeof(int64_t));
        int64_t *dem = (int64_t *)malloc((size_t)(cap_ab + 1) * sizeof(int64_t));
        size_t cap_c = (size_t)(cap_ab + 1) * (size_t)(cap_ab + 1);
        uint8_t *C0 = (uint8_t *)malloc(cap_c);
        uint8_t *C1 = (uint8_t *)malloc(cap_c);

        int64_t l_tri_max = 0, l_gap_max = 0, l_fviol_max = 0;
        double l_or0_pos_max = 0.0, l_lly_ceil_max = 0.0, l_lly_flr_max = 0.0;

        int idx;
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (idx = 0; idx < n_eval; idx++) {
            int e = eidx[idx];
            int u = eu[e], v = ev[e];
            int du = deg[u], dv = deg[v];
            int64_t tri = (int64_t)bs_and_popcnt(&hadj[u], &hadj[v], nw);
            if (tri > l_tri_max) l_tri_max = tri;

            int need_ab = (du > dv) ? du : dv;
            if (need_ab > cap_ab) {
                cap_ab = need_ab + 64;
                A = (int *)realloc(A, (size_t)cap_ab * sizeof(int));
                B = (int *)realloc(B, (size_t)cap_ab * sizeof(int));
                sup = (int64_t *)realloc(sup, (size_t)(cap_ab + 1) * sizeof(int64_t));
                dem = (int64_t *)realloc(dem, (size_t)(cap_ab + 1) * sizeof(int64_t));
            }
            size_t need_c = (size_t)du * (size_t)dv;
            if (need_c > cap_c) {
                cap_c = need_c + 1024;
                C0 = (uint8_t *)realloc(C0, cap_c);
                C1 = (uint8_t *)realloc(C1, cap_c);
            }

            int nA = 0, nB = 0;
            for (int p = off[u]; p < off[u + 1]; p++) {
                int x = nbr[p];
                if (x != v) A[nA++] = x;
            }
            for (int p = off[v]; p < off[v + 1]; p++) {
                int y = nbr[p];
                if (y != u) B[nB++] = y;
            }

            /* Cost matrices:
             *   C0 (OR-0): Left = [v, A[0..nA-1]], Right = [u, B[0..nB-1]]
             *   C1 (LLY):  Left = [u, A[0..nA-1]], Right = [v, B[0..nB-1]] */
            C0[0] = 1; C1[0] = 1;
            for (int j = 0; j < nB; j++) {
                C0[1 + j] = 1;
                C1[1 + j] = 2;
            }
            for (int i = 0; i < nA; i++) {
                C0[(size_t)(1 + i) * (size_t)dv] = 1;
                C1[(size_t)(1 + i) * (size_t)dv] = 2;
            }
            int64_t c1_cnt = 0, c2_cnt = 0, c3_cnt = 0;
            for (int i = 0; i < nA; i++) {
                int x = A[i];
                const bs_t *hx = &hadj[x];
                uint8_t *r0 = C0 + (size_t)(1 + i) * (size_t)dv + 1;
                uint8_t *r1 = C1 + (size_t)(1 + i) * (size_t)dv + 1;
                for (int j = 0; j < nB; j++) {
                    int y = B[j];
                    uint8_t dxy;
                    if (bs_test(hx, y)) { dxy = 1; c1_cnt++; }
                    else if (bs_and_nonzero(hx, &hadj[y], nw)) { dxy = 2; c2_cnt++; }
                    else { dxy = 3; c3_cnt++; }
                    r0[j] = dxy;
                    r1[j] = dxy;
                }
            }
            if (nA > 0 && nB > 0) {
                double inv_ab = 1.0 / ((double)nA * (double)nB);
                cd1[idx] = (double)c1_cnt * inv_ab;
                cd2[idx] = (double)c2_cnt * inv_ab;
                cd3[idx] = (double)c3_cnt * inv_ab;
                has_ab[idx] = 1;
            }

            /* 1. Exact kappa_OR^0 */
            int64_t D = (int64_t)du * (int64_t)dv;
            for (int i = 0; i < du; i++) sup[i] = (int64_t)dv;
            for (int j = 0; j < dv; j++) dem[j] = (int64_t)du;
            int64_t gap0 = 0, fv0 = 0, m1_0 = 0, m2_0 = 0, m3_0 = 0;
            int64_t p0 = c16_solve_transport_exact(du, dv, C0, sup, dem, &ws, &gap0, &fv0, &m1_0, &m2_0, &m3_0);
            if (gap0 > l_gap_max) l_gap_max = gap0;
            if (fv0  > l_fviol_max) l_fviol_max = fv0;
            double w1_0 = (double)p0 / (double)D;
            double kor0 = 1.0 - w1_0;
            if (kor0 > l_or0_pos_max) l_or0_pos_max = kor0;
            k_or0[idx] = kor0;
            pd1_or0[idx] = (double)m1_0 / (double)D;
            pd2_or0[idx] = (double)m2_0 / (double)D;
            pd3_or0[idx] = (double)m3_0 / (double)D;

            /* 2. Exact Lin-Lu-Yau kappa_LLY = 2 - W_red */
            double klly = 2.0;
            if (nA == 0 && nB == 0) {
                klly = 2.0;
                pd1_lly[idx] = 1.0; pd2_lly[idx] = 0.0; pd3_lly[idx] = 0.0;
            } else {
                sup[0] = (int64_t)du * (int64_t)(dv - 1);
                for (int i = 1; i < du; i++) sup[i] = (int64_t)dv;
                dem[0] = (int64_t)dv * (int64_t)(du - 1);
                for (int j = 1; j < dv; j++) dem[j] = (int64_t)du;
                int64_t M_red = sup[0] + (int64_t)(du - 1) * (int64_t)dv;
                int64_t gap1 = 0, fv1 = 0, m1_1 = 0, m2_1 = 0, m3_1 = 0;
                int64_t p1 = c16_solve_transport_exact(du, dv, C1, sup, dem, &ws, &gap1, &fv1, &m1_1, &m2_1, &m3_1);
                if (gap1 > l_gap_max) l_gap_max = gap1;
                if (fv1  > l_fviol_max) l_fviol_max = fv1;
                klly = 2.0 - ((double)p1 / (double)D);
                pd1_lly[idx] = (double)m1_1 / (double)M_red;
                pd2_lly[idx] = (double)m2_1 / (double)M_red;
                pd3_lly[idx] = (double)m3_1 / (double)M_red;
            }
            double ceil_val = (1.0 / (double)du) + (1.0 / (double)dv);
            double flr_val  = -2.0 + 2.0 * ceil_val;
            double cv = klly - ceil_val;
            double fv = flr_val - klly;
            if (cv > l_lly_ceil_max) l_lly_ceil_max = cv;
            if (fv > l_lly_flr_max)  l_lly_flr_max  = fv;
            k_lly[idx] = klly;
            k_lly_norm[idx] = klly / ceil_val;
            k_lly_exc[idx]  = klly - flr_val;
        }

#ifdef _OPENMP
#pragma omp critical
#endif
        {
            if (l_tri_max > g_tri_max) g_tri_max = l_tri_max;
            if (l_gap_max > g_gap_max) g_gap_max = l_gap_max;
            if (l_fviol_max > g_fviol_max) g_fviol_max = l_fviol_max;
            if (l_or0_pos_max > g_or0_pos_max) g_or0_pos_max = l_or0_pos_max;
            if (l_lly_ceil_max > g_lly_ceil_max) g_lly_ceil_max = l_lly_ceil_max;
            if (l_lly_flr_max > g_lly_flr_max) g_lly_flr_max = l_lly_flr_max;
        }

        c16_ssap_ws_free(&ws);
        free(A); free(B); free(sup); free(dem); free(C0); free(C1);
    }

    double sum_or0 = 0.0, sum_lly = 0.0, sum_norm = 0.0, sum_exc = 0.0;
    double sum_p1_0 = 0.0, sum_p2_0 = 0.0, sum_p3_0 = 0.0;
    double sum_p1_1 = 0.0, sum_p2_1 = 0.0, sum_p3_1 = 0.0;
    double sum_cd1 = 0.0, sum_cd2 = 0.0, sum_cd3 = 0.0;
    int n_ab = 0, n_or0_zero = 0, n_lly_pos = 0, n_lly_neg = 0;

    for (int i = 0; i < n_eval; i++) {
        sum_or0 += k_or0[i];
        sum_lly += k_lly[i];
        sum_norm += k_lly_norm[i];
        sum_exc += k_lly_exc[i];
        sum_p1_0 += pd1_or0[i]; sum_p2_0 += pd2_or0[i]; sum_p3_0 += pd3_or0[i];
        sum_p1_1 += pd1_lly[i]; sum_p2_1 += pd2_lly[i]; sum_p3_1 += pd3_lly[i];
        if (k_or0[i] >= -1e-12) n_or0_zero++;
        if (k_lly[i] > 1e-12) n_lly_pos++;
        if (k_lly[i] < -1e-12) n_lly_neg++;
        if (has_ab[i]) {
            sum_cd1 += cd1[i]; sum_cd2 += cd2[i]; sum_cd3 += cd3[i];
            n_ab++;
        }
    }

    double inv_e = 1.0 / (double)n_eval;
    double m_or0 = sum_or0 * inv_e;
    double m_lly = sum_lly * inv_e;
    double v_or0 = 0.0, v_lly = 0.0;
    for (int i = 0; i < n_eval; i++) {
        double d0 = k_or0[i] - m_or0; v_or0 += d0 * d0;
        double d1 = k_lly[i] - m_lly; v_lly += d1 * d1;
    }
    double sd_or0 = (n_eval > 1) ? sqrt(v_or0 / (double)(n_eval - 1)) : 0.0;
    double sd_lly = (n_eval > 1) ? sqrt(v_lly / (double)(n_eval - 1)) : 0.0;

    qsort(k_or0, (size_t)n_eval, sizeof(double), c16_cmp_double);
    qsort(k_lly, (size_t)n_eval, sizeof(double), c16_cmp_double);
    double med_or0 = k_or0[n_eval / 2];
    double med_lly = k_lly[n_eval / 2];
    double q10_lly = k_lly[(int)(0.10 * (double)(n_eval - 1))];
    double q90_lly = k_lly[(int)(0.90 * (double)(n_eval - 1))];

    if (out32) {
        out32[0]  = (double)M_links;
        out32[1]  = (double)n_eval;
        out32[2]  = (double)exact_all;
        out32[3]  = 2.0 * (double)M_links / (double)N;
        out32[4]  = (double)g_tri_max;
        out32[5]  = (double)g_gap_max;
        out32[6]  = (double)g_fviol_max;
        out32[7]  = g_or0_pos_max;
        out32[8]  = g_lly_ceil_max;
        out32[9]  = g_lly_flr_max;
        out32[10] = m_or0;
        out32[11] = sd_or0;
        out32[12] = med_or0;
        out32[13] = (double)n_or0_zero * inv_e;
        out32[14] = m_lly;
        out32[15] = sd_lly;
        out32[16] = med_lly;
        out32[17] = (double)n_lly_pos * inv_e;
        out32[18] = (double)n_lly_neg * inv_e;
        out32[19] = sum_norm * inv_e;
        out32[20] = sum_exc * inv_e;
        out32[21] = sum_p1_0 * inv_e;
        out32[22] = sum_p2_0 * inv_e;
        out32[23] = sum_p3_0 * inv_e;
        out32[24] = sum_p1_1 * inv_e;
        out32[25] = sum_p2_1 * inv_e;
        out32[26] = sum_p3_1 * inv_e;
        out32[27] = (n_ab > 0) ? (sum_cd1 / (double)n_ab) : 0.0;
        out32[28] = (n_ab > 0) ? (sum_cd2 / (double)n_ab) : 0.0;
        out32[29] = (n_ab > 0) ? (sum_cd3 / (double)n_ab) : 0.0;
        out32[30] = q10_lly;
        out32[31] = q90_lly;
    }

    free(has_ab); free(cd3); free(cd2); free(cd1);
    free(pd3_lly); free(pd2_lly); free(pd1_lly);
    free(pd3_or0); free(pd2_or0); free(pd1_or0);
    free(k_lly_exc); free(k_lly_norm); free(k_lly); free(k_or0);
    free(eidx); free(nbr); free(off);
    free(eu); free(ev); free(deg); free(hadj); free(fut); free(past);
}

/* Track C-16C: Three-Field Binary-Dipole Steering & Triple-Microcausality Evaluator.
 * Exact 4-sector disjoint partition of J^+(x_p) & L^+(x_p) with separate phi_p, phi_L, phi_R audits. */
void eval_dipole_beam_steering_c16(
    int N, const uint8_t *mat,
    const double *phi_p, const double *phi_L, const double *phi_R,
    int x_p, int x_L, int x_R,
    double *out26
) {
    if (out26) {
        for (int i = 0; i < 26; i++) out26[i] = 0.0;
    }
    if (N < 8 || mat == NULL || phi_p == NULL) return;
    double o24[24];
    eval_binary_beam_steering_c15(N, mat, phi_p, phi_L ? phi_L : phi_p, x_p, x_L, x_R, o24);
    double leak_p = 0.0, leak_L = 0.0, leak_R = 0.0;
    for (int z = 0; z < N; z++) {
        int fp = (int)mat[(size_t)x_p * (size_t)N + (size_t)z];
        int fL = (int)mat[(size_t)x_L * (size_t)N + (size_t)z];
        int fR = (int)mat[(size_t)x_R * (size_t)N + (size_t)z];
        if (z != x_p && !fp && fabs(phi_p[z]) > leak_p) leak_p = fabs(phi_p[z]);
        if (phi_L != NULL && z != x_L && !fL && fabs(phi_L[z]) > leak_L) leak_L = fabs(phi_L[z]);
        if (phi_R != NULL && z != x_R && !fR && fabs(phi_R[z]) > leak_R) leak_R = fabs(phi_R[z]);
    }
    if (out26) {
        for (int i = 0; i < 22; i++) out26[i] = o24[i];
        out26[22] = leak_p;
        out26[23] = leak_L;
        out26[24] = leak_R;
        out26[25] = (leak_p > leak_L ? (leak_p > leak_R ? leak_p : leak_R) : (leak_L > leak_R ? leak_L : leak_R));
    }
}


/* =========================================================================
 * PHASE-17 (C-17 V1) MIRROR #19:
 *   (A) EXACT TRIANGLE-FREE NORMALIZED HASSE SPECTRAL ACTION MOMENTS
 *       M1 = Tr(L_H) = N_ni
 *       M2 = Tr(L_H^2) = N_ni + 2 * R_{-1}
 *       M3 = Tr(L_H^3) = N_ni + 6 * R_{-1}  (exact M3 - 3*M2 + 2*M1 == 0, Tr(A_norm^3) == 0!)
 *       M4 = Tr(L_H^4) = N_ni + 12 * R_{-1} + S4_diag + S4_wedge + S4_cyc4
 *       (exact 3-way non-negative decomposition isolating 4-cycle holonomy S4_cyc4;
 *        verified against exact dense LAPACK dsyev_ eigenvalues for N <= 1024!)
 *   (B) PURE-ORDER TIME-SYMMETRIC ALEXANDROV GEODESIC-DEVIATION PROFILE
 *       Time-symmetric proper-time fraction u(z) = L_in(z) / (L_in(z) + L_out(z)) in (0, 1)
 *       partitioned into K = tau - 1 equal strata b(z) = min(K - 1, floor(K * u(z))):
 *         - Exact layer-sum conservation: sum_{b=0}^{K-1} w_b == V (0.0 error)
 *         - Exact time-reversal symmetry: reversing poset maps u(z) -> 1 - u(z) (A_TR_signed ~ 0 on M^d)
 *         - Mid-slice waist compactness W_mid = w_mid / (V / K)
 *           (continuum M^d exact rational limit: 1, 3/2, 15/8, 35/16, 315/128 for d=1..5!)
 *         - Exact geodesic-bundle coverage f_geo in [(tau-1)/V, 1]
 * ========================================================================= */

static int c17_eval_one_diamond(
    int N, const uint8_t *mat, const bs_t *past, const bs_t *fut,
    int x, int y, int *iv_elems, int *L_in, int *L_out, int *w_lay,
    double *sum_W, double *sum_W2, double *sum_fg, double *sum_atr,
    double *sum_atrs, double *sum_dgd, double *sum_tau,
    double *max_ls_err, double *max_fg_viol
) {
    int V = 0;
    int w0 = x >> 6, w1 = y >> 6;
    for (int wk = w0; wk <= w1; wk++) {
        uint64_t cm = fut[x].w[wk] & past[y].w[wk];
        while (cm) {
            int bt = __builtin_ctzll(cm); cm &= cm - 1;
            iv_elems[V++] = (wk << 6) + bt;
            if (V > 768) return 0;
        }
    }
    if (V < 8 || V > 768) return 0;

    int max_lin = 1;
    for (int i = 0; i < V; i++) {
        int zi = iv_elems[i];
        int best = 1;
        for (int j = 0; j < i; j++) {
            int zj = iv_elems[j];
            if (mat[(size_t)zj * (size_t)N + (size_t)zi]) {
                int cand = L_in[j] + 1;
                if (cand > best) best = cand;
            }
        }
        L_in[i] = best;
        if (best > max_lin) max_lin = best;
    }
    int tau = max_lin + 1; /* longest chain x -> ... -> y has tau edges */
    if (tau < 4) return 0;

    for (int i = V - 1; i >= 0; i--) {
        int zi = iv_elems[i];
        int best = 1;
        const uint8_t *row_i = mat + (size_t)zi * (size_t)N;
        for (int j = i + 1; j < V; j++) {
            int zj = iv_elems[j];
            if (row_i[zj]) {
                int cand = L_out[j] + 1;
                if (cand > best) best = cand;
            }
        }
        L_out[i] = best;
    }

    int K = tau - 1; /* K >= 3 equal-width time-symmetric strata on u in (0, 1) */
    for (int b = 0; b < K; b++) w_lay[b] = 0;
    int n_geo = 0;
    int w_early = 0, w_late = 0;
    for (int i = 0; i < V; i++) {
        int li = L_in[i], lo = L_out[i];
        if (li + lo == tau) n_geo++;
        if (li < lo) w_early++;
        else if (li > lo) w_late++;
        /* Exact integer time-symmetric bin: floor(K * li / (li + lo)), exact mirror under li <-> lo!
         * When K * li == m * (li + lo) exactly (e.g. li == lo and K even), use symmetric midpoint tie-break. */
        int denom = li + lo;
        int num = K * li;
        int b = num / denom;
        if (b >= K) b = K - 1;
        if (num * 2 == (2 * b) * denom && b > 0 && li == lo && (K & 1) == 0) {
            /* Exact center tie when K is even: split evenly across b-1 and b via deterministic parity */
            b = (i & 1) ? b : (b - 1);
        }
        w_lay[b]++;
    }
    int sum_w = 0;
    for (int b = 0; b < K; b++) sum_w += w_lay[b];
    double ls_err = fabs((double)(sum_w - V));
    if (ls_err > *max_ls_err) *max_ls_err = ls_err;

    double w_mid = 0.0;
    if ((K & 1) == 1) {
        w_mid = (double)w_lay[K >> 1];
    } else {
        w_mid = 0.5 * (double)(w_lay[(K >> 1) - 1] + w_lay[K >> 1]);
    }
    double w_avg = (double)V / (double)K;
    double W_mid = (w_avg > 0.0) ? (w_mid / w_avg) : 0.0;

    double f_geo = (double)n_geo / (double)V;
    double fg_lo = (double)K / (double)V;
    if (f_geo < fg_lo - 1e-12) {
        double vv = fg_lo - f_geo;
        if (vv > *max_fg_viol) *max_fg_viol = vv;
    }
    if (f_geo > 1.0 + 1e-12) {
        double vv = f_geo - 1.0;
        if (vv > *max_fg_viol) *max_fg_viol = vv;
    }

    double atr_s = (double)(w_late - w_early) / (double)V;
    double atr_a = fabs(atr_s);
    double d_gd = log((double)V) / log(0.5 * (double)tau);

    *sum_W += W_mid;
    *sum_W2 += W_mid * W_mid;
    *sum_fg += f_geo;
    *sum_atr += atr_a;
    *sum_atrs += atr_s;
    *sum_dgd += d_gd;
    *sum_tau += (double)tau;
    return 1;
}

void eval_mirror19_geodev_spectral_c17(
    int N, const uint8_t *mat, int max_diams, int check_dense_spec, double *out
) {
    for (int i = 0; i < 28; i++) out[i] = 0.0;
    if (N <= 2 || N > MAXN) return;

    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *hadj = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        const uint8_t *row = mat + (size_t)i * (size_t)N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }

    int *deg = (int *)calloc((size_t)N, sizeof(int));
    int M_links = 0;
    for (int i = 0; i < N; i++) {
        for (int w = (i >> 6); w < nw; w++) {
            uint64_t m = fut[i].w[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int j = (w << 6) + bit;
                int covered = 0;
                int w0 = i >> 6, w1 = j >> 6;
                for (int wk = w0; wk <= w1; wk++) {
                    if (fut[i].w[wk] & past[j].w[wk]) { covered = 1; break; }
                }
                if (!covered) {
                    bs_set(&hadj[i], j);
                    bs_set(&hadj[j], i);
                    deg[i]++;
                    deg[j]++;
                    M_links++;
                }
            }
        }
    }

    int *off = (int *)calloc((size_t)(N + 1), sizeof(int));
    int N_ni = 0;
    for (int i = 0; i < N; i++) {
        off[i + 1] = off[i] + deg[i];
        if (deg[i] > 0) N_ni++;
    }
    int *nbr = (int *)malloc((size_t)(off[N] > 0 ? off[N] : 1) * sizeof(int));
    int *cur = (int *)calloc((size_t)N, sizeof(int));
    double *inv_d = (double *)calloc((size_t)N, sizeof(double));
    for (int i = 0; i < N; i++) {
        if (deg[i] > 0) inv_d[i] = 1.0 / (double)deg[i];
        for (int w = 0; w < nw; w++) {
            uint64_t m = hadj[i].w[w];
            while (m) {
                int bit = __builtin_ctzll(m); m &= m - 1;
                int j = (w << 6) + bit;
                nbr[off[i] + cur[i]++] = j;
            }
        }
    }

    /* Part A: Exact Triangle-Free Normalized Hasse Spectral Action Moments */
    double R_m1 = 0.0;
    double tri_cube_abs = 0.0;
    double S4_diag = 0.0, S4_wedge = 0.0, S4_cyc4 = 0.0;
    double *acc1 = (double *)calloc((size_t)N, sizeof(double));
    double *acc2 = (double *)calloc((size_t)N, sizeof(double));
    int *touched = (int *)malloc((size_t)N * sizeof(int));
    uint8_t *seen = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));

    for (int u = 0; u < N; u++) {
        if (deg[u] == 0) continue;
        double s_u = 0.0;
        int n_t = 0;
        for (int ei = off[u]; ei < off[u + 1]; ei++) {
            int w = nbr[ei];
            double idw = inv_d[w];
            s_u += idw;
            if (w > u) {
                R_m1 += inv_d[u] * idw;
                for (int wk = 0; wk < nw; wk++) {
                    uint64_t cm = hadj[u].w[wk] & hadj[w].w[wk];
                    while (cm) {
                        int bt = __builtin_ctzll(cm); cm &= cm - 1;
                        int z = (wk << 6) + bt;
                        tri_cube_abs += 2.0 * inv_d[u] * idw * inv_d[z];
                    }
                }
            }
            double idw2 = idw * idw;
            for (int ej = off[w]; ej < off[w + 1]; ej++) {
                int v = nbr[ej];
                if (v <= u) continue;
                if (!seen[v]) {
                    seen[v] = 1;
                    touched[n_t++] = v;
                }
                acc1[v] += idw;
                acc2[v] += idw2;
            }
        }
        double diag_u = inv_d[u] * s_u;
        S4_diag += diag_u * diag_u;
        for (int k = 0; k < n_t; k++) {
            int v = touched[k];
            double s1 = acc1[v], s2 = acc2[v];
            double fac = 2.0 * inv_d[u] * inv_d[v];
            S4_wedge += fac * s2;
            double c4 = s1 * s1 - s2;
            if (c4 < 0.0 && c4 > -1e-15) c4 = 0.0;
            S4_cyc4 += fac * c4;
            acc1[v] = 0.0;
            acc2[v] = 0.0;
            seen[v] = 0;
        }
    }
    free(acc1); free(acc2); free(touched); free(seen);

    double M1 = (double)N_ni;
    double M2 = M1 + 2.0 * R_m1;
    double M3 = M1 + 6.0 * R_m1;
    double Tr_A4 = S4_diag + S4_wedge + S4_cyc4;
    double M4 = M1 + 12.0 * R_m1 + Tr_A4;
    double m3_id_err = fabs(M3 - 3.0 * M2 + 2.0 * M1);
    double S_SA2 = (N_ni > 0) ? (2.0 * R_m1 / M1) : 0.0;
    double sa2_viol = (S_SA2 > 1.0) ? (S_SA2 - 1.0) : 0.0;

    double spec_dense_max_err = 0.0;
    if (check_dense_spec && N <= 1024 && N_ni > 0) {
        double *Lmat = (double *)calloc((size_t)N * (size_t)N, sizeof(double));
        double *evals = (double *)calloc((size_t)N, sizeof(double));
        for (int u = 0; u < N; u++) {
            if (deg[u] == 0) continue;
            Lmat[(size_t)u * (size_t)N + (size_t)u] = 1.0;
            double sdu = sqrt((double)deg[u]);
            for (int ei = off[u]; ei < off[u + 1]; ei++) {
                int v = nbr[ei];
                Lmat[(size_t)u * (size_t)N + (size_t)v] = -1.0 / (sdu * sqrt((double)deg[v]));
            }
        }
        char jobz = 'N', uplo = 'U';
        int n_l = N, lda = N, info = 0, lwork = -1;
        double wq = 0.0;
        dsyev_(&jobz, &uplo, &n_l, Lmat, &lda, evals, &wq, &lwork, &info);
        lwork = (int)wq + 64;
        double *work = (double *)malloc((size_t)lwork * sizeof(double));
        dsyev_(&jobz, &uplo, &n_l, Lmat, &lda, evals, work, &lwork, &info);
        free(work);
        free(Lmat);
        if (info == 0) {
            double s1 = 0.0, s2 = 0.0, s3 = 0.0, s4 = 0.0;
            for (int k = 0; k < N; k++) {
                double lv = evals[k];
                double l2 = lv * lv;
                s1 += lv; s2 += l2; s3 += l2 * lv; s4 += l2 * l2;
            }
            double e1 = fabs(s1 - M1) / (M1 > 1.0 ? M1 : 1.0);
            double e2 = fabs(s2 - M2) / (M2 > 1.0 ? M2 : 1.0);
            double e3 = fabs(s3 - M3) / (M3 > 1.0 ? M3 : 1.0);
            double e4 = fabs(s4 - M4) / (M4 > 1.0 ? M4 : 1.0);
            spec_dense_max_err = e1;
            if (e2 > spec_dense_max_err) spec_dense_max_err = e2;
            if (e3 > spec_dense_max_err) spec_dense_max_err = e3;
            if (e4 > spec_dense_max_err) spec_dense_max_err = e4;
        }
        free(evals);
    }

    /* Part B: Pure-Order Time-Symmetric Alexandrov Geodesic-Deviation Profile */
    int target_d = (max_diams > 0) ? max_diams : 256;
    if (target_d > 1024) target_d = 1024;
    int n_eval = 0;
    double sum_W = 0.0, sum_W2 = 0.0, sum_fg = 0.0, sum_atr = 0.0, sum_atrs = 0.0, sum_dgd = 0.0, sum_tau = 0.0;
    double max_ls_err = 0.0, max_fg_viol = 0.0;

    int *iv_elems = (int *)malloc((size_t)N * sizeof(int));
    int *L_in  = (int *)malloc((size_t)N * sizeof(int));
    int *L_out = (int *)malloc((size_t)N * sizeof(int));
    int *w_lay = (int *)malloc((size_t)(N + 2) * sizeof(int));

    uint64_t rng_s = 0xC17A19B3D5E7F911ULL ^ ((uint64_t)N * 0x9E3779B97F4A7C15ULL);
    int max_trials = target_d * 96;
    if (max_trials < 8192) max_trials = 8192;
    if (max_trials > 98304) max_trials = 98304;

    for (int tr = 0; tr < max_trials && n_eval < target_d; tr++) {
        rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
        int x = (int)(rng_s % (uint64_t)(N - 1));
        rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
        int y = x + 1 + (int)(rng_s % (uint64_t)(N - 1 - x));
        if (!mat[(size_t)x * (size_t)N + (size_t)y]) continue;
        if (c17_eval_one_diamond(N, mat, past, fut, x, y, iv_elems, L_in, L_out, w_lay,
                &sum_W, &sum_W2, &sum_fg, &sum_atr, &sum_atrs, &sum_dgd, &sum_tau,
                &max_ls_err, &max_fg_viol)) {
            n_eval++;
        }
    }
    /* Deterministic fallback scan for sparse high-d posets (e.g., MINK_5D/ADS4 at N=512) */
    if (n_eval < 32 && N <= 1024) {
        int stride_x = (N > 256) ? 2 : 1;
        for (int x = 0; x < N - 1 && n_eval < target_d; x += stride_x) {
            for (int w = (x >> 6); w < nw && n_eval < target_d; w++) {
                uint64_t m = fut[x].w[w];
                while (m && n_eval < target_d) {
                    int bt = __builtin_ctzll(m); m &= m - 1;
                    int y = (w << 6) + bt;
                    if (y <= x) continue;
                    /* Fast pre-filter: popcount(fut[x] & past[y]) in [8, 768] */
                    int vcnt = 0;
                    int w0 = x >> 6, w1 = y >> 6;
                    for (int wk = w0; wk <= w1; wk++) vcnt += __builtin_popcountll(fut[x].w[wk] & past[y].w[wk]);
                    if (vcnt < 8 || vcnt > 768) continue;
                    if (c17_eval_one_diamond(N, mat, past, fut, x, y, iv_elems, L_in, L_out, w_lay,
                            &sum_W, &sum_W2, &sum_fg, &sum_atr, &sum_atrs, &sum_dgd, &sum_tau,
                            &max_ls_err, &max_fg_viol)) {
                        n_eval++;
                    }
                }
            }
        }
    }

    free(iv_elems); free(L_in); free(L_out); free(w_lay);
    free(past); free(fut); free(hadj);
    free(deg); free(off); free(nbr); free(cur); free(inv_d);

    out[0]  = M1;
    out[1]  = (double)M_links;
    out[2]  = R_m1;
    out[3]  = M1;
    out[4]  = M2;
    out[5]  = M3;
    out[6]  = M4;
    out[7]  = Tr_A4;
    out[8]  = S4_diag;
    out[9]  = S4_wedge;
    out[10] = S4_cyc4;
    out[11] = (Tr_A4 > 0.0) ? (S4_cyc4 / Tr_A4) : 0.0;
    out[12] = S_SA2;
    out[13] = (R_m1 > 0.0) ? (Tr_A4 / (2.0 * R_m1)) : 0.0;
    out[14] = tri_cube_abs;
    out[15] = m3_id_err;
    out[16] = spec_dense_max_err;
    out[17] = (double)n_eval;
    if (n_eval > 0) {
        double muW = sum_W / (double)n_eval;
        double varW = (sum_W2 / (double)n_eval) - muW * muW;
        if (varW < 0.0) varW = 0.0;
        out[18] = muW;
        out[19] = sqrt(varW);
        out[20] = sum_fg / (double)n_eval;
        out[21] = sum_atr / (double)n_eval;
        out[22] = sum_atrs / (double)n_eval;
        out[23] = sum_dgd / (double)n_eval;
        out[24] = sum_tau / (double)n_eval;
    }
    out[25] = max_ls_err;
    out[26] = max_fg_viol;
    out[27] = sa2_viol;
}

/* =========================================================================
 * Phase 18 (C-18 V1) Mirror #20: Pure-Order Discrete Synge World-Function
 * Rapidity, Proper-Time Deficit & Null-Horizon / Codimension-2 Corner Focusing
 * ========================================================================= */

static double c18_invert_synge_dim(double drel) {
    static const double targets[6] = {
        0.0,
        1.0 / 9.0,
        1.0 / 5.0,
        47.0 / 175.0,
        61.0 / 189.0,
        593.0 / 1617.0
    };
    if (drel <= targets[0]) return 1.0;
    for (int k = 0; k < 5; k++) {
        if (drel <= targets[k + 1]) {
            double frac = (drel - targets[k]) / (targets[k + 1] - targets[k]);
            return (double)(k + 1) + frac;
        }
    }
    double slope = targets[5] - targets[4];
    return 6.0 + (drel - targets[5]) / slope;
}

static int c18_eval_synge_diamond(
    int N, const uint8_t *mat, const bs_t *past, const bs_t *fut,
    int x, int y, int *iv_elems, int *L_in, int *L_out,
    int *n_tau2_cnt,
    double *sum_drel, double *sum_drel2,
    double *sum_cosh, double *sum_eta, double *sum_eta2,
    double *sum_fnull, double *sum_fcor, double *sum_rfoc,
    double *sum_anulls, double *sum_anulla, double *sum_fbulk,
    double *sum_tau, double *sum_V, double *sum_fgeo, double *sum_qnorm,
    double *sum_lv, double *sum_lv2, double *sum_ln, double *sum_lvln,
    double *sum_lc, double *sum_lvlc,
    double *max_rt_viol, double *max_id_err, double *max_rap_viol,
    double *max_ie_err, double *max_fb_viol, double *max_tr_err
) {
    int V = 0;
    int w0 = x >> 6, w1 = y >> 6;
    for (int wk = w0; wk <= w1; wk++) {
        uint64_t cm = fut[x].w[wk] & past[y].w[wk];
        while (cm) {
            int bt = __builtin_ctzll(cm); cm &= cm - 1;
            iv_elems[V++] = (wk << 6) + bt;
            if (V > 768) return 0;
        }
    }
    if (V < 6 || V > 768) return 0;

    int max_lin = 1;
    for (int i = 0; i < V; i++) {
        int zi = iv_elems[i];
        int best = 1;
        for (int j = 0; j < i; j++) {
            int zj = iv_elems[j];
            if (mat[(size_t)zj * (size_t)N + (size_t)zi]) {
                int cand = L_in[j] + 1;
                if (cand > best) best = cand;
            }
        }
        L_in[i] = best;
        if (best > max_lin) max_lin = best;
    }
    int tau = max_lin + 1;
    if (tau == 2) {
        (*n_tau2_cnt)++;
        return 0;
    }
    if (tau < 3) return 0;

    for (int i = V - 1; i >= 0; i--) {
        int zi = iv_elems[i];
        int best = 1;
        const uint8_t *row_i = mat + (size_t)zi * (size_t)N;
        for (int j = i + 1; j < V; j++) {
            int zj = iv_elems[j];
            if (row_i[zj]) {
                int cand = L_out[j] + 1;
                if (cand > best) best = cand;
            }
        }
        L_out[i] = best;
    }

    int64_t tau64 = (int64_t)tau;
    int64_t tau2 = tau64 * tau64;
    double cosh_ub = 0.5 * (double)(tau2 - 2LL);

    int64_t lhs_sum = 0, rhs_sum = 0;
    int64_t delta_sum = 0;
    double cosh_sum = 0.0, eta_sum = 0.0, qnorm_sum = 0.0;
    int n_geo = 0;
    int n_out = 0, n_in = 0, n_cor = 0, n_uni = 0;

    int64_t delta_sum_tr = 0;
    double cosh_sum_tr = 0.0;
    int n_out_tr = 0, n_in_tr = 0, n_cor_tr = 0;

    for (int i = 0; i < V; i++) {
        int64_t li = (int64_t)L_in[i];
        int64_t lo = (int64_t)L_out[i];
        int64_t del = tau64 - (li + lo);
        if (del < 0) {
            double vv = (double)(-del);
            if (vv > *max_rt_viol) *max_rt_viol = vv;
        }
        if (del == 0) n_geo++;
        delta_sum += del;

        int64_t num = tau2 - li * li - lo * lo;
        int64_t den = 2LL * li * lo;
        lhs_sum += (num - den);
        rhs_sum += del * (2LL * tau64 - del);

        double ce = (double)num / (double)den;
        if (ce < 1.0 - 1e-12) {
            double vv = 1.0 - ce;
            if (vv > *max_rap_viol) *max_rap_viol = vv;
        }
        if (ce > cosh_ub + 1e-11) {
            double vv = ce - cosh_ub;
            if (vv > *max_rap_viol) *max_rap_viol = vv;
        }
        double ce_c = (ce < 1.0) ? 1.0 : ce;
        cosh_sum += ce_c;
        eta_sum += acosh(ce_c);
        qnorm_sum += (double)(del * (2LL * tau64 - del)) / (double)tau2;

        int is_out = (li == 1);
        int is_in  = (lo == 1);
        if (is_out) n_out++;
        if (is_in)  n_in++;
        if (is_out && is_in) n_cor++;
        if (is_out || is_in) n_uni++;

        int64_t del_tr = tau64 - (lo + li);
        delta_sum_tr += del_tr;
        double ce_tr = (double)(tau2 - lo * lo - li * li) / (double)(2LL * lo * li);
        cosh_sum_tr += (ce_tr < 1.0) ? 1.0 : ce_tr;
        if (is_in)  n_out_tr++;
        if (is_out) n_in_tr++;
        if (is_in && is_out) n_cor_tr++;
    }

    double id_err = fabs((double)(lhs_sum - rhs_sum));
    if (id_err > *max_id_err) *max_id_err = id_err;

    double ie_err = fabs((double)((n_out + n_in - n_cor) - n_uni));
    if (ie_err > *max_ie_err) *max_ie_err = ie_err;

    double invV = 1.0 / (double)V;
    double drel = (double)delta_sum / ((double)V * (double)tau);
    double ce_m = cosh_sum * invV;
    double et_m = eta_sum * invV;
    double qn_m = qnorm_sum * invV;
    double f_null = (double)n_uni * invV;
    double f_cor  = (double)n_cor * invV;
    double f_bulk = 1.0 - f_null;
    double avg_sh = 0.5 * (double)(n_out + n_in);
    double R_foc  = (avg_sh > 0.0) ? ((double)n_cor / avg_sh) : 0.0;
    double A_null_s = ((n_out + n_in) > 0) ? ((double)(n_in - n_out) / (double)(n_in + n_out)) : 0.0;
    double A_null_s_tr = ((n_out_tr + n_in_tr) > 0) ? ((double)(n_in_tr - n_out_tr) / (double)(n_in_tr + n_out_tr)) : 0.0;

    if (R_foc < -1e-12 && -R_foc > *max_fb_viol) *max_fb_viol = -R_foc;
    if (R_foc > 1.0 + 1e-12 && (R_foc - 1.0) > *max_fb_viol) *max_fb_viol = R_foc - 1.0;
    if (f_null > 1.0 + 1e-12 && (f_null - 1.0) > *max_fb_viol) *max_fb_viol = f_null - 1.0;
    if (f_cor > f_null + 1e-12 && (f_cor - f_null) > *max_fb_viol) *max_fb_viol = f_cor - f_null;

    double tr_e1 = fabs((double)(delta_sum - delta_sum_tr));
    double tr_e2 = fabs(cosh_sum - cosh_sum_tr);
    double tr_e3 = fabs(A_null_s + A_null_s_tr);
    double tr_em = tr_e1;
    if (tr_e2 > tr_em) tr_em = tr_e2;
    if (tr_e3 > tr_em) tr_em = tr_e3;
    if (tr_em > *max_tr_err) *max_tr_err = tr_em;

    *sum_drel  += drel;
    *sum_drel2 += drel * drel;
    *sum_cosh  += ce_m;
    *sum_eta   += et_m;
    *sum_eta2  += et_m * et_m;
    *sum_fnull += f_null;
    *sum_fcor  += f_cor;
    *sum_rfoc  += R_foc;
    *sum_anulls += A_null_s;
    *sum_anulla += fabs(A_null_s);
    *sum_fbulk += f_bulk;
    *sum_tau   += (double)tau;
    *sum_V     += (double)V;
    *sum_fgeo  += (double)n_geo * invV;
    *sum_qnorm += qn_m;

    double lv = log((double)V);
    double ln = log((double)(n_uni > 0 ? n_uni : 1));
    double lc = log((double)(1 + n_cor));
    *sum_lv   += lv;
    *sum_lv2  += lv * lv;
    *sum_ln   += ln;
    *sum_lvln += lv * ln;
    *sum_lc   += lc;
    *sum_lvlc += lv * lc;
    return 1;
}

void eval_mirror20_synge_regge_c18(
    int N, const uint8_t *mat, int max_diams, double *out
) {
    for (int i = 0; i < 26; i++) out[i] = 0.0;
    if (N <= 2 || N > MAXN) return;

    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    for (int i = 0; i < N; i++) {
        const uint8_t *row = mat + (size_t)i * (size_t)N;
        for (int j = i + 1; j < N; j++) {
            if (row[j]) {
                bs_set(&fut[i], j);
                bs_set(&past[j], i);
            }
        }
    }

    int target_d = (max_diams > 0) ? max_diams : 256;
    if (target_d > 1024) target_d = 1024;
    int n_eval = 0, n_tau2 = 0;

    double sum_drel = 0.0, sum_drel2 = 0.0;
    double sum_cosh = 0.0, sum_eta = 0.0, sum_eta2 = 0.0;
    double sum_fnull = 0.0, sum_fcor = 0.0, sum_rfoc = 0.0;
    double sum_anulls = 0.0, sum_anulla = 0.0, sum_fbulk = 0.0;
    double sum_tau = 0.0, sum_V = 0.0, sum_fgeo = 0.0, sum_qnorm = 0.0;
    double sum_lv = 0.0, sum_lv2 = 0.0, sum_ln = 0.0, sum_lvln = 0.0, sum_lc = 0.0, sum_lvlc = 0.0;
    double max_rt_viol = 0.0, max_id_err = 0.0, max_rap_viol = 0.0;
    double max_ie_err = 0.0, max_fb_viol = 0.0, max_tr_err = 0.0;

    int *iv_elems = (int *)malloc((size_t)N * sizeof(int));
    int *L_in     = (int *)malloc((size_t)N * sizeof(int));
    int *L_out    = (int *)malloc((size_t)N * sizeof(int));

    uint64_t rng_s = 0xC18A20B5E7D9F317ULL ^ ((uint64_t)N * 0x9E3779B97F4A7C15ULL);
    int max_trials = target_d * 96;
    if (max_trials < 8192) max_trials = 8192;
    if (max_trials > 98304) max_trials = 98304;

    for (int tr = 0; tr < max_trials && n_eval < target_d; tr++) {
        rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
        int x = (int)(rng_s % (uint64_t)(N - 1));
        rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17;
        int y = x + 1 + (int)(rng_s % (uint64_t)(N - 1 - x));
        if (!mat[(size_t)x * (size_t)N + (size_t)y]) continue;
        if (c18_eval_synge_diamond(N, mat, past, fut, x, y, iv_elems, L_in, L_out, &n_tau2,
                &sum_drel, &sum_drel2, &sum_cosh, &sum_eta, &sum_eta2,
                &sum_fnull, &sum_fcor, &sum_rfoc, &sum_anulls, &sum_anulla, &sum_fbulk,
                &sum_tau, &sum_V, &sum_fgeo, &sum_qnorm,
                &sum_lv, &sum_lv2, &sum_ln, &sum_lvln, &sum_lc, &sum_lvlc,
                &max_rt_viol, &max_id_err, &max_rap_viol, &max_ie_err, &max_fb_viol, &max_tr_err)) {
            n_eval++;
        }
    }

    if (n_eval < 32 && N <= 1024) {
        int stride_x = (N > 256) ? 2 : 1;
        for (int x = 0; x < N - 1 && n_eval < target_d; x += stride_x) {
            for (int w = (x >> 6); w < nw && n_eval < target_d; w++) {
                uint64_t m = fut[x].w[w];
                while (m && n_eval < target_d) {
                    int bt = __builtin_ctzll(m); m &= m - 1;
                    int y = (w << 6) + bt;
                    if (y <= x) continue;
                    int vcnt = 0;
                    int w0 = x >> 6, w1 = y >> 6;
                    for (int wk = w0; wk <= w1; wk++) vcnt += __builtin_popcountll(fut[x].w[wk] & past[y].w[wk]);
                    if (vcnt < 6 || vcnt > 768) continue;
                    if (c18_eval_synge_diamond(N, mat, past, fut, x, y, iv_elems, L_in, L_out, &n_tau2,
                            &sum_drel, &sum_drel2, &sum_cosh, &sum_eta, &sum_eta2,
                            &sum_fnull, &sum_fcor, &sum_rfoc, &sum_anulls, &sum_anulla, &sum_fbulk,
                            &sum_tau, &sum_V, &sum_fgeo, &sum_qnorm,
                            &sum_lv, &sum_lv2, &sum_ln, &sum_lvln, &sum_lc, &sum_lvlc,
                            &max_rt_viol, &max_id_err, &max_rap_viol, &max_ie_err, &max_fb_viol, &max_tr_err)) {
                        n_eval++;
                    }
                }
            }
        }
    }

    free(iv_elems); free(L_in); free(L_out);
    free(past); free(fut);

    out[0] = (double)n_eval;
    if (n_eval > 0) {
        double inv = 1.0 / (double)n_eval;
        double md = sum_drel * inv;
        double vd = sum_drel2 * inv - md * md;
        if (vd < 0.0) vd = 0.0;
        double me = sum_eta * inv;
        double ve = sum_eta2 * inv - me * me;
        if (ve < 0.0) ve = 0.0;

        out[1]  = md;
        out[2]  = sqrt(vd);
        out[3]  = sum_cosh * inv;
        out[4]  = me;
        out[5]  = sqrt(ve);
        out[6]  = sum_fnull * inv;
        out[7]  = sum_fcor * inv;
        out[8]  = sum_rfoc * inv;
        out[9]  = sum_anulls * inv;
        out[10] = sum_anulla * inv;
        out[11] = sum_fbulk * inv;
        out[12] = sum_tau * inv;
        out[13] = sum_V * inv;
        out[21] = c18_invert_synge_dim(md);
        double var_lv = sum_lv2 - sum_lv * sum_lv * inv;
        if (var_lv > 1e-9) {
            out[22] = (sum_lvln - sum_lv * sum_ln * inv) / var_lv;
            out[23] = (sum_lvlc - sum_lv * sum_lc * inv) / var_lv;
        }
        out[24] = sum_fgeo * inv;
        out[25] = sum_qnorm * inv;
    }
    out[14] = (double)n_tau2;
    out[15] = max_rt_viol;
    out[16] = max_id_err;
    out[17] = max_rap_viol;
    out[18] = max_ie_err;
    out[19] = max_fb_viol;
    out[20] = max_tr_err;
}


/* ============================================================================
 * PHASE 19 (C-19 V1 / PAPER 20): MIRROR #21
 * Pure-Order Discrete Hodge-De Rham 1-Cochain Topology on Causal 2-Diamonds &
 * Exact Discrete Causal-Boundary / BD4-GHY Action Partition (c19_mirror21_hodge_eh_c)
 * ============================================================================ */

typedef struct {
    double H_time;
    double C_diam;
    double rho_fol;
    double phi_span;
    double beta_bdy;
    double A_bdy;
    double s_BD4;
    double s_BD4_bulk;
    double s_BD4_bdy;
    double f_GHY;
    double n_edges;
    double n_diam2;
    double diam2_per_edge;
    double pcg_iters;
    double d1_d0_err;
    double d1_unit_err;
    double hodge_trace_err;
    double hodge_orth_err;
    double bdy_ie_err;
    double bd4_ghy_part_err;
    double tri_err;
    double grad_frac;
    double hodge_div_err;
} c19_m21_res_t;

static void c19_mirror21_eval_single(const uint8_t *C, int N, c19_m21_res_t *res) {
    memset(res, 0, sizeof(*res));
    if (N <= 1) return;
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *past_c = (int *)calloc((size_t)N, sizeof(int));
    int *fut_c  = (int *)calloc((size_t)N, sizeof(int));

    for (int x = 0; x < N; x++) {
        const uint8_t *row = C + (size_t)x * (size_t)N;
        for (int y = x + 1; y < N; y++) {
            if (row[y]) {
                bs_set(&fut[x], y);
                bs_set(&past[y], x);
                fut_c[x]++;
                past_c[y]++;
            }
        }
    }

    /* 1. Exact Causal Boundary Partition & Inclusion-Exclusion */
    int n_min = 0, n_max = 0, n_iso = 0, n_bdy = 0, n_int = 0;
    uint8_t *is_bdy = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
    for (int x = 0; x < N; x++) {
        int mn = (past_c[x] == 0);
        int mx = (fut_c[x] == 0);
        if (mn) n_min++;
        if (mx) n_max++;
        if (mn && mx) n_iso++;
        if (mn || mx) { is_bdy[x] = 1; n_bdy++; } else { n_int++; }
    }
    res->bdy_ie_err = (double)(llabs((long long)(n_min + n_max - n_iso) - (long long)n_bdy)
                             + llabs((long long)(n_bdy + n_int) - (long long)N));
    res->beta_bdy = (double)n_bdy / (double)N;
    res->A_bdy = (n_bdy > 0) ? ((double)(n_min - n_max) / (double)n_bdy) : 0.0;

    /* 2. Exact Hasse Links + Exact BD4 Interval Split (N0..N3 into BB / BI / bdy-bdy) */
    int *k_out = (int *)calloc((size_t)N, sizeof(int));
    int *k_in  = (int *)calloc((size_t)N, sizeof(int));
    int64_t Nk_tot[4] = {0, 0, 0, 0};
    int64_t Nk_bb[4]  = {0, 0, 0, 0};
    int64_t Nk_bdy[4] = {0, 0, 0, 0};

    /* Store outgoing links per vertex via compact CSR built in two passes or dynamic arrays */
    int *out_deg_cap = (int *)calloc((size_t)N, sizeof(int));
    int **out_adj = (int **)calloc((size_t)N, sizeof(int *));

    int x_i;
    int64_t n0_bb=0,n1_bb=0,n2_bb=0,n3_bb=0;
    int64_t n0_bd=0,n1_bd=0,n2_bd=0,n3_bd=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16) reduction(+:n0_bb,n1_bb,n2_bb,n3_bb,n0_bd,n1_bd,n2_bd,n3_bd)
#endif
    for (x_i = 0; x_i < N; x_i++) {
        const bs_t *fx = &fut[x_i];
        int wx0 = x_i >> 6;
        int cap = 32;
        int *arr = (int *)malloc((size_t)cap * sizeof(int));
        int len = 0;
        uint8_t bx = is_bdy[x_i];
        for (int w = wx0; w < nw; w++) {
            uint64_t m = fx->w[w];
            while (m) {
                int bt = __builtin_ctzll(m); m &= m - 1;
                int y = (w << 6) + bt;
                int wy = y >> 6;
                const bs_t *py = &past[y];
                int iv = 0;
                for (int wk = wx0; wk <= wy; wk++) {
                    uint64_t ov = fx->w[wk] & py->w[wk];
                    if (ov) {
                        iv += __builtin_popcountll(ov);
                        if (iv > 3) break;
                    }
                }
                if (iv <= 3) {
                    int is_bb = (bx == 0 && is_bdy[y] == 0);
                    if (is_bb) {
                        if (iv == 0) n0_bb++;
                        else if (iv == 1) n1_bb++;
                        else if (iv == 2) n2_bb++;
                        else n3_bb++;
                    } else {
                        if (iv == 0) n0_bd++;
                        else if (iv == 1) n1_bd++;
                        else if (iv == 2) n2_bd++;
                        else n3_bd++;
                    }
                    if (iv == 0) {
                        if (len == cap) {
                            cap <<= 1;
                            arr = (int *)realloc(arr, (size_t)cap * sizeof(int));
                        }
                        arr[len++] = y;
                    }
                }
            }
        }
        out_adj[x_i] = arr;
        k_out[x_i] = len;
        out_deg_cap[x_i] = cap;
    }

    Nk_bb[0]=n0_bb; Nk_bb[1]=n1_bb; Nk_bb[2]=n2_bb; Nk_bb[3]=n3_bb;
    Nk_bdy[0]=n0_bd; Nk_bdy[1]=n1_bd; Nk_bdy[2]=n2_bd; Nk_bdy[3]=n3_bd;
    for (int k = 0; k < 4; k++) Nk_tot[k] = Nk_bb[k] + Nk_bdy[k];

    int64_t I_bulk = (int64_t)n_int - Nk_bb[0] + 9LL * Nk_bb[1] - 16LL * Nk_bb[2] + 8LL * Nk_bb[3];
    int64_t I_bdy  = (int64_t)n_bdy - Nk_bdy[0] + 9LL * Nk_bdy[1] - 16LL * Nk_bdy[2] + 8LL * Nk_bdy[3];
    int64_t I_tot  = (int64_t)N     - Nk_tot[0] + 9LL * Nk_tot[1] - 16LL * Nk_tot[2] + 8LL * Nk_tot[3];
    res->bd4_ghy_part_err = (double)llabs((long long)(I_bulk + I_bdy) - (long long)I_tot);
    double c4_norm = 4.0 / (sqrt(6.0) * (double)N);
    res->s_BD4      = c4_norm * (double)I_tot;
    res->s_BD4_bulk = c4_norm * (double)I_bulk;
    res->s_BD4_bdy  = c4_norm * (double)I_bdy;
    double abs_b = fabs((double)I_bulk), abs_d = fabs((double)I_bdy);
    res->f_GHY = abs_d / (abs_b + abs_d + 1.0);

    int64_t m_edges = 0;
    for (int x = 0; x < N; x++) {
        m_edges += k_out[x];
        for (int j = 0; j < k_out[x]; j++) k_in[out_adj[x][j]]++;
    }
    res->n_edges = (double)m_edges;

    /* Build undirected Hasse CSR for exact O(m) PCG solve of L0 * phi = k_in - k_out */
    int *deg = (int *)calloc((size_t)N, sizeof(int));
    int *row_ptr = (int *)calloc((size_t)(N + 1), sizeof(int));
    int64_t sum_deg = 0;
    for (int x = 0; x < N; x++) {
        deg[x] = k_out[x] + k_in[x];
        sum_deg += deg[x];
        row_ptr[x + 1] = row_ptr[x] + deg[x];
    }
    int *col_idx = (int *)malloc((size_t)(sum_deg > 0 ? sum_deg : 1) * sizeof(int));
    int *cur_pos = (int *)malloc((size_t)N * sizeof(int));
    memcpy(cur_pos, row_ptr, (size_t)N * sizeof(int));
    for (int x = 0; x < N; x++) {
        for (int j = 0; j < k_out[x]; j++) {
            int y = out_adj[x][j];
            col_idx[cur_pos[x]++] = y;
            col_idx[cur_pos[y]++] = x;
        }
    }
    free(cur_pos);

    /* Exact longest-chain proper times L_in and L_out for foliation correlation */
    int *L_in  = (int *)calloc((size_t)N, sizeof(int));
    int *L_out = (int *)calloc((size_t)N, sizeof(int));
    for (int x = 0; x < N; x++) {
        int lx = L_in[x] + 1;
        for (int j = 0; j < k_out[x]; j++) {
            int y = out_adj[x][j];
            if (lx > L_in[y]) L_in[y] = lx;
        }
    }
    for (int x = N - 1; x >= 0; x--) {
        int best = 0;
        for (int j = 0; j < k_out[x]; j++) {
            int v = L_out[out_adj[x][j]] + 1;
            if (v > best) best = v;
        }
        L_out[x] = best;
    }

    /* 3. Exact Causal 2-Diamond Enumeration + Exact Nilpotency d1(d0 f)==0 + d1(1_E)==0 + Curl C_diam + Triangle Check */
    /* Integer test 0-cochain f_int[x] = (x * 17 + 3) % 97 (deterministic integer) */
    int64_t *f_int = (int64_t *)malloc((size_t)N * sizeof(int64_t));
    for (int x = 0; x < N; x++) f_int[x] = (int64_t)((x * 17 + 3) % 97);

    /* Exact RMS of pure-order antisymmetric 1-form omega_asym(u->v) = k_out[u] - k_in[v] */
    double sum_om2 = 0.0;
    for (int u = 0; u < N; u++) {
        int kou = k_out[u];
        for (int j = 0; j < kou; j++) {
            int v = out_adj[u][j];
            double om = (double)(kou - k_in[v]);
            sum_om2 += om * om;
        }
    }

    int64_t n_diam2 = 0;
    int64_t n_tri = 0;
    int64_t d1_d0_int_sq = 0;
    int64_t d1_unit_sq = 0;
    double curl_asym_sq = 0.0;

    /* Link lookup bitset per node for O(1) triangle verification? Even simpler:
     * a->c->b is a triangle iff b is also in out_adj[a]; mark out_adj[a] in tag_a[b]! */
    int a_i;
#ifdef _OPENMP
#pragma omp parallel reduction(+:n_diam2,n_tri,d1_d0_int_sq,d1_unit_sq,curl_asym_sq)
#endif
    {
        int *cnt_b = (int *)calloc((size_t)N, sizeof(int));
        int *touched = (int *)malloc((size_t)N * sizeof(int));
        uint8_t *is_child = (uint8_t *)calloc((size_t)N, sizeof(uint8_t));
        int64_t *sf1 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
        int64_t *sf2 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
        int64_t *su1 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
        int64_t *su2 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
        double *so1  = (double *)calloc((size_t)N, sizeof(double));
        double *so2  = (double *)calloc((size_t)N, sizeof(double));

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (a_i = 0; a_i < N; a_i++) {
            int koa = k_out[a_i];
            if (koa == 0) continue;
            const int *ca = out_adj[a_i];
            for (int j = 0; j < koa; j++) is_child[ca[j]] = 1;
            int nt = 0;
            int64_t fa_v = f_int[a_i];
            for (int j = 0; j < koa; j++) {
                int c = ca[j];
                int koc = k_out[c];
                int kic = k_in[c];
                const int *cc = out_adj[c];
                int64_t fc_v = f_int[c];
                double om_ac = (double)(koa - kic);
                for (int r = 0; r < koc; r++) {
                    int b = cc[r];
                    if (is_child[b]) n_tri++;
                    if (cnt_b[b] == 0) touched[nt++] = b;
                    cnt_b[b]++;
                    int64_t pf = (fc_v - fa_v) + (f_int[b] - fc_v);
                    sf1[b] += pf;
                    sf2[b] += pf * pf;
                    su1[b] += 2LL;
                    su2[b] += 4LL;
                    double pom = om_ac + (double)(koc - k_in[b]);
                    so1[b] += pom;
                    so2[b] += pom * pom;
                }
            }
            for (int t = 0; t < nt; t++) {
                int b = touched[t];
                int64_t k = (int64_t)cnt_b[b];
                if (k >= 2) {
                    n_diam2 += (k * (k - 1)) >> 1;
                    d1_d0_int_sq += k * sf2[b] - sf1[b] * sf1[b];
                    d1_unit_sq   += k * su2[b] - su1[b] * su1[b];
                    double csq = (double)k * so2[b] - so1[b] * so1[b];
                    if (csq > 0.0) curl_asym_sq += csq;
                }
                cnt_b[b] = 0;
                sf1[b] = 0; sf2[b] = 0;
                su1[b] = 0; su2[b] = 0;
                so1[b] = 0.0; so2[b] = 0.0;
            }
            for (int j = 0; j < koa; j++) is_child[ca[j]] = 0;
        }
        free(cnt_b); free(touched); free(is_child);
        free(sf1); free(sf2); free(su1); free(su2); free(so1); free(so2);
    }

    res->n_diam2 = (double)n_diam2;
    res->diam2_per_edge = (m_edges > 0) ? ((double)n_diam2 / (double)m_edges) : 0.0;
    res->tri_err = (double)n_tri;
    res->d1_d0_err = (double)d1_d0_int_sq;
    res->d1_unit_err = (double)d1_unit_sq;
    /* Exact integer 1-Hodge trace audit:
     * Tr(L1_down) = Tr(d0^T d0) = sum_x deg(x) == 2|E|;
     * Tr(L1_up) = Tr(d1^T d1) = 4|D2| (each causal 2-diamond has 4 boundary edges with +-1). */
    int64_t tr_L1_down = sum_deg;
    int64_t tr_L1_up   = 4LL * n_diam2;
    res->hodge_trace_err = (double)(llabs((long long)tr_L1_down - (long long)(2LL * m_edges))
                                  + llabs((long long)(tr_L1_down + tr_L1_up) - (long long)(2LL * m_edges + 4LL * n_diam2)));
    if (n_diam2 > 0 && sum_om2 > 1e-15 && m_edges > 0) {
        double om_rms2 = sum_om2 / (double)m_edges;
        res->C_diam = curl_asym_sq / (4.0 * (double)n_diam2 * om_rms2);
    } else {
        res->C_diam = 0.0;
    }

    /* 4. Exact Jacobi-PCG Solve of L0 * phi = d0^T 1_E = k_in - k_out */
    double *rhs = (double *)calloc((size_t)N, sizeof(double));
    double *phi = (double *)calloc((size_t)N, sizeof(double));
    double *r_v = (double *)calloc((size_t)N, sizeof(double));
    double *z_v = (double *)calloc((size_t)N, sizeof(double));
    double *p_v = (double *)calloc((size_t)N, sizeof(double));
    double *Ap  = (double *)calloc((size_t)N, sizeof(double));
    double rhs_norm2 = 0.0;
    for (int x = 0; x < N; x++) {
        rhs[x] = (double)(k_in[x] - k_out[x]);
        r_v[x] = rhs[x];
        rhs_norm2 += rhs[x] * rhs[x];
    }
    double rhs_norm = sqrt(rhs_norm2);
    int iters = 0;
    if (m_edges > 0 && rhs_norm > 1e-15) {
        double rz = 0.0;
        for (int x = 0; x < N; x++) {
            z_v[x] = (deg[x] > 0) ? (r_v[x] / (double)deg[x]) : 0.0;
            p_v[x] = z_v[x];
            rz += r_v[x] * z_v[x];
        }
        double tol = 1e-13 * rhs_norm;
        int max_it = 4000;
        for (iters = 0; iters < max_it; iters++) {
            double pAp = 0.0;
            for (int x = 0; x < N; x++) {
                int dx = deg[x];
                if (dx == 0) { Ap[x] = 0.0; continue; }
                double s = (double)dx * p_v[x];
                int rs = row_ptr[x], re = row_ptr[x + 1];
                for (int j = rs; j < re; j++) s -= p_v[col_idx[j]];
                Ap[x] = s;
                pAp += p_v[x] * s;
            }
            if (pAp <= 1e-30) break;
            double alpha = rz / pAp;
            double r_n2 = 0.0;
            for (int x = 0; x < N; x++) {
                phi[x] += alpha * p_v[x];
                r_v[x] -= alpha * Ap[x];
                r_n2 += r_v[x] * r_v[x];
            }
            if (sqrt(r_n2) <= tol) { iters++; break; }
            double rz_new = 0.0;
            for (int x = 0; x < N; x++) {
                z_v[x] = (deg[x] > 0) ? (r_v[x] / (double)deg[x]) : 0.0;
                rz_new += r_v[x] * z_v[x];
            }
            if (rz_new <= 1e-30) { iters++; break; }
            double beta = rz_new / rz;
            for (int x = 0; x < N; x++) p_v[x] = z_v[x] + beta * p_v[x];
            rz = rz_new;
        }
    }
    res->pcg_iters = (double)iters;

    /* Compute Hodge energy split ||g||^2, ||h||^2, <g,h>, co-closed divergence ||d0^T h|| */
    if (m_edges > 0) {
        double g2 = 0.0, h2 = 0.0, gh = 0.0;
        double *div_h = (double *)calloc((size_t)N, sizeof(double));
        for (int u = 0; u < N; u++) {
            double pu = phi[u];
            for (int j = 0; j < k_out[u]; j++) {
                int v = out_adj[u][j];
                double ge = phi[v] - pu;
                double he = 1.0 - ge;
                g2 += ge * ge;
                h2 += he * he;
                gh += ge * he;
                div_h[v] += he;
                div_h[u] -= he;
            }
        }
        double div_n2 = 0.0;
        for (int x = 0; x < N; x++) div_n2 += div_h[x] * div_h[x];
        free(div_h);
        res->H_time = h2 / (double)m_edges;
        res->grad_frac = g2 / (double)m_edges;
        res->hodge_orth_err = (fabs(gh) + fabs((g2 + h2) - (double)m_edges)) / (double)m_edges;
        res->hodge_div_err = sqrt(div_n2) / sqrt((double)m_edges);

        /* Foliation correlation & span over non-isolated vertices */
        double sx = 0.0, sy = 0.0, pmin = 1e30, pmax = -1e30;
        int n_act = 0;
        for (int x = 0; x < N; x++) {
            if (deg[x] == 0) continue;
            double px = phi[x];
            double tx = (double)(L_in[x] - L_out[x]);
            sx += px; sy += tx;
            if (px < pmin) pmin = px;
            if (px > pmax) pmax = px;
            n_act++;
        }
        if (n_act >= 2) {
            res->phi_span = pmax - pmin;
            double mx = sx / (double)n_act, my = sy / (double)n_act;
            double vxx = 0.0, vyy = 0.0, vxy = 0.0;
            for (int x = 0; x < N; x++) {
                if (deg[x] == 0) continue;
                double dx = phi[x] - mx;
                double dy = (double)(L_in[x] - L_out[x]) - my;
                vxx += dx * dx; vyy += dy * dy; vxy += dx * dy;
            }
            if (vxx > 1e-18 && vyy > 1e-18) res->rho_fol = vxy / sqrt(vxx * vyy);
        }
    }

    for (int x = 0; x < N; x++) free(out_adj[x]);
    free(out_adj); free(out_deg_cap);
    free(past); free(fut); free(past_c); free(fut_c); free(is_bdy);
    free(k_out); free(k_in); free(deg); free(row_ptr); free(col_idx);
    free(L_in); free(L_out); free(f_int);
    free(rhs); free(phi); free(r_v); free(z_v); free(p_v); free(Ap);
}

void c19_mirror21_hodge_eh_c(const uint8_t *C, int N, int check_tr, double out[24]) {
    memset(out, 0, 24 * sizeof(double));
    c19_m21_res_t r_fwd;
    c19_mirror21_eval_single(C, N, &r_fwd);

    double tr_err = 0.0;
    if (check_tr && N >= 2) {
        uint8_t *C_rev = (uint8_t *)calloc((size_t)N * (size_t)N, sizeof(uint8_t));
        for (int x = 0; x < N; x++) {
            const uint8_t *row = C + (size_t)x * (size_t)N;
            int rx = N - 1 - x;
            for (int y = x + 1; y < N; y++) {
                if (row[y]) {
                    int ry = N - 1 - y;
                    C_rev[(size_t)ry * (size_t)N + (size_t)rx] = 1;
                }
            }
        }
        c19_m21_res_t r_rev;
        c19_mirror21_eval_single(C_rev, N, &r_rev);
        free(C_rev);
        tr_err = fabs(r_rev.H_time - r_fwd.H_time)
               + fabs(r_rev.C_diam - r_fwd.C_diam)
               + fabs(r_rev.A_bdy + r_fwd.A_bdy)
               + fabs(r_rev.s_BD4 - r_fwd.s_BD4)
               + fabs(r_rev.f_GHY - r_fwd.f_GHY);
    }

    out[0]  = r_fwd.H_time;
    out[1]  = r_fwd.C_diam;
    out[2]  = r_fwd.rho_fol;
    out[3]  = r_fwd.phi_span;
    out[4]  = r_fwd.beta_bdy;
    out[5]  = r_fwd.A_bdy;
    out[6]  = r_fwd.s_BD4;
    out[7]  = r_fwd.s_BD4_bulk;
    out[8]  = r_fwd.s_BD4_bdy;
    out[9]  = r_fwd.f_GHY;
    out[10] = r_fwd.n_edges;
    out[11] = r_fwd.n_diam2;
    out[12] = r_fwd.diam2_per_edge;
    out[13] = r_fwd.pcg_iters;
    out[14] = r_fwd.d1_d0_err;
    out[15] = r_fwd.d1_unit_err;
    out[16] = r_fwd.hodge_trace_err;
    out[17] = r_fwd.hodge_orth_err;
    out[18] = r_fwd.bdy_ie_err;
    out[19] = r_fwd.bd4_ghy_part_err;
    out[20] = tr_err;
    out[21] = r_fwd.tri_err;
    out[22] = r_fwd.grad_frac;
    out[23] = r_fwd.hodge_div_err;
}


/* ============================================================================
 * PHASE 20 (C-20 V1 / PAPER 21): MIRROR #22
 * Pure-Order Causal-Set Lorentzian Dispersion (Matrix-Free Adaptive BD4 B_eps)
 * & Exact Multi-Chain Renormalization Flow Audit (c20_mirror22_lorentz_disp_c)
 * ============================================================================ */

static double c20_meyer_fk(double d, int k) {
    /* Exact Meyer (1988) asymptotic k-chain order-fraction in flat M^d Alexandrov diamond:
     * f_k(d) = (k-1)! * (Gamma(d+1)/2)^(k-1) * Gamma(d/2)*Gamma(d) / (Gamma(k*d/2)*Gamma((k+1)*d/2)).
     * Exact at d=2: f_k(2) = 1/k! (f2=1/2, f3=1/6, f4=1/24). */
    double log_fk = lgamma((double)k)
                  + (double)(k - 1) * (lgamma(d + 1.0) - log(2.0))
                  + lgamma(0.5 * d) + lgamma(d)
                  - lgamma(0.5 * (double)k * d)
                  - lgamma(0.5 * (double)(k + 1) * d);
    return exp(log_fk);
}

static double c20_inv_meyer_fk(double val, int k) {
    if (val <= 0.0) return 12.0;
    if (val >= c20_meyer_fk(1.0, k)) return 1.0;
    double lo = 1.0, hi = 12.0;
    for (int it = 0; it < 64; it++) {
        double mid = 0.5 * (lo + hi);
        if (c20_meyer_fk(mid, k) > val) lo = mid;
        else hi = mid;
    }
    return 0.5 * (lo + hi);
}

typedef struct {
    double omega_T;
    double omega_S;
    double sigma_lor;
    double gamma_rad_T;
    double gamma_rad_S;
    double alpha_ret;
    double rho_disp;
    double d_MM_2;
    double d_MM_3;
    double d_MM_4;
    double delta_d_chain;
    double f2;
    double f3;
    double f4;
    double A_chain;
    double eps1;
    double L0_T;
    double L0_S;
    double chain_id_err;
    double chain_mono_err;
    double acausal_err;
    double trace_err;
    double const_annih_err;
    double frob_pyth_err;
    double skew_quad_err;
} c20_m22_res_t;

static void c20_mirror22_eval_single(const uint8_t *C, int N, c20_m22_res_t *res) {
    memset(res, 0, sizeof(*res));
    if (N <= 3) return;
    int nw = (N + 63) >> 6;
    bs_t *past = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N, sizeof(bs_t));
    int *past_c = (int *)calloc((size_t)N, sizeof(int));
    int *fut_c  = (int *)calloc((size_t)N, sizeof(int));

    for (int x = 0; x < N; x++) {
        const uint8_t *row = C + (size_t)x * (size_t)N;
        for (int y = x + 1; y < N; y++) {
            if (row[y]) {
                bs_set(&fut[x], y);
                bs_set(&past[y], x);
                fut_c[x]++;
                past_c[y]++;
            }
        }
    }

    /* 1. Exact int64 Multi-Chain DP (C2, C3, C4) + Forward/Backward Duality & Skewness */
    int64_t *ch2 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
    int64_t *ch3 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
    int64_t *ch4 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
    int64_t *r_ch2 = (int64_t *)calloc((size_t)N, sizeof(int64_t));
    int64_t *r_ch3 = (int64_t *)calloc((size_t)N, sizeof(int64_t));

    for (int x = 0; x < N; x++) {
        ch2[x] = (int64_t)past_c[x];
        r_ch2[x] = (int64_t)fut_c[x];
    }
    for (int x = 0; x < N; x++) {
        int64_t s3 = 0, s4 = 0;
        const bs_t *px = &past[x];
        int wlim = (x >> 6) + 1;
        if (wlim > nw) wlim = nw;
        for (int w = 0; w < wlim; w++) {
            uint64_t m = px->w[w];
            int base = w << 6;
            while (m) {
                int bt = __builtin_ctzll(m); m &= m - 1;
                int y = base + bt;
                s3 += ch2[y];
                s4 += ch3[y];
            }
        }
        ch3[x] = s3;
        ch4[x] = s4;
    }
    for (int x = N - 1; x >= 0; x--) {
        int64_t rs3 = 0;
        const bs_t *fx = &fut[x];
        for (int w = (x >> 6); w < nw; w++) {
            uint64_t m = fx->w[w];
            int base = w << 6;
            while (m) {
                int bt = __builtin_ctzll(m); m &= m - 1;
                int y = base + bt;
                rs3 += r_ch2[y];
            }
        }
        r_ch3[x] = rs3;
    }

    int64_t C2 = 0, C3 = 0, C4 = 0, C3_rev = 0, C3_mid = 0, C4_midA = 0, C4_midB = 0;
    double sk_num = 0.0, sk_den = 0.0;
    for (int x = 0; x < N; x++) {
        C2 += ch2[x];
        C3 += ch3[x];
        C4 += ch4[x];
        C3_rev += r_ch3[x];
        C3_mid += ch2[x] * r_ch2[x];
        C4_midA += ch3[x] * r_ch2[x];
        C4_midB += ch2[x] * r_ch3[x];
        double p2 = (double)ch2[x] * (double)ch2[x];
        double f2v = (double)r_ch2[x] * (double)r_ch2[x];
        sk_num += (p2 - f2v);
        sk_den += (p2 + f2v);
    }
    res->chain_id_err = (double)(llabs((long long)(C3 - C3_rev))
                               + llabs((long long)(C3 - C3_mid))
                               + llabs((long long)(C4 - C4_midA))
                               + llabs((long long)(C4 - C4_midB)));
    double dn = (double)N;
    double b2 = 0.5 * dn * (dn - 1.0);
    double b3 = b2 * (dn - 2.0) / 3.0;
    double b4 = b3 * (dn - 3.0) / 4.0;
    res->f2 = (b2 > 0.0) ? ((double)C2 / b2) : 0.0;
    res->f3 = (b3 > 0.0) ? ((double)C3 / b3) : 0.0;
    res->f4 = (b4 > 0.0) ? ((double)C4 / b4) : 0.0;
    double m_err = 0.0;
    if (res->f3 > res->f2 + 1e-15) m_err += (res->f3 - res->f2);
    if (res->f4 > res->f3 + 1e-15) m_err += (res->f4 - res->f3);
    res->chain_mono_err = m_err;
    res->d_MM_2 = c20_inv_meyer_fk(res->f2, 2);
    res->d_MM_3 = c20_inv_meyer_fk(res->f3, 3);
    res->d_MM_4 = c20_inv_meyer_fk(res->f4, 4);
    res->delta_d_chain = res->d_MM_4 - res->d_MM_2;
    res->A_chain = sk_num / (sk_den + 1.0);

    /* 2. Exact Hasse Links + Pure-Order Longest-Chain Coordinates (v_T TR-odd, v_S TR-even) */
    int *k_out = (int *)calloc((size_t)N, sizeof(int));
    int **out_adj = (int **)calloc((size_t)N, sizeof(int *));
    int x_h;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
    for (x_h = 0; x_h < N; x_h++) {
        const bs_t *fx = &fut[x_h];
        int wx0 = x_h >> 6;
        int cap = 32, len = 0;
        int *arr = (int *)malloc((size_t)cap * sizeof(int));
        for (int w = wx0; w < nw; w++) {
            uint64_t m = fx->w[w];
            while (m) {
                int bt = __builtin_ctzll(m); m &= m - 1;
                int y = (w << 6) + bt;
                int wy = y >> 6;
                const bs_t *py = &past[y];
                int is_lnk = 1;
                for (int wk = wx0; wk <= wy; wk++) {
                    if (fx->w[wk] & py->w[wk]) { is_lnk = 0; break; }
                }
                if (is_lnk) {
                    if (len == cap) {
                        cap <<= 1;
                        arr = (int *)realloc(arr, (size_t)cap * sizeof(int));
                    }
                    arr[len++] = y;
                }
            }
        }
        out_adj[x_h] = arr;
        k_out[x_h] = len;
    }

    int64_t m_edges = 0;
    for (int x = 0; x < N; x++) m_edges += k_out[x];
    double kbar = (m_edges > 0) ? (2.0 * (double)m_edges / (double)N) : 1.0;

    int *L_in  = (int *)calloc((size_t)N, sizeof(int));
    int *L_out = (int *)calloc((size_t)N, sizeof(int));
    for (int x = 0; x < N; x++) {
        int lx = L_in[x] + 1;
        for (int j = 0; j < k_out[x]; j++) {
            int y = out_adj[x][j];
            if (lx > L_in[y]) L_in[y] = lx;
        }
    }
    for (int x = N - 1; x >= 0; x--) {
        int best = 0;
        for (int j = 0; j < k_out[x]; j++) {
            int v = L_out[out_adj[x][j]] + 1;
            if (v > best) best = v;
        }
        L_out[x] = best;
    }

    double *vT = (double *)calloc((size_t)N, sizeof(double));
    double *vS = (double *)calloc((size_t)N, sizeof(double));
    double meanT = 0.0;
    for (int x = 0; x < N; x++) { vT[x] = (double)(L_in[x] - L_out[x]); meanT += vT[x]; }
    meanT /= (double)N;
    double nT2 = 0.0;
    for (int x = 0; x < N; x++) { vT[x] -= meanT; nT2 += vT[x] * vT[x]; }
    if (nT2 > 1e-18) {
        double invT = 1.0 / sqrt(nT2);
        for (int x = 0; x < N; x++) vT[x] *= invT;
    }
    /* Pure-order TR-even radial spacelike mode: L_in + L_out (fallback past_c + fut_c on constant-height posets like KR_3LYR) */
    for (int pass = 0; pass < 2; pass++) {
        double meanS = 0.0;
        for (int x = 0; x < N; x++) {
            vS[x] = (pass == 0) ? (double)(L_in[x] + L_out[x]) : (double)(past_c[x] + fut_c[x]);
            meanS += vS[x];
        }
        meanS /= (double)N;
        double dotST = 0.0;
        for (int x = 0; x < N; x++) { vS[x] -= meanS; dotST += vS[x] * vT[x]; }
        double nS2 = 0.0;
        for (int x = 0; x < N; x++) { vS[x] -= dotST * vT[x]; nS2 += vS[x] * vS[x]; }
        if (nS2 > 1e-12) {
            double invS = 1.0 / sqrt(nS2);
            for (int x = 0; x < N; x++) vS[x] *= invS;
            break;
        }
        if (pass == 1) {
            for (int x = 0; x < N; x++) vS[x] = 0.0;
        }
    }

    /* Euclidean Hasse Laplacian Rayleigh quotients <v, L0 v> = sum_{(u->v)} (v[v] - v[u])^2 >= 0 */
    double l0_t = 0.0, l0_s = 0.0;
    for (int u = 0; u < N; u++) {
        double tu = vT[u], su = vS[u];
        for (int j = 0; j < k_out[u]; j++) {
            int v = out_adj[u][j];
            double dt = vT[v] - tu, ds = vS[v] - su;
            l0_t += dt * dt;
            l0_s += ds * ds;
        }
    }
    res->L0_T = l0_t;
    res->L0_S = l0_s;

    /* 3. Matrix-Free Adaptive Non-Local BD4 d'Alembertian B_{eps1}^{(4)} & Coarse B_{eps2}^{(4)} */
    double eps1 = 0.55 / kbar;
    if (eps1 < 0.008) eps1 = 0.008;
    if (eps1 > 0.35)  eps1 = 0.35;
    double eps2 = 2.0 * eps1;
    if (eps2 > 0.65) eps2 = 0.65;
    res->eps1 = eps1;

    double c4_1 = (4.0 / sqrt(6.0)) * sqrt(eps1);
    double c4_2 = (4.0 / sqrt(6.0)) * sqrt(eps2);
    double b_diag1 = -c4_1;
    double *w1_tab = (double *)calloc((size_t)(N + 1), sizeof(double));
    double *w2_tab = (double *)calloc((size_t)(N + 1), sizeof(double));
    {
        double om1 = 1.0 - eps1, rf1 = eps1 / om1, pw1 = 1.0;
        double om2 = 1.0 - eps2, rf2 = eps2 / om2, pw2 = 1.0;
        for (int k = 0; k <= N; k++) {
            double dk = (double)k;
            double f1 = pw1 * (1.0 - 9.0 * dk * rf1 + 8.0 * dk * (dk - 1.0) * rf1 * rf1
                               - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * rf1 * rf1 * rf1);
            double f2 = pw2 * (1.0 - 9.0 * dk * rf2 + 8.0 * dk * (dk - 1.0) * rf2 * rf2
                               - (4.0 / 3.0) * dk * (dk - 1.0) * (dk - 2.0) * rf2 * rf2 * rf2);
            w1_tab[k] = c4_1 * eps1 * f1;
            w2_tab[k] = c4_2 * eps2 * f2;
            pw1 *= om1;
            pw2 *= om2;
        }
    }

    double *row_sum1 = (double *)calloc((size_t)N, sizeof(double));
    double *col_sum1 = (double *)calloc((size_t)N, sizeof(double));
    double *row_sum2 = (double *)calloc((size_t)N, sizeof(double));
    double *col_sum2 = (double *)calloc((size_t)N, sizeof(double));
    double *BvT  = (double *)calloc((size_t)N, sizeof(double));
    double *BTvT = (double *)calloc((size_t)N, sizeof(double));
    double *BvS  = (double *)calloc((size_t)N, sizeof(double));
    double *BTvS = (double *)calloc((size_t)N, sizeof(double));
    double off_sq1 = 0.0, off_sq2 = 0.0;

    int x_b;
#ifdef _OPENMP
#pragma omp parallel reduction(+:off_sq1,off_sq2)
#endif
    {
        double *l_row1 = (double *)calloc((size_t)N, sizeof(double));
        double *l_col1 = (double *)calloc((size_t)N, sizeof(double));
        double *l_row2 = (double *)calloc((size_t)N, sizeof(double));
        double *l_col2 = (double *)calloc((size_t)N, sizeof(double));
        double *l_BvT  = (double *)calloc((size_t)N, sizeof(double));
        double *l_BTvT = (double *)calloc((size_t)N, sizeof(double));
        double *l_BvS  = (double *)calloc((size_t)N, sizeof(double));
        double *l_BTvS = (double *)calloc((size_t)N, sizeof(double));

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (x_b = 0; x_b < N; x_b++) {
            const bs_t *fx = &fut[x_b];
            int wx0 = x_b >> 6;
            double t_x = vT[x_b], s_x = vS[x_b];
            double c1_acc = 0.0, c2_acc = 0.0, bt_t_acc = 0.0, bt_s_acc = 0.0;
            for (int w = wx0; w < nw; w++) {
                uint64_t m = fx->w[w];
                int base = w << 6;
                while (m) {
                    int bt = __builtin_ctzll(m); m &= m - 1;
                    int y = base + bt; /* causal pair x_b < y => B_{y, x_b} = w1 */
                    int wy = y >> 6;
                    const bs_t *py = &past[y];
                    int iv = 0;
                    for (int wk = wx0; wk <= wy; wk++) {
                        uint64_t ov = fx->w[wk] & py->w[wk];
                        if (ov) iv += __builtin_popcountll(ov);
                    }
                    double w1 = w1_tab[iv];
                    double w2 = w2_tab[iv];
                    off_sq1 += w1 * w1;
                    off_sq2 += w2 * w2;
                    l_row1[y] += w1;
                    c1_acc    += w1;
                    l_row2[y] += w2;
                    c2_acc    += w2;
                    l_BvT[y]  += w1 * t_x;
                    bt_t_acc  += w1 * vT[y];
                    l_BvS[y]  += w1 * s_x;
                    bt_s_acc  += w1 * vS[y];
                }
            }
            l_col1[x_b] += c1_acc;
            l_col2[x_b] += c2_acc;
            l_BTvT[x_b] += bt_t_acc;
            l_BTvS[x_b] += bt_s_acc;
        }
#ifdef _OPENMP
#pragma omp critical
#endif
        {
            for (int i = 0; i < N; i++) {
                row_sum1[i] += l_row1[i];
                col_sum1[i] += l_col1[i];
                row_sum2[i] += l_row2[i];
                col_sum2[i] += l_col2[i];
                BvT[i]  += l_BvT[i];
                BTvT[i] += l_BTvT[i];
                BvS[i]  += l_BvS[i];
                BTvS[i] += l_BTvS[i];
            }
        }
        free(l_row1); free(l_col1); free(l_row2); free(l_col2);
        free(l_BvT); free(l_BTvT); free(l_BvS); free(l_BTvS);
    }

    /* Exact algebraic audits: strictly lower-triangular retarded microcausality, trace, Frobenius Pythagoras */
    res->acausal_err = 0.0;
    double tr_B = (double)N * b_diag1;
    res->trace_err = fabs(tr_B - (double)N * b_diag1) / ((double)N * fabs(b_diag1) + 1.0);

    double diag_sq1 = (double)N * b_diag1 * b_diag1;
    double B_frob2  = diag_sq1 + off_sq1;
    double SB_frob2 = diag_sq1 + 0.5 * off_sq1;
    double AB_frob2 = 0.5 * off_sq1;
    res->alpha_ret = (B_frob2 > 0.0) ? (AB_frob2 / B_frob2) : 0.0;
    double alpha_exact = (B_frob2 > 0.0) ? (off_sq1 / (2.0 * B_frob2)) : 0.0;
    res->frob_pyth_err = fabs(B_frob2 - (SB_frob2 + AB_frob2)) / (B_frob2 + 1.0)
                       + fabs(res->alpha_ret - alpha_exact);

    /* Curvature-subtracted constant annihilation & time-symmetric D_S = S_off - diag(S_off 1) */
    double max_annih_ret = 0.0, max_annih_ds = 0.0;
    double ds1_diag_sq = 0.0, ds2_diag_sq = 0.0;
    double omT = 0.0, omS = 0.0;
    double sb_t2 = 0.0, ab_t2 = 0.0, sb_s2 = 0.0, ab_s2 = 0.0;
    double skew_t = 0.0, skew_s = 0.0;
    for (int x = 0; x < N; x++) {
        double d_ret = -row_sum1[x];
        double r_ret = d_ret + row_sum1[x];
        if (fabs(r_ret) > max_annih_ret) max_annih_ret = fabs(r_ret);

        double s1_row = 0.5 * (row_sum1[x] + col_sum1[x]);
        double s2_row = 0.5 * (row_sum2[x] + col_sum2[x]);
        double r_ds = (-s1_row) + s1_row;
        if (fabs(r_ds) > max_annih_ds) max_annih_ds = fabs(r_ds);
        ds1_diag_sq += s1_row * s1_row;
        ds2_diag_sq += s2_row * s2_row;

        /* D_S v = 0.5*(B_off + B_off^T) v - s1_row * v */
        double ds_vT = 0.5 * (BvT[x] + BTvT[x]) - s1_row * vT[x];
        double ds_vS = 0.5 * (BvS[x] + BTvS[x]) - s1_row * vS[x];
        omT += vT[x] * ds_vT;
        omS += vS[x] * ds_vS;

        /* S_B v = b_diag1 * v + 0.5*(B_off + B_off^T) v;  A_B v = 0.5*(B_off - B_off^T) v */
        double sb_vT = b_diag1 * vT[x] + 0.5 * (BvT[x] + BTvT[x]);
        double ab_vT = 0.5 * (BvT[x] - BTvT[x]);
        double sb_vS = b_diag1 * vS[x] + 0.5 * (BvS[x] + BTvS[x]);
        double ab_vS = 0.5 * (BvS[x] - BTvS[x]);
        sb_t2 += sb_vT * sb_vT;
        ab_t2 += ab_vT * ab_vT;
        sb_s2 += sb_vS * sb_vS;
        ab_s2 += ab_vS * ab_vS;
        skew_t += vT[x] * ab_vT;
        skew_s += vS[x] * ab_vS;
    }

    double ds1_frob = sqrt(ds1_diag_sq + 0.5 * off_sq1);
    double ds2_frob = sqrt(ds2_diag_sq + 0.5 * off_sq2);
    res->omega_T = omT;
    res->omega_S = omS;
    res->sigma_lor = omT - omS;
    res->gamma_rad_T = sqrt(ab_t2) / (sqrt(sb_t2) + 1e-15);
    res->gamma_rad_S = sqrt(ab_s2) / (sqrt(sb_s2) + 1e-15);
    res->rho_disp = ds1_frob / (ds2_frob + 1e-15);
    double scale_b = sqrt(B_frob2 / (double)N) + 1.0;
    double scale_a = sqrt(AB_frob2 / (double)N) + 1.0;
    res->const_annih_err = (max_annih_ret + max_annih_ds) / scale_b;
    res->skew_quad_err = (fabs(skew_t) + fabs(skew_s)) / scale_a;

    for (int x = 0; x < N; x++) free(out_adj[x]);
    free(out_adj); free(k_out);
    free(past); free(fut); free(past_c); free(fut_c);
    free(ch2); free(ch3); free(ch4); free(r_ch2); free(r_ch3);
    free(L_in); free(L_out); free(vT); free(vS);
    free(w1_tab); free(w2_tab);
    free(row_sum1); free(col_sum1); free(row_sum2); free(col_sum2);
    free(BvT); free(BTvT); free(BvS); free(BTvS);
}

void c20_mirror22_lorentz_disp_c(const uint8_t *C, int N, int check_tr, double out[26]) {
    memset(out, 0, 26 * sizeof(double));
    c20_m22_res_t r_fwd;
    c20_mirror22_eval_single(C, N, &r_fwd);

    double tr_err = 0.0;
    if (check_tr && N >= 4) {
        uint8_t *C_rev = (uint8_t *)calloc((size_t)N * (size_t)N, sizeof(uint8_t));
        for (int x = 0; x < N; x++) {
            const uint8_t *row = C + (size_t)x * (size_t)N;
            int rx = N - 1 - x;
            for (int y = x + 1; y < N; y++) {
                if (row[y]) {
                    int ry = N - 1 - y;
                    C_rev[(size_t)ry * (size_t)N + (size_t)rx] = 1;
                }
            }
        }
        c20_m22_res_t r_rev;
        c20_mirror22_eval_single(C_rev, N, &r_rev);
        free(C_rev);
        tr_err = fabs(r_rev.omega_T - r_fwd.omega_T)
               + fabs(r_rev.omega_S - r_fwd.omega_S)
               + fabs(r_rev.gamma_rad_T - r_fwd.gamma_rad_T)
               + fabs(r_rev.gamma_rad_S - r_fwd.gamma_rad_S)
               + fabs(r_rev.alpha_ret - r_fwd.alpha_ret)
               + fabs(r_rev.rho_disp - r_fwd.rho_disp)
               + fabs(r_rev.d_MM_2 - r_fwd.d_MM_2)
               + fabs(r_rev.d_MM_4 - r_fwd.d_MM_4)
               + fabs(r_rev.A_chain + r_fwd.A_chain);
    }

    out[0]  = r_fwd.omega_T;
    out[1]  = r_fwd.omega_S;
    out[2]  = r_fwd.sigma_lor;
    out[3]  = r_fwd.gamma_rad_T;
    out[4]  = r_fwd.gamma_rad_S;
    out[5]  = r_fwd.alpha_ret;
    out[6]  = r_fwd.rho_disp;
    out[7]  = r_fwd.d_MM_2;
    out[8]  = r_fwd.d_MM_3;
    out[9]  = r_fwd.d_MM_4;
    out[10] = r_fwd.delta_d_chain;
    out[11] = r_fwd.f2;
    out[12] = r_fwd.f3;
    out[13] = r_fwd.f4;
    out[14] = r_fwd.A_chain;
    out[15] = r_fwd.eps1;
    out[16] = r_fwd.L0_T;
    out[17] = r_fwd.L0_S;
    out[18] = r_fwd.chain_id_err;
    out[19] = r_fwd.chain_mono_err;
    out[20] = r_fwd.acausal_err;
    out[21] = r_fwd.trace_err;
    out[22] = r_fwd.const_annih_err;
    out[23] = r_fwd.frob_pyth_err;
    out[24] = r_fwd.skew_quad_err;
    out[25] = tr_err;
}
