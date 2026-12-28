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
#define MAXN 2048
#define NW 32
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

static double inv_mm_c(double rho) {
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
    int tot_pairs = 0;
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

    int links = 0, max_in = 0, max_out = 0, n_min = 0;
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
    /* Because cand_p is a causal downset (u in P => past[u] subset P) and list[] is topologically sorted (u < v):
     *   past[u] & past[v] & P == past[u] & past[v]           (non-zero only for w <= w_idx[a])
     *   fut[u] & past[v] & P  == fut[u] & past[v]            (non-zero only for w_idx[a] <= w <= w_idx[b])
     *   fut[v] & past[u]      == 0                           (since u < v)
     *   fut[u] & fut[v] & P   == (fut[u] & P) & (fut[v] & P) (non-zero only for w >= w_idx[b]) */
    bs_t *fut_p = (bs_t *)malloc((size_t)cnt * sizeof(bs_t));
    double sum_sq = 0.0, sum_d2 = 0.0, tr2 = 0.0;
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
            fut_dyad[x][b]++;
            double new_r = local_dyad_rough(fut_dyad[x], b);
            fut_dyad[x][b]--;
            double denom = (double)(fut_cnt[x] + 2);
            d_fut += (new_r - old_r) / denom;
            cnt_f++;
        }
    }
    double e_fut = (cnt_f > 0) ? (d_fut / (double)cnt_f) : 0.0;
    return e_past + w_fut * e_fut;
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
    for (int idx = 0; idx < n_inc && n_ch < m_target; idx++) {
        int v = scored[idx].v;
        int ok = 1;
        for (int c = 0; c < n_ch; c++) {
            int w = chosen[c];
            if (bs_test(&past[v], w) || bs_test(&fut[v], w)) { ok = 0; break; }
        }
        if (ok) chosen[n_ch++] = v;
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
void grow_c5_trajectory(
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
    double *out_beta_stats /* optional length 4: [mean_e, mean_r1, mean_dr, mean_dlnc] over n>=64 */
) {
    if (N_max > MAXN) N_max = MAXN;
    rng_t rng; rng_seed(&rng, seed);

    bs_t *past = (bs_t *)calloc((size_t)N_max, sizeof(bs_t));
    bs_t *fut  = (bs_t *)calloc((size_t)N_max, sizeof(bs_t));
    int *past_cnt = (int *)calloc((size_t)N_max, sizeof(int));
    int *fut_cnt  = (int *)calloc((size_t)N_max, sizeof(int));
    int *h_node   = (int *)calloc((size_t)N_max, sizeof(int));
    int *out_link_cnt = (int *)calloc((size_t)N_max, sizeof(int));
    uint16_t (*fut_hist)[HIST_CAP] = (uint16_t (*)[HIST_CAP])calloc((size_t)N_max, sizeof(*fut_hist));
    uint16_t (*fut_dyad)[DYAD_BINS] = (uint16_t (*)[DYAD_BINS])calloc((size_t)N_max, sizeof(*fut_dyad));

    int tot_pairs = 0, tot_links = 0, n_minimal = 1, h_max = 1;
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

    for (int n = start_n; n < N_max; n++) {
        int nw = (n + 63) >> 6;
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
            if ((rg_mode == 1 || rg_mode == 8) && k_rho > 0.0 && n >= 16) {
                double rho_cur = 2.0 * (double)tot_pairs / ((double)n * (double)(n - 1));
                double err = (0.0 - rho_cur) / (rho_cur + 0.02);
                if (err < -2.0) err = -2.0;
                if (err > 2.0) err = 2.0;
                c_cur *= exp(k_rho * err);
                if (c_cur < c_lo) c_cur = c_lo;
                if (c_cur > c_hi) c_cur = c_hi;
            }
            if (out_c_trace) out_c_trace[n] = c_cur;
            continue;
        }

        double kbar = (double)tot_links / (double)n;
        if (kbar < 1.0) kbar = 1.0;
        double eps = c_cur / kbar;
        if (eps < eps_min) eps = eps_min;
        if (eps > 0.45) eps = 0.45;
        double eps2 = (rg_mode == 7 || rg_mode == 8 || rg_mode == 9) ? ((0.5 * eps < eps_min) ? eps_min : (0.5 * eps))
                                                     : ((2.0 * eps > 0.65) ? 0.65 : (2.0 * eps));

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
        } else if (mode == 10 || mode == 11 || rg_mode == 6) {
            build_thin_basis(n, eps, B1);
            build_thin_basis(n, eps2, B2);
        }

        double mean_r1[4] = {0};
        int has_mean = (n_r1_samples >= 8);
        if (has_mean) {
            for (int j = 1; j <= 3; j++) mean_r1[j] = run_r1[j] / (double)n_r1_samples;
        }

        for (int ci = 0; ci < K_cand; ci++) {
            propose_mix50(past, fut, past_cnt, fut_cnt, n, nw, eta, &rng,
                          cand_ch[ci], &cand_nch[ci], &cand_ps[ci]);
            double hom_err = (beta_hom > 0.0) ? subdiamond_hom_vol(fut, n, nw, &cand_ps[ci], tot_pairs, vol_pow, macro_w) : 0.0;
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
                }
            }
            scores[ci] = -beta_hom * hom_err - beta_r2 * curv_err;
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
        past[n] = p_pick;
        int pn_cnt = bs_popcnt(&p_pick, nw);
        past_cnt[n] = pn_cnt;

        /* Update running thinned ratios before mutating fut[] (for mode 10/11) */
        if ((mode == 10 || mode == 11 || rg_mode == 6) && pn_cnt >= 3) {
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
                bs_set(&fut[x], n);
                fut_cnt[x]++;
                if (h_node[x] > best_hp) best_hp = h_node[x];
            }
        }
        h_node[n] = best_hp + 1;
        if (h_node[n] > h_max) h_max = h_node[n];
        h_sum += h_node[n];
        h_sq_sum += (long long)h_node[n] * (long long)h_node[n];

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
        if (out_c_trace) out_c_trace[n] = c_cur;
    }

    if (out_beta_stats) {
        double inv = (acc_cnt > 0) ? (1.0 / (double)acc_cnt) : 0.0;
        out_beta_stats[0] = acc_e * inv;
        out_beta_stats[1] = acc_r1 * inv;
        out_beta_stats[2] = acc_dr * inv;
        out_beta_stats[3] = acc_dlnc * inv;
    }

    memset(out_mat, 0, (size_t)N_max * N_max);
    for (int j = 0; j < N_max; j++) {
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

    free(past); free(fut); free(past_cnt); free(fut_cnt); free(h_node); free(out_link_cnt);
    free(fut_hist); free(fut_dyad); free(cand_ps); free(cand_ch);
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
