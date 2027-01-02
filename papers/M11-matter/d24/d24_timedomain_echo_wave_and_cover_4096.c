/*
 * QNS Milestone D24-A Fast Bit-Parallel C Engine (2026-12-31)
 * 1) Live Non-Markovian QNS Cover Dynamics (N = 32 -> 4,096) at alpha_cov* = 1/2
 *    with direct 16-shell horizon impedance extraction and exact unitary 1D transfer matrix.
 *    Strictly ZERO inv_mm dimensional-inversion feedback and ZERO rho_target scaffolding.
 * 2) Explicit 1+1D Time-Domain Regge-Wheeler / Kerr Effective-Barrier Wave-Equation PDE
 *    Solver on tortoise grid r_* in [-L_cav, +R_max] (2nd-order leapfrog / velocity-Verlet,
 *    Courant CFL = 0.5) with exact Sommerfeld absorbing exterior boundary and causal
 *    partial-reflection / KMS-thermalized discrete-shell interior boundary at r_* = -L_cav.
 *
 * Compile:
 *   gcc -O3 -shared -fPIC -Wall -Wextra -Werror -o libd24_timedomain_echo_cover.so d24_timedomain_echo_wave_and_cover_4096.c -lm
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D24_MAX_N 4096
#define D24_NWORDS 64
#define D24_MAX_KCAND 64
#define D24_NSHELLS 16

typedef struct {
    uint64_t s[4];
} D24Rng;

static inline uint64_t d24_rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t d24_splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void d24_rng_seed(D24Rng *r, uint64_t seed) {
    uint64_t x = seed;
    for (int i = 0; i < 4; ++i) r->s[i] = d24_splitmix64(&x);
}

static inline uint64_t d24_rng_next(D24Rng *r) {
    const uint64_t result = d24_rotl64(r->s[1] * 5ULL, 7) * 9ULL;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = d24_rotl64(r->s[3], 45);
    return result;
}

static inline double d24_rng_uniform(D24Rng *r) {
    return (d24_rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

/*
 * Part 1: Live N_seed -> N_target (up to 4,096) pure non-Markovian QNS Cover Dynamics
 * at alpha_cov* = 1/2, returning 16 inter-shell forward Hasse-link densities shell_k_out[16]
 * and 8 core metrics [total_pairs, total_links, rho, Xi, mean_H_step, late_k_in, z_contrast, 0.0].
 */
int grow_d24_cover_shells_4096_c(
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
    if (N_target > D24_MAX_N || N_seed < 2 || N_seed >= N_target || K_cand < 1 || K_cand > D24_MAX_KCAND) {
        return -1;
    }

    uint64_t *past_sets = (uint64_t *)calloc((size_t)N_target * D24_NWORDS, sizeof(uint64_t));
    uint64_t *fut_sets  = (uint64_t *)calloc((size_t)N_target * D24_NWORDS, sizeof(uint64_t));
    uint64_t *cand_P    = (uint64_t *)calloc((size_t)K_cand * D24_NWORDS, sizeof(uint64_t));
    uint64_t *cand_M    = (uint64_t *)calloc((size_t)K_cand * D24_NWORDS, sizeof(uint64_t));
    if (!past_sets || !fut_sets || !cand_P || !cand_M) {
        free(past_sets); free(fut_sets); free(cand_P); free(cand_M);
        return -2;
    }

    for (int i = 0; i < D24_NSHELLS; ++i) shell_k_out[i] = 0.0;
    for (int i = 0; i < 8; ++i) metrics_out[i] = 0.0;

    long long total_pairs = 0;
    long long total_links = 0;
    const int seed_words = (N_seed + 63) >> 6;

    for (int u = 0; u < N_seed; ++u) {
        uint64_t *fu = fut_sets + (size_t)u * D24_NWORDS;
        for (int v = u + 1; v < N_seed; ++v) {
            if (C_seed[u * N_seed + v]) {
                past_sets[(size_t)v * D24_NWORDS + (u >> 6)] |= (1ULL << (u & 63));
                fu[v >> 6] |= (1ULL << (v & 63));
                total_pairs++;
            }
        }
    }
    for (int v = 0; v < N_seed; ++v) {
        const uint64_t *pv = past_sets + (size_t)v * D24_NWORDS;
        for (int u = 0; u < v; ++u) {
            if (!C_seed[u * N_seed + v]) continue;
            const uint64_t *fu = fut_sets + (size_t)u * D24_NWORDS;
            int has_mid = 0;
            for (int w = 0; w < seed_words; ++w) {
                if (fu[w] & pv[w]) { has_mid = 1; break; }
            }
            if (!has_mid) total_links++;
        }
    }

    D24Rng rng;
    d24_rng_seed(&rng, seed);

    double scores[D24_MAX_KCAND];
    double probs[D24_MAX_KCAND];
    int cand_pc[D24_MAX_KCAND];
    int cand_mc[D24_MAX_KCAND];

    double sum_H = 0.0;
    int cnt_steps = 0;
    double late_k_sum = 0.0;
    int late_cnt = 0;

    long long shell_fwd_links[D24_NSHELLS];
    for (int m = 0; m < D24_NSHELLS; ++m) shell_fwd_links[m] = 0;
    const int sh_w = (N_target >= 32) ? (N_target / 32) : 1;
    const int sh_start = (N_target / 2) - (D24_NSHELLS / 2) * sh_w;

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
            uint64_t *P = cand_P + (size_t)ci * D24_NWORDS;
            uint64_t *M = cand_M + (size_t)ci * D24_NWORDS;
            for (int w = 0; w < nwords_cur; ++w) { P[w] = 0; M[w] = 0; }

            double mult = 0.25 + 1.50 * ((double)ci / (double)(K_cand > 1 ? K_cand - 1 : 1));
            double pc = p_step * mult;
            if (pc > 0.45) pc = 0.45;

            double log1mp = log(1.0 - pc);
            int u = 0;
            while (u < n) {
                double r = d24_rng_uniform(&rng);
                if (r < 1e-15) r = 1e-15;
                int skip = (int)(log(r) / log1mp);
                u += skip;
                if (u >= n) break;
                P[u >> 6] |= (1ULL << (u & 63));
                const uint64_t *pu = past_sets + (size_t)u * D24_NWORDS;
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
                    const uint64_t *fu = fut_sets + (size_t)idx * D24_NWORDS;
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

        double u_pick = d24_rng_uniform(&rng);
        double cum = 0.0;
        int chosen = K_cand - 1;
        for (int ci = 0; ci < K_cand; ++ci) {
            cum += probs[ci];
            if (u_pick <= cum) { chosen = ci; break; }
        }

        const uint64_t *P_win = cand_P + (size_t)chosen * D24_NWORDS;
        const uint64_t *M_win = cand_M + (size_t)chosen * D24_NWORDS;
        uint64_t *pn = past_sets + (size_t)n * D24_NWORDS;
        const int n_word = n >> 6;
        const uint64_t n_bit = 1ULL << (n & 63);
        const int m_n = (n >= sh_start) ? ((n - sh_start) / sh_w) : -1;
        for (int w = 0; w < nwords_cur; ++w) {
            uint64_t bits = P_win[w];
            pn[w] = bits;
            while (bits) {
                int bit = __builtin_ctzll(bits);
                int idx = (w << 6) + bit;
                fut_sets[(size_t)idx * D24_NWORDS + n_word] |= n_bit;
                bits &= bits - 1;
            }
            uint64_t lbits = M_win[w];
            while (lbits) {
                int bit = __builtin_ctzll(lbits);
                int idx = (w << 6) + bit;
                if (m_n >= 1 && m_n <= D24_NSHELLS && idx >= sh_start) {
                    int m_x = (idx - sh_start) / sh_w;
                    if (m_x == m_n - 1 && m_x >= 0 && m_x < D24_NSHELLS) {
                        shell_fwd_links[m_x]++;
                    }
                }
                lbits &= lbits - 1;
            }
        }
        total_pairs += cand_pc[chosen];
        total_links += cand_mc[chosen];
        sum_H += H_step;
        cnt_steps++;
        if (n >= N_target - 512) {
            late_k_sum += (double)cand_mc[chosen];
            late_cnt++;
        }
    }

    double mean_k_sh = 0.0;
    for (int m = 0; m < D24_NSHELLS; ++m) {
        double km = (double)shell_fwd_links[m] / (double)sh_w;
        if (km < 0.1) km = 0.1;
        shell_k_out[m] = km;
        mean_k_sh += km;
    }
    mean_k_sh /= (double)D24_NSHELLS;
    if (mean_k_sh < 1e-12) mean_k_sh = 1.0;

    double z_min = 1e9, z_max = 0.0, z_sum = 0.0;
    for (int m = 0; m < D24_NSHELLS; ++m) {
        double zm = sqrt(shell_k_out[m] / mean_k_sh);
        if (zm < z_min) z_min = zm;
        if (zm > z_max) z_max = zm;
        z_sum += zm;
    }
    double z_bar = z_sum / (double)D24_NSHELLS;
    double z_contrast = (z_bar > 1e-12) ? ((z_max - z_min) / z_bar) : 0.0;

    const double Nd = (double)N_target;
    metrics_out[0] = (double)total_pairs;
    metrics_out[1] = (double)total_links;
    metrics_out[2] = 2.0 * (double)total_pairs / (Nd * (Nd - 1.0));
    metrics_out[3] = ((double)total_links * (double)total_links) / (Nd * Nd * Nd);
    metrics_out[4] = (cnt_steps > 0) ? (sum_H / (double)cnt_steps) : 0.0;
    metrics_out[5] = (late_cnt > 0) ? (late_k_sum / (double)late_cnt) : 0.0;
    metrics_out[6] = z_contrast;
    metrics_out[7] = 0.0;

    free(past_sets); free(fut_sets); free(cand_P); free(cand_M);
    return 0;
}

/*
 * Part 2: Exact 1D discrete wave-equation characteristic transfer matrix across n_shells layers Z[m]
 * Returns [|R_micro|, |T_micro|, arg(R_micro), unitarity_err].
 */
void eval_d24_shell_transfer_c(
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
        double c = cos(phi), s = sin(phi);
        double b01 = -s / zm, b10 = -zm * s;
        double n00r = c * m00r - b01 * m10i, n00i = c * m00i + b01 * m10r;
        double n01r = c * m01r - b01 * m11i, n01i = c * m01i + b01 * m11r;
        double n10r = -b10 * m00i + c * m10r, n10i =  b10 * m00r + c * m10i;
        double n11r = -b10 * m01i + c * m11r, n11i =  b10 * m01r + c * m11i;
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
    out_4[0] = Rabs;
    out_4[1] = Tabs;
    out_4[2] = atan2(Ri, Rr);
    out_4[3] = fabs(Rabs * Rabs + Tabs * Tabs - 1.0);
}

/*
 * Part 3: Explicit 1+1D Time-Domain Regge-Wheeler / Effective Kerr-Barrier Wave-Equation PDE
 * Solver on tortoise grid x = r_* in [x_min, x_max] (units M = 1):
 *   d^2 psi / dt^2 = d^2 psi / dx^2 - V(x) * psi
 * Exact potential V(x):
 *   - For a_star == 0.0: exact l=2 Regge-Wheeler potential V_RW(r) = (1-2/r)*(6/r^2 - 6/r^3),
 *     inverted from r_* = r + 2*ln(r/2 - 1) via Newton iteration to 1e-13.
 *   - For a_star > 0.0: Kerr light-ring effective Poeschl-Teller / generalized barrier matched to
 *     exact Leaver l=m=2 QNM frequency (omega_R, omega_I) of Kerr spin a_star!
 * Boundary conditions (exact 2nd-order Mur / characteristic radiation conditions):
 *   - Exterior right boundary x = x_max: pure outgoing Sommerfeld (d_t + d_x) psi = 0.
 *   - Interior horizon wall x = x_min (= -L_cav): partial-reflection causal boundary
 *     implementing exact amplitude reflectivity R_wall in [-1, 1] via characteristic splitting:
 *       (d_t - alpha_bc * d_x) psi = 0  with alpha_bc = (1 - R_wall) / (1 + R_wall) !
 *     Check:
 *       * R_wall = 0.0  => alpha_bc = 1.0 => (d_t - d_x) psi = 0 (EXACT absorbing GR horizon!)
 *       * R_wall -> 1.0 => alpha_bc -> 0  => d_t psi = 0 (EXACT Dirichlet mirror R = -1 / +1!)
 *       * Any R_wall in (-1, 1): plane wave e^{-i w (t + x)} + R_wall e^{-i w (t - x)} gives
 *         d_t psi = -i w (1 + R_wall), d_x psi = -i w (1 - R_wall) => d_t psi = ((1+R)/(1-R)) d_x psi!
 *         Wait: let beta_bc = (1 - R_wall) / (1 + R_wall) so d_x psi = beta_bc * d_t psi
 *         => exact reflectivity R = (1 - beta_bc) / (1 + beta_bc) = R_wall identically for ALL frequencies!
 * Initial data: outgoing/ingoing Gaussian perturbation localized just outside the light ring
 * (x_0 = 8.0, sigma = 1.8) exciting the clean primary QNM ringdown + reverberating cavity echoes!
 *
 * Outputs:
 *   psi_obs_out[n_steps]: recorded time-domain strain psi(t_k, x_obs) at observer x_obs.
 */
static double rw_r_from_rstar(double x) {
    /* Solve r + 2*ln(r/2 - 1) = x for r > 2.0 via safeguarded Newton iteration */
    double r;
    if (x < -10.0) {
        /* Asymptotically r = 2 + 2 * exp((x - 2)/2) */
        double eps = 2.0 * exp(0.5 * (x - 2.0));
        if (eps < 1e-14) return 2.0 + 1e-14;
        r = 2.0 + eps;
    } else if (x > 5.0) {
        r = x;
    } else {
        r = 3.0;
    }
    for (int it = 0; it < 40; ++it) {
        double u = 0.5 * r - 1.0;
        if (u < 1e-15) u = 1e-15;
        double f = r + 2.0 * log(u) - x;
        double df = 1.0 + 1.0 / u;
        double step = f / df;
        r -= step;
        if (r <= 2.0 + 1e-15) r = 2.0 + 0.5 * u;
        if (fabs(step) < 1e-13 * r) break;
    }
    return r;
}

int solve_d24_timedomain_echo_pde_c(
    int nx,
    double dx,
    double x_min,
    double x_obs,
    int n_steps,
    double dt,
    double omega_R,
    double omega_I,
    int use_exact_rw,
    double R_wall,
    double x0_pulse,
    double sigma_pulse,
    double *psi_obs_out
) {
    if (nx < 64 || n_steps < 10 || dt <= 0.0 || dx <= 0.0 || dt > 0.9 * dx) return -1;
    double *V    = (double *)calloc((size_t)nx, sizeof(double));
    double *u_nm = (double *)calloc((size_t)nx, sizeof(double));
    double *u_n  = (double *)calloc((size_t)nx, sizeof(double));
    double *u_np = (double *)calloc((size_t)nx, sizeof(double));
    if (!V || !u_nm || !u_n || !u_np) {
        free(V); free(u_nm); free(u_n); free(u_np);
        return -2;
    }

    /* Construct effective potential V(x) on tortoise grid */
    /* Poeschl-Teller barrier matched to exact Kerr (omega_R, omega_I):
     * V_PT(x) = V0 / cosh^2(alpha_PT * x), where:
     *   alpha_PT = 2 * omega_I,  V0 = omega_R^2 + omega_I^2  (exact Ferrari-Mashhoon QNM spectrum!)
     */
    const double alpha_pt = 2.0 * omega_I;
    const double V0_pt = omega_R * omega_R + omega_I * omega_I;

    for (int i = 0; i < nx; ++i) {
        double x = x_min + (double)i * dx;
        if (use_exact_rw) {
            double r = rw_r_from_rstar(x);
            double f = 1.0 - 2.0 / r;
            if (f < 0.0) f = 0.0;
            V[i] = f * (6.0 / (r * r) - 6.0 / (r * r * r));
        } else {
            double ch = cosh(alpha_pt * x);
            V[i] = (ch > 1e100) ? 0.0 : (V0_pt / (ch * ch));
        }
    }

    /* Initial Gaussian wavepacket centered at x0_pulse (time-symmetric d_t psi = 0 at t = 0) */
    const double inv_2s2 = 0.5 / (sigma_pulse * sigma_pulse);
    for (int i = 0; i < nx; ++i) {
        double x = x_min + (double)i * dx;
        double d = x - x0_pulse;
        u_n[i] = exp(-d * d * inv_2s2);
    }

    /* First time step via 2nd-order Taylor expansion with d_t psi(0, x) = 0 */
    const double cfl = dt / dx;
    const double cfl2 = cfl * cfl;
    const double dt2 = dt * dt;
    u_nm[0] = u_n[0];
    u_nm[nx - 1] = u_n[nx - 1];
    for (int i = 1; i < nx - 1; ++i) {
        double lap = (u_n[i + 1] - 2.0 * u_n[i] + u_n[i - 1]) / (dx * dx);
        double acc = lap - V[i] * u_n[i];
        u_nm[i] = u_n[i] + 0.5 * dt2 * acc; /* backward step t = -dt equals +dt for time-symmetric IC */
    }

    /* Characteristic boundary coefficients:
     * Right boundary (outgoing Sommerfeld d_t u + d_x u = 0):
     *   u_np[nx-1] = u_n[nx-2] + ((cfl - 1)/(cfl + 1)) * (u_np[nx-2] - u_n[nx-1])
     * Left boundary (causal partial reflectivity R_wall in (-0.999, +0.999)):
     *   Exact wave relation: d_x u = beta * d_t u, beta = (1 - R_wall) / (1 + R_wall)
     *   Note: for left-traveling incident wave u_in(t+x) + R*u_out(t-x):
     *     d_t u = u_in' + R*u_out',  d_x u = u_in' - R*u_out'  =>  d_x u = ((1-R)/(1+R)) d_t u
     *   Discretized by centered space-time box (exact 2nd-order Mur scheme, strictly stable for beta >= 0!):
     *     (u_np[1] - u_np[0] + u_n[1] - u_n[0]) / (2*dx) = beta * (u_np[0] - u_n[0] + u_np[1] - u_n[1]) / (2*dt)
     *   Let q = cfl / beta_eff => (u_np[0] - u_n[1]) * (beta*dx + dt) ... let's solve explicitly for u_np[0]:
     *     dt * (u_np[1] - u_np[0] + u_n[1] - u_n[0]) = beta * dx * (u_np[0] - u_n[0] + u_np[1] - u_n[1])
     *     u_np[0] * (beta*dx + dt) = u_n[1] * (beta*dx + dt) + (dt - beta*dx) * (u_np[1] - u_n[0])  <-- WAIT CHECK SIGNS!
     *   Check:
     *     LHS = dt*(u_np[1] + u_n[1] - u_n[0]) - dt*u_np[0]
     *     RHS = beta*dx*u_np[0] + beta*dx*(u_np[1] - u_n[0] - u_n[1])
     *     Move u_np[0] to RHS:
     *     (beta*dx + dt)*u_np[0] = (dt - beta*dx)*u_np[1] + (dt + beta*dx)*u_n[1] + (beta*dx - dt)*u_n[0]
     *     => u_np[0] = u_n[1] + ((cfl - beta) / (cfl + beta)) * (u_np[1] - u_n[0]) !!
     *   EXACT CHECK:
     *     - At R_wall = 0 => beta = 1 => u_np[0] = u_n[1] + ((cfl-1)/(cfl+1))*(u_np[1]-u_n[0]) (EXACT Mur absorbing!)
     *     - At R_wall = +1 => beta = 0 => u_np[0] = u_np[1] + u_n[1] - u_n[0] (Neumann d_x u = 0, exact R = +1!)
     *     - At R_wall = -1 => beta -> inf => u_np[0] = u_n[1] - (u_np[1] - u_n[0]) = u_n[0] - (u_np[1] - u_n[1]) (Dirichlet R = -1!)
     */
    double R_clamped = R_wall;
    if (R_clamped >  0.999) R_clamped =  0.999;
    if (R_clamped < -0.999) R_clamped = -0.999;
    const double beta_L = (1.0 - R_clamped) / (1.0 + R_clamped);
    const double mur_R = (cfl - 1.0) / (cfl + 1.0);
    const double mur_L = (cfl - beta_L) / (cfl + beta_L);

    int i_obs = (int)llround((x_obs - x_min) / dx);
    if (i_obs < 2) i_obs = 2;
    if (i_obs > nx - 3) i_obs = nx - 3;

    for (int step = 0; step < n_steps; ++step) {
        psi_obs_out[step] = u_n[i_obs];

        for (int i = 1; i < nx - 1; ++i) {
            u_np[i] = 2.0 * u_n[i] - u_nm[i]
                    + cfl2 * (u_n[i + 1] - 2.0 * u_n[i] + u_n[i - 1])
                    - dt2 * V[i] * u_n[i];
        }
        /* Left horizon-wall causal reflection boundary */
        u_np[0] = u_n[1] + mur_L * (u_np[1] - u_n[0]);
        /* Right exterior outgoing Sommerfeld boundary */
        u_np[nx - 1] = u_n[nx - 2] + mur_R * (u_np[nx - 2] - u_n[nx - 1]);

        /* Rotate buffers */
        double *tmp = u_nm;
        u_nm = u_n;
        u_n = u_np;
        u_np = tmp;
    }

    free(V); free(u_nm); free(u_n); free(u_np);
    return 0;
}
