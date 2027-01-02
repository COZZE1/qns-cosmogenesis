# QNS P32 Genesis Dev Sprint — Bulk Dyadic-Octave Decoupling, Exact Pochhammer Asymptotic Audit & Honest Negative Closure Verdict

- **Date (UTC):** 2027-01-02
- **Author / PI:** Nanjie Ma (`Da`, ORCID `0009-0002-4415-1209`)
- **Dynamics Family:** Non-Markovian **QNS Cover Dynamics** (pure-order, zero `inv_mm_calls`, zero `gate_d0`, distinct from Rideout–Sorkin classical sequential growth / CSG)
- **Dev Workspace:** `/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/qns_p32_genesis_dev_20270102/`
- **Core Source:** `c32_p32_genesis_core.c` (`618,602 B`, SHA-256 `4676cb21e8eb14c6...`)
- **Frozen `v2.1` Kit Integrity (100% Untouched):**
  - `prereg_v2_1_fresh_seeds_20270101.json`: SHA-256 `22101cce1a4df4f24d884b46b8a0b27f2fc8c76082cd0921429bcfaf392d1e70` (`24,611 B`)
  - `c30_p30_purecover_pd_16k_core.c`: SHA-256 `b55485734bc51697bf40278658c9fb406345217e31b49fcb527d17994afb6da3` (`614,671 B`)
  - **ZERO `v2.1` sealed seeds (`2027101..2028578`) were executed or consulted in `P31` or `P32`.**

---

## 0. Executive Verdict (Honest Negative Stop — No `v2.2` Drafted)

| Decision Gate | Status | Summary |
|---|---|---|
| **Zero-New-Parameter Pure-Order Cure Achieved?** | **NO (HONEST NEGATIVE)** | No zero-new-parameter controller variant in `P31` (`gm=56, 57, 58, 56+gs1`) or `P32` (`gm=60, 62, 63, 64`) simultaneously eliminates BOTH the macro-IR `e_gs <-> g_gs` 3D-collapse latch AND the Stage-1 4D-arm over-linking (`k2 > 1.50, MINK_5D`) failure on the hardest dev seed `B4D1` at `N = 8,192`. |
| **Mechanistic Discovery Confirmed?** | **YES (2 Sharp Proofs)** | (1) Decoupling the macro-IR level sensor from `e_gs` (`gm=63`) **completely eliminated both the 3D-collapse latch and bang-bang oscillation** on `B4D1 @ 8k` (`beff_e = -0.063`, `gtE = 0.314`, `DA = 0.9988`, `nk = 0.121 PASS`, `n3D = 0/5`, plus `5/5` `4/4 PASS` across all 5 dev seeds at `4k`). (2) However, **two rigorous obstructions** disqualify `gm=63` from a `v2.2` preregistration: (a) empirical `B4D1 @ 8k` neutral-line inheritance (`I4 = 7.339`, `k2 = 1.588 MINK_5D`, `Sub11 = MINK_5D`); (b) exact Glaser–Surya Pochhammer asymptotics prove $\log_2(S_{[8..15]}/S_{[16..31]}) \to -2/d < 0$ in **all** dimensions as $N \to \infty$ (not $1 - 4/d$). |
| **Action Taken** | **STOP CLEANLY** | Frozen `v2.1` (`gm=50`) remains untouched; **NO `v2.2` preregistration kit is drafted**; no ad-hoc magic targets (`I4_target`) or threshold relaxations are introduced; dev compute halted immediately. |

### Mandatory Scope Boundary Flags
```json
{
  "unconditional_three_plus_one_derived": false,
  "unconditional_continuum_limit_closed": false,
  "unconditional_einstein_equations_derived": false
}
```

---

## 1. Purity, Compatibility & Zero-Leakage Audit

Every build of `c32_p32_genesis_core.c` (`libc32_p32_genesis_core.so`) passed all four mandatory forensic gates before any dev run:
1. **0-Bit Legacy Equivalence (`gm=50`):** `m30 == m32` bit-exact against frozen `c30_p30_purecover_pd_16k_core.c` at `N = 512` (`seed = 3100101`).
2. **Triple-Poison Pure-Order Enforcement (`inv_mm === 0`):** Every `N = 4,096` and `N = 8,192` chunk ran with `c18_reset_inv_mm_audit(1)` and asserted `c18_get_inv_mm_calls() === 0`.
3. **Dimension-Blind `gate_d0` Invariance:** `gate_d0 = -999.0` vs `+999.0` verified 0-bit identical for `gm = 60, 62, 63, 64`.
4. **0-Bit Checkpointed Split-Resume Exactness:** Continuous `N = 512` growth verified 0-bit identical to `stop_n = 384 -> resume -> 512` (including checkpoint bit-flag `4` saving `cc2_b5_hist` and `cc2_b6_hist`):
   - `gm=63`: `sha16 = 745d6f9ca73ab9db` (PASS)
   - `gm=64`: `sha16 = 24cc575fe77ab069` (PASS)
5. **Strict Seed Disjointness:** `run_p32_screen.py` programmatically asserts `seed not in V21_SEEDS` on every job. Only pre-freeze dev seeds (`B4D1=2026401`, `F4D1=2026101`, `BUV1=2026901`) and brand-new dev seeds (`D31_4D1=3100101`, `D32_4D2=3100102`, `D31_UV1=3100201`) were used.

---

## 2. Genesis Hypotheses Tested in `P32`

Building directly on the `P31` experimental proof of the **`e_gs <-> g_gs` Sensor–Actuator Cross-Coupling Obstruction** (`QNS_P31_ShellLocal_Dev_Autopsy_And_SensorActuator_Obstruction_20270102.md`), `P32` tested four physically distinct, zero-new-parameter mechanisms:

- **`gm=60` (Stage-1 Floor Timing Fix):** Lower `v0_flr` from `64.0` to `24.0` (matching the existing `vbar_u >= 24.0` activation threshold on line 5965) to prevent early `lam_lf` sag on sparse 4D seeds (`B4D1`).
- **`gm=62` (Stage-1 Floor + Macro-IR `e_gs` Fade):** Keep `e_gs` active in UV/mesoscale (`r_ir28 = 0`) and smoothly fade `e_gs` via `1 - r_ir28` in macro-IR, with shell-local `b_gs_shell`.
- **`gm=63` (Macro-IR `e_gs`-Orthogonal Bulk Dyadic-Octave Sensor):** Keep UV/meso (`r_ir28 = 0`) and `e_gs` 100% identical to `gm=50`, replacing macro-IR `g_gs_sym` via `r_ir28` with `g_dyad = smoothstep01(0.5 + b_dyad / gate_w)` where $b_{\text{dyad}} = \log_2(\Delta S_{[8..15]} / \Delta S_{[16..31]})$ on the `[3N/4, N]` shell (100% untouched by `e_gs`, which acts only on $k = 1..3$).
- **`gm=64` (Joint `gm=63` + Stage-1 `v0_flr = 24.0`):** Combine bulk dyadic macro-IR control with early Stage-1 floor stabilization.

---

## 3. Complete `N = 4,096` Disjoint Dev-Seed Results

### 3.1 Mode Ablation on Hardest Dev Seed `B4D1` (`seed = 2026401`, `N = 4,096`)

| Mode | Description | `lam1k` | `I4@2k` | `I4@4k` | `d_glob` | `gtM` | `gtE` | `beff_e` | `b_sh` | `b_dyad` | `R_C10 (G9)` | `k2 (M12, G12)` | `S10 (5s)` | `S11 (5s, n3D)` | `4/4` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---|
| `gm=60` | `gm=50` + `v0_flr=24` | `0.73` | `6.17` | `5.59` | `4.071` | `0.723` | `0.507` | `-0.125` | `-0.014` | — | `-0.170 (T)` | `0.968 (4D, T)` | `F (1/5)` | `F (1/5, 3D)` | **FAIL** |
| `gm=62` | `v0_flr=24` + `e_gs` fade | `0.72` | `8.65` | `9.51` | `4.061` | `0.664` | `0.500` | `+0.401` | `-0.462` | — | `-0.491 (T)` | `1.538 (5D, F)` | `F (0/5)` | `F (2/5, 0)` | **FAIL** |
| `gm=64` | `gm=63` + `v0_flr=24` | `0.73` | `6.17` | `6.10` | `3.885` | `0.633` | `0.493` | `-0.071` | `-0.055` | `+0.067` | `-0.141 (T)` | `1.007 (4D, T)` | `F (0/5)` | `T (3/5, 0)` | **FAIL** |
| **`gm=63`** | **Pure bulk `b_dyad` (`v0_flr=64`)** | `0.48` | `7.87` | `7.41` | `3.733` | `0.584` | `0.409` | `-0.149` | `-0.074` | `+0.068` | `-0.333 (T)` | `1.242 (4D, T)` | **`T (5/5)`** | **`T (3/5, 0)`** | **PASS** |

Key takeaways at `N = 4,096`:
1. **`gm=62` proves `e_gs` MUST stay ON in macro-IR:** Fading `e_gs` caused immediate runaway (`I4 = 9.51`, `b_sh = -0.462`, `S10 = 0/5`).
2. **`gm=60` and `gm=64` prove brute-forcing `v0_flr = 24.0` destroys `Sub_G10`:** While early activation cured `I4@2k` (`7.87 -> 6.17`) and centered `k2` (`1.007`), it left the poset over-sparse (`d_glob = 3.885..4.071`), breaking interior sub-diamond regularity (`S10 = 0/5..1/5`).

### 3.2 Full 5-Seed Dual-Arm `N = 4,096` Sweep for `gm=63` (`5/5` `4/4 PASS`)

| Seed | Arm | `I4@2k -> @4k` | `d_glob` | `gtE` | `beff_e` | `b_sh` | `b_dyad` | `R_C10 (G9)` | `k2 (M12, G12)` | `S10 (5s)` | `S11 (5s, m11, mSSA, n3D)` | `4/4` |
|---|---|---:|---:|---:|---:|---:|---:|---|---|---:|---|---|
| `B4D1` | 4D | `7.87 -> 7.41` | `3.733` | `0.409` | `-0.149` | `-0.074` | `+0.0682` | `-0.333 (T)` | `1.242 (4D, T)` | `5/5` | `T (3/5, +0.50, 2, 0)` | **PASS** |
| `D31_4D1` | 4D | `7.28 -> 6.84` | `3.832` | `0.224` | `-0.124` | `-0.106` | `-0.0148` | `-0.298 (T)` | `1.229 (4D, T)` | `4/5` | `T (5/5, +0.90, 0, 0)` | **PASS** |
| `D32_4D2` | 4D | `5.50 -> 5.32` | `3.640` | `0.277` | `-0.032` | `-0.136` | `-0.0650` | `-0.261 (T)` | `0.979 (4D, T)` | `5/5` | `T (4/5, +0.35, 1, 0)` | **PASS** |
| `BUV1` | UV | `3.96 -> 3.93` | `3.212` | `0.328` | `-0.001` | `-0.321` | `-0.0732` | `-0.284 (T)` | `0.733 (4D, T)` | `5/5` | `T (4/5, +0.52, 0, 1)` | **PASS** |
| `D31_UV1` | UV | `5.29 -> 5.38` | `3.273` | `0.267` | `-0.017` | `-0.284` | `-0.0827` | `-0.291 (T)` | `0.805 (4D, T)` | `4/5` | `T (4/5, +0.58, 0, 1)` | **PASS** |

- Aggregate `4k` score for `gm=63`: **`5/5` `4/4 PASS`**, `Sub10 = 23/25 (92%)`, `Sub11 = 20/25 (80%)`, and brand-new opposite-arm seeds `D32_4D2` (`I4=5.32, R=-0.261, gtE=0.277`) and `D31_UV1` (`I4=5.38, R=-0.291, gtE=0.267`) landed on the same equilibrium.

---

## 4. The `N = 8,192` Acid Test on `B4D1` (Head-to-Head Across All Controllers)

Checkpointed execution (`4096,6144` -> `7168` -> `8192`, `inv_mm === 0` on every chunk, `mat_sha256 = 4e18c6209ba8ec38...`, saved in `p32_8k_B4D1_gm63.json`):

### 4.1 `B4D1 gm=63` Trajectory (`N = 1,024` to `8,192`)

| `N` | `lam_lf` | `gate` | `lfeff` | `beff` | `g_i4` (exact) | `g_dyad` (inverted) | Dynamical State |
|---:|---:|---:|---:|---:|---:|---:|---|
| `4,096` | `1.0694` | `0.4087` | `0.4371` | `-0.1486` | `0.000` | `0.817` | Pulling high `I4 = 7.41` gently down |
| `5,120` | `1.0674` | `0.4431` | `0.4730` | `-0.0152` | `0.424` | `0.462` | Latch releasing smoothly |
| `6,144` | `1.1047` | `0.3363` | `0.3715` | `-0.0068` | `0.466` | `0.207` | Zero-drift fixed line reached |
| `7,168` | `1.3190` | `0.3671` | `0.4842` | `+0.0021` | `0.510` | `0.224` | Zero-drift, zero oscillation |
| `8,192` | `1.3162` | `0.3135` | `0.4126` | `-0.0634` | `0.202` | `0.425` | Stable (`DA=0.9988, DB=3.0, nk=0.121`), **but `I4` frozen at `7.339`** |

### 4.2 Head-to-Head Comparison on `B4D1` at `N = 8,192`

| Controller | `I4` | `k_in` | `d_glob` | `gtE` | `beff_e` | `R_C10` | `k2 (M12)` | `S10 (5s)` | `S11 (5s, n3D)` | `nk_L1` | `4/4` | Failure Diagnosis |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|---:|---|---|
| `gm=50` (frozen, cum `b_gs`) | `4.353` | `55.67` | `3.336` | `0.389` | **`-0.883`** | `-0.319` | `1.323 (4D, T)` | `5/5` | `F (3/5)` | `0.080 (T)` | **FAIL** | `e_gs <-> g_gs` latch dragged `I4` down to `4.35`, then kept plunging (`beff=-0.883`) toward 16k 3D collapse. |
| `gm=56` (`P31`, shell `b_gs`, `gs0`) | `5.631` | `57.04` | `3.589` | `0.451` | **`-0.731`** | `-0.281` | `1.511 (5D, F)` | `4/5` | `T (5/5, 0)` | `0.122 (T)` | **FAIL** | Still latched in `e_gs <-> g_gs` (`gtE=0.451`, `beff=-0.731`) AND failed `k2 = 1.511 (MINK_5D)`. |
| `gm=56 + gs1` (`gs_gate = g_i4`) | `7.027` | `68.67` | `3.408` | `0.084` | `-0.303` | `-0.482` | `1.622 (5D, F)` | `1/5` | `F (1/5, 0)` | `0.148 (T)` | **FAIL** | Broke 3D latch, but toggling `e_gs` caused bang-bang oscillation (`gt: 0.61->0.05->0.48->0.08`). |
| **`gm=63` (`P32`, bulk `b_dyad`)** | **`7.339`** | `69.02` | `3.448` | **`0.314`** | **`-0.063`** | `-0.442` | **`1.588 (5D, F)`** | `3/5` | **`F (3/5, 5D, n3D=0)`** | **`0.121 (T)`** | **FAIL** | **100% broke latch & oscillation (`DA=0.9988, DB=3.0, n3D=0`),** but froze Stage-1 `I4` overshoot at `7.339` (`k2=1.588, near11=MINK_5D`). |

---

## 5. Exact Mathematical Proof Disqualifying `b_dyad` as an Asymptotic 4D Invariant

Crucial continuum verification on sprinkled `MINK_3D`, `MINK_4D`, `MINK_5D` causal diamonds across `N = 1024, 2048, 4096` (`[3N/4, N)` shell):

| Model | `N` | `S1/S0` | `S47/S0` | `S815/S0` | `S1631/S0` | `b_gs = 1-2(S1/S0)` | `b_dyad = log2(S815/S1631)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `MINK_3D` | `1,024` | `0.577` | `1.120` | `1.447` | `1.735` | `-0.1534` | `-0.2623` |
| `MINK_3D` | `2,048` | `0.605` | `1.250` | `1.725` | `2.255` | `-0.2102` | `-0.3863` |
| `MINK_3D` | `4,096` | `0.625` | `1.325` | `1.865` | `2.568` | `-0.2506` | `-0.4619` |
| `MINK_4D` | `1,024` | `0.377` | `0.413` | `0.379` | `0.296` | `+0.2451` | `+0.3565` |
| `MINK_4D` | `2,048` | `0.413` | `0.542` | `0.584` | `0.559` | `+0.1739` | `+0.0636` |
| `MINK_4D` | `4,096` | `0.429` | `0.629` | `0.723` | `0.772` | `+0.1428` | `-0.0956` |
| `MINK_5D` | `1,024` | `0.224` | `0.139` | `0.094` | `0.050` | `+0.5525` | `+0.9091` |
| `MINK_5D` | `2,048` | `0.265` | `0.206` | `0.166` | `0.111` | `+0.4707` | `+0.5742` |
| `MINK_5D` | `4,096` | `0.285` | `0.275` | `0.243` | `0.198` | `+0.4304` | `+0.2993` |

### Exact Glaser–Surya Pochhammer Limit ($N \to \infty$)
In $d$-dimensional Minkowski spacetime, the Glaser–Surya interval abundance satisfies
$$\frac{\langle N_k \rangle}{\langle N_0 \rangle} \xrightarrow{N\to\infty} \frac{\Gamma(k + 2/d)}{\Gamma(k+1)\,\Gamma(2/d)} \sim \frac{k^{2/d - 1}}{\Gamma(2/d)} \implies S_{[K, 2K)} \propto K^{2/d}.$$
Therefore, for fixed dyadic octaves $K = 8$ vs $2K = 16$:
$$\lim_{N\to\infty} \log_2\!\left(\frac{S_{[8..15]}}{S_{[16..31]}}\right) = -\frac{2}{d} < 0 \quad\forall\, d \ge 2 \quad\bigl(-0.667\text{ in 3D},\; -0.500\text{ in 4D},\; -0.400\text{ in 5D}\bigr).$$
- **Consequence:** The near-zero crossing of `b_dyad` in 4D at `N = 2,048..4,096` is a **finite-$N$ causal-diamond cutoff effect**, NOT a true $N\to\infty$ 4D zero! At asymptotically large $N$, `b_dyad` becomes strictly negative even in 5D (`-0.400`), shutting off `g_dyad -> 0` even on a 5D poset.
- Likewise, higher-$k$ Pochhammer sums (`S_[4..7]/S_0`) converge to `0.9546` in 4D as $N\to\infty$, which is still 34% above the finite-$N=4,096$ `MINK_4D` value (`0.629`) and above `BUV1` (`0.763`), so anchoring to the exact infinite-$N$ Pochhammer constant would misclassify `BUV1` as 5D and collapse the UV arm to 3D.

---

## 6. Stage-1 Genesis Anatomy Across All 6 Dev Seeds (`gm=50`, `N = 512..2048`)

| Seed | Arm | `@512 [I4, vbar, lam, gt]` | `@1024 [I4, vbar, lam, gt]` | `@1536 [I4, vbar, lam, gt]` | `@2048 [I4, vbar, lam, gt]` | Fate at `8k` (`gm=50`) |
|---|---|---|---|---|---|---|
| `B4D1` | 4D | `6.33, v=18, l=2.76, g=1.00` | `6.37, v=39, l=0.48, g=0.70` | **`8.11, v=68, l=0.59, g=0.86`** | **`7.64, v=111, l=0.70, g=0.84`** | FAIL (`beff=-0.883`, `S11=3/5`) |
| `D31_4D1` | 4D | `4.74, v=26, l=1.84, g=1.00` | `5.39, v=42, l=0.76, g=0.16` | `6.89, v=81, l=0.78, g=0.34` | **`7.35, v=98, l=0.85, g=0.66`** | High-`I4` Stage-1 branch |
| `F4D1` | 4D | `5.19, v=25, l=0.76, g=1.00` | `6.13, v=55, l=0.18, g=0.96` | `6.58, v=94, l=0.83, g=0.99` | `5.60, v=142, l=0.92, g=0.75` | **PASS `4/4`** (`I4=4.79, S11=5/5`) |
| `D32_4D2` | 4D | `3.97, v=25, l=0.99, g=1.00` | `4.81, v=52, l=0.41, g=0.71` | `5.62, v=93, l=0.71, g=0.94` | `4.90, v=140, l=0.95, g=0.74` | Healthy `vbar`/`I4` branch |
| `BUV1` | UV | `2.14, v=43, l=2.16, g=0.02` | `3.26, v=77, l=1.34, g=0.27` | `3.80, v=119, l=0.95, g=0.43` | `3.89, v=174, l=1.23, g=0.38` | **PASS `4/4`** (`I4=3.69, beff=-0.005`) |
| `D31_UV1` | UV | `2.57, v=38, l=1.99, g=0.37` | `3.88, v=76, l=1.46, g=0.19` | `5.19, v=117, l=1.05, g=0.34` | `5.36, v=171, l=1.03, g=0.43` | Healthy `vbar`/`I4` branch |

### The Complete Two-Sided Architectural Obstruction
Within the single-scalar-gate (`lam_lf * gate_g`) pure-order QNS Cover Dynamics architecture (`c30`/`c32`):
1. **The only $N\to\infty$-exact, dimension-blind, zero-parameter, `e_gs`-unpoisoned 4D observable is the differential RG beta function $\beta_{I_4} = d\ln I_4 / d\ln N = 1 - 4/d$ (`g_i4`).** Because $\beta_{I_4}$ is a pure derivative, it stabilizes the neutral line $I_4 = \text{const}$ (confirmed by `V2_16K_UV1`'s zero-drift `4/4 PASS` at `N = 16,384` when `g_gs === 0` AND by `B4D1 gm=63`'s zero-drift stability at `N = 6k..8k`), but **cannot contract** a Stage-1 sparse-4D overshoot (`vbar@1024 ≈ 39..42`, `I4@2k ≈ 7.3..8.1`) down to `I4 ≈ 4.5` without a level-restoring term.
2. **Any local $k$-ratio level sensor in the same single-gate loop hits a sharp obstruction:**
   - At $k = 1..3$ (`b_gs` in `gm=50`, `gm=56`): directly cross-coupled with `e_gs`, creating the bistable 16k 3D-collapse latch (or bang-bang oscillation if `e_gs` is gated by `g_i4`, or `I4 = 9.51` explosion if `e_gs` is faded).
   - At $k \ge 4$ (`b_dyad` in `gm=63`, `S_[4..7]/S_0`): either asymptotically negative in all dimensions ($\log_2(S_{[8..15]}/S_{[16..31]}) \to -2/d < 0$) or plagued by large $O(35\%)$ finite-$N$ lag below the infinite-$N$ Pochhammer constant.
   - Brute-forcing Stage-1 `v0_flr = 24` (`gm=60, gm=64`) prevents the `I4` overshoot at the cost of over-sparsifying the interior (`d_glob = 3.89..4.07`), breaking `Sub_G10` (`0/5..1/5`).

---

## 7. Honest Closure & Next-Step Boundary

1. **Frozen `v2.1` (`gm=50`) Stands Unchanged:** The sealed `v2.1` verdict (`15/18 PASS, 3/18 FAIL`, `v2_1_statistical_closure_pass = false`, with `V2_16K_UV1` `4/4 PASS` zero-drift 4D closure and `V2_16K_4D1` genuine 3D collapse) remains the official, unwatered empirical record.
2. **No `v2.2` Preregistration Drafted:** Because no zero-new-parameter pure-order cure passed the `B4D1 @ 8k` acid test AND continuum asymptotic validity, we **explicitly decline** to draft `v2.2` or request further MARIO compute.
3. **Scientifically Honest Positioning Going Forward:**
   - **Option A (Publish Honest Bounded Closure & Obstruction Theorem as-is):** Report `v2.1` (`gm=50`, `inv_mm === 0`) + `P31`/`P32` as a sharp, reproducible scientific result: pure-order QNS Cover Dynamics achieves zero-drift 4D emergence from 2D UV seeds out to `N = 16,384` (`V2_16K_UV1` `4/4 PASS`, `nk = 0.141`, `Sub11 = 5/5 +0.331`), while rigorously establishing the **Sensor–Actuator Cross-Coupling (`e_gs <-> g_gs`) and Neutral-Line Stage-1 Obstruction** on ~25% of sparse 4D-arm trajectories.
   - **Option B (Future Architectural Redesign — Only If Explicitly Authorized Later):** Moving beyond single-scalar-gate patching would require a genuinely new physical action term that decouples the local causal-interval shoulder from the global link-density controller (which would constitute a new theoretical model class, not a parameter patch, and would require fresh preregistration from scratch).
