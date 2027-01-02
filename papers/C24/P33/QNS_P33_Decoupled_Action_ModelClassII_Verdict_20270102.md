# QNS P33 Model Class II — Decoupled Dual-Channel Pure-Order Cover Action: Dev Verdict & Three-Way Pinch Obstruction

- **Date:** 2027-01-02 (UTC)
- **Author / Principal Investigator:** Nanjie Ma (`Da`, ORCID `0009-0002-4415-1209`)
- **Dynamics Family:** Non-Markovian **QNS Cover Dynamics** (`VCSRG50` pure-order family; distinct from Rideout–Sorkin Classical Sequential Growth)
- **Verdict:** **HONEST STOP-LOSS AT N = 4,096 SCREEN — DO NOT PROMOTE TO N = 8,192 OR MARIO**
- **Academic Integrity & Contamination Audit:**
  - `inv_mm_calls_during_growth === 0` (active poison enforced on every single run)
  - `gate_d0 = -999.0` vs `+999.0`: **0-bit identical** for all six prototypes (`gm = 70..75`)
  - `gm = 50` backward compatibility vs frozen `c30_p30_purecover_pd_16k_core.c`: **0-bit identical** (`sha256[:16] = 3f66dbf4e8a652e4`)
  - `ckpt-split-384` exactness: **0-bit identical** for all six prototypes (`gm = 70..75`)
  - **ZERO `v2.1` sealed seeds touched** (hard runtime assertion `seed not in V21_SEEDS` on every job; only pre-freeze disjoint dev seeds `B4D1` = `2026401` and `BUV1` = `2026901` were evaluated)
  - **Frozen `v2.1` artifacts verified 100% untouched:**
    - `c30_p30_purecover_pd_16k_core.c` SHA-256: `b55485734bc51697bf40278658c9fb406345217e31b49fcb527d17994afb6da3`
    - `prereg_v2_1_fresh_seeds_20270101.json` SHA-256: `22101cce1a4df4f24d884b46b8a0b27f2fc8c76082cd0921429bcfaf392d1e70`

```json
"scope_boundary_flags": {
  "unconditional_three_plus_one_derived": false,
  "unconditional_continuum_limit_closed": false,
  "unconditional_einstein_equations_derived": false
}
```

---

## 1. Objective & Pre-Committed Stop-Loss Gate

Following the canonical completion of Cosmogenesis Paper 25 (`C-24 V1`, bounded-closure obstruction of frozen `c30 / gm=50`), Route B (`P33`) tested whether **action-level actuator decoupling** inside pure-order QNS Cover Dynamics—detaching the microscopic Glaser–Surya Pochhammer shoulder stabilizer (`e_gs`) from the macroscopic global RG link-density controller (`gate_g` / `lam_lf`)—eliminates both the Stage-1 4D overshoot (`B4D1`) and the macro-IR 3D latch/collapse (`8k -> 16k`) without introducing any new numerical parameters, `inv_mm` calls, `gate_d0`, or hardcoded `I4_target`.

**Pre-committed hard gate:**
1. Fast `N = 4,096` cloud screen on disjoint dev seeds `B4D1` (hardest 4D arm seed) and `BUV1` (UV arm seed).
2. Advance to checkpointed `N = 8,192` acid tests (`B4D1`, `D31_4D1`, `BUV1`) **only** if a clean dual-arm `4/4 PASS` zero-drift winner (`|beff| <= 0.15`, zero latch, zero oscillation) emerges at `N = 4,096`.
3. Otherwise execute an **honest stop-loss** immediately without burning `8k` or MARIO compute.

---

## 2. Action-Level Audit of Frozen `c30` & Finite-Volume Reference Baseline

Line-by-line inspection of `eval_cand_fused_c9` (lines 3942–3989) and `grow_c5_trajectory_impl` (lines 5080–5287, 6120–6265) in frozen `c30_p30_purecover_pd_16k_core.c` established two exact structural facts:

1. **Opposite-Sign Coupling Through One Scalar `gate_g`:**
   In `c30` (`gm=50`), `gate_g` simultaneously multiplies:
   - the upper link-excess wall `lf_w * e_lf` (`lf_w = gate_g * lam_lf`), which suppresses links `db[0]`, lowers `I4`, raises `N1/N0`, and **lowers** `b_gs = 1 - 2*(N1/N0)` (stabilizing negative feedback); and
   - the one-sided Glaser–Surya Pochhammer shoulder `w_gs * gate_g * ramp_gs * e_gs` (`g_k = log((db[k]+1)/(r_k*n0_ref+1))`, `k=1,2,3`, `g_k > 0` only, `n0_ref = 0.5*(db[0] + a_hi*f0_pred*cnt)`), which suppresses `db[1..3]` relative to `n0_ref` and **raises** `b_gs` (destabilizing positive feedback).
2. **Exact Finite-Volume Minkowski Benchmark (`N = 1024..2048`, last 25% vertices):**
   - `MINK_3D` (`N=1024`): `I4 = 1.955`, `S1/S0 = 0.5770`, `S2/S0 = 0.4593`, `S3/S0 = 0.3848`
   - `MINK_4D` (`N=1024`): `I4 = 6.652`, `S1/S0 = 0.3869`, `S2/S0 = 0.2512`, `S3/S0 = 0.1777`
   - `MINK_4D` (`N=2048`): `S1/S0 = 0.4059`, `S2/S0 = 0.2705`, `S3/S0 = 0.2064` (continuum 4D Pochhammer asymptotes: `0.500, 0.375, 0.3125`)
   - `MINK_5D` (`N=1024`): `I4 = 8.186`, `S1/S0 = 0.2292`, `S2/S0 = 0.1171`, `S3/S0 = 0.0764`

---

## 3. Prototypes Evaluated (`c33_p33_decoupled_core.c`, Zero New Parameters)

All six prototypes use pure-order exponents (`al_cov = 0.5`, `al_cov^2 = 0.25`), shell-local `b_gs_sh = 1 - 2*(dN1/dN0)` over `[3n/4, n]`, and exact `CFG_PHASE21_BASE` settings:

| Mode | Name | Channel 1: Microscopic `e_gs` (`gs_gate`) | Channel 2: Macroscopic `gate_g` (`r_ir28 -> 1`) |
|---|---|---|---|
| `gm=70` | `P33-A` | Decoupled 1-sided `e_gs`, constant `gs_gate = 0.25` (`al_cov^2`) | Shell-local PD: `0.5*g_gs_uv + 0.5*g_i4` (`g_off_gs=1.0`) |
| `gm=71` | `P33-B` | Decoupled 1-sided `e_gs`, constant `gs_gate = 0.50` (`al_cov`) | Shell-local PD: `0.5*g_gs_uv + 0.5*g_i4` (`g_off_gs=1.0`) |
| `gm=72` | `P33-C` | Decoupled **2-sided symmetric** Pochhammer (`n0_ref = db[0]`, `gs_gate = 0.25`) | Pure macro-IR `0.5*g_i4` (zero `g_gs` in macro-IR) |
| `gm=73` | `P33-D` | Full un-gated intrinsic 1-sided `e_gs`, constant `gs_gate = 1.00` | Centered shell-local PD: `0.5*g_gs_ir(off=0.5) + 0.5*g_i4` |
| `gm=74` | `P33-E` | Stage-1 `g_gs_uv` -> decoupled macro-IR `gs_gate = 0.50` (`al_cov`) | Centered shell-local PD: `0.5*g_gs_ir(off=0.5) + 0.5*g_i4` |
| `gm=75` | `P33-F` | Full un-gated intrinsic 1-sided `e_gs`, constant `gs_gate = 1.00` | Pure macro-IR `0.5*g_i4` (zero `g_gs` in macro-IR) |

All six compiled cleanly with `gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror` and passed 4/4 forensic self-tests (`run_p33_selftest.py`).

---

## 4. Complete Disjoint `N = 4,096` Screening Table (`inv_mm === 0`, 0 `v2.1` Seeds)

| Seed (Arm) | Mode | `gs_gate` | `lam@1k` | `I4@2k -> I4@4k` | `d_glob` | `gtE` | `beff@4k` | `b_sh@4k` | `R_C10` (G9) | `k2` (M12, G12) | `Sub10` (5s) | `Sub11` (5s, `m11`, `n3D`) | `4/4` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `B4D1` (4D) | `gm=70` | `0.25` | `0.77` | `8.89 -> 9.69` | `4.088` | `0.723` | `+0.094` | `-0.144` | `-0.473` (F) | `1.488` (5D, F) | F (`0/5`) | F (`0/5`, `+0.83`, `0`) | **FAIL** |
| `B4D1` (4D) | `gm=71` | `0.50` | `0.77` | `9.18 -> 8.30` | `3.883` | `0.448` | `-0.126` | `-0.065` | `-0.372` (T) | `1.477` (5D, F) | T (`4/5`) | F (`0/5`, `+0.78`, `0`) | **FAIL** |
| `B4D1` (4D) | `gm=72` | `0.25` (2s) | `0.77` | `9.13 -> 9.71` | `3.704` | `0.078` | `-0.075` | `-0.328` | `-0.609` (F) | `1.419` (5D, F) | F (`0/5`) | T (`3/5`, `+0.88`, `0`) | **FAIL** |
| `BUV1` (UV) | `gm=72` | `0.25` (2s) | `1.83` | `4.31 -> 4.51` | `3.187` | `0.386` | `+0.057` | `-0.505` | `-0.374` (T) | `0.700` (4D, T) | T (`5/5`) | T (`5/5`, `+0.55`, `0`) | **PASS** |
| `B4D1` (4D) | `gm=73` | `1.00` | `0.77` | `7.34 -> 5.39` | `3.333` | `0.399` | **`-0.506`** | **`+0.063`** | `-0.242` (T) | `1.096` (4D, T) | T (`4/5`) | T (`5/5`, `+0.10`, `0`) | **PASS (transient collapse!)** |
| `B4D1` (4D) | `gm=74` | `g_gs->0.5` | `0.77` | `8.76 -> 8.34` | `3.814` | `0.321` | `-0.062` | `-0.013` | `-0.297` (T) | `1.427` (5D, F) | T (`5/5`) | F (`1/5`, `+0.95`, `0`) | **FAIL** |
| `B4D1` (4D) | `gm=75` | `1.00` | `0.77` | `7.21 -> 7.50` | `3.288` | `0.301` | `+0.020` | **`+0.160`** | `-0.278` (T) | `1.361` (4D, T) | T (`4/5`) | F (`4/5`, `+0.91`, `0`) | **FAIL** |
| `BUV1` (UV) | `gm=75` | `1.00` | `1.46` | `2.52 -> 2.63` | **`2.328`** | `0.023` | `-0.111` | **`+0.245`** | `-0.180` (T) | `0.483` (4D, F) | F (`0/5`) | F (`0/5`, `-0.58`, `5`) | **FAIL** |

---

## 5. Mechanistic Discovery: The Three-Way Structural Pinch of `VCSRG50` Cover Growth

The six orthogonal runs expose a sharp structural obstruction that **persists even after 100% decoupling `e_gs` from `gate_g`**:

1. **Leg 1 — Stage-1 `lam_lf` Bleed vs UV/4D `gs_gate` Asymmetry:**
   - On `B4D1`, `vbar < 64` persists until `N ≈ 1,600`, keeping `ramp_flr = 0` and `ramp_gs = 0` while `gate_g ≈ 1.0` bleeds `lam_lf` from `2.00` down to `0.34..0.47` by `N = 1,536`. Any decoupled shoulder weaker than `gs_gate = 1.0` (`0.25` in `gm=70/72`, `0.50` in `gm=71/74`) allows `B4D1` to explode to `I4@2k = 8.76..9.18` and fail in `MINK_5D` (`k2 = 1.42..1.49`).
   - Conversely, on `BUV1`, `gs_gate = 0.25` (`gm=72`) yields a clean `4/4 PASS` (`I4 = 4.51, Sub10 = 5/5, Sub11 = 5/5`), whereas `gs_gate = 1.00` (`gm=75`) activates too strongly at `vbar > 64` during UV thaw, choking `BUV1` into a frozen 2.3D causal set (`d_glob = 2.328, I4 = 2.63, Sub10 = 0/5, Sub11 = 0/5, n3D = 5/5`).
2. **Leg 2 — Glaser–Surya Sensor Inversion Under Strong `e_gs` (Even at Zero Coupling):**
   - Whenever `gs_gate = 1.00` is strong enough to cap `B4D1` (`gm=73, 75`), `e_gs` directly clamps `db[1]` so aggressively that `b_sh = 1 - 2*(dN1/dN0)` saturates **positive** regardless of actual dimensionality:
     - `B4D1 gm=73` (`I4 = 5.39`, collapsing at `beff = -0.506`): `b_sh = +0.063` -> pins `g_gs_ir = 0.80` -> `gate_g = 0.399` -> runaway 3D collapse despite `e_gs` being completely decoupled from `gate_g`!
     - `BUV1 gm=75` (`d_glob = 2.328`, `I4 = 2.63`, frozen in 2.3D!): **`b_sh = +0.245`** (5D sign on a 2.3D causal set!).
   - Thus `b_gs` is intrinsically blinded/inverted by `e_gs` itself, not merely by `e_gs <-> gate_g` coupling.
3. **Leg 3 — Pure-D Neutral-Line Bifurcation Without a Level Sensor:**
   - Removing `g_gs` from macro-IR (`gm=75`, pure `0.5*g_i4`) immediately eliminates both latching and drift (`B4D1`: `gtE = 0.301, beff = +0.020`), but without an uncorrupted level sensor, pure `g_i4` preserves whatever `I4` each arm inherited from Stage-1: `B4D1` freezes at `I4 = 7.50` (`Sub11 FAIL`) while `BUV1` freezes at `I4 = 2.63` (`d_glob = 2.328`, `4/4 FAIL`)—a **2.85× neutral-line split**.

---

## 6. Scientific Implication & Next-Stage Guidance

- **Stop-Loss Executed Cleanly:** Zero `N = 8,192` runs and zero MARIO hours were expended; all `v2.1` frozen artifacts and Cosmogenesis Paper 25 (`C-24 V1`) remain 100% pristine.
- **Vindication of `C-24 V1`:** Together with `P31` (shell-local sensor-actuator obstruction) and `P32` (bulk dyadic-octave asymptotic obstruction `-2/d < 0`), `P33` proves that even action-level decoupling of `e_gs` from `gate_g` hits a three-way structural pinch inside sequential `VCSRG50` (`lam_lf` + `e_gs`) growth.
- **Implication for Future Model Class III (Only if Re-Opened Later):** Closing both arms to 100% at `N >= 16k` without `inv_mm` or hardcoded targets will require moving **outside** the sequential `VCSRG50` (`lam_lf` + one-sided `e_gs`) scaffold—e.g., to a non-sequential global variational / grand-canonical causal-set action (such as a pure-order Benincasa–Dowker / Regge–Pochhammer ensemble) rather than further modifications of `c30`.

---

## 7. Artifact Manifest & SHA-256 Checksums

| File | SHA-256 |
|---|---|
| `c33_p33_decoupled_core.c` | `46e2d85e0cac39ca682a0628349341954df2c2712326ddc02fab254de7adb0cf` |
| `run_p33_selftest.py` | `fa5cecfc6a1a585517e8b05bcf32f5d130e330ffe6a180d79a9e89a98472c26c` |
| `run_p33_screen.py` | `b5cd151215522164a3d869180b0bcb4616ab440be1b8737cd4114003f9be6299` |
| `p33_4k_b4d1_70_71.json` | `96bf4c0935da1cdffda6602fa2b37ee3ee339c35d662487d560a2f3dca238e58` |
| `p33_4k_b4d1_buv1_72.json` | `18ec2f99f9e4cb4f59329ead3ea6f604f60de4c85797d671d8200a7fa6460d04` |
| `p33_4k_b4d1_73_74.json` | `86e59a820f9220c1b0b8ab59584d1969c81311159eab725daba1cadd75a48a6c` |
| `p33_4k_b4d1_buv1_75.json` | `f40cff3700b6a7ccf4df919a8c9136063872dec16683de9eb84a9dab7e12a06c` |
| Frozen `c30_p30_purecover_pd_16k_core.c` (read-only) | `b55485734bc51697bf40278658c9fb406345217e31b49fcb527d17994afb6da3` |
| Frozen `prereg_v2_1_fresh_seeds_20270101.json` (read-only) | `22101cce1a4df4f24d884b46b8a0b27f2fc8c76082cd0921429bcfaf392d1e70` |
