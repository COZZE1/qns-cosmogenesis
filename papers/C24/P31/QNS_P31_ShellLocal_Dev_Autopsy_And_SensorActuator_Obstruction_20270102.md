# QNS `P31` Shell-Local PD Development Audit — Honest Negative Verdict & Exact Discovery of the `e_gs <-> g_gs` Sensor–Actuator Obstruction

- **Date:** 2027-01-02
- **Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`)
- **Workspace:** `qns_p31_shell_dev_20270102/`
- **Prototype Source:** `c31_p31_shell_core.c` (`615,429 B`, SHA-256 `c447e59660ed38b5`) — strictly derived from frozen `c30_p30_purecover_pd_16k_core.c` (`b5548573…6da3`), with **`gm = 50` 0-bit identical** and all new modes (`gm = 56, 57, 58`) verified **`inv_mm === 0`**, `gate_d0 = ±999` invariant, and `ckpt-split-384` 0-bit identical.
- **Anti-Leakage Compliance:** **`0` `v2.1` sealed seeds touched** (all runs strictly used pre-freeze dev seeds `B4D1`, `BUV1` and brand-new disjoint dev seeds `D31_4D1 = 3100101`, `D31_UV1 = 3100201`). Frozen `c30` and `v2.1` manifest untouched.
- **Decision:** **DO NOT PROMOTE `P31` (`gm = 56/57/58` or `gm = 56 + gs_gmode = 1`); DO NOT DRAFT `v2.2`; `gm = 50` remains frozen controller of record.**

---

## 1. Executive Summary

1. **Honest Outcome:** None of the four zero-new-parameter `P31` candidates cleanly solved the hard `N = 8,192` 4D dev test (`B4D1`). Although pure shell-local PD (`gm = 56`) passed **`4/4` (`100%`)** of all four dev seeds at `N = 4,096` (`Sub10 = 18/20`, `Sub11 = 18/20`), scaling `B4D1` to `N = 8,192` exposed a **deeper fundamental control obstruction** that explains both `gm = 50`'s `16k` 3D collapse and `gm = 56`'s failure.
2. **Exact Structural Obstruction Discovered (`e_gs <-> g_gs` Sensor–Actuator Cross-Coupling):**
   - Inside `eval_cand_fused_c9` (`c30` lines 3958–3978), the Glaser–Surya shoulder stabilizer `e_gs = 0.65 * gs_gate * (log(db[1] / (0.5 * n0_ref)))_+^2` **directly acts on `N1 / N0`**, the exact same observable measured by the `g_gs` level sensor (`b_gs = 1 - 2 * N1/N0`)!
   - **Coupled (`gs_gate = gate_g`, `gs_gmode = 0`, used by `gm = 50` and `gm = 56`):** Creates a **self-locking bistable hysteresis latch**. Even with a 100% shell-local `[3n/4, n]` sensor (`gm = 56`), `B4D1` at `N = 8,192` kept `gtE = 0.451` (`g_gs_shell = 0.903`) while `beff` plunged to **`-0.731`** (`k2 = 1.511 MINK_5D, FAIL`), proving `e_gs` actively pinned `ΔN1 / ΔN0 ≈ 0.52` on the new shell!
   - **Decoupled (`gs_gate = g_i4`, existing parameter `vcsrg_gs_gmode = 1`, zero new C code):** **Immediately shattered the 3D-collapse latch** on `B4D1` — at `N = 6,144`, `gtE` dropped from `0.464 -> 0.047`, and by `N = 7,168`, `beff` bounced from **`-0.351 -> +0.017`** (reversing a 3D dive for the first time!). **However**, switching `e_gs` `ON <-> OFF` via `g_i4` induced a **relaxation oscillation** (`gate: 0.61 -> 0.05 -> 0.48 -> 0.08`) that dropped `lfeff` to `0.057` while `I4` was still `~7.0`, leaving `B4D1` stuck on the 5D side at `N = 8,192` (`I4 = 7.03`, `R = -0.482`, `k2 = 1.622`, `S10 = 1/5`, `S11 = 1/5`).

---

## 2. Complete Disjoint Dev-Seed Results (`inv_mm === 0` Verified on 100% of Runs)

### 2.1 `N = 4,096` Screening Table (`0` `v2.1` Sealed Seeds)

| Dev Seed | Arm | Mode (`gs`) | `I4@2k -> 4k` | `f0` | `d_glob` | `gtM` | `beff_e` | `b_sh` | `G9 (R)` | `G12 (k2)` | `S10 (5s)` | `S11 (5s, m, mSSA/n3D)` | `4/4` |
|---|---|---|---|---:|---:|---:|---:|---:|---|---|---|---|---|
| `B4D1` | `4D` | `gm=50 (gs0)` | `7.64 -> 6.43` | `0.1614` | `3.776` | `0.426` | `-0.226` | `-0.058*` | `T (-0.278)` | `T (1.239)` | `T` | `T` (crashed at 8k) | PASS@4k |
| `B4D1` | `4D` | `gm=56 (gs0)` | `8.73 -> 7.82` | `0.2039` | `4.102` | `0.752` | `-0.083` | `+0.054` | `T (-0.326)` | `T (1.367)` | `T (5/5)` | `T (4/5, +1.07, 1/0)` | **PASS** |
| `B4D1` | `4D` | `gm=57 (gs0)` | `8.73 -> 8.02` | `0.1964` | `3.982` | `0.663` | `-0.030` | `+0.069` | `T (-0.286)` | `T (1.368)` | `T (5/5)` | `T (4/5, +0.99, 1/0)` | **PASS** |
| `B4D1` | `4D` | `gm=58 (gs0)` | `11.11 -> 11.26` | `0.2130` | `3.770` | `0.557` | `-0.063` | `+0.049` | `F (-0.457)` | `F (1.759)` | `F (2/5)` | `F (1/5, +0.46, 4/0)` | FAIL |
| `B4D1` | `4D` | `gm=56 (gs1)` | `7.74 -> 7.42` | `0.1740` | `3.787` | `0.585` | `-0.127` | `-0.082` | `T (-0.332)` | `T (1.413)` | `T (4/5)` | `T (4/5, +1.04, 1/0)` | **PASS** |
| `B4D1` | `4D` | `gm=50 (gs1)` | `7.54 -> 7.97` | `0.1839` | `3.833` | `0.544` | `+0.033` | `-0.230` | `T (-0.389)` | `T (1.364)` | `F (2/5)` | `T (3/5, +0.83, 2/0)` | FAIL |
| `D31_4D1` | `4D` | `gm=50 (gs0)` | `7.35 -> 6.57` | `0.1648` | `3.802` | `0.558` | `-0.088` | `-0.054` | `T (-0.268)` | `T (1.183)` | `F (1/5)` | `T (3/5, +0.46, 2/0)` | FAIL |
| `D31_4D1` | `4D` | `gm=56 (gs0)` | `6.23 -> 5.79` | `0.1458` | `3.660` | `0.487` | `+0.059` | `-0.153` | `T (-0.284)` | `T (1.113)` | **`T (5/5)`** | **`T (5/5, +0.74, 0/0)`** | **PASS** |
| `D31_4D1` | `4D` | `gm=57 (gs0)` | `6.60 -> 6.51` | `0.1593` | `3.730` | `0.507` | `-0.040` | `-0.018` | `T (-0.257)` | `T (1.298)` | `F (1/5)` | `F (4/5, +0.93, 1/0)` | FAIL |
| `BUV1` | `UV` | `gm=56 (gs0)` | `3.63 -> 3.73` | `0.0970` | `3.204` | `0.329` | `+0.038` | `-0.265` | `T (-0.227)` | `T (0.729)` | `T (4/5)` | `T (5/5, +0.25, 0/0)` | **PASS** |
| `D31_UV1` | `UV` | `gm=56 (gs0)` | `4.45 -> 4.59` | `0.1115` | `3.291` | `0.355` | `+0.003` | `-0.257` | `T (-0.329)` | `T (0.822)` | `T (4/5)` | `T (4/5, +0.41, 0/1)` | **PASS** |

*(Note: `B4D1 gm=50 (gs0)` row from prior pre-freeze `p30_screen_gm50_B4D1_BUV1_N4096.json`; `*` denotes cumulative `b_gs`.)*

### 2.2 `N = 8,192` Hard-Seed Acid Test (`B4D1`, `inv_mm === 0`, Checkpointed 0-Bit Exact)

| `B4D1` @ `N = 8,192` | `I4` | `f0` | `k_in` | `d_glob` | `gtM / gtE` | `beff_e` | `G9 (R)` | `G12 (k2)` | `S10 (5s)` | `S11 (5s, m, mSSA)` | `nk_L1` | `4/4` |
|---|---:|---:|---:|---:|---|---:|---|---|---|---|---|---|
| `gm=50` (frozen, `gs0`) | `4.353` | `0.0782` | `55.67` | `3.336` | `0.450 / 0.389` | **`-0.883`** (3D dive) | `T (-0.319)` | `T (1.323, 4D)` | `T (5/5)` | `F (3/5, +0.62, 2)` | `0.080 (T)` | FAIL |
| `gm=56` (shell, `gs0`) | `5.631` | `0.0987` | `57.04` | `3.589` | `0.503 / 0.451` | **`-0.731`** (latched) | `T (-0.281)` | `F (1.511, 5D)` | `T (4/5)` | **`T (5/5, +0.45, 0)`** | `0.122 (T)` | FAIL |
| `gm=56` (shell, `gs1`) | `7.027` | `0.1023` | `68.67` | `3.408` | `0.374 / 0.084` | `-0.303` (oscillating) | `F (-0.482)` | `F (1.622, 5D)` | `F (1/5)` | `T (1/5, +1.00, 4)` | `0.148 (T)` | FAIL |

### 2.3 Smoking-Gun Trajectory Proof on `B4D1` (`N = 4,096 -> 8,192`)

- **`gm = 56 (gs0)` — Locked High-`gate` Latch:**
  `4k: gt=0.563, b=-0.083` -> `6k: gt=0.464, b=-0.334` -> `7k: gt=0.480, b=-0.494` -> `8k: gt=0.451, b=-0.731` (even on the `[6144, 8192]` shell, `e_gs` pinned `ΔN1/ΔN0 ≈ 0.52` so `gt` never unlatched!).
- **`gm = 56 (gs1)` — Latch Broken, Bang-Bang `e_gs` Oscillation:**
  `4k: gt=0.421, b=-0.127` -> `5k: gt=0.610, b=+0.051` (`e_gs` ON) -> `6k: gt=0.047, b=-0.351` (`e_gs` OFF!) -> `7k: gt=0.476, b=+0.017` (`e_gs` ON, bounced back!) -> `8k: gt=0.084, b=-0.303` (`e_gs` OFF!).

---

## 3. Architectural Implications & Honest Next Options

Because `b_gs = 1 - 2(N1/N0)` and the `e_gs` actuator (`w_gs = 0.65`, line 3968) directly fight over the exact same observable `N1/N0`, **no minor algebraic variation of the `g_gs + g_i4` PD formula can produce a globally unique, non-oscillatory 4D attractor while `e_gs` remains active in macro-IR.**

Any future architectural fix (`P32`, only if authorized by Da) must cleanly resolve this sensor–actuator conflict via one of two orthogonal mechanisms:
1. **Orthogonal Macro-IR Architecture (Remove `e_gs <-> g_gs` Conflict):** Either (a) smoothly turn `e_gs` OFF in macro-IR (`(1 - r_ir28) * e_gs`, since `e_gs` was only designed as a mesoscale 2D/3D shoulder stabilizer!) so `b_gs_shell` reads the uncorrupted physical `ΔN1/ΔN0` without ON/OFF switching, **or** (b) replace `b_gs` as the macro-IR level sensor with a pure-order observable untouched by `e_gs`.
2. **Eliminate the `N = 512..2,048` 4D Core Overshoot (`I4@2k >= 7.2`):** Across all 18 `gm = 50` runs, 100% of runs with `I4@2k <= 6.5` stayed on the clean low-`gate` attractor (including `V2_16K_UV1` at `N = 16,384`!), while 100% of runs with `I4@2k >= 7.2` entered the high-`gate` latch. The early overshoot is driven by `lam_lf` crashing from `2.0 -> 0.23..0.45` at `N = 512..1,024` while `vbar < 64` keeps `lam_flr_eff == 0`.

---

## 4. Scope Boundaries

- `scope_boundary_flags`:
  - `unconditional_three_plus_one_derived = false`
  - `unconditional_continuum_limit_closed = false`
  - `unconditional_einstein_equations_derived = false`
- No `P31` controller is promoted; no `v2.2` preregistration is drafted; no Zenodo upload has been performed. All dynamics remain non-Markovian **QNS Cover Dynamics** (`inv_mm === 0`), distinct from Rideout–Sorkin CSG.
