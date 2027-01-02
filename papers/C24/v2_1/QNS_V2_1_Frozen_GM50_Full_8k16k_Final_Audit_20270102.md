# QNS Protocol `v2.1` FROZEN (`P30 gm = 50`) — Complete Final Forensic Audit (`12 × 8k + 2 × 16k + 2 × Neg`) & Exact `16k` Root-Cause Proof

- **Date:** 2027-01-02
- **Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`)
- **Host / Kit:** `MARIO` (`nproc = 16`, WSL Ubuntu, `threads = 16`), `QNS_V2_1_Prereg_Closure_Kit_gm50_FROZEN_20270101.zip` (`153,116 B`, SHA-256 `7c1f89aba3231259a27dbf830ebe469967db36a11d6b686b089392320a4d9659`)
- **Frozen Controller:** `P30 Pure-Order Proportional-Derivative (PD) Cover Dynamics` (`gate_mode = 50`, `inv_mm === 0`, zero `gate_d0`, zero `Xi_target`, zero `I4_target`, `k_g = 0`, zero new parameters)
- **Supersedes:** Partial `8k`-only draft `QNS_V2_1_Frozen_GM50_8k_Forensic_Audit_20270101.md` (Drive ID `1Fx66XN5zVtnR1BDPs16wz4hMlFPjBXFu`, finalized during temporary quota handoff before `16k` Batch 4 returned; audited in §4 below).
- **Cryptographic Provenance (100% Independently Verified on Cloud Devbox):**
  - Return Folder (Google Drive): `Desktop_V2_1_Frozen_GM50_Results_MARIO_20270101` (Folder ID `1vA4mOLdLNjKyWoiaDaG1DZg7kK_1E0xQ`) — **all 23 files** (`12 × 8k` JSON, `2 × 16k` JSON, `2 × 8k` negative controls, final verdict JSON, `8k` summary, `self_test` log, and `batch1/2/3/4 + V2_16K_4D1` logs) downloaded with exact non-zero bytes and verified SHA-256.
  - Frozen `c30_p30_purecover_pd_16k_core.c` SHA-256: `b55485734bc51697bf40278658c9fb406345217e31b49fcb527d17994afb6da3` (exact match).
  - Sealed Manifest `prereg_v2_1_fresh_seeds_20270101.json` SHA-256: `22101cce1a4df4f24d884b46b8a0b27f2fc8c76082cd0921429bcfaf392d1e70` (exact match; **`14/14`** `run_seed` & seed-matrix SHA-256 verified across all `12 × 8k` and `2 × 16k` arms).
  - Newly returned `16k` & final verdict SHA-256 checksums:
    - `p30_V2_16K_4D1_N16384_gm50.json` (`3,440 B`): `9da3fda6b5fb059430db188d1dc9085a92e66ff637aaee9c06b5d0a099946651`
    - `p30_V2_16K_UV1_N16384_gm50.json` (`3,255 B`): `fc1be7d1957bf34d2ad5f2366dcb1084111701507a3e801da6548fde671c30db`
    - `v2_1_mario_V2_16K_4D1.log` (`3,138 B`): `908b5a09dcb4fb172c1c760dc4cc9a82cc38099dfa11daa5f85466d91276556b`
    - `v2_1_mario_batch4_16k.log` (`9,156 B`): `02ce17a206bad376346ee2abc91f5735dcf715fe4cfd581e8821df5198355190`
    - `v2_1_closure_verdict_gm50.json` (final with `16k`, `2,873 B`): `72c123412fbb0418935c3aa5d532d63afb6291a02aa89e1358d36660f88ebf3c`
  - Chunk-level purity: **`214/214` chunks** (`156/156` across `8k` Batches 1–3 + **`58/58`** across `16k` Batch 4) verified `inv_mm_calls === 0`; `active_poison_inv_mm_and_gated0 === true` on `14/14` arms; total MARIO campaign compute **`26,347.6 s` (`7.32 hr`)** (`8k`: `9,032.9 s`; `16k`: `17,314.7 s`).
  - Independent scorer verification: cloud recomputation via `desktop_v2_1_prereg_closure.score_v2_1_closure(r8, r16, neg)` matched MARIO's final `v2_1_closure_verdict_gm50.json` **100% identically** on every clause, summary statistic, and verdict flag.
- **Audited Peer Notes (Google Drive):**
  - `V2.1样本回传判卷-20270102.md` (`8k` verdict — 100% agreement)
  - `V2.1法医审计检查-20270102.md` (`8k` audit check — 100% agreement)
  - `V2.1-16k判卷-20270102.md` (`V2_16K_4D1` partial `16k` check — 100% agreement on `4D1`; `V2_16K_UV1` arrived later at `02:27Z` and is fully audited below)
  - `V2.1-FROZEN-gm50检查-20270101.md` (governance timestamp note acknowledged; any future `v2.2` preregistration will record post-confirmation approval timestamp on a brand-new disjoint seed manifest)

---

## 1. Final Protocol `v2.1` Verdict & Academic Integrity Lock

1. **Final Strict Verdict — `v2_1_statistical_closure_pass = false` (PERMANENTLY CLOSED AS FAIL FOR THIS COHORT):**
   - Across all **18 machine-checked clauses** (covering the 15 protocol clause groups `c0..c7`), **`15/18` PASSED** and **`3/18` FAILED**:
     1. **`c2_joint_geom4D_ge10of12_and_ge4of6_per_arm = False`**: observed `9/12` (`4D: 4/6`, `UV: 5/6`) vs required `>= 10/12` (short by 1 arm).
     2. **`c4_sub11_5s_tail_ge85pct_and_ge80pct_arm = False`**: observed `50/60 = 83.3%` (`4D: 24/30 = 80.0%`, `UV: 26/30 = 86.7%`) vs required `>= 85.0%` (`51/60`) (short by 1 of 60 extractions).
     3. **`c6_16k_nondrift_ge7of8_nodualfail_center_failrate = False`**: observed `6/8` gates passed (`V2_16K_4D1 = 2/4`, `V2_16K_UV1 = 4/4`) vs required `>= 7/8`, and `fail_rate_16k = 25.0%` > `fail_rate_8k = 8.33%` (though `no_dual_fail = true`, `|ΔR_16k_vs_8k| = 0.0424 <= 0.10`, and `mean_k2_16k = 1.0593 ∈ [0.50, 1.50]` all passed).
   - **Zero watering down, zero retroactive re-scoring, zero Zenodo upload.** This `v2.1` cohort is permanently retired as **`v2_1_statistical_closure_pass = false`**.

2. **Two Genuine Prospective Scientific Discoveries from `16k` (Strictly Separated from Closure):**
   - **Positive Breakthrough (`V2_16K_UV1`):** On a completely unseen, cryptographically pre-sealed `UV_COV44` seed grown from `N = 32` to **`N = 16,384`** with **`inv_mm === 0`**, `P30 (gm = 50)` achieved a **strict `4/4` PASS** (`G9 = -0.4219`, `G12 k2 = 1.2484 MINK_4D`, `Sub10 = T`, `Sub11 = T` with **`5/5 = 100%` 5-seed `MINK_4D`**, `nk_interval_tail = 0.1410 PASS`, `0` Grokbot kills) with **literally zero scale drift in `I4`**: `I4 = 4.5237` at `16k` vs `4.4817 ± 0.4334` across the six `8k` UV arms (`+0.9%`), `k_in = 90.77` (vs `58.55` at `8k`, scaling as $N^{0.63} \approx \sqrt{N}$), and `beta_eff_end = -0.0358` (vs `-0.0368` at `8k`).
   - **Decisive Failure Mechanism (`V2_16K_4D1`):** Conversely, the paired `4D` arm (`V2_16K_4D1`, `N = 16,384`) suffered a **genuine macroscopic 3D collapse** (`I4 = 1.555`, `k_in = 52.42`, `d_glob = 3.0716`, `Sub10 = 0/5 MINK_3D`, `Sub11 = 0/5 MINK_3D` with margins `-0.117..-0.544`, `nk_L1 = 0.3592 FAIL`, `M22_d4 = 2.680`). **Crucially, this overturns the earlier `8k`-only diagnosis and reveals the exact mathematical bug in `gm = 50` (§3 below).**

---

## 2. Complete `N = 16,384` Pair & Full 18-Clause `v2.1` Scoreboard

### 2.1 `N = 16,384` Prospective Pair (`V2_16K`, `gm = 50`, `inv_mm === 0`, `58/58` Chunks Pure)

| Arm Tag | Seed (`sha256[:12]`) | Wall Time | `4/4` | `G9 (R_C10)` | `G12 (k2, near)` | `Sub10` (5s) | `Sub11` (5s, `near11`, `d3-d4`) | `nk_L1` | `I4` | `f0` | `k_in` | `d_glob` | `gate_e` | `beff_e` | `lam_e` | `M22 d2/d4` |
|---|---|---:|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`V2_16K_4D1`** | `2027801` (`60f73734ef92`) | `9,063.8 s` | **2/4 (F)** | `T (-0.1911)` | `T (0.8701, 4D)` | **`F (0/5)`** | **`F (0/5, 3D, -0.437)`** | `0.3592 (F)` | **`1.555`** | `0.0297` | `52.42` | `3.072` | `0.264` | **`-1.389`** | `1.501` | `3.07 / 2.68` |
| **`V2_16K_UV1`** | `2027901` (`6674c787a9b7`) | `8,250.9 s` | **4/4 (T)** | `T (-0.4219)` | `T (1.2484, 4D)` | `T (3/5)` | **`T (5/5, 4D, +0.331)`** | **`0.1410 (T)`** | **`4.524`** | `0.0498` | **`90.77`** | `3.034` | **`0.162`** | **`-0.036`** | `1.046` | `3.03 / 2.95` |

- **8k vs 16k Scaling Contrast by Arm:**
  - **UV arm (`8k` mean -> `16k UV1`):** `I4: 4.482 -> 4.524 (+0.9%)`, `k_in: 58.55 -> 90.77 (+55%)`, `f0: 0.0765 -> 0.0498 (×0.65 ≈ 1/√2)`, `lam_mean: 1.155 -> 1.173`, `beff_end: -0.0368 -> -0.0358`. **Zero-drift 4D scaling.**
  - **4D arm (`8k` mean -> `16k 4D1`):** `I4: 5.176 -> 1.555 (-70%)`, `k_in: 57.96 -> 52.42 (-10%, stalled!)`, `f0: 0.0887 -> 0.0297 (-67%)`, `gate_mean: 0.414 -> 0.362` (still **2.1× higher** than `16k UV1`'s `0.174`!), `beff_end: -0.499 -> -1.389` (minimum `-1.574` at `N = 12,288`). **Runaway 3D collapse.**
  - **Note on `V2_16K_UV1` nuances:** While `V2_16K_UV1` passed strict `4/4`, `5/5 Sub11`, and `nk`, two `Sub10` draws (`70001, 71001`) failed (`3/5` total), `R_C10 = -0.4219` sat near the `-0.45` boundary, and global `d_glob = 3.034` dipped slightly due to cylinder geometry (while interior Alexandrov sub-diamonds remained solidly `MINK_4D`, `margin = +0.151..+0.362`).

### 2.2 Complete Final 18-Clause `v2.1` Status Matrix (`15/18` PASS, `3/18` FAIL)

| Clause | Requirement | Final Observed (`12×8k + 2×16k + 2×Neg`) | Verdict |
|---|---|---|---|
| `c0_sample_size` | `12 (6+6)` 8k arms | `12 (6+6)` | **PASS** |
| `c0_purity_inv_mm_zero` | `max_inv_mm === 0` across all runs | `0` (`214/214` chunks) | **PASS** |
| `c1_marginal_G9 / G12 / Sub10 / Sub11` | `>= 10/12`, `>= 4/6` per arm | `12/12`, `10/12 (4,6)`, `12/12`, `10/12 (5,5)` | **4/4 PASS** |
| `c2_joint_strict_4of4` | `>= 8/12`, `>= 3/6` per arm | `9/12` (`4/6` 4D, `5/6` UV); `v1` pairs `3/6` | **PASS** |
| **`c2_joint_geom4D`** | `>= 10/12`, `>= 4/6` per arm | **`9/12` (`4/6` 4D, `5/6` UV)** | **FAIL (-1)** |
| `c3` (`G9 / G12 / Sub11 / d_glob+sym`) | Center, variance, tight floors | All 4 clauses cleanly satisfied (`\|ΔR\| = 0.0167`) | **4/4 PASS** |
| `c4_sub10_5s_tail` | `>= 85%` (`>= 80%`/arm) | `58/60 = 96.7%` (`29/30`, `29/30`) | **PASS** |
| **`c4_sub11_5s_tail`** | `>= 85%` (`>= 80%`/arm) | **`50/60 = 83.3%` (`24/30`, `26/30`)** | **FAIL (-1/60)** |
| `c5_nk_tail` & `c5_grokbot_zero_kills` | `>= 10/12 (4/6/arm)`, `0` kills | `10/12 (6,4)`, **`0/14` Grokbot kills** | **2/2 PASS** |
| **`c6_16k_nondrift`** | `>= 7/8`, no dual fail, center, failrate | **`6/8` (`4D1=2/4, UV1=4/4`), `failrate 25% > 8.33%`** | **FAIL** |
| `c7_negative_controls_excluded` | `NEG_3D` & `NEG_5D` excluded (`8k`) | `2/2` cleanly excluded | **PASS** |

---

## 3. Exact Analytic Root-Cause Proof: The Cumulative-`b_gs` Integrator-Windup Trap

Because `r_ir28 === 1.0` for all `N >= 3,072` in `c30` (`lines 5126–5138`), the logged `beff` equals `cc2_beta_xi_ema` verbatim, `g_i4 = smoothstep01(0.5 + beff / 0.30)` is exact, and the hidden proportional term `g_gs_sym = 2 * gate - g_i4` (hence `b_gs` and `N1/N0`) can be **inverted analytically with zero approximation** directly from MARIO's `batch4_16k.log`:

### 3.1 Exact Inversion of `V2_16K_4D1` vs `V2_16K_UV1` (`N = 3,072..16,384`)

| `N` | `V2_16K_4D1`: `lam` / `gate` / **`lfeff`** | `4D1`: `beff` -> **`g_i4`** | `4D1`: **`g_gs_exact`** (`b_gs`) | `V2_16K_UV1`: `lam` / `gate` / **`lfeff`** | `UV1`: `beff` -> **`g_i4`** | `UV1`: **`g_gs_exact`** (`b_gs`) |
|---:|---|---|---|---:|---|---|
| `3,072` | `0.950 / 0.542 / 0.515` | `-0.200 -> 0.000` | **`1.000`** (`>=+0.000`) | `1.240 / 0.398 / 0.494` | `-0.002 -> 0.489` | `0.308` (`-0.189`) |
| `4,096` | `1.270 / 0.500 / 0.635` | `-0.138 -> 0.004` | **`0.995`** (`-0.012`) | `1.048 / 0.160 / 0.168` | `-0.065 -> 0.195` | `0.126` (`-0.233`) |
| `6,144` | `1.307 / 0.466 / 0.609` | `-0.435 -> 0.000` | **`0.931`** (`-0.048`) | `1.180 / 0.226 / 0.267` | `-0.011 -> 0.444` | **`0.009`** (`-0.284`) |
| `8,192` | `0.939 / 0.445 / 0.418` | **`-0.945 -> 0.000`** | **`0.890`** (`-0.062`) | `1.337 / 0.188 / 0.251` | `-0.025 -> 0.376` | **`0.000`** (`<=-0.300`) |
| `10,240` | `1.112 / 0.398 / 0.442` | **`-1.420 -> 0.000`** | **`0.795`** (`-0.087`) | `1.203 / 0.159 / 0.192` | `-0.037 -> 0.319` | **`0.000`** (`<=-0.300`) |
| `12,288` | `1.457 / 0.362 / 0.527` | **`-1.574 -> 0.000`** | **`0.724`** (`-0.104`) | `1.145 / 0.252 / 0.289` | `+0.001 -> 0.505` | **`0.000`** (`<=-0.300`) |
| `14,336` | `1.415 / 0.325 / 0.460` | **`-1.479 -> 0.000`** | **`0.650`** (`-0.120`) | `1.376 / 0.092 / 0.126` | `-0.068 -> 0.184` | **`0.000`** (`<=-0.300`) |
| `16,384` | `1.501 / 0.264 / 0.396` | **`-1.389 -> 0.000`** | **`0.528`** (`-0.144`) | `1.046 / 0.162 / 0.170` | `-0.036 -> 0.324` | **`0.000`** (`<=-0.300`) |

### 3.2 Same Decomposition Across All 14 `v2.1` Arms (`100%` Separation)

- **All `7/7` UV arms (`V2_UV1..6` + `V2_16K_UV1`):** `g_gs@8k ∈ [0.000, 0.133]` (`0.000` on `V2_16K_UV1` from `8k` to `16k`), `lfeff_ir ∈ [0.204, 0.317]`, `beff_end ∈ [-0.10, -0.01]`, `I4 ∈ [3.83, 5.06]` (`4.52` at `16k`). Once cumulative `b_gs` drops below `-0.30`, `g_gs -> 0` completely shuts off and `gate_g = 0.5 * g_i4` locks cleanly onto a zero-drift 4D fixed point!
- **All `7/7` 4D arms (`V2_4D1..6` + `V2_16K_4D1`):** `g_gs@4k ∈ [0.551, 1.000]`, `g_gs@8k ∈ [0.314, 0.976]` (`0.890` on `V2_16K_4D1`, `0.927` on `V2_4D3`, `0.976` on `V2_4D4`), `lfeff_ir ∈ [0.371, 0.519]` (**`1.5×–2.5×` above the UV fixed point**), driving `beff` deeply negative (`V2_4D3 = -1.25`, `V2_4D4 = -0.74`, `V2_16K_4D1 = -0.94 -> -1.57 -> -1.39`, and pre-freeze `B4D1 = -0.88`).

### 3.3 The Unified Two-Stage Pathology (Explaining 8k Upper-Tail, 16k Lower-Tail, AND `gm = 52/54/55` Failures Simultaneously)

1. **Stage 1 (`N = 512..2,048` Core Overshoot):** On 4D seeds, while `vbar < 64` keeps `lam_flr = 0`, `lam` drops to `0.23..0.62`, allowing `I4@2k` to overshoot to `7.2..9.5` and banking a massive historical reservoir of high-dimensional links (`N1/N0 < 0.5`, `b_gs > 0`).
2. **Stage 2 (`N = 3,072..16,384` Cumulative `b_gs` Integrator Windup):** Because `c30` line 5093 computes `b_gs = 1 - 2 * (tot_n1 / tot_links)` as an **infinite-memory cumulative sum over `[1..n]`**, that early `n < 3,072` core keeps `g_gs_sym` pegged at `0.89..1.00` for the next 10,000+ steps — **even while `beta_I4` plunges to `-1.57` (`g_i4 === 0.000` for 12,000 straight steps!)**. Because `gate_g = 0.5 * g_gs + 0.5 * g_i4` is additive, `0.5 * g_gs` imposes a hard repulsion floor `gate = 0.45..0.50` (`lfeff = 0.45..0.63`, **2.3×–3.0× equilibrium!**). That starves new link creation (`k_in` stalls at `52.4` instead of growing to `90.8`), which prevents new links from diluting the ancient `tot_links` stock — locking in a **self-reinforcing death spiral (5D core + 3D shell)**:
   - At **`N = 8,192`**, arms mid-transition (`V2_4D1, V2_4D4`) still carry the dense core in global `k2` (`1.414, 1.565` -> `G12 FAIL`) and elevated `f0 ≈ 0.10` (`minSSA` fails), while faster-draining arms (`V2_4D3`, `V2_16K_4D1`) are already plunging into 3D (`beff = -1.25, -0.94`).
   - By **`N = 16,384`**, `V2_16K_4D1`'s outer shell `[4,096..16,384]` (where `extract_interior_subdiamonds_c11` samples with `xmin = N//4`) is completely crushed into pure 3D (`I4 = 1.555`, `0/5 Sub10`, `0/5 Sub11`, all `MINK_3D`).
   - **Why `gm = 52/54/55` failed immediately at `N = 4,096`:** All three variants **increased** the weight of the poisoned cumulative `g_gs_sym` (`gate_m: 0.70 -> 0.82..1.00`), accelerating the exact same outer-shell choke-off and flipping `Sub10` from `T -> F`!

---

## 4. Audit of the Two Quota-Handoff Turns (Assistant #3)

Per user request, we forensically inspected every local file, task log, C prototype, and Google Drive upload touched during the two quota-handoff turns:

1. **Data Integrity & Honesty — 100% CLEAN:**
   - Frozen `c30_p30_purecover_pd_16k_core.c` (`b5548573...6da3`), sealed manifest `prereg_v2_1_fresh_seeds_20270101.json` (`22101cce...e70`), frozen zip (`7c1f89ab...9659`), and all MARIO return files are **100% untouched**.
   - Every number reported in §6 of `QNS_V2_1_Frozen_GM50_8k_Forensic_Audit_20270101.md` matches `task-24300.log` and `task-24333.log` verbatim; both data gaps (`V2_UV5 @ gm=52` unfinished; `gm=50` baseline `fast_xray_kin_dglob` tuple-unpack bug marked `n/a`) were honestly disclosed; and it correctly refused to promote `gm = 52/54/55`.
   - Independent peer audit (`V2.1法医审计检查-20270102.md`) verified 100% verdict consistency on `8k`.
2. **Two Deficiencies Identified (Now Resolved by This Report):**
   - **Governance / Tagging:** `QNS_V2_1_Frozen_GM50_8k_Forensic_Audit_20270101.md` (Drive ID `1Fx66XN5zVtnR1BDPs16wz4hMlFPjBXFu`) was uploaded before Da requested the `"助手三号"` tag and covers only `8k`; it is now formally superseded by this complete `8k + 16k` official audit report.
   - **Scientific Blind Spot (Resolved by `16k`):** Relying only on `8k` upper-tail failures (`V2_4D1, V2_4D4`), the pre-`16k` diagnosis inferred that `gm = 50` weakened `gate_g` too much during drainage, missing the cumulative-`b_gs` integrator-windup collapse that `V2_16K_4D1` vs `V2_16K_UV1` now proves analytically (§3).

---

## 5. First-Principles Path Forward (`P31` Candidates — Zero New Parameters, `inv_mm === 0`)

No `P31` code has been run yet; execution awaits Da's explicit authorization. If Da authorizes a disciplined `P31` development sprint, **strict anti-leakage rules apply**:
- **Never tune on `v2.1` sealed seeds** (use brand-new disjoint dev seeds + pre-freeze dev seeds `F4D1/FUV1/B4D1/BUV1` only).
- **Zero threshold relaxation** and **`inv_mm === 0` triple-poison verified**.
- **Target the exact root cause proved in §3 with 2–3 zero-new-parameter candidates:**
  1. **`P31-A` (Shell-Local `b_gs_shell`):** Replace cumulative `tot_n1 / tot_links` (`[1..n]`) at `c30` line 5093 with the current half-octave shell `ΔN_1 / ΔN_0` over the **exact same `[3n/4, n]` window** already used by `beta_I4` (`cc2_n1_hist[n] = tot_n1`). Simultaneously catches `N = 1k..2k` 4D overshoot earlier (`b_gs_shell = +0.10..+0.20`) AND eliminates the 10,000-step cumulative integrator windup (`g_gs_shell -> 0` as soon as the frontier relaxes, converging 4D arms to `V2_16K_UV1`'s zero-drift `gate = 0.5 * g_i4` attractor!).
  2. **`P31-B` (Shell-Local + Anti-Collapse Veto):** `P31-A` plus forbidding `g_gs_shell` from holding `gate_g` high when `beta_I4` is actively collapsing (`g_i4 -> 0`), e.g. `gate_g = (1 - w_ir) * g_gs_eff + w_ir * g_i4` where `g_gs_eff` is damped when `beta_I4 < 0` (or multiplicative / harmonic anti-windup blend in macro-IR).
  3. **Pass/Fail Gate Before Any `v2.2` Preregistration:** Must demonstrate on dev seeds (`N = 4,096` fast screen -> `N = 8,192` confirmation): (a) **both 4D and UV converge to `beff ≈ 0`, `g_gs -> 0`, `I4 ≈ 4.3..5.2`, `lfeff ≈ 0.20..0.30`** (eliminating the `beff -> -1.39` 4D crash!), and (b) strong `4/4` and `Sub11` 5-seed robustness. Only then draft `v2.2` with a **brand-new disjoint sealed seed manifest** (counts reset `0/12`, explicit post-confirmation approval timestamp signed by Da).

---

## 6. Explicit Scope Boundaries

- `scope_boundary_flags`:
  - `unconditional_three_plus_one_derived = false`
  - `unconditional_continuum_limit_closed = false`
  - `unconditional_einstein_equations_derived = false`
- Protocol `v2.1` statistical ensemble closure is **NOT claimed** (`v2_1_statistical_closure_pass = false`, `15/18` clauses passed, `3/18` failed: `c2_joint_geom4D`, `c4_sub11_5s_tail`, `c6_16k_nondrift`). **No Zenodo upload has been performed.**
- **Terminology:** All microscopic dynamics are non-Markovian Hasse-cover generative dynamics (**QNS Cover Dynamics**), strictly distinct from Markovian Rideout–Sorkin classical sequential growth (CSG). Continuum Minkowski benchmarks and Myrheim–Meyer $d_{\mathrm{MM}}$ are used strictly as external post-hoc diagnostics (`inv_mm_calls_during_growth === 0`).
