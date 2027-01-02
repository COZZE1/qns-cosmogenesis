# Matter-Origin Paper 14 (`M-14 V1`) — Clean-Room Supplement Kit

**Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`, `phoenix-mx@hotmail.com`)  
**Date:** 2027-01-02  
**Milestones Consolidated:** `D31` + `D32` (`16 + 16 = 32` new pure-`Init` Lean 4.37.1 theorems -> **`459` cumulative Track 2 `M-Series` theorems**)

## Contents (Zero Pre-Compiled `.so` Binaries)
- `d31/` (7 source & SSOT files): Live `N=16,384` zero-`inv_mm` multi-harmonic ($l = 2, 3, 4$) precessing Kerr EMRI & 15-event hierarchical Student-$t$/Malmquist C engine (`d31_prec_emri_hierpop_engine.c`), Lean 4.37.1 kernel (`16` pure-`Init` theorems), Python empirical driver, isolated clean-room verifier, SSOT Results JSON, Dual-Engine Audit JSON, and Verdict Report.
- `d32/` (7 source & SSOT files): Live `N=16,384` zero-`inv_mm` transient orbital-resonance ($3:2$ & $2:1$) Kerr EMRI + MPD spin-spin & 25-event 11D calibration-marginalized Student-$t$/Malmquist C engine (`d32_resonant_emri_25ev_pop_engine.c`), Lean 4.37.1 kernel (`16` pure-`Init` theorems), Python empirical driver, isolated clean-room verifier, SSOT Results JSON, Dual-Engine Audit JSON, and Verdict Report.
- `figures/` (5 files): SSOT-grounded matplotlib figure generator (`generate_m14_figures_20270102.py`) and 4 vector PDF publication figures (`fig1_resonant_emri_multiband.pdf`, `fig2_su5_all7_flavor_closure.pdf`, `fig3_4field_efthedron_positivity.pdf`, `fig4_25ev_hierpop_studentt_roc.pdf`) enabling full standalone `pdflatex` manuscript reconstruction.
- `verify_m14_all_20270102.py`: Pure-stdlib zero-trust master clean-room verifier.
- `M14_Master_DualEngine_Audit_20270102.json`: Master cryptographic audit receipt (`combined_ssot_lean_sha256: 6649e3699ceecb15...`).
- `README.md`: This reproducibility guide.

## One-Command Blank-Directory Clean-Room Audit
Extract the supplement archive into any empty temporary directory and run:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_m14_all_20270102.py
```
This compiles both zero-`inv_mm` C engines under `gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror`, directly type-checks all `32/32` zero-import pure-`Init` Lean 4.37.1 theorems (`EXIT 0`, zero warnings, zero `sorry`/axioms/`ofReduceBool`, advancing cumulative Track 2 `M-Series` from `427` to `459` theorems), audits all `10/10` empirical gates and negative controls, confirms strictly zero `.so` binaries and zero forbidden legacy terminology, and certifies all `10/10` deduplicated union `scope_boundary_flags` strictly `false`.

## Terminology & Scope Discipline
All live emergent causal orders (`N = 16,384`, `134,209,536` causal pairs/realization) and public real-8k `C17_U2_8k` are grown strictly by **non-Markovian QNS Cover Dynamics** (transitive-reduction Hasse-cover selection at $\alpha_{\mathrm{cov}}^* = 1/2$, strictly zero `inv_mm` and zero `gate_d0`/target-density scaffolding), explicitly distinct from Markovian Rideout–Sorkin Classical Sequential Growth (CSG). Continuum Kerr/Teukolsky, QFT/SM, and FRW serve strictly as external diagnostic benchmarks. All `10/10` deduplicated union `scope_boundary_flags` remain strictly `false`, and honest finite-slab flavor residuals (`5.15%` in `r_sol`, `7.60%` in `sin^2(theta_23)`, `7.68%` in `sin^2(theta_13)`) are candidly disclosed alongside the `D31 -> D32` closure of all 7 flavor observables within `7.68%` (all 3 CKM magnitudes within `2.62%`) plus `0.69%` Planck `eta_B`.
