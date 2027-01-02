# Matter-Origin Paper 13 (`M-13 V1`) — Clean-Room Supplement Kit

**Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`, `phoenix-mx@hotmail.com`)  
**Date:** 2027-01-02  
**Milestones Consolidated:** `D29` + `D30` (`12 + 14 = 26` new pure-`Init` Lean 4.37.1 theorems -> **`427` cumulative Track 2 `M-Series` theorems**)

## Contents (Zero Pre-Compiled `.so` Binaries)
- `d29/` (7 source & SSOT files): Live `N=16,384` zero-`inv_mm` C engine (`d29_lisa_emri_n16384_studentt_engine.c`), Lean 4.37.1 kernel (`12` pure-`Init` theorems), Python empirical driver, isolated clean-room verifier, SSOT Results JSON, Dual-Engine Audit JSON, and Verdict Report.
- `d30/` (7 source & SSOT files): Live `N=16,384` eccentric/inclined EMRI & non-stationary Student-$t$ C engine (`d30_eccentric_emri_nonstat_engine.c`), Lean 4.37.1 kernel (`14` pure-`Init` theorems), Python empirical driver, isolated clean-room verifier, SSOT Results JSON, Dual-Engine Audit JSON, and Verdict Report.
- `figures/` (5 files): SSOT-grounded matplotlib figure generator (`generate_m13_figures_20270102.py`) and 4 vector PDF publication figures (`fig1_emri_multiband.pdf`, `fig2_su5_dynamical_flavor.pdf`, `fig3_polarized_graviton_positivity.pdf`, `fig4_nonstat_studentt_roc.pdf`) enabling full standalone `pdflatex` manuscript reconstruction.
- `verify_m13_all_20270102.py`: Pure-stdlib zero-trust master clean-room verifier.
- `M13_Master_DualEngine_Audit_20270102.json`: Master cryptographic audit receipt.
- `README.md`: This reproducibility guide.

## One-Command Blank-Directory Clean-Room Audit
Extract the supplement archive into any empty temporary directory and run:
```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_m13_all_20270102.py
```
This compiles both zero-`inv_mm` C engines under `gcc -O3 -shared -fPIC -Wall -Wextra -Werror`, directly type-checks all `26/26` zero-import pure-`Init` Lean 4.37.1 theorems (`EXIT 0`, zero warnings, zero `sorry`/axioms/`ofReduceBool`, advancing cumulative Track 2 `M-Series` to `427` theorems), audits all `10/10` empirical gates and negative controls, confirms strictly zero `.so` binaries and zero forbidden legacy terminology, and certifies all `12/12` deduplicated union `scope_boundary_flags` strictly `false`.

## Terminology & Scope Discipline
All live emergent causal orders (`N = 16,384`, `134,209,536` causal pairs/realization) and public real-8k `C17_U2_8k` are grown strictly by **non-Markovian QNS Cover Dynamics** (transitive-reduction Hasse-cover selection at $\alpha_{\mathrm{cov}}^* = 1/2$, strictly zero `inv_mm` and zero `gate_d0`/target-density scaffolding), explicitly distinct from Markovian Rideout–Sorkin Classical Sequential Growth (CSG). Continuum Kerr/Teukolsky, QFT/SM, and FRW serve strictly as external diagnostic benchmarks. All `12/12` deduplicated union `scope_boundary_flags` remain strictly `false`, and honest finite-slab flavor residuals (`sin^2(theta_23) = 0.444`, `sin^2(theta_13) = 0.0169`, `|V_ub| = 0.00466`) are candidly reported alongside all closures.
