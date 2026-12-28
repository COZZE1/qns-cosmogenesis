# Cosmogenesis Paper 11 (C-10 V1 — Phase 10) Dual-Engine Replay & Audit Report

- **Date:** 2026-12-27
- **Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`, Quantum Narrative School / QNS)
- **Dual-Engine Verdict:** `PASS_0DIFF_PYTHON_AND_LEAN4_PURE_INIT`

## 1. Engine A — Zero-Dependency Python 3 Verifier (`-I -W error`)
- **Python Version:** `3.12.16`
- **Verifier File:** `verify_c10_phase10_v1_20261227.py` (`sha256=345f2a0bf8731a4e2499618cfb573a1615fb99d9c5d5ec3860e5fb1cad75d6b5`)
- **SSOT Canonical Payload SHA-256:** `84d275967c03163d07b388cbef4279b75f16b00ab93fd73a4d1831381218d57e` (2 independent runs, **0-Diff**)
- **Suites Passed:** `7/7` (including `8/8` negative mutation killgates)
- **Global Max Kinematic SJ Purity Error:** `2.23e-06` (`< 1e-4`)
- **Global Max Physical 4D SJ Purity Error:** `1.53e-08` (`< 1e-4`)
- **Global Max Discrete KG Residual:** `1.18e-16` (`< 1e-10`)
- **Global Max Acausal & Cross-Commutator Leakage:** `0.0e+00` (exact `0.0`)

## 2. Engine B — Zero-Import Pure-`Init` Lean 4.37.1 Formal Kernel
- **Lean Version:** `Lean (version 4.37.1, x86_64-unknown-linux-gnu, commit 6be762c4573d467cf3159beda61a8e74cc269a36, Release)`
- **Kernel File:** `C10_Cosmogenesis_Phase10_Kernel_V1.lean` (`sha256=60c95030204ab5918e0cef5fd22600ef971f2233934ad6faa41abe61fd6416aa`)
- **Theorems Verified:** `26/26` (`EXIT 0`, `0` imports, `0` Mathlib, `0` warnings, `0` `sorryAx`, `0` `Lean.ofReduceBool`)

### `#print axioms` Transcript
```text
'QNS.Cosmogenesis.Phase10.adaptive_eps_clamp_bounds' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.adaptive_eps_lower_floor_never_increases' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.adaptive_eps_agrees_with_c9_above_old_floor' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.adaptive_eps_inverse_kbar_antitone' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase10.adaptive_eps_floor_binding_thresholds' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.adaptive_eps_resolution_gain' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.adaptive_eps_floor_bound_flag' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.smoothstep_endpoints_and_midpoint' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.smoothstep_reflection_symmetry_grid' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.smoothstep_strict_monotone_grid' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.smoothstep_range_grid' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.gate_exact_off_and_on' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.gated_penalty_vanishes_when_off' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase10.gated_csrg_flow_frozen_or_sign_preserving' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.gate_inert_when_fully_on' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.sumRange_zero_of_terms_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.retarded_product_support' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.mirror12_two_link_normalisation' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.bessel_j1_series_coefficients' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.bessel_j1_leading_positivity_grid' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.mirror12_frozen_kappa2_dimension_order' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.gate12_window_selects_4d' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.dodeca_strict_gate_refinement' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.restrict_prefix_consistent' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase10.n8192_volume_bookkeeping' does not depend on any axioms
'QNS.Cosmogenesis.Phase10.ir_slices_disjoint_from_uv_seed' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## 3. QNS Standard-B Academic Integrity Boundaries
```json
{
  "continuum_4d_qft_derived": false,
  "einstein_equations_derived": false,
  "hawking_unruh_derived": false,
  "honest_negative_ablations_retained": true,
  "never_auto_upload_to_zenodo": true,
  "nonlinear_spin2_graviton_derived": false,
  "three_plus_one_derived": false,
  "zero_relaxation_paper10_gates_1_to_11": true
}
```
