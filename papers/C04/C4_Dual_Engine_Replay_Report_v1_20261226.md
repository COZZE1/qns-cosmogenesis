# Cosmogenesis Paper 5 (C-4 V1) Dual-Engine Replay & Audit Report

- **Paper**: *100% Kernel-Free 6/6 Pure-Order Emergence to N=512, Unclamped Callan-Symanzik Fixed Points, Paper-1 Cov(4,4) UV-to-4D-IR Thaw, N=1024 Continuum Scaling, and Sorkin-Yazdi Area-Law Fingerprinting*
- **Author**: Nanjie Ma (ORCID `0009-0002-4415-1209`)
- **Date**: `2026-12-26`
- **Overall Status**: **PASS (QNS Standard B)**

## 1. Engine A — Standalone Pure-Python-3 Zero-Dependency 7-Suite Verifier
- **Verifier**: `verify_c4_phase4_v1_20261226.py` (`SHA-256: c90e342b377fd7e9f3f404a4441e9d19ccaf50c2a79afd71d3c9d010c82d97f9`)
- **SSOT JSON**: `verify_c4_phase4_v1_ssot_20261226.json` (`SHA-256: d6376aea864898a489dfa90b5d25678667ca2f6e8486080d0c29fb656f25337b`)
- **Canonical Payload SHA-256**: `01e9fe0151b99f2c10dde9bbc2120b1b6203d1212c8c22f7aaa4049a2f9ceae3`
- **Global Max Sorkin-Johnston Purity Error**: `3.09e-06` (`< 1e-4` across all 4 production datasets)
- **Suites Passed**: `7/7` (`0-Diff` dual-run bit-identical payload under `python3 -I -W error`, zero warnings, exact `Fraction` analytical proofs in Suite 1, `5/5` negative mutation killgates in Suite 7).
- **Key Audited Empirical Results**:
  - Track C-4A (`KF_SYM_PJ055_f20_h22`): `6/6` at `N=512` (`reps=8`), `d(64->256->512) = [4.089, 4.155, 4.108]`, `drift = +0.019`, `R2_96 = 0.257`, `N256 bulk R2 = 0.1989` vs flat 4D `0.242`.
  - Track C-4B: Exact RG beta-function zero-crossings `c*_fwd = 0.2337` vs `c*_CS = 0.5729`; unclamped `UNCLAMP_CS_PURE_kr030` `16.78x` contraction (`26.6x` above floor `0.02`); `UNCLAMP_HYBCS_025_050` `6/6` at `c0=1.00`.
  - Track C-4C: Zero-n zero-gamma `HUB_350_45_HYBCS` `8/8` Gate-6 pass (`bulk R2_256 = 0.1662`); `KF_SYM_HUB_345_45` `4/6` including Gate 6; genuine Paper-1 `Cov(4,4)` UV seeds (`d_MM = 2.041`, `8/8` Golumbic `dim>=3`) thaw by `Delta d = +2.030 to +2.310`.
  - Track C-4D (`N=1024` & Mirror #7): `KF_SYM_PJ055_f20_h22_N1024` `alpha = 0.248`, `I_max` `r2 = 0.2411`, `SEEm = 0.0439` (`6/6 dim>=3`); unclamped `N=1024` contraction `6.02x` (`d_spread = 0.248`); Mirror #7 classifies `3/4` emergent ensembles (`HUB_345_45_HYBCS`, `THAW_COV44_TO_KF`, `BD4_HYBCS_025_050`) strictly nearest to `MINK_4D` while honestly catching `KF_SYM_PJ055_f20_h22`'s narrow `N=256` diamond lever.
- **QNS Standard-B Integrity**: Strictly retains `three_plus_one_derived = false`, `hubble_6of6_achieved = false`, `kf_mirror7_4d_nearest = false`, and `global_boundary_r2_gap_open = true`.

## 2. Engine B — Zero-Import Pure-`Init` Lean 4.37.1 Formal Kernel
- **Lean Version**: `Lean (version 4.37.1, x86_64-unknown-linux-gnu, commit 6be762c4573d467cf3159beda61a8e74cc269a36, Release)`
- **Kernel**: `C4_Cosmogenesis_Phase4_Kernel_V1.lean` (`SHA-256: c7dcee039bc02231e29c226d1aeaf50f481777bedc36a42d483926517cc5d6a8`)
- **Imports**: `0` (pure `Init`, `0` Mathlib)
- **Theorems Audited**: `12/12` (`EXIT 0`, `0` warnings, `0` `sorryAx`, `0` `Lean.ofReduceBool`)

### Public Theorems & Axiom Footprints
- `'C4CosmogenesisPhase4.thinning_row_sum_conservation' depends on axioms: [propext, Classical.choice, Quot.sound]`
- `'C4CosmogenesisPhase4.thinning_semigroup_composition_core' depends on axioms: [propext, Classical.choice, Quot.sound]`
- `'C4CosmogenesisPhase4.glaser_bd2_exact_cancellation_and_gamma' does not depend on any axioms`
- `'C4CosmogenesisPhase4.glaser_bd3_exact_cancellation_and_gamma' does not depend on any axioms`
- `'C4CosmogenesisPhase4.glaser_bd4_exact_cancellation_and_gamma' does not depend on any axioms`
- `'C4CosmogenesisPhase4.glaser_bd5_exact_cancellation_and_gamma' does not depend on any axioms`
- `'C4CosmogenesisPhase4.glaser_bd6_exact_cancellation_and_gamma' does not depend on any axioms`
- `'C4CosmogenesisPhase4.myrheim_meyer_strict_dimension_ordering' does not depend on any axioms`
- `'C4CosmogenesisPhase4.pauli_jordan_kurtosis_cauchy_schwarz_floor' depends on axioms: [propext, Classical.choice, Quot.sound]`
- `'C4CosmogenesisPhase4.pauli_jordan_rank2_kr_linear_divergence' depends on axioms: [propext, Classical.choice]`
- `'C4CosmogenesisPhase4.hubble_birth_law_monotone_and_bounded' depends on axioms: [propext, Classical.choice, Quot.sound]`
- `'C4CosmogenesisPhase4.sorkin_yazdi_area_law_exponent_hierarchy' does not depend on any axioms`
