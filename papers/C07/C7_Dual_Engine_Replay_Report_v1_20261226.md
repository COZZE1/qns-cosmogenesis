# Cosmogenesis Paper 8 (C-7 V1) Dual-Engine Verification & Replay Report

- **Date:** 2026-12-26
- **Author:** Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
- **Standard:** QNS Standard B Zero-Trust Dual-Engine Audit
- **Overall Verdict:** **PASS (Python 3 `7/7 0-Diff` + Lean 4.37.1 `17/17 EXIT 0`)**

## 1. Engine Summary

| Engine | Artifact | SHA-256 (first 16 hex) | Verdict | Constraints |
| :--- | :--- | :--- | :---: | :--- |
| Python 3.12.16 | `verify_c7_phase7_v1_20261226.py` | `beac9453225ab397` | **7/7 PASS (0-Diff)** | `-I -W error`, zero external deps, exact `Fraction` proofs, 5/5 killgates |
| Lean (version 4.37.1, x86_64-unknown-linux-gnu, commit 6be762c4573d467cf3159beda61a8e74cc269a36, Release) | `C7_Cosmogenesis_Phase7_Kernel_V1.lean` | `7dc2f6cf3f0b5045` | **17/17 EXIT 0** | 0 imports, 0 Mathlib, 0 warnings, 0 `sorryAx`, 0 `Lean.ofReduceBool` |

- **Canonical SSOT Payload SHA-256:** `f7af45e46b0f4213cd3990d2d77c8de9668fcb53d8483b2f032156c1de258a42`
- **Global Max Sorkin-Johnston Purity Error:** `2.103e-07` (`< 1e-4` strict QNS ceiling)
- **Global Max Retarded Green's Function Acausal Leakage:** `0.0` across `73` audited solves

## 2. Verified Key Milestones (Tracks C-7A - C-7D)

- **Track C-7A (Ninth Obstruction & Unclamped Callan-Symanzik RG Cure):** Flat `MINK_4D` `PJ/SM` ratio blows up `13.672x` (`36.193 -> 494.817`); unclamped two-sided RG contracts `4.019x` (`0.40->1.56`, `2.50->3.78`, `7.50->7.27`, ZERO floor/ceiling clamping); `DU_MESORG_l0_55` closes `86.1%` of `d20` excess and `80.9%` of `I_med` excess (`5.1429 -> 4.2008`) and cuts `R2_phys_b` `2.885x`; naive equipartition `mode=21` honestly fails via runaway (`I_med = 5.439`).
- **Track C-7B (Exact GR Mirror #9 Calibration):** `MINK_2D..5D` `4/4` exact self-match; Gate 9 exclusively separates 4D Lorentzian spacetimes (`7/7` PASS vs `4/4` non-4D FAIL); fixed-`eps=0.14` Ricci scalar strictly monotonic on `dS4` (`0.07213 -> 0.47255`, `6.551x`); exact vacuum Brinkmann gravitational pp-waves confirm Ricci flatness (`|z|<0.8`), 4D Huygens (`H=1.71-1.77`), radiative decay (`gG=+0.35..+0.38`), and quadrupole cancellation (`qR=0.59-0.75`); `KR_3LYR` catastrophically rejected (`<R>=-11.0812`, `gG=-1.7616`).
- **Track C-7C (World's First Doubly-Unscaffolded 9/9 Nona-Grand-Slams):** `3` doubly-unscaffolded 9/9 champions (`DU_DYAD_H033_w22, DU_MESORG_H033_l20, DU_SCALESEP_H033_w22`) + flat control (`REF_MINK4D_N512`) under zero-relaxation Paper-7 Gates 1-8 + Gate 9; `11/11` clear Gate 9 (including Paper-1 `Cov(4,4)` UV-to-IR thaw `d=2.036 -> 3.5807`).
- **Track C-7D (N=2048 Mesoscale-Cured Scaling & Disjoint Fresh-Seed Replication):** At `N=2048`, `DU_MESORG_H033_N2048` closes `64.8%` of `d20` and `52.0%` of `I_med` excess, cuts `R2_phys_b` `2.226x`, and cuts Mirror #9 Ricci drift `32.9%` while honestly disclosing residual `-1.59` vs flat `+0.012`; `DU_SCALESEP_H033_N2048` achieves exact 4D height scaling `alpha=0.2539` and `dBG=3.1857`; on 6 disjoint fresh seeds, `7/7` emergent models pass Mirror #9 (`DU_SCALESEP_H033` `<R>=0.00839`) and `5/6` C-6/C-7 models pass combined Mirror #8 (`6/6` Weyl).
- **Standard-B Boundary Integrity:** `three_plus_one_derived = False`, `einstein_equations_derived = False`, `nonlinear_spin2_graviton_derived = False`, killgates `5/5`.

## 3. Lean 4.37.1 Axiom Footprint Audit (17/17 Public Theorems)

```text
'QNS.Cosmogenesis.Phase7.ninth_obstruction_linear_asymmetry' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase7.symmetric_geom_homogeneity_exact_symmetry' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.ninth_obstruction_fixed_w1_ratio_blowup' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.equipartition_scale_invariance_identity' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.meso_macro_cs_continuum_zero_defect' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.meso_macro_cs_restoring_sign' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase7.brinkmann_ppwave_vacuum_einstein' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase7.brinkmann_ppwave_nonzero_weyl_shear' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase7.brinkmann_metric_unit_determinant' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.desitter4_ricci_positive_and_volume_monotone' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.dowker_glaser_bd4_null_sum' does not depend on any axioms
'QNS.Cosmogenesis.Phase7.dotSum_zero_of_all_zero' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.retarded_green_exact_causality_step' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.quadrupole_zero_net_charge_and_l1_norm' does not depend on any axioms
'QNS.Cosmogenesis.Phase7.quadrupole_ellipticity_bounds' depends on axioms: [propext, Classical.choice, Quot.sound]
'QNS.Cosmogenesis.Phase7.nona_grand_slam_strict_gate_refinement' depends on axioms: [propext]
'QNS.Cosmogenesis.Phase7.dyadic_exact_partition_and_hubble_monotone' depends on axioms: [propext, Classical.choice, Quot.sound]
```
