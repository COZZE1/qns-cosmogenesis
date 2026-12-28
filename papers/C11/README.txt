Cosmogenesis Paper 12 (C-11 V1 -- Phase 11) Reproducibility Supplement
======================================================================
Title: Local Alexandrov Sub-Diamond Dimension Gating, Coordinate-Free Interior
       QFT Audits, Exact Curvature-Corrected Discrete Carre du Champ
       (Mirror #13), Dynamical Retarded Johnston Matter Backreaction, and
       First N=4096 (128x Volume) Cov(4,4) UV-to-IR Thaw
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-27
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C11_Phase11_LocalDiamondGate_SubdiamondQFT_CarreDuChamp_MatterBackreaction_N4096UV_Supplement_v1_20261227.zip)
------------------------------------------------------------------------------------------------------------------------------------
1.  c11_phase11_core.c                                         (8192-bit C99+LAPACK core: LOC_G35, open sub-diamonds, Mirror #13, O(|L_P|) Johnston matter backreaction)
2.  c11_common_20261227.py                                     (Shared 12-gate, sub-diamond QFT, Mirror #12/#13, and matter-backreaction harness)
3.  screen_c11_phase0_20261227.py                              (Disjoint Phase-0 screen confirming un-retuned LOC_G35 window d0=3.5, w=0.3)
4.  run_c11a_locgate_study_20261227.py                         (Track C-11A generator: 0-bit C-10 compat, N=1024 UV/4D study, N=512 12-gate audit)
5.  c11a_locgate_study_20261227.json
6.  run_c11b_subdiamond_and_gr1024_20261227.py                 (Track C-11B generator: open sub-diamond QFT sweep N=512..8192, Paper-11 re-audit, 15 GR N=1024 Mirror #12)
7.  c11b_subdiamond_and_gr1024_20261227.json
8.  run_c11c_matter_backreaction_20261227.py                   (Track C-11C generator: Mirror #13 Carre du Champ flat M^4 & GR, dynamical retarded Johnston matter backreaction)
9.  c11c_matter_backreaction_20261227.json
10. run_c11d_n4096_locgate_uv_and_n8192_ir_20261227.py         (Track C-11D generator: 3-rep matched-seed 4D N=4096, first N=4096 Cov(4,4) UV thaw, N=8192 sub-diamond audit)
11. c11d_n4096_locgate_uv_and_n8192_ir_20261227.json
12. verify_c11_phase11_v1_20261227.py                          (Standalone zero-dependency Python 3 verifier: 7/7 0-Diff + 8/8 negative mutation killgates)
13. C11_Phase11_V1_SSOT_20261227.json                          (Sealed SSOT canonical 0-Diff payload)
14. C11_Cosmogenesis_Phase11_Kernel_V1.lean                    (Zero-import pure-Init Lean 4.37.1 kernel: 28/28 public theorems EXIT 0)
15. run_python_lean_c11_v1_20261227.py                         (Dual-engine verification orchestrator)
16. C11_DualEngine_Verification_Report_20261227.json           (Sealed dual-engine audit report)
17. C11_Phase11_LocalDiamondGate_SubdiamondQFT_CarreDuChamp_MatterBackreaction_N4096UV_v1_20261227.tex  (LaTeX manuscript source)
18. C11_Zenodo_Metadata_v1_20261227.json                       (Holder-review Zenodo metadata)
19. README.txt                                                 (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; works with or without -fopenmp):
   gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror c11_phase11_core.c \
       -o libc11_phase11_core.so -l:liblapack.so.3 -l:libblas.so.3 -lm

2. Run Zero-Trust Dual-Engine Audit (Python 7/7 0-Diff + 8/8 killgates + Lean 4.37.1 28/28 EXIT 0):
   python3 -I -W error run_python_lean_c11_v1_20261227.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries remain strictly false:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Track C-11C demonstrates strictly causal localized retarded matter backreaction and
monotonic causal-cone volume lensing in finite-N sequential growth; it does NOT
derive Einstein's field equations G_{mu nu} = 8 pi G T_{mu nu} or continuum quantum gravity.
