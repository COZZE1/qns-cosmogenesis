Cosmogenesis Paper 17 (C-16 V1 -- Phase 16) Reproducibility Supplement
======================================================================
Title: Self-Damped Equilibrium VCSRG46-FLR, Exact Integer Optimal-Transport
       Ollivier-Ricci & Lin-Lu-Yau Curvature (Mirror #18), Pure-Order
       Intrinsic Bulk Lensing & Three-Field Cooperative Binary-Dipole
       Steering, First-Ever Zero-Deficit N=8192 UV Grand Slam, and
       Structural Obstruction #16
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-28
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C16_Phase16_VCSRG46FLR_Mirror18_Ollivier_MultiLens_N8192_Supplement_v1_20261228.zip)
----------------------------------------------------------------------------------------------------------
1.  c16_phase16_core.c                                              (8192-bit C99+LAPACK core: Transitivity Collapse, Cand Dedup, VCSRG46-FLR mode=46, Mirror #18 exact int64 primal-dual SSAP Ollivier-Ricci & Lin-Lu-Yau, 3-field retarded Johnston matter_mode=4)
2.  c16_common_20261228.py                                          (Shared 12-gate, sub-diamond QFT, Mirror #12-#18, locked VCSRG46-FLR, and 3-field dipole steering harness)
3.  screen_c16_phase0_20261228.py                                   (Phase-0 VCSRG46-FLR equilibrium screening & canonical parameter lock)
4.  run_c16a_vcsrg46_study_20261228.py                              (Track C-16A generator: 5/5 0-bit C-15 compat, speedup table, ckpt/3-field audit, Paper-16 forensics, N=1024 head-to-head, N=512 12/12 + M14-M18)
5.  c16a_vcsrg46_study_20261228.json
6.  run_c16b_mirror18_ollivier_ricci_20261228.py                    (Track C-16B generator: Mirror #18 across 202 realizations / 183,960 exact integer LPs up to N=8192)
7.  c16b_mirror18_ollivier_ricci_20261228.json
8.  run_c16c_multilens_dipole_scaling_20261228.py                   (Track C-16C generator: 5-bin seed-coord N=512, pure-order intrinsic bulk d_H=2..5 N=1024, 3-field binary-dipole N=512 & N=1024)
9.  c16c_multilens_dipole_scaling_20261228.json
10. run_c16d_n8192_flr_ollivier_20261228.py                         (Track C-16D generator: 3x4k 4D, 3x4k UV, dual N=8192 S978 & U2 across all 18 mirrors)
11. c16d_n8192_flr_ollivier_20261228.json
12. verify_c16_phase16_v1_20261228.py                               (Standalone zero-dependency Python 3 verifier: 7/7 0-Diff + 8/8 negative mutation killgates)
13. C16_Phase16_V1_SSOT_20261228.json                               (Sealed SSOT canonical 0-Diff payload)
14. C16_Cosmogenesis_Phase16_Kernel_V1.lean                         (Zero-import pure-Init Lean 4.37.1 kernel: 56/56 public theorems EXIT 0)
15. run_python_lean_c16_v1_20261228.py                              (Dual-engine verification orchestrator)
16. C16_DualEngine_Verification_Report_20261228.json                (Sealed dual-engine audit report)
17. C16_Phase16_VCSRG46FLR_Mirror18_Ollivier_MultiLens_N8192_v1_20261228.tex (LaTeX manuscript source)
18. C16_Zenodo_Metadata_v1_20261228.json                            (Holder-review Zenodo metadata)
19. README.txt                                                      (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; works with or without -fopenmp):
   gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror c16_phase16_core.c \
       -o libc16_phase16_core.so /lib/x86_64-linux-gnu/liblapack.so.3 \
       /lib/x86_64-linux-gnu/libblas.so.3 /lib/x86_64-linux-gnu/libopenblas.so.0 -lm
   (Note: set OPENBLAS_NUM_THREADS=1 when invoking LAPACK dsyev_ on multi-core hosts.)

2. Run Zero-Trust Dual-Engine Audit (Python 7/7 0-Diff + 8/8 killgates + Lean 4.37.1 56/56 EXIT 0):
   python3 -I -W error run_python_lean_c16_v1_20261228.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries remain strictly false:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Mirror #18 certifies exact discrete Hasse-graph Ollivier-Ricci and Lin-Lu-Yau optimal-transport
curvature with 0.0 integer Kantorovich duality gap (not continuum Einstein field equations).
Track C-16C honestly falsifies both seed-coordinate 1/b (R^2=-24.54) and N=1024 intrinsic bulk
1/d_H (R^2=-0.705) / Yukawa (R^2=-1.377) falloff, while demonstrating 2.79x super-additive
three-field cooperative dipole steering at N=512 (0.000000 parity error, 0.0 triple leak).
Track C-16D achieves the first-ever zero-deficit N=8192 (256x) UV grand slam on U2 (G9+G12+
G10_sub+G11_sub across 6 sub-diamonds + Mirrors #14-#18, k_LLY=-0.2106) while honestly
reporting Structural Obstruction #16 on S978@8k (lam_lf=4.371, H_LC=1.19, k2=0.323, lam2=0.0393,
k_LLY=-0.3244), dense P_static L3 cache thrashing, and the ~10^240 cosmological volume gap.
