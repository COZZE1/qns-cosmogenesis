Cosmogenesis Paper 18 (C-17 V1 -- Phase 17) Reproducibility Supplement
======================================================================
Title: Asymmetric Sag-Only Equilibrium VCSRG47-ASYM, Dual-Complement
       Exact 0-Bit Collapse, Triangle-Free Spectral Action & Alexandrov
       Geodesic Deviation (Mirror #19), N=2048 Pure-Order Intrinsic Bulk
       Lensing, and Complete Cure of Structural Obstruction #16 at N=8192
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-29
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C17_Phase17_AsymVCSRG47_Mirror19_GeoDev_BulkLensing_N8192_Supplement_v1_20261229.zip)
----------------------------------------------------------------------------------------------------------
1.  c17_phase17_core.c                                              (8192-bit C99+LAPACK core: Dual-Complement Bilinear Collapse + Branch B upper-word early exit, VCSRG47-ASYM mode=47, Mirror #19 spectral action moments & time-symmetric Alexandrov geodesic deviation)
2.  c17_common_20261229.py                                          (Shared 12-gate, sub-diamond QFT, Mirror #12-#19, locked VCSRG47-ASYM lam_flr=0.45, and 3-field dipole steering harness)
3.  screen_c17_phase0_20261229.py                                   (Phase-0 Obstruction #16 stress-discharge screening & canonical lam_flr=0.45 lock)
4.  run_c17a_vcsrg47_study_20261229.py                              (Track C-17A generator: 6/6 0-bit C-16 compat, exact 0-bit speedup benchmarks up to 1.534x, N=1024 head-to-head, N=512 12/12 Dodeca-Grand-Slam + Mirrors #14-#19)
5.  c17a_vcsrg47_study_20261229.json
6.  run_c17b_mirror19_geodev_spectral_20261229.py                   (Track C-17B generator: Mirror #19 across 204 realizations / 192 dense LAPACK dsyev_ cross-checked up to N=8192)
7.  c17b_mirror19_geodev_spectral_20261229.json
8.  run_c17c_n2048_bulklensing_dipole_20261229.py                   (Track C-17C generator: N=2048 zero-coord maximal antichain Sigma_512 d_H=2..5 lensing, N=1024 m2 mass sweep, 3-field binary-dipole N=512 & N=1024)
9.  c17c_n2048_bulklensing_dipole_20261229.json
10. run_c17d_n8192_asym_geodev_20261229.py                          (Track C-17D generator: 3x4k 4D, 3x4k UV, dual N=8192 S978 & U2 across all 19 mirrors)
11. c17d_n8192_asym_geodev_20261229.json
12. verify_c17_phase17_v1_20261229.py                               (Standalone zero-dependency Python 3 verifier: 7/7 0-Diff + 8/8 negative mutation killgates)
13. C17_Phase17_V1_SSOT_20261229.json                               (Sealed SSOT canonical 0-Diff payload)
14. C17_Cosmogenesis_Phase17_Kernel_V1.lean                         (Zero-import pure-Init Lean 4.37.1 kernel: 64/64 public theorems EXIT 0)
15. run_python_lean_c17_v1_20261229.py                              (Dual-engine verification orchestrator)
16. C17_DualEngine_Verification_Report_20261229.json                (Sealed dual-engine audit report)
17. C17_Phase17_AsymVCSRG47_Mirror19_GeoDev_BulkLensing_N8192_v1_20261229.tex (LaTeX manuscript source)
18. C17_Zenodo_Metadata_v1_20261229.json                            (Holder-review Zenodo metadata)
19. README.txt                                                      (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; works with or without -fopenmp):
   gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror c17_phase17_core.c \
       -o libc17_phase17_core.so /lib/x86_64-linux-gnu/liblapack.so.3 \
       /lib/x86_64-linux-gnu/libblas.so.3 /lib/x86_64-linux-gnu/libopenblas.so.0 -lm
   (Note: set OPENBLAS_NUM_THREADS=1 when invoking LAPACK dsyev_ on multi-core hosts.)

2. Run Zero-Trust Dual-Engine Audit (Python 7/7 0-Diff + 8/8 killgates + Lean 4.37.1 64/64 EXIT 0):
   python3 -I -W error run_python_lean_c17_v1_20261229.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries remain strictly false:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Mirror #19 certifies exact discrete normalized Hasse spectral action moments (verified to <=7.45e-15
against dense LAPACK dsyev_) and time-symmetric Alexandrov geodesic-deviation waist profiles (not
continuum Einstein field equations).
Track C-17C honestly falsifies both N=2048 1/d_H (R^2=-0.4889, small-world rebound at d_H=5 despite
monotone decay d_H=2->3->4) and N=1024 naive Euclidean Yukawa screening (m2=1.0 amplifies span),
while certifying 5.50x (N=512) to 10.02x (N=1024, z=+-3.70) super-additive cooperative three-field
dipole steering (0.000000 parity error, 0.0 triple leak).
Track C-17D achieves the first-ever 8/8 (N=4096 & dual N=8192) simultaneous G9+G12 sweep across
all 19 mirrors, completely curing Structural Obstruction #16 on S978@8k (lam_lf 4.371->1.008,
k_late 36.7->89.3, k2 0.323->0.783, lam2 0.0393->0.1687, W_mid 1.131->1.378), while honestly
exposing Structural Trade-off #17 (U2@8k lam_lf=0.673, R_C10=-0.4486 within 0.0014 of -0.45,
G11_sub narrowly below 4D on both 8k arms) and the ~10^240 cosmological volume gap.
