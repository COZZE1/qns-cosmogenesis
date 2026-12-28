Cosmogenesis Paper 14 (C-13 V1 -- Phase 13) Reproducibility Supplement
======================================================================
Title: Uncapped Multi-Scale Hybrid Dimension Gating (MSHYB_G35), Exact
       Mass-Invariant Peierls Commutator Identities & Celestial-Sphere
       Optical Weyl Shear (Mirror #15), Zero-Monopole Four-Source
       Beyond-Halo Quadrupole Tidal Shear, Two-Field Retarded Matter
       Mass Regimes, and Dual N=8192 (256x) 4D / Cov(4,4) UV-to-IR Scaling
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-27
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C13_Phase13_UncappedHybridGate_Mirror15_QuadrupoleShear_N8192UV_Supplement_v1_20261227.zip)
----------------------------------------------------------------------------------------------------------------
1.  c13_phase13_core.c                                         (8192-bit C99+LAPACK core: MSHYB_G35, Mirror #15 Peierls & Sky shear, 4-source quadrupole, two-field matter_mode=3)
2.  c13_common_20261227.py                                     (Shared 12-gate, sub-diamond QFT, Mirror #12-#15, quadrupole, and two-field harness)
3.  screen_c13_phase0_20261227.py                              (Phase-0 Obstruction #13 diagnosis, Mirror #15 GR check, and quadrupole POC)
4.  run_c13a_mshyb_gate_study_20261227.py                      (Track C-13A generator: 0-bit C-12 compat, Obstruction #13, N=1024 6/6 Pareto sweep, N=512 12/12 CSRG41)
5.  c13a_mshyb_gate_study_20261227.json
6.  run_c13b_mirror15_peierls_sky_20261227.py                  (Track C-13B generator: Mirror #15 across 198 GR/flat/emergent realizations up to N=8192)
7.  c13b_mirror15_peierls_sky_20261227.json
8.  run_c13c_quadrupole_and_twofield_20261227.py               (Track C-13C generator: zero-monopole 4-source quadrupole B>=2 shear & 3-regime two-field mass map)
9.  c13c_quadrupole_and_twofield_20261227.json
10. run_c13d_n8192_uncapped_and_uv_thaw_20261227.py            (Track C-13D generator: 3-rep 4D N=4096, 3-seed UV N=4096, dual N=8192 S978 & FIRST N=8192 UV U2)
11. c13d_n8192_uncapped_and_uv_thaw_20261227.json
12. verify_c13_phase13_v1_20261227.py                          (Standalone zero-dependency Python 3 verifier: 7/7 0-Diff + 8/8 negative mutation killgates)
13. C13_Phase13_V1_SSOT_20261227.json                          (Sealed SSOT canonical 0-Diff payload)
14. C13_Cosmogenesis_Phase13_Kernel_V1.lean                    (Zero-import pure-Init Lean 4.37.1 kernel: 36/36 public theorems EXIT 0)
15. run_python_lean_c13_v1_20261227.py                         (Dual-engine verification orchestrator)
16. C13_DualEngine_Verification_Report_20261227.json           (Sealed dual-engine audit report)
17. C13_Phase13_UncappedHybridGate_Mirror15_QuadrupoleShear_N8192UV_v1_20261227.tex  (LaTeX manuscript source)
18. C13_Zenodo_Metadata_v1_20261227.json                       (Holder-review Zenodo metadata)
19. README.txt                                                 (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; works with or without -fopenmp):
   gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror c13_phase13_core.c \
       -o libc13_phase13_core.so /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm

2. Run Zero-Trust Dual-Engine Audit (Python 7/7 0-Diff + 8/8 killgates + Lean 4.37.1 36/36 EXIT 0):
   python3 -I -W error run_python_lean_c13_v1_20261227.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries remain strictly false:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Track C-13B certifies exact discrete scalar Peierls commutator identities and pure-order
celestial-sphere optical Sachs Weyl shear (not continuum AQFT or Einstein field equations).
Track C-13C's signed beyond-halo quadrupole shear Q_+- is matter-induced scalar-interference
tidal shear (not vacuum dynamical spin-2 gravitons), and explicitly documents the discrete
lattice super-Nyquist mass resonance at m=2.0. Track C-13D cures Obstruction #13 gate
shutdown across 8/8 large-N trajectories while honestly retaining residual negative bulk-Ricci
drift (R_C10 = -0.496 on S978 8k, -0.605 on U2 8k) of the underlying CSRG41 controller.
