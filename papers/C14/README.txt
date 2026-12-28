Cosmogenesis Paper 15 (C-14 V1 -- Phase 14) Reproducibility Supplement
======================================================================
Title: Volume-Covariant Glaser-Surya Band-Stabilized Callan-Symanzik RG
       (VCSRG44-GS), Pure-Order Hasse-Laplacian Spectral Dimension Flow &
       Proper-Time Raychaudhuri Expansion (Mirror #16), Sub-Nyquist
       Two-Species Gravitational Lensing, Shapiro Delay & Cooperative
       Cross-Backreaction, and Bulk-Curvature-Stabilized Dual N=8192
       (256x) 4D / Cov(4,4) Scaling
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-28
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C14_Phase14_VCSRG44_Mirror16_ShapiroLensing_N8192_Supplement_v1_20261228.zip)
--------------------------------------------------------------------------------------------------
1.  c14_phase14_core.c                                         (8192-bit C99+LAPACK core: VCSRG44-GS mode=44, Mirror #16 Hasse-Laplacian & Raychaudhuri, Track C-14C Shapiro lensing)
2.  c14_common_20261228.py                                     (Shared 12-gate, sub-diamond QFT, Mirror #12-#16, VCSRG44-GS, and two-species lensing harness)
3.  screen_c14_phase0_20261228.py                              (Phase-0 Obstruction #14 forensics, VCSRG44-GS midpoint screening, Mirror #16 & lensing POC)
4.  run_c14a_vcsrg44_study_20261228.py                         (Track C-14A generator: 0-bit C-13 compat, BD4 5-lobe forensics, N=1024 head-to-head, N=512 12-gate + M14-M16)
5.  c14a_vcsrg44_study_20261228.json
6.  run_c14b_mirror16_spectral_raych_20261228.py               (Track C-14B generator: Mirror #16 across 200 GR/flat/large-N realizations up to N=8192)
7.  c14b_mirror16_spectral_raych_20261228.json
8.  run_c14c_shapiro_lensing_twospecies_20261228.py            (Track C-14C generator: 7-point monotonic lensing, Shapiro delay, 2x2 factorial cross-backreaction, 4-mass screening)
9.  c14c_shapiro_lensing_twospecies_20261228.json
10. run_c14d_n8192_curvstab_uv_thaw_20261228.py                (Track C-14D generator: 3-rep 4D N=4096, 3-seed UV N=4096, dual N=8192 S978 & U2 across all 16 mirrors)
11. c14d_n8192_curvstab_uv_thaw_20261228.json
12. verify_c14_phase14_v1_20261228.py                          (Standalone zero-dependency Python 3 verifier: 7/7 0-Diff + 8/8 negative mutation killgates)
13. C14_Phase14_V1_SSOT_20261228.json                          (Sealed SSOT canonical 0-Diff payload)
14. C14_Cosmogenesis_Phase14_Kernel_V1.lean                    (Zero-import pure-Init Lean 4.37.1 kernel: 42/42 public theorems EXIT 0)
15. run_python_lean_c14_v1_20261228.py                         (Dual-engine verification orchestrator)
16. C14_DualEngine_Verification_Report_20261228.json           (Sealed dual-engine audit report)
17. C14_Phase14_VCSRG44_Mirror16_ShapiroLensing_N8192_v1_20261228.tex  (LaTeX manuscript source)
18. C14_Zenodo_Metadata_v1_20261228.json                       (Holder-review Zenodo metadata)
19. README.txt                                                 (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; works with or without -fopenmp):
   gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror c14_phase14_core.c \
       -o libc14_phase14_core.so /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm

2. Run Zero-Trust Dual-Engine Audit (Python 7/7 0-Diff + 8/8 killgates + Lean 4.37.1 42/42 EXIT 0):
   python3 -I -W error run_python_lean_c14_v1_20261228.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries remain strictly false:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Track C-14B certifies exact discrete Hasse-link graph Laplacian spectral dimension flow and
Alexandrov proper-time Raychaudhuri expansion (not continuum AQFT or Einstein field equations).
Track C-14C's monotonic gravitational lensing capture (f_link = f_flux), finite-volume Shapiro
link-shortcut crossover, cooperative 2x2 cross-species backreaction, and sub-Nyquist 4-mass
screening ladder are discrete causal-set scalar backreaction effects and do NOT derive continuum
GR null geodesic deflection (Delta_theta = 4GM/b) or G_{mu nu} = 8 pi G T_{mu nu}. Track C-14D
eliminates Obstruction #14 across 8/8 large-N trajectories (|R_C10| <= 0.2257) and achieves the
first-ever N=8192 simultaneous G9+G12+G10_sub+M14-M16 pass on S978, while honestly documenting
C-14A N=512 11/12 G12 margin (kappa2=0.653) and Structural Obstruction #15 (UV-arm kappa2 and
H_LC softening on U1/U2/U3), plus the ~10^240 volume gap to observational cosmology.
