Cosmogenesis Paper 16 (C-15 V1 -- Phase 15) Reproducibility Supplement
======================================================================
Title: Signed Monotone Volume-Covariant Glaser-Surya CSRG (VCSRG45-SGN),
       Pure-Order Normalized Hasse-Laplacian Fiedler Connectivity, Exact
       4-Cycle Augmented Forman-Ricci Curvature & Heat-Kernel von Neumann
       Entropy (Mirror #17), Sub-Nyquist Impact-Parameter Falloff, 3-Scale
       Shapiro Delay & Asymmetric Binary-Lens Beam Steering, and
       Simultaneous Obstruction #14 + #15 Cure Through N=8192 (256x)
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-28
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C15_Phase15_SgnVCSRG45_Mirror17_ImpactLensing_N8192_Supplement_v1_20261228.zip)
-----------------------------------------------------------------------------------------------------
1.  c15_phase15_core.c                                            (8192-bit C99+LAPACK core: VCSRG45-SGN mode=45, Mirror #17 exact 4-cycle Forman-Ricci, Fiedler Laplacian & exact-nullspace deflated SLQ entropy, Track C-15C impact/Shapiro/binary steering)
2.  c15_common_20261228.py                                        (Shared 12-gate, sub-diamond QFT, Mirror #12-#17, locked VCSRG45-SGN, and binary-lens steering harness)
3.  screen_c15_phase0_20261228.py                                 (Phase-0 Obstruction #15 forensics, VCSRG45-SGN screening & canonical parameter lock)
4.  run_c15a_vcsrg45_study_20261228.py                            (Track C-15A generator: 4/4 0-bit C-14 compat, Obstruction #15 forensics, N=1024 head-to-head, N=512 12/12 restoration + M14-M17)
5.  c15a_vcsrg45_study_20261228.json
6.  run_c15b_mirror17_fiedler_forman_20261228.py                  (Track C-15B generator: Mirror #17 across 200 GR/flat/large-N realizations up to N=8192)
7.  c15b_mirror17_fiedler_forman_20261228.json
8.  run_c15c_impact_shapiro_binary_20261228.py                    (Track C-15C generator: NEAR/MID/FAR impact falloff, 3-scale Shapiro delay N=512->2048, 20-triplet L<->R binary-lens steering)
9.  c15c_impact_shapiro_binary_20261228.json
10. run_c15d_n8192_dualcure_uv_thaw_20261228.py                   (Track C-15D generator: 3-rep 4D N=4096, 3-seed UV N=4096, dual N=8192 S978 & U2 across all 17 mirrors)
11. c15d_n8192_dualcure_uv_thaw_20261228.json
12. verify_c15_phase15_v1_20261228.py                             (Standalone zero-dependency Python 3 verifier: 7/7 0-Diff + 8/8 negative mutation killgates)
13. C15_Phase15_V1_SSOT_20261228.json                             (Sealed SSOT canonical 0-Diff payload)
14. C15_Cosmogenesis_Phase15_Kernel_V1.lean                       (Zero-import pure-Init Lean 4.37.1 kernel: 48/48 public theorems EXIT 0)
15. run_python_lean_c15_v1_20261228.py                            (Dual-engine verification orchestrator)
16. C15_DualEngine_Verification_Report_20261228.json              (Sealed dual-engine audit report)
17. C15_Phase15_SgnVCSRG45_Mirror17_ImpactLensing_N8192_v1_20261228.tex  (LaTeX manuscript source)
18. C15_Zenodo_Metadata_v1_20261228.json                          (Holder-review Zenodo metadata)
19. README.txt                                                    (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; works with or without -fopenmp):
   gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror c15_phase15_core.c \
       -o libc15_phase15_core.so /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm
   (Note: set OPENBLAS_NUM_THREADS=1 when invoking LAPACK dsyev_ on multi-core hosts to avoid OpenBLAS thread oversubscription.)

2. Run Zero-Trust Dual-Engine Audit (Python 7/7 0-Diff + 8/8 killgates + Lean 4.37.1 48/48 EXIT 0):
   python3 -I -W error run_python_lean_c15_v1_20261228.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries remain strictly false:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Track C-15B certifies exact discrete Hasse-graph triangle-freeness, 4-cycle Causal 2-Diamond vs.
Spacelike W-Square Forman-Ricci curvature, normalized Laplacian Fiedler connectivity, and
heat-kernel von Neumann entropy (not continuum AQFT or Einstein field equations). Track C-15C's
monotonic impact-parameter lensing falloff, 3-scale discrete Shapiro delay, and exact L<->R
parity-reversing binary-lens beam steering are discrete causal-set scalar backreaction effects
and do NOT derive continuum GR null geodesic deflection (Delta_theta = 4GM/b) or
G_{mu nu} = 8 pi G T_{mu nu}. Track C-15D eliminates Obstruction #15 across 100% of UV-arm runs
(3/3 G9+G12 at N=4096; 6.05x k_late, 6.64x kappa2, 6.32x lambda_2, and first-ever N=8192 UV
Sub=T/T + G12=T on U2) while honestly documenting D1 R1@4k upper-side kappa2=1.716 (G12=F),
S978@8k marginal G10_sub=F (0.055), U2@8k mild bulk-Ricci margin R_C10=-0.497 (0.047 past -0.45,
G9=F), and the ~10^240 volume gap to observational cosmology.
