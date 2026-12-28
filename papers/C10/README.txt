Cosmogenesis Paper 11 (C-10 V1 — Phase 10) Reproducibility Supplement
====================================================================
Title: Adaptive-Smearing Mirror #9, Dimension-Gated Callan-Symanzik UV Thaw,
       Johnston Massive Scalar Linear Response (Mirror #12, 12/12 Dodeca Harness),
       and Doubly-Unscaffolded N=4096 to N=8192 (256x Volume) Scaling
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-27
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (22 files in C10_Supplement_v1_20261227.zip)
-----------------------------------------------------
1.  c10_phase10_core.c                                         (8192-bit C99 + LAPACK core engine, bit-exact PJ acceleration)
2.  c10_common_20261227.py                                     (Shared 12-gate, adaptive Mirror #9, gated CSRG & Mirror #12 harness)
3.  c10_mirror12_frozen_refs_20261227.json                     (Frozen flat MINK_2D..5D Mirror #12 reference vectors)
4.  screen_c10_eps_20261227.py                                 (Adaptive-eps flat calibration screen)
5.  screen_c10_gate_20261227.py                                (Disjoint 2-rep UV-seed gate parameter screen)
6.  run_c10a_adaptive_eps_n4096_rescue_20261227.py             (Track C-10A generator: adaptive-eps Mirror #9 rescue & replay)
7.  c10a_adaptive_eps_n4096_rescue_20261227.json
8.  run_c10b_gated_thaw_20261227.py                            (Track C-10B generator: dimension-gated UV thaw & 4D control, N=1024)
9.  c10b_gated_thaw_n1024_20261227.json
10. run_c10c_mirror12_calibration_20261227.py                  (Track C-10C generator: Mirror #12 15-spacetime GR & 12-gate N=512)
11. c10c_mirror12_calibration_20261227.json
12. run_c10d_n8192_scaling_20261227.py                         (Track C-10D generator: N=8192 256x scaling & multi-rep N=4096)
13. c10d_n8192_scaling_20261227.json
14. verify_c10_phase10_v1_20261227.py                          (Standalone zero-dep Python 3 verifier, 7/7 suites, 8/8 killgates)
15. verify_c10_phase10_v1_ssot_20261227.json                   (SSOT canonical 0-Diff payload)
16. C10_Cosmogenesis_Phase10_Kernel_V1.lean                    (Zero-import pure-Init Lean 4.37.1 kernel, 26/26 theorems)
17. run_python_lean_c10_v1_20261227.py                         (Dual-engine replay orchestrator)
18. dual_engine_audit_c10_v1_20261227.json                     (Sealed dual-engine audit JSON)
19. C10_Dual_Engine_Replay_Report_v1_20261227.md               (Human-readable audit report)
20. C10_Phase10_AdaptiveEps_GatedCSRG_Mirror12_N8192_v1_20261227.tex (LaTeX source)
21. C10_Zenodo_Metadata_v1_20261227.json                       (Holder-review Zenodo metadata)
22. README.txt                                                 (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; optional -fopenmp):
   gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror c10_phase10_core.c \
       -o libc10_phase10_core.so -l:liblapack.so.3 -l:libblas.so.3 -lm

2. Run Dual-Engine Verification (Python 7/7 0-Diff + Lean 4.37.1 26/26 EXIT 0):
   python3 -I -W error run_python_lean_c10_v1_20261227.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries are strictly retained:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Mirror #12 probes the retarded linear response of a massive test scalar under
the Johnston link propagator on a fixed causal set; it does NOT derive
gravitational dynamics, Einstein equations, or matter backreaction.
