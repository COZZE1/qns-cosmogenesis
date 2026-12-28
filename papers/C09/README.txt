Cosmogenesis Paper 10 (C-9 V1 — Phase 9) Reproducibility Supplement
===================================================================
Title: World's First Doubly-Unscaffolded 11/11 Undeca-Grand-Slam, Physical 4D
       Sorkin-Johnston Nested-Diamond Area Law & Rindler Horizon Spectrum,
       Cov(4,4) UV-to-IR Memory Erasure, and Scale-Invariant / Self-Running
       N=4096 (128x Volume) Scaling
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-26
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C9_Supplement_v1_20261226.zip)
----------------------------------------------------
1.  c9_phase9_core.c                                         (4096-bit C99 + LAPACK core engine)
2.  c9_common_20261226.py                                    (Shared 11-gate, Mirror #11 & GR/Rindler harness)
3.  run_c9a_eleventh_obstruction_and_csrg_20261226.py        (Track C-9A generator: 11th Obstruction & CSRG, N=1024)
4.  c9a_eleventh_obstruction_and_csrg_n1024_20261226.json
5.  run_c9b_gr_mirror11_calibration_20261226.py              (Track C-9B generator: 16 GR spacetimes & Rindler)
6.  c9b_gr_rindler_mirror11_calibration_20261226.json
7.  run_c9c_11of11_undeca_grand_slam_and_uvthaw_20261226.py  (Track C-9C generator: 11/11 N=512 reps=8 & UV->IR thaw)
8.  c9c_11of11_undeca_grand_slam_and_uvthaw_20261226.json
9.  run_c9d_n4096_scaling_and_fresh_11mirror_20261226.py     (Track C-9D generator: N=2048, N=4096 & 6-rep fresh)
10. c9d_n4096_scaling_and_fresh_11mirror_20261226.json
11. verify_c9_phase9_v1_20261226.py                          (Standalone zero-dep Python 3 verifier)
12. verify_c9_phase9_v1_ssot_20261226.json                   (SSOT canonical 0-Diff payload)
13. C9_Cosmogenesis_Phase9_Kernel_V1.lean                    (Zero-import pure-Init Lean 4.37.1 kernel)
14. run_python_lean_c9_v1_20261226.py                        (Dual-engine replay orchestrator)
15. dual_engine_audit_c9_v1_20261226.json                    (Sealed dual-engine audit JSON)
16. C9_Dual_Engine_Replay_Report_v1_20261226.md              (Human-readable audit report)
17. C9_Phase9_11of11_AreaLaw4D_Horizons_N4096_UVThaw_v1_20261226.tex (LaTeX source)
18. C9_Zenodo_Metadata_v1_20261226.json                      (Holder-review Zenodo metadata)
19. README.txt                                               (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 4096-bit C99 + LAPACK shared library (0 warnings; optional -fopenmp):
   gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror c9_phase9_core.c \
       -o libc9_phase9_core.so -l:liblapack.so.3 -l:libblas.so.3 -lm

2. Run Dual-Engine Verification (Python 7/7 0-Diff + Lean 4.37.1 23/23 EXIT 0):
   python3 -I -W error run_python_lean_c9_v1_20261226.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries are strictly retained:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
