Cosmogenesis Paper 9 (C-8 V1 — Phase 8) Reproducibility Supplement
==================================================================
Title: World's First Doubly-Unscaffolded 10/10 Deca-Grand-Slam, Physical 4D
       Sorkin-Johnston QFT Vacuum, Expanded 15-Spacetime GR Calibration, and
       Pure-Order N=2048 Bulk Ricci Cure
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-26
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C8_Supplement_v1_20261226.zip)
----------------------------------------------------
1.  c8_phase8_core.c                                      (2048-bit C99 + LAPACK core engine)
2.  c8_common_20261226.py                                 (Shared 10-gate & GR/Mirror #10 harness)
3.  run_c8a_tenth_obstruction_and_ricci_cure_20261226.py  (Track C-8A generator, N=1024)
4.  c8a_tenth_obstruction_and_ricci_cure_n1024_20261226.json
5.  run_c8b_gr_mirror10_calibration_20261226.py           (Track C-8B generator, 15 GR spacetimes)
6.  c8b_gr_mirror10_calibration_20261226.json
7.  run_c8c_10of10_deca_grand_slam_n512_20261226.py       (Track C-8C generator, 10/10 N=512 reps=8)
8.  c8c_10of10_deca_grand_slam_n512_20261226.json
9.  run_c8d_ricci_cured_du_n2048_and_fresh_10mirror_20261226.py (Track C-8D N=2048 & 6-rep fresh)
10. c8d_ricci_cured_du_n2048_and_fresh_10mirror_20261226.json
11. verify_c8_phase8_v1_20261226.py                       (Standalone zero-dep Python 3 verifier)
12. verify_c8_phase8_v1_ssot_20261226.json                (SSOT canonical 0-Diff payload)
13. C8_Cosmogenesis_Phase8_Kernel_V1.lean                 (Zero-import pure-Init Lean 4.37.1 kernel)
14. run_python_lean_c8_v1_20261226.py                     (Dual-engine replay orchestrator)
15. dual_engine_audit_c8_v1_20261226.json                 (Sealed dual-engine audit JSON)
16. C8_Dual_Engine_Replay_Report_v1_20261226.md           (Human-readable audit report)
17. C8_Phase8_10of10_RicciCure_Physical4DQFT_GR_N2048_v1_20261226.tex (LaTeX source)
18. C8_Zenodo_Metadata_v1_20261226.json                   (Holder-review Zenodo metadata)
19. README.txt                                            (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build C99 + LAPACK shared library (0 warnings):
   gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror c8_phase8_core.c \
       -o libc8_phase8_core.so -l:liblapack.so.3 -l:libblas.so.3 -lm

2. Run Dual-Engine Verification (Python 7/7 0-Diff + Lean 4.37.1 19/19 EXIT 0):
   python3 -I -W error run_python_lean_c8_v1_20261226.py

QNS Standard-B Academic Integrity
---------------------------------
All four conservative boundaries are strictly retained:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
