Cosmogenesis Paper 5 (C-4 V1) — Complete Reproducibility & Dual-Engine Audit Kit
================================================================================
Title:   100% Kernel-Free 6/6 Pure-Order 4D-Like Emergence to N=512, Unclamped
         Callan-Symanzik RG Fixed Points, Paper-1 Cov(4,4) UV-to-4D-IR Thaw,
         N=1024 Continuum Scaling, and Sorkin-Yazdi Area-Law Fingerprinting
Author:  Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date:    2026-12-26 (Version 1.0)
Policy:  QNS Standard B (strictly retains three_plus_one_derived = false,
         hubble_6of6_achieved = false, kf_mirror7_4d_nearest = false, and
         global_boundary_r2_gap_open = true).

Contents of C4_Supplement_v1_20261226.zip (18 files)
----------------------------------------------------
1. Core 1024-Bit C99+LAPACK Engine:
   - c4_phase4_core.c
     Compile (0 warnings):
       gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror \
           c4_phase4_core.c -o libc4_phase4_core.so \
           /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm

2. Four Production Track Scripts & Cryptographically Sealed Canonical JSON Datasets:
   - run_c4a_kernelfree_6of6_n512_20261226.py  -> c4a_kernelfree_6of6_n512_20261226.json
   - run_c4b_callan_symanzik_fixedpoint_20261226.py -> c4b_callan_symanzik_fixedpoint_20261226.json
   - run_c4c_hubble_and_cov44_uv_ir_thaw_20261226.py -> c4c_hubble_and_cov44_uv_ir_thaw_20261226.json
   - run_c4d_n1024_scaling_and_area_law_20261226.py -> c4d_n1024_scaling_and_area_law_20261226.json

3. Dual-Engine Formal Verification Suite (Zero-Dependency Python 3 + Pure-Init Lean 4):
   - verify_c4_phase4_v1_20261226.py           (7/7 suites, exact Q proofs + crypto + empirical + 5/5 killgates)
   - verify_c4_phase4_v1_ssot_20261226.json   (SSOT canonical_payload_sha256: 01e9fe0151b99f2c...)
   - C4_Cosmogenesis_Phase4_Kernel_V1.lean    (12/12 theorems, 0 imports, 0 Mathlib, 0 warnings, 0 sorryAx)
   - run_python_lean_c4_v1_20261226.py        (Automated dual-engine replay harness)
   - dual_engine_audit_c4_v1_20261226.json    (Machine-readable dual-engine audit receipt)
   - C4_Dual_Engine_Replay_Report_v1_20261226.md (Human-readable replay report)

4. Manuscript Source & Metadata:
   - C4_KernelFree_CallanSymanzik_N1024_AreaLaw_v1_20261226.tex (11-page preprint, 2 dual-panel TikZ figures)
   - C4_Zenodo_Metadata_v1_20261226.json      (READY_FOR_HOLDER_REVIEW)
   - README.txt

Quick Clean-Room Replay Instructions
------------------------------------
1. Verify pure-Python 7/7 0-Diff + Lean 4.37.1 12/12 EXIT 0:
     python3 -I -W error run_python_lean_c4_v1_20261226.py
2. Verify C99 engine compiles cleanly with -Wall -Wextra -Werror:
     gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror \
         c4_phase4_core.c -o libc4_phase4_core.so \
         /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm
3. Recompile LaTeX preprint (3 passes, 0 warning / 0 overfull / 0 underfull):
     pdflatex C4_KernelFree_CallanSymanzik_N1024_AreaLaw_v1_20261226.tex
