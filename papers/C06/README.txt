Cosmogenesis Paper 7 (C-6 V1) — Complete Reproducibility & Dual-Engine Audit Kit
================================================================================
Title:   World's First Doubly-Unscaffolded 8/8 Octa-Grand-Slam via Dyadic-Density
         Interval Smoothness, Exact Rank-1 Pauli-Jordan Trace-4 Recurrence, and
         Pure-Order Scaling to N=2048
Author:  Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date:    2026-12-26 (Version 1.0)
Policy:  QNS Standard B (strictly retains three_plus_one_derived = false and
         documents the Seventh & Eighth Structural Obstructions honestly).

Contents of C6_Supplement_v1_20261226.zip (19 files)
----------------------------------------------------
1. Core 2048-Bit Bit-Deterministic C99+LAPACK Engine & Shared Evaluator:
   - c6_phase6_core.c
     Compile (0 warnings):
       gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror \
           c6_phase6_core.c -o libc6_phase6_core.so \
           /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm
   - c6_common_20261226.py

2. Four Production Track Scripts & Cryptographically Sealed Canonical JSON Datasets:
   - run_c6a_kernelfree_8of8_n512_20261226.py        -> c6a_kernelfree_8of8_n512_20261226.json
   - run_c6b_doubly_unscaffolded_8of8_n512_20261226.py -> c6b_doubly_unscaffolded_8of8_n512_20261226.json
   - run_c6c_dyadic_n1024_cov44_thaw_8of8_20261226.py -> c6c_dyadic_n1024_cov44_thaw_8of8_20261226.json
   - run_c6d_du_n2048_and_full_mirror8_20261226.py   -> c6d_du_n2048_and_full_mirror8_20261226.json

3. Dual-Engine Formal Verification Suite (Zero-Dependency Python 3 + Pure-Init Lean 4):
   - verify_c6_phase6_v1_20261226.py                 (7/7 suites, exact Q proofs + crypto + empirical + 5/5 killgates)
   - verify_c6_phase6_v1_ssot_20261226.json          (SSOT canonical payload & SHA-256 lock)
   - C6_Cosmogenesis_Phase6_Kernel_V1.lean           (14/14 theorems, 0 imports, 0 Mathlib, 0 warnings, 0 sorryAx)
   - run_python_lean_c6_v1_20261226.py               (Automated dual-engine replay harness)
   - dual_engine_audit_c6_v1_20261226.json           (Machine-readable dual-engine audit receipt)
   - C6_Dual_Engine_Replay_Report_v1_20261226.md     (Human-readable replay report)

4. Manuscript Source & Metadata:
   - C6_Phase6_8of8_Dyadic_Rank1PJ_DU_N2048_v1_20261226.tex (11-page preprint, 2 dual-panel TikZ figures)
   - C6_Zenodo_Metadata_v1_20261226.json             (READY_FOR_HOLDER_REVIEW)
   - README.txt

Quick Clean-Room Replay Instructions
------------------------------------
1. Verify pure-Python 7/7 0-Diff + Lean 4.37.1 14/14 EXIT 0:
     python3 -I -W error run_python_lean_c6_v1_20261226.py
2. Verify C99 2048-bit engine compiles cleanly with -Wall -Wextra -Werror:
     gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror \
         c6_phase6_core.c -o libc6_phase6_core.so \
         /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm
3. Recompile LaTeX preprint (3 passes, 0 warning / 0 overfull / 0 underfull):
     pdflatex C6_Phase6_8of8_Dyadic_Rank1PJ_DU_N2048_v1_20261226.tex
