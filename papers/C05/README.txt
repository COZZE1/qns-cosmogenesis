Cosmogenesis Paper 6 (C-5 V1) — Complete Reproducibility & Dual-Engine Audit Kit
================================================================================
Title:   Doubly-Unscaffolded 7/7 Super-Grand-Slam Emergence Under 1-Parameter
         Intrinsic de Sitter Hubble Cosmology, Zero-Bleed Callan-Symanzik Basins
         to N=2048, and Mirror #8 Brightwell-Gregory Geodesic and Pauli-Jordan
         Weyl Fingerprinting
Author:  Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date:    2026-12-26 (Version 1.0)
Policy:  QNS Standard B (strictly retains three_plus_one_derived = false,
         mirror8_combined_n512_4d_nearest = false,
         n1024_pureorder_subdiamond_drift_open = true, and
         fixed_eps025_boundary_r2_gap_open = true).

Contents of C5_Supplement_v1_20261226.zip (18 files)
----------------------------------------------------
1. Core 2048-Bit C99+LAPACK Engine:
   - c5_phase5_core.c
     Compile (0 warnings):
       gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror \
           c5_phase5_core.c -o libc5_phase5_core.so \
           /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm

2. Four Production Track Scripts & Cryptographically Sealed Canonical JSON Datasets:
   - run_c5a_kernelfree_7of7_n512_20261226.py -> c5a_kernelfree_7of7_n512_20261226.json
   - run_c5b_doubly_unscaffolded_hubble_7of7_20261226.py -> c5b_doubly_unscaffolded_hubble_7of7_20261226.json
   - run_c5c_zerobleed_cs_and_cov44_du_thaw_20261226.py -> c5c_zerobleed_cs_and_cov44_du_thaw_20261226.json
   - run_c5d_n2048_scaling_and_mirror8_geodesic_20261226.py -> c5d_n2048_scaling_and_mirror8_geodesic_20261226.json

3. Dual-Engine Formal Verification Suite (Zero-Dependency Python 3 + Pure-Init Lean 4):
   - verify_c5_phase5_v1_20261226.py           (7/7 suites, exact Q proofs + crypto + empirical + 5/5 killgates)
   - verify_c5_phase5_v1_ssot_20261226.json   (SSOT canonical_payload_sha256: 5b4a4504885a9ebc...)
   - C5_Cosmogenesis_Phase5_Kernel_V1.lean    (14/14 theorems, 0 imports, 0 Mathlib, 0 warnings, 0 sorryAx)
   - run_python_lean_c5_v1_20261226.py        (Automated dual-engine replay harness)
   - dual_engine_audit_c5_v1_20261226.json    (Machine-readable dual-engine audit receipt)
   - C5_Dual_Engine_Replay_Report_v1_20261226.md (Human-readable replay report)

4. Manuscript Source & Metadata:
   - C5_Phase5_7of7_PureOrder_Hubble_N2048_GeodesicMirror_v1_20261226.tex (11-page preprint, 2 dual-panel TikZ figures)
   - C5_Zenodo_Metadata_v1_20261226.json      (READY_FOR_HOLDER_REVIEW)
   - README.txt

Quick Clean-Room Replay Instructions
------------------------------------
1. Verify pure-Python 7/7 0-Diff + Lean 4.37.1 14/14 EXIT 0:
     python3 -I -W error run_python_lean_c5_v1_20261226.py
2. Verify C99 2048-bit engine compiles cleanly with -Wall -Wextra -Werror:
     gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror \
         c5_phase5_core.c -o libc5_phase5_core.so \
         /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm
3. Recompile LaTeX preprint (3 passes, 0 warning / 0 overfull / 0 underfull):
     pdflatex C5_Phase5_7of7_PureOrder_Hubble_N2048_GeodesicMirror_v1_20261226.tex
