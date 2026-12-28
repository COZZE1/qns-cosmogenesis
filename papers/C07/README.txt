================================================================================
Cosmogenesis Paper 8 (C-7 V1 — Phase 7) Reproducibility & Dual-Engine Audit Kit
================================================================================
Title:  World's First Doubly-Unscaffolded 9/9 Nona-Grand-Slam via Self-Consistent
        Pure-Order Callan-Symanzik Mesoscale RG Running, Discrete Vacuum Einstein
        Flatness, and Retarded 4D Huygens Wave Propagation
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date:   2026-12-26 (Version 1.0)
Policy: QNS Standard B (three_plus_one_derived=false, einstein_equations_derived=false,
        nonlinear_spin2_graviton_derived=false; NEVER_AUTO_UPLOAD_TO_ZENODO)

1. QUICK CLEAN-ROOM VERIFICATION (ZERO WARNINGS / ZERO DEPENDENCIES)
--------------------------------------------------------------------
(a) Compile the 2048-bit C99+LAPACK engine (requires gcc + liblapack + libblas):
    gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror \
        c7_phase7_core.c -o libc7_phase7_core.so \
        /lib/x86_64-linux-gnu/liblapack.so.3 /lib/x86_64-linux-gnu/libblas.so.3 -lm

(b) Run the standalone zero-dependency Python 3 7-suite verifier (0-Diff):
    python3 -I -W error verify_c7_phase7_v1_20261226.py

(c) Verify the zero-import pure-Init Lean 4.37.1 formal kernel (17/17 EXIT 0):
    lean C7_Cosmogenesis_Phase7_Kernel_V1.lean

(d) Run the combined Dual-Engine Replay & Audit Harness:
    python3 -I -W error run_python_lean_c7_v1_20261226.py

2. FULL PRODUCTION REPLAY SCRIPTS (OPTIONAL — PRECOMPUTED CANONICAL JSONS INCLUDED)
-----------------------------------------------------------------------------------
- Track C-7A: python3 run_c7a_ninth_obstruction_and_rg_basin_20261226.py
              -> c7a_ninth_obstruction_rg_basin_20261226.json
- Track C-7B: python3 run_c7b_gr_mirror9_calibration_20261226.py
              -> c7b_gr_mirror9_calibration_20261226.json
- Track C-7C: python3 run_c7c_9of9_nona_grand_slam_n512_20261226.py
              -> c7c_9of9_nona_grand_slam_n512_20261226.json
- Track C-7D: python3 run_c7d_du_rg_n2048_and_fresh_mirror9_20261226.py
              -> c7d_du_rg_n2048_and_fresh_mirror9_20261226.json

3. VERIFIED CRYPTOGRAPHIC LOCKS
-------------------------------
- Python 3 SSOT Canonical SHA-256 : f7af45e46b0f4213cd3990d2d77c8de9668fcb53d8483b2f032156c1de258a42
- Global Max SJ Purity Error      : 2.10e-07 (< 1e-4 strict QNS ceiling)
- Global Max Acausal Leakage      : 0.0 across all 76 audited Mirror #9 solves
- Lean 4.37.1 Formal Kernel       : 17/17 public theorems EXIT 0 (0 imports, 0 warnings, 0 sorryAx)
================================================================================
