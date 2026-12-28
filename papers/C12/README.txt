Cosmogenesis Paper 13 (C-12 V1 -- Phase 12) Reproducibility Supplement
======================================================================
Title: Scale-Covariant Local Alexandrov Dimension Gating (SCOV_LOC_G35),
       Exact Discrete Causal-Set Green-Stokes / Cauchy-Cut Symplectic Flux
       Conservation (Mirror #14), Two-Source Retarded Matter Interference &
       Beyond-Halo Tidal Shear Audits, Multi-Seed N=4096 (128x) Cov(4,4)
       UV-to-IR Thaw, and First N=8192 (256x) Scale-Covariant Scaling
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)
Date: 2026-12-27
Status: READY_FOR_HOLDER_REVIEW (NEVER_AUTO_UPLOAD_TO_ZENODO)

Contents (19 files in C12_Phase12_ScaleCovariantGate_Mirror14_TwoSourceInterference_N4096UV_N8192_Supplement_v1_20261227.zip)
----------------------------------------------------------------------------------------------------------------------------
1.  c12_phase12_core.c                                         (8192-bit C99+LAPACK core: SCOV_LOC_G35, Mirror #14 Green-Stokes/Noether, two-source matter & Q_2 tidal shear)
2.  c12_common_20261227.py                                     (Shared 12-gate, sub-diamond QFT, Mirror #12/#13/#14, and two-source matter harness)
3.  screen_c12_phase0_20261227.py                              (Disjoint Phase-0 screen freezing SCOV_LOC_G35 window [0.25*vbar, 1.00*vbar] with caps [128,384])
4.  run_c12a_scov_gate_study_20261227.py                       (Track C-12A generator: 0-bit C-11 compat, Obstruction #12 mass-shell spectrum, N=1024 UV/4D & N=512 12-gate)
5.  c12a_scov_gate_study_20261227.json
6.  run_c12b_mirror14_conservation_20261227.py                 (Track C-12B generator: Mirror #14 exact Green-Stokes/Cauchy/Noether conservation across 198 GR/flat/emergent sets)
7.  c12b_mirror14_conservation_20261227.json
8.  run_c12c_twosource_and_tidal_20261227.py                   (Track C-12C generator: two-source retarded interference & dipole shielding, beyond-halo B_{>=2} & Q_2 shear)
9.  c12c_twosource_and_tidal_20261227.json
10. run_c12d_n4096_uv_and_n8192_scov_20261227.py               (Track C-12D generator: 3-rep 4D N=4096, 3-seed N=4096 Cov(4,4) UV-to-IR thaw, first N=8192 SCOV scaling)
11. c12d_n4096_uv_and_n8192_scov_20261227.json
12. verify_c12_phase12_v1_20261227.py                          (Standalone zero-dependency Python 3 verifier: 7/7 0-Diff + 8/8 negative mutation killgates)
13. C12_Phase12_V1_SSOT_20261227.json                          (Sealed SSOT canonical 0-Diff payload)
14. C12_Cosmogenesis_Phase12_Kernel_V1.lean                    (Zero-import pure-Init Lean 4.37.1 kernel: 32/32 public theorems EXIT 0)
15. run_python_lean_c12_v1_20261227.py                         (Dual-engine verification orchestrator)
16. C12_DualEngine_Verification_Report_20261227.json           (Sealed dual-engine audit report)
17. C12_Phase12_ScaleCovariantGate_Mirror14_TwoSourceInterference_N4096UV_N8192_v1_20261227.tex  (LaTeX manuscript source)
18. C12_Zenodo_Metadata_v1_20261227.json                       (Holder-review Zenodo metadata)
19. README.txt                                                 (This file)

Quick Clean-Room Verification Commands
--------------------------------------
1. Build 8192-bit C99 + LAPACK shared library (0 warnings; works with or without -fopenmp):
   gcc -O3 -march=native -fopenmp -shared -fPIC -Wall -Wextra -Werror c12_phase12_core.c \
       -o libc12_phase12_core.so -l:liblapack.so.3 -l:libblas.so.3 -lm

2. Run Zero-Trust Dual-Engine Audit (Python 7/7 0-Diff + 8/8 killgates + Lean 4.37.1 32/32 EXIT 0):
   python3 -I -W error run_python_lean_c12_v1_20261227.py

QNS Standard-B Academic Integrity
---------------------------------
All five conservative boundaries remain strictly false:
  three_plus_one_derived = false
  einstein_equations_derived = false
  nonlinear_spin2_graviton_derived = false
  continuum_4d_qft_derived = false
  hawking_unruh_derived = false
Track C-12B certifies exact discrete Green-Stokes / Cauchy-cut symplectic flux and
symmetric BD4 Noether conservation for scalar fields (not metric Bianchi / covariant
stress-energy conservation nabla^mu T_{mu nu} = 0). Track C-12C demonstrates two-source
retarded interference, repulsive dipole channel reopening, and beyond-halo multi-hop
backreaction, while honestly confirming even-parity Q_2 homogenization rather than a
signed spin-2 Weyl tidal shear.
