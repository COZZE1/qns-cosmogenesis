# Matter-Origin Paper 12 (`M-12 V1`) — Clean-Room Supplement Kit

**Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`, `phoenix-mx@hotmail.com`)  
**Date:** 2026-12-31  
**Milestones Consolidated:** `D26` + `D27` + `D28` (`36` new pure-`Init` Lean 4.37.1 theorems -> **`401` cumulative Track 2 `M-Series` / `575` grand dual-track total**)

## Contents (24 Source & SSOT Files, Zero Pre-Compiled Binaries)
- `d26/` (7 files): C engine, Lean 4.37.1 kernel (`12` theorems), Python empirical driver, isolated verifier, SSOT Results JSON, Audit JSON, Verdict Report.
- `d27/` (7 files): C engine, Lean 4.37.1 kernel (`12` theorems), Python empirical driver, isolated verifier, SSOT Results JSON, Audit JSON, Verdict Report.
- `d28/` (7 files): C engine, Lean 4.37.1 kernel (`12` theorems), Python empirical driver, isolated verifier, SSOT Results JSON, Audit JSON, Verdict Report.
- `verify_m12_all_20261231.py`: Pure-stdlib zero-trust master clean-room verifier.
- `M12_Master_DualEngine_Audit_20261231.json`: Master cryptographic audit receipt.
- `README.md`: This reproducibility guide.

## One-Command Blank-Directory Clean-Room Audit
Extract the supplement archive into any empty temporary directory and run:
```bash
python3 -I -W error verify_m12_all_20261231.py
```
This compiles all three zero-`inv_mm` C engines under `gcc -O3 -shared -fPIC -Wall -Wextra -Werror`, type-checks all `36/36` zero-import pure-`Init` Lean 4.37.1 theorems (`EXIT 0`), audits all `15/15` empirical gates and negative controls, confirms zero legacy terminology, and certifies all deduplicated union `scope_boundary_flags` strictly `false`.

## Terminology Discipline
All live emergent causal orders (`N = 4,096 -> 8,192 -> 16,384`) and public real-8k `C17_U2_8k` are grown strictly by **non-Markovian QNS Cover Dynamics** (transitive-reduction Hasse-cover selection at $\alpha_{\mathrm{cov}}^* = 1/2$, strictly zero `inv_mm` and zero `rho_target`), explicitly distinct from Markovian Rideout–Sorkin Classical Sequential Growth (CSG). Continuum Kerr/Teukolsky, QFT/SM, and FRW serve strictly as external diagnostic benchmarks.
