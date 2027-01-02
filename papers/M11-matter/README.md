# Matter-Origin Paper 11 (`M-11 V1`) — Self-Contained Reproducibility Supplement (2026-12-31)

**Author:** Nanjie Ma (ORCID: 0009-0002-4415-1209, `phoenix-mx@hotmail.com`)  
**Scope:** Consolidates Milestones **`D23`**, **`D24`**, and **`D25`** (`36` new zero-import pure-`Init` Lean 4.37.1 theorems -> **`365`** Track 2 `M-Series` / **`539`** Grand Dual-Track Total; `3/3` live zero-`inv_mm` C engines scaling up to $N = 8{,}192$ compiled under `gcc -Wall -Wextra -Werror`; `15/15` empirical gate checks `PASS`; all union `scope_boundary_flags` strictly `false`).

## Terminology Separation
All emergent causal orders (live $N = 4{,}096 \to 8{,}192$ C trajectories and public $N = 8{,}192$ `C17_U2_8k`) are generated strictly by **non-Markovian QNS Cover Dynamics** (transitive-reduction Hasse-cover selection at $\alpha_{\mathrm{cov}}^* = 1/2$, zero `inv_mm`, zero `rho_target`), explicitly distinct from Markovian CST Rideout–Sorkin CSG. External `MINK_4D_8k`, EdS, Regge–Wheeler/Kerr, and FRW serve strictly as external diagnostic benchmarks.

## Contents (`24` files)
- `verify_m11_all_20261231.py` — Pure-stdlib master clean-room verifier (`python3 -I -W error`)
- `M11_Master_DualEngine_Audit_20261231.json` — Combined dual-engine audit receipt & SHA-256 chain
- `README.md` — This manifest
- `d23/` (`7` files): C engine, empirical runner, SSOT JSON, 12-theorem Lean 4.37.1 kernel, isolated verifier, audit JSON, Technical Report
- `d24/` (`7` files): C engine (live $N=4{,}096$ + 1+1D time-domain RW/Kerr echo PDE), empirical runner, SSOT JSON, 12-theorem Lean 4.37.1 kernel, isolated verifier, audit JSON, Technical Report
- `d25/` (`7` files): C engine (live $N=8{,}192$ + overflow-proof hierarchical ET+CE Bayesian Evidence MC), empirical runner, SSOT JSON, 12-theorem Lean 4.37.1 kernel, isolated verifier, audit JSON, Technical Report

## One-Line Zero-Trust Clean-Room Verification
```bash
python3 -I -W error verify_m11_all_20261231.py
```
Requires only Python 3.10+ (stdlib only), `gcc`, and Lean 4.37.1 (`lean`).
