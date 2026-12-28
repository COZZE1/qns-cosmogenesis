# QNS Cosmogenesis

Reproduction supplements for the Quantum Narrative School (QNS) cosmogenesis
papers C3–C14, the CP25 programme charter, and CP167 by Nanjie Ma (ORCID 0009-0002-4415-1209).

Each paper is published on Zenodo (preprint, open access, CC BY 4.0).
This repository mirrors the published supplement packages — C core,
Python generators and verifiers, Lean kernel, result JSON, and LaTeX
source where the supplement included it — so the code can be browsed
and rerun without unpacking Zenodo zips. PDFs are on Zenodo via the
DOIs below. Upload metadata files from the original packages are not
included; all other supplement files are byte-identical to the
published packages (see `MANIFEST.json` for SHA-256 hashes).

## Papers

| Paper | Directory | DOI |
|---|---|---|
| CP25 (charter, v1.3.2) | `papers/CP25/` | [10.5281/zenodo.25649226](https://zenodo.org/records/25649226) |
| CP167 | `papers/CP167/` | [10.5281/zenodo.25135882](https://zenodo.org/records/25135882) |
| C3 | `papers/C03/` | [10.5281/zenodo.25654871](https://zenodo.org/records/25654871) |
| C4 | `papers/C04/` | [10.5281/zenodo.25664819](https://zenodo.org/records/25664819) |
| C5 | `papers/C05/` | [10.5281/zenodo.25666317](https://zenodo.org/records/25666317) |
| C6 | `papers/C06/` | [10.5281/zenodo.25668071](https://zenodo.org/records/25668071) |
| C7 | `papers/C07/` | [10.5281/zenodo.25671704](https://zenodo.org/records/25671704) |
| C8 | `papers/C08/` | [10.5281/zenodo.25675407](https://zenodo.org/records/25675407) |
| C9 | `papers/C09/` | [10.5281/zenodo.25680472](https://zenodo.org/records/25680472) |
| C10 | `papers/C10/` | [10.5281/zenodo.25687910](https://zenodo.org/records/25687910) |
| C11 | `papers/C11/` | [10.5281/zenodo.25690686](https://zenodo.org/records/25690686) |
| C12 | `papers/C12/` | [10.5281/zenodo.25704177](https://zenodo.org/records/25704177) |
| C13 | `papers/C13/` | [10.5281/zenodo.25704255](https://zenodo.org/records/25704255) |
| C14 | `papers/C14/` | [10.5281/zenodo.25711496](https://zenodo.org/records/25711496) |

Earlier programme papers (Covkk, Triple Wall, RG Running) are on
Zenodo and listed at <https://www.q-n-s.com>. CP25's frozen v1.2 main
PDF and extras zip are on its Zenodo record; this repository carries
the v1.3.2 addendum source and verifier.

## Reproducing

Each paper directory contains its original `README.txt` with the exact
commands. In general: compile the C core with gcc (LAPACK/BLAS
required), run the Python generators/verifiers with
`python3 -I -W error`, and check the Lean kernel with Lean 4.37.1
via the `run_python_lean_*.py` harness where present. This is not
one-click: gcc, LAPACK/BLAS, and Lean must be installed first.

## Claim boundaries

These are preprints; external audit/reproduction is still outstanding.
The Python verifiers check dataset consistency and the Lean kernels
check algebraic/calibration identities — neither is a formal proof of
the emergence claims. As of C14:

- 12/12 gate results hold only at N=512 (C12: two models; C13: one
  model, no 13/13). C14's new controller scores 11/12 at N=512 — no
  new 12/12, no 13/13. At N=8192 the bulk-Ricci drift is cured
  (|R_C10| <= 0.2257 across the eight large-N trajectories; S978
  R = -0.22573, U2 R = -0.1162), but that is not a full gate pass
  at N=8192.
- `three_plus_one_derived=false`, `einstein_equations_derived=false`,
  `nonlinear_spin2_graviton_derived=false`,
  `continuum_4d_qft_derived=false`, `hawking_unruh_derived=false`.
- Continuum limit, matter coupling, Born rule, and a preregistered
  prediction remain open.

Some published supplement files contain historical package-governance
status strings (e.g. in README/SSOT files). They predate publication
and are superseded by the Zenodo records above; files are kept
byte-identical to the published packages for hash verifiability.

## License

CC BY 4.0 — see `LICENSE`. Same license as the Zenodo records.
