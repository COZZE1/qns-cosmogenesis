# QNS Cosmogenesis

Reproduction supplements for the Quantum Narrative School (QNS) cosmogenesis
papers C3–C17, C23 and C24, Matter-Origin Papers 1–14 (M-1–M-14), the CP25 programme charter, and CP167 by Nanjie Ma (ORCID 0009-0002-4415-1209).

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
| C15 | `papers/C15/` | [10.5281/zenodo.25727131](https://zenodo.org/records/25727131) |
| C16 | `papers/C16/` | [10.5281/zenodo.25745831](https://zenodo.org/records/25745831) |
| C17 | `papers/C17/` | [10.5281/zenodo.25746071](https://zenodo.org/records/25746071) |
| M-1 Matter-Origin | `papers/M1-matter/` | [10.5281/zenodo.25794174](https://zenodo.org/records/25794174) |
| M-2 | `papers/M2-matter/` | [10.5281/zenodo.25799490](https://zenodo.org/records/25799490) |
| M-3 | `papers/M3-matter/` | [10.5281/zenodo.25806324](https://zenodo.org/records/25806324) |
| M-4 | `papers/M4-matter/` | [10.5281/zenodo.25820196](https://zenodo.org/records/25820196) |
| M-5 | `papers/M5-matter/` | [10.5281/zenodo.25821711](https://zenodo.org/records/25821711) |
| M-6 | `papers/M6-matter/` | [10.5281/zenodo.25823644](https://zenodo.org/records/25823644) |
| M-7 | `papers/M7-matter/` | [10.5281/zenodo.25827757](https://zenodo.org/records/25827757) |
| M-8 | `papers/M8-matter/` | [10.5281/zenodo.25827913](https://zenodo.org/records/25827913) |
| M-9 | `papers/M9-matter/` | [10.5281/zenodo.25831445](https://zenodo.org/records/25831445) |
| M-10 | `papers/M10-matter/` | [10.5281/zenodo.25834343](https://zenodo.org/records/25834343) |
| M-11 | `papers/M11-matter/` | [10.5281/zenodo.25887564](https://zenodo.org/records/25887564) |
| M-12 | `papers/M12-matter/` | [10.5281/zenodo.25887679](https://zenodo.org/records/25887679) |
| M-13 | `papers/M13-matter/` | [10.5281/zenodo.25898036](https://zenodo.org/records/25898036) |
| M-14 | `papers/M14-matter/` | [10.5281/zenodo.25898237](https://zenodo.org/records/25898237) |
| C23 | `papers/C23/` | [10.5281/zenodo.25806147](https://zenodo.org/records/25806147) |
| C24 | `papers/C24/` | [10.5281/zenodo.25891452](https://zenodo.org/records/25891452) |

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
the emergence claims. As of C17:

- 12/12 gate results hold only at N=512 (C12: two models; C13: one
  model; C15: restored, 8 reps; C16/C17: retained, 8 reps; no 13/13).
  C14's controller scored 11/12 at N=512. C16 reaches zero-deficit
  N=8192 on the UV arm only, while the 4D arm fails all four gates
  (Structural Obstruction #16). C17 cures Obstruction #16 and both
  arms pass the main N=8192 gates, but G11_sub fails on both arms
  and U2 is within 0.0014 of the G9 threshold
  (dual_arm_zero_deficit=false).
- `three_plus_one_derived=false`, `einstein_equations_derived=false`,
  `nonlinear_spin2_graviton_derived=false`,
  `continuum_4d_qft_derived=false`, `hawking_unruh_derived=false`.
- Continuum limit, unconditional Einstein/matter derivation, Born rule,
  246 GeV absolute scale, dual-arm scaling closure (C23), and a
  preregistered prediction remain open. M-8 is a conditional
  Einstein-equation closure, not an unconditional derivation. M-9
  (Page curves/Kerr/frame-dragging/dark energy/falsification matrix)
  has 27/27 derived flags false; conditional/benchmark checks only. M-10
  (Boltzmann ISW/S8, Kerr echoes, live 8192 attractor, flavored
  leptogenesis, SGWB/UV fixed point, ten-sector falsification) has
  19/19 derived flags false; scaling closure not claimed.

Some published supplement files contain historical package-governance
status strings (e.g. in README/SSOT files). They predate publication
and are superseded by the Zenodo records above; files are kept
byte-identical to the published packages for hash verifiability.

## License

CC BY 4.0 — see `LICENSE`. Same license as the Zenodo records.
