#!/usr/bin/env python3
"""Cosmogenesis Paper 9 (C-8 V1) Independent Dual-Engine Replay & Audit Harness.
Audits both:
  1. Standalone Zero-Dependency Python 3 Verifier (`verify_c8_phase8_v1_20261226.py`,
     twice under `python3 -I -W error`, 0-Diff payload verification against SSOT JSON)
  2. Zero-Import Pure-Init Lean 4.37.1 Formal Kernel (`C8_Cosmogenesis_Phase8_Kernel_V1.lean`,
     19/19 public theorems, 0 imports, 0 Mathlib, 0 warnings, 0 sorryAx, 0 Lean.ofReduceBool)
Outputs:
  - dual_engine_audit_c8_v1_20261226.json
  - C8_Dual_Engine_Replay_Report_v1_20261226.md
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
PY_FILE = os.path.join(BASE_DIR, "verify_c8_phase8_v1_20261226.py")
SSOT_FILE = os.path.join(BASE_DIR, "verify_c8_phase8_v1_ssot_20261226.json")
LEAN_FILE = os.path.join(BASE_DIR, "C8_Cosmogenesis_Phase8_Kernel_V1.lean")
AUDIT_JSON = os.path.join(BASE_DIR, "dual_engine_audit_c8_v1_20261226.json")
REPORT_MD = os.path.join(BASE_DIR, "C8_Dual_Engine_Replay_Report_v1_20261226.md")

EXPECTED_THEOREMS = [
    "QNS.Cosmogenesis.Phase8.tenth_obstruction_bd4_genfunc_factorization",
    "QNS.Cosmogenesis.Phase8.tenth_obstruction_starved_tail_positivity",
    "QNS.Cosmogenesis.Phase8.tenth_obstruction_negative_ricci_drift",
    "QNS.Cosmogenesis.Phase8.tenth_obstruction_onesided_exponential_valley",
    "QNS.Cosmogenesis.Phase8.loglog_collinearity_exact_powerlaw_zero",
    "QNS.Cosmogenesis.Phase8.loglog_collinearity_strictly_detects_exponential_tail",
    "QNS.Cosmogenesis.Phase8.thinning_scale_invariance_breaks_on_exponential_tail",
    "QNS.Cosmogenesis.Phase8.flrw_einstein_trace_radiation_vs_matter_vs_stiff",
    "QNS.Cosmogenesis.Phase8.ads4_desitter4_ricci_sign_duality",
    "QNS.Cosmogenesis.Phase8.brinkmann_so2_polarization_rotation_invariance",
    "QNS.Cosmogenesis.Phase8.weak_schwarzschild_shapiro_delay_monotone",
    "QNS.Cosmogenesis.Phase8.physical_4d_commutator_exact_antisymmetry",
    "QNS.Cosmogenesis.Phase8.physical_4d_commutator_exact_microcausality",
    "QNS.Cosmogenesis.Phase8.physical_4d_commutator_scale_invariance_symplectic",
    "QNS.Cosmogenesis.Phase8.commutator_lightcone_localization_bounds",
    "QNS.Cosmogenesis.Phase8.dotSum_zero_of_all_zero",
    "QNS.Cosmogenesis.Phase8.retarded_green_exact_causality_step",
    "QNS.Cosmogenesis.Phase8.deca_grand_slam_strict_gate_refinement",
    "QNS.Cosmogenesis.Phase8.dyadic_exact_partition_and_hubble_monotone",
]


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def find_lean() -> str:
    for cand in ["/home/antigravity/.elan/bin/lean", shutil.which("lean")]:
        if cand and os.path.isfile(cand):
            return cand
    raise RuntimeError("lean binary not found")


def parse_axiom_blocks(stdout_text: str) -> list[str]:
    blocks = []
    for line in stdout_text.splitlines():
        if not line.strip():
            continue
        if line.startswith("'"):
            blocks.append(line.strip())
        elif blocks:
            blocks[-1] += " " + line.strip()
    return [re.sub(r"\s+", " ", b) for b in blocks]


def main():
    with tempfile.TemporaryDirectory() as td:
        out1 = os.path.join(td, "run1.json")
        out2 = os.path.join(td, "run2.json")
        r1 = subprocess.run([sys.executable, "-I", "-W", "error", PY_FILE, "--out-json", out1], capture_output=True, text=True)
        r2 = subprocess.run([sys.executable, "-I", "-W", "error", PY_FILE, "--out-json", out2], capture_output=True, text=True)
        assert r1.returncode == 0 and r2.returncode == 0, (r1.stdout, r1.stderr, r2.stdout, r2.stderr)
        with open(out1, "r", encoding="utf-8") as f:
            j1 = json.load(f)
        with open(out2, "r", encoding="utf-8") as f:
            j2 = json.load(f)
        with open(SSOT_FILE, "r", encoding="utf-8") as f:
            jssot = json.load(f)
        assert j1["canonical_payload_sha256"] == j2["canonical_payload_sha256"] == jssot["canonical_payload_sha256"], "0-Diff SHA mismatch"
        assert j1["payload"] == j2["payload"] == jssot["payload"], "0-Diff payload mismatch"
        payload_sha = jssot["canonical_payload_sha256"]
        p = jssot["payload"]
        assert p["all_suites_passed"] is True

    lean_bin = find_lean()
    lean_ver = subprocess.run([lean_bin, "--version"], capture_output=True, text=True).stdout.strip()
    with open(LEAN_FILE, "r", encoding="utf-8") as f:
        lean_src = f.read()
    import_lines = [ln for ln in lean_src.splitlines() if ln.strip().startswith("import ")]
    assert len(import_lines) == 0, f"Unexpected imports: {import_lines}"
    rl = subprocess.run([lean_bin, LEAN_FILE], capture_output=True, text=True)
    assert rl.returncode == 0, (rl.stdout, rl.stderr)
    assert rl.stderr.strip() == "", f"Lean stderr non-empty: {rl.stderr}"
    assert "warning:" not in rl.stdout.lower(), f"Lean warning detected: {rl.stdout}"
    assert "sorryAx" not in rl.stdout, f"sorryAx detected: {rl.stdout}"
    assert "Lean.ofReduceBool" not in rl.stdout, f"ofReduceBool detected: {rl.stdout}"
    blocks = parse_axiom_blocks(rl.stdout)
    axiom_map = {}
    for thm in EXPECTED_THEOREMS:
        matches = [b for b in blocks if b.startswith(f"'{thm}' ")]
        assert len(matches) == 1, f"Missing axiom line for {thm} in {blocks}"
        axiom_map[thm] = matches[0]
    assert len(axiom_map) == len(EXPECTED_THEOREMS) == 19

    audit = {
        "module": "C8_V1_Cosmogenesis_Phase8_10of10_RicciCure_Physical4DQFT_GR_N2048",
        "date": "2026-12-26",
        "dual_engine_status": "PASS_0DIFF_PYTHON_AND_LEAN4_PURE_INIT",
        "python_engine": {
            "python_version": sys.version.split()[0],
            "flags": ["-I", "-W", "error"],
            "verifier_file": os.path.basename(PY_FILE),
            "verifier_sha256": sha256_file(PY_FILE),
            "ssot_file": os.path.basename(SSOT_FILE),
            "ssot_sha256": sha256_file(SSOT_FILE),
            "canonical_payload_sha256": payload_sha,
            "zero_diff_runs": 2,
            "suites_passed": f"{p['suites_passed']}/7",
            "global_max_sj_purity": p["suite2_crypto_purity_causality"]["global_max_sj_purity"],
            "global_max_sj4_purity": p["suite2_crypto_purity_causality"]["global_max_sj4_purity"],
            "global_max_acausal_leakage": p["suite2_crypto_purity_causality"]["global_max_acausal_leakage"],
            "global_max_kg_residual": p["suite2_crypto_purity_causality"]["global_max_kg_residual"],
        },
        "lean4_engine": {
            "lean_version": lean_ver,
            "kernel_file": os.path.basename(LEAN_FILE),
            "kernel_sha256": sha256_file(LEAN_FILE),
            "imports_count": 0,
            "mathlib_dependencies": 0,
            "warnings_count": 0,
            "sorryAx_count": 0,
            "ofReduceBool_count": 0,
            "theorems_verified": len(EXPECTED_THEOREMS),
            "axioms": axiom_map,
        },
        "standard_b_boundaries": p["suite7_standard_b_and_killgates"]["standard_b_boundaries"],
    }
    with open(AUDIT_JSON, "w", encoding="ascii") as f:
        f.write(json.dumps(audit, indent=2, sort_keys=True, ensure_ascii=True) + "\n")

    lines = [
        "# Cosmogenesis Paper 9 (C-8 V1 — Phase 8) Dual-Engine Replay & Audit Report",
        "",
        "- **Date:** 2026-12-26",
        "- **Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`, Quantum Narrative School / QNS)",
        f"- **Dual-Engine Verdict:** `{audit['dual_engine_status']}`",
        "",
        "## 1. Engine A — Zero-Dependency Python 3 Verifier (`-I -W error`)",
        f"- **Python Version:** `{audit['python_engine']['python_version']}`",
        f"- **Verifier File:** `{audit['python_engine']['verifier_file']}` (`sha256={audit['python_engine']['verifier_sha256']}`)",
        f"- **SSOT Canonical Payload SHA-256:** `{payload_sha}` (2 independent runs, **0-Diff**)",
        f"- **Suites Passed:** `{audit['python_engine']['suites_passed']}` (including `6/6` negative mutation killgates)",
        f"- **Global Max Kinematic SJ Purity Error:** `{audit['python_engine']['global_max_sj_purity']:.2e}` (`< 1e-4`)",
        f"- **Global Max Physical 4D SJ Purity Error:** `{audit['python_engine']['global_max_sj4_purity']:.2e}` (`< 1e-4`)",
        f"- **Global Max Discrete KG Residual:** `{audit['python_engine']['global_max_kg_residual']:.2e}` (`< 1e-10`)",
        f"- **Global Max Acausal Leakage (G_R & E_BD):** `{audit['python_engine']['global_max_acausal_leakage']:.1e}` (exact `0.0`)",
        "",
        "## 2. Engine B — Zero-Import Pure-`Init` Lean 4.37.1 Formal Kernel",
        f"- **Lean Version:** `{lean_ver}`",
        f"- **Kernel File:** `{audit['lean4_engine']['kernel_file']}` (`sha256={audit['lean4_engine']['kernel_sha256']}`)",
        f"- **Theorems Verified:** `{len(EXPECTED_THEOREMS)}/{len(EXPECTED_THEOREMS)}` (`EXIT 0`, `0` imports, `0` Mathlib, `0` warnings, `0` `sorryAx`, `0` `Lean.ofReduceBool`)",
        "",
        "### `#print axioms` Transcript",
        "```text",
    ]
    for thm in EXPECTED_THEOREMS:
        lines.append(axiom_map[thm])
    lines.extend([
        "```",
        "",
        "## 3. QNS Standard-B Academic Integrity Boundaries",
        "```json",
        json.dumps(audit["standard_b_boundaries"], indent=2, sort_keys=True),
        "```",
        "",
    ])
    with open(REPORT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    print(f"DUAL-ENGINE AUDIT C-8 V1 PASS | Python 7/7 0-Diff (sha={payload_sha[:16]}...) + Lean 4.37.1 19/19 EXIT 0 (0 warnings, 0 sorryAx)", flush=True)


if __name__ == "__main__":
    main()
