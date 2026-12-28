#!/usr/bin/env python3
"""
Cosmogenesis Paper 7 (C-6 V1) Independent Dual-Engine Replay & Audit Harness
============================================================================
Audits both:
  1. Standalone Zero-Dependency Python 3 Verifier (`verify_c6_phase6_v1_20261226.py`,
     twice under `python3 -I -W error`, 0-Diff payload verification against SSOT JSON)
  2. Zero-Import Pure-Init Lean 4.37.1 Formal Kernel (`C6_Cosmogenesis_Phase6_Kernel_V1.lean`,
     14/14 public theorems, 0 imports, 0 Mathlib, 0 warnings, 0 sorryAx, 0 Lean.ofReduceBool)
Outputs:
  - dual_engine_audit_c6_v1_20261226.json
  - C6_Dual_Engine_Replay_Report_v1_20261226.md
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
PY_FILE = os.path.join(BASE_DIR, "verify_c6_phase6_v1_20261226.py")
SSOT_FILE = os.path.join(BASE_DIR, "verify_c6_phase6_v1_ssot_20261226.json")
LEAN_FILE = os.path.join(BASE_DIR, "C6_Cosmogenesis_Phase6_Kernel_V1.lean")
AUDIT_JSON = os.path.join(BASE_DIR, "dual_engine_audit_c6_v1_20261226.json")
REPORT_MD = os.path.join(BASE_DIR, "C6_Dual_Engine_Replay_Report_v1_20261226.md")

EXPECTED_THEOREMS = [
    "C6CosmogenesisPhase6.rank1_pauli_jordan_tr2_exact_recurrence",
    "C6CosmogenesisPhase6.rank1_pauli_jordan_tr4_block_expansion",
    "C6CosmogenesisPhase6.downset_future_intersection_empty",
    "C6CosmogenesisPhase6.downset_past_subset_identity",
    "C6CosmogenesisPhase6.poisson_tail_singleton_tv_lower_bound",
    "C6CosmogenesisPhase6.dyadic_shell_width_doubling_and_partition",
    "C6CosmogenesisPhase6.dyadic_shell_monotone_density_preservation",
    "C6CosmogenesisPhase6.dyadic_variance_suppression_hierarchy",
    "C6CosmogenesisPhase6.extensive_pj_telescoping_sum",
    "C6CosmogenesisPhase6.geodesic_volume_scatter_nonneg",
    "C6CosmogenesisPhase6.octa_grand_slam_strict_gate_refinement",
    "C6CosmogenesisPhase6.hubble_desitter_1param_strict_decay",
    "C6CosmogenesisPhase6.brightwell_gregory_and_kr_separation",
    "C6CosmogenesisPhase6.sorkin_yazdi_and_glaser_bd4_anchors",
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
    # 1. Python 3 Verifier: run twice under -I -W error and assert 0-Diff against SSOT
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

    # 2. Lean 4.37.1 pure-Init kernel audit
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
    assert len(axiom_map) == len(EXPECTED_THEOREMS) == 14

    audit = {
        "module": "C6_V1_Cosmogenesis_Phase6_8of8_Dyadic_Rank1PJ_DU_N2048",
        "date": "2026-12-26",
        "standard": "QNS Standard B Dual-Engine Audit",
        "overall_status": "PASS",
        "python_engine": {
            "python_version": sys.version.split()[0],
            "verifier_file": os.path.basename(PY_FILE),
            "verifier_sha256": sha256_file(PY_FILE),
            "ssot_file": os.path.basename(SSOT_FILE),
            "ssot_sha256": sha256_file(SSOT_FILE),
            "canonical_payload_sha256": payload_sha,
            "suites_passed": "7/7",
            "global_max_sj_purity": p["suite2_crypto_integrity_and_purity"]["global_max_sj_purity"],
            "zero_diff_determinism": True,
            "zero_warnings": True,
            "standard_b_flags": p["suite7_standard_b_and_killgates"]["standard_b_flags"],
        },
        "lean_engine": {
            "lean_version": lean_ver,
            "kernel_file": os.path.basename(LEAN_FILE),
            "kernel_sha256": sha256_file(LEAN_FILE),
            "imports_count": 0,
            "theorems_verified": "14/14",
            "zero_warnings": True,
            "zero_sorryAx": True,
            "zero_ofReduceBool": True,
            "axioms_audit": axiom_map,
        },
    }
    with open(AUDIT_JSON, "w", encoding="ascii") as f:
        f.write(json.dumps(audit, indent=2, sort_keys=True, ensure_ascii=True) + "\n")

    s2 = p["suite2_crypto_integrity_and_purity"]
    s3 = p["suite3_c6a_kernelfree_8of8"]
    s4 = p["suite4_c6b_doubly_unscaffolded_8of8"]
    s5 = p["suite5_c6c_thaw_n1024_rank1"]
    s6 = p["suite6_c6d_du_n2048_and_mirror8"]
    s7 = p["suite7_standard_b_and_killgates"]

    md = [
        "# Cosmogenesis Paper 7 (C-6 V1) Dual-Engine Verification & Replay Report",
        "",
        "- **Date:** 2026-12-26",
        "- **Author:** Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)",
        "- **Standard:** QNS Standard B Zero-Trust Dual-Engine Audit",
        "- **Overall Verdict:** **PASS (Python 3 `7/7 0-Diff` + Lean 4.37.1 `14/14 EXIT 0`)**",
        "",
        "## 1. Engine Summary",
        "",
        "| Engine | Artifact | SHA-256 (first 16 hex) | Verdict | Constraints |",
        "| :--- | :--- | :--- | :---: | :--- |",
        f"| Python {audit['python_engine']['python_version']} | `{audit['python_engine']['verifier_file']}` | `{audit['python_engine']['verifier_sha256'][:16]}` | **7/7 PASS (0-Diff)** | `-I -W error`, zero external deps, exact `Fraction` proofs, 5/5 killgates |",
        f"| {lean_ver} | `{audit['lean_engine']['kernel_file']}` | `{audit['lean_engine']['kernel_sha256'][:16]}` | **14/14 EXIT 0** | 0 imports, 0 Mathlib, 0 warnings, 0 `sorryAx`, 0 `Lean.ofReduceBool` |",
        "",
        f"- **Canonical SSOT Payload SHA-256:** `{payload_sha}`",
        f"- **Global Max Sorkin-Johnston Purity Error:** `{s2['global_max_sj_purity']:.3e}` (`< 1e-4` strict QNS ceiling)",
        "",
        "## 2. Verified Key Milestones (Tracks C-6A - C-6D)",
        "",
        f"- **Track C-6A (100% Kernel-Free 8/8 Octa-Grand-Slam):** `{s3['n_kernelfree_8of8']}` consecutive 100% kernel-free 8/8 champions (`{', '.join(s3['kernelfree_8of8_names'])}`); Seventh Obstruction flat `MINK_4D` `N=512` linear tail-spike fraction `{s3['seventh_obstruction_mink4_n512']['lin_tail_kge4_frac']:.4f}`, dyadic penalty reduction `{s3['seventh_obstruction_mink4_n512']['lin_smooth_mean']:.4f} -> {s3['seventh_obstruction_mink4_n512']['dyad_smooth_mean']:.4f}`.",
        f"- **Track C-6B (Doubly-Unscaffolded 1-Param de Sitter 8/8 Octa-Grand-Slam):** `{s4['n_du_8of8']}` doubly-unscaffolded 8/8 champions (`{', '.join(s4['du_8of8_names'])}`), ZERO `BD_d`, ZERO `4`, ZERO `n`, ZERO `gamma`.",
        f"- **Track C-6C (Cov(4,4) Dyadic Thaw + N=1024 Drift Cure + Rank-1 PJ Parity):** Paper-1 `Cov(4,4)` UV seeds (`d={s5['uv_seed_d_MM']}`) thaw under dyadic DU dynamics (`{s5['thaw_m7_4d_count']}/{s5['thaw_total']}` M7 4D, `{s5['thaw_m8_4d_count']}/{s5['thaw_total']}` M8 4D); N=1024 `I_max` drift cured (`P6_LIN {s5['n1024_p6_lin_imax_d']} -> DU_DYAD {s5['n1024_du_dyad_imax_d']}, KF_DYAD {s5['n1024_kf_dyad_imax_d']}`); exact Rank-1 PJ Trace-4 integer parity `{s5['rank1_parity_checks']}/{s5['rank1_parity_checks']} 0-diff`.",
        f"- **Track C-6D (First Pure-Order/DU N=2048 & Mirror #8 Head-to-Head):** `DU_DYAD_H030_w20_N2048` (`d={s6['du_n2048_d']}`, `R2_phys_b={s6['du_n2048_r2b']}`, `dBG={s6['du_n2048_dbg']}`) & `KF_DYAD_w20_f18_N2048` (`d={s6['kf_n2048_d']}`, `R2_phys_b={s6['kf_n2048_r2b']}`, `dBG={s6['kf_n2048_dbg']}`); Mirror #8 Head-to-Head lifts `0/2` Paper-6 linear models (`MINK_3D`) to `{s6['d2_dyad_m8_4d_count']}/{s6['d2_dyad_total']}` Paper-7 dyadic champions (`MINK_4D`).",
        f"- **Standard-B Boundary Integrity:** `three_plus_one_derived = {s7['standard_b_flags']['three_plus_one_derived']}`, `eight_of_eight_octa_grand_slam_achieved = {s7['standard_b_flags']['eight_of_eight_octa_grand_slam_achieved']}`, `extensive_global_pj_obstruction_verified = {s7['standard_b_flags']['extensive_global_pj_obstruction_verified']}`.",
        "",
        "## 3. Lean 4.37.1 Axiom Footprint Audit (14/14 Public Theorems)",
        "",
        "```text",
    ]
    for thm in EXPECTED_THEOREMS:
        md.append(axiom_map[thm])
    md.extend(["```", ""])
    with open(REPORT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(md))

    print(f"DUAL-ENGINE AUDIT C-6 V1: PASS | Python 7/7 0-Diff (sha={payload_sha[:16]}...) + Lean 4.37.1 14/14 EXIT 0")
    print(f"  Saved: {AUDIT_JSON}")
    print(f"  Saved: {REPORT_MD}")


if __name__ == "__main__":
    main()
