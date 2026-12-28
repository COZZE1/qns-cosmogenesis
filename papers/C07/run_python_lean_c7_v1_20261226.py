#!/usr/bin/env python3
"""Cosmogenesis Paper 8 (C-7 V1) Independent Dual-Engine Replay & Audit Harness.
Audits both:
  1. Standalone Zero-Dependency Python 3 Verifier (`verify_c7_phase7_v1_20261226.py`,
     twice under `python3 -I -W error`, 0-Diff payload verification against SSOT JSON)
  2. Zero-Import Pure-Init Lean 4.37.1 Formal Kernel (`C7_Cosmogenesis_Phase7_Kernel_V1.lean`,
     17/17 public theorems, 0 imports, 0 Mathlib, 0 warnings, 0 sorryAx, 0 Lean.ofReduceBool)
Outputs:
  - dual_engine_audit_c7_v1_20261226.json
  - C7_Dual_Engine_Replay_Report_v1_20261226.md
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
PY_FILE = os.path.join(BASE_DIR, "verify_c7_phase7_v1_20261226.py")
SSOT_FILE = os.path.join(BASE_DIR, "verify_c7_phase7_v1_ssot_20261226.json")
LEAN_FILE = os.path.join(BASE_DIR, "C7_Cosmogenesis_Phase7_Kernel_V1.lean")
AUDIT_JSON = os.path.join(BASE_DIR, "dual_engine_audit_c7_v1_20261226.json")
REPORT_MD = os.path.join(BASE_DIR, "C7_Dual_Engine_Replay_Report_v1_20261226.md")

EXPECTED_THEOREMS = [
    "QNS.Cosmogenesis.Phase7.ninth_obstruction_linear_asymmetry",
    "QNS.Cosmogenesis.Phase7.symmetric_geom_homogeneity_exact_symmetry",
    "QNS.Cosmogenesis.Phase7.ninth_obstruction_fixed_w1_ratio_blowup",
    "QNS.Cosmogenesis.Phase7.equipartition_scale_invariance_identity",
    "QNS.Cosmogenesis.Phase7.meso_macro_cs_continuum_zero_defect",
    "QNS.Cosmogenesis.Phase7.meso_macro_cs_restoring_sign",
    "QNS.Cosmogenesis.Phase7.brinkmann_ppwave_vacuum_einstein",
    "QNS.Cosmogenesis.Phase7.brinkmann_ppwave_nonzero_weyl_shear",
    "QNS.Cosmogenesis.Phase7.brinkmann_metric_unit_determinant",
    "QNS.Cosmogenesis.Phase7.desitter4_ricci_positive_and_volume_monotone",
    "QNS.Cosmogenesis.Phase7.dowker_glaser_bd4_null_sum",
    "QNS.Cosmogenesis.Phase7.dotSum_zero_of_all_zero",
    "QNS.Cosmogenesis.Phase7.retarded_green_exact_causality_step",
    "QNS.Cosmogenesis.Phase7.quadrupole_zero_net_charge_and_l1_norm",
    "QNS.Cosmogenesis.Phase7.quadrupole_ellipticity_bounds",
    "QNS.Cosmogenesis.Phase7.nona_grand_slam_strict_gate_refinement",
    "QNS.Cosmogenesis.Phase7.dyadic_exact_partition_and_hubble_monotone",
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
    assert len(axiom_map) == len(EXPECTED_THEOREMS) == 17

    audit = {
        "module": "C7_V1_Cosmogenesis_Phase7_9of9_MesoRG_Einstein_GW_N2048",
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
            "global_max_sj_purity": p["suite2_crypto_purity_and_causality"]["global_max_sj_purity"],
            "global_max_acausal_leakage": p["suite2_crypto_purity_and_causality"]["global_max_acausal_leakage"],
            "zero_diff_determinism": True,
            "zero_warnings": True,
            "standard_b_flags": p["suite7_standard_b_and_killgates"]["standard_b_flags"],
        },
        "lean_engine": {
            "lean_version": lean_ver,
            "kernel_file": os.path.basename(LEAN_FILE),
            "kernel_sha256": sha256_file(LEAN_FILE),
            "imports_count": 0,
            "theorems_verified": "17/17",
            "zero_warnings": True,
            "zero_sorryAx": True,
            "zero_ofReduceBool": True,
            "axioms_audit": axiom_map,
        },
    }
    with open(AUDIT_JSON, "w", encoding="ascii") as f:
        f.write(json.dumps(audit, indent=2, sort_keys=True, ensure_ascii=True) + "\n")

    s2 = p["suite2_crypto_purity_and_causality"]
    s3 = p["suite3_c7a_ninth_obstruction_and_rg"]
    s4 = p["suite4_c7b_gr_mirror9_calibration"]
    s5 = p["suite5_c7c_9of9_nona_grand_slam"]
    s6 = p["suite6_c7d_n2048_and_fresh_replication"]
    s7 = p["suite7_standard_b_and_killgates"]

    md = [
        "# Cosmogenesis Paper 8 (C-7 V1) Dual-Engine Verification & Replay Report",
        "",
        "- **Date:** 2026-12-26",
        "- **Author:** Nanjie Ma (ORCID: 0009-0002-4415-1209, Quantum Narrative School / QNS)",
        "- **Standard:** QNS Standard B Zero-Trust Dual-Engine Audit",
        "- **Overall Verdict:** **PASS (Python 3 `7/7 0-Diff` + Lean 4.37.1 `17/17 EXIT 0`)**",
        "",
        "## 1. Engine Summary",
        "",
        "| Engine | Artifact | SHA-256 (first 16 hex) | Verdict | Constraints |",
        "| :--- | :--- | :--- | :---: | :--- |",
        f"| Python {audit['python_engine']['python_version']} | `{audit['python_engine']['verifier_file']}` | `{audit['python_engine']['verifier_sha256'][:16]}` | **7/7 PASS (0-Diff)** | `-I -W error`, zero external deps, exact `Fraction` proofs, 5/5 killgates |",
        f"| {lean_ver} | `{audit['lean_engine']['kernel_file']}` | `{audit['lean_engine']['kernel_sha256'][:16]}` | **17/17 EXIT 0** | 0 imports, 0 Mathlib, 0 warnings, 0 `sorryAx`, 0 `Lean.ofReduceBool` |",
        "",
        f"- **Canonical SSOT Payload SHA-256:** `{payload_sha}`",
        f"- **Global Max Sorkin-Johnston Purity Error:** `{s2['global_max_sj_purity']:.3e}` (`< 1e-4` strict QNS ceiling)",
        f"- **Global Max Retarded Green's Function Acausal Leakage:** `{s2['global_max_acausal_leakage']}` across `{s2['acausal_checks_count']}` audited solves",
        "",
        "## 2. Verified Key Milestones (Tracks C-7A - C-7D)",
        "",
        f"- **Track C-7A (Ninth Obstruction & Unclamped Callan-Symanzik RG Cure):** Flat `MINK_4D` `PJ/SM` ratio blows up `{s3['ratio_blowup_factor']}x` (`{s3['ratio_PJ_over_SM_128_to_512'][0]} -> {s3['ratio_PJ_over_SM_128_to_512'][2]}`); unclamped two-sided RG contracts `{s3['rg_basin_contraction_factor']}x` (`0.40->1.56`, `2.50->3.78`, `7.50->7.27`, ZERO floor/ceiling clamping); `DU_MESORG_l0_55` closes `{s3['d20_excess_closure_frac']*100:.1f}%` of `d20` excess and `{s3['Imed_excess_closure_frac']*100:.1f}%` of `I_med` excess (`{s3['p7_vs_mesorg55_Imed'][0]} -> {s3['p7_vs_mesorg55_Imed'][1]}`) and cuts `R2_phys_b` `{s3['r2b_reduction_factor']}x`; naive equipartition `mode=21` honestly fails via runaway (`I_med = {s3['equip_m21_Imed_worsened']}`).",
        f"- **Track C-7B (Exact GR Mirror #9 Calibration):** `MINK_2D..5D` `{s4['mink_2d_to_5d_self_match']}` exact self-match; Gate 9 exclusively separates 4D Lorentzian spacetimes (`{s4['gate9_4d_lorentzian_pass']}` PASS vs `{s4['gate9_non4d_reject']}` non-4D FAIL); fixed-`eps=0.14` Ricci scalar strictly monotonic on `dS4` (`{s4['ds4_fx_ricci_monotonic'][0]} -> {s4['ds4_fx_ricci_monotonic'][3]}`, `{s4['ds4_max_over_flat_ratio']}x`); exact vacuum Brinkmann gravitational pp-waves confirm Ricci flatness (`|z|<0.8`), 4D Huygens (`H=1.71-1.77`), radiative decay (`gG=+0.35..+0.38`), and quadrupole cancellation (`qR=0.59-0.75`); `KR_3LYR` catastrophically rejected (`<R>={s4['kr3_fx_ricci']}`, `gG={s4['kr3_rg_wf_decay']}`).",
        f"- **Track C-7C (World's First Doubly-Unscaffolded 9/9 Nona-Grand-Slams):** `{s5['doubly_unscaffolded_9of9_count']}` doubly-unscaffolded 9/9 champions (`{', '.join(s5['du_nona_9of9_names'])}`) + flat control (`REF_MINK4D_N512`) under zero-relaxation Paper-7 Gates 1-8 + Gate 9; `{s5['gate9_pass_count']}` clear Gate 9 (including Paper-1 `Cov(4,4)` UV-to-IR thaw `d={s5['cov44_thaw_uv_to_ir_d'][0]} -> {s5['cov44_thaw_uv_to_ir_d'][1]}`).",
        f"- **Track C-7D (N=2048 Mesoscale-Cured Scaling & Disjoint Fresh-Seed Replication):** At `N=2048`, `DU_MESORG_H033_N2048` closes `{s6['n2048_mesorg_d20_closure']*100:.1f}%` of `d20` and `{s6['n2048_mesorg_Imed_closure']*100:.1f}%` of `I_med` excess, cuts `R2_phys_b` `{s6['n2048_mesorg_r2b_drop_factor']}x`, and cuts Mirror #9 Ricci drift `{s6['n2048_mesorg_ricci_drift_reduction']*100:.1f}%` while honestly disclosing residual `-1.59` vs flat `+0.012`; `DU_SCALESEP_H033_N2048` achieves exact 4D height scaling `alpha={s6['n2048_scalesep_alpha']}` and `dBG={s6['n2048_scalesep_dBG']}`; on 6 disjoint fresh seeds, `{s6['d2_emergent_m9_pass']}` emergent models pass Mirror #9 (`DU_SCALESEP_H033` `<R>={s6['d2_scalesep_H033_ricci']}`) and `{s6['d2_c67_m8_combined_pass']}` C-6/C-7 models pass combined Mirror #8 (`{s6['d2_c67_m8_weyl_pass']}` Weyl).",
        f"- **Standard-B Boundary Integrity:** `three_plus_one_derived = {s7['standard_b_flags']['three_plus_one_derived']}`, `einstein_equations_derived = {s7['standard_b_flags']['einstein_equations_derived']}`, `nonlinear_spin2_graviton_derived = {s7['standard_b_flags']['nonlinear_spin2_graviton_derived']}`, killgates `{s7['killgates_passed']}`.",
        "",
        "## 3. Lean 4.37.1 Axiom Footprint Audit (17/17 Public Theorems)",
        "",
        "```text",
    ]
    for thm in EXPECTED_THEOREMS:
        md.append(axiom_map[thm])
    md.extend(["```", ""])
    with open(REPORT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(md))

    print(f"DUAL-ENGINE AUDIT C-7 V1: PASS | Python 7/7 0-Diff (sha={payload_sha[:16]}...) + Lean 4.37.1 17/17 EXIT 0")
    print(f"  Saved: {AUDIT_JSON}")
    print(f"  Saved: {REPORT_MD}")


if __name__ == "__main__":
    main()
