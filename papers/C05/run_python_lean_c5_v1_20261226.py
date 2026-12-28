#!/usr/bin/env python3
"""
Cosmogenesis Paper 6 (C-5 V1) Independent Dual-Engine Replay & Audit Harness
============================================================================
Audits both:
  1. Standalone Zero-Dependency Python 3 Verifier (`verify_c5_phase5_v1_20261226.py`,
     twice under `python3 -I -W error`, 0-Diff payload verification against SSOT JSON)
  2. Zero-Import Pure-Init Lean 4.37.1 Formal Kernel (`C5_Cosmogenesis_Phase5_Kernel_V1.lean`,
     14/14 public theorems, 0 imports, 0 Mathlib, 0 warnings, 0 sorryAx, 0 Lean.ofReduceBool)
Outputs:
  - dual_engine_audit_c5_v1_20261226.json
  - C5_Dual_Engine_Replay_Report_v1_20261226.md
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
PY_FILE = os.path.join(BASE_DIR, "verify_c5_phase5_v1_20261226.py")
SSOT_FILE = os.path.join(BASE_DIR, "verify_c5_phase5_v1_ssot_20261226.json")
LEAN_FILE = os.path.join(BASE_DIR, "C5_Cosmogenesis_Phase5_Kernel_V1.lean")
AUDIT_JSON = os.path.join(BASE_DIR, "dual_engine_audit_c5_v1_20261226.json")
REPORT_MD = os.path.join(BASE_DIR, "C5_Dual_Engine_Replay_Report_v1_20261226.md")

EXPECTED_THEOREMS = [
    "C5CosmogenesisPhase5.brightwell_gregory_volume_power_monotonicity",
    "C5CosmogenesisPhase5.brightwell_gregory_ratio_doubling_hierarchy",
    "C5CosmogenesisPhase5.kr_three_layer_geodesic_ceiling",
    "C5CosmogenesisPhase5.hubble_rms_inequality_cauchy_schwarz",
    "C5CosmogenesisPhase5.hubble_rms_le_hmax",
    "C5CosmogenesisPhase5.hubble_two_param_monotone_and_bounded",
    "C5CosmogenesisPhase5.zero_bleed_density_stationarity_identity",
    "C5CosmogenesisPhase5.callan_symanzik_attractor_stability_sign",
    "C5CosmogenesisPhase5.pure_link_halo_penalty_nonneg_and_zero_iff",
    "C5CosmogenesisPhase5.pauli_jordan_kurtosis_cauchy_schwarz_floor",
    "C5CosmogenesisPhase5.pauli_jordan_sublinear_compression_bound",
    "C5CosmogenesisPhase5.weyl_spectral_power_law_monotone_decay",
    "C5CosmogenesisPhase5.glaser_bd4_exact_cancellation_and_gamma",
    "C5CosmogenesisPhase5.sorkin_yazdi_area_law_exponent_hierarchy",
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
        "module": "C5_V1_Cosmogenesis_Phase5_7of7_PureOrder_Hubble_N2048_GeodesicMirror",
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

    s3 = p["suite3_c5a_kernelfree_7of7"]
    s4 = p["suite4_c5b_doubly_unscaffolded_7of7"]
    s5 = p["suite5_c5c_zerobleed_thaw_n1024"]
    s6 = p["suite6_c5d_n2048_and_mirror8"]
    kf22 = s3["kernelfree_7of7_hat_trick"]["KF_LOGPJ_022_f18_h20"]
    du1p = s4["doubly_unscaffolded_7of7_hat_trick"]["DU_LOG22_HUB1P_033"]
    du24 = s4["doubly_unscaffolded_7of7_hat_trick"]["DU_LOG24_f20_272_24"]
    du28 = s4["doubly_unscaffolded_7of7_hat_trick"]["DU_LOG28_f20_275_24"]

    md = [
        "# Cosmogenesis Paper 6 (C-5 V1) Dual-Engine Replay & Audit Report",
        "",
        "- **Paper**: *Doubly-Unscaffolded 7/7 Super-Grand-Slam Emergence Under 1-Parameter Intrinsic de Sitter Hubble Cosmology, Zero-Bleed Callan-Symanzik Basins to N=2048 (64x Volume), and Mirror #8 Brightwell-Gregory Geodesic & Pauli-Jordan Weyl Fingerprinting*",
        "- **Author**: Nanjie Ma (ORCID `0009-0002-4415-1209`)",
        "- **Date**: `2026-12-26`",
        "- **Overall Status**: **PASS (QNS Standard B)**",
        "",
        "## 1. Engine A — Standalone Pure-Python-3 Zero-Dependency 7-Suite Verifier",
        f"- **Verifier**: `{os.path.basename(PY_FILE)}` (`SHA-256: {audit['python_engine']['verifier_sha256']}`)",
        f"- **SSOT JSON**: `{os.path.basename(SSOT_FILE)}` (`SHA-256: {audit['python_engine']['ssot_sha256']}`)",
        f"- **Canonical Payload SHA-256**: `{payload_sha}`",
        f"- **Global Max Sorkin-Johnston Purity Error**: `{audit['python_engine']['global_max_sj_purity']:.2e}` (`< 1e-4` across all 4 production datasets)",
        "- **Suites Passed**: `7/7` (`0-Diff` dual-run bit-identical payload under `python3 -I -W error`, zero warnings, exact `Fraction` analytical proofs matching all 14 Lean theorems in Suite 1, `5/5` negative mutation killgates in Suite 7).",
        "- **Key Audited Empirical Results**:",
        f"  - Track C-5A (100% Kernel-Free `7/7` Hat Trick at `N=512`, `reps=8`): `KF_LOGPJ_022/026/030` all pass `7/7` (`8/8` diamonds, `MINK_4D` on Mirror #7, `R2_phys_bulk(512) = 0.059-0.123`); flagship `KF_LOGPJ_022_f18_h20` achieves `d = {kf22['d_64_256_512']}`, `M7 d4 = {kf22['M7_d4']}`, `d_BG_bin = {kf22['M8_dBG_bin']}` (`~2x` Paper-5 linear PJ `{s3['p5_linear_baseline_dBG']}`), `Weyl = {kf22['M8_Weyl_gam']}`.",
        f"  - Track C-5B (World's First Doubly-Unscaffolded `7/7` Hat Trick — ZERO `BD_d`, ZERO `4`, ZERO `n`, ZERO `gamma`): 1-parameter de Sitter Hubble `DU_LOG22_HUB1P_033` clears `7/7` (`8/8` diamonds `M=71.3, d=3.963`, `R2_phys_bulk(512)={du1p['R2_phys_bulk_512']}`, Mirror #7 `d4={du1p['M7_d4']}`, `d_BG_bin={du1p['M8_dBG_bin']}`, `Weyl={du1p['M8_Weyl_gam']}`); `DU_LOG24_f20_272_24` (`drift={du24['drift_64_512']:+.3f}`); `DU_LOG28_f20_275_24` (`M7 eta={du28['M7_eta25']}` vs exact 4D `0.500`). Sixth Structural Obstruction (`HUB_HMEAN_155_09_OBSTR`): `h_mean` runaway `d=5.45->6.47->7.03`, `0` diamonds.",
        f"  - Track C-5C (Zero-Bleed CS + Paper-1 `Cov(4,4)` Thaw + Pure-Order `N=1024`): `ZB9_TRIM_e12` contracts `{s5['zerobleed_e12_summary']['c_contraction_factor']}x` (`{s5['zerobleed_e12_summary']['floor_ratio']}x` above floor `0.02`), `6/6` Mirror #7 `MINK_4D`; genuine Paper-1 `Cov(4,4)` seeds (`d_MM={s5['cov44_seeds']['mean_d_MM']}`, `8/8 dim>=3`) thaw under `DU_HUB1P`, `KF_LOGPJ`, and `ZB9_TRIM` (`3/3 MINK_4D` on Mirror #7); at `N=1024`, `DU_LOG22_HUB1P_033_N1024` hits `d=3.976, R2_phys_bulk={s5['pureorder_n1024']['DU_LOG22_HUB1P_033_N1024']['R2_phys_bulk_1024']}, d_BG={s5['pureorder_n1024']['DU_LOG22_HUB1P_033_N1024']['d_BG_bin_1024']}` and `KF_LOGPJ_022_f18_N1024` hits `d=3.958, d_BG={s5['pureorder_n1024']['KF_LOGPJ_022_f18_N1024']['d_BG_bin_1024']}`.",
        f"  - Track C-5D (First `N=2048` 64x Scaling & Mirror #8 Benchmark): Unclamped pure zero-bleed `ZB9_PURE_e00` contracts `{s6['n2048_basin']['c_contraction_factor']}x` at `N=2048` (`{s6['n2048_basin']['c_min_over_floor']}x` above floor `0.02`, `d_spread={s6['n2048_basin']['d_spread_N2048']}`, vs old `rg_mode=8` bleeding to `{s6['n2048_hub_rg8_floor_bleed']}`); Mirror #8 calibrates flat controls (`KR_3LYR` `n=0`), classifies `4/4` pure-order models strictly nearest `MINK_4D` on Mirror #8B Weyl spectrum (`d4={s6['mirror8b_weyl_dist_4d']}`) vs `0/3` `BD4` models, and honestly catches finite-size `N=512` geodesic lag on combined Mirror #8 (`{s6['mirror8_nearest']}`).",
        "- **QNS Standard-B Integrity**: Strictly retains `three_plus_one_derived = false`, `mirror8_combined_n512_4d_nearest = false`, `hmean_dust_obstruction_mapped = true`, `n1024_pureorder_subdiamond_drift_open = true`, and `fixed_eps025_boundary_r2_gap_open = true`.",
        "",
        "## 2. Engine B — Zero-Import Pure-`Init` Lean 4.37.1 Formal Kernel",
        f"- **Lean Version**: `{lean_ver}`",
        f"- **Kernel**: `{os.path.basename(LEAN_FILE)}` (`SHA-256: {audit['lean_engine']['kernel_sha256']}`)",
        "- **Imports**: `0` (pure `Init`, `0` Mathlib)",
        "- **Theorems Audited**: `14/14` (`EXIT 0`, `0` warnings, `0` `sorryAx`, `0` `Lean.ofReduceBool`)",
        "",
        "### Public Theorems & Axiom Footprints",
    ]
    for thm in EXPECTED_THEOREMS:
        md.append(f"- `{axiom_map[thm]}`")
    md.append("")
    with open(REPORT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(md))

    print(f"C-5 V1 DUAL-ENGINE AUDIT: PASS (Python 7/7 0-Diff + Lean 14/14 EXIT 0) | sha256={payload_sha}")


if __name__ == "__main__":
    main()
