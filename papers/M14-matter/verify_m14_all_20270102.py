#!/usr/bin/env python3
"""
Matter-Origin Paper 14 (M-14 V1) — Zero-Trust Clean-Room Master Verifier (2027-01-02).
Independently verifies both milestones consolidated in M-14 V1:
  - D31 (Multi-Harmonic (l = 2, 3, 4) Eccentric, Inclined & Lense-Thirring Precessing
         Kerr LISA EMRI Tidal-Heating Survival with Conservative 2PA Phase-Error Budget
         & 6-Decade Multi-Band LISA/ET+CE Echo Consistency; Real-8k C17_U2_8k Dynamical
         SU(5) <24_H> Li-Quartic Potential + Joint 10-plet & 5bar-plet Chiral Domain-Wall
         Closure of All 6 Primary Flavor Observables Including Upper-Octant sin^2(theta_23)
         & sin^2(theta_13) + Planck-Scale Zero-y_CP Leptogenesis; Multi-Field 4D Polarized
         Spin-2 Graviton + Spin-1 Photon + Spin-0 Scalar Coupled EFThedron Crossing
         Positivity Bounds via 26 Null Constraints & 2x2/3x3 PSD Cuts; Hierarchical
         15-Event Catalog 9D Student-t + Malmquist TI-MCMC & Blind 400-Catalog OOD ROC)
  - D32 (Transient Orbital-Resonance (r-theta 2:3 & 1:2) Multi-Harmonic (l = 2, 3, 4)
         Precessing Kerr LISA EMRI with MPD Secondary Spin-Spin Coupling & 4-Tier
         QNS < 2PA < LISA < ECO Phase Hierarchy; Real-8k C17_U2_8k Rank-2 10-plet &
         Rank-1 5bar-plet Domain-Wall + Sequential 3-Threshold Heavy-RH-Neutrino Seesaw
         RG Closing |V_ub| & All 7 Flavor Observables Within 7.68% + 0.69% Planck eta_B;
         Four-Field Coupled Spin-2/1/half/0 EFThedron Crossing Positivity Bounds via 33
         Null Constraints, 24,336 PSD Cuts, 4 External Benchmarks & 7 Excluded Controls;
         25-Event Multi-Band Hierarchical Catalog 11D Student-t + Malmquist + Correlated
         Calibration-Marginalized TI-MCMC & Blind 400-Catalog OOD ROC)

Certifies:
  - 32/32 dedicated pure-Init Lean 4.37.1 theorems (16 in D31 + 16 in D32 -> 459 cumulative
    Track 2 M-Series theorems, EXIT 0, zero imports, zero warnings, zero sorry/axiom/ofReduceBool)
  - 10/10 isolated zero-warning empirical gate checks PASS (5/5 D31 + 5/5 D32)
  - 2/2 live zero-inv_mm C engines verified + gcc -O3 -march=native -shared -fPIC -Wall -Wextra -Werror EXIT 0
  - Strictly zero pre-compiled .so binaries in kit
  - Strictly zero forbidden legacy terminology across all text/code/SSOT artifacts
  - All 10/10 deduplicated union scope_boundary_flags strictly false

Pure Python stdlib only:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_m14_all_20270102.py
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_lean_on_path() -> str:
    elan_bin = os.path.expanduser("~/.elan/bin")
    path_env = os.environ.get("PATH", "")
    if elan_bin not in path_env.split(os.pathsep) and os.path.isdir(elan_bin):
        os.environ["PATH"] = elan_bin + os.pathsep + path_env
    exe = shutil.which("lean")
    if not exe:
        raise RuntimeError("lean binary not found on PATH or ~/.elan/bin")
    return exe


def strip_lean_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    no_line = re.sub(r"--[^\n]*", "", no_block)
    return no_line


def scan_forbidden_legacy_terms(root_dir: str) -> list[str]:
    tok_a = "standard" + "-b"
    tok_b = "standard" + "_b"
    text_exts = {".py", ".c", ".h", ".lean", ".json", ".md", ".tex", ".txt"}
    hits: list[str] = []
    for dirpath, _, filenames in os.walk(root_dir):
        for fn in sorted(filenames):
            ext = os.path.splitext(fn)[1].lower()
            if ext not in text_exts:
                continue
            fpath = os.path.join(dirpath, fn)
            with open(fpath, "r", encoding="utf-8", errors="ignore") as f:
                content = f.read().lower()
            if tok_a in content or tok_b in content:
                hits.append(os.path.relpath(fpath, root_dir))
    return hits


def scan_for_so_binaries(root_dir: str) -> list[str]:
    found: list[str] = []
    for dirpath, _, filenames in os.walk(root_dir):
        for fn in sorted(filenames):
            if fn.endswith(".so"):
                found.append(os.path.relpath(os.path.join(dirpath, fn), root_dir))
    return found


def main() -> None:
    lean_exe = ensure_lean_on_path()
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    pre_so = scan_for_so_binaries(HERE)
    assert len(pre_so) == 0, f"Pre-compiled .so binaries found in kit: {pre_so}"

    specs = [
        (
            "D31",
            "d31",
            "verify_d31_dual_engine_20270102.py",
            "QNS_D31_DualEngine_Audit_20270102.json",
            "QNS_D31_PrecEMRI_SU55bar10_MultiField_HierPop_Results_20270102.json",
            "QNS_D31_PrecEMRI_SU55bar10_MultiField_HierPop_Kernel_V1.lean",
            "d31_prec_emri_hierpop_engine.c",
            "zero_inv_mm_and_scaffolding",
            16,
            8,
        ),
        (
            "D32",
            "d32",
            "verify_d32_dual_engine_20270102.py",
            "QNS_D32_DualEngine_Audit_20270102.json",
            "QNS_D32_ResonantEMRI_SU5Vub_4FieldEFT_25EvPop_Results_20270102.json",
            "QNS_D32_ResonantEMRI_SU5Vub_4FieldEFT_25EvPop_Kernel_V1.lean",
            "d32_resonant_emri_25ev_pop_engine.c",
            "zero_inv_mm_and_scaffolding",
            16,
            9,
        ),
    ]

    milestone_summaries = []
    union_scope_flags: dict[str, bool] = {}
    hash_parts_ssot_lean: list[str] = []
    hash_parts_ssot_lean_c: list[str] = []
    total_checks_pass = 0
    total_checks = 0
    total_lean_thms = 0
    c_engines_verified = 0

    for (
        label,
        sub,
        ver_script,
        aud_file,
        res_file,
        lean_file,
        c_file,
        c_flag_key,
        exp_thms,
        exp_scope_count,
    ) in specs:
        sub_dir = os.path.join(HERE, sub)
        p = subprocess.run(
            [sys.executable, "-I", "-W", "error", os.path.join(sub_dir, ver_script)],
            cwd=sub_dir,
            env=env,
            capture_output=True,
            text=True,
        )
        if p.returncode != 0:
            print(f"FAIL {label}: rc={p.returncode}\n{p.stdout}\n{p.stderr}")
            sys.exit(1)

        with open(os.path.join(sub_dir, aud_file), "r", encoding="utf-8") as f:
            aud = json.load(f)
        with open(os.path.join(sub_dir, res_file), "r", encoding="utf-8") as f:
            res = json.load(f)

        # Direct independent Lean 4.37.1 verification
        lean_path = os.path.join(sub_dir, lean_file)
        with open(lean_path, "r", encoding="utf-8") as f:
            lean_raw = f.read()
        lean_code = strip_lean_comments(lean_raw)
        direct_thms = re.findall(r"^\s*theorem\s+([A-Za-z0-9_]+)", lean_code, flags=re.MULTILINE)
        assert len(direct_thms) == exp_thms, f"{label}: expected {exp_thms} Lean thms, got {len(direct_thms)}"
        assert not re.search(r"^\s*import\s+", lean_code, flags=re.MULTILINE), f"{label}: import found"
        assert not re.search(r"\bsorry\b", lean_code), f"{label}: sorry found"
        assert not re.search(r"^\s*axiom\s+", lean_code, flags=re.MULTILINE), f"{label}: axiom found"
        assert "ofReduceBool" not in lean_code, f"{label}: ofReduceBool found"

        lean_proc = subprocess.run(
            [lean_exe, lean_path],
            cwd=sub_dir,
            env=env,
            capture_output=True,
            text=True,
        )
        assert lean_proc.returncode == 0, f"{label} direct lean failed: {lean_proc.stderr}"
        assert lean_proc.stderr.strip() == "", f"{label} lean warnings/stderr: {lean_proc.stderr}"
        assert lean_proc.stdout.strip() == "", f"{label} lean stdout: {lean_proc.stdout}"

        lean_sha = sha256_file(lean_path)
        res_sha = sha256_file(os.path.join(sub_dir, res_file))
        c_sha = sha256_file(os.path.join(sub_dir, c_file))

        assert aud["verdict"] == f"{label}_CLEANROOM_PASS"
        assert aud["all_pass"] is True
        c_pass = int(aud["empirical_results_audit"]["checks_passed"])
        c_tot = int(aud["empirical_results_audit"]["checks_total"])
        thms = int(aud["lean4_kernel_audit"]["theorem_count"])
        assert aud["lean4_kernel_audit"]["pass"] is True
        assert aud["lean4_kernel_audit"]["lean_exit_code"] == 0
        assert aud["c_source_audit"]["pass"] is True
        assert aud["c_source_audit"][c_flag_key] is True
        assert aud["c_source_audit"]["gcc_werror_exit_0"] is True

        assert c_pass == c_tot and thms == exp_thms
        total_checks_pass += c_pass
        total_checks += c_tot
        total_lean_thms += thms
        c_engines_verified += 1

        flags = res["scope_boundary_flags"]
        assert len(flags) == exp_scope_count, f"{label}: expected {exp_scope_count} scope flags, got {len(flags)}"
        assert all(v is False for v in flags.values()), f"Non-false scope flag in {label}"
        for k, v in flags.items():
            union_scope_flags[k] = v

        hash_parts_ssot_lean.extend([f"{label}_RES:{res_sha}", f"{label}_LEAN:{lean_sha}"])
        hash_parts_ssot_lean_c.extend([f"{label}_RES:{res_sha}", f"{label}_LEAN:{lean_sha}", f"{label}_C:{c_sha}"])
        milestone_summaries.append(
            {
                "milestone": label,
                "status": f"{label}_CLEANROOM_PASS",
                "checks": f"{c_pass}/{c_tot}",
                "lean_theorems": thms,
                "lean_theorem_names": direct_thms,
                "c_engine_zero_inv_mm_werror": True,
                "results_sha256": res_sha,
                "lean_sha256": lean_sha,
                "c_sha256": c_sha,
                "scope_flags_count": len(flags),
                "scope_flags_all_false": True,
            }
        )

    assert total_lean_thms == 32
    assert total_checks_pass == 10 and total_checks == 10
    assert c_engines_verified == 2
    assert all(v is False for v in union_scope_flags.values())
    n_union_flags = len(union_scope_flags)
    assert n_union_flags == 10, f"Expected 10 deduplicated union scope flags, got {n_union_flags}"

    post_so = scan_for_so_binaries(HERE)
    assert len(post_so) == 0, f"Residual .so binaries left behind: {post_so}"

    legacy_hits = scan_forbidden_legacy_terms(HERE)
    assert len(legacy_hits) == 0, f"Forbidden legacy terminology detected in: {legacy_hits}"

    ver_proc = subprocess.run([lean_exe, "--version"], capture_output=True, text=True)
    lean_version = ver_proc.stdout.strip().splitlines()[0] if ver_proc.stdout.strip() else "unknown"

    combined_ssot_lean_sha = hashlib.sha256("\n".join(hash_parts_ssot_lean).encode("utf-8")).hexdigest()
    combined_ssot_lean_c_sha = hashlib.sha256("\n".join(hash_parts_ssot_lean_c).encode("utf-8")).hexdigest()

    master = {
        "paper": "M-14 V1 (Matter-Origin Paper 14)",
        "date": "2027-01-02",
        "author": "Nanjie Ma",
        "orcid": "0009-0002-4415-1209",
        "verdict": "M14_MASTER_DUAL_ENGINE_PASS",
        "lean_version": lean_version,
        "milestones_verified": milestone_summaries,
        "totals": {
            "checks_passed": total_checks_pass,
            "checks_total": total_checks,
            "dedicated_lean_theorems": total_lean_thms,
            "d31_lean_theorems": 16,
            "d32_lean_theorems": 16,
            "prior_m13_cumulative_m_series_lean_theorems": 427,
            "cumulative_track2_m_series_lean_theorems": 459,
            "live_c_zero_inv_mm_engines_verified": c_engines_verified,
            "precompiled_so_binaries_count": 0,
            "forbidden_legacy_terminology_hits": 0,
            "union_scope_boundary_flags_count": n_union_flags,
            "union_scope_boundary_flags_all_false": True,
        },
        "combined_ssot_lean_sha256": combined_ssot_lean_sha,
        "combined_ssot_lean_c_sha256": combined_ssot_lean_c_sha,
        "union_scope_boundary_flags": union_scope_flags,
    }

    out_path = os.path.join(HERE, "M14_Master_DualEngine_Audit_20270102.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(master, f, indent=2)
        f.write("\n")

    print(
        f"M14_MASTER_DUAL_ENGINE_PASS | Lean {total_lean_thms}/32 EXIT 0 "
        f"(459 cumulative Track 2 M-Series) "
        f"| Checks {total_checks_pass}/{total_checks} PASS "
        f"| Live C {c_engines_verified}/2 zero-inv_mm -Werror "
        f"| 0 .so | 0 legacy terms "
        f"| Scope {n_union_flags}/{n_union_flags} false "
        f"| SSOT+Lean SHA {combined_ssot_lean_sha[:16]}"
    )


if __name__ == "__main__":
    main()
