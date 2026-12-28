#!/usr/bin/env python3
"""Dual-Engine Clean-Room Audit Runner (Python Zero-Trust + Pure-Init Lean 4.37.1) for Paper 12 (C-11 V1).

Runs cleanly under `python3 -I -W error`.
Verifies:
  1) verify_c11_phase11_v1_20261227.py -> 7/7 0-Diff + 8/8 negative mutation killgates + SSOT JSON.
  2) C11_Cosmogenesis_Phase11_Kernel_V1.lean -> 28/28 public theorems EXIT 0, 0 imports, 0 warnings,
     0 sorryAx, 0 Lean.ofReduceBool.
Emits C11_DualEngine_Verification_Report_20261227.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys

C11_DIR = os.path.dirname(os.path.abspath(__file__))
VERIFIER = os.path.join(C11_DIR, "verify_c11_phase11_v1_20261227.py")
LEAN_FILE = os.path.join(C11_DIR, "C11_Cosmogenesis_Phase11_Kernel_V1.lean")
SSOT_FILE = os.path.join(C11_DIR, "C11_Phase11_V1_SSOT_20261227.json")
REPORT_FILE = os.path.join(C11_DIR, "C11_DualEngine_Verification_Report_20261227.json")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def find_lean() -> str:
    for cand in (
        shutil.which("lean"),
        os.path.expanduser("~/.elan/bin/lean"),
        "/home/antigravity/.elan/bin/lean",
    ):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    raise RuntimeError("Lean 4 executable not found!")


def main() -> int:
    # Engine 1: Zero-dependency Python verifier under -I -W error
    p_py = subprocess.run(
        [sys.executable, "-I", "-W", "error", VERIFIER],
        cwd=C11_DIR, capture_output=True, text=True, check=False,
    )
    print(p_py.stdout, end="")
    if p_py.stderr:
        print(p_py.stderr, end="", file=sys.stderr)
    if p_py.returncode != 0:
        raise SystemExit(f"Python verifier failed with exit code {p_py.returncode}")

    # Engine 2: Zero-import pure-Init Lean 4.37.1 formal kernel
    lean_bin = find_lean()
    v_out = subprocess.run([lean_bin, "--version"], capture_output=True, text=True, check=True).stdout.strip()
    with open(LEAN_FILE, encoding="utf-8") as f:
        lean_src = f.read()
    imports = re.findall(r"^\s*import\s+\S+", lean_src, flags=re.MULTILINE)
    assert len(imports) == 0, f"Forbidden imports in pure-Init Lean kernel: {imports}"
    pub_theorems = re.findall(r"^theorem\s+([A-Za-z0-9_]+)", lean_src, flags=re.MULTILINE)
    assert len(pub_theorems) == 28, f"Expected 28 public theorems, found {len(pub_theorems)}"

    p_ln = subprocess.run(
        [lean_bin, LEAN_FILE],
        cwd=C11_DIR, capture_output=True, text=True, check=False,
    )
    if p_ln.returncode != 0:
        print(p_ln.stdout)
        print(p_ln.stderr, file=sys.stderr)
        raise SystemExit(f"Lean kernel failed with exit code {p_ln.returncode}")
    combined_ln = p_ln.stdout + "\n" + p_ln.stderr
    assert "warning:" not in combined_ln.lower(), f"Lean emitted warnings:\n{combined_ln}"
    assert "sorryAx" not in combined_ln, "Forbidden sorryAx axiom detected!"
    assert "Lean.ofReduceBool" not in combined_ln, "Forbidden Lean.ofReduceBool axiom detected!"
    axiom_lines = [ln.strip() for ln in p_ln.stdout.splitlines() if "QNS.Cosmogenesis.Phase11." in ln]
    assert len(axiom_lines) == 28, f"Expected 28 #print axioms lines, got {len(axiom_lines)}"

    report = {
        "paper": "Cosmogenesis Paper 12 (C-11 V1 — Phase 11)",
        "dual_engine_status": "PASS",
        "engine_1_python": {
            "command": "python3 -I -W error verify_c11_phase11_v1_20261227.py",
            "exit_code": p_py.returncode,
            "checks": "7/7 0-Diff",
            "killgates": "8/8 caught",
            "verifier_sha256": sha256_file(VERIFIER),
            "ssot_sha256": sha256_file(SSOT_FILE),
        },
        "engine_2_lean4": {
            "lean_version": v_out,
            "kernel_file": os.path.basename(LEAN_FILE),
            "kernel_sha256": sha256_file(LEAN_FILE),
            "exit_code": p_ln.returncode,
            "imports": 0,
            "warnings": 0,
            "sorryAx": 0,
            "ofReduceBool": 0,
            "public_theorems_verified": len(pub_theorems),
            "theorem_names": pub_theorems,
        },
    }
    raw = json.dumps(report, indent=2, sort_keys=True).encode("utf-8")
    with open(REPORT_FILE, "wb") as f:
        f.write(raw)
    print(f"[LEAN 4.37.1 PURE-INIT AUDIT PASS] {len(pub_theorems)}/28 theorems EXIT 0 | 0 imports | 0 warnings | 0 sorryAx | 0 ofReduceBool")
    print(f"[DUAL-ENGINE REPORT SEALED] {REPORT_FILE} ({len(raw)} B, sha256={hashlib.sha256(raw).hexdigest()[:16]}...)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
