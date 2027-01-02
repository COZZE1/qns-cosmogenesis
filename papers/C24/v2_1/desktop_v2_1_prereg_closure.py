#!/usr/bin/env python3
"""
QNS Cover Dynamics Preregistered Statistical Ensemble Closure Runner & Dual-Track Scorer
Protocol v2.1 — FROZEN CONTROLLER EDITION (P30 gm = 50, Approved by Da 2027-01-01T12:44:44Z)
Author: Nanjie Ma (ORCID: 0009-0002-4415-1209)

Strict Integrity Rules (Zero Watering Down):
  1. Single-gate thresholds (v1) are 100% FROZEN:
       G9: leak==0, |R_C10| <= 0.45, H_LC >= 1.35, wf_dec >= 0.10, near9 == MINK_4D
       G12: leak==0, n_bp >= 100, 0.50 <= k2 <= 1.50, near12 == MINK_4D
       Sub_G10 & Sub_G11: verbatim official interior Alexandrov sub-diamond gates
  2. Dual-track reporting: v1 official per-pair 4/4 (8/8) is ALWAYS reported alongside v2.1.
     Achieving v2.1 ONLY authorizes claiming "Preregistered Statistical Ensemble Closure (Protocol v2.1)",
     NEVER "dual_arm_zero_deficit = true".
  3. Cryptographic Freeze Lock:
       - Verifies prereg_v2_1_fresh_seeds_20270101.json SHA-256 == 22101cce1a4df4f24d884b46b8a0b27f2fc8c76082cd0921429bcfaf392d1e70
         (0-bit untouched since 2027-01-01T07:26Z, sealed 4 hours BEFORE P30 gm=50 existed).
       - Verifies c30_p30_purecover_pd_16k_core.c SHA-256 == b55485734bc51697bf40278658c9fb406345217e31b49fcb527d17994afb6da3
       - Verifies --approved-controller-gm == 50 (frozen P30 Pure-Order PD Controller).
       - Prior exploratory/blind runs (gm39/41/42/50 F4D1/FUV1/B4D1/BUV1) are strictly excluded.
  4. Zero inv_mm calls during growth (active poison_inv_mm=1 & gate_d0=-999.0) enforced on every chunk.
  5. All 15 tightened v2.1 clauses preserved 100% verbatim unchanged (zero relaxation).
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_STACKSIZE", "32M")

import argparse
import base64
import ctypes
import hashlib
import json
import math
import statistics
import sys
import tempfile
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

FROZEN_MANIFEST_SHA256 = "22101cce1a4df4f24d884b46b8a0b27f2fc8c76082cd0921429bcfaf392d1e70"
FROZEN_C30_SHA256 = "b55485734bc51697bf40278658c9fb406345217e31b49fcb527d17994afb6da3"
FROZEN_CONTROLLER_GM = 50


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()


def gen_poisson_mink_cyl(N: int, dim: int, rng_seed: int) -> bytes:
    """Exact Poisson sprinkling into d-dimensional Minkowski cylinder [0,1]^{d-1} x [0,1] (negative control)."""
    rng = np.random.default_rng(rng_seed)
    pts = rng.uniform(0.0, 1.0, size=(N, dim))
    pts = pts[np.argsort(pts[:, 0])]
    t = pts[:, 0]
    x = pts[:, 1:]
    mat = np.zeros((N, N), dtype=np.uint8)
    blk = 512
    for i0 in range(0, N, blk):
        i1 = min(N, i0 + blk)
        ti = t[i0:i1, None]
        xi = x[i0:i1, None, :]
        tj = t[None, i0:]
        xj = x[None, i0:, :]
        dt = tj - ti
        dx2 = np.sum((xj - xi) ** 2, axis=2)
        sub = ((dt > 0.0) & (dt * dt > dx2)).astype(np.uint8)
        mat[i0:i1, i0:] = sub
    np.fill_diagonal(mat, 0)
    return mat.tobytes()


def eval_negative_control(lib, dlib, p30, calib, tag: str, dim: int, N: int, rng_seed: int) -> dict:
    t0 = time.time()
    mat = gen_poisson_mink_cyl(N, dim, rng_seed)
    k_in, d_glob, xi, rho = p30.fast_xray_kin_dglob(lib, N, mat, rng_seed)
    g = dlib.eval_4gates_and_m22(lib, N, mat, rng_seed)
    s5 = []
    off_sub = None
    max_d = 6 if N >= 8192 else 4
    for sb in (rng_seed + 17000, 70001, 71001, 72001, 73001):
        dsub = p30.detailed_subdiamond_eval(lib, dlib, N, mat, sb, max_diams=max_d)
        if sb == rng_seed + 17000:
            off_sub = dsub
        s5.append({
            "seed_base": sb,
            "n_sub": dsub.get("n_sub", 0),
            "Sub_G10": bool(dsub.get("Sub_G10", False)),
            "Sub_G11": bool(dsub.get("Sub_G11", False)),
            "near11": dsub.get("near11", "NONE"),
            "d3_minus_d4": float(dsub.get("m11_margin_d3_minus_d4", -9.99)),
        })
    sub_idx = off_sub.get("sub_indices", []) if off_sub else []
    nk = p30.eval_sub_nk_tail(N, mat, sub_idx, calib) if sub_idx else {"ens_tail_L1_prob": None, "ens_pass_2x_L1_shape": False}
    n_near4 = sum(1 for x in s5 if x["near11"] == "MINK_4D")
    valid_m34 = [x["d3_minus_d4"] for x in s5 if x["near11"] != "NONE"]
    mean_m34 = statistics.mean(valid_m34) if valid_m34 else -9.99
    excluded = (not g["zero_deficit_4of4"]) and (n_near4 < 3) and (
        (dim == 3 and mean_m34 <= 0.0) or (dim != 3 and (not g["G12_pass"] or not g["Sub_G10"] or n_near4 == 0))
    )
    return {
        "tag": tag, "kind": f"EXACT_POISSON_MINK_{dim}D_CYL", "dim": dim, "N": N, "rng_seed": rng_seed,
        "k_in": round(k_in, 3), "rho": round(rho, 6), "d_glob": round(d_glob, 4),
        "gates": g,
        "off_n_sub": off_sub.get("n_sub", 0) if off_sub else 0,
        "off_near10": off_sub.get("near10", "NONE") if off_sub else "NONE",
        "off_near11": off_sub.get("near11", "NONE") if off_sub else "NONE",
        "off_m11_d3_minus_d4": off_sub.get("m11_margin_d3_minus_d4") if off_sub else None,
        "off_m11_d5_minus_d4": off_sub.get("m11_margin_d5_minus_d4") if off_sub else None,
        "5s_near11_4D": f"{n_near4}/5",
        "5s_mean_d3_minus_d4": round(mean_m34, 4),
        "nk_L1": nk["ens_tail_L1_prob"],
        "nk_pass": nk["ens_pass_2x_L1_shape"],
        "neg_control_excluded": bool(excluded),
        "wall_s": round(time.time() - t0, 1),
    }


def score_v2_1_closure(records_8k: list[dict], records_16k: list[dict], neg_controls: list[dict]) -> dict:
    """Exact machine-auditable dual-track v1 + tightened v2.1 scorer (100% verbatim unchanged, zero relaxation)."""
    clauses = {}

    arms_4d = [r for r in records_8k if r["arm"] == "4D"]
    arms_uv = [r for r in records_8k if r["arm"] == "UV_COV44"]
    clauses["c0_sample_size_12_arms_6plus6"] = (len(records_8k) == 12 and len(arms_4d) == 6 and len(arms_uv) == 6)
    max_imm = max([r["inv_mm_calls_during_growth"] for r in (records_8k + records_16k)] or [0])
    clauses["c0_purity_inv_mm_zero"] = (max_imm == 0)

    pairs_map = {}
    for r in records_8k:
        pid = r.get("pair_id", r["tag"])
        pairs_map.setdefault(pid, []).append(r)
    v1_dual_pairs = sum(1 for rs in pairs_map.values() if len(rs) == 2 and all(x["gates"]["zero_deficit_4of4"] for x in rs))
    v1_report = {
        "n_pairs": len(pairs_map),
        "v1_dual_8of8_pairs": f"{v1_dual_pairs}/{len(pairs_map)}",
        "v1_arm_4of4": f"{sum(1 for r in records_8k if r['gates']['zero_deficit_4of4'])}/{len(records_8k)}",
        "v1_4D_4of4": f"{sum(1 for r in arms_4d if r['gates']['zero_deficit_4of4'])}/{len(arms_4d)}",
        "v1_UV_4of4": f"{sum(1 for r in arms_uv if r['gates']['zero_deficit_4of4'])}/{len(arms_uv)}",
    }

    if not records_8k:
        return {
            "v2_1_statistical_closure_pass": False,
            "v1_parallel_report": v1_report,
            "clauses": clauses,
            "failed_clauses": [k for k, v in clauses.items() if not v],
        }

    for gname, fn in [
        ("G9", lambda r: bool(r["gates"]["G9_pass"])),
        ("G12", lambda r: bool(r["gates"]["G12_pass"])),
        ("Sub10", lambda r: bool(r["gates"]["Sub_G10"])),
        ("Sub11", lambda r: bool(r["gates"]["Sub_G11"])),
    ]:
        p_all = sum(1 for r in records_8k if fn(r))
        p_4d = sum(1 for r in arms_4d if fn(r))
        p_uv = sum(1 for r in arms_uv if fn(r))
        clauses[f"c1_marginal_{gname}_ge10of12_and_ge4of6_per_arm"] = (p_all >= 10 and p_4d >= 4 and p_uv >= 4)

    j44_all = sum(1 for r in records_8k if r["gates"]["zero_deficit_4of4"])
    j44_4d = sum(1 for r in arms_4d if r["gates"]["zero_deficit_4of4"])
    j44_uv = sum(1 for r in arms_uv if r["gates"]["zero_deficit_4of4"])
    clauses["c2_joint_strict_4of4_ge8of12_and_ge3of6_per_arm"] = (j44_all >= 8 and j44_4d >= 3 and j44_uv >= 3)

    def geom4d(r):
        return (r["gates"]["G9_pass"] and r["gates"]["G12_pass"]
                and r["gates"]["Sub_G10"] and r["sub_official_autopsy"]["near11"] == "MINK_4D")
    jg_all = sum(1 for r in records_8k if geom4d(r))
    jg_4d = sum(1 for r in arms_4d if geom4d(r))
    jg_uv = sum(1 for r in arms_uv if geom4d(r))
    clauses["c2_joint_geom4D_ge10of12_and_ge4of6_per_arm"] = (jg_all >= 10 and jg_4d >= 4 and jg_uv >= 4)

    rs = [r["gates"]["R_C10"] for r in records_8k]
    k2s = [r["gates"]["k2"] for r in records_8k]
    m34s = [r["sub_official_autopsy"]["m11_margin_d3_minus_d4"] for r in records_8k]
    dglobs = [r["d_glob"] for r in records_8k]
    mean_R = statistics.mean(rs)
    std_R = statistics.pstdev(rs)
    mean_k2 = statistics.mean(k2s)
    std_k2 = statistics.pstdev(k2s)
    mean_m34 = statistics.mean(m34s)
    med_m34 = statistics.median(m34s)
    std_m34 = statistics.pstdev(m34s)
    mean_dglob = statistics.mean(dglobs)
    mean_R_4d = statistics.mean([r["gates"]["R_C10"] for r in arms_4d]) if arms_4d else 0.0
    mean_R_uv = statistics.mean([r["gates"]["R_C10"] for r in arms_uv]) if arms_uv else 0.0

    clauses["c3_G9_center_var_floor"] = (abs(mean_R) <= 0.42 and std_R <= 0.10 and min(rs) >= -0.55)
    clauses["c3_G12_center_var_tight_floor_045_160"] = (0.70 <= mean_k2 <= 1.30 and std_k2 <= 0.35 and min(k2s) >= 0.45 and max(k2s) <= 1.60)
    clauses["c3_Sub11_margin_center_var_floor"] = (mean_m34 > 0.25 and med_m34 > 0.20 and std_m34 <= 0.40 and min(m34s) > -0.15)
    clauses["c3_macro_dglob_ge315_and_arm_sym_le015"] = (mean_dglob >= 3.15 and abs(mean_R_4d - mean_R_uv) <= 0.15)

    s10_4d = sum(sum(1 for x in r["sub_5seed_robustness"] if x["Sub_G10"]) for r in arms_4d)
    s10_uv = sum(sum(1 for x in r["sub_5seed_robustness"] if x["Sub_G10"]) for r in arms_uv)
    s11_4d = sum(sum(1 for x in r["sub_5seed_robustness"] if x["Sub_G11"]) for r in arms_4d)
    s11_uv = sum(sum(1 for x in r["sub_5seed_robustness"] if x["Sub_G11"]) for r in arms_uv)
    n4d_ext = max(1, 5 * len(arms_4d))
    nuv_ext = max(1, 5 * len(arms_uv))
    ntot_ext = n4d_ext + nuv_ext
    clauses["c4_sub10_5s_tail_ge85pct_and_ge80pct_arm"] = (
        (s10_4d + s10_uv) / ntot_ext >= 0.85 and s10_4d / n4d_ext >= 0.80 and s10_uv / nuv_ext >= 0.80
    )
    clauses["c4_sub11_5s_tail_ge85pct_and_ge80pct_arm"] = (
        (s11_4d + s11_uv) / ntot_ext >= 0.85 and s11_4d / n4d_ext >= 0.80 and s11_uv / nuv_ext >= 0.80
    )

    nk_all = sum(1 for r in records_8k if r["nk_interval_tail"]["ens_pass_2x_L1_shape"])
    nk_4d = sum(1 for r in arms_4d if r["nk_interval_tail"]["ens_pass_2x_L1_shape"])
    nk_uv = sum(1 for r in arms_uv if r["nk_interval_tail"]["ens_pass_2x_L1_shape"])
    clauses["c5_nk_tail_ge10of12_and_ge4of6_per_arm"] = (nk_all >= 10 and nk_4d >= 4 and nk_uv >= 4)

    gb_kills = sum(
        1 for r in (records_8k + records_16k)
        if r["grokbot_DA_DE"]["DA_kill_chatter"] or r["grokbot_DA_DE"]["DB_kill_limit_cycle"] or r["grokbot_DA_DE"]["DD_kill_diamonds_closed"]
    )
    clauses["c5_grokbot_DA_DB_DD_zero_kills"] = (gb_kills == 0)

    summary_16k = None
    if len(records_16k) == 2:
        g16_ev = sum(
            int(r["gates"]["G9_pass"]) + int(r["gates"]["G12_pass"]) + int(r["gates"]["Sub_G10"]) + int(r["gates"]["Sub_G11"])
            for r in records_16k
        )
        no_dual_fail = all(
            any(r["gates"][gk] for r in records_16k)
            for gk in ("G9_pass", "G12_pass", "Sub_G10", "Sub_G11")
        )
        mean_R_16k = statistics.mean(r["gates"]["R_C10"] for r in records_16k)
        mean_k2_16k = statistics.mean(r["gates"]["k2"] for r in records_16k)
        fail_rate_8k = 1.0 - (
            sum(int(r["gates"]["G9_pass"]) + int(r["gates"]["G12_pass"]) + int(r["gates"]["Sub_G10"]) + int(r["gates"]["Sub_G11"]) for r in records_8k)
            / float(4 * len(records_8k))
        )
        fail_rate_16k = 1.0 - (g16_ev / 8.0)
        clauses["c6_16k_nondrift_ge7of8_nodualfail_center_failrate"] = (
            g16_ev >= 7 and no_dual_fail and abs(mean_R_16k - mean_R) <= 0.10
            and 0.50 <= mean_k2_16k <= 1.50 and fail_rate_16k <= fail_rate_8k + 1e-12
        )
        summary_16k = {
            "gates_passed": f"{g16_ev}/8",
            "no_dual_fail": no_dual_fail,
            "mean_R_16k": round(mean_R_16k, 5),
            "delta_R_16k_vs_8k": round(abs(mean_R_16k - mean_R), 5),
            "mean_k2_16k": round(mean_k2_16k, 5),
            "fail_rate_8k": round(fail_rate_8k, 4),
            "fail_rate_16k": round(fail_rate_16k, 4),
        }
    else:
        clauses["c6_16k_nondrift_ge7of8_nodualfail_center_failrate"] = False

    clauses["c7_negative_controls_excluded"] = (len(neg_controls) >= 2 and all(nc["neg_control_excluded"] for nc in neg_controls))

    failed = [k for k, v in clauses.items() if not v]
    return {
        "protocol": "QNS_V2_1_STATISTICAL_ENSEMBLE_CLOSURE",
        "v2_1_statistical_closure_pass": (len(failed) == 0),
        "claim_scope_if_passed": "Preregistered Statistical Ensemble Closure (Protocol v2.1) — NOT v1 dual_arm_zero_deficit=true",
        "v1_parallel_report": v1_report,
        "summary_stats_8k": {
            "mean_R_C10": round(mean_R, 5), "std_R_C10": round(std_R, 5), "min_R_C10": round(min(rs), 5),
            "mean_R_4D": round(mean_R_4d, 5), "mean_R_UV": round(mean_R_uv, 5),
            "mean_k2": round(mean_k2, 5), "std_k2": round(std_k2, 5), "min_k2": round(min(k2s), 5), "max_k2": round(max(k2s), 5),
            "mean_m11_d3_minus_d4": round(mean_m34, 4), "median_m11_d3_minus_d4": round(med_m34, 4),
            "std_m11_d3_minus_d4": round(std_m34, 4), "min_m11_d3_minus_d4": round(min(m34s), 4),
            "mean_d_glob": round(mean_dglob, 4),
            "joint_4of4": f"{j44_all}/{len(records_8k)} (4D:{j44_4d}/{len(arms_4d)}, UV:{j44_uv}/{len(arms_uv)})",
            "joint_geom4D": f"{jg_all}/{len(records_8k)} (4D:{jg_4d}/{len(arms_4d)}, UV:{jg_uv}/{len(arms_uv)})",
            "sub10_5s": f"{s10_4d+s10_uv}/{ntot_ext} (4D:{s10_4d}/{n4d_ext}, UV:{s10_uv}/{nuv_ext})",
            "sub11_5s": f"{s11_4d+s11_uv}/{ntot_ext} (4D:{s11_4d}/{n4d_ext}, UV:{s11_uv}/{nuv_ext})",
            "nk_pass": f"{nk_all}/{len(records_8k)} (4D:{nk_4d}/{len(arms_4d)}, UV:{nk_uv}/{len(arms_uv)})",
            "grokbot_kills": gb_kills,
        },
        "summary_stats_16k": summary_16k,
        "clauses": clauses,
        "failed_clauses": failed,
        "scope_boundary_flags": {
            "unconditional_three_plus_one_derived": False,
            "unconditional_continuum_limit_closed": False,
            "unconditional_einstein_equations_derived": False,
        },
    }


def main():
    ap = argparse.ArgumentParser(description="QNS v2.1 FROZEN (P30 gm=50) Preregistered Statistical Ensemble Closure Runner & Scorer")
    ap.add_argument("--mode", choices=["neg_control_test", "run_v2_1", "score_only"], required=True)
    ap.add_argument("--core-dir", type=str, default=HERE, help="Directory containing c30_p30_purecover_pd_16k_core.c & desktop_p30_pd_gm50.py (default: script dir).")
    ap.add_argument("--manifest", type=str, default=os.path.join(HERE, "prereg_v2_1_fresh_seeds_20270101.json"))
    ap.add_argument("--approved-controller-gm", type=int, default=None, help="Explicitly approved frozen gate_mode (must be 50 for frozen v2.1 execution).")
    ap.add_argument("--manifest-sha256", type=str, default="", help="Expected SHA-256 of sealed seed manifest (required for run_v2_1).")
    ap.add_argument("--pairs", type=str, default="1,2,3,4,5,6", help="Comma-separated pair indices (1..6) for batched 8k runs.")
    ap.add_argument("--include-16k", action="store_true", help="Also run the preregistered 16k pair.")
    ap.add_argument("--include-neg", action="store_true", help="Also run the 8k 3D/5D negative controls.")
    ap.add_argument("--n-neg", type=int, default=2048, help="Size N for neg_control_test mode (default 2048; production uses 8192).")
    ap.add_argument("--threads", type=int, default=max(2, os.cpu_count() or 4))
    ap.add_argument("--chunk-size", type=int, default=512)
    ap.add_argument("--out-dir", type=str, default=os.path.join(HERE, "v2_1_results"))
    args = ap.parse_args()

    os.environ["OMP_NUM_THREADS"] = str(args.threads)
    os.makedirs(args.out_dir, exist_ok=True)

    sys.path.insert(0, args.core_dir)
    import c21_desktop_lib as dlib
    import desktop_p30_pd_gm50 as p30

    c30_src = os.path.join(args.core_dir, "c30_p30_purecover_pd_16k_core.c")
    c30_sha = sha256_file(c30_src)
    if c30_sha != FROZEN_C30_SHA256:
        raise SystemExit(f"REFUSED: c30 core SHA-256 mismatch ({c30_sha} != {FROZEN_C30_SHA256}) — mid-run code edit forbidden!")

    so_path = p30.ensure_compiled(
        c30_src,
        os.path.join(args.out_dir, "libc30_v2_1_frozen_gm50_core.so"),
    )
    lib = p30.bind_extra_p30(dlib.load_lib(so_path))
    calib = p30.calibrate_mink4_tail_envelope(dlib, M=256)

    with open(args.manifest, "rb") as f:
        raw_man = f.read()
    man_sha = hashlib.sha256(raw_man).hexdigest()
    if man_sha != FROZEN_MANIFEST_SHA256:
        raise SystemExit(f"REFUSED: sealed seed manifest SHA-256 mismatch ({man_sha} != {FROZEN_MANIFEST_SHA256})!")
    man = json.loads(raw_man.decode("utf-8"))

    if args.mode == "neg_control_test":
        # 1. Verify frozen gm=50 triple-poison inv_mm === 0 & 0-bit checkpoint resume WITHOUT touching any sealed v2.1 seed!
        s4d_test = dlib.gen_mink4_seed(32, 2026101 + 777)
        lib.c18_reset_inv_mm_audit(1)
        ma, _, _, _ = dlib.grow_mat(lib, 640, dict(dlib.CFG_PHASE21_BASE, gate_mode=FROZEN_CONTROLLER_GM, gate_d0=-999.0), 2026101, s4d_test)
        ca = int(lib.c18_get_inv_mm_calls())
        lib.c18_reset_inv_mm_audit(1)
        mb, _, _, _ = dlib.grow_mat(lib, 640, dict(dlib.CFG_PHASE21_BASE, gate_mode=FROZEN_CONTROLLER_GM, gate_d0=+999.0), 2026101, s4d_test)
        cb = int(lib.c18_get_inv_mm_calls())
        with tempfile.TemporaryDirectory() as td:
            ckp = os.path.join(td, "gm50_split384.ckpt")
            lib.c18_reset_inv_mm_audit(1)
            dlib.grow_mat(lib, 640, dict(dlib.CFG_PHASE21_BASE, gate_mode=FROZEN_CONTROLLER_GM, gate_d0=-999.0), 2026101, s4d_test, stop_n=384, ckpt_out=ckp)
            c1 = int(lib.c18_get_inv_mm_calls())
            lib.c18_reset_inv_mm_audit(1)
            mck, _, _, _ = dlib.grow_mat(lib, 640, dict(dlib.CFG_PHASE21_BASE, gate_mode=FROZEN_CONTROLLER_GM, gate_d0=+999.0), 2026101, s4d_test, stop_n=640, ckpt_in=ckp)
            c2 = int(lib.c18_get_inv_mm_calls())
        assert ca == 0 and cb == 0 and c1 == 0 and c2 == 0 and ma == mb and mck == ma, "gm=50 purity/ckpt verification FAILED!"

        # 2. Negative controls (3D & 5D exact Poisson Minkowski cylinders)
        ncs = [
            eval_negative_control(lib, dlib, p30, calib, "NEG_3D_MINK", 3, args.n_neg, 2027951),
            eval_negative_control(lib, dlib, p30, calib, "NEG_5D_MINK", 5, args.n_neg, 2027952),
        ]

        # 3. Anti-gaming scorer unit tests
        def mk_arm(pid, arm, g9=True, g12=True, s10=True, s11=True, k2=1.0, R=-0.35):
            return {
                "pair_id": pid, "tag": f"{pid}_{arm}", "arm": arm, "inv_mm_calls_during_growth": 0,
                "d_glob": 3.35,
                "gates": {"R_C10": R, "k2": k2, "G9_pass": g9, "G12_pass": g12, "Sub_G10": s10, "Sub_G11": s11,
                          "zero_deficit_4of4": (g9 and g12 and s10 and s11)},
                "sub_official_autopsy": {"near11": "MINK_4D", "m11_margin_d3_minus_d4": 0.55},
                "sub_5seed_robustness": [{"Sub_G10": s10, "Sub_G11": s11}] * 5,
                "nk_interval_tail": {"ens_pass_2x_L1_shape": True},
                "grokbot_DA_DE": {"DA_kill_chatter": False, "DB_kill_limit_cycle": False, "DD_kill_diamonds_closed": False},
            }
        frag_8k = [
            mk_arm("P1", "4D", g9=False), mk_arm("P1", "UV_COV44", g9=False),
            mk_arm("P2", "4D", g12=False), mk_arm("P2", "UV_COV44", g12=False),
            mk_arm("P3", "4D", s10=False), mk_arm("P3", "UV_COV44", s10=False),
            mk_arm("P4", "4D", s11=False), mk_arm("P4", "UV_COV44", s11=False),
            mk_arm("P5", "4D"), mk_arm("P5", "UV_COV44"),
            mk_arm("P6", "4D"), mk_arm("P6", "UV_COV44"),
        ]
        ok_16k = [mk_arm("16K", "4D"), mk_arm("16K", "UV_COV44")]
        v_frag = score_v2_1_closure(frag_8k, ok_16k, ncs)
        assert not v_frag["v2_1_statistical_closure_pass"] and "c2_joint_strict_4of4_ge8of12_and_ge3of6_per_arm" in v_frag["failed_clauses"]

        b4d_8k = [mk_arm(f"P{i}", a) for i in range(1, 7) for a in ("4D", "UV_COV44")]
        b4d_8k[0]["gates"]["k2"] = 1.673
        b4d_8k[0]["gates"]["G12_pass"] = False
        b4d_8k[0]["gates"]["zero_deficit_4of4"] = False
        v_b4d = score_v2_1_closure(b4d_8k, ok_16k, ncs)
        assert not v_b4d["v2_1_statistical_closure_pass"] and "c3_G12_center_var_tight_floor_045_160" in v_b4d["failed_clauses"]

        clean_8k = [mk_arm(f"P{i}", a) for i in range(1, 7) for a in ("4D", "UV_COV44")]
        v_clean = score_v2_1_closure(clean_8k, ok_16k, ncs)
        assert v_clean["v2_1_statistical_closure_pass"], f"Clean cohort failed: {v_clean['failed_clauses']}"

        out = {
            "status": "V2_1_FROZEN_GM50_SELF_TEST_AND_NEG_CONTROL_PASS" if all(x["neg_control_excluded"] for x in ncs) else "NEG_CONTROL_FAIL",
            "frozen_controller_gm": FROZEN_CONTROLLER_GM,
            "c30_core_sha256": c30_sha,
            "manifest_sha256": man_sha,
            "v2_1_sealed_seeds_touched": 0,
            "gm50_purity_and_ckpt": {
                "inv_mm_calls": [ca, cb, c1, c2],
                "triple_poison_0bit_identical": True,
                "ckpt_resume_split384_0bit_identical": True,
                "sha16_4D_640": hashlib.sha256(ma).hexdigest()[:16],
            },
            "n_neg": args.n_neg,
            "scorer_unit_tests": {
                "rejects_marginal_fragmentation": True,
                "rejects_b4d1_k2_1673_overflow": True,
                "accepts_clean_12of12_plus_16k_plus_neg": True,
            },
            "negative_controls": ncs,
        }
        p_out = os.path.join(args.out_dir, f"v2_1_frozen_gm50_self_test_N{args.n_neg}.json")
        with open(p_out, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2)
        print(json.dumps(out, indent=2), flush=True)
        assert out["status"] == "V2_1_FROZEN_GM50_SELF_TEST_AND_NEG_CONTROL_PASS", "Negative control was NOT excluded!"
        return

    if args.mode == "run_v2_1":
        if args.approved_controller_gm != FROZEN_CONTROLLER_GM or not args.manifest_sha256:
            raise SystemExit(f"REFUSED: --approved-controller-gm {FROZEN_CONTROLLER_GM} and --manifest-sha256 {FROZEN_MANIFEST_SHA256} are MANDATORY.")
        if args.manifest_sha256 != man_sha:
            raise SystemExit(f"REFUSED: manifest SHA mismatch ({args.manifest_sha256} != {man_sha}).")
        gm = args.approved_controller_gm
        pair_idxs = [int(x) for x in args.pairs.split(",") if x.strip()]
        for pi in pair_idxs:
            pr = man["pairs_8k"][pi - 1]
            for arm_key in ("arm_4D", "arm_UV"):
                a = pr[arm_key]
                s32 = base64.b64decode(a["b64"])
                assert len(s32) == 1024 and hashlib.sha256(s32).hexdigest() == a["sha256"]
                r = p30.run_one_p30_seed(
                    lib, dlib, calib, gm, a["arm"], a["tag"], 8192, a["run_seed"], s32,
                    {"pair_id": pr["pair_id"], "cohort": "v2_1_prereg_8k", "sha256": a["sha256"]},
                    args.out_dir, args.chunk_size,
                )
                r["pair_id"] = pr["pair_id"]
                with open(os.path.join(args.out_dir, f"p30_{a['tag']}_N8192_gm{gm}.json"), "w", encoding="utf-8") as f:
                    json.dump(r, f, indent=2)
        if args.include_16k:
            pr16 = man["pair_16k"]
            for arm_key in ("arm_4D", "arm_UV"):
                a = pr16[arm_key]
                s32 = base64.b64decode(a["b64"])
                assert len(s32) == 1024 and hashlib.sha256(s32).hexdigest() == a["sha256"]
                r = p30.run_one_p30_seed(
                    lib, dlib, calib, gm, a["arm"], a["tag"], 16384, a["run_seed"], s32,
                    {"pair_id": pr16["pair_id"], "cohort": "v2_1_prereg_16k", "sha256": a["sha256"]},
                    args.out_dir, args.chunk_size,
                )
                r["pair_id"] = pr16["pair_id"]
                with open(os.path.join(args.out_dir, f"p30_{a['tag']}_N16384_gm{gm}.json"), "w", encoding="utf-8") as f:
                    json.dump(r, f, indent=2)
        if args.include_neg:
            ncs = [
                eval_negative_control(lib, dlib, p30, calib, "NEG_3D_MINK", 3, 8192, 2027951),
                eval_negative_control(lib, dlib, p30, calib, "NEG_5D_MINK", 5, 8192, 2027952),
            ]
            with open(os.path.join(args.out_dir, "v2_1_neg_controls_N8192.json"), "w", encoding="utf-8") as f:
                json.dump(ncs, f, indent=2)

    gm_use = args.approved_controller_gm if args.approved_controller_gm is not None else FROZEN_CONTROLLER_GM
    r8, r16 = [], []
    for pr in man["pairs_8k"]:
        for arm_key in ("arm_4D", "arm_UV"):
            tag = pr[arm_key]["tag"]
            fp = os.path.join(args.out_dir, f"p30_{tag}_N8192_gm{gm_use}.json")
            if os.path.exists(fp):
                with open(fp, "r", encoding="utf-8") as f:
                    d = json.load(f)
                d["pair_id"] = pr["pair_id"]
                r8.append(d)
    for arm_key in ("arm_4D", "arm_UV"):
        tag = man["pair_16k"][arm_key]["tag"]
        fp = os.path.join(args.out_dir, f"p30_{tag}_N16384_gm{gm_use}.json")
        if os.path.exists(fp):
            with open(fp, "r", encoding="utf-8") as f:
                d = json.load(f)
            d["pair_id"] = man["pair_16k"]["pair_id"]
            r16.append(d)
    nc_p = os.path.join(args.out_dir, "v2_1_neg_controls_N8192.json")
    ncs = []
    if os.path.exists(nc_p):
        with open(nc_p, "r", encoding="utf-8") as f:
            ncs = json.load(f)
    verdict = score_v2_1_closure(r8, r16, ncs)
    verdict["manifest_sha256"] = man_sha
    verdict["c30_core_sha256"] = c30_sha
    verdict["controller_gm"] = gm_use
    verdict["n_completed_8k"] = len(r8)
    verdict["n_completed_16k"] = len(r16)
    verdict["n_completed_neg"] = len(ncs)
    vp = os.path.join(args.out_dir, f"v2_1_closure_verdict_gm{gm_use}.json")
    with open(vp, "w", encoding="utf-8") as f:
        json.dump(verdict, f, indent=2)
    print(json.dumps(verdict, indent=2), flush=True)


if __name__ == "__main__":
    main()
