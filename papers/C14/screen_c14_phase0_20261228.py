#!/usr/bin/env python3
"""Phase-0 Screening for Canonical Pure-Order VCSRG44 Parameters (Cosmogenesis Paper 15 / C-14 V1).

Stage 1: N=2048 head-to-head on matched 4D (S978) and UV Cov(4,4) (U2) seeds.
Stage 2: Top candidates promoted to N=4096 (S978 + U2) and N=512 8-rep 12-Gate Dodeca check.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
import sys
import time

C14_DIR = os.path.dirname(os.path.abspath(__file__))
if C14_DIR not in sys.path:
    sys.path.insert(0, C14_DIR)

import c14_common_20261228 as c14  # noqa: E402

CANDIDATES = {
    "M1_145_85_w50_cr35": c14.with_vcsrg44(c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5), 1.45, 0.85, 0.50, 0.05, 0.35, 1),
    "V1_142_88_w60_cr38": c14.with_vcsrg44(c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5), 1.42, 0.88, 0.60, 0.05, 0.38, 1),
    "V2_140_90_w65_cr38": c14.with_vcsrg44(c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5), 1.40, 0.90, 0.65, 0.05, 0.38, 1),
    "V3_145_90_w75_cr40": c14.with_vcsrg44(c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5), 1.45, 0.90, 0.75, 0.05, 0.40, 1),
    "V4_142_85_w75_cr38": c14.with_vcsrg44(c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5), 1.42, 0.85, 0.75, 0.05, 0.38, 1),
    "V5_145_95_w80_cr42": c14.with_vcsrg44(c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5), 1.45, 0.95, 0.80, 0.05, 0.42, 1),
}


def eval_one(args):
    name, cfg, N, is_uv = args
    t0 = time.time()
    if is_uv:
        uv_seeds, _ = c14.draw_cov44_uv_seeds(1, N_seed=32, seed_base=1360555)
        s32 = uv_seeds[0]
        seed = 1360001
    else:
        s32 = None
        seed = 978001
    mat, tr, _, gt, dl, _ = c14.grow_c14_mat(N, cfg, seed, seed_mat_32=s32)
    xr = c14.xray_c9(N, mat, seed + 11)
    m9 = c14.eval_mirror9_c10_single(N, mat, 0.0, seed + 22)
    m12 = c14.eval_mirror12_single(N, mat, seed + 33)
    m16 = c14.eval_mirror16_single(N, mat, n_probes=32, n_bases=16)
    g_end = sum(gt[-128:]) / 128.0
    lam_end = sum(tr[-128:]) / 128.0
    dt = time.time() - t0
    return (
        name, "UV" if is_uv else "4D", N,
        {
            "d_MM": round(xr["d_MM"], 4),
            "h": round(xr["h"], 2),
            "k_in": round(xr["k_in"], 2),
            "R_C10": round(m9["mean_R_bulk"], 4),
            "HLC": round(m9["huygens_ratio"], 3),
            "k2": round(m12["kappa2"], 4),
            "g_end": round(g_end, 3),
            "lam_end": round(lam_end, 3),
            "dS_ir": round(m16["dS_ir"], 3),
            "dt_s": round(dt, 1),
        },
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["s1", "s2", "s3"], default="s1")
    ap.add_argument("--names", nargs="*", default=None)
    args = ap.parse_args()

    if args.stage == "s1":
        names = args.names or list(CANDIDATES.keys())
        jobs = [(nm, CANDIDATES[nm], 2048, is_uv) for nm in names for is_uv in (False, True)]
        res = {}
        from concurrent.futures import as_completed
        with ProcessPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(eval_one, j) for j in jobs]
            for fut in as_completed(futs):
                nm, arm, N, row = fut.result()
                res.setdefault(nm, {})[arm] = row
                print(
                    f"[{nm:18s} | {arm} @{N}] dMM={row['d_MM']:.4f} R={row['R_C10']:+.4f} "
                    f"HLC={row['HLC']:.2f} k2={row['k2']:.3f} g={row['g_end']:.2f} "
                    f"lam={row['lam_end']:.2f} dS_ir={row['dS_ir']:.2f} ({row['dt_s']}s)",
                    flush=True,
                )
        with open(os.path.join(C14_DIR, "_screen_s1_2048.json"), "w") as f:
            json.dump(res, f, indent=2)
    elif args.stage == "s2":
        names = args.names or ["S1_140_75_w50_cr35", "S2_140_72_w35_cr35"]
        jobs = [(nm, CANDIDATES[nm], 4096, is_uv) for nm in names for is_uv in (False, True)]
        res = {}
        from concurrent.futures import as_completed
        with ProcessPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(eval_one, j) for j in jobs]
            for fut in as_completed(futs):
                nm, arm, N, row = fut.result()
                res.setdefault(nm, {})[arm] = row
                print(
                    f"[{nm:18s} | {arm} @{N}] dMM={row['d_MM']:.4f} R={row['R_C10']:+.4f} "
                    f"HLC={row['HLC']:.2f} k2={row['k2']:.3f} g={row['g_end']:.2f} "
                    f"lam={row['lam_end']:.2f} dS_ir={row['dS_ir']:.2f} ({row['dt_s']}s)",
                    flush=True,
                )
        with open(os.path.join(C14_DIR, "_screen_s2_4096.json"), "w") as f:
            json.dump(res, f, indent=2)
    elif args.stage == "s3":
        names = args.names or ["S2_140_72_w35_cr35"]
        for nm in names:
            cfg = CANDIDATES[nm]
            r4d, p4d = c14.run_c14_n512_12gate_model(nm, cfg, reps=8, seed_base=14100)
            uv8, _ = c14.draw_cov44_uv_seeds(8, N_seed=32, seed_base=14200)
            ruv, puv = c14.run_c14_n512_12gate_model(
                nm + "_UV", cfg, reps=8, seed_base=14200, uv_seeds=uv8,
                eval_ir_slice=True, eval_ir_subdiam=True,
            )
            print(f"\n=== 12-Gate N=512 Audit: {nm} ===", flush=True)
            print("  4D:", r4d.get("gates_passed_12"), "/12 | gates:", r4d.get("gates"), "| dMM:", r4d.get("d_MM"), "| m9:", r4d.get("mirror9_c10", {}).get("adaptive_eps", {}).get("mean_R_bulk"), "| k2:", r4d.get("mirror12", {}).get("stats", {}).get("kappa2"), "| pur4:", p4d, flush=True)
            print("  UV:", ruv.get("gates_passed_12"), "/12 | gates:", ruv.get("gates"), "| dMM:", ruv.get("d_MM"), "| m9:", ruv.get("mirror9_c10", {}).get("adaptive_eps", {}).get("mean_R_bulk"), "| k2:", ruv.get("mirror12", {}).get("stats", {}).get("kappa2"), "| pur4:", puv, flush=True)


if __name__ == "__main__":
    main()
