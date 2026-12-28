#!/usr/bin/env python3
"""Track C-12D (Cosmogenesis Paper 13 / Phase 12):
Multi-Rep N=4096 SCOV_LOC_G35 Drift Cure, Multi-Seed N=4096 (128x Volume) Cov(4,4) UV-to-IR Thaw,
and First-Ever N=8192 (256x Volume) SCOV_LOC_G35 Scaling.

Trajectories (chunked with bit-exact checkpoints; compressed matrices saved to _c12_mats/):
  Block D1 (Matched-seed 4D N=4096 vs Paper 12):
    1) C12_SCOV_CSRG_N4096_S978  : 4D seed, matched seed 978001
    2) C12_SCOV_CSRG_N4096_R1    : 4D seed, matched seed 1043001
    3) C12_SCOV_CSRG_N4096_R2    : 4D seed, matched seed 1044001
  Block D2 (Multi-seed N=4096 128x Cov(4,4) UV-to-IR Thaw):
    4) C12_UV_COV44_SCOV_N4096_U1: Paper-12 exact matched Cov(4,4) UV seed (1160555 / 1160001)
    5) C12_UV_COV44_SCOV_N4096_U2: Fresh independent Cov(4,4) UV seed (1360555 / 1360001)
    6) C12_UV_COV44_SCOV_N4096_U3: Fresh independent Cov(4,4) UV seed (1361555 / 1361001)
  Block D3 (First-Ever N=8192 256x SCOV_LOC_G35 Scaling):
    7) C12_SCOV_CSRG_N8192_S978  : Bit-exact continuation of S978 from N=4096 -> N=8192!

Usage: --run TAG | --merge  [--lo-frac F --hi-frac F --lo-cap I --hi-cap I]
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import math
import os
import sys
import time
import zlib

C12_DIR = os.path.dirname(os.path.abspath(__file__))
if C12_DIR not in sys.path:
    sys.path.insert(0, C12_DIR)

import c12_common_20261227 as c12  # noqa: E402

PARTS = os.path.join(C12_DIR, "_c12d_parts")
MATS = os.path.join(C12_DIR, "_c12_mats")
CKPTS = os.path.join(C12_DIR, "_c12d_ckpts")
OUT_JSON = os.path.join(C12_DIR, "c12d_n4096_uv_and_n8192_scov_20261227.json")

TRAJ_SPECS = {
    "C12_SCOV_CSRG_N4096_S978":   (4096, 978001,  False, 0),
    "C12_SCOV_CSRG_N4096_R1":     (4096, 1043001, False, 0),
    "C12_SCOV_CSRG_N4096_R2":     (4096, 1044001, False, 0),
    "C12_UV_COV44_SCOV_N4096_U1": (4096, 1160001, True,  1160555),
    "C12_UV_COV44_SCOV_N4096_U2": (4096, 1360001, True,  1360555),
    "C12_UV_COV44_SCOV_N4096_U3": (4096, 1361001, True,  1361555),
    "C12_SCOV_CSRG_N8192_S978":   (8192, 978001,  False, 0),
}


def eval_both_m9(N: int, mat: bytes, seed: int) -> dict:
    m9_c9 = c12.eval_mirror9_ensemble_c9(N, [mat], seed)
    m9_c10 = c12.eval_mirror9_c10_ensemble(N, [mat], seed)
    return {"c9_fixed_floor": m9_c9, "c10_adaptive_eps": m9_c10}


def evaluate_large_mat(name: str, mat: bytes, N: int, seed: int, extra: dict) -> dict:
    t0 = time.time()
    pre = lambda n: mat if n == N else c12.prefix_mat(mat, N, n)  # noqa: E731
    ns = [n for n in (32, 64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    xr = {}
    for i, n in enumerate(ns):
        x = c12.xray_c9(n, pre(n), seed + 1 + i)
        xr[str(n)] = {k: round(x[k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
    alpha = round(math.log(max(1.0, xr[str(N)]["h"]) / max(1.0, xr["32"]["h"])) / math.log(N / 32.0), 4)

    nb = min(N, 4096)
    a_bg = (ctypes.c_uint8 * (nb * nb)).from_buffer_copy(pre(nb))
    g = (ctypes.c_double * 12)()
    c12.LIB12.eval_geodesic_vol_tau_c5(nb, a_bg, g)

    m9_ns = [n for n in ns if n >= 1024]
    m9 = {str(n): eval_both_m9(n, pre(n), seed + 5000 + 2000 * k) for k, n in enumerate(m9_ns)}
    m12 = {str(n): c12.eval_mirror12_ensemble(n, [pre(n)], seed + 9000 + n) for n in m9_ns}

    # Tail-slab [N-256, N)
    ir_tail = c12.slice_mat(mat, N, N - 256, N)
    d_tail = c12.xray_c9(256, ir_tail, seed + 12000)["d_MM"]
    m10_t, p10t = c12.eval_mirror10_ensemble_c9(256, [ir_tail], seed + 13000)
    m11_t, p11t = c12.eval_mirror11_ensemble_c9(256, [ir_tail], seed + 15000)

    # Coordinate-free late-epoch interior open Alexandrov sub-diamonds I(x, y)
    xmin = 1024 if N == 4096 else 2048
    max_d = 4 if N == 4096 else 6
    sub_r, ps = c12.eval_subdiamond_qft_c11(
        N, mat, seed + 17000, x_min=xmin, M_min=200, M_max=310, M_target=256, max_ov=0.25, max_diams=max_d,
    )
    if sub_r["n_subdiamonds"] == 0:
        sub_r, ps = c12.eval_subdiamond_qft_c11(
            N, mat, seed + 17500, x_min=max(32, xmin // 2), M_min=160, M_max=310, M_target=256, max_ov=0.35, max_diams=max_d,
        )

    # Mirror #14 Cauchy-cut symplectic flux conservation on full N=4096 / N=8192 matrix
    m14 = c12.eval_mirror14_single(N, mat, eps_in=0.0, eps_floor=0.004, n_cuts=8 if N == 4096 else 6)

    max_pur4 = max(p10t, p11t, ps)
    out = {
        "name": name, "N": N, "seed": seed, "mat_sha256": hashlib.sha256(mat).hexdigest(),
        **extra,
        "eval_s": round(time.time() - t0, 1),
        "checkpoints": xr,
        f"alpha_h_32_{N}": alpha,
        f"d_BG_{nb}": round(float(g[2]), 4),
        f"R2_BG_{nb}": round(float(g[3]), 4),
        "mirror9": m9,
        "mirror12_m05": m12,
        "mirror14_conservation": m14,
        f"tail_slab_{N-256}_{N}": {
            "d_MM": round(d_tail, 4),
            "G10_tail": bool(m10_t["classification"]["gate10_pass"]),
            "G11_tail": bool(m11_t["classification"]["gate11_pass"]),
            "mirror10": m10_t, "mirror11": m11_t,
        },
        "interior_subdiamonds": sub_r,
        "max_sj4_purity": max_pur4,
    }
    m9f = m9[str(N)]["c10_adaptive_eps"]
    m12f = m12[str(N)]
    print(
        f"  [DONE] {name:28s} N={N} | d={xr['32']['d_MM']:.2f}->{xr[str(N)]['d_MM']:.2f} dBG={float(g[2]):.2f} | "
        f"g_end={extra.get('gate_end', 0):.3f} dloc_end={extra.get('dloc_end', 0):.2f} | "
        f"R10={m9f['adaptive_eps']['mean_R_bulk']:+.3f} H10={m9f['adaptive_eps']['huygens_ratio']:.2f} G9={m9f['classification']['gate9_pass']} | "
        f"k2={m12f['stats']['kappa2']:.3f} G12={m12f['classification']['gate12_pass']} | "
        f"Sub={sub_r['G10_subdiam']}/{sub_r['G11_subdiam']}(n={sub_r['n_subdiamonds']}) | "
        f"M14_GS={m14['max_green_stokes_err']:.2e}",
        flush=True,
    )
    return out


def run_one(tag: str, scov_kw: dict):
    os.makedirs(PARTS, exist_ok=True)
    os.makedirs(MATS, exist_ok=True)
    os.makedirs(CKPTS, exist_ok=True)
    N, seed, is_uv, uv_sb = TRAJ_SPECS[tag]
    cfg = c12.with_gate(c12.CFG_CSRG41, gate_mode=4, d0=3.5, w=0.3, alpha=0.05, **scov_kw)

    s32 = None
    uv_meta = None
    if is_uv:
        uvs, uv_meta = c12.draw_cov44_uv_seeds(1, 32, uv_sb)
        s32 = uvs[0]

    t0 = time.time()
    print(f"=== Growing {tag} (N={N}, seed={seed}, is_uv={is_uv}) ===", flush=True)
    if N == 4096:
        ck1 = os.path.join(CKPTS, f"{tag}_2048.ckpt")
        ck_keep = os.path.join(CKPTS, f"{tag}_4096.ckpt") if tag == "C12_SCOV_CSRG_N4096_S978" else ""
        c12.grow_c12_mat(4096, cfg, seed, s32, stop_n=2048, ckpt_out=ck1)
        mat, tr, _, gt, dl, _ = c12.grow_c12_mat(4096, cfg, seed, s32, stop_n=4096, ckpt_in=ck1, ckpt_out=ck_keep)
        if os.path.exists(ck1):
            os.remove(ck1)
    elif N == 8192:
        # Chunked 2048 -> 4096 -> 6144 -> 8192 (reuses S978 4096 ckpt if present!)
        ck4 = os.path.join(CKPTS, "C12_SCOV_CSRG_N4096_S978_4096.ckpt")
        ck6 = os.path.join(CKPTS, f"{tag}_6144.ckpt")
        if os.path.isfile(ck4):
            print(f"  Resuming bit-exactly from {ck4} -> 6144 -> 8192", flush=True)
            c12.grow_c12_mat(8192, cfg, seed, s32, stop_n=6144, ckpt_in=ck4, ckpt_out=ck6)
        else:
            ck2 = os.path.join(CKPTS, f"{tag}_2048.ckpt")
            ck4b = os.path.join(CKPTS, f"{tag}_4096.ckpt")
            c12.grow_c12_mat(8192, cfg, seed, s32, stop_n=2048, ckpt_out=ck2)
            c12.grow_c12_mat(8192, cfg, seed, s32, stop_n=4096, ckpt_in=ck2, ckpt_out=ck4b)
            c12.grow_c12_mat(8192, cfg, seed, s32, stop_n=6144, ckpt_in=ck4b, ckpt_out=ck6)
            for p in (ck2, ck4b):
                if os.path.exists(p):
                    os.remove(p)
        mat, tr, _, gt, dl, _ = c12.grow_c12_mat(8192, cfg, seed, s32, stop_n=8192, ckpt_in=ck6)
        if os.path.exists(ck6):
            os.remove(ck6)
    else:
        raise ValueError(N)

    grow_s = round(time.time() - t0, 1)
    # Save compressed matrix for reuse & audit
    zpath = os.path.join(MATS, f"{tag}.zlib")
    with open(zpath, "wb") as f:
        f.write(zlib.compress(mat, level=6))

    # Trace milestones at powers of two
    ns_all = [n for n in (64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    trace_milestones = {
        str(n): {
            "d_loc": round(dl[n - 1], 4),
            "gate": round(gt[n - 1], 4),
            "lam_lf": round(tr[n - 1], 4),
        }
        for n in ns_all
    }
    extra = {
        "grow_s": grow_s,
        "is_uv": is_uv,
        "uv_seed_meta": uv_meta,
        "gate_mean_32_N": round(sum(gt[32:]) / (N - 32), 4),
        "gate_end": round(gt[-1], 4),
        "dloc_end": round(dl[-1], 4),
        "lam_lf_end": round(tr[-1], 4),
        "trace_milestones": trace_milestones,
        "scov_params": scov_kw,
    }
    res = evaluate_large_mat(tag, mat, N, seed, extra)
    with open(os.path.join(PARTS, f"{tag}.json"), "w") as f:
        json.dump(res, f, indent=2, sort_keys=True)
        f.write("\n")


def merge_all(scov_kw: dict):
    trajs_4d = {}
    trajs_uv = {}
    traj_8192 = None
    max_pur4 = 0.0
    for tag in TRAJ_SPECS:
        p = os.path.join(PARTS, f"{tag}.json")
        assert os.path.isfile(p), f"Missing part {p}"
        obj = json.load(open(p))
        max_pur4 = max(max_pur4, float(obj["max_sj4_purity"]))
        if tag.startswith("C12_SCOV_CSRG_N4096_"):
            trajs_4d[tag] = obj
        elif tag.startswith("C12_UV_COV44_SCOV_N4096_"):
            trajs_uv[tag] = obj
        elif tag == "C12_SCOV_CSRG_N8192_S978":
            traj_8192 = obj

    def summarize_group(grp: dict, N: int) -> dict:
        vals = list(grp.values())
        k = len(vals)
        return {
            "n_reps": k,
            "mean_d_N": round(sum(v["checkpoints"][str(N)]["d_MM"] for v in vals) / k, 4),
            "mean_d_BG": round(sum(v[f"d_BG_{min(N,4096)}"] for v in vals) / k, 4),
            "mean_gate_32_N": round(sum(v["gate_mean_32_N"] for v in vals) / k, 4),
            "mean_gate_end": round(sum(v["gate_end"] for v in vals) / k, 4),
            "mean_dloc_end": round(sum(v["dloc_end"] for v in vals) / k, 4),
            "mean_R_bulk_adaptive": round(sum(v["mirror9"][str(N)]["c10_adaptive_eps"]["adaptive_eps"]["mean_R_bulk"] for v in vals) / k, 4),
            "mean_H_LC_adaptive": round(sum(v["mirror9"][str(N)]["c10_adaptive_eps"]["adaptive_eps"]["huygens_ratio"] for v in vals) / k, 4),
            "G9_adaptive_pass": sum(1 for v in vals if v["mirror9"][str(N)]["c10_adaptive_eps"]["classification"]["gate9_pass"]),
            "G12_pass": sum(1 for v in vals if v["mirror12_m05"][str(N)]["classification"]["gate12_pass"]),
            "G10_subdiam_pass": sum(1 for v in vals if v["interior_subdiamonds"]["G10_subdiam"]),
            "G11_subdiam_pass": sum(1 for v in vals if v["interior_subdiamonds"]["G11_subdiam"]),
            "max_m14_green_stokes_err": float(max(v["mirror14_conservation"]["max_green_stokes_err"] for v in vals)),
        }

    payload = {
        "track": "C-12D",
        "title": "Multi-Rep N=4096 SCOV_LOC_G35 Drift Cure, Multi-Seed N=4096 (128x) Cov(4,4) UV-to-IR Thaw & First N=8192 (256x) SCOV Scaling",
        "scov_params": scov_kw,
        "max_sj4_purity": max_pur4,
        "summary_d1_4d_3rep_n4096": summarize_group(trajs_4d, 4096),
        "summary_d2_uv_3rep_n4096": summarize_group(trajs_uv, 4096),
        "block_d1_4d_n4096": trajs_4d,
        "block_d2_uv_cov44_n4096": trajs_uv,
        "block_d3_scov_n8192": traj_8192,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[MERGED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", type=str, default="")
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--lo-frac", type=float, default=0.25)
    ap.add_argument("--hi-frac", type=float, default=1.00)
    ap.add_argument("--lo-cap", type=int, default=128)
    ap.add_argument("--hi-cap", type=int, default=384)
    args = ap.parse_args()
    scov_kw = dict(
        scov_lo_frac=args.lo_frac, scov_hi_frac=args.hi_frac,
        scov_lo_cap=args.lo_cap, scov_hi_cap=args.hi_cap,
    )
    if args.run:
        run_one(args.run, scov_kw)
    if args.merge:
        merge_all(scov_kw)


if __name__ == "__main__":
    main()
