#!/usr/bin/env python3
"""Track C-13D (Cosmogenesis Paper 14 / Phase 13):
Multi-Rep N=4096 (128x) MSHYB_G35 Scaling (4D & Multi-Seed Cov(4,4) UV),
Obstruction #13 Cure at N=8192 (256x, S978 4D), and FIRST-EVER N=8192 (256x)
Cov(4,4) 2D UV-to-IR Thaw (U2) with Full 15-Mirror Audit & 5-Octave Scaling Law.

Trajectories (exact matched seeds vs C-12D; chunked bit-exact checkpoints; compressed mats in _c13_mats/):
  Block D1 (Matched-seed 4D N=4096 vs C-12D):
    1) C13_MSHYB_CSRG_N4096_S978  : 4D seed, seed 978001 (saves 4096 ckpt -> N=8192!)
    2) C13_MSHYB_CSRG_N4096_R1    : 4D seed, seed 1043001
    3) C13_MSHYB_CSRG_N4096_R2    : 4D seed, seed 1044001
  Block D2 (Multi-seed N=4096 128x Cov(4,4) UV-to-IR Thaw):
    4) C13_UV_COV44_MSHYB_N4096_U1: Paper-12/13 matched Cov(4,4) UV seed (1160555 / 1160001)
    5) C13_UV_COV44_MSHYB_N4096_U2: Paper-13 matched Cov(4,4) UV seed (1360555 / 1360001, saves 4096 ckpt -> N=8192!)
    6) C13_UV_COV44_MSHYB_N4096_U3: Paper-13 matched Cov(4,4) UV seed (1361555 / 1361001)
  Block D3 (First-Ever Dual N=8192 256x Uncapped MSHYB_G35 Scaling — 4D Cure + FIRST N=8192 UV Thaw!):
    7) C13_MSHYB_CSRG_N8192_S978  : Bit-exact continuation of S978 4096 -> 8192 (Obstruction #13 cure!)
    8) C13_UV_COV44_MSHYB_N8192_U2: FIRST-EVER N=8192 (256x volume) Cov(4,4) 2D UV-to-IR Thaw (U2 4096 -> 8192!)

Usage: --run TAG | --merge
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

C13_DIR = os.path.dirname(os.path.abspath(__file__))
if C13_DIR not in sys.path:
    sys.path.insert(0, C13_DIR)

import c13_common_20261227 as c13  # noqa: E402

PARTS = os.path.join(C13_DIR, "_c13d_parts")
MATS = os.path.join(C13_DIR, "_c13_mats")
CKPTS = os.path.join(C13_DIR, "_c13d_ckpts")
OUT_JSON = os.path.join(C13_DIR, "c13d_n8192_uncapped_and_uv_thaw_20261227.json")

TRAJ_SPECS = {
    "C13_MSHYB_CSRG_N4096_S978":   (4096, 978001,  False, 0),
    "C13_MSHYB_CSRG_N4096_R1":     (4096, 1043001, False, 0),
    "C13_MSHYB_CSRG_N4096_R2":     (4096, 1044001, False, 0),
    "C13_UV_COV44_MSHYB_N4096_U1": (4096, 1160001, True,  1160555),
    "C13_UV_COV44_MSHYB_N4096_U2": (4096, 1360001, True,  1360555),
    "C13_UV_COV44_MSHYB_N4096_U3": (4096, 1361001, True,  1361555),
    "C13_MSHYB_CSRG_N8192_S978":   (8192, 978001,  False, 0),
    "C13_UV_COV44_MSHYB_N8192_U2": (8192, 1360001, True,  1360555),
}

CKPT_SOURCES = {
    "C13_MSHYB_CSRG_N8192_S978":   "C13_MSHYB_CSRG_N4096_S978_4096.ckpt",
    "C13_UV_COV44_MSHYB_N8192_U2": "C13_UV_COV44_MSHYB_N4096_U2_4096.ckpt",
}


def eval_both_m9(N: int, mat: bytes, seed: int) -> dict:
    m9_c9 = c13.eval_mirror9_ensemble_c9(N, [mat], seed)
    m9_c10 = c13.eval_mirror9_c10_ensemble(N, [mat], seed)
    return {"c9_fixed_floor": m9_c9, "c10_adaptive_eps": m9_c10}


def evaluate_large_mat(name: str, mat: bytes, N: int, seed: int, extra: dict) -> dict:
    t0 = time.time()
    pre = lambda n: mat if n == N else c13.prefix_mat(mat, N, n)  # noqa: E731
    ns = [n for n in (32, 64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    xr = {}
    for i, n in enumerate(ns):
        x = c13.xray_c9(n, pre(n), seed + 1 + i)
        xr[str(n)] = {k: round(x[k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
    alpha = round(math.log(max(1.0, xr[str(N)]["h"]) / max(1.0, xr["32"]["h"])) / math.log(N / 32.0), 4)

    # Compute d_BG across octaves (512, 1024, 2048, 4096) for finite-size scaling table
    dbg_octaves = {}
    for n_bg in [n for n in (512, 1024, 2048, 4096) if n <= N]:
        a_bg = (ctypes.c_uint8 * (n_bg * n_bg)).from_buffer_copy(pre(n_bg))
        g = (ctypes.c_double * 12)()
        c13.LIB13.eval_geodesic_vol_tau_c5(n_bg, a_bg, g)
        dbg_octaves[str(n_bg)] = {"d_BG": round(float(g[2]), 4), "R2_BG": round(float(g[3]), 4)}
    nb = min(N, 4096)

    # Evaluate Mirror #9 and Mirror #12 across 5 octaves (512..N) for N=8192, or 1024..4096 for N=4096
    m9_ns = [n for n in ns if n >= (512 if N == 8192 else 1024)]
    m9 = {str(n): eval_both_m9(n, pre(n), seed + 5000 + 2000 * k) for k, n in enumerate(m9_ns)}
    m12 = {str(n): c13.eval_mirror12_ensemble(n, [pre(n)], seed + 9000 + n) for n in m9_ns}

    # Tail-slab [N-256, N)
    ir_tail = c13.slice_mat(mat, N, N - 256, N)
    d_tail = c13.xray_c9(256, ir_tail, seed + 12000)["d_MM"]
    m10_t, p10t = c13.eval_mirror10_ensemble_c9(256, [ir_tail], seed + 13000)
    m11_t, p11t = c13.eval_mirror11_ensemble_c9(256, [ir_tail], seed + 15000)

    # Coordinate-free late-epoch interior open Alexandrov sub-diamonds I(x, y) strictly disjoint from UV seed
    xmin = 1024 if N == 4096 else 2048
    max_d = 4 if N == 4096 else 6
    sub_r, ps = c13.eval_subdiamond_qft_c11(
        N, mat, seed + 17000, x_min=xmin, M_min=200, M_max=310, M_target=256, max_ov=0.25, max_diams=max_d,
    )
    if sub_r["n_subdiamonds"] == 0:
        sub_r, ps = c13.eval_subdiamond_qft_c11(
            N, mat, seed + 17500, x_min=max(32, xmin // 2), M_min=160, M_max=310, M_target=256, max_ov=0.35, max_diams=max_d,
        )

    # Mirror #14 (Cauchy-cut symplectic flux conservation) and Mirror #15 (Peierls commutator + Celestial-Sphere shear)
    m14 = c13.eval_mirror14_single(N, mat, eps_in=0.0, eps_floor=0.004, n_cuts=8 if N == 4096 else 6)
    m15 = c13.eval_mirror15_single(N, mat, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)

    max_pur4 = max(p10t, p11t, ps)
    out = {
        "name": name, "N": N, "seed": seed, "mat_sha256": hashlib.sha256(mat).hexdigest(),
        **extra,
        "eval_s": round(time.time() - t0, 1),
        "checkpoints": xr,
        f"alpha_h_32_{N}": alpha,
        f"d_BG_{nb}": dbg_octaves[str(nb)]["d_BG"],
        f"R2_BG_{nb}": dbg_octaves[str(nb)]["R2_BG"],
        "d_BG_octaves": dbg_octaves,
        "mirror9": m9,
        "mirror12_m05": m12,
        "mirror14_conservation": m14,
        "mirror15_peierls_sky": m15,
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
        f"  [DONE] {name:28s} N={N} | d={xr['32']['d_MM']:.2f}->{xr[str(N)]['d_MM']:.2f} dBG={dbg_octaves[str(nb)]['d_BG']:.2f} | "
        f"g_end={extra.get('gate_end', 0):.3f} dloc_end={extra.get('dloc_end', 0):.2f} | "
        f"R10={m9f['adaptive_eps']['mean_R_bulk']:+.3f} H10={m9f['adaptive_eps']['huygens_ratio']:.2f} G9={m9f['classification']['gate9_pass']} | "
        f"k2={m12f['stats']['kappa2']:.3f} G12={m12f['classification']['gate12_pass']} | "
        f"Sub={sub_r['G10_subdiam']}/{sub_r['G11_subdiam']}(n={sub_r['n_subdiamonds']}) | "
        f"M14={m14['max_green_stokes_err']:.2e} M15_jP={m15['j_peierls_err_max']:.2e} SkyS3={m15['sky_S3']:.3f}",
        flush=True,
    )
    return out


def find_latest_ckpt(tag: str, target_n: int) -> tuple[int, str]:
    best_k, best_p = 0, ""
    if os.path.isdir(CKPTS):
        for fn in os.listdir(CKPTS):
            if fn.startswith(tag + "_") and fn.endswith(".ckpt"):
                try:
                    k = int(fn[len(tag) + 1 : -5])
                except ValueError:
                    continue
                if best_k < k < target_n:
                    best_k = k
                    best_p = os.path.join(CKPTS, fn)
    if best_k == 0 and tag in CKPT_SOURCES:
        src_p = os.path.join(CKPTS, CKPT_SOURCES[tag])
        if os.path.isfile(src_p) and 4096 < target_n:
            return 4096, src_p
    return best_k, best_p


def run_one(tag: str, stop_n_override: int | None = None):
    os.makedirs(PARTS, exist_ok=True)
    os.makedirs(MATS, exist_ok=True)
    os.makedirs(CKPTS, exist_ok=True)
    N, seed, is_uv, uv_sb = TRAJ_SPECS[tag]
    target_n = N if stop_n_override is None else int(stop_n_override)
    assert 32 < target_n <= N, f"Invalid stop_n {target_n} for N={N}"

    cfg = c13.with_mshyb_gate(
        c13.CFG_CSRG41, gate_mode=5, d0=3.5, w=0.3, alpha=0.05,
        scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=0, scov_hi_cap=0,
        mshyb_v0=128.0, mshyb_vw=128.0,
    )

    s32 = None
    uv_meta = None
    if is_uv:
        uvs, uv_meta = c13.draw_cov44_uv_seeds(1, 32, uv_sb)
        s32 = uvs[0]

    prev_k, ck_in = find_latest_ckpt(tag, target_n)
    t0 = time.time()
    print(f"=== Growing {tag} (N={N}, resume={prev_k} -> {target_n}, seed={seed}, is_uv={is_uv}) ===", flush=True)

    if target_n < N:
        ck_out = os.path.join(CKPTS, f"{tag}_{target_n}.ckpt")
        c13.grow_c13_mat(N, cfg, seed, s32, stop_n=target_n, ckpt_in=ck_in, ckpt_out=ck_out)
        print(f"  [SAVED CKPT] {ck_out} ({os.path.getsize(ck_out):,} B) in {time.time()-t0:.1f}s", flush=True)
        return

    # Final chunk up to N: optionally save 4096 ckpt for N=8192 continuations
    keep_4k = (N == 4096) and (tag in ("C13_MSHYB_CSRG_N4096_S978", "C13_UV_COV44_MSHYB_N4096_U2"))
    ck_keep = os.path.join(CKPTS, f"{tag}_4096.ckpt") if keep_4k else ""
    mat, tr, _, gt, dl, _ = c13.grow_c13_mat(N, cfg, seed, s32, stop_n=N, ckpt_in=ck_in, ckpt_out=ck_keep)

    grow_s = round(time.time() - t0, 1)
    zpath = os.path.join(MATS, f"{tag}.zlib")
    with open(zpath, "wb") as f:
        f.write(zlib.compress(mat, level=6))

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
        "resumed_from_n": prev_k,
        "is_uv": is_uv,
        "uv_seed_meta": uv_meta,
        "gate_mean_32_N": round(sum(gt[32:]) / (N - 32), 4),
        "gate_end": round(gt[-1], 4),
        "dloc_end": round(dl[-1], 4),
        "lam_lf_end": round(tr[-1], 4),
        "trace_milestones": trace_milestones,
        "zlib_path": zpath,
    }
    res = evaluate_large_mat(tag, mat, N, seed, extra)
    part_path = os.path.join(PARTS, f"{tag}.json")
    with open(part_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"  [SAVED PART] {part_path} ({os.path.getsize(part_path):,} B, grow_last={grow_s}s)", flush=True)


def summarize_block(entries: dict, N: int) -> dict:
    vals = list(entries.values())
    nr = len(vals)
    return {
        "n_reps": nr,
        "mean_d_N": round(sum(v["checkpoints"][str(N)]["d_MM"] for v in vals) / nr, 4),
        "mean_d_BG": round(sum(v[f"d_BG_{min(N, 4096)}"] for v in vals) / nr, 4),
        "mean_gate_32_N": round(sum(v["gate_mean_32_N"] for v in vals) / nr, 4),
        "mean_gate_end": round(sum(v["gate_end"] for v in vals) / nr, 4),
        "mean_dloc_end": round(sum(v["dloc_end"] for v in vals) / nr, 4),
        "mean_R_bulk_adaptive": round(sum(v["mirror9"][str(N)]["c10_adaptive_eps"]["adaptive_eps"]["mean_R_bulk"] for v in vals) / nr, 4),
        "mean_H_LC_adaptive": round(sum(v["mirror9"][str(N)]["c10_adaptive_eps"]["adaptive_eps"]["huygens_ratio"] for v in vals) / nr, 4),
        "G9_adaptive_pass": sum(1 for v in vals if v["mirror9"][str(N)]["c10_adaptive_eps"]["classification"]["gate9_pass"]),
        "G12_pass": sum(1 for v in vals if v["mirror12_m05"][str(N)]["classification"]["gate12_pass"]),
        "G10_subdiam_pass": sum(1 for v in vals if v["interior_subdiamonds"]["G10_subdiam"]),
        "G11_subdiam_pass": sum(1 for v in vals if v["interior_subdiamonds"]["G11_subdiam"]),
        "max_m14_green_stokes_err": max(v["mirror14_conservation"]["max_green_stokes_err"] for v in vals),
        "max_m15_j_peierls_err": max(v["mirror15_peierls_sky"]["j_peierls_err_max"] for v in vals),
        "max_m15_bd_peierls_err": max(v["mirror15_peierls_sky"]["bd_peierls_err"] for v in vals),
        "mean_sky_S3": round(sum(v["mirror15_peierls_sky"]["sky_S3"] for v in vals) / nr, 4),
    }


def merge_all():
    b_d1 = {t: json.load(open(os.path.join(PARTS, f"{t}.json"))) for t in (
        "C13_MSHYB_CSRG_N4096_S978", "C13_MSHYB_CSRG_N4096_R1", "C13_MSHYB_CSRG_N4096_R2"
    )}
    b_d2 = {t: json.load(open(os.path.join(PARTS, f"{t}.json"))) for t in (
        "C13_UV_COV44_MSHYB_N4096_U1", "C13_UV_COV44_MSHYB_N4096_U2", "C13_UV_COV44_MSHYB_N4096_U3"
    )}
    b_d3 = {t: json.load(open(os.path.join(PARTS, f"{t}.json"))) for t in (
        "C13_MSHYB_CSRG_N8192_S978", "C13_UV_COV44_MSHYB_N8192_U2"
    )}
    all_v = list(b_d1.values()) + list(b_d2.values()) + list(b_d3.values())
    payload = {
        "track": "C-13D",
        "title": "Uncapped MSHYB_G35 N=4096 Multi-Rep 4D/UV Scaling, N=8192 Obstruction #13 Cure (S978), and First-Ever N=8192 Cov(4,4) 2D UV-to-IR Thaw (U2)",
        "mshyb_params": {
            "gate_mode": 5, "d0": 3.5, "w": 0.3, "alpha": 0.05,
            "scov_lo_frac": 0.25, "scov_hi_frac": 1.00,
            "scov_lo_cap": 0, "scov_hi_cap": 0,
            "mshyb_v0": 128.0, "mshyb_vw": 128.0,
        },
        "block_d1_4d_n4096": b_d1,
        "summary_d1_4d_3rep_n4096": summarize_block(b_d1, 4096),
        "block_d2_uv_cov44_n4096": b_d2,
        "summary_d2_uv_3rep_n4096": summarize_block(b_d2, 4096),
        "block_d3_mshyb_n8192": b_d3,
        "summary_d3_n8192": summarize_block(b_d3, 8192),
        "max_sj4_purity": max(v["max_sj4_purity"] for v in all_v),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"[MERGED C-13D] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", choices=list(TRAJ_SPECS.keys()))
    ap.add_argument("--stop-n", type=int, default=None)
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.run:
        run_one(args.run, stop_n_override=args.stop_n)
    if args.merge:
        merge_all()


if __name__ == "__main__":
    main()
