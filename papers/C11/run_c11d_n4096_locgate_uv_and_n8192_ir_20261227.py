#!/usr/bin/env python3
"""Track C-11D: Multi-Rep N=4096 Local-Diamond Gated Scaling, First-Ever N=4096 Cov(4,4) UV-to-IR
Thaw (128x volume), and N=8192 Interior Open Alexandrov Sub-Diamond QFT Audit.

Trajectories (4 x N = 4096, chunked with bit-exact checkpoints at 2048 -> 4096):
  1) C11_LOC_G35_CSRG_N4096_S978 : 4D seed, matched Paper-10/11 seed 978001
  2) C11_LOC_G35_CSRG_N4096_R1   : 4D seed, matched Paper-11 G35 seed 1043001
  3) C11_LOC_G35_CSRG_N4096_R2   : 4D seed, matched Paper-11 G35 seed 1044001
  4) C11_UV_COV44_LOC_G35_N4096  : Genuine Paper-1 Cov(4,4)+BD2+Stelle 2D UV seed -> N=4096 (128x!)

Plus saved N=8192 interior open Alexandrov sub-diamond Mirrors #10/#11 & Mirror #9/#12 summary
for REF_MINK4D_N8192 and C9_DU_RELLF_CSRG_N8192.

Usage: --run TAG | --n8192 | --merge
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

C11_DIR = os.path.dirname(os.path.abspath(__file__))
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
sys.path.insert(0, C11_DIR)

import c11_common_20261227 as c11  # noqa: E402

PARTS = os.path.join(C11_DIR, "_c11d_parts")
MATS = os.path.join(C11_DIR, "_c11_mats")
OUT_JSON = os.path.join(C11_DIR, "c11d_n4096_locgate_uv_and_n8192_ir_20261227.json")

_BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
LOC_CSRG = {
    **_BH28,
    "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0,
    "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74,
    "gate_mode": 2, "gate_d0": 3.5, "gate_w": 0.3, "gate_alpha": 0.05,
}

TRAJS = {
    "C11_LOC_G35_CSRG_N4096_S978": (LOC_CSRG, 978001, False, 0),
    "C11_LOC_G35_CSRG_N4096_R1":   (LOC_CSRG, 1043001, False, 0),
    "C11_LOC_G35_CSRG_N4096_R2":   (LOC_CSRG, 1044001, False, 0),
    "C11_UV_COV44_LOC_G35_N4096":  (LOC_CSRG, 1160001, True, 1160555),
}


def eval_both_m9(N: int, mat: bytes, seed: int) -> dict:
    m9_c9 = c11.eval_mirror9_ensemble_c9(N, [mat], seed)
    m9_c10 = c11.eval_mirror9_c10_ensemble(N, [mat], seed)
    return {"c9_fixed_floor": m9_c9, "c10_adaptive_eps": m9_c10}


def evaluate_large_mat(name: str, mat: bytes, N: int, seed: int, extra: dict) -> dict:
    t0 = time.time()
    pre = lambda n: mat if n == N else c11.prefix_mat(mat, N, n)  # noqa: E731
    ns = [n for n in (32, 64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    xr = {}
    for i, n in enumerate(ns):
        x = c11.xray_c9(n, pre(n), seed + 1 + i)
        xr[str(n)] = {k: round(x[k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
    alpha = round(math.log(max(1.0, xr[str(N)]["h"]) / max(1.0, xr["32"]["h"])) / math.log(N / 32.0), 4)

    nb = min(N, 4096)
    a_bg = (ctypes.c_uint8 * (nb * nb)).from_buffer_copy(pre(nb))
    g = (ctypes.c_double * 12)()
    c11.LIB11.eval_geodesic_vol_tau_c5(nb, a_bg, g)

    m9 = {str(n): eval_both_m9(n, pre(n), seed + 5000 + 2000 * k)
          for k, n in enumerate([n for n in ns if n >= 512])}
    m12 = {}
    for n in [n for n in ns if n >= 1024]:
        ens12 = c11.eval_mirror12_ensemble(n, [pre(n)], seed + 9000 + n)
        m12[str(n)] = ens12

    # Tail-slab [N-256, N)
    ir_tail = c11.slice_mat(mat, N, N - 256, N)
    d_tail = c11.xray_c9(256, ir_tail, seed + 12000)["d_MM"]
    m10_t, p10t = c11.eval_mirror10_ensemble_c9(256, [ir_tail], seed + 13000)
    m11_t, p11t = c11.eval_mirror11_ensemble_c9(256, [ir_tail], seed + 15000)

    # Coordinate-free late-epoch interior open Alexandrov sub-diamonds I(x, y)
    xmin = 1024 if N == 4096 else 2048
    max_d = 4 if N == 4096 else 6
    sub_r, ps = c11.eval_subdiamond_qft_c11(
        N, mat, seed + 17000, x_min=xmin, M_min=200, M_max=310, M_target=256, max_ov=0.25, max_diams=max_d,
    )
    if sub_r["n_subdiamonds"] == 0:
        sub_r, ps = c11.eval_subdiamond_qft_c11(
            N, mat, seed + 17500, x_min=max(32, xmin // 2), M_min=160, M_max=310, M_target=256, max_ov=0.35, max_diams=max_d,
        )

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
        f"tail_slab_{N-256}_{N}": {
            "d_MM": round(d_tail, 4),
            "mirror10": m10_t, "mirror11": m11_t,
            "G10_tail": bool(m10_t["classification"]["gate10_pass"]),
            "G11_tail": bool(m11_t["classification"]["gate11_pass"]),
        },
        "interior_subdiamond": sub_r,
        "max_sj4_purity": max(p10t, p11t, ps),
    }
    print(
        f"  [EVAL] {name:28s} (N={N}) | d={xr['32']['d_MM']:.2f}->{xr['512']['d_MM']:.2f}->{xr[str(N)]['d_MM']:.2f} "
        f"dBG={out[f'd_BG_{nb}']:.2f} | G9(c10)={m9[str(N)]['c10_adaptive_eps']['classification']['gate9_pass']} "
        f"R={m9[str(N)]['c10_adaptive_eps']['adaptive_eps']['mean_R_bulk']:+.3f} | "
        f"G12={m12[str(N)]['classification']['gate12_pass']}(k2={m12[str(N)]['stats']['kappa2']:.3f}) | "
        f"tail10/11={int(out[f'tail_slab_{N-256}_{N}']['G10_tail'])}/{int(out[f'tail_slab_{N-256}_{N}']['G11_tail'])} "
        f"sub10/11={int(sub_r['G10_subdiam'])}/{int(sub_r['G11_subdiam'])}(n={sub_r['n_subdiamonds']},min={sub_r.get('min_elem_index', -1)})",
        flush=True,
    )
    return out


def run_traj(tag: str):
    os.makedirs(PARTS, exist_ok=True)
    os.makedirs(MATS, exist_ok=True)
    cfg, seed, is_uv, uv_seed = TRAJS[tag]
    N = 4096
    extra = {"cfg": cfg, "is_uv_cov44_seed": is_uv}
    s32 = None
    if is_uv:
        uvs, uv_sum = c11.draw_cov44_uv_seeds(1, 32, uv_seed)
        s32 = uvs[0]
        # Certify dim <= 2? Note draw_cov44_uv_seeds certifies golumbic dim >= 3 (non-2D poset order dim) while d_MM ~ 2.0!
        extra["uv_seed_summary"] = uv_sum
        print(f"  [{tag}] UV Cov(4,4) seed drawn: d_MM={uv_sum['mean_d_MM']}, dim>=3={uv_sum['golumbic_dim_ge_3']}", flush=True)

    ckpt_2048 = os.path.join(PARTS, f"{tag}_2048.ckpt")
    t0 = time.time()
    print(f"  [{tag}] Growing 32 -> 2048 (seed={seed})...", flush=True)
    c11.grow_c11_mat(N, cfg, seed, s32, stop_n=2048, ckpt_out=ckpt_2048)
    t1 = time.time()
    print(f"  [{tag}] Reached 2048 in {t1 - t0:.1f}s; resuming 2048 -> 4096...", flush=True)
    mat, tr, beta4, gt, dl, _ = c11.grow_c11_mat(N, cfg, seed, s32, stop_n=N, ckpt_in=ckpt_2048)
    t2 = time.time()
    print(f"  [{tag}] Reached 4096 in {t2 - t0:.1f}s total (seg2={t2 - t1:.1f}s)!", flush=True)
    if os.path.exists(ckpt_2048):
        os.remove(ckpt_2048)

    # Save compressed matrix
    zpath = os.path.join(MATS, f"{tag}.zlib")
    with open(zpath, "wb") as f:
        f.write(zlib.compress(mat, level=6))

    extra["grow_s"] = round(t2 - t0, 1)
    extra["mat_zlib_file"] = os.path.basename(zpath)
    extra["gate_profile"] = {str(n): round(gt[n - 1], 4) for n in (64, 128, 256, 512, 1024, 2048, 4096)}
    extra["dloc_profile"] = {str(n): round(dl[n - 1], 4) for n in (64, 128, 256, 512, 1024, 2048, 4096)}
    extra["trace_profile"] = {str(n): round(tr[n - 1], 4) for n in (64, 128, 256, 512, 1024, 2048, 4096)}
    extra["gate_mean_32_4096"] = round(sum(gt[32:4096]) / (4096 - 32), 4)
    extra["gate_mean_512_4096"] = round(sum(gt[512:4096]) / (4096 - 512), 4)
    extra["gate_mean_1024_4096"] = round(sum(gt[1024:4096]) / (4096 - 1024), 4)
    extra["beta_stats"] = [round(x, 5) for x in beta4]

    res = evaluate_large_mat(tag, mat, N, seed, extra)
    with open(os.path.join(PARTS, f"part_{tag}.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, sort_keys=True)


def run_n8192_audit():
    os.makedirs(PARTS, exist_ok=True)
    targets = [
        ("REF_MINK4D_N8192", "REF_MINK4D_A2_N8192.zlib", 8192, 1005001),
        ("C9_DU_RELLF_CSRG_N8192", "C9_DU_RELLF_CSRG_N8192_N8192.zlib", 8192, 978001),
    ]
    out = {}
    for name, fname, N, seed in targets:
        path = os.path.join(C10_DIR, "_c10_mats", fname)
        with open(path, "rb") as f:
            mat = zlib.decompress(f.read())
        out[name] = evaluate_large_mat(name, mat, N, seed, {"source_file": fname, "reused_from_paper11": True})
    with open(os.path.join(PARTS, "part_N8192_audit.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)


def merge_all():
    t_map = {}
    max_pur4 = 0.0
    for tag in TRAJS:
        p = os.path.join(PARTS, f"part_{tag}.json")
        assert os.path.exists(p), f"Missing part: {p}"
        with open(p, encoding="utf-8") as f:
            d = json.load(f)
        t_map[tag] = d
        max_pur4 = max(max_pur4, d["max_sj4_purity"])
    p8 = os.path.join(PARTS, "part_N8192_audit.json")
    assert os.path.exists(p8), f"Missing N8192 audit: {p8}"
    with open(p8, encoding="utf-8") as f:
        n8 = json.load(f)
    for d in n8.values():
        max_pur4 = max(max_pur4, d["max_sj4_purity"])

    # Aggregate 3-rep 4D LOC_G35 summary
    reps_4d = [t_map[k] for k in ("C11_LOC_G35_CSRG_N4096_S978", "C11_LOC_G35_CSRG_N4096_R1", "C11_LOC_G35_CSRG_N4096_R2")]
    summary_4d = {
        "n_reps": 3,
        "mean_d_4096": round(sum(r["checkpoints"]["4096"]["d_MM"] for r in reps_4d) / 3.0, 4),
        "mean_d_BG_4096": round(sum(r["d_BG_4096"] for r in reps_4d) / 3.0, 4),
        "mean_gate_32_4096": round(sum(r["gate_mean_32_4096"] for r in reps_4d) / 3.0, 4),
        "mean_gate_end_4096": round(sum(r["gate_profile"]["4096"] for r in reps_4d) / 3.0, 4),
        "mean_R_bulk_adaptive": round(sum(r["mirror9"]["4096"]["c10_adaptive_eps"]["adaptive_eps"]["mean_R_bulk"] for r in reps_4d) / 3.0, 4),
        "G9_adaptive_pass": sum(1 for r in reps_4d if r["mirror9"]["4096"]["c10_adaptive_eps"]["classification"]["gate9_pass"]),
        "G12_pass": sum(1 for r in reps_4d if r["mirror12_m05"]["4096"]["classification"]["gate12_pass"]),
        "G10_subdiam_pass": sum(1 for r in reps_4d if r["interior_subdiamond"]["G10_subdiam"]),
        "G11_subdiam_pass": sum(1 for r in reps_4d if r["interior_subdiamond"]["G11_subdiam"]),
    }

    payload = {
        "track": "C-11D",
        "title": "Multi-Rep N=4096 Local-Diamond Gated Scaling, First-Ever N=4096 Cov(4,4) UV-to-IR Thaw & N=8192 Sub-Diamond Audit",
        "trajectories_n4096": t_map,
        "summary_4d_3rep_n4096": summary_4d,
        "saved_n8192_subdiamond_audit": n8,
        "max_sj4_purity": max_pur4,
    }
    raw = json.dumps(payload, indent=2, sort_keys=True).encode("utf-8")
    with open(OUT_JSON, "wb") as f:
        f.write(raw)
    sha = hashlib.sha256(raw).hexdigest()
    print(f"\n[C-11D COMPLETE] {OUT_JSON} ({len(raw)} B, sha256={sha[:16]}...)", flush=True)
    print(f"  4D 3-rep N=4096 summary: {summary_4d}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", choices=list(TRAJS.keys()))
    ap.add_argument("--n8192", action="store_true")
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.run:
        run_traj(args.run)
    if args.n8192:
        run_n8192_audit()
    if args.merge:
        merge_all()


if __name__ == "__main__":
    main()
