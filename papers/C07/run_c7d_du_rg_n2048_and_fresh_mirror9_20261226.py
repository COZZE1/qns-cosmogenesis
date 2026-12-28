#!/usr/bin/env python3
"""Cosmogenesis Paper 8 (C-7 V1) — Track C-7D:
Block D1: World's First Mesoscale-Cured Doubly-Unscaffolded Pure-Order N=32 -> 2048 (64x Volume)
  Scaling & Mirror #9 Continuum Convergence across N in {256, 512, 1024, 2048} (4 ensembles:
  REF_MINK4D_N2048, P7_DU_FIXED_N2048 baseline, DU_MESORG_H033_N2048 self-consistent Callan-Symanzik
  RG, and DU_SCALESEP_H033_N2048 unified scale-separated doubly-unscaffolded!).
Block D2: Independent Disjoint Fresh-Seed Head-to-Head Mirror #8 + Mirror #9 Replication (N=512,
  6 replicates, completely disjoint seeds from Track C-7C) across 9 ensembles.
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import math
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C7_DIR = os.path.dirname(os.path.abspath(__file__))
if C7_DIR not in sys.path:
    sys.path.insert(0, C7_DIR)

from c7_common_20261226 import (
    LIB7, gen_mink, gen_kr3, prefix_mat, xray_c7, r2_decomp_c7,
    eval_3band_diamonds_c7, eval_imax_certified_c7, eval_mirror8_c7,
    eval_mirror9_ensemble, eval_mirror9_single, grow_c7_mat,
)


def _run_single_d1_rep(args):
    cfg, seed_base, r = args
    N = 2048
    t0 = time.time()
    s = seed_base + r * 131
    if cfg is None:
        rng_m = random.Random(s)
        m2k = gen_mink(4, N, rng_m)
        m32 = gen_mink(4, 32, rng_m)
        tr = [0.0] * N
    else:
        m2k, tr, _ = grow_c7_mat(N, cfg, s)
        m32 = prefix_mat(m2k, N, 32)

    h32 = xray_c7(32, m32, s + 1)["h"]
    d_c, r2b_c, tr_c, m9_c = {}, {}, {}, {}
    h2k = 0.0; r2bd_2k = 0.0
    for nsub in (64, 256, 512, 1024, 2048):
        if nsub == N:
            msub = m2k
        elif cfg is None:
            msub = gen_mink(4, nsub, random.Random(s + nsub * 17))
        else:
            msub = prefix_mat(m2k, N, nsub)
        xr = xray_c7(nsub, msub, s + nsub)
        d_c[nsub] = xr["d_MM"]
        if nsub == N:
            h2k = xr["h"]
        if nsub in (256, 512, 1024, 2048):
            tr_c[nsub] = tr[nsub - 1]
            r2t = r2_decomp_c7(nsub, msub, 0.08 if nsub >= 1024 else 0.14)
            eps_p = min(0.35, max(0.04, 0.55 / max(1.0, r2t["kbar"])))
            r2p = r2_decomp_c7(nsub, msub, eps_p)
            r2b_c[nsub] = r2p["bulk"]
            if nsub == N:
                r2bd_2k = r2p["boundary"]
            m9_c[nsub] = eval_mirror9_single(nsub, msub, 0.0, s + 900 + nsub)

    a2k = (ctypes.c_uint8 * (N * N)).from_buffer_copy(m2k)
    g12 = (ctypes.c_double * 12)()
    LIB7.eval_geodesic_vol_tau_c5(N, a2k, g12)
    b3 = eval_3band_diamonds_c7(N, m2k, s + 41)
    imax_1, pur_1 = eval_imax_certified_c7(N, [m2k], 80, 200, seed_base + 5000 + r * 53)
    return {
        "r": r, "rt": time.time() - t0, "h32": h32, "h2k": h2k,
        "d_c": d_c, "r2b_c": r2b_c, "r2bd_2k": r2bd_2k, "tr_c": tr_c, "m9_c": m9_c,
        "dbg_2k": float(g12[2]), "r2_bg": float(g12[3]), "ndiam_2k": float(g12[4]),
        "b3": b3, "imax_1": imax_1, "pur": pur_1,
    }


def _eval_d1_model(name: str, cfg: dict | None, reps: int, seed_base: int) -> tuple[dict, float]:
    t0 = time.time()
    rep_jobs = [(cfg, seed_base, r) for r in range(reps)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        outs = list(pool.map(_run_single_d1_rep, rep_jobs))
    avg = lambda xs: sum(xs) / len(xs)
    max_pur = max(o["pur"] for o in outs)
    alpha_2k = math.log(max(1.0, avg([o["h2k"] for o in outs])) / max(1.0, avg([o["h32"] for o in outs]))) / math.log(2048.0 / 32.0)

    m9_conv = {}
    for nsub in (256, 512, 1024, 2048):
        lst = [o["m9_c"][nsub] for o in outs]
        m9_conv[f"N{nsub}"] = {
            "mean_R_bulk": round(avg([x["mean_R_bulk"] for x in lst]), 4),
            "rms_R_bulk": round(avg([x["rms_R_bulk"] for x in lst]), 4),
            "huygens_ratio": round(avg([x["huygens_ratio"] for x in lst]), 4),
            "wf_decay_exp": round(avg([x["wf_decay_exp"] for x in lst]), 4),
            "acausal_leakage": float(max(x["acausal_leakage"] for x in lst)),
        }

    bmeans = {}
    for bk in ("small_20_44", "med_45_85", "macro_100_220"):
        vs = [o["b3"][bk]["mean_d"] for o in outs if o["b3"][bk]["mean_d"] is not None]
        bmeans[bk] = round(avg(vs), 4) if vs else None

    found = sum(o["imax_1"]["found"] for o in outs)
    dim3 = sum(o["imax_1"]["dim_ge_3"] for o in outs)
    ms = [o["imax_1"]["mean_M"] for o in outs if o["imax_1"]["found"] > 0]
    ds = [o["imax_1"]["mean_d"] for o in outs if o["imax_1"]["found"] > 0]
    sees = [o["imax_1"]["mean_SEE"] for o in outs if o["imax_1"]["found"] > 0 and o["imax_1"]["mean_SEE"] > 0]
    imax = {
        "found": found, "reps": reps, "dim_ge_3": dim3,
        "mean_M": round(avg(ms), 2) if ms else 0.0,
        "mean_d": round(avg(ds), 4) if ds else 0.0,
        "mean_SEE": round(avg(sees), 5) if sees else 0.0,
    }

    res = {
        "name": name, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "d_curve": {f"N{k}": round(avg([o["d_c"][k] for o in outs]), 4) for k in (64, 256, 512, 1024, 2048)},
        "alpha_32_2048": round(alpha_2k, 4),
        "R2_phys_b_curve": {f"N{k}": round(avg([o["r2b_c"][k] for o in outs]), 5) for k in (256, 512, 1024, 2048)},
        "R2_phys_bd_2048": round(avg([o["r2bd_2k"] for o in outs]), 5),
        "trace_curve": {f"N{k}": round(avg([o["tr_c"][k] for o in outs]), 4) for k in (256, 512, 1024, 2048)},
        "d_BG_2048": round(avg([o["dbg_2k"] for o in outs]), 4),
        "R2_BG_2048": round(avg([o["r2_bg"] for o in outs]), 4),
        "n_diam_2048": round(avg([o["ndiam_2k"] for o in outs]), 1),
        "band_d_means_2048": bmeans,
        "I_max_2048": imax,
        "mirror9_convergence": m9_conv,
        "max_sj_purity": max_pur,
    }
    print(
        f"  [D1 N=2048] {name:24s} | d={res['d_curve']['N64']:.2f}->{res['d_curve']['N512']:.2f}->{res['d_curve']['N1024']:.2f}->{res['d_curve']['N2048']:.2f} "
        f"| a={alpha_2k:.3f} R2b={res['R2_phys_b_curve']['N2048']:.4f} | dBG={res['d_BG_2048']:.3f} | "
        f"d20={bmeans['small_20_44']} Imed={bmeans['med_45_85']} Imax={imax['mean_d']:.2f}(M={imax['mean_M']:.0f},{imax['dim_ge_3']}/{reps}) | "
        f"tr={res['trace_curve']['N512']:.2f}->{res['trace_curve']['N2048']:.2f} | "
        f"M9_2k:<R>={m9_conv['N2048']['mean_R_bulk']:+.3f} H={m9_conv['N2048']['huygens_ratio']:.2f} ({res['runtime_s']:.1f}s)",
        flush=True,
    )
    return res, max_pur


def _worker_d2(args):
    name, kind, cfg, reps, seed_base = args
    N = 512
    mats_5, mats_2 = [], []
    d5_l = []
    for r in range(reps):
        s = seed_base + r * 113
        if kind == "mink":
            rng_m = random.Random(s)
            m5 = gen_mink(int(cfg), N, rng_m)
            m2 = gen_mink(int(cfg), 256, rng_m)
        elif kind == "kr3":
            rng_m = random.Random(s)
            m5 = gen_kr3(N, rng_m)
            m2 = gen_kr3(256, rng_m)
        else:
            m5, _, _ = grow_c7_mat(N, cfg, s)
            m2 = prefix_mat(m5, N, 256)
        mats_5.append(m5); mats_2.append(m2)
        d5_l.append(xray_c7(N, m5, s + 3)["d_MM"])
    m8 = eval_mirror8_c7(mats_5, mats_2)
    m9 = eval_mirror9_ensemble(N, mats_5, seed_base + 7000)
    res = {
        "name": name, "reps": reps,
        "d_512": round(sum(d5_l) / reps, 4),
        "mirror8": m8, "mirror9": m9,
    }
    c8 = m8["classification"]; c9 = m9["classification"]; rg9 = m9["rg_matched"]
    print(
        f"  [D2 6-rep] {name:22s} | d={res['d_512']:.2f} | "
        f"M8={c8['nearest_combined']}(dBG={m8['geodesic_N512']['d_BG_bin']:.2f},d4={c8['distances_combined']['MINK_4D']:.3f},W={c8['nearest_weyl_only']}) | "
        f"M9={c9['nearest_manifold']}(<R>={rg9['mean_R_bulk']:+.2f},H={rg9['huygens_ratio']:.2f},gG={rg9['wf_decay_exp']:+.2f},G9={c9['gate9_pass']})",
        flush=True,
    )
    return name, res


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", default="", help="Optional part: d1_0, d1_1, d1_2, d1_3, d1a, d1b, or d2")
    ap.add_argument("--merge", action="store_true", help="Merge cached parts and emit canonical JSON")
    args = ap.parse_args()

    t0 = time.time()
    cache_p = os.path.join(C7_DIR, ".c7d_partial_cache.json")
    cache = {}
    if os.path.isfile(cache_p):
        with open(cache_p, "r", encoding="utf-8") as f:
            cache = json.load(f)

    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6, "c0": 0.73, "rg_mode": 0, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}
    d1_specs = [
        ("REF_MINK4D_N2048",       None, 4),
        ("P7_DU_FIXED_N2048",      {**BASE, "mode": 15, "w1": 0.22}, 2),
        ("DU_MESORG_H033_N2048",   {**BASE, "mode": 27, "w1": 0.22, "c0": 4.50, "k_rho": 0.14, "k_r": 0.35}, 2),
        ("DU_SCALESEP_H033_N2048", {**BASE, "mode": 28, "w1": 0.22, "beta_hom": 24.0, "macro_w": 2.0}, 2),
    ]
    all_d1_jobs = [(nm, cfg, r, 740000 + (i + 1) * 10000) for i, (nm, cfg, r) in enumerate(d1_specs)]

    d2_specs = [
        ("MINK_4D_ctrl",       "mink", 4),
        ("KR_3LYR_ctrl",       "kr3",  0),
        ("P6_DU_LIN_H033",     "grow", {**BASE, "mode": 12, "w1": 0.22}),
        ("DU_DYAD_H033_w22",   "grow", {**BASE, "mode": 15, "w1": 0.22}),
        ("DU_DYAD_H028_w20",   "grow", {**BASE, "mode": 15, "p0": 0.28, "w1": 0.20}),
        ("DU_SCALESEP_H033",   "grow", {**BASE, "mode": 28, "w1": 0.22, "beta_hom": 24.0, "macro_w": 2.0}),
        ("DU_SCALESEP_H028",   "grow", {**BASE, "mode": 28, "p0": 0.28, "w1": 0.20, "beta_hom": 22.0, "macro_w": 2.0}),
        ("DU_MESORG_H033_l04", "grow", {**BASE, "mode": 27, "w1": 0.22, "c0": 0.40, "k_rho": 0.16, "k_r": 0.35}),
        ("KF_SCALESEP_w22",    "grow", {**BASE, "mode": 28, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.22, "beta_hom": 24.0, "macro_w": 2.0}),
    ]
    all_d2_jobs = [(nm, kd, cfg, 6, 890000 + (i + 1) * 10000) for i, (nm, kd, cfg) in enumerate(d2_specs)]

    d1_res = cache.get("d1_res", {})
    d2_res = cache.get("d2_res", {})

    part_map = {
        "": all_d1_jobs, "d1a": all_d1_jobs[0:2], "d1b": all_d1_jobs[2:4],
        "d1_0": all_d1_jobs[0:1], "d1_1": all_d1_jobs[1:2], "d1_2": all_d1_jobs[2:3], "d1_3": all_d1_jobs[3:4],
    }
    if args.part in part_map:
        print("==================== TRACK C-7D BLOCK D1: MESOSCALE-CURED DOUBLY-UNSCAFFOLDED N=2048 ====================", flush=True)
        for nm, cfg, r, sb in part_map[args.part]:
            res, _ = _eval_d1_model(nm, cfg, r, sb)
            d1_res[nm] = res
            cache["d1_res"] = d1_res
            with open(cache_p, "w", encoding="utf-8") as f:
                json.dump(cache, f, indent=2, sort_keys=True)

    if args.part in ("", "d2"):
        print("\n==================== TRACK C-7D BLOCK D2: DISJOINT FRESH-SEED MIRROR #8 + #9 (6 REPS) ====================", flush=True)
        with ProcessPoolExecutor(max_workers=2) as pool:
            for nm, res in pool.map(_worker_d2, all_d2_jobs):
                d2_res[nm] = res
        cache["d2_res"] = d2_res
        with open(cache_p, "w", encoding="utf-8") as f:
            json.dump(cache, f, indent=2, sort_keys=True)

    if args.part and not args.merge:
        print(f"C-7D PART {args.part} CACHED (D1={len(d1_res)}/{len(d1_specs)}, D2={len(d2_res)}/{len(d2_specs)}) in {time.time()-t0:.1f}s", flush=True)
        return

    assert len(d1_res) == len(d1_specs) and len(d2_res) == len(d2_specs), f"Incomplete C-7D: D1={len(d1_res)}, D2={len(d2_res)}"
    max_pur = max(float(v["max_sj_purity"]) for v in d1_res.values())
    tot_rt = round(sum(float(v["runtime_s"]) for v in d1_res.values()) + (time.time() - t0), 2)
    payload = {
        "module": "C7D_DU_RG_N2048_And_Fresh_Mirror8_Mirror9_V1",
        "date": "2026-12-26",
        "max_sj_purity": max_pur,
        "runtime_seconds": tot_rt,
        "block_d1_n2048": d1_res,
        "block_d2_fresh_6rep": d2_res,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C7_DIR, "c7d_du_rg_n2048_and_fresh_mirror9_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    if os.path.isfile(cache_p):
        os.remove(cache_p)
    print(f"\nC-7D COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={tot_rt:.2f}s", flush=True)


if __name__ == "__main__":
    main()
