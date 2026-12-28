#!/usr/bin/env python3
"""Cosmogenesis Paper 9 (C-8 V1) — Track C-8B:
Expanded Exact Analytical 15-Spacetime GR & Physical 4D Sorkin-Johnston QFT Vacuum
Calibration of Mirror #9 & Mirror #10 (N=512 for Mirror #9, N=256 for Mirror #10, reps=8):
  - Flat continuum: MINK_2D, MINK_3D, MINK_4D, MINK_5D (4/4 exact self-match!)
  - Non-manifold control: KR_3LYR (rejected by both Gate 9 & Gate 10!)
  - Constant positive curvature: DS4_L060, DS4_L092 (R = +12 H^2 > 0)
  - Constant negative curvature: ADS4_H070, ADS4_H085 (R = -12/L^2 < 0, opposite-sign RSS shift!)
  - Expanding FLRW cosmology: FLRW_RAD_L80 (w=1/3, T^mu_mu=0 => R=0) & FLRW_MAT_L85 (w=0, R=+3 H^2)
  - Vacuum gravitational pp-waves: PPW4_plus (theta=0) vs PPW4_cross (theta=pi/4, SO(2) spin-2 invariance!)
  - Weak-field linearized Schwarzschild: SCHW_M015 & SCHW_M030 (monotonic Shapiro causal delay + R=0 vacuum!)
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C8_DIR = os.path.dirname(os.path.abspath(__file__))
if C8_DIR not in sys.path:
    sys.path.insert(0, C8_DIR)

from c8_common_20261226 import (
    gen_mink, gen_kr3, gen_ds4_c8, gen_ads4_c8, gen_flrw_c8, gen_ppw4_pol_c8, gen_weak_schw_c8,
    xray_c8, r2_decomp_c8, eval_3band_diamonds_c8, eval_mirror9_ensemble_c8, eval_mirror10_ensemble_c8,
    M10_REFS, M10_SCALES,
)


def _gen_one(kind: str, p1: float, p2: float, p3: float, N: int, seed: int) -> bytes:
    if kind == "mink": return gen_mink(int(p1), N, random.Random(seed))
    if kind == "kr3":  return gen_kr3(N, random.Random(seed))
    if kind == "ds4":  return gen_ds4_c8(N, p1, seed)
    if kind == "ads4": return gen_ads4_c8(N, p1, seed)
    if kind == "flrw": return gen_flrw_c8(N, p1, p2, seed)
    if kind == "ppw":  return gen_ppw4_pol_c8(N, p1, p2, p3, seed)
    if kind == "schw": return gen_weak_schw_c8(N, p1, p2, seed)
    raise ValueError(kind)


def _worker_c8b(args):
    name, kind, p1, p2, p3, reps, seed_base = args
    mats_512, mats_256 = [], []
    d5_l, rho5_l, h5_l, r2b_l = [], [], [], []
    bands_acc = {"small_20_44": [], "med_45_85": [], "macro_100_220": []}
    for r in range(reps):
        s5 = seed_base + r * 97
        s2 = seed_base + 50000 + r * 97
        m5 = _gen_one(kind, p1, p2, p3, 512, s5)
        m2 = _gen_one(kind, p1, p2, p3, 256, s2)
        mats_512.append(m5); mats_256.append(m2)
        xr = xray_c8(512, m5, s5 + 1)
        d5_l.append(xr["d_MM"]); rho5_l.append(xr["rho"]); h5_l.append(xr["h"])
        r2t = r2_decomp_c8(512, m5, 0.14)
        eps_p = min(0.35, max(0.04, 0.55 / max(1.0, r2t["kbar"])))
        r2b_l.append(r2_decomp_c8(512, m5, eps_p)["bulk"])
        b3 = eval_3band_diamonds_c8(512, m5, s5 + 5)
        for bk in bands_acc:
            if b3[bk]["mean_d"] is not None:
                bands_acc[bk].append(b3[bk]["mean_d"])

    m9 = eval_mirror9_ensemble_c8(512, mats_512, seed_base + 5000)
    m10, pur10 = eval_mirror10_ensemble_c8(256, mats_256, seed_base + 11000)
    res = {
        "name": name, "kind": kind, "params": [p1, p2, p3], "reps": reps,
        "d_MM_512": round(sum(d5_l) / reps, 4),
        "rho_512": round(sum(rho5_l) / reps, 5),
        "h_512": round(sum(h5_l) / reps, 2),
        "R2_phys_b_512": round(sum(r2b_l) / reps, 5),
        "band_d_means": {
            bk: (round(sum(vs) / len(vs), 4) if vs else None) for bk, vs in bands_acc.items()
        },
        "mirror9": m9,
        "mirror10": m10,
        "max_sj4_purity": pur10,
    }
    rg9 = m9["rg_matched"]; fx9 = m9["fixed_eps014"]; cl9 = m9["classification"]
    rg10 = m10["rg_matched"]; cl10 = m10["classification"]
    print(
        f"  {name:15s} | d={res['d_MM_512']:.2f} rho={res['rho_512']:.4f} | "
        f"M9: fxR={fx9['mean_R_bulk']:+.3f} rgR={rg9['mean_R_bulk']:+.3f} H={rg9['huygens_ratio']:.2f} G9={cl9['gate9_pass']} | "
        f"M10: kg={rg10['kg_residual']:.1e} pur4={pur10:.1e} gW4={rg10['gamma_Weyl_E4']:.3f} S4r={rg10['SEE4_rand50_perN']:.4f} "
        f"ar={rg10['area_supp_ratio_4D']:.3f} lcF={rg10['comm_lc_frac']:.3f} -> {cl10['nearest_manifold']} G10={cl10['gate10_pass']}",
        flush=True,
    )
    return name, res


def main():
    t0 = time.time()
    reps = 8
    specs = [
        ("MINK_2D",       "mink", 2.0,  0.0,  0.0),
        ("MINK_3D",       "mink", 3.0,  0.0,  0.0),
        ("MINK_4D",       "mink", 4.0,  0.0,  0.0),
        ("MINK_5D",       "mink", 5.0,  0.0,  0.0),
        ("KR_3LYR",       "kr3",  0.0,  0.0,  0.0),
        ("DS4_L060",      "ds4",  0.60, 0.0,  0.0),
        ("DS4_L092",      "ds4",  0.92, 0.0,  0.0),
        ("ADS4_H070",     "ads4", 0.70, 0.0,  0.0),
        ("ADS4_H085",     "ads4", 0.85, 0.0,  0.0),
        ("FLRW_RAD_L80",  "flrw", 1.0,  0.80, 0.0),
        ("FLRW_MAT_L85",  "flrw", 2.0,  0.85, 0.0),
        ("PPW4_plus",     "ppw",  2.0,  2.0,  0.0),
        ("PPW4_cross",    "ppw",  2.0,  2.0,  math.pi / 4.0),
        ("SCHW_M015",     "schw", 0.15, 2.2,  0.0),
        ("SCHW_M030",     "schw", 0.30, 2.2,  0.0),
    ]
    print(f"==================== TRACK C-8B: 15-SPACETIME EXACT GR & MIRROR #10 PHYSICAL 4D QFT CALIBRATION (reps={reps}) ====================", flush=True)
    jobs = [(nm, kd, p1, p2, p3, reps, 820000 + (i + 1) * 10000) for i, (nm, kd, p1, p2, p3) in enumerate(specs)]
    results = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res in pool.map(_worker_c8b, jobs):
            results[nm] = res

    max_ac9 = max(
        max(v["mirror9"]["rg_matched"]["acausal_leakage"], v["mirror9"]["fixed_eps014"]["acausal_leakage"])
        for v in results.values()
    )
    max_ac10 = max(v["mirror10"]["rg_matched"]["acausal_E_leakage"] for v in results.values())
    max_kg10 = max(v["mirror10"]["rg_matched"]["kg_residual"] for v in results.values())
    max_pur4 = max(v["max_sj4_purity"] for v in results.values())
    assert max_ac9 == 0.0 and max_ac10 == 0.0
    assert max_kg10 < 1e-10 and max_pur4 < 1e-4

    payload = {
        "module": "C8B_Expanded_15Spacetime_GR_Mirror10_Physical4DQFT_Calibration_V1",
        "date": "2026-12-26",
        "N_mirror9": 512,
        "N_mirror10": 256,
        "reps": reps,
        "n_ensembles": len(results),
        "m10_refs_frozen": M10_REFS,
        "m10_scales_frozen": [round(x, 6) for x in M10_SCALES],
        "max_acausal_leakage_m9": max_ac9,
        "max_acausal_leakage_m10": max_ac10,
        "max_kg_residual_m10": max_kg10,
        "max_sj4_purity": max_pur4,
        "runtime_seconds": round(time.time() - t0, 2),
        "benchmarks": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C8_DIR, "c8b_gr_mirror10_calibration_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-8B COMPLETE | max_kg={max_kg10:.2e} max_pur4={max_pur4:.2e} ac9={max_ac9} ac10={max_ac10} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
