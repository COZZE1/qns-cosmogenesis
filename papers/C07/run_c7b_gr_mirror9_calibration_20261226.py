#!/usr/bin/env python3
"""Cosmogenesis Paper 8 (C-7 V1) — Track C-7B:
Exact Analytical GR Continuum Calibration of Mirror #9 (Discrete Vacuum Einstein Equation,
Exact Lower-Triangular BD4 Retarded Wave Equation G_R = (B_eps^{(4)})^{-1} / 4D Huygens
Lightcone Localization & Quadrupole Destructive Interference, and Pure-Order Matched-Size
Mid-Slice Quadrupole Tidal Shear Q2/Q3 + Geodesic Volume Dispersion CV_V) across 11
analytical spacetimes (MINK_2D..5D, KR_3, curved dS_4(L=0.60/0.82/0.92), and exact vacuum
Brinkmann gravitational pp-waves PPW_4(omega=1.5/1.8/2.0)) at N=512 (reps=8).
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C7_DIR = os.path.dirname(os.path.abspath(__file__))
if C7_DIR not in sys.path:
    sys.path.insert(0, C7_DIR)

from c7_common_20261226 import (
    gen_mink, gen_kr3, gen_ds4_c7, gen_ppw4_c7,
    xray_c7, eval_mirror9_ensemble, r2_decomp_c7, eval_3band_diamonds_c7,
)


def _worker_gr(args):
    name, kind, p1, p2, reps, seed_base = args
    N = 512
    mats = []
    d_l, h_l, r2b_l = [], [], []
    bands_acc = {"small_20_44": [], "med_45_85": [], "macro_100_220": []}
    for r in range(reps):
        s = seed_base + r * 97
        if kind == "mink":
            m = gen_mink(int(p1), N, random.Random(s))
        elif kind == "kr3":
            m = gen_kr3(N, random.Random(s))
        elif kind == "ds4":
            m = gen_ds4_c7(N, float(p1), s)
        elif kind == "ppw4":
            m = gen_ppw4_c7(N, float(p1), float(p2), s)
        else:
            raise ValueError(kind)
        mats.append(m)
        xr = xray_c7(N, m, s + 1)
        d_l.append(xr["d_MM"]); h_l.append(xr["h"])
        r2t = r2_decomp_c7(N, m, 0.14)
        eps_p = min(0.35, max(0.04, 0.55 / max(1.0, r2t["kbar"])))
        r2b_l.append(r2_decomp_c7(N, m, eps_p)["bulk"])
        b3 = eval_3band_diamonds_c7(N, m, s + 5)
        for bk in bands_acc:
            if b3[bk]["mean_d"] is not None:
                bands_acc[bk].append(b3[bk]["mean_d"])
    m9 = eval_mirror9_ensemble(N, mats, seed_base + 5000)
    res = {
        "name": name, "kind": kind, "param1": p1, "param2": p2, "reps": reps,
        "d_MM_512": round(sum(d_l) / reps, 4),
        "h_512": round(sum(h_l) / reps, 2),
        "R2_phys_b_512": round(sum(r2b_l) / reps, 5),
        "band_d_means": {
            bk: (round(sum(vs) / len(vs), 4) if vs else None) for bk, vs in bands_acc.items()
        },
        "mirror9": m9,
    }
    rg = m9["rg_matched"]; fx = m9["fixed_eps014"]; cl = m9["classification"]
    print(
        f"  {name:22s} | d={res['d_MM_512']:.2f} h={res['h_512']:4.1f} | "
        f"fx<R>={fx['mean_R_bulk']:+.3f}(z={fx['z_R_bulk']:+.1f}) | "
        f"rg<R>={rg['mean_R_bulk']:+.3f} H={rg['huygens_ratio']:.2f} gG={rg['wf_decay_exp']:+.2f} "
        f"qR={rg['quad_cancel_ratio']:.2f} Q2={rg['Q2_matched']:.3f} CV4={rg['cv_vol_tau4']:.3f} | "
        f"ac={rg['acausal_leakage']:.0e} | M9={cl['nearest_manifold']}({cl['distances']['MINK_4D']:.3f}) G9={cl['gate9_pass']}",
        flush=True,
    )
    return name, res


def main():
    t0 = time.time()
    reps = 8
    specs = [
        ("MINK_2D",            "mink", 2,    0.0),
        ("MINK_3D",            "mink", 3,    0.0),
        ("MINK_4D",            "mink", 4,    0.0),
        ("MINK_5D",            "mink", 5,    0.0),
        ("KR_3LYR",            "kr3",  0,    0.0),
        ("DS4_L060",           "ds4",  0.60, 0.0),
        ("DS4_L082",           "ds4",  0.82, 0.0),
        ("DS4_L092",           "ds4",  0.92, 0.0),
        ("PPW4_w15_xy10",      "ppw4", 1.50, 1.0),
        ("PPW4_w18_xy15",      "ppw4", 1.80, 1.5),
        ("PPW4_w20_xy20",      "ppw4", 2.00, 2.0),
    ]
    print(f"==================== TRACK C-7B: EXACT ANALYTICAL GR MIRROR #9 CALIBRATION (N=512, reps={reps}) ====================", flush=True)
    jobs = [(nm, kd, p1, p2, reps, 720000 + (i + 1) * 10000) for i, (nm, kd, p1, p2) in enumerate(specs)]
    results = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res in pool.map(_worker_gr, jobs):
            results[nm] = res

    max_acausal = max(
        max(v["mirror9"]["rg_matched"]["acausal_leakage"], v["mirror9"]["fixed_eps014"]["acausal_leakage"])
        for v in results.values()
    )
    assert max_acausal == 0.0, f"Non-zero acausal leakage: {max_acausal}"

    payload = {
        "module": "C7B_Exact_GR_Mirror9_Calibration_N512_V1",
        "date": "2026-12-26",
        "N": 512,
        "reps": reps,
        "n_ensembles": len(results),
        "max_acausal_leakage": max_acausal,
        "runtime_seconds": round(time.time() - t0, 2),
        "benchmarks": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C7_DIR, "c7b_gr_mirror9_calibration_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-7B COMPLETE | MAX ACAUSAL={max_acausal:.0e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
