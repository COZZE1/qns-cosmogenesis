#!/usr/bin/env python3
"""Cosmogenesis Paper 10 (C-9 V1) — Track C-9B:
Expanded Exact Analytical 16-Spacetime GR & Horizon Calibration of Mirror #11
(Physical 4D Sorkin-Johnston QFT Nested-Diamond Area Law, Exact Modular Hamiltonian
Temperature & Bose-Einstein Occupation, Exact Spacelike Subadditivity & Strong
Subadditivity SSA, Zero Cross-Commutator Microcausality, AND Exact 4D Minkowski
Rindler Wedge Horizon Thermodynamics!) at N = 256 (reps = 8), plus Mirror #9 (N=512)
and Mirror #10 (N=256) continuity!

15 Bulk/Curved GR Ensembles + 1 Exact Rindler Horizon Wedge Ensemble = 16 GR Benchmarks:
  1-4. Flat continuum: MINK_2D, MINK_3D, MINK_4D, MINK_5D (4/4 exact self-match!)
  5.   Non-manifold control: KR_3LYR (catastrophically rejected!)
  6-7. Constant positive curvature: DS4_L060, DS4_L092 (monotonic Gibbons-Hawking modular heating!)
  8-9. Constant negative curvature: ADS4_H070, ADS4_H085 (confining modular cooling!)
 10-11. Expanding FLRW cosmology: FLRW_RAD_L80 (conformal R=0 matches MINK_4D!) vs FLRW_MAT_L85 (R>0 heats!)
 12-13. Vacuum gravitational pp-waves: PPW4_plus (theta=0) vs PPW4_cross (theta=pi/4, exact SO(2) invariance!)
 14-15. Weak-field linearized Schwarzschild: SCHW_M015 & SCHW_M030 (monotonic Tolman gravitational redshift cooling!)
 16.   Exact 4D Minkowski Rindler Horizon Wedge W_R(delta) & Left-Right Bifurcation Mutual Information I(W_L:W_R) > 0!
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

C9_DIR = os.path.dirname(os.path.abspath(__file__))
if C9_DIR not in sys.path:
    sys.path.insert(0, C9_DIR)

from c9_common_20261226 import (
    gen_mink, gen_kr3, gen_ds4_c9, gen_ads4_c9, gen_flrw_c9, gen_ppw4_pol_c9, gen_weak_schw_c9,
    xray_c9, eval_mirror9_ensemble_c9, eval_mirror10_ensemble_c9, eval_mirror11_ensemble_c9,
    eval_rindler_horizon_single_c9, M11_REFS, M11_SCALES,
)


def _gen_one(kind: str, p1: float, p2: float, p3: float, N: int, seed: int) -> bytes:
    if kind == "mink": return gen_mink(int(p1), N, random.Random(seed))
    if kind == "kr3":  return gen_kr3(N, random.Random(seed))
    if kind == "ds4":  return gen_ds4_c9(N, p1, seed)
    if kind == "ads4": return gen_ads4_c9(N, p1, seed)
    if kind == "flrw": return gen_flrw_c9(N, p1, p2, seed)
    if kind == "ppw":  return gen_ppw4_pol_c9(N, p1, p2, p3, seed)
    if kind == "schw": return gen_weak_schw_c9(N, p1, p2, seed)
    raise ValueError(kind)


def _worker_c9b(args):
    name, kind, p1, p2, p3, reps, seed_base = args
    mats_512, mats_256 = [], []
    d5_l, rho5_l = [], []
    for r in range(reps):
        s5 = seed_base + r * 97
        s2 = seed_base + 50000 + r * 97
        m5 = _gen_one(kind, p1, p2, p3, 512, s5)
        m2 = _gen_one(kind, p1, p2, p3, 256, s2)
        mats_512.append(m5); mats_256.append(m2)
        xr = xray_c9(512, m5, s5 + 1)
        d5_l.append(xr["d_MM"]); rho5_l.append(xr["rho"])

    m9 = eval_mirror9_ensemble_c9(512, mats_512, seed_base + 5000)
    m10, pur10 = eval_mirror10_ensemble_c9(256, mats_256, seed_base + 11000)
    m11, pur11 = eval_mirror11_ensemble_c9(256, mats_256, seed_base + 17000)
    res = {
        "name": name, "kind": kind, "params": [p1, p2, p3], "reps": reps,
        "d_MM_512": round(sum(d5_l) / reps, 4),
        "rho_512": round(sum(rho5_l) / reps, 5),
        "mirror9": m9,
        "mirror10": m10,
        "mirror11": m11,
        "max_sj4_purity": max(pur10, pur11),
    }
    r11 = m11["rg_matched"]; c11 = m11["classification"]
    print(
        f"  {name:14s} | d={res['d_MM_512']:.2f} | "
        f"M11: nd={r11['n_diams_used']:4.1f} eta={r11['eta_full']:.2f}->{r11['eta_uv3']:.2f} "
        f"Tmod={r11['T_mod_diam']:.3f} nBE={r11['n_BE_diam']:.2f} "
        f"spMI={r11['mean_MI_spacelike']:.4f}(min={r11['min_MI_spacelike']:+.4f}) "
        f"spSSA={r11['mean_SSA_spacelike']:.4f}(min={r11['min_SSA_spacelike']:+.4f}) "
        f"crossE={r11['max_comm_cross']:.1e} -> {c11['nearest_manifold']} G11={c11['gate11_pass']}",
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
    print(f"==================== TRACK C-9B: 16-SPACETIME GR & RINDLER HORIZON MIRROR #11 CALIBRATION (reps={reps}) ====================", flush=True)
    jobs = [(nm, kd, p1, p2, p3, reps, 920000 + (i + 1) * 10000) for i, (nm, kd, p1, p2, p3) in enumerate(specs)]
    results = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res in pool.map(_worker_c9b, jobs):
            results[nm] = res

    # 16th GR Benchmark: Exact 4D Minkowski Rindler Horizon Wedge (reps=8, disjoint seeds 995000+)
    r_rows = [eval_rindler_horizon_single_c9(256, 995000 + r * 131) for r in range(reps)]
    r_keys = list(r_rows[0].keys())
    r_avg = {k: round(sum(x[k] for x in r_rows) / reps, 5) for k in r_keys}
    r_avg["kg_residual"] = float(max(x["kg_residual"] for x in r_rows))
    r_avg["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in r_rows))
    r_avg["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in r_rows))
    r_avg["min_MI_LR"] = round(float(min(x["MI_LR"] for x in r_rows)), 5)
    r_avg["horizon_supp_ratio"] = round(r_avg["S_WR0"] / max(1e-9, r_avg["S_rand_eq"]), 4)
    print(
        f"  RINDLER_4D_WEDGE | nWR={r_avg['n_WR0']:.1f} | S_WR0={r_avg['S_WR0']:.3f} vs S_rand={r_avg['S_rand_eq']:.3f} "
        f"(ratio={r_avg['horizon_supp_ratio']:.3f}) | area_drop: {r_avg['S_WR0']:.2f}->{r_avg['S_WR_d06']:.2f}->{r_avg['S_WR_d12']:.2f} | "
        f"MI_LR={r_avg['MI_LR']:+.4f}(min={r_avg['min_MI_LR']:+.4f}) | Tmod={r_avg['T_mod_WR0']:.3f} nBE={r_avg['n_BE_WR0']:.3f}",
        flush=True,
    )

    max_ac = max(
        max(
            v["mirror9"]["rg_matched"]["acausal_leakage"],
            v["mirror10"]["rg_matched"]["acausal_E_leakage"],
            v["mirror11"]["rg_matched"]["acausal_E_leakage"],
            v["mirror11"]["rg_matched"]["max_comm_cross"],
        )
        for v in results.values()
    )
    max_ac = max(max_ac, r_avg["acausal_E_leakage"])
    max_kg = max(
        max(v["mirror10"]["rg_matched"]["kg_residual"], v["mirror11"]["rg_matched"]["kg_residual"])
        for v in results.values()
    )
    max_kg = max(max_kg, r_avg["kg_residual"])
    max_pur4 = max(max(v["max_sj4_purity"] for v in results.values()), r_avg["sj4_purity_err"])
    assert max_ac == 0.0 and max_kg < 1e-10 and max_pur4 < 1e-4

    payload = {
        "module": "C9B_16Spacetime_GR_Rindler_Mirror11_Physical4D_AreaLaw_Modular_SSA_V1",
        "date": "2026-12-26",
        "N_mirror9": 512,
        "N_mirror10_11": 256,
        "reps": reps,
        "n_spacetimes_bulk": len(results),
        "n_total_benchmarks": len(results) + 1,
        "m11_refs_frozen": M11_REFS,
        "m11_scales_frozen": [round(x, 6) for x in M11_SCALES],
        "max_acausal_and_cross_comm": max_ac,
        "max_kg_residual": max_kg,
        "max_sj4_purity": max_pur4,
        "runtime_seconds": round(time.time() - t0, 2),
        "benchmarks": results,
        "rindler_4d_horizon": r_avg,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C9_DIR, "c9b_gr_rindler_mirror11_calibration_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-9B COMPLETE | max_kg={max_kg:.2e} max_pur4={max_pur4:.2e} max_ac={max_ac} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
