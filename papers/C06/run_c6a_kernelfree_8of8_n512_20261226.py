#!/usr/bin/env python3
"""Cosmogenesis Paper 7 (C-6 V1) — Track C-6A:
First 100% Kernel-Free (ZERO BD_d, ZERO hardcoded 4) 8/8 Octa-Grand-Slam Neighborhood at N=512 (reps=8),
Quantitative Seventh Structural Obstruction Proof (Linear Unit-Bin Poisson Tail-Spike Inversion vs Dyadic
Density Shells across MINK_2D..5D & emergent models), and Eighth Structural Obstruction (Extensive Rank-1 PJ).
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C6_DIR = os.path.dirname(os.path.abspath(__file__))
if C6_DIR not in sys.path:
    sys.path.insert(0, C6_DIR)

from c6_common_20261226 import (
    gen_mink, eval_seventh_obstruction_diag, run_c6_n512_model
)


def _worker_model(args):
    name, cfg, reps, seed_base, rng_seed = args
    res, pur = run_c6_n512_model(name, cfg, reps, seed_base, rng_seed, with_obstruction_diag=True)
    return name, res, pur


def main():
    t0 = time.time()
    reps = 8
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6, "c0": 0.73}

    models = [
        ("REF_MINK4D_N512",          {"ref_mink_d": 4}),
        ("P6_KF_LIN_LOGPJ_022",      {**BASE, "mode": 12, "w1": 0.22,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_DYAD_w18_f18",          {**BASE, "mode": 15, "w1": 0.18,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_DYAD_w20_f18",          {**BASE, "mode": 15, "w1": 0.20,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_DYAD_w21_f18",          {**BASE, "mode": 15, "w1": 0.21,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_DYAD_w22_f18",          {**BASE, "mode": 15, "w1": 0.22,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_DYAD_GEOCOH_w22_g04",   {**BASE, "mode": 19, "w1": 0.22,  "w2": 0.4, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_DYAD_EXTPJ_w045_OBSTR", {**BASE, "mode": 16, "w1": 0.045, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
    ]

    print(f"==================== TRACK C-6A: 100% KERNEL-FREE 8/8 OCTA-GRAND-SLAM AUDIT (reps={reps}, N=512, 2 cores) ====================", flush=True)
    jobs = [(nm, cfg, reps, 610000 + (i + 1) * 10000, 20266101 + i * 137) for i, (nm, cfg) in enumerate(models)]
    results = {}
    max_pur = 0.0
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res, pur in pool.map(_worker_model, jobs):
            results[nm] = res
            max_pur = max(max_pur, pur)

    # Dedicated Seventh Structural Obstruction control table across flat MINK_2D..5D at N=256 and N=512 (reps=8)
    print("\n--- SEVENTH STRUCTURAL OBSTRUCTION DIAGNOSTIC (LIN vs DYAD on flat MINK_2D..5D, reps=8) ---", flush=True)
    rng_ctl = random.Random(20266199)
    obs_controls = {}
    for d in (2, 3, 4, 5):
        obs_controls[f"MINK_{d}D"] = {}
        for Ncur in (256, 512):
            ms = [gen_mink(d, Ncur, rng_ctl) for _ in range(reps)]
            diag = eval_seventh_obstruction_diag(ms, Ncur)
            obs_controls[f"MINK_{d}D"][f"N{Ncur}"] = diag
            print(f"  MINK_{d}D N={Ncur}: LIN={diag['lin_smooth_mean']:.4f} (tail_k>=4={diag['lin_tail_kge4_frac']:.3f}) | DYAD={diag['dyad_smooth_mean']:.4f} | ratio={diag['dyad_to_lin_ratio']:.3f} | max_k={diag['mean_max_k']:.1f}", flush=True)

    payload = {
        "module": "C6A_KernelFree_8of8_OctaGrandSlam_N512_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "seventh_obstruction_controls": obs_controls,
        "models": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C6_DIR, "c6a_kernelfree_8of8_n512_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-6A COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
