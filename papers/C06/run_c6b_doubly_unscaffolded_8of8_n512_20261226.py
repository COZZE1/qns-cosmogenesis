#!/usr/bin/env python3
"""Cosmogenesis Paper 7 (C-6 V1) — Track C-6B:
World's First Doubly-Unscaffolded (ZERO BD_d, ZERO hardcoded 4, ZERO external clock n, ZERO exponent gamma)
8/8 Octa-Grand-Slam Neighborhood under 1-Parameter Intrinsic de Sitter Hubble Cosmology (p_min = (1+H0*h_max)^-1)
and 2-Parameter Intrinsic Hubble Cosmology at N=512 (reps=8), compared directly against Paper 6's linear-bin
doubly-unscaffolded 7/7 champion and the low-w1 3D-collapse side of the Eighth Obstruction (extensive Rank-1 PJ).
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C6_DIR = os.path.dirname(os.path.abspath(__file__))
if C6_DIR not in sys.path:
    sys.path.insert(0, C6_DIR)

from c6_common_20261226 import run_c6_n512_model


def _worker_model(args):
    name, cfg, reps, seed_base, rng_seed = args
    res, pur = run_c6_n512_model(name, cfg, reps, seed_base, rng_seed, with_obstruction_diag=True)
    return name, res, pur


def main():
    t0 = time.time()
    reps = 8
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6, "c0": 0.73, "rg_mode": 0}

    models = [
        # Paper-6 linear-bin doubly-unscaffolded 7/7 baseline (Seventh Obstruction control)
        ("P6_DU_LIN_H033_w22",       {**BASE, "mode": 12, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w1": 0.22,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        # Phase-6 dyadic-shell doubly-unscaffolded 1-param de Sitter Hubble open neighborhood!
        ("DU_DYAD_H028_w20",         {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.28, "gamma_p": 0.0, "w1": 0.20,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("DU_DYAD_H029_w20",         {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.29, "gamma_p": 0.0, "w1": 0.20,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("DU_DYAD_H030_w20",         {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.30, "gamma_p": 0.0, "w1": 0.20,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("DU_DYAD_H031_w20",         {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.31, "gamma_p": 0.0, "w1": 0.20,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("DU_DYAD_H033_w22",         {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w1": 0.22,  "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        # 2-param intrinsic Hubble dyadic doubly-unscaffolded
        ("DU_DYAD_2P_268_24_w20",    {**BASE, "mode": 15, "pmin_mode": 3, "p0": 2.68, "gamma_p": 2.4, "w1": 0.20,  "w2": 1.9, "beta_hom": 21.0, "beta_r2": 24.0}),
        # Eighth Structural Obstruction (low-w1 3D-collapse branch of extensive Rank-1 global PJ)
        ("DU_DYAD_EXTPJ_w015_OBSTR", {**BASE, "mode": 16, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w1": 0.015, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
    ]

    print(f"==================== TRACK C-6B: DOUBLY-UNSCAFFOLDED 1-PARAM de SITTER 8/8 AUDIT (reps={reps}, N=512, 2 cores) ====================", flush=True)
    jobs = [(nm, cfg, reps, 620000 + (i + 1) * 10000, 20266201 + i * 137) for i, (nm, cfg) in enumerate(models)]
    results = {}
    max_pur = 0.0
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res, pur in pool.map(_worker_model, jobs):
            results[nm] = res
            max_pur = max(max_pur, pur)

    payload = {
        "module": "C6B_DoublyUnscaffolded_1Param_deSitter_8of8_N512_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "models": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C6_DIR, "c6b_doubly_unscaffolded_8of8_n512_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-6B COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
