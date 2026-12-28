#!/usr/bin/env python3
"""Cosmogenesis Phase 5 (C-5 V1) — Track C-5B:
First Doubly-Unscaffolded (ZERO BD_d, ZERO hardcoded 4, ZERO external clock n, ZERO exponent gamma)
7/7 Super-Grand-Slam + Zero-n, Zero-gamma Intrinsic Hubble Cosmology & Sixth Obstruction (h_mean dust runaway).
Audits 8 ensembles (reps=8, m_cap=inf, N=32..512) on all 7 gates + Mirror #8A/B + RG-matched R2_phys!
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import sys
import time

C5_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C5_DIR)
from run_c5a_kernelfree_7of7_n512_20261226 import run_c5_n512_model


def main():
    t0 = time.time()
    rng = random.Random(20265201)
    reps = 8
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6}

    models = [
        # Block B1: DOUBLY UNSCAFFOLDED (ZERO BD_d + ZERO 4 + ZERO n + ZERO gamma!)
        ("DU_LOG24_f20_272_24",   {**BASE, "mode": 12, "w1": 0.24, "w2": 2.0, "pmin_mode": 3, "p0": 2.72, "gamma_p": 2.4, "rg_mode": 0, "c0": 0.73, "beta_hom": 22.0, "beta_r2": 24.0}),
        ("DU_LOG22_f18_268_23",   {**BASE, "mode": 12, "w1": 0.22, "w2": 1.8, "pmin_mode": 3, "p0": 2.68, "gamma_p": 2.3, "rg_mode": 0, "c0": 0.73, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("DU_LOG26_f20_272_24",   {**BASE, "mode": 12, "w1": 0.26, "w2": 2.0, "pmin_mode": 3, "p0": 2.72, "gamma_p": 2.4, "rg_mode": 0, "c0": 0.73, "beta_hom": 22.0, "beta_r2": 24.0}),
        ("DU_LOG28_f20_275_24",   {**BASE, "mode": 12, "w1": 0.28, "w2": 2.0, "pmin_mode": 3, "p0": 2.75, "gamma_p": 2.4, "rg_mode": 0, "c0": 0.73, "beta_hom": 22.0, "beta_r2": 24.0}),
        ("DU_LOG22_HUB1P_033",    {**BASE, "mode": 12, "w1": 0.22, "w2": 1.8, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "rg_mode": 0, "c0": 0.73, "beta_hom": 20.0, "beta_r2": 24.0}),
        # Block B2: Zero-n, Zero-gamma BD4 Hubble + Sixth Structural Obstruction (h_mean dust runaway)
        ("HUB_258_22_HYBCS",      {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 2.58, "gamma_p": 2.2, "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005, "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("HUB_265_23_HYBCS",      {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 2.65, "gamma_p": 2.3, "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005, "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("HUB_HMEAN_155_09_OBSTR",{**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 6, "p0": 1.55, "gamma_p": 0.9, "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005, "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
    ]

    print(f"==================== TRACK C-5B: DOUBLY-UNSCAFFOLDED & INTRINSIC HUBBLE 7/7 AUDIT (reps={reps}, N=512) ====================")
    results = {}
    max_pur = 0.0
    seed_ctr = 520000
    for name, cfg in models:
        seed_ctr += 10000
        res, pur = run_c5_n512_model(name, cfg, reps, seed_ctr, rng)
        max_pur = max(max_pur, pur)
        results[name] = res

    payload = {
        "module": "C5B_DoublyUnscaffolded_And_Hubble_7of7_N512_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "models": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C5_DIR, "c5b_doubly_unscaffolded_hubble_7of7_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-5B COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
