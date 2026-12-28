#!/usr/bin/env python3
"""Cosmogenesis Phase 3 — Track C-3A-Ext:
Targeted Assault on the Three Surprise Breakthroughs from C-3A:
  1. 100% Kernel-Free Hybrid (PURE_INT_MONO + PURE_PJ_SPEC, ZERO BD_d of any dimension!)
     testing whether combining interval-abundance smoothness + Pauli-Jordan spectral
     flatness lifts PURE_INT_MONO_b20 (d=3.33, drift=+0.10, I_max=8/8 SEEm=0.046) into
     a genuine 4D 5/6 or 6/6 plateau!
  2. 100% Dimension-Blind Self-Consistent Bootstrap (ADAPT_DHAT, ZERO hardcoded d=4!)
     testing whether stronger W13 volume-homogeneity cracks Gate 6 (Fourth Wall) on top
     of ADAPT_COLD_c073's 5/6 (drift=+0.00, hb=0.093, R2_4=0.202, SEE=0.0780)!
  3. Zero-n, Zero-gamma Intrinsic Hubble Proper-Time Dilution p_min = p0 / (h_max + b)
     on BD4_HYB, ADAPT_DHAT (zero BD4 AND zero n^-gamma!), and PURE_MONO_PJ_HYB!
"""
from __future__ import annotations

import hashlib
import json
import os
import random
import sys
import time

C3_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C3_DIR)
from run_c3a_dimension_blind_audit_20261226 import run_model_c3a


def main():
    t0 = time.time()
    rng = random.Random(20263101)
    reps = 8

    S_BASE = {"mode": 0, "fixed_d": 4, "pmin_mode": 0, "rg_mode": 0, "c0": 0.73, "vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6, "beta_hom": 18.0, "beta_r2": 6.0}
    H_BASE = {**S_BASE, "rg_mode": 1, "c0": 1.00, "k_rho": 0.025, "k_r": 0.012}

    groups = {
        "EXT1_KERNELFREE_MONO_PJ": [
            ("KF_MONO20_PJ02", {**S_BASE, "mode": 8, "fixed_d": 1, "beta_r2": 20.0}),
            ("KF_MONO20_PJ04", {**S_BASE, "mode": 8, "fixed_d": 2, "beta_r2": 20.0}),
            ("KF_MONO20_PJ06", {**S_BASE, "mode": 8, "fixed_d": 3, "beta_r2": 20.0}),
            ("KF_MONO24_PJ04_h24", {**S_BASE, "mode": 8, "fixed_d": 2, "beta_r2": 24.0, "beta_hom": 24.0, "macro_w": 3.0}),
            ("KF_MONO16_PJ08_h24", {**S_BASE, "mode": 8, "fixed_d": 4, "beta_r2": 16.0, "beta_hom": 24.0, "macro_w": 3.0}),
        ],
        "EXT2_DIMBLIND_ADAPT_G6": [
            ("ADAPT_c073_h24_m35", {**S_BASE, "mode": 1, "c0": 0.73, "beta_hom": 24.0, "macro_w": 3.5}),
            ("ADAPT_c080_h24_m35", {**S_BASE, "mode": 1, "c0": 0.80, "beta_hom": 24.0, "macro_w": 3.5}),
            ("ADAPT_c085_h28_m40", {**S_BASE, "mode": 1, "c0": 0.85, "beta_hom": 28.0, "macro_w": 4.0}),
            ("ADAPT_c090_h28_m40", {**S_BASE, "mode": 1, "c0": 0.90, "beta_hom": 28.0, "macro_w": 4.0}),
            ("ADAPT_HYB_c100_h24", {**H_BASE, "mode": 1, "c0": 1.00, "beta_hom": 24.0, "macro_w": 3.5}),
        ],
        "EXT3_HUBBLE_PMIN_ZERO_GAMMA": [
            ("BD4_HUBBLE_20_10",    {**H_BASE, "pmin_mode": 3, "p0": 2.0, "gamma_p": 1.0}),
            ("BD4_HUBBLE_24_15",    {**H_BASE, "pmin_mode": 3, "p0": 2.4, "gamma_p": 1.5}),
            ("BD4_STAT_HUBBLE_22",  {**S_BASE, "pmin_mode": 3, "p0": 2.2, "gamma_p": 1.5}),
            ("ADAPT_HUBBLE_22_h24", {**S_BASE, "mode": 1, "c0": 0.80, "pmin_mode": 3, "p0": 2.2, "gamma_p": 1.5, "beta_hom": 24.0, "macro_w": 3.5}),
            ("KF_HUBBLE_22_PJ04",   {**S_BASE, "mode": 8, "fixed_d": 2, "beta_r2": 20.0, "pmin_mode": 3, "p0": 2.2, "gamma_p": 1.5, "beta_hom": 22.0, "macro_w": 3.0}),
        ],
    }

    out = {}
    max_pur = 0.0
    seed_ctr = 700000
    for gname, models in groups.items():
        print(f"\n==================== {gname} (reps={reps}, m_cap=inf, N=32..256) ====================")
        out[gname] = {}
        for mname, cfg in models:
            seed_ctr += 10000
            res, pur = run_model_c3a(mname, cfg, reps, seed_ctr, rng)
            max_pur = max(max_pur, pur)
            out[gname][mname] = res

    payload = {
        "module": "C3A_Ext_KernelFree_AdaptG6_HubblePmin_N256_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "groups": out,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C3_DIR, "c3a_ext_breakthrough_probe_n256_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-3A-EXT COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
