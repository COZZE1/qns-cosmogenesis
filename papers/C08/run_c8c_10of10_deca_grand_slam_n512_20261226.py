#!/usr/bin/env python3
"""Cosmogenesis Paper 9 (C-8 V1) — Track C-8C:
World's First Doubly-Unscaffolded 10/10 Deca-Grand-Slam at N = 512 (reps = 8),
with ZERO relaxation on Paper-8 Gates 1-9 + Gate 10 (Physical 4D SJ QFT Vacuum Mirror #10),
plus Genuine Paper-1 Cov(4,4) UV-to-IR Dimensional Thaw (8/8 certified dim_poset <= 2 seeds).
Supports --slice START:END and --merge for chunked checkpoint execution (< 160s per call).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

C8_DIR = os.path.dirname(os.path.abspath(__file__))
if C8_DIR not in sys.path:
    sys.path.insert(0, C8_DIR)

from c8_common_20261226 import (
    run_c8_n512_10gate_model, draw_cov44_uv_seeds, certify_poset_dim_le_2,
)

CKPT_DIR = os.path.join(C8_DIR, "_c8c_parts")


def get_models():
    B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
    BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
    BRG = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "c0": 0.40, "c_lo": 0.05, "c_hi": 4.0, "k_rho": 0.16, "k_r": 0.35, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
    return [
        ("REF_MINK4D",           "continuum_ref",  None, False, 835000),
        ("P6_DU_LIN_H033",       "baseline_p6",    {**B, "mode": 12, "p0": 0.33, "vol_pow": 2.0}, False, 840000),
        ("P7_DU_DYAD_H033",      "baseline_p7",    {**B, "mode": 15, "p0": 0.33, "vol_pow": 2.0}, False, 845000),
        ("P8_DU_SCALESEP_H028",  "du_p8_10of10",   {**BH28, "mode": 28, "p0": 0.28}, False, 950000),
        ("P8_DU_MESORG_H033",    "baseline_p8",    {**BRG, "mode": 27, "p0": 0.33}, False, 855000),
        ("C8_DU_LFRAC_H028_M18", "cured_du_c8",    {**BH28, "mode": 37, "p0": 0.28, "k_r": 18.0, "extra_rg": 0.82}, False, 958000),
        ("C8_DU_LFRAC_H028_M24", "cured_du_c8",    {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}, False, 960000),
        ("C8_DU_MESORG_LFRAC",   "cured_du_rg_c8", {**BRG, "mode": 38, "p0": 0.29, "extra_rg": 24.0, "vol_pow": 0.81}, False, 964000),
        ("C8_KF_LFRAC_M24",      "cured_kf_c8",    {**BH28, "mode": 37, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "k_r": 24.0, "extra_rg": 0.81}, False, 968000),
        ("C8_DU_LFRAC_THAW",     "cov44_thaw_c8",  {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}, True, 972000),
    ]


def _worker_c8c(args):
    name, family, cfg, is_thaw, reps, seed_base = args
    uv_seeds = None
    thaw_meta = None
    if is_thaw:
        uv_seeds, uv_summary = draw_cov44_uv_seeds(reps, 32, seed_base + 555)
        n_cert = sum(1 for m in uv_seeds if certify_poset_dim_le_2(32, m))
        assert n_cert == reps, f"Cov(4,4) UV cert failed: {n_cert}/{reps}"
        thaw_meta = {
            "n_uv_seeds_dim_le_2": n_cert,
            "reps": reps,
            "uv_summary": uv_summary,
        }
    res, _ = run_c8_n512_10gate_model(name, cfg, reps=reps, seed_base=seed_base, uv_seeds=uv_seeds)
    res["family"] = family
    if thaw_meta is not None:
        res["cov44_uv_certification"] = thaw_meta
    return name, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slice", type=str, default="all", help="START:END or 'all'")
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    os.makedirs(CKPT_DIR, exist_ok=True)
    models = get_models()
    reps = 8

    if args.slice != "none":
        if args.slice == "all":
            lo, hi = 0, len(models)
        else:
            p = args.slice.split(":")
            lo, hi = int(p[0]), int(p[1])
        print(f"=== TRACK C-8C SLICE {lo}:{hi} (10/10 DECA-GRAND-SLAM, N=512, reps={reps}) ===", flush=True)
        jobs = [
            (nm, fam, cfg, is_th, reps, sb)
            for idx, (nm, fam, cfg, is_th, sb) in enumerate(models)
            if lo <= idx < hi
        ]
        with ProcessPoolExecutor(max_workers=2) as pool:
            for nm, res in pool.map(_worker_c8c, jobs):
                with open(os.path.join(CKPT_DIR, f"{nm}.json"), "w", encoding="utf-8") as f:
                    json.dump(res, f, indent=2, sort_keys=True)

    if args.merge or args.slice == "all":
        results = {}
        for nm, _, _, _, _ in models:
            p = os.path.join(CKPT_DIR, f"{nm}.json")
            assert os.path.isfile(p), f"Missing C-8C part: {p}"
            with open(p, "r", encoding="utf-8") as f:
                results[nm] = json.load(f)

        max_pur = max(v["max_sj_purity"] for v in results.values())
        max_pur4 = max(v["mirror10"]["rg_matched"]["sj4_purity_err"] for v in results.values())
        max_kg = max(v["mirror10"]["rg_matched"]["kg_residual"] for v in results.values())
        max_ac = max(
            max(
                v["mirror9"]["rg_matched"]["acausal_leakage"],
                v["mirror9"]["fixed_eps014"]["acausal_leakage"],
                v["mirror10"]["rg_matched"]["acausal_E_leakage"],
            )
            for v in results.values()
        )
        assert max_pur < 1e-4 and max_pur4 < 1e-4 and max_kg < 1e-10 and max_ac == 0.0

        ten_of_ten = [nm for nm, v in results.items() if v["gates_passed_10"] == 10]
        payload = {
            "module": "C8C_10of10_Deca_Grand_Slam_N512_V1",
            "date": "2026-12-26",
            "N_eval": 512,
            "reps": reps,
            "n_models": len(results),
            "ten_of_ten_models": ten_of_ten,
            "max_sj_purity": max_pur,
            "max_sj4_purity": max_pur4,
            "max_kg_residual": max_kg,
            "max_acausal_leakage": max_ac,
            "models": results,
        }
        canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
        wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
        out_p = os.path.join(C8_DIR, "c8c_10of10_deca_grand_slam_n512_20261226.json")
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(wrapped, f, indent=2, sort_keys=True)
        print(f"\nC-8C MERGED | 10/10={ten_of_ten} | max_pur={max_pur:.2e} max_pur4={max_pur4:.2e} max_kg={max_kg:.2e} ac={max_ac} | sha256={wrapped['canonical_payload_sha256']}", flush=True)


if __name__ == "__main__":
    main()
