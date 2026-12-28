#!/usr/bin/env python3
"""Cosmogenesis Paper 10 (C-9 V1) — Track C-9C:
Block C1: World's First Doubly-Unscaffolded 11/11 Undeca-Grand-Slam at N = 512 (reps = 8),
  with ZERO relaxation on Paper-9 Gates 1-10 + NEW Gate 11 (Mirror #11 Physical 4D SJ
  Nested-Diamond Area Law, Modular Horizon Spectrum, Exact Spacelike Subadditivity & SSA)!
Block C2: Complete Paper-1 Cov(4,4) UV-to-IR Memory-Erasure Ladder through N = 1024 (reps = 4),
  measuring Mirror #9/#10/#11 across early UV-contaminated prefix [0:256], mid-IR slice [256:512],
  and deep-IR epoch [768:1024] to prove cosmological erasure of the 2D UV seed memory!
Supports --slice START:END, --uvthaw1024, and --merge for chunked checkpoint execution.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C9_DIR = os.path.dirname(os.path.abspath(__file__))
if C9_DIR not in sys.path:
    sys.path.insert(0, C9_DIR)

from c9_common_20261226 import (
    run_c9_n512_11gate_model, draw_cov44_uv_seeds, certify_poset_dim_le_2,
    grow_c9_mat, prefix_mat, slice_mat, xray_c9,
    eval_mirror9_ensemble_c9, eval_mirror10_ensemble_c9, eval_mirror11_ensemble_c9,
)

CKPT_DIR = os.path.join(C9_DIR, "_c9c_parts")


def get_models():
    B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
    BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
    BRG = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "c0": 0.40, "c_lo": 0.05, "c_hi": 4.0, "k_rho": 0.16, "k_r": 0.35, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
    return [
        ("REF_MINK4D",           "continuum_ref",  None, False, False, 935000),
        ("P7_DU_DYAD_H033",      "baseline_p7",    {**B, "mode": 15, "p0": 0.33, "vol_pow": 2.0}, False, False, 940000),
        ("P8_DU_SCALESEP_H028",  "baseline_p8",    {**BH28, "mode": 28, "p0": 0.28}, False, False, 945000),
        ("P8_DU_MESORG_H033",    "baseline_p8_rg", {**BRG, "mode": 27, "p0": 0.33}, False, False, 950000),
        ("C8_DU_LFRAC_H028_M24", "champion_p9",    {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}, False, False, 955000),
        ("C9_DU_DYAD_RELLF",     "cured_du_c9_dy", {**B, "mode": 42, "p0": 0.33, "vol_pow": 2.0, "k_r": 3.2, "extra_rg": 0.80}, False, True, 960000),
        ("C9_DU_DYAD_RELLF_S",   "cured_du_c9_dy", {**B, "mode": 42, "p0": 0.33, "vol_pow": 2.0, "k_r": 3.8, "extra_rg": 0.79}, False, False, 962000),
        ("C9_DU_RELLF_B",        "cured_du_c9_ss", {**BH28, "mode": 40, "p0": 0.30, "k_r": 3.8, "extra_rg": 0.79}, False, False, 965000),
        ("C9_DU_RELLF_CSRG",     "cured_du_csrg",  {**BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0, "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74}, False, False, 970000),
        ("C9_DU_DYAD_THAW",      "cov44_thaw_c9",  {**B, "mode": 15, "p0": 0.33, "vol_pow": 2.0}, True, True, 980000),
    ]


def _worker_c9c(args):
    name, family, cfg, is_thaw, eval_ir, reps, seed_base = args
    uv_seeds = None
    thaw_meta = None
    if is_thaw:
        uv_seeds, uv_summary = draw_cov44_uv_seeds(reps, 32, seed_base + 555)
        n_cert = sum(1 for m in uv_seeds if certify_poset_dim_le_2(32, m))
        assert n_cert == reps, f"Cov(4,4) UV cert failed: {n_cert}/{reps}"
        thaw_meta = {"n_uv_seeds_dim_le_2": n_cert, "reps": reps, "uv_summary": uv_summary}
    res, _ = run_c9_n512_11gate_model(name, cfg, reps=reps, seed_base=seed_base, uv_seeds=uv_seeds, eval_ir_slice=eval_ir)
    res["family"] = family
    if thaw_meta is not None:
        res["cov44_uv_certification"] = thaw_meta
    return name, res


def _worker_uv1024(args):
    tag, cfg, reps, seed_base = args
    t0 = time.time()
    uv_seeds, uv_summary = draw_cov44_uv_seeds(reps, 32, seed_base + 777)
    n_cert = sum(1 for m in uv_seeds if certify_poset_dim_le_2(32, m))
    assert n_cert == reps

    mats_1024, mats_512 = [], []
    mats_pre256, mats_ir512, mats_ir1024 = [], [], []
    d32_l, d256_l, d512_l, d1024_l = [], [], [], []
    for r in range(reps):
        s = seed_base + r * 131
        m10, _, _ = grow_c9_mat(1024, cfg, s, uv_seeds[r])
        m5 = prefix_mat(m10, 1024, 512)
        m_pre = prefix_mat(m10, 1024, 256)
        m_ir5 = slice_mat(m10, 1024, 256, 512)
        m_ir10 = slice_mat(m10, 1024, 768, 1024)
        mats_1024.append(m10); mats_512.append(m5)
        mats_pre256.append(m_pre); mats_ir512.append(m_ir5); mats_ir1024.append(m_ir10)
        d32_l.append(xray_c9(32, uv_seeds[r], s + 1)["d_MM"])
        d256_l.append(xray_c9(256, m_pre, s + 2)["d_MM"])
        d512_l.append(xray_c9(512, m5, s + 3)["d_MM"])
        d1024_l.append(xray_c9(1024, m10, s + 4)["d_MM"])

    m9_512 = eval_mirror9_ensemble_c9(512, mats_512, seed_base + 5000)
    m9_1024 = eval_mirror9_ensemble_c9(1024, mats_1024, seed_base + 7000)
    m10_pre, p10_0 = eval_mirror10_ensemble_c9(256, mats_pre256, seed_base + 11000)
    m10_ir5, p10_1 = eval_mirror10_ensemble_c9(256, mats_ir512, seed_base + 13000)
    m10_ir10, p10_2 = eval_mirror10_ensemble_c9(256, mats_ir1024, seed_base + 15000)
    m11_pre, p11_0 = eval_mirror11_ensemble_c9(256, mats_pre256, seed_base + 17000)
    m11_ir5, p11_1 = eval_mirror11_ensemble_c9(256, mats_ir512, seed_base + 19000)
    m11_ir10, p11_2 = eval_mirror11_ensemble_c9(256, mats_ir1024, seed_base + 21000)

    out = {
        "name": tag, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "n_uv_seeds_dim_le_2": n_cert, "uv_summary": uv_summary,
        "d_32_uv": round(sum(d32_l) / reps, 4),
        "d_256": round(sum(d256_l) / reps, 4),
        "d_512": round(sum(d512_l) / reps, 4),
        "d_1024": round(sum(d1024_l) / reps, 4),
        "mirror9_512": m9_512, "mirror9_1024": m9_1024,
        "epoch_prefix_0_256": {"mirror10": m10_pre, "mirror11": m11_pre},
        "epoch_ir_256_512": {"mirror10": m10_ir5, "mirror11": m11_ir5},
        "epoch_ir_768_1024": {"mirror10": m10_ir10, "mirror11": m11_ir10},
        "max_sj4_purity": max(p10_0, p10_1, p10_2, p11_0, p11_1, p11_2),
    }
    print(
        f"  [UV1024] {tag:22s} | d={out['d_32_uv']:.2f}->{out['d_256']:.2f}->{out['d_512']:.2f}->{out['d_1024']:.2f} | "
        f"R1024={m9_1024['rg_matched']['mean_R_bulk']:+.3f}(G9={m9_1024['classification']['gate9_pass']}) | "
        f"lcF: pre={m10_pre['rg_matched']['comm_lc_frac']:.3f}(G10={m10_pre['classification']['gate10_pass']}) -> "
        f"ir512={m10_ir5['rg_matched']['comm_lc_frac']:.3f}(G10={m10_ir5['classification']['gate10_pass']}) -> "
        f"ir1024={m10_ir10['rg_matched']['comm_lc_frac']:.3f}(G10={m10_ir10['classification']['gate10_pass']}) | "
        f"G11: pre={m11_pre['classification']['gate11_pass']}->ir512={m11_ir5['classification']['gate11_pass']}->ir1024={m11_ir10['classification']['gate11_pass']}",
        flush=True,
    )
    return tag, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--slice", type=str, default="all")
    ap.add_argument("--uvthaw1024", action="store_true")
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    os.makedirs(CKPT_DIR, exist_ok=True)
    models = get_models()
    reps = 8

    if args.slice != "none":
        if args.slice == "all":
            lo, hi = 0, len(models)
        elif args.slice == "missing":
            lo, hi = 0, len(models)
        else:
            p = args.slice.split(":")
            lo, hi = int(p[0]), int(p[1])
        print(f"=== TRACK C-9C BLOCK C1 SLICE {args.slice} (11/11 UNDECA-GRAND-SLAM, N=512, reps={reps}) ===", flush=True)
        jobs = [(nm, fam, cfg, is_th, ev_ir, reps, sb)
                for idx, (nm, fam, cfg, is_th, ev_ir, sb) in enumerate(models)
                if lo <= idx < hi and (args.slice != "missing" or not os.path.isfile(os.path.join(CKPT_DIR, f"{nm}.json")))]
        with ProcessPoolExecutor(max_workers=2) as pool:
            for nm, res in pool.map(_worker_c9c, jobs):
                with open(os.path.join(CKPT_DIR, f"{nm}.json"), "w", encoding="utf-8") as f:
                    json.dump(res, f, indent=2, sort_keys=True)

    if args.uvthaw1024 or args.slice == "all":
        print("=== TRACK C-9C BLOCK C2 (Cov(4,4) UV->IR MEMORY ERASURE LADDER N=32->1024, reps=4) ===", flush=True)
        m_map = {nm: cfg for nm, _, cfg, _, _, _ in models}
        uv_jobs = [
            ("THAW1024_P7_DYAD",       m_map["P7_DU_DYAD_H033"],      4, 984000),
            ("THAW1024_C9_DYAD_RELLF", m_map["C9_DU_DYAD_RELLF"],     4, 986000),
            ("THAW1024_C8_LFRAC_M24",  m_map["C8_DU_LFRAC_H028_M24"], 4, 985000),
        ]
        uv_res = {}
        with ProcessPoolExecutor(max_workers=2) as pool:
            for tag, out in pool.map(_worker_uv1024, uv_jobs):
                uv_res[tag] = out
        with open(os.path.join(CKPT_DIR, "_block_c2_uv1024.json"), "w", encoding="utf-8") as f:
            json.dump(uv_res, f, indent=2, sort_keys=True)

    if args.merge or args.slice == "all":
        results = {}
        for nm, _, _, _, _, _ in models:
            p = os.path.join(CKPT_DIR, f"{nm}.json")
            assert os.path.isfile(p), f"Missing C-9C part: {p}"
            with open(p, "r", encoding="utf-8") as f:
                results[nm] = json.load(f)
        p_uv = os.path.join(CKPT_DIR, "_block_c2_uv1024.json")
        assert os.path.isfile(p_uv), f"Missing C-9C block C2: {p_uv}"
        with open(p_uv, "r", encoding="utf-8") as f:
            uv1024 = json.load(f)

        max_pur = max(v["max_sj_purity"] for v in results.values())
        max_pur4 = max(max(v["max_sj4_purity"] for v in results.values()),
                       max(v["max_sj4_purity"] for v in uv1024.values()))
        max_kg = max(
            max(v["mirror10"]["rg_matched"]["kg_residual"], v["mirror11"]["rg_matched"]["kg_residual"])
            for v in results.values()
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
        assert max_pur < 1e-4 and max_pur4 < 1e-4 and max_kg < 1e-10 and max_ac == 0.0

        eleven_of_eleven = [nm for nm, v in results.items() if v["gates_passed_11"] == 11]
        payload = {
            "module": "C9C_11of11_Undeca_Grand_Slam_And_UVThaw_N1024_V1",
            "date": "2026-12-26",
            "N_eval": 512,
            "reps": reps,
            "n_models": len(results),
            "eleven_of_eleven_models": eleven_of_eleven,
            "max_sj_purity": max_pur,
            "max_sj4_purity": max_pur4,
            "max_kg_residual": max_kg,
            "max_acausal_and_cross_comm": max_ac,
            "block_c1_11gate_models": results,
            "block_c2_cov44_uv_erasure_n1024": uv1024,
        }
        canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
        wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
        out_p = os.path.join(C9_DIR, "c9c_11of11_undeca_grand_slam_and_uvthaw_20261226.json")
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(wrapped, f, indent=2, sort_keys=True)
        print(f"\nC-9C MERGED | 11/11={eleven_of_eleven} | max_pur={max_pur:.2e} max_pur4={max_pur4:.2e} max_kg={max_kg:.2e} ac={max_ac} | sha256={wrapped['canonical_payload_sha256']}", flush=True)


if __name__ == "__main__":
    main()
