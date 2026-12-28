#!/usr/bin/env python3
"""Cosmogenesis Paper 9 (C-8 V1) — Track C-8D:
Block D1: Ricci-Cured Doubly-Unscaffolded Scaling through N = 2048 (64x volume, reps = 2)
  comparing REF_MINK4D_N2048, uncured P8_DU_SCALESEP_H028_N2048, and 3 C-8 Ricci-cured DU models
  (C8_DU_LFRAC_M24_N2048, C8_DU_LFRAC_M32_N2048, C8_DU_LLNORM_m35_N2048) with Mirror #9 at
  N=512/1024/2048, Brightwell-Gregory d_BG, 3-band diamonds, certified I_max, and Mirror #10!
Block D2: Completely Disjoint Fresh-Seed Replication (reps = 6, N = 512) across Mirrors #8, #9, #10!
Supports --part d1_0|d1_1|d1_2|d1_3|d1_4|d2 and --merge so EVERY call finishes in < 280s!
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C8_DIR = os.path.dirname(os.path.abspath(__file__))
if C8_DIR not in sys.path:
    sys.path.insert(0, C8_DIR)

from c8_common_20261226 import (
    LIB8, gen_mink, gen_kr3, prefix_mat, grow_c8_mat, xray_c8,
    eval_mirror8_c8, eval_mirror9_ensemble_c8, eval_mirror10_ensemble_c8,
    eval_3band_diamonds_c8, eval_imax_certified_c8,
)

CKPT_DIR = os.path.join(C8_DIR, "_c8d_parts")


def get_d1_specs():
    B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 24.0, "macro_w": 2.0, "beta_r2": 24.0}
    BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
    return [
        ("d1_0", "REF_MINK4D_N2048",           None, 870000),
        ("d1_1", "P8_DU_SCALESEP_H028_N2048",  {**BH28, "mode": 28, "p0": 0.28}, 872000),
        ("d1_2", "C8_DU_LFRAC_M24_N2048",      {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}, 874000),
        ("d1_3", "C8_DU_LFRAC_M32_N2048",      {**BH28, "mode": 37, "p0": 0.28, "k_r": 32.0, "extra_rg": 0.80}, 876000),
        ("d1_4", "C8_DU_LLNORM_m35_N2048",     {**B, "mode": 35, "p0": 0.50, "vol_pow": 0.20, "k_r": 0.020, "extra_rg": 1.85}, 878000),
    ]


def _grow_one_2048(args):
    cfg, seed = args
    t0 = time.time()
    if cfg is None:
        m20 = gen_mink(4, 2048, random.Random(seed))
        m10 = gen_mink(4, 1024, random.Random(seed + 1001))
        m5 = gen_mink(4, 512, random.Random(seed + 1002))
        m2 = gen_mink(4, 256, random.Random(seed + 1003))
        m128 = gen_mink(4, 128, random.Random(seed + 1004))
        m64 = gen_mink(4, 64, random.Random(seed + 1005))
        tr_end = 0.0
    else:
        m20, tr, _ = grow_c8_mat(2048, cfg, seed)
        m10 = prefix_mat(m20, 2048, 1024)
        m5 = prefix_mat(m20, 2048, 512)
        m2 = prefix_mat(m20, 2048, 256)
        m128 = prefix_mat(m20, 2048, 128)
        m64 = prefix_mat(m20, 2048, 64)
        tr_end = float(tr[2047])
    xrs = {
        "64": xray_c8(64, m64, seed + 1),
        "128": xray_c8(128, m128, seed + 2),
        "256": xray_c8(256, m2, seed + 3),
        "512": xray_c8(512, m5, seed + 4),
        "1024": xray_c8(1024, m10, seed + 5),
        "2048": xray_c8(2048, m20, seed + 6),
    }
    a20 = (ctypes.c_uint8 * (2048 * 2048)).from_buffer_copy(m20)
    g20 = (ctypes.c_double * 12)(); LIB8.eval_geodesic_vol_tau_c5(2048, a20, g20)
    b3_20 = eval_3band_diamonds_c8(2048, m20, seed + 29)
    return {
        "m20": m20, "m10": m10, "m5": m5, "m2": m2,
        "xrs": xrs, "d_BG_2048": float(g20[2]), "R2_BG_2048": float(g20[3]),
        "b3_20": b3_20, "tr_end": tr_end, "sec": round(time.time() - t0, 1),
    }


def run_d1_part(part_key: str):
    specs = {pk: (nm, cfg, sb) for pk, nm, cfg, sb in get_d1_specs()}
    assert part_key in specs, f"Unknown part {part_key}"
    name, cfg, sb = specs[part_key]
    reps = 2
    t0 = time.time()
    print(f"=== TRACK C-8D BLOCK D1 [{part_key}: {name}] (N=2048, reps={reps}) ===", flush=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(_grow_one_2048, [(cfg, sb + r * 211) for r in range(reps)]))

    mats_20 = [x["m20"] for x in rows]
    mats_10 = [x["m10"] for x in rows]
    mats_5 = [x["m5"] for x in rows]
    mats_2 = [x["m2"] for x in rows]

    m9_5 = eval_mirror9_ensemble_c8(512, mats_5, sb + 5000)
    m9_10 = eval_mirror9_ensemble_c8(1024, mats_10, sb + 7000)
    m9_20 = eval_mirror9_ensemble_c8(2048, mats_20, sb + 9000)
    m10_2, pur4 = eval_mirror10_ensemble_c8(256, mats_2, sb + 11000)
    imax_20, pur_im = eval_imax_certified_c8(2048, mats_20, 70, 220, sb + 13000)

    ckpts = {}
    for Ns in ("64", "128", "256", "512", "1024", "2048"):
        ckpts[Ns] = {
            k: round(sum(x["xrs"][Ns][k] for x in rows) / reps, 4)
            for k in ("d_MM", "h", "k_in", "min_frac", "rho")
        }
    bands_20 = {}
    for bk in ("small_20_44", "med_45_85", "macro_100_220"):
        vals = [x["b3_20"][bk]["mean_d"] for x in rows if x["b3_20"][bk]["mean_d"] is not None]
        bands_20[bk] = round(sum(vals) / len(vals), 4) if vals else None

    out = {
        "name": name, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "checkpoints": ckpts,
        "d_BG_2048": round(sum(x["d_BG_2048"] for x in rows) / reps, 4),
        "R2_BG_2048": round(sum(x["R2_BG_2048"] for x in rows) / reps, 4),
        "band_d_2048": bands_20,
        "imax_2048": imax_20,
        "mirror9_512": m9_5,
        "mirror9_1024": m9_10,
        "mirror9_2048": m9_20,
        "mirror10_256": m10_2,
        "trace_2048_mean": round(sum(x["tr_end"] for x in rows) / reps, 4),
        "max_sj_purity": pur_im,
        "max_sj4_purity": pur4,
    }
    os.makedirs(CKPT_DIR, exist_ok=True)
    with open(os.path.join(CKPT_DIR, f"{part_key}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    r5 = m9_5["rg_matched"]["mean_R_bulk"]
    r10 = m9_10["rg_matched"]["mean_R_bulk"]
    r20 = m9_20["rg_matched"]["mean_R_bulk"]
    print(
        f"  DONE {name:26s} | d={ckpts['512']['d_MM']:.2f}->{ckpts['1024']['d_MM']:.2f}->{ckpts['2048']['d_MM']:.2f} | "
        f"R={r5:+.3f}->{r10:+.3f}->{r20:+.3f}(G9_20={m9_20['classification']['gate9_pass']}) | "
        f"d20={bands_20['small_20_44']} d45={bands_20['med_45_85']} d100={bands_20['macro_100_220']} | "
        f"dBG={out['d_BG_2048']:.2f} | M10={m10_2['classification']['nearest_manifold']}(G10={m10_2['classification']['gate10_pass']}) ({out['runtime_s']:.1f}s)",
        flush=True,
    )


def _worker_d2(args):
    name, kind, cfg, reps, sb = args
    mats_5, mats_2 = [], []
    d5_l = []
    for r in range(reps):
        s = sb + r * 149
        if kind == "mink":
            m5 = gen_mink(4, 512, random.Random(s))
            m2 = gen_mink(4, 256, random.Random(s + 5000))
        elif kind == "kr3":
            m5 = gen_kr3(512, random.Random(s))
            m2 = gen_kr3(256, random.Random(s + 5000))
        else:
            m5, _, _ = grow_c8_mat(512, cfg, s)
            m2 = prefix_mat(m5, 512, 256)
        mats_5.append(m5); mats_2.append(m2)
        d5_l.append(xray_c8(512, m5, s + 1)["d_MM"])

    m8 = eval_mirror8_c8(mats_5, mats_2)
    m9 = eval_mirror9_ensemble_c8(512, mats_5, sb + 5000)
    m10, pur4 = eval_mirror10_ensemble_c8(256, mats_2, sb + 9000)
    res = {
        "name": name, "reps": reps, "d_512": round(sum(d5_l) / reps, 4),
        "mirror8": m8, "mirror9": m9, "mirror10": m10, "max_sj4_purity": pur4,
    }
    print(
        f"  [FRESH-6] {name:20s} | d={res['d_512']:.2f} | "
        f"M8={m8['classification']['nearest_combined']}(dBG={m8['geodesic_N512']['d_BG_bin']:.2f}) | "
        f"M9={m9['classification']['nearest_manifold']}(R={m9['rg_matched']['mean_R_bulk']:+.3f},H={m9['rg_matched']['huygens_ratio']:.2f},G9={m9['classification']['gate9_pass']}) | "
        f"M10={m10['classification']['nearest_manifold']}(lcF={m10['rg_matched']['comm_lc_frac']:.3f},G10={m10['classification']['gate10_pass']})",
        flush=True,
    )
    return name, res


def run_d2():
    B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
    BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
    BRG = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "c0": 0.40, "c_lo": 0.05, "c_hi": 4.0, "k_rho": 0.16, "k_r": 0.35, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
    specs = [
        ("MINK_4D_ctrl",       "mink", None),
        ("KR_3LYR_ctrl",       "kr3",  None),
        ("P6_DU_LIN",          "grow", {**B, "mode": 12, "p0": 0.33, "vol_pow": 2.0}),
        ("P8_DU_SCALESEP_H028","grow", {**BH28, "mode": 28, "p0": 0.28}),
        ("C8_DU_LFRAC_M18",    "grow", {**BH28, "mode": 37, "p0": 0.28, "k_r": 18.0, "extra_rg": 0.82}),
        ("C8_DU_LFRAC_M24",    "grow", {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}),
        ("C8_DU_MESORG_LFRAC", "grow", {**BRG, "mode": 38, "p0": 0.29, "extra_rg": 24.0, "vol_pow": 0.81}),
    ]
    reps = 6
    print(f"=== TRACK C-8D BLOCK D2: DISJOINT FRESH-SEED 10-MIRROR REPLICATION (N=512, reps={reps}) ===", flush=True)
    jobs = [(nm, kd, cfg, reps, 890000 + (i + 1) * 3000) for i, (nm, kd, cfg) in enumerate(specs)]
    out = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res in pool.map(_worker_d2, jobs):
            out[nm] = res
    os.makedirs(CKPT_DIR, exist_ok=True)
    with open(os.path.join(CKPT_DIR, "d2.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)


def merge_c8d():
    d1 = {}
    for pk, nm, _, _ in get_d1_specs():
        p = os.path.join(CKPT_DIR, f"{pk}.json")
        assert os.path.isfile(p), f"Missing C-8D part: {p}"
        with open(p, "r", encoding="utf-8") as f:
            d1[nm] = json.load(f)
    p2 = os.path.join(CKPT_DIR, "d2.json")
    assert os.path.isfile(p2), f"Missing C-8D part: {p2}"
    with open(p2, "r", encoding="utf-8") as f:
        d2 = json.load(f)

    max_pur = max(v["max_sj_purity"] for v in d1.values())
    max_pur4 = max(
        max(v["max_sj4_purity"] for v in d1.values()),
        max(v["max_sj4_purity"] for v in d2.values()),
    )
    max_kg = max(
        max(v["mirror10_256"]["rg_matched"]["kg_residual"] for v in d1.values()),
        max(v["mirror10"]["rg_matched"]["kg_residual"] for v in d2.values()),
    )
    max_ac = max(
        max(
            max(
                v["mirror9_512"]["rg_matched"]["acausal_leakage"],
                v["mirror9_1024"]["rg_matched"]["acausal_leakage"],
                v["mirror9_2048"]["rg_matched"]["acausal_leakage"],
                v["mirror10_256"]["rg_matched"]["acausal_E_leakage"],
            )
            for v in d1.values()
        ),
        max(
            max(
                v["mirror9"]["rg_matched"]["acausal_leakage"],
                v["mirror10"]["rg_matched"]["acausal_E_leakage"],
            )
            for v in d2.values()
        ),
    )
    assert max_pur < 1e-4 and max_pur4 < 1e-4 and max_kg < 1e-10 and max_ac == 0.0

    payload = {
        "module": "C8D_RicciCured_DU_N2048_And_Fresh_10Mirror_Replication_V1",
        "date": "2026-12-26",
        "max_sj_purity": max_pur,
        "max_sj4_purity": max_pur4,
        "max_kg_residual": max_kg,
        "max_acausal_leakage": max_ac,
        "block_d1_n2048_ricci_cure": d1,
        "block_d2_fresh_6rep_replication": d2,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C8_DIR, "c8d_ricci_cured_du_n2048_and_fresh_10mirror_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-8D MERGED | d1={len(d1)} d2={len(d2)} | max_pur={max_pur:.2e} max_pur4={max_pur4:.2e} max_kg={max_kg:.2e} ac={max_ac} | sha256={wrapped['canonical_payload_sha256']}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", type=str, default="none")
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.part.startswith("d1_"):
        run_d1_part(args.part)
    elif args.part == "d2":
        run_d2()
    elif args.part == "all":
        for pk, _, _, _ in get_d1_specs():
            run_d1_part(pk)
        run_d2()
        merge_c8d()
    if args.merge:
        merge_c8d()


if __name__ == "__main__":
    main()
