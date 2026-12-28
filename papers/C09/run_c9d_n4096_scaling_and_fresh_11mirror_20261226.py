#!/usr/bin/env python3
"""Cosmogenesis Paper 10 (C-9 V1) — Track C-9D:
Block D1: N = 2048 (64x volume, reps = 2) Multi-Rep Comparison (REF_MINK4D, uncured P8,
  Paper-9 absolute C8_DU_LFRAC_M24, Paper-10 scale-invariant C9_DU_RELLF_A, and Paper-10
  unclamped self-running C9_DU_RELLF_CSRG) with Mirror #9/#10/#11 & IR epoch [1792:2048]!
Block D2: WORLD'S FIRST DOUBLY-UNSCAFFOLDED N = 4096 (128x volume!) SCALING BENCHMARK:
  Direct head-to-head trajectories from N = 32 -> 4096 (nested checkpoints 64..4096,
  Mirror #9 at 512/1024/2048/4096, Brightwell-Gregory d_BG(4096), 3-band interior diamonds,
  and deep-IR [3840:4096] Mirror #10 & Mirror #11 AQFT audit!)
Block D3: Completely Disjoint Fresh-Seed Replication (reps = 6, N = 512) across ALL FOUR
  high-level Mirrors #8, #9, #10, #11!
Supports --part d1_0|d1_1|d2_0|d2_1|d2_2|d3 and --merge.
"""
from __future__ import annotations

import argparse
import ctypes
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
    LIB9, gen_mink, gen_kr3, prefix_mat, slice_mat, grow_c9_mat, xray_c9, r2_decomp_c9,
    eval_mirror8_c9, eval_mirror9_ensemble_c9, eval_mirror10_ensemble_c9, eval_mirror11_ensemble_c9,
    eval_3band_diamonds_c9, eval_imax_certified_c9,
)

CKPT_DIR = os.path.join(C9_DIR, "_c9d_parts")


def get_model_cfgs():
    BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
    return {
        "REF_MINK4D":          None,
        "P8_DU_SCALESEP_H028": {**BH28, "mode": 28, "p0": 0.28},
        "C8_DU_LFRAC_M24":     {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81},
        "C9_DU_RELLF_A":       {**BH28, "mode": 40, "p0": 0.32, "k_r": 3.4,  "extra_rg": 0.79},
        "C9_DU_RELLF_M20":     {**BH28, "mode": 40, "p0": 0.32, "k_r": 2.0,  "extra_rg": 0.80},
        "C9_DU_RELLF_CSRG":    {**BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0, "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74},
    }


def _grow_one_2048(args):
    cfg, seed = args
    t0 = time.time()
    if cfg is None:
        m20 = gen_mink(4, 2048, random.Random(seed))
        m10 = gen_mink(4, 1024, random.Random(seed + 1001))
        m5 = gen_mink(4, 512, random.Random(seed + 1002))
        m2 = gen_mink(4, 256, random.Random(seed + 1003))
        m_ir = gen_mink(4, 256, random.Random(seed + 1004))
        m128 = gen_mink(4, 128, random.Random(seed + 1005))
        m64 = gen_mink(4, 64, random.Random(seed + 1006))
        tr_end = 0.0
    else:
        m20, tr, _ = grow_c9_mat(2048, cfg, seed)
        m10 = prefix_mat(m20, 2048, 1024)
        m5 = prefix_mat(m20, 2048, 512)
        m2 = prefix_mat(m20, 2048, 256)
        m_ir = slice_mat(m20, 2048, 1792, 2048)
        m128 = prefix_mat(m20, 2048, 128)
        m64 = prefix_mat(m20, 2048, 64)
        tr_end = float(tr[2047])
    xrs = {
        "64": xray_c9(64, m64, seed + 1), "128": xray_c9(128, m128, seed + 2),
        "256": xray_c9(256, m2, seed + 3), "512": xray_c9(512, m5, seed + 4),
        "1024": xray_c9(1024, m10, seed + 5), "2048": xray_c9(2048, m20, seed + 6),
    }
    a20 = (ctypes.c_uint8 * (2048 * 2048)).from_buffer_copy(m20)
    g20 = (ctypes.c_double * 12)(); LIB9.eval_geodesic_vol_tau_c5(2048, a20, g20)
    b3_20 = eval_3band_diamonds_c9(2048, m20, seed + 29)
    return {
        "m20": m20, "m10": m10, "m5": m5, "m2": m2, "m_ir": m_ir,
        "xrs": xrs, "d_BG_2048": float(g20[2]), "R2_BG_2048": float(g20[3]),
        "b3_20": b3_20, "tr_end": tr_end, "sec": round(time.time() - t0, 1),
    }


def run_d1_model(tag: str, sb: int):
    cfgs = get_model_cfgs()
    cfg = cfgs[tag]
    name = f"{tag}_N2048"
    reps = 2
    t0 = time.time()
    print(f"=== TRACK C-9D BLOCK D1 [{name}] (N=2048, reps={reps}) ===", flush=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(_grow_one_2048, [(cfg, sb + r * 211) for r in range(reps)]))
    mats_20 = [x["m20"] for x in rows]; mats_10 = [x["m10"] for x in rows]
    mats_5 = [x["m5"] for x in rows]; mats_2 = [x["m2"] for x in rows]; mats_ir = [x["m_ir"] for x in rows]

    m9_5 = eval_mirror9_ensemble_c9(512, mats_5, sb + 5000)
    m9_10 = eval_mirror9_ensemble_c9(1024, mats_10, sb + 7000)
    m9_20 = eval_mirror9_ensemble_c9(2048, mats_20, sb + 9000)
    m10_2, p10_0 = eval_mirror10_ensemble_c9(256, mats_2, sb + 11000)
    m11_2, p11_0 = eval_mirror11_ensemble_c9(256, mats_2, sb + 13000)
    m10_ir, p10_1 = eval_mirror10_ensemble_c9(256, mats_ir, sb + 15000)
    m11_ir, p11_1 = eval_mirror11_ensemble_c9(256, mats_ir, sb + 17000)
    imax_20, pur_im = eval_imax_certified_c9(2048, mats_20, 70, 220, sb + 19000)

    ckpts = {Ns: {k: round(sum(x["xrs"][Ns][k] for x in rows) / reps, 4)
                  for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
             for Ns in ("64", "128", "256", "512", "1024", "2048")}
    bands_20 = {}
    for bk in ("small_20_44", "med_45_85", "macro_100_220"):
        vals = [x["b3_20"][bk]["mean_d"] for x in rows if x["b3_20"][bk]["mean_d"] is not None]
        bands_20[bk] = round(sum(vals) / len(vals), 4) if vals else None

    out = {
        "name": name, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "checkpoints": ckpts,
        "d_BG_2048": round(sum(x["d_BG_2048"] for x in rows) / reps, 4),
        "R2_BG_2048": round(sum(x["R2_BG_2048"] for x in rows) / reps, 4),
        "band_d_2048": bands_20, "imax_2048": imax_20,
        "mirror9_512": m9_5, "mirror9_1024": m9_10, "mirror9_2048": m9_20,
        "mirror10_256": m10_2, "mirror11_256": m11_2,
        "mirror10_ir1792_2048": m10_ir, "mirror11_ir1792_2048": m11_ir,
        "trace_2048_mean": round(sum(x["tr_end"] for x in rows) / reps, 4),
        "max_sj_purity": pur_im, "max_sj4_purity": max(p10_0, p11_0, p10_1, p11_1),
    }
    os.makedirs(CKPT_DIR, exist_ok=True)
    with open(os.path.join(CKPT_DIR, f"d1_{tag}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(
        f"  DONE D1 {name:26s} | d={ckpts['512']['d_MM']:.2f}->{ckpts['1024']['d_MM']:.2f}->{ckpts['2048']['d_MM']:.2f} | "
        f"R={m9_5['rg_matched']['mean_R_bulk']:+.3f}->{m9_10['rg_matched']['mean_R_bulk']:+.3f}->{m9_20['rg_matched']['mean_R_bulk']:+.3f}(G9_20={m9_20['classification']['gate9_pass']}) | "
        f"dBG={out['d_BG_2048']:.2f} | IR_G10={m10_ir['classification']['gate10_pass']} IR_G11={m11_ir['classification']['gate11_pass']} ({out['runtime_s']:.1f}s)",
        flush=True,
    )


def _worker_4096(args):
    tag, cfg, seed = args
    name = f"{tag}_N4096"
    t0 = time.time()
    print(f"  [START N=4096] {name} (seed={seed})...", flush=True)
    if cfg is None:
        m40 = gen_mink(4, 4096, random.Random(seed))
        m20 = gen_mink(4, 2048, random.Random(seed + 1001))
        m10 = gen_mink(4, 1024, random.Random(seed + 1002))
        m5 = gen_mink(4, 512, random.Random(seed + 1003))
        m2 = gen_mink(4, 256, random.Random(seed + 1004))
        m_ir = gen_mink(4, 256, random.Random(seed + 1005))
        m128 = gen_mink(4, 128, random.Random(seed + 1006))
        m64 = gen_mink(4, 64, random.Random(seed + 1007))
        m32 = gen_mink(4, 32, random.Random(seed + 1008))
        tr_ckpts = {"64": 0.0, "512": 0.0, "1024": 0.0, "2048": 0.0, "4096": 0.0}
    else:
        m40, tr, _ = grow_c9_mat(4096, cfg, seed)
        m20 = prefix_mat(m40, 4096, 2048)
        m10 = prefix_mat(m40, 4096, 1024)
        m5 = prefix_mat(m40, 4096, 512)
        m2 = prefix_mat(m40, 4096, 256)
        m_ir = slice_mat(m40, 4096, 3840, 4096)
        m128 = prefix_mat(m40, 4096, 128)
        m64 = prefix_mat(m40, 4096, 64)
        m32 = prefix_mat(m40, 4096, 32)
        tr_ckpts = {
            "64": round(tr[63], 4), "512": round(tr[511], 4), "1024": round(tr[1023], 4),
            "2048": round(tr[2047], 4), "4096": round(tr[4095], 4),
        }
    grow_sec = round(time.time() - t0, 1)

    xrs = {
        "32": xray_c9(32, m32, seed + 1), "64": xray_c9(64, m64, seed + 2),
        "128": xray_c9(128, m128, seed + 3), "256": xray_c9(256, m2, seed + 4),
        "512": xray_c9(512, m5, seed + 5), "1024": xray_c9(1024, m10, seed + 6),
        "2048": xray_c9(2048, m20, seed + 7), "4096": xray_c9(4096, m40, seed + 8),
    }
    alpha_32_4096 = round(math.log(max(1.0, xrs["4096"]["h"]) / max(1.0, xrs["32"]["h"])) / math.log(4096.0 / 32.0), 4)
    r2t = r2_decomp_c9(4096, m40, 0.25)
    eps_p = min(0.35, max(0.02, 0.55 / max(1.0, r2t["kbar"])))
    r2_40 = r2_decomp_c9(4096, m40, eps_p)

    a40 = (ctypes.c_uint8 * (4096 * 4096)).from_buffer_copy(m40)
    g40 = (ctypes.c_double * 12)(); LIB9.eval_geodesic_vol_tau_c5(4096, a40, g40)
    b3_40 = eval_3band_diamonds_c9(4096, m40, seed + 29)

    m9_5 = eval_mirror9_ensemble_c9(512, [m5], seed + 5000)
    m9_10 = eval_mirror9_ensemble_c9(1024, [m10], seed + 7000)
    m9_20 = eval_mirror9_ensemble_c9(2048, [m20], seed + 9000)
    m9_40 = eval_mirror9_ensemble_c9(4096, [m40], seed + 11000)
    m10_ir, p10 = eval_mirror10_ensemble_c9(256, [m_ir], seed + 13000)
    m11_ir, p11 = eval_mirror11_ensemble_c9(256, [m_ir], seed + 15000)

    out = {
        "name": name, "seed": seed, "grow_s": grow_sec, "runtime_s": round(time.time() - t0, 2),
        "checkpoints": {Ns: {k: round(xrs[Ns][k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")} for Ns in xrs},
        "alpha_h_32_4096": alpha_32_4096,
        "R2_phys_b_4096": round(r2_40["bulk"], 5),
        "d_BG_4096": round(float(g40[2]), 4),
        "R2_BG_4096": round(float(g40[3]), 4),
        "n_diamonds_bg_4096": round(float(g40[4]), 1),
        "band_d_4096": {bk: b3_40[bk]["mean_d"] for bk in b3_40},
        "trace_checkpoints": tr_ckpts,
        "mirror9_512": m9_5, "mirror9_1024": m9_10, "mirror9_2048": m9_20, "mirror9_4096": m9_40,
        "mirror10_ir3840_4096": m10_ir, "mirror11_ir3840_4096": m11_ir,
        "max_sj4_purity": max(p10, p11),
    }
    os.makedirs(CKPT_DIR, exist_ok=True)
    with open(os.path.join(CKPT_DIR, f"d2_{tag}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(
        f"  DONE N=4096 {name:24s} ({out['runtime_s']:.1f}s, grow={grow_sec}s) | "
        f"d={out['checkpoints']['512']['d_MM']:.2f}->{out['checkpoints']['2048']['d_MM']:.2f}->{out['checkpoints']['4096']['d_MM']:.2f} "
        f"alpha={alpha_32_4096:.3f} dBG={out['d_BG_4096']:.2f} | "
        f"R={m9_5['rg_matched']['mean_R_bulk']:+.2f}->{m9_10['rg_matched']['mean_R_bulk']:+.2f}->{m9_20['rg_matched']['mean_R_bulk']:+.2f}->{m9_40['rg_matched']['mean_R_bulk']:+.2f}"
        f"(G9_4096={m9_40['classification']['gate9_pass']}) | IR_G10={m10_ir['classification']['gate10_pass']} IR_G11={m11_ir['classification']['gate11_pass']}",
        flush=True,
    )
    return tag, out


def run_d2_batch(tags: list[str]):
    cfgs = get_model_cfgs()
    seed_map = {
        "REF_MINK4D": 970001, "P8_DU_SCALESEP_H028": 972001, "C8_DU_LFRAC_M24": 974001,
        "C9_DU_RELLF_A": 976001, "C9_DU_RELLF_CSRG": 978001,
    }
    print(f"=== TRACK C-9D BLOCK D2 N=4096 (128x VOLUME!) BATCH {tags} ===", flush=True)
    jobs = [(t, cfgs[t], seed_map[t]) for t in tags]
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(_worker_4096, jobs))


def _worker_d3(args):
    name, kind, cfg, reps, sb = args
    mats_5, mats_2, d5_l = [], [], []
    for r in range(reps):
        s = sb + r * 149
        if kind == "mink":
            m5 = gen_mink(4, 512, random.Random(s))
            m2 = gen_mink(4, 256, random.Random(s + 5000))
        elif kind == "kr3":
            m5 = gen_kr3(512, random.Random(s))
            m2 = gen_kr3(256, random.Random(s + 5000))
        else:
            m5, _, _ = grow_c9_mat(512, cfg, s)
            m2 = prefix_mat(m5, 512, 256)
        mats_5.append(m5); mats_2.append(m2)
        d5_l.append(xray_c9(512, m5, s + 1)["d_MM"])
    m8 = eval_mirror8_c9(mats_5, mats_2)
    m9 = eval_mirror9_ensemble_c9(512, mats_5, sb + 7000)
    m10, p10 = eval_mirror10_ensemble_c9(256, mats_2, sb + 11000)
    m11, p11 = eval_mirror11_ensemble_c9(256, mats_2, sb + 15000)
    g8 = (m8["classification"]["nearest_combined"] == "MINK_4D")
    g9 = bool(m9["classification"]["gate9_pass"])
    g10 = bool(m10["classification"]["gate10_pass"])
    g11 = bool(m11["classification"]["gate11_pass"])
    rec = {
        "name": name, "reps": reps, "d_512": round(sum(d5_l) / reps, 4),
        "mirror8": m8, "mirror9": m9, "mirror10": m10, "mirror11": m11,
        "high_mirrors_passed_4": int(g8) + int(g9) + int(g10) + int(g11),
        "G8": g8, "G9": g9, "G10": g10, "G11": g11,
        "max_sj4_purity": max(p10, p11),
    }
    print(
        f"  [D3 FRESH 6-rep {rec['high_mirrors_passed_4']}/4] {name:22s} | d={rec['d_512']:.2f} | "
        f"M8={g8}(dBG={m8['geodesic_N512']['d_BG_bin']:.2f}) M9={g9}(R={m9['rg_matched']['mean_R_bulk']:+.2f}) "
        f"M10={g10}(lcF={m10['rg_matched']['comm_lc_frac']:.3f}) M11={g11}(Tm={m11['rg_matched']['T_mod_diam']:.2f})",
        flush=True,
    )
    return name, rec


def run_d3():
    cfgs = get_model_cfgs()
    B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
    cfg_dyad_rellf = {**B, "mode": 42, "p0": 0.33, "vol_pow": 2.0, "k_r": 3.2, "extra_rg": 0.80}
    reps = 6
    print(f"=== TRACK C-9D BLOCK D3: DISJOINT 6-REP FRESH-SEED 4-MIRROR REPLICATION (#8,#9,#10,#11) ===", flush=True)
    jobs = [
        ("MINK_4D_ctrl",     "mink", None,                     reps, 990000),
        ("KR_3LYR_ctrl",     "kr3",  None,                     reps, 991000),
        ("C8_DU_LFRAC_M24",  "grow", cfgs["C8_DU_LFRAC_M24"],  reps, 992000),
        ("C9_DU_DYAD_RELLF", "grow", cfg_dyad_rellf,           reps, 995000),
        ("C9_DU_RELLF_A",    "grow", cfgs["C9_DU_RELLF_A"],    reps, 993000),
        ("C9_DU_RELLF_CSRG", "grow", cfgs["C9_DU_RELLF_CSRG"], reps, 994000),
    ]
    res = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, rec in pool.map(_worker_d3, jobs):
            res[nm] = rec
    os.makedirs(CKPT_DIR, exist_ok=True)
    with open(os.path.join(CKPT_DIR, "d3_fresh.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, sort_keys=True)


def merge_all():
    d1_tags = ["REF_MINK4D", "P8_DU_SCALESEP_H028", "C8_DU_LFRAC_M24", "C9_DU_RELLF_A", "C9_DU_RELLF_CSRG"]
    d1 = {}
    for t in d1_tags:
        p = os.path.join(CKPT_DIR, f"d1_{t}.json")
        if os.path.isfile(p):
            with open(p, "r", encoding="utf-8") as f:
                d1[f"{t}_N2048"] = json.load(f)
    d2_tags = ["REF_MINK4D", "P8_DU_SCALESEP_H028", "C8_DU_LFRAC_M24", "C9_DU_RELLF_CSRG"]
    d2 = {}
    for t in d2_tags:
        p = os.path.join(CKPT_DIR, f"d2_{t}.json")
        assert os.path.isfile(p), f"Missing N=4096 part: {p}"
        with open(p, "r", encoding="utf-8") as f:
            d2[f"{t}_N4096"] = json.load(f)
    with open(os.path.join(CKPT_DIR, "d3_fresh.json"), "r", encoding="utf-8") as f:
        d3 = json.load(f)

    max_pur = max([v.get("max_sj_purity", 0.0) for v in d1.values()] + [0.0])
    max_pur4 = max(
        [v["max_sj4_purity"] for v in d1.values()]
        + [v["max_sj4_purity"] for v in d2.values()]
        + [v["max_sj4_purity"] for v in d3.values()]
    )
    max_kg = max(
        [max(v["mirror10_ir3840_4096"]["rg_matched"]["kg_residual"], v["mirror11_ir3840_4096"]["rg_matched"]["kg_residual"]) for v in d2.values()]
        + [max(v["mirror10"]["rg_matched"]["kg_residual"], v["mirror11"]["rg_matched"]["kg_residual"]) for v in d3.values()]
    )
    max_ac = max(
        [max(v["mirror9_4096"]["rg_matched"]["acausal_leakage"], v["mirror10_ir3840_4096"]["rg_matched"]["acausal_E_leakage"],
             v["mirror11_ir3840_4096"]["rg_matched"]["acausal_E_leakage"], v["mirror11_ir3840_4096"]["rg_matched"]["max_comm_cross"]) for v in d2.values()]
        + [max(v["mirror9"]["rg_matched"]["acausal_leakage"], v["mirror10"]["rg_matched"]["acausal_E_leakage"],
               v["mirror11"]["rg_matched"]["acausal_E_leakage"], v["mirror11"]["rg_matched"]["max_comm_cross"]) for v in d3.values()]
    )
    assert max_pur < 1e-4 and max_pur4 < 1e-4 and max_kg < 1e-10 and max_ac == 0.0

    payload = {
        "module": "C9D_N2048_N4096_Scaling_And_Fresh_11Mirror_Replication_V1",
        "date": "2026-12-26",
        "max_sj_purity": max_pur,
        "max_sj4_purity": max_pur4,
        "max_kg_residual": max_kg,
        "max_acausal_and_cross_comm": max_ac,
        "block_d1_n2048_multirep": d1,
        "block_d2_n4096_128x_scaling": d2,
        "block_d3_fresh_6rep_4mirror": d3,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C9_DIR, "c9d_n4096_scaling_and_fresh_11mirror_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-9D MERGED | max_pur4={max_pur4:.2e} max_kg={max_kg:.2e} ac={max_ac} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']}", flush=True)


def run_d2_4096_step(tag: str, stop_n: int):
    cfgs = get_model_cfgs()
    seed_map = {
        "REF_MINK4D": 970001, "P8_DU_SCALESEP_H028": 972001, "C8_DU_LFRAC_M24": 974001,
        "C9_DU_RELLF_A": 976001, "C9_DU_RELLF_M20": 977001, "C9_DU_RELLF_CSRG": 978001,
    }
    cfg = cfgs[tag]
    seed = seed_map[tag]
    os.makedirs(CKPT_DIR, exist_ok=True)
    ck_file = os.path.join(CKPT_DIR, f"ck4096_{tag}.bin")
    ck_in = ck_file.encode("utf-8") if os.path.isfile(ck_file) else b""
    ck_out = ck_file.encode("utf-8") if stop_n < 4096 else b""
    seed_mat_32 = gen_mink(4, 32, random.Random(seed + 777))
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(seed_mat_32)
    out = (ctypes.c_uint8 * (4096 * 4096))() if stop_n == 4096 else None
    tr = (ctypes.c_double * 4096)()
    bs = (ctypes.c_double * 4)()
    t0 = time.time()
    print(f"  [N=4096 STEP] {tag} -> stop_n={stop_n} (resume={bool(ck_in)})...", flush=True)
    LIB9.grow_c9_trajectory_ckpt(
        4096, 32, s_arr,
        int(cfg["mode"]), int(cfg.get("fixed_d", 4)), int(cfg.get("pmin_mode", 4)), int(cfg.get("rg_mode", 0)),
        float(cfg.get("c0", 0.55)), float(cfg.get("c_lo", 0.05)), float(cfg.get("c_hi", 25.0)), float(cfg.get("eps_min", 0.04)),
        float(cfg.get("k_rho", 0.0)), float(cfg.get("k_r", 0.0)), float(cfg.get("extra_rg", 0.0)),
        float(cfg.get("w1", 0.22)), float(cfg.get("w2", 1.8)),
        float(cfg.get("vol_pow", 2.0)), float(cfg.get("macro_w", 2.0)), int(cfg.get("K_cand", 16)),
        float(cfg.get("p0", 0.33)), float(cfg.get("gamma_p", 0.0)), float(cfg.get("eta", 0.6)),
        float(cfg.get("beta_hom", 24.0)), float(cfg.get("beta_r2", 24.0)),
        seed, out, tr, bs, stop_n, ck_in, ck_out,
    )
    dt = round(time.time() - t0, 1)
    if stop_n < 4096:
        print(f"  [N=4096 CKPT SAVED] {tag} at n={stop_n} in {dt}s ({ck_file})", flush=True)
        return
    m40 = bytes(out)
    tr_list = [float(tr[i]) for i in range(4096)]
    if os.path.isfile(ck_file):
        os.remove(ck_file)
    # Full evaluation identical to _worker_4096
    name = f"{tag}_N4096"
    m20 = prefix_mat(m40, 4096, 2048); m10 = prefix_mat(m40, 4096, 1024)
    m5 = prefix_mat(m40, 4096, 512); m2 = prefix_mat(m40, 4096, 256)
    m_ir = slice_mat(m40, 4096, 3840, 4096)
    m128 = prefix_mat(m40, 4096, 128); m64 = prefix_mat(m40, 4096, 64); m32 = prefix_mat(m40, 4096, 32)
    tr_ckpts = {"64": round(tr_list[63], 4), "512": round(tr_list[511], 4), "1024": round(tr_list[1023], 4),
                "2048": round(tr_list[2047], 4), "4096": round(tr_list[4095], 4)}
    xrs = {
        "32": xray_c9(32, m32, seed + 1), "64": xray_c9(64, m64, seed + 2),
        "128": xray_c9(128, m128, seed + 3), "256": xray_c9(256, m2, seed + 4),
        "512": xray_c9(512, m5, seed + 5), "1024": xray_c9(1024, m10, seed + 6),
        "2048": xray_c9(2048, m20, seed + 7), "4096": xray_c9(4096, m40, seed + 8),
    }
    alpha_32_4096 = round(math.log(max(1.0, xrs["4096"]["h"]) / max(1.0, xrs["32"]["h"])) / math.log(4096.0 / 32.0), 4)
    r2t = r2_decomp_c9(4096, m40, 0.25)
    eps_p = min(0.35, max(0.02, 0.55 / max(1.0, r2t["kbar"])))
    r2_40 = r2_decomp_c9(4096, m40, eps_p)
    a40 = (ctypes.c_uint8 * (4096 * 4096)).from_buffer_copy(m40)
    g40 = (ctypes.c_double * 12)(); LIB9.eval_geodesic_vol_tau_c5(4096, a40, g40)
    b3_40 = eval_3band_diamonds_c9(4096, m40, seed + 29)
    m9_5 = eval_mirror9_ensemble_c9(512, [m5], seed + 5000)
    m9_10 = eval_mirror9_ensemble_c9(1024, [m10], seed + 7000)
    m9_20 = eval_mirror9_ensemble_c9(2048, [m20], seed + 9000)
    m9_40 = eval_mirror9_ensemble_c9(4096, [m40], seed + 11000)
    m10_ir, p10 = eval_mirror10_ensemble_c9(256, [m_ir], seed + 13000)
    m11_ir, p11 = eval_mirror11_ensemble_c9(256, [m_ir], seed + 15000)
    res = {
        "name": name, "seed": seed, "grow_s": dt, "runtime_s": round(time.time() - t0, 2),
        "checkpoints": {Ns: {k: round(xrs[Ns][k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")} for Ns in xrs},
        "alpha_h_32_4096": alpha_32_4096, "R2_phys_b_4096": round(r2_40["bulk"], 5),
        "d_BG_4096": round(float(g40[2]), 4), "R2_BG_4096": round(float(g40[3]), 4),
        "n_diamonds_bg_4096": round(float(g40[4]), 1),
        "band_d_4096": {bk: b3_40[bk]["mean_d"] for bk in b3_40},
        "trace_checkpoints": tr_ckpts,
        "mirror9_512": m9_5, "mirror9_1024": m9_10, "mirror9_2048": m9_20, "mirror9_4096": m9_40,
        "mirror10_ir3840_4096": m10_ir, "mirror11_ir3840_4096": m11_ir,
        "max_sj4_purity": max(p10, p11),
    }
    with open(os.path.join(CKPT_DIR, f"d2_{tag}.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, sort_keys=True)
    print(
        f"  DONE N=4096 {name:24s} (last_chunk={res['runtime_s']:.1f}s) | "
        f"d={res['checkpoints']['512']['d_MM']:.2f}->{res['checkpoints']['2048']['d_MM']:.2f}->{res['checkpoints']['4096']['d_MM']:.2f} "
        f"alpha={alpha_32_4096:.3f} dBG={res['d_BG_4096']:.2f} | "
        f"R={m9_5['rg_matched']['mean_R_bulk']:+.2f}->{m9_10['rg_matched']['mean_R_bulk']:+.2f}->{m9_20['rg_matched']['mean_R_bulk']:+.2f}->{m9_40['rg_matched']['mean_R_bulk']:+.2f}"
        f"(G9_4096={m9_40['classification']['gate9_pass']}) | IR_G10={m10_ir['classification']['gate10_pass']} IR_G11={m11_ir['classification']['gate11_pass']}",
        flush=True,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", type=str, default="none")
    ap.add_argument("--n4096-step", type=str, default="", help="TAG:STOP_N for chunked bit-exact N=4096")
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.n4096_step:
        tag, sn = args.n4096_step.split(":")
        run_d2_4096_step(tag, int(sn))
    if args.part == "d1_0":
        run_d1_model("REF_MINK4D", 960000)
        run_d1_model("P8_DU_SCALESEP_H028", 962000)
        run_d1_model("C8_DU_LFRAC_M24", 964000)
    elif args.part == "d1_1":
        run_d1_model("C9_DU_RELLF_A", 966000)
        run_d1_model("C9_DU_RELLF_CSRG", 968000)
    elif args.part == "d2_ref":
        run_d2_batch(["REF_MINK4D"])
    elif args.part == "d2_0":
        run_d2_batch(["P8_DU_SCALESEP_H028", "C8_DU_LFRAC_M24"])
    elif args.part == "d2_1":
        run_d2_batch(["C9_DU_RELLF_A", "C9_DU_RELLF_CSRG"])
    elif args.part == "d3":
        run_d3()
    if args.merge:
        merge_all()


if __name__ == "__main__":
    main()
