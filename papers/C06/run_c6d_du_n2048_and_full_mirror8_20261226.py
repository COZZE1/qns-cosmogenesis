#!/usr/bin/env python3
"""Cosmogenesis Paper 7 (C-6 V1) — Track C-6D:
Block D1 — WORLD'S FIRST 100% DOUBLY-UNSCAFFOLDED & 100% KERNEL-FREE PURE-ORDER N=32 -> 2048
           (64x VOLUME SPAN, ZERO BD_d, ZERO hardcoded 4!) SCALING:
  - REF_MINK4D_N2048 (reps=4, flat 4D continuum control)
  - DU_DYAD_H030_w20_N2048 (reps=2, 100% doubly-unscaffolded 1-param de Sitter dyadic!)
  - KF_DYAD_w20_f18_N2048 (reps=2, 100% kernel-free dyadic!)
  - DU_EXTPJ_w030_N2048 (reps=4, fast Rank-1 extensive global PJ scaling contrast!)
  All with RG-matched R2_phys_bulk(N=256..2048), M<=200 Golumbic dim>=3 super-diamonds, and N=2048 d_BG_bin!
Block D2 — COMPLETE MIRROR #7 + MIRROR #8 HEAD-TO-HEAD BENCHMARK (reps=6, N=512 & N=256):
  - 5 Controls (MINK_2D, MINK_3D, MINK_4D, MINK_5D, KR_3LYR)
  - 2 Paper-6 Linear-Bin Baselines (P6_KF_LIN_LOGPJ_022, P6_DU_LIN_H033_w22)
  - 5 Paper-7 Dyadic Champions (KF_DYAD_w20_f18, KF_DYAD_w22_f18, KF_DYAD_GEOCOH_w22_g04,
                                DU_DYAD_H030_w20, DU_DYAD_H033_w22)
Supports `--part {d1a,d1b,d2,merge,all}` for checkpointed execution on time-capped shells.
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

C6_DIR = os.path.dirname(os.path.abspath(__file__))
if C6_DIR not in sys.path:
    sys.path.insert(0, C6_DIR)

from c6_common_20261226 import (
    LIB6, M8_REFS, M8_SCALES, gen_mink, gen_kr3, inv_mm, structural_xray, prefix_mat,
    certify_poset_dim_le_2, extract_submat_from_pq,
    eval_exact_24_c6, xray_c6, r2_decomp_c6, eval_mirror7_c6, eval_mirror8_c6
)


def _grow_one_n2048(args):
    cfg, seed, rng_seed = args
    N_max = 2048
    if cfg.get("ref_mink_d"):
        rng = random.Random(rng_seed)
        return gen_mink(cfg["ref_mink_d"], N_max, rng)
    om = (ctypes.c_uint8 * (N_max * N_max))()
    ct = (ctypes.c_double * N_max)()
    bs = (ctypes.c_double * 4)()
    LIB6.grow_c6_trajectory(
        N_max, 0, None,
        cfg["mode"], 4, cfg.get("pmin_mode", 0), 0,
        0.73, 0.02, 2.50, 0.005, 0.0, 0.0, 0.0,
        cfg.get("w1", 0.20), cfg.get("w2", 1.8),
        2.0, 2.5, 16,
        cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), 0.6,
        cfg.get("beta_hom", 20.0), cfg.get("beta_r2", 24.0),
        seed, om, ct, bs,
    )
    return bytes(om)


def run_n2048_ensemble(name: str, cfg: dict, reps: int, seed_base: int, rng_seed: int) -> tuple[dict, float]:
    t_s = time.time()
    N_max = 2048
    scales = (32, 64, 128, 256, 512, 1024, 2048)
    jobs = [(cfg, seed_base + r * 1009, rng_seed + r * 31) for r in range(reps)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        mats = list(pool.map(_grow_one_n2048, jobs))

    rng = random.Random(rng_seed + 999)
    byN = {}
    hs = []
    r2_phys = {}
    r2_fix = {}
    for Ncur in scales:
        rs = irs = hs_c = ks_c = mfs = 0.0
        rp = {"all": 0.0, "bulk": 0.0, "boundary": 0.0, "eps_phys": 0.0}
        rf = {"all": 0.0, "bulk": 0.0, "boundary": 0.0}
        for rep in range(reps):
            if cfg.get("ref_mink_d"):
                mat = mats[rep] if Ncur == N_max else gen_mink(cfg["ref_mink_d"], Ncur, rng)
            else:
                mat = mats[rep] if Ncur == N_max else prefix_mat(mats[rep], N_max, Ncur)
            fx = xray_c6(Ncur, mat, seed_base + Ncur * 17 + rep)
            rs += fx["rho"]; irs += fx["ir50_d_MM"]; hs_c += fx["h"]; ks_c += fx["k_in"]; mfs += fx["min_frac"]
            if Ncur in (256, 512, 1024, 2048):
                df = r2_decomp_c6(Ncur, mat, 0.25)
                for kk in ("all", "bulk", "boundary"): rf[kk] += df[kk] / reps
                ep = min(0.45, max(0.015, 1.5 / max(1.0, df["kbar"])))
                dp = r2_decomp_c6(Ncur, mat, ep)
                for kk in ("all", "bulk", "boundary"): rp[kk] += dp[kk] / reps
                rp["eps_phys"] += ep / reps
        byN[f"N{Ncur}"] = {
            "d_MM": round(inv_mm(rs / reps), 3), "ir50_d_MM": round(irs / reps, 3),
            "h": round(hs_c / reps, 2), "k_in": round(ks_c / reps, 2), "min_frac": round(mfs / reps, 3),
        }
        hs.append(hs_c / reps)
        if Ncur in (256, 512, 1024, 2048):
            r2_fix[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rf.items()}
            r2_phys[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rp.items()}

    g_acc = [0.0] * 12
    imax_rows, imed_rows = [], []
    max_pur = 0.0
    for rep in range(reps):
        arr = (ctypes.c_uint8 * (N_max * N_max)).from_buffer_copy(mats[rep])
        og = (ctypes.c_double * 12)()
        LIB6.eval_geodesic_vol_tau_c5(N_max, arr, og)
        for i in range(12): g_acc[i] += float(og[i]) / reps

        max_out = 96
        op, oq, oM, od = (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_double * max_out)()
        nf = LIB6.catalog_diamonds_c5(N_max, arr, 20, 200, max_out, seed_base + 7700 + rep * 37, op, oq, oM, od)
        best_max = None; best_med = None
        for idx in range(nf):
            M = int(oM[idx]); p = int(op[idx]); q = int(oq[idx])
            if best_max is None or M > best_max[0]: best_max = (M, p, q)
            if 50 <= M <= 100:
                dist = abs(M - 75)
                if best_med is None or dist < best_med[0]: best_med = (dist, M, p, q)
        if best_med is None:
            nf2 = LIB6.catalog_diamonds_c5(N_max, arr, 50, 100, 16, seed_base + 7900 + rep * 19, op, oq, oM, od)
            for idx in range(nf2):
                M = int(oM[idx]); p = int(op[idx]); q = int(oq[idx])
                dist = abs(M - 75)
                if best_med is None or dist < best_med[0]: best_med = (dist, M, p, q)

        for tag, cand, bkt in (("max", best_max, imax_rows), ("med", best_med, imed_rows)):
            if cand is None: continue
            p_c, q_c = (cand[1], cand[2]) if tag == "max" else (cand[2], cand[3])
            M, sub, _ = extract_submat_from_pq(N_max, mats[rep], p_c, q_c)
            xr = structural_xray(M, sub)
            if M > 128:
                fut_sub = [0] * M
                for ii in range(M):
                    for jj in range(ii + 1, M):
                        if sub[ii * M + jj]: fut_sub[ii] |= (1 << jj)
                is2, _ = certify_poset_dim_le_2(M, fut_sub)
                d3f = not is2
            else:
                d3f = bool(xr["dim_ge_3"])
            m24, pur = eval_exact_24_c6(M, sub, seed_base + 8800 + rep * 2 + (0 if tag == "max" else 1))
            max_pur = max(max_pur, pur)
            bkt.append({"M": M, "d_MM": xr["d_MM"], "r2": m24["R2_bd4_025"], "see_m": m24["SEE_C_mid50_perN"], "dim3": d3f})

    def agg(b):
        if not b: return {"n_valid": 0}
        s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ("M", "d_MM", "r2", "see_m")}
        s["n_valid"] = len(b)
        s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
        return s

    alp = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(2048.0 / 32.0)
    res = {
        "reps": reps,
        **byN,
        "alpha_32_2048": round(alp, 3),
        "drift_64_2048": round(byN["N2048"]["d_MM"] - byN["N64"]["d_MM"], 3),
        "drift_512_2048": round(byN["N2048"]["d_MM"] - byN["N512"]["d_MM"], 3),
        "r2_fixed_025": r2_fix,
        "r2_rg_matched": r2_phys,
        "n2048_I_max": agg(imax_rows),
        "n2048_I_med": agg(imed_rows),
        "mirror8_geodesic_N2048": {
            "d_BG_all": round(g_acc[0], 3), "R2_BG_all": round(g_acc[1], 4),
            "d_BG_bin": round(g_acc[2], 3), "R2_BG_bin": round(g_acc[3], 4),
            "n_diamonds_tau3": round(g_acc[4], 1), "max_tau": round(g_acc[5], 2),
            "mean_V_by_tau3_8": [round(g_acc[6 + j], 2) for j in range(6)],
        },
        "runtime_seconds": round(time.time() - t_s, 2),
    }
    im = res["n2048_I_max"]; imd = res["n2048_I_med"]
    print(f"  [{name:26s}] reps={reps} d(64->512->1024->2048)={byN['N64']['d_MM']:.2f}->{byN['N512']['d_MM']:.2f}->{byN['N1024']['d_MM']:.2f}->{byN['N2048']['d_MM']:.2f} | alp={alp:.3f} | R2p_b(2048)={r2_phys['N2048']['bulk']:.4f} | dBG={res['mirror8_geodesic_N2048']['d_BG_bin']:.3f}(R2={res['mirror8_geodesic_N2048']['R2_BG_bin']:.3f},n={res['mirror8_geodesic_N2048']['n_diamonds_tau3']:.0f}) | Imax={im.get('n_valid',0)}/{reps}(M={im.get('M',0):.0f},d={im.get('d_MM',0):.3f},d3={im.get('dim_ge_3','0/0')}) | {time.time()-t_s:.1f}s", flush=True)
    return res, max_pur


def _worker_d2(args):
    name, cfg, reps, seed_base, rng_seed = args
    rng = random.Random(rng_seed)
    t_s = time.time()
    m512, m256 = [], []
    d512_s = 0.0
    for r in range(reps):
        if cfg.get("ctrl") == "MINK":
            mb5 = gen_mink(cfg["d"], 512, rng)
            mb2 = gen_mink(cfg["d"], 256, rng)
        elif cfg.get("ctrl") == "KR3":
            mb5 = gen_kr3(512, rng)
            mb2 = gen_kr3(256, rng)
        else:
            om = (ctypes.c_uint8 * (512 * 512))(); ct = (ctypes.c_double * 512)(); bs = (ctypes.c_double * 4)()
            LIB6.grow_c6_trajectory(
                512, 0, None,
                cfg["mode"], 4, cfg.get("pmin_mode", 0), 0,
                0.73, 0.02, 2.50, 0.005, 0.0, 0.0, 0.0,
                cfg.get("w1", 0.20), cfg.get("w2", 1.8),
                2.0, 2.5, 16,
                cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), 0.6,
                cfg.get("beta_hom", 20.0), cfg.get("beta_r2", 24.0),
                seed_base + r * 1009, om, ct, bs,
            )
            mb5 = bytes(om)
            mb2 = prefix_mat(mb5, 512, 256)
        m512.append(mb5); m256.append(mb2)
        d512_s += xray_c6(512, mb5, seed_base + r)["rho"] / reps

    m8 = eval_mirror8_c6(m512, m256)
    m7, pur7 = eval_mirror7_c6(m256, seed_base + 5000)
    res = {
        "d_MM_512": round(inv_mm(d512_s), 3),
        "mirror7_nearest": m7["nearest_manifold"],
        "mirror7_d4": m7["distances"]["MINK_4D"],
        **m8,
    }
    cls = m8["classification"]
    g = m8["geodesic_N512"]; w = m8["pj_weyl_N256"]
    print(f"  [{name:26s}] d512={res['d_MM_512']:.3f} | dBG={g['d_BG_bin']:.3f}(R2={g['R2_BG_bin']:.3f},n={g['n_diamonds_tau3']:.0f}) | gam={w['gamma_Weyl']:.4f} H={w['norm_spec_entropy']:.4f} EPJ={w['E_PJ_global']:.2f} | M7={m7['nearest_manifold']} | M8={cls['nearest_combined']}(d4={cls['distances_combined']['MINK_4D']:.3f},d3={cls['distances_combined']['MINK_3D']:.3f}) W8B={cls['nearest_weyl_only']} | {time.time()-t_s:.1f}s", flush=True)
    return name, res, pur7


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("d1a", "d1b", "d2", "merge", "all"), default="all")
    args = ap.parse_args()

    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6, "c0": 0.73, "rg_mode": 0}
    p_d1a = os.path.join(C6_DIR, "_tmp_c6d_d1a.json")
    p_d1b = os.path.join(C6_DIR, "_tmp_c6d_d1b.json")
    p_d2  = os.path.join(C6_DIR, "_tmp_c6d_d2.json")

    if args.part in ("d1a", "all"):
        print("==================== TRACK C-6D PART D1A: REF_MINK4D (reps=4) & DU_DYAD_H033_w22 (reps=2) AT N=2048 ====================", flush=True)
        out = {}; mp = 0.0
        for nm, cfg, reps, sb, rs in [
            ("REF_MINK4D_N2048",      {"ref_mink_d": 4}, 4, 641000, 20266401),
            ("DU_DYAD_H033_w22_N2048",{**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}, 2, 642000, 20266402),
        ]:
            r, p = run_n2048_ensemble(nm, cfg, reps, sb, rs)
            out[nm] = r; mp = max(mp, p)
        with open(p_d1a, "w", encoding="utf-8") as f:
            json.dump({"models": out, "max_sj_purity": mp}, f, indent=2, sort_keys=True)
        print(f"SAVED D1A checkpoint: {p_d1a} (max_pur={mp:.2e})", flush=True)

    if args.part in ("d1b", "all"):
        print("==================== TRACK C-6D PART D1B: KF_DYAD_w22_f18 (reps=2) & DU_EXTPJ_w030 (reps=4) AT N=2048 ====================", flush=True)
        out = {}; mp = 0.0
        for nm, cfg, reps, sb, rs in [
            ("KF_DYAD_w22_f18_N2048", {**BASE, "mode": 15, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}, 2, 643000, 20266403),
            ("DU_EXTPJ_w030_N2048",   {**BASE, "mode": 16, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0,  "w1": 0.030, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}, 4, 644000, 20266404),
        ]:
            r, p = run_n2048_ensemble(nm, cfg, reps, sb, rs)
            out[nm] = r; mp = max(mp, p)
        with open(p_d1b, "w", encoding="utf-8") as f:
            json.dump({"models": out, "max_sj_purity": mp}, f, indent=2, sort_keys=True)
        print(f"SAVED D1B checkpoint: {p_d1b} (max_pur={mp:.2e})", flush=True)

    if args.part in ("d2", "all"):
        reps_d2 = 6
        print(f"==================== TRACK C-6D PART D2: MIRROR #7 + #8 HEAD-TO-HEAD BENCHMARK (12 ensembles, reps={reps_d2}, 2 cores) ====================", flush=True)
        specs = [
            ("MINK_2D",                {"ctrl": "MINK", "d": 2}),
            ("MINK_3D",                {"ctrl": "MINK", "d": 3}),
            ("MINK_4D",                {"ctrl": "MINK", "d": 4}),
            ("MINK_5D",                {"ctrl": "MINK", "d": 5}),
            ("KR_3LYR",                {"ctrl": "KR3"}),
            ("P6_KF_LIN_LOGPJ_022",    {**BASE, "mode": 12, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
            ("P6_DU_LIN_H033_w22",     {**BASE, "mode": 12, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0,  "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
            ("KF_DYAD_w20_f18",        {**BASE, "mode": 15, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.20, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
            ("KF_DYAD_w21_f18",        {**BASE, "mode": 15, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.21, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
            ("KF_DYAD_w22_f18",        {**BASE, "mode": 15, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
            ("DU_DYAD_H028_w20",       {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.28, "gamma_p": 0.0,  "w1": 0.20, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
            ("DU_DYAD_H033_w22",       {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0,  "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ]
        jobs = [(nm, cfg, reps_d2, 646000 + i * 2000, 20266461 + i * 71) for i, (nm, cfg) in enumerate(specs)]
        out = {}; mp = 0.0
        with ProcessPoolExecutor(max_workers=2) as pool:
            for nm, res, p in pool.map(_worker_d2, jobs):
                out[nm] = res; mp = max(mp, p)
        with open(p_d2, "w", encoding="utf-8") as f:
            json.dump({"reps": reps_d2, "models": out, "max_sj_purity": mp}, f, indent=2, sort_keys=True)
        print(f"SAVED D2 checkpoint: {p_d2} (max_pur={mp:.2e})", flush=True)

    if args.part in ("merge", "all"):
        with open(p_d1a, "r", encoding="utf-8") as f: j1a = json.load(f)
        with open(p_d1b, "r", encoding="utf-8") as f: j1b = json.load(f)
        with open(p_d2,  "r", encoding="utf-8") as f: j2  = json.load(f)
        block_d1 = {**j1a["models"], **j1b["models"]}
        max_pur = max(j1a["max_sj_purity"], j1b["max_sj_purity"], j2["max_sj_purity"])
        payload = {
            "module": "C6D_PureOrder_DU_N2048_And_Mirror8_HeadToHead_V1",
            "date": "2026-12-26",
            "max_sj_purity": max_pur,
            "frozen_m8_refs": M8_REFS,
            "frozen_m8_scales": [round(x, 6) for x in M8_SCALES],
            "block_d1_du_n2048_scaling": block_d1,
            "block_d2_mirror8_head_to_head": {
                "reps": j2["reps"],
                "ensembles": j2["models"],
            },
        }
        canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
        wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
        out_p = os.path.join(C6_DIR, "c6d_du_n2048_and_full_mirror8_20261226.json")
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(wrapped, f, indent=2, sort_keys=True)
        for tp in (p_d1a, p_d1b, p_d2):
            if os.path.exists(tp):
                os.remove(tp)
        print(f"\nC-6D MERGE COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']}", flush=True)


if __name__ == "__main__":
    main()
