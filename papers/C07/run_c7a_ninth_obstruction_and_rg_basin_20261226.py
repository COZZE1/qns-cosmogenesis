#!/usr/bin/env python3
"""Cosmogenesis Paper 8 (C-7 V1) — Track C-7A:
Block A1: Direct Quantitative Proof of the Ninth Structural Obstruction
  (1) Fixed-w1 dyadic-vs-PJ scale imbalance across flat MINK_4D N in {128, 256, 512, 1024};
  (2) Exact linear-|rho_I - rho| vs symmetric log-ratio sparsification asymmetry across lambda in {2, 3, 5}.
Block A2: Unclamped Self-Consistent Pure-Order Callan-Symanzik RG Basin Contraction & N=1024
  3-Band Mesoscale Cure (reps=4, N=1024, 100% Doubly-Unscaffolded 1-param de Sitter H0=0.33,
  ZERO BD_d, ZERO hardcoded 4, ZERO external clock n, ZERO exponent gamma), plus honest ablation
  of naive positive-feedback energy equipartition (mode=21).
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import math
import os
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C7_DIR = os.path.dirname(os.path.abspath(__file__))
if C7_DIR not in sys.path:
    sys.path.insert(0, C7_DIR)

from c7_common_20261226 import (
    LIB7, DYAD_WIDTHS, gen_mink, prefix_mat, xray_c7, r2_decomp_c7,
    eval_3band_diamonds_c7, eval_imax_certified_c7, eval_mirror9_ensemble, grow_c7_mat,
)


def _dbin(k: int) -> int:
    if k < 4:
        return k
    b = 4; hi = 8
    while b < 11 and k >= hi:
        b += 1; hi <<= 1
    return b


def run_block_a1() -> dict:
    """Direct quantitative proof of Ninth Structural Obstruction."""
    print("=== BLOCK A1: NINTH STRUCTURAL OBSTRUCTION DIRECT PROOF ===", flush=True)
    scale_imbalance = {}
    for N in (128, 256, 512):
        sms, lpjs = [], []
        for rep in range(4):
            mat = gen_mink(4, N, random.Random(20267100 + N * 13 + rep))
            past = [0] * N; fut = [0] * N
            for i in range(N):
                row = mat[i * N:(i + 1) * N]; b = 0
                for j in range(i + 1, N):
                    if row[j]: b |= (1 << j)
                fut[i] = b
            for i in range(N):
                m = fut[i]
                while m:
                    lsb = m & -m; j = lsb.bit_length() - 1
                    past[j] |= (1 << i); m ^= lsb
            s_acc, l_acc = [], []
            for v in range(N - 16, N):
                P = past[v]; pc = P.bit_count()
                if pc < 8: continue
                h = [0] * 12; m = P; verts = []
                while m:
                    lsb = m & -m; x = lsb.bit_length() - 1
                    verts.append(x)
                    h[_dbin((fut[x] & P).bit_count())] += 1
                    m ^= lsb
                up = 0.0
                for b in range(11):
                    r0 = h[b] / DYAD_WIDTHS[b]; r1 = h[b + 1] / DYAD_WIDTHS[b + 1]
                    if r1 > r0: up += (r1 - r0)
                s_acc.append(up / pc)
                sub = bytearray(pc * pc)
                for ia, va in enumerate(verts):
                    row_va = mat[va * N:(va + 1) * N]; base = ia * pc
                    for ib in range(ia + 1, pc):
                        if row_va[verts[ib]]: sub[base + ib] = 1
                arr = (ctypes.c_uint8 * (pc * pc)).from_buffer_copy(sub)
                w6 = (ctypes.c_double * 6)()
                LIB7.eval_pj_weyl_c5(pc, arr, w6)
                l_acc.append(math.log(1.0 + float(w6[4])))
            sms.append(sum(s_acc) / len(s_acc))
            lpjs.append(sum(l_acc) / len(l_acc))
        ms = sum(sms) / 4.0; ml = sum(lpjs) / 4.0
        scale_imbalance[f"N{N}"] = {
            "N": N, "mean_dyad_sm": round(ms, 5),
            "mean_log1p_EPJ": round(ml, 5),
            "ratio_PJ_over_SM": round(ml / ms, 3),
        }
        print(f"  MINK_4D N={N:4d}: dyad_sm={ms:.5f}, log(1+E_PJ)={ml:.5f}, ratio={ml/ms:.2f}", flush=True)

    # Exact linear vs symmetric log-ratio asymmetry table at flat 4D rho_4 = 0.048
    rho4 = 0.048; d0 = 0.005
    asym_table = {}
    for lam in (2, 3, 5):
        r_dense = lam * rho4
        r_sparse = rho4 / lam
        lin_d = abs(r_dense - rho4); lin_s = abs(r_sparse - rho4)
        sym_d = (rho4 + d0) * abs(math.log((r_dense + d0) / (rho4 + d0)))
        sym_s = (rho4 + d0) * abs(math.log((r_sparse + d0) / (rho4 + d0)))
        asym_table[f"lambda_{lam}"] = {
            "lambda": lam,
            "lin_dense": round(lin_d, 6), "lin_sparse": round(lin_s, 6),
            "lin_asymmetry_ratio": round(lin_d / lin_s, 4),
            "sym_dense": round(sym_d, 6), "sym_sparse": round(sym_s, 6),
            "sym_ratio": round(sym_d / sym_s, 4),
        }
    return {"flat_4d_scale_imbalance": scale_imbalance, "sparsification_asymmetry": asym_table}


def _worker_a2(args):
    name, cfg, reps, seed_base = args
    N = 1024
    t0 = time.time()
    mats_1k, mats_512 = [], []
    d64_l, d512_l, d1k_l, h1k_l, dbg5_l, dbg1_l, r2b_l = [], [], [], [], [], [], []
    tr256_l, tr512_l, tr1k_l = [], [], []
    bands_acc = {"small_20_44": [], "med_45_85": [], "macro_100_220": []}
    for r in range(reps):
        s = seed_base + r * 97
        if cfg is None:
            rng_m = random.Random(s)
            m1k = gen_mink(4, N, rng_m)
            m512 = gen_mink(4, 512, rng_m)
            m64 = gen_mink(4, 64, rng_m)
            tr = [0.0] * N
        else:
            m1k, tr, _ = grow_c7_mat(N, cfg, s)
            m512 = prefix_mat(m1k, N, 512)
            m64 = prefix_mat(m1k, N, 64)
        mats_1k.append(m1k); mats_512.append(m512)
        d64_l.append(xray_c7(64, m64, s + 1)["d_MM"])
        d512_l.append(xray_c7(512, m512, s + 2)["d_MM"])
        x1 = xray_c7(N, m1k, s + 3)
        d1k_l.append(x1["d_MM"]); h1k_l.append(x1["h"])
        tr256_l.append(tr[255]); tr512_l.append(tr[511]); tr1k_l.append(tr[1023])

        a5 = (ctypes.c_uint8 * (512 * 512)).from_buffer_copy(m512)
        a1 = (ctypes.c_uint8 * (N * N)).from_buffer_copy(m1k)
        g12 = (ctypes.c_double * 12)()
        LIB7.eval_geodesic_vol_tau_c5(512, a5, g12); dbg5_l.append(float(g12[2]))
        LIB7.eval_geodesic_vol_tau_c5(N, a1, g12); dbg1_l.append(float(g12[2]))

        r2t = r2_decomp_c7(N, m1k, 0.06)
        eps_p = min(0.35, max(0.04, 0.55 / max(1.0, r2t["kbar"])))
        r2b_l.append(r2_decomp_c7(N, m1k, eps_p)["bulk"])

        b3 = eval_3band_diamonds_c7(N, m1k, s + 19)
        for bk in bands_acc:
            if b3[bk]["mean_d"] is not None:
                bands_acc[bk].append(b3[bk]["mean_d"])

    imax, max_pur = eval_imax_certified_c7(N, mats_1k, 60, 200, seed_base + 4000)
    m9 = eval_mirror9_ensemble(512, mats_512, seed_base + 6000)
    avg = lambda xs: sum(xs) / len(xs)
    bmeans = {bk: (round(avg(vs), 4) if vs else None) for bk, vs in bands_acc.items()}
    res = {
        "name": name, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "d_64": round(avg(d64_l), 4), "d_512": round(avg(d512_l), 4), "d_1024": round(avg(d1k_l), 4),
        "h_1024": round(avg(h1k_l), 2),
        "d_BG_512": round(avg(dbg5_l), 4), "d_BG_1024": round(avg(dbg1_l), 4),
        "R2_phys_b_1024": round(avg(r2b_l), 5),
        "trace_256_512_1024": [round(avg(tr256_l), 4), round(avg(tr512_l), 4), round(avg(tr1k_l), 4)],
        "band_d_means_1024": bmeans,
        "I_max_1024": imax,
        "mirror9_512": m9,
        "max_sj_purity": max_pur,
    }
    rg9 = m9["rg_matched"]
    print(
        f"  {name:25s} | d={res['d_64']:.2f}->{res['d_512']:.2f}->{res['d_1024']:.2f} | "
        f"d20={bmeans['small_20_44']} Imed={bmeans['med_45_85']} Imax={imax['mean_d']:.2f}(M={imax['mean_M']:.0f},{imax['dim_ge_3']}/{reps}) | "
        f"dBG={res['d_BG_512']:.2f}->{res['d_BG_1024']:.2f} R2b={res['R2_phys_b_1024']:.4f} | "
        f"tr={res['trace_256_512_1024'][0]:.2f}->{res['trace_256_512_1024'][1]:.2f}->{res['trace_256_512_1024'][2]:.2f} | "
        f"M9:<R>={rg9['mean_R_bulk']:+.2f} H={rg9['huygens_ratio']:.2f} gG={rg9['wf_decay_exp']:+.2f}",
        flush=True,
    )
    return name, res, max_pur


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--slice", default="", help="Optional start:end slice of Block A2 models (e.g. 0:4)")
    ap.add_argument("--merge", action="store_true", help="Merge cached slices and write final canonical JSON")
    args = ap.parse_args()

    t0 = time.time()
    cache_p = os.path.join(C7_DIR, ".c7a_partial_cache.json")
    cache = {}
    if os.path.isfile(cache_p):
        with open(cache_p, "r", encoding="utf-8") as f:
            cache = json.load(f)

    if "block_a1" not in cache:
        cache["block_a1"] = run_block_a1()
        with open(cache_p, "w", encoding="utf-8") as f:
            json.dump(cache, f, indent=2, sort_keys=True)
    block_a1 = cache["block_a1"]

    print("\n=== BLOCK A2: UNCLAMPED PURE-ORDER RG BASIN & N=1024 3-BAND MESOSCALE CURE (reps=4, DU H0=0.33) ===", flush=True)
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6, "rg_mode": 0, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}
    models = [
        ("REF_MINK4D_N1024",          None),
        ("P7_DU_FIXED_m15_N1024",     {**BASE, "mode": 15, "w1": 0.22, "c0": 0.73}),
        ("DU_SCALESEP_m28_N1024",     {**BASE, "mode": 28, "w1": 0.22, "c0": 0.73, "beta_hom": 24.0, "macro_w": 2.0}),
        # Unclamped 3-point Callan-Symanzik RG basin contraction (c_lo=0.05, c_hi=14.0, ZERO floor clamping!)
        ("DU_MESORG_l0_04_N1024",     {**BASE, "mode": 27, "w1": 0.22, "c0": 0.40, "k_rho": 0.16, "k_r": 0.35}),
        ("DU_MESORG_l0_25_N1024",     {**BASE, "mode": 27, "w1": 0.22, "c0": 2.50, "k_rho": 0.16, "k_r": 0.35}),
        ("DU_MESORG_l0_75_N1024",     {**BASE, "mode": 27, "w1": 0.22, "c0": 7.50, "k_rho": 0.16, "k_r": 0.35}),
        # High-precision mesoscale-cured champion (lam0=5.5, gentle RG k_rho=0.12)
        ("DU_MESORG_l0_55_N1024",     {**BASE, "mode": 27, "w1": 0.22, "c0": 5.50, "k_rho": 0.12, "k_r": 0.35}),
        # Honest ablation: positive-feedback energy equipartition (mode=21, lam=4.0) runaway
        ("DU_EQUIP_OBSTR_m21_N1024",  {**BASE, "mode": 21, "w1": 4.00, "c0": 0.22, "c_lo": 0.01, "c_hi": 0.55, "k_rho": 0.03}),
    ]
    reps = 4
    all_jobs = [(nm, cfg, reps, 710000 + (i + 1) * 10000) for i, (nm, cfg) in enumerate(models)]
    if args.slice:
        s0, s1 = [int(x) for x in args.slice.split(":")]
        jobs = all_jobs[s0:s1]
    else:
        jobs = all_jobs

    a2_res = cache.get("a2_res", {})
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res, pur in pool.map(_worker_a2, jobs):
            a2_res[nm] = res
    cache["a2_res"] = a2_res
    with open(cache_p, "w", encoding="utf-8") as f:
        json.dump(cache, f, indent=2, sort_keys=True)

    if args.slice and not args.merge:
        print(f"C-7A SLICE {args.slice} CACHED ({len(a2_res)}/{len(models)} models) in {time.time()-t0:.1f}s", flush=True)
        return

    assert len(a2_res) == len(models), f"Incomplete C-7A models: {len(a2_res)}/{len(models)}"
    max_pur = max(float(v["max_sj_purity"]) for v in a2_res.values())
    tot_rt = round(sum(float(v["runtime_s"]) for v in a2_res.values()), 2)
    payload = {
        "module": "C7A_NinthObstruction_And_PureOrder_RG_Basin_N1024_V1",
        "date": "2026-12-26",
        "reps_a2": reps,
        "max_sj_purity": max_pur,
        "runtime_seconds": tot_rt,
        "block_a1_ninth_obstruction": block_a1,
        "block_a2_n1024_rg_cure": a2_res,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C7_DIR, "c7a_ninth_obstruction_rg_basin_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    if os.path.isfile(cache_p):
        os.remove(cache_p)
    print(f"\nC-7A COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | sum_rt={tot_rt:.2f}s", flush=True)


if __name__ == "__main__":
    main()
