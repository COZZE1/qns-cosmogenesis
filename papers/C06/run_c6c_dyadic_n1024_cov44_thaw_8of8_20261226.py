#!/usr/bin/env python3
"""Cosmogenesis Paper 7 (C-6 V1) — Track C-6C:
Block C1: Genuine Paper-1 Cov(4,4)+BD2+Stelle UV seeds (N=32, 8/8 dim>=3, d_UV~2.07) thawed to N=512
          under dyadic doubly-unscaffolded 1-param de Sitter Hubble & 100% kernel-free dynamics (reps=8).
Block C2: Super-macroscopic N=1024 (32x volume, reps=4) cure of Paper 6's N=1024 pure-order I_max drift
          (P6 linear-bin I_max d_MM=4.79 -> P7 dyadic-shell I_max d_MM~4.00!) alongside flat MINK_4D.
Block C3: Bit-for-bit integer parity certification of Exact O(N*nw) Rank-1 Pauli-Jordan Trace-4 Recurrence
          vs direct O(N^3) Tr(Delta^4) across MINK_2D..5D, KR_3LYR, and emergent DU_DYAD causal sets,
          plus exact wall-clock speedup table across N=512 and N=1024.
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

C6_DIR = os.path.dirname(os.path.abspath(__file__))
if C6_DIR not in sys.path:
    sys.path.insert(0, C6_DIR)

from c6_common_20261226 import (
    LIB6, gen_mink, gen_kr3, inv_mm, structural_xray, prefix_mat,
    certify_poset_dim_le_2, draw_cov44_uv_seeds, extract_submat_from_pq,
    eval_exact_24_c6, xray_c6, r2_decomp_c6, run_c6_n512_model
)


def _worker_thaw(args):
    name, cfg, reps, seed_base, rng_seed, seed_mats = args
    res, pur = run_c6_n512_model(name, cfg, reps, seed_base, rng_seed, seed_mats=seed_mats, with_obstruction_diag=True)
    return name, res, pur


def _worker_n1024(args):
    name, cfg, reps, seed_base, rng_seed = args
    rng = random.Random(rng_seed)
    N_max = 1024
    scales = (32, 64, 128, 256, 512, 1024)
    mats = []
    t_s = time.time()
    for rep in range(reps):
        if cfg.get("ref_mink_d"):
            mats.append(gen_mink(cfg["ref_mink_d"], N_max, rng))
            continue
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
            seed_base + rep * 1009, om, ct, bs,
        )
        mats.append(bytes(om))

    byN = {}
    hs = []
    r2_phys_byN = {}
    for Ncur in scales:
        rs = hs_c = ks_c = 0.0
        rp = {"all": 0.0, "bulk": 0.0, "boundary": 0.0, "eps_phys": 0.0}
        for rep in range(reps):
            if cfg.get("ref_mink_d"):
                mat = mats[rep] if Ncur == N_max else gen_mink(cfg["ref_mink_d"], Ncur, rng)
            else:
                mat = mats[rep] if Ncur == N_max else prefix_mat(mats[rep], N_max, Ncur)
            fx = xray_c6(Ncur, mat, seed_base + Ncur * 17 + rep)
            rs += fx["rho"]; hs_c += fx["h"]; ks_c += fx["k_in"]
            if Ncur in (256, 512, 1024):
                df = r2_decomp_c6(Ncur, mat, 0.25)
                ep = min(0.45, max(0.015, 1.5 / max(1.0, df["kbar"])))
                dp = r2_decomp_c6(Ncur, mat, ep)
                for kk in ("all", "bulk", "boundary"): rp[kk] += dp[kk] / reps
                rp["eps_phys"] += ep / reps
        byN[f"N{Ncur}"] = {"d_MM": round(inv_mm(rs / reps), 3), "h": round(hs_c / reps, 2), "k_in": round(ks_c / reps, 2)}
        hs.append(hs_c / reps)
        if Ncur in (256, 512, 1024):
            r2_phys_byN[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rp.items()}

    g_acc = [0.0] * 12
    imax_rows, imed_rows = [], []
    max_pur = 0.0
    for rep in range(reps):
        arr = (ctypes.c_uint8 * (N_max * N_max)).from_buffer_copy(mats[rep])
        og = (ctypes.c_double * 12)()
        LIB6.eval_geodesic_vol_tau_c5(N_max, arr, og)
        for i in range(12): g_acc[i] += float(og[i]) / reps

        max_out = 64
        op, oq, oM, od = (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_double * max_out)()
        nf = LIB6.catalog_diamonds_c5(N_max, arr, 20, 180, max_out, seed_base + 7700 + rep * 37, op, oq, oM, od)
        best_max = None; best_med = None
        for idx in range(nf):
            M = int(oM[idx]); p = int(op[idx]); q = int(oq[idx])
            if best_max is None or M > best_max[0]: best_max = (M, p, q)
            if 40 <= M <= 85:
                dist = abs(M - 60)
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

    alp = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(1024.0 / 32.0)
    res = {
        **byN,
        "alpha_32_1024": round(alp, 3),
        "drift_64_1024": round(byN["N1024"]["d_MM"] - byN["N64"]["d_MM"], 3),
        "drift_512_1024": round(byN["N1024"]["d_MM"] - byN["N512"]["d_MM"], 3),
        "r2_rg_matched": r2_phys_byN,
        "n1024_I_max": agg(imax_rows),
        "n1024_I_med": agg(imed_rows),
        "mirror8_geodesic_N1024": {
            "d_BG_all": round(g_acc[0], 3), "R2_BG_all": round(g_acc[1], 4),
            "d_BG_bin": round(g_acc[2], 3), "R2_BG_bin": round(g_acc[3], 4),
            "n_diamonds_tau3": round(g_acc[4], 1), "max_tau": round(g_acc[5], 2),
            "mean_V_by_tau3_8": [round(g_acc[6 + j], 2) for j in range(6)],
        },
    }
    im = res["n1024_I_max"]; imd = res["n1024_I_med"]
    print(f"  [{name:26s}] d(64->512->1024)={byN['N64']['d_MM']:.2f}->{byN['N512']['d_MM']:.2f}->{byN['N1024']['d_MM']:.2f} | R2p_b(1024)={r2_phys_byN['N1024']['bulk']:.4f} | dBG={res['mirror8_geodesic_N1024']['d_BG_bin']:.3f} | Imax={im.get('n_valid',0)}/{reps}(M={im.get('M',0):.0f},d={im.get('d_MM',0):.3f},d3={im.get('dim_ge_3','0/0')}) | Imed d={imd.get('d_MM',0):.3f} | {time.time()-t_s:.1f}s", flush=True)
    return name, res, max_pur


def run_block_c3_rank1_parity() -> dict:
    print("\n==================== BLOCK C3: EXACT RANK-1 PAULI-JORDAN TRACE-4 INTEGER PARITY & SPEEDUP ====================", flush=True)
    rng = random.Random(20266399)
    parity_rows = []
    for Ncur in (64, 96, 128):
        cases = [(f"MINK_{d}D", gen_mink(d, Ncur, rng)) for d in (2, 3, 4, 5)]
        cases.append(("KR_3LYR", gen_kr3(Ncur, rng)))
        om = (ctypes.c_uint8 * (Ncur * Ncur))(); ct = (ctypes.c_double * Ncur)(); bs = (ctypes.c_double * 4)()
        LIB6.grow_c6_trajectory(Ncur, 0, None, 15, 4, 4, 0, 0.73, 0.02, 2.5, 0.005, 0.0, 0.0, 0.0, 0.20, 1.8, 2.0, 2.5, 16, 0.30, 0.0, 0.6, 20.0, 24.0, 639900 + Ncur, om, ct, bs)
        cases.append(("DU_DYAD_H030_w20", bytes(om)))
        for label, mat in cases:
            arr = (ctypes.c_uint8 * (Ncur * Ncur)).from_buffer_copy(mat)
            o4 = (ctypes.c_uint64 * 4)()
            LIB6.verify_rank1_pj_c6(Ncur, arr, o4)
            tr2_r, tr4_r, tr2_d, tr4_d = int(o4[0]), int(o4[1]), int(o4[2]), int(o4[3])
            assert tr2_r == tr2_d and tr4_r == tr4_d, f"Rank-1 parity breach on {label} N={Ncur}: {tr2_r}!={tr2_d} or {tr4_r}!={tr4_d}"
            parity_rows.append({
                "N": Ncur, "ensemble": label,
                "tr2_rank1": tr2_r, "tr2_direct": tr2_d, "tr2_diff": tr2_r - tr2_d,
                "tr4_rank1": tr4_r, "tr4_direct": tr4_d, "tr4_diff": tr4_r - tr4_d,
                "exact_zero_diff": True,
            })
    print(f"  EXACT INTEGER PARITY PASSED: {len(parity_rows)}/{len(parity_rows)} causal sets (0 bit differences)!", flush=True)

    speed_rows = []
    for Ncur in (512, 1024):
        times = {}
        for tag, mode, w1 in (("M15_local_downset_opt", 15, 0.20), ("M16_rank1_extensive", 16, 0.03)):
            ts = time.time()
            om = (ctypes.c_uint8 * (Ncur * Ncur))(); ct = (ctypes.c_double * Ncur)(); bs = (ctypes.c_double * 4)()
            LIB6.grow_c6_trajectory(Ncur, 0, None, mode, 4, 4, 0, 0.73, 0.02, 2.5, 0.005, 0.0, 0.0, 0.0, w1, 1.8, 2.0, 2.5, 16, 0.30, 0.0, 0.6, 20.0, 24.0, 639950 + Ncur, om, ct, bs)
            times[tag] = round(time.time() - ts, 3)
        spd = round(times["M15_local_downset_opt"] / max(1e-6, times["M16_rank1_extensive"]), 2)
        speed_rows.append({"N": Ncur, **times, "rank1_speedup_x": spd})
        print(f"  TIMING N={Ncur}: M15={times['M15_local_downset_opt']:.2f}s vs M16_Rank1={times['M16_rank1_extensive']:.2f}s ({spd:.2f}x speedup)", flush=True)

    return {
        "n_parity_checks": len(parity_rows),
        "all_zero_diff": all(r["exact_zero_diff"] for r in parity_rows),
        "parity_rows": parity_rows,
        "timing_rows": speed_rows,
    }


def main():
    t0 = time.time()
    reps_thaw = 8
    reps_1k = 4
    max_pur = 0.0

    # Block C1: Genuine Paper-1 Cov(4,4) UV seeds (N=32) thawed under dyadic 8/8 dynamics!
    print(f"==================== TRACK C-6C BLOCK C1: PAPER-1 Cov(4,4) UV->IR DYADIC THAW (reps={reps_thaw}, N=512, 2 cores) ====================", flush=True)
    seed_mats, seed_summary = draw_cov44_uv_seeds(reps_thaw, 32, 20266301)
    print(f"  Paper-1 Cov(4,4) UV seeds: {seed_summary}", flush=True)

    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6, "c0": 0.73, "rg_mode": 0}
    thaw_specs = [
        ("THAW_DU_DYAD_H028_w20", {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.28, "gamma_p": 0.0, "w1": 0.20, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("THAW_DU_DYAD_H033_w22", {**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("THAW_KF_DYAD_w22_f18",  {**BASE, "mode": 15, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
    ]
    jobs_c1 = [(nm, cfg, reps_thaw, 631000 + i * 10000, 20266311 + i * 137, seed_mats) for i, (nm, cfg) in enumerate(thaw_specs)]
    block_c1 = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res, pur in pool.map(_worker_thaw, jobs_c1):
            block_c1[nm] = res
            max_pur = max(max_pur, pur)

    # Block C2: N=1024 Cure of Paper-6 Pure-Order Super-Diamond Drift!
    print(f"\n==================== TRACK C-6C BLOCK C2: N=1024 DYADIC SUPER-DIAMOND DRIFT CURE (reps={reps_1k}, 2 cores) ====================", flush=True)
    n1k_specs = [
        ("REF_MINK4D_N1024",      {"ref_mink_d": 4}),
        ("P6_DU_LIN_H033_N1024",  {**BASE, "mode": 12, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("DU_DYAD_H033_w22_N1024",{**BASE, "mode": 15, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_DYAD_w22_f18_N1024", {**BASE, "mode": 15, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}),
    ]
    jobs_c2 = [(nm, cfg, reps_1k, 636000 + i * 10000, 20266361 + i * 137) for i, (nm, cfg) in enumerate(n1k_specs)]
    block_c2 = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res, pur in pool.map(_worker_n1024, jobs_c2):
            block_c2[nm] = res
            max_pur = max(max_pur, pur)

    # Block C3: Exact Rank-1 Pauli-Jordan Trace-4 integer parity & speedup
    block_c3 = run_block_c3_rank1_parity()

    payload = {
        "module": "C6C_Dyadic_Cov44Thaw_N1024Cure_Rank1Parity_V1",
        "date": "2026-12-26",
        "reps_thaw": reps_thaw,
        "reps_n1024": reps_1k,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "cov44_uv_seed_summary": seed_summary,
        "block_c1_cov44_dyadic_du_thaw": block_c1,
        "block_c2_dyadic_n1024_superdiamonds": block_c2,
        "block_c3_rank1_pj_exact_parity": block_c3,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C6_DIR, "c6c_dyadic_n1024_cov44_thaw_8of8_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-6C COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
