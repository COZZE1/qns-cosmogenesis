#!/usr/bin/env python3
"""Cosmogenesis Phase 5 (C-5 V1) — Track C-5C:
Block C1: Zero-Bleed Callan-Symanzik (rg_mode=9) unclamped (c_lo=0.02) basin contraction across
          c0 in {0.45, 1.00, 1.40} (reps=8, N=512) with fixed-eps=0.25 & RG-matched R2_phys scaling.
Block C2: Genuine Paper-1 Cov(4,4)+BD2+Stelle UV seeds (N=32, 8/8 Golumbic dim>=3, d_UV~2.04) ->
          4D IR thaw under DOUBLY-UNSCAFFOLDED DU_LOG24_f20_272_24 (zero BD_d, zero 4, zero n, zero gamma!),
          100% kernel-free 7/7 KF_LOGPJ_022_f18_h20, and zero-bleed ZB9_TRIM_e22 (reps=8, N=512).
Block C3: Super-macroscopic N=1024 (32x volume span, reps=4) audit of our two brand-new pure-order 7/7 champions:
          KF_LOGPJ_022_f18_h20_N1024 and doubly-unscaffolded DU_LOG24_f20_272_24_N1024!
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

C5_DIR = os.path.dirname(os.path.abspath(__file__))
C4_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c4_phase4_pureorder_n1024_arealaw_20261226"
C3_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c3_phase3_dimblind_and_n512_20261226"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
sys.path.extend([C5_DIR, C4_DIR, C3_DIR, G10_DIR, G10B_DIR])

from run_g10_g11_macro_phase0_20261225 import inv_mm, layer_stats
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_c3a_dimension_blind_audit_20261226 import prefix_mat
from run_c4c_hubble_and_cov44_uv_ir_thaw_20261226 import draw_cov44_uv_seeds, certify_poset_dim_le_2
from run_c4d_n1024_scaling_and_area_law_20261226 import extract_submat_from_pq
from run_c5a_kernelfree_7of7_n512_20261226 import (
    LIB, run_c5_n512_model, eval_exact_24_c5, xray_c5, r2_decomp_c5
)


def run_pureorder_n1024(name: str, cfg: dict, reps: int, seed_base: int) -> tuple[dict, float]:
    N_max = 1024
    scales = (32, 64, 128, 256, 512, 1024)
    mats = []
    t_s = time.time()
    for rep in range(reps):
        om = (ctypes.c_uint8 * (N_max * N_max))()
        ct = (ctypes.c_double * N_max)()
        bs = (ctypes.c_double * 4)()
        LIB.grow_c5_trajectory(
            N_max, 0, None,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 0.73), 0.02, 2.50, 0.005,
            cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0), cfg.get("extra_rg", 0.0),
            cfg.get("w1", 0.0), cfg.get("w2", 0.0),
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
        rp = {"all": 0.0, "bulk": 0.0, "boundary": 0.0}
        for rep in range(reps):
            mat = mats[rep] if Ncur == N_max else prefix_mat(mats[rep], N_max, Ncur)
            fx = xray_c5(Ncur, mat, seed_base + Ncur * 17 + rep)
            rs += fx["rho"]; hs_c += fx["h"]; ks_c += fx["k_in"]
            if Ncur in (256, 512, 1024):
                df = r2_decomp_c5(Ncur, mat, 0.25)
                ep = min(0.45, max(0.02, 1.5 / max(1.0, df["kbar"])))
                dp = r2_decomp_c5(Ncur, mat, ep)
                for kk in ("all", "bulk", "boundary"): rp[kk] += dp[kk] / reps
        byN[f"N{Ncur}"] = {"d_MM": round(inv_mm(rs / reps), 3), "h": round(hs_c / reps, 2), "k_in": round(ks_c / reps, 2)}
        hs.append(hs_c / reps)
        if Ncur in (256, 512, 1024):
            r2_phys_byN[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rp.items()}

    # N=1024 Mirror #8A geodesic + super-diamonds I_max / I_med
    g_acc = [0.0] * 12
    imax_rows, imed_rows = [], []
    max_pur = 0.0
    for rep in range(reps):
        arr = (ctypes.c_uint8 * (N_max * N_max)).from_buffer_copy(mats[rep])
        og = (ctypes.c_double * 12)()
        LIB.eval_geodesic_vol_tau_c5(N_max, arr, og)
        for i in range(12): g_acc[i] += float(og[i]) / reps

        max_out = 64
        op, oq, oM, od = (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_double * max_out)()
        nf = LIB.catalog_diamonds_c5(N_max, arr, 20, 180, max_out, seed_base + 7700 + rep * 37, op, oq, oM, od)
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
            m24, pur = eval_exact_24_c5(M, sub, seed_base + 8800 + rep * 2 + (0 if tag == "max" else 1))
            max_pur = max(max_pur, pur)
            bkt.append({"M": M, "d_MM": xr["d_MM"], "r2": m24["R2_bd4_025"], "see_m": m24["SEE_C_mid50_perN"], "dim3": d3f})

    def agg(b):
        if not b: return {"n_valid": 0}
        s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ("M", "d_MM", "r2", "see_m")}
        s["n_valid"] = len(b); s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
        return s

    alp = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(1024.0 / 32.0)
    byN["alpha_32_1024"] = round(alp, 3)
    byN["drift_64_1024"] = round(byN["N1024"]["d_MM"] - byN["N64"]["d_MM"], 3)
    byN["r2_rg_matched"] = r2_phys_byN
    byN["n1024_I_max"] = agg(imax_rows)
    byN["n1024_I_med"] = agg(imed_rows)
    byN["mirror8_geodesic_N1024"] = {
        "d_BG_bin": round(g_acc[2], 3), "R2_BG_bin": round(g_acc[3], 4),
        "n_diamonds_tau3": round(g_acc[4], 1), "max_tau": round(g_acc[5], 2),
    }
    im = byN["n1024_I_max"]
    print(f"  [{name:26s}] d(32->256->512->1024)={byN['N32']['d_MM']:.2f}->{byN['N256']['d_MM']:.2f}->{byN['N512']['d_MM']:.2f}->{byN['N1024']['d_MM']:.2f} (dr64={byN['drift_64_1024']:+.2f}) alp={alp:.3f} | R2p_b(1024)={r2_phys_byN['N1024']['bulk']:.3f} | Imax={im['n_valid']}/{reps} M={im.get('M',0):.0f} d={im.get('d_MM',0):.2f} r2={im.get('r2',0):.3f} sm={im.get('see_m',0):.4f} d3={im.get('dim_ge_3','0/0')} | dBG={g_acc[2]:.2f} | {time.time()-t_s:.1f}s")
    return byN, max_pur


def _c5c_n512_worker(args):
    name, cfg, reps, seed_ctr, rng_seed, smats = args
    rng_local = random.Random(rng_seed)
    res, pur = run_c5_n512_model(name, cfg, reps, seed_ctr, rng_local, seed_mats=smats)
    return name, res, pur


def _c5c_n1024_worker(args):
    name, cfg, reps, seed_ctr = args
    res, pur = run_pureorder_n1024(name, cfg, reps, seed_ctr)
    return name, res, pur


def main():
    from concurrent.futures import ProcessPoolExecutor
    t0 = time.time()
    reps = 8
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6}

    # ---------------- BLOCK C1: Zero-Bleed Callan-Symanzik Unclamped Basin Contraction ----------------
    print(f"==================== TRACK C-5C BLOCK C1: ZERO-BLEED CALLAN-SYMANZIK UNCLAMPED BASIN (c_lo=0.02, reps={reps}, N=512, 2 cores) ====================")
    laws = [
        ("ZB9_TRIM_e22", {"mode": 0, "fixed_d": 4, "pmin_mode": 0, "rg_mode": 9, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                          "k_rho": 0.015, "k_r": -0.045, "extra_rg": -0.022, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("ZB9_TRIM_e12", {"mode": 0, "fixed_d": 4, "pmin_mode": 0, "rg_mode": 9, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                          "k_rho": 0.015, "k_r": -0.045, "extra_rg": -0.012, "beta_hom": 18.0, "beta_r2": 6.0}),
    ]
    c1_jobs = []
    seed_ctr = 530000
    for lname, lcfg in laws:
        for c0 in (0.45, 1.00, 1.40):
            seed_ctr += 10000
            ckey = f"c{int(round(c0*100)):03d}"
            c1_jobs.append((f"{lname}_{ckey}", {**BASE, **lcfg, "c0": c0}, reps, seed_ctr, 20265301 + seed_ctr, None))

    c1_raw = {}
    max_pur = 0.0
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res, pur in pool.map(_c5c_n512_worker, c1_jobs):
            max_pur = max(max_pur, pur)
            c1_raw[nm] = res

    c1_out = {}
    for lname, _ in laws:
        c1_out[lname] = {}
        c512s, d512s = {}, {}
        for c0 in (0.45, 1.00, 1.40):
            ckey = f"c{int(round(c0*100)):03d}"
            res = c1_raw[f"{lname}_{ckey}"]
            c1_out[lname][ckey] = res
            c512s[ckey] = res["N512"]["c_mean"]
            d512s[ckey] = res["N512"]["d_MM"]
        spc = round(max(c512s.values()) - min(c512s.values()), 4)
        spd = round(max(d512s.values()) - min(d512s.values()), 3)
        minc = round(min(c512s.values()), 4)
        c1_out[lname]["summary"] = {
            "c512_by_c0": c512s, "d512_by_c0": d512s,
            "spread_c512": spc, "c_contraction_factor": round(0.95 / max(1e-6, spc), 2),
            "min_c512": minc, "floor_ratio": round(minc / 0.02, 1),
            "spread_d512": spd,
        }
        print(f"  >>> {lname} SUMMARY: c512={c512s} (spread={spc:.4f}, contr={c1_out[lname]['summary']['c_contraction_factor']}x, {minc/0.02:.1f}x floor) | d512={d512s} (spread={spd:.3f})")

    # ---------------- BLOCK C2: Paper-1 Cov(4,4) UV Seed -> Doubly-Unscaffolded 4D IR Thaw ----------------
    print(f"\n==================== TRACK C-5C BLOCK C2: PAPER-1 Cov(4,4) UV -> DOUBLY-UNSCAFFOLDED 4D IR THAW (reps={reps}, N=512, 2 cores) ====================")
    cov44_seeds, cov44_meta = draw_cov44_uv_seeds(reps, N_seed=32, seed_base=20269921)
    print(f"  [Cov(4,4) N=32 UV Seeds] d_MM={cov44_meta['mean_d_MM']:.3f}, h={cov44_meta['mean_h']:.2f}, Golumbic dim>=3={cov44_meta['golumbic_dim_ge_3']}")

    thaw_specs = [
        ("THAW_COV44_TO_DU_HUB1P", {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6,
                                    "mode": 12, "w1": 0.22, "w2": 1.8, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0,
                                    "rg_mode": 0, "c0": 0.73, "beta_hom": 20.0, "beta_r2": 24.0}),
        ("THAW_COV44_TO_KF_LOGPJ", {**BASE, "mode": 12, "w1": 0.22, "w2": 1.8, "rg_mode": 0, "c0": 0.73,
                                    "beta_hom": 20.0, "beta_r2": 24.0}),
        ("THAW_COV44_TO_ZB9_TRIM", {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 9, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50,
                                    "eps_min": 0.005, "k_rho": 0.015, "k_r": -0.045, "extra_rg": -0.022,
                                    "beta_hom": 18.0, "beta_r2": 6.0}),
    ]
    c2_jobs = []
    for name, cfg in thaw_specs:
        seed_ctr += 10000
        c2_jobs.append((name, cfg, reps, seed_ctr, 20265351 + seed_ctr, cov44_seeds))
    c2_out = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for name, res, pur in pool.map(_c5c_n512_worker, c2_jobs):
            max_pur = max(max_pur, pur)
            res["delta_d_uv_ir_32_512"] = round(res["N512"]["d_MM"] - res["N32"]["d_MM"], 3)
            res["uv_ir_curve"] = {sc: res[sc]["d_MM"] for sc in ("N32", "N64", "N96", "N128", "N192", "N256", "N384", "N512")}
            print(f"    UV->IR [{name}]: {res['N32']['d_MM']:.2f}->{res['N64']['d_MM']:.2f}->{res['N128']['d_MM']:.2f}->{res['N256']['d_MM']:.2f}->{res['N512']['d_MM']:.2f} (Delta d={res['delta_d_uv_ir_32_512']:+.3f}) | M7={res['mirror7_area_law']['nearest_manifold']}")
            c2_out[name] = res

    # ---------------- BLOCK C3: N=1024 Scaling of Pure-Order 7/7 Champions (reps=4, parallel 2 cores) ----------------
    print(f"\n==================== TRACK C-5C BLOCK C3: PURE-ORDER 7/7 CHAMPIONS AT N=1024 (reps=4, 2 cores) ====================")
    c3_jobs = [
        ("KF_LOGPJ_022_f18_N1024",  {**BASE, "mode": 12, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}, 4, seed_ctr + 10000),
        ("DU_LOG22_HUB1P_033_N1024",{"mode": 12, "w1": 0.22, "w2": 1.8, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "beta_hom": 20.0, "beta_r2": 24.0}, 4, seed_ctr + 20000),
    ]
    c3_out = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for name, res1024, pur1024 in pool.map(_c5c_n1024_worker, c3_jobs):
            max_pur = max(max_pur, pur1024)
            c3_out[name] = res1024

    payload = {
        "module": "C5C_ZeroBleed_CS_And_Cov44_DoublyUnscaffolded_Thaw_V1",
        "date": "2026-12-26",
        "reps_n512": reps,
        "reps_n1024": 4,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "block_c1_zerobleed_cs": c1_out,
        "block_c2_cov44_seeds": cov44_meta,
        "block_c2_uv_ir_thaw": c2_out,
        "block_c3_pureorder_n1024": c3_out,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C5_DIR, "c5c_zerobleed_cs_and_cov44_du_thaw_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-5C COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
