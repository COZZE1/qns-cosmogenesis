#!/usr/bin/env python3
"""Cosmogenesis Phase 5 (C-5 V1) — Track C-5D:
Block D1 — FIRST SUPER-MACROSCOPIC N = 32 -> 2048 CONTINUUM SCALING (64x VOLUME SPAN, reps=4, 2 cores):
  - 5 flagship ensembles at N=2048:
      * REF_MINK4D_N2048 (flat 4D continuum control)
      * ZB9_PURE_e00_c045 / c100 / c140_N2048 (pure zero-bleed Callan-Symanzik rg_mode=9,
        extra_rg=0.0, k_rho=0.025, k_r=-0.050, unclamped c_lo=0.02 interior basin to N=2048!)
      * HUB_258_22_HYBCS_N2048 (zero-n, zero-gamma intrinsic Hubble at N=2048!)
  - RG-matched physical bulk curvature R2_phys(N) across N = 256, 512, 1024, 2048
  - N=2048 super-diamonds I_max (M <= 200) & I_med (M in [50, 100]) with arbitrary-M Golumbic dim>=3 + exact SJ vacuum
  - N=2048 Mirror #8A Brightwell-Gregory V(tau) ~ tau^d_BG across all tau >= 3 diamonds!
Block D2 — NEW MIRROR #8 COMPLETE BENCHMARK (Brightwell-Gregory Geodesic V~tau^d at N=512 + Pauli-Jordan Weyl
           Spectral Decay & Spectral Entropy at N=256, reps=6, 2 cores):
  - 5 Controls (MINK_2D, MINK_3D, MINK_4D, MINK_5D, KR_3LYR) vs 7 Emergent Paper-6 Champions!
Supports `--part {all,d1a,d1b,d2,merge}` for checkpointed execution on time-capped shells.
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

C5_DIR = os.path.dirname(os.path.abspath(__file__))
C4_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c4_phase4_pureorder_n1024_arealaw_20261226"
C3_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c3_phase3_dimblind_and_n512_20261226"
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
sys.path.extend([C5_DIR, C4_DIR, C3_DIR, P0_DIR, G10_DIR, G10B_DIR])

from run_g9_g11_phase0_screening_20261225 import gen_mink, gen_kr3
from run_g10_g11_macro_phase0_20261225 import inv_mm
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_c3a_dimension_blind_audit_20261226 import prefix_mat
from run_c4c_hubble_and_cov44_uv_ir_thaw_20261226 import draw_cov44_uv_seeds, certify_poset_dim_le_2
from run_c4d_n1024_scaling_and_area_law_20261226 import extract_submat_from_pq
from run_c5a_kernelfree_7of7_n512_20261226 import (
    LIB, eval_exact_24_c5, xray_c5, r2_decomp_c5, eval_mirror8_c5
)


def run_n2048_worker(args):
    name, cfg, reps, seed_base, rng_seed = args
    rng = random.Random(rng_seed)
    N_max = 2048
    scales = (32, 64, 128, 256, 512, 1024, 2048)
    mats, c_traces = [], []
    t_s = time.time()

    for rep in range(reps):
        if cfg.get("ref_mink_d"):
            mats.append(gen_mink(cfg["ref_mink_d"], N_max, rng))
            c_traces.append(None)
            continue
        om = (ctypes.c_uint8 * (N_max * N_max))()
        ct = (ctypes.c_double * N_max)()
        bs = (ctypes.c_double * 4)()
        LIB.grow_c5_trajectory(
            N_max, 0, None,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 1.00), cfg.get("c_lo", 0.02), cfg.get("c_hi", 2.50), cfg.get("eps_min", 0.005),
            cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0), cfg.get("extra_rg", 0.0),
            cfg.get("w1", 0.0), cfg.get("w2", 0.0),
            2.0, 2.5, 16,
            cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), 0.6,
            cfg.get("beta_hom", 18.0), cfg.get("beta_r2", 6.0),
            seed_base + rep * 1009, om, ct, bs,
        )
        mats.append(bytes(om))
        c_traces.append([float(ct[sc - 1]) for sc in scales])

    byN = {}
    hs = []
    r2_phys = {}
    r2_fix = {}
    for idx_s, Ncur in enumerate(scales):
        rs = irs = hs_c = ks_c = mfs = 0.0
        rp = {"all": 0.0, "bulk": 0.0, "boundary": 0.0, "eps_phys": 0.0}
        rf = {"all": 0.0, "bulk": 0.0, "boundary": 0.0}
        for rep in range(reps):
            if cfg.get("ref_mink_d"):
                mat = mats[rep] if Ncur == N_max else gen_mink(cfg["ref_mink_d"], Ncur, rng)
            else:
                mat = mats[rep] if Ncur == N_max else prefix_mat(mats[rep], N_max, Ncur)
            fx = xray_c5(Ncur, mat, seed_base + Ncur * 17 + rep)
            rs += fx["rho"]; irs += fx["ir50_d_MM"]; hs_c += fx["h"]; ks_c += fx["k_in"]; mfs += fx["min_frac"]
            if Ncur in (256, 512, 1024, 2048):
                df = r2_decomp_c5(Ncur, mat, 0.25)
                for kk in ("all", "bulk", "boundary"): rf[kk] += df[kk] / reps
                ep = min(0.45, max(0.015, 1.5 / max(1.0, df["kbar"])))
                dp = r2_decomp_c5(Ncur, mat, ep)
                for kk in ("all", "bulk", "boundary"): rp[kk] += dp[kk] / reps
                rp["eps_phys"] += ep / reps
        entry = {
            "d_MM": round(inv_mm(rs / reps), 3), "ir50_d_MM": round(irs / reps, 3),
            "h": round(hs_c / reps, 2), "k_in": round(ks_c / reps, 2), "min_frac": round(mfs / reps, 3),
        }
        if c_traces[0] is not None:
            entry["c_mean"] = round(sum(ct[idx_s] for ct in c_traces) / reps, 4)
        byN[f"N{Ncur}"] = entry
        hs.append(hs_c / reps)
        if Ncur in (256, 512, 1024, 2048):
            r2_fix[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rf.items()}
            r2_phys[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rp.items()}

    # N=2048 Mirror #8A geodesic + super-diamonds I_max (<=200) & I_med ([50, 100])
    g_acc = [0.0] * 12
    imax_rows, imed_rows = [], []
    max_pur = 0.0
    for rep in range(reps):
        arr = (ctypes.c_uint8 * (N_max * N_max)).from_buffer_copy(mats[rep])
        og = (ctypes.c_double * 12)()
        LIB.eval_geodesic_vol_tau_c5(N_max, arr, og)
        for i in range(12): g_acc[i] += float(og[i]) / reps

        max_out = 96
        op, oq, oM, od = (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_double * max_out)()
        nf = LIB.catalog_diamonds_c5(N_max, arr, 20, 200, max_out, seed_base + 7700 + rep * 37, op, oq, oM, od)
        best_max = None; best_med = None
        for idx in range(nf):
            M = int(oM[idx]); p = int(op[idx]); q = int(oq[idx])
            if best_max is None or M > best_max[0]: best_max = (M, p, q)
            if 50 <= M <= 100:
                dist = abs(M - 75)
                if best_med is None or dist < best_med[0]: best_med = (dist, M, p, q)
        if best_med is None:
            nf2 = LIB.catalog_diamonds_c5(N_max, arr, 50, 100, 16, seed_base + 7900 + rep * 19, op, oq, oM, od)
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
            m24, pur = eval_exact_24_c5(M, sub, seed_base + 8800 + rep * 2 + (0 if tag == "max" else 1))
            max_pur = max(max_pur, pur)
            bkt.append({"M": M, "d_MM": xr["d_MM"], "r2": m24["R2_bd4_025"], "see_m": m24["SEE_C_mid50_perN"], "dim3": d3f})

    def agg(b):
        if not b: return {"n_valid": 0}
        s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ("M", "d_MM", "r2", "see_m")}
        s["n_valid"] = len(b); s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
        return s

    alp = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(2048.0 / 32.0)
    byN["alpha_32_2048"] = round(alp, 3)
    byN["drift_64_2048"] = round(byN["N2048"]["d_MM"] - byN["N64"]["d_MM"], 3)
    byN["drift_512_2048"] = round(byN["N2048"]["d_MM"] - byN["N512"]["d_MM"], 3)
    byN["r2_fixed_025"] = r2_fix
    byN["r2_rg_matched"] = r2_phys
    byN["n2048_I_max"] = agg(imax_rows)
    byN["n2048_I_med"] = agg(imed_rows)
    byN["mirror8_geodesic_N2048"] = {
        "d_BG_all": round(g_acc[0], 3), "R2_BG_all": round(g_acc[1], 4),
        "d_BG_bin": round(g_acc[2], 3), "R2_BG_bin": round(g_acc[3], 4),
        "n_diamonds_tau3": round(g_acc[4], 1), "max_tau": round(g_acc[5], 2),
        "mean_V_by_tau3_8": [round(g_acc[6 + j], 2) for j in range(6)],
    }
    c_str = f" c(256->1024->2048)={byN['N256']['c_mean']:.3f}->{byN['N1024']['c_mean']:.3f}->{byN['N2048']['c_mean']:.3f}" if "c_mean" in byN["N2048"] else ""
    im = byN["n2048_I_max"]
    print(f"  [{name:26s}] d(32->256->1024->2048)={byN['N32']['d_MM']:.2f}->{byN['N256']['d_MM']:.2f}->{byN['N1024']['d_MM']:.2f}->{byN['N2048']['d_MM']:.2f} (dr64={byN['drift_64_2048']:+.2f}) alp={alp:.3f}{c_str} | {time.time()-t_s:.1f}s")
    print(f"    R2p_b(256/512/1024/2048)={r2_phys['N256']['bulk']:.3f}/{r2_phys['N512']['bulk']:.3f}/{r2_phys['N1024']['bulk']:.3f}/{r2_phys['N2048']['bulk']:.3f} | Imax={im['n_valid']}/{reps} M={im.get('M',0):.0f} d={im.get('d_MM',0):.2f} r2={im.get('r2',0):.3f} sm={im.get('see_m',0):.4f} d3={im.get('dim_ge_3','0/0')} | M8 dBG={g_acc[2]:.3f}(R2={g_acc[3]:.3f}, n={g_acc[4]:.0f}, t={g_acc[5]:.1f})")
    return name, byN, max_pur


def _run_m8_grown_job_top(job):
    nm, cfg, seed_b, smats, reps_m8 = job
    m5, m2 = [], []
    for r in range(reps_m8):
        sN = 0; sarr = None
        if smats is not None:
            sN = 32; sarr = (ctypes.c_uint8 * len(smats[r])).from_buffer_copy(smats[r])
        om = (ctypes.c_uint8 * (512 * 512))()
        ct = (ctypes.c_double * 512)()
        bs = (ctypes.c_double * 4)()
        LIB.grow_c5_trajectory(
            512, sN, sarr,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 0.73), 0.02, 2.50, 0.005,
            cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0), cfg.get("extra_rg", 0.0),
            cfg.get("w1", 0.0), cfg.get("w2", 0.0),
            2.0, 2.5, 16,
            cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), 0.6,
            cfg.get("beta_hom", 18.0), cfg.get("beta_r2", 6.0),
            seed_b + r * 1009, om, ct, bs,
        )
        mb = bytes(om)
        m5.append(mb); m2.append(prefix_mat(mb, 512, 256))
    return nm, eval_mirror8_c5(m5, m2)


def get_d1_specs():
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6}
    return [
        ("REF_MINK4D_N2048",        {"ref_mink_d": 4}),
        ("ZB9_PURE_e00_c045_N2048", {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 9, "c0": 0.45, "c_lo": 0.02, "c_hi": 2.50,
                                     "eps_min": 0.005, "k_rho": 0.025, "k_r": -0.050, "extra_rg": 0.0, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("ZB9_PURE_e00_c100_N2048", {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 9, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50,
                                     "eps_min": 0.005, "k_rho": 0.025, "k_r": -0.050, "extra_rg": 0.0, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("ZB9_PURE_e00_c140_N2048", {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 9, "c0": 1.40, "c_lo": 0.02, "c_hi": 2.50,
                                     "eps_min": 0.005, "k_rho": 0.025, "k_r": -0.050, "extra_rg": 0.0, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("HUB_258_22_HYBCS_N2048",  {"mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 2.58, "gamma_p": 2.2,
                                     "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                                     "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
    ]


def run_d1_subset(indices, out_part_path, reps_2048=4):
    t0 = time.time()
    d1_specs = get_d1_specs()
    jobs = [(nm, cfg, reps_2048, 540000 + i * 10000, 20265401 + i * 1009) for i, (nm, cfg) in enumerate(d1_specs)]
    sel = [jobs[i] for i in indices]
    res_map = {}
    max_pur = 0.0
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res, pur in pool.map(run_n2048_worker, sel):
            max_pur = max(max_pur, pur)
            res_map[nm] = res
    out = {"models": res_map, "max_sj_purity": max_pur, "runtime_seconds": round(time.time() - t0, 2)}
    if out_part_path:
        with open(out_part_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
    return out


def run_d2_block(out_part_path=None, reps_m8=6):
    t0 = time.time()
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6}
    print(f"\n==================== TRACK C-5D BLOCK D2: MIRROR #8 GEODESIC + PJ-WEYL BENCHMARK (reps={reps_m8}, 2 cores) ====================")
    rng = random.Random(20265801)
    cov44_seeds_6, _ = draw_cov44_uv_seeds(reps_m8, N_seed=32, seed_base=20269961)

    m8_ctrl_ensembles = [
        ("MINK_2D", ([gen_mink(2, 512, rng) for _ in range(reps_m8)], [gen_mink(2, 256, rng) for _ in range(reps_m8)])),
        ("MINK_3D", ([gen_mink(3, 512, rng) for _ in range(reps_m8)], [gen_mink(3, 256, rng) for _ in range(reps_m8)])),
        ("MINK_4D", ([gen_mink(4, 512, rng) for _ in range(reps_m8)], [gen_mink(4, 256, rng) for _ in range(reps_m8)])),
        ("MINK_5D", ([gen_mink(5, 512, rng) for _ in range(reps_m8)], [gen_mink(5, 256, rng) for _ in range(reps_m8)])),
        ("KR_3LYR", ([gen_kr3(512, rng) for _ in range(reps_m8)],     [gen_kr3(256, rng) for _ in range(reps_m8)])),
    ]
    m8_emerg_jobs = [
        ("KF_LOGPJ_022_f18_h20", {**BASE, "mode": 12, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "beta_r2": 24.0}, 581000, None),
        ("DU_LOG24_f20_272_24",  {"mode": 12, "w1": 0.24, "w2": 2.0, "pmin_mode": 3, "p0": 2.72, "gamma_p": 2.4, "beta_hom": 22.0, "beta_r2": 24.0}, 582000, None),
        ("DU_LOG22_HUB1P_033",   {"mode": 12, "w1": 0.22, "w2": 1.8, "pmin_mode": 4, "p0": 0.33, "gamma_p": 0.0, "beta_hom": 20.0, "beta_r2": 24.0}, 582500, None),
        ("HUB_258_22_HYBCS",     {"mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 2.58, "gamma_p": 2.2, "rg_mode": 8, "c0": 1.00, "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}, 583000, None),
        ("ZB9_PURE_e00_c100",    {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 9, "c0": 1.00, "k_rho": 0.025, "k_r": -0.050, "extra_rg": 0.0, "beta_hom": 18.0, "beta_r2": 6.0}, 584000, None),
        ("ZB9_TRIM_e22_c100",    {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 9, "c0": 1.00, "k_rho": 0.015, "k_r": -0.045, "extra_rg": -0.022, "beta_hom": 18.0, "beta_r2": 6.0}, 584500, None),
        ("THAW_COV44_TO_DU_LOG24", {"mode": 12, "w1": 0.24, "w2": 2.0, "pmin_mode": 3, "p0": 2.72, "gamma_p": 2.4, "beta_hom": 22.0, "beta_r2": 24.0}, 585000, cov44_seeds_6),
    ]

    d2_out = {}
    for nm, (m5, m2) in m8_ctrl_ensembles:
        res = eval_mirror8_c5(m5, m2)
        d2_out[nm] = res
        g = res["geodesic_N512"]; w = res["pj_weyl_N256"]
        print(f"  [MIRROR #8 {nm:24s}] d_BG_bin={g['d_BG_bin']:.3f}(R2={g['R2_BG_bin']:.3f}, n={g['n_diamonds_tau3']:.0f}, t={g['max_tau']:.1f}) | Weyl_gam={w['gamma_Weyl']:.3f}(R2={w['R2_Weyl']:.3f}) H_sp={w['norm_spec_entropy']:.3f} E_PJ={w['E_PJ_global']:.2f}")

    m8_emerg_res = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res in pool.map(_run_m8_grown_job_top, [(nm, cfg, sb, sm, reps_m8) for (nm, cfg, sb, sm) in m8_emerg_jobs]):
            m8_emerg_res[nm] = res
    for nm, _, _, _ in m8_emerg_jobs:
        res = m8_emerg_res[nm]
        d2_out[nm] = res
        g = res["geodesic_N512"]; w = res["pj_weyl_N256"]
        print(f"  [MIRROR #8 {nm:24s}] d_BG_bin={g['d_BG_bin']:.3f}(R2={g['R2_BG_bin']:.3f}, n={g['n_diamonds_tau3']:.0f}, t={g['max_tau']:.1f}) | Weyl_gam={w['gamma_Weyl']:.3f}(R2={w['R2_Weyl']:.3f}) H_sp={w['norm_spec_entropy']:.3f} E_PJ={w['E_PJ_global']:.2f}")

    ref_names = ("MINK_2D", "MINK_3D", "MINK_4D", "MINK_5D")
    def m8_vec(obj):
        g = obj["geodesic_N512"]; w = obj["pj_weyl_N256"]
        return [g["d_BG_bin"], w["gamma_Weyl"], w["norm_spec_entropy"], w["E_PJ_global"]]
    rvecs = {rn: m8_vec(d2_out[rn]) for rn in ref_names}
    scales_m8 = [max(0.05, (max(rvecs[rn][k] for rn in ref_names) - min(rvecs[rn][k] for rn in ref_names)) / 2.0) for k in range(4)]

    d2_dists = {}
    for nm, _, _, _ in m8_emerg_jobs:
        ve = m8_vec(d2_out[nm])
        ds = {rn: round(math.sqrt(sum(((ve[k] - rvecs[rn][k]) / scales_m8[k]) ** 2 for k in range(4)) / 4.0), 3) for rn in ref_names}
        nr = min(ds, key=ds.get)
        d2_dists[nm] = {"distances": ds, "nearest_manifold": nr}
        print(f"  [MIRROR #8 NEAREST] {nm:24s} -> {nr} | dists={ds}")

    out = {"benchmark": d2_out, "distances": d2_dists, "runtime_seconds": round(time.time() - t0, 2)}
    if out_part_path:
        with open(out_part_path, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, sort_keys=True)
    return out


def merge_and_save(d1a, d1b, d2, reps_2048=4, reps_m8=6):
    d1_specs = get_d1_specs()
    d1_raw = {}
    d1_raw.update(d1a["models"])
    d1_raw.update(d1b["models"])
    d1_out = {nm: d1_raw[nm] for nm, _ in d1_specs}
    max_pur = max(float(d1a["max_sj_purity"]), float(d1b["max_sj_purity"]))
    tot_rt = round(float(d1a["runtime_seconds"]) + float(d1b["runtime_seconds"]) + float(d2["runtime_seconds"]), 2)

    c2048s = [d1_out[f"ZB9_PURE_e00_c{c}_N2048"]["N2048"]["c_mean"] for c in ("045", "100", "140")]
    d2048s = [d1_out[f"ZB9_PURE_e00_c{c}_N2048"]["N2048"]["d_MM"] for c in ("045", "100", "140")]
    basin_2048 = {
        "c0_grid": [0.45, 1.00, 1.40],
        "c_at_N2048": c2048s,
        "c_spread_N2048": round(max(c2048s) - min(c2048s), 4),
        "c_contraction_factor": round(0.95 / max(1e-6, max(c2048s) - min(c2048s)), 2),
        "c_min_over_floor": round(min(c2048s) / 0.02, 1),
        "d_at_N2048": d2048s,
        "d_spread_N2048": round(max(d2048s) - min(d2048s), 3),
    }
    print(f"  [N=2048 UNCLAMPED ZERO-BLEED BASIN] c(2048)={c2048s} (spread={basin_2048['c_spread_N2048']:.4f}, contr={basin_2048['c_contraction_factor']}x, {basin_2048['c_min_over_floor']}x floor) | d(2048)={d2048s} (spread={basin_2048['d_spread_N2048']:.3f})")

    payload = {
        "module": "C5D_N2048_Scaling_And_Mirror8_GeodesicWeyl_V1",
        "date": "2026-12-26",
        "reps_n2048": reps_2048,
        "reps_mirror8": reps_m8,
        "runtime_seconds": tot_rt,
        "max_sj_purity": max_pur,
        "block_d1_n2048_scaling": d1_out,
        "block_d1_n2048_unclamped_basin": basin_2048,
        "block_d2_mirror8_benchmark": d2["benchmark"],
        "block_d2_mirror8_distances": d2["distances"],
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C5_DIR, "c5d_n2048_scaling_and_mirror8_geodesic_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-5D COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={tot_rt:.2f}s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=("all", "d1a", "d1b", "d2", "merge"), default="all")
    args = ap.parse_args()
    p_d1a = os.path.join(C5_DIR, "_tmp_c5d_d1a.json")
    p_d1b = os.path.join(C5_DIR, "_tmp_c5d_d1b.json")
    p_d2 = os.path.join(C5_DIR, "_tmp_c5d_d2.json")

    if args.part == "d1a":
        print("==================== TRACK C-5D PART D1A (ZB9_PURE c045 & c100 at N=2048, reps=4, 2 cores) ====================")
        run_d1_subset([1, 2], p_d1a)
    elif args.part == "d1b":
        print("==================== TRACK C-5D PART D1B (ZB9_PURE c140, HUB_258, REF_MINK4D at N=2048, reps=4, 2 cores) ====================")
        run_d1_subset([3, 4, 0], p_d1b)
    elif args.part == "d2":
        run_d2_block(p_d2)
    elif args.part == "merge":
        with open(p_d1a, "r", encoding="utf-8") as f: d1a = json.load(f)
        with open(p_d1b, "r", encoding="utf-8") as f: d1b = json.load(f)
        with open(p_d2, "r", encoding="utf-8") as f: d2 = json.load(f)
        merge_and_save(d1a, d1b, d2)
    else:
        print("==================== TRACK C-5D FULL RUN (N=2048 reps=4 + Mirror #8 reps=6, 2 cores) ====================")
        d1a = run_d1_subset([1, 2], None)
        d1b = run_d1_subset([3, 4, 0], None)
        d2 = run_d2_block(None)
        merge_and_save(d1a, d1b, d2)


if __name__ == "__main__":
    main()
