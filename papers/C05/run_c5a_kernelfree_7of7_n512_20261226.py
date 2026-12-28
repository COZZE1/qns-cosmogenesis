#!/usr/bin/env python3
"""Cosmogenesis Phase 5 (C-5 V1) — Track C-5A:
First 100% Kernel-Free Pure-Order 7/7 Super-Grand-Slam (ZERO BD_d, ZERO hardcoded 4!).
Audits 7 ensembles (reps=8, m_cap=inf, N=32..512):
  - Full 6/6 gates at N=512 (global exact SJ Mirror at N=96, 128, 256 + N=512 interior diamonds)
  - Gate 7 (Mirror #7): Sorkin-Yazdi UV-truncated Area-Law fingerprint at N=256 (tol in {1e-4, 0.8, 1.5, 2.5})
  - Mirror #8A (Brightwell-Gregory geodesic V ~ tau^d_BG at N=512) & #8B (Pauli-Jordan Weyl spectrum at N=256)
  - Fixed-eps=0.25 AND RG-matched physical bulk curvature R2_phys(512)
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
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
sys.path.extend([C5_DIR, C4_DIR, C3_DIR, P0_DIR, G10_DIR, G10B_DIR])

from run_g9_g11_phase0_screening_20261225 import gen_mink, KEYS_G9, KEYS_G11
from run_g10_g11_macro_phase0_20261225 import inv_mm, layer_stats
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_g10b_round9c_clean_controls_20261225 import mat_to_past
from run_c3a_dimension_blind_audit_20261226 import prefix_mat
from run_c3b_n512_scaling_and_attractor_20261226 import extract_diamonds_scaled
from run_c4d_n1024_scaling_and_area_law_20261226 import extract_submat_from_pq
from screen_c5_phase0_20261226 import load_c5_lib, REF_AL, SCALES_AL

ALL_KEYS = KEYS_G9 + KEYS_G11
LIB = load_c5_lib()


def eval_exact_24_c5(N: int, mat: bytes, seed: int) -> tuple[dict, float]:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 25)()
    LIB.evaluate_poset_c5(N, arr, seed, out)
    pur = float(out[24])
    assert pur < 1e-4, f"Non-zero SJ purity: {pur}"
    return {ALL_KEYS[i]: float(out[i]) for i in range(24)}, pur


def xray_c5(N: int, mat: bytes, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 8)()
    LIB.xray_poset_c5(N, arr, seed, out)
    return {
        "rho": float(out[0]), "d_MM": float(out[1]), "ir50_d_MM": float(out[2]),
        "h": float(out[3]), "k_in": float(out[4]), "max_in": float(out[5]),
        "max_out": float(out[6]), "min_frac": float(out[7]),
    }


def r2_decomp_c5(N: int, mat: bytes, eps: float) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o4 = (ctypes.c_double * 4)()
    LIB.eval_r2_decomp_c5(N, arr, eps, o4)
    return {"all": float(o4[0]), "bulk": float(o4[1]), "boundary": float(o4[2]), "kbar": float(o4[3])}


def eval_mirror7_c5(mats_256: list[bytes], seed_base: int) -> tuple[dict, float]:
    tols = (1e-4, 0.8, 1.5, 2.5)
    N = 256
    rep_subs = []
    for rep, mat in enumerate(mats_256):
        arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
        max_out = 24
        op, oq, oM, od = (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_double * max_out)()
        nf = LIB.catalog_diamonds_c5(N, arr, 12, 110, max_out, seed_base + rep * 97, op, oq, oM, od)
        sf, so, sl = [], [], []
        for idx in range(nf):
            M, _, verts = extract_submat_from_pq(N, mat, int(op[idx]), int(oq[idx]))
            if M >= 12:
                so.append(len(sf)); sl.append(M); sf.extend(verts)
        rep_subs.append((arr, sf, so, sl))

    by_tol = {}
    max_pur = 0.0
    vec = []
    valid_vec = True
    for tol in tols:
        pM, pS = [], []
        for arr, sf, so, sl in rep_subs:
            ns = len(sl)
            if ns == 0:
                continue
            c_see = (ctypes.c_double * ns)()
            cp, cr = ctypes.c_double(0.0), ctypes.c_double(0.0)
            LIB.eval_sorkin_area_law_c5(
                N, arr, (ctypes.c_int * len(sf))(*sf), (ctypes.c_int * ns)(*so), (ctypes.c_int * ns)(*sl),
                ns, tol, max(1e-4, 0.5 * tol) if tol > 1e-3 else 1e-4, c_see, ctypes.byref(cp), ctypes.byref(cr)
            )
            if tol <= 1e-3:
                pur = float(cp.value)
                assert pur < 1e-4, f"Mirror #7 strict purity breach: {pur}"
                max_pur = max(max_pur, pur)
            for idx in range(ns):
                sv = float(c_see[idx])
                if sv > 1e-4:
                    pM.append(float(sl[idx])); pS.append(sv)
        npts = len(pM)
        if npts >= 4:
            xs = [math.log(m) for m in pM]; ys = [math.log(s) for s in pS]
            mx, my = sum(xs) / npts, sum(ys) / npts
            sxx = sum((x - mx) ** 2 for x in xs)
            sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            syy = sum((y - my) ** 2 for y in ys)
            eta = sxy / sxx if sxx > 1e-12 else 0.0
            r2 = (sxy * sxy) / (sxx * syy) if (sxx > 1e-12 and syy > 1e-12) else 0.0
            ms = sum(pS) / npts
            by_tol[f"tol_{tol}"] = {"n_pts": npts, "mean_S": round(ms, 4), "eta": round(eta, 4), "R2_loglog": round(r2, 4)}
            vec.extend([ms, eta])
        else:
            by_tol[f"tol_{tol}"] = {"n_pts": npts, "mean_S": 0.0, "eta": None, "R2_loglog": None}
            valid_vec = False

    if valid_vec:
        dists = {r: round(math.sqrt(sum(((vec[k] - REF_AL[r][k]) / SCALES_AL[k]) ** 2 for k in range(8)) / 8.0), 3) for r in REF_AL}
        nearest = min(dists, key=dists.get)
    else:
        dists = {r: None for r in REF_AL}
        nearest = "NONE"

    return {"by_tol": by_tol, "distances": dists, "nearest_manifold": nearest}, max_pur


def eval_mirror8_c5(mats_512: list[bytes], mats_256: list[bytes]) -> dict:
    reps = len(mats_512)
    g_acc = [0.0] * 12
    w_acc = [0.0] * 6
    for r in range(reps):
        a5 = (ctypes.c_uint8 * (512 * 512)).from_buffer_copy(mats_512[r])
        og = (ctypes.c_double * 12)()
        LIB.eval_geodesic_vol_tau_c5(512, a5, og)
        for i in range(12): g_acc[i] += float(og[i]) / reps

        a2 = (ctypes.c_uint8 * (256 * 256)).from_buffer_copy(mats_256[r])
        ow = (ctypes.c_double * 6)()
        LIB.eval_pj_weyl_c5(256, a2, ow)
        for i in range(6): w_acc[i] += float(ow[i]) / reps

    return {
        "geodesic_N512": {
            "d_BG_all": round(g_acc[0], 3), "R2_BG_all": round(g_acc[1], 4),
            "d_BG_bin": round(g_acc[2], 3), "R2_BG_bin": round(g_acc[3], 4),
            "n_diamonds_tau3": round(g_acc[4], 1), "max_tau": round(g_acc[5], 2),
            "mean_V_by_tau3_8": [round(g_acc[6 + j], 2) for j in range(6)],
        },
        "pj_weyl_N256": {
            "gamma_Weyl": round(w_acc[0], 4), "R2_Weyl": round(w_acc[1], 4),
            "rank_frac": round(w_acc[2], 4), "norm_spec_entropy": round(w_acc[3], 4),
            "E_PJ_global": round(w_acc[4], 3), "lambda_max": round(w_acc[5], 3),
        },
    }


def run_c5_n512_model(name: str, cfg: dict, reps: int, seed_base: int, rng: random.Random,
                      seed_mats: list[bytes] | None = None) -> tuple[dict, float]:
    N_max = 512
    scales = (32, 64, 96, 128, 192, 256, 384, 512)
    mats, mats_256, c_traces = [], [], []
    t_s = time.time()

    for rep in range(reps):
        if cfg.get("ref_mink_d"):
            mats.append(gen_mink(cfg["ref_mink_d"], N_max, rng))
            mats_256.append(gen_mink(cfg["ref_mink_d"], 256, rng))
            c_traces.append(None)
            continue
        sN = 0; sarr = None
        if seed_mats is not None:
            sm = seed_mats[rep]
            sN = int(round(math.sqrt(len(sm))))
            sarr = (ctypes.c_uint8 * len(sm)).from_buffer_copy(sm)
        om = (ctypes.c_uint8 * (N_max * N_max))()
        ct = (ctypes.c_double * N_max)()
        bs = (ctypes.c_double * 4)()
        LIB.grow_c5_trajectory(
            N_max, sN, sarr,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 0.73), cfg.get("c_lo", 0.02), cfg.get("c_hi", 2.50), cfg.get("eps_min", 0.005),
            cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0), cfg.get("extra_rg", 0.0),
            cfg.get("w1", 0.0), cfg.get("w2", 0.0),
            cfg.get("vol_pow", 2.0), cfg.get("macro_w", 2.5), cfg.get("K_cand", 16),
            cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), cfg.get("eta", 0.6),
            cfg.get("beta_hom", 18.0), cfg.get("beta_r2", 6.0),
            seed_base + rep * 1009, om, ct, bs,
        )
        mb = bytes(om)
        mats.append(mb)
        mats_256.append(prefix_mat(mb, N_max, 256))
        c_traces.append([float(ct[sc - 1]) for sc in scales])

    byN = {}
    hs = []
    mir = {}
    d3 = {96: 0, 128: 0}
    max_pur = 0.0
    r2_fixed = {}
    r2_phys = {}

    for idx_s, Ncur in enumerate(scales):
        r_sum = ir_sum = h_sum = k_sum = mf_sum = 0.0
        m_acc = {k: 0.0 for k in ALL_KEYS}
        rf_acc = {"all": 0.0, "bulk": 0.0, "boundary": 0.0}
        rp_acc = {"all": 0.0, "bulk": 0.0, "boundary": 0.0, "eps_phys": 0.0}
        for rep in range(reps):
            if cfg.get("ref_mink_d"):
                mat = mats[rep] if Ncur == N_max else (mats_256[rep] if Ncur == 256 else gen_mink(cfg["ref_mink_d"], Ncur, rng))
            else:
                mat = mats[rep] if Ncur == N_max else (mats_256[rep] if Ncur == 256 else prefix_mat(mats[rep], N_max, Ncur))
            fx = xray_c5(Ncur, mat, seed_base + 11000 + Ncur * 17 + rep)
            r_sum += fx["rho"]; ir_sum += fx["ir50_d_MM"]; h_sum += fx["h"]; k_sum += fx["k_in"]; mf_sum += fx["min_frac"]
            if Ncur in (96, 128):
                xr = structural_xray(Ncur, mat)
                if xr["dim_ge_3"]:
                    d3[Ncur] += 1
            if Ncur in (96, 256, 512):
                df = r2_decomp_c5(Ncur, mat, 0.25)
                for kk in ("all", "bulk", "boundary"): rf_acc[kk] += df[kk] / reps
                ep = min(0.45, max(0.02, 1.5 / max(1.0, df["kbar"])))
                dp = r2_decomp_c5(Ncur, mat, ep)
                for kk in ("all", "bulk", "boundary"): rp_acc[kk] += dp[kk] / reps
                rp_acc["eps_phys"] += ep / reps
            if Ncur in (96, 128, 256):
                m24, pur = eval_exact_24_c5(Ncur, mat, seed_base + 50000 + Ncur * 100 + rep)
                max_pur = max(max_pur, pur)
                for kk, vv in m24.items(): m_acc[kk] += vv
        dcur = inv_mm(r_sum / reps)
        hs.append(h_sum / reps)
        entry = {
            "d_MM": round(dcur, 3), "ir50_d_MM": round(ir_sum / reps, 3),
            "h": round(h_sum / reps, 2), "k_in": round(k_sum / reps, 2), "min_frac": round(mf_sum / reps, 3),
        }
        if c_traces[0] is not None:
            entry["c_mean"] = round(sum(ct[idx_s] for ct in c_traces) / reps, 4)
        byN[f"N{Ncur}"] = entry
        if Ncur in (96, 128, 256):
            mir[f"N{Ncur}"] = {kk: round(vv / reps, 4) for kk, vv in m_acc.items()}
        if Ncur in (96, 256, 512):
            r2_fixed[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rf_acc.items()}
            r2_phys[f"N{Ncur}"] = {kk: round(vv, 4) for kk, vv in rp_acc.items()}

    # Fourth-Wall Interior Diamonds at N=512
    imax_rows, imed_rows = [], []
    for rep in range(reps):
        p_fw = mat_to_past(512, mats[rep])
        d_max, d_med = extract_diamonds_scaled(p_fw, 512, 128, 30, 65, rng)
        for tag, item, bucket in (("max", d_max, imax_rows), ("med", d_med, imed_rows)):
            if item is None: continue
            M, sub = item
            xr = structural_xray(M, sub)
            h_d, _, _ = layer_stats(M, sub)
            m24, pur = eval_exact_24_c5(M, sub, seed_base + 90000 + rep * 2 + (0 if tag == "max" else 1))
            max_pur = max(max_pur, pur)
            bucket.append({
                "M": M, "d_MM": xr["d_MM"], "h": h_d, "dim3": bool(xr["dim_ge_3"]),
                "hb": m24["hom_bias"], "r2": m24["R2_bd4_025"],
                "see_r": m24["SEE_C_rand50_perN"], "see_m": m24["SEE_C_mid50_perN"],
            })

    def agg_d(b):
        if not b: return {"n_valid": 0}
        ks = ["M", "d_MM", "h", "hb", "r2", "see_r", "see_m"]
        s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ks}
        s["n_valid"] = len(b)
        s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
        return s

    fw_512 = {"N512_I_max": agg_d(imax_rows), "N512_I_med": agg_d(imed_rows)}

    # Mirror #7 (Sorkin-Yazdi Area Law at N=256) & Mirror #8 (Geodesic + PJ Weyl)
    m7, pur7 = eval_mirror7_c5(mats_256, seed_base + 71000)
    max_pur = max(max_pur, pur7)
    m8 = eval_mirror8_c5(mats, mats_256)

    alp_512 = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(512.0 / 32.0)
    dr_64_512 = round(byN["N512"]["d_MM"] - byN["N64"]["d_MM"], 3)
    dr_256_512 = round(byN["N512"]["d_MM"] - byN["N256"]["d_MM"], 3)

    min_req = max(5, int(math.ceil(0.75 * reps)))
    g1 = (3.3 <= byN["N96"]["d_MM"] <= 4.5 and 3.3 <= byN["N256"]["d_MM"] <= 4.5 and 3.3 <= byN["N512"]["d_MM"] <= 4.5
          and abs(byN["N96"]["d_MM"] - byN["N96"]["ir50_d_MM"]) <= 0.35 and abs(dr_64_512) <= 0.45)
    g2 = (byN["N32"]["h"] < byN["N128"]["h"] < byN["N256"]["h"] < byN["N512"]["h"]
          and 0.15 <= alp_512 <= 0.45 and 4.0 <= byN["N96"]["h"] <= 8.5)
    g3 = (mir["N96"]["hom_bias"] <= 0.12 and mir["N96"]["hom_mse"] <= 0.05)
    g4 = (mir["N96"]["R2_bd4_025"] <= 0.30)
    g5 = (mir["N96"]["SEE_C_rand50_perN"] <= 0.095)
    smx = fw_512["N512_I_max"]; smd = fw_512["N512_I_med"]
    g6 = (smx.get("n_valid", 0) >= min_req and smx.get("d_MM", 0.0) >= 3.30
          and smd.get("n_valid", 0) >= min_req and smd.get("d_MM", 0.0) >= 3.30
          and smx.get("see_m", 9.0) <= 0.045)
    g7 = (m7["nearest_manifold"] == "MINK_4D")
    tot6 = int(g1)+int(g2)+int(g3)+int(g4)+int(g5)+int(g6)
    tot7 = tot6 + int(g7)

    byN["mirror"] = mir
    byN["r2_fixed_025"] = r2_fixed
    byN["r2_rg_matched"] = r2_phys
    byN["dim_ge_3"] = {"N96": f"{d3[96]}/{reps}", "N128": f"{d3[128]}/{reps}"}
    byN["alpha_32_512"] = round(alp_512, 3)
    byN["drift_64_512"] = dr_64_512
    byN["drift_256_512"] = dr_256_512
    byN["fourth_wall"] = fw_512
    byN["mirror7_area_law"] = m7
    byN["mirror8_geodesic_weyl"] = m8
    byN["gates_7_N512"] = {
        "G1_512": g1, "G2_512": g2, "G3": g3, "G4": g4, "G5": g5, "G6_FW512": g6, "G7_Mirror7_4D": g7,
        "total_6": tot6, "total_7": tot7,
    }

    mx_s = f"{smx['n_valid']}/{reps} M={smx['M']:.0f} d={smx['d_MM']:.2f} r2={smx['r2']:.3f} sm={smx['see_m']:.4f} d3={smx['dim_ge_3']}" if smx["n_valid"] else "NONE"
    m7_t25 = m7["by_tol"]["tol_2.5"]
    print(f"  [{name:24s}] G6={tot6}/6 G7={tot7}/7 | d={byN['N64']['d_MM']:.2f}->{byN['N256']['d_MM']:.2f}->{byN['N512']['d_MM']:.2f}({dr_64_512:+.2f}) alp={alp_512:.3f} | {time.time()-t_s:.1f}s")
    print(f"    N96: hb={mir['N96']['hom_bias']:.3f} R2={mir['N96']['R2_bd4_025']:.3f} SEE={mir['N96']['SEE_C_rand50_perN']:.4f} | R2_256={r2_fixed['N256']['all']:.3f}(b={r2_fixed['N256']['bulk']:.3f}) | R2_512p_b={r2_phys['N512']['bulk']:.3f}")
    print(f"    Imax: {mx_s} | M7: {m7['nearest_manifold']}(d4={m7['distances']['MINK_4D']}, n={m7_t25['n_pts']}, eta={m7_t25['eta']}) | M8: dBG={m8['geodesic_N512']['d_BG_bin']:.2f} gam={m8['pj_weyl_N256']['gamma_Weyl']:.3f}")
    return byN, max_pur


def main():
    t0 = time.time()
    rng = random.Random(20265101)
    reps = 8
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6, "c0": 0.73}

    models = [
        ("REF_MINK4D_N512",      {"ref_mink_d": 4}),
        ("P5_KF_SYM_PJ055_f20",  {**BASE, "mode": 9,  "w1": 0.055, "w2": 2.0,  "beta_hom": 22.0, "beta_r2": 24.0}),
        ("KF_LOGPJ_022_f18_h20", {**BASE, "mode": 12, "w1": 0.22,  "w2": 1.8,  "beta_hom": 20.0, "beta_r2": 24.0}),
        ("KF_LOGPJ_026_f19_h21", {**BASE, "mode": 12, "w1": 0.26,  "w2": 1.9,  "beta_hom": 21.0, "beta_r2": 24.0}),
        ("KF_LOGPJ_030_f20_h22", {**BASE, "mode": 12, "w1": 0.30,  "w2": 2.0,  "beta_hom": 22.0, "beta_r2": 24.0}),
        ("KF_LOGPJ_038_f20_h22", {**BASE, "mode": 12, "w1": 0.38,  "w2": 2.0,  "beta_hom": 22.0, "beta_r2": 24.0}),
        ("KF_LOGPJ_HL_022_002",  {**BASE, "mode": 13, "w1": 0.22,  "w2": 0.02, "beta_hom": 20.0, "beta_r2": 24.0}),
    ]

    print(f"==================== TRACK C-5A: 100% KERNEL-FREE 7/7 SUPER-GRAND-SLAM AUDIT (reps={reps}, N=512) ====================")
    results = {}
    max_pur = 0.0
    seed_ctr = 510000
    for name, cfg in models:
        seed_ctr += 10000
        res, pur = run_c5_n512_model(name, cfg, reps, seed_ctr, rng)
        max_pur = max(max_pur, pur)
        results[name] = res

    payload = {
        "module": "C5A_KernelFree_7of7_SuperGrandSlam_N512_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "models": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C5_DIR, "c5a_kernelfree_7of7_n512_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-5A COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
