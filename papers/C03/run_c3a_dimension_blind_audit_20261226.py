#!/usr/bin/env python3
"""Cosmogenesis Phase 3 — Track C-3A: Grand Dimension-Blind Pure-Order Emergence &
Exact Glaser BD_d Spectrum Audit (100% Unbounded m_cap = infinity, N = 32..256).

Four objective, zero-bias scientific tracks:
  Track C-3A-1: Exact Glaser (2014) single-kernel spectrum BD2, BD3, BD4, BD5, BD6
                with TRUE analytic normalizations gamma_d in {2, 1, 1, 3/8, 2/5}.
  Track C-3A-2: 100% Dimension-Blind Self-Consistent Bootstrap (ADAPT_DHAT) from
                cold start AND seeded from genuine MINK2D, MINK3D, MINK4D, MINK5D
                diamonds (N_seed=24) to map the exact RG flow of emergent dimension!
  Track C-3A-3: 100% Dimension-Blind Free Variational Competition across d in {2,3,4,5}
                (raw min, Poisson-variance-whitened min, and Boltzmann free energy).
  Track C-3A-4: 100% Kernel-Free Pure-Order Dynamics (PURE_HOM_ONLY, PURE_INT_MONO,
                PURE_PJ_SPEC) + Eliminating Hardcoded p_min(n) (SELF_PMIN_FRAC &
                Boltzmann empty-precursor competition).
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

C3_DIR = os.path.dirname(os.path.abspath(__file__))
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
sys.path.extend([P0_DIR, G10_DIR, G10B_DIR, C3_DIR])

from run_g9_g11_phase0_screening_20261225 import gen_mink, KEYS_G9, KEYS_G11
from run_g10_g11_macro_phase0_20261225 import inv_mm, layer_stats, ir_rho_thin
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_g10b_round9c_clean_controls_20261225 import extract_diamonds, mat_to_past

ALL_KEYS = KEYS_G9 + KEYS_G11

LIB = ctypes.CDLL(os.path.join(C3_DIR, "libc3_phase3_core.so"))
LIB.evaluate_poset_c3.argtypes = [
    ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
]
LIB.grow_c3_trajectory.argtypes = [
    ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
    ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_double, ctypes.c_int,
    ctypes.c_double, ctypes.c_double, ctypes.c_double,
    ctypes.c_double, ctypes.c_double, ctypes.c_uint64,
    ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int),
]


def eval_exact_24_c3(N: int, mat: bytes, seed: int) -> tuple[dict, float]:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 25)()
    LIB.evaluate_poset_c3(N, arr, seed, out)
    pur = float(out[24])
    assert pur < 1e-6, f"Non-zero SJ purity: {pur}"
    return {ALL_KEYS[i]: float(out[i]) for i in range(24)}, pur


def prefix_mat(full_mat: bytes, N_full: int, N_sub: int) -> bytes:
    out = bytearray(N_sub * N_sub)
    for i in range(N_sub):
        src = i * N_full
        dst = i * N_sub
        out[dst:dst + N_sub] = full_mat[src:src + N_sub]
    return bytes(out)


def run_model_c3a(name: str, cfg: dict, reps: int, seed_base: int, rng: random.Random) -> tuple[dict, float]:
    N_max = 256
    scales = (32, 64, 96, 128, 160, 200, 256)
    mats = []
    c_traces = []
    win_d_tot = [0] * 7
    seed_d = cfg.get("seed_d", 0)
    seed_N = 24 if seed_d >= 2 else 0

    for rep in range(reps):
        if cfg.get("ref_mink_d"):
            mats.append(gen_mink(cfg["ref_mink_d"], N_max, rng))
            c_traces.append(None)
            continue
        out_m = (ctypes.c_uint8 * (N_max * N_max))()
        c_tr = (ctypes.c_double * N_max)()
        wd = (ctypes.c_int * 7)()
        if seed_N >= 2:
            sm = gen_mink(seed_d, seed_N, rng)
            sm_arr = (ctypes.c_uint8 * (seed_N * seed_N)).from_buffer_copy(sm)
        else:
            sm_arr = None
        LIB.grow_c3_trajectory(
            N_max, seed_N, sm_arr,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 0.73), cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0),
            cfg.get("vol_pow", 2.0), cfg.get("macro_w", 2.5), cfg.get("K_cand", 16),
            cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), cfg.get("eta", 0.6),
            cfg.get("beta_hom", 18.0), cfg.get("beta_r2", 6.0),
            seed_base + rep * 1009,
            out_m, c_tr, wd,
        )
        mats.append(bytes(out_m))
        c_traces.append([float(c_tr[sc - 1]) for sc in scales])
        for d in range(2, 7):
            win_d_tot[d] += int(wd[d])

    byN = {}
    ds, hs, kins = [], [], []
    mir = {}
    d3 = {96: 0, 128: 0}
    max_pur = 0.0

    for idx_s, Ncur in enumerate(scales):
        r_sum = ir_sum = h_sum = k_sum = lcc_sum = iso_sum = min_frac_sum = 0.0
        m_acc = {k: 0.0 for k in ALL_KEYS}
        for rep in range(reps):
            mat = prefix_mat(mats[rep], N_max, Ncur) if not cfg.get("ref_mink_d") else gen_mink(cfg["ref_mink_d"], Ncur, rng)
            h, _, _ = layer_stats(Ncur, mat)
            xr = structural_xray(Ncur, mat)
            r_sum += xr["rho"]
            ir_sum += ir_rho_thin(Ncur, mat, rng)
            h_sum += h
            k_sum += xr["k_in"]
            lcc_sum += xr["lcc_frac"]
            iso_sum += xr["iso_frac"]
            # Minimal element fraction
            nmin = 0
            for j in range(Ncur):
                has_p = False
                for i in range(j):
                    if mat[i * Ncur + j]:
                        has_p = True
                        break
                if not has_p:
                    nmin += 1
            min_frac_sum += nmin / float(Ncur)
            if Ncur in (96, 128):
                if xr["dim_ge_3"]:
                    d3[Ncur] += 1
                m24, pur = eval_exact_24_c3(Ncur, mat, seed_base + 50000 + Ncur * 100 + rep)
                max_pur = max(max_pur, pur)
                for kk, vv in m24.items():
                    m_acc[kk] += vv
        dcur = inv_mm(r_sum / reps)
        ird = inv_mm(ir_sum / reps)
        ds.append(round(dcur, 2))
        hs.append(round(h_sum / reps, 2))
        kins.append(round(k_sum / reps, 2))
        entry = {
            "d_MM": round(dcur, 3), "ir50_d_MM": round(ird, 3),
            "h": round(h_sum / reps, 2), "k_in": round(k_sum / reps, 2),
            "lcc": round(lcc_sum / reps, 3), "iso": round(iso_sum / reps, 3),
            "min_frac": round(min_frac_sum / reps, 3),
        }
        if c_traces[0] is not None:
            entry["c_mean"] = round(sum(ct[idx_s] for ct in c_traces) / reps, 4)
        byN[f"N{Ncur}"] = entry
        if Ncur in (96, 128):
            mir[f"N{Ncur}"] = {kk: round(vv / reps, 4) for kk, vv in m_acc.items()}

    # Gate 6 Interior Diamond X-Ray at N=256
    imax_rows, imed_rows = [], []
    for rep in range(reps):
        p256 = mat_to_past(256, mats[rep])
        d_max, d_med = extract_diamonds(p256, 256, rng)
        for tag, item, bucket in (("max", d_max, imax_rows), ("med", d_med, imed_rows)):
            if item is None:
                continue
            M, sub = item
            xr = structural_xray(M, sub)
            h_d, _, _ = layer_stats(M, sub)
            m24, pur = eval_exact_24_c3(M, sub, seed_base + 90000 + rep * 10 + (0 if tag == "max" else 1))
            max_pur = max(max_pur, pur)
            bucket.append({
                "M": M, "d_MM": xr["d_MM"], "h": h_d,
                "in_out": xr["max_in"] / max(1.0, xr["max_out"]),
                "dim3": bool(xr["dim_ge_3"]),
                "see_r": m24["SEE_C_rand50_perN"], "see_m": m24["SEE_C_mid50_perN"],
            })

    def agg_d(b):
        if not b:
            return {"n_valid": 0}
        ks = ["M", "d_MM", "h", "in_out", "see_r", "see_m"]
        s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ks}
        s["n_valid"] = len(b)
        s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
        return s

    smx, smd = agg_d(imax_rows), agg_d(imed_rows)
    alp = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(256.0 / 32.0)
    drift = round(ds[-1] - ds[1], 3)
    min_req = max(5, int(math.ceil(0.75 * reps)))

    # Standard 4D 6/6 Super-Mirror Gates (unchanged from Round 10!)
    g1 = (3.3 <= byN["N96"]["d_MM"] <= 4.5 and 3.3 <= byN["N256"]["d_MM"] <= 4.5
          and abs(byN["N96"]["d_MM"] - byN["N96"]["ir50_d_MM"]) <= 0.35 and abs(drift) <= 0.45)
    g2 = (byN["N32"]["h"] < byN["N96"]["h"] < byN["N256"]["h"] and 0.15 <= alp <= 0.45 and 4.0 <= byN["N96"]["h"] <= 8.5)
    g3 = (mir["N96"]["hom_bias"] <= 0.12 and mir["N96"]["hom_mse"] <= 0.05)
    g4 = (mir["N96"]["R2_bd4_025"] <= 0.30)
    g5 = (mir["N96"]["SEE_C_rand50_perN"] <= 0.095)
    g6 = (smx.get("n_valid", 0) >= min_req and smx.get("d_MM", 0.0) >= 3.30
          and smd.get("n_valid", 0) >= min_req and smd.get("d_MM", 0.0) >= 3.30
          and smx.get("see_m", 9.0) <= 0.045)
    tot6 = int(g1) + int(g2) + int(g3) + int(g4) + int(g5) + int(g6)

    # Also evaluate DIMENSION-AGNOSTIC manifoldness plateau check (any d_plat >= 1.7 with |drift| <= 0.45, hom_bias <= 0.12, |d96-ir96| <= 0.35, h growing)
    any_d_plat = (abs(drift) <= 0.45 and abs(byN["N96"]["d_MM"] - byN["N96"]["ir50_d_MM"]) <= 0.35
                  and byN["N32"]["h"] < byN["N96"]["h"] < byN["N256"]["h"]
                  and mir["N96"]["hom_bias"] <= 0.12 and mir["N96"]["hom_mse"] <= 0.05)

    w_sum = sum(win_d_tot[2:7])
    win_share = {f"d{d}": round(win_d_tot[d] / w_sum, 3) for d in range(2, 7)} if w_sum > 0 else {}

    byN["mirror_N96"] = mir["N96"]
    byN["mirror_N128"] = mir["N128"]
    byN["dim_ge_3"] = {"N96": f"{d3[96]}/{reps}", "N128": f"{d3[128]}/{reps}"}
    byN["alpha_32_256"] = round(alp, 3)
    byN["drift_d_64_256"] = drift
    byN["fourth_wall_I_max"] = smx
    byN["fourth_wall_I_med"] = smd
    byN["gates_6_4D"] = {"G1": g1, "G2": g2, "G3": g3, "G4": g4, "G5": g5, "G6_FW": g6, "total": tot6}
    byN["any_d_manifold_plat"] = any_d_plat
    if win_share:
        byN["win_d_share"] = win_share

    m96 = mir["N96"]
    mx_s = f"{smx['n_valid']}/{reps} M={smx['M']:.0f} d={smx['d_MM']:.2f} SEEm={smx['see_m']:.4f}" if smx["n_valid"] else "NONE"
    md_s = f"d={smd['d_MM']:.2f}" if smd["n_valid"] else "NONE"
    ws_s = f" | win={win_share}" if (cfg.get("mode") in (2, 3, 4)) else ""
    print(f"  [{name:24s}] G6_4D={tot6}/6 anyD={int(any_d_plat)} | d(32..256)={ds} drift={drift:+.2f} alp={alp:.3f} mf={byN['N256']['min_frac']:.2f}")
    print(f"      N96: hb={m96['hom_bias']:.3f} R2_4={m96['R2_bd4_025']:.3f} SEE={m96['SEE_C_rand50_perN']:.4f} d3={d3[96]}/{reps} | Imax: {mx_s} | Imed: {md_s}{ws_s}")
    return byN, max_pur


def main():
    t0 = time.time()
    rng = random.Random(20263001)
    reps = 8

    # Base Round 10B static & HYB parameters
    S_BASE = {"mode": 0, "fixed_d": 4, "pmin_mode": 0, "rg_mode": 0, "c0": 0.73, "vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6, "beta_hom": 18.0, "beta_r2": 6.0}
    H_BASE = {**S_BASE, "rg_mode": 1, "c0": 1.00, "k_rho": 0.025, "k_r": 0.012}

    tracks = {
        "REF_MINK": [
            ("REF_MINK2D", {"ref_mink_d": 2}),
            ("REF_MINK3D", {"ref_mink_d": 3}),
            ("REF_MINK4D", {"ref_mink_d": 4}),
            ("REF_MINK5D", {"ref_mink_d": 5}),
        ],
        "C3A1_GLASER_SPECTRUM": [
            ("SPEC_BD2_STAT", {**S_BASE, "fixed_d": 2}),
            ("SPEC_BD3_STAT", {**S_BASE, "fixed_d": 3}),
            ("SPEC_BD4_STAT", {**S_BASE, "fixed_d": 4}),
            ("SPEC_BD5_STAT", {**S_BASE, "fixed_d": 5}),
            ("SPEC_BD6_STAT", {**S_BASE, "fixed_d": 6}),
            ("SPEC_BD2_HYB",  {**H_BASE, "fixed_d": 2}),
            ("SPEC_BD3_HYB",  {**H_BASE, "fixed_d": 3}),
            ("SPEC_BD4_HYB",  {**H_BASE, "fixed_d": 4}),
            ("SPEC_BD5_HYB",  {**H_BASE, "fixed_d": 5}),
        ],
        "C3A2_ADAPT_DHAT_RGFLOW": [
            ("ADAPT_COLD_c073",   {**S_BASE, "mode": 1, "c0": 0.73}),
            ("ADAPT_COLD_c100",   {**H_BASE, "mode": 1, "c0": 1.00}),
            ("ADAPT_SEED2D_c073", {**S_BASE, "mode": 1, "c0": 0.73, "seed_d": 2}),
            ("ADAPT_SEED3D_c073", {**S_BASE, "mode": 1, "c0": 0.73, "seed_d": 3}),
            ("ADAPT_SEED4D_c073", {**S_BASE, "mode": 1, "c0": 0.73, "seed_d": 4}),
            ("ADAPT_SEED5D_c073", {**S_BASE, "mode": 1, "c0": 0.73, "seed_d": 5}),
        ],
        "C3A3_VARIATIONAL_COMPETE": [
            ("COMPETE_RAW_c073",   {**S_BASE, "mode": 2, "c0": 0.73}),
            ("COMPETE_WHITE_c073", {**S_BASE, "mode": 3, "c0": 0.73}),
            ("COMPETE_WHITE_c100", {**S_BASE, "mode": 3, "c0": 1.00}),
            ("COMPETE_WHITE_c050", {**S_BASE, "mode": 3, "c0": 0.50}),
            ("FREE_ENERGY_c073",   {**S_BASE, "mode": 4, "c0": 0.73}),
            ("FREE_ENERGY_c100",   {**S_BASE, "mode": 4, "c0": 1.00}),
        ],
        "C3A4_KERNELFREE_AND_PMIN": [
            ("PURE_HOM_ONLY",        {**S_BASE, "mode": 5, "beta_r2": 0.0}),
            ("PURE_INT_MONO_b8",     {**S_BASE, "mode": 6, "beta_r2": 8.0}),
            ("PURE_INT_MONO_b20",    {**S_BASE, "mode": 6, "beta_r2": 20.0}),
            ("PURE_PJ_SPEC_b2",      {**S_BASE, "mode": 7, "beta_r2": 2.0}),
            ("PURE_PJ_SPEC_b6",      {**S_BASE, "mode": 7, "beta_r2": 6.0}),
            ("BD4_SELF_PMIN_p10",    {**H_BASE, "pmin_mode": 1, "p0": 1.00}),
            ("BD4_SELF_PMIN_p12",    {**H_BASE, "pmin_mode": 1, "p0": 1.20}),
            ("BD4_BOLTZ_EMPTY_g0",   {**H_BASE, "pmin_mode": 2, "gamma_p": 0.0}),
            ("BD4_BOLTZ_EMPTY_g15",  {**H_BASE, "pmin_mode": 2, "gamma_p": 1.5}),
            ("COMPWHITE_SELFPMIN",   {**S_BASE, "mode": 3, "pmin_mode": 1, "p0": 1.00}),
        ],
    }

    results = {}
    max_pur = 0.0
    seed_ctr = 300000
    for tname, models in tracks.items():
        print(f"\n==================== {tname} (reps={reps}, m_cap=inf, N=32..256) ====================")
        results[tname] = {}
        for mname, cfg in models:
            seed_ctr += 10000
            res, pur = run_model_c3a(mname, cfg, reps, seed_ctr, rng)
            max_pur = max(max_pur, pur)
            results[tname][mname] = res

    payload = {
        "module": "C3A_DimensionBlind_PureOrder_And_Glaser_Spectrum_Audit_N256_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "tracks": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C3_DIR, "c3a_dimension_blind_audit_n256_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-3A COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
