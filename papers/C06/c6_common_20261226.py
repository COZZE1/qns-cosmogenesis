#!/usr/bin/env python3
"""Shared C99+LAPACK evaluator, Seventh-Obstruction diagnostic, and 8/8 Octa-Grand-Slam
harness for Cosmogenesis Paper 7 (C-6 V1: Phase 6).
All calls route exclusively through `libc6_phase6_core.so` (2048-bit bit-deterministic engine).
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import time

C6_DIR = os.path.dirname(os.path.abspath(__file__))
C5_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c5_phase5_7of7_hubble_n2048_geodesic_20261226"
C4_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c4_phase4_pureorder_n1024_arealaw_20261226"
C3_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c3_phase3_dimblind_and_n512_20261226"
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
for _d in (C6_DIR, C5_DIR, C4_DIR, C3_DIR, P0_DIR, G10_DIR, G10B_DIR):
    if _d not in sys.path:
        sys.path.append(_d)

from run_g9_g11_phase0_screening_20261225 import gen_mink, gen_kr3, KEYS_G9, KEYS_G11
from run_g10_g11_macro_phase0_20261225 import inv_mm, layer_stats
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_g10b_round9c_clean_controls_20261225 import mat_to_past
from run_c3a_dimension_blind_audit_20261226 import prefix_mat
from run_c3b_n512_scaling_and_attractor_20261226 import extract_diamonds_scaled
from run_c4c_hubble_and_cov44_uv_ir_thaw_20261226 import certify_poset_dim_le_2, draw_cov44_uv_seeds
from run_c4d_n1024_scaling_and_area_law_20261226 import extract_submat_from_pq
from screen_c5_phase0_20261226 import REF_AL, SCALES_AL

ALL_KEYS = KEYS_G9 + KEYS_G11

# Frozen Paper-6 (C-5D Block D2, reps=6) Mirror #8 flat continuum reference vectors:
# [d_BG_bin(N=512), gamma_Weyl(N=256), norm_spec_entropy(N=256), E_PJ_global(N=256)]
M8_REFS = {
    "MINK_2D": [1.723, 1.0500, 0.2360, 72.74],
    "MINK_3D": [2.378, 0.7020, 0.3990, 48.87],
    "MINK_4D": [2.931, 0.6490, 0.4850, 36.71],
    "MINK_5D": [3.014, 0.6630, 0.5680, 28.07],
}
M8_SCALES = [
    max(0.05, (max(M8_REFS[r][k] for r in M8_REFS) - min(M8_REFS[r][k] for r in M8_REFS)) / 2.0)
    for k in range(4)
]

DYAD_WIDTHS = (1.0, 1.0, 1.0, 1.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 512.0)


def load_c6_lib() -> ctypes.CDLL:
    so_path = os.path.join(C6_DIR, "libc6_phase6_core.so")
    lib = ctypes.CDLL(so_path)
    lib.evaluate_poset_c5.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.xray_poset_c5.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.eval_r2_decomp_c5.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double, ctypes.POINTER(ctypes.c_double)
    ]
    lib.catalog_diamonds_c5.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int,
        ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double),
    ]
    lib.catalog_diamonds_c5.restype = ctypes.c_int
    lib.eval_sorkin_area_law_c5.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_geodesic_vol_tau_c5.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double)
    ]
    lib.eval_pj_weyl_c5.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double)
    ]
    lib.verify_rank1_pj_c6.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_uint64)
    ]
    lib.grow_c6_trajectory.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB6 = load_c6_lib()


def eval_exact_24_c6(N: int, mat: bytes, seed: int) -> tuple[dict, float]:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 25)()
    LIB6.evaluate_poset_c5(N, arr, seed, out)
    pur = float(out[24])
    assert pur < 1e-4, f"Non-zero SJ purity: {pur}"
    return {ALL_KEYS[i]: float(out[i]) for i in range(24)}, pur


def xray_c6(N: int, mat: bytes, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 8)()
    LIB6.xray_poset_c5(N, arr, seed, out)
    return {
        "rho": float(out[0]), "d_MM": float(out[1]), "ir50_d_MM": float(out[2]),
        "h": float(out[3]), "k_in": float(out[4]), "max_in": float(out[5]),
        "max_out": float(out[6]), "min_frac": float(out[7]),
    }


def r2_decomp_c6(N: int, mat: bytes, eps: float) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o4 = (ctypes.c_double * 4)()
    LIB6.eval_r2_decomp_c5(N, arr, eps, o4)
    return {"all": float(o4[0]), "bulk": float(o4[1]), "boundary": float(o4[2]), "kbar": float(o4[3])}


def eval_mirror7_c6(mats_256: list[bytes], seed_base: int) -> tuple[dict, float]:
    tols = (1e-4, 0.8, 1.5, 2.5)
    N = 256
    rep_subs = []
    for rep, mat in enumerate(mats_256):
        arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
        max_out = 24
        op, oq, oM, od = (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_double * max_out)()
        nf = LIB6.catalog_diamonds_c5(N, arr, 12, 110, max_out, seed_base + rep * 97, op, oq, oM, od)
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
            LIB6.eval_sorkin_area_law_c5(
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


def classify_mirror8(m8_obj: dict) -> dict:
    g = m8_obj["geodesic_N512"]
    w = m8_obj["pj_weyl_N256"]
    v = [g["d_BG_bin"], w["gamma_Weyl"], w["norm_spec_entropy"], w["E_PJ_global"]]
    d_comb = {
        rn: round(math.sqrt(sum(((v[k] - M8_REFS[rn][k]) / M8_SCALES[k]) ** 2 for k in range(4)) / 4.0), 4)
        for rn in M8_REFS
    }
    d_weyl = {
        rn: round(math.sqrt(sum(((v[k] - M8_REFS[rn][k]) / M8_SCALES[k]) ** 2 for k in range(1, 4)) / 3.0), 4)
        for rn in M8_REFS
    }
    return {
        "nearest_combined": min(d_comb, key=d_comb.get),
        "distances_combined": d_comb,
        "nearest_weyl_only": min(d_weyl, key=d_weyl.get),
        "distances_weyl_only": d_weyl,
    }


def eval_mirror8_c6(mats_512: list[bytes], mats_256: list[bytes]) -> dict:
    reps = len(mats_512)
    g_acc = [0.0] * 12
    w_acc = [0.0] * 6
    for r in range(reps):
        a5 = (ctypes.c_uint8 * (512 * 512)).from_buffer_copy(mats_512[r])
        og = (ctypes.c_double * 12)()
        LIB6.eval_geodesic_vol_tau_c5(512, a5, og)
        for i in range(12): g_acc[i] += float(og[i]) / reps

        a2 = (ctypes.c_uint8 * (256 * 256)).from_buffer_copy(mats_256[r])
        ow = (ctypes.c_double * 6)()
        LIB6.eval_pj_weyl_c5(256, a2, ow)
        for i in range(6): w_acc[i] += float(ow[i]) / reps

    out = {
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
    out["classification"] = classify_mirror8(out)
    return out


def dyad_bin_py(k: int) -> int:
    if k < 4:
        return k
    b = k.bit_length() + 1
    return b if b < 12 else 11


def eval_seventh_obstruction_diag(mats: list[bytes], N: int) -> dict:
    """Directly compares linear unit-bin smoothness (Papers 4-6 mode=9/12) vs dyadic-density
    shell smoothness (Paper 7 mode=15) on past cones of the last N//4 elements of each poset."""
    lin_vals, lin_tail_fracs, dyad_vals, max_ks = [], [], [], []
    for mat in mats:
        past = [0] * N
        fut = [0] * N
        for i in range(N):
            base = i * N
            for j in range(i + 1, N):
                if mat[base + j]:
                    past[j] |= (1 << i)
                    fut[i] |= (1 << j)
        for v in range((3 * N) // 4, N):
            pv = past[v]
            tot = pv.bit_count()
            if tot < 6:
                continue
            hist = {}
            db = [0] * 12
            mxk = 0
            m = pv
            while m:
                lsb = m & -m
                x = lsb.bit_length() - 1
                m ^= lsb
                k = (fut[x] & pv).bit_count()
                hist[k] = hist.get(k, 0) + 1
                db[dyad_bin_py(k)] += 1
                if k > mxk:
                    mxk = k
            # Linear unit-bin smoothness (exact match to pure_interval_mono_err)
            mon_all = 0.0
            mon_tail = 0.0
            for k in range(mxk):
                hk = hist.get(k, 0)
                hk1 = hist.get(k + 1, 0)
                if hk1 > hk:
                    d = float(hk1 - hk)
                    mon_all += d
                    if k + 1 >= 4:
                        mon_tail += d
            conv_lin = 0.0
            for k in range(1, mxk):
                lh = math.log(hist.get(k, 0) + 0.5)
                la = 0.5 * (math.log(hist.get(k - 1, 0) + 0.5) + math.log(hist.get(k + 1, 0) + 0.5))
                if lh > la:
                    conv_lin += (lh - la)
            e_lin = (mon_all / tot) + 0.25 * (conv_lin / (mxk + 1.0))
            tfrac = (mon_tail / mon_all) if mon_all > 0.0 else 0.0
            # Dyadic-density shell smoothness (exact match to pure_dyad_mono_err)
            dens = [db[b] / DYAD_WIDTHS[b] for b in range(12)]
            dsum = sum(dens)
            last = max(b for b in range(12) if db[b] > 0)
            mon_d = sum(max(0.0, dens[b + 1] - dens[b]) for b in range(last))
            conv_d = 0.0
            for b in range(1, last):
                lh = math.log(dens[b] + 0.25)
                la = 0.5 * (math.log(dens[b - 1] + 0.25) + math.log(dens[b + 1] + 0.25))
                if lh > la:
                    conv_d += (lh - la)
            e_dyad = (mon_d / (dsum + 1e-9)) + 0.25 * (conv_d / (last + 1.0))
            lin_vals.append(e_lin)
            lin_tail_fracs.append(tfrac)
            dyad_vals.append(e_dyad)
            max_ks.append(mxk)
    nv = max(1, len(lin_vals))
    return {
        "n_cones": len(lin_vals),
        "lin_smooth_mean": round(sum(lin_vals) / nv, 4),
        "lin_tail_kge4_frac": round(sum(lin_tail_fracs) / nv, 4),
        "dyad_smooth_mean": round(sum(dyad_vals) / nv, 4),
        "dyad_to_lin_ratio": round((sum(dyad_vals) / nv) / max(1e-9, (sum(lin_vals) / nv)), 4),
        "mean_max_k": round(sum(max_ks) / nv, 2),
    }


def run_c6_n512_model(name: str, cfg: dict, reps: int, seed_base: int, rng_seed: int,
                      seed_mats: list[bytes] | None = None, with_obstruction_diag: bool = False) -> tuple[dict, float]:
    rng = random.Random(rng_seed)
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
        LIB6.grow_c6_trajectory(
            N_max, sN, sarr,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 0.73), cfg.get("c_lo", 0.02), cfg.get("c_hi", 2.50), cfg.get("eps_min", 0.005),
            cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0), cfg.get("extra_rg", 0.0),
            cfg.get("w1", 0.0), cfg.get("w2", 0.0),
            cfg.get("vol_pow", 2.0), cfg.get("macro_w", 2.5), cfg.get("K_cand", 16),
            cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), cfg.get("eta", 0.6),
            cfg.get("beta_hom", 20.0), cfg.get("beta_r2", 24.0),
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
            fx = xray_c6(Ncur, mat, seed_base + 11000 + Ncur * 17 + rep)
            r_sum += fx["rho"]; ir_sum += fx["ir50_d_MM"]; h_sum += fx["h"]; k_sum += fx["k_in"]; mf_sum += fx["min_frac"]
            if Ncur in (96, 128):
                xr = structural_xray(Ncur, mat)
                if xr["dim_ge_3"]:
                    d3[Ncur] += 1
            if Ncur in (96, 256, 512):
                df = r2_decomp_c6(Ncur, mat, 0.25)
                for kk in ("all", "bulk", "boundary"): rf_acc[kk] += df[kk] / reps
                ep = min(0.45, max(0.02, 1.5 / max(1.0, df["kbar"])))
                dp = r2_decomp_c6(Ncur, mat, ep)
                for kk in ("all", "bulk", "boundary"): rp_acc[kk] += dp[kk] / reps
                rp_acc["eps_phys"] += ep / reps
            if Ncur in (96, 128, 256):
                m24, pur = eval_exact_24_c6(Ncur, mat, seed_base + 50000 + Ncur * 100 + rep)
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
            m24, pur = eval_exact_24_c6(M, sub, seed_base + 90000 + rep * 2 + (0 if tag == "max" else 1))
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
    m7, pur7 = eval_mirror7_c6(mats_256, seed_base + 71000)
    max_pur = max(max_pur, pur7)
    m8 = eval_mirror8_c6(mats, mats_256)
    m8_cls = m8["classification"]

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
    g8 = (m8_cls["nearest_combined"] == "MINK_4D")
    tot6 = int(g1)+int(g2)+int(g3)+int(g4)+int(g5)+int(g6)
    tot7 = tot6 + int(g7)
    tot8 = tot7 + int(g8)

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
    byN["gates_8_N512"] = {
        "G1_512": g1, "G2_512": g2, "G3": g3, "G4": g4, "G5": g5, "G6_FW512": g6,
        "G7_Mirror7_4D": g7, "G8_Mirror8_4D": g8,
        "total_6": tot6, "total_7": tot7, "total_8": tot8,
    }
    if with_obstruction_diag:
        byN["seventh_obstruction_diag"] = eval_seventh_obstruction_diag(mats, N_max)

    mx_s = f"{smx['n_valid']}/{reps} M={smx['M']:.0f} d={smx['d_MM']:.2f} r2={smx['r2']:.3f} sm={smx['see_m']:.4f} d3={smx['dim_ge_3']}" if smx["n_valid"] else "NONE"
    print(f"  [{name:26s}] G6={tot6}/6 G7={tot7}/7 G8={tot8}/8 | d={byN['N64']['d_MM']:.2f}->{byN['N256']['d_MM']:.2f}->{byN['N512']['d_MM']:.2f}({dr_64_512:+.2f}) alp={alp_512:.3f} | {time.time()-t_s:.1f}s", flush=True)
    print(f"    N96: hb={mir['N96']['hom_bias']:.3f} R2={mir['N96']['R2_bd4_025']:.3f} SEE={mir['N96']['SEE_C_rand50_perN']:.4f} | R2_512p_b={r2_phys['N512']['bulk']:.4f} | Imax: {mx_s}", flush=True)
    print(f"    M7={m7['nearest_manifold']}(d4={m7['distances']['MINK_4D']}) | M8={m8_cls['nearest_combined']}(d4={m8_cls['distances_combined']['MINK_4D']}, d3={m8_cls['distances_combined']['MINK_3D']}, dBG={m8['geodesic_N512']['d_BG_bin']:.2f}, H={m8['pj_weyl_N256']['norm_spec_entropy']:.3f}, gam={m8['pj_weyl_N256']['gamma_Weyl']:.3f})", flush=True)
    return byN, max_pur
