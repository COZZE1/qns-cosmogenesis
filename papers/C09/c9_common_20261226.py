#!/usr/bin/env python3
"""Shared 4096-bit C99+LAPACK evaluator, Exact Analytical GR & Rindler Horizon Sprinklers,
Mirror #9 (Discrete Vacuum Einstein & Retarded 4D Huygens), Mirror #10 (Physical 4D SJ QFT
Vacuum from E_BD = G_R - G_R^T), NEW Mirror #11 (Physical 4D SJ QFT Nested-Diamond Area Law,
Exact Modular Hamiltonian Temperature & Bose-Einstein Occupation, Exact Spacelike-Diamond
Subadditivity & Strong Subadditivity SSA, Zero Cross-Commutator Microcausality), and
11/11 Undeca-Grand-Slam harness (ZERO relaxation on Paper-9 Gates 1-10 + Gate 11 Mirror #11)
for Cosmogenesis Paper 10 (C-9 V1: Phase 9).
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import time

C9_DIR = os.path.dirname(os.path.abspath(__file__))
C8_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c8_phase8_10of10_n2048_ricci_cure_physical_4d_qft_gr_20261226"
C7_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c7_phase7_selfconsistent_rg_einstein_gw_20261226"
C6_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c6_phase6_8of8_dyadic_rank1pj_du2048_20261226"
C5_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c5_phase5_7of7_hubble_n2048_geodesic_20261226"
C4_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c4_phase4_pureorder_n1024_arealaw_20261226"
C3_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c3_phase3_dimblind_and_n512_20261226"
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
for _d in (C9_DIR, C8_DIR, C7_DIR, C6_DIR, C5_DIR, C4_DIR, C3_DIR, P0_DIR, G10_DIR, G10B_DIR):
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
from c6_common_20261226 import M8_REFS, M8_SCALES, classify_mirror8, DYAD_WIDTHS
from c7_common_20261226 import M9_REFS, M9_SCALES, classify_mirror9
from c8_common_20261226 import M10_REFS, M10_SCALES, classify_mirror10

ALL_KEYS = KEYS_G9 + KEYS_G11

# Frozen Mirror #11 flat continuum reference vectors calibrated on 8 independent flat seeds (710000+):
# 100% covariant / label-invariant 4-vector: [eta_full, T_mod_diam, n_BE_diam, log10(mean_MI_spacelike + 1e-4)]
M11_REFS = {
    "MINK_2D": [0.6725, 1.4929, 5.0861, -0.9852],
    "MINK_3D": [0.9792, 1.5567, 8.3458, -1.6977],
    "MINK_4D": [1.3632, 1.1079, 2.8769, -2.1720],
    "MINK_5D": [0.6884, 0.7168, 0.4929, -2.2132],
}
M11_SCALES = [
    max(0.05, (max(M11_REFS[r][k] for r in M11_REFS) - min(M11_REFS[r][k] for r in M11_REFS)) / 2.0)
    for k in range(4)
]


def load_c9_lib() -> ctypes.CDLL:
    so_path = os.path.join(C9_DIR, "libc9_phase9_core.so")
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
    lib.gen_ds4_c7.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8)
    ]
    lib.gen_flrw_c8.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8)
    ]
    lib.gen_ads4_c8.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8)
    ]
    lib.gen_ppw4_pol_c8.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8)
    ]
    lib.gen_weak_schw_c8.argtypes = [
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8)
    ]
    lib.eval_mirror9_c7.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.eval_mirror10_c8.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.eval_mirror11_c9.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.eval_rindler_horizon_c9.argtypes = [
        ctypes.c_int, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.grow_c9_trajectory.argtypes = [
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
    lib.grow_c9_trajectory_ckpt.argtypes = list(lib.grow_c9_trajectory.argtypes) + [
        ctypes.c_int, ctypes.c_char_p, ctypes.c_char_p,
    ]
    return lib


LIB9 = load_c9_lib()


def slice_mat(mat: bytes, N: int, lo: int, hi: int) -> bytes:
    """Extract contiguous induced sub-poset mat[lo:hi, lo:hi] (exact late-time IR causal epoch)."""
    m = hi - lo
    out = bytearray(m * m)
    for i in range(m):
        src_off = (lo + i) * N + lo
        out[i * m : (i + 1) * m] = mat[src_off : src_off + m]
    return bytes(out)


def gen_ds4_c9(N: int, L_curv: float, seed: int) -> bytes:
    buf = (ctypes.c_uint8 * (N * N))()
    LIB9.gen_ds4_c7(N, L_curv, seed, buf)
    return bytes(buf)


def gen_ads4_c9(N: int, h_span: float, seed: int) -> bytes:
    buf = (ctypes.c_uint8 * (N * N))()
    LIB9.gen_ads4_c8(N, h_span, seed, buf)
    return bytes(buf)


def gen_flrw_c9(N: int, power_q: float, L_span: float, seed: int) -> bytes:
    buf = (ctypes.c_uint8 * (N * N))()
    LIB9.gen_flrw_c8(N, power_q, L_span, seed, buf)
    return bytes(buf)


def gen_ppw4_pol_c9(N: int, omega: float, xy_scale: float, theta_pol: float, seed: int) -> bytes:
    buf = (ctypes.c_uint8 * (N * N))()
    LIB9.gen_ppw4_pol_c8(N, omega, xy_scale, theta_pol, seed, buf)
    return bytes(buf)


def gen_weak_schw_c9(N: int, M_pot: float, r_offset: float, seed: int) -> bytes:
    buf = (ctypes.c_uint8 * (N * N))()
    LIB9.gen_weak_schw_c8(N, M_pot, r_offset, seed, buf)
    return bytes(buf)


def eval_exact_24_c9(N: int, mat: bytes, seed: int) -> tuple[dict, float]:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 25)()
    LIB9.evaluate_poset_c5(N, arr, seed, out)
    pur = float(out[24])
    assert pur < 1e-4, f"SJ purity breach: {pur}"
    return {ALL_KEYS[i]: float(out[i]) for i in range(24)}, pur


def xray_c9(N: int, mat: bytes, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 8)()
    LIB9.xray_poset_c5(N, arr, seed, out)
    return {
        "rho": float(out[0]), "d_MM": float(out[1]), "ir50_d_MM": float(out[2]),
        "h": float(out[3]), "k_in": float(out[4]), "max_in": float(out[5]),
        "max_out": float(out[6]), "min_frac": float(out[7]),
    }


def r2_decomp_c9(N: int, mat: bytes, eps: float) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o4 = (ctypes.c_double * 4)()
    LIB9.eval_r2_decomp_c5(N, arr, eps, o4)
    return {"all": float(o4[0]), "bulk": float(o4[1]), "boundary": float(o4[2]), "kbar": float(o4[3])}


def eval_3band_diamonds_c9(N: int, mat: bytes, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = {}
    for bname, lo, hi in [("small_20_44", 20, 44), ("med_45_85", 45, 85), ("macro_100_220", 100, 220)]:
        op, oq, oM, od = (ctypes.c_int * 32)(), (ctypes.c_int * 32)(), (ctypes.c_int * 32)(), (ctypes.c_double * 32)()
        nf = LIB9.catalog_diamonds_c5(N, arr, lo, hi, 32, seed + lo, op, oq, oM, od)
        if nf > 0:
            out[bname] = {
                "n_found": int(nf),
                "mean_M": round(sum(int(oM[i]) for i in range(nf)) / nf, 2),
                "mean_d": round(sum(float(od[i]) for i in range(nf)) / nf, 4),
            }
        else:
            out[bname] = {"n_found": 0, "mean_M": 0.0, "mean_d": None}
    return out


def eval_imax_certified_c9(N: int, mats: list[bytes], m_lo: int, m_hi: int, seed_base: int) -> tuple[dict, float]:
    reps = len(mats)
    found = 0; dim3 = 0; ms = []; ds = []; sees = []; max_pur = 0.0
    for r, mat in enumerate(mats):
        arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
        op, oq, oM, od = (ctypes.c_int * 32)(), (ctypes.c_int * 32)(), (ctypes.c_int * 32)(), (ctypes.c_double * 32)()
        nf = LIB9.catalog_diamonds_c5(N, arr, m_lo, m_hi, 32, seed_base + r * 53, op, oq, oM, od)
        if nf > 0:
            bi = max(range(nf), key=lambda i: int(oM[i]))
            M, sub, _ = extract_submat_from_pq(N, mat, int(op[bi]), int(oq[bi]))
            found += 1; ms.append(M); ds.append(float(od[bi]))
            if M <= 128:
                is_d3 = structural_xray(M, sub)["dim_ge_3"]
            else:
                is_d3 = structural_xray(96, prefix_mat(sub, M, 96))["dim_ge_3"]
            if is_d3:
                dim3 += 1
            if M <= 200:
                ev, pur = eval_exact_24_c9(M, sub, seed_base + 9000 + r)
                max_pur = max(max_pur, pur)
                sees.append(ev["SEE_C_mid50_perN"])
    return {
        "found": found, "reps": reps, "dim_ge_3": dim3,
        "mean_M": round(sum(ms) / len(ms), 2) if ms else 0.0,
        "mean_d": round(sum(ds) / len(ds), 4) if ds else 0.0,
        "mean_SEE": round(sum(sees) / len(sees), 5) if sees else 0.0,
    }, max_pur


def eval_mirror7_c9(mats_256: list[bytes], seed_base: int) -> tuple[dict, float]:
    tols = (1e-4, 0.8, 1.5, 2.5)
    N = 256
    rep_subs = []
    for rep, mat in enumerate(mats_256):
        arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
        max_out = 24
        op, oq, oM, od = (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_int * max_out)(), (ctypes.c_double * max_out)()
        nf = LIB9.catalog_diamonds_c5(N, arr, 12, 110, max_out, seed_base + rep * 97, op, oq, oM, od)
        sf, so, sl = [], [], []
        for idx in range(nf):
            M, _, verts = extract_submat_from_pq(N, mat, int(op[idx]), int(oq[idx]))
            if M >= 12:
                so.append(len(sf)); sl.append(M); sf.extend(verts)
        rep_subs.append((arr, sf, so, sl))
    by_tol = {}; max_pur = 0.0; vec = []; valid_vec = True
    for tol in tols:
        pM, pS = [], []
        for arr, sf, so, sl in rep_subs:
            ns = len(sl)
            if ns == 0: continue
            c_see = (ctypes.c_double * ns)()
            cp, cr = ctypes.c_double(0.0), ctypes.c_double(0.0)
            LIB9.eval_sorkin_area_law_c5(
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
        dists = {r: None for r in REF_AL}; nearest = "NONE"
    return {"by_tol": by_tol, "distances": dists, "nearest_manifold": nearest}, max_pur


def eval_mirror8_c9(mats_512: list[bytes], mats_256: list[bytes]) -> dict:
    reps = len(mats_512)
    g_acc = [0.0] * 12; w_acc = [0.0] * 6
    for m5, m2 in zip(mats_512, mats_256):
        a5 = (ctypes.c_uint8 * (512 * 512)).from_buffer_copy(m5)
        g12 = (ctypes.c_double * 12)(); LIB9.eval_geodesic_vol_tau_c5(512, a5, g12)
        for k in range(12): g_acc[k] += float(g12[k]) / reps
        a2 = (ctypes.c_uint8 * (256 * 256)).from_buffer_copy(m2)
        w6 = (ctypes.c_double * 6)(); LIB9.eval_pj_weyl_c5(256, a2, w6)
        for k in range(6): w_acc[k] += float(w6[k]) / reps
    m8 = {
        "geodesic_N512": {
            "d_BG_all": round(g_acc[0], 4), "R2_BG_all": round(g_acc[1], 4),
            "d_BG_bin": round(g_acc[2], 4), "R2_BG_bin": round(g_acc[3], 4),
            "n_diamonds": round(g_acc[4], 1), "tau_max": round(g_acc[5], 2),
            "mean_V_by_tau3_8": [round(g_acc[6 + k], 2) for k in range(6)],
        },
        "pj_weyl_N256": {
            "gamma_Weyl": round(w_acc[0], 4), "R2_Weyl": round(w_acc[1], 4),
            "rank_frac": round(w_acc[2], 4), "norm_spec_entropy": round(w_acc[3], 4),
            "E_PJ_global": round(w_acc[4], 3), "lambda_max": round(w_acc[5], 3),
        },
    }
    m8["classification"] = classify_mirror8(m8)
    return m8


def eval_mirror9_single_c9(N: int, mat: bytes, eps_in: float, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 16)()
    LIB9.eval_mirror9_c7(N, arr, eps_in, seed, o)
    return {
        "mean_R_bulk": float(o[0]), "rms_R_bulk": float(o[1]), "se_R_bulk": float(o[2]),
        "z_R_bulk": float(o[3]), "S_BD_density": float(o[4]), "n_bulk": float(o[5]),
        "acausal_leakage": float(o[6]), "huygens_ratio": float(o[7]), "huygens_shell_ratio": float(o[8]),
        "wf_decay_exp": float(o[9]), "quad_cancel_ratio": float(o[10]), "mean_G_lc": float(o[11]),
        "Q2_matched": float(o[12]), "Q3_matched": float(o[13]), "cv_vol_tau4": float(o[14]),
        "kbar_links": float(o[15]),
    }


def eval_mirror9_ensemble_c9(N: int, mats: list[bytes], seed_base: int) -> dict:
    reps = len(mats)
    keys = list(eval_mirror9_single_c9(N, mats[0], 0.0, seed_base).keys())
    rg_list = [eval_mirror9_single_c9(N, m, 0.0, seed_base + r * 31) for r, m in enumerate(mats)]
    fx_list = [eval_mirror9_single_c9(N, m, 0.14, seed_base + 5000 + r * 31) for r, m in enumerate(mats)]
    rg_avg = {k: round(sum(x[k] for x in rg_list) / reps, 5) for k in keys}
    fx_avg = {k: round(sum(x[k] for x in fx_list) / reps, 5) for k in keys}
    rg_avg["acausal_leakage"] = float(max(x["acausal_leakage"] for x in rg_list))
    fx_avg["acausal_leakage"] = float(max(x["acausal_leakage"] for x in fx_list))
    return {"rg_matched": rg_avg, "fixed_eps014": fx_avg, "classification": classify_mirror9(rg_avg)}


def eval_mirror10_single_c9(N: int, mat: bytes, eps_in: float, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 16)()
    LIB9.eval_mirror10_c8(N, arr, eps_in, seed, o)
    pur = float(o[2])
    assert pur < 1e-4, f"Physical 4D SJ purity breach: {pur}"
    assert float(o[1]) == 0.0, f"Physical 4D commutator acausal leakage: {o[1]}"
    assert float(o[0]) < 1e-10, f"Discrete KG residual breach: {o[0]}"
    return {
        "kg_residual": float(o[0]), "acausal_E_leakage": float(o[1]), "sj4_purity_err": pur,
        "rank_frac_E4": float(o[3]), "H_spec_E4": float(o[4]), "gamma_Weyl_E4": float(o[5]),
        "R2_Weyl_E4": float(o[6]), "E_PJ4_ratio": float(o[7]), "SEE4_rand50_perN": float(o[8]),
        "SEE4_mid50_perN": float(o[9]), "SEE4_past50_perN": float(o[10]),
        "area_supp_ratio_4D": float(o[11]), "lam_max_E4": float(o[12]),
        "comm_lc_frac": float(o[13]), "uv_loglog_col_err": float(o[14]), "eps_used": float(o[15]),
    }


def eval_mirror10_ensemble_c9(N: int, mats: list[bytes], seed_base: int) -> tuple[dict, float]:
    reps = len(mats)
    lst = [eval_mirror10_single_c9(N, m, 0.0, seed_base + r * 37) for r, m in enumerate(mats)]
    keys = list(lst[0].keys())
    avg_d = {k: round(sum(x[k] for x in lst) / reps, 5) for k in keys}
    avg_d["kg_residual"] = float(max(x["kg_residual"] for x in lst))
    avg_d["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in lst))
    avg_d["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in lst))
    cls = classify_mirror10(avg_d)
    return {"rg_matched": avg_d, "classification": cls}, avg_d["sj4_purity_err"]


def eval_mirror11_single_c9(N: int, mat: bytes, eps_in: float, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 24)()
    LIB9.eval_mirror11_c9(N, arr, eps_in, seed, o)
    pur = float(o[2])
    assert pur < 1e-4, f"Mirror #11 Physical 4D SJ purity breach: {pur}"
    assert float(o[1]) == 0.0, f"Mirror #11 acausal leakage: {o[1]}"
    assert float(o[0]) < 1e-10, f"Mirror #11 KG residual breach: {o[0]}"
    assert float(o[23]) == 0.0, f"Mirror #11 cross-commutator microcausality breach: {o[23]}"
    return {
        "kg_residual": float(o[0]), "acausal_E_leakage": float(o[1]), "sj4_purity_err": pur,
        "n_diams_used": float(o[3]), "loc_ratio_uv2": float(o[4]),
        "mean_S_diam_full": float(o[5]), "eta_full": float(o[6]), "r2_eta_full": float(o[7]),
        "mean_S_uv1": float(o[8]), "eta_uv1": float(o[9]),
        "mean_S_uv2": float(o[10]), "eta_uv2": float(o[11]),
        "mean_S_uv3": float(o[12]), "eta_uv3": float(o[13]),
        "T_mod_diam": float(o[14]), "beta_mod_diam": float(o[15]),
        "n_BE_diam": float(o[16]), "loc_ratio_uv3": float(o[17]),
        "min_MI_spacelike": float(o[18]), "min_SSA_spacelike": float(o[19]),
        "mean_MI_spacelike": float(o[20]), "mean_SSA_spacelike": float(o[21]),
        "mean_I_timelike": float(o[22]), "max_comm_cross": float(o[23]),
    }


def eval_rindler_horizon_single_c9(N: int, seed: int) -> dict:
    o = (ctypes.c_double * 12)()
    LIB9.eval_rindler_horizon_c9(N, seed, o)
    assert float(o[2]) < 1e-4 and float(o[1]) == 0.0 and float(o[0]) < 1e-10
    return {
        "kg_residual": float(o[0]), "acausal_E_leakage": float(o[1]), "sj4_purity_err": float(o[2]),
        "n_WR0": float(o[3]), "S_WR0": float(o[4]), "S_rand_eq": float(o[5]),
        "S_WR_d06": float(o[6]), "S_WR_d12": float(o[7]), "MI_LR": float(o[8]),
        "T_mod_WR0": float(o[9]), "T_mod_rand": float(o[10]), "n_BE_WR0": float(o[11]),
    }


def classify_mirror11(m11: dict) -> dict:
    v = [
        m11["eta_full"],
        m11["T_mod_diam"],
        m11["n_BE_diam"],
        math.log10(max(0.0, m11["mean_MI_spacelike"]) + 1e-4),
    ]
    dists = {
        rn: round(math.sqrt(sum(((v[k] - M11_REFS[rn][k]) / M11_SCALES[k]) ** 2 for k in range(4)) / 4.0), 4)
        for rn in M11_REFS
    }
    nearest = min(dists, key=dists.get)
    gate11_pass = (
        m11["kg_residual"] < 1e-10
        and m11["acausal_E_leakage"] == 0.0
        and m11["max_comm_cross"] == 0.0
        and m11["sj4_purity_err"] < 1e-4
        and m11["n_diams_used"] >= 12.0
        and m11["min_MI_spacelike"] >= -1e-4
        and m11["mean_MI_spacelike"] > 0.0
        and m11["min_SSA_spacelike"] >= -1e-4
        and m11["eta_uv3"] < m11["eta_full"]
        and nearest == "MINK_4D"
    )
    return {
        "nearest_manifold": nearest,
        "distances": dists,
        "gate11_pass": bool(gate11_pass),
    }


def eval_mirror11_ensemble_c9(N: int, mats: list[bytes], seed_base: int) -> tuple[dict, float]:
    reps = len(mats)
    lst = [eval_mirror11_single_c9(N, m, 0.0, seed_base + r * 43) for r, m in enumerate(mats)]
    keys = list(lst[0].keys())
    avg_d = {k: round(sum(x[k] for x in lst) / reps, 5) for k in keys}
    avg_d["kg_residual"] = float(max(x["kg_residual"] for x in lst))
    avg_d["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in lst))
    avg_d["max_comm_cross"] = float(max(x["max_comm_cross"] for x in lst))
    avg_d["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in lst))
    # Aggregate min_MI and min_SSA cleanly across valid spacelike-pair/triple reps
    valid_mi = [x["min_MI_spacelike"] for x in lst if x["min_MI_spacelike"] > -0.5]
    valid_ssa = [x["min_SSA_spacelike"] for x in lst if x["min_SSA_spacelike"] > -0.5]
    avg_d["n_reps_with_sp_pairs"] = len(valid_mi)
    avg_d["n_reps_with_sp_triples"] = len(valid_ssa)
    avg_d["min_MI_spacelike"] = round(float(min(valid_mi)), 6) if len(valid_mi) >= max(1, reps // 2) else -1.0
    avg_d["min_SSA_spacelike"] = round(float(min(valid_ssa)), 6) if len(valid_ssa) >= max(1, reps // 2) else -1.0
    cls = classify_mirror11(avg_d)
    return {"rg_matched": avg_d, "classification": cls}, avg_d["sj4_purity_err"]


def grow_c9_mat(N_max: int, cfg: dict, seed: int, seed_mat_32: bytes | None = None) -> tuple[bytes, list[float], list[float]]:
    if seed_mat_32 is None:
        seed_mat_32 = gen_mink(4, 32, random.Random(seed + 777))
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(seed_mat_32)
    out = (ctypes.c_uint8 * (N_max * N_max))()
    tr = (ctypes.c_double * N_max)()
    bs = (ctypes.c_double * 4)()
    LIB9.grow_c9_trajectory(
        N_max, 32, s_arr,
        int(cfg["mode"]), int(cfg.get("fixed_d", 4)), int(cfg.get("pmin_mode", 4)), int(cfg.get("rg_mode", 0)),
        float(cfg.get("c0", 0.55)), float(cfg.get("c_lo", 0.05)), float(cfg.get("c_hi", 25.0)), float(cfg.get("eps_min", 0.04)),
        float(cfg.get("k_rho", 0.0)), float(cfg.get("k_r", 0.0)), float(cfg.get("extra_rg", 0.0)),
        float(cfg.get("w1", 0.22)), float(cfg.get("w2", 1.8)),
        float(cfg.get("vol_pow", 2.0)), float(cfg.get("macro_w", 2.0)), int(cfg.get("K_cand", 16)),
        float(cfg.get("p0", 0.33)), float(cfg.get("gamma_p", 0.0)), float(cfg.get("eta", 0.6)),
        float(cfg.get("beta_hom", 24.0)), float(cfg.get("beta_r2", 24.0)),
        seed, out, tr, bs,
    )
    return bytes(out), [float(tr[i]) for i in range(N_max)], [float(bs[i]) for i in range(4)]


def run_c9_n512_11gate_model(name: str, cfg: dict | None, reps: int, seed_base: int,
                             uv_seeds: list[bytes] | None = None,
                             eval_ir_slice: bool = False) -> tuple[dict, float]:
    """Full 11-Gate Undeca-Grand-Slam audit at N=512 (ZERO relaxation on Paper-9 Gates 1-10 + Gate 11 Mirror #11)."""
    t0 = time.time()
    rng_fw = random.Random(seed_base + 4242)
    max_pur = 0.0
    mats_512, mats_256, mats_ir256 = [], [], []
    d64_l, d96_l, ir96_l, d256_l, d512_l = [], [], [], [], []
    h32_l, h96_l, h128_l, h256_l, h512_l = [], [], [], [], []
    hb96_l, hm96_l, r2_96_l, see96_l = [], [], [], []
    r2_512_b_l, r2_512_bd_l, tr_512_l = [], [], []
    imax_rows, imed_rows = [], []

    for r in range(reps):
        seed = seed_base + r * 97
        if cfg is None:
            rng_m = random.Random(seed)
            m5 = gen_mink(4, 512, rng_m)
            m2 = gen_mink(4, 256, rng_m)
            m_ir = gen_mink(4, 256, rng_m)
            m128 = gen_mink(4, 128, rng_m)
            m96 = gen_mink(4, 96, rng_m)
            m64 = gen_mink(4, 64, rng_m)
            m32 = gen_mink(4, 32, rng_m)
            tr = [0.0] * 512
        else:
            s32 = uv_seeds[r] if uv_seeds is not None else None
            m5, tr, _ = grow_c9_mat(512, cfg, seed, s32)
            m2 = prefix_mat(m5, 512, 256)
            m_ir = slice_mat(m5, 512, 256, 512)
            m128 = prefix_mat(m5, 512, 128)
            m96 = prefix_mat(m5, 512, 96)
            m64 = prefix_mat(m5, 512, 64)
            m32 = prefix_mat(m5, 512, 32)
        mats_512.append(m5); mats_256.append(m2); mats_ir256.append(m_ir)

        x32 = xray_c9(32, m32, seed + 1)
        x64 = xray_c9(64, m64, seed + 2)
        x96 = xray_c9(96, m96, seed + 3)
        x128 = xray_c9(128, m128, seed + 4)
        x2 = xray_c9(256, m2, seed + 5)
        x5 = xray_c9(512, m5, seed + 6)
        d64_l.append(x64["d_MM"]); d96_l.append(x96["d_MM"]); ir96_l.append(x96["ir50_d_MM"])
        d256_l.append(x2["d_MM"]); d512_l.append(x5["d_MM"])
        h32_l.append(x32["h"]); h96_l.append(x96["h"]); h128_l.append(x128["h"])
        h256_l.append(x2["h"]); h512_l.append(x5["h"])
        tr_512_l.append(tr[511])

        ev96, pur96 = eval_exact_24_c9(96, m96, seed + 11)
        max_pur = max(max_pur, pur96)
        hb96_l.append(ev96["hom_bias"]); hm96_l.append(ev96["hom_mse"])
        r2_96_l.append(ev96["R2_bd4_025"]); see96_l.append(ev96["SEE_C_rand50_perN"])

        r2_tmp = r2_decomp_c9(512, m5, 0.25)
        eps_phys = min(0.45, max(0.02, 1.5 / max(1.0, r2_tmp["kbar"])))
        r2_p = r2_decomp_c9(512, m5, eps_phys)
        r2_512_b_l.append(r2_p["bulk"]); r2_512_bd_l.append(r2_p["boundary"])

        p_fw = mat_to_past(512, m5)
        d_max, d_med = extract_diamonds_scaled(p_fw, 512, 128, 30, 65, rng_fw)
        for tag, item, bucket in (("max", d_max, imax_rows), ("med", d_med, imed_rows)):
            if item is None:
                continue
            M, sub = item
            xr_d = structural_xray(M, sub)
            h_d, _, _ = layer_stats(M, sub)
            m24, pur_d = eval_exact_24_c9(M, sub, seed_base + 90000 + r * 2 + (0 if tag == "max" else 1))
            max_pur = max(max_pur, pur_d)
            bucket.append({
                "M": M, "d_MM": xr_d["d_MM"], "h": h_d, "dim3": bool(xr_d["dim_ge_3"]),
                "hb": m24["hom_bias"], "r2": m24["R2_bd4_025"],
                "see_r": m24["SEE_C_rand50_perN"], "see_m": m24["SEE_C_mid50_perN"],
            })

    avg = lambda xs: sum(xs) / len(xs)
    def agg_d(b):
        if not b:
            return {"n_valid": 0}
        ks = ["M", "d_MM", "h", "hb", "r2", "see_r", "see_m"]
        s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ks}
        s["n_valid"] = len(b)
        s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
        return s

    d64, d96, ir96, d256, d512 = avg(d64_l), avg(d96_l), avg(ir96_l), avg(d256_l), avg(d512_l)
    h32, h96, h128, h256, h512 = avg(h32_l), avg(h96_l), avg(h128_l), avg(h256_l), avg(h512_l)
    drift = d512 - d64
    alpha_h = math.log(max(1.0, h512) / max(1.0, h32)) / math.log(512.0 / 32.0)
    hb96, hm96, r2_96, see96 = avg(hb96_l), avg(hm96_l), avg(r2_96_l), avg(see96_l)
    r2_phys_b, r2_phys_bd = avg(r2_512_b_l), avg(r2_512_bd_l)
    smx, smd = agg_d(imax_rows), agg_d(imed_rows)

    m7, pur_m7 = eval_mirror7_c9(mats_256, seed_base + 5000)
    max_pur = max(max_pur, pur_m7)
    m8 = eval_mirror8_c9(mats_512, mats_256)
    m9 = eval_mirror9_ensemble_c9(512, mats_512, seed_base + 7000)
    m10, pur_m10 = eval_mirror10_ensemble_c9(256, mats_256, seed_base + 11000)
    m11, pur_m11 = eval_mirror11_ensemble_c9(256, mats_256, seed_base + 17000)
    max_pur4 = max(pur_m10, pur_m11)
    max_pur = max(max_pur, max_pur4)

    ir_slice_res = None
    if eval_ir_slice:
        m10_ir, p10_ir = eval_mirror10_ensemble_c9(256, mats_ir256, seed_base + 23000)
        m11_ir, p11_ir = eval_mirror11_ensemble_c9(256, mats_ir256, seed_base + 29000)
        max_pur4 = max(max_pur4, p10_ir, p11_ir)
        max_pur = max(max_pur, max_pur4)
        ir_slice_res = {"mirror10_ir256_512": m10_ir, "mirror11_ir256_512": m11_ir}

    # 100% Exact Paper-9 Gates 1-10 (ZERO relaxation!) + NEW Gate 11 (Mirror #11)
    min_req = max(5, int(math.ceil(0.75 * reps)))
    g1 = (3.3 <= d96 <= 4.5 and 3.3 <= d256 <= 4.5 and 3.3 <= d512 <= 4.5
          and abs(d96 - ir96) <= 0.35 and abs(drift) <= 0.45)
    g2 = (h32 < h128 < h256 < h512 and 0.15 <= alpha_h <= 0.45 and 4.0 <= h96 <= 8.5)
    g3 = (hb96 <= 0.12 and hm96 <= 0.05)
    g4 = (r2_96 <= 0.30)
    g5 = (see96 <= 0.095)
    g6 = (smx.get("n_valid", 0) >= min_req and smx.get("d_MM", 0.0) >= 3.30
          and smd.get("n_valid", 0) >= min_req and smd.get("d_MM", 0.0) >= 3.30
          and smx.get("see_m", 9.0) <= 0.045)
    g7 = (m7["nearest_manifold"] == "MINK_4D")
    g8 = (m8["classification"]["nearest_combined"] == "MINK_4D")
    g9 = bool(m9["classification"]["gate9_pass"])
    g10 = bool(m10["classification"]["gate10_pass"])
    g11 = bool(m11["classification"]["gate11_pass"])
    gates = {
        "G1_512": g1, "G2_512": g2, "G3_hom": g3, "G4_flat": g4,
        "G5_SEE": g5, "G6_FW512": g6, "G7_Mirror7": g7, "G8_Mirror8": g8,
        "G9_Mirror9": g9, "G10_Mirror10": g10, "G11_Mirror11": g11,
    }
    n_pass11 = sum(1 for v in gates.values() if v)
    n_pass10 = sum(1 for k, v in gates.items() if k != "G11_Mirror11" and v)

    res = {
        "name": name, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "d_64": round(d64, 4), "d_96": round(d96, 4), "ir50_96": round(ir96, 4),
        "d_256": round(d256, 4), "d_512": round(d512, 4), "drift_64_512": round(drift, 4),
        "h_32": round(h32, 2), "h_96": round(h96, 2), "h_128": round(h128, 2),
        "h_256": round(h256, 2), "h_512": round(h512, 2), "alpha_h_32_512": round(alpha_h, 4),
        "hb_96": round(hb96, 4), "hm_96": round(hm96, 5),
        "R2_96": round(r2_96, 4), "SEE_96": round(see96, 5),
        "R2_phys_b_512": round(r2_phys_b, 5), "R2_phys_bd_512": round(r2_phys_bd, 5),
        "trace_512_mean": round(avg(tr_512_l), 4),
        "fourth_wall_512": {"I_max": smx, "I_med": smd},
        "mirror7": m7, "mirror8": m8, "mirror9": m9, "mirror10": m10, "mirror11": m11,
        "gates": gates, "gates_passed_10": n_pass10, "gates_passed_11": n_pass11,
        "max_sj_purity": max_pur, "max_sj4_purity": max_pur4,
    }
    if ir_slice_res is not None:
        res["ir_late_epoch_256_512"] = ir_slice_res
    r11 = m11["rg_matched"]
    print(
        f"  [{n_pass11}/11 | {n_pass10}/10] {name:24s} | d={d64:.2f}->{d256:.2f}->{d512:.2f} | "
        f"M9(R={m9['rg_matched']['mean_R_bulk']:+.2f},G9={g9}) M10(lcF={m10['rg_matched']['comm_lc_frac']:.3f},G10={g10}) | "
        f"M11={m11['classification']['nearest_manifold']}(eta={r11['eta_full']:.2f}->{r11['eta_uv3']:.2f},Tm={r11['T_mod_diam']:.2f},nBE={r11['n_BE_diam']:.2f},mMI={r11['min_MI_spacelike']:+.4f},mSSA={r11['min_SSA_spacelike']:+.4f},G11={g11})",
        flush=True,
    )
    return res, max_pur
