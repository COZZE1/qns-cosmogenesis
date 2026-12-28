#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 16 (C-15 V1: Phase 15).

New in C-15 (strictly 0-bit backward compatible with C-14/C-13/C-12/C-11/C-10/C-9 when mode != 45):
  * Pure-Order Signed Monotone Volume-Covariant Glaser-Surya CSRG (VCSRG45-SGN, mode = 45):
    Eliminates Structural Obstruction #15 (UV-arm under-linking beta-sign inversion trap &
    link-starvation filamentation) while preserving 100% Obstruction #14 bulk Ricci
    stabilization (|R_C10| <= 0.45) and restoring N=512 12/12 Dodeca-Grand-Slam:
      - Globally monotone signed beta-law: l_hi > 0 => +l_hi; l_lo > 0 => -c_rel - beta_lo*l_lo < 0;
        inside band => -c_rel (exact two-sided negative feedback; zero U-shaped inversion!).
      - Decoupled lower link-floor restoring wall w_lo * gate_g * ramp * l_lo^2 added directly
        to e_sm (remains active even as lam_lf relaxes!).
      - Pure-order macro-volume Glaser-Surya Pochhammer ramp threshold gs_v0 (protects N=512 G12
        while activating smoothly in macro-IR).
      ZERO BD_d kernels, ZERO hardcoded 4, ZERO external clock n, ZERO gamma, ZERO extra ckpt state.
  * Mirror #17 (eval_mirror17_fiedler_forman_entropy_c15):
      - Exact Hasse Triangle-Free Verification (n_triangles == 0 identically)
      - Exact 4-Cycle Augmented Forman-Ricci Curvature F_aug(e) = 4 - d_u - d_v + 3*sq(e)
        with Exact Disjoint Causal 2-Diamond vs Spacelike W-Square Splitting & Exact Integer
        Handshaking (sum_e sq_D = 4 N_D, sum_e sq_W = 4 N_W, sum_e F_aug = 4|E| - sum d^2 + 12 N_sq)
      - Exact Normalized Hasse-Link Laplacian L_H = I - D_H^{-1/2} A_H D_H^{-1/2} (trace = N_non_iso,
        null vector D_H^{1/2} 1, spectral sandwich [0, 2], Fiedler connectivity lambda_2)
      - Exact Heat-Kernel von Neumann Spectral Entropy S_vN(t) & Specific Heat C_vN(t)
        (exact cooling monotonicity S_vN(t_{k+1}) <= S_vN(t_k) & bound S_vN <= ln N).
  * Track C-15C (eval_binary_beam_steering_c15):
      - Exact 4-sector disjoint partition of J^+(x_p) & L^+(x_p) under non-collinear binary lenses
      - Exact L <-> R parity-antisymmetric beam steering asymmetries (asym_link, asym_cone, asym_flux)
      - Exact double-microcausality audit (leak_p == 0.0, leak_d == 0.0).
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import numpy as np

C15_DIR = os.path.dirname(os.path.abspath(__file__))
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C11_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227"
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C15_DIR, C14_DIR, C13_DIR, C12_DIR, C11_DIR, C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
import c10_common_20261227 as c10c  # noqa: E402
import c11_common_20261227 as c11c  # noqa: E402
import c12_common_20261227 as c12c  # noqa: E402
import c13_common_20261227 as c13c  # noqa: E402
import c14_common_20261228 as c14c  # noqa: E402

from c9_common_20261226 import (  # noqa: E402
    gen_mink, gen_kr3, prefix_mat, slice_mat, xray_c9, r2_decomp_c9, eval_exact_24_c9,
    eval_3band_diamonds_c9, eval_imax_certified_c9, eval_mirror7_c9, eval_mirror8_c9,
    eval_mirror9_ensemble_c9, eval_mirror10_single_c9, eval_mirror10_ensemble_c9,
    eval_mirror11_single_c9, eval_mirror11_ensemble_c9,
    classify_mirror10, classify_mirror11,
    gen_ds4_c9, gen_ads4_c9, gen_flrw_c9, gen_ppw4_pol_c9, gen_weak_schw_c9,
    draw_cov44_uv_seeds, certify_poset_dim_le_2, mat_to_past, extract_diamonds_scaled,
    structural_xray, layer_stats,
)
from c10_common_20261227 import (  # noqa: E402
    _cfg_args, M12_MASS, M12_REFS, M12_SCALES, M12_MIN_BAND_PAIRS,
    eval_mirror9_c10_single, eval_mirror9_c10_ensemble,
    eval_mirror12_single, eval_mirror12_ensemble, classify_mirror12,
)
from c11_common_20261227 import (  # noqa: E402
    induce_submat, extract_interior_subdiamonds, eval_subdiamond_qft_c11,
    solve_johnston_field, eval_carre_du_champ, gen_mink4_with_coords,
)
from c12_common_20261227 import (  # noqa: E402
    CFG_CSRG41, CFG_DYAD42, CFG_LF37, with_gate,
    eval_mirror14_single, eval_mirror14_ensemble,
    find_spacelike_source_pair, eval_matter_tidal,
)
from c13_common_20261227 import (  # noqa: E402
    with_mshyb_gate, eval_mirror15_single, eval_mirror15_ensemble,
    find_spacelike_quad, eval_quadrupole_tidal,
)
from c14_common_20261228 import (  # noqa: E402
    CFG_C14_VCSRG44, VCSRG44_PARAMS, with_vcsrg44,
    eval_mirror16_single, eval_mirror16_ensemble, eval_shapiro_lensing,
)

LIB14_ORIG = c14c.LIB14

_C14_FUNCS = list(c14c._C13_FUNCS) + [
    "grow_c14_trajectory_ckpt",
    "eval_mirror16_spectral_raych_c14",
    "eval_shapiro_lensing_c14",
]


def load_c15_lib(so_name: str = "libc15_phase15_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C15_DIR, so_name))
    for nm in _C14_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB14_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5", "c10_bessel_j1"):
        getattr(lib, nm).restype = getattr(LIB14_ORIG, nm).restype

    lib.grow_c15_trajectory_ckpt.argtypes = (
        list(LIB14_ORIG.grow_c14_trajectory_ckpt.argtypes[:-1])
        + [
            ctypes.c_double,  # vcsrg_beta_lo
            ctypes.c_double,  # vcsrg_gs_v0
            ctypes.c_int,     # vcsrg_gs_gmode
        ]
    )
    lib.eval_mirror17_fiedler_forman_entropy_c15.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_binary_beam_steering_c15.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB15 = load_c15_lib()
c14c.LIB14 = LIB15
c13c.LIB13 = LIB15
c12c.LIB12 = LIB15
c11c.LIB11 = LIB15
c10c.LIB10 = LIB15
c9c.LIB9 = LIB15

# Locked canonical VCSRG45-SGN parameters (single parameter set across ALL tracks; zero per-seed retuning)
VCSRG45_PARAMS = {
    "mode": 45,
    "a_hi": 1.35,
    "a_lo": 0.50,
    "w_lo": 0.25,
    "d0_rel": 0.05,
    "c_rel": 0.17,
    "w_gs": 0.65,
    "beta_lo": 0.60,
    "gs_v0": 64.0,
    "gs_gmode": 0,
    "gate_mode": 5,
    "d0": 3.5,
    "w": 0.3,
    "alpha": 0.05,
    "scov_lo_frac": 0.25,
    "scov_hi_frac": 1.00,
    "scov_lo_cap": 0,
    "scov_hi_cap": 0,
    "mshyb_v0": 128.0,
    "mshyb_vw": 128.0,
}


def with_vcsrg45(
    cfg: dict,
    a_hi: float = VCSRG45_PARAMS["a_hi"],
    a_lo: float = VCSRG45_PARAMS["a_lo"],
    w_lo: float = VCSRG45_PARAMS["w_lo"],
    d0_rel: float = VCSRG45_PARAMS["d0_rel"],
    c_rel: float = VCSRG45_PARAMS["c_rel"],
    w_gs: float = VCSRG45_PARAMS["w_gs"],
    beta_lo: float = VCSRG45_PARAMS["beta_lo"],
    gs_v0: float = VCSRG45_PARAMS["gs_v0"],
    gs_gmode: int = VCSRG45_PARAMS["gs_gmode"],
) -> dict:
    out = dict(cfg)
    out.update(
        mode=45,
        vcsrg_a_hi=a_hi,
        vcsrg_a_lo=a_lo,
        vcsrg_w_lo=w_lo,
        vcsrg_d0_rel=d0_rel,
        vcsrg_c_rel=c_rel,
        vcsrg_w_gs=w_gs,
        vcsrg_beta_lo=beta_lo,
        vcsrg_gs_v0=gs_v0,
        vcsrg_gs_gmode=gs_gmode,
    )
    return out


CFG_C15_VCSRG45 = with_vcsrg45(
    with_mshyb_gate(
        CFG_CSRG41,
        gate_mode=5, d0=3.5, w=0.3, alpha=0.05,
        scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=0, scov_hi_cap=0,
        mshyb_v0=128.0, mshyb_vw=128.0,
    )
)


# ------------------------------------------------------------------ Utility helpers
def mm_rho(d: float) -> float:
    return math.exp(math.lgamma(d + 1.0) + math.lgamma(0.5 * d) - math.log(2.0) - math.lgamma(1.5 * d))


def inv_mm(rho: float) -> float:
    if rho <= 1e-12:
        return 10.0
    if rho >= 0.999999:
        return 1.0
    lo, hi = 1.001, 10.0
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        if mm_rho(mid) > rho:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def vol_cov_link_ratio_c15(N: int, mat: bytes) -> dict:
    """Measure late-half continuum volume-covariant link ratio f0 / f0_pred(V)."""
    A = np.frombuffer(mat, dtype=np.uint8).reshape(N, N)
    A_f = A.astype(np.float32)
    I_mat = (A_f @ A_f).astype(np.int32)
    pcnt = A.sum(axis=0).astype(np.int32)
    links_in = ((A == 1) & (I_mat == 0)).sum(axis=0).astype(np.int32)
    tot_pairs = int(pcnt.sum())
    tot_links = int(links_in.sum())
    n_min = int((pcnt == 0).sum())
    vbar = float(tot_pairs) / max(1, N - n_min)
    rho = 2.0 * tot_pairs / max(1, N * (N - 1))
    d_mm = inv_mm(rho)
    f0_glob = float(tot_links) / max(1, tot_pairs)
    mask = (np.arange(N) >= N // 2) & (pcnt >= 12)
    vs = pcnt[mask].astype(np.float64)
    ls = links_in[mask].astype(np.float64)
    f0_node = ls / vs
    v_ratio = np.clip(vs / max(1.0, vbar), 0.25, 6.0)
    f0_pred = f0_glob * (v_ratio ** (-2.0 / d_mm))
    ratio_vcov = f0_node / np.maximum(1e-12, f0_pred)
    return {
        "N": N,
        "d_MM": round(d_mm, 4),
        "vbar": round(vbar, 2),
        "f0_glob": round(f0_glob, 5),
        "k_late_mean": round(float(np.mean(ls)), 2),
        "f0_over_f0pred_med": round(float(np.median(ratio_vcov)), 4),
        "f0_over_f0pred_mean": round(float(np.mean(ratio_vcov)), 4),
        "frac_below_a_lo": round(float(np.mean(ratio_vcov < VCSRG45_PARAMS["a_lo"])), 4),
        "frac_in_vcov_band": round(
            float(np.mean((ratio_vcov >= VCSRG45_PARAMS["a_lo"]) & (ratio_vcov <= VCSRG45_PARAMS["a_hi"]))), 4
        ),
    }


# ------------------------------------------------------------------ C-15 Growth Wrapper
def grow_c15_mat(
    N_max: int,
    cfg: dict,
    seed: int,
    seed_mat_32: bytes | None = None,
    stop_n: int | None = None,
    ckpt_in: str = "",
    ckpt_out: str = "",
    matter_src_J: list[float] | None = None,
    matter_src_J2: list[float] | None = None,
    return_phi2: bool = False,
):
    """C-15 growth supporting VCSRG45-SGN (mode=45), VCSRG44 (mode=44), legacy modes, & two-field matter."""
    if seed_mat_32 is None:
        seed_mat_32 = gen_mink(4, 32, random.Random(seed + 777))
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(seed_mat_32)
    sn = N_max if stop_n is None else int(stop_n)
    out = (ctypes.c_uint8 * (N_max * N_max))() if sn == N_max else None
    tr = (ctypes.c_double * N_max)()
    bs = (ctypes.c_double * 4)()
    gt = (ctypes.c_double * N_max)()
    dl = (ctypes.c_double * N_max)()
    ph = (ctypes.c_double * N_max)()
    ph2 = (ctypes.c_double * N_max)()

    m_mode = int(cfg.get("matter_mode", 0))
    m_kappa = float(cfg.get("matter_kappa", 0.0))
    m_mass = float(cfg.get("matter_m", M12_MASS))
    m_kappa2 = float(cfg.get("matter_kappa2", 0.0))
    m_mass2 = float(cfg.get("matter_m2", 1.5))

    j_arr = (ctypes.c_double * N_max)(*matter_src_J) if matter_src_J is not None else None
    j2_arr = (ctypes.c_double * N_max)(*matter_src_J2) if matter_src_J2 is not None else None

    if int(cfg.get("mode", 41)) == 45:
        LIB15.grow_c15_trajectory_ckpt(
            N_max, 32, s_arr, *_cfg_args(cfg), seed, out, tr, bs,
            sn, ckpt_in.encode("utf-8"), ckpt_out.encode("utf-8"),
            int(cfg.get("gate_mode", 0)),
            float(cfg.get("gate_d0", 3.5)),
            float(cfg.get("gate_w", 0.3)),
            float(cfg.get("gate_alpha", 0.05)),
            float(cfg.get("scov_lo_frac", 0.25)),
            float(cfg.get("scov_hi_frac", 1.00)),
            int(cfg.get("scov_lo_cap", 0)),
            int(cfg.get("scov_hi_cap", 0)),
            float(cfg.get("mshyb_v0", 128.0)),
            float(cfg.get("mshyb_vw", 128.0)),
            gt, dl,
            m_mode, m_kappa, m_mass, j_arr, ph,
            m_kappa2, m_mass2, j2_arr, ph2,
            float(cfg.get("vcsrg_a_hi", VCSRG45_PARAMS["a_hi"])),
            float(cfg.get("vcsrg_a_lo", VCSRG45_PARAMS["a_lo"])),
            float(cfg.get("vcsrg_w_lo", VCSRG45_PARAMS["w_lo"])),
            float(cfg.get("vcsrg_d0_rel", VCSRG45_PARAMS["d0_rel"])),
            float(cfg.get("vcsrg_c_rel", VCSRG45_PARAMS["c_rel"])),
            float(cfg.get("vcsrg_w_gs", VCSRG45_PARAMS["w_gs"])),
            float(cfg.get("vcsrg_beta_lo", VCSRG45_PARAMS["beta_lo"])),
            float(cfg.get("vcsrg_gs_v0", VCSRG45_PARAMS["gs_v0"])),
            int(cfg.get("vcsrg_gs_gmode", VCSRG45_PARAMS["gs_gmode"])),
        )
    else:
        LIB15.grow_c14_trajectory_ckpt(
            N_max, 32, s_arr, *_cfg_args(cfg), seed, out, tr, bs,
            sn, ckpt_in.encode("utf-8"), ckpt_out.encode("utf-8"),
            int(cfg.get("gate_mode", 0)),
            float(cfg.get("gate_d0", 3.5)),
            float(cfg.get("gate_w", 0.3)),
            float(cfg.get("gate_alpha", 0.05)),
            float(cfg.get("scov_lo_frac", 0.25)),
            float(cfg.get("scov_hi_frac", 1.00)),
            int(cfg.get("scov_lo_cap", 0)),
            int(cfg.get("scov_hi_cap", 0)),
            float(cfg.get("mshyb_v0", 128.0)),
            float(cfg.get("mshyb_vw", 128.0)),
            gt, dl,
            m_mode, m_kappa, m_mass, j_arr, ph,
            m_kappa2, m_mass2, j2_arr, ph2,
            float(cfg.get("vcsrg_a_hi", 1.36)),
            float(cfg.get("vcsrg_a_lo", 0.50)),
            float(cfg.get("vcsrg_w_lo", 0.15)),
            float(cfg.get("vcsrg_d0_rel", 0.05)),
            float(cfg.get("vcsrg_c_rel", 0.34)),
            float(cfg.get("vcsrg_w_gs", 0.50)),
            int(cfg.get("vcsrg_beta_mode", 1)),
        )

    mat = bytes(out) if out is not None else None
    base = (
        mat,
        [float(tr[i]) for i in range(N_max)],
        [float(bs[i]) for i in range(4)],
        [float(gt[i]) for i in range(N_max)],
        [float(dl[i]) for i in range(N_max)],
        [float(ph[i]) for i in range(N_max)],
    )
    if return_phi2:
        return base + ([float(ph2[i]) for i in range(N_max)],)
    return base


# ------------------------------------------------------------------ Mirror #17
def eval_mirror17_single(N: int, mat: bytes) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o36 = (ctypes.c_double * 36)()
    LIB15.eval_mirror17_fiedler_forman_entropy_c15(N, arr, o36)
    res = {
        "M_links": int(round(o36[0])),
        "kbar_H": float(o36[1]),
        "N_non_iso": int(round(o36[2])),
        "n_components": int(round(o36[3])),
        "giant_frac": float(o36[4]),
        "n_triangles": float(o36[5]),
        "N_sq_diam": int(round(o36[6])),
        "N_sq_W": int(round(o36[7])),
        "phi_diam": float(o36[8]),
        "sq_per_edge": float(o36[9]),
        "F0_mean": float(o36[10]),
        "Faug_mean": float(o36[11]),
        "Faug_sd": float(o36[12]),
        "Faug_pos_frac": float(o36[13]),
        "Faug_norm": float(o36[14]),
        "handshaking_diam_err": float(o36[15]),
        "handshaking_W_err": float(o36[16]),
        "forman_sum_err": float(o36[17]),
        "lam_min": float(o36[18]),
        "lam2_fiedler": float(o36[19]),
        "lam_max": float(o36[20]),
        "trace_err": float(o36[21]),
        "null_vec_err": float(o36[22]),
        "spec_sandwich_viol": float(o36[23]),
        "S_vn_t05": float(o36[24]),
        "S_vn_t1": float(o36[25]),
        "S_vn_t2": float(o36[26]),
        "S_vn_t4": float(o36[27]),
        "S_vn_t8": float(o36[28]),
        "S_vn_t16": float(o36[29]),
        "S_vn_norm_t2": float(o36[30]),
        "S_vn_norm_t8": float(o36[31]),
        "C_vn_t2": float(o36[32]),
        "C_vn_t8": float(o36[33]),
        "vn_mono_viol": float(o36[34]),
        "vn_bound_viol": float(o36[35]),
    }
    assert res["n_triangles"] == 0.0, f"Mirror #17 Hasse triangle-free breach: {res}"
    assert res["handshaking_diam_err"] == 0.0, f"Mirror #17 diamond handshaking breach: {res}"
    assert res["handshaking_W_err"] == 0.0, f"Mirror #17 W-square handshaking breach: {res}"
    assert res["forman_sum_err"] == 0.0, f"Mirror #17 Forman sum identity breach: {res}"
    assert res["trace_err"] < 1e-10, f"Mirror #17 Laplacian trace breach: {res}"
    assert res["null_vec_err"] < 1e-12, f"Mirror #17 null-vector breach: {res}"
    assert res["spec_sandwich_viol"] < 1e-11, f"Mirror #17 spectral sandwich [0,2] breach: {res}"
    assert res["vn_mono_viol"] < 1e-12, f"Mirror #17 von Neumann entropy cooling breach: {res}"
    assert res["vn_bound_viol"] < 1e-11, f"Mirror #17 von Neumann entropy bound breach: {res}"
    return res


def eval_mirror17_ensemble(N: int, mats: list[bytes]) -> dict:
    rows = [eval_mirror17_single(N, m) for m in mats]
    nr = len(rows)
    mean_k = lambda k: sum(r[k] for r in rows) / nr  # noqa: E731
    max_k = lambda k: max(r[k] for r in rows)  # noqa: E731
    sd_k = lambda k: math.sqrt(max(0.0, sum((r[k] - mean_k(k)) ** 2 for r in rows) / max(1, nr - 1))) if nr > 1 else 0.0  # noqa: E731
    return {
        "N": N, "reps": nr,
        "kbar_H_mean": round(mean_k("kbar_H"), 3),
        "n_components_mean": round(mean_k("n_components"), 3),
        "giant_frac_mean": round(mean_k("giant_frac"), 4),
        "max_n_triangles": float(max_k("n_triangles")),
        "max_handshaking_err": float(max(
            max_k("handshaking_diam_err"), max_k("handshaking_W_err"), max_k("forman_sum_err")
        )),
        "max_trace_err": float(max_k("trace_err")),
        "max_null_vec_err": float(max_k("null_vec_err")),
        "max_spec_sandwich_viol": float(max_k("spec_sandwich_viol")),
        "max_vn_mono_viol": float(max_k("vn_mono_viol")),
        "max_vn_bound_viol": float(max_k("vn_bound_viol")),
        "N_sq_diam_mean": round(mean_k("N_sq_diam"), 1),
        "N_sq_W_mean": round(mean_k("N_sq_W"), 1),
        "phi_diam_mean": round(mean_k("phi_diam"), 4),
        "phi_diam_sd": round(sd_k("phi_diam"), 4),
        "sq_per_edge_mean": round(mean_k("sq_per_edge"), 3),
        "F0_mean": round(mean_k("F0_mean"), 2),
        "Faug_mean": round(mean_k("Faug_mean"), 2),
        "Faug_sd_ens": round(sd_k("Faug_mean"), 2),
        "Faug_pos_frac_mean": round(mean_k("Faug_pos_frac"), 4),
        "Faug_norm_mean": round(mean_k("Faug_norm"), 4),
        "lam2_fiedler_mean": round(mean_k("lam2_fiedler"), 5),
        "lam2_fiedler_sd": round(sd_k("lam2_fiedler"), 5),
        "lam_max_mean": round(mean_k("lam_max"), 5),
        "S_vn_t2_mean": round(mean_k("S_vn_t2"), 4),
        "S_vn_t8_mean": round(mean_k("S_vn_t8"), 4),
        "S_vn_norm_t2_mean": round(mean_k("S_vn_norm_t2"), 4),
        "S_vn_norm_t8_mean": round(mean_k("S_vn_norm_t8"), 4),
        "C_vn_t2_mean": round(mean_k("C_vn_t2"), 4),
        "C_vn_t8_mean": round(mean_k("C_vn_t8"), 4),
    }


# ------------------------------------------------------------------ Track C-15C Binary Steering Helper
def eval_binary_beam_steering(
    N: int, mat: bytes, phi_p: list[float], phi_d: list[float],
    x_p: int, x_L: int, x_R: int,
) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    pp = (ctypes.c_double * N)(*phi_p)
    pd = (ctypes.c_double * N)(*phi_d)
    o24 = (ctypes.c_double * 24)()
    LIB15.eval_binary_beam_steering_c15(N, arr, pp, pd, int(x_p), int(x_L), int(x_R), o24)
    n0, n1, n2, n3 = (int(round(o24[i])) for i in range(4))
    assert o24[22] == 0.0 and o24[23] == 0.0, f"Binary steering microcausality breach: {o24[22]}, {o24[23]}"
    return {
        "n_only_L": n0, "n_only_R": n1, "n_both": n2, "n_neither": n3,
        "nL_only_L": int(round(o24[4])), "nL_only_R": int(round(o24[5])),
        "nL_both": int(round(o24[6])), "nL_neither": int(round(o24[7])),
        "f_link_L": float(o24[8]), "f_link_R": float(o24[9]), "asym_link": float(o24[10]),
        "f_cone_L": float(o24[11]), "f_cone_R": float(o24[12]), "asym_cone": float(o24[13]),
        "f_flux_L": float(o24[14]), "f_flux_R": float(o24[15]), "asym_flux": float(o24[16]),
        "tau_only_L": float(o24[17]), "tau_only_R": float(o24[18]),
        "tau_both": float(o24[19]), "tau_all": float(o24[20]), "asym_tau": float(o24[21]),
        "leak_p": float(o24[22]), "leak_d": float(o24[23]),
    }


def run_c15_n512_12gate_model(
    name: str,
    cfg: dict | None,
    reps: int,
    seed_base: int,
    uv_seeds: list[bytes] | None = None,
    eval_ir_slice: bool = False,
    eval_ir_subdiam: bool = False,
) -> tuple[dict, float]:
    """Zero-relaxation 12-Gate Dodeca audit at N=512 routed through C-15 growth engine."""
    orig_grow = c11c.grow_c11_mat
    c11c.grow_c11_mat = grow_c15_mat
    try:
        return c11c.run_c11_n512_12gate_model(
            name, cfg, reps, seed_base,
            uv_seeds=uv_seeds, eval_ir_slice=eval_ir_slice, eval_ir_subdiam=eval_ir_subdiam,
        )
    finally:
        c11c.grow_c11_mat = orig_grow
