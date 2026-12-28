#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 15 (C-14 V1: Phase 14).

New in C-14 (strictly 0-bit backward compatible with C-13/C-12/C-11/C-10/C-9 when mode != 44):
  * Pure-Order Volume-Covariant Band-Stabilized CSRG (VCSRG44, mode = 44):
    Eliminates Structural Obstruction #14 (large-N fixed-floor & unscaled link-fraction
    ratchet driving bulk Ricci drift R_C10 = -0.49..-0.61) using intrinsic Myrheim-Meyer
    volume covariance f0_pred(V) = f0_glob * clamp(V / vbar, 0.25, 6.0)^{-2/d_MM(rho_n)},
    scale-covariant floor d0 = d0_rel * f0_pred, two-sided band hinge [a_lo, a_hi], and
    band-stabilized Callan-Symanzik beta function (ZERO BD_d, ZERO hardcoded 4, ZERO
    external clock n, ZERO gamma, ZERO upper volume cap).
  * Mirror #16 (eval_mirror16_spectral_raych_c14): Exact Symmetric Hasse-Link Graph
    Laplacian L_H = D_H - A_H (zero row-sum, Dirichlet identity, PSD), Exact Lazy
    Random-Walk Heat-Kernel Return Probability P_ret(t) (monotonicity, convexity, spectral
    dimension flow d_S(tau)), and Exact Longest-Chain DP + Discrete Alexandrov Proper-Time
    Shell Raychaudhuri Expansion Theta_Raych & Brightwell-Gregory Scaling.
  * Track C-14C (eval_shapiro_lensing_c14): Sub-Nyquist Two-Species Interactive
    Gravitational Lensing, Exact 5-Region Disjoint Partition, Shapiro Longest-Chain
    Proper-Time Delay tau_1(x_1 -> z), and Nonlinear Cross-Species Backreaction.
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys

C14_DIR = os.path.dirname(os.path.abspath(__file__))
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C11_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227"
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C14_DIR, C13_DIR, C12_DIR, C11_DIR, C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
import c10_common_20261227 as c10c  # noqa: E402
import c11_common_20261227 as c11c  # noqa: E402
import c12_common_20261227 as c12c  # noqa: E402
import c13_common_20261227 as c13c  # noqa: E402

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

LIB13_ORIG = c13c.LIB13

_C13_FUNCS = list(c13c._C12_FUNCS) + [
    "grow_c13_trajectory_ckpt",
    "eval_mirror15_peierls_sky_c13",
    "eval_quadrupole_tidal_c13",
]


def load_c14_lib(so_name: str = "libc14_phase14_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C14_DIR, so_name))
    for nm in _C13_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB13_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5", "c10_bessel_j1"):
        getattr(lib, nm).restype = getattr(LIB13_ORIG, nm).restype

    lib.grow_c14_trajectory_ckpt.argtypes = (
        list(LIB13_ORIG.grow_c13_trajectory_ckpt.argtypes)
        + [
            ctypes.c_double, ctypes.c_double, ctypes.c_double,  # vcsrg_a_hi, a_lo, w_lo
            ctypes.c_double, ctypes.c_double, ctypes.c_double,  # vcsrg_d0_rel, c_rel, w_gs
            ctypes.c_int,                                       # vcsrg_beta_mode
        ]
    )
    lib.eval_mirror16_spectral_raych_c14.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_shapiro_lensing_c14.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB14 = load_c14_lib()
c13c.LIB13 = LIB14
c12c.LIB12 = LIB14
c11c.LIB11 = LIB14
c10c.LIB10 = LIB14
c9c.LIB9 = LIB14

VCSRG44_PARAMS = {
    "mode": 44,
    "a_hi": 1.36,
    "a_lo": 0.50,
    "w_lo": 0.15,
    "d0_rel": 0.05,
    "c_rel": 0.34,
    "w_gs": 0.50,
    "beta_mode": 1,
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


def with_vcsrg44(
    cfg: dict,
    a_hi: float = 1.36,
    a_lo: float = 0.50,
    w_lo: float = 0.15,
    d0_rel: float = 0.05,
    c_rel: float = 0.34,
    w_gs: float = 0.50,
    beta_mode: int = 1,
) -> dict:
    out = dict(cfg)
    out.update(
        mode=44,
        vcsrg_a_hi=a_hi,
        vcsrg_a_lo=a_lo,
        vcsrg_w_lo=w_lo,
        vcsrg_d0_rel=d0_rel,
        vcsrg_c_rel=c_rel,
        vcsrg_w_gs=w_gs,
        vcsrg_beta_mode=beta_mode,
    )
    return out


CFG_C14_VCSRG44 = with_vcsrg44(
    with_mshyb_gate(
        CFG_CSRG41,
        gate_mode=5, d0=3.5, w=0.3, alpha=0.05,
        scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=0, scov_hi_cap=0,
        mshyb_v0=128.0, mshyb_vw=128.0,
    ),
    a_hi=1.36, a_lo=0.50, w_lo=0.15, d0_rel=0.05, c_rel=0.34, w_gs=0.50, beta_mode=1,
)


# ------------------------------------------------------------------ C-14 Growth Wrapper
def grow_c14_mat(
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
    """C-14 growth supporting VCSRG44 (mode=44), MSHYB_G35 (gate_mode=5), and two-field matter."""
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

    if matter_src_J is not None:
        assert len(matter_src_J) == N_max
        j_arr = (ctypes.c_double * N_max)(*matter_src_J)
    else:
        j_arr = None
    if matter_src_J2 is not None:
        assert len(matter_src_J2) == N_max
        j2_arr = (ctypes.c_double * N_max)(*matter_src_J2)
    else:
        j2_arr = None

    LIB14.grow_c14_trajectory_ckpt(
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


# ------------------------------------------------------------------ Mirror #16
def eval_mirror16_single(N: int, mat: bytes, n_probes: int = 64, n_bases: int = 32) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o28 = (ctypes.c_double * 28)()
    LIB14.eval_mirror16_spectral_raych_c14(N, arr, int(n_probes), int(n_bases), o28)
    res = {
        "kbar_H": float(o28[0]),
        "lap_row_sum_err": float(o28[1]),
        "lap_dirichlet_err": float(o28[2]),
        "lap_psd_min_quad": float(o28[3]),
        "heat_mono_viol": float(o28[4]),
        "heat_conv_viol": float(o28[5]),
        "P_ret_2": float(o28[6]),
        "P_ret_4": float(o28[7]),
        "P_ret_8": float(o28[8]),
        "P_ret_12": float(o28[9]),
        "P_ret_24": float(o28[10]),
        "dS_uv": float(o28[11]),
        "dS_mid": float(o28[12]),
        "dS_ir": float(o28[13]),
        "dS_flow_drop": float(o28[14]),
        "n_probes": int(round(o28[15])),
        "H_poset": int(round(o28[16])),
        "d_BG_glob": float(o28[17]),
        "S1_mean": float(o28[18]),
        "S2_mean": float(o28[19]),
        "S3_mean": float(o28[20]),
        "S4_mean": float(o28[21]),
        "Theta_12": float(o28[22]),
        "Theta_23": float(o28[23]),
        "Theta_34": float(o28[24]),
        "Raych_focus": float(o28[25]),
        "c_BG_diam": float(o28[26]),
        "chain_link_exact_err": float(o28[27]),
    }
    assert res["lap_row_sum_err"] == 0.0, f"Mirror #16 Laplacian row-sum breach: {res}"
    assert res["lap_dirichlet_err"] < 1e-11, f"Mirror #16 Dirichlet identity breach: {res}"
    assert res["lap_psd_min_quad"] >= -1e-12, f"Mirror #16 Laplacian PSD breach: {res}"
    assert res["heat_mono_viol"] < 1e-13, f"Mirror #16 heat monotonicity breach: {res}"
    assert res["heat_conv_viol"] < 1e-13, f"Mirror #16 heat convexity breach: {res}"
    assert res["chain_link_exact_err"] == 0.0, f"Mirror #16 longest-chain link optimality breach: {res}"
    return res


def eval_mirror16_ensemble(N: int, mats: list[bytes], n_probes: int = 64, n_bases: int = 32) -> dict:
    rows = [eval_mirror16_single(N, m, n_probes=n_probes, n_bases=n_bases) for m in mats]
    nr = len(rows)
    mean_k = lambda k: sum(r[k] for r in rows) / nr  # noqa: E731
    max_k = lambda k: max(r[k] for r in rows)  # noqa: E731
    min_k = lambda k: min(r[k] for r in rows)  # noqa: E731
    sd_k = lambda k: math.sqrt(max(0.0, sum((r[k] - mean_k(k)) ** 2 for r in rows) / max(1, nr - 1))) if nr > 1 else 0.0  # noqa: E731
    return {
        "N": N, "reps": nr,
        "kbar_H_mean": round(mean_k("kbar_H"), 3),
        "max_lap_row_sum_err": float(max_k("lap_row_sum_err")),
        "max_lap_dirichlet_err": float(max_k("lap_dirichlet_err")),
        "min_lap_psd_quad": float(min_k("lap_psd_min_quad")),
        "max_heat_mono_viol": float(max_k("heat_mono_viol")),
        "max_heat_conv_viol": float(max_k("heat_conv_viol")),
        "max_chain_link_err": float(max_k("chain_link_exact_err")),
        "P_ret_8_mean": round(mean_k("P_ret_8"), 6),
        "P_ret_24_mean": round(mean_k("P_ret_24"), 6),
        "dS_uv_mean": round(mean_k("dS_uv"), 4),
        "dS_uv_sd": round(sd_k("dS_uv"), 4),
        "dS_mid_mean": round(mean_k("dS_mid"), 4),
        "dS_mid_sd": round(sd_k("dS_mid"), 4),
        "dS_ir_mean": round(mean_k("dS_ir"), 4),
        "dS_ir_sd": round(sd_k("dS_ir"), 4),
        "H_poset_mean": round(mean_k("H_poset"), 2),
        "d_BG_glob_mean": round(mean_k("d_BG_glob"), 4),
        "d_BG_glob_sd": round(sd_k("d_BG_glob"), 4),
        "Theta_12_mean": round(mean_k("Theta_12"), 4),
        "Theta_23_mean": round(mean_k("Theta_23"), 4),
        "Raych_focus_mean": round(mean_k("Raych_focus"), 4),
        "c_BG_diam_mean": round(mean_k("c_BG_diam"), 4),
        "S3_mean": round(mean_k("S3_mean"), 3),
    }


# ------------------------------------------------------------------ Track C-14C Shapiro Lensing Helper
def eval_shapiro_lensing(
    N: int, mat: bytes, phi1: list[float], phi2: list[float],
    R_bd: list[float], x1: int, x2: int,
) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    p1_arr = (ctypes.c_double * N)(*phi1)
    p2_arr = (ctypes.c_double * N)(*phi2)
    r_arr = (ctypes.c_double * N)(*R_bd)
    o28 = (ctypes.c_double * 28)()
    LIB14.eval_shapiro_lensing_c14(N, arr, p1_arr, p2_arr, r_arr, int(x1), int(x2), o28)
    n0 = int(round(o28[0]))
    n1 = int(round(o28[1]))
    n2 = int(round(o28[2]))
    n3 = int(round(o28[3]))
    n4 = int(round(o28[4]))
    assert n0 + n1 + n2 + n3 + n4 == N - 2, f"5-region lensing partition sum mismatch: {n0+n1+n2+n3+n4} != {N-2}"
    assert o28[24] == 0.0 and o28[25] == 0.0, f"Two-species microcausality breach: {o28[24]}, {o28[25]}"
    return {
        "n_ov_halo": n0, "n_ov_b2": n1, "n_pure1": n2, "n_pure2": n3, "n_out": n4,
        "n_L1": int(round(o28[5])), "n_L1_in_f2": int(round(o28[6])),
        "link_lens_frac": float(o28[7]),
        "cone_lens_frac": float(o28[8]),
        "flux1_lens_frac": float(o28[9]),
        "tau1_all_fut1": float(o28[10]),
        "tau1_ov_b2": float(o28[11]),
        "tau1_pure1": float(o28[12]),
        "tau1_late_fut1": float(o28[13]),
        "tau1_max_fut1": int(round(o28[14])),
        "phi1_sq_ov_b2": float(o28[15]),
        "phi1_sq_pure1": float(o28[16]),
        "phi1_sq_L1": float(o28[17]),
        "phi2_sq_ov_b2": float(o28[18]),
        "phi2_sq_pure2": float(o28[19]),
        "R_ov_b2": float(o28[20]),
        "R_pure1": float(o28[21]),
        "R_pure2": float(o28[22]),
        "R_out": float(o28[23]),
        "leak1": float(o28[24]),
        "leak2": float(o28[25]),
        "tau2_all_fut2": float(o28[26]),
        "n_late_fut1": int(round(o28[27])),
    }


def run_c14_n512_12gate_model(
    name: str,
    cfg: dict | None,
    reps: int,
    seed_base: int,
    uv_seeds: list[bytes] | None = None,
    eval_ir_slice: bool = False,
    eval_ir_subdiam: bool = False,
) -> tuple[dict, float]:
    """Zero-relaxation 12-Gate Dodeca audit at N=512 routed through C-14 growth engine."""
    orig_grow = c11c.grow_c11_mat
    c11c.grow_c11_mat = grow_c14_mat
    try:
        return c11c.run_c11_n512_12gate_model(
            name, cfg, reps, seed_base,
            uv_seeds=uv_seeds, eval_ir_slice=eval_ir_slice, eval_ir_subdiam=eval_ir_subdiam,
        )
    finally:
        c11c.grow_c11_mat = orig_grow
