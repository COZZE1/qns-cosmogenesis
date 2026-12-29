#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 17 (C-16 V1: Phase 16).

New in C-16 (strictly 0-bit backward compatible with C-15/C-14/C-13/C-12/C-11/C-10/C-9):
  * Exact 0-bit C99 Algorithmic Speedups (Transitivity Collapse + Down-Set P_static + Cand Dedup)
  * VCSRG46-FLR (mode = 46): Self-Damped Equilibrium Signed Monotone CSRG
      - Unique globally attracting in-band fixed point lam_lf* = lam_flr > 0
      - Globally monotone in f0 for all lam_lf > 0; strictly negative under link starvation
      - ZERO BD_d, ZERO hardcoded 4, ZERO external clock n, ZERO gamma, ZERO extra ckpt state
  * Mirror #18 (eval_mirror18_ollivier_ricci_c16):
      - Exact int64 primal-dual optimal-transport Ollivier-Ricci (kappa_OR^0 <= 0) and
        exact Lin-Lu-Yau (kappa_LLY = 2*kappa_OR^{1/2} in [-2+2/du+2/dv, 1/du+1/dv])
      - Machine-certified 0.0 integer duality gap, 0.0 dual feasibility violation, 0.0 triangles,
        0.0 ceiling/floor breach, and exact (d=1, d=2, d=3) transport mass decomposition
  * Track C-16C (matter_mode = 4, eval_dipole_beam_steering_c16):
      - Three independent retarded Johnston Klein-Gordon fields (probe + lens L + lens R)
      - Cooperative opposite-sign binary-dipole steering + triple-microcausality certification.
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import numpy as np

C16_DIR = os.path.dirname(os.path.abspath(__file__))
C15_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c15_phase15_sgnvcsrg45_mirror17_impactlensing_n8192_20261228"
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C11_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227"
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C16_DIR, C15_DIR, C14_DIR, C13_DIR, C12_DIR, C11_DIR, C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
import c10_common_20261227 as c10c  # noqa: E402
import c11_common_20261227 as c11c  # noqa: E402
import c12_common_20261227 as c12c  # noqa: E402
import c13_common_20261227 as c13c  # noqa: E402
import c14_common_20261228 as c14c  # noqa: E402
import c15_common_20261228 as c15c  # noqa: E402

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
from c15_common_20261228 import (  # noqa: E402
    CFG_C15_VCSRG45, VCSRG45_PARAMS, with_vcsrg45,
    mm_rho, inv_mm, vol_cov_link_ratio_c15,
    eval_mirror17_single, eval_mirror17_ensemble, eval_binary_beam_steering,
)

LIB15_ORIG = c15c.LIB15

_C15_FUNCS = list(c15c._C14_FUNCS) + [
    "grow_c15_trajectory_ckpt",
    "eval_mirror17_fiedler_forman_entropy_c15",
    "eval_binary_beam_steering_c15",
]


def load_c16_lib(so_name: str = "libc16_phase16_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C16_DIR, so_name))
    for nm in _C15_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB15_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5", "c10_bessel_j1"):
        getattr(lib, nm).restype = getattr(LIB15_ORIG, nm).restype

    # grow_c16_trajectory_ckpt inserts (matter_kappa3, matter_m3, matter_src_J3, out_phi3)
    # right after out_phi2, and appends vcsrg_lam_flr at the end.
    c15_args = list(LIB15_ORIG.grow_c15_trajectory_ckpt.argtypes)
    # In grow_c15_trajectory_ckpt, the last 9 args are vcsrg_a_hi .. vcsrg_gs_gmode
    head_args = c15_args[:-9]
    vcsrg_args = c15_args[-9:]
    lib.grow_c16_trajectory_ckpt.argtypes = (
        head_args
        + [
            ctypes.c_double,                   # matter_kappa3
            ctypes.c_double,                   # matter_m3
            ctypes.POINTER(ctypes.c_double),   # matter_src_J3
            ctypes.POINTER(ctypes.c_double),   # out_phi3
        ]
        + vcsrg_args
        + [
            ctypes.c_double,                   # vcsrg_lam_flr
        ]
    )
    lib.eval_mirror18_ollivier_ricci_c16.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_dipole_beam_steering_c16.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB16 = load_c16_lib()
c15c.LIB15 = LIB16
c14c.LIB14 = LIB16
c13c.LIB13 = LIB16
c12c.LIB12 = LIB16
c11c.LIB11 = LIB16
c10c.LIB10 = LIB16
c9c.LIB9 = LIB16

# Locked canonical VCSRG46-FLR parameters (single parameter set across ALL tracks; zero per-seed retuning)
VCSRG46_PARAMS = {
    "mode": 46,
    "a_hi": 1.35,
    "a_lo": 0.50,
    "w_lo": 0.25,
    "d0_rel": 0.05,
    "c_rel": 0.17,
    "w_gs": 0.65,
    "beta_lo": 0.60,
    "gs_v0": 64.0,
    "gs_gmode": 0,
    "lam_flr": 0.55,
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


def with_vcsrg46(
    cfg: dict,
    a_hi: float = VCSRG46_PARAMS["a_hi"],
    a_lo: float = VCSRG46_PARAMS["a_lo"],
    w_lo: float = VCSRG46_PARAMS["w_lo"],
    d0_rel: float = VCSRG46_PARAMS["d0_rel"],
    c_rel: float = VCSRG46_PARAMS["c_rel"],
    w_gs: float = VCSRG46_PARAMS["w_gs"],
    beta_lo: float = VCSRG46_PARAMS["beta_lo"],
    gs_v0: float = VCSRG46_PARAMS["gs_v0"],
    gs_gmode: int = VCSRG46_PARAMS["gs_gmode"],
    lam_flr: float = VCSRG46_PARAMS["lam_flr"],
) -> dict:
    out = dict(cfg)
    out.update(
        mode=46,
        vcsrg_a_hi=a_hi,
        vcsrg_a_lo=a_lo,
        vcsrg_w_lo=w_lo,
        vcsrg_d0_rel=d0_rel,
        vcsrg_c_rel=c_rel,
        vcsrg_w_gs=w_gs,
        vcsrg_beta_lo=beta_lo,
        vcsrg_gs_v0=gs_v0,
        vcsrg_gs_gmode=gs_gmode,
        vcsrg_lam_flr=lam_flr,
    )
    return out


CFG_C16_VCSRG46 = with_vcsrg46(
    with_mshyb_gate(
        CFG_CSRG41,
        gate_mode=5, d0=3.5, w=0.3, alpha=0.05,
        scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=0, scov_hi_cap=0,
        mshyb_v0=128.0, mshyb_vw=128.0,
    )
)


# ------------------------------------------------------------------ C-16 Growth Wrapper
def grow_c16_mat(
    N_max: int,
    cfg: dict,
    seed: int,
    seed_mat_32: bytes | None = None,
    stop_n: int | None = None,
    ckpt_in: str = "",
    ckpt_out: str = "",
    matter_src_J: list[float] | None = None,
    matter_src_J2: list[float] | None = None,
    matter_src_J3: list[float] | None = None,
    return_phi2: bool = False,
    return_phi3: bool = False,
):
    """C-16 growth supporting VCSRG46-FLR (mode=46), legacy modes, and 1/2/3-field matter."""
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
    ph3 = (ctypes.c_double * N_max)()

    m_mode = int(cfg.get("matter_mode", 0))
    m_kappa = float(cfg.get("matter_kappa", 0.0))
    m_mass = float(cfg.get("matter_m", M12_MASS))
    m_kappa2 = float(cfg.get("matter_kappa2", 0.0))
    m_mass2 = float(cfg.get("matter_m2", 1.5))
    m_kappa3 = float(cfg.get("matter_kappa3", 0.0))
    m_mass3 = float(cfg.get("matter_m3", 1.5))

    j_arr = (ctypes.c_double * N_max)(*matter_src_J) if matter_src_J is not None else None
    j2_arr = (ctypes.c_double * N_max)(*matter_src_J2) if matter_src_J2 is not None else None
    j3_arr = (ctypes.c_double * N_max)(*matter_src_J3) if matter_src_J3 is not None else None

    mode_i = int(cfg.get("mode", 41))
    if mode_i == 46 or m_mode == 4:
        LIB16.grow_c16_trajectory_ckpt(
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
            m_kappa3, m_mass3, j3_arr, ph3,
            float(cfg.get("vcsrg_a_hi", VCSRG46_PARAMS["a_hi"])),
            float(cfg.get("vcsrg_a_lo", VCSRG46_PARAMS["a_lo"])),
            float(cfg.get("vcsrg_w_lo", VCSRG46_PARAMS["w_lo"])),
            float(cfg.get("vcsrg_d0_rel", VCSRG46_PARAMS["d0_rel"])),
            float(cfg.get("vcsrg_c_rel", VCSRG46_PARAMS["c_rel"])),
            float(cfg.get("vcsrg_w_gs", VCSRG46_PARAMS["w_gs"])),
            float(cfg.get("vcsrg_beta_lo", VCSRG46_PARAMS["beta_lo"])),
            float(cfg.get("vcsrg_gs_v0", VCSRG46_PARAMS["gs_v0"])),
            int(cfg.get("vcsrg_gs_gmode", VCSRG46_PARAMS["gs_gmode"])),
            float(cfg.get("vcsrg_lam_flr", VCSRG46_PARAMS["lam_flr"])),
        )
    elif mode_i == 45:
        LIB16.grow_c15_trajectory_ckpt(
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
        LIB16.grow_c14_trajectory_ckpt(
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
    if return_phi3:
        return base + ([float(ph2[i]) for i in range(N_max)], [float(ph3[i]) for i in range(N_max)])
    if return_phi2:
        return base + ([float(ph2[i]) for i in range(N_max)],)
    return base


# ------------------------------------------------------------------ Mirror #18
def eval_mirror18_single(N: int, mat: bytes, max_edges: int = 0) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o32 = (ctypes.c_double * 32)()
    LIB16.eval_mirror18_ollivier_ricci_c16(N, arr, int(max_edges), o32)
    res = {
        "M_links": int(round(o32[0])),
        "n_edges_eval": int(round(o32[1])),
        "exact_all_edges": bool(o32[2] > 0.5),
        "kbar_H": float(o32[3]),
        "tri_overlap_max": float(o32[4]),
        "max_duality_gap": float(o32[5]),
        "max_dual_feas_viol": float(o32[6]),
        "max_or0_pos_viol": float(o32[7]),
        "max_lly_ceil_viol": float(o32[8]),
        "max_lly_floor_viol": float(o32[9]),
        "kappa_or0_mean": float(o32[10]),
        "kappa_or0_sd": float(o32[11]),
        "kappa_or0_med": float(o32[12]),
        "kappa_or0_zero_frac": float(o32[13]),
        "kappa_lly_mean": float(o32[14]),
        "kappa_lly_sd": float(o32[15]),
        "kappa_lly_med": float(o32[16]),
        "kappa_lly_pos_frac": float(o32[17]),
        "kappa_lly_neg_frac": float(o32[18]),
        "kappa_lly_norm_mean": float(o32[19]),
        "kappa_lly_exc_tree_mean": float(o32[20]),
        "p_d1_or0_mean": float(o32[21]),
        "p_d2_or0_mean": float(o32[22]),
        "p_d3_or0_mean": float(o32[23]),
        "p_d1_lly_mean": float(o32[24]),
        "p_d2_lly_mean": float(o32[25]),
        "p_d3_lly_mean": float(o32[26]),
        "cost_pair_d1_frac": float(o32[27]),
        "cost_pair_d2_frac": float(o32[28]),
        "cost_pair_d3_frac": float(o32[29]),
        "kappa_lly_q10": float(o32[30]),
        "kappa_lly_q90": float(o32[31]),
    }
    assert res["tri_overlap_max"] == 0.0, f"Mirror #18 triangle overlap breach: {res}"
    assert res["max_duality_gap"] == 0.0, f"Mirror #18 KR duality gap breach: {res}"
    assert res["max_dual_feas_viol"] == 0.0, f"Mirror #18 dual feasibility breach: {res}"
    assert res["max_or0_pos_viol"] <= 1e-12, f"Mirror #18 kappa_OR^0 <= 0 breach: {res}"
    assert res["max_lly_ceil_viol"] <= 1e-12, f"Mirror #18 kappa_LLY ceiling breach: {res}"
    assert res["max_lly_floor_viol"] <= 1e-12, f"Mirror #18 kappa_LLY tree-floor breach: {res}"
    return res


def eval_mirror18_ensemble(N: int, mats: list[bytes], max_edges: int = 0) -> dict:
    rows = [eval_mirror18_single(N, m, max_edges=max_edges) for m in mats]
    nr = len(rows)
    mean_k = lambda k: sum(r[k] for r in rows) / nr  # noqa: E731
    max_k = lambda k: max(r[k] for r in rows)  # noqa: E731
    sd_k = lambda k: math.sqrt(max(0.0, sum((r[k] - mean_k(k)) ** 2 for r in rows) / max(1, nr - 1))) if nr > 1 else 0.0  # noqa: E731
    return {
        "N": N, "reps": nr,
        "exact_all_edges_all": all(r["exact_all_edges"] for r in rows),
        "M_links_mean": round(mean_k("M_links"), 1),
        "n_edges_eval_mean": round(mean_k("n_edges_eval"), 1),
        "kbar_H_mean": round(mean_k("kbar_H"), 3),
        "max_tri_overlap": float(max_k("tri_overlap_max")),
        "max_duality_gap": float(max_k("max_duality_gap")),
        "max_dual_feas_viol": float(max_k("max_dual_feas_viol")),
        "max_or0_pos_viol": float(max_k("max_or0_pos_viol")),
        "max_lly_ceil_viol": float(max_k("max_lly_ceil_viol")),
        "max_lly_floor_viol": float(max_k("max_lly_floor_viol")),
        "kappa_or0_mean": round(mean_k("kappa_or0_mean"), 5),
        "kappa_or0_sd_ens": round(sd_k("kappa_or0_mean"), 5),
        "kappa_or0_zero_frac": round(mean_k("kappa_or0_zero_frac"), 4),
        "kappa_lly_mean": round(mean_k("kappa_lly_mean"), 5),
        "kappa_lly_sd_ens": round(sd_k("kappa_lly_mean"), 5),
        "kappa_lly_med": round(mean_k("kappa_lly_med"), 5),
        "kappa_lly_pos_frac": round(mean_k("kappa_lly_pos_frac"), 4),
        "kappa_lly_neg_frac": round(mean_k("kappa_lly_neg_frac"), 4),
        "kappa_lly_norm_mean": round(mean_k("kappa_lly_norm_mean"), 4),
        "kappa_lly_exc_tree_mean": round(mean_k("kappa_lly_exc_tree_mean"), 5),
        "p_d1_or0_mean": round(mean_k("p_d1_or0_mean"), 4),
        "p_d2_or0_mean": round(mean_k("p_d2_or0_mean"), 4),
        "p_d3_or0_mean": round(mean_k("p_d3_or0_mean"), 4),
        "p_d1_lly_mean": round(mean_k("p_d1_lly_mean"), 4),
        "p_d2_lly_mean": round(mean_k("p_d2_lly_mean"), 4),
        "p_d3_lly_mean": round(mean_k("p_d3_lly_mean"), 4),
        "cost_pair_d1_frac": round(mean_k("cost_pair_d1_frac"), 5),
        "cost_pair_d2_frac": round(mean_k("cost_pair_d2_frac"), 5),
        "cost_pair_d3_frac": round(mean_k("cost_pair_d3_frac"), 5),
    }


# ------------------------------------------------------------------ Track C-16C Dipole Steering
def eval_dipole_beam_steering(
    N: int, mat: bytes, phi_p: list[float], phi_L: list[float], phi_R: list[float],
    x_p: int, x_L: int, x_R: int,
) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    pp = (ctypes.c_double * N)(*phi_p)
    pL = (ctypes.c_double * N)(*phi_L)
    pR = (ctypes.c_double * N)(*phi_R)
    o26 = (ctypes.c_double * 26)()
    LIB16.eval_dipole_beam_steering_c16(N, arr, pp, pL, pR, int(x_p), int(x_L), int(x_R), o26)
    assert o26[25] == 0.0, f"Dipole triple-microcausality breach: {o26[22]}, {o26[23]}, {o26[24]}"
    return {
        "n_only_L": int(round(o26[0])), "n_only_R": int(round(o26[1])),
        "n_both": int(round(o26[2])), "n_neither": int(round(o26[3])),
        "nL_only_L": int(round(o26[4])), "nL_only_R": int(round(o26[5])),
        "nL_both": int(round(o26[6])), "nL_neither": int(round(o26[7])),
        "f_link_L": float(o26[8]), "f_link_R": float(o26[9]), "asym_link": float(o26[10]),
        "f_cone_L": float(o26[11]), "f_cone_R": float(o26[12]), "asym_cone": float(o26[13]),
        "f_flux_L": float(o26[14]), "f_flux_R": float(o26[15]), "asym_flux": float(o26[16]),
        "tau_only_L": float(o26[17]), "tau_only_R": float(o26[18]),
        "tau_both": float(o26[19]), "tau_all": float(o26[20]), "asym_tau": float(o26[21]),
        "leak_p": float(o26[22]), "leak_L": float(o26[23]), "leak_R": float(o26[24]),
        "max_leak": float(o26[25]),
    }


def run_c16_n512_12gate_model(
    name: str,
    cfg: dict | None,
    reps: int,
    seed_base: int,
    uv_seeds: list[bytes] | None = None,
    eval_ir_slice: bool = False,
    eval_ir_subdiam: bool = False,
) -> tuple[dict, float]:
    """Zero-relaxation 12-Gate Dodeca audit at N=512 routed through C-16 growth engine."""
    orig_grow = c11c.grow_c11_mat
    c11c.grow_c11_mat = grow_c16_mat
    try:
        return c11c.run_c11_n512_12gate_model(
            name, cfg, reps, seed_base,
            uv_seeds=uv_seeds, eval_ir_slice=eval_ir_slice, eval_ir_subdiam=eval_ir_subdiam,
        )
    finally:
        c11c.grow_c11_mat = orig_grow
