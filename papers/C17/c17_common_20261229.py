#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 18 (C-17 V1: Phase 17).

New in C-17 (strictly 0-bit backward compatible with C-16/C-15/C-14/C-13/C-12/C-11/C-10/C-9):
  * Exact 0-bit C99 Speedups (Harley-Seal AVX2 CSA popcnt, Branch A Transitivity Collapse,
    Branch B Timelike O(1) Collapse + Spacelike Middle-Zero Skip)
  * VCSRG47-ASYM (mode = 47): Asymmetric Sag-Only Equilibrium Signed Monotone CSRG
      - Cures Structural Obstruction #16 (full -c_rel upward discharge for all lam_lf >= 2*lam_flr_eff)
      - Preserves unique attracting equilibrium lam_lf* = lam_flr_eff & N=512 12/12 Dodeca-Grand-Slam
      - ZERO new parameters beyond lam_flr, ZERO BD_d, ZERO 4, ZERO n, ZERO gamma, ZERO extra ckpt state
  * Mirror #19 (eval_mirror19_geodev_spectral_c17):
      - Exact Triangle-Free Normalized Hasse Spectral Action Moments (M1..M4, Tr(A_norm^3)==0.0,
        M3 - 3*M2 + 2*M1 == 0.0, exact S4_diag + S4_wedge + S4_cyc4 4-cycle holonomy)
      - Pure-Order Alexandrov Geodesic-Deviation Profile (exact layer-sum conservation, mid-slice
        waist compactness W_mid, geodesic-bundle coverage f_geo, time-reversal symmetry A_TR).
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import numpy as np

C17_DIR = os.path.dirname(os.path.abspath(__file__))
C16_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c16_phase16_vcsrg46flr_mirror18_ollivier_multilens_n8192_20261228"
C15_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c15_phase15_sgnvcsrg45_mirror17_impactlensing_n8192_20261228"
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C11_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227"
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C17_DIR, C16_DIR, C15_DIR, C14_DIR, C13_DIR, C12_DIR, C11_DIR, C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
import c10_common_20261227 as c10c  # noqa: E402
import c11_common_20261227 as c11c  # noqa: E402
import c12_common_20261227 as c12c  # noqa: E402
import c13_common_20261227 as c13c  # noqa: E402
import c14_common_20261228 as c14c  # noqa: E402
import c15_common_20261228 as c15c  # noqa: E402
import c16_common_20261228 as c16c  # noqa: E402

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
from c16_common_20261228 import (  # noqa: E402
    CFG_C16_VCSRG46, VCSRG46_PARAMS, with_vcsrg46,
    eval_mirror18_single, eval_mirror18_ensemble, eval_dipole_beam_steering,
)

LIB16_ORIG = c16c.LIB16

_C16_FUNCS = list(c16c._C15_FUNCS) + [
    "grow_c16_trajectory_ckpt",
    "eval_mirror18_ollivier_ricci_c16",
    "eval_dipole_beam_steering_c16",
]


def load_c17_lib(so_name: str = "libc17_phase17_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C17_DIR, so_name))
    for nm in _C16_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB16_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5", "c10_bessel_j1"):
        getattr(lib, nm).restype = getattr(LIB16_ORIG, nm).restype
    lib.eval_mirror19_geodev_spectral_c17.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB17 = load_c17_lib()
c16c.LIB16 = LIB17
c15c.LIB15 = LIB17
c14c.LIB14 = LIB17
c13c.LIB13 = LIB17
c12c.LIB12 = LIB17
c11c.LIB11 = LIB17
c10c.LIB10 = LIB17
c9c.LIB9 = LIB17

# Locked canonical Phase-17 parameter set (VCSRG47-ASYM, mode = 47, lam_flr = 0.45):
# zero new parameters beyond Paper 17's VCSRG46-FLR; tightest Obstruction #16 stress pinning (+0.057).
VCSRG47_PARAMS = {
    "mode": 47,
    "a_hi": 1.35,
    "a_lo": 0.50,
    "w_lo": 0.25,
    "d0_rel": 0.05,
    "c_rel": 0.17,
    "w_gs": 0.65,
    "beta_lo": 0.60,
    "gs_v0": 64.0,
    "gs_gmode": 0,
    "lam_flr": 0.45,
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


def with_vcsrg47(
    cfg: dict,
    a_hi: float = VCSRG47_PARAMS["a_hi"],
    a_lo: float = VCSRG47_PARAMS["a_lo"],
    w_lo: float = VCSRG47_PARAMS["w_lo"],
    d0_rel: float = VCSRG47_PARAMS["d0_rel"],
    c_rel: float = VCSRG47_PARAMS["c_rel"],
    w_gs: float = VCSRG47_PARAMS["w_gs"],
    beta_lo: float = VCSRG47_PARAMS["beta_lo"],
    gs_v0: float = VCSRG47_PARAMS["gs_v0"],
    gs_gmode: int = VCSRG47_PARAMS["gs_gmode"],
    lam_flr: float = VCSRG47_PARAMS["lam_flr"],
) -> dict:
    out = dict(cfg)
    out.update(
        mode=47,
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


CFG_C17_VCSRG47 = with_vcsrg47(
    with_mshyb_gate(
        CFG_CSRG41,
        gate_mode=5, d0=3.5, w=0.3, alpha=0.05,
        scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=0, scov_hi_cap=0,
        mshyb_v0=128.0, mshyb_vw=128.0,
    )
)


def grow_c17_mat(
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
    """C-17 growth supporting VCSRG47-ASYM (mode=47), VCSRG46-FLR (46), all legacy modes, and 1/2/3-field matter."""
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
    if mode_i in (46, 47) or m_mode == 4:
        LIB17.grow_c16_trajectory_ckpt(
            N_max, 32, s_arr, *_cfg_args(cfg),
            ctypes.c_uint64(seed), out, tr, bs,
            sn, ckpt_in.encode() if ckpt_in else None, ckpt_out.encode() if ckpt_out else None,
            int(cfg.get("gate_mode", 0)), float(cfg.get("gate_d0", 3.5)),
            float(cfg.get("gate_w", 0.3)), float(cfg.get("gate_alpha", 0.05)),
            float(cfg.get("scov_lo_frac", 0.25)), float(cfg.get("scov_hi_frac", 1.0)),
            int(cfg.get("scov_lo_cap", 0)), int(cfg.get("scov_hi_cap", 0)),
            float(cfg.get("mshyb_v0", 128.0)), float(cfg.get("mshyb_vw", 128.0)),
            gt, dl,
            m_mode, m_kappa, m_mass, j_arr, ph,
            m_kappa2, m_mass2, j2_arr, ph2,
            m_kappa3, m_mass3, j3_arr, ph3,
            float(cfg.get("vcsrg_a_hi", VCSRG47_PARAMS["a_hi"])),
            float(cfg.get("vcsrg_a_lo", VCSRG47_PARAMS["a_lo"])),
            float(cfg.get("vcsrg_w_lo", VCSRG47_PARAMS["w_lo"])),
            float(cfg.get("vcsrg_d0_rel", VCSRG47_PARAMS["d0_rel"])),
            float(cfg.get("vcsrg_c_rel", VCSRG47_PARAMS["c_rel"])),
            float(cfg.get("vcsrg_w_gs", VCSRG47_PARAMS["w_gs"])),
            float(cfg.get("vcsrg_beta_lo", VCSRG47_PARAMS["beta_lo"])),
            float(cfg.get("vcsrg_gs_v0", VCSRG47_PARAMS["gs_v0"])),
            int(cfg.get("vcsrg_gs_gmode", VCSRG47_PARAMS["gs_gmode"])),
            float(cfg.get("vcsrg_lam_flr", VCSRG47_PARAMS["lam_flr"])),
        )
    else:
        return c16c.grow_c16_mat(
            N_max, cfg, seed, seed_mat_32=seed_mat_32, stop_n=stop_n,
            ckpt_in=ckpt_in, ckpt_out=ckpt_out,
            matter_src_J=matter_src_J, matter_src_J2=matter_src_J2, matter_src_J3=matter_src_J3,
            return_phi2=return_phi2, return_phi3=return_phi3,
        )

    mat_out = bytes(out) if out is not None else b""
    if return_phi3:
        return mat_out, list(tr), list(bs), list(gt), list(dl), list(ph), list(ph2), list(ph3)
    if return_phi2:
        return mat_out, list(tr), list(bs), list(gt), list(dl), list(ph), list(ph2)
    return mat_out, list(tr), list(bs), list(gt), list(dl), list(ph)


# ------------------------------------------------------------------ Mirror #19 Wrapper
def eval_mirror19_single(
    N: int, mat: bytes, max_diams: int = 384, check_dense_spec: bool | None = None
) -> dict:
    if check_dense_spec is None:
        check_dense_spec = (N <= 1024)
    a = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 28)()
    LIB17.eval_mirror19_geodev_spectral_c17(N, a, int(max_diams), 1 if check_dense_spec else 0, o)
    return {
        "N": N,
        "N_ni": int(round(o[0])),
        "M_links": int(round(o[1])),
        "R_m1": round(float(o[2]), 6),
        "M1": round(float(o[3]), 6),
        "M2": round(float(o[4]), 6),
        "M3": round(float(o[5]), 6),
        "M4": round(float(o[6]), 6),
        "Tr_A4": round(float(o[7]), 6),
        "S4_diag": round(float(o[8]), 6),
        "S4_wedge": round(float(o[9]), 6),
        "S4_cyc4": round(float(o[10]), 6),
        "S4_cyc4_frac": round(float(o[11]), 5),
        "S_SA2": round(float(o[12]), 6),
        "S_SA4_kurt": round(float(o[13]), 5),
        "tri_cube_zero_err": float(o[14]),
        "m3_identity_err": float(o[15]),
        "spec_dense_max_err": float(o[16]),
        "n_diams_eval": int(round(o[17])),
        "W_mid_mean": round(float(o[18]), 5),
        "W_mid_sd": round(float(o[19]), 5),
        "f_geo_mean": round(float(o[20]), 5),
        "A_TR_abs_mean": round(float(o[21]), 5),
        "A_TR_signed_mean": round(float(o[22]), 5),
        "d_GD_mean": round(float(o[23]), 4),
        "tau_mean_diams": round(float(o[24]), 4),
        "layer_sum_max_err": float(o[25]),
        "f_geo_bound_max_viol": float(o[26]),
        "sa2_bound_viol": float(o[27]),
    }


def eval_mirror19_ensemble(
    N: int, mats: list[bytes], max_diams: int = 384, check_dense_spec: bool | None = None
) -> dict:
    rows = [eval_mirror19_single(N, m, max_diams=max_diams, check_dense_spec=check_dense_spec) for m in mats]
    k = len(rows)
    def mu(key):
        return sum(r[key] for r in rows) / k
    def sd(key):
        m = mu(key)
        return math.sqrt(max(0.0, sum((r[key] - m) ** 2 for r in rows) / k))
    return {
        "N": N,
        "reps": k,
        "M_links_mean": round(mu("M_links"), 2),
        "R_m1_mean": round(mu("R_m1"), 5),
        "S_SA2_mean": round(mu("S_SA2"), 6),
        "S4_cyc4_frac_mean": round(mu("S4_cyc4_frac"), 5),
        "S_SA4_kurt_mean": round(mu("S_SA4_kurt"), 5),
        "Tr_A4_mean": round(mu("Tr_A4"), 5),
        "n_diams_eval_mean": round(mu("n_diams_eval"), 1),
        "W_mid_mean": round(mu("W_mid_mean"), 5),
        "W_mid_sd_ens": round(sd("W_mid_mean"), 5),
        "f_geo_mean": round(mu("f_geo_mean"), 5),
        "A_TR_abs_mean": round(mu("A_TR_abs_mean"), 5),
        "A_TR_signed_mean": round(mu("A_TR_signed_mean"), 5),
        "d_GD_mean": round(mu("d_GD_mean"), 4),
        "tau_mean_diams": round(mu("tau_mean_diams"), 4),
        "max_tri_cube_zero_err": max(r["tri_cube_zero_err"] for r in rows),
        "max_m3_identity_err": max(r["m3_identity_err"] for r in rows),
        "max_spec_dense_err": max(r["spec_dense_max_err"] for r in rows),
        "max_layer_sum_err": max(r["layer_sum_max_err"] for r in rows),
        "max_f_geo_bound_viol": max(r["f_geo_bound_max_viol"] for r in rows),
        "max_sa2_bound_viol": max(r["sa2_bound_viol"] for r in rows),
    }


def run_c17_n512_12gate_model(
    name: str, cfg: dict | None, reps: int = 8, seed_base: int = 1332000, uv_seeds: list[bytes] | None = None
):
    """Exact zero-relaxation 12-Gate Dodeca audit at N=512 (reusing C-16 harness over LIB17)."""
    return c16c.run_c16_n512_12gate_model(name, cfg, reps=reps, seed_base=seed_base, uv_seeds=uv_seeds)
