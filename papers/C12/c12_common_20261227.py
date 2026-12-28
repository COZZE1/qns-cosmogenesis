#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 13 (C-12 V1: Phase 12).

New in C-12 (strictly 0-bit backward compatible with C-11/C-10/C-9 when new flags are off):
  * Pure-Order Scale-Covariant Local Sub-Diamond Dimension Gate (gate_mode = 4, SCOV_LOC_G35)
    anchoring [M_lo, M_hi] to intrinsic mean causal past volume vbar = |R| / (n - n_min)
    (zero external clock n, zero hardcoded dimension 4, zero threshold retuning).
  * Mirror #14: Exact Discrete Causal-Set Green-Stokes / Cauchy-Cut Symplectic Flux
    Conservation Law Phi_B(P_k; phi, psi) = const across all source-free Cauchy cuts
    plus exact global symmetric BD4 Klein-Gordon Noether current conservation.
  * Two-Source 4-Region Causal Partition (R1, R2, R12, Rout), Beyond-Halo Multi-Hop
    Retarded Stratification (L1 vs B>=2 vs Rout), and Coordinate-Free Incoming-Null Shear Q2.
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import time

C12_DIR = os.path.dirname(os.path.abspath(__file__))
C11_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227"
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C12_DIR, C11_DIR, C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
import c10_common_20261227 as c10c  # noqa: E402
import c11_common_20261227 as c11c  # noqa: E402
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
from c7_common_20261226 import classify_mirror9  # noqa: E402

LIB11_ORIG = c11c.LIB11

_C11_FUNCS = [
    "evaluate_poset_c5", "xray_poset_c5", "eval_r2_decomp_c5", "catalog_diamonds_c5",
    "eval_sorkin_area_law_c5", "eval_geodesic_vol_tau_c5", "eval_pj_weyl_c5",
    "gen_ds4_c7", "gen_flrw_c8", "gen_ads4_c8", "gen_ppw4_pol_c8", "gen_weak_schw_c8",
    "eval_mirror9_c7", "eval_mirror9_c10", "eval_mirror10_c8", "eval_mirror11_c9",
    "eval_rindler_horizon_c9", "eval_mirror12_c10", "c10_bessel_j1",
    "grow_c9_trajectory", "grow_c9_trajectory_ckpt", "grow_c10_trajectory_ckpt",
    "grow_c11_trajectory_ckpt", "extract_interior_subdiamonds_c11",
    "solve_johnston_field_c11", "eval_carre_du_champ_c11",
]


def load_c12_lib(so_name: str = "libc12_phase12_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C12_DIR, so_name))
    for nm in _C11_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB11_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5", "c10_bessel_j1"):
        getattr(lib, nm).restype = getattr(LIB11_ORIG, nm).restype

    lib.grow_c12_trajectory_ckpt.argtypes = (
        list(LIB11_ORIG.grow_c9_trajectory_ckpt.argtypes)
        + [
            ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int,
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
            ctypes.c_int, ctypes.c_double, ctypes.c_double,
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ]
    )
    lib.eval_cauchy_flux_mirror14_c12.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_matter_tidal_c12.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB12 = load_c12_lib()
c11c.LIB11 = LIB12
c10c.LIB10 = LIB12
c9c.LIB9 = LIB12

# Canonical Paper-10/11/12 doubly-unscaffolded controller families (EXACT verbatim _B / _BH28 params)
_B = {
    "K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8,
    "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0,
}
_BH28 = {
    "K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8,
    "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0,
}
CFG_CSRG41 = {
    **_BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0,
    "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74,
}
CFG_DYAD42 = {
    **_B, "mode": 42, "p0": 0.33, "vol_pow": 2.0, "k_r": 3.2, "extra_rg": 0.80,
}
CFG_LF37 = {
    **_BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81,
}


def with_gate(
    cfg: dict,
    gate_mode: int,
    d0: float = 3.5,
    w: float = 0.3,
    alpha: float = 0.05,
    scov_lo_frac: float = 0.25,
    scov_hi_frac: float = 1.00,
    scov_lo_cap: int = 128,
    scov_hi_cap: int = 384,
) -> dict:
    out = dict(cfg)
    out.update(
        gate_mode=gate_mode, gate_d0=d0, gate_w=w, gate_alpha=alpha,
        scov_lo_frac=scov_lo_frac, scov_hi_frac=scov_hi_frac,
        scov_lo_cap=scov_lo_cap, scov_hi_cap=scov_hi_cap,
    )
    return out


# ------------------------------------------------------------------ C-12 Growth Wrapper
def grow_c12_mat(
    N_max: int,
    cfg: dict,
    seed: int,
    seed_mat_32: bytes | None = None,
    stop_n: int | None = None,
    ckpt_in: str = "",
    ckpt_out: str = "",
    matter_src_J: list[float] | None = None,
):
    """C-12 growth supporting gate_mode=0..4 (SCOV_LOC_G35) & multi-source retarded matter coupling."""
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

    m_mode = int(cfg.get("matter_mode", 0))
    m_kappa = float(cfg.get("matter_kappa", 0.0))
    m_mass = float(cfg.get("matter_m", M12_MASS))
    if matter_src_J is not None:
        assert len(matter_src_J) == N_max, f"matter_src_J length {len(matter_src_J)} != {N_max}"
        j_arr = (ctypes.c_double * N_max)(*matter_src_J)
    else:
        j_arr = None

    LIB12.grow_c12_trajectory_ckpt(
        N_max, 32, s_arr, *_cfg_args(cfg), seed, out, tr, bs,
        sn, ckpt_in.encode("utf-8"), ckpt_out.encode("utf-8"),
        int(cfg.get("gate_mode", 0)),
        float(cfg.get("gate_d0", 3.5)),
        float(cfg.get("gate_w", 0.3)),
        float(cfg.get("gate_alpha", 0.05)),
        float(cfg.get("scov_lo_frac", 0.25)),
        float(cfg.get("scov_hi_frac", 1.00)),
        int(cfg.get("scov_lo_cap", 128)),
        int(cfg.get("scov_hi_cap", 384)),
        gt, dl,
        m_mode, m_kappa, m_mass, j_arr, ph,
    )
    mat = bytes(out) if out is not None else None
    return (
        mat,
        [float(tr[i]) for i in range(N_max)],
        [float(bs[i]) for i in range(4)],
        [float(gt[i]) for i in range(N_max)],
        [float(dl[i]) for i in range(N_max)],
        [float(ph[i]) for i in range(N_max)],
    )


# ------------------------------------------------------------------ Mirror #14: Cauchy-Cut Symplectic Flux
def eval_mirror14_single(
    N: int,
    mat: bytes,
    eps_in: float = 0.0,
    eps_floor: float = 0.004,
    src_frac_hi: float = 0.12,
    det_frac_lo: float = 0.88,
    n_cuts: int = 16,
) -> dict:
    """Evaluate Mirror #14 exact Green-Stokes / Cauchy-cut symplectic flux conservation."""
    s_max = max(3, int(round(src_frac_hi * N)) - 1)
    d_min = min(N - 4, int(round(det_frac_lo * N)))
    if d_min <= s_max + 2:
        s_max = max(2, N // 8)
        d_min = min(N - 3, (7 * N) // 8)

    # Place unit-normalized dipole-free positive source packet in [0..s_max] and detector packet in [d_min..N-1]
    src_J = [0.0] * N
    det_D = [0.0] * N
    n_s = max(1, min(8, s_max + 1))
    n_d = max(1, min(8, N - d_min))
    for i in range(n_s):
        idx = int(round(i * s_max / max(1, n_s - 1))) if n_s > 1 else s_max // 2
        src_J[idx] = 1.0 / n_s
    for i in range(n_d):
        idx = d_min + (int(round(i * (N - 1 - d_min) / max(1, n_d - 1))) if n_d > 1 else 0)
        det_D[idx] = 1.0 / n_d

    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    j_arr = (ctypes.c_double * N)(*src_J)
    d_arr = (ctypes.c_double * N)(*det_D)
    ck = (ctypes.c_double * n_cuts)()
    cf = (ctypes.c_double * n_cuts)()
    cl = (ctypes.c_double * n_cuts)()
    o20 = (ctypes.c_double * 20)()

    LIB12.eval_cauchy_flux_mirror14_c12(
        N, arr, float(eps_in), float(eps_floor),
        j_arr, d_arr, int(s_max), int(d_min), int(n_cuts),
        None, None, ck, cf, cl, o20,
    )
    nu = int(round(o20[19]))
    res = {
        "eps_used": float(o20[0]),
        "kbar": float(o20[1]),
        "phi_src": float(o20[2]),
        "phi_det": float(o20[3]),
        "reciprocity_err": float(o20[4]),
        "max_Bphi_err": float(o20[5]),
        "max_BTpsi_err": float(o20[6]),
        "acausal_ret_leak": float(o20[7]),
        "acausal_adv_leak": float(o20[8]),
        "max_green_stokes_err": float(o20[9]),
        "max_cauchy_drift": float(o20[10]),
        "global_noether_err": float(o20[11]),
        "max_noether_id_err": float(o20[12]),
        "mid_flux": float(o20[13]),
        "mid_abs_flux": float(o20[14]),
        "mid_abs_ratio": float(o20[15]),
        "mid_link_flux": float(o20[16]),
        "mid_link_share": float(o20[17]),
        "mean_abs_ratio": float(o20[18]),
        "n_cuts_used": nu,
        "s_max": s_max,
        "d_min": d_min,
    }
    assert res["acausal_ret_leak"] == 0.0 and res["acausal_adv_leak"] == 0.0, f"Acausal leak in Mirror #14: {res}"
    assert res["max_green_stokes_err"] < 1e-8, f"Green-Stokes err breach: {res['max_green_stokes_err']}"
    assert res["max_cauchy_drift"] < 1e-8, f"Cauchy drift breach: {res['max_cauchy_drift']}"
    return res


def eval_mirror14_ensemble(
    N: int, mats: list[bytes], eps_in: float = 0.0, eps_floor: float = 0.004, n_cuts: int = 16
) -> dict:
    rows = [eval_mirror14_single(N, m, eps_in=eps_in, eps_floor=eps_floor, n_cuts=n_cuts) for m in mats]
    nr = len(rows)
    mean_k = lambda k: sum(r[k] for r in rows) / nr  # noqa: E731
    max_k = lambda k: max(r[k] for r in rows)  # noqa: E731
    sd_k = lambda k: math.sqrt(max(0.0, sum((r[k] - mean_k(k)) ** 2 for r in rows) / max(1, nr - 1))) if nr > 1 else 0.0  # noqa: E731
    return {
        "N": N, "reps": nr,
        "eps_mean": round(mean_k("eps_used"), 5),
        "kbar_mean": round(mean_k("kbar"), 3),
        "phi_src_mean": round(mean_k("phi_src"), 6),
        "abs_phi_src_mean": round(sum(abs(r["phi_src"]) for r in rows) / nr, 6),
        "mid_abs_ratio_mean": round(mean_k("mid_abs_ratio"), 4),
        "mid_abs_ratio_sd": round(sd_k("mid_abs_ratio"), 4),
        "mean_abs_ratio_mean": round(mean_k("mean_abs_ratio"), 4),
        "mid_link_share_mean": round(mean_k("mid_link_share"), 5),
        "mid_link_share_sd": round(sd_k("mid_link_share"), 5),
        "max_reciprocity_err": float(max_k("reciprocity_err")),
        "max_Bphi_err": float(max_k("max_Bphi_err")),
        "max_BTpsi_err": float(max_k("max_BTpsi_err")),
        "max_acausal_ret_leak": float(max_k("acausal_ret_leak")),
        "max_acausal_adv_leak": float(max_k("acausal_adv_leak")),
        "max_green_stokes_err": float(max_k("max_green_stokes_err")),
        "max_cauchy_drift": float(max_k("max_cauchy_drift")),
        "max_global_noether_err": float(max_k("global_noether_err")),
        "max_noether_id_err": float(max_k("max_noether_id_err")),
    }


# ------------------------------------------------------------------ Two-Source & Tidal Shear Helper
def find_spacelike_source_pair(seed_N: int, seed_mat: bytes) -> tuple[int, int]:
    """Deterministically select two spacelike-separated mid-seed elements (x1, x2) in [8..seed_N-4]."""
    mv = memoryview(seed_mat)
    cands = list(range(max(4, seed_N // 4), max(8, seed_N - 2)))
    best = None
    best_score = -1
    for i_idx in range(len(cands)):
        x1 = cands[i_idx]
        for j_idx in range(i_idx + 1, len(cands)):
            x2 = cands[j_idx]
            if mv[x1 * seed_N + x2] or mv[x2 * seed_N + x1]:
                continue
            # Prefer a balanced mid-seed pair near index ~16 with similar past sizes
            p1 = sum(mv[u * seed_N + x1] for u in range(x1))
            p2 = sum(mv[u * seed_N + x2] for u in range(x2))
            f1 = sum(mv[x1 * seed_N + v] for v in range(x1 + 1, seed_N))
            f2 = sum(mv[x2 * seed_N + v] for v in range(x2 + 1, seed_N))
            score = 1000 - abs(p1 - p2) * 10 - abs(f1 - f2) * 10 - abs((x1 + x2) - seed_N)
            if score > best_score:
                best_score = score
                best = (x1, x2)
    assert best is not None, "No spacelike pair found in seed!"
    return best


def eval_matter_tidal(
    N: int, mat: bytes, phi: list[float], R_bd: list[float], x1: int, x2: int = -1
) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    p_arr = (ctypes.c_double * N)(*phi)
    r_arr = (ctypes.c_double * N)(*R_bd)
    o28 = (ctypes.c_double * 28)()
    LIB12.eval_matter_tidal_c12(N, arr, p_arr, r_arr, int(x1), int(x2), o28)
    tot_post = max(1.0, float(o28[24]))
    assert int(round(o28[25])) == int(round(o28[24])), "4-region partition count mismatch!"
    return {
        "n_r1": int(round(o28[0])), "n_r2": int(round(o28[1])),
        "n_r12": int(round(o28[2])), "n_rout": int(round(o28[3])),
        "frac_r1": float(o28[0]) / tot_post, "frac_r2": float(o28[1]) / tot_post,
        "frac_r12": float(o28[2]) / tot_post, "frac_rout": float(o28[3]) / tot_post,
        "R_r1": float(o28[4]), "R_r2": float(o28[5]),
        "R_r12": float(o28[6]), "R_rout": float(o28[7]),
        "phi2_r1": float(o28[8]), "phi2_r2": float(o28[9]),
        "phi2_r12": float(o28[10]), "phi2_rout": float(o28[11]),
        "Q2_r1": float(o28[12]), "Q2_r2": float(o28[13]),
        "Q2_r12": float(o28[14]), "Q2_rout": float(o28[15]),
        "n_L1": int(round(o28[16])), "n_B2": int(round(o28[17])),
        "R_L1": float(o28[18]), "R_B2": float(o28[19]),
        "phi2_L1": float(o28[20]), "phi2_B2": float(o28[21]),
        "Q2_L1": float(o28[22]), "Q2_B2": float(o28[23]),
        "n_post": int(round(o28[24])),
        "nq_L1": int(round(o28[26])), "nq_B2": int(round(o28[27])),
    }


def run_c12_n512_12gate_model(
    name: str,
    cfg: dict | None,
    reps: int,
    seed_base: int,
    uv_seeds: list[bytes] | None = None,
    eval_ir_slice: bool = False,
    eval_ir_subdiam: bool = False,
) -> tuple[dict, float]:
    """Zero-relaxation 12-Gate Dodeca audit at N=512 routed through C-12 growth engine."""
    orig_grow = c11c.grow_c11_mat
    c11c.grow_c11_mat = grow_c12_mat
    try:
        return c11c.run_c11_n512_12gate_model(
            name, cfg, reps, seed_base,
            uv_seeds=uv_seeds, eval_ir_slice=eval_ir_slice, eval_ir_subdiam=eval_ir_subdiam,
        )
    finally:
        c11c.grow_c11_mat = orig_grow
