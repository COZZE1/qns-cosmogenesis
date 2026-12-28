#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 14 (C-13 V1: Phase 13).

New in C-13 (strictly 0-bit backward compatible with C-12/C-11/C-10/C-9 when new flags are off):
  * Pure-Order Uncapped UV-AND / IR-OR Multi-Scale Hybrid Gate (gate_mode = 5, MSHYB_G35)
    fusing intrinsic global d_MM(rho_n) and uncapped scale-covariant local sub-diamond
    d_loc(vbar_n) via intrinsic past-volume ramp r_IR(vbar_n) = clamp((vbar_n - v0)/vw, 0, 1):
      g_MSHYB = (1 - r_IR) * (g_glob * g_loc) + r_IR * max(g_glob, g_loc)
    (zero upper volume cap, zero external clock n, zero hardcoded dimension 4).
  * Two-Field Coupled Retarded Johnston Scalar Matter (matter_mode = 3): exact O(|L_P|)
    simultaneous retarded propagation of two scalar fields phi_1(m_1, J_1) and phi_2(m_2, J_2)
    with exact 0.0 acausal leakage and exact 0-bit reduction to matter_mode=1 when J_2 == 0.
  * Mirror #15 (eval_mirror15_peierls_sky_c13): Exact mass-invariant Peierls commutator
    identities (Johnston & BD4), exact spacelike microcausality, massive timelike wake
    fraction W_wake(m), and pure-order celestial-sphere optical Sachs Weyl shear (Sky_S3, Sky_PR).
  * Traceless 4-Source Beyond-Halo Quadrupole Tidal Evaluator (eval_quadrupole_tidal_c13):
    strictly beyond all 4 immediate link halos (B>=2) orthogonal-axis partition X_B2 vs Y_B2.
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys

C13_DIR = os.path.dirname(os.path.abspath(__file__))
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C11_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227"
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C13_DIR, C12_DIR, C11_DIR, C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
import c10_common_20261227 as c10c  # noqa: E402
import c11_common_20261227 as c11c  # noqa: E402
import c12_common_20261227 as c12c  # noqa: E402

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
from c7_common_20261226 import classify_mirror9  # noqa: E402

LIB12_ORIG = c12c.LIB12

_C12_FUNCS = list(c12c._C11_FUNCS) + [
    "grow_c12_trajectory_ckpt",
    "eval_cauchy_flux_mirror14_c12",
    "eval_matter_tidal_c12",
]


def load_c13_lib(so_name: str = "libc13_phase13_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C13_DIR, so_name))
    for nm in _C12_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB12_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5", "c10_bessel_j1"):
        getattr(lib, nm).restype = getattr(LIB12_ORIG, nm).restype

    lib.grow_c13_trajectory_ckpt.argtypes = (
        list(c11c.LIB11_ORIG.grow_c9_trajectory_ckpt.argtypes if hasattr(c11c, "LIB11_ORIG") else LIB12_ORIG.grow_c9_trajectory_ckpt.argtypes)
        + [
            ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
            ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_int,
            ctypes.c_double, ctypes.c_double,  # mshyb_v0, mshyb_vw
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
            ctypes.c_int, ctypes.c_double, ctypes.c_double,
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
            ctypes.c_double, ctypes.c_double,  # matter_kappa2, matter_m2
            ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),  # src_J2, out_phi2
        ]
    )
    lib.eval_mirror15_peierls_sky_c13.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_quadrupole_tidal_c13.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB13 = load_c13_lib()
c12c.LIB12 = LIB13
c11c.LIB11 = LIB13
c10c.LIB10 = LIB13
c9c.LIB9 = LIB13


def with_mshyb_gate(
    cfg: dict,
    gate_mode: int = 5,
    d0: float = 3.5,
    w: float = 0.3,
    alpha: float = 0.05,
    scov_lo_frac: float = 0.25,
    scov_hi_frac: float = 1.00,
    scov_lo_cap: int = 0,
    scov_hi_cap: int = 0,
    mshyb_v0: float = 128.0,
    mshyb_vw: float = 128.0,
) -> dict:
    out = dict(cfg)
    out.update(
        gate_mode=gate_mode, gate_d0=d0, gate_w=w, gate_alpha=alpha,
        scov_lo_frac=scov_lo_frac, scov_hi_frac=scov_hi_frac,
        scov_lo_cap=scov_lo_cap, scov_hi_cap=scov_hi_cap,
        mshyb_v0=mshyb_v0, mshyb_vw=mshyb_vw,
    )
    return out


# ------------------------------------------------------------------ C-13 Growth Wrapper
def grow_c13_mat(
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
    """C-13 growth supporting gate_mode=0..5 (MSHYB_G35 uncapped) & two-field matter (matter_mode=3)."""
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
        assert len(matter_src_J) == N_max, f"matter_src_J length {len(matter_src_J)} != {N_max}"
        j_arr = (ctypes.c_double * N_max)(*matter_src_J)
    else:
        j_arr = None
    if matter_src_J2 is not None:
        assert len(matter_src_J2) == N_max, f"matter_src_J2 length {len(matter_src_J2)} != {N_max}"
        j2_arr = (ctypes.c_double * N_max)(*matter_src_J2)
    else:
        j2_arr = None

    LIB13.grow_c13_trajectory_ckpt(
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


# ------------------------------------------------------------------ Mirror #15: Peierls + Celestial-Sphere Sachs Shear
def eval_mirror15_single(
    N: int,
    mat: bytes,
    m1: float = 0.5,
    m2: float = 1.5,
    eps_in: float = 0.0,
    eps_floor: float = 0.004,
) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o24 = (ctypes.c_double * 24)()
    LIB13.eval_mirror15_peierls_sky_c13(
        N, arr, float(m1), float(m2), float(eps_in), float(eps_floor), o24
    )
    res = {
        "eps_used": float(o24[0]),
        "kbar": float(o24[1]),
        "j_peierls_err_m1": float(o24[2]),
        "j_peierls_err_m2": float(o24[3]),
        "j_peierls_err_max": float(max(o24[2], o24[3])),
        "j_micro_leak": float(o24[4]),
        "j_skew_err": float(o24[5]),
        "j_wake_m0": float(o24[6]),
        "j_wake_m1": float(o24[7]),
        "j_wake_m2": float(o24[8]),
        "j_norm_ratio_m1": float(o24[9]),
        "j_norm_ratio_m2": float(o24[10]),
        "bd_peierls_err": float(o24[11]),
        "bd_micro_leak": float(o24[12]),
        "sky_S3": float(o24[13]),
        "sky_S2": float(o24[14]),
        "sky_PR": float(o24[15]),
        "n_skies": int(round(o24[16])),
        "diam_S3": float(o24[17]),
        "n_diams": int(round(o24[18])),
        "exact_dense_matrix_audit": bool(o24[19] > 0.5),
    }
    assert res["j_micro_leak"] == 0.0, f"Mirror #15 Johnston microcausality breach: {res}"
    assert res["bd_micro_leak"] == 0.0, f"Mirror #15 BD4 microcausality breach: {res}"
    assert res["j_peierls_err_max"] < 1e-10, f"Mirror #15 Johnston Peierls err breach: {res}"
    assert res["bd_peierls_err"] < 1e-8, f"Mirror #15 BD4 Peierls err breach: {res}"
    return res


def eval_mirror15_ensemble(
    N: int, mats: list[bytes], m1: float = 0.5, m2: float = 1.5,
    eps_in: float = 0.0, eps_floor: float = 0.004,
) -> dict:
    rows = [eval_mirror15_single(N, m, m1=m1, m2=m2, eps_in=eps_in, eps_floor=eps_floor) for m in mats]
    nr = len(rows)
    mean_k = lambda k: sum(r[k] for r in rows) / nr  # noqa: E731
    max_k = lambda k: max(r[k] for r in rows)  # noqa: E731
    sd_k = lambda k: math.sqrt(max(0.0, sum((r[k] - mean_k(k)) ** 2 for r in rows) / max(1, nr - 1))) if nr > 1 else 0.0  # noqa: E731
    return {
        "N": N, "reps": nr,
        "eps_mean": round(mean_k("eps_used"), 5),
        "kbar_mean": round(mean_k("kbar"), 3),
        "max_j_peierls_err": float(max_k("j_peierls_err_max")),
        "max_j_micro_leak": float(max_k("j_micro_leak")),
        "max_j_skew_err": float(max_k("j_skew_err")),
        "max_bd_peierls_err": float(max_k("bd_peierls_err")),
        "max_bd_micro_leak": float(max_k("bd_micro_leak")),
        "j_wake_m1_mean": round(mean_k("j_wake_m1"), 5),
        "j_wake_m2_mean": round(mean_k("j_wake_m2"), 5),
        "j_norm_ratio_m1_mean": round(mean_k("j_norm_ratio_m1"), 5),
        "j_norm_ratio_m2_mean": round(mean_k("j_norm_ratio_m2"), 5),
        "sky_S3_mean": round(mean_k("sky_S3"), 4),
        "sky_S3_sd": round(sd_k("sky_S3"), 4),
        "sky_PR_mean": round(mean_k("sky_PR"), 4),
        "sky_PR_sd": round(sd_k("sky_PR"), 4),
        "n_skies_mean": round(mean_k("n_skies"), 2),
        "diam_S3_mean": round(mean_k("diam_S3"), 4),
        "n_diams_mean": round(mean_k("n_diams"), 2),
    }


# ------------------------------------------------------------------ 4-Source Quadrupole Helper
def find_spacelike_quad(seed_N: int, seed_mat: bytes) -> tuple[int, int, int, int]:
    """Deterministically find a well-balanced 4-element spacelike antichain in [4..seed_N-3]."""
    mv = memoryview(seed_mat)
    cands = list(range(max(4, seed_N // 6), max(8, seed_N - 2)))
    best = None
    best_score = -10**9
    # Deterministic exhaustive search over 4-combinations in seed_N=32 (~10k combos, <5ms)
    nc = len(cands)
    for i in range(nc):
        a = cands[i]
        for j in range(i + 1, nc):
            b = cands[j]
            if mv[a * seed_N + b] or mv[b * seed_N + a]:
                continue
            for k in range(j + 1, nc):
                c = cands[k]
                if mv[a * seed_N + c] or mv[c * seed_N + a] or mv[b * seed_N + c] or mv[c * seed_N + b]:
                    continue
                for l_idx in range(k + 1, nc):
                    d = cands[l_idx]
                    if (mv[a * seed_N + d] or mv[d * seed_N + a] or
                        mv[b * seed_N + d] or mv[d * seed_N + b] or
                        mv[c * seed_N + d] or mv[d * seed_N + c]):
                        continue
                    # Prefer early-mid balanced 4-antichain near index ~14 so all 4 have large future cones
                    mean_idx = 0.25 * (a + b + c + d)
                    spread = d - a
                    score = -abs(mean_idx - 0.42 * seed_N) * 10.0 - spread * 0.5
                    if score > best_score:
                        best_score = score
                        best = (a, b, c, d)
    assert best is not None, "No 4-element spacelike antichain found in seed!"
    return best


def eval_quadrupole_tidal(
    N: int, mat: bytes, phi: list[float], R_bd: list[float],
    s1: int, s2: int, s3: int, s4: int,
) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    p_arr = (ctypes.c_double * N)(*phi)
    r_arr = (ctypes.c_double * N)(*R_bd)
    o28 = (ctypes.c_double * 28)()
    LIB13.eval_quadrupole_tidal_c13(N, arr, p_arr, r_arr, int(s1), int(s2), int(s3), int(s4), o28)
    nX = int(round(o28[0]))
    nY = int(round(o28[1]))
    nD = int(round(o28[2]))
    nAll = int(round(o28[3]))
    nHalo = int(round(o28[4]))
    nSingle = int(round(o28[5]))
    nOut = int(round(o28[6]))
    assert nX + nY + nD + nAll + nHalo + nSingle + nOut == N - 4, "4-source partition sum mismatch!"
    return {
        "nX_B2": nX, "nY_B2": nY, "nD_B2": nD, "nAll_B2": nAll,
        "nHalo": nHalo, "nSingle_B2": nSingle, "nOut": nOut,
        "Q_vol_pm": float(o28[7]),
        "R_X": float(o28[8]), "R_Y": float(o28[9]), "dR_pm": float(o28[10]),
        "R_D": float(o28[11]), "R_out": float(o28[12]),
        "phi2_X": float(o28[13]), "phi2_Y": float(o28[14]), "dphi2_pm": float(o28[15]),
        "phi2_D": float(o28[16]), "phi2_out": float(o28[17]),
        "Q2_X": float(o28[18]), "Q2_Y": float(o28[19]), "dQ2_pm": float(o28[20]),
        "Q2_out": float(o28[21]),
        "nX_inc_B2": int(round(o28[22])), "nY_inc_B2": int(round(o28[23])),
    }


def run_c13_n512_12gate_model(
    name: str,
    cfg: dict | None,
    reps: int,
    seed_base: int,
    uv_seeds: list[bytes] | None = None,
    eval_ir_slice: bool = False,
    eval_ir_subdiam: bool = False,
) -> tuple[dict, float]:
    """Zero-relaxation 12-Gate Dodeca audit at N=512 routed through C-13 growth engine."""
    orig_grow = c11c.grow_c11_mat
    c11c.grow_c11_mat = grow_c13_mat
    try:
        return c11c.run_c11_n512_12gate_model(
            name, cfg, reps, seed_base,
            uv_seeds=uv_seeds, eval_ir_slice=eval_ir_slice, eval_ir_subdiam=eval_ir_subdiam,
        )
    finally:
        c11c.grow_c11_mat = orig_grow
