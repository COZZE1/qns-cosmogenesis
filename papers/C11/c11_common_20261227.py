#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 12 (C-11 V1: Phase 11).

New in C-11 (strictly 0-bit backward compatible with C-10/C-9 when new flags are off):
  * Local Alexandrov Sub-Diamond Dimension Gate (gate_mode = 2 / 3) with EMA d_loc_ema
    sampled from newborn mesoscale sub-diamonds M in [12, 64] (zero pancake sag, zero UV drag).
  * Coordinate-free Late-Epoch Interior Open Alexandrov Sub-Diamond Extractor I(x, y)
    for covariant Mirrors #10/#11 QFT audits on arbitrary large N (1024..8192).
  * Mirror #13: Exact Curvature-Corrected Discrete Carre du Champ Gamma_B^cov(phi, phi)
    and Discrete Scalar Stress-Energy Trace T_hat = -Gamma_B^cov - 2 m^2 phi^2.
  * Exact O(|L_P|) Retarded Johnston Scalar Matter-Action Backreaction in Sequential Growth
    with exact 0.0 acausal field leakage outside J+(supp J) and exact bit-identity at J = 0.
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import time

C11_DIR = os.path.dirname(os.path.abspath(__file__))
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C11_DIR, C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
import c10_common_20261227 as c10c  # noqa: E402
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
from c7_common_20261226 import classify_mirror9  # noqa: E402

LIB10_ORIG = c10c.LIB10

_C10_FUNCS = [
    "evaluate_poset_c5", "xray_poset_c5", "eval_r2_decomp_c5", "catalog_diamonds_c5",
    "eval_sorkin_area_law_c5", "eval_geodesic_vol_tau_c5", "eval_pj_weyl_c5",
    "gen_ds4_c7", "gen_flrw_c8", "gen_ads4_c8", "gen_ppw4_pol_c8", "gen_weak_schw_c8",
    "eval_mirror9_c7", "eval_mirror9_c10", "eval_mirror10_c8", "eval_mirror11_c9",
    "eval_rindler_horizon_c9", "eval_mirror12_c10", "c10_bessel_j1",
    "grow_c9_trajectory", "grow_c9_trajectory_ckpt", "grow_c10_trajectory_ckpt",
]


def load_c11_lib(so_name: str = "libc11_phase11_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C11_DIR, so_name))
    for nm in _C10_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB10_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5", "c10_bessel_j1"):
        getattr(lib, nm).restype = getattr(LIB10_ORIG, nm).restype

    lib.grow_c11_trajectory_ckpt.argtypes = list(LIB10_ORIG.grow_c9_trajectory_ckpt.argtypes) + [
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    lib.extract_interior_subdiamonds_c11.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    lib.solve_johnston_field_c11.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    lib.eval_carre_du_champ_c11.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB11 = load_c11_lib()
c10c.LIB10 = LIB11
c9c.LIB9 = LIB11


# ------------------------------------------------------------------ C-11 Growth Wrapper
def grow_c11_mat(
    N_max: int,
    cfg: dict,
    seed: int,
    seed_mat_32: bytes | None = None,
    stop_n: int | None = None,
    ckpt_in: str = "",
    ckpt_out: str = "",
    matter_src_J: list[float] | None = None,
):
    """C-11 growth with optional local-diamond gate (mode 2/3) & retarded Johnston matter coupling.

    Returns (mat|None, c_trace, beta4, gate_trace, dloc_trace, phi).
    """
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

    LIB11.grow_c11_trajectory_ckpt(
        N_max, 32, s_arr, *_cfg_args(cfg), seed, out, tr, bs,
        sn, ckpt_in.encode("utf-8"), ckpt_out.encode("utf-8"),
        int(cfg.get("gate_mode", 0)),
        float(cfg.get("gate_d0", 3.0)),
        float(cfg.get("gate_w", 0.5)),
        float(cfg.get("gate_alpha", 0.05)),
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


# ------------------------------------------------------------------ Interior Open Sub-Diamond Extractor
def induce_submat(N: int, mat: bytes, indices: list[int]) -> bytes:
    M = len(indices)
    sub = bytearray(M * M)
    mv = memoryview(mat)
    for a, ia in enumerate(indices):
        row_off = ia * N
        out_off = a * M
        for b in range(a + 1, M):
            if mv[row_off + indices[b]]:
                sub[out_off + b] = 1
    return bytes(sub)


def extract_interior_subdiamonds(
    N: int,
    mat: bytes,
    x_min: int | None = None,
    M_min: int = 200,
    M_max: int = 320,
    M_target: int = 256,
    max_ov: float = 0.25,
    max_diams: int = 8,
    seed: int = 12345,
) -> list[dict]:
    """Extract late-epoch interior open Alexandrov intervals I(x, y) = J+(x) cap J-(y)."""
    if x_min is None:
        x_min = max(32, N // 4)
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    n_found = ctypes.c_int(0)
    xyM = (ctypes.c_int * (3 * max_diams))()
    offsets = (ctypes.c_int * (max_diams + 1))()
    indices = (ctypes.c_int * (max_diams * M_max))()
    LIB11.extract_interior_subdiamonds_c11(
        N, arr, int(x_min), int(M_min), int(M_max), int(M_target),
        float(max_ov), int(max_diams), int(seed),
        ctypes.byref(n_found), xyM, offsets, indices,
    )
    nf = int(n_found.value)
    out = []
    for k in range(nf):
        x = int(xyM[3 * k + 0])
        y = int(xyM[3 * k + 1])
        M = int(xyM[3 * k + 2])
        o0, o1 = int(offsets[k]), int(offsets[k + 1])
        idxs = [int(indices[p]) for p in range(o0, o1)]
        assert len(idxs) == M, f"Index count mismatch {len(idxs)} != {M}"
        assert all(z > x >= x_min and z < y for z in idxs), "Open interval bound violated"
        sub = induce_submat(N, mat, idxs)
        out.append({"x": x, "y": y, "M": M, "indices": idxs, "mat": sub})
    return out


def eval_subdiamond_qft_c11(
    N: int,
    mat: bytes,
    seed_base: int,
    x_min: int | None = None,
    M_min: int = 200,
    M_max: int = 320,
    M_target: int = 256,
    max_ov: float = 0.25,
    max_diams: int = 4,
) -> tuple[dict, float]:
    """Run Physical 4D Mirrors #10 & #11 on extracted interior open Alexandrov sub-diamonds I(x,y)."""
    diams = extract_interior_subdiamonds(
        N, mat, x_min=x_min, M_min=M_min, M_max=M_max, M_target=M_target,
        max_ov=max_ov, max_diams=max_diams, seed=seed_base + 17,
    )
    if not diams:
        return {
            "n_subdiamonds": 0, "x_min_used": max(32, N // 4) if x_min is None else x_min,
            "mirror10": None, "mirror11": None,
            "G10_subdiam": False, "G11_subdiam": False,
        }, 0.0

    m10_list = [eval_mirror10_single_c9(d["M"], d["mat"], 0.0, seed_base + k * 37) for k, d in enumerate(diams)]
    m11_list = [eval_mirror11_single_c9(d["M"], d["mat"], 0.0, seed_base + 500 + k * 43) for k, d in enumerate(diams)]
    nd = len(diams)

    k10 = list(m10_list[0].keys())
    avg10 = {k: round(sum(x[k] for x in m10_list) / nd, 5) for k in k10}
    avg10["kg_residual"] = float(max(x["kg_residual"] for x in m10_list))
    avg10["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in m10_list))
    avg10["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in m10_list))
    cls10 = classify_mirror10(avg10)

    k11 = list(m11_list[0].keys())
    avg11 = {k: round(sum(x[k] for x in m11_list) / nd, 5) for k in k11}
    avg11["kg_residual"] = float(max(x["kg_residual"] for x in m11_list))
    avg11["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in m11_list))
    avg11["max_comm_cross"] = float(max(x["max_comm_cross"] for x in m11_list))
    avg11["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in m11_list))
    valid_mi = [x["min_MI_spacelike"] for x in m11_list if x["min_MI_spacelike"] > -0.5]
    valid_ssa = [x["min_SSA_spacelike"] for x in m11_list if x["min_SSA_spacelike"] > -0.5]
    avg11["n_reps_with_sp_pairs"] = len(valid_mi)
    avg11["n_reps_with_sp_triples"] = len(valid_ssa)
    avg11["min_MI_spacelike"] = round(float(min(valid_mi)), 6) if len(valid_mi) >= max(1, nd // 2) else -1.0
    avg11["min_SSA_spacelike"] = round(float(min(valid_ssa)), 6) if len(valid_ssa) >= max(1, nd // 2) else -1.0
    cls11 = classify_mirror11(avg11)

    max_pur4 = max(avg10["sj4_purity_err"], avg11["sj4_purity_err"])
    xr_dims = [xray_c9(d["M"], d["mat"], seed_base + 900 + k)["d_MM"] for k, d in enumerate(diams)]
    return {
        "n_subdiamonds": nd,
        "x_min_used": max(32, N // 4) if x_min is None else x_min,
        "min_elem_index": min(d["indices"][0] for d in diams),
        "disjoint_from_uv32": all(d["indices"][0] >= 32 for d in diams),
        "subdiamond_sizes": [d["M"] for d in diams],
        "subdiamond_endpoints": [[d["x"], d["y"], d["M"]] for d in diams],
        "mean_M": round(sum(d["M"] for d in diams) / nd, 2),
        "mean_d_MM_subdiam": round(sum(xr_dims) / nd, 4),
        "mirror10": {"rg_matched": avg10, "classification": cls10},
        "mirror11": {"rg_matched": avg11, "classification": cls11},
        "G10_subdiam": bool(cls10["gate10_pass"]),
        "G11_subdiam": bool(cls11["gate11_pass"]),
        "max_sj4_purity": max_pur4,
    }, max_pur4


# ------------------------------------------------------------------ Mirror #13: Carre du Champ & Johnston Field
def solve_johnston_field(N: int, mat: bytes, m_mass: float, src_J: list[float]) -> tuple[list[float], float]:
    assert len(src_J) == N
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    j_arr = (ctypes.c_double * N)(*src_J)
    p_arr = (ctypes.c_double * N)()
    leak = ctypes.c_double(0.0)
    LIB11.solve_johnston_field_c11(N, arr, float(m_mass), j_arr, p_arr, ctypes.byref(leak))
    assert float(leak.value) == 0.0, f"Johnston scalar acausal leakage: {leak.value}"
    return [float(p_arr[i]) for i in range(N)], float(leak.value)


def eval_carre_du_champ(
    N: int,
    mat: bytes,
    phi: list[float],
    m_mass: float = M12_MASS,
    eps_in: float = 0.0,
    eps_floor: float = 0.004,
) -> tuple[dict, list[float], list[float], list[float], list[float]]:
    assert len(phi) == N
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    p_arr = (ctypes.c_double * N)(*phi)
    g_arr = (ctypes.c_double * N)()
    b_arr = (ctypes.c_double * N)()
    r_arr = (ctypes.c_double * N)()
    t_arr = (ctypes.c_double * N)()
    o16 = (ctypes.c_double * 16)()
    LIB11.eval_carre_du_champ_c11(
        N, arr, float(eps_in), float(eps_floor), float(m_mass),
        p_arr, g_arr, b_arr, r_arr, t_arr, o16,
    )
    stats = {
        "max_id_err": float(o16[0]),
        "mean_gamma_bulk": float(o16[1]),
        "sd_gamma_bulk": float(o16[2]),
        "se_gamma_bulk": float(o16[3]),
        "mean_Bphi_bulk": float(o16[4]),
        "mean_Rbd_bulk": float(o16[5]),
        "mean_T_bulk": float(o16[6]),
        "sd_T_bulk": float(o16[7]),
        "mean_phi2_bulk": float(o16[8]),
        "corr_Rbd_T_bulk": float(o16[9]),
        "corr_Rbd_gam_bulk": float(o16[10]),
        "n_bulk": float(o16[11]),
        "eps_used": float(o16[12]),
        "kbar": float(o16[13]),
        "rms_Bphi_bulk": float(o16[14]),
        "mean_abs_gamma_bulk": float(o16[15]),
    }
    assert stats["max_id_err"] < 1e-10, f"Carre du Champ algebraic identity breach: {stats['max_id_err']}"
    return (
        stats,
        [float(g_arr[i]) for i in range(N)],
        [float(b_arr[i]) for i in range(N)],
        [float(r_arr[i]) for i in range(N)],
        [float(t_arr[i]) for i in range(N)],
    )


def gen_mink4_with_coords(N: int, seed: int) -> tuple[bytes, list[tuple[float, float, float, float]]]:
    """Exact 4D Minkowski causal diamond sprinkling returning (mat, physical_coords) at density rho = 1."""
    rng = random.Random(seed)
    pts = []
    while len(pts) < N:
        u = rng.random()
        t = (-1.0 + (2.0 * u) ** 0.25) if u < 0.5 else (1.0 - (2.0 * (1.0 - u)) ** 0.25)
        r = 1.0 - abs(t)
        while True:
            x = (2.0 * rng.random() - 1.0) * r
            y = (2.0 * rng.random() - 1.0) * r
            z = (2.0 * rng.random() - 1.0) * r
            if x * x + y * y + z * z <= r * r:
                pts.append((t, x, y, z))
                break
    pts.sort(key=lambda p: p[0])
    mat = bytearray(N * N)
    for i in range(N):
        ti, xi, yi, zi = pts[i]
        row = i * N
        for j in range(i + 1, N):
            dt = pts[j][0] - ti
            dx = pts[j][1] - xi
            dy = pts[j][2] - yi
            dz = pts[j][3] - zi
            if dt > 0.0 and dt * dt > dx * dx + dy * dy + dz * dz:
                mat[row + j] = 1
    # Coordinate 4-volume of diamond t in [-1, 1] is V_coord = (pi / 24) * 2^4 = 2 pi / 3.
    # Physical scale rho^{1/4} = (N / V_coord)^{1/4} yields unit sprinkling density rho = 1.
    v_coord = 2.0 * math.pi / 3.0
    scale = (float(N) / v_coord) ** 0.25
    pts_phys = [(t * scale, x * scale, y * scale, z * scale) for (t, x, y, z) in pts]
    return bytes(mat), pts_phys


# ------------------------------------------------------------------ 12-Gate Dodeca Harness (C-11)
def run_c11_n512_12gate_model(
    name: str,
    cfg: dict | None,
    reps: int,
    seed_base: int,
    uv_seeds: list[bytes] | None = None,
    eval_ir_slice: bool = False,
    eval_ir_subdiam: bool = False,
) -> tuple[dict, float]:
    """Zero-relaxation 12-Gate Dodeca audit at N=512 routed through C-11 growth engine."""
    t0 = time.time()
    rng_fw = random.Random(seed_base + 4242)
    max_pur = 0.0
    mats_512, mats_256, mats_ir256 = [], [], []
    d64_l, d96_l, ir96_l, d256_l, d512_l = [], [], [], [], []
    h32_l, h96_l, h128_l, h256_l, h512_l = [], [], [], [], []
    hb96_l, hm96_l, r2_96_l, see96_l = [], [], [], []
    r2_512_b_l, r2_512_bd_l, tr_512_l, gate_512_l, gate_mean_l, dloc_512_l = [], [], [], [], [], []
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
            gt = [1.0] * 512
            dl = [4.0] * 512
        else:
            s32 = uv_seeds[r] if uv_seeds is not None else None
            m5, tr, _, gt, dl, _ = grow_c11_mat(512, cfg, seed, s32)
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
        tr_512_l.append(tr[511]); gate_512_l.append(gt[511])
        gate_mean_l.append(sum(gt[32:]) / (512 - 32))
        dloc_512_l.append(dl[511])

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

    avg = lambda xs: sum(xs) / len(xs)  # noqa: E731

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
    m9a = eval_mirror9_c10_ensemble(512, mats_512, seed_base + 7000)
    m10, pur_m10 = eval_mirror10_ensemble_c9(256, mats_256, seed_base + 11000)
    m11, pur_m11 = eval_mirror11_ensemble_c9(256, mats_256, seed_base + 17000)
    m12 = eval_mirror12_ensemble(512, mats_512, seed_base + 19000)
    max_pur4 = max(pur_m10, pur_m11)
    max_pur = max(max_pur, max_pur4)

    ir_slice_res = None
    if eval_ir_slice:
        m10_ir, p10_ir = eval_mirror10_ensemble_c9(256, mats_ir256, seed_base + 23000)
        m11_ir, p11_ir = eval_mirror11_ensemble_c9(256, mats_ir256, seed_base + 29000)
        max_pur4 = max(max_pur4, p10_ir, p11_ir)
        max_pur = max(max_pur, max_pur4)
        ir_slice_res = {"mirror10_ir256_512": m10_ir, "mirror11_ir256_512": m11_ir}

    ir_sub_res = None
    if eval_ir_subdiam:
        sub_m10_l, sub_m11_l, sub_sizes = [], [], []
        for r, m5 in enumerate(mats_512):
            ds = extract_interior_subdiamonds(512, m5, x_min=32, M_min=140, M_max=280, M_target=220, max_ov=0.35, max_diams=1, seed=seed_base + 31000 + r)
            if ds:
                d0 = ds[0]
                sub_sizes.append(d0["M"])
                r10 = eval_mirror10_single_c9(d0["M"], d0["mat"], 0.0, seed_base + 33000 + r * 37)
                r11 = eval_mirror11_single_c9(d0["M"], d0["mat"], 0.0, seed_base + 35000 + r * 43)
                sub_m10_l.append(r10); sub_m11_l.append(r11)
                max_pur4 = max(max_pur4, r10["sj4_purity_err"], r11["sj4_purity_err"])
                max_pur = max(max_pur, max_pur4)
        if sub_m10_l:
            ns = len(sub_m10_l)
            a10 = {k: round(sum(x[k] for x in sub_m10_l) / ns, 5) for k in sub_m10_l[0]}
            a10["kg_residual"] = float(max(x["kg_residual"] for x in sub_m10_l))
            a10["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in sub_m10_l))
            a10["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in sub_m10_l))
            a11 = {k: round(sum(x[k] for x in sub_m11_l) / ns, 5) for k in sub_m11_l[0]}
            a11["kg_residual"] = float(max(x["kg_residual"] for x in sub_m11_l))
            a11["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in sub_m11_l))
            a11["max_comm_cross"] = float(max(x["max_comm_cross"] for x in sub_m11_l))
            a11["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in sub_m11_l))
            vmi = [x["min_MI_spacelike"] for x in sub_m11_l if x["min_MI_spacelike"] > -0.5]
            vssa = [x["min_SSA_spacelike"] for x in sub_m11_l if x["min_SSA_spacelike"] > -0.5]
            a11["min_MI_spacelike"] = round(float(min(vmi)), 6) if len(vmi) >= max(1, ns // 2) else -1.0
            a11["min_SSA_spacelike"] = round(float(min(vssa)), 6) if len(vssa) >= max(1, ns // 2) else -1.0
            ir_sub_res = {
                "n_valid": ns, "mean_M": round(sum(sub_sizes) / ns, 2),
                "mirror10_subdiam": {"rg_matched": a10, "classification": classify_mirror10(a10)},
                "mirror11_subdiam": {"rg_matched": a11, "classification": classify_mirror11(a11)},
            }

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
    g12 = bool(m12["classification"]["gate12_pass"])
    gates = {
        "G1_512": g1, "G2_512": g2, "G3_hom": g3, "G4_flat": g4,
        "G5_SEE": g5, "G6_FW512": g6, "G7_Mirror7": g7, "G8_Mirror8": g8,
        "G9_Mirror9": g9, "G10_Mirror10": g10, "G11_Mirror11": g11, "G12_Mirror12": g12,
    }
    n_pass12 = sum(1 for v in gates.values() if v)
    n_pass11 = sum(1 for k, v in gates.items() if k != "G12_Mirror12" and v)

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
        "gate_512_end_mean": round(avg(gate_512_l), 4),
        "gate_512_traj_mean": round(avg(gate_mean_l), 4),
        "dloc_512_end_mean": round(avg(dloc_512_l), 4),
        "fourth_wall_512": {"I_max": smx, "I_med": smd},
        "mirror7": m7, "mirror8": m8, "mirror9": m9, "mirror9_adaptive": m9a,
        "mirror10": m10, "mirror11": m11, "mirror12": m12,
        "gates": gates, "gates_passed_11": n_pass11, "gates_passed_12": n_pass12,
        "max_sj_purity": max_pur, "max_sj4_purity": max_pur4,
    }
    if ir_slice_res is not None:
        res["ir_late_epoch_256_512"] = ir_slice_res
    if ir_sub_res is not None:
        res["ir_subdiamond_512"] = ir_sub_res
    s12 = m12["stats"]
    print(
        f"  [{n_pass12}/12] {name:24s} | d={d64:.2f}->{d256:.2f}->{d512:.2f} | "
        f"g_bar={avg(gate_mean_l):.3f} dloc={avg(dloc_512_l):.2f} | "
        f"G9={g9} G10={g10} G11={g11} G12={g12}(k2={s12['kappa2']:.3f})",
        flush=True,
    )
    return res, max_pur
