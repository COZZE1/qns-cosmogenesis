#!/usr/bin/env python3
"""Shared 8192-bit C99+LAPACK evaluator for Cosmogenesis Paper 11 (C-10 V1: Phase 10).

New in C-10 (on top of the frozen C-9 harness, routed through libc10_phase10_core.so):
  * Mirror #9 with adaptive smearing eps = clamp(0.55/kbar, 0.004, 0.35)  (eps_min(N) ~ kbar^{-1})
  * Dimension-gated link-fraction / CSRG growth (grow_c10_trajectory_ckpt, gate on global d_MM)
  * Mirror #12: Johnston link-propagator linear response of a massive test scalar
    (exact retarded support, two/three-link Born plateaus, Born-band ratio vs continuum)
  * 12/12 Dodeca harness: ZERO relaxation on Paper-10 Gates 1-11 + new Gate 12 (Mirror #12)
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import time

C10_DIR = os.path.dirname(os.path.abspath(__file__))
C9_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c9_phase9_11of11_arealaw4d_horizons_n4096_uvthaw_20261226"
for _d in (C10_DIR, C9_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c9_common_20261226 as c9c  # noqa: E402
from c9_common_20261226 import (  # noqa: E402
    gen_mink, gen_kr3, prefix_mat, slice_mat, xray_c9, r2_decomp_c9, eval_exact_24_c9,
    eval_3band_diamonds_c9, eval_imax_certified_c9, eval_mirror7_c9, eval_mirror8_c9,
    eval_mirror9_ensemble_c9, eval_mirror10_ensemble_c9, eval_mirror11_ensemble_c9,
    gen_ds4_c9, gen_ads4_c9, gen_flrw_c9, gen_ppw4_pol_c9, gen_weak_schw_c9,
    draw_cov44_uv_seeds, certify_poset_dim_le_2, mat_to_past, extract_diamonds_scaled,
    structural_xray, layer_stats, classify_mirror11,
)
from c7_common_20261226 import classify_mirror9  # noqa: E402

LIB9_ORIG = c9c.LIB9

_SHARED_FUNCS = [
    "evaluate_poset_c5", "xray_poset_c5", "eval_r2_decomp_c5", "catalog_diamonds_c5",
    "eval_sorkin_area_law_c5", "eval_geodesic_vol_tau_c5", "eval_pj_weyl_c5",
    "gen_ds4_c7", "gen_flrw_c8", "gen_ads4_c8", "gen_ppw4_pol_c8", "gen_weak_schw_c8",
    "eval_mirror9_c7", "eval_mirror10_c8", "eval_mirror11_c9", "eval_rindler_horizon_c9",
    "grow_c9_trajectory", "grow_c9_trajectory_ckpt",
]


def load_c10_lib(so_name: str = "libc10_phase10_core.so") -> ctypes.CDLL:
    lib = ctypes.CDLL(os.path.join(C10_DIR, so_name))
    for nm in _SHARED_FUNCS:
        getattr(lib, nm).argtypes = getattr(LIB9_ORIG, nm).argtypes
    for nm in ("catalog_diamonds_c5",):
        getattr(lib, nm).restype = getattr(LIB9_ORIG, nm).restype
    lib.eval_mirror9_c10.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.eval_mirror12_c10.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_double, ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.c10_bessel_j1.argtypes = [ctypes.c_double]
    lib.c10_bessel_j1.restype = ctypes.c_double
    lib.grow_c10_trajectory_ckpt.argtypes = list(LIB9_ORIG.grow_c9_trajectory_ckpt.argtypes) + [
        ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB10 = load_c10_lib()
# Route every inherited C-9 helper through the 8192-bit C-10 library (bit-identity audited in C-10A).
c9c.LIB9 = LIB10

M12_MASS = 0.5
M12_KAPPA_BAND = (32, 128)


def _cfg_args(cfg: dict) -> list:
    return [
        int(cfg["mode"]), int(cfg.get("fixed_d", 4)), int(cfg.get("pmin_mode", 4)), int(cfg.get("rg_mode", 0)),
        float(cfg.get("c0", 0.55)), float(cfg.get("c_lo", 0.05)), float(cfg.get("c_hi", 25.0)), float(cfg.get("eps_min", 0.04)),
        float(cfg.get("k_rho", 0.0)), float(cfg.get("k_r", 0.0)), float(cfg.get("extra_rg", 0.0)),
        float(cfg.get("w1", 0.22)), float(cfg.get("w2", 1.8)),
        float(cfg.get("vol_pow", 2.0)), float(cfg.get("macro_w", 2.0)), int(cfg.get("K_cand", 16)),
        float(cfg.get("p0", 0.33)), float(cfg.get("gamma_p", 0.0)), float(cfg.get("eta", 0.6)),
        float(cfg.get("beta_hom", 24.0)), float(cfg.get("beta_r2", 24.0)),
    ]


def grow_c10_mat(N_max: int, cfg: dict, seed: int, seed_mat_32: bytes | None = None,
                 stop_n: int | None = None, ckpt_in: str = "", ckpt_out: str = ""):
    """Gated growth. cfg keys gate_mode (0/1), gate_d0, gate_w. Returns (mat|None, trace, beta4, gate_trace)."""
    if seed_mat_32 is None:
        seed_mat_32 = gen_mink(4, 32, random.Random(seed + 777))
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(seed_mat_32)
    sn = N_max if stop_n is None else int(stop_n)
    out = (ctypes.c_uint8 * (N_max * N_max))() if sn == N_max else None
    tr = (ctypes.c_double * N_max)()
    bs = (ctypes.c_double * 4)()
    gt = (ctypes.c_double * N_max)()
    LIB10.grow_c10_trajectory_ckpt(
        N_max, 32, s_arr, *_cfg_args(cfg), seed, out, tr, bs,
        sn, ckpt_in.encode("utf-8"), ckpt_out.encode("utf-8"),
        int(cfg.get("gate_mode", 0)), float(cfg.get("gate_d0", 3.0)), float(cfg.get("gate_w", 0.5)), gt,
    )
    mat = bytes(out) if out is not None else None
    return mat, [float(tr[i]) for i in range(N_max)], [float(bs[i]) for i in range(4)], [float(gt[i]) for i in range(N_max)]


# ------------------------------------------------------------------ Mirror #9 (adaptive eps)
def eval_mirror9_c10_single(N: int, mat: bytes, eps_in: float, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 20)()
    LIB10.eval_mirror9_c10(N, arr, eps_in, seed, o)
    return {
        "mean_R_bulk": float(o[0]), "rms_R_bulk": float(o[1]), "se_R_bulk": float(o[2]),
        "z_R_bulk": float(o[3]), "S_BD_density": float(o[4]), "n_bulk": float(o[5]),
        "acausal_leakage": float(o[6]), "huygens_ratio": float(o[7]), "huygens_shell_ratio": float(o[8]),
        "wf_decay_exp": float(o[9]), "quad_cancel_ratio": float(o[10]), "mean_G_lc": float(o[11]),
        "Q2_matched": float(o[12]), "Q3_matched": float(o[13]), "cv_vol_tau4": float(o[14]),
        "kbar_links": float(o[15]), "eps_used": float(o[16]), "floor_bound": float(o[17]),
        "eps_raw_055_over_kbar": float(o[18]), "eps_floor": float(o[19]),
    }


def eval_mirror9_c10_ensemble(N: int, mats: list[bytes], seed_base: int) -> dict:
    reps = len(mats)
    lst = [eval_mirror9_c10_single(N, m, 0.0, seed_base + r * 31) for r, m in enumerate(mats)]
    keys = list(lst[0].keys())
    avg = {k: round(sum(x[k] for x in lst) / reps, 5) for k in keys}
    avg["acausal_leakage"] = float(max(x["acausal_leakage"] for x in lst))
    return {"adaptive_eps": avg, "classification": classify_mirror9(avg)}


# ------------------------------------------------------------------ Mirror #12
M12_KEYS = [
    "acausal_leakage", "kappa2", "s2", "kappa3", "born_ratio", "n_band_pairs", "kbar", "link_ratio",
    "n_src", "M_max",
]


def eval_mirror12_single(N: int, mat: bytes, m_mass: float = M12_MASS, seed: int = 0) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 32)()
    LIB10.eval_mirror12_c10(N, arr, m_mass, seed, o)
    assert float(o[0]) == 0.0, f"Mirror #12 retarded-support breach: {o[0]}"
    d = {k: float(o[i]) for i, k in enumerate(M12_KEYS)}
    d["kappa2_profile"] = [round(float(o[10 + b]), 5) for b in range(9)]
    d["born_ratio_profile"] = [round(float(o[19 + b]), 5) for b in range(9)]
    d["n_fit_bins"] = float(o[28]); d["mean_M_band"] = float(o[29])
    d["m_mass"] = float(o[30]); d["row_stride"] = float(o[31])
    return d


# Frozen Mirror #12 flat references: C-10C Block C1 (MINK_2D..5D, N = 512, 8 sprinklings each, seeds
# 1_200_000 + 1000 d + r, m = 0.5), frozen in c10_mirror12_frozen_refs_20261227.json BEFORE any growth model
# was classified. Vector = [kappa2, s2, log10 kappa3]; scales = max(0.05, half-range over the 4 references).
M12_REFS: dict[str, list[float]] = {
    "MINK_2D": [0.0037, -1.053, -2.887],
    "MINK_3D": [0.1351, -0.2775, -1.2635],
    "MINK_4D": [0.8126, 0.1807, -0.827],
    "MINK_5D": [1.8685, 0.6662, -0.9897],
}
M12_SCALES: list[float] = [0.9324, 0.8596, 1.03]
# Minimum two-link band statistics per replica (flat 4D at N = 512 gives 196..~330 pairs; 100 => <= 10% shot noise).
M12_MIN_BAND_PAIRS = 100.0


def m12_vector(m: dict) -> list[float]:
    return [m["kappa2"], m["s2"], math.log10(max(m["kappa3"], 1e-6))]


def classify_mirror12(m12: dict) -> dict:
    v = m12_vector(m12)
    dists = {
        rn: round(math.sqrt(sum(((v[k] - M12_REFS[rn][k]) / M12_SCALES[k]) ** 2 for k in range(3)) / 3.0), 4)
        for rn in M12_REFS
    }
    nearest = min(dists, key=dists.get) if dists else "NONE"
    gate12_pass = (
        m12["acausal_leakage"] == 0.0
        and m12["n_band_pairs"] >= M12_MIN_BAND_PAIRS
        and 0.5 <= m12["kappa2"] <= 1.5
        and nearest == "MINK_4D"
    )
    return {"nearest_manifold": nearest, "distances": dists, "gate12_pass": bool(gate12_pass)}


def eval_mirror12_ensemble(N: int, mats: list[bytes], seed_base: int, m_mass: float = M12_MASS) -> dict:
    reps = len(mats)
    lst = [eval_mirror12_single(N, m, m_mass, seed_base + r * 47) for r, m in enumerate(mats)]
    avg = {k: round(sum(x[k] for x in lst) / reps, 5) for k in M12_KEYS}
    avg["acausal_leakage"] = float(max(x["acausal_leakage"] for x in lst))
    avg["n_band_pairs"] = float(min(x["n_band_pairs"] for x in lst))
    avg["kappa2_profile"] = [round(sum(x["kappa2_profile"][b] for x in lst) / reps, 5) for b in range(9)]
    avg["born_ratio_profile"] = [round(sum(x["born_ratio_profile"][b] for x in lst) / reps, 5) for b in range(9)]
    avg["kappa2_rep_sd"] = round(math.sqrt(sum((x["kappa2"] - avg["kappa2"]) ** 2 for x in lst) / max(1, reps - 1)), 5) if reps > 1 else 0.0
    out = {"m_mass": m_mass, "stats": avg}
    if M12_REFS:
        out["classification"] = classify_mirror12(avg)
    return out


def run_c10_n512_12gate_model(name: str, cfg: dict | None, reps: int, seed_base: int,
                              uv_seeds: list[bytes] | None = None,
                              eval_ir_slice: bool = False) -> tuple[dict, float]:
    """12-Gate Dodeca audit at N=512: Paper-10 Gates 1-11 verbatim (ZERO relaxation) + Gate 12 (Mirror #12)."""
    t0 = time.time()
    rng_fw = random.Random(seed_base + 4242)
    max_pur = 0.0
    mats_512, mats_256, mats_ir256 = [], [], []
    d64_l, d96_l, ir96_l, d256_l, d512_l = [], [], [], [], []
    h32_l, h96_l, h128_l, h256_l, h512_l = [], [], [], [], []
    hb96_l, hm96_l, r2_96_l, see96_l = [], [], [], []
    r2_512_b_l, r2_512_bd_l, tr_512_l, gate_512_l = [], [], [], []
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
        else:
            s32 = uv_seeds[r] if uv_seeds is not None else None
            m5, tr, _, gt = grow_c10_mat(512, cfg, seed, s32)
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
        "trace_512_mean": round(avg(tr_512_l), 4), "gate_512_mean": round(avg(gate_512_l), 4),
        "fourth_wall_512": {"I_max": smx, "I_med": smd},
        "mirror7": m7, "mirror8": m8, "mirror9": m9, "mirror9_adaptive": m9a,
        "mirror10": m10, "mirror11": m11, "mirror12": m12,
        "gates": gates, "gates_passed_11": n_pass11, "gates_passed_12": n_pass12,
        "max_sj_purity": max_pur, "max_sj4_purity": max_pur4,
    }
    if ir_slice_res is not None:
        res["ir_late_epoch_256_512"] = ir_slice_res
    s12 = m12["stats"]
    print(
        f"  [{n_pass12}/12 | {n_pass11}/11] {name:24s} | d={d64:.2f}->{d256:.2f}->{d512:.2f} | "
        f"M9(R={m9['rg_matched']['mean_R_bulk']:+.2f},G9={g9}) G10={g10} G11={g11} | "
        f"M12={m12['classification']['nearest_manifold']}(k2={s12['kappa2']:.3f},s2={s12['s2']:+.3f},k3={s12['kappa3']:.3f},"
        f"born={s12['born_ratio']:.2f},G12={g12})",
        flush=True,
    )
    return res, max_pur
