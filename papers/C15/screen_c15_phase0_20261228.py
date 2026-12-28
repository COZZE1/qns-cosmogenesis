#!/usr/bin/env python3
"""Phase-0 Analytical Bracketing & Final Lock-In Screening for Cosmogenesis Paper 16 (C-15 V1):
Analytically bracketed between c_rel=0.05 (lam->2.6 on S978) and c_rel=0.34 (lam->0.05 on S978);
locked canonical single parameter set VCSRG45_PARAMS = F2:
  a_hi=1.35, a_lo=0.50, w_lo=0.25, d0_rel=0.05, c_rel=0.17, w_gs=0.65, beta_lo=0.60, gs_v0=64.0, gs_gmode=0
  -> 12/12 Dodeca-Grand-Slam at N=512 (8 reps) + two-sided fixed-point convergence on S978@2k & U2@2k.
"""
from __future__ import annotations
import ctypes, math, os, random, sys, time, zlib
import numpy as np

C15_DIR = os.path.dirname(os.path.abspath(__file__))
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
for _d in (C15_DIR, C14_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c14_common_20261228 as c14c

LIB15 = ctypes.CDLL(os.path.join(C15_DIR, "libc15_phase15_core.so"))
LIB15.grow_c15_trajectory_ckpt.argtypes = (
    list(c14c.LIB14.grow_c14_trajectory_ckpt.argtypes[:-1])
    + [ctypes.c_double, ctypes.c_double, ctypes.c_int]
)


def grow_c15(seed_bytes: bytes, N: int, seed_int: int, p: dict):
    cfg = dict(c14c.CFG_C14_VCSRG44)
    cfg["mode"] = int(p.get("mode", 45))
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(seed_bytes)
    out = (ctypes.c_uint8 * (N * N))()
    tr = (ctypes.c_double * N)()
    bs = (ctypes.c_double * 4)()
    gt = (ctypes.c_double * N)()
    dl = (ctypes.c_double * N)()
    ph = (ctypes.c_double * N)()
    ph2 = (ctypes.c_double * N)()
    LIB15.grow_c15_trajectory_ckpt(
        int(N), 32, s_arr, *c14c._cfg_args(cfg), int(seed_int), out, tr, bs,
        int(N), b"", b"",
        5, 3.5, 0.30, 0.05,
        0.25, 1.00, 0, 0,
        128.0, 128.0,
        gt, dl,
        0, 0.0, c14c.M12_MASS, None, ph,
        0.0, 1.5, None, ph2,
        float(p["a_hi"]), float(p["a_lo"]), float(p["w_lo"]),
        float(p["d0_rel"]), float(p["c_rel"]), float(p["w_gs"]),
        float(p["beta_lo"]), float(p["gs_v0"]), int(p["gs_gmode"]),
    )
    return bytes(out), [float(tr[i]) for i in range(N)], [float(gt[i]) for i in range(N)], [float(dl[i]) for i in range(N)]


def inv_mm(rho: float) -> float:
    lo, hi = 1.001, 10.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        val = math.exp(math.lgamma(mid + 1.0) + math.lgamma(0.5 * mid) - math.log(2.0) - math.lgamma(1.5 * mid))
        if val > rho:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def eval_quick(N: int, mat_b: bytes, lam_end: float, g_end: float, dloc_end: float, seed_eval: int = 12345):
    m9 = c14c.eval_mirror9_c10_ensemble(N, [mat_b], seed_eval)
    ad = m9["adaptive_eps"]
    g9 = m9["classification"]["gate9_pass"]
    m12 = c14c.eval_mirror12_single(N, mat_b, seed=seed_eval + 17)
    c12 = c14c.classify_mirror12(m12)
    g12 = c12["gate12_pass"]
    m16 = c14c.eval_mirror16_single(N, mat_b, n_probes=32, n_bases=16)
    arr = np.frombuffer(mat_b, dtype=np.uint8)
    tot = int(arr.sum())
    rho = 2.0 * tot / (N * (N - 1))
    return {
        "d": inv_mm(rho), "dloc": dloc_end, "g": g_end, "lam": lam_end,
        "R": ad["mean_R_bulk"], "Hlc": ad["huygens_ratio"], "G9": bool(g9),
        "k2": m12["kappa2"], "s2": m12["s2"], "G12": bool(g12),
        "near": c12["nearest_manifold"][-2:], "H": int(m16["H_poset"]),
        "kH": m16["kbar_H"], "dSir": m16["dS_ir"],
    }


def load_seed32_bytes(zlib_name: str, full_N: int = 4096) -> bytes:
    p = os.path.join(C14_DIR, "_c14_mats", zlib_name)
    mat = np.frombuffer(zlib.decompress(open(p, "rb").read()), dtype=np.uint8).reshape(full_N, full_N)
    return np.ascontiguousarray(mat[:32, :32]).tobytes()


def main():
    u2 = load_seed32_bytes("C14_UV_COV44_VCSRG44_N4096_U2.zlib")
    s978 = load_seed32_bytes("C14_VCSRG44_N4096_S978.zlib")
    seeds_512 = [c14c.gen_mink(4, 32, random.Random(1332000 + r * 97 + 777)) for r in range(8)]

    cands = [
        ("F2_LOCKED_135_c17_gs65", dict(mode=45, a_hi=1.35, a_lo=0.50, w_lo=0.25, d0_rel=0.05, c_rel=0.17, w_gs=0.65, beta_lo=0.60, gs_v0=64.0, gs_gmode=0)),
        ("F1_136_c16_b60_gs65",    dict(mode=45, a_hi=1.36, a_lo=0.50, w_lo=0.25, d0_rel=0.05, c_rel=0.16, w_gs=0.65, beta_lo=0.60, gs_v0=64.0, gs_gmode=0)),
        ("F3_134_c16_b55_gs70",    dict(mode=45, a_hi=1.34, a_lo=0.50, w_lo=0.25, d0_rel=0.05, c_rel=0.16, w_gs=0.70, beta_lo=0.55, gs_v0=64.0, gs_gmode=0)),
        ("F4_136_c16_b60_gs80",    dict(mode=45, a_hi=1.36, a_lo=0.50, w_lo=0.25, d0_rel=0.05, c_rel=0.16, w_gs=0.80, beta_lo=0.60, gs_v0=64.0, gs_gmode=0)),
    ]

    print("=== PHASE-0 FINAL LOCK-IN SCREENING: VCSRG45-SGN @ S978@2k + U2@2k + 512(8r) ===", flush=True)
    for nm, p in cands:
        t0 = time.time()
        m_s, tr_s, g_s, d_s = grow_c15(s978, 2048, 978001, p)
        e_s = eval_quick(2048, m_s, tr_s[-1], g_s[-1], d_s[-1], 60001)
        m_u, tr_u, g_u, d_u = grow_c15(u2, 2048, 1360001, p)
        e_u = eval_quick(2048, m_u, tr_u[-1], g_u[-1], d_u[-1], 50001)
        mats5 = [grow_c15(seeds_512[r], 512, 1332000 + r * 97, p)[0] for r in range(8)]
        m9_5 = c14c.eval_mirror9_c10_ensemble(512, mats5, 1332000 + 5000)
        m12_5 = c14c.eval_mirror12_ensemble(512, mats5, 1332000 + 9000)
        dt = time.time() - t0
        print(
            f"{nm:18s} ({dt:5.1f}s)\n"
            f"  S978@2k: d={e_s['d']:.2f} dloc={e_s['dloc']:.2f} lam={tr_s[1023]:.2f}->{e_s['lam']:.2f} R={e_s['R']:+.3f} Hlc={e_s['Hlc']:.2f} G9={str(e_s['G9'])[0]} k2={e_s['k2']:.3f} G12={str(e_s['G12'])[0]}({e_s['near']}) H={e_s['H']:2d} kH={e_s['kH']:.1f}\n"
            f"  U2  @2k: d={e_u['d']:.2f} dloc={e_u['dloc']:.2f} lam={tr_u[1023]:.2f}->{e_u['lam']:.2f} R={e_u['R']:+.3f} Hlc={e_u['Hlc']:.2f} G9={str(e_u['G9'])[0]} k2={e_u['k2']:.3f} G12={str(e_u['G12'])[0]}({e_u['near']}) H={e_u['H']:2d} kH={e_u['kH']:.1f}\n"
            f"  512(8r): R={m9_5['adaptive_eps']['mean_R_bulk']:+.3f} G9={str(m9_5['classification']['gate9_pass'])[0]} k2={m12_5['stats']['kappa2']:.3f} s2={m12_5['stats']['s2']:+.3f} G12={str(m12_5['classification']['gate12_pass'])[0]}({m12_5['classification']['nearest_manifold'][-2:]}) nbp={m12_5['stats']['n_band_pairs']:.0f}",
            flush=True,
        )


if __name__ == "__main__":
    main()
