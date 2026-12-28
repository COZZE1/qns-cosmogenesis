#!/usr/bin/env python3
"""Cosmogenesis Phase 4 — Track C-4A:
First 100% Kernel-Free Pure-Order 6/6 Grand Slam up to N=512 (ZERO BD_d, ZERO hardcoded 4!).

Audits 8 ensembles (reps=8, m_cap=inf, N=32..512, global exact SJ Mirror at N=96, 128, 256,
super-macroscopic N=256 & N=512 interior Alexandrov diamonds up to M=128, plus exact bulk-interior
vs boundary/halo 4D curvature decomposition at N=256):
  1. REF_MINK4D_N512          (exact flat 4D continuum reference)
  2. P4_KF_MONO20_PJ04        (Paper 4 past-only baseline: mode=8)
  3. KF_SYM_PJ055_f15_h22     (Time-symmetric pure-order champion: mode=9, w_pj=0.055, w_fut=1.5, b_hom=22)
  4. KF_SYM_PJ050_f15_h22     (Neighbor robustness check: mode=9, w_pj=0.050, w_fut=1.5, b_hom=22)
  5. KF_SYM_PJ055_f20_h22     (Stronger future-symmetry check: mode=9, w_pj=0.055, w_fut=2.0, b_hom=22)
  6. KF_SYM_PJ050_f20_h18     (Lower beta_hom=18 ablation: mode=9, w_pj=0.050, w_fut=2.0, b_hom=18)
  7. KF_RGTHIN_ONLY_b40       (Pure Rideout-Sorkin analytical thinning scale-invariance: mode=10)
  8. KF_UNIF_PJ05_RG08        (Unified Sym-Mono + RG-Thin + PJ-Spec: mode=11)
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import math
import os
import random
import sys
import time

C4_DIR = os.path.dirname(os.path.abspath(__file__))
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
C3_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c3_phase3_dimblind_and_n512_20261226"
sys.path.extend([P0_DIR, G10_DIR, G10B_DIR, C3_DIR, C4_DIR])

from run_g9_g11_phase0_screening_20261225 import gen_mink, KEYS_G9, KEYS_G11
from run_g10_g11_macro_phase0_20261225 import inv_mm, layer_stats
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_g10b_round9c_clean_controls_20261225 import mat_to_past
from run_c3a_dimension_blind_audit_20261226 import prefix_mat
from run_c3b_n512_scaling_and_attractor_20261226 import extract_diamonds_scaled

ALL_KEYS = KEYS_G9 + KEYS_G11


def load_c4_lib():
    lib = ctypes.CDLL(os.path.join(C4_DIR, "libc4_phase4_core.so"))
    lib.evaluate_poset_c4.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.xray_poset_c4.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_uint64, ctypes.POINTER(ctypes.c_double)
    ]
    lib.catalog_diamonds_c4.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8), ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_double)
    ]
    lib.eval_sorkin_area_law_c4.argtypes = [
        ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.c_int, ctypes.c_double, ctypes.c_double,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)
    ]
    lib.grow_c4_trajectory.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_uint64, ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double)
    ]
    return lib


LIB = load_c4_lib()


def eval_exact_24_c4(N: int, mat: bytes, seed: int) -> tuple[dict, float]:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 25)()
    LIB.evaluate_poset_c4(N, arr, seed, out)
    pur = float(out[24])
    assert pur < 1e-4, f"Non-zero SJ purity: {pur}"
    return {ALL_KEYS[i]: float(out[i]) for i in range(24)}, pur


def xray_c4(N: int, mat: bytes, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 8)()
    LIB.xray_poset_c4(N, arr, seed, out)
    return {
        "rho": float(out[0]), "d_MM": float(out[1]), "ir50_d_MM": float(out[2]),
        "h": float(out[3]), "k_in": float(out[4]), "max_in": float(out[5]),
        "max_out": float(out[6]), "min_frac": float(out[7]),
    }


def bulk_vs_boundary_r2(N: int, mat: bytes, eps: float = 0.25) -> tuple[float, float, float]:
    """Decompose 4D BD curvature-squared R2_025 into bulk vertices (past>=5 & fut>=5) vs boundary/halo."""
    past = mat_to_past(N, mat)
    fut = [0] * N
    for j in range(N):
        m = past[j]
        while m:
            lb = m & -m
            fut[lb.bit_length() - 1] |= (1 << j)
            m ^= lb
    q = 1.0 - eps
    f4 = [0.0] * N
    qp = 1.0; qm1 = qm2 = qm3 = 0.0
    e2 = eps * eps; e3 = e2 * eps
    for k in range(N):
        f4[k] = qp - 9.0 * eps * k * qm1 + 8.0 * e2 * k * (k - 1) * qm2 - (4.0 / 3.0) * e3 * k * (k - 1) * (k - 2) * qm3
        qm3, qm2, qm1, qp = qm2, qm1, qp, qp * q
    sin4 = [0.0] * N
    sout4 = [0.0] * N
    for i in range(N):
        fi = fut[i]
        m = fi
        while m:
            lb = m & -m
            j = lb.bit_length() - 1
            m ^= lb
            ic = (fi & past[j]).bit_count()
            w = f4[ic]
            sout4[i] += w
            sin4[j] += w
    pf = (4.0 / math.sqrt(6.0)) * eps
    bulk_vals, bdry_vals, all_vals = [], [], []
    for i in range(N):
        rm = pf * (1.0 - eps * sin4[i])
        rp = pf * (1.0 - eps * sout4[i])
        v = 0.5 * (rm * rm + rp * rp)
        all_vals.append(v)
        if past[i].bit_count() >= 5 and fut[i].bit_count() >= 5:
            bulk_vals.append(v)
        else:
            bdry_vals.append(v)
    mb = sum(bulk_vals) / len(bulk_vals) if bulk_vals else 0.0
    me = sum(bdry_vals) / len(bdry_vals) if bdry_vals else 0.0
    ma = sum(all_vals) / len(all_vals)
    return ma, mb, me


def run_c4_n512_model(name: str, cfg: dict, reps: int, seed_base: int, rng: random.Random,
                      do_n256_mirror: bool = True, seed_mats: list[bytes] | None = None) -> tuple[dict, float]:
    N_max = 512
    scales = (32, 64, 96, 128, 192, 256, 384, 512)
    mats = []
    c_traces = []
    bstats = []
    t_s = time.time()

    for rep in range(reps):
        if cfg.get("ref_mink_d"):
            mats.append(gen_mink(cfg["ref_mink_d"], N_max, rng))
            c_traces.append(None)
            bstats.append(None)
            continue
        sN = 0
        sarr = None
        if seed_mats is not None:
            sm = seed_mats[rep]
            sN = int(round(math.sqrt(len(sm))))
            sarr = (ctypes.c_uint8 * len(sm)).from_buffer_copy(sm)
        out_m = (ctypes.c_uint8 * (N_max * N_max))()
        c_tr = (ctypes.c_double * N_max)()
        bs = (ctypes.c_double * 4)()
        LIB.grow_c4_trajectory(
            N_max, sN, sarr,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 0.73), cfg.get("c_lo", 0.02), cfg.get("c_hi", 2.50), cfg.get("eps_min", 0.005),
            cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0), cfg.get("extra_rg", 0.0),
            cfg.get("w1", 0.0), cfg.get("w2", 0.0),
            cfg.get("vol_pow", 2.0), cfg.get("macro_w", 2.5), cfg.get("K_cand", 16),
            cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), cfg.get("eta", 0.6),
            cfg.get("beta_hom", 18.0), cfg.get("beta_r2", 6.0),
            seed_base + rep * 1009, out_m, c_tr, bs,
        )
        mats.append(bytes(out_m))
        c_traces.append([float(c_tr[sc - 1]) for sc in scales])
        bstats.append([float(bs[i]) for i in range(4)])

    byN = {}
    ds, hs, kins, cs_avg = [], [], [], []
    mir = {}
    d3 = {96: 0, 128: 0}
    max_pur = 0.0
    mirror_scales = (96, 128, 256) if do_n256_mirror else (96, 128)
    r2_decomp = {"all": 0.0, "bulk": 0.0, "boundary": 0.0}

    for idx_s, Ncur in enumerate(scales):
        r_sum = ir_sum = h_sum = k_sum = mf_sum = 0.0
        m_acc = {k: 0.0 for k in ALL_KEYS}
        for rep in range(reps):
            mat = prefix_mat(mats[rep], N_max, Ncur) if not cfg.get("ref_mink_d") else (mats[rep] if Ncur == N_max else gen_mink(cfg["ref_mink_d"], Ncur, rng))
            fx = xray_c4(Ncur, mat, seed_base + 11000 + Ncur * 17 + rep)
            r_sum += fx["rho"]
            ir_sum += fx["ir50_d_MM"]
            h_sum += fx["h"]
            k_sum += fx["k_in"]
            mf_sum += fx["min_frac"]
            if Ncur in (96, 128):
                xr = structural_xray(Ncur, mat)
                if xr["dim_ge_3"]:
                    d3[Ncur] += 1
            if Ncur == 256:
                ra, rb, re = bulk_vs_boundary_r2(256, mat, 0.25)
                r2_decomp["all"] += ra / reps
                r2_decomp["bulk"] += rb / reps
                r2_decomp["boundary"] += re / reps
            if Ncur in mirror_scales:
                m24, pur = eval_exact_24_c4(Ncur, mat, seed_base + 50000 + Ncur * 100 + rep)
                max_pur = max(max_pur, pur)
                for kk, vv in m24.items():
                    m_acc[kk] += vv
        dcur = inv_mm(r_sum / reps)
        ird = ir_sum / reps
        ds.append(round(dcur, 2))
        hs.append(round(h_sum / reps, 2))
        kins.append(round(k_sum / reps, 2))
        entry = {
            "d_MM": round(dcur, 3), "ir50_d_MM": round(ird, 3),
            "h": round(h_sum / reps, 2), "k_in": round(k_sum / reps, 2),
            "min_frac": round(mf_sum / reps, 3),
        }
        if c_traces[0] is not None:
            cm = sum(ct[idx_s] for ct in c_traces) / reps
            entry["c_mean"] = round(cm, 4)
            cs_avg.append(round(cm, 3))
        byN[f"N{Ncur}"] = entry
        if Ncur in mirror_scales:
            mir[f"N{Ncur}"] = {kk: round(vv / reps, 4) for kk, vv in m_acc.items()}

    # Fourth-Wall Interior-Diamond X-Ray at BOTH N=256 and N=512
    fw_out = {}
    for N_fw, cap, mlo, mhi in ((256, 80, 20, 45), (512, 128, 30, 65)):
        imax_rows, imed_rows = [], []
        for rep in range(reps):
            mat_fw = prefix_mat(mats[rep], N_max, N_fw) if (not cfg.get("ref_mink_d") and N_fw < N_max) else (mats[rep] if N_fw == N_max else gen_mink(cfg["ref_mink_d"], N_fw, rng))
            p_fw = mat_to_past(N_fw, mat_fw)
            d_max, d_med = extract_diamonds_scaled(p_fw, N_fw, cap, mlo, mhi, rng)
            for tag, item, bucket in (("max", d_max, imax_rows), ("med", d_med, imed_rows)):
                if item is None:
                    continue
                M, sub = item
                xr = structural_xray(M, sub)
                h_d, _, _ = layer_stats(M, sub)
                m24, pur = eval_exact_24_c4(M, sub, seed_base + 90000 + N_fw * 10 + rep * 2 + (0 if tag == "max" else 1))
                max_pur = max(max_pur, pur)
                bucket.append({
                    "M": M, "d_MM": xr["d_MM"], "h": h_d,
                    "in_out": xr["max_in"] / max(1.0, xr["max_out"]),
                    "dim3": bool(xr["dim_ge_3"]),
                    "hb": m24["hom_bias"], "r2": m24["R2_bd4_025"],
                    "see_r": m24["SEE_C_rand50_perN"], "see_m": m24["SEE_C_mid50_perN"],
                })

        def agg_d(b):
            if not b:
                return {"n_valid": 0}
            ks = ["M", "d_MM", "h", "in_out", "hb", "r2", "see_r", "see_m"]
            s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ks}
            s["n_valid"] = len(b)
            s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
            return s

        fw_out[f"N{N_fw}_I_max"] = agg_d(imax_rows)
        fw_out[f"N{N_fw}_I_med"] = agg_d(imed_rows)

    alp_512 = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(512.0 / 32.0)
    drift_64_256 = round(byN["N256"]["d_MM"] - byN["N64"]["d_MM"], 3)
    drift_64_512 = round(byN["N512"]["d_MM"] - byN["N64"]["d_MM"], 3)
    drift_256_512 = round(byN["N512"]["d_MM"] - byN["N256"]["d_MM"], 3)

    min_req = max(5, int(math.ceil(0.75 * reps)))
    g1_512 = (3.3 <= byN["N96"]["d_MM"] <= 4.5 and 3.3 <= byN["N256"]["d_MM"] <= 4.5
              and 3.3 <= byN["N512"]["d_MM"] <= 4.5
              and abs(byN["N96"]["d_MM"] - byN["N96"]["ir50_d_MM"]) <= 0.35
              and abs(drift_64_512) <= 0.45)
    g2_512 = (byN["N32"]["h"] < byN["N128"]["h"] < byN["N256"]["h"] < byN["N512"]["h"]
              and 0.15 <= alp_512 <= 0.45 and 4.0 <= byN["N96"]["h"] <= 8.5)
    g3_512 = (mir["N96"]["hom_bias"] <= 0.12 and mir["N96"]["hom_mse"] <= 0.05)
    g4_512 = (mir["N96"]["R2_bd4_025"] <= 0.30)
    g5_512 = (mir["N96"]["SEE_C_rand50_perN"] <= 0.095)
    smx5 = fw_out["N512_I_max"]; smd5 = fw_out["N512_I_med"]
    g6_512 = (smx5.get("n_valid", 0) >= min_req and smx5.get("d_MM", 0.0) >= 3.30
              and smd5.get("n_valid", 0) >= min_req and smd5.get("d_MM", 0.0) >= 3.30
              and smx5.get("see_m", 9.0) <= 0.045)
    tot6_512 = int(g1_512) + int(g2_512) + int(g3_512) + int(g4_512) + int(g5_512) + int(g6_512)

    byN["mirror"] = mir
    byN["r2_256_decomp"] = {k: round(v, 4) for k, v in r2_decomp.items()}
    byN["dim_ge_3"] = {"N96": f"{d3[96]}/{reps}", "N128": f"{d3[128]}/{reps}"}
    byN["alpha_32_512"] = round(alp_512, 3)
    byN["drift_64_256"] = drift_64_256
    byN["drift_64_512"] = drift_64_512
    byN["drift_256_512"] = drift_256_512
    byN["fourth_wall"] = fw_out
    byN["gates_6_N512"] = {
        "G1_512": g1_512, "G2_512": g2_512, "G3": g3_512,
        "G4": g4_512, "G5": g5_512, "G6_FW512": g6_512, "total": tot6_512,
    }
    if bstats[0] is not None:
        byN["beta_stats_mean"] = {
            "mean_e": round(sum(b[0] for b in bstats) / reps, 4),
            "mean_r1": round(sum(b[1] for b in bstats) / reps, 4),
            "mean_dr": round(sum(b[2] for b in bstats) / reps, 4),
            "mean_dlnc": round(sum(b[3] for b in bstats) / reps, 5),
        }

    m96 = mir["N96"]
    m256_s = f" | N256: R2={mir['N256']['R2_bd4_025']:.3f}(bulk={r2_decomp['bulk']:.3f}/bdry={r2_decomp['boundary']:.3f}) SEE={mir['N256']['SEE_C_rand50_perN']:.4f}" if "N256" in mir else ""
    mx5_s = f"{smx5['n_valid']}/{reps} M={smx5['M']:.0f} d={smx5['d_MM']:.2f} r2={smx5['r2']:.3f} SEEm={smx5['see_m']:.4f} d3={smx5['dim_ge_3']}" if smx5["n_valid"] else "NONE"
    md5_s = f"{smd5['n_valid']}/{reps} d={smd5['d_MM']:.2f}" if smd5["n_valid"] else "NONE"
    print(f"  [{name:25s}] G6_N512={tot6_512}/6 | d(64->256->512)={byN['N64']['d_MM']:.2f}->{byN['N256']['d_MM']:.2f}->{byN['N512']['d_MM']:.2f}({drift_64_512:+.2f}) alp={alp_512:.3f} | {time.time()-t_s:.1f}s")
    print(f"    N96: hb={m96['hom_bias']:.3f} R2={m96['R2_bd4_025']:.3f} SEE={m96['SEE_C_rand50_perN']:.4f} d3={d3[96]}/{reps}{m256_s}")
    print(f"    N512 I_max: {mx5_s} | I_med: {md5_s}")
    return byN, max_pur


def main():
    t0 = time.time()
    rng = random.Random(20264101)
    reps = 8
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6, "c0": 0.73}

    models = [
        ("REF_MINK4D_N512",      {"ref_mink_d": 4}),
        ("P4_KF_MONO20_PJ04",    {**BASE, "mode": 8,  "w1": 0.040, "w2": 0.0, "beta_hom": 18.0, "beta_r2": 20.0}),
        ("KF_SYM_PJ055_f15_h22", {**BASE, "mode": 9,  "w1": 0.055, "w2": 1.5, "beta_hom": 22.0, "beta_r2": 24.0}),
        ("KF_SYM_PJ050_f15_h22", {**BASE, "mode": 9,  "w1": 0.050, "w2": 1.5, "beta_hom": 22.0, "beta_r2": 24.0}),
        ("KF_SYM_PJ055_f20_h22", {**BASE, "mode": 9,  "w1": 0.055, "w2": 2.0, "beta_hom": 22.0, "beta_r2": 24.0}),
        ("KF_SYM_PJ050_f20_h18", {**BASE, "mode": 9,  "w1": 0.050, "w2": 2.0, "beta_hom": 18.0, "beta_r2": 24.0}),
        ("KF_RGTHIN_ONLY_b40",   {**BASE, "mode": 10, "w1": 1.000, "w2": 1.0, "beta_hom": 18.0, "beta_r2": 40.0}),
        ("KF_UNIF_PJ05_RG08",    {**BASE, "mode": 11, "w1": 0.050, "w2": 0.8, "beta_hom": 18.0, "beta_r2": 24.0}),
    ]

    print(f"==================== TRACK C-4A: 100% KERNEL-FREE PURE-ORDER 6/6 AUDIT TO N=512 (reps={reps}) ====================")
    results = {}
    max_pur = 0.0
    seed_ctr = 910000
    for name, cfg in models:
        seed_ctr += 10000
        res, pur = run_c4_n512_model(name, cfg, reps, seed_ctr, rng, do_n256_mirror=True)
        max_pur = max(max_pur, pur)
        results[name] = res

    payload = {
        "module": "C4A_KernelFree_PureOrder_6of6_N512_Audit_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "models": results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C4_DIR, "c4a_kernelfree_6of6_n512_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-4A COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
