#!/usr/bin/env python3
"""Cosmogenesis Phase 4 — Track C-4D:
Block D1 — Super-Macroscopic N = 32 -> 1024 Continuum Scaling (32x Volume Span, reps=6):
  - Multiscale diamond catalog d_MM(M) across 5 volume bins [12,20], [21,36], [37,64], [65,112], [113,220]
  - Super-macroscopic N=1024 interior diamonds I_max (up to M=180) and I_med (M in [40,85]) with exact SJ vacuum
  - Unclamped c_lo=0.02 N=1024 Callan-Symanzik basin contraction (c0 in {0.45, 1.00, 1.40}) vs Paper 4 HYB_R10
  - 100% kernel-free KF_SYM_PJ055_f20_h22, zero-n zero-gamma Hubble, and Paper-1 Cov(4,4) UV->IR thaw at N=1024!
Block D2 — NEW Mirror #7: Sorkin-Yazdi UV-Truncated Entanglement Area-Law Fingerprint at global N=256
  - Across 4 UV spectral cutoffs tol in {1e-4, 0.8, 1.5, 2.5}, 24 nested interior diamonds per replicate (reps=6)
  - 5 Controls (MINK_2D, MINK_3D, MINK_4D, MINK_5D, KR_3LYR) vs 4 Emergent Paper-5 Champions!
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
sys.path.extend([C4_DIR, P0_DIR, G10_DIR, G10B_DIR, C3_DIR])

from run_g9_g11_phase0_screening_20261225 import gen_mink, gen_kr3
from run_g10_g11_macro_phase0_20261225 import inv_mm, layer_stats
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_g10b_round9c_clean_controls_20261225 import mat_to_past
from run_c3a_dimension_blind_audit_20261226 import prefix_mat
from run_c4a_kernelfree_6of6_n512_20261226 import (
    LIB, ALL_KEYS, eval_exact_24_c4, xray_c4, bulk_vs_boundary_r2
)
from run_c4c_hubble_and_cov44_uv_ir_thaw_20261226 import draw_cov44_uv_seeds, certify_poset_dim_le_2


def extract_submat_from_pq(N: int, mat: bytes, p: int, q: int) -> tuple[int, bytes, list[int]]:
    """Extract induced open Alexandrov interval I(p,q) = {x : p < x < q} as (M, sub_mat, vertex_list)."""
    row_p = mat[p * N:(p + 1) * N]
    verts = [x for x in range(p + 1, q) if row_p[x] and mat[x * N + q]]
    M = len(verts)
    sub = bytearray(M * M)
    for a in range(M):
        va = verts[a]
        base_va = va * N
        base_a = a * M
        for b in range(a + 1, M):
            if mat[base_va + verts[b]]:
                sub[base_a + b] = 1
    return M, bytes(sub), verts


def catalog_multiscale_n1024(N: int, mat: bytes, seed: int) -> tuple[dict, tuple | None, tuple | None]:
    """Catalog interior diamonds in [12, 220] across 5 volume bins + return largest (<=180) and median ([40,85])."""
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    max_out = 96
    out_p = (ctypes.c_int * max_out)()
    out_q = (ctypes.c_int * max_out)()
    out_M = (ctypes.c_int * max_out)()
    out_d = (ctypes.c_double * max_out)()
    n_found = LIB.catalog_diamonds_c4(N, arr, 12, 220, max_out, seed, out_p, out_q, out_M, out_d)

    bins = [(12, 20), (21, 36), (37, 64), (65, 112), (113, 220)]
    bin_vals = {f"{lo}_{hi}": [] for lo, hi in bins}
    best_max = None  # (M, p, q) with M <= 180
    best_med = None  # (abs(M - 60), M, p, q) with 40 <= M <= 85

    for idx in range(n_found):
        p = int(out_p[idx]); q = int(out_q[idx]); M = int(out_M[idx]); dm = float(out_d[idx])
        for lo, hi in bins:
            if lo <= M <= hi:
                bin_vals[f"{lo}_{hi}"].append(dm)
                break
        if M <= 180 and (best_max is None or M > best_max[0]):
            best_max = (M, p, q)
        if 40 <= M <= 85:
            dist = abs(M - 60)
            if best_med is None or dist < best_med[0]:
                best_med = (dist, M, p, q)

    # Also specifically probe [40, 85] if reservoir missed it
    if best_med is None:
        n2 = LIB.catalog_diamonds_c4(N, arr, 40, 85, 16, seed + 17, out_p, out_q, out_M, out_d)
        for idx in range(n2):
            p = int(out_p[idx]); q = int(out_q[idx]); M = int(out_M[idx])
            dist = abs(M - 60)
            if best_med is None or dist < best_med[0]:
                best_med = (dist, M, p, q)

    # Also specifically probe [20, 180] if largest in [12,220] was > 180
    if best_max is None:
        n3 = LIB.catalog_diamonds_c4(N, arr, 20, 180, 16, seed + 31, out_p, out_q, out_M, out_d)
        if n3 >= 1:
            best_max = (int(out_M[0]), int(out_p[0]), int(out_q[0]))

    d_max_item = None
    if best_max is not None:
        M, sub, _ = extract_submat_from_pq(N, mat, best_max[1], best_max[2])
        d_max_item = (M, sub)
    d_med_item = None
    if best_med is not None:
        M, sub, _ = extract_submat_from_pq(N, mat, best_med[2], best_med[3])
        d_med_item = (M, sub)

    return bin_vals, d_max_item, d_med_item


def run_n1024_model(name: str, cfg: dict, reps: int, seed_base: int, rng: random.Random,
                    seed_mats: list[bytes] | None = None) -> tuple[dict, list[bytes], float]:
    N_max = 1024
    scales = (32, 64, 128, 256, 384, 512, 768, 1024)
    mats = []
    c_traces = []
    t_s = time.time()

    for rep in range(reps):
        if cfg.get("ref_mink_d"):
            mats.append(gen_mink(cfg["ref_mink_d"], N_max, rng))
            c_traces.append(None)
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

    byN = {}
    hs = []
    mir = {}
    max_pur = 0.0
    mats_256 = []
    r2_256_dec = {"all": 0.0, "bulk": 0.0, "boundary": 0.0}
    r2_512_dec = {"all": 0.0, "bulk": 0.0, "boundary": 0.0}

    for idx_s, Ncur in enumerate(scales):
        r_sum = ir_sum = h_sum = k_sum = mf_sum = 0.0
        m_acc = {k: 0.0 for k in ALL_KEYS}
        for rep in range(reps):
            if cfg.get("ref_mink_d"):
                mat = mats[rep] if Ncur == N_max else gen_mink(cfg["ref_mink_d"], Ncur, rng)
            else:
                mat = mats[rep] if Ncur == N_max else prefix_mat(mats[rep], N_max, Ncur)
            if Ncur == 256:
                mats_256.append(mat)
                ra, rb, re = bulk_vs_boundary_r2(256, mat, 0.25)
                r2_256_dec["all"] += ra / reps
                r2_256_dec["bulk"] += rb / reps
                r2_256_dec["boundary"] += re / reps
            if Ncur == 512:
                ra, rb, re = bulk_vs_boundary_r2(512, mat, 0.25)
                r2_512_dec["all"] += ra / reps
                r2_512_dec["bulk"] += rb / reps
                r2_512_dec["boundary"] += re / reps
            fx = xray_c4(Ncur, mat, seed_base + 11000 + Ncur * 17 + rep)
            r_sum += fx["rho"]; ir_sum += fx["ir50_d_MM"]
            h_sum += fx["h"]; k_sum += fx["k_in"]; mf_sum += fx["min_frac"]
            if Ncur in (96, 256):
                m24, pur = eval_exact_24_c4(Ncur, mat, seed_base + 50000 + Ncur * 100 + rep)
                max_pur = max(max_pur, pur)
                for kk, vv in m24.items():
                    m_acc[kk] += vv
        dcur = inv_mm(r_sum / reps)
        hs.append(h_sum / reps)
        entry = {
            "d_MM": round(dcur, 3), "ir50_d_MM": round(ir_sum / reps, 3),
            "h": round(h_sum / reps, 2), "k_in": round(k_sum / reps, 2),
            "min_frac": round(mf_sum / reps, 3),
        }
        if c_traces[0] is not None:
            entry["c_mean"] = round(sum(ct[idx_s] for ct in c_traces) / reps, 4)
        byN[f"N{Ncur}"] = entry
        if Ncur in (96, 256):
            mir[f"N{Ncur}"] = {kk: round(vv / reps, 4) for kk, vv in m_acc.items()}

    # N=1024 Multiscale Diamond Catalog + Super-Diamonds I_max / I_med
    bin_acc = {k: [] for k in ("12_20", "21_36", "37_64", "65_112", "113_220")}
    imax_rows, imed_rows = [], []
    for rep in range(reps):
        bvals, d_max, d_med = catalog_multiscale_n1024(N_max, mats[rep], seed_base + 77000 + rep * 37)
        for bk, vl in bvals.items():
            bin_acc[bk].extend(vl)
        for tag, item, bucket in (("max", d_max, imax_rows), ("med", d_med, imed_rows)):
            if item is None:
                continue
            M, sub = item
            xr = structural_xray(M, sub)
            if M > 128:
                fut_sub = [0] * M
                for ii in range(M):
                    row_ii = ii * M
                    for jj in range(ii + 1, M):
                        if sub[row_ii + jj]:
                            fut_sub[ii] |= (1 << jj)
                is_2d_sub, _ = certify_poset_dim_le_2(M, fut_sub)
                dim3_flag = not is_2d_sub
            else:
                dim3_flag = bool(xr["dim_ge_3"])
            h_d, _, _ = layer_stats(M, sub)
            m24, pur = eval_exact_24_c4(M, sub, seed_base + 88000 + rep * 2 + (0 if tag == "max" else 1))
            max_pur = max(max_pur, pur)
            bucket.append({
                "M": M, "d_MM": xr["d_MM"], "h": h_d,
                "dim3": dim3_flag,
                "hb": m24["hom_bias"], "r2": m24["R2_bd4_025"],
                "see_r": m24["SEE_C_rand50_perN"], "see_m": m24["SEE_C_mid50_perN"],
            })

    def agg_d(b):
        if not b:
            return {"n_valid": 0}
        ks = ["M", "d_MM", "h", "hb", "r2", "see_r", "see_m"]
        s = {k: round(sum(x[k] for x in b) / len(b), 4) for k in ks}
        s["n_valid"] = len(b)
        s["dim_ge_3"] = f"{sum(1 for x in b if x['dim3'])}/{len(b)}"
        return s

    multiscale = {}
    for bk, vl in bin_acc.items():
        if vl:
            multiscale[bk] = {"n": len(vl), "d_MM": round(sum(vl) / len(vl), 3)}
        else:
            multiscale[bk] = {"n": 0, "d_MM": None}

    alp_1024 = math.log(hs[-1] / max(1e-6, hs[0])) / math.log(1024.0 / 32.0)
    drift_64_1024 = round(byN["N1024"]["d_MM"] - byN["N64"]["d_MM"], 3)
    drift_256_1024 = round(byN["N1024"]["d_MM"] - byN["N256"]["d_MM"], 3)

    byN["mirror"] = mir
    byN["r2_256_decomp"] = {k: round(v, 4) for k, v in r2_256_dec.items()}
    byN["r2_512_decomp"] = {k: round(v, 4) for k, v in r2_512_dec.items()}
    byN["alpha_32_1024"] = round(alp_1024, 3)
    byN["drift_64_1024"] = drift_64_1024
    byN["drift_256_1024"] = drift_256_1024
    byN["n1024_multiscale_d_MM"] = multiscale
    byN["n1024_I_max"] = agg_d(imax_rows)
    byN["n1024_I_med"] = agg_d(imed_rows)

    mx = byN["n1024_I_max"]; md = byN["n1024_I_med"]
    c_str = f" c(64->512->1024)={byN['N64']['c_mean']:.3f}->{byN['N512']['c_mean']:.3f}->{byN['N1024']['c_mean']:.3f}" if "c_mean" in byN["N1024"] else ""
    mx_s = f"{mx['n_valid']}/{reps} M={mx['M']:.0f} d={mx['d_MM']:.2f} r2={mx['r2']:.3f} SEEm={mx['see_m']:.4f} d3={mx['dim_ge_3']}" if mx["n_valid"] else "NONE"
    md_s = f"{md['n_valid']}/{reps} M={md['M']:.0f} d={md['d_MM']:.2f}" if md["n_valid"] else "NONE"
    print(f"  [{name:28s}] d(32->256->512->1024)={byN['N32']['d_MM']:.2f}->{byN['N256']['d_MM']:.2f}->{byN['N512']['d_MM']:.2f}->{byN['N1024']['d_MM']:.2f} "
          f"(dr64={drift_64_1024:+.2f}) alp={alp_1024:.3f}{c_str} | {time.time()-t_s:.1f}s")
    print(f"    N256 R2={mir['N256']['R2_bd4_025']:.3f}(bulk={r2_256_dec['bulk']:.3f}) | N512 R2={r2_512_dec['all']:.3f}(bulk={r2_512_dec['bulk']:.3f}) | N1024 I_max: {mx_s} | I_med: {md_s}")
    ms_str = ", ".join(f"{k}:{v['d_MM']:.2f}({v['n']})" for k, v in multiscale.items() if v["n"] > 0)
    print(f"    Multiscale d_MM(M): {ms_str}")
    return byN, mats_256, max_pur


def eval_area_law_ensemble(name: str, mats_256: list[bytes], tols: tuple[float, ...], seed_base: int) -> tuple[dict, float]:
    """NEW Mirror #7: Sorkin-Yazdi UV-truncated Entanglement Area-Law scaling across nested diamonds at N=256."""
    N = 256
    reps = len(mats_256)
    out_by_tol = {}
    max_pur_strict = 0.0

    # Pre-select up to 24 nested interior diamonds (M in [12, 110]) per replicate
    rep_subs = []
    for rep in range(reps):
        mat = mats_256[rep]
        arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
        max_out = 24
        out_p = (ctypes.c_int * max_out)()
        out_q = (ctypes.c_int * max_out)()
        out_M = (ctypes.c_int * max_out)()
        out_d = (ctypes.c_double * max_out)()
        n_found = LIB.catalog_diamonds_c4(N, arr, 12, 110, max_out, seed_base + rep * 97, out_p, out_q, out_M, out_d)
        sub_flat, sub_offsets, sub_lens = [], [], []
        for idx in range(n_found):
            M, _, verts = extract_submat_from_pq(N, mat, int(out_p[idx]), int(out_q[idx]))
            if M >= 12:
                sub_offsets.append(len(sub_flat))
                sub_lens.append(M)
                sub_flat.extend(verts)
        rep_subs.append((arr, sub_flat, sub_offsets, sub_lens))

    for tol in tols:
        pts_M, pts_S, rfs = [], [], []
        for rep in range(reps):
            arr, sub_flat, sub_offsets, sub_lens = rep_subs[rep]
            ns = len(sub_lens)
            if ns == 0:
                continue
            c_flat = (ctypes.c_int * len(sub_flat))(*sub_flat)
            c_off = (ctypes.c_int * ns)(*sub_offsets)
            c_len = (ctypes.c_int * ns)(*sub_lens)
            c_see = (ctypes.c_double * ns)()
            c_pur = ctypes.c_double(0.0)
            c_rf = ctypes.c_double(0.0)
            LIB.eval_sorkin_area_law_c4(
                N, arr, c_flat, c_off, c_len, ns,
                tol, max(1e-4, 0.5 * tol) if tol > 1e-3 else 1e-4,
                c_see, ctypes.byref(c_pur), ctypes.byref(c_rf),
            )
            if tol <= 1e-3:
                pur = float(c_pur.value)
                assert pur < 1e-4, f"Mirror #7 strict purity failed for {name}: {pur}"
                max_pur_strict = max(max_pur_strict, pur)
            rfs.append(float(c_rf.value))
            for idx in range(ns):
                sv = float(c_see[idx])
                if sv > 1e-4:
                    pts_M.append(float(sub_lens[idx]))
                    pts_S.append(sv)

        n_pts = len(pts_M)
        if n_pts >= 4:
            xs = [math.log(m) for m in pts_M]
            ys = [math.log(s) for s in pts_S]
            mx = sum(xs) / n_pts
            my = sum(ys) / n_pts
            sxx = sum((x - mx) ** 2 for x in xs)
            sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
            syy = sum((y - my) ** 2 for y in ys)
            eta = sxy / sxx if sxx > 1e-12 else 0.0
            r2 = (sxy * sxy) / (sxx * syy) if (sxx > 1e-12 and syy > 1e-12) else 0.0
            mean_s = sum(pts_S) / n_pts
            mean_sm = sum(s / m for s, m in zip(pts_S, pts_M)) / n_pts
            out_by_tol[f"tol_{tol}"] = {
                "n_pts": n_pts,
                "eta": round(eta, 4),
                "R2_loglog": round(r2, 4),
                "mean_S": round(mean_s, 4),
                "mean_S_per_M": round(mean_sm, 4),
                "rank_frac": round(sum(rfs) / len(rfs), 4) if rfs else 0.0,
            }
        else:
            out_by_tol[f"tol_{tol}"] = {
                "n_pts": n_pts, "eta": None, "R2_loglog": None,
                "mean_S": 0.0, "mean_S_per_M": 0.0,
                "rank_frac": round(sum(rfs) / len(rfs), 4) if rfs else 0.0,
            }

    row_s = " | ".join(
        f"t={tol}: <S>={out_by_tol[f'tol_{tol}']['mean_S']:.2f} eta={out_by_tol[f'tol_{tol}']['eta'] if out_by_tol[f'tol_{tol}']['eta'] is not None else -1:.2f} (n={out_by_tol[f'tol_{tol}']['n_pts']})"
        for tol in tols
    )
    print(f"  [AREA-LAW {name:24s}] {row_s}")
    return out_by_tol, max_pur_strict


def _d1_worker(args):
    name, smats, cfg, reps, seed_base, rng_seed = args
    rng_local = random.Random(rng_seed)
    res, m256, pur = run_n1024_model(name, cfg, reps, seed_base, rng_local, seed_mats=smats)
    return name, res, m256, pur


def main():
    from concurrent.futures import ProcessPoolExecutor
    t0 = time.time()
    rng = random.Random(20264401)
    reps = 6
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6}

    # Draw 6 Paper-1 Cov(4,4) UV seeds for N=1024 thaw!
    cov44_seeds_6, cov44_meta_6 = draw_cov44_uv_seeds(reps, N_seed=32, seed_base=20269951)
    print(f"==================== TRACK C-4D BLOCK D1: N=32->1024 CONTINUUM SCALING (32x VOLUME, reps={reps}) ====================")
    print(f"  [Cov(4,4) N=32 UV Seeds (reps={reps})] d_MM={cov44_meta_6['mean_d_MM']:.3f}, Golumbic dim>=3={cov44_meta_6['golumbic_dim_ge_3']}")

    d1_specs = [
        ("REF_MINK4D_N1024",           None, {"ref_mink_d": 4}),
        ("BD4_HYBCS_025_050_c045_N1024", None, {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 8, "c0": 0.45,
                                                "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                                                "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("BD4_HYBCS_025_050_c100_N1024", None, {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 8, "c0": 1.00,
                                                "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                                                "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("BD4_HYBCS_025_050_c140_N1024", None, {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 8, "c0": 1.40,
                                                "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                                                "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("BD4_HYB_R10_c100_N1024",     None, {**BASE, "mode": 0, "fixed_d": 4, "rg_mode": 1, "c0": 1.00,
                                              "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                                              "k_rho": 0.020, "k_r": 0.010, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("KF_SYM_PJ055_f20_h22_N1024", None, {**BASE, "mode": 9, "w1": 0.055, "w2": 2.0, "rg_mode": 0, "c0": 0.73,
                                              "beta_hom": 22.0, "beta_r2": 24.0}),
        ("HUB_345_45_HYBCS_N1024",     None, {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 3.45, "gamma_p": 4.5,
                                              "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                                              "k_rho": 0.020, "k_r": -0.045, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("THAW_COV44_TO_KF_N1024",     cov44_seeds_6, {**BASE, "mode": 9, "w1": 0.055, "w2": 2.0, "rg_mode": 0, "c0": 0.73,
                                                       "beta_hom": 22.0, "beta_r2": 24.0}),
    ]

    # Schedule longest two pure-order jobs first so both CPU cores stay balanced (~380s total)
    jobs = []
    for idx, (name, smats, cfg) in enumerate(d1_specs):
        jobs.append((name, smats, cfg, reps, 940000 + (idx + 1) * 10000, 20264401 + idx * 1009))
    order_run = [5, 7, 1, 2, 3, 4, 6, 0]
    ordered_jobs = [jobs[i] for i in order_run]

    d1_raw = {}
    saved_256 = {}
    max_pur = 0.0
    with ProcessPoolExecutor(max_workers=2) as pool:
        for name, res, m256, pur in pool.map(_d1_worker, ordered_jobs):
            max_pur = max(max_pur, pur)
            d1_raw[name] = res
            saved_256[name] = m256
    d1_results = {name: d1_raw[name] for name, _, _ in d1_specs}

    # N=1024 basin contraction summary for HYBCS_025_050 across c0 in {0.45, 1.00, 1.40}
    c1024_vals = [
        d1_results["BD4_HYBCS_025_050_c045_N1024"]["N1024"]["c_mean"],
        d1_results["BD4_HYBCS_025_050_c100_N1024"]["N1024"]["c_mean"],
        d1_results["BD4_HYBCS_025_050_c140_N1024"]["N1024"]["c_mean"],
    ]
    d1024_vals = [
        d1_results["BD4_HYBCS_025_050_c045_N1024"]["N1024"]["d_MM"],
        d1_results["BD4_HYBCS_025_050_c100_N1024"]["N1024"]["d_MM"],
        d1_results["BD4_HYBCS_025_050_c140_N1024"]["N1024"]["d_MM"],
    ]
    n1024_basin = {
        "c0_grid": [0.45, 1.00, 1.40],
        "c_at_N1024": c1024_vals,
        "c_spread_N1024": round(max(c1024_vals) - min(c1024_vals), 4),
        "c_contraction_factor": round((1.40 - 0.45) / max(1e-6, max(c1024_vals) - min(c1024_vals)), 2),
        "c_min_over_floor": round(min(c1024_vals) / 0.02, 1),
        "d_at_N1024": d1024_vals,
        "d_spread_N1024": round(max(d1024_vals) - min(d1024_vals), 3),
    }
    print(f"  [N=1024 UNCLAMPED BASIN SUMMARY] c(1024)={c1024_vals} (spread={n1024_basin['c_spread_N1024']:.4f}, "
          f"contraction={n1024_basin['c_contraction_factor']}x, {n1024_basin['c_min_over_floor']}x above floor), "
          f"d(1024)={d1024_vals} (spread={n1024_basin['d_spread_N1024']:.3f})")

    # ---------------- BLOCK D2: Mirror #7 Sorkin-Yazdi UV-Truncated Area-Law Fingerprint ----------------
    print(f"\n==================== TRACK C-4D BLOCK D2: MIRROR #7 SORKIN-YAZDI AREA-LAW FINGERPRINT (N=256, reps={reps}) ====================")
    tols = (1e-4, 0.8, 1.5, 2.5)
    ctrl_ensembles = [
        ("MINK_2D",  [gen_mink(2, 256, rng) for _ in range(reps)]),
        ("MINK_3D",  [gen_mink(3, 256, rng) for _ in range(reps)]),
        ("MINK_4D",  saved_256["REF_MINK4D_N1024"]),
        ("MINK_5D",  [gen_mink(5, 256, rng) for _ in range(reps)]),
        ("KR_3LYR",  [gen_kr3(256, rng) for _ in range(reps)]),
        ("BD4_HYBCS_025_050",     saved_256["BD4_HYBCS_025_050_c100_N1024"]),
        ("KF_SYM_PJ055_f20_h22",  saved_256["KF_SYM_PJ055_f20_h22_N1024"]),
        ("HUB_345_45_HYBCS",      saved_256["HUB_345_45_HYBCS_N1024"]),
        ("THAW_COV44_TO_KF",      saved_256["THAW_COV44_TO_KF_N1024"]),
    ]

    d2_results = {}
    for idx_e, (ename, emats) in enumerate(ctrl_ensembles):
        res_al, pur_al = eval_area_law_ensemble(ename, emats, tols, 960000 + idx_e * 1000)
        max_pur = max(max_pur, pur_al)
        d2_results[ename] = res_al

    # Compute normalized 8D fingerprint vector [mean_S(t), eta(t)]_{t in tols} distances to MINK_2D..5D
    def vec_al(d_obj):
        v = []
        for t in tols:
            row = d_obj[f"tol_{t}"]
            if row["eta"] is None:
                return None
            v.extend([row["mean_S"], row["eta"]])
        return v

    # Feature scales across the 4 Minkowski controls
    ref_names = ("MINK_2D", "MINK_3D", "MINK_4D", "MINK_5D")
    ref_vecs = {rn: vec_al(d2_results[rn]) for rn in ref_names}
    scales_f = []
    for k in range(2 * len(tols)):
        vals = [ref_vecs[rn][k] for rn in ref_names if ref_vecs[rn] is not None]
        sd = max(0.15, (max(vals) - min(vals)) / 2.0) if vals else 1.0
        scales_f.append(sd)

    d2_distances = {}
    for ename in ("BD4_HYBCS_025_050", "KF_SYM_PJ055_f20_h22", "HUB_345_45_HYBCS", "THAW_COV44_TO_KF"):
        ve = vec_al(d2_results[ename])
        dists = {}
        for rn in ref_names:
            vr = ref_vecs[rn]
            if ve is not None and vr is not None:
                dists[rn] = round(math.sqrt(sum(((ve[k] - vr[k]) / scales_f[k]) ** 2 for k in range(len(ve))) / len(ve)), 3)
            else:
                dists[rn] = None
        nearest = min((k for k, v in dists.items() if v is not None), key=lambda k: dists[k])
        d2_distances[ename] = {"distances": dists, "nearest_manifold": nearest}
        print(f"  [MIRROR #7 NEAREST] {ename:24s} -> {nearest} | dists={dists}")

    payload = {
        "module": "C4D_N1024_Scaling_And_SorkinYazdi_AreaLaw_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "block_d1_cov44_seeds": cov44_meta_6,
        "block_d1_n1024_scaling": d1_results,
        "block_d1_n1024_unclamped_basin": n1024_basin,
        "block_d2_tols": list(tols),
        "block_d2_area_law": d2_results,
        "block_d2_fingerprint_distances": d2_distances,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C4_DIR, "c4d_n1024_scaling_and_area_law_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-4D COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
