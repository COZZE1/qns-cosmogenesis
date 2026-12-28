#!/usr/bin/env python3
"""Cosmogenesis Phase 3 — Track C-3B:
100%-Unbounded N=512 Continuum Scaling Torture Test (with Global N=256 Exact SJ Mirror +
N=512 Super-Macroscopic Interior-Diamond Fourth-Wall X-Ray up to M=128) AND
Isolated d=4.0 Point Attractor Audit across 3.1x Initial Couplings c0 in {0.45, 1.00, 1.40}!

Directly tests:
  Block B1 (N = 32 -> 512, 8 reps, 16x volume span):
    - Exact flat REF_MINK4D_N512 control (global Mirror at N=96, 128, 256 + N=512 I_max/I_med!)
    - Round 10B static (W13_BD4_STAT_c073) & hybrid (W13_BD4_HYB_c100) pushed to N=512
    - NEW 100% Dimension-Blind 6/6 Champions (ADAPT_c073_h24_m35 & ADAPT_HYB_c100_h24) at N=512
    - NEW 100% Kernel-Free Pure-Order (KF_MONO20_PJ04, ZERO BD_d!) at N=512
    - NEW Zero-gamma Hubble Proper-Time Dilution (BD4_HUBBLE_16_10 & ADAPT_HUBBLE_16_10) at N=512
  Block B2 (Isolated Point Attractor Test across c0 in {0.45, 1.00, 1.40} up to N=512, 6 reps):
    - Compares Round 10 HYB vs Pure Signed-Curvature Feedback (+/-) vs Multiscale Cross-Scale
      RG Lock (+/-) vs Debiased Hybrid, measuring exact attractor contraction Delta_c(512)
      and Delta_d(512)!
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

C3_DIR = os.path.dirname(os.path.abspath(__file__))
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
G10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10_g11_macro_frontier_20261225"
G10B_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g10b_transverse_reconvergence_20261225"
sys.path.extend([P0_DIR, G10_DIR, G10B_DIR, C3_DIR])

from run_g9_g11_phase0_screening_20261225 import gen_mink, KEYS_G9, KEYS_G11
from run_g10_g11_macro_phase0_20261225 import inv_mm, layer_stats, ir_rho_thin
from run_g10b_round8_referee_torture_audit_20261225 import structural_xray
from run_g10b_round9c_clean_controls_20261225 import mat_to_past
from run_c3a_dimension_blind_audit_20261226 import LIB, prefix_mat

ALL_KEYS = KEYS_G9 + KEYS_G11


def eval_exact_24_c3(N: int, mat: bytes, seed: int) -> tuple[dict, float]:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    out = (ctypes.c_double * 25)()
    LIB.evaluate_poset_c3(N, arr, seed, out)
    pur = float(out[24])
    assert pur < 1e-4, f"Non-zero SJ purity: {pur}"
    return {ALL_KEYS[i]: float(out[i]) for i in range(24)}, pur


def fast_xray_n512(N: int, mat: bytes, rng: random.Random) -> dict:
    """Fast O(N^2) bitmask structural X-ray for N up to 512 (no O(N^3) Golumbic)."""
    past = [0] * N
    fut = [0] * N
    tot_pairs = 0
    for i in range(N):
        row = i * N
        for j in range(i + 1, N):
            if mat[row + j]:
                past[j] |= (1 << i)
                fut[i] |= (1 << j)
                tot_pairs += 1
    rho = 2.0 * tot_pairs / (N * (N - 1))
    d_mm = inv_mm(rho)

    # Longest chain height
    dp = [1] * N
    for j in range(N):
        pj = past[j]
        best = 0
        m = pj
        while m:
            lb = m & -m
            x = lb.bit_length() - 1
            m ^= lb
            if dp[x] > best:
                best = dp[x]
        dp[j] = best + 1
    h = max(dp)

    # Links, max_in, max_out, min_frac
    links = 0
    max_in = 0
    max_out = 0
    n_min = 0
    for j in range(N):
        pj = past[j]
        if pj == 0:
            n_min += 1
        in_j = 0
        m = pj
        while m:
            lb = m & -m
            x = lb.bit_length() - 1
            m ^= lb
            if (fut[x] & pj) == 0:
                in_j += 1
        links += in_j
        if in_j > max_in:
            max_in = in_j
    for i in range(N):
        fi = fut[i]
        out_i = 0
        m = fi
        while m:
            lb = m & -m
            y = lb.bit_length() - 1
            m ^= lb
            if (fi & past[y]) == 0:
                out_i += 1
        if out_i > max_out:
            max_out = out_i

    # 50% thinning IR dimension
    k50 = N // 2
    sub = sorted(rng.sample(range(N), k50))
    sp = 0
    for a in range(k50):
        ra = sub[a] * N
        for b in range(a + 1, k50):
            sp += mat[ra + sub[b]]
    ir50_d = inv_mm(2.0 * sp / (k50 * (k50 - 1)))

    return {
        "rho": rho, "d_MM": d_mm, "ir50_d_MM": ir50_d,
        "h": h, "k_in": links / float(N),
        "max_in": max_in, "max_out": max_out,
        "min_frac": n_min / float(N),
    }


def extract_diamonds_scaled(past: list[int], N: int, max_cap: int, med_lo: int, med_hi: int,
                            rng: random.Random) -> tuple[tuple[int, bytes] | None, tuple[int, bytes] | None]:
    fut = [0] * N
    for j in range(N):
        m = past[j]
        while m:
            lb = m & -m
            fut[lb.bit_length() - 1] |= (1 << j)
            m ^= lb
    best_mask = 0
    best_sz = 0
    med_masks = []
    for q in range(N - 1, -1, -1):
        pq = past[q]
        if pq.bit_count() < med_lo:
            continue
        m = pq
        while m:
            lb = m & -m
            p = lb.bit_length() - 1
            m ^= lb
            iv = fut[p] & pq
            sz = iv.bit_count()
            if best_sz < sz <= max_cap:
                best_sz = sz
                best_mask = iv
            if med_lo <= sz <= med_hi:
                med_masks.append(iv)

    def mask_to_sub(mask: int) -> tuple[int, bytes]:
        verts = []
        mm = mask
        while mm:
            lb = mm & -mm
            verts.append(lb.bit_length() - 1)
            mm ^= lb
        M = len(verts)
        sub = bytearray(M * M)
        for a in range(M):
            va = verts[a]
            for b in range(a + 1, M):
                if (past[verts[b]] >> va) & 1:
                    sub[a * M + b] = 1
        return M, bytes(sub)

    d_max = mask_to_sub(best_mask) if best_sz >= med_lo else None
    d_med = mask_to_sub(rng.choice(med_masks)) if med_masks else None
    return d_max, d_med


def run_n512_full(name: str, cfg: dict, reps: int, seed_base: int, rng: random.Random,
                  do_n256_mirror: bool = True) -> tuple[dict, float]:
    N_max = 512
    scales = (32, 64, 96, 128, 192, 256, 384, 512)
    mats = []
    c_traces = []
    t_s = time.time()

    for rep in range(reps):
        if cfg.get("ref_mink_d"):
            mats.append(gen_mink(cfg["ref_mink_d"], N_max, rng))
            c_traces.append(None)
            continue
        out_m = (ctypes.c_uint8 * (N_max * N_max))()
        c_tr = (ctypes.c_double * N_max)()
        wd = (ctypes.c_int * 7)()
        LIB.grow_c3_trajectory(
            N_max, 0, None,
            cfg["mode"], cfg.get("fixed_d", 4), cfg.get("pmin_mode", 0), cfg.get("rg_mode", 0),
            cfg.get("c0", 0.73), cfg.get("k_rho", 0.0), cfg.get("k_r", 0.0),
            cfg.get("vol_pow", 2.0), cfg.get("macro_w", 2.5), cfg.get("K_cand", 16),
            cfg.get("p0", 0.95), cfg.get("gamma_p", 0.20), cfg.get("eta", 0.6),
            cfg.get("beta_hom", 18.0), cfg.get("beta_r2", 6.0),
            seed_base + rep * 1009,
            out_m, c_tr, wd,
        )
        mats.append(bytes(out_m))
        c_traces.append([float(c_tr[sc - 1]) for sc in scales])

    byN = {}
    ds, hs, kins, cs_avg = [], [], [], []
    mir = {}
    d3 = {96: 0, 128: 0}
    max_pur = 0.0
    mirror_scales = (96, 128, 256) if do_n256_mirror else (96, 128)

    for idx_s, Ncur in enumerate(scales):
        r_sum = ir_sum = h_sum = k_sum = mf_sum = 0.0
        m_acc = {k: 0.0 for k in ALL_KEYS}
        for rep in range(reps):
            mat = prefix_mat(mats[rep], N_max, Ncur) if not cfg.get("ref_mink_d") else (mats[rep] if Ncur == N_max else gen_mink(cfg["ref_mink_d"], Ncur, rng))
            if Ncur <= 128:
                xr = structural_xray(Ncur, mat)
                h, _, _ = layer_stats(Ncur, mat)
                r_sum += xr["rho"]
                ir_sum += ir_rho_thin(Ncur, mat, rng)
                h_sum += h
                k_sum += xr["k_in"]
                if Ncur in (96, 128) and xr["dim_ge_3"]:
                    d3[Ncur] += 1
                # minimal frac
                nmin = sum(1 for j in range(Ncur) if not any(mat[i * Ncur + j] for i in range(j)))
                mf_sum += nmin / float(Ncur)
            else:
                fx = fast_xray_n512(Ncur, mat, rng)
                r_sum += fx["rho"]
                ir_sum += (2.0 * 0.0 + fx["ir50_d_MM"])  # store d directly below
                h_sum += fx["h"]
                k_sum += fx["k_in"]
                mf_sum += fx["min_frac"]
            if Ncur in mirror_scales:
                m24, pur = eval_exact_24_c3(Ncur, mat, seed_base + 50000 + Ncur * 100 + rep)
                max_pur = max(max_pur, pur)
                for kk, vv in m24.items():
                    m_acc[kk] += vv
        dcur = inv_mm(r_sum / reps)
        ird = inv_mm(ir_sum / reps) if Ncur <= 128 else (ir_sum / reps)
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

    # Fourth-Wall Interior-Diamond X-Ray at BOTH N=256 (M<=80, med 20..45) AND N=512 (M<=128, med 30..65)!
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
                m24, pur = eval_exact_24_c3(M, sub, seed_base + 90000 + N_fw * 10 + rep * 2 + (0 if tag == "max" else 1))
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
    # Strict N=512 Super-Mirror 6/6 Gates (extended to N=512!)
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
    byN["dim_ge_3"] = {"N96": f"{d3[96]}/{reps}", "N128": f"{d3[128]}/{reps}"}
    byN["alpha_32_512"] = round(alp_512, 3)
    byN["drift_64_256"] = drift_64_256
    byN["drift_64_512"] = drift_64_512
    byN["drift_256_512"] = drift_256_512
    byN["fourth_wall"] = fw_out
    byN["gates_6_N512"] = {
        "G1_512": g1_512, "G2_512": g2_512, "G3": g3_512,
        "G4": g4_512, "G5": g5_512, "G6_FW512": g6_512, "total": tot6_512
    }

    m96 = mir["N96"]
    m256_s = f" | N256: hb={mir['N256']['hom_bias']:.3f} R2={mir['N256']['R2_bd4_025']:.3f} SEE_r/m={mir['N256']['SEE_C_rand50_perN']:.4f}/{mir['N256']['SEE_C_mid50_perN']:.4f}" if "N256" in mir else ""
    mx5_s = f"{smx5['n_valid']}/{reps} M={smx5['M']:.0f} d={smx5['d_MM']:.2f} h={smx5['h']:.1f} io={smx5['in_out']:.2f}x SEEr/m={smx5['see_r']:.4f}/{smx5['see_m']:.4f} d3={smx5['dim_ge_3']}" if smx5["n_valid"] else "NONE"
    md5_s = f"{smd5['n_valid']}/{reps} M={smd5['M']:.0f} d={smd5['d_MM']:.2f} SEEr/m={smd5['see_r']:.4f}/{smd5['see_m']:.4f}" if smd5["n_valid"] else "NONE"
    print(f"\n  [{name:26s}] G6_N512={tot6_512}/6 | drift(64->512)={drift_64_512:+.2f} (256->512={drift_256_512:+.2f}) | alp={alp_512:.3f} | {time.time()-t_s:.1f}s")
    if cs_avg:
        print(f"    c(32..512) = {cs_avg}")
    print(f"    d(32..512) = {ds} | h={hs} | k_in={kins}")
    print(f"    N96 : hb={m96['hom_bias']:.3f} R2={m96['R2_bd4_025']:.3f} SEE_r/m={m96['SEE_C_rand50_perN']:.4f}/{m96['SEE_C_mid50_perN']:.4f} d3={d3[96]}/{reps}{m256_s}")
    print(f"    N512 I_max : {mx5_s}")
    print(f"    N512 I_med : {md5_s}")
    return byN, max_pur


def main():
    t0 = time.time()
    rng = random.Random(20263201)
    S_BASE = {"mode": 0, "fixed_d": 4, "pmin_mode": 0, "rg_mode": 0, "c0": 0.73, "vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "p0": 0.95, "gamma_p": 0.20, "eta": 0.6, "beta_hom": 18.0, "beta_r2": 6.0}
    H_BASE = {**S_BASE, "rg_mode": 1, "c0": 1.00, "k_rho": 0.025, "k_r": 0.012}

    print("==================== BLOCK B1: N=512 CONTINUUM SCALING TORTURE TEST (reps=8, m_cap=inf) ====================")
    b1_models = [
        ("REF_MINK4D_N512",         {"ref_mink_d": 4}),
        ("W13_BD4_STAT_c073_N512",  {**S_BASE}),
        ("W13_BD4_HYB_c100_N512",   {**H_BASE}),
        ("ADAPT_DIMBLIND_c073_N512",{**S_BASE, "mode": 1, "c0": 0.73, "beta_hom": 24.0, "macro_w": 3.5}),
        ("ADAPT_DIMBLIND_HYB_N512", {**H_BASE, "mode": 1, "c0": 1.00, "beta_hom": 24.0, "macro_w": 3.5}),
        ("KF_MONO20_PJ04_N512",     {**S_BASE, "mode": 8, "fixed_d": 2, "beta_r2": 20.0}),
        ("BD4_HUBBLE_16_10_N512",   {**S_BASE, "pmin_mode": 3, "p0": 1.6, "gamma_p": 1.0}),
        ("ADAPT_HUBBLE_16_10_N512", {**S_BASE, "mode": 1, "c0": 0.78, "pmin_mode": 3, "p0": 1.6, "gamma_p": 1.0, "beta_hom": 24.0, "macro_w": 3.5}),
    ]
    b1_out = {}
    max_pur = 0.0
    seed_ctr = 800000
    for name, cfg in b1_models:
        seed_ctr += 10000
        res, pur = run_n512_full(name, cfg, 8, seed_ctr, rng, do_n256_mirror=True)
        max_pur = max(max_pur, pur)
        b1_out[name] = res

    print("\n==================== BLOCK B2: ISOLATED POINT ATTRACTOR TEST UP TO N=512 (c0 in {0.45, 1.00, 1.40}, reps=6) ====================")
    # Fast attractor contraction sweep: compare 5 RG laws across 3.1x initial c0!
    rg_laws = [
        ("LAW1_HYB_R10",       {"rg_mode": 1, "k_rho": 0.025, "k_r": 0.012}),
        ("LAW2_CURV_POS",      {"rg_mode": 3, "k_rho": 0.000, "k_r": 0.025}),
        ("LAW3_CURV_NEG",      {"rg_mode": 3, "k_rho": 0.000, "k_r": -0.025}),
        ("LAW4_MSCALE_POS",    {"rg_mode": 4, "k_rho": 0.000, "k_r": 0.030}),
        ("LAW5_MSCALE_NEG",    {"rg_mode": 4, "k_rho": 0.000, "k_r": -0.030}),
        ("LAW6_DEBIASED_NEG",  {"rg_mode": 2, "k_rho": 0.020, "k_r": -0.025}),
    ]
    b2_out = {}
    for lname, lparams in rg_laws:
        print(f"\n--- {lname} ({lparams}) ---")
        b2_out[lname] = {}
        d512s, c512s = {}, {}
        for c0 in (0.45, 1.00, 1.40):
            seed_ctr += 10000
            cname = f"{lname}_c{int(round(c0*100)):03d}"
            cfg = {**S_BASE, **lparams, "c0": c0}
            res, pur = run_n512_full(cname, cfg, 6, seed_ctr, rng, do_n256_mirror=False)
            max_pur = max(max_pur, pur)
            b2_out[lname][f"c{int(round(c0*100)):03d}"] = res
            d512s[c0] = res["N512"]["d_MM"]
            c512s[c0] = res["N512"].get("c_mean", c0)
        spread_d = round(max(d512s.values()) - min(d512s.values()), 3)
        spread_c = round(max(c512s.values()) - min(c512s.values()), 3)
        b2_out[lname]["summary"] = {
            "d512_by_c0": {str(k): v for k, v in d512s.items()},
            "c512_by_c0": {str(k): v for k, v in c512s.items()},
            "spread_d512": spread_d,
            "spread_c512": spread_c,
        }
        print(f"  >>> {lname} ATTRACTOR SUMMARY @ N=512: d512={d512s} (spread={spread_d:.3f}) | c512={c512s} (spread={spread_c:.3f})")

    payload = {
        "module": "C3B_N512_Continuum_Scaling_And_Isolated_Attractor_Audit_V1",
        "date": "2026-12-26",
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "block_B1_N512_scaling": b1_out,
        "block_B2_isolated_attractor": b2_out,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C3_DIR, "c3b_n512_scaling_and_attractor_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-3B COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
