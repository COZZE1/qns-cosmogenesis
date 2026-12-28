#!/usr/bin/env python3
"""Track C-14A (Cosmogenesis Paper 15 / Phase 14):
Structural Obstruction #14 Diagnosis (BD4 5-Lobe Decomposition & Continuum Volume-Covariant
Link-Fraction Scaling Law) and Pure-Order Volume-Covariant Band-Stabilized CSRG (VCSRG44).

Block A1:
  * 3/3 0-bit backward compatibility vs LIB13_ORIG (CSRG41, DYAD42, LF37 under MSHYB_G35)
  * VCSRG44 checkpoint split exactness (140 -> 256, 0-bit identical mat/trace/gate/dloc)
  * Two-field matter_mode=3 -> 1 exact reduction & online==offline verification under VCSRG44
  * Obstruction #14 forensic diagnosis:
      (i) Exact BD4 lobe decomposition on flat M^4 @4096 vs saved C-13D S978 & U2 (@4096/@8192)
     (ii) Exact continuum volume-covariant link-fraction scaling law f0 / f0_pred(V) across
          flat M^2..M^5 (N=512..2048) vs saved C-13D S978 & U2 (N=512..8192)
Block A2:
  * Head-to-head N=1024 comparison (4 reps x 2 arms: Arm 4D & Arm UV Cov(4,4)) of
    C14_MSHYB_VCSRG44 vs C13_MSHYB_CSRG41, C13_MSHYB_DYAD42, and C13_MSHYB_LF37
    on G9 (R_C10, H_LC), G12 (kappa2), interior sub-diamond G10/G11, and Mirror #16.
Block A3:
  * Zero-relaxation 12-Gate Dodeca Audit at N=512 (8 reps):
    REF_MINK4D, C14_MSHYB_VCSRG44, C14_MSHYB_VCSRG44_UV, C13_MSHYB_CSRG41
    + Mirror #14, Mirror #15, and Mirror #16 audit on 4-rep emergent ensembles.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import sys
import tempfile
import time
import zlib
import numpy as np

C14_DIR = os.path.dirname(os.path.abspath(__file__))
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
for _d in (C14_DIR, C13_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c13_common_20261227 as c13  # noqa: E402
import c14_common_20261228 as c14  # noqa: E402


def mm_rho(d: float) -> float:
    return math.exp(math.lgamma(d + 1.0) + math.lgamma(0.5 * d) - math.log(2.0) - math.lgamma(1.5 * d))


def inv_mm(rho: float) -> float:
    if rho <= 1e-12:
        return 10.0
    if rho >= 0.999999:
        return 1.0
    lo, hi = 1.001, 10.0
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if mm_rho(mid) > rho:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def bd4_lobe_decomp(N: int, mat: bytes, seed: int) -> dict:
    """Exact BD4 bulk curvature decomposition matching C99 eval_mirror9_c10_single to <1e-11."""
    A = np.frombuffer(mat, dtype=np.uint8).reshape(N, N)
    A_f = A.astype(np.float32)
    I_mat = (A_f @ A_f).astype(np.int32)
    pcnt = A.sum(axis=0).astype(np.int32)
    fcnt = A.sum(axis=1).astype(np.int32)
    links = (A == 1) & (I_mat == 0)
    n_links = int(links.sum())
    kbar = float(n_links) / max(1, N)
    eps = max(0.004, min(0.35, 0.55 / max(1e-12, kbar)))
    c4 = (4.0 / math.sqrt(6.0)) * math.sqrt(eps)

    om = 1.0 - eps
    r = eps / om
    ks = np.arange(N, dtype=np.float64)
    f4 = (om ** ks) * (
        1.0 - 9.0 * ks * r
        + 8.0 * ks * (ks - 1.0) * (r * r)
        - (4.0 / 3.0) * ks * (ks - 1.0) * (ks - 2.0) * (r * r * r)
    )

    pc_sorted = np.sort(pcnt)
    pc_thr = max(10, int(pc_sorted[int(0.65 * N)]))
    bulk_idx = np.where((pcnt >= pc_thr) & (fcnt >= 4))[0]
    n_bulk = int(len(bulk_idx))

    # Extract causal pairs (y < x) for bulk nodes x
    A_sub = A[:, bulk_idx]
    I_sub = I_mat[:, bulk_idx]
    ys, cs = np.where(A_sub == 1)
    k_vals = I_sub[ys, cs]
    f_vals = f4[k_vals]

    n0_bulk = int(np.sum(k_vals == 0)) / max(1, n_bulk)
    n1_bulk = int(np.sum(k_vals == 1)) / max(1, n_bulk)
    sum_k0 = float(np.sum(f_vals[k_vals == 0])) / max(1, n_bulk)
    sum_pos_ge1 = float(np.sum(f_vals[(k_vals >= 1) & (f_vals > 0.0)])) / max(1, n_bulk)
    sum_neg_ge1 = float(np.sum(f_vals[(k_vals >= 1) & (f_vals < 0.0)])) / max(1, n_bulk)
    s_mean = sum_k0 + sum_pos_ge1 + sum_neg_ge1
    R_rebuilt = 2.0 * c4 * (1.0 - eps * s_mean)

    m9 = c14.eval_mirror9_c10_single(N, mat, 0.0, seed)
    exact_err = abs(R_rebuilt - m9["mean_R_bulk"])
    assert exact_err < 1e-10, f"BD4 lobe decomposition mismatch: {exact_err}"

    return {
        "N": N,
        "n_bulk": n_bulk,
        "kbar": round(kbar, 4),
        "eps": round(eps, 6),
        "c4": round(c4, 6),
        "N0_bulk_mean": round(n0_bulk, 3),
        "N0_bulk_over_kbar": round(n0_bulk / max(1e-12, kbar), 4),
        "N1_over_N0_bulk": round(n1_bulk / max(1e-12, n0_bulk), 4),
        "eps_L0_links": round(eps * sum_k0, 4),
        "eps_Lpos_ge1": round(eps * sum_pos_ge1, 4),
        "eps_Lneg_ge1": round(eps * sum_neg_ge1, 4),
        "eps_s_total": round(eps * s_mean, 4),
        "R_bulk_rebuilt": round(R_rebuilt, 4),
        "R_bulk_c99": round(m9["mean_R_bulk"], 4),
        "decomp_exact_err": float(exact_err),
    }


def vol_cov_link_ratio(N: int, mat: bytes) -> dict:
    """Measure median & mean of f0 / f0_pred(V) where f0_pred(V) = f0_glob * clamp(V/vbar, 0.25, 6)^(-2/d_MM)."""
    A = np.frombuffer(mat, dtype=np.uint8).reshape(N, N)
    A_f = A.astype(np.float32)
    I_mat = (A_f @ A_f).astype(np.int32)
    pcnt = A.sum(axis=0).astype(np.int32)
    links_in = ((A == 1) & (I_mat == 0)).sum(axis=0).astype(np.int32)
    tot_pairs = int(pcnt.sum())
    tot_links = int(links_in.sum())
    n_min = int((pcnt == 0).sum())
    vbar = float(tot_pairs) / max(1, N - n_min)
    rho = 2.0 * tot_pairs / max(1, N * (N - 1))
    d_mm = inv_mm(rho)
    f0_glob = float(tot_links) / max(1, tot_pairs)

    # Evaluate on late-half bulk nodes (pcnt >= 12)
    mask = (np.arange(N) >= N // 2) & (pcnt >= 12)
    vs = pcnt[mask].astype(np.float64)
    ls = links_in[mask].astype(np.float64)
    f0_node = ls / vs
    v_ratio = np.clip(vs / max(1.0, vbar), 0.25, 6.0)
    f0_pred = f0_glob * (v_ratio ** (-2.0 / d_mm))
    ratio_vcov = f0_node / np.maximum(1e-12, f0_pred)
    ratio_unscaled = f0_node / max(1e-12, 0.78 * f0_glob)
    return {
        "N": N,
        "d_MM": round(d_mm, 4),
        "vbar": round(vbar, 2),
        "f0_glob": round(f0_glob, 5),
        "f0_over_f0pred_med": round(float(np.median(ratio_vcov)), 4),
        "f0_over_f0pred_mean": round(float(np.mean(ratio_vcov)), 4),
        "f0_over_078glob_med": round(float(np.median(ratio_unscaled)), 4),
        "frac_below_078glob": round(float(np.mean(f0_node < 0.78 * f0_glob)), 4),
        "frac_in_vcov_band": round(
            float(np.mean((ratio_vcov >= c14.VCSRG44_PARAMS["a_lo"]) & (ratio_vcov <= c14.VCSRG44_PARAMS["a_hi"]))), 4
        ),
    }


def run_a1() -> dict:
    t0 = time.time()
    print("=== Block A1: 0-Bit Compat, VCSRG44 Ckpt Exactness & Obstruction #14 Forensics ===", flush=True)
    compat = {}
    s32 = c14.gen_mink(4, 32, random.Random(14001))
    for name, base_cfg in [("CSRG41", c14.CFG_CSRG41), ("DYAD42", c14.CFG_DYAD42), ("LF37", c14.CFG_LF37)]:
        cfg13 = c14.with_mshyb_gate(base_cfg, gate_mode=5)
        c13.LIB13 = c14.LIB13_ORIG
        c14.c12c.LIB12 = c14.LIB13_ORIG
        c14.c11c.LIB11 = c14.LIB13_ORIG
        m13, t13, _, g13, d13, _ = c13.grow_c13_mat(256, cfg13, 14001, s32)
        c13.LIB13 = c14.LIB14
        c14.c12c.LIB12 = c14.LIB14
        c14.c11c.LIB11 = c14.LIB14
        m14, t14, _, g14, d14, _ = c14.grow_c14_mat(256, cfg13, 14001, s32)
        ok = (m13 == m14 and t13 == t14 and g13 == g14 and d13 == d14)
        assert ok, f"0-bit compat vs LIB13_ORIG failed for {name}"
        compat[name] = {
            "N": 256,
            "zero_bit_diff_vs_c13": True,
            "mat_sha256_prefix": hashlib.sha256(m14).hexdigest()[:16],
        }
        print(f"  [COMPAT] {name:8s}: PASS ({compat[name]['mat_sha256_prefix']})", flush=True)

    # Checkpoint split exactness for VCSRG44 (mode=44 + MSHYB_G35)
    cfg_v = dict(c14.CFG_C14_VCSRG44)
    s32b = c14.gen_mink(4, 32, random.Random(14009))
    m_full, tr_f, _, gt_f, dl_f, _ = c14.grow_c14_mat(256, cfg_v, 14009, s32b)
    with tempfile.NamedTemporaryFile(suffix=".ckpt", delete=False) as tf:
        ckp = tf.name
    try:
        c14.grow_c14_mat(256, cfg_v, 14009, s32b, stop_n=140, ckpt_out=ckp)
        m_sp, tr_s, _, gt_s, dl_s, _ = c14.grow_c14_mat(256, cfg_v, 14009, s32b, ckpt_in=ckp)
        ckpt_ok = (m_full == m_sp and tr_f == tr_s and gt_f == gt_s and dl_f == dl_s)
        assert ckpt_ok, "VCSRG44 ckpt split exactness failed!"
    finally:
        if os.path.exists(ckp):
            os.remove(ckp)
    print(f"  [CKPT]   VCSRG44 140->256 exact: {ckpt_ok}", flush=True)

    # Two-field reduction & online==offline verification under VCSRG44
    x1, x2 = c14.find_spacelike_source_pair(32, s32b)
    J1 = [8.0 if i == x1 else 0.0 for i in range(256)]
    J2_z = [0.0] * 256
    J2_on = [8.0 if i == x2 else 0.0 for i in range(256)]
    cfg_m1 = dict(cfg_v, matter_mode=1, matter_kappa=-1.0, matter_m=0.0)
    cfg_m3z = dict(cfg_v, matter_mode=3, matter_kappa=-1.0, matter_m=0.0, matter_kappa2=-1.0, matter_m2=0.5)
    m_m1, _, _, _, _, p1_m1 = c14.grow_c14_mat(256, cfg_m1, 14009, s32b, matter_src_J=J1)
    m_m3z, _, _, _, _, p1_m3z, p2_m3z = c14.grow_c14_mat(
        256, cfg_m3z, 14009, s32b, matter_src_J=J1, matter_src_J2=J2_z, return_phi2=True
    )
    m3_red_ok = (m_m1 == m_m3z and p1_m1 == p1_m3z and max(abs(x) for x in p2_m3z) == 0.0)
    assert m3_red_ok
    cfg_m3 = dict(cfg_v, matter_mode=3, matter_kappa=-1.0, matter_m=0.0, matter_kappa2=-1.0, matter_m2=0.5)
    m_m3, _, _, _, _, p1_on, p2_on = c14.grow_c14_mat(
        256, cfg_m3, 14009, s32b, matter_src_J=J1, matter_src_J2=J2_on, return_phi2=True
    )
    p1_off, lk1 = c14.solve_johnston_field(256, m_m3, 0.0, J1)
    p2_off, lk2 = c14.solve_johnston_field(256, m_m3, 0.5, J2_on)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(256))
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(256))
    assert lk1 == 0.0 and lk2 == 0.0 and d1 < 1e-13 and d2 < 1e-13

    # Obstruction #14 Forensics (i): BD4 5-lobe decomposition
    print("  [OBS14-i] Exact BD4 lobe decomposition (flat M^4 @4096 vs C-13D S978 & U2)...", flush=True)
    m4_4096 = c14.gen_mink(4, 4096, random.Random(14014))
    bd4_diag = {"FLAT_MINK4D_4096": bd4_lobe_decomp(4096, m4_4096, 14014)}
    c13_mats_dir = os.path.join(C13_DIR, "_c13_mats")
    c13_s978_8192 = zlib.decompress(open(os.path.join(c13_mats_dir, "C13_MSHYB_CSRG_N8192_S978.zlib"), "rb").read())
    c13_u2_8192 = zlib.decompress(open(os.path.join(c13_mats_dir, "C13_UV_COV44_MSHYB_N8192_U2.zlib"), "rb").read())
    bd4_diag["C13_S978_4096"] = bd4_lobe_decomp(4096, c14.prefix_mat(c13_s978_8192, 8192, 4096), 14015)
    bd4_diag["C13_S978_8192"] = bd4_lobe_decomp(8192, c13_s978_8192, 14016)
    bd4_diag["C13_U2_4096"] = bd4_lobe_decomp(4096, c14.prefix_mat(c13_u2_8192, 8192, 4096), 14017)
    bd4_diag["C13_U2_8192"] = bd4_lobe_decomp(8192, c13_u2_8192, 14018)
    for k, v in bd4_diag.items():
        print(
            f"    {k:18s}: R={v['R_bulk_c99']:+.4f} (err={v['decomp_exact_err']:.1e}) "
            f"N0/kbar={v['N0_bulk_over_kbar']:.3f} N1/N0={v['N1_over_N0_bulk']:.3f} "
            f"eL0={v['eps_L0_links']:+.3f} eL+={v['eps_Lpos_ge1']:+.3f} eL-={v['eps_Lneg_ge1']:+.3f}",
            flush=True,
        )

    # Obstruction #14 Forensics (ii): Volume-Covariant Scaling Law across flat M^2..M^5 vs C-13D
    print("  [OBS14-ii] Continuum volume-covariant link-fraction scaling law f0/f0_pred(V)...", flush=True)
    vcov_flat = {}
    for d in (2, 3, 4, 5):
        vcov_flat[f"M{d}"] = {}
        for N in (512, 1024, 2048):
            mf = c14.gen_mink(d, N, random.Random(14100 + 10 * d + N))
            vcov_flat[f"M{d}"][str(N)] = vol_cov_link_ratio(N, mf)
    vcov_flat["M4"]["4096"] = vol_cov_link_ratio(4096, m4_4096)

    vcov_c13 = {"C13_S978": {}, "C13_U2": {}}
    for N in (512, 1024, 2048, 4096, 8192):
        vcov_c13["C13_S978"][str(N)] = vol_cov_link_ratio(N, c14.prefix_mat(c13_s978_8192, 8192, N) if N < 8192 else c13_s978_8192)
        vcov_c13["C13_U2"][str(N)] = vol_cov_link_ratio(N, c14.prefix_mat(c13_u2_8192, 8192, N) if N < 8192 else c13_u2_8192)
    print(
        f"    Flat M4 f0/f0_pred med (512->4096): "
        + ", ".join(f"{n}:{vcov_flat['M4'][n]['f0_over_f0pred_med']:.3f}" for n in ("512", "1024", "2048", "4096")),
        flush=True,
    )
    print(
        f"    C13_S978 f0/f0_pred med (512->8192): "
        + ", ".join(f"{n}:{vcov_c13['C13_S978'][n]['f0_over_f0pred_med']:.3f}" for n in ("512", "1024", "2048", "4096", "8192")),
        flush=True,
    )
    print(
        f"    C13_U2   f0/f0_pred med (512->8192): "
        + ", ".join(f"{n}:{vcov_c13['C13_U2'][n]['f0_over_f0pred_med']:.3f}" for n in ("512", "1024", "2048", "4096", "8192")),
        flush=True,
    )

    return {
        "c13_zero_bit_compat": compat,
        "vcsrg44_ckpt_split_140_256_exact": ckpt_ok,
        "twofield_m3_to_m1_exact": m3_red_ok,
        "twofield_online_offline_max_diff": [float(d1), float(d2)],
        "twofield_acausal_leak": [float(lk1), float(lk2)],
        "obstruction14_bd4_lobe_decomp": bd4_diag,
        "obstruction14_vcov_scaling_flat": vcov_flat,
        "obstruction14_vcov_scaling_c13d": vcov_c13,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_a2_arm(arm: str, reps: int = 4) -> dict:
    """Head-to-head N=1024 comparison: C14_VCSRG44 vs C13_CSRG41, C13_DYAD42, C13_LF37 (all MSHYB_G35)."""
    t0 = time.time()
    print(f"\n=== Block A2 ({arm}): N=1024 Head-to-Head ({reps} reps x 4 dynamics, MSHYB_G35) ===", flush=True)
    N = 1024
    sb = 1420000 if arm == "UV" else 1425000
    if arm == "UV":
        seeds_32, uv_meta = c14.draw_cov44_uv_seeds(reps, 32, sb)
    else:
        seeds_32 = [c14.gen_mink(4, 32, random.Random(sb + r * 97 + 777)) for r in range(reps)]
        uv_meta = None

    models = [
        ("C14_MSHYB_VCSRG44", dict(c14.CFG_C14_VCSRG44)),
        ("C13_MSHYB_CSRG41", c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5)),
        ("C13_MSHYB_DYAD42", c14.with_mshyb_gate(c14.CFG_DYAD42, gate_mode=5)),
        ("C13_MSHYB_LF37", c14.with_mshyb_gate(c14.CFG_LF37, gate_mode=5)),
    ]
    rows = {}
    max_pur4 = 0.0
    for mi, (mname, cfg) in enumerate(models):
        mats, ds, dlocs, gbars, gends, lams = [], [], [], [], [], []
        for r in range(reps):
            sd = sb + 100 + r * 97
            mat, tr, _, gt, dl, _ = c14.grow_c14_mat(N, cfg, sd, seeds_32[r])
            mats.append(mat)
            ds.append(c14.xray_c9(N, mat, sd + 19)["d_MM"])
            dlocs.append(dl[-1])
            gbars.append(sum(gt[32:]) / (N - 32))
            gends.append(gt[-1])
            lams.append(tr[-1])
        m9 = c14.eval_mirror9_c10_ensemble(N, mats, sb + 500 + mi * 30)
        m12 = c14.eval_mirror12_ensemble(N, mats, sb + 800 + mi * 30)
        m16 = c14.eval_mirror16_ensemble(N, mats, n_probes=32, n_bases=16)

        s10_l, s11_l = [], []
        for r in range(reps):
            sq, ps = c14.eval_subdiamond_qft_c11(
                N, mats[r], sb + 900 + mi * 30 + r,
                x_min=32, M_min=160, M_max=280, M_target=220, max_ov=0.35, max_diams=3,
            )
            if sq["n_subdiamonds"] > 0:
                max_pur4 = max(max_pur4, ps)
                s10_l.append(bool(sq["G10_subdiam"]))
                s11_l.append(bool(sq["G11_subdiam"]))
        sub_n = len(s10_l)
        sub_g10 = (sum(s10_l) >= max(1, (sub_n + 1) // 2)) if sub_n > 0 else False
        sub_g11 = (sum(s11_l) >= max(1, (sub_n + 1) // 2)) if sub_n > 0 else False

        ent = {
            "d_1024": round(sum(ds) / reps, 4),
            "d_loc_end": round(sum(dlocs) / reps, 4),
            "g_mean": round(sum(gbars) / reps, 4),
            "g_end": round(sum(gends) / reps, 4),
            "lam_end": round(sum(lams) / reps, 4),
            "R_C10": round(m9["adaptive_eps"]["mean_R_bulk"], 4),
            "H_C10": round(m9["adaptive_eps"]["huygens_ratio"], 4),
            "G9_C10": bool(m9["classification"]["gate9_pass"]),
            "kappa2": round(m12["stats"]["kappa2"], 4),
            "m12_nearest": m12["classification"]["nearest_manifold"],
            "G12": bool(m12["classification"]["gate12_pass"]),
            "sub_n": sub_n,
            "sub_G10": sub_g10,
            "sub_G11": sub_g11,
            "mirror16_dS_ir": m16["dS_ir_mean"],
            "mirror16_d_BG": m16["d_BG_glob_mean"],
            "mirror16_Theta23": m16["Theta_23_mean"],
            "max_acausal": float(max(m9["adaptive_eps"]["acausal_leakage"], m12["stats"]["acausal_leakage"])),
            "mirror16_max_dirich_err": m16["max_lap_dirichlet_err"],
        }
        rows[mname] = ent
        print(
            f"  [{arm}] {mname:18s} | d={ent['d_1024']:.3f} g={ent['g_end']:.3f} lam={ent['lam_end']:.2f} "
            f"| R={ent['R_C10']:+.3f}({ent['G9_C10']}) k2={ent['kappa2']:.3f}({ent['G12']}) "
            f"| Sub={sub_g10}/{sub_g11} | dS_ir={ent['mirror16_dS_ir']:.2f}",
            flush=True,
        )

    return {
        "arm": arm, "N": N, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "uv_seed_meta": uv_meta, "max_sj4_purity": max_pur4, "results": rows,
    }


def run_a3(reps: int = 8) -> dict:
    """Zero-relaxation 12-Gate Dodeca Audit at N=512 (8 reps) + Mirror #14/#15/#16."""
    t0 = time.time()
    print(f"\n=== Block A3: Zero-Relaxation 12-Gate Dodeca Audit at N=512 ({reps} reps) + M14/M15/M16 ===", flush=True)
    sb = 1332000
    uv_seeds, uv_meta = c14.draw_cov44_uv_seeds(reps, 32, 1335000)
    models = [
        ("REF_MINK4D", None, None, False, False, 1330000),
        ("C14_MSHYB_VCSRG44", dict(c14.CFG_C14_VCSRG44), None, False, False, 1332000),
        ("C14_MSHYB_VCSRG44_UV", dict(c14.CFG_C14_VCSRG44), uv_seeds, True, True, 1334000),
        ("C13_MSHYB_CSRG41", c14.with_mshyb_gate(c14.CFG_CSRG41, gate_mode=5), None, False, False, 1332000),
    ]
    res = {}
    max_pur = 0.0
    for idx, (name, cfg, uvs, e_sl, e_sd, msb) in enumerate(models):
        r, p = c14.run_c14_n512_12gate_model(
            name, cfg, reps, msb, uv_seeds=uvs, eval_ir_slice=e_sl, eval_ir_subdiam=e_sd
        )
        em_mats = []
        for rr in range(4):
            sd = msb + rr * 97
            if cfg is None:
                em_mats.append(c14.gen_mink(4, 512, random.Random(sd)))
            else:
                s_in = uvs[rr] if uvs is not None else c14.gen_mink(4, 32, random.Random(sd + 777))
                m, _, _, _, _, _ = c14.grow_c14_mat(512, cfg, sd, s_in)
                em_mats.append(m)
        r["mirror14_4rep"] = c14.eval_mirror14_ensemble(512, em_mats, eps_in=0.0, eps_floor=0.004, n_cuts=12)
        r["mirror15_4rep"] = c14.eval_mirror15_ensemble(512, em_mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
        r["mirror16_4rep"] = c14.eval_mirror16_ensemble(512, em_mats, n_probes=48, n_bases=24)
        res[name] = r
        max_pur = max(max_pur, p)
        print(
            f"  [12G+M14-16] {name:22s}: score={r['gates_passed_12']}/12 "
            f"| M14_GS={r['mirror14_4rep']['max_green_stokes_err']:.2e} "
            f"| M15_jP={r['mirror15_4rep']['max_j_peierls_err']:.2e} "
            f"| M16_dirich={r['mirror16_4rep']['max_lap_dirichlet_err']:.2e} dS_ir={r['mirror16_4rep']['dS_ir_mean']:.2f}",
            flush=True,
        )
    return {
        "N": 512, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "uv_seed_meta": uv_meta, "max_sj_purity": max_pur, "models": res,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["a1", "uv", "4d", "a3", "merge", "all"], default="all")
    args = ap.parse_args()
    parts_dir = os.path.join(C14_DIR, "_c14a_parts")
    os.makedirs(parts_dir, exist_ok=True)

    def save_part(k, obj):
        p = os.path.join(parts_dir, f"{k}.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(obj, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"  [SAVED PART] {p}", flush=True)

    t0 = time.time()
    if args.part in ("a1", "all"):
        save_part("a1", run_a1())
    if args.part in ("uv", "all"):
        save_part("uv", run_a2_arm("UV", reps=4))
    if args.part in ("4d", "all"):
        save_part("4d", run_a2_arm("4D", reps=4))
    if args.part in ("a3", "all"):
        save_part("a3", run_a3(reps=8))
    if args.part in ("merge", "all"):
        parts = {k: json.load(open(os.path.join(parts_dir, f"{k}.json"))) for k in ("a1", "uv", "4d", "a3")}
        out_path = os.path.join(C14_DIR, "c14a_vcsrg44_study_20261228.json")
        payload = {
            "track": "C-14A",
            "title": "Structural Obstruction #14 Forensics & Pure-Order Volume-Covariant Band-Stabilized CSRG (VCSRG44)",
            "vcsrg44_params": c14.VCSRG44_PARAMS,
            "block_a1_compat_and_obstruction14": parts["a1"],
            "block_a2_arm_uv_n1024": parts["uv"],
            "block_a2_arm_4d_n1024": parts["4d"],
            "block_a3_n512_12gate": parts["a3"],
            "total_runtime_s": round(sum(parts[k].get("runtime_s", 0.0) for k in parts), 2),
        }
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B) wall={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
