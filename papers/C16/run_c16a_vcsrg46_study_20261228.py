#!/usr/bin/env python3
"""Track C-16A (Cosmogenesis Paper 17 / Phase 16):
Exact 0-Bit C99 Algorithmic Speedup Certification (Transitivity Collapse + Down-Set P_static +
Cand Dedup), Paper-16 Residual-Margin Forensics (late-epoch lam_lf sag on C15D U2@8k & R1@4k),
and Pure-Order Self-Damped Equilibrium Signed Monotone CSRG (VCSRG46-FLR, mode = 46).

Block A1:
  * 5/5 0-bit backward compatibility vs LIB15_ORIG (CSRG41, DYAD42, LF37, VCSRG44, VCSRG45)
  * Exact VCSRG46(lam_flr=0) == VCSRG45-SGN 0-bit identity
  * Measured exact 0-bit speedup table at N=512, 1024, 2048 (LIB16 vs LIB15_ORIG)
  * VCSRG46-FLR checkpoint split exactness (140 -> 256, 0-bit identical)
  * Three-field matter_mode=4 -> 3 -> 1 exact reduction & online == offline triple-microcausality audit
  * Paper-16 residual-margin & Mirror #18 forensics on saved C14D / C15D N=4096 & N=8192 matrices
Block A2:
  * Head-to-head N=1024 comparison (4 reps x 2 arms: Arm 4D & Arm UV Cov(4,4)) of
    C16_VCSRG46_FLR vs C15_VCSRG45_SGN, C14_VCSRG44, and C13_CSRG41 across G9, G12,
    interior sub-diamonds G10/G11, lam_lf_end, f0/f0_pred, and Mirrors #16-#18.
Block A3:
  * Zero-relaxation 12-Gate Dodeca Audit at N=512 (8 reps, matched seed 1332000):
    REF_MINK4D, C16_VCSRG46_FLR, C16_VCSRG46_FLR_UV, C15_VCSRG45_SGN, C13_CSRG41
    + Mirrors #14-#18 on 4-rep emergent ensembles.
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
import random
import sys
import tempfile
import time
import zlib
import numpy as np

os.environ["OPENBLAS_NUM_THREADS"] = "1"

C16_DIR = os.path.dirname(os.path.abspath(__file__))
C15_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c15_phase15_sgnvcsrg45_mirror17_impactlensing_n8192_20261228"
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
for _d in (C16_DIR, C15_DIR, C14_DIR, C13_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c14_common_20261228 as c14  # noqa: E402
import c15_common_20261228 as c15  # noqa: E402
import c16_common_20261228 as c16  # noqa: E402

PARTS = os.path.join(C16_DIR, "_c16a_parts")
OUT_JSON = os.path.join(C16_DIR, "c16a_vcsrg46_study_20261228.json")


def _grow_with_lib15(N: int, cfg: dict, seed: int, s32: bytes):
    c15.LIB15 = c16.LIB15_ORIG
    c14.LIB14 = c16.LIB15_ORIG
    c16.c13c.LIB13 = c16.LIB15_ORIG
    c16.c12c.LIB12 = c16.LIB15_ORIG
    c16.c11c.LIB11 = c16.LIB15_ORIG
    try:
        return c15.grow_c15_mat(N, cfg, seed, s32)
    finally:
        c15.LIB15 = c16.LIB16
        c14.LIB14 = c16.LIB16
        c16.c13c.LIB13 = c16.LIB16
        c16.c12c.LIB12 = c16.LIB16
        c16.c11c.LIB11 = c16.LIB16


def margin_forensic_matrix(label: str, N: int, mat: bytes, seed: int) -> dict:
    vc = c16.vol_cov_link_ratio_c15(N, mat)
    m9 = c16.eval_mirror9_c10_ensemble(N, [mat], seed)
    m12 = c16.eval_mirror12_single(N, mat, seed=seed + 31)
    c12 = c16.classify_mirror12(m12)
    m18 = c16.eval_mirror18_single(N, mat, max_edges=192)
    return {
        "label": label, "N": N,
        "d_MM": vc["d_MM"],
        "k_late_mean": vc["k_late_mean"],
        "f0_over_f0pred_med": vc["f0_over_f0pred_med"],
        "f0_over_f0pred_mean": vc["f0_over_f0pred_mean"],
        "frac_below_a_lo": vc["frac_below_a_lo"],
        "frac_in_vcov_band": vc["frac_in_vcov_band"],
        "R_C10": round(m9["adaptive_eps"]["mean_R_bulk"], 4),
        "H_LC": round(m9["adaptive_eps"]["huygens_ratio"], 4),
        "G9": bool(m9["classification"]["gate9_pass"]),
        "kappa2": round(m12["kappa2"], 4),
        "G12": bool(c12["gate12_pass"]),
        "m18_kappa_or0": round(m18["kappa_or0_mean"], 5),
        "m18_kappa_lly": round(m18["kappa_lly_mean"], 5),
        "m18_p_d1_or0": round(m18["p_d1_or0_mean"], 4),
        "m18_p_d2_or0": round(m18["p_d2_or0_mean"], 4),
        "m18_max_duality_gap": float(m18["max_duality_gap"]),
    }


def run_a1() -> dict:
    t0 = time.time()
    print("=== Block A1: 5/5 0-Bit Compat, Exact Speedup, Ckpt/3-Field Exactness & Margin Forensics ===", flush=True)
    compat = {}
    s32 = c16.gen_mink(4, 32, random.Random(16001))
    for name, cfg_leg in [
        ("CSRG41",  c16.with_mshyb_gate(c16.CFG_CSRG41, gate_mode=5)),
        ("DYAD42",  c16.with_mshyb_gate(c16.CFG_DYAD42, gate_mode=5)),
        ("LF37",    c16.with_mshyb_gate(c16.CFG_LF37, gate_mode=5)),
        ("VCSRG44", dict(c14.CFG_C14_VCSRG44)),
        ("VCSRG45", dict(c15.CFG_C15_VCSRG45)),
    ]:
        t1 = time.time()
        m15, tr15, _, gt15, dl15, _ = _grow_with_lib15(512, cfg_leg, 16001, s32)
        t15 = time.time() - t1
        t1 = time.time()
        m16, tr16, _, gt16, dl16, _ = c16.grow_c16_mat(512, cfg_leg, 16001, s32)
        t16 = time.time() - t1
        ok = (m15 == m16 and tr15 == tr16 and gt15 == gt16 and dl15 == dl16)
        assert ok, f"0-bit compat vs LIB15_ORIG failed for {name}"
        compat[name] = {
            "N": 512,
            "zero_bit_diff_vs_c15": True,
            "t15_s": round(t15, 3),
            "t16_s": round(t16, 3),
            "speedup": round(t15 / max(1e-6, t16), 3),
            "mat_sha256_prefix": hashlib.sha256(m16).hexdigest()[:16],
        }
        print(f"  [COMPAT] {name:8s} N=512: PASS ({compat[name]['mat_sha256_prefix']}) {t15:.2f}s->{t16:.2f}s ({compat[name]['speedup']:.2f}x)", flush=True)

    # Exact speedup scale table at N=256, 512, 1024 on VCSRG45
    speedup_table = {}
    for N_sp in (256, 512, 1024):
        t1 = time.time()
        m15, tr15, _, _, _, _ = _grow_with_lib15(N_sp, dict(c15.CFG_C15_VCSRG45), 978, s32)
        t15 = time.time() - t1
        t1 = time.time()
        m16, tr16, _, _, _, _ = c16.grow_c16_mat(N_sp, dict(c15.CFG_C15_VCSRG45), 978, s32)
        t16 = time.time() - t1
        assert m15 == m16 and tr15 == tr16, f"Speedup 0-bit breach at N={N_sp}"
        speedup_table[str(N_sp)] = {
            "N": N_sp, "zero_bit_identical": True,
            "t_c15_s": round(t15, 3), "t_c16_s": round(t16, 3),
            "speedup_factor": round(t15 / max(1e-6, t16), 3),
            "mat_sha256_prefix": hashlib.sha256(m16).hexdigest()[:16],
        }
        print(f"  [SPEED]  VCSRG45 N={N_sp:4d}: 0-BIT PASS | {t15:.2f}s -> {t16:.2f}s ({speedup_table[str(N_sp)]['speedup_factor']:.2f}x)", flush=True)

    # Exact VCSRG46(lam_flr=0.0) == VCSRG45-SGN identity at N=512
    cfg46_z = dict(c16.CFG_C16_VCSRG46, vcsrg_lam_flr=0.0)
    m45, tr45, _, _, _, _ = c16.grow_c16_mat(512, dict(c15.CFG_C15_VCSRG45), 16009, s32)
    m46z, tr46z, _, _, _, _ = c16.grow_c16_mat(512, cfg46_z, 16009, s32)
    flr0_exact = (m45 == m46z and tr45 == tr46z)
    assert flr0_exact, "VCSRG46(lam_flr=0) == VCSRG45 failed!"
    print(f"  [RED46]  VCSRG46(lam_flr=0.0) == VCSRG45-SGN N=512: {flr0_exact}", flush=True)

    # Checkpoint split exactness for VCSRG46-FLR (140 -> 256)
    cfg_v = dict(c16.CFG_C16_VCSRG46)
    s32b = c16.gen_mink(4, 32, random.Random(16009))
    m_full, tr_f, _, gt_f, dl_f, _ = c16.grow_c16_mat(256, cfg_v, 16009, s32b)
    with tempfile.NamedTemporaryFile(suffix=".ckpt", delete=False) as tf:
        ckp = tf.name
    try:
        c16.grow_c16_mat(256, cfg_v, 16009, s32b, stop_n=140, ckpt_out=ckp)
        m_sp, tr_s, _, gt_s, dl_s, _ = c16.grow_c16_mat(256, cfg_v, 16009, s32b, ckpt_in=ckp)
        ckpt_ok = (m_full == m_sp and tr_f == tr_s and gt_f == gt_s and dl_f == dl_s)
        assert ckpt_ok, "VCSRG46-FLR ckpt split exactness failed!"
    finally:
        if os.path.exists(ckp):
            os.remove(ckp)
    print(f"  [CKPT]   VCSRG46-FLR 140->256 exact: {ckpt_ok}", flush=True)

    # Three-field matter_mode=4 -> 3 -> 1 exact reduction & online==offline triple microcausality
    x1, x2 = c16.find_spacelike_source_pair(32, s32b)
    x3 = next(i for i in range(32) if i not in (x1, x2) and s32b[i * 32 + x1] == 0 and s32b[x1 * 32 + i] == 0)
    J1 = [8.0 if i == x1 else 0.0 for i in range(256)]
    J2 = [8.0 if i == x2 else 0.0 for i in range(256)]
    J3 = [8.0 if i == x3 else 0.0 for i in range(256)]
    Jz = [0.0] * 256
    cfg_m1  = dict(cfg_v, matter_mode=1, matter_kappa=-1.0, matter_m=0.0)
    cfg_m3  = dict(cfg_v, matter_mode=3, matter_kappa=-1.0, matter_m=0.0, matter_kappa2=-1.5, matter_m2=0.5)
    cfg_m4_1 = dict(cfg_v, matter_mode=4, matter_kappa=-1.0, matter_m=0.0, matter_kappa2=-1.5, matter_m2=0.5, matter_kappa3=1.0, matter_m3=0.5)
    m_1, _, _, _, _, p1_1 = c16.grow_c16_mat(256, cfg_m1, 16009, s32b, matter_src_J=J1)
    m_41, _, _, _, _, p1_41, p2_41, p3_41 = c16.grow_c16_mat(
        256, cfg_m4_1, 16009, s32b, matter_src_J=J1, matter_src_J2=Jz, matter_src_J3=Jz, return_phi3=True
    )
    m_3, _, _, _, _, p1_3, p2_3 = c16.grow_c16_mat(
        256, cfg_m3, 16009, s32b, matter_src_J=J1, matter_src_J2=J2, return_phi2=True
    )
    m_43, _, _, _, _, p1_43, p2_43, p3_43 = c16.grow_c16_mat(
        256, cfg_m4_1, 16009, s32b, matter_src_J=J1, matter_src_J2=J2, matter_src_J3=Jz, return_phi3=True
    )
    m4_to_m1_ok = (m_1 == m_41 and p1_1 == p1_41 and max(abs(x) for x in p2_41) == 0.0 and max(abs(x) for x in p3_41) == 0.0)
    m4_to_m3_ok = (m_3 == m_43 and p1_3 == p1_43 and p2_3 == p2_43 and max(abs(x) for x in p3_43) == 0.0)
    assert m4_to_m1_ok and m4_to_m3_ok, f"3-field reduction failed: {m4_to_m1_ok}, {m4_to_m3_ok}"
    m_4full, _, _, _, _, p1_f, p2_f, p3_f = c16.grow_c16_mat(
        256, cfg_m4_1, 16009, s32b, matter_src_J=J1, matter_src_J2=J2, matter_src_J3=J3, return_phi3=True
    )
    p1_off, lk1 = c16.solve_johnston_field(256, m_4full, 0.0, J1)
    p2_off, lk2 = c16.solve_johnston_field(256, m_4full, 0.5, J2)
    p3_off, lk3 = c16.solve_johnston_field(256, m_4full, 0.5, J3)
    d1 = max(abs(p1_f[i] - p1_off[i]) for i in range(256))
    d2 = max(abs(p2_f[i] - p2_off[i]) for i in range(256))
    d3 = max(abs(p3_f[i] - p3_off[i]) for i in range(256))
    assert max(lk1, lk2, lk3) == 0.0 and max(d1, d2, d3) < 1e-11
    print(f"  [3FIELD] m4->m3={m4_to_m3_ok}, m4->m1={m4_to_m1_ok}, max_diff={max(d1,d2,d3):.2e}, max_leak={max(lk1,lk2,lk3)}", flush=True)

    # Paper-16 residual-margin forensics on saved large-N matrices
    forensics = {}
    targets = [
        ("C14_UV_VCSRG44_8k_U2",   os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N8192_U2.zlib"), 8192, 16101),
        ("C15_VCSRG45_4k_R1",      os.path.join(C15_DIR, "_c15_mats", "C15_VCSRG45_N4096_R1.zlib"),           4096, 16102),
        ("C15_VCSRG45_8k_S978",    os.path.join(C15_DIR, "_c15_mats", "C15_VCSRG45_N8192_S978.zlib"),         8192, 16103),
        ("C15_UV_VCSRG45_8k_U2",   os.path.join(C15_DIR, "_c15_mats", "C15_UV_COV44_VCSRG45_N8192_U2.zlib"),  8192, 16104),
    ]
    for lbl, zp, N_t, sd in targets:
        if not os.path.isfile(zp):
            continue
        mat = zlib.decompress(open(zp, "rb").read())
        f = margin_forensic_matrix(lbl, N_t, mat, sd)
        forensics[lbl] = f
        print(
            f"  [FORENS] {lbl:22s} | d={f['d_MM']:.2f} R10={f['R_C10']:+.3f} k2={f['kappa2']:.3f} "
            f"vcM={f['f0_over_f0pred_mean']:.3f} | M18 kLLY={f['m18_kappa_lly']:+.4f} gap={f['m18_max_duality_gap']}",
            flush=True,
        )

    return {
        "backward_compat_5of5": compat,
        "exact_speedup_table": speedup_table,
        "vcsrg46_lamflr0_exact_eq_vcsrg45": flr0_exact,
        "vcsrg46_ckpt_140_256_exact": ckpt_ok,
        "threefield_exact_audit": {
            "m4_to_m1_zero_bit_exact": m4_to_m1_ok,
            "m4_to_m3_zero_bit_exact": m4_to_m3_ok,
            "max_online_offline_diff": max(d1, d2, d3),
            "max_triple_acausal_leak": max(lk1, lk2, lk3),
        },
        "paper16_margin_forensics": forensics,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_a2() -> dict:
    t0 = time.time()
    print("\n=== Block A2: Head-to-Head N=1024 (4 reps x 2 Arms: 4D & UV Cov(4,4)) ===", flush=True)
    uv_seeds, _ = c16.draw_cov44_uv_seeds(4, seed_base=1620555)
    models = [
        ("C16_VCSRG46_FLR", dict(c16.CFG_C16_VCSRG46)),
        ("C15_VCSRG45_SGN", dict(c15.CFG_C15_VCSRG45)),
        ("C14_VCSRG44",     dict(c14.CFG_C14_VCSRG44)),
        ("C13_CSRG41",      c16.with_mshyb_gate(c16.CFG_CSRG41, gate_mode=5)),
    ]
    out = {"arm_4d": {}, "arm_uv": {}}
    for arm, is_uv in [("arm_4d", False), ("arm_uv", True)]:
        print(f"\n--- Block A2 {arm.upper()} (N=1024, 4 reps) ---", flush=True)
        for mname, cfg in models:
            mats, lams, vcs = [], [], []
            for r in range(4):
                sd = (1625000 if is_uv else 1621000) + r * 97
                s32 = uv_seeds[r] if is_uv else c16.gen_mink(4, 32, random.Random(sd + 777))
                mat, tr, _, _, _, _ = c16.grow_c16_mat(1024, cfg, sd, s32)
                mats.append(mat)
                lams.append(tr[-1])
                vcs.append(c16.vol_cov_link_ratio_c15(1024, mat))
            d_vals = [c16.xray_c9(1024, m, 1629000 + i)["d_MM"] for i, m in enumerate(mats)]
            m9 = c16.eval_mirror9_c10_ensemble(1024, mats, 1629100)
            m12 = c16.eval_mirror12_ensemble(1024, mats, 1629200)
            m16 = c16.eval_mirror16_ensemble(1024, mats, n_probes=32, n_bases=16)
            m17 = c16.eval_mirror17_ensemble(1024, mats)
            m18 = c16.eval_mirror18_ensemble(1024, mats, max_edges=256)
            row = {
                "d_MM_mean": round(sum(d_vals) / 4.0, 4),
                "lam_lf_end_mean": round(sum(lams) / 4.0, 4),
                "f0_over_f0pred_med": round(sum(v["f0_over_f0pred_med"] for v in vcs) / 4.0, 4),
                "f0_over_f0pred_mean": round(sum(v["f0_over_f0pred_mean"] for v in vcs) / 4.0, 4),
                "R_C10": round(m9["adaptive_eps"]["mean_R_bulk"], 4),
                "H_LC": round(m9["adaptive_eps"]["huygens_ratio"], 4),
                "G9": bool(m9["classification"]["gate9_pass"]),
                "kappa2": round(m12["stats"]["kappa2"], 4),
                "G12": bool(m12["classification"]["gate12_pass"]),
                "m16_d_S": m16["Theta_12_mean"],
                "m17_lam2_fiedler": m17["lam2_fiedler_mean"],
                "m17_Faug_mean": m17["Faug_mean"],
                "m18_kappa_or0": m18["kappa_or0_mean"],
                "m18_kappa_lly": m18["kappa_lly_mean"],
                "m18_max_duality_gap": m18["max_duality_gap"],
            }
            out[arm][mname] = row
            print(
                f"  {mname:16s} | d={row['d_MM_mean']:.2f} lam={row['lam_lf_end_mean']:.2f} "
                f"R10={row['R_C10']:+.3f}({'T' if row['G9'] else 'F'}) k2={row['kappa2']:.3f}({'T' if row['G12'] else 'F'}) "
                f"| M17 lam2={row['m17_lam2_fiedler']:.4f} | M18 kLLY={row['m18_kappa_lly']:+.4f}",
                flush=True,
            )
    out["runtime_s"] = round(time.time() - t0, 2)
    return out


def run_a3() -> dict:
    t0 = time.time()
    print("\n=== Block A3: Zero-Relaxation 12-Gate Dodeca Audit at N=512 (8 reps, seed 1332000) ===", flush=True)
    uv_seeds_8, _ = c16.draw_cov44_uv_seeds(8, seed_base=1332555)
    models = [
        ("REF_MINK4D",          None,                                                      None),
        ("C16_VCSRG46_FLR",     dict(c16.CFG_C16_VCSRG46),                                 None),
        ("C16_VCSRG46_FLR_UV",  dict(c16.CFG_C16_VCSRG46),                                 uv_seeds_8),
        ("C15_VCSRG45_SGN",     dict(c15.CFG_C15_VCSRG45),                                 None),
        ("C13_CSRG41",          c16.with_mshyb_gate(c16.CFG_CSRG41, gate_mode=5),          None),
    ]
    res_models = {}
    for mname, cfg, uvs in models:
        res, _ = c16.run_c16_n512_12gate_model(mname, cfg, reps=8, seed_base=1332000, uv_seeds=uvs)
        res_models[mname] = res

    # Mirrors #14-#18 on 4-rep emergent ensembles at N=512
    m_extra = {}
    for mname, cfg in [
        ("REF_MINK4D",      None),
        ("C16_VCSRG46_FLR", dict(c16.CFG_C16_VCSRG46)),
        ("C15_VCSRG45_SGN", dict(c15.CFG_C15_VCSRG45)),
    ]:
        mats = []
        for r in range(4):
            sd = 1635000 + r * 97
            if cfg is None:
                mats.append(c16.gen_mink(4, 512, random.Random(sd)))
            else:
                s32 = c16.gen_mink(4, 32, random.Random(sd + 777))
                mats.append(c16.grow_c16_mat(512, cfg, sd, s32)[0])
        m_extra[mname] = {
            "mirror14": c16.eval_mirror14_ensemble(512, mats, eps_in=0.0, eps_floor=0.004),
            "mirror15": c16.eval_mirror15_ensemble(512, mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004),
            "mirror16": c16.eval_mirror16_ensemble(512, mats, n_probes=32, n_bases=16),
            "mirror17": c16.eval_mirror17_ensemble(512, mats),
            "mirror18": c16.eval_mirror18_ensemble(512, mats, max_edges=512),
        }
        print(
            f"  [M14-18 N=512] {mname:16s} | M17 lam2={m_extra[mname]['mirror17']['lam2_fiedler_mean']:.4f} "
            f"| M18 kOR0={m_extra[mname]['mirror18']['kappa_or0_mean']:+.4f} "
            f"kLLY={m_extra[mname]['mirror18']['kappa_lly_mean']:+.4f} gap={m_extra[mname]['mirror18']['max_duality_gap']}",
            flush=True,
        )

    return {
        "n512_12gate_models": res_models,
        "n512_mirrors14_to_18": m_extra,
        "runtime_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--block", choices=["all", "a1", "a2", "a3", "merge"], default="all")
    args = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()

    if args.block in ("all", "a1"):
        r = run_a1()
        with open(os.path.join(PARTS, "a1.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "a2"):
        r = run_a2()
        with open(os.path.join(PARTS, "a2.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "a3"):
        r = run_a3()
        with open(os.path.join(PARTS, "a3.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)

    if args.block in ("all", "merge"):
        a1 = json.load(open(os.path.join(PARTS, "a1.json")))
        a2 = json.load(open(os.path.join(PARTS, "a2.json")))
        a3 = json.load(open(os.path.join(PARTS, "a3.json")))
        payload = {
            "track": "C-16A",
            "title": "Exact 0-Bit C99 Speedup Certification, VCSRG46-FLR Self-Damped Equilibrium CSRG, & N=512/1024 12-Gate + Mirrors #14-#18 Audit",
            "vcsrg46_params": dict(c16.VCSRG46_PARAMS),
            "block_a1_compat_speedup_forensics": a1,
            "block_a2_n1024_head_to_head": a2,
            "block_a3_n512_12gate_dodeca": a3,
            "total_runtime_s": round(time.time() - t0, 2),
        }
        with open(OUT_JSON, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)


if __name__ == "__main__":
    main()
