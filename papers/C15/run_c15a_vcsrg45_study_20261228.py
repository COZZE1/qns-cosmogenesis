#!/usr/bin/env python3
"""Track C-15A (Cosmogenesis Paper 16 / Phase 15):
Structural Obstruction #15 Forensics (Under-Linking Beta-Sign Inversion Trap & Late-Epoch
Link Starvation / Filamentation on C-14D UV Trajectories) and Pure-Order Signed Monotone
Volume-Covariant Glaser-Surya CSRG (VCSRG45-SGN, mode = 45).

Block A1:
  * 4/4 0-bit backward compatibility vs LIB14_ORIG (CSRG41, DYAD42, LF37, VCSRG44 under MSHYB_G35)
  * VCSRG45-SGN checkpoint split exactness (140 -> 256, 0-bit identical mat/trace/gate/dloc)
  * Two-field matter_mode=3 -> 1 exact reduction & online==offline verification under VCSRG45-SGN
  * Obstruction #15 forensic diagnosis on saved C-14D vs C-13D large-N matrices:
      exact late-half link degree k_late, Hasse height H_poset, d_loc_end, lam_lf_end,
      fraction of late vertices below lower band a_lo * f0_pred (beta-sign inversion rate!),
      and Mirror #17 spectral Fiedler lambda_2 & augmented Forman-Ricci collapse on C14D U2@8k.
Block A2:
  * Head-to-head N=1024 comparison (4 reps x 2 arms: Arm 4D & Arm UV Cov(4,4)) of
    C15_MSHYB_VCSRG45 vs C14_MSHYB_VCSRG44, C13_MSHYB_CSRG41, and C13_MSHYB_DYAD42
    on G9 (R_C10, H_LC), G12 (kappa2), interior sub-diamond G10/G11, Mirror #16, and Mirror #17.
Block A3:
  * Zero-relaxation 12-Gate Dodeca Audit at N=512 (8 reps, matched seed 1332000):
    REF_MINK4D, C15_MSHYB_VCSRG45, C15_MSHYB_VCSRG45_UV, C14_MSHYB_VCSRG44, C13_MSHYB_CSRG41
    + Mirror #14, Mirror #15, Mirror #16, and Mirror #17 audit on 4-rep emergent ensembles.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import sys
import tempfile
import time
import zlib
import numpy as np

C15_DIR = os.path.dirname(os.path.abspath(__file__))
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
for _d in (C15_DIR, C14_DIR, C13_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c14_common_20261228 as c14  # noqa: E402
import c15_common_20261228 as c15  # noqa: E402


def obs15_forensic_matrix(label: str, N: int, mat: bytes, seed: int, a_lo: float = 0.50) -> dict:
    """Exact past-cone link-starvation, under-linking band-violation, and Mirror #17 forensics."""
    A = np.frombuffer(mat, dtype=np.uint8).reshape(N, N)
    # Upper triangular: A[y, x] == 1 iff y < x; column x is J^-(x)
    A_f = A.astype(np.float32)
    I_mat = (A_f @ A_f).astype(np.int32)
    pcnt = A.sum(axis=0).astype(np.int32)
    links_in = ((A == 1) & (I_mat == 0)).sum(axis=0).astype(np.int32)
    tot_pairs = int(pcnt.sum())
    tot_links = int(links_in.sum())
    n_min = int((pcnt == 0).sum())
    vbar = float(tot_pairs) / max(1, N - n_min)
    rho = 2.0 * tot_pairs / max(1, N * (N - 1))
    d_mm = c15.inv_mm(rho)
    f0_glob = float(tot_links) / max(1, tot_pairs)

    late_mask = (np.arange(N) >= N // 2) & (pcnt >= 8)
    late_k = links_in[late_mask].astype(np.float64)
    late_v = pcnt[late_mask].astype(np.float64)
    f0_late = late_k / late_v
    v_ratio = np.clip(late_v / max(1.0, vbar), 0.25, 6.0)
    f0_pred = f0_glob * (v_ratio ** (-2.0 / d_mm))
    ratio_vcov = f0_late / np.maximum(1e-12, f0_pred)
    frac_below_alo = float(np.mean(ratio_vcov < a_lo))
    frac_above_136 = float(np.mean(ratio_vcov > 1.36))

    m9 = c15.eval_mirror9_c10_ensemble(N, [mat], seed)
    m12 = c15.eval_mirror12_single(N, mat, seed=seed + 31)
    c12 = c15.classify_mirror12(m12)
    m16 = c15.eval_mirror16_single(N, mat, n_probes=32, n_bases=16)
    m17 = c15.eval_mirror17_single(N, mat)
    return {
        "label": label, "N": N,
        "d_MM": round(d_mm, 4),
        "k_late_mean": round(float(np.mean(late_k)), 2),
        "k_late_med": round(float(np.median(late_k)), 2),
        "kbar_H": round(m16["kbar_H"], 2),
        "H_poset": int(m16["H_poset"]),
        "f0_over_f0pred_med": round(float(np.median(ratio_vcov)), 4),
        "frac_below_a_lo_050": round(frac_below_alo, 4),
        "frac_above_a_hi_136": round(frac_above_136, 4),
        "R_C10": round(m9["adaptive_eps"]["mean_R_bulk"], 4),
        "H_LC": round(m9["adaptive_eps"]["huygens_ratio"], 4),
        "G9": bool(m9["classification"]["gate9_pass"]),
        "kappa2": round(m12["kappa2"], 4),
        "G12": bool(c12["gate12_pass"]),
        "m17_lam2_fiedler": round(m17["lam2_fiedler"], 5),
        "m17_phi_diam": round(m17["phi_diam"], 4),
        "m17_Faug_mean": round(m17["Faug_mean"], 2),
        "m17_Sn8": round(m17["S_vn_norm_t8"], 4),
    }


def run_a1() -> dict:
    t0 = time.time()
    print("=== Block A1: 4/4 0-Bit Compat, VCSRG45-SGN Ckpt Exactness & Obstruction #15 Forensics ===", flush=True)
    compat = {}
    s32 = c15.gen_mink(4, 32, random.Random(15001))
    for name, cfg_leg in [
        ("CSRG41", c15.with_mshyb_gate(c15.CFG_CSRG41, gate_mode=5)),
        ("DYAD42", c15.with_mshyb_gate(c15.CFG_DYAD42, gate_mode=5)),
        ("LF37", c15.with_mshyb_gate(c15.CFG_LF37, gate_mode=5)),
        ("VCSRG44", dict(c14.CFG_C14_VCSRG44)),
    ]:
        c14.LIB14 = c15.LIB14_ORIG
        c15.c13c.LIB13 = c15.LIB14_ORIG
        c15.c12c.LIB12 = c15.LIB14_ORIG
        c15.c11c.LIB11 = c15.LIB14_ORIG
        m14, t14, _, g14, d14, _ = c14.grow_c14_mat(256, cfg_leg, 15001, s32)
        c14.LIB14 = c15.LIB15
        c15.c13c.LIB13 = c15.LIB15
        c15.c12c.LIB12 = c15.LIB15
        c15.c11c.LIB11 = c15.LIB15
        m15, t15, _, g15, d15, _ = c15.grow_c15_mat(256, cfg_leg, 15001, s32)
        ok = (m14 == m15 and t14 == t15 and g14 == g15 and d14 == d15)
        assert ok, f"0-bit compat vs LIB14_ORIG failed for {name}"
        compat[name] = {
            "N": 256,
            "zero_bit_diff_vs_c14": True,
            "mat_sha256_prefix": hashlib.sha256(m15).hexdigest()[:16],
        }
        print(f"  [COMPAT] {name:8s}: PASS ({compat[name]['mat_sha256_prefix']})", flush=True)

    # Checkpoint split exactness for VCSRG45-SGN (mode=45 + MSHYB_G35)
    cfg_v = dict(c15.CFG_C15_VCSRG45)
    s32b = c15.gen_mink(4, 32, random.Random(15009))
    m_full, tr_f, _, gt_f, dl_f, _ = c15.grow_c15_mat(256, cfg_v, 15009, s32b)
    with tempfile.NamedTemporaryFile(suffix=".ckpt", delete=False) as tf:
        ckp = tf.name
    try:
        c15.grow_c15_mat(256, cfg_v, 15009, s32b, stop_n=140, ckpt_out=ckp)
        m_sp, tr_s, _, gt_s, dl_s, _ = c15.grow_c15_mat(256, cfg_v, 15009, s32b, ckpt_in=ckp)
        ckpt_ok = (m_full == m_sp and tr_f == tr_s and gt_f == gt_s and dl_f == dl_s)
        assert ckpt_ok, "VCSRG45-SGN ckpt split exactness failed!"
    finally:
        if os.path.exists(ckp):
            os.remove(ckp)
    print(f"  [CKPT]   VCSRG45-SGN 140->256 exact: {ckpt_ok}", flush=True)

    # Two-field reduction & online==offline verification under VCSRG45-SGN
    x1, x2 = c15.find_spacelike_source_pair(32, s32b)
    J1 = [8.0 if i == x1 else 0.0 for i in range(256)]
    J2_z = [0.0] * 256
    J2_on = [8.0 if i == x2 else 0.0 for i in range(256)]
    cfg_m1 = dict(cfg_v, matter_mode=1, matter_kappa=-1.0, matter_m=0.0)
    cfg_m3z = dict(cfg_v, matter_mode=3, matter_kappa=-1.0, matter_m=0.0, matter_kappa2=-1.0, matter_m2=0.5)
    m_m1, _, _, _, _, p1_m1 = c15.grow_c15_mat(256, cfg_m1, 15009, s32b, matter_src_J=J1)
    m_m3z, _, _, _, _, p1_m3z, p2_m3z = c15.grow_c15_mat(
        256, cfg_m3z, 15009, s32b, matter_src_J=J1, matter_src_J2=J2_z, return_phi2=True
    )
    m3_red_ok = (m_m1 == m_m3z and p1_m1 == p1_m3z and max(abs(x) for x in p2_m3z) == 0.0)
    assert m3_red_ok
    cfg_m3 = dict(cfg_v, matter_mode=3, matter_kappa=-1.0, matter_m=0.0, matter_kappa2=-1.0, matter_m2=0.5)
    m_m3, _, _, _, _, p1_on, p2_on = c15.grow_c15_mat(
        256, cfg_m3, 15009, s32b, matter_src_J=J1, matter_src_J2=J2_on, return_phi2=True
    )
    p1_off, lk1 = c15.solve_johnston_field(256, m_m3, 0.0, J1)
    p2_off, lk2 = c15.solve_johnston_field(256, m_m3, 0.5, J2_on)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(256))
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(256))
    assert lk1 == 0.0 and lk2 == 0.0 and d1 < 1e-13 and d2 < 1e-13

    # Obstruction #15 Forensics on C-14D vs C-13D saved large-N matrices
    print("  [OBS15]  Forensic link-starvation & beta-sign inversion audit on C-14D vs C-13D...", flush=True)
    targets = [
        ("C14_VCSRG44_S978_4096", os.path.join(C14_DIR, "_c14_mats", "C14_VCSRG44_N4096_S978.zlib"), 4096, 15021),
        ("C14_UV_U1_4096",        os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N4096_U1.zlib"), 4096, 15022),
        ("C14_UV_U2_4096",        os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N4096_U2.zlib"), 4096, 15023),
        ("C14_UV_U3_4096",        os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N4096_U3.zlib"), 4096, 15024),
        ("C14_VCSRG44_S978_8192", os.path.join(C14_DIR, "_c14_mats", "C14_VCSRG44_N8192_S978.zlib"), 8192, 15025),
        ("C14_UV_U2_8192",        os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N8192_U2.zlib"), 8192, 15026),
        ("C13_UV_U2_8192",        os.path.join(C13_DIR, "_c13_mats", "C13_UV_COV44_MSHYB_N8192_U2.zlib"), 8192, 15027),
    ]
    obs15_diag = {}
    for lbl, zp, N, sd in targets:
        mat = zlib.decompress(open(zp, "rb").read())
        row = obs15_forensic_matrix(lbl, N, mat, sd)
        obs15_diag[lbl] = row
        print(
            f"    {lbl:22s}: k_late={row['k_late_mean']:5.1f} H={row['H_poset']:2d} "
            f"p(<0.50)={row['frac_below_a_lo_050']:.3f} R={row['R_C10']:+.3f} Hlc={row['H_LC']:.2f} "
            f"k2={row['kappa2']:.3f} lam2={row['m17_lam2_fiedler']:.5f} Faug={row['m17_Faug_mean']:+7.1f}",
            flush=True,
        )

    return {
        "c14_zero_bit_compat": compat,
        "vcsrg45_ckpt_split_140_256_exact": ckpt_ok,
        "twofield_m3_to_m1_exact": m3_red_ok,
        "twofield_online_offline_max_diff": [float(d1), float(d2)],
        "twofield_acausal_leak": [float(lk1), float(lk2)],
        "obstruction15_forensics": obs15_diag,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_a2_arm(arm: str, reps: int = 4) -> dict:
    """Head-to-head N=1024 comparison: C15_VCSRG45 vs C14_VCSRG44, C13_CSRG41, C13_DYAD42."""
    t0 = time.time()
    print(f"\n=== Block A2 ({arm}): N=1024 Head-to-Head ({reps} reps x 4 dynamics, MSHYB_G35) ===", flush=True)
    N = 1024
    sb = 1520000 if arm == "UV" else 1525000
    if arm == "UV":
        seeds_32, uv_meta = c15.draw_cov44_uv_seeds(reps, 32, sb)
    else:
        seeds_32 = [c15.gen_mink(4, 32, random.Random(sb + r * 97 + 777)) for r in range(reps)]
        uv_meta = None

    models = [
        ("C15_MSHYB_VCSRG45", dict(c15.CFG_C15_VCSRG45)),
        ("C14_MSHYB_VCSRG44", dict(c14.CFG_C14_VCSRG44)),
        ("C13_MSHYB_CSRG41",  c15.with_mshyb_gate(c15.CFG_CSRG41, gate_mode=5)),
        ("C13_MSHYB_DYAD42",  c15.with_mshyb_gate(c15.CFG_DYAD42, gate_mode=5)),
    ]
    rows = {}
    max_pur4 = 0.0
    for mi, (mname, cfg) in enumerate(models):
        mats, ds, dlocs, gbars, gends, lams = [], [], [], [], [], []
        for r in range(reps):
            sd = sb + 100 + r * 97
            mat, tr, _, gt, dl, _ = c15.grow_c15_mat(N, cfg, sd, seeds_32[r])
            mats.append(mat)
            ds.append(c15.xray_c9(N, mat, sd + 19)["d_MM"])
            dlocs.append(dl[-1])
            gbars.append(sum(gt[32:]) / (N - 32))
            gends.append(gt[-1])
            lams.append(tr[-1])
        m9 = c15.eval_mirror9_c10_ensemble(N, mats, sb + 500 + mi * 30)
        m12 = c15.eval_mirror12_ensemble(N, mats, sb + 800 + mi * 30)
        m16 = c15.eval_mirror16_ensemble(N, mats, n_probes=32, n_bases=16)
        m17 = c15.eval_mirror17_ensemble(N, mats)

        s10_l, s11_l = [], []
        for r in range(reps):
            sq, ps = c15.eval_subdiamond_qft_c11(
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
            "sub_n": sub_n, "sub_G10": sub_g10, "sub_G11": sub_g11,
            "mirror16_dS_ir": m16["dS_ir_mean"],
            "mirror16_H": m16["H_poset_mean"],
            "mirror16_Theta23": m16["Theta_23_mean"],
            "mirror17_lam2": m17["lam2_fiedler_mean"],
            "mirror17_phi_diam": m17["phi_diam_mean"],
            "mirror17_Faug": m17["Faug_mean"],
            "mirror17_Sn8": m17["S_vn_norm_t8_mean"],
            "max_acausal": float(max(m9["adaptive_eps"]["acausal_leakage"], m12["stats"]["acausal_leakage"])),
            "mirror16_max_dirich_err": m16["max_lap_dirichlet_err"],
            "mirror17_max_handshaking_err": m17["max_handshaking_err"],
            "mirror17_max_triangles": m17["max_n_triangles"],
        }
        rows[mname] = ent
        print(
            f"  [{arm}] {mname:18s} | d={ent['d_1024']:.3f} g={ent['g_end']:.3f} lam={ent['lam_end']:.2f} "
            f"| R={ent['R_C10']:+.3f}({ent['G9_C10']}) k2={ent['kappa2']:.3f}({ent['G12']}) "
            f"| Sub={sub_g10}/{sub_g11} | M17 lam2={ent['mirror17_lam2']:.4f} Faug={ent['mirror17_Faug']:+.1f}",
            flush=True,
        )

    return {
        "arm": arm, "N": N, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "uv_seed_meta": uv_meta, "max_sj4_purity": max_pur4, "results": rows,
    }


def run_a3(reps: int = 8) -> dict:
    """Zero-relaxation 12-Gate Dodeca Audit at N=512 (8 reps, exact matched seed 1332000) + M14-M17."""
    t0 = time.time()
    print(f"\n=== Block A3: Zero-Relaxation 12-Gate Dodeca Audit at N=512 ({reps} reps) + M14-M17 ===", flush=True)
    uv_seeds, uv_meta = c15.draw_cov44_uv_seeds(reps, 32, 1335000)
    models = [
        ("REF_MINK4D",           None, None, False, False, 1330000),
        ("C15_MSHYB_VCSRG45",    dict(c15.CFG_C15_VCSRG45), None, False, False, 1332000),
        ("C15_MSHYB_VCSRG45_UV", dict(c15.CFG_C15_VCSRG45), uv_seeds, True, True, 1334000),
        ("C14_MSHYB_VCSRG44",    dict(c14.CFG_C14_VCSRG44), None, False, False, 1332000),
        ("C13_MSHYB_CSRG41",     c15.with_mshyb_gate(c15.CFG_CSRG41, gate_mode=5), None, False, False, 1332000),
    ]
    res = {}
    max_pur = 0.0
    for name, cfg, uvs, e_sl, e_sd, msb in models:
        r, p = c15.run_c15_n512_12gate_model(
            name, cfg, reps, msb, uv_seeds=uvs, eval_ir_slice=e_sl, eval_ir_subdiam=e_sd
        )
        em_mats = []
        for rr in range(4):
            sd = msb + rr * 97
            if cfg is None:
                em_mats.append(c15.gen_mink(4, 512, random.Random(sd)))
            else:
                s_in = uvs[rr] if uvs is not None else c15.gen_mink(4, 32, random.Random(sd + 777))
                m, _, _, _, _, _ = c15.grow_c15_mat(512, cfg, sd, s_in)
                em_mats.append(m)
        r["mirror14_4rep"] = c15.eval_mirror14_ensemble(512, em_mats, eps_in=0.0, eps_floor=0.004, n_cuts=12)
        r["mirror15_4rep"] = c15.eval_mirror15_ensemble(512, em_mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
        r["mirror16_4rep"] = c15.eval_mirror16_ensemble(512, em_mats, n_probes=48, n_bases=24)
        r["mirror17_4rep"] = c15.eval_mirror17_ensemble(512, em_mats)
        res[name] = r
        max_pur = max(max_pur, p)
        print(
            f"  [12G+M14-17] {name:22s}: score={r['gates_passed_12']}/12 "
            f"| M14_GS={r['mirror14_4rep']['max_green_stokes_err']:.1e} "
            f"| M16_dir={r['mirror16_4rep']['max_lap_dirichlet_err']:.1e} "
            f"| M17_tri={r['mirror17_4rep']['max_n_triangles']:.0f} lam2={r['mirror17_4rep']['lam2_fiedler_mean']:.4f} Faug={r['mirror17_4rep']['Faug_mean']:+.1f}",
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
    parts_dir = os.path.join(C15_DIR, "_c15a_parts")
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
        out_path = os.path.join(C15_DIR, "c15a_vcsrg45_study_20261228.json")
        payload = {
            "track": "C-15A",
            "title": "Structural Obstruction #15 Forensics & Pure-Order Signed Monotone Volume-Covariant Glaser-Surya CSRG (VCSRG45-SGN)",
            "vcsrg45_params": c15.VCSRG45_PARAMS,
            "block_a1_compat_and_obstruction15": parts["a1"],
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
