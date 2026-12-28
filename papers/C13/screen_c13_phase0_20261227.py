#!/usr/bin/env python3
"""Phase-0 Verification & Screening for Cosmogenesis Paper 14 (C-13 V1):
  1. 0-bit backward compatibility (LIB13 vs LIB12_ORIG) + MSHYB_G35 checkpoint bit-exactness.
  2. Two-field retarded matter (matter_mode=3) 0-bit reduction & online==offline verification.
  3. MSHYB_G35 (gate_mode=5, uncapped) N=512 Double 12/12 + N=1024 UV Pareto cure check.
  4. Mirror #15 C99+LAPACK sanity & N=8192 speed check.
"""
from __future__ import annotations

import os
import random
import sys
import tempfile
import time
import zlib

C13_DIR = os.path.dirname(os.path.abspath(__file__))
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
for _d in (C13_DIR, C12_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c12_common_20261227 as c12  # noqa: E402
import c13_common_20261227 as c13  # noqa: E402
import run_c12b_mirror14_conservation_20261227 as c12b  # noqa: E402


def main():
    t0 = time.time()
    print("=== 1) C-12 -> C-13 0-BIT BACKWARD COMPATIBILITY & CKPT BIT-EXACTNESS ===", flush=True)
    for name, base_cfg in [("CSRG41", c13.CFG_CSRG41), ("DYAD42", c13.CFG_DYAD42), ("LF37", c13.CFG_LF37)]:
        cfg12 = c13.with_gate(base_cfg, gate_mode=4, d0=3.5, w=0.3, alpha=0.05,
                              scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=128, scov_hi_cap=384)
        s32 = c13.gen_mink(4, 32, random.Random(13001))
        # Run with LIB12_ORIG
        c12.LIB12 = c13.LIB12_ORIG
        c13.c11c.LIB11 = c13.LIB12_ORIG
        m12, _, _, g12, _, _ = c12.grow_c12_mat(256, cfg12, 13001, s32)
        # Run with LIB13
        c12.LIB12 = c13.LIB13
        c13.c11c.LIB11 = c13.LIB13
        m13, _, _, g13, _, _ = c13.grow_c13_mat(256, cfg12, 13001, s32)
        assert m12 == m13 and g12 == g13, f"0-bit compat FAILED for {name}!"
        print(f"  [0-BIT COMPAT] {name:8s}: PASS (mat & gate_trace 0-bit identical to LIB12)", flush=True)

    # Checkpoint split bit-exactness for gate_mode=5 (MSHYB_G35, uncapped)
    cfg_hyb = c13.with_mshyb_gate(c13.CFG_CSRG41, gate_mode=5)
    s32 = c13.gen_mink(4, 32, random.Random(13009))
    m_full, tr_f, _, gt_f, dl_f, _ = c13.grow_c13_mat(256, cfg_hyb, 13009, s32)
    with tempfile.NamedTemporaryFile(suffix=".ckpt", delete=False) as tf:
        ckp = tf.name
    try:
        c13.grow_c13_mat(256, cfg_hyb, 13009, s32, stop_n=140, ckpt_out=ckp)
        m_sp, tr_s, _, gt_s, dl_s, _ = c13.grow_c13_mat(256, cfg_hyb, 13009, s32, ckpt_in=ckp)
        assert m_full == m_sp and gt_f == gt_s and dl_f == dl_s, "MSHYB ckpt split mismatch!"
        print("  [MSHYB CKPT]   split 140->256: PASS (0-bit identical mat/gate/dloc)", flush=True)
    finally:
        if os.path.exists(ckp):
            os.remove(ckp)

    print("\n=== 2) TWO-FIELD RETARDED MATTER (matter_mode=3) EXACT INVARIANTS ===", flush=True)
    N_m = 256
    x1, x2 = c13.find_spacelike_source_pair(32, s32)
    J1 = [8.0 if i == x1 else 0.0 for i in range(N_m)]
    J2_zero = [0.0] * N_m
    J2_on = [8.0 if i == x2 else 0.0 for i in range(N_m)]
    cfg_m1 = dict(cfg_hyb, matter_mode=1, matter_kappa=-1.5, matter_m=0.5)
    cfg_m3_z = dict(cfg_hyb, matter_mode=3, matter_kappa=-1.5, matter_m=0.5, matter_kappa2=-1.5, matter_m2=2.0)
    m_m1, _, _, _, _, p1_m1 = c13.grow_c13_mat(N_m, cfg_m1, 13009, s32, matter_src_J=J1)
    m_m3z, _, _, _, _, p1_m3z, p2_m3z = c13.grow_c13_mat(
        N_m, cfg_m3_z, 13009, s32, matter_src_J=J1, matter_src_J2=J2_zero, return_phi2=True
    )
    assert m_m1 == m_m3z and p1_m1 == p1_m3z and max(abs(x) for x in p2_m3z) == 0.0, "matter_mode=3 reduction failed!"
    print("  [M3->M1 0-BIT] J2=0 exact reduction: PASS (0-bit identical mat & phi1, phi2==0.0)", flush=True)

    cfg_m3 = dict(cfg_hyb, matter_mode=3, matter_kappa=-1.5, matter_m=0.0, matter_kappa2=-1.5, matter_m2=2.0)
    m_m3, _, _, _, _, p1_on, p2_on = c13.grow_c13_mat(
        N_m, cfg_m3, 13009, s32, matter_src_J=J1, matter_src_J2=J2_on, return_phi2=True
    )
    p1_off, lk1 = c13.solve_johnston_field(N_m, m_m3, 0.0, J1)
    p2_off, lk2 = c13.solve_johnston_field(N_m, m_m3, 2.0, J2_on)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(N_m))
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(N_m))
    assert lk1 == 0.0 and lk2 == 0.0 and d1 == 0.0 and d2 < 1e-13, f"M3 offline check failed: {lk1}, {lk2}, {d1}, {d2}"
    print(f"  [M3 TWO-FIELD] m1=0.0 & m2=2.0: PASS (leak1={lk1}, leak2={lk2}, diff1={d1:.2e}, diff2={d2:.2e})", flush=True)

    print("\n=== 3) MSHYB_G35 (gate_mode=5, UNCAPPED) N=512 DODECA & N=1024 UV PARETO CHECK ===", flush=True)
    for idx, (name, base_cfg) in enumerate([("MSHYB_CSRG41", c13.CFG_CSRG41), ("MSHYB_DYAD42", c13.CFG_DYAD42)]):
        cfg = c13.with_mshyb_gate(base_cfg, gate_mode=5)
        r, _ = c13.run_c13_n512_12gate_model(name, cfg, reps=8, seed_base=1230000 + idx * 1000)
        failed = [k for k, v in r["gates"].items() if not v]
        k2v = r["mirror12"].get("kappa2_mean", r["mirror12"].get("kappa2", 0.0))
        print(f"  N=512 {name:14s}: {r['gates_passed_12']}/12 | d={r['d_512']:.3f} g_bar={r['gate_512_traj_mean']:.3f} k2={k2v:.3f} failed={failed}", flush=True)

    # N=1024 Arm UV (4 reps, genuine Cov(4,4) 2D UV seeds!)
    uv_seeds, _ = c13.draw_cov44_uv_seeds(4, seed_base=1320000)
    print("  --- N=1024 Arm UV (4 reps, Cov(4,4) 2D seeds) ---", flush=True)
    for fam_name, base_cfg in [("CSRG41", c13.CFG_CSRG41), ("DYAD42", c13.CFG_DYAD42), ("LF37", c13.CFG_LF37)]:
        cfg = c13.with_mshyb_gate(base_cfg, gate_mode=5)
        mats, ds, gms, ges = [], [], [], []
        for r in range(4):
            m, _, _, gt, _, _ = c13.grow_c13_mat(1024, cfg, 1320100 + r * 97, uv_seeds[r])
            mats.append(m)
            ds.append(c13.xray_c9(1024, m, 1320100 + r * 97 + 19)["d_MM"])
            gms.append(sum(gt[32:]) / (1024 - 32))
            ges.append(gt[-1])
        m9 = c13.eval_mirror9_c10_ensemble(1024, mats)
        m12 = c13.eval_mirror12_ensemble(1024, mats)
        print(f"  UV1024 {fam_name:8s} MSHYB: d={sum(ds)/4:.3f} g_bar={sum(gms)/4:.3f} g_end={sum(ges)/4:.3f} | R={m9['R_bulk_mean']:+.3f} G9={m9['G9_pass']} | k2={m12['kappa2_mean']:.3f} G12={m12['G12_pass']}", flush=True)

    print("\n=== 4) MIRROR #15 C99+LAPACK FAST SANITY & N=8192 SPEED CHECK ===", flush=True)
    for nm in ["MINK_4D", "KR_3LYR", "DS4_L092", "ADS4_H085", "PPW4_plus", "PPW4_cross", "SCHW_M030"]:
        mats = [c12b.gen_gr_spacetime(nm, 512, 1330000 + r * 31) for r in range(4)]
        m15 = c13.eval_mirror15_ensemble(512, mats)
        print(f"  M15 {nm:12s}: jP={m15['max_j_peierls_err']:.2e} bdP={m15['max_bd_peierls_err']:.2e} lk={m15['max_j_micro_leak']:.1e}/{m15['max_bd_micro_leak']:.1e} wake={m15['j_wake_m1_mean']:.4f}/{m15['j_wake_m2_mean']:.4f} SkyS3={m15['sky_S3_mean']:.4f} SkyPR={m15['sky_PR_mean']:.4f}", flush=True)

    z8k = os.path.join(C12_DIR, "_c12_mats", "C12_SCOV_CSRG_N8192_S978.zlib")
    if os.path.isfile(z8k):
        t1 = time.time()
        m8 = zlib.decompress(open(z8k, "rb").read())
        r8 = c13.eval_mirror15_single(8192, m8)
        print(f"  M15 N=8192 S978 ({time.time()-t1:.2f}s): jP={r8['j_peierls_err_max']:.2e} bdP={r8['bd_peierls_err']:.2e} lk={r8['j_micro_leak']:.1e}/{r8['bd_micro_leak']:.1e} SkyS3={r8['sky_S3']:.4f} SkyPR={r8['sky_PR']:.4f}", flush=True)

    print(f"\nDONE Phase-0 verification in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
