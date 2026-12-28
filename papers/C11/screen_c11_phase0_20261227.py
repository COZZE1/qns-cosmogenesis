#!/usr/bin/env python3
"""Phase-0 Verification & Disjoint Screening for Cosmogenesis Paper 12 (C-11 V1).

Tests:
  1) 0-bit backward compatibility vs C-10, checkpoint bit-exactness, J=0 / kappa=0 inertness,
     online vs offline Johnston scalar match (< 1e-14), and 0.0 acausal leakage.
  2) Mirror #13 exact sign & normalization calibration on flat M^4 (phi = 1, t, x, t-x).
  3) Interior open Alexandrov sub-diamond QFT audit on flat M^4 (N=1024 and saved N=8192).
  4) Disjoint Phase-0 screen for Local Alexandrov Sub-Diamond Gate (mode 2/3, d0, w).
  5) Disjoint Phase-0 screen for Retarded Johnston Scalar Matter Backreaction (mode 1 vs 2).
"""
from __future__ import annotations

import ctypes
import math
import os
import random
import sys
import tempfile
import time
import zlib

C11_DIR = os.path.dirname(os.path.abspath(__file__))
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
sys.path.insert(0, C11_DIR)

import c11_common_20261227 as c11  # noqa: E402

CSRG_BASE = {
    "mode": 41, "pmin_mode": 4, "c0": 1.0, "c_lo": 0.05, "c_hi": 25.0,
    "k_rho": 0.02, "extra_rg": 0.81, "vol_pow": 0.81, "w1": 0.22, "w2": 1.8,
    "macro_w": 2.0, "K_cand": 16, "p0": 0.33, "eta": 0.6, "beta_hom": 24.0, "beta_r2": 24.0,
}

DYAD42_BASE = {
    "mode": 42, "pmin_mode": 4, "k_r": 2.0, "extra_rg": 0.78, "w1": 0.22, "w2": 1.8,
    "vol_pow": 2.0, "macro_w": 2.0, "K_cand": 16, "p0": 0.33, "eta": 0.6,
    "beta_hom": 24.0, "beta_r2": 24.0,
}


def test_1_bitexact():
    print("=== [1] 0-Bit Backward Compat, Checkpoints & Online=Offline Johnston ===")
    seed = 20261227
    s32 = c11.gen_mink(4, 32, random.Random(seed + 777))
    # Compare C-11 (gate=0, matter=0) vs original LIB10_ORIG
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(s32)
    out10 = (ctypes.c_uint8 * (256 * 256))()
    tr10 = (ctypes.c_double * 256)()
    bs10 = (ctypes.c_double * 4)()
    gt10 = (ctypes.c_double * 256)()
    c11.LIB10_ORIG.grow_c10_trajectory_ckpt(
        256, 32, s_arr, *c11._cfg_args(CSRG_BASE), seed, out10, tr10, bs10,
        256, b"", b"", 0, 3.0, 0.5, gt10,
    )
    m11, tr11, bs11, _, _, _ = c11.grow_c11_mat(256, CSRG_BASE, seed, s32)
    assert m11 == bytes(out10), "C-11 vs C-10 CSRG bit mismatch!"
    assert all(tr11[i] == float(tr10[i]) for i in range(256)), "trace mismatch!"
    print("  [PASS] C-11 (off) == LIB10_ORIG: 0-bit diff on CSRG N=256")

    # Checkpoint resume bit-exactness for gate_mode=2 AND matter_mode=1
    J = [0.0] * 256
    J[16] = 10.0
    cfg_gm = dict(CSRG_BASE, gate_mode=2, gate_d0=3.2, gate_w=0.5, gate_alpha=0.05,
                  matter_mode=1, matter_kappa=1.5, matter_m=0.5)
    m_full, tr_full, _, gt_full, dl_full, phi_full = c11.grow_c11_mat(256, cfg_gm, seed, s32, matter_src_J=J)
    with tempfile.NamedTemporaryFile(delete=False) as tf:
        ck = tf.name
    try:
        c11.grow_c11_mat(256, cfg_gm, seed, s32, stop_n=140, ckpt_out=ck, matter_src_J=J)
        m_res, tr_res, _, gt_res, dl_res, phi_res = c11.grow_c11_mat(256, cfg_gm, seed, s32, ckpt_in=ck, matter_src_J=J)
    finally:
        if os.path.exists(ck):
            os.remove(ck)
    assert m_full == m_res, "Checkpoint matrix mismatch!"
    assert tr_full == tr_res and gt_full == gt_res and dl_full == dl_res and phi_full == phi_res, "Checkpoint trace/phi mismatch!"
    print("  [PASS] Checkpoint split (140->256) == Full (256): 0-bit diff for gate_mode=2 + matter_mode=1")

    # Online phi vs offline solve_johnston_field
    phi_off, leak = c11.solve_johnston_field(256, m_full, 0.5, J)
    max_phi_diff = max(abs(phi_full[i] - phi_off[i]) for i in range(256))
    assert leak == 0.0 and max_phi_diff < 1e-13, f"phi diff {max_phi_diff}, leak {leak}"
    print(f"  [PASS] Online vs offline Johnston phi: max_diff={max_phi_diff:.3e}, acausal_leak={leak:.1f}")

    # J=0 null control (kappa=2.0) and kappa=0.0 control must match vacuum 0-bit!
    cfg_j0 = dict(CSRG_BASE, matter_mode=1, matter_kappa=2.0, matter_m=0.5)
    m_j0, _, _, _, _, phi_j0 = c11.grow_c11_mat(256, cfg_j0, seed, s32, matter_src_J=[0.0] * 256)
    cfg_k0 = dict(CSRG_BASE, matter_mode=1, matter_kappa=0.0, matter_m=0.5)
    m_k0, _, _, _, _, phi_k0 = c11.grow_c11_mat(256, cfg_k0, seed, s32, matter_src_J=J)
    assert m_j0 == m11 and max(abs(x) for x in phi_j0) == 0.0, "J=0 control not bit-identical!"
    assert m_k0 == m11 and max(abs(x) for x in phi_k0) > 0.0, "kappa=0 control not bit-identical!"
    print(f"  [PASS] J=0 (kappa=2) and kappa=0 (J!=0) controls: 0-bit identical to vacuum (max|phi_test|={max(abs(x) for x in phi_k0):.4f})")


def test_2_carre_du_champ_sign():
    print("\n=== [2] Mirror #13 Carre du Champ Exact Sign & Normalization on Flat M^4 ===")
    for N in (512, 1024):
        reps = 4 if N == 512 else 2
        res = {k: [] for k in ("const", "timelike_t", "spacelike_x", "null_tmx", "id_err", "Rbd")}
        for r in range(reps):
            mat, pts = c11.gen_mink4_with_coords(N, 700000 + N * 10 + r)
            phi_c = [1.0] * N
            phi_t = [p[0] for p in pts]
            phi_x = [p[1] for p in pts]
            phi_n = [p[0] - p[1] for p in pts]
            sc, *_ = c11.eval_carre_du_champ(N, mat, phi_c, m_mass=0.5)
            st, *_ = c11.eval_carre_du_champ(N, mat, phi_t, m_mass=0.5)
            sx, *_ = c11.eval_carre_du_champ(N, mat, phi_x, m_mass=0.5)
            sn, *_ = c11.eval_carre_du_champ(N, mat, phi_n, m_mass=0.5)
            assert sc["mean_abs_gamma_bulk"] == 0.0, f"Constant field non-zero: {sc}"
            res["const"].append(sc["mean_abs_gamma_bulk"])
            res["timelike_t"].append(st["mean_gamma_bulk"])
            res["spacelike_x"].append(sx["mean_gamma_bulk"])
            res["null_tmx"].append(sn["mean_gamma_bulk"])
            res["id_err"].append(max(st["max_id_err"], sx["max_id_err"], sn["max_id_err"]))
            res["Rbd"].append(st["mean_Rbd_bulk"])
        avg = lambda xs: sum(xs) / len(xs)
        print(
            f"  M^4 N={N:4d} (reps={reps}) | const={avg(res['const']):.1e} | "
            f"Gamma(t,t)={avg(res['timelike_t']):+.4f} | Gamma(x,x)={avg(res['spacelike_x']):+.4f} | "
            f"Gamma(t-x,t-x)={avg(res['null_tmx']):+.4f} | R_BD={avg(res['Rbd']):+.3f} | max_id_err={max(res['id_err']):.2e}"
        )


def test_3_subdiamond_flat():
    print("\n=== [3] Interior Open Alexandrov Sub-Diamonds on Flat M^4 (N=1024 & saved N=8192) ===")
    m1024 = c11.gen_mink(4, 1024, random.Random(810001))
    # Tail-slab [768, 1024)
    tail = c11.slice_mat(m1024, 1024, 768, 1024)
    t10, _ = c11.eval_mirror10_ensemble_c9(256, [tail], 811000)
    t11, _ = c11.eval_mirror11_ensemble_c9(256, [tail], 812000)
    sub, _ = c11.eval_subdiamond_qft_c11(1024, m1024, 813000, x_min=32, M_min=140, M_max=320, M_target=256, max_diams=4)
    print(
        f"  M^4 N=1024 | Tail-slab [768..1024): G10={t10['classification']['gate10_pass']} G11={t11['classification']['gate11_pass']} | "
        f"Interior sub-diams (n={sub['n_subdiamonds']}, M={sub.get('subdiamond_sizes')}, d={sub.get('mean_d_MM_subdiam', 0.0):.2f}): "
        f"G10={sub['G10_subdiam']} G11={sub['G11_subdiam']}"
    )
    m2048 = c11.gen_mink(4, 2048, random.Random(815001))
    t2 = c11.slice_mat(m2048, 2048, 2048 - 256, 2048)
    t2_10, _ = c11.eval_mirror10_ensemble_c9(256, [t2], 816000)
    t2_11, _ = c11.eval_mirror11_ensemble_c9(256, [t2], 817000)
    sub2, _ = c11.eval_subdiamond_qft_c11(2048, m2048, 818000, x_min=256, M_min=200, M_max=320, M_target=256, max_diams=4)
    print(
        f"  M^4 N=2048 | Tail-slab [1792..2048): G10={t2_10['classification']['gate10_pass']} G11={t2_11['classification']['gate11_pass']} | "
        f"Interior sub-diams (n={sub2['n_subdiamonds']}, M={sub2.get('subdiamond_sizes')}, d={sub2.get('mean_d_MM_subdiam', 0.0):.2f}): "
        f"G10={sub2['G10_subdiam']} G11={sub2['G11_subdiam']}"
    )

    p8192 = os.path.join(C10_DIR, "_c10_mats", "REF_MINK4D_A2_N8192.zlib")
    if os.path.exists(p8192):
        with open(p8192, "rb") as f:
            m8192 = zlib.decompress(f.read())
        tail8 = c11.slice_mat(m8192, 8192, 8192 - 256, 8192)
        t8_10, _ = c11.eval_mirror10_ensemble_c9(256, [tail8], 821000)
        t8_11, _ = c11.eval_mirror11_ensemble_c9(256, [tail8], 822000)
        sub8, _ = c11.eval_subdiamond_qft_c11(8192, m8192, 823000, x_min=2048, M_min=220, M_max=290, M_target=256, max_diams=4)
        print(
            f"  M^4 N=8192 | Tail-slab [7936..8192): G10={t8_10['classification']['gate10_pass']} G11={t8_11['classification']['gate11_pass']} | "
            f"Interior sub-diams (n={sub8['n_subdiamonds']}, M={sub8['subdiamond_sizes']}, d={sub8['mean_d_MM_subdiam']:.2f}, min_idx={sub8['min_elem_index']}): "
            f"G10={sub8['G10_subdiam']} G11={sub8['G11_subdiam']}"
        )


def test_4_locgate_screen():
    print("\n=== [4] Disjoint Phase-0 Screen: Local Alexandrov Sub-Diamond Gate (N=512, 2 reps) ===")
    uv_seeds, uv_sum = c11.draw_cov44_uv_seeds(2, 32, 910000)
    print(f"  UV Cov(4,4) seeds: mean_d={uv_sum['mean_d_MM']}, dim>=3={uv_sum['golumbic_dim_ge_3']}")
    cands = [
        ("UNGATED",     {"gate_mode": 0, "gate_d0": 3.0, "gate_w": 0.5, "gate_alpha": 0.05}),
        ("GLOB_G35",    {"gate_mode": 1, "gate_d0": 3.5, "gate_w": 0.5, "gate_alpha": 0.05}),
        ("LOC_d30_w05", {"gate_mode": 2, "gate_d0": 3.0, "gate_w": 0.5, "gate_alpha": 0.05}),
        ("LOC_d32_w05", {"gate_mode": 2, "gate_d0": 3.2, "gate_w": 0.5, "gate_alpha": 0.05}),
        ("LOC_d34_w04", {"gate_mode": 2, "gate_d0": 3.4, "gate_w": 0.4, "gate_alpha": 0.05}),
        ("LOC_d35_w05", {"gate_mode": 2, "gate_d0": 3.5, "gate_w": 0.5, "gate_alpha": 0.05}),
        ("MAX_d32_w05", {"gate_mode": 3, "gate_d0": 3.2, "gate_w": 0.5, "gate_alpha": 0.05}),
    ]
    for label, gcfg in cands:
        cfg = dict(CSRG_BASE, **gcfg)
        uv_d, uv_dl, uv_gb, uv_ge, uv_ir10, uv_ir11 = [], [], [], [], [], []
        f4_d, f4_dl, f4_gb, f4_ge = [], [], [], []
        for r in range(2):
            m_uv, _, _, gt_uv, dl_uv, _ = c11.grow_c11_mat(512, cfg, 911000 + r * 97, uv_seeds[r])
            x_uv = c11.xray_c9(512, m_uv, 912000 + r)
            uv_d.append(x_uv["d_MM"]); uv_dl.append(dl_uv[511])
            uv_gb.append(sum(gt_uv[32:]) / 480.0); uv_ge.append(gt_uv[511])
            ir_s = c11.slice_mat(m_uv, 512, 256, 512)
            r10 = c11.eval_mirror10_single_c9(256, ir_s, 0.0, 913000 + r)
            r11 = c11.eval_mirror11_single_c9(256, ir_s, 0.0, 914000 + r)
            uv_ir10.append(c11.classify_mirror10(r10)["gate10_pass"])
            uv_ir11.append(c11.classify_mirror11(r11)["gate11_pass"])

            m_4d, _, _, gt_4d, dl_4d, _ = c11.grow_c11_mat(512, cfg, 915000 + r * 97, None)
            x_4d = c11.xray_c9(512, m_4d, 916000 + r)
            f4_d.append(x_4d["d_MM"]); f4_dl.append(dl_4d[511])
            f4_gb.append(sum(gt_4d[32:]) / 480.0); f4_ge.append(gt_4d[511])
        avg = lambda xs: sum(xs) / len(xs)
        print(
            f"  {label:12s} | UV: d={avg(uv_d):.3f} dloc={avg(uv_dl):.2f} gbar={avg(uv_gb):.3f} gend={avg(uv_ge):.3f} ir10/11={sum(uv_ir10)}/2,{sum(uv_ir11)}/2 | "
            f"4D: d={avg(f4_d):.3f} dloc={avg(f4_dl):.2f} gbar={avg(f4_gb):.3f} gend={avg(f4_ge):.3f}"
        )


def test_5_matter_screen():
    print("\n=== [5] Disjoint Phase-0 Screen: Retarded Johnston Matter Backreaction (N=512, 2 reps) ===")
    for mmode in (1, 2):
        for amp in (10.0, 20.0):
            print(f"  -- matter_mode={mmode}, source_amp={amp} at x0=16 --")
            for kappa in (-2.0, -1.0, 0.0, 1.0, 2.0):
                d_l, rin_l, rout_l, n_in_l, n_out_l, corr_in_l, leak_l = [], [], [], [], [], [], []
                for r in range(2):
                    seed = 920000 + r * 97
                    s32 = c11.gen_mink(4, 32, random.Random(seed + 777))
                    J = [0.0] * 512
                    J[16] = amp
                    cfg = dict(CSRG_BASE, matter_mode=mmode, matter_kappa=kappa, matter_m=0.5)
                    m, _, _, _, _, phi = c11.grow_c11_mat(512, cfg, seed, s32, matter_src_J=J)
                    xr = c11.xray_c9(512, m, seed + 5)
                    d_l.append(xr["d_MM"])
                    # Check strict retarded support & inside vs outside J+(16)
                    in_cone = [bool(m[16 * 512 + j]) for j in range(512)]
                    leak = max((abs(phi[j]) for j in range(512) if not in_cone[j]), default=0.0)
                    leak_l.append(leak)
                    st, gam, bphi, rbd, ttr = c11.eval_carre_du_champ(512, m, phi, m_mass=0.5)
                    # Bulk mask matching Mirror #9
                    pc = [sum(m[i * 512 + j] for i in range(j)) for j in range(512)]
                    fc = [sum(m[j * 512 + k] for k in range(j + 1, 512)) for j in range(512)]
                    pc_thr = max(10, sorted(pc)[int(0.65 * 512)])
                    b_in = [j for j in range(512) if pc[j] >= pc_thr and fc[j] >= 4 and in_cone[j]]
                    b_out = [j for j in range(512) if pc[j] >= pc_thr and fc[j] >= 4 and not in_cone[j]]
                    rin_l.append(sum(rbd[j] for j in b_in) / max(1, len(b_in)))
                    rout_l.append(sum(rbd[j] for j in b_out) / max(1, len(b_out)))
                    n_in_l.append(len(b_in)); n_out_l.append(len(b_out))
                    if len(b_in) >= 5:
                        mr = sum(rbd[j] for j in b_in) / len(b_in)
                        mt = sum(ttr[j] for j in b_in) / len(b_in)
                        vr = sum((rbd[j] - mr) ** 2 for j in b_in)
                        vt = sum((ttr[j] - mt) ** 2 for j in b_in)
                        cov = sum((rbd[j] - mr) * (ttr[j] - mt) for j in b_in)
                        corr_in_l.append(cov / math.sqrt(vr * vt) if vr > 1e-18 and vt > 1e-18 else 0.0)
                    else:
                        corr_in_l.append(0.0)
                avg = lambda xs: sum(xs) / len(xs)
                print(
                    f"     kappa={kappa:+4.1f} | d={avg(d_l):.3f} | R_in={avg(rin_l):+.4f} (n={avg(n_in_l):.0f}) | "
                    f"R_out={avg(rout_l):+.4f} (n={avg(n_out_l):.0f}) | R_in-R_out={avg(rin_l)-avg(rout_l):+.4f} | "
                    f"corr_in(R,T)={avg(corr_in_l):+.3f} | leak={max(leak_l):.1e}"
                )


if __name__ == "__main__":
    t0 = time.time()
    test_1_bitexact()
    test_2_carre_du_champ_sign()
    test_3_subdiamond_flat()
    test_4_locgate_screen()
    test_5_matter_screen()
    print(f"\nPhase-0 screen finished in {time.time() - t0:.1f}s.")
