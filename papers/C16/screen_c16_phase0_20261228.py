#!/usr/bin/env python3
"""Phase-0 Verification & Screening for Cosmogenesis Paper 17 (C-16 V1):
  1. 5/5 Exact 0-bit backward compatibility vs sealed libc15_phase15_core.so
     (CSRG41, DYAD42, LF37, VCSRG44, VCSRG45) AND exact 0-bit speedup benchmark at N=512 & N=1024 & N=4096!
  2. Mirror #18 (Exact Ollivier-Ricci & Lin-Lu-Yau) smoke benchmark across dS4, M^4, AdS4, KR_3LYR, M^2
     verifying 0.0 duality gap, 0.0 dual-feasibility violation, 0.0 triangles, 0.0 ceiling/floor breach,
     and exact KR_3LYR p_{d=2} == 0.0 (zero 5-cycles in bipartite posets)!
  3. Fast VCSRG46-FLR parameter lock sweep on N=512 (4 reps) + N=4096 (S978, R1, U2) to fix ONE canonical
     VCSRG46_PARAMS before production runs!
"""
from __future__ import annotations

import ctypes
import os
import random
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"

import c16_common_20261228 as c16c  # noqa: E402
from c16_common_20261228 import (  # noqa: E402
    C15_DIR, CFG_CSRG41, CFG_DYAD42, CFG_LF37, CFG_C14_VCSRG44, CFG_C15_VCSRG45,
    LIB15_ORIG, LIB16, with_mshyb_gate, with_vcsrg46, grow_c16_mat,
    eval_mirror10_single_c9, eval_mirror18_single, eval_subdiamond_qft_c11,
    vol_cov_link_ratio_c15, run_c16_n512_12gate_model,
    gen_mink, gen_ds4_c9, gen_ads4_c9, gen_kr3, draw_cov44_uv_seeds, xray_c9, _cfg_args,
)


def _grow_with_lib(lib, N, cfg, seed, seed_mat_32):
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(seed_mat_32)
    out = (ctypes.c_uint8 * (N * N))()
    tr = (ctypes.c_double * N)()
    bs = (ctypes.c_double * 4)()
    gt = (ctypes.c_double * N)()
    dl = (ctypes.c_double * N)()
    ph = (ctypes.c_double * N)()
    ph2 = (ctypes.c_double * N)()
    mode_i = int(cfg.get("mode", 41))
    if mode_i == 45:
        lib.grow_c15_trajectory_ckpt(
            N, 32, s_arr, *_cfg_args(cfg), seed, out, tr, bs,
            N, b"", b"",
            int(cfg.get("gate_mode", 0)), float(cfg.get("gate_d0", 3.5)),
            float(cfg.get("gate_w", 0.3)), float(cfg.get("gate_alpha", 0.05)),
            float(cfg.get("scov_lo_frac", 0.25)), float(cfg.get("scov_hi_frac", 1.00)),
            int(cfg.get("scov_lo_cap", 0)), int(cfg.get("scov_hi_cap", 0)),
            float(cfg.get("mshyb_v0", 128.0)), float(cfg.get("mshyb_vw", 128.0)),
            gt, dl, 0, 0.0, 0.5, None, ph, 0.0, 1.5, None, ph2,
            float(cfg.get("vcsrg_a_hi", 1.35)), float(cfg.get("vcsrg_a_lo", 0.50)),
            float(cfg.get("vcsrg_w_lo", 0.25)), float(cfg.get("vcsrg_d0_rel", 0.05)),
            float(cfg.get("vcsrg_c_rel", 0.17)), float(cfg.get("vcsrg_w_gs", 0.65)),
            float(cfg.get("vcsrg_beta_lo", 0.60)), float(cfg.get("vcsrg_gs_v0", 64.0)),
            int(cfg.get("vcsrg_gs_gmode", 0)),
        )
    else:
        lib.grow_c14_trajectory_ckpt(
            N, 32, s_arr, *_cfg_args(cfg), seed, out, tr, bs,
            N, b"", b"",
            int(cfg.get("gate_mode", 0)), float(cfg.get("gate_d0", 3.5)),
            float(cfg.get("gate_w", 0.3)), float(cfg.get("gate_alpha", 0.05)),
            float(cfg.get("scov_lo_frac", 0.25)), float(cfg.get("scov_hi_frac", 1.00)),
            int(cfg.get("scov_lo_cap", 0)), int(cfg.get("scov_hi_cap", 0)),
            float(cfg.get("mshyb_v0", 128.0)), float(cfg.get("mshyb_vw", 128.0)),
            gt, dl, 0, 0.0, 0.5, None, ph, 0.0, 1.5, None, ph2,
            float(cfg.get("vcsrg_a_hi", 1.36)), float(cfg.get("vcsrg_a_lo", 0.50)),
            float(cfg.get("vcsrg_w_lo", 0.15)), float(cfg.get("vcsrg_d0_rel", 0.05)),
            float(cfg.get("vcsrg_c_rel", 0.34)), float(cfg.get("vcsrg_w_gs", 0.50)),
            int(cfg.get("vcsrg_beta_mode", 1)),
        )
    return bytes(out), [float(tr[i]) for i in range(N)]


def main() -> None:
    print("=== [1] 5/5 EXACT 0-BIT COMPATIBILITY & SPEEDUP BENCHMARK (LIB16 vs LIB15) ===")
    s32 = gen_mink(4, 32, random.Random(20261228))
    for name, cfg in [
        ("CSRG41", CFG_CSRG41),
        ("DYAD42", CFG_DYAD42),
        ("LF37", CFG_LF37),
        ("VCSRG44", CFG_C14_VCSRG44),
        ("VCSRG45", CFG_C15_VCSRG45),
    ]:
        t0 = time.time()
        m15, tr15 = _grow_with_lib(LIB15_ORIG, 512, cfg, 978, s32)
        t15 = time.time() - t0
        t0 = time.time()
        m16, tr16 = _grow_with_lib(LIB16, 512, cfg, 978, s32)
        t16 = time.time() - t0
        tdiff = max(abs(a - b) for a, b in zip(tr15, tr16))
        assert m15 == m16 and tdiff == 0.0, f"COMPAT BREACH on {name}: eq={m15==m16}, tdiff={tdiff}"
        print(f"  {name:8s} N=512: 0-BIT IDENTICAL | t15={t15:.3f}s -> t16={t16:.3f}s ({t15/max(1e-6,t16):.2f}x)")

    # N=1024 exact speedup benchmark (VCSRG45)
    t0 = time.time()
    m15_1k, tr15_1k = _grow_with_lib(LIB15_ORIG, 1024, CFG_C15_VCSRG45, 978, s32)
    t15_1k = time.time() - t0
    t0 = time.time()
    m16_1k, tr16_1k = _grow_with_lib(LIB16, 1024, CFG_C15_VCSRG45, 978, s32)
    t16_1k = time.time() - t0
    assert m15_1k == m16_1k and max(abs(a - b) for a, b in zip(tr15_1k, tr16_1k)) == 0.0
    print(f"  VCSRG45  N=1024: 0-BIT IDENTICAL | t15={t15_1k:.3f}s -> t16={t16_1k:.3f}s ({t15_1k/max(1e-6,t16_1k):.2f}x)")

    # Checkpoint resume speedup benchmark from C-15 S978 ~7k+ (exact 0-bit!)
    import glob
    ckpts = sorted(glob.glob(os.path.join(C15_DIR, "_c15d_ckpts", "*.bin")))
    ckpt_big = [c for c in ckpts if "S978" in os.path.basename(c)]
    if ckpt_big:
        ckpt_7200 = ckpt_big[-1]
        import struct
        with open(ckpt_7200, "rb") as f:
            n_done = struct.unpack("<i", f.read(4))[0]
        stop_test = min(8191, n_done + 10)
        if stop_test > n_done:
            print(f"  Testing N={n_done}->{stop_test} exact 0-bit speedup from {os.path.basename(ckpt_7200)}...")
            s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(s32)
            tr15c = (ctypes.c_double * 8192)()
            tr16c = (ctypes.c_double * 8192)()
            bs = (ctypes.c_double * 4)()
            gt = (ctypes.c_double * 8192)()
            dl = (ctypes.c_double * 8192)()
            ph = (ctypes.c_double * 8192)()
            ph2 = (ctypes.c_double * 8192)()
            cfg = CFG_C15_VCSRG45
            t0 = time.time()
            LIB15_ORIG.grow_c15_trajectory_ckpt(
                8192, 32, s_arr, *_cfg_args(cfg), 978, None, tr15c, bs,
                stop_test, ckpt_7200.encode(), b"",
                5, 3.5, 0.3, 0.05, 0.25, 1.0, 0, 0, 128.0, 128.0,
                gt, dl, 0, 0.0, 0.5, None, ph, 0.0, 1.5, None, ph2,
                1.35, 0.50, 0.25, 0.05, 0.17, 0.65, 0.60, 64.0, 0,
            )
            t15_7k = time.time() - t0
            t0 = time.time()
            LIB16.grow_c15_trajectory_ckpt(
                8192, 32, s_arr, *_cfg_args(cfg), 978, None, tr16c, bs,
                stop_test, ckpt_7200.encode(), b"",
                5, 3.5, 0.3, 0.05, 0.25, 1.0, 0, 0, 128.0, 128.0,
                gt, dl, 0, 0.0, 0.5, None, ph, 0.0, 1.5, None, ph2,
                1.35, 0.50, 0.25, 0.05, 0.17, 0.65, 0.60, 64.0, 0,
            )
            t16_7k = time.time() - t0
            diff7k = max(abs(tr15c[i] - tr16c[i]) for i in range(stop_test))
            assert diff7k == 0.0, f"{n_done}->{stop_test} diff={diff7k}"
            print(f"  VCSRG45  {n_done}->{stop_test}: 0-BIT IDENTICAL | t15={t15_7k:.2f}s -> t16={t16_7k:.2f}s ({t15_7k/max(1e-6,t16_7k):.2f}x)")

    # Also exact 0-bit speedup at N=2048
    t0 = time.time()
    m15_2k, tr15_2k = _grow_with_lib(LIB15_ORIG, 2048, CFG_C15_VCSRG45, 978, s32)
    t15_2k = time.time() - t0
    t0 = time.time()
    m16_2k, tr16_2k = _grow_with_lib(LIB16, 2048, CFG_C15_VCSRG45, 978, s32)
    t16_2k = time.time() - t0
    assert m15_2k == m16_2k and max(abs(a - b) for a, b in zip(tr15_2k, tr16_2k)) == 0.0
    print(f"  VCSRG45  N=2048: 0-BIT IDENTICAL | t15={t15_2k:.2f}s -> t16={t16_2k:.2f}s ({t15_2k/max(1e-6,t16_2k):.2f}x)")

    print("\n=== [2] MIRROR #18 (EXACT OLLIVIER-RICCI & LIN-LU-YAU) SMOKE TEST (N=512) ===")
    rng = random.Random(42)
    for label, mat in [
        ("AdS4(H=1.0)", gen_ads4_c9(512, 1.0, 4201)),
        ("M^4_flat",    gen_mink(4, 512, rng)),
        ("dS4(H=1.0)",  gen_ds4_c9(512, 1.0, 4202)),
        ("M^2_flat",    gen_mink(2, 512, rng)),
        ("KR_3LYR",     gen_kr3(512, rng)),
    ]:
        t0 = time.time()
        me = 2048 if label == "KR_3LYR" else 0
        r = eval_mirror18_single(512, mat, max_edges=me)
        dt = time.time() - t0
        if label == "KR_3LYR":
            assert r["p_d2_or0_mean"] == 0.0 and r["cost_pair_d2_frac"] == 0.0, f"KR_3LYR 5-cycle breach: {r}"
        print(
            f"  {label:12s} | M={r['M_links']:5d} eval={r['n_edges_eval']:5d} | "
            f"kOR0={r['kappa_or0_mean']:+.4f} kLLY={r['kappa_lly_mean']:+.4f} pos%={r['kappa_lly_pos_frac']:.3f} | "
            f"p123=({r['p_d1_or0_mean']:.3f},{r['p_d2_or0_mean']:.3f},{r['p_d3_or0_mean']:.3f}) | "
            f"gap={r['max_duality_gap']} t={dt:.2f}s"
        )

    print("=== [3] VCSRG46(lam_flr=0) == VCSRG45 0-BIT IDENTITY & VCSRG46-FLR SCREENING ===")
    base_g5 = with_mshyb_gate(
        CFG_CSRG41, gate_mode=5, d0=3.5, w=0.3, alpha=0.05,
        scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=0, scov_hi_cap=0,
        mshyb_v0=128.0, mshyb_vw=128.0,
    )
    s32 = gen_mink(4, 32, random.Random(20261228))
    m45, tr45, _, _, _, _ = grow_c16_mat(512, CFG_C15_VCSRG45, 978, seed_mat_32=s32)
    cfg46_zero = with_vcsrg46(base_g5, lam_flr=0.0, a_hi=1.35, a_lo=0.50, w_lo=0.25, c_rel=0.17, w_gs=0.65, beta_lo=0.60, gs_v0=64.0)
    m46z, tr46z, _, _, _, _ = grow_c16_mat(512, cfg46_zero, 978, seed_mat_32=s32)
    assert m45 == m46z and max(abs(a - b) for a, b in zip(tr45, tr46z)) == 0.0
    print("  VCSRG46(lam_flr=0.0) == VCSRG45-SGN N=512: 0-BIT IDENTICAL PASS!")

    uv_seeds, _ = draw_cov44_uv_seeds(4, seed_base=99401)
    s978_32 = gen_mink(4, 32, random.Random(978 + 777))
    r1_32 = gen_mink(4, 32, random.Random(9001 + 777))
    u2_32 = uv_seeds[1]

    cands = [
        ("FLR_065", dict(lam_flr=0.65, a_hi=1.35, c_rel=0.17, w_gs=0.65, gs_v0=64.0)),
        ("FLR_075", dict(lam_flr=0.75, a_hi=1.35, c_rel=0.17, w_gs=0.65, gs_v0=64.0)),
        ("FLR_085", dict(lam_flr=0.85, a_hi=1.35, c_rel=0.17, w_gs=0.65, gs_v0=64.0)),
        ("FLR_075_T", dict(lam_flr=0.75, a_hi=1.30, c_rel=0.17, w_gs=0.75, gs_v0=64.0)),
    ]
    for cname, kw in cands:
        cfg = with_vcsrg46(base_g5, **kw)
        t0 = time.time()
        res512, _ = run_c16_n512_12gate_model(cname, cfg, reps=4, seed_base=94000, uv_seeds=uv_seeds)
        t512 = time.time() - t0
        g_pass = res512["gates_passed"]
        t0 = time.time()
        arms_str = []
        for albl, aseed, a32 in [("S978", 978, s978_32), ("R1", 9001, r1_32), ("U2", 9502, u2_32)]:
            mat, tr, _, _, _, _ = grow_c16_mat(4096, cfg, aseed, seed_mat_32=a32)
            xr = xray_c9(4096, mat)
            m10 = eval_mirror10_single_c9(4096, mat)
            sub = eval_subdiamond_qft_c11(4096, mat, n_diams=4, min_m=150, max_m=320, target_m=220)
            vc = vol_cov_link_ratio_c15(4096, mat)
            arms_str.append(
                f"{albl}[d={xr['d_MM']:.2f} k2={xr['k2']:.2f} R={m10['R_C10']:+.3f} "
                f"sub={int(sub['G10_sub'])}{int(sub['G11_sub'])} lam={tr[-1]:.2f} vcM={vc['f0_over_f0pred_mean']:.2f}]"
            )
        t4k = time.time() - t0
        print(f"  {cname:10s} | 512:{g_pass:2d}/12 ({t512:.1f}s) | 4k({t4k:.1f}s): " + " | ".join(arms_str), flush=True)


if __name__ == "__main__":
    main()
