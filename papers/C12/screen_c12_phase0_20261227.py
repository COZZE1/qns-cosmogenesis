#!/usr/bin/env python3
"""Phase-0 disjoint screening script for Cosmogenesis Paper 13 (C-12 V1).

1. Smoke-tests 0-bit compatibility vs C-11, Mirror #14 Cauchy-cut conservation on MINK_4D & dS4,
   and two-source 4-region partition.
2. Screens 3 scale-covariant pure-order sub-diamond window candidates (SCOV_A/B/C) vs fixed LOC_G35
   on disjoint 2-rep screening seeds (1210000+ UV, 1220000+ 4D) at N=1024 on CSRG41 to freeze ONE
   canonical SCOV_LOC_G35 parameterization before running production tracks C-12A..D.
"""
from __future__ import annotations

import os
import random
import sys
import time

C12_DIR = os.path.dirname(os.path.abspath(__file__))
if C12_DIR not in sys.path:
    sys.path.insert(0, C12_DIR)

import c12_common_20261227 as c12  # noqa: E402


def main():
    t0 = time.time()
    print("=== C-12 PHASE-0 SMOKE & DISJOINT SCOV SCREEN ===", flush=True)

    # 1. Mirror #14 smoke check on MINK_4D & DS4 at N=512
    for label, mat in [
        ("MINK_4D_512", c12.gen_mink(4, 512, random.Random(120001))),
        ("DS4_L092_512", c12.gen_ds4_c9(512, 0.92, 120002)),
        ("KR_3LYR_512", c12.gen_kr3(512, random.Random(120003))),
    ]:
        m14 = c12.eval_mirror14_single(512, mat, eps_in=0.0, eps_floor=0.004, n_cuts=16)
        print(
            f"  [M14 SMOKE] {label:14s} | phi_src={m14['phi_src']:+.5f} recip={m14['reciprocity_err']:.2e} "
            f"GS={m14['max_green_stokes_err']:.2e} drift={m14['max_cauchy_drift']:.2e} "
            f"noeth={m14['global_noether_err']:.2e} absR={m14['mid_abs_ratio']:.2f} lkSh={m14['mid_link_share']:.4f}",
            flush=True,
        )

    # 2. Disjoint 2-rep N=1024 screen comparing LOC_G35 vs SCOV_A/B/C on Arm UV & Arm 4D (CSRG41)
    uv_seeds, _ = c12.draw_cov44_uv_seeds(2, 32, 1210000)
    cands = [
        ("LOC_G35_fixed", c12.with_gate(c12.CFG_CSRG41, gate_mode=2)),
        ("SCOV_A_25_100", c12.with_gate(c12.CFG_CSRG41, gate_mode=4, scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=128, scov_hi_cap=384)),
        ("SCOV_B_35_150", c12.with_gate(c12.CFG_CSRG41, gate_mode=4, scov_lo_frac=0.35, scov_hi_frac=1.50, scov_lo_cap=160, scov_hi_cap=512)),
        ("SCOV_C_20_080", c12.with_gate(c12.CFG_CSRG41, gate_mode=4, scov_lo_frac=0.20, scov_hi_frac=0.80, scov_lo_cap=96, scov_hi_cap=256)),
    ]

    for arm in ("UV", "4D"):
        print(f"\n--- Disjoint Screen Arm {arm} (N=1024, 2 reps, CSRG41) ---", flush=True)
        for name, cfg in cands:
            mats = []
            gbar_l, gend_l, dloc_l, d1024_l = [], [], [], []
            for r in range(2):
                seed = (1210500 if arm == "UV" else 1220500) + r * 97
                s32 = uv_seeds[r] if arm == "UV" else None
                m, _, _, gt, dl, _ = c12.grow_c12_mat(1024, cfg, seed, s32)
                mats.append(m)
                gbar_l.append(sum(gt[32:]) / (1024 - 32))
                gend_l.append(gt[-1])
                dloc_l.append(dl[-1])
                d1024_l.append(c12.xray_c9(1024, m, seed + 5)["d_MM"])
            m9a = c12.eval_mirror9_c10_ensemble(1024, mats, 1230000 + (0 if arm == "UV" else 1000))
            m12 = c12.eval_mirror12_ensemble(1024, mats, 1235000 + (0 if arm == "UV" else 1000))
            print(
                f"  {name:16s} | d={sum(d1024_l)/2:.3f} dloc={sum(dloc_l)/2:.3f} "
                f"g_bar={sum(gbar_l)/2:.3f} g_end={sum(gend_l)/2:.3f} | "
                f"R={m9a['adaptive_eps']['mean_R_bulk']:+.3f} H={m9a['adaptive_eps']['huygens_ratio']:.2f} G9={m9a['classification']['gate9_pass']} | "
                f"k2={m12['stats']['kappa2']:.3f} G12={m12['classification']['gate12_pass']}",
                flush=True,
            )

    print(f"\nPhase-0 screen done in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
