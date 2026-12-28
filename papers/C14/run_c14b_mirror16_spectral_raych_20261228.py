#!/usr/bin/env python3
"""Track C-14B (Cosmogenesis Paper 15 / Phase 14):
Mirror #16 — Pure-Order Symmetric Hasse-Link Graph Laplacian L_H = D_H - A_H (Zero Row-Sum,
Exact Dirichlet Energy Identity, Exact PSD), Lazy Random-Walk Heat-Kernel Spectral Dimension
Flow d_S(tau) (Monotonicity & Convexity), and Exact Longest-Chain / Alexandrov Proper-Time
Shell Raychaudhuri Expansion Theta_Raych & Brightwell-Gregory Scaling.

Block B1: Full 15 analytical GR spacetimes (MINK_2D..5D, KR_3LYR, dS4, AdS4, FLRW, PPW4 +/x,
          Schw M=0.15/0.30) at N=512 (8 reps) and N=1024 (4 reps) — 180 realizations.
Block B2: Flat M^4 scale sweep N=256..2048 (14 realizations) + 6 saved N=4096 & N=8192
          flat/emergent causal sets (200 total realizations up to N=8192 / 256x volume).
"""
from __future__ import annotations

import json
import os
import random
import sys
import time
import zlib

C14_DIR = os.path.dirname(os.path.abspath(__file__))
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C10_MATS = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227/_c10_mats"
for _d in (C14_DIR, C13_DIR, C12_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c14_common_20261228 as c14  # noqa: E402
import run_c12b_mirror14_conservation_20261227 as c12b  # noqa: E402


def main():
    t0 = time.time()
    out_path = os.path.join(C14_DIR, "c14b_mirror16_spectral_raych_20261228.json")
    print("=== TRACK C-14B: MIRROR #16 HASSE-LINK LAPLACIAN SPECTRAL DIMENSION & RAYCHAUDHURI SHELLS ===", flush=True)

    block_b1_512 = {}
    block_b1_1024 = {}
    for N, reps, seed_off, bucket in [
        (512, 8, 1440000, block_b1_512),
        (1024, 4, 1450000, block_b1_1024),
    ]:
        print(f"\n--- Block B1: 15 GR Spacetimes at N={N} ({reps} reps) ---", flush=True)
        for idx, nm in enumerate(c12b.SPACETIMES_15):
            mats = [c12b.gen_gr_spacetime(nm, N, seed_off + idx * 1000 + r * 97) for r in range(reps)]
            res = c14.eval_mirror16_ensemble(N, mats, n_probes=64, n_bases=32)
            bucket[nm] = res
            print(
                f"  {nm:14s} | dir={res['max_lap_dirichlet_err']:.1e} mn/cv={res['max_heat_mono_viol']:.1e}/{res['max_heat_conv_viol']:.1e} "
                f"| dS={res['dS_uv_mean']:.2f}/{res['dS_mid_mean']:.2f}/{res['dS_ir_mean']:.2f} "
                f"| H={res['H_poset_mean']:4.1f} dBG={res['d_BG_glob_mean']:.2f} Th23={res['Theta_23_mean']:.2f} cBG={res['c_BG_diam_mean']:.2f}",
                flush=True,
            )

    print("\n--- Block B2: Flat M^4 Scale Sweep (N=256..2048) & 6 Saved N=4096/8192 Posets ---", flush=True)
    block_b2_flat = {}
    for N, reps, sb in [(256, 4, 1460256), (512, 4, 1460512), (1024, 4, 1461024), (2048, 2, 1462048)]:
        mats = [c14.gen_mink(4, N, random.Random(sb + r * 97)) for r in range(reps)]
        res = c14.eval_mirror16_ensemble(N, mats, n_probes=64, n_bases=32)
        block_b2_flat[str(N)] = res
        print(
            f"  FLAT_M4_N{N:<4d} | dir={res['max_lap_dirichlet_err']:.1e} "
            f"dS={res['dS_uv_mean']:.2f}/{res['dS_mid_mean']:.2f}/{res['dS_ir_mean']:.2f} "
            f"H={res['H_poset_mean']:4.1f} dBG={res['d_BG_glob_mean']:.2f} Th23={res['Theta_23_mean']:.2f}",
            flush=True,
        )

    saved_targets = [
        ("C13_MSHYB_CSRG_N4096_S978",  os.path.join(C13_DIR, "_c13_mats", "C13_MSHYB_CSRG_N4096_S978.zlib"), 4096),
        ("C13_UV_COV44_MSHYB_N4096_U2", os.path.join(C13_DIR, "_c13_mats", "C13_UV_COV44_MSHYB_N4096_U2.zlib"), 4096),
        ("REF_MINK4D_N8192",           os.path.join(C10_MATS, "REF_MINK4D_A2_N8192.zlib"), 8192),
        ("C12_SCOV_CSRG_N8192_S978",   os.path.join(C12_DIR, "_c12_mats", "C12_SCOV_CSRG_N8192_S978.zlib"), 8192),
        ("C13_MSHYB_CSRG_N8192_S978",  os.path.join(C13_DIR, "_c13_mats", "C13_MSHYB_CSRG_N8192_S978.zlib"), 8192),
        ("C13_UV_COV44_MSHYB_N8192_U2", os.path.join(C13_DIR, "_c13_mats", "C13_UV_COV44_MSHYB_N8192_U2.zlib"), 8192),
    ]
    block_b2_saved = {}
    for label, zpath, N in saved_targets:
        if not os.path.isfile(zpath):
            print(f"  [SKIP missing] {zpath}", flush=True)
            continue
        mat = zlib.decompress(open(zpath, "rb").read())
        t1 = time.time()
        res = c14.eval_mirror16_single(N, mat, n_probes=64, n_bases=32)
        res["N"] = N
        res["runtime_s"] = round(time.time() - t1, 2)
        block_b2_saved[label] = res
        print(
            f"  {label:28s} (N={N}, {res['runtime_s']:4.2f}s) | dir={res['lap_dirichlet_err']:.1e} "
            f"dS={res['dS_uv']:.2f}/{res['dS_mid']:.2f}/{res['dS_ir']:.2f} "
            f"H={res['H_poset']:2d} dBG={res['d_BG_glob']:.3f} Th23={res['Theta_23']:.2f} cBG={res['c_BG_diam']:.3f}",
            flush=True,
        )

    all_ens = list(block_b1_512.values()) + list(block_b1_1024.values()) + list(block_b2_flat.values())
    all_sav = list(block_b2_saved.values())
    summary = {
        "n_realizations_b1": 15 * 8 + 15 * 4,
        "n_flat_sweep": 4 + 4 + 4 + 2,
        "n_saved_large": len(all_sav),
        "n_realizations_total": 15 * 8 + 15 * 4 + 14 + len(all_sav),
        "global_max_lap_row_sum_err": max(
            max(r["max_lap_row_sum_err"] for r in all_ens),
            max((r["lap_row_sum_err"] for r in all_sav), default=0.0),
        ),
        "global_max_lap_dirichlet_err": max(
            max(r["max_lap_dirichlet_err"] for r in all_ens),
            max((r["lap_dirichlet_err"] for r in all_sav), default=0.0),
        ),
        "global_min_lap_psd_quad": min(
            min(r["min_lap_psd_quad"] for r in all_ens),
            min((r["lap_psd_min_quad"] for r in all_sav), default=0.0),
        ),
        "global_max_heat_mono_viol": max(
            max(r["max_heat_mono_viol"] for r in all_ens),
            max((r["heat_mono_viol"] for r in all_sav), default=0.0),
        ),
        "global_max_heat_conv_viol": max(
            max(r["max_heat_conv_viol"] for r in all_ens),
            max((r["heat_conv_viol"] for r in all_sav), default=0.0),
        ),
        "global_max_chain_link_err": max(
            max(r["max_chain_link_err"] for r in all_ens),
            max((r["chain_link_exact_err"] for r in all_sav), default=0.0),
        ),
    }

    payload = {
        "track": "C-14B",
        "title": "Mirror #16: Pure-Order Symmetric Hasse-Link Graph Laplacian Spectral Dimension Flow & Alexandrov Proper-Time Shell Raychaudhuri Expansion",
        "block_b1_gr_n512": block_b1_512,
        "block_b1_gr_n1024": block_b1_1024,
        "block_b2_flat_scale_sweep": block_b2_flat,
        "block_b2_saved_large_n": block_b2_saved,
        "summary": summary,
        "total_runtime_s": round(time.time() - t0, 2),
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B) in {payload['total_runtime_s']}s", flush=True)
    print("SUMMARY:", json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
