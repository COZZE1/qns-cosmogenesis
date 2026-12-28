#!/usr/bin/env python3
"""Track C-13B (Cosmogenesis Paper 14 / Phase 13):
Mirror #15 — Exact Mass-Invariant Peierls Commutator Identities (Johnston & BD4),
Spacelike Microcausality, Massive Timelike Wake Fraction, and Pure-Order Celestial-Sphere
Optical Sachs Weyl Shear (Sky_S3, Sky_PR) + Causal-Diamond Ellipticity (Diam_S3).

Block B1: Full 15 analytical GR spacetimes (MINK_2D..5D, KR_3LYR, dS4, AdS4, FLRW, PPW4 +/x,
          Schw M=0.15/0.30) at N=512 (8 reps) and N=1024 (4 reps) — 180 realizations.
Block B2: Flat M^4 scale sweep N=256..2048 + saved N=4096 & N=8192 emergent/flat posets.
"""
from __future__ import annotations

import json
import os
import random
import sys
import time
import zlib

C13_DIR = os.path.dirname(os.path.abspath(__file__))
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C10_MATS = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227/_c10_mats"
for _d in (C13_DIR, C12_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c13_common_20261227 as c13  # noqa: E402
import run_c12b_mirror14_conservation_20261227 as c12b  # noqa: E402


def main():
    t0 = time.time()
    out_path = os.path.join(C13_DIR, "c13b_mirror15_peierls_sky_20261227.json")
    print("=== TRACK C-13B: MIRROR #15 MASS-INVARIANT PEIERLS COMMUTATOR & CELESTIAL-SPHERE WEYL SHEAR ===", flush=True)

    block_b1_512 = {}
    block_b1_1024 = {}
    for N, reps, seed_off, bucket in [
        (512, 8, 1340000, block_b1_512),
        (1024, 4, 1350000, block_b1_1024),
    ]:
        print(f"\n--- Block B1: 15 GR Spacetimes at N={N} ({reps} reps, m1=0.5, m2=1.5) ---", flush=True)
        for idx, nm in enumerate(c12b.SPACETIMES_15):
            mats = [c12b.gen_gr_spacetime(nm, N, seed_off + idx * 1000 + r * 97) for r in range(reps)]
            res = c13.eval_mirror15_ensemble(N, mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
            bucket[nm] = res
            print(
                f"  {nm:14s} | jP={res['max_j_peierls_err']:.2e} bdP={res['max_bd_peierls_err']:.2e} "
                f"lk={res['max_j_micro_leak']:.1e}/{res['max_bd_micro_leak']:.1e} "
                f"| wake={res['j_wake_m1_mean']:.4f}/{res['j_wake_m2_mean']:.4f} "
                f"| SkyS3={res['sky_S3_mean']:.4f} PR={res['sky_PR_mean']:.4f} Diam={res['diam_S3_mean']:.4f}",
                flush=True,
            )

    print("\n--- Block B2: Flat M^4 Scale Sweep (N=256..2048) & Saved N=4096/8192 Posets ---", flush=True)
    block_b2_flat = {}
    for N, reps, sb in [(256, 4, 1360256), (512, 4, 1360512), (1024, 4, 1361024), (2048, 2, 1362048)]:
        mats = [c13.gen_mink(4, N, random.Random(sb + r * 97)) for r in range(reps)]
        res = c13.eval_mirror15_ensemble(N, mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
        block_b2_flat[str(N)] = res
        print(
            f"  FLAT_M4_N{N:<4d} | jP={res['max_j_peierls_err']:.2e} bdP={res['max_bd_peierls_err']:.2e} "
            f"wake={res['j_wake_m1_mean']:.4f}/{res['j_wake_m2_mean']:.4f} "
            f"SkyS3={res['sky_S3_mean']:.4f} PR={res['sky_PR_mean']:.4f}",
            flush=True,
        )

    saved_targets = [
        ("C12_SCOV_CSRG_N4096_S978", os.path.join(C12_DIR, "_c12_mats", "C12_SCOV_CSRG_N4096_S978.zlib"), 4096),
        ("C12_UV_COV44_SCOV_N4096_U2", os.path.join(C12_DIR, "_c12_mats", "C12_UV_COV44_SCOV_N4096_U2.zlib"), 4096),
        ("REF_MINK4D_N8192", os.path.join(C10_MATS, "REF_MINK4D_A2_N8192.zlib"), 8192),
        ("C12_SCOV_CSRG_N8192_S978", os.path.join(C12_DIR, "_c12_mats", "C12_SCOV_CSRG_N8192_S978.zlib"), 8192),
    ]
    block_b2_saved = {}
    for label, zpath, N in saved_targets:
        if not os.path.isfile(zpath):
            print(f"  [SKIP missing] {zpath}", flush=True)
            continue
        mat = zlib.decompress(open(zpath, "rb").read())
        t1 = time.time()
        res = c13.eval_mirror15_single(N, mat, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
        res["N"] = N
        res["runtime_s"] = round(time.time() - t1, 2)
        block_b2_saved[label] = res
        print(
            f"  {label:28s} (N={N}, {res['runtime_s']:4.1f}s) | jP={res['j_peierls_err_max']:.2e} "
            f"bdP={res['bd_peierls_err']:.2e} lk={res['j_micro_leak']:.1e}/{res['bd_micro_leak']:.1e} "
            f"wake={res['j_wake_m1']:.4f}/{res['j_wake_m2']:.4f} SkyS3={res['sky_S3']:.4f} PR={res['sky_PR']:.4f}",
            flush=True,
        )

    all_ens = list(block_b1_512.values()) + list(block_b1_1024.values()) + list(block_b2_flat.values())
    all_sav = list(block_b2_saved.values())
    summary = {
        "n_realizations_b1": 15 * 8 + 15 * 4,
        "n_flat_sweep": 4 + 4 + 4 + 2,
        "n_saved_large": len(all_sav),
        "global_max_j_peierls_err": max(
            max(r["max_j_peierls_err"] for r in all_ens),
            max((r["j_peierls_err_max"] for r in all_sav), default=0.0),
        ),
        "global_max_bd_peierls_err": max(
            max(r["max_bd_peierls_err"] for r in all_ens),
            max((r["bd_peierls_err"] for r in all_sav), default=0.0),
        ),
        "global_max_j_micro_leak": max(
            max(r["max_j_micro_leak"] for r in all_ens),
            max((r["j_micro_leak"] for r in all_sav), default=0.0),
        ),
        "global_max_bd_micro_leak": max(
            max(r["max_bd_micro_leak"] for r in all_ens),
            max((r["bd_micro_leak"] for r in all_sav), default=0.0),
        ),
        "global_max_j_skew_err": max(
            max(r["max_j_skew_err"] for r in all_ens),
            max((r["j_skew_err"] for r in all_sav), default=0.0),
        ),
        "kr3_wake_m1_ratio_over_m4_512": round(
            block_b1_512["KR_3LYR"]["j_wake_m1_mean"] / max(1e-9, block_b1_512["MINK_4D"]["j_wake_m1_mean"]), 2
        ),
        "kr3_sky_ratio_under_m4_512": round(
            block_b1_512["MINK_4D"]["sky_S3_mean"] / max(1e-9, block_b1_512["KR_3LYR"]["sky_S3_mean"]), 2
        ),
        "ppw_so2_delta_sky_512": round(
            abs(block_b1_512["PPW4_plus"]["sky_S3_mean"] - block_b1_512["PPW4_cross"]["sky_S3_mean"]), 5
        ),
        "ppw_so2_delta_sky_1024": round(
            abs(block_b1_1024["PPW4_plus"]["sky_S3_mean"] - block_b1_1024["PPW4_cross"]["sky_S3_mean"]), 5
        ),
        "ppw_so2_delta_wake_512": round(
            abs(block_b1_512["PPW4_plus"]["j_wake_m2_mean"] - block_b1_512["PPW4_cross"]["j_wake_m2_mean"]), 5
        ),
    }

    payload = {
        "track": "C-13B",
        "title": "Mirror #15: Exact Mass-Invariant Peierls Commutator Identities, Spacelike Microcausality, Massive Timelike Wake, & Celestial-Sphere Optical Sachs Weyl Shear",
        "block_b1_gr_n512": block_b1_512,
        "block_b1_gr_n1024": block_b1_1024,
        "block_b2_flat_sweep": block_b2_flat,
        "block_b2_saved_large": block_b2_saved,
        "summary": summary,
        "total_runtime_s": round(time.time() - t0, 2),
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B) in {payload['total_runtime_s']}s", flush=True)


if __name__ == "__main__":
    main()
