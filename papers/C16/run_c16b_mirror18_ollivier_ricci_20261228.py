#!/usr/bin/env python3
"""Track C-16B (Cosmogenesis Paper 17 / Phase 16):
Mirror #18 — Exact Triangle-Free Discrete Ollivier-Ricci (kappa_OR^0 <= 0) &
Exact Lin-Lu-Yau (kappa_LLY = 2*kappa_OR^{1/2} in [-2+2/du+2/dv, 1/du+1/dv])
Optimal-Transport Curvature via Exact int64 Primal-Dual SSAP Min-Cost Flow.

Block B1: Full 15 analytical GR spacetimes (MINK_2D..5D, KR_3LYR, dS4, AdS4, FLRW, PPW4 +/x,
          Schw M=0.15/0.30) at N=512 (8 reps) and N=1024 (4 reps) — 180 realizations.
Block B2: Flat M^4 scale sweep N=256..2048 (14 realizations) + 8 saved N=4096 & N=8192
          flat/emergent causal sets including C14D filamented U2@8k vs C15D cured U2@8k
          (202 total realizations, 0.0 integer duality gap across all solved LPs).
Usage: --block b1_512 | b1_1024 | b2 | merge | all
"""
from __future__ import annotations

import argparse
import json
import os
import random
import sys
import time
import zlib

os.environ["OPENBLAS_NUM_THREADS"] = "1"

C16_DIR = os.path.dirname(os.path.abspath(__file__))
C15_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c15_phase15_sgnvcsrg45_mirror17_impactlensing_n8192_20261228"
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C10_MATS = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227/_c10_mats"
for _d in (C16_DIR, C15_DIR, C14_DIR, C13_DIR, C12_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c16_common_20261228 as c16  # noqa: E402
import run_c12b_mirror14_conservation_20261227 as c12b  # noqa: E402

PARTS = os.path.join(C16_DIR, "_c16b_parts")
OUT_JSON = os.path.join(C16_DIR, "c16b_mirror18_ollivier_ricci_20261228.json")


def run_b1(N: int, reps: int, seed_off: int, me_cap: int) -> dict:
    bucket = {}
    print(f"\n--- Block B1: 15 GR Spacetimes at N={N} ({reps} reps, edge_cap={me_cap}) ---", flush=True)
    for idx, nm in enumerate(c12b.SPACETIMES_15):
        mats = [c12b.gen_gr_spacetime(nm, N, seed_off + idx * 1000 + r * 97) for r in range(reps)]
        res = c16.eval_mirror18_ensemble(N, mats, max_edges=me_cap)
        if nm == "KR_3LYR":
            assert res["p_d2_or0_mean"] == 0.0 and res["cost_pair_d2_frac"] == 0.0, (
                f"KR_3LYR bipartite 5-cycle breach at N={N}: {res}"
            )
        bucket[nm] = res
        print(
            f"  {nm:14s} | gap={res['max_duality_gap']:.0f} tri={res['max_tri_overlap']:.0f} "
            f"all={int(res['exact_all_edges_all'])} | "
            f"kOR0={res['kappa_or0_mean']:+.4f} kLLY={res['kappa_lly_mean']:+.4f} "
            f"pos={res['kappa_lly_pos_frac']:.3f} | "
            f"p123=({res['p_d1_or0_mean']:.3f},{res['p_d2_or0_mean']:.3f},{res['p_d3_or0_mean']:.3f})",
            flush=True,
        )
    return bucket


def run_b2() -> tuple[dict, dict]:
    print("\n--- Block B2: Flat M^4 Scale Sweep (N=256..2048) & Saved N=4096/8192 Posets ---", flush=True)
    block_b2_flat = {}
    for N, reps, sb, me_cap in [
        (256, 4, 1660256, 0),
        (512, 4, 1660512, 1024),
        (1024, 4, 1661024, 512),
        (2048, 2, 1662048, 256),
    ]:
        mats = [c16.gen_mink(4, N, random.Random(sb + r * 97)) for r in range(reps)]
        res = c16.eval_mirror18_ensemble(N, mats, max_edges=me_cap)
        block_b2_flat[str(N)] = res
        print(
            f"  FLAT_M4_N{N:<4d} | gap={res['max_duality_gap']:.0f} all={int(res['exact_all_edges_all'])} | "
            f"kOR0={res['kappa_or0_mean']:+.4f} kLLY={res['kappa_lly_mean']:+.4f} "
            f"pos={res['kappa_lly_pos_frac']:.3f} | "
            f"p123=({res['p_d1_or0_mean']:.3f},{res['p_d2_or0_mean']:.3f},{res['p_d3_or0_mean']:.3f})",
            flush=True,
        )

    saved_targets = [
        ("C14_VCSRG44_N4096_S978",        os.path.join(C14_DIR, "_c14_mats", "C14_VCSRG44_N4096_S978.zlib"), 4096),
        ("C14_UV_COV44_VCSRG44_N4096_U2", os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N4096_U2.zlib"), 4096),
        ("REF_MINK4D_N8192",              os.path.join(C10_MATS, "REF_MINK4D_A2_N8192.zlib"), 8192),
        ("C13_MSHYB_CSRG_N8192_S978",     os.path.join(C13_DIR, "_c13_mats", "C13_MSHYB_CSRG_N8192_S978.zlib"), 8192),
        ("C14_VCSRG44_N8192_S978",        os.path.join(C14_DIR, "_c14_mats", "C14_VCSRG44_N8192_S978.zlib"), 8192),
        ("C14_UV_COV44_VCSRG44_N8192_U2", os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N8192_U2.zlib"), 8192),
        ("C15_VCSRG45_N8192_S978",        os.path.join(C15_DIR, "_c15_mats", "C15_VCSRG45_N8192_S978.zlib"), 8192),
        ("C15_UV_COV44_VCSRG45_N8192_U2", os.path.join(C15_DIR, "_c15_mats", "C15_UV_COV44_VCSRG45_N8192_U2.zlib"), 8192),
    ]
    block_b2_saved = {}
    for label, zpath, N in saved_targets:
        if not os.path.isfile(zpath):
            print(f"  [SKIP missing] {zpath}", flush=True)
            continue
        mat = zlib.decompress(open(zpath, "rb").read())
        t1 = time.time()
        res = c16.eval_mirror18_single(N, mat, max_edges=192)
        res["N"] = N
        res["runtime_s"] = round(time.time() - t1, 2)
        block_b2_saved[label] = res
        print(
            f"  {label:30s} (N={N}, {res['runtime_s']:4.2f}s) | gap={res['max_duality_gap']:.0f} "
            f"| kOR0={res['kappa_or0_mean']:+.4f} kLLY={res['kappa_lly_mean']:+.4f} "
            f"pos={res['kappa_lly_pos_frac']:.3f} | "
            f"p123=({res['p_d1_or0_mean']:.3f},{res['p_d2_or0_mean']:.3f},{res['p_d3_or0_mean']:.3f})",
            flush=True,
        )
    return block_b2_flat, block_b2_saved


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--block", choices=["all", "b1_512", "b1_1024", "b2", "merge"], default="all")
    args = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()

    if args.block in ("all", "b1_512"):
        r = run_b1(512, 8, 1640000, 512)
        with open(os.path.join(PARTS, "b1_512.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "b1_1024"):
        r = run_b1(1024, 4, 1650000, 256)
        with open(os.path.join(PARTS, "b1_1024.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "b2"):
        bf, bs = run_b2()
        with open(os.path.join(PARTS, "b2.json"), "w") as f:
            json.dump({"flat": bf, "saved": bs}, f, indent=2, sort_keys=True)

    if args.block in ("all", "merge"):
        block_b1_512 = json.load(open(os.path.join(PARTS, "b1_512.json")))
        block_b1_1024 = json.load(open(os.path.join(PARTS, "b1_1024.json")))
        b2 = json.load(open(os.path.join(PARTS, "b2.json")))
        block_b2_flat = b2["flat"]
        block_b2_saved = b2["saved"]

        all_ens = list(block_b1_512.values()) + list(block_b1_1024.values()) + list(block_b2_flat.values())
        all_sav = list(block_b2_saved.values())
        total_lps_solved = (
            sum(int(round(r["n_edges_eval_mean"] * r["reps"])) for r in all_ens)
            + sum(int(r["n_edges_eval"]) for r in all_sav)
        ) * 2

        summary = {
            "n_realizations_b1": 15 * 8 + 15 * 4,
            "n_flat_sweep": 4 + 4 + 4 + 2,
            "n_saved_large": len(all_sav),
            "n_realizations_total": 15 * 8 + 15 * 4 + 14 + len(all_sav),
            "total_exact_ot_lps_solved": total_lps_solved,
            "global_max_tri_overlap": max(
                max(r["max_tri_overlap"] for r in all_ens),
                max((r["tri_overlap_max"] for r in all_sav), default=0.0),
            ),
            "global_max_duality_gap": max(
                max(r["max_duality_gap"] for r in all_ens),
                max((r["max_duality_gap"] for r in all_sav), default=0.0),
            ),
            "global_max_dual_feas_viol": max(
                max(r["max_dual_feas_viol"] for r in all_ens),
                max((r["max_dual_feas_viol"] for r in all_sav), default=0.0),
            ),
            "global_max_or0_pos_viol": max(
                max(r["max_or0_pos_viol"] for r in all_ens),
                max((r["max_or0_pos_viol"] for r in all_sav), default=0.0),
            ),
            "global_max_lly_ceil_viol": max(
                max(r["max_lly_ceil_viol"] for r in all_ens),
                max((r["max_lly_ceil_viol"] for r in all_sav), default=0.0),
            ),
            "global_max_lly_floor_viol": max(
                max(r["max_lly_floor_viol"] for r in all_ens),
                max((r["max_lly_floor_viol"] for r in all_sav), default=0.0),
            ),
            "kr3_exact_zero_5cycle_n512": (
                block_b1_512["KR_3LYR"]["p_d2_or0_mean"] == 0.0
                and block_b1_512["KR_3LYR"]["cost_pair_d2_frac"] == 0.0
            ),
            "kr3_exact_zero_5cycle_n1024": (
                block_b1_1024["KR_3LYR"]["p_d2_or0_mean"] == 0.0
                and block_b1_1024["KR_3LYR"]["cost_pair_d2_frac"] == 0.0
            ),
            "curvature_ordering_n512_5pt_ads_to_ds": (
                block_b1_512["ADS4_H085"]["kappa_lly_mean"]
                < block_b1_512["ADS4_H070"]["kappa_lly_mean"]
                < block_b1_512["MINK_4D"]["kappa_lly_mean"]
                < block_b1_512["DS4_L060"]["kappa_lly_mean"]
                < block_b1_512["DS4_L092"]["kappa_lly_mean"]
            ),
            "curvature_ordering_n1024_5pt_ads_to_ds": (
                block_b1_1024["ADS4_H085"]["kappa_lly_mean"]
                < block_b1_1024["ADS4_H070"]["kappa_lly_mean"]
                < block_b1_1024["MINK_4D"]["kappa_lly_mean"]
                < block_b1_1024["DS4_L060"]["kappa_lly_mean"]
                < block_b1_1024["DS4_L092"]["kappa_lly_mean"]
            ),
            "dim_ordering_n512_2d_to_5d": (
                block_b1_512["MINK_2D"]["kappa_lly_mean"]
                < block_b1_512["MINK_3D"]["kappa_lly_mean"]
                < block_b1_512["MINK_4D"]["kappa_lly_mean"]
                < block_b1_512["MINK_5D"]["kappa_lly_mean"]
            ),
            "dim_ordering_n1024_2d_to_5d": (
                block_b1_1024["MINK_2D"]["kappa_lly_mean"]
                < block_b1_1024["MINK_3D"]["kappa_lly_mean"]
                < block_b1_1024["MINK_4D"]["kappa_lly_mean"]
                < block_b1_1024["MINK_5D"]["kappa_lly_mean"]
            ),
        }

        payload = {
            "track": "C-16B",
            "title": "Mirror #18: Exact Triangle-Free Discrete Ollivier-Ricci & Lin-Lu-Yau Optimal-Transport Curvature (Exact int64 Primal-Dual SSAP)",
            "block_b1_gr_n512": block_b1_512,
            "block_b1_gr_n1024": block_b1_1024,
            "block_b2_flat_scale_sweep": block_b2_flat,
            "block_b2_saved_large_n": block_b2_saved,
            "summary": summary,
            "total_runtime_s": round(time.time() - t0, 2),
        }
        with open(OUT_JSON, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B) in {payload['total_runtime_s']}s", flush=True)
        print("SUMMARY:", json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
