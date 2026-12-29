#!/usr/bin/env python3
"""Track C-17B (Cosmogenesis Paper 18 / Phase 17):
Mirror #19 — Exact Triangle-Free Normalized Hasse Spectral Action Moments (M1..M4,
exact Tr(A_norm^3) == 0.0, exact M3 - 3*M2 + 2*M1 == 0, exact non-negative 3-way
decomposition Tr(A_norm^4) = S4_diag + S4_wedge + S4_cyc4, cross-checked against exact
dense LAPACK dsyev_ to < 1e-11 for N <= 1024) + Pure-Order Time-Symmetric Alexandrov
Geodesic-Deviation Profile (exact layer-sum conservation 0.0, mid-slice waist compactness
W_mid approaching continuum M^d rational limits (1, 3/2, 15/8, 35/16, 315/128), geodesic-bundle
coverage f_geo, and exact time-reversal symmetry A_TR).

Block B1: Full 15 analytical GR spacetimes at N=512 (8 reps) & N=1024 (4 reps) — 180 realizations,
          ALL 180 cross-checked against exact dense LAPACK dsyev_!
Block B2: Flat M^4 scale sweep N=256..2048 (14 realizations) + 10 saved N=4096/8192 flat/emergent
          causal sets including C16_S978@8k (Obstruction #16) vs C16_U2@8k (Grand Slam) —
          204 total realizations!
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

C17_DIR = os.path.dirname(os.path.abspath(__file__))
C16_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c16_phase16_vcsrg46flr_mirror18_ollivier_multilens_n8192_20261228"
C15_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c15_phase15_sgnvcsrg45_mirror17_impactlensing_n8192_20261228"
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C10_MATS = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227/_c10_mats"
for _d in (C17_DIR, C16_DIR, C15_DIR, C14_DIR, C13_DIR, C12_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c17_common_20261229 as c17  # noqa: E402
import run_c12b_mirror14_conservation_20261227 as c12b  # noqa: E402

PARTS = os.path.join(C17_DIR, "_c17b_parts")
OUT_JSON = os.path.join(C17_DIR, "c17b_mirror19_geodev_spectral_20261229.json")


def run_b1(N: int, reps: int, seed_off: int, max_diams: int) -> dict:
    bucket = {}
    print(f"\n--- Block B1: 15 GR Spacetimes at N={N} ({reps} reps, max_diams={max_diams}, dense LAPACK check=True) ---", flush=True)
    for idx, nm in enumerate(c12b.SPACETIMES_15):
        mats = [c12b.gen_gr_spacetime(nm, N, seed_off + idx * 1000 + r * 97) for r in range(reps)]
        res = c17.eval_mirror19_ensemble(N, mats, max_diams=max_diams, check_dense_spec=True)
        assert res["max_tri_cube_zero_err"] == 0.0
        assert res["max_m3_identity_err"] < 1e-10
        assert res["max_spec_dense_err"] < 1e-11
        assert res["max_layer_sum_err"] == 0.0
        assert res["max_f_geo_bound_viol"] == 0.0
        assert res["max_sa2_bound_viol"] == 0.0
        if nm == "KR_3LYR":
            assert res["n_diams_eval_mean"] == 0.0, f"KR_3LYR must have 0 tau>=4 diamonds, got {res}"
        bucket[nm] = res
        print(
            f"  {nm:14s} | S_SA2={res['S_SA2_mean']:.4f} c4f={res['S4_cyc4_frac_mean']:.3f} "
            f"kurt={res['S_SA4_kurt_mean']:.3f} | nd={res['n_diams_eval_mean']:5.1f} "
            f"W_mid={res['W_mid_mean']:.4f} A_TRs={res['A_TR_signed_mean']:+.3f} "
            f"f_geo={res['f_geo_mean']:.3f} d_GD={res['d_GD_mean']:.2f} | se={res['max_spec_dense_err']:.1e}",
            flush=True,
        )
    return bucket


def run_b2() -> tuple[dict, dict]:
    print("\n--- Block B2: Flat M^4 Scale Sweep (N=256..2048) & 10 Saved N=4096/8192 Posets ---", flush=True)
    block_b2_flat = {}
    for N, reps, sb, md, chk in [
        (256, 4, 1760256, 256, True),
        (512, 4, 1760512, 256, True),
        (1024, 4, 1761024, 256, True),
        (2048, 2, 1762048, 256, False),
    ]:
        mats = [c17.gen_mink(4, N, random.Random(sb + r * 97)) for r in range(reps)]
        res = c17.eval_mirror19_ensemble(N, mats, max_diams=md, check_dense_spec=chk)
        block_b2_flat[str(N)] = res
        print(
            f"  FLAT_M4_N{N:<4d} | S_SA2={res['S_SA2_mean']:.4f} c4f={res['S4_cyc4_frac_mean']:.3f} "
            f"| nd={res['n_diams_eval_mean']:5.1f} W_mid={res['W_mid_mean']:.4f} "
            f"A_TRs={res['A_TR_signed_mean']:+.3f} f_geo={res['f_geo_mean']:.3f} d_GD={res['d_GD_mean']:.2f}",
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
        ("C16_VCSRG46_N8192_S978",        os.path.join(C16_DIR, "_c16_mats", "C16_VCSRG46_N8192_S978.zlib"), 8192),
        ("C16_UV_COV44_VCSRG46_N8192_U2", os.path.join(C16_DIR, "_c16_mats", "C16_UV_COV44_VCSRG46_N8192_U2.zlib"), 8192),
    ]
    block_b2_saved = {}
    for label, zpath, N in saved_targets:
        if not os.path.isfile(zpath):
            print(f"  [SKIP missing] {zpath}", flush=True)
            continue
        mat = zlib.decompress(open(zpath, "rb").read())
        t1 = time.time()
        res = c17.eval_mirror19_single(N, mat, max_diams=256, check_dense_spec=False)
        res["runtime_s"] = round(time.time() - t1, 2)
        block_b2_saved[label] = res
        print(
            f"  {label:30s} (N={N}, {res['runtime_s']:4.2f}s) | S_SA2={res['S_SA2']:.5f} c4f={res['S4_cyc4_frac']:.3f} "
            f"| nd={res['n_diams_eval']:3d} W_mid={res['W_mid_mean']:.4f} A_TRs={res['A_TR_signed_mean']:+.3f} "
            f"f_geo={res['f_geo_mean']:.3f} d_GD={res['d_GD_mean']:.2f}",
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
        r = run_b1(512, 8, 1740000, 256)
        with open(os.path.join(PARTS, "b1_512.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "b1_1024"):
        r = run_b1(1024, 4, 1750000, 256)
        with open(os.path.join(PARTS, "b1_1024.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "b2"):
        bf, bs = run_b2()
        with open(os.path.join(PARTS, "b2.json"), "w") as f:
            json.dump({"flat": bf, "saved": bs}, f, indent=2, sort_keys=True)

    if args.block in ("all", "merge"):
        b1_512 = json.load(open(os.path.join(PARTS, "b1_512.json")))
        b1_1024 = json.load(open(os.path.join(PARTS, "b1_1024.json")))
        b2 = json.load(open(os.path.join(PARTS, "b2.json")))
        bf, bs = b2["flat"], b2["saved"]

        all_ens = list(b1_512.values()) + list(b1_1024.values()) + list(bf.values())
        all_sav = list(bs.values())

        summary = {
            "n_realizations_b1": 15 * 8 + 15 * 4,
            "n_flat_sweep": 4 + 4 + 4 + 2,
            "n_saved_large": len(all_sav),
            "n_realizations_total": 15 * 8 + 15 * 4 + 14 + len(all_sav),
            "n_dense_lapack_verified": 15 * 8 + 15 * 4 + 12,
            "global_max_tri_cube_zero_err": max(
                max(r["max_tri_cube_zero_err"] for r in all_ens),
                max((r["tri_cube_zero_err"] for r in all_sav), default=0.0),
            ),
            "global_max_m3_identity_err": max(
                max(r["max_m3_identity_err"] for r in all_ens),
                max((r["m3_identity_err"] for r in all_sav), default=0.0),
            ),
            "global_max_spec_dense_err": max(r["max_spec_dense_err"] for r in all_ens),
            "global_max_layer_sum_err": max(
                max(r["max_layer_sum_err"] for r in all_ens),
                max((r["layer_sum_max_err"] for r in all_sav), default=0.0),
            ),
            "global_max_f_geo_bound_viol": max(
                max(r["max_f_geo_bound_viol"] for r in all_ens),
                max((r["f_geo_bound_max_viol"] for r in all_sav), default=0.0),
            ),
            "global_max_sa2_bound_viol": max(
                max(r["max_sa2_bound_viol"] for r in all_ens),
                max((r["sa2_bound_viol"] for r in all_sav), default=0.0),
            ),
            "kr3_exact_zero_tau4_diams_n512": (b1_512["KR_3LYR"]["n_diams_eval_mean"] == 0.0),
            "kr3_exact_zero_tau4_diams_n1024": (b1_1024["KR_3LYR"]["n_diams_eval_mean"] == 0.0),
            "dim_ordering_W_mid_n512_2d_to_5d": (
                b1_512["MINK_2D"]["W_mid_mean"]
                < b1_512["MINK_3D"]["W_mid_mean"]
                < b1_512["MINK_4D"]["W_mid_mean"]
                < b1_512["MINK_5D"]["W_mid_mean"]
            ),
            "dim_ordering_W_mid_n1024_2d_to_5d": (
                b1_1024["MINK_2D"]["W_mid_mean"]
                < b1_1024["MINK_3D"]["W_mid_mean"]
                < b1_1024["MINK_4D"]["W_mid_mean"]
                < b1_1024["MINK_5D"]["W_mid_mean"]
            ),
            "curvature_ordering_c4f_n512_5pt_ads_to_ds": (
                b1_512["ADS4_H085"]["S4_cyc4_frac_mean"]
                < b1_512["ADS4_H070"]["S4_cyc4_frac_mean"]
                < b1_512["MINK_4D"]["S4_cyc4_frac_mean"]
                < b1_512["DS4_L060"]["S4_cyc4_frac_mean"]
                < b1_512["DS4_L092"]["S4_cyc4_frac_mean"]
            ),
            "curvature_ordering_c4f_n1024_5pt_ads_to_ds": (
                b1_1024["ADS4_H085"]["S4_cyc4_frac_mean"]
                < b1_1024["ADS4_H070"]["S4_cyc4_frac_mean"]
                < b1_1024["MINK_4D"]["S4_cyc4_frac_mean"]
                < b1_1024["DS4_L060"]["S4_cyc4_frac_mean"]
                < b1_1024["DS4_L092"]["S4_cyc4_frac_mean"]
            ),
            "curvature_ordering_S_SA2_n1024_5pt_ds_to_ads": (
                b1_1024["DS4_L092"]["S_SA2_mean"]
                < b1_1024["DS4_L060"]["S_SA2_mean"]
                < b1_1024["MINK_4D"]["S_SA2_mean"]
                < b1_1024["ADS4_H070"]["S_SA2_mean"]
                < b1_1024["ADS4_H085"]["S_SA2_mean"]
            ),
        }

        payload = {
            "track": "C-17B",
            "title": "Mirror #19: Exact Triangle-Free Normalized Hasse Spectral Action Moments & Time-Symmetric Alexandrov Geodesic-Deviation Profile",
            "continuum_W_mid_rational_targets": {"1D": 1.0, "2D": 1.5, "3D": 1.875, "4D": 2.1875, "5D": 2.4609375},
            "block_b1_gr_n512": b1_512,
            "block_b1_gr_n1024": b1_1024,
            "block_b2_flat_scale_sweep": bf,
            "block_b2_saved_large_n": bs,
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
