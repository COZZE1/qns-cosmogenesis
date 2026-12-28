#!/usr/bin/env python3
"""Track C-12B (Cosmogenesis Paper 13 / Phase 12):
Mirror #14 — Exact Discrete Causal-Set Green-Stokes / Cauchy-Cut Symplectic Flux
Conservation and Global Symmetric Klein-Gordon Noether Current Audit.

Block B1: Full 15 analytical GR spacetimes (MINK_2D..5D, KR_3, dS4, AdS4, FLRW, PPW4, Schw)
          at N=512 (8 reps) and N=1024 (4 reps) — 180 realizations.
Block B2: Flat M^4 scale sweep N=256..2048 + saved N=4096 & N=8192 flat/emergent causal sets
          (certifying exact symplectic conservation up to 256x volume on emergent non-manifolds).
"""
from __future__ import annotations

import json
import os
import random
import sys
import time
import zlib

C12_DIR = os.path.dirname(os.path.abspath(__file__))
C11_MATS = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227/_c11_mats"
C10_MATS = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227/_c10_mats"
if C12_DIR not in sys.path:
    sys.path.insert(0, C12_DIR)

import c12_common_20261227 as c12  # noqa: E402


def gen_gr_spacetime(name: str, N: int, seed: int) -> bytes:
    if name == "MINK_2D":
        return c12.gen_mink(2, N, random.Random(seed))
    if name == "MINK_3D":
        return c12.gen_mink(3, N, random.Random(seed))
    if name == "MINK_4D":
        return c12.gen_mink(4, N, random.Random(seed))
    if name == "MINK_5D":
        return c12.gen_mink(5, N, random.Random(seed))
    if name == "KR_3LYR":
        return c12.gen_kr3(N, random.Random(seed))
    if name == "DS4_L092":
        return c12.gen_ds4_c9(N, 0.92, seed)
    if name == "DS4_L060":
        return c12.gen_ds4_c9(N, 0.60, seed)
    if name == "ADS4_H070":
        return c12.gen_ads4_c9(N, 0.70, seed)
    if name == "ADS4_H085":
        return c12.gen_ads4_c9(N, 0.85, seed)
    if name == "FLRW_RAD_L80":
        return c12.gen_flrw_c9(N, 0.5, 0.80, seed)
    if name == "FLRW_MAT_L85":
        return c12.gen_flrw_c9(N, 2.0 / 3.0, 0.85, seed)
    if name == "PPW4_plus":
        return c12.gen_ppw4_pol_c9(N, 2.0, 2.0, 0.0, seed)
    if name == "PPW4_cross":
        return c12.gen_ppw4_pol_c9(N, 2.0, 2.0, 3.14159265358979323846 / 4.0, seed)
    if name == "SCHW_M015":
        return c12.gen_weak_schw_c9(N, 0.15, 2.2, seed)
    if name == "SCHW_M030":
        return c12.gen_weak_schw_c9(N, 0.30, 2.2, seed)
    raise ValueError(f"Unknown spacetime: {name}")


SPACETIMES_15 = [
    "MINK_2D", "MINK_3D", "MINK_4D", "MINK_5D", "KR_3LYR",
    "DS4_L092", "DS4_L060", "ADS4_H070", "ADS4_H085",
    "FLRW_RAD_L80", "FLRW_MAT_L85",
    "PPW4_plus", "PPW4_cross",
    "SCHW_M015", "SCHW_M030",
]


def main():
    t0 = time.time()
    out_path = os.path.join(C12_DIR, "c12b_mirror14_conservation_20261227.json")
    print("=== TRACK C-12B: MIRROR #14 CAUCHY-CUT SYMPLECTIC FLUX CONSERVATION ===", flush=True)

    block_b1_512 = {}
    block_b1_1024 = {}

    for N, reps, seed_off, bucket in [
        (512, 8, 1240000, block_b1_512),
        (1024, 4, 1250000, block_b1_1024),
    ]:
        print(f"\n--- Block B1: 15 GR Spacetimes at N={N} ({reps} reps, 16 Cauchy cuts) ---", flush=True)
        for idx, nm in enumerate(SPACETIMES_15):
            mats = [gen_gr_spacetime(nm, N, seed_off + idx * 1000 + r * 97) for r in range(reps)]
            res = c12.eval_mirror14_ensemble(N, mats, eps_in=0.0, eps_floor=0.004, n_cuts=16)
            bucket[nm] = res
            print(
                f"  {nm:14s} | eps={res['eps_mean']:.4f} |Phi|={res['abs_phi_src_mean']:.5f} "
                f"GS={res['max_green_stokes_err']:.2e} drift={res['max_cauchy_drift']:.2e} "
                f"noeth={res['max_global_noether_err']:.2e} | "
                f"absR={res['mid_abs_ratio_mean']:6.2f} lkSh={res['mid_link_share_mean']:.4f}",
                flush=True,
            )

    print("\n--- Block B2: Flat M^4 Scale Sweep (N=256..2048) & Saved N=4096/8192 Matrices ---", flush=True)
    block_b2_flat = {}
    for N, reps, sb in [(256, 4, 1260256), (512, 4, 1260512), (1024, 4, 1261024), (2048, 2, 1262048)]:
        mats = [c12.gen_mink(4, N, random.Random(sb + r * 97)) for r in range(reps)]
        res = c12.eval_mirror14_ensemble(N, mats, eps_in=0.0, eps_floor=0.004, n_cuts=16)
        block_b2_flat[str(N)] = res
        print(
            f"  FLAT_M4_N{N:<4d} | eps={res['eps_mean']:.4f} GS={res['max_green_stokes_err']:.2e} "
            f"drift={res['max_cauchy_drift']:.2e} noeth={res['max_global_noether_err']:.2e} "
            f"absR={res['mid_abs_ratio_mean']:6.2f} lkSh={res['mid_link_share_mean']:.4f}",
            flush=True,
        )

    saved_targets = [
        ("C11_LOC_G35_CSRG_N4096_R1", os.path.join(C11_MATS, "C11_LOC_G35_CSRG_N4096_R1.zlib"), 4096, 8),
        ("C11_UV_COV44_LOC_G35_N4096", os.path.join(C11_MATS, "C11_UV_COV44_LOC_G35_N4096.zlib"), 4096, 8),
        ("REF_MINK4D_N8192", os.path.join(C10_MATS, "REF_MINK4D_A2_N8192.zlib"), 8192, 6),
        ("C9_DU_RELLF_CSRG_N8192", os.path.join(C10_MATS, "C9_DU_RELLF_CSRG_N8192_N8192.zlib"), 8192, 6),
    ]
    block_b2_saved = {}
    for label, zpath, N, nc in saved_targets:
        if not os.path.isfile(zpath):
            print(f"  [SKIP missing] {zpath}", flush=True)
            continue
        mat = zlib.decompress(open(zpath, "rb").read())
        assert len(mat) == N * N
        t1 = time.time()
        res = c12.eval_mirror14_single(N, mat, eps_in=0.0, eps_floor=0.004, n_cuts=nc)
        res["N"] = N
        res["runtime_s"] = round(time.time() - t1, 2)
        block_b2_saved[label] = res
        print(
            f"  {label:28s} (N={N}, {res['runtime_s']:5.1f}s) | eps={res['eps_used']:.4f} "
            f"GS={res['max_green_stokes_err']:.2e} drift={res['max_cauchy_drift']:.2e} "
            f"recip={res['reciprocity_err']:.2e} noeth={res['global_noether_err']:.2e} "
            f"absR={res['mid_abs_ratio']:6.2f} lkSh={res['mid_link_share']:.4f}",
            flush=True,
        )

    # Global Mirror #14 invariants across ALL B1 + B2 runs
    all_rows = (
        list(block_b1_512.values())
        + list(block_b1_1024.values())
        + list(block_b2_flat.values())
        + list(block_b2_saved.values())
    )
    def gmax(k_ens, k_sng):
        return float(max(r.get(k_ens, r.get(k_sng, 0.0)) for r in all_rows))

    summary = {
        "n_realizations_b1": 15 * 8 + 15 * 4,
        "n_flat_sweep": 4 + 4 + 4 + 2,
        "n_saved_large": len(block_b2_saved),
        "global_max_acausal_ret_leak": gmax("max_acausal_ret_leak", "acausal_ret_leak"),
        "global_max_acausal_adv_leak": gmax("max_acausal_adv_leak", "acausal_adv_leak"),
        "global_max_green_stokes_err": gmax("max_green_stokes_err", "max_green_stokes_err"),
        "global_max_cauchy_drift": gmax("max_cauchy_drift", "max_cauchy_drift"),
        "global_max_reciprocity_err": gmax("max_reciprocity_err", "reciprocity_err"),
        "global_max_noether_err": gmax("max_global_noether_err", "global_noether_err"),
        "global_max_noether_id_err": gmax("max_noether_id_err", "max_noether_id_err"),
        "ppw_so2_delta_absR_512": round(abs(block_b1_512["PPW4_plus"]["mid_abs_ratio_mean"] - block_b1_512["PPW4_cross"]["mid_abs_ratio_mean"]), 4),
        "ppw_so2_delta_lkSh_512": round(abs(block_b1_512["PPW4_plus"]["mid_link_share_mean"] - block_b1_512["PPW4_cross"]["mid_link_share_mean"]), 5),
        "ppw_so2_delta_lkSh_1024": round(abs(block_b1_1024["PPW4_plus"]["mid_link_share_mean"] - block_b1_1024["PPW4_cross"]["mid_link_share_mean"]), 5),
    }

    payload = {
        "track": "C-12B",
        "title": "Mirror #14: Exact Discrete Causal-Set Green-Stokes / Cauchy-Cut Symplectic Flux Conservation & Global Klein-Gordon Noether Audit",
        "runtime_s": round(time.time() - t0, 2),
        "summary": summary,
        "block_b1_gr_n512": block_b1_512,
        "block_b1_gr_n1024": block_b1_1024,
        "block_b2_flat_scale_sweep": block_b2_flat,
        "block_b2_saved_n4096_n8192": block_b2_saved,
    }
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B, {time.time()-t0:.1f}s)", flush=True)
    print("SUMMARY:", json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
