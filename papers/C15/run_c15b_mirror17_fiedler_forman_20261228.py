#!/usr/bin/env python3
"""Track C-15B (Cosmogenesis Paper 16 / Phase 15):
Mirror #17 — Pure-Order Normalized Hasse-Link Laplacian L_H = I - D_H^{-1/2} A_H D_H^{-1/2}
(Exact Trace = N_non_iso, Exact Null Vector, Spectral Sandwich [0, 2], Fiedler Algebraic
Connectivity lambda_2), Exact Triangle-Free Hasse 4-Cycle Augmented Forman-Ricci Curvature
F_aug(e) = 4 - d_u - d_v + 3*sq(e) with Disjoint Causal 2-Diamond vs Spacelike W-Square
Splitting & Exact Integer Handshaking, and Exact Heat-Kernel von Neumann Spectral Entropy
S_vN(t) & Quantum Network Specific Heat C_vN(t).

Block B1: Full 15 analytical GR spacetimes (MINK_2D..5D, KR_3LYR, dS4, AdS4, FLRW, PPW4 +/x,
          Schw M=0.15/0.30) at N=512 (8 reps) and N=1024 (4 reps) — 180 realizations (exact dense dsyev_).
Block B2: Flat M^4 scale sweep N=256..2048 (14 realizations) + 6 saved N=4096 & N=8192
          flat/emergent causal sets including C14D filamented U2@8k (200 total realizations).
"""
from __future__ import annotations

import json
import os
import random
import sys
import time
import zlib

C15_DIR = os.path.dirname(os.path.abspath(__file__))
C14_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c14_phase14_curvstab_mirror16_lensing_n8192_20261228"
C13_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c13_phase13_uncappedhyb_mirror15_quadrupole_n8192uv_20261227"
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
C10_MATS = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227/_c10_mats"
for _d in (C15_DIR, C14_DIR, C13_DIR, C12_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c15_common_20261228 as c15  # noqa: E402
import run_c12b_mirror14_conservation_20261227 as c12b  # noqa: E402


def main():
    t0 = time.time()
    out_path = os.path.join(C15_DIR, "c15b_mirror17_fiedler_forman_20261228.json")
    print("=== TRACK C-15B: MIRROR #17 FIEDLER LAPLACIAN, 4-CYCLE FORMAN-RICCI & VON NEUMANN ENTROPY ===", flush=True)

    block_b1_512 = {}
    block_b1_1024 = {}
    for N, reps, seed_off, bucket in [
        (512, 8, 1540000, block_b1_512),
        (1024, 4, 1550000, block_b1_1024),
    ]:
        print(f"\n--- Block B1: 15 GR Spacetimes at N={N} ({reps} reps, exact dense dsyev_) ---", flush=True)
        for idx, nm in enumerate(c12b.SPACETIMES_15):
            mats = [c12b.gen_gr_spacetime(nm, N, seed_off + idx * 1000 + r * 97) for r in range(reps)]
            res = c15.eval_mirror17_ensemble(N, mats)
            bucket[nm] = res
            print(
                f"  {nm:14s} | tri={res['max_n_triangles']:.0f} hs={res['max_handshaking_err']:.0f} "
                f"tr={res['max_trace_err']:.1e} nl={res['max_null_vec_err']:.1e} "
                f"| lam2={res['lam2_fiedler_mean']:.4f} phiD={res['phi_diam_mean']:.3f} "
                f"Faug={res['Faug_mean']:+7.1f} Sn8={res['S_vn_norm_t8_mean']:.3f} C8={res['C_vn_t8_mean']:.3f}",
                flush=True,
            )

    print("\n--- Block B2: Flat M^4 Scale Sweep (N=256..2048) & 6 Saved N=4096/8192 Posets ---", flush=True)
    block_b2_flat = {}
    for N, reps, sb in [(256, 4, 1560256), (512, 4, 1560512), (1024, 4, 1561024), (2048, 2, 1562048)]:
        mats = [c15.gen_mink(4, N, random.Random(sb + r * 97)) for r in range(reps)]
        res = c15.eval_mirror17_ensemble(N, mats)
        block_b2_flat[str(N)] = res
        print(
            f"  FLAT_M4_N{N:<4d} | tri={res['max_n_triangles']:.0f} hs={res['max_handshaking_err']:.0f} "
            f"| lam2={res['lam2_fiedler_mean']:.4f} phiD={res['phi_diam_mean']:.3f} "
            f"Faug={res['Faug_mean']:+7.1f} Sn8={res['S_vn_norm_t8_mean']:.3f}",
            flush=True,
        )

    saved_targets = [
        ("C14_VCSRG44_N4096_S978",        os.path.join(C14_DIR, "_c14_mats", "C14_VCSRG44_N4096_S978.zlib"), 4096),
        ("C14_UV_COV44_VCSRG44_N4096_U2", os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N4096_U2.zlib"), 4096),
        ("REF_MINK4D_N8192",              os.path.join(C10_MATS, "REF_MINK4D_A2_N8192.zlib"), 8192),
        ("C13_MSHYB_CSRG_N8192_S978",     os.path.join(C13_DIR, "_c13_mats", "C13_MSHYB_CSRG_N8192_S978.zlib"), 8192),
        ("C14_VCSRG44_N8192_S978",        os.path.join(C14_DIR, "_c14_mats", "C14_VCSRG44_N8192_S978.zlib"), 8192),
        ("C14_UV_COV44_VCSRG44_N8192_U2", os.path.join(C14_DIR, "_c14_mats", "C14_UV_COV44_VCSRG44_N8192_U2.zlib"), 8192),
    ]
    block_b2_saved = {}
    for label, zpath, N in saved_targets:
        if not os.path.isfile(zpath):
            print(f"  [SKIP missing] {zpath}", flush=True)
            continue
        mat = zlib.decompress(open(zpath, "rb").read())
        t1 = time.time()
        res = c15.eval_mirror17_single(N, mat)
        res["N"] = N
        res["runtime_s"] = round(time.time() - t1, 2)
        block_b2_saved[label] = res
        print(
            f"  {label:30s} (N={N}, {res['runtime_s']:4.2f}s) | tri={res['n_triangles']:.0f} "
            f"hs={max(res['handshaking_diam_err'], res['handshaking_W_err'], res['forman_sum_err']):.0f} "
            f"| lam2={res['lam2_fiedler']:.5f} phiD={res['phi_diam']:.3f} "
            f"Faug={res['Faug_mean']:+7.1f} Sn8={res['S_vn_norm_t8']:.3f}",
            flush=True,
        )

    all_ens = list(block_b1_512.values()) + list(block_b1_1024.values()) + list(block_b2_flat.values())
    all_sav = list(block_b2_saved.values())
    summary = {
        "n_realizations_b1": 15 * 8 + 15 * 4,
        "n_flat_sweep": 4 + 4 + 4 + 2,
        "n_saved_large": len(all_sav),
        "n_realizations_total": 15 * 8 + 15 * 4 + 14 + len(all_sav),
        "global_max_n_triangles": max(
            max(r["max_n_triangles"] for r in all_ens),
            max((r["n_triangles"] for r in all_sav), default=0.0),
        ),
        "global_max_handshaking_err": max(
            max(r["max_handshaking_err"] for r in all_ens),
            max((max(r["handshaking_diam_err"], r["handshaking_W_err"], r["forman_sum_err"]) for r in all_sav), default=0.0),
        ),
        "global_max_trace_err": max(
            max(r["max_trace_err"] for r in all_ens),
            max((r["trace_err"] for r in all_sav), default=0.0),
        ),
        "global_max_null_vec_err": max(
            max(r["max_null_vec_err"] for r in all_ens),
            max((r["null_vec_err"] for r in all_sav), default=0.0),
        ),
        "global_max_spec_sandwich_viol": max(
            max(r["max_spec_sandwich_viol"] for r in all_ens),
            max((r["spec_sandwich_viol"] for r in all_sav), default=0.0),
        ),
        "global_max_vn_mono_viol": max(
            max(r["max_vn_mono_viol"] for r in all_ens),
            max((r["vn_mono_viol"] for r in all_sav), default=0.0),
        ),
        "global_max_vn_bound_viol": max(
            max(r["max_vn_bound_viol"] for r in all_ens),
            max((r["vn_bound_viol"] for r in all_sav), default=0.0),
        ),
    }

    payload = {
        "track": "C-15B",
        "title": "Mirror #17: Pure-Order Normalized Hasse-Link Laplacian Fiedler Connectivity, Exact 4-Cycle Augmented Forman-Ricci Curvature (Causal 2-Diamonds vs Spacelike W-Squares), & Heat-Kernel von Neumann Spectral Entropy",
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
