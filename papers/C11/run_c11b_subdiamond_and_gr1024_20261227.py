#!/usr/bin/env python3
"""Track C-11B: Covariant Interior Open Alexandrov Sub-Diamond QFT & Curved-GR N=1024 Mirror #12.

Blocks:
  B1: Flat M^4 scale sweep (N = 512, 1024, 2048, 4096, 8192): head-to-head comparison of
      naive tail-slab [N-256, N) vs coordinate-free interior open Alexandrov sub-diamonds I(x,y)
      under Physical 4D Mirrors #10 and #11 (ZERO gate relaxation).
  B2: Retroactive interior open sub-diamond QFT audit of all 9 saved Paper-11 N=4096 and N=8192
      causal sets in C10DIR/_c10_mats/ (comparing tail-slab vs interior sub-diamonds).
  B3: All 15 exact analytical GR spacetimes + KR_3 null under Mirror #12 at N = 1024 (8 reps each),
      resolving Paper 11's 4/11 curved-GR n_band_pairs < 100 small-N deficit with ZERO gate relaxation.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import random
import sys
import time
import zlib

C11_DIR = os.path.dirname(os.path.abspath(__file__))
C10_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c10_phase10_12of12_adaptiveeps_gatedcsrg_mirror12_n8192_20261227"
sys.path.insert(0, C11_DIR)

import c11_common_20261227 as c11  # noqa: E402

OUT_JSON = os.path.join(C11_DIR, "c11b_subdiamond_and_gr1024_20261227.json")

SPACETIMES_15 = [
    ("MINK_2D", "mink", 2.0, 0.0, 0.0),
    ("MINK_3D", "mink", 3.0, 0.0, 0.0),
    ("MINK_4D", "mink", 4.0, 0.0, 0.0),
    ("MINK_5D", "mink", 5.0, 0.0, 0.0),
    ("KR_3LYR", "kr3", 0.0, 0.0, 0.0),
    ("DS4_L060", "ds4", 0.60, 0.0, 0.0),
    ("DS4_L092", "ds4", 0.92, 0.0, 0.0),
    ("ADS4_H070", "ads4", 0.70, 0.0, 0.0),
    ("ADS4_H085", "ads4", 0.85, 0.0, 0.0),
    ("FLRW_RAD_L80", "flrw", 1.0, 0.80, 0.0),
    ("FLRW_MAT_L85", "flrw", 2.0, 0.85, 0.0),
    ("PPW4_plus", "ppw", 2.0, 2.0, 0.0),
    ("PPW4_cross", "ppw", 2.0, 2.0, math.pi / 4.0),
    ("SCHW_M015", "schw", 0.15, 2.2, 0.0),
    ("SCHW_M030", "schw", 0.30, 2.2, 0.0),
]

SAVED_C10_MATS = [
    ("P8_DU_SCALESEP_H028_N4096", 4096, "P8_DU_SCALESEP_H028_N4096.zlib"),
    ("C8_DU_LFRAC_M24_N4096", 4096, "C8_DU_LFRAC_M24_N4096.zlib"),
    ("C9_DU_RELLF_CSRG_N4096_S978", 4096, "C9_DU_RELLF_CSRG_N4096.zlib"),
    ("C9_DU_RELLF_CSRG_N4096_R1", 4096, "C9_DU_RELLF_CSRG_N4096_R1_N4096.zlib"),
    ("C9_DU_RELLF_CSRG_N4096_R2", 4096, "C9_DU_RELLF_CSRG_N4096_R2_N4096.zlib"),
    ("C10_GATED_CSRG_G35_N4096_R1", 4096, "C10_GATED_CSRG_G35_N4096_R1_N4096.zlib"),
    ("C10_GATED_CSRG_G35_N4096_R2", 4096, "C10_GATED_CSRG_G35_N4096_R2_N4096.zlib"),
    ("C9_DU_RELLF_CSRG_N8192", 8192, "C9_DU_RELLF_CSRG_N8192_N8192.zlib"),
    ("REF_MINK4D_N8192", 8192, "REF_MINK4D_A2_N8192.zlib"),
]


def gen_one(kind: str, p1: float, p2: float, p3: float, N: int, seed: int) -> bytes:
    if kind == "mink":
        return c11.gen_mink(int(p1), N, random.Random(seed))
    if kind == "kr3":
        return c11.gen_kr3(N, random.Random(seed))
    if kind == "ds4":
        return c11.gen_ds4_c9(N, p1, seed)
    if kind == "ads4":
        return c11.gen_ads4_c9(N, p1, seed)
    if kind == "flrw":
        return c11.gen_flrw_c9(N, p1, p2, seed)
    if kind == "ppw":
        return c11.gen_ppw4_pol_c9(N, p1, p2, p3, seed)
    if kind == "schw":
        return c11.gen_weak_schw_c9(N, p1, p2, seed)
    raise ValueError(kind)


def aggregate_subdiam_reps(N: int, mats: list[bytes], seed_base: int, x_min: int,
                           M_min: int, M_max: int, M_target: int, max_diams_per_rep: int) -> tuple[dict, float]:
    m10_l, m11_l, sizes, dims, min_idxs = [], [], [], [], []
    max_pur4 = 0.0
    for r, mat in enumerate(mats):
        ds = c11.extract_interior_subdiamonds(
            N, mat, x_min=x_min, M_min=M_min, M_max=M_max, M_target=M_target,
            max_ov=0.25, max_diams=max_diams_per_rep, seed=seed_base + r * 101,
        )
        if not ds and x_min > 32:
            ds = c11.extract_interior_subdiamonds(
                N, mat, x_min=max(32, x_min // 2), M_min=max(120, M_min - 40), M_max=M_max, M_target=M_target,
                max_ov=0.35, max_diams=max_diams_per_rep, seed=seed_base + r * 101 + 7,
            )
        for k, d in enumerate(ds):
            sizes.append(d["M"])
            min_idxs.append(d["indices"][0])
            dims.append(c11.xray_c9(d["M"], d["mat"], seed_base + r * 100 + k * 7)["d_MM"])
            r10 = c11.eval_mirror10_single_c9(d["M"], d["mat"], 0.0, seed_base + 1000 + r * 100 + k * 37)
            r11 = c11.eval_mirror11_single_c9(d["M"], d["mat"], 0.0, seed_base + 2000 + r * 100 + k * 43)
            m10_l.append(r10); m11_l.append(r11)
            max_pur4 = max(max_pur4, r10["sj4_purity_err"], r11["sj4_purity_err"])

    if not m10_l:
        return {"n_subdiamonds": 0, "G10_subdiam": False, "G11_subdiam": False}, 0.0

    ns = len(m10_l)
    a10 = {k: round(sum(x[k] for x in m10_l) / ns, 5) for k in m10_l[0]}
    a10["kg_residual"] = float(max(x["kg_residual"] for x in m10_l))
    a10["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in m10_l))
    a10["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in m10_l))
    c10s = c11.classify_mirror10(a10)

    a11 = {k: round(sum(x[k] for x in m11_l) / ns, 5) for k in m11_l[0]}
    a11["kg_residual"] = float(max(x["kg_residual"] for x in m11_l))
    a11["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in m11_l))
    a11["max_comm_cross"] = float(max(x["max_comm_cross"] for x in m11_l))
    a11["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in m11_l))
    vmi = [x["min_MI_spacelike"] for x in m11_l if x["min_MI_spacelike"] > -0.5]
    vssa = [x["min_SSA_spacelike"] for x in m11_l if x["min_SSA_spacelike"] > -0.5]
    a11["n_reps_with_sp_pairs"] = len(vmi)
    a11["n_reps_with_sp_triples"] = len(vssa)
    a11["min_MI_spacelike"] = round(float(min(vmi)), 6) if len(vmi) >= max(1, ns // 2) else -1.0
    a11["min_SSA_spacelike"] = round(float(min(vssa)), 6) if len(vssa) >= max(1, ns // 2) else -1.0
    c11s = c11.classify_mirror11(a11)

    return {
        "n_subdiamonds": ns,
        "x_min_target": x_min,
        "min_elem_index": int(min(min_idxs)),
        "disjoint_from_uv32": bool(min(min_idxs) >= 32),
        "mean_M": round(sum(sizes) / ns, 2),
        "sizes": sizes,
        "mean_d_MM_subdiam": round(sum(dims) / ns, 4),
        "mirror10": {"rg_matched": a10, "classification": c10s},
        "mirror11": {"rg_matched": a11, "classification": c11s},
        "G10_subdiam": bool(c10s["gate10_pass"]),
        "G11_subdiam": bool(c11s["gate11_pass"]),
        "max_sj4_purity": max_pur4,
    }, max_pur4


def block_b1_flat_scale_sweep() -> tuple[dict, float]:
    print("=== [C-11B Block B1] Flat M^4 Scale Sweep: Tail-Slab vs Interior Open Sub-Diamonds ===", flush=True)
    specs = [
        (512,  4, 32,   80,  220, 140, 1),
        (1024, 4, 32,   140, 320, 240, 2),
        (2048, 4, 128,  180, 320, 256, 2),
        (4096, 2, 512,  210, 300, 256, 4),
        (8192, 1, 2048, 220, 290, 256, 6),
    ]
    out = {}
    max_pur4 = 0.0
    for N, reps, xmin, mmin, mmax, mtgt, md in specs:
        t0 = time.time()
        if N == 8192:
            with open(os.path.join(C10_DIR, "_c10_mats", "REF_MINK4D_A2_N8192.zlib"), "rb") as f:
                mats = [zlib.decompress(f.read())]
        else:
            mats = [c11.gen_mink(4, N, random.Random(1110000 + N * 10 + r)) for r in range(reps)]
        tails = [c11.slice_mat(m, N, N - 256, N) for m in mats]
        tail_dims = [c11.xray_c9(256, tm, 1115000 + N + r)["d_MM"] for r, tm in enumerate(tails)]
        m10_t, p10t = c11.eval_mirror10_ensemble_c9(256, tails, 1116000 + N)
        m11_t, p11t = c11.eval_mirror11_ensemble_c9(256, tails, 1117000 + N)
        sub_r, ps = aggregate_subdiam_reps(N, mats, 1118000 + N, xmin, mmin, mmax, mtgt, md)
        max_pur4 = max(max_pur4, p10t, p11t, ps)

        row = {
            "N": N, "reps": len(mats), "runtime_s": round(time.time() - t0, 2),
            "tail_slab": {
                "slice": f"[{N-256}, {N})",
                "mean_d_MM": round(sum(tail_dims) / len(tail_dims), 4),
                "mirror10": m10_t, "mirror11": m11_t,
                "G10_tail": bool(m10_t["classification"]["gate10_pass"]),
                "G11_tail": bool(m11_t["classification"]["gate11_pass"]),
            },
            "interior_subdiamond": sub_r,
        }
        out[str(N)] = row
        eta2_s = sub_r["mirror11"]["rg_matched"]["eta_uv2"] if sub_r.get("mirror11") else 0.0
        print(
            f"  M^4 N={N:4d} (reps={len(mats)}) | Tail [N-256..N): d={row['tail_slab']['mean_d_MM']:.2f} "
            f"G10/11={int(row['tail_slab']['G10_tail'])}/{int(row['tail_slab']['G11_tail'])} | "
            f"SubDiam (n={sub_r['n_subdiamonds']}, M={sub_r.get('mean_M', 0):.0f}, min_idx={sub_r.get('min_elem_index', -1)}, d={sub_r.get('mean_d_MM_subdiam', 0):.2f}): "
            f"G10/11={int(sub_r['G10_subdiam'])}/{int(sub_r['G11_subdiam'])} "
            f"eta2={eta2_s:.3f} ({row['runtime_s']}s)",
            flush=True,
        )
    return out, max_pur4


def block_b2_saved_c10_mats() -> tuple[dict, float]:
    print("\n=== [C-11B Block B2] Retroactive Interior Sub-Diamond QFT Audit of Saved Paper-11 N=4096/8192 Sets ===", flush=True)
    out = {}
    max_pur4 = 0.0
    for idx, (label, N, fname) in enumerate(SAVED_C10_MATS):
        path = os.path.join(C10_DIR, "_c10_mats", fname)
        assert os.path.exists(path), f"Missing saved matrix: {path}"
        t0 = time.time()
        with open(path, "rb") as f:
            raw_z = f.read()
        mat = zlib.decompress(raw_z)
        assert len(mat) == N * N
        sha = hashlib.sha256(mat).hexdigest()

        tail = c11.slice_mat(mat, N, N - 256, N)
        d_tail = c11.xray_c9(256, tail, 1120000 + idx * 10)["d_MM"]
        m10_t, p10t = c11.eval_mirror10_ensemble_c9(256, [tail], 1121000 + idx * 100)
        m11_t, p11t = c11.eval_mirror11_ensemble_c9(256, [tail], 1122000 + idx * 100)

        xmin = 1024 if N == 4096 else 2048
        sub_r, ps = aggregate_subdiam_reps(N, [mat], 1123000 + idx * 100, xmin, 200, 310, 256, 4)
        max_pur4 = max(max_pur4, p10t, p11t, ps)

        row = {
            "N": N, "source_file": fname, "mat_sha256": sha, "runtime_s": round(time.time() - t0, 2),
            "tail_slab": {
                "mean_d_MM": round(d_tail, 4),
                "mirror10": m10_t, "mirror11": m11_t,
                "G10_tail": bool(m10_t["classification"]["gate10_pass"]),
                "G11_tail": bool(m11_t["classification"]["gate11_pass"]),
            },
            "interior_subdiamond": sub_r,
        }
        out[label] = row
        print(
            f"  {label:28s} (N={N}) | Tail G10/11={int(row['tail_slab']['G10_tail'])}/{int(row['tail_slab']['G11_tail'])} (d={d_tail:.2f}) | "
            f"SubDiam (n={sub_r['n_subdiamonds']}, M={sub_r.get('mean_M', 0):.0f}, min={sub_r.get('min_elem_index', -1)}, d={sub_r.get('mean_d_MM_subdiam', 0):.2f}): "
            f"G10/11={int(sub_r['G10_subdiam'])}/{int(sub_r['G11_subdiam'])} ({row['runtime_s']}s)",
            flush=True,
        )
    return out, max_pur4


def block_b3_gr1024_mirror12() -> dict:
    print("\n=== [C-11B Block B3] All 15 Analytical GR Spacetimes + KR_3 under Mirror #12 at N=1024 (8 reps) ===", flush=True)
    out = {}
    n_curved_pass = 0
    n_curved_ge100 = 0
    t0 = time.time()
    for i, (nm, kind, p1, p2, p3) in enumerate(SPACETIMES_15):
        mats = [gen_one(kind, p1, p2, p3, 1024, 1130000 + i * 1000 + r) for r in range(8)]
        ens = c11.eval_mirror12_ensemble(1024, mats, 1130000 + i * 100)
        out[nm] = ens
        st, cl = ens["stats"], ens["classification"]
        is_curved = (kind not in ("mink", "kr3"))
        if is_curved:
            if cl["gate12_pass"]:
                n_curved_pass += 1
            if st["n_band_pairs"] >= c11.M12_MIN_BAND_PAIRS:
                n_curved_ge100 += 1
        print(
            f"  GR1024 {nm:13s} | k2={st['kappa2']:.4f}±{st['kappa2_rep_sd']:.4f} s2={st['s2']:+.3f} "
            f"k3={st['kappa3']:.4f} born={st['born_ratio']:.3f} nb_min={st['n_band_pairs']:5.0f} | "
            f"near={cl['nearest_manifold']:7s} G12={str(cl['gate12_pass']):5s} ({time.time()-t0:.0f}s)",
            flush=True,
        )
    flat_self_match = sum(1 for d in (2, 3, 4, 5) if out[f"MINK_{d}D"]["classification"]["nearest_manifold"] == f"MINK_{d}D")
    kr_rejected = (not out["KR_3LYR"]["classification"]["gate12_pass"])
    ladder_ok = (
        out["DS4_L092"]["stats"]["kappa2"] < out["DS4_L060"]["stats"]["kappa2"]
        < out["MINK_4D"]["stats"]["kappa2"]
        < out["ADS4_H070"]["stats"]["kappa2"] < out["ADS4_H085"]["stats"]["kappa2"]
    )
    print(
        f"  [SUMMARY] flat_self_match={flat_self_match}/4, KR3_rejected={kr_rejected}, "
        f"curved_nb_ge_100={n_curved_ge100}/10, curved_G12_pass={n_curved_pass}/10, dS<M4<AdS_ladder={ladder_ok}",
        flush=True,
    )
    return {
        "N": 1024, "reps": 8, "m_mass": c11.M12_MASS,
        "frozen_M12_REFS": c11.M12_REFS, "frozen_M12_SCALES": c11.M12_SCALES,
        "M12_MIN_BAND_PAIRS": c11.M12_MIN_BAND_PAIRS,
        "spacetimes": out,
        "summary": {
            "flat_self_match": f"{flat_self_match}/4",
            "kr3_rejected": kr_rejected,
            "n_curved_spacetimes": 10,
            "curved_nb_ge_100": n_curved_ge100,
            "curved_gate12_pass": n_curved_pass,
            "ds_mink_ads_kappa2_ladder": ladder_ok,
            "max_acausal_leakage": max(v["stats"]["acausal_leakage"] for v in out.values()),
        },
    }


def main():
    t0 = time.time()
    b1, p1 = block_b1_flat_scale_sweep()
    b2, p2 = block_b2_saved_c10_mats()
    b3 = block_b3_gr1024_mirror12()
    payload = {
        "track": "C-11B",
        "title": "Covariant Interior Open Alexandrov Sub-Diamond QFT & Curved-GR N=1024 Mirror #12 Audit",
        "block_b1_flat_scale_sweep": b1,
        "block_b2_saved_c10_mats": b2,
        "block_b3_gr1024_mirror12": b3,
        "max_sj4_purity": max(p1, p2),
        "total_runtime_s": round(time.time() - t0, 2),
    }
    raw = json.dumps(payload, indent=2, sort_keys=True).encode("utf-8")
    with open(OUT_JSON, "wb") as f:
        f.write(raw)
    sha = hashlib.sha256(raw).hexdigest()
    print(f"\n[C-11B COMPLETE] {OUT_JSON} ({len(raw)} B, sha256={sha[:16]}...) in {payload['total_runtime_s']}s", flush=True)


if __name__ == "__main__":
    main()
