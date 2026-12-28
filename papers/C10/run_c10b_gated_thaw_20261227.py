#!/usr/bin/env python3
"""Cosmogenesis Paper 11 (C-10 V1) — Track C-10B: dimension-gated link-fraction / CSRG UV thaw.

Problem inherited from Paper 10: on 2D Cov(4,4) UV seeds the relative-link-fraction controllers
(DYAD42 / LF37 / CSRG41) are over-damped at N = 1024 (Paper-10 THAW1024: R_bulk = +0.56..+0.64,
Gate 9 fail) while the plain dyadic P7 kernel thaws (R = -0.34, Gate 9 pass).
C-10 remedy: multiply every link-fraction penalty AND the CSRG flow by a dimension gate
    g(N) = smoothstep((d_MM(N) - d0) / w),   d_MM = global Myrheim-Meyer dimension of the current poset,
so that the controller is switched off while the poset is still UV-low-dimensional.

Arm UV : fresh Cov(4,4) UV seeds (draw_cov44_uv_seeds(4, 32, 1_010_555), dim <= 2 certified),
         growth seeds 1_010_000 + 131 r, N = 1024, 4 reps; ungated vs gated (d0, w) for each controller
         family, plus the P7 dyadic baseline.
Arm 4D : default 4D-sprinkled 32-element seeds, growth seeds 1_020_000 + 131 r, N = 1024, 4 reps:
         does the gate change the 4D-seeded controller? (ungated vs gated CSRG41).
Per model: d_MM at 256/512/1024, gate trace, Mirror #9 (frozen C-9 fixed floor AND C-10 adaptive eps)
at N = 1024, Mirror #12 at N = 1024, Mirrors #10/#11 on the late-epoch IR slice [768, 1024).
Gate 9 = frozen C-7 classify_mirror9 (ZERO relaxation). Gate 12 classification is attached at merge
time from the frozen C-10C Mirror-#12 references.
Usage: --part ARM:MODEL  (one model, 4 reps; both workers)  |  --merge
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

C10_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C10_DIR)
import c10_common_20261227 as cc  # noqa: E402
from c10_common_20261227 import (  # noqa: E402
    grow_c10_mat, draw_cov44_uv_seeds, certify_poset_dim_le_2, xray_c9, prefix_mat, slice_mat,
    eval_mirror9_ensemble_c9, eval_mirror9_c10_ensemble, eval_mirror12_ensemble,
    eval_mirror10_ensemble_c9, eval_mirror11_ensemble_c9,
)

PARTS = os.path.join(C10_DIR, "_c10b_parts")
REPS = 4
N = 1024
B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
DY = {**B, "mode": 42, "p0": 0.33, "vol_pow": 2.0, "k_r": 3.2, "extra_rg": 0.80}
LF = {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}
CS = {**BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0, "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74}


def gate(d0: float, w: float) -> dict:
    return {"gate_mode": 1, "gate_d0": d0, "gate_w": w}


MODELS = {
    "P7_DYAD": {**B, "mode": 15, "p0": 0.33, "vol_pow": 2.0},
    "DYAD42": DY,
    "DYAD42_G35": {**DY, **gate(3.5, 0.3)},
    "LF37": LF,
    "LF37_G35": {**LF, **gate(3.5, 0.3)},
    "CSRG41": CS,
    "CSRG41_G30": {**CS, **gate(3.0, 0.5)},
    "CSRG41_G32": {**CS, **gate(3.25, 0.5)},
    "CSRG41_G35": {**CS, **gate(3.5, 0.3)},
}
ARMS = {
    "UV": {"models": ["P7_DYAD", "DYAD42", "DYAD42_G35", "LF37", "LF37_G35", "CSRG41", "CSRG41_G30",
                      "CSRG41_G32", "CSRG41_G35"], "seed0": 1_010_000, "uv_seed": 1_010_555},
    "4D": {"models": ["CSRG41", "CSRG41_G32", "CSRG41_G35"], "seed0": 1_020_000, "uv_seed": None},
}


def work(args):
    nm, cfg, seed, uv = args
    t0 = time.time()
    m, tr, beta4, gt = grow_c10_mat(N, cfg, seed, uv)
    prof = {}
    for n in (128, 256, 512, 1024):
        x = xray_c9(n, prefix_mat(m, N, n), seed + n)
        prof[str(n)] = {"d_MM": round(x["d_MM"], 4), "h": round(x["h"], 3)}
    g_at = {str(n): round(gt[n - 1], 4) for n in (64, 128, 192, 256, 384, 512, 768, 1024)}
    tr_at = {str(n): round(tr[n - 1], 4) for n in (128, 256, 512, 1024)}
    return {"seed": seed, "mat": m, "profile": prof, "gate": g_at, "trace": tr_at,
            "gate_mean_256_1024": round(sum(gt[255:1024]) / 769.0, 4), "grow_s": round(time.time() - t0, 1)}


def run_part(arm: str, nm: str) -> None:
    os.makedirs(PARTS, exist_ok=True)
    a = ARMS[arm]
    cfg = MODELS[nm]
    if a["uv_seed"] is not None:
        uv, _ = draw_cov44_uv_seeds(REPS, 32, a["uv_seed"])
        assert all(certify_poset_dim_le_2(32, s) for s in uv)
    else:
        uv = [None] * REPS
    t0 = time.time()
    jobs = [(nm, cfg, a["seed0"] + 131 * r, uv[r]) for r in range(REPS)]
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(work, jobs))
    mats = [z.pop("mat") for z in rows]
    base = a["seed0"] + 50_000
    m9 = eval_mirror9_ensemble_c9(N, mats, base + 7000)
    m9a = eval_mirror9_c10_ensemble(N, mats, base + 7000)
    m12 = eval_mirror12_ensemble(N, mats, base + 19000)
    ir = [slice_mat(m, N, 768, 1024) for m in mats]
    m10, p10 = eval_mirror10_ensemble_c9(256, ir, base + 23000)
    m11, p11 = eval_mirror11_ensemble_c9(256, ir, base + 29000)
    avg = lambda xs: round(sum(xs) / len(xs), 4)  # noqa: E731
    out = {
        "arm": arm, "model": nm, "cfg": cfg, "reps": REPS, "N": N,
        "uv_seed_source": (f"draw_cov44_uv_seeds({REPS}, 32, {a['uv_seed']})" if a["uv_seed"] else "gen_mink(4, 32, Random(seed+777))"),
        "per_rep": rows,
        "d_MM_mean": {n: avg([z["profile"][n]["d_MM"] for z in rows]) for n in ("128", "256", "512", "1024")},
        "gate_mean_256_1024": avg([z["gate_mean_256_1024"] for z in rows]),
        "mirror9_c9_fixed_floor_N1024": m9, "mirror9_c10_adaptive_N1024": m9a,
        "mirror12_N1024": m12,
        "mirror10_ir768_1024": m10, "mirror11_ir768_1024": m11, "max_sj4_purity_ir": max(p10, p11),
        "runtime_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(PARTS, f"{arm}__{nm}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    rg = m9["rg_matched"]
    s12 = m12["stats"]
    print(f"[{arm}] {nm:12s} d={out['d_MM_mean']['256']:.2f}->{out['d_MM_mean']['512']:.2f}->{out['d_MM_mean']['1024']:.2f} "
          f"gate={out['gate_mean_256_1024']:.2f} | M9c9 R={rg['mean_R_bulk']:+.3f} huy={rg['huygens_ratio']:.2f} "
          f"G9={m9['classification']['gate9_pass']} | M9a R={m9a['adaptive_eps']['mean_R_bulk']:+.3f} "
          f"G9a={m9a['classification']['gate9_pass']} | k2={s12['kappa2']:.3f} s2={s12['s2']:+.3f} | "
          f"G10ir={m10['classification']['gate10_pass']} G11ir={m11['classification']['gate11_pass']} ({out['runtime_s']}s)",
          flush=True)


def merge() -> None:
    with open(os.path.join(C10_DIR, "c10_mirror12_frozen_refs_20261227.json"), encoding="utf-8") as f:
        fr = json.load(f)
    cc.M12_REFS.update({k: list(v) for k, v in fr["M12_REFS"].items()})
    cc.M12_SCALES[:] = list(fr["M12_SCALES"])
    res = {}
    for arm, a in ARMS.items():
        for nm in a["models"]:
            with open(os.path.join(PARTS, f"{arm}__{nm}.json"), encoding="utf-8") as f:
                r = json.load(f)
            r["mirror12_N1024"]["classification"] = cc.classify_mirror12(r["mirror12_N1024"]["stats"])
            res[f"{arm}__{nm}"] = r
    summary = {}
    for k, r in res.items():
        rg = r["mirror9_c9_fixed_floor_N1024"]["rg_matched"]
        summary[k] = {
            "d_MM_1024": r["d_MM_mean"]["1024"], "gate_mean_256_1024": r["gate_mean_256_1024"],
            "R_bulk_c9": rg["mean_R_bulk"], "huygens_c9": rg["huygens_ratio"],
            "G9_c9": r["mirror9_c9_fixed_floor_N1024"]["classification"]["gate9_pass"],
            "R_bulk_adaptive": r["mirror9_c10_adaptive_N1024"]["adaptive_eps"]["mean_R_bulk"],
            "G9_adaptive": r["mirror9_c10_adaptive_N1024"]["classification"]["gate9_pass"],
            "kappa2": r["mirror12_N1024"]["stats"]["kappa2"],
            "G12": r["mirror12_N1024"]["classification"]["gate12_pass"],
            "M12_nearest": r["mirror12_N1024"]["classification"]["nearest_manifold"],
            "G10_ir": r["mirror10_ir768_1024"]["classification"]["gate10_pass"],
            "G11_ir": r["mirror11_ir768_1024"]["classification"]["gate11_pass"],
        }
    payload = {
        "track": "C-10B", "title": "Dimension-gated link-fraction / CSRG UV thaw at N = 1024",
        "gate_rule": "g = smoothstep01((d_MM - d0)/w), smoothstep01(x) = 3x^2 - 2x^3 on clamp(x, 0, 1)",
        "gate9_rule": "frozen C-7 classify_mirror9 (|R|<=0.45, huygens>=1.35, wf>=0.10, nearest MINK_4D, leak=0)",
        "screen_note": "Selection screen (2 reps, UV seed 991555, growth seeds 991000+131r) is disjoint from this run; "
                       "screen_c10_gate_20261227.py sel a/b/c.",
        "summary": summary, "models": res,
        "standard_b": {"three_plus_one_derived": False, "einstein_equations_derived": False,
                       "nonlinear_spin2_graviton_derived": False, "continuum_4d_qft_derived": False,
                       "hawking_unruh_derived": False},
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C10_DIR, "c10b_gated_thaw_n1024_20261227.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    for k, s in summary.items():
        print(f"  {k:18s} {s}")
    print(f"C-10B MERGED -> {out_p} sha256={wrapped['canonical_payload_sha256']}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", action="append", default=[])
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    for p in a.part:
        arm, nm = p.split(":")
        run_part(arm, nm)
    if a.merge:
        merge()


if __name__ == "__main__":
    main()
