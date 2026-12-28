#!/usr/bin/env python3
"""Cosmogenesis Paper 11 (C-10 V1) — Track C-10A: Adaptive-eps Mirror #9 rescue at N = 4096.

Block A1: Cross-library bit-exact replay of the Paper-10 N = 4096 trajectories (same seeds, C-10
          8192-bit library) for P8_DU_SCALESEP_H028, C8_DU_LFRAC_M24 and C9_DU_RELLF_CSRG, then
          Mirror #9 with (i) the frozen C-9 fixed floor eps >= 0.04 and (ii) the C-10 adaptive
          eps = clamp(0.55/kbar, 0.004, 0.35), at nested prefixes N = 512, 1024, 2048, 4096.
Block A2: Flat 4D reference eps-scan (3 independent sprinklings per N = 512..4096 + one N = 8192):
          C-9 vs C-10 Mirror #9 on exactly the same causal sets.
Gate 9 criteria are the frozen C-7 classify_mirror9 (|R| <= 0.45, huygens >= 1.35, wf >= 0.10,
nearest MINK_4D, zero acausal leakage) — ZERO relaxation; only the smearing floor changes.
Usage: --step TAG:STOP_N (chunked, bit-exact checkpoints) | --from8192 TAG | --a2 | --a2-8192 | --merge
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
import random
import sys
import time
import zlib

C10_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C10_DIR)
from c10_common_20261227 import (  # noqa: E402
    LIB10, C9_DIR, gen_mink, prefix_mat, xray_c9, grow_c10_mat, classify_mirror9,
    eval_mirror9_c10_single, eval_mirror12_single,
)

PARTS = os.path.join(C10_DIR, "_c10a_parts")
MATS = os.path.join(C10_DIR, "_c10_mats")
BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
CFGS = {
    "P8_DU_SCALESEP_H028": ({**BH28, "mode": 28, "p0": 0.28}, 972001),
    "C8_DU_LFRAC_M24": ({**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}, 974001),
    "C9_DU_RELLF_CSRG": ({**BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0,
                          "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74}, 978001),
}
M9_KEYS = ("mean_R_bulk", "huygens_ratio", "wf_decay_exp", "acausal_leakage", "kbar_links",
           "huygens_shell_ratio", "quad_cancel_ratio", "Q2_matched", "Q3_matched", "cv_vol_tau4")


def save_mat(tag: str, N: int, mat: bytes) -> str:
    os.makedirs(MATS, exist_ok=True)
    p = os.path.join(MATS, f"{tag}_N{N}.zlib")
    with open(p, "wb") as f:
        f.write(zlib.compress(mat, 6))
    return p


def load_mat(tag: str, N: int) -> bytes:
    with open(os.path.join(MATS, f"{tag}_N{N}.zlib"), "rb") as f:
        return zlib.decompress(f.read())


def m9_c9(N: int, mat: bytes, seed: int) -> dict:
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 16)()
    LIB10.eval_mirror9_c7(N, arr, 0.0, seed, o)
    idx = {"mean_R_bulk": 0, "huygens_ratio": 7, "wf_decay_exp": 9, "acausal_leakage": 6, "kbar_links": 15,
           "huygens_shell_ratio": 8, "quad_cancel_ratio": 10, "Q2_matched": 12, "Q3_matched": 13, "cv_vol_tau4": 14}
    return {k: float(o[i]) for k, i in idx.items()}


def both_m9(N: int, mat: bytes, seed: int) -> dict:
    a = m9_c9(N, mat, seed)
    b = eval_mirror9_c10_single(N, mat, 0.0, seed)
    ra = {k: round(a[k], 5) for k in M9_KEYS}
    rb = {k: round(b[k], 5) for k in M9_KEYS}
    rb["eps_used"] = round(b["eps_used"], 6); rb["floor_bound"] = b["floor_bound"]
    ra["eps_used"] = round(max(0.04, min(0.35, 0.55 / max(1.0, a["kbar_links"]))), 6)
    return {"c9_fixed_floor": {**ra, "classification": classify_mirror9(ra)},
            "c10_adaptive": {**rb, "classification": classify_mirror9(rb)}}


def c9_reference(tag: str) -> dict:
    with open(os.path.join(C9_DIR, "c9d_n4096_scaling_and_fresh_11mirror_20261226.json"), encoding="utf-8") as f:
        d2 = json.load(f)["results"]["block_d2_n4096_128x_scaling"]
    return d2.get(f"{tag}_N4096", {})


def run_from8192(tag: str):
    """Sequential growth is prefix-consistent (grow(N1) == prefix_N1(grow(N2)), audited in C-10D), so the
    Paper-10 N = 4096 CSRG causal set is the 4096-prefix of the C-10D N = 8192 trajectory (same seed 978001)."""
    cfg, seed = CFGS[tag]
    with open(os.path.join(MATS, f"{tag}_N8192_N8192.zlib"), "rb") as f:
        m81 = zlib.decompress(f.read())
    m40 = prefix_mat(m81, 8192, 4096)
    save_mat(tag, 4096, m40)
    evaluate_model(tag, m40, seed, ["prefix_of_c10d_n8192"], 0.0)


def run_step(tag: str, stop_n: int):
    cfg, seed = CFGS[tag]
    os.makedirs(PARTS, exist_ok=True)
    ck = os.path.join(PARTS, f"ck4096_{tag}.bin")
    ck_in = ck if os.path.isfile(ck) else ""
    ck_out = ck if stop_n < 4096 else ""
    t0 = time.time()
    print(f"  [C-10A N=4096] {tag} -> stop_n={stop_n} (resume={bool(ck_in)})", flush=True)
    mat, tr, _, _ = grow_c10_mat(4096, {**cfg, "gate_mode": 0}, seed, None, stop_n, ck_in, ck_out)
    dt = round(time.time() - t0, 1)
    if stop_n < 4096:
        print(f"  [CKPT] {tag} n={stop_n} ({dt}s)", flush=True)
        return
    if os.path.isfile(ck):
        os.remove(ck)
    save_mat(tag, 4096, mat)
    evaluate_model(tag, mat, seed, [round(tr[i], 4) for i in (63, 511, 1023, 2047, 4095)], dt)


def evaluate_model(tag: str, m40: bytes, seed: int, tr_ck: list, grow_s: float):
    t0 = time.time()
    ref = c9_reference(tag)
    xr = {str(n): round(xray_c9(n, prefix_mat(m40, 4096, n) if n < 4096 else m40, seed + {512: 5, 1024: 6, 2048: 7, 4096: 8}[n])["d_MM"], 4)
          for n in (512, 1024, 2048, 4096)}
    replay = {
        "d_MM_match": all(abs(xr[n] - ref["checkpoints"][n]["d_MM"]) == 0.0 for n in xr) if ref else None,
        "c9_recorded_d_MM": {n: ref["checkpoints"][n]["d_MM"] for n in xr} if ref else None,
    }
    m9 = {}
    for n, sd in ((512, 5000), (1024, 7000), (2048, 9000), (4096, 11000)):
        mm = prefix_mat(m40, 4096, n) if n < 4096 else m40
        m9[str(n)] = both_m9(n, mm, seed + sd)
    if ref:
        rec = ref["mirror9_4096"]["rg_matched"]
        replay["mirror9_4096_c9_match"] = all(
            abs(round(m9["4096"]["c9_fixed_floor"][k], 5) - rec[k]) <= 1e-5 for k in ("mean_R_bulk", "huygens_ratio", "wf_decay_exp"))
        replay["c9_recorded_mirror9_4096"] = {k: rec[k] for k in ("mean_R_bulk", "huygens_ratio", "wf_decay_exp")}
    m12 = {str(n): eval_mirror12_single(n, prefix_mat(m40, 4096, n) if n < 4096 else m40, 0.5, seed + 3)
           for n in (1024, 2048, 4096)}
    out = {"name": f"{tag}_N4096", "seed": seed, "grow_s": grow_s, "eval_s": round(time.time() - t0, 1),
           "d_MM": xr, "trace_ck": tr_ck, "replay_vs_paper10": replay, "mirror9": m9,
           "mirror12_m05": {n: {k: (round(v, 5) if isinstance(v, float) else v) for k, v in d.items()} for n, d in m12.items()}}
    with open(os.path.join(PARTS, f"a1_{tag}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    a, b = m9["4096"]["c9_fixed_floor"], m9["4096"]["c10_adaptive"]
    print(f"  DONE {tag}: replay d={replay['d_MM_match']} m9={replay.get('mirror9_4096_c9_match')} | "
          f"C9 eps={a['eps_used']:.4f} R={a['mean_R_bulk']:+.3f} huy={a['huygens_ratio']:.3f} G9={a['classification']['gate9_pass']} | "
          f"C10 eps={b['eps_used']:.4f} R={b['mean_R_bulk']:+.3f} huy={b['huygens_ratio']:.3f} wf={b['wf_decay_exp']:.3f} "
          f"G9={b['classification']['gate9_pass']} | k2_4096={m12['4096']['kappa2']:.3f}", flush=True)


def run_a2():
    rows = {}
    t0 = time.time()
    for N in (512, 1024, 2048, 4096):
        rows[str(N)] = []
        for s in range(3):
            sd = 1_100_000 + N * 10 + s
            mat = gen_mink(4, N, random.Random(sd))
            r = both_m9(N, mat, sd + 1)
            r["seed"] = sd
            r["mirror12_m05"] = {k: round(v, 5) for k, v in eval_mirror12_single(N, mat, 0.5, sd).items() if isinstance(v, float)}
            rows[str(N)].append(r)
            print(f"  A2 N={N} s{s}: C9 huy={r['c9_fixed_floor']['huygens_ratio']:.3f} G9={r['c9_fixed_floor']['classification']['gate9_pass']} | "
                  f"C10 eps={r['c10_adaptive']['eps_used']:.4f} huy={r['c10_adaptive']['huygens_ratio']:.3f} "
                  f"R={r['c10_adaptive']['mean_R_bulk']:+.3f} G9={r['c10_adaptive']['classification']['gate9_pass']} "
                  f"k2={r['mirror12_m05']['kappa2']:.3f} ({time.time()-t0:.0f}s)", flush=True)
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, "a2_flat_eps_scan.json"), "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=2, sort_keys=True)


def run_a2_8192():
    t0 = time.time()
    sd = 1_100_000 + 81920
    mat = gen_mink(4, 8192, random.Random(sd))
    save_mat("REF_MINK4D_A2", 8192, mat)
    tg = time.time() - t0
    r = both_m9(8192, mat, sd + 1)
    r["seed"] = sd
    r["mirror12_m05"] = {k: round(v, 5) for k, v in eval_mirror12_single(8192, mat, 0.5, sd).items() if isinstance(v, float)}
    r["gen_s"] = round(tg, 1); r["total_s"] = round(time.time() - t0, 1)
    with open(os.path.join(PARTS, "a2_flat_8192.json"), "w", encoding="utf-8") as f:
        json.dump(r, f, indent=2, sort_keys=True)
    print(f"  A2 N=8192: C9 huy={r['c9_fixed_floor']['huygens_ratio']:.3f} | C10 eps={r['c10_adaptive']['eps_used']:.4f} "
          f"huy={r['c10_adaptive']['huygens_ratio']:.3f} R={r['c10_adaptive']['mean_R_bulk']:+.3f} "
          f"G9={r['c10_adaptive']['classification']['gate9_pass']} k2={r['mirror12_m05']['kappa2']:.3f} ({r['total_s']}s)", flush=True)


def merge():
    a1 = {}
    for tag in CFGS:
        with open(os.path.join(PARTS, f"a1_{tag}.json"), encoding="utf-8") as f:
            a1[tag] = json.load(f)
    with open(os.path.join(PARTS, "a2_flat_eps_scan.json"), encoding="utf-8") as f:
        a2 = json.load(f)
    with open(os.path.join(PARTS, "a2_flat_8192.json"), encoding="utf-8") as f:
        a2_8 = json.load(f)
    payload = {
        "module": "C-10A adaptive-eps Mirror #9 rescue at N=4096 (Cosmogenesis Paper 11)",
        "date": "2026-12-27",
        "eps_rule_c9": "eps = clamp(0.55/kbar, 0.04, 0.35)",
        "eps_rule_c10": "eps = clamp(0.55/kbar, 0.004, 0.35)",
        "block_a1_n4096_replay_and_rescue": a1,
        "block_a2_flat_eps_scan": a2,
        "block_a2_flat_n8192": a2_8,
        "all_replays_bit_exact": all(v["replay_vs_paper10"]["d_MM_match"] and v["replay_vs_paper10"]["mirror9_4096_c9_match"] for v in a1.values()),
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C10_DIR, "c10a_adaptive_eps_n4096_rescue_20261227.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"C-10A MERGED -> {out_p} sha256={wrapped['canonical_payload_sha256']} replay_exact={payload['all_replays_bit_exact']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", default="")
    ap.add_argument("--from8192", default="")
    ap.add_argument("--a2", action="store_true")
    ap.add_argument("--a2-8192", action="store_true")
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.step:
        t, s = a.step.split(":")
        run_step(t, int(s))
    if a.from8192:
        run_from8192(a.from8192)
    if a.a2:
        run_a2()
    if a.a2_8192:
        run_a2_8192()
    if a.merge:
        merge()


if __name__ == "__main__":
    main()
