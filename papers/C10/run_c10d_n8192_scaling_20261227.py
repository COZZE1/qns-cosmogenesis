#!/usr/bin/env python3
"""Cosmogenesis Paper 11 (C-10 V1) — Track C-10D: N = 8192 scaling (256x the N = 32 seed).

Block D1: N = 8192 growth of the Paper-10 CSRG champion C9_DU_RELLF_CSRG with the SAME seed as its
          Paper-10 N = 4096 run (978001), chunked with bit-exact checkpoints. Because the growth is
          sequential, the first 4096 elements must reproduce the Paper-10 N = 4096 causal set: its
          recorded d_MM checkpoints are re-checked as a prefix-replay audit.
Block D2: multi-rep N = 4096 (fresh seeds) for ungated CSRG and the C-10 dimension-gated CSRG (G35).
Block D3: flat 4D sprinkling at N = 8192 (the C-10A A2 reference set) through the same suite.
Per set: d_MM and layer width h at nested prefixes 32..N, alpha_h, Brightwell-Gregory d_BG on the
N <= 4096 prefix, Mirror #9 with the frozen C-9 floor AND the C-10 adaptive eps at 512..N, Mirror #12
at 1024..N, Mirrors #10/#11 on the late-epoch IR slice [N-256, N).
Usage: --step TAG:STOP_N | --ref8192 | --merge
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import math
import os
import sys
import time
import zlib

C10_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C10_DIR)
from c10_common_20261227 import (  # noqa: E402
    LIB10, C9_DIR, prefix_mat, slice_mat, xray_c9, grow_c10_mat,
    eval_mirror10_ensemble_c9, eval_mirror11_ensemble_c9, eval_mirror12_single,
)
from run_c10a_adaptive_eps_n4096_rescue_20261227 import both_m9, MATS, save_mat  # noqa: E402

PARTS = os.path.join(C10_DIR, "_c10d_parts")
BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
CS = {**BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0, "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74}
G35 = {"gate_mode": 1, "gate_d0": 3.5, "gate_w": 0.3}
CFGS = {
    "C9_DU_RELLF_CSRG_N8192": (CS, 978001, 8192),
    "C9_DU_RELLF_CSRG_N4096_R1": (CS, 1_041_001, 4096),
    "C9_DU_RELLF_CSRG_N4096_R2": (CS, 1_042_001, 4096),
    "C10_GATED_CSRG_G35_N4096_R1": ({**CS, **G35}, 1_043_001, 4096),
    "C10_GATED_CSRG_G35_N4096_R2": ({**CS, **G35}, 1_044_001, 4096),
}


def c9_n4096_record() -> dict:
    with open(os.path.join(C9_DIR, "c9d_n4096_scaling_and_fresh_11mirror_20261226.json"), encoding="utf-8") as f:
        return json.load(f)["results"]["block_d2_n4096_128x_scaling"]["C9_DU_RELLF_CSRG_N4096"]


def evaluate(name: str, mat: bytes, N: int, seed: int, extra: dict) -> dict:
    t0 = time.time()
    pre = lambda n: mat if n == N else prefix_mat(mat, N, n)  # noqa: E731
    ns = [n for n in (32, 64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    xr = {}
    for i, n in enumerate(ns):
        x = xray_c9(n, pre(n), seed + 1 + i)
        xr[str(n)] = {k: round(x[k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
    alpha = round(math.log(max(1.0, xr[str(N)]["h"]) / max(1.0, xr["32"]["h"])) / math.log(N / 32.0), 4)
    nb = min(N, 4096)
    a_bg = (ctypes.c_uint8 * (nb * nb)).from_buffer_copy(pre(nb))
    g = (ctypes.c_double * 12)()
    LIB10.eval_geodesic_vol_tau_c5(nb, a_bg, g)
    m9 = {str(n): both_m9(n, pre(n), seed + 5000 + 2000 * k) for k, n in enumerate([n for n in ns if n >= 512])}
    m12 = {}
    for n in [n for n in ns if n >= 1024]:
        d = eval_mirror12_single(n, pre(n), 0.5, seed + 3)
        m12[str(n)] = {k: (round(v, 5) if isinstance(v, float) else v) for k, v in d.items()}
    ir = slice_mat(mat, N, N - 256, N)
    m10, p10 = eval_mirror10_ensemble_c9(256, [ir], seed + 13000)
    m11, p11 = eval_mirror11_ensemble_c9(256, [ir], seed + 15000)
    out = {"name": name, "N": N, "seed": seed, **extra, "eval_s": round(time.time() - t0, 1),
           "checkpoints": xr, f"alpha_h_32_{N}": alpha,
           f"d_BG_{nb}": round(float(g[2]), 4), f"R2_BG_{nb}": round(float(g[3]), 4),
           "mirror9": m9, "mirror12_m05": m12,
           f"mirror10_ir{N-256}_{N}": m10, f"mirror11_ir{N-256}_{N}": m11, "max_sj4_purity": max(p10, p11)}
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, f"d_{name}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    a, b = m9[str(N)]["c9_fixed_floor"], m9[str(N)]["c10_adaptive"]
    print(f"  DONE {name}: d={xr['512']['d_MM']:.2f}->{xr[str(nb)]['d_MM']:.2f}->{xr[str(N)]['d_MM']:.2f} alpha={alpha:.3f} "
          f"dBG={out[f'd_BG_{nb}']:.2f} | C9 R={a['mean_R_bulk']:+.3f} huy={a['huygens_ratio']:.3f} G9={a['classification']['gate9_pass']} | "
          f"C10 eps={b['eps_used']:.4f} R={b['mean_R_bulk']:+.3f} huy={b['huygens_ratio']:.3f} G9={b['classification']['gate9_pass']} | "
          f"k2={m12[str(N)]['kappa2']:.3f} | G10ir={m10['classification']['gate10_pass']} G11ir={m11['classification']['gate11_pass']} "
          f"({out['eval_s']}s)", flush=True)
    return out


def run_step(tag: str, stop_n: int) -> None:
    cfg, seed, N = CFGS[tag]
    os.makedirs(PARTS, exist_ok=True)
    ck = os.path.join(PARTS, f"ck_{tag}.bin")
    ck_in = ck if os.path.isfile(ck) else ""
    ck_out = ck if stop_n < N else ""
    t0 = time.time()
    mat, tr, _, gt = grow_c10_mat(N, cfg, seed, None, stop_n, ck_in, ck_out)
    dt = round(time.time() - t0, 1)
    with open(os.path.join(PARTS, f"seg_{tag}.log"), "a", encoding="utf-8") as f:
        f.write(f"{stop_n} {dt} resume={bool(ck_in)}\n")
    if stop_n < N:
        print(f"  [CKPT] {tag} n={stop_n} ({dt}s)", flush=True)
        return
    if os.path.isfile(ck):
        os.remove(ck)
    save_mat(tag, N, mat)
    with open(os.path.join(PARTS, f"seg_{tag}.log"), encoding="utf-8") as f:
        segs = [ln.split() for ln in f.read().strip().splitlines()]
    extra = {"cfg": cfg, "grow_segments": [[int(s[0]), float(s[1])] for s in segs],
             "trace_last_segment_end": round(tr[N - 1], 4), "gate_at_N": round(gt[N - 1], 4)}
    if tag == "C9_DU_RELLF_CSRG_N8192":
        rec = c9_n4096_record()["checkpoints"]
        got = {}
        for i, n in enumerate((32, 64, 128, 256, 512, 1024, 2048, 4096)):
            got[str(n)] = round(xray_c9(n, prefix_mat(mat, N, n), seed + 1 + i)["d_MM"], 4)
        extra["prefix_replay_vs_paper10_n4096"] = {
            "c10_prefix_d_MM": got, "c9_recorded_d_MM": {n: rec[n]["d_MM"] for n in got},
            "identical": all(got[n] == rec[n]["d_MM"] for n in got),
        }
        print(f"  PREFIX REPLAY identical={extra['prefix_replay_vs_paper10_n4096']['identical']}", flush=True)
    evaluate(tag, mat, N, seed, extra)


def run_ref8192() -> None:
    with open(os.path.join(MATS, "REF_MINK4D_A2_N8192.zlib"), "rb") as f:
        mat = zlib.decompress(f.read())
    evaluate("REF_MINK4D_N8192", mat, 8192, 1_100_000 + 81920, {"source": "C-10A A2 flat sprinkling, seed 1_181_920"})


def merge() -> None:
    res = {}
    for tag in list(CFGS) + ["REF_MINK4D_N8192"]:
        with open(os.path.join(PARTS, f"d_{tag}.json"), encoding="utf-8") as f:
            res[tag] = json.load(f)
    payload = {
        "module": "C-10D N=8192 scaling (Cosmogenesis Paper 11)", "date": "2026-12-27",
        "models": res,
        "prefix_replay_identical": res["C9_DU_RELLF_CSRG_N8192"]["prefix_replay_vs_paper10_n4096"]["identical"],
        "standard_b": {"three_plus_one_derived": False, "einstein_equations_derived": False,
                       "nonlinear_spin2_graviton_derived": False, "continuum_4d_qft_derived": False,
                       "hawking_unruh_derived": False},
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    p = os.path.join(C10_DIR, "c10d_n8192_scaling_20261227.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"C-10D MERGED -> {p} sha256={wrapped['canonical_payload_sha256']}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--step", default="")
    ap.add_argument("--ref8192", action="store_true")
    ap.add_argument("--merge", action="store_true")
    a = ap.parse_args()
    if a.step:
        t, s = a.step.split(":")
        run_step(t, int(s))
    if a.ref8192:
        run_ref8192()
    if a.merge:
        merge()


if __name__ == "__main__":
    main()
