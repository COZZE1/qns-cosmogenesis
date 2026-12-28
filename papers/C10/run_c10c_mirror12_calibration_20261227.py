#!/usr/bin/env python3
"""Cosmogenesis Paper 11 (C-10 V1) — Track C-10C: Mirror #12 calibration.

Mirror #12 = Johnston link-propagator linear response of a massive test scalar on a causal set
(units rho = 1):  K_m = (I + m^2 aL)^{-1} aL,  a = 1/(2 pi sqrt 6).
Observables: exact retarded support (acausal leakage == 0), two-link Born plateau
kappa2 = 8 pi a^2 <L^2>_{M in [32,128)} (continuum 4D value 1), its log-slope s2 over M in [8,128),
three-link plateau kappa3 = 64 pi a^3 <L^3>/tau^2 (continuum 1), and the Born-band ratio of K_m
against the continuum bulk term -(m/4 pi tau) J1(m tau).
Block C1: flat MINK_2D..5D references, N = 512, 8 disjoint seeds (1_200_000+) -> frozen M12_REFS.
Block C2: 15 analytic spacetimes (flat, KR, dS, AdS, FLRW, pp-wave, weak Schwarzschild), 8 reps.
Block C3: mass scan m in {0.1, 0.25, 0.5, 1.0} on MINK_4D (Born ratio vs continuum).
Block C4: flat 4D density scan N = 512..4096 (convergence of kappa2, s2, kappa3).
Usage: --c1 | --c2 | --c3 | --c4 | --merge
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import random
import sys
import time

C10_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C10_DIR)
import c10_common_20261227 as cc  # noqa: E402
from c10_common_20261227 import (  # noqa: E402
    gen_mink, gen_kr3, gen_ds4_c9, gen_ads4_c9, gen_flrw_c9, gen_ppw4_pol_c9, gen_weak_schw_c9,
    eval_mirror12_single, eval_mirror12_ensemble, m12_vector,
)

PARTS = os.path.join(C10_DIR, "_c10c_parts")
REFS_FILE = os.path.join(C10_DIR, "c10_mirror12_frozen_refs_20261227.json")

SPACETIMES = [
    ("MINK_2D", "mink", 2.0, 0.0, 0.0), ("MINK_3D", "mink", 3.0, 0.0, 0.0),
    ("MINK_4D", "mink", 4.0, 0.0, 0.0), ("MINK_5D", "mink", 5.0, 0.0, 0.0),
    ("KR_3LYR", "kr3", 0.0, 0.0, 0.0),
    ("DS4_L060", "ds4", 0.60, 0.0, 0.0), ("DS4_L092", "ds4", 0.92, 0.0, 0.0),
    ("ADS4_H070", "ads4", 0.70, 0.0, 0.0), ("ADS4_H085", "ads4", 0.85, 0.0, 0.0),
    ("FLRW_RAD_L80", "flrw", 1.0, 0.80, 0.0), ("FLRW_MAT_L85", "flrw", 2.0, 0.85, 0.0),
    ("PPW4_plus", "ppw", 2.0, 2.0, 0.0), ("PPW4_cross", "ppw", 2.0, 2.0, math.pi / 4.0),
    ("SCHW_M015", "schw", 0.15, 2.2, 0.0), ("SCHW_M030", "schw", 0.30, 2.2, 0.0),
]


def gen_one(kind: str, p1: float, p2: float, p3: float, N: int, seed: int) -> bytes:
    if kind == "mink": return gen_mink(int(p1), N, random.Random(seed))
    if kind == "kr3": return gen_kr3(N, random.Random(seed))
    if kind == "ds4": return gen_ds4_c9(N, p1, seed)
    if kind == "ads4": return gen_ads4_c9(N, p1, seed)
    if kind == "flrw": return gen_flrw_c9(N, p1, p2, seed)
    if kind == "ppw": return gen_ppw4_pol_c9(N, p1, p2, p3, seed)
    if kind == "schw": return gen_weak_schw_c9(N, p1, p2, seed)
    raise ValueError(kind)


def dump(name: str, obj) -> None:
    os.makedirs(PARTS, exist_ok=True)
    with open(os.path.join(PARTS, name), "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, sort_keys=True)


def run_c1():
    refs, rows = {}, {}
    for nm, kind, p1, p2, p3 in SPACETIMES[:4]:
        mats = [gen_one(kind, p1, p2, p3, 512, 1_200_000 + int(p1) * 1000 + r) for r in range(8)]
        ens = eval_mirror12_ensemble(512, mats, 1_200_000 + int(p1) * 100)
        st = ens["stats"]
        vecs = [m12_vector(eval_mirror12_single(512, m, cc.M12_MASS, 0)) for m in mats]
        refs[nm] = [round(sum(v[k] for v in vecs) / len(vecs), 4) for k in range(3)]
        rows[nm] = ens
        print(f"  C1 {nm}: ref={refs[nm]} k2={st['kappa2']:.4f}+-{st['kappa2_rep_sd']:.4f} s2={st['s2']:+.3f} "
              f"k3={st['kappa3']:.4f} born={st['born_ratio']:.3f} nb_min={st['n_band_pairs']:.0f}", flush=True)
    scales = [max(0.05, (max(refs[r][k] for r in refs) - min(refs[r][k] for r in refs)) / 2.0) for k in range(3)]
    frozen = {"M12_REFS": refs, "M12_SCALES": [round(s, 4) for s in scales], "vector": ["kappa2", "s2", "log10(kappa3)"],
              "N": 512, "reps": 8, "seeds": "1_200_000 + 1000*d + r", "m_mass": cc.M12_MASS,
              "gate12": "leak == 0 and min_rep n_band_pairs >= 100 and 0.5 <= kappa2 <= 1.5 and nearest == MINK_4D"}
    with open(REFS_FILE, "w", encoding="utf-8") as f:
        json.dump(frozen, f, indent=2, sort_keys=True)
    dump("c1_flat_refs.json", {"frozen": frozen, "ensembles": rows})
    print("  FROZEN", frozen, flush=True)


def run_c2():
    out = {}
    t0 = time.time()
    for i, (nm, kind, p1, p2, p3) in enumerate(SPACETIMES):
        mats = [gen_one(kind, p1, p2, p3, 512, 1_300_000 + i * 1000 + r) for r in range(8)]
        ens = eval_mirror12_ensemble(512, mats, 1_300_000 + i * 100)
        out[nm] = ens
        st, cl = ens["stats"], ens["classification"]
        print(f"  C2 {nm:13s} k2={st['kappa2']:.3f} s2={st['s2']:+.3f} k3={st['kappa3']:.3f} born={st['born_ratio']:.2f} "
              f"near={cl['nearest_manifold']} G12={cl['gate12_pass']} ({time.time()-t0:.0f}s)", flush=True)
    dump("c2_gr_calibration.json", out)


def run_c3():
    out = {}
    mats = [gen_one("mink", 4.0, 0, 0, 1024, 1_400_000 + r) for r in range(4)]
    for m in (0.1, 0.25, 0.5, 1.0):
        ens = eval_mirror12_ensemble(1024, mats, 1_400_100, m_mass=m)
        out[f"m_{m}"] = ens
        st = ens["stats"]
        print(f"  C3 m={m}: born_band={st['born_ratio']:.3f} prof={st['born_ratio_profile'][:7]} link={st['link_ratio']:.4f}", flush=True)
    dump("c3_mass_scan.json", out)


def run_c4():
    out = {}
    for N in (512, 1024, 2048, 4096):
        rows = []
        for s in range(2):
            mat = gen_mink(4, N, random.Random(1_500_000 + N + s))
            r = eval_mirror12_single(N, mat, cc.M12_MASS, s)
            rows.append({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})
        avg = {k: round(sum(x[k] for x in rows) / 2, 5) for k in ("kappa2", "s2", "kappa3", "born_ratio", "kbar")}
        out[str(N)] = {"reps": rows, "avg": avg}
        print(f"  C4 N={N}: {avg}", flush=True)
    dump("c4_flat_density_scan.json", out)


_B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
_BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
_CS = {**_BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0, "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74}
_LF = {**_BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}
_G35 = {"gate_mode": 1, "gate_d0": 3.5, "gate_w": 0.3}
# (name, cfg, is_thaw (Cov(4,4) UV seeds), eval_ir, seed_base). Legacy rows replay the Paper-10 C-9C seeds exactly.
G12_MODELS = [
    ("REF_MINK4D", None, False, False, 935000),
    ("P7_DU_DYAD_H033", {**_B, "mode": 15, "p0": 0.33, "vol_pow": 2.0}, False, False, 940000),
    ("P8_DU_SCALESEP_H028", {**_BH28, "mode": 28, "p0": 0.28}, False, False, 945000),
    ("C8_DU_LFRAC_H028_M24", _LF, False, False, 955000),
    ("C9_DU_RELLF_CSRG", _CS, False, False, 970000),
    ("C9_DU_DYAD_THAW", {**_B, "mode": 15, "p0": 0.33, "vol_pow": 2.0}, True, True, 980000),
    ("C10_GATED_CSRG_G35", {**_CS, **_G35}, False, True, 1_030_000),
    ("C10_GATED_LF37_G35", {**_LF, **_G35}, False, False, 1_032_000),
    ("C10_GATED_CSRG_G35_THAW", {**_CS, **_G35}, True, True, 1_034_000),
]


def _g12_worker(args):
    from c10_common_20261227 import run_c10_n512_12gate_model, draw_cov44_uv_seeds, certify_poset_dim_le_2
    nm, cfg, is_thaw, ev_ir, sb = args
    uv = None
    meta = None
    if is_thaw:
        uv, uv_sum = draw_cov44_uv_seeds(8, 32, sb + 555)
        n_cert = sum(1 for m in uv if certify_poset_dim_le_2(32, m))
        assert n_cert == 8
        meta = {"n_uv_seeds_dim_le_2": n_cert, "reps": 8, "uv_summary": uv_sum}
    res, _ = run_c10_n512_12gate_model(nm, cfg, reps=8, seed_base=sb, uv_seeds=uv, eval_ir_slice=ev_ir)
    res["cfg"] = cfg
    res["seed_base"] = sb
    if meta is not None:
        res["cov44_uv_certification"] = meta
    return nm, res


def run_c5(sl: str):
    from concurrent.futures import ProcessPoolExecutor
    lo, hi = (int(x) for x in sl.split(":"))
    jobs = [G12_MODELS[i] for i in range(lo, min(hi, len(G12_MODELS)))]
    os.makedirs(PARTS, exist_ok=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, res in pool.map(_g12_worker, jobs):
            dump(f"c5_g12_{nm}.json", res)


def merge():
    parts = {}
    for nm in ("c1_flat_refs.json", "c2_gr_calibration.json", "c3_mass_scan.json", "c4_flat_density_scan.json"):
        with open(os.path.join(PARTS, nm), encoding="utf-8") as f:
            parts[nm.replace(".json", "")] = json.load(f)
    g12 = {}
    for nm, *_ in G12_MODELS:
        with open(os.path.join(PARTS, f"c5_g12_{nm}.json"), encoding="utf-8") as f:
            g12[nm] = json.load(f)
    # Cross-library replay audit: Paper-10 Gates 1-11 for the legacy rows must be reproduced exactly.
    c9p = os.path.join(cc.C9_DIR, "c9c_11of11_undeca_grand_slam_and_uvthaw_20261226.json")
    with open(c9p, encoding="utf-8") as f:
        c9 = json.load(f)["results"]["block_c1_11gate_models"]
    replay = {}
    for nm, r in g12.items():
        if nm in c9:
            old = c9[nm]
            keys = ("d_64", "d_96", "d_256", "d_512", "h_512", "hb_96", "R2_96", "SEE_96")
            same_scalars = all(old.get(k) == r.get(k) for k in keys)
            same_gates = all(old["gates"].get(k) == r["gates"].get(k) for k in old["gates"])
            same_m9 = old["mirror9"]["rg_matched"]["mean_R_bulk"] == r["mirror9"]["rg_matched"]["mean_R_bulk"]
            replay[nm] = {"scalars_identical": same_scalars, "gates_1_11_identical": same_gates, "mirror9_R_identical": same_m9}
    parts["c5_12gate_n512"] = {"models": g12, "c9_cross_library_replay": replay,
                               "all_replays_identical": all(all(v.values()) for v in replay.values())}
    payload = {"module": "C-10C Mirror #12 calibration (Cosmogenesis Paper 11)", "date": "2026-12-27", **parts}
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    p = os.path.join(C10_DIR, "c10c_mirror12_calibration_20261227.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"C-10C MERGED -> {p} sha256={wrapped['canonical_payload_sha256']}")


def main():
    ap = argparse.ArgumentParser()
    for k in ("c1", "c2", "c3", "c4", "merge"):
        ap.add_argument(f"--{k}", action="store_true")
    ap.add_argument("--c5", type=str, default="")
    a = ap.parse_args()
    if a.c1: run_c1()
    if a.c2: run_c2()
    if a.c3: run_c3()
    if a.c4: run_c4()
    if a.c5: run_c5(a.c5)
    if a.merge: merge()


if __name__ == "__main__":
    main()
