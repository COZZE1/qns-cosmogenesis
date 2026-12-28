#!/usr/bin/env python3
"""C-10 screen: dimension-gated link-fraction / CSRG on 2D Cov(4,4) UV seeds, N = 1024 (reps = 2)."""
from __future__ import annotations

import sys
import os
import time
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c10_common_20261227 import (  # noqa: E402
    grow_c10_mat, draw_cov44_uv_seeds, certify_poset_dim_le_2, xray_c9, prefix_mat,
    eval_mirror9_ensemble_c9, eval_mirror12_single,
)

B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
G = {"gate_mode": 1, "gate_d0": 3.0}


def models():
    dy = {**B, "mode": 42, "p0": 0.33, "vol_pow": 2.0, "k_r": 3.2, "extra_rg": 0.80}
    lf = {**BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81}
    cs = {**BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0, "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74}
    sel = sys.argv[1] if len(sys.argv) > 1 else "a"
    if sel == "a":
        return [("P7_DYAD", {**B, "mode": 15, "p0": 0.33, "vol_pow": 2.0}),
                ("DYAD42", dy), ("DYAD42_G05", {**dy, **G, "gate_w": 0.5}), ("DYAD42_G08", {**dy, **G, "gate_w": 0.8})]
    if sel == "b":
        return [("LF37", lf), ("LF37_G05", {**lf, **G, "gate_w": 0.5}),
                ("LF37_G35", {**lf, "gate_mode": 1, "gate_d0": 3.5, "gate_w": 0.3}),
                ("DYAD42_G35", {**dy, "gate_mode": 1, "gate_d0": 3.5, "gate_w": 0.3})]
    if sel == "c":
        return [("CSRG41", cs), ("CSRG41_G05", {**cs, **G, "gate_w": 0.5}),
                ("CSRG41_G35", {**cs, "gate_mode": 1, "gate_d0": 3.5, "gate_w": 0.3}),
                ("CSRG41_G32", {**cs, "gate_mode": 1, "gate_d0": 3.25, "gate_w": 0.5})]
    return []


def work(args):
    nm, cfg, r, uv = args
    t0 = time.time()
    m, tr, _, gt = grow_c10_mat(1024, cfg, 991000 + r * 131, uv)
    x = {n: xray_c9(n, prefix_mat(m, 1024, n), 5 + n)["d_MM"] for n in (256, 512, 1024)}
    g_at = {n: round(gt[n - 1], 3) for n in (64, 128, 256, 512, 1024)}
    return nm, r, m, x, g_at, round(tr[1023], 3), round(time.time() - t0, 1)


def main():
    uv, _ = draw_cov44_uv_seeds(2, 32, 991555)
    assert all(certify_poset_dim_le_2(32, s) for s in uv)
    jobs = [(nm, cfg, r, uv[r]) for nm, cfg in models() for r in range(2)]
    res = {}
    with ProcessPoolExecutor(max_workers=2) as pool:
        for nm, r, m, x, g_at, tr_end, sec in pool.map(work, jobs):
            res.setdefault(nm, []).append((m, x, g_at, tr_end))
            print(f"  {nm:12s} r{r} d256={x[256]:.2f} d512={x[512]:.2f} d1024={x[1024]:.2f} gate={g_at} tr={tr_end} ({sec}s)", flush=True)
    for nm, rows in res.items():
        mats = [z[0] for z in rows]
        m9 = eval_mirror9_ensemble_c9(1024, mats, 7000)
        m12 = [eval_mirror12_single(1024, mm, 0.5, 3) for mm in mats]
        rg = m9["rg_matched"]
        print(f"== {nm:12s} d1024={sum(z[1][1024] for z in rows)/2:.2f} R1024={rg['mean_R_bulk']:+.3f} huy={rg['huygens_ratio']:.2f} "
              f"wf={rg['wf_decay_exp']:.2f} near={m9['classification']['nearest_manifold']} G9={m9['classification']['gate9_pass']} "
              f"k2={sum(q['kappa2'] for q in m12)/2:.3f} s2={sum(q['s2'] for q in m12)/2:+.3f}", flush=True)


if __name__ == "__main__":
    main()
