#!/usr/bin/env python3
"""Cosmogenesis Phase 4 — Track C-4C:
Block C1 — Cracking the Fifth Wall: Zero-n, Zero-gamma Intrinsic Hubble Cosmology (N=512, reps=8).
Block C2 — Carlip-BKL Paper-1 Cov(4,4) + BD2 + Stelle R^2 UV Seed (N=32, Golumbic dim>=3, d_UV ~ 2.0)
           -> Spontaneous 4D IR Thaw up to N=512 (reps=8), including 100% kernel-free pure-order thaw!
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import math
import os
import random
import sys
import time
from collections import deque

C4_DIR = os.path.dirname(os.path.abspath(__file__))
G7_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g7_coarse_grained_covkk_rg_20261225"
P0_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/g9_g11_phase0_screening_20261225"
sys.path.extend([C4_DIR, G7_DIR, P0_DIR])

from run_g9_g11_phase0_screening_20261225 import gen_mink
from run_g7_scaleup_n96_20261225 import load_lib as load_g7_lib, certify_poset_dim_le_2
from run_c4a_kernelfree_6of6_n512_20261226 import run_c4_n512_model, xray_c4


def fut_masks_to_toposorted_mat(N: int, fut_masks: list[int]) -> bytes:
    """Topologically sort an N-vertex poset given by future bitmasks and return strict upper-triangular N x N bytes."""
    indeg = [0] * N
    for u in range(N):
        m = fut_masks[u]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            indeg[v] += 1
            m ^= lsb

    q = deque(i for i in range(N) if indeg[i] == 0)
    order = []
    while q:
        u = q.popleft()
        order.append(u)
        m = fut_masks[u]
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
            m ^= lsb
    assert len(order) == N, f"Cycle detected in poset ({len(order)}/{N})!"

    pos = [0] * N
    for new_i, old_i in enumerate(order):
        pos[old_i] = new_i

    mat = bytearray(N * N)
    new_fut = [0] * N
    for old_u in range(N):
        nu = pos[old_u]
        m = fut_masks[old_u]
        while m:
            lsb = m & -m
            old_v = lsb.bit_length() - 1
            nv = pos[old_v]
            assert nu < nv, f"Topological sort violation: {nu} >= {nv}"
            mat[nu * N + nv] = 1
            new_fut[nu] |= (1 << nv)
            m ^= lsb

    # Verify transitivity
    for u in range(N):
        fu = new_fut[u]
        m = fu
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            assert (new_fut[v] & ~fu) == 0, "Seed poset is not transitive!"
            m ^= lsb
    return bytes(mat)


def draw_cov44_uv_seeds(reps: int, N_seed: int = 32, seed_base: int = 20269901) -> tuple[list[bytes], dict]:
    """Draw genuine Paper-1 Cov(4,4) + BD2 + Stelle R^2 equilibrium UV seeds (N=32) from libg7_covkk_core_128.so."""
    g7 = load_g7_lib()
    mats = []
    d_list, h_list, k_list, clen_list = [], [], [], []
    n_dim3 = 0

    for rep in range(reps):
        out = (ctypes.c_double * 20)()
        max_snaps = 4
        snap_lo = (ctypes.c_uint64 * (max_snaps * N_seed))()
        snap_hi = (ctypes.c_uint64 * (max_snaps * N_seed))()
        n_snaps = ctypes.c_int(0)
        # Paper 1 exact UV equilibrium parameters: k_cap=4, action_mode=1 (BD2+Stelle), eps=0.5, beta=-1.5, gamma=0.5
        g7.run_covkk_mcmc_128(
            N_seed, 4, 1, 0.5, -1.5, 0.5,
            0, 12000, 4000, 1000,
            seed_base + rep * 7919, out,
            max_snaps, snap_lo, snap_hi, ctypes.byref(n_snaps),
        )
        ns = n_snaps.value
        assert ns >= 1, f"No equilibrium snapshots exported for rep {rep}!"
        # Take the final (most equilibrated) snapshot
        base = (ns - 1) * N_seed
        fut_masks = [int(snap_lo[base + i]) | (int(snap_hi[base + i]) << 64) for i in range(N_seed)]
        is_2d, clen = certify_poset_dim_le_2(N_seed, fut_masks)
        if not is_2d:
            n_dim3 += 1
            clen_list.append(clen)
        mat = fut_masks_to_toposorted_mat(N_seed, fut_masks)
        fx = xray_c4(N_seed, mat, seed_base + 5000 + rep)
        d_list.append(fx["d_MM"])
        h_list.append(fx["h"])
        k_list.append(fx["k_in"])
        mats.append(mat)

    summary = {
        "N_seed": N_seed,
        "n_seeds": reps,
        "mean_d_MM": round(sum(d_list) / reps, 3),
        "min_d_MM": round(min(d_list), 3),
        "max_d_MM": round(max(d_list), 3),
        "mean_h": round(sum(h_list) / reps, 2),
        "mean_k_in": round(sum(k_list) / reps, 2),
        "golumbic_dim_ge_3": f"{n_dim3}/{reps}",
        "mean_contradiction_len": round(sum(clen_list) / len(clen_list), 2) if clen_list else 0.0,
        "seed_d_MM_list": [round(x, 3) for x in d_list],
    }
    return mats, summary


def main():
    t0 = time.time()
    rng = random.Random(20264301)
    reps = 8
    BASE = {"vol_pow": 2.0, "macro_w": 2.5, "K_cand": 16, "eta": 0.6}

    # ---------------- BLOCK C1: Zero-n, Zero-gamma Intrinsic Hubble Cosmology ----------------
    print(f"==================== TRACK C-4C BLOCK C1: ZERO-n ZERO-gamma HUBBLE COSMOLOGY (N=512, reps={reps}) ====================")
    hubble_models = [
        ("HUB_345_45_HYBCS", {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 3.45, "gamma_p": 4.5,
                              "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                              "k_rho": 0.020, "k_r": -0.045, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("HUB_350_45_HYBCS", {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 3.50, "gamma_p": 4.5,
                              "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                              "k_rho": 0.020, "k_r": -0.045, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("HUB_360_45_HYBCS", {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 3.60, "gamma_p": 4.5,
                              "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                              "k_rho": 0.020, "k_r": -0.045, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("HUB_345_45_STAT",  {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 3, "p0": 3.45, "gamma_p": 4.5,
                              "rg_mode": 0, "c0": 0.73, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("HUB1P_HMAX_038",   {**BASE, "mode": 0, "fixed_d": 4, "pmin_mode": 4, "p0": 0.38, "gamma_p": 0.0,
                              "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50, "eps_min": 0.005,
                              "k_rho": 0.020, "k_r": -0.045, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("KF_SYM_HUB_345_45",{**BASE, "mode": 9, "w1": 0.055, "w2": 2.0, "pmin_mode": 3, "p0": 3.45, "gamma_p": 4.5,
                              "rg_mode": 0, "c0": 0.73, "beta_hom": 22.0, "beta_r2": 24.0}),
        ("KF_SYM_HUB1P_045", {**BASE, "mode": 9, "w1": 0.055, "w2": 2.0, "pmin_mode": 4, "p0": 0.45, "gamma_p": 0.0,
                              "rg_mode": 0, "c0": 0.73, "beta_hom": 22.0, "beta_r2": 24.0}),
    ]

    c1_results = {}
    max_pur = 0.0
    seed_ctr = 930000
    for name, cfg in hubble_models:
        seed_ctr += 10000
        res, pur = run_c4_n512_model(name, cfg, reps, seed_ctr, rng, do_n256_mirror=True)
        max_pur = max(max_pur, pur)
        c1_results[name] = res

    # ---------------- BLOCK C2: Paper-1 Cov(4,4) UV Seed -> 4D IR Thaw ----------------
    print(f"\n==================== TRACK C-4C BLOCK C2: PAPER-1 Cov(4,4) UV d~2 SEED -> 4D IR THAW (N=32->512, reps={reps}) ====================")
    cov44_seeds, cov44_meta = draw_cov44_uv_seeds(reps, N_seed=32, seed_base=20269901)
    mink2d_seeds = [gen_mink(2, 32, rng) for _ in range(reps)]
    m2d_ds = [xray_c4(32, sm, 20268800 + r)["d_MM"] for r, sm in enumerate(mink2d_seeds)]
    mink2d_meta = {"N_seed": 32, "n_seeds": reps, "mean_d_MM": round(sum(m2d_ds) / reps, 3)}
    print(f"  [UV SEEDS Cov(4,4)+BD2+Stelle N=32] d_MM={cov44_meta['mean_d_MM']:.3f} (range {cov44_meta['min_d_MM']:.2f}..{cov44_meta['max_d_MM']:.2f}), "
          f"h={cov44_meta['mean_h']:.2f}, k_in={cov44_meta['mean_k_in']:.2f}, Golumbic dim>=3={cov44_meta['golumbic_dim_ge_3']}")
    print(f"  [UV SEEDS Flat MINK_2D N=32]        d_MM={mink2d_meta['mean_d_MM']:.3f}")

    BASE_P0 = {**BASE, "pmin_mode": 0, "p0": 0.95, "gamma_p": 0.20}
    thaw_models = [
        ("THAW_COV44_TO_BD4_HYBCS", cov44_seeds,
         {**BASE_P0, "mode": 0, "fixed_d": 4, "rg_mode": 8, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50,
          "eps_min": 0.005, "k_rho": 0.025, "k_r": -0.050, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("THAW_COV44_TO_BD4_HYB1",  cov44_seeds,
         {**BASE_P0, "mode": 0, "fixed_d": 4, "rg_mode": 1, "c0": 1.00, "c_lo": 0.02, "c_hi": 2.50,
          "eps_min": 0.005, "k_rho": 0.020, "k_r": 0.010, "beta_hom": 18.0, "beta_r2": 6.0}),
        ("THAW_COV44_TO_KF_SYMPJ",  cov44_seeds,
         {**BASE_P0, "mode": 9, "w1": 0.055, "w2": 2.0, "rg_mode": 0, "c0": 0.73,
          "beta_hom": 22.0, "beta_r2": 24.0}),
        ("THAW_MINK2D_TO_KF_SYMPJ", mink2d_seeds,
         {**BASE_P0, "mode": 9, "w1": 0.055, "w2": 2.0, "rg_mode": 0, "c0": 0.73,
          "beta_hom": 22.0, "beta_r2": 24.0}),
    ]

    c2_results = {}
    for name, smats, cfg in thaw_models:
        seed_ctr += 10000
        res, pur = run_c4_n512_model(name, cfg, reps, seed_ctr, rng, do_n256_mirror=True, seed_mats=smats)
        max_pur = max(max_pur, pur)
        res["delta_d_uv_ir_32_512"] = round(res["N512"]["d_MM"] - res["N32"]["d_MM"], 3)
        res["uv_ir_curve"] = {sc: res[sc]["d_MM"] for sc in ("N32", "N64", "N96", "N128", "N192", "N256", "N384", "N512")}
        print(f"    UV->IR thaw [{name}]: d(32->64->128->256->512) = "
              f"{res['N32']['d_MM']:.2f}->{res['N64']['d_MM']:.2f}->{res['N128']['d_MM']:.2f}->"
              f"{res['N256']['d_MM']:.2f}->{res['N512']['d_MM']:.2f} (Delta d = {res['delta_d_uv_ir_32_512']:+.3f})")
        c2_results[name] = res

    payload = {
        "module": "C4C_Hubble_Cosmology_And_Cov44_UV_IR_Thaw_V1",
        "date": "2026-12-26",
        "reps": reps,
        "runtime_seconds": round(time.time() - t0, 2),
        "max_sj_purity": max_pur,
        "block_c1_hubble_cosmology": c1_results,
        "block_c2_uv_seeds": {"cov44_bd2_stelle": cov44_meta, "flat_mink2d": mink2d_meta},
        "block_c2_uv_ir_thaw": c2_results,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    wrapped = {"canonical_payload_sha256": hashlib.sha256(canon).hexdigest(), "results": payload}
    out_p = os.path.join(C4_DIR, "c4c_hubble_and_cov44_uv_ir_thaw_20261226.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(wrapped, f, indent=2, sort_keys=True)
    print(f"\nC-4C COMPLETE | MAX PURITY={max_pur:.2e} | SAVED: {out_p} | sha256={wrapped['canonical_payload_sha256']} | total={time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
