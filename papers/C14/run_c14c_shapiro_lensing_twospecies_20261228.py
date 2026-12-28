#!/usr/bin/env python3
"""Track C-14C (Cosmogenesis Paper 15 / Phase 14):
Sub-Nyquist Two-Species Interactive Gravitational Lensing, Exact Discrete Shapiro
Longest-Chain Proper-Time Delay, Exact 2x2 Factorial Nonlinear Cross-Species
Backreaction, and Resonance-Free 4-Mass Screening Ladder (m in {0.0, 0.3, 0.5, 0.7}).

All runs use the canonical C-14 geometry (CFG_C14_VCSRG44 = VCSRG44 + MSHYB_G35).
"""
from __future__ import annotations

import json
import math
import os
import random
import sys
import time

C14_DIR = os.path.dirname(os.path.abspath(__file__))
if C14_DIR not in sys.path:
    sys.path.insert(0, C14_DIR)

import c14_common_20261228 as c14  # noqa: E402


def mean_se(xs: list[float]) -> tuple[float, float]:
    n = len(xs)
    if n == 0:
        return 0.0, 0.0
    mu = sum(xs) / n
    if n == 1:
        return mu, 0.0
    var = sum((x - mu) ** 2 for x in xs) / (n - 1)
    return mu, math.sqrt(max(0.0, var) / n)


def z_score(mu: float, se: float) -> float:
    return round(mu / se, 2) if se > 1e-12 else 0.0


def make_twofield_cfg(k1: float, m1: float, k2: float, m2: float) -> dict:
    cfg = dict(c14.CFG_C14_VCSRG44)
    cfg.update(
        matter_mode=3,
        matter_kappa=k1,
        matter_m=m1,
        matter_kappa2=k2,
        matter_m2=m2,
    )
    return cfg


def eval_lensing_run(
    N: int, cfg: dict, seed: int, s32: bytes, x1: int, x2: int, A1: float, A2: float
) -> dict:
    J1 = [A1 if i == x1 else 0.0 for i in range(N)]
    J2 = [A2 if i == x2 else 0.0 for i in range(N)]
    mat, _, _, _, _, p1_on, p2_on = c14.grow_c14_mat(
        N, cfg, seed, s32, matter_src_J=J1, matter_src_J2=J2, return_phi2=True
    )
    p1_off, lk1 = c14.solve_johnston_field(N, mat, cfg["matter_m"], J1)
    p2_off, lk2 = c14.solve_johnston_field(N, mat, cfg["matter_m2"], J2)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(N))
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(N))
    assert lk1 == 0.0 and lk2 == 0.0, f"Acausal leak {lk1}, {lk2}"
    assert d1 < 1e-11 and d2 < 1e-11, f"Online/offline diff {d1}, {d2}"
    cdc_st, _, _, R_bd, _ = c14.eval_carre_du_champ(
        N, mat, p1_on, m_mass=cfg["matter_m"], eps_in=0.0, eps_floor=0.004
    )
    lens = c14.eval_shapiro_lensing(N, mat, p1_on, p2_on, R_bd, x1, x2)
    xr = c14.xray_c9(N, mat, seed + 17)
    return {
        "mat": mat,
        "d_MM": xr["d_MM"],
        "max_d1": d1,
        "max_d2": d2,
        "max_leak": max(lk1, lk2, lens["leak1"], lens["leak2"]),
        "max_id_err": cdc_st["max_id_err"],
        "lens": lens,
        "phi1": p1_on,
        "phi2": p2_on,
        "R_bd": R_bd,
    }


def run_lensing_block(
    label: str, N: int, reps: int, kappas: list[float], seed_base: int,
    A1: float = 1.0, A2: float = 8.0, m1: float = 0.0, m2: float = 0.5,
    do_mirrors: bool = True,
) -> dict:
    """Massless probe (m1=0, k1=0, A1=1) lensed by sub-Nyquist deflector (m2=0.5, k2, A2=8)."""
    t0 = time.time()
    print(f"\n=== {label}: Massless Probe Lensing & Shapiro Delay (N={N}, {reps}x2={2*reps} orient) ===", flush=True)
    seeds_32, pairs = [], []
    for r in range(reps):
        sd = seed_base + r * 97
        s32 = c14.gen_mink(4, 32, random.Random(sd + 777))
        x1, x2 = c14.find_spacelike_source_pair(32, s32)
        seeds_32.append((sd, s32))
        pairs.append((x1, x2))

    # Bit-exact J2=0 null-deflector control
    null_bit_exact = True
    vac_by_idx = []
    for r in range(reps):
        sd, s32 = seeds_32[r]
        x1, x2 = pairs[r]
        for s_p, s_d in ((x1, x2), (x2, x1)):
            rv = eval_lensing_run(N, make_twofield_cfg(0.0, m1, 0.0, m2), sd, s32, s_p, s_d, A1, A2)
            rn = eval_lensing_run(N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32, s_p, s_d, A1, 0.0)
            if rv["mat"] != rn["mat"] or rv["phi1"] != rn["phi1"]:
                null_bit_exact = False
            vac_by_idx.append(rv)
    assert null_bit_exact, "Null deflector J2=0 bit-exact check failed!"
    print(f"  [NULL CTRL] J2=0 bit-exact across {2*reps}/{2*reps} orientations: {null_bit_exact}", flush=True)

    max_d1, max_d2, max_lk, max_id = 0.0, 0.0, 0.0, 0.0
    m14_vac = m15_vac = m16_vac = None
    m14_att = m15_att = m16_att = None
    if do_mirrors:
        vac_mats = [vac_by_idx[2 * r]["mat"] for r in range(reps)]
        m14_vac = c14.eval_mirror14_ensemble(N, vac_mats, eps_in=0.0, eps_floor=0.004, n_cuts=10)
        m15_vac = c14.eval_mirror15_ensemble(N, vac_mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
        m16_vac = c14.eval_mirror16_ensemble(N, vac_mats, n_probes=32, n_bases=16)

    sweep = {}
    for kap2 in kappas:
        cfg = make_twofield_cfg(0.0, m1, kap2, m2)
        rows = []
        att_mats = []
        idx = 0
        for r in range(reps):
            sd, s32 = seeds_32[r]
            x1, x2 = pairs[r]
            for oi, (s_p, s_d) in enumerate(((x1, x2), (x2, x1))):
                res = eval_lensing_run(N, cfg, sd, s32, s_p, s_d, A1, A2)
                if kap2 == 0.0:
                    assert res["mat"] == vac_by_idx[idx]["mat"]
                max_d1 = max(max_d1, res["max_d1"])
                max_d2 = max(max_d2, res["max_d2"])
                max_lk = max(max_lk, res["max_leak"])
                max_id = max(max_id, res["max_id_err"])
                rows.append((res, vac_by_idx[idx]))
                if oi == 0 and kap2 == min(kappas):
                    att_mats.append(res["mat"])
                idx += 1

        if do_mirrors and kap2 == min(kappas):
            m14_att = c14.eval_mirror14_ensemble(N, att_mats, eps_in=0.0, eps_floor=0.004, n_cuts=10)
            m15_att = c14.eval_mirror15_ensemble(N, att_mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
            m16_att = c14.eval_mirror16_ensemble(N, att_mats, n_probes=32, n_bases=16)

        def stat_pair(key: str) -> dict:
            vals = [x["lens"][key] for x, _ in rows]
            diffs = [x["lens"][key] - v["lens"][key] for x, v in rows]
            mu, se = mean_se(vals)
            dmu, dse = mean_se(diffs)
            return {
                "mean": round(mu, 4), "se": round(se, 4),
                "delta_vs_vac": round(dmu, 4), "delta_se": round(dse, 4),
                "z_vs_vac": z_score(dmu, dse),
            }

        # Beyond-halo curvature shift in overlap vs outside
        dR_ov_out = [x["lens"]["R_ov_b2"] - x["lens"]["R_out"] for x, _ in rows if x["lens"]["n_ov_b2"] >= 2]
        r_mu, r_se = mean_se(dR_ov_out)
        dmm_mu, _ = mean_se([x["d_MM"] for x, _ in rows])
        ent = {
            "n_orient": len(rows),
            "d_MM_mean": round(dmm_mu, 4),
            "n_ov_b2": stat_pair("n_ov_b2"),
            "n_ov_halo": stat_pair("n_ov_halo"),
            "n_pure1": stat_pair("n_pure1"),
            "link_lens_frac": stat_pair("link_lens_frac"),
            "cone_lens_frac": stat_pair("cone_lens_frac"),
            "flux1_lens_frac": stat_pair("flux1_lens_frac"),
            "tau1_all_fut1": stat_pair("tau1_all_fut1"),
            "tau1_late_fut1": stat_pair("tau1_late_fut1"),
            "tau1_ov_b2": stat_pair("tau1_ov_b2"),
            "tau1_max_fut1": stat_pair("tau1_max_fut1"),
            "R_ov_minus_out_mean": round(r_mu, 4),
            "R_ov_minus_out_se": round(r_se, 4),
            "R_ov_minus_out_n": len(dR_ov_out),
        }
        sweep[f"{kap2:+.1f}"] = ent
        print(
            f"  k2={kap2:+.1f} | n_ov_b2={ent['n_ov_b2']['mean']:5.1f} (z={ent['n_ov_b2']['z_vs_vac']:+5.2f}) "
            f"| f_link={ent['link_lens_frac']['mean']:.3f} (z={ent['link_lens_frac']['z_vs_vac']:+5.2f}) "
            f"| f_cone={ent['cone_lens_frac']['mean']:.3f} | f_flux={ent['flux1_lens_frac']['mean']:.3f} "
            f"| d_tau1={ent['tau1_all_fut1']['delta_vs_vac']:+.3f} (z={ent['tau1_all_fut1']['z_vs_vac']:+5.2f}) "
            f"| d_tau_late={ent['tau1_late_fut1']['delta_vs_vac']:+.3f} (z={ent['tau1_late_fut1']['z_vs_vac']:+5.2f})",
            flush=True,
        )

    return {
        "N": N, "reps": reps, "n_orient": 2 * reps,
        "A1": A1, "A2": A2, "m1": m1, "m2": m2,
        "null_J2_zero_bit_exact": null_bit_exact,
        "max_phi1_diff": max_d1, "max_phi2_diff": max_d2,
        "max_acausal_leak": max_lk, "max_carre_id_err": max_id,
        "mirror14_vac": m14_vac, "mirror14_att": m14_att,
        "mirror15_vac": m15_vac, "mirror15_att": m15_att,
        "mirror16_vac": m16_vac, "mirror16_att": m16_att,
        "sweep": sweep,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_block_c3_factorial(N: int = 512, reps: int = 8, A: float = 8.0, m1: float = 0.0, m2: float = 0.5, sb: int = 1480000) -> dict:
    """Exact 2x2 factorial nonlinear cross-species backreaction delta_cross = O(k,k) - O(k,0) - O(0,k) + O(0,0)."""
    t0 = time.time()
    print(f"\n=== Block C3: Exact 2x2 Factorial Cross-Species Backreaction (N={N}, {reps}x2={2*reps} orient, m1={m1}, m2={m2}) ===", flush=True)
    seeds_32, pairs = [], []
    for r in range(reps):
        sd = sb + r * 97
        s32 = c14.gen_mink(4, 32, random.Random(sd + 777))
        x1, x2 = c14.find_spacelike_source_pair(32, s32)
        seeds_32.append((sd, s32))
        pairs.append((x1, x2))

    max_d1, max_d2, max_lk = 0.0, 0.0, 0.0
    vac_rows = []
    for r in range(reps):
        sd, s32 = seeds_32[r]
        x1, x2 = pairs[r]
        for s1, s2 in ((x1, x2), (x2, x1)):
            rv = eval_lensing_run(N, make_twofield_cfg(0.0, m1, 0.0, m2), sd, s32, s1, s2, A, A)
            max_d1 = max(max_d1, rv["max_d1"]); max_d2 = max(max_d2, rv["max_d2"]); max_lk = max(max_lk, rv["max_leak"])
            vac_rows.append(rv)

    out = {}
    obs_keys = [
        "n_ov_b2", "link_lens_frac", "cone_lens_frac", "flux1_lens_frac",
        "tau1_all_fut1", "tau1_late_fut1", "tau2_all_fut2",
    ]
    for kap in (-1.0, +1.0):
        r10, r01, r11 = [], [], []
        for r in range(reps):
            sd, s32 = seeds_32[r]
            x1, x2 = pairs[r]
            for s1, s2 in ((x1, x2), (x2, x1)):
                a10 = eval_lensing_run(N, make_twofield_cfg(kap, m1, 0.0, m2), sd, s32, s1, s2, A, A)
                a01 = eval_lensing_run(N, make_twofield_cfg(0.0, m1, kap, m2), sd, s32, s1, s2, A, A)
                a11 = eval_lensing_run(N, make_twofield_cfg(kap, m1, kap, m2), sd, s32, s1, s2, A, A)
                for a in (a10, a01, a11):
                    max_d1 = max(max_d1, a["max_d1"]); max_d2 = max(max_d2, a["max_d2"]); max_lk = max(max_lk, a["max_leak"])
                r10.append(a10); r01.append(a01); r11.append(a11)

        ent = {}
        for ok in obs_keys:
            v00 = [x["lens"][ok] for x in vac_rows]
            v10 = [x["lens"][ok] for x in r10]
            v01 = [x["lens"][ok] for x in r01]
            v11 = [x["lens"][ok] for x in r11]
            dc = [v11[i] - v10[i] - v01[i] + v00[i] for i in range(len(v00))]
            mu00, _ = mean_se(v00)
            mu10, _ = mean_se(v10)
            mu01, _ = mean_se(v01)
            mu11, _ = mean_se(v11)
            cmu, cse = mean_se(dc)
            ent[ok] = {
                "O_00": round(mu00, 4), "O_k0": round(mu10, 4),
                "O_0k": round(mu01, 4), "O_kk": round(mu11, 4),
                "delta_cross_mean": round(cmu, 4),
                "delta_cross_se": round(cse, 4),
                "delta_cross_z": z_score(cmu, cse),
            }
        # Also record species-level B>=2 range stats from (k,k) for 4-mass ladder
        nB2_1, nB2_2, p2r_1, p2r_2 = [], [], [], []
        for idx, a11 in enumerate(r11):
            x1, x2 = pairs[idx // 2]
            s1, s2 = (x1, x2) if idx % 2 == 0 else (x2, x1)
            t1 = c14.eval_matter_tidal(N, a11["mat"], a11["phi1"], a11["R_bd"], s1, -1)
            t2 = c14.eval_matter_tidal(N, a11["mat"], a11["phi2"], a11["R_bd"], s2, -1)
            nB2_1.append(t1["n_B2"]); nB2_2.append(t2["n_B2"])
            p2r_1.append(t1["phi2_B2"] / max(1e-12, t1["phi2_L1"]))
            p2r_2.append(t2["phi2_B2"] / max(1e-12, t2["phi2_L1"]))
        ent["species_range_kk"] = {
            "m1": m1, "m2": m2,
            "m1_nB2_mean": round(mean_se(nB2_1)[0], 2),
            "m2_nB2_mean": round(mean_se(nB2_2)[0], 2),
            "m1_phi2_B2_over_L1": round(mean_se(p2r_1)[0], 6),
            "m2_phi2_B2_over_L1": round(mean_se(p2r_2)[0], 6),
        }
        out[f"{kap:+.1f}"] = ent
        print(
            f"  k={kap:+.1f} | d_cross[n_ov_b2]={ent['n_ov_b2']['delta_cross_mean']:+.2f} (z={ent['n_ov_b2']['delta_cross_z']:+.2f}) "
            f"| d_cross[f_cone]={ent['cone_lens_frac']['delta_cross_mean']:+.4f} (z={ent['cone_lens_frac']['delta_cross_z']:+.2f}) "
            f"| d_cross[tau1]={ent['tau1_all_fut1']['delta_cross_mean']:+.4f} (z={ent['tau1_all_fut1']['delta_cross_z']:+.2f}) "
            f"| d_cross[tau2]={ent['tau2_all_fut2']['delta_cross_mean']:+.4f} (z={ent['tau2_all_fut2']['delta_cross_z']:+.2f})",
            flush=True,
        )

    return {
        "N": N, "reps": reps, "n_orient": 2 * reps, "A": A, "m1": m1, "m2": m2,
        "max_phi1_diff": max_d1, "max_phi2_diff": max_d2, "max_acausal_leak": max_lk,
        "factorial": out, "runtime_s": round(time.time() - t0, 2),
    }


def run_block_c4_subnyquist_ladder(N: int = 512, reps: int = 8, A: float = 8.0, sb: int = 1485000) -> dict:
    """Strictly sub-Nyquist 4-mass screening ladder m in {0.0, 0.3, 0.5, 0.7} (pairs (0.0,0.5) & (0.3,0.7))."""
    t0 = time.time()
    print(f"\n=== Block C4: Strictly Sub-Nyquist 4-Mass Screening Ladder (N={N}, {reps}x2={2*reps} orient) ===", flush=True)
    seeds_32, pairs = [], []
    for r in range(reps):
        sd = sb + r * 97
        s32 = c14.gen_mink(4, 32, random.Random(sd + 777))
        x1, x2 = c14.find_spacelike_source_pair(32, s32)
        seeds_32.append((sd, s32))
        pairs.append((x1, x2))

    max_d1, max_d2, max_lk = 0.0, 0.0, 0.0
    ladder = {}
    for pair_label, m1, m2 in [("pair_00_05", 0.0, 0.5), ("pair_03_07", 0.3, 0.7)]:
        pair_res = {}
        for kap in (-1.0, 0.0, +1.0):
            cfg = make_twofield_cfg(kap, m1, kap, m2)
            n1_l, n2_l, r1_l, r2_l, p1_b2, p2_b2, p1_l1, p2_l1 = [], [], [], [], [], [], [], []
            for r in range(reps):
                sd, s32 = seeds_32[r]
                x1, x2 = pairs[r]
                for s1, s2 in ((x1, x2), (x2, x1)):
                    res = eval_lensing_run(N, cfg, sd, s32, s1, s2, A, A)
                    max_d1 = max(max_d1, res["max_d1"]); max_d2 = max(max_d2, res["max_d2"]); max_lk = max(max_lk, res["max_leak"])
                    t1 = c14.eval_matter_tidal(N, res["mat"], res["phi1"], res["R_bd"], s1, -1)
                    t2 = c14.eval_matter_tidal(N, res["mat"], res["phi2"], res["R_bd"], s2, -1)
                    n1_l.append(t1["n_B2"]); n2_l.append(t2["n_B2"])
                    r1_l.append(t1["R_B2"]); r2_l.append(t2["R_B2"])
                    p1_l1.append(t1["phi2_L1"]); p1_b2.append(t1["phi2_B2"])
                    p2_l1.append(t2["phi2_L1"]); p2_b2.append(t2["phi2_B2"])
            diff_n = [n1_l[i] - n2_l[i] for i in range(len(n1_l))]
            dm, ds = mean_se(diff_n)
            m1_ratio = sum(p1_b2) / max(1e-12, sum(p1_l1))
            m2_ratio = sum(p2_b2) / max(1e-12, sum(p2_l1))
            pair_res[f"{kap:+.1f}"] = {
                "m1": m1, "m2": m2,
                "m1_nB2_mean": round(mean_se(n1_l)[0], 2),
                "m2_nB2_mean": round(mean_se(n2_l)[0], 2),
                "m1_minus_m2_nB2_mean": round(dm, 2),
                "m1_minus_m2_nB2_se": round(ds, 2),
                "m1_minus_m2_nB2_z": z_score(dm, ds),
                "m1_phi2_B2_over_L1": round(m1_ratio, 6),
                "m2_phi2_B2_over_L1": round(m2_ratio, 6),
                "m1_R_B2_mean": round(mean_se(r1_l)[0], 4),
                "m2_R_B2_mean": round(mean_se(r2_l)[0], 4),
            }
            rk = pair_res[f"{kap:+.1f}"]
            print(
                f"  [{pair_label}] k={kap:+.1f} | m={m1}: nB2={rk['m1_nB2_mean']:5.1f} p2(B2/L1)={rk['m1_phi2_B2_over_L1']:.5f} "
                f"| m={m2}: nB2={rk['m2_nB2_mean']:5.1f} p2(B2/L1)={rk['m2_phi2_B2_over_L1']:.5f} "
                f"| diff={rk['m1_minus_m2_nB2_mean']:+.2f} (z={rk['m1_minus_m2_nB2_z']:+.2f})",
                flush=True,
            )
        ladder[pair_label] = pair_res

    # Assemble 4-point mass table at k = -1.0, 0.0, +1.0
    four_mass = {}
    for ks in ("-1.0", "+0.0", "+1.0"):
        p05 = ladder["pair_00_05"][ks]
        p37 = ladder["pair_03_07"][ks]
        four_mass[ks] = {
            "0.0": {"nB2": p05["m1_nB2_mean"], "phi2_B2_over_L1": p05["m1_phi2_B2_over_L1"]},
            "0.3": {"nB2": p37["m1_nB2_mean"], "phi2_B2_over_L1": p37["m1_phi2_B2_over_L1"]},
            "0.5": {"nB2": p05["m2_nB2_mean"], "phi2_B2_over_L1": p05["m2_phi2_B2_over_L1"]},
            "0.7": {"nB2": p37["m2_nB2_mean"], "phi2_B2_over_L1": p37["m2_phi2_B2_over_L1"]},
        }

    return {
        "N": N, "reps": reps, "n_orient": 2 * reps, "A": A,
        "max_phi1_diff": max_d1, "max_phi2_diff": max_d2, "max_acausal_leak": max_lk,
        "pairs": ladder, "four_mass_ladder": four_mass,
        "runtime_s": round(time.time() - t0, 2),
    }


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["c12", "c34", "merge", "all"], default="all")
    args = ap.parse_args()
    parts_dir = os.path.join(C14_DIR, "_c14c_parts")
    os.makedirs(parts_dir, exist_ok=True)
    t0 = time.time()

    if args.part in ("c12", "all"):
        c1 = run_lensing_block(
            "Block C1", N=512, reps=8,
            kappas=[-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5],
            seed_base=1470000, A1=1.0, A2=8.0, m1=0.0, m2=0.5, do_mirrors=True,
        )
        c2 = run_lensing_block(
            "Block C2", N=1024, reps=4,
            kappas=[-1.0, 0.0, 1.0],
            seed_base=1475000, A1=1.0, A2=8.0, m1=0.0, m2=0.5, do_mirrors=False,
        )
        with open(os.path.join(parts_dir, "c12.json"), "w", encoding="utf-8") as f:
            json.dump({"c1": c1, "c2": c2}, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"  [SAVED PART] {os.path.join(parts_dir, 'c12.json')}", flush=True)

    if args.part in ("c34", "all"):
        c3 = run_block_c3_factorial(N=512, reps=8, A=8.0, m1=0.0, m2=0.5, sb=1480000)
        c4 = run_block_c4_subnyquist_ladder(N=512, reps=8, A=8.0, sb=1485000)
        with open(os.path.join(parts_dir, "c34.json"), "w", encoding="utf-8") as f:
            json.dump({"c3": c3, "c4": c4}, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"  [SAVED PART] {os.path.join(parts_dir, 'c34.json')}", flush=True)

    if args.part in ("merge", "all"):
        d12 = json.load(open(os.path.join(parts_dir, "c12.json")))
        d34 = json.load(open(os.path.join(parts_dir, "c34.json")))
        c1, c2, c3, c4 = d12["c1"], d12["c2"], d34["c3"], d34["c4"]
        payload = {
            "track": "C-14C",
            "title": "Sub-Nyquist Two-Species Gravitational Lensing, Discrete Shapiro Proper-Time Delay, 2x2 Nonlinear Cross-Backreaction, and 4-Mass Screening Ladder",
            "vcsrg44_params": c14.VCSRG44_PARAMS,
            "block_c1_lensing_shapiro_n512": c1,
            "block_c2_lensing_shapiro_n1024": c2,
            "block_c3_factorial_cross_n512": c3,
            "block_c4_subnyquist_4mass_n512": c4,
            "global_invariants": {
                "max_phi_diff": max(
                    c1["max_phi1_diff"], c1["max_phi2_diff"],
                    c2["max_phi1_diff"], c2["max_phi2_diff"],
                    c3["max_phi1_diff"], c3["max_phi2_diff"],
                    c4["max_phi1_diff"], c4["max_phi2_diff"],
                ),
                "max_acausal_leak": max(
                    c1["max_acausal_leak"], c2["max_acausal_leak"],
                    c3["max_acausal_leak"], c4["max_acausal_leak"],
                ),
                "max_carre_id_err": max(c1["max_carre_id_err"], c2["max_carre_id_err"]),
                "null_J2_zero_bit_exact_all": bool(c1["null_J2_zero_bit_exact"] and c2["null_J2_zero_bit_exact"]),
            },
            "total_runtime_s": round(
                c1["runtime_s"] + c2["runtime_s"] + c3["runtime_s"] + c4["runtime_s"], 2
            ),
        }
        out_path = os.path.join(C14_DIR, "c14c_shapiro_lensing_twospecies_20261228.json")
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B) sum_rt={payload['total_runtime_s']}s wall={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
