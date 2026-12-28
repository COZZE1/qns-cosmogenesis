#!/usr/bin/env python3
"""Track C-13C (Cosmogenesis Paper 14 / Phase 13):
Zero-Monopole Four-Source Traceless Quadrupole Retarded Matter Array (Three-Way Sign-Reversible
Beyond-Halo Tidal Shear) & Two-Field Coupled Retarded Matter Yukawa Screening Separation.

Block C1 (N=512, 8 paired reps, A=10.0, m=0.5): 4 mutually spacelike sources (s1,s2,s3,s4)
  with STRICTLY ZERO MONOPOLE (sum J_i = 0) and IDENTICAL power (sum J_i^2 = 4 A^2):
  VAC, AXIAL (+A,+A,-A,-A), ROT90 (+A,-A,-A,+A), CHECK (+A,-A,+A,-A) across
  kappa_M in {-2.0, -1.0, 0.0, +1.0, +2.0}, evaluated strictly beyond all 4 immediate link
  halos (B>=2) + J=0 null control + Mirror #14 & Mirror #15 conservation check.
Block C2 (N=1024, 4 paired reps, A=8.0, kappa_M in {-2.0, 0.0, +2.0}): Larger-volume
  confirmation of three-way sign-reversible quadrupole shear in B>=2.
Block C3 (N=512, 8 paired reps, matter_mode=3): Simultaneous two-field coupled retarded
  Johnston scalar fields: massless phi_1 (m1=0.0) at s1 and heavy phi_2 (m2=2.0) at s2
  (plus exact swapped control SWAP: heavy at s1, massless at s2) demonstrating Yukawa
  mass-screening range separation in beyond-halo bulk B>=2 vs immediate halo L1.
"""
from __future__ import annotations

import json
import math
import os
import random
import sys
import time

C13_DIR = os.path.dirname(os.path.abspath(__file__))
if C13_DIR not in sys.path:
    sys.path.insert(0, C13_DIR)

import c13_common_20261227 as c13  # noqa: E402


def mean_se(xs: list[float]) -> tuple[float, float]:
    n = len(xs)
    if n == 0:
        return 0.0, 0.0
    mu = sum(xs) / n
    if n == 1:
        return mu, 0.0
    var = sum((x - mu) ** 2 for x in xs) / (n - 1)
    return mu, math.sqrt(max(0.0, var) / n)


def make_cfg(kappa: float, m_mass: float = 0.5) -> dict:
    cfg = c13.with_mshyb_gate(c13.CFG_CSRG41, gate_mode=5)
    cfg.update(matter_mode=1, matter_kappa=kappa, matter_m=m_mass)
    return cfg


def eval_quad_run(
    N: int, cfg: dict, seed: int, s32: bytes, src_J: list[float], quad: tuple[int, int, int, int]
) -> dict:
    s1, s2, s3, s4 = quad
    mat, _, _, _, _, phi_on = c13.grow_c13_mat(N, cfg, seed, s32, matter_src_J=src_J)
    phi_off, leak = c13.solve_johnston_field(N, mat, cfg["matter_m"], src_J)
    max_phi_diff = max(abs(phi_on[i] - phi_off[i]) for i in range(N))
    assert leak == 0.0, f"Acausal leak {leak}"
    assert max_phi_diff < 1e-11, f"Online vs offline diff {max_phi_diff}"
    cdc_st, _, _, R_bd, _ = c13.eval_carre_du_champ(N, mat, phi_on, m_mass=cfg["matter_m"], eps_in=0.0, eps_floor=0.004)
    qt = c13.eval_quadrupole_tidal(N, mat, phi_on, R_bd, s1, s2, s3, s4)
    xr = c13.xray_c9(N, mat, seed + 19)
    return {
        "mat": mat,
        "d_MM": xr["d_MM"],
        "max_phi_diff": max_phi_diff,
        "acausal_leak": leak,
        "max_id_err": cdc_st["max_id_err"],
        "qt": qt,
    }


def run_quad_block(label: str, N: int, reps: int, amp: float, kappas: list[float], seed_base: int) -> dict:
    t0 = time.time()
    print(f"\n=== {label}: 4-Source Zero-Monopole Quadrupole (N={N}, {reps} paired reps, A={amp}) ===", flush=True)
    m_mass = 0.5
    seeds_32 = []
    quads = []
    for r in range(reps):
        sd = seed_base + r * 97
        s32 = c13.gen_mink(4, 32, random.Random(sd + 777))
        q4 = c13.find_spacelike_quad(32, s32)
        seeds_32.append((sd, s32))
        quads.append(q4)

    zero_J = [0.0] * N
    null_bit_exact = True
    vac_runs = []
    for r in range(reps):
        sd, s32 = seeds_32[r]
        rv = eval_quad_run(N, make_cfg(0.0, m_mass), sd, s32, zero_J, quads[r])
        rn = eval_quad_run(N, make_cfg(2.0, m_mass), sd, s32, zero_J, quads[r])
        if rv["mat"] != rn["mat"]:
            null_bit_exact = False
        vac_runs.append(rv)
    assert null_bit_exact, "J=0 null-source control failed bit-identity!"
    print(f"  [NULL CTRL] J=0 bit-exact across {reps}/{reps} replicas: {null_bit_exact}", flush=True)

    m14_vac = c13.eval_mirror14_ensemble(N, [r["mat"] for r in vac_runs], eps_in=0.0, eps_floor=0.004, n_cuts=12)
    m15_vac = c13.eval_mirror15_ensemble(N, [r["mat"] for r in vac_runs], m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
    m14_ax_m2 = None
    m15_ax_m2 = None

    sweep = {}
    max_phi_diff_all = 0.0
    max_leak_all = 0.0
    max_id_all = 0.0

    for kap in kappas:
        cfg_k = make_cfg(kap, m_mass)
        modes = ("AXIAL", "ROT90", "CHECK")
        per_mode = {m: [] for m in modes}
        ax_mats = []
        for r in range(reps):
            sd, s32 = seeds_32[r]
            s1, s2, s3, s4 = quads[r]
            pats = {
                "AXIAL": {s1: +amp, s2: +amp, s3: -amp, s4: -amp},
                "ROT90": {s1: +amp, s2: -amp, s3: -amp, s4: +amp},
                "CHECK": {s1: +amp, s2: -amp, s3: +amp, s4: -amp},
            }
            for md in modes:
                pmap = pats[md]
                assert abs(sum(pmap.values())) == 0.0, "Non-zero monopole!"
                J = [pmap.get(i, 0.0) for i in range(N)]
                res = eval_quad_run(N, cfg_k, sd, s32, J, quads[r])
                if kap == 0.0:
                    assert res["mat"] == vac_runs[r]["mat"]
                max_phi_diff_all = max(max_phi_diff_all, res["max_phi_diff"])
                max_leak_all = max(max_leak_all, res["acausal_leak"])
                max_id_all = max(max_id_all, res["max_id_err"])
                per_mode[md].append(res)
                if md == "AXIAL" and kap == -2.0:
                    ax_mats.append(res["mat"])

        if kap == -2.0:
            m14_ax_m2 = c13.eval_mirror14_ensemble(N, ax_mats, eps_in=0.0, eps_floor=0.004, n_cuts=12)
            m15_ax_m2 = c13.eval_mirror15_ensemble(N, ax_mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)

        entry = {}
        for md in modes:
            rows = per_mode[md]
            sum_nX = sum(x["qt"]["nX_B2"] for x in rows)
            sum_nY = sum(x["qt"]["nY_B2"] for x in rows)
            sum_nD = sum(x["qt"]["nD_B2"] for x in rows)
            pool_Q = (sum_nX - sum_nY) / max(1, sum_nX + sum_nY)
            q_mu, q_se = mean_se([x["qt"]["Q_vol_pm"] for x in rows])
            dq_vac_mu, dq_vac_se = mean_se([rows[i]["qt"]["Q_vol_pm"] - vac_runs[i]["qt"]["Q_vol_pm"] for i in range(reps)])
            dp2_mu, dp2_se = mean_se([x["qt"]["dphi2_pm"] for x in rows])
            dR_list = [x["qt"]["dR_pm"] for x in rows if x["qt"]["nX_B2"] >= 2 and x["qt"]["nY_B2"] >= 2]
            dR_mu, dR_se = mean_se(dR_list)
            dRout_mu, dRout_se = mean_se([rows[i]["qt"]["R_out"] - vac_runs[i]["qt"]["R_out"] for i in range(reps)])
            d_mu, _ = mean_se([x["d_MM"] for x in rows])
            entry[md] = {
                "d_MM_mean": round(d_mu, 4),
                "nX_B2_mean": round(sum_nX / reps, 2),
                "nY_B2_mean": round(sum_nY / reps, 2),
                "nD_B2_mean": round(sum_nD / reps, 2),
                "Q_vol_pooled": round(pool_Q, 4),
                "Q_vol_mean": round(q_mu, 4),
                "Q_vol_se": round(q_se, 4),
                "dQ_vac_mean": round(dq_vac_mu, 4),
                "dQ_vac_se": round(dq_vac_se, 4),
                "dQ_vac_z": round(dq_vac_mu / max(1e-9, dq_vac_se), 2) if dq_vac_se > 1e-12 else 0.0,
                "dphi2_pm_mean": round(dp2_mu, 5),
                "dphi2_pm_se": round(dp2_se, 5),
                "dR_pm_mean": round(dR_mu, 4),
                "dR_pm_se": round(dR_se, 4),
                "dR_pm_n": len(dR_list),
                "dR_out_vs_vac_mean": round(dRout_mu, 5),
                "dR_out_vs_vac_se": round(dRout_se, 5),
            }
        # Paired AXIAL - ROT90 polarization contrast (exact 90-degree flip signal!)
        pol_diff = [per_mode["AXIAL"][i]["qt"]["Q_vol_pm"] - per_mode["ROT90"][i]["qt"]["Q_vol_pm"] for i in range(reps)]
        pd_mu, pd_se = mean_se(pol_diff)
        entry["AXIAL_minus_ROT90_Q_mean"] = round(pd_mu, 4)
        entry["AXIAL_minus_ROT90_Q_se"] = round(pd_se, 4)
        entry["AXIAL_minus_ROT90_Q_z"] = round(pd_mu / max(1e-9, pd_se), 2) if pd_se > 1e-12 else 0.0
        sweep[f"{kap:+.1f}"] = entry
        print(
            f"  kap={kap:+.1f} | AXIAL Q={entry['AXIAL']['Q_vol_pooled']:+.3f} (nX={entry['AXIAL']['nX_B2_mean']:.1f},nY={entry['AXIAL']['nY_B2_mean']:.1f}) "
            f"| ROT90 Q={entry['ROT90']['Q_vol_pooled']:+.3f} (nX={entry['ROT90']['nX_B2_mean']:.1f},nY={entry['ROT90']['nY_B2_mean']:.1f}) "
            f"| CHECK Q={entry['CHECK']['Q_vol_pooled']:+.3f} | AX-ROT z={entry['AXIAL_minus_ROT90_Q_z']:+.2f} "
            f"| dRout={entry['AXIAL']['dR_out_vs_vac_mean']:+.4f}",
            flush=True,
        )

    vac_nX = sum(v["qt"]["nX_B2"] for v in vac_runs)
    vac_nY = sum(v["qt"]["nY_B2"] for v in vac_runs)
    return {
        "N": N, "reps": reps, "amp": amp, "m_mass": m_mass,
        "null_J0_bit_exact": null_bit_exact,
        "vac_nX_B2_mean": round(vac_nX / reps, 2),
        "vac_nY_B2_mean": round(vac_nY / reps, 2),
        "vac_Q_vol_pooled": round((vac_nX - vac_nY) / max(1, vac_nX + vac_nY), 4),
        "max_phi_diff": max_phi_diff_all,
        "max_acausal_leak": max_leak_all,
        "max_carre_id_err": max_id_all,
        "mirror14_vac": m14_vac,
        "mirror14_axial_m2": m14_ax_m2,
        "mirror15_vac": m15_vac,
        "mirror15_axial_m2": m15_ax_m2,
        "sweep": sweep,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_block_c3_twofield(N: int = 512, reps: int = 8, amp: float = 10.0, m_heavy: float = 2.0, sb: int = 1380000) -> dict:
    """Simultaneous two-field coupled retarded matter (matter_mode=3):
    massless phi_1 (m1=0.0) vs massive phi_2 (m2=m_heavy) with exact swapped control!
    """
    t0 = time.time()
    print(f"\n=== Block C3: Two-Field Retarded Matter (N={N}, {reps} paired reps, m1=0.0 vs m2={m_heavy}) ===", flush=True)
    m_light = 0.0
    kappas = [-2.0, 0.0, +2.0]

    seeds_32, pairs = [], []
    for r in range(reps):
        sd = sb + r * 97
        s32 = c13.gen_mink(4, 32, random.Random(sd + 777))
        x1, x2 = c13.find_spacelike_source_pair(32, s32)
        seeds_32.append((sd, s32))
        pairs.append((x1, x2))

    max_d1, max_d2, max_lk = 0.0, 0.0, 0.0
    results = {}

    for kap in kappas:
        cfg = c13.with_mshyb_gate(c13.CFG_CSRG41, gate_mode=5)
        cfg.update(matter_mode=3, matter_kappa=kap, matter_m=m_light, matter_kappa2=kap, matter_m2=m_heavy)

        light_nL1, light_nB2, heavy_nL1, heavy_nB2 = [], [], [], []
        light_p2_L1, light_p2_B2, heavy_p2_L1, heavy_p2_B2 = [], [], [], []
        light_R_B2, heavy_R_B2 = [], []

        for r in range(reps):
            sd, s32 = seeds_32[r]
            x1, x2 = pairs[r]
            for s_light, s_heavy in [(x1, x2), (x2, x1)]:
                J1 = [amp if i == s_light else 0.0 for i in range(N)]
                J2 = [amp if i == s_heavy else 0.0 for i in range(N)]
                mat, _, _, _, _, p1_on, p2_on = c13.grow_c13_mat(
                    N, cfg, sd, s32, matter_src_J=J1, matter_src_J2=J2, return_phi2=True
                )
                p1_off, lk1 = c13.solve_johnston_field(N, mat, m_light, J1)
                p2_off, lk2 = c13.solve_johnston_field(N, mat, m_heavy, J2)
                max_d1 = max(max_d1, max(abs(p1_on[i] - p1_off[i]) for i in range(N)))
                max_d2 = max(max_d2, max(abs(p2_on[i] - p2_off[i]) for i in range(N)))
                max_lk = max(max_lk, lk1, lk2)
                assert lk1 == 0.0 and lk2 == 0.0
                _, _, _, R_bd, _ = c13.eval_carre_du_champ(N, mat, p1_on, m_mass=0.5, eps_in=0.0, eps_floor=0.004)
                td_l = c13.eval_matter_tidal(N, mat, p1_on, R_bd, s_light, -1)
                td_h = c13.eval_matter_tidal(N, mat, p2_on, R_bd, s_heavy, -1)
                light_nL1.append(td_l["n_L1"]); light_nB2.append(td_l["n_B2"])
                heavy_nL1.append(td_h["n_L1"]); heavy_nB2.append(td_h["n_B2"])
                light_p2_L1.append(td_l["phi2_L1"]); light_p2_B2.append(td_l["phi2_B2"])
                heavy_p2_L1.append(td_h["phi2_L1"]); heavy_p2_B2.append(td_h["phi2_B2"])
                light_R_B2.append(td_l["R_B2"]); heavy_R_B2.append(td_h["R_B2"])

        n_tot = len(light_nB2)
        l_b2_mu, l_b2_se = mean_se(light_nB2)
        h_b2_mu, h_b2_se = mean_se(heavy_nB2)
        diff_b2 = [light_nB2[i] - heavy_nB2[i] for i in range(n_tot)]
        db_mu, db_se = mean_se(diff_b2)
        l_p2_ratio = sum(light_p2_B2) / max(1e-12, sum(light_p2_L1))
        h_p2_ratio = sum(heavy_p2_B2) / max(1e-12, sum(heavy_p2_L1))
        l_R_mu, _ = mean_se(light_R_B2)
        h_R_mu, _ = mean_se(heavy_R_B2)

        results[f"{kap:+.1f}"] = {
            "n_paired_orientations": n_tot,
            "light_nL1_mean": round(sum(light_nL1) / n_tot, 2),
            "light_nB2_mean": round(l_b2_mu, 2),
            "light_nB2_se": round(l_b2_se, 2),
            "heavy_nL1_mean": round(sum(heavy_nL1) / n_tot, 2),
            "heavy_nB2_mean": round(h_b2_mu, 2),
            "heavy_nB2_se": round(h_b2_se, 2),
            "light_minus_heavy_nB2_mean": round(db_mu, 2),
            "light_minus_heavy_nB2_se": round(db_se, 2),
            "light_minus_heavy_nB2_z": round(db_mu / max(1e-9, db_se), 2) if db_se > 1e-12 else 0.0,
            "light_phi2_B2_over_L1": round(l_p2_ratio, 6),
            "heavy_phi2_B2_over_L1": round(h_p2_ratio, 6),
            "light_R_B2_mean": round(l_R_mu, 4),
            "heavy_R_B2_mean": round(h_R_mu, 4),
        }
        r_k = results[f"{kap:+.1f}"]
        print(
            f"  kap={kap:+.1f} | m=0 nB2={r_k['light_nB2_mean']:5.1f} p2(B2/L1)={r_k['light_phi2_B2_over_L1']:.5f} "
            f"| m={m_heavy} nB2={r_k['heavy_nB2_mean']:5.1f} p2(B2/L1)={r_k['heavy_phi2_B2_over_L1']:.5f} "
            f"| d_nB2={r_k['light_minus_heavy_nB2_mean']:+.1f} (z={r_k['light_minus_heavy_nB2_z']:+.2f})",
            flush=True,
        )

    return {
        "N": N, "reps": reps, "amp": amp, "m_light": m_light, "m_heavy": m_heavy,
        "max_phi1_diff": max_d1, "max_phi2_diff": max_d2, "max_acausal_leak": max_lk,
        "sweep": results, "runtime_s": round(time.time() - t0, 2),
    }


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--append-subnyquist", action="store_true")
    args = ap.parse_args()
    out_path = os.path.join(C13_DIR, "c13c_quadrupole_and_twofield_20261227.json")
    if args.append_subnyquist and os.path.isfile(out_path):
        payload = json.load(open(out_path))
        c3b = run_block_c3_twofield(N=512, reps=8, amp=10.0, m_heavy=0.5, sb=1385000)
        payload["block_c3b_twofield_subnyquist_m05_n512"] = c3b
        gi = payload["global_invariants"]
        gi["max_phi_diff"] = max(gi["max_phi_diff"], c3b["max_phi1_diff"], c3b["max_phi2_diff"])
        gi["max_acausal_leak"] = max(gi["max_acausal_leak"], c3b["max_acausal_leak"])
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"[APPENDED C3B] {out_path} ({os.path.getsize(out_path):,} B)", flush=True)
        return

    t0 = time.time()
    c1 = run_quad_block("Block C1", N=512, reps=8, amp=10.0, kappas=[-2.0, -1.0, 0.0, 1.0, 2.0], seed_base=1370000)
    c2 = run_quad_block("Block C2", N=1024, reps=4, amp=8.0, kappas=[-2.0, 0.0, 2.0], seed_base=1375000)
    c3 = run_block_c3_twofield(N=512, reps=8, amp=10.0, m_heavy=2.0, sb=1380000)
    c3b = run_block_c3_twofield(N=512, reps=8, amp=10.0, m_heavy=0.5, sb=1385000)
    payload = {
        "track": "C-13C",
        "title": "Zero-Monopole 4-Source Traceless Quadrupole Beyond-Halo Tidal Shear & Two-Field Coupled Retarded Matter Regimes",
        "block_c1_quadrupole_n512": c1,
        "block_c2_quadrupole_n1024": c2,
        "block_c3_twofield_yukawa_n512": c3,
        "block_c3b_twofield_subnyquist_m05_n512": c3b,
        "global_invariants": {
            "max_phi_diff": max(c1["max_phi_diff"], c2["max_phi_diff"], c3["max_phi1_diff"], c3["max_phi2_diff"], c3b["max_phi1_diff"], c3b["max_phi2_diff"]),
            "max_acausal_leak": max(c1["max_acausal_leak"], c2["max_acausal_leak"], c3["max_acausal_leak"], c3b["max_acausal_leak"]),
            "max_carre_id_err": max(c1["max_carre_id_err"], c2["max_carre_id_err"]),
        },
        "total_runtime_s": round(time.time() - t0, 2),
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B) in {payload['total_runtime_s']}s", flush=True)


if __name__ == "__main__":
    main()
