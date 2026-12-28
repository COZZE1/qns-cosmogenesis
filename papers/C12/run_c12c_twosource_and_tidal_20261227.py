#!/usr/bin/env python3
"""Track C-12C (Cosmogenesis Paper 13 / Phase 12):
Two-Source Retarded Johnston Matter Interaction, Constructive vs Dipole Interference,
Beyond-Halo Multi-Hop Retarded Propagation, and Exterior Quadrupole Tidal Shear (Q2 / qR).

Block C1 (N=512, 8 paired reps, A=10.0): Spacelike-separated pair (x1, x2) in 4D seed;
  5 matched-seed geometries per coupling (VAC, S1=(A,0), S2=(0,A), SAME=(+A,+A), DIPOLE=(+A,-A))
  across kappa_M in {-2.0, -1.0, 0.0, +1.0, +2.0}, plus exact J=0 null control & Mirror #14 check.
Block C2 (N=1024, 4 paired reps, single source x0=16, A=4.0 & A=8.0): Beyond-halo multi-hop
  retarded stratification (direct link halo L1 vs multi-hop bulk B>=2 vs spacelike exterior Rout)
  and coordinate-free incoming-null quadrupole shear Q2 + Mirror #9 qR / Q2_matched.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import time

C12_DIR = os.path.dirname(os.path.abspath(__file__))
if C12_DIR not in sys.path:
    sys.path.insert(0, C12_DIR)

import c12_common_20261227 as c12  # noqa: E402

# Will be verified against Phase-0 screen before production run
SCOV_LO_FRAC = 0.25
SCOV_HI_FRAC = 1.00
SCOV_LO_CAP = 128
SCOV_HI_CAP = 384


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
    cfg = c12.with_gate(
        c12.CFG_CSRG41, gate_mode=4, d0=3.5, w=0.3, alpha=0.05,
        scov_lo_frac=SCOV_LO_FRAC, scov_hi_frac=SCOV_HI_FRAC,
        scov_lo_cap=SCOV_LO_CAP, scov_hi_cap=SCOV_HI_CAP,
    )
    cfg.update(matter_mode=1, matter_kappa=kappa, matter_m=m_mass)
    return cfg


def eval_single_run(N: int, cfg: dict, seed: int, s32: bytes, src_J: list[float], x1: int, x2: int) -> dict:
    mat, _, _, _, _, phi_on = c12.grow_c12_mat(N, cfg, seed, s32, matter_src_J=src_J)
    phi_off, leak = c12.solve_johnston_field(N, mat, cfg["matter_m"], src_J)
    max_phi_diff = max(abs(phi_on[i] - phi_off[i]) for i in range(N))
    assert leak == 0.0, f"Acausal leak {leak}"
    assert max_phi_diff < 1e-11, f"Online vs offline Johnston diff {max_phi_diff}"
    cdc_st, _, _, R_bd, _ = c12.eval_carre_du_champ(N, mat, phi_on, m_mass=cfg["matter_m"], eps_in=0.0, eps_floor=0.004)
    td = c12.eval_matter_tidal(N, mat, phi_on, R_bd, x1, x2)
    xr = c12.xray_c9(N, mat, seed + 19)
    return {
        "mat": mat,
        "d_MM": xr["d_MM"],
        "max_phi_diff": max_phi_diff,
        "acausal_leak": leak,
        "max_id_err": cdc_st["max_id_err"],
        "tidal": td,
    }


def run_block_c1(reps: int = 8, N: int = 512, amp: float = 10.0) -> dict:
    t0 = time.time()
    print(f"\n=== Block C1: Two-Source Interference (N={N}, {reps} paired reps, A={amp}) ===", flush=True)
    seed_base = 1270000
    kappas = [-2.0, -1.0, 0.0, 1.0, 2.0]
    m_mass = 0.5

    # Generate 4D seeds & spacelike pairs (x1, x2)
    seeds_32 = []
    pairs = []
    for r in range(reps):
        sd = seed_base + r * 97
        s32 = c12.gen_mink(4, 32, random.Random(sd + 777))
        x1, x2 = c12.find_spacelike_source_pair(32, s32)
        seeds_32.append((sd, s32))
        pairs.append((x1, x2))

    # 1. Exact J=0 null-source control check (kappa=+2.0 vs kappa=0.0)
    zero_J = [0.0] * N
    null_bit_exact = True
    vac_runs = []
    for r in range(reps):
        sd, s32 = seeds_32[r]
        x1, x2 = pairs[r]
        rv = eval_single_run(N, make_cfg(0.0, m_mass), sd, s32, zero_J, x1, x2)
        rn = eval_single_run(N, make_cfg(2.0, m_mass), sd, s32, zero_J, x1, x2)
        if rv["mat"] != rn["mat"]:
            null_bit_exact = False
        vac_runs.append(rv)
    assert null_bit_exact, "J=0 null-source control failed bit-identity!"
    print(f"  [NULL CTRL] J=0 bit-exact across {reps}/{reps} replicas: {null_bit_exact}", flush=True)

    # Mirror #14 baseline on VAC vs backreacted SAME(kappa=-2.0)
    m14_vac = c12.eval_mirror14_ensemble(N, [r["mat"] for r in vac_runs], eps_in=0.0, eps_floor=0.004, n_cuts=12)

    sweep = {}
    max_phi_diff_all = 0.0
    max_leak_all = 0.0
    max_id_all = 0.0
    m14_same_m2 = None

    for kap in kappas:
        cfg_k = make_cfg(kap, m_mass)
        modes = ("S1", "S2", "SAME", "DIPOLE")
        per_mode = {m: [] for m in modes}
        same_mats = []
        for r in range(reps):
            sd, s32 = seeds_32[r]
            x1, x2 = pairs[r]
            j_map = {
                "S1":     [(amp if i == x1 else 0.0) for i in range(N)],
                "S2":     [(amp if i == x2 else 0.0) for i in range(N)],
                "SAME":   [(amp if (i == x1 or i == x2) else 0.0) for i in range(N)],
                "DIPOLE": [(amp if i == x1 else (-amp if i == x2 else 0.0)) for i in range(N)],
            }
            for md in modes:
                if kap == 0.0:
                    # At kappa=0, geometry is bit-identical to VAC; only field phi differs!
                    res = eval_single_run(N, cfg_k, sd, s32, j_map[md], x1, x2)
                    assert res["mat"] == vac_runs[r]["mat"]
                else:
                    res = eval_single_run(N, cfg_k, sd, s32, j_map[md], x1, x2)
                max_phi_diff_all = max(max_phi_diff_all, res["max_phi_diff"])
                max_leak_all = max(max_leak_all, res["acausal_leak"])
                max_id_all = max(max_id_all, res["max_id_err"])
                per_mode[md].append(res)
                if md == "SAME" and kap == -2.0:
                    same_mats.append(res["mat"])

        if kap == -2.0:
            m14_same_m2 = c12.eval_mirror14_ensemble(N, same_mats, eps_in=0.0, eps_floor=0.004, n_cuts=12)

        # Aggregate paired metrics vs VAC
        entry = {}
        vac_r12_sum = sum(v["tidal"]["n_r12"] for v in vac_runs)
        vac_un_sum = sum(v["tidal"]["n_r1"] + v["tidal"]["n_r2"] + v["tidal"]["n_r12"] for v in vac_runs)
        for md in modes:
            rows = per_mode[md]
            d_mu, d_se = mean_se([x["d_MM"] for x in rows])
            r12_sum = sum(x["tidal"]["n_r12"] for x in rows)
            un_sum = sum(x["tidal"]["n_r1"] + x["tidal"]["n_r2"] + x["tidal"]["n_r12"] for x in rows)
            # Paired differences for R_r12, R_rout, Q2_r12, phi2_r12
            dR12 = [rows[i]["tidal"]["R_r12"] - vac_runs[i]["tidal"]["R_r12"]
                    for i in range(reps) if rows[i]["tidal"]["n_r12"] >= 4 and vac_runs[i]["tidal"]["n_r12"] >= 4]
            dRout = [rows[i]["tidal"]["R_rout"] - vac_runs[i]["tidal"]["R_rout"] for i in range(reps)]
            dQ12 = [rows[i]["tidal"]["Q2_r12"] - vac_runs[i]["tidal"]["Q2_r12"]
                    for i in range(reps) if rows[i]["tidal"]["n_r12"] >= 4 and vac_runs[i]["tidal"]["n_r12"] >= 4]
            p2_12 = [rows[i]["tidal"]["phi2_r12"] for i in range(reps) if rows[i]["tidal"]["n_r12"] >= 1]
            pinch_r12 = sum(1 for x in rows if x["tidal"]["n_r12"] < 5)
            dR12_mu, dR12_se = mean_se(dR12)
            dRout_mu, dRout_se = mean_se(dRout)
            dQ12_mu, dQ12_se = mean_se(dQ12)
            p2_mu, p2_se = mean_se(p2_12)
            entry[md] = {
                "d_MM_mean": round(d_mu, 4), "d_MM_se": round(d_se, 4),
                "mean_n_r12": round(r12_sum / reps, 2),
                "mean_n_union": round(un_sum / reps, 2),
                "r12_ratio_vs_vac": round(r12_sum / max(1, vac_r12_sum), 4),
                "union_ratio_vs_vac": round(un_sum / max(1, vac_un_sum), 4),
                "pinch_r12_count": pinch_r12,
                "phi2_r12_mean": round(p2_mu, 6), "phi2_r12_se": round(p2_se, 6),
                "dVac_R_r12_mean": round(dR12_mu, 4), "dVac_R_r12_se": round(dR12_se, 4),
                "dVac_R_rout_mean": round(dRout_mu, 4), "dVac_R_rout_se": round(dRout_se, 4),
                "dVac_Q2_r12_mean": round(dQ12_mu, 4), "dVac_Q2_r12_se": round(dQ12_se, 4),
                "n_valid_r12_curv": len(dR12),
            }

        # Nonlinear two-source interaction excess: delta_int = n_r12(SAME) - n_r12(S1) - n_r12(S2) + n_r12(VAC)
        d_int_list = [
            per_mode["SAME"][i]["tidal"]["n_r12"]
            - per_mode["S1"][i]["tidal"]["n_r12"]
            - per_mode["S2"][i]["tidal"]["n_r12"]
            + vac_runs[i]["tidal"]["n_r12"]
            for i in range(reps)
        ]
        d_int_mu, d_int_se = mean_se(d_int_list)
        # Constructive vs Dipole ratio in overlap zone R12
        same_vs_dip_vol = entry["SAME"]["mean_n_r12"] / max(1e-6, entry["DIPOLE"]["mean_n_r12"])
        dip_vs_same_phi2 = entry["DIPOLE"]["phi2_r12_mean"] / max(1e-12, entry["SAME"]["phi2_r12_mean"])
        entry["interaction"] = {
            "delta_int_r12_mean": round(d_int_mu, 2),
            "delta_int_r12_se": round(d_int_se, 2),
            "same_over_dipole_r12_vol": round(same_vs_dip_vol, 4),
            "dipole_over_same_phi2_r12": round(dip_vs_same_phi2, 4),
        }
        sweep[f"{kap:+.1f}"] = entry
        print(
            f"  kap={kap:+.1f} | R12_ratio: S1={entry['S1']['r12_ratio_vs_vac']:.2f}x S2={entry['S2']['r12_ratio_vs_vac']:.2f}x "
            f"SAME={entry['SAME']['r12_ratio_vs_vac']:.2f}x DIP={entry['DIPOLE']['r12_ratio_vs_vac']:.2f}x | "
            f"phi2_dip/same={dip_vs_same_phi2:.3f} | d_int={d_int_mu:+.1f}+/-{d_int_se:.1f} | "
            f"dR12(SAME)={entry['SAME']['dVac_R_r12_mean']:+.3f}+/-{entry['SAME']['dVac_R_r12_se']:.3f} "
            f"dRout={entry['SAME']['dVac_R_rout_mean']:+.3f}",
            flush=True,
        )

    return {
        "N": N, "reps": reps, "A": amp, "m_mass": m_mass,
        "runtime_s": round(time.time() - t0, 2),
        "spacelike_pairs": [list(p) for p in pairs],
        "null_j0_bit_exact": null_bit_exact,
        "vac_mean_n_r12": round(sum(v["tidal"]["n_r12"] for v in vac_runs) / reps, 2),
        "vac_mean_n_union": round(sum(v["tidal"]["n_r1"] + v["tidal"]["n_r2"] + v["tidal"]["n_r12"] for v in vac_runs) / reps, 2),
        "max_online_offline_phi_diff": max_phi_diff_all,
        "max_acausal_leak": max_leak_all,
        "max_carre_id_err": max_id_all,
        "mirror14_vac": m14_vac,
        "mirror14_same_k_m2": m14_same_m2,
        "sweep": sweep,
    }


def run_block_c2(reps: int = 4, N: int = 1024) -> dict:
    t0 = time.time()
    print(f"\n=== Block C2: Beyond-Halo Multi-Hop Propagation & Tidal Shear Q2 (N={N}, {reps} paired reps) ===", flush=True)
    seed_base = 1280000
    x0 = 16
    m_mass = 0.5
    zero_J = [0.0] * N

    seeds_32 = []
    vac_runs = []
    vac_m9 = []
    for r in range(reps):
        sd = seed_base + r * 97
        s32 = c12.gen_mink(4, 32, random.Random(sd + 777))
        seeds_32.append((sd, s32))
        rv = eval_single_run(N, make_cfg(0.0, m_mass), sd, s32, zero_J, x0, -1)
        vac_runs.append(rv)
        vac_m9.append(c12.eval_mirror9_c10_single(N, rv["mat"], 0.0, sd + 3001))

    sweeps = {}
    max_leak = 0.0
    max_diff = 0.0
    for amp_tag, amp in [("A4_pert", 4.0), ("A8_mod", 8.0)]:
        src_J = [(amp if i == x0 else 0.0) for i in range(N)]
        k_res = {}
        print(f"  --- {amp_tag} (A={amp}) ---", flush=True)
        for kap in (-2.0, -1.0, 0.0, 1.0, 2.0):
            cfg_k = make_cfg(kap, m_mass)
            rows = []
            m9_rows = []
            for r in range(reps):
                sd, s32 = seeds_32[r]
                res = eval_single_run(N, cfg_k, sd, s32, src_J, x0, -1)
                max_leak = max(max_leak, res["acausal_leak"])
                max_diff = max(max_diff, res["max_phi_diff"])
                rows.append(res)
                m9_rows.append(vac_m9[r] if kap == 0.0 else c12.eval_mirror9_c10_single(N, res["mat"], 0.0, sd + 3001))

            vac_L1 = sum(v["tidal"]["n_L1"] for v in vac_runs)
            vac_B2 = sum(v["tidal"]["n_B2"] for v in vac_runs)
            cur_L1 = sum(x["tidal"]["n_L1"] for x in rows)
            cur_B2 = sum(x["tidal"]["n_B2"] for x in rows)

            dR_L1 = [rows[i]["tidal"]["R_L1"] - vac_runs[i]["tidal"]["R_L1"] for i in range(reps) if rows[i]["tidal"]["n_L1"] >= 3]
            dR_B2 = [rows[i]["tidal"]["R_B2"] - vac_runs[i]["tidal"]["R_B2"] for i in range(reps) if rows[i]["tidal"]["n_B2"] >= 5]
            dR_out = [rows[i]["tidal"]["R_rout"] - vac_runs[i]["tidal"]["R_rout"] for i in range(reps)]
            dQ_L1 = [rows[i]["tidal"]["Q2_L1"] - vac_runs[i]["tidal"]["Q2_L1"] for i in range(reps) if rows[i]["tidal"]["nq_L1"] >= 3]
            dQ_B2 = [rows[i]["tidal"]["Q2_B2"] - vac_runs[i]["tidal"]["Q2_B2"] for i in range(reps) if rows[i]["tidal"]["nq_B2"] >= 5]
            dQ_out = [rows[i]["tidal"]["Q2_rout"] - vac_runs[i]["tidal"]["Q2_rout"] for i in range(reps)]
            dqR = [m9_rows[i]["quad_cancel_ratio"] - vac_m9[i]["quad_cancel_ratio"] for i in range(reps)]
            dQ2m = [m9_rows[i]["Q2_matched"] - vac_m9[i]["Q2_matched"] for i in range(reps)]

            dR_L1_m, dR_L1_s = mean_se(dR_L1)
            dR_B2_m, dR_B2_s = mean_se(dR_B2)
            dR_out_m, dR_out_s = mean_se(dR_out)
            dQ_L1_m, dQ_L1_s = mean_se(dQ_L1)
            dQ_B2_m, dQ_B2_s = mean_se(dQ_B2)
            dQ_out_m, dQ_out_s = mean_se(dQ_out)
            dqR_m, dqR_s = mean_se(dqR)
            dQ2m_m, dQ2m_s = mean_se(dQ2m)
            d_mu, _ = mean_se([x["d_MM"] for x in rows])

            k_res[f"{kap:+.1f}"] = {
                "d_MM_mean": round(d_mu, 4),
                "mean_n_L1": round(cur_L1 / reps, 2),
                "mean_n_B2": round(cur_B2 / reps, 2),
                "L1_ratio_vs_vac": round(cur_L1 / max(1, vac_L1), 4),
                "B2_ratio_vs_vac": round(cur_B2 / max(1, vac_B2), 4),
                "cone_ratio_vs_vac": round((cur_L1 + cur_B2) / max(1, vac_L1 + vac_B2), 4),
                "dVac_R_L1_mean": round(dR_L1_m, 4), "dVac_R_L1_se": round(dR_L1_s, 4),
                "dVac_R_B2_mean": round(dR_B2_m, 4), "dVac_R_B2_se": round(dR_B2_s, 4),
                "dVac_R_out_mean": round(dR_out_m, 4), "dVac_R_out_se": round(dR_out_s, 4),
                "dVac_Q2_L1_mean": round(dQ_L1_m, 5), "dVac_Q2_L1_se": round(dQ_L1_s, 5),
                "dVac_Q2_B2_mean": round(dQ_B2_m, 5), "dVac_Q2_B2_se": round(dQ_B2_s, 5),
                "dVac_Q2_out_mean": round(dQ_out_m, 5), "dVac_Q2_out_se": round(dQ_out_s, 5),
                "dVac_m9_qR_mean": round(dqR_m, 5), "dVac_m9_qR_se": round(dqR_s, 5),
                "dVac_m9_Q2m_mean": round(dQ2m_m, 5), "dVac_m9_Q2m_se": round(dQ2m_s, 5),
            }
            print(
                f"    kap={kap:+.1f} | d={d_mu:.3f} | L1={cur_L1/max(1,vac_L1):.2f}x B>=2={cur_B2/max(1,vac_B2):.2f}x | "
                f"dR(L1)={dR_L1_m:+.3f}+/-{dR_L1_s:.3f} dR(B>=2)={dR_B2_m:+.3f}+/-{dR_B2_s:.3f} dR(out)={dR_out_m:+.3f} | "
                f"dQ2(B>=2)={dQ_B2_m:+.4f}+/-{dQ_B2_s:.4f} dQ2(out)={dQ_out_m:+.4f}",
                flush=True,
            )
        sweeps[amp_tag] = k_res

    return {
        "N": N, "reps": reps, "x0": x0, "m_mass": m_mass,
        "runtime_s": round(time.time() - t0, 2),
        "vac_mean_n_L1": round(sum(v["tidal"]["n_L1"] for v in vac_runs) / reps, 2),
        "vac_mean_n_B2": round(sum(v["tidal"]["n_B2"] for v in vac_runs) / reps, 2),
        "max_online_offline_phi_diff": max_diff,
        "max_acausal_leak": max_leak,
        "sweeps": sweeps,
    }


def main():
    global SCOV_LO_FRAC, SCOV_HI_FRAC, SCOV_LO_CAP, SCOV_HI_CAP
    ap = argparse.ArgumentParser()
    ap.add_argument("--lo-frac", type=float, default=SCOV_LO_FRAC)
    ap.add_argument("--hi-frac", type=float, default=SCOV_HI_FRAC)
    ap.add_argument("--lo-cap", type=int, default=SCOV_LO_CAP)
    ap.add_argument("--hi-cap", type=int, default=SCOV_HI_CAP)
    args = ap.parse_args()
    SCOV_LO_FRAC, SCOV_HI_FRAC, SCOV_LO_CAP, SCOV_HI_CAP = args.lo_frac, args.hi_frac, args.lo_cap, args.hi_cap

    t0 = time.time()
    out_path = os.path.join(C12_DIR, "c12c_twosource_and_tidal_20261227.json")
    b_c1 = run_block_c1(reps=8, N=512, amp=10.0)
    b_c2 = run_block_c2(reps=4, N=1024)
    payload = {
        "track": "C-12C",
        "title": "Two-Source Retarded Johnston Matter Interference, Beyond-Halo Multi-Hop Propagation & Exterior Quadrupole Tidal Shear",
        "scov_params": {
            "lo_frac": SCOV_LO_FRAC, "hi_frac": SCOV_HI_FRAC,
            "lo_cap": SCOV_LO_CAP, "hi_cap": SCOV_HI_CAP,
        },
        "runtime_s": round(time.time() - t0, 2),
        "block_c1_twosource_n512": b_c1,
        "block_c2_beyond_halo_tidal_n1024": b_c2,
    }
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B, {time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
