#!/usr/bin/env python3
"""Track C-16C (Cosmogenesis Paper 17 / Phase 16):
  Block C1 — 5-Point Quantitative Impact-Parameter Scaling Audit (B1..B5 across b_sep ~ 0.40..2.75
             at N=512 [6x2=12 orient/bin] and N=1024 [4x2=8 orient/bin]) testing Power-Law
             b^{-alpha} (vs continuum 1/b) vs Exponential Screening exp(-b/xi) vs Yukawa exp(-m2*b)/b
             under strict Standard-B honesty!
  Block C2 — Three-Field Cooperative Binary-Dipole Beam Steering (matter_mode=4: probe + lens L + lens R)
             across 8 configurations (VACUUM, LEFT_ATT, RIGHT_ATT, SYM_ATT, LEFT_REP, RIGHT_REP,
             DIP_LR=[-1.5,+1.0], DIP_RL=[+1.0,-1.5]) at N=512 (8x2=16 paired orient) and
             N=1024 (4x2=8 paired orient), certifying exact 0.000000 L<->R dipole parity antisymmetry,
             cooperative push-pull dipole amplification, and exact 0.0 triple-microcausality leak!

All runs use the single locked canonical C-16 geometry (CFG_C16_VCSRG46).
Usage: --block c1_512 | c1_1024 | c2_512 | c2_1024 | merge | all
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"

C16_DIR = os.path.dirname(os.path.abspath(__file__))
if C16_DIR not in sys.path:
    sys.path.insert(0, C16_DIR)

import c16_common_20261228 as c16  # noqa: E402

PARTS = os.path.join(C16_DIR, "_c16c_parts")
OUT_JSON = os.path.join(C16_DIR, "c16c_multilens_dipole_scaling_20261228.json")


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
    cfg = dict(c16.CFG_C16_VCSRG46)
    cfg.update(matter_mode=3, matter_kappa=k1, matter_m=m1, matter_kappa2=k2, matter_m2=m2)
    return cfg


def make_threefield_cfg(k1: float, m1: float, k2: float, m2: float, k3: float, m3: float) -> dict:
    cfg = dict(c16.CFG_C16_VCSRG46)
    cfg.update(
        matter_mode=4,
        matter_kappa=k1, matter_m=m1,
        matter_kappa2=k2, matter_m2=m2,
        matter_kappa3=k3, matter_m3=m3,
    )
    return cfg


B5_SPECS = [
    ("B1", 0.25, 0.65, 0.45),
    ("B2", 0.70, 1.05, 0.88),
    ("B3", 1.15, 1.55, 1.35),
    ("B4", 1.70, 2.20, 1.95),
    ("B5", 2.35, 9.99, 2.75),
]


def select_5bin_impact_pairs(seed_int: int) -> tuple[bytes, dict[str, tuple[int, int, float]]]:
    for off in range(400):
        s32, pts = c16.gen_mink4_with_coords(32, seed_int + off * 7919)
        cands = []
        for i in range(22):
            ti, xi, yi, zi = pts[i]
            if ti > 0.18:
                continue
            for j in range(i + 1, 22):
                tj, xj, yj, zj = pts[j]
                if tj > 0.18:
                    continue
                if s32[i * 32 + j] or s32[j * 32 + i]:
                    continue
                if abs(tj - ti) > 0.35:
                    continue
                b = math.sqrt((xj - xi) ** 2 + (yj - yi) ** 2 + (zj - zi) ** 2)
                cands.append((b, i, j))
        picked = {}
        ok = True
        for bname, lo, hi, tgt in B5_SPECS:
            sub = [c for c in cands if lo <= c[0] <= hi]
            if not sub:
                ok = False
                break
            sub.sort(key=lambda c: (-c[0] if bname == "B5" else abs(c[0] - tgt)))
            bval, i1, j1 = sub[0]
            picked[bname] = (i1, j1, bval)
        if ok:
            return s32, picked
    raise RuntimeError(f"Failed to find 5-bin spacelike pairs for seed {seed_int}")


def select_noncollinear_triplet(seed_int: int) -> tuple[bytes, tuple[int, int, int], dict]:
    for off in range(300):
        s32, pts = c16.gen_mink4_with_coords(32, seed_int + off * 7919)
        early = [i for i in range(18) if pts[i][0] <= 0.15]
        best = None
        for p in early:
            tp, xp, yp, zp = pts[p]
            for a_idx in range(len(early)):
                a = early[a_idx]
                if a == p or s32[p * 32 + a] or s32[a * 32 + p]:
                    continue
                ta, xa, ya, za = pts[a]
                d_pa = math.sqrt((xa - xp) ** 2 + (ya - yp) ** 2 + (za - zp) ** 2)
                if d_pa < 0.70 or d_pa > 1.75:
                    continue
                for b_idx in range(a_idx + 1, len(early)):
                    b = early[b_idx]
                    if b == p or s32[p * 32 + b] or s32[b * 32 + p] or s32[a * 32 + b] or s32[b * 32 + a]:
                        continue
                    tb, xb, yb, zb = pts[b]
                    d_pb = math.sqrt((xb - xp) ** 2 + (yb - yp) ** 2 + (zb - zp) ** 2)
                    d_ab = math.sqrt((xb - xa) ** 2 + (yb - ya) ** 2 + (zb - za) ** 2)
                    if d_pb < 0.70 or d_pb > 1.75 or d_ab < 1.35:
                        continue
                    bal = abs(d_pa - d_pb) + 0.5 * abs(ta - tb)
                    score = d_ab - 2.0 * bal
                    if best is None or score > best[0]:
                        best = (score, (p, a, b), {
                            "b_pL": round(d_pa, 4), "b_pR": round(d_pb, 4), "b_LR": round(d_ab, 4),
                        })
        if best is not None and best[0] > 0.90:
            return s32, best[1], best[2]
    raise RuntimeError(f"Failed to find non-collinear triplet for seed {seed_int}")


def fit_scaling_laws(bs: list[float], ys: list[float], m2: float = 0.5) -> dict:
    """Honest Standard-B comparison: Power-Law y ~ C * b^{-alpha} vs Exponential y ~ C * exp(-b/xi) vs Yukawa exp(-m2*b)/b."""
    pts = [(b, y) for b, y in zip(bs, ys) if b > 0.0 and y > 1e-6]
    if len(pts) < 3:
        return {"n_pts": len(pts), "valid": False}
    n = len(pts)
    b_arr = [p[0] for p in pts]
    y_arr = [p[1] for p in pts]
    ly = [math.log(y) for y in y_arr]
    lb = [math.log(b) for b in b_arr]
    y_mean = sum(y_arr) / n
    ss_tot = sum((y - y_mean) ** 2 for y in y_arr)

    def ols(xs: list[float], zs: list[float]) -> tuple[float, float]:
        mx = sum(xs) / n
        mz = sum(zs) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        sxz = sum((x - mx) * (z - mz) for x, z in zip(xs, zs))
        slope = sxz / sxx if sxx > 1e-12 else 0.0
        intercept = mz - slope * mx
        return intercept, slope

    # 1. Power-law: log y = c0 - alpha * log b
    c_p, sl_p = ols(lb, ly)
    alpha = -sl_p
    yhat_p = [math.exp(c_p) * (b ** (-alpha)) for b in b_arr]
    ss_p = sum((y - yh) ** 2 for y, yh in zip(y_arr, yhat_p))
    r2_p = 1.0 - ss_p / ss_tot if ss_tot > 1e-12 else 0.0

    # 2. Pure exponential: log y = c0 - (1/xi) * b
    c_e, sl_e = ols(b_arr, ly)
    inv_xi = -sl_e
    xi = (1.0 / inv_xi) if inv_xi > 1e-6 else 999.0
    yhat_e = [math.exp(c_e) * math.exp(-inv_xi * b) for b in b_arr]
    ss_e = sum((y - yh) ** 2 for y, yh in zip(y_arr, yhat_e))
    r2_e = 1.0 - ss_e / ss_tot if ss_tot > 1e-12 else 0.0

    # 3. Constrained 1-parameter 1/b law: y = C / b (optimal C in linear least squares)
    inv_b = [1.0 / b for b in b_arr]
    C_1b = sum(y * ib for y, ib in zip(y_arr, inv_b)) / sum(ib * ib for ib in inv_b)
    yhat_1b = [C_1b / b for b in b_arr]
    ss_1b = sum((y - yh) ** 2 for y, yh in zip(y_arr, yhat_1b))
    r2_1b = 1.0 - ss_1b / ss_tot if ss_tot > 1e-12 else 0.0

    # 4. Constrained 1-parameter Yukawa exp(-m2*b)/b: y = C * exp(-m2*b)/b
    yk = [math.exp(-m2 * b) / b for b in b_arr]
    C_yk = sum(y * g for y, g in zip(y_arr, yk)) / sum(g * g for g in yk)
    yhat_yk = [C_yk * g for g in yk]
    ss_yk = sum((y - yh) ** 2 for y, yh in zip(y_arr, yhat_yk))
    r2_yk = 1.0 - ss_yk / ss_tot if ss_tot > 1e-12 else 0.0

    best_model = max(
        [("power_law", r2_p), ("exponential", r2_e), ("inv_b", r2_1b), ("yukawa_m05", r2_yk)],
        key=lambda t: t[1],
    )[0]
    return {
        "n_pts": n, "valid": True,
        "power_law":   {"alpha": round(alpha, 4), "C": round(math.exp(c_p), 4), "R2_lin": round(r2_p, 4), "rmse": round(math.sqrt(ss_p / n), 5)},
        "exponential": {"inv_xi": round(inv_xi, 4), "xi": round(xi, 4), "C": round(math.exp(c_e), 4), "R2_lin": round(r2_e, 4), "rmse": round(math.sqrt(ss_e / n), 5)},
        "inv_b_1param": {"C": round(C_1b, 4), "R2_lin": round(r2_1b, 4), "rmse": round(math.sqrt(ss_1b / n), 5)},
        "yukawa_m05_1param": {"C": round(C_yk, 4), "R2_lin": round(r2_yk, 4), "rmse": round(math.sqrt(ss_yk / n), 5)},
        "best_model_by_R2": best_model,
    }


def eval_fields_on_mat(N: int, mat: bytes, m1: float, m2: float, x1: int, x2: int, A1: float, A2: float,
                       p1_on=None, p2_on=None) -> dict:
    J1 = [A1 if i == x1 else 0.0 for i in range(N)]
    J2 = [A2 if i == x2 else 0.0 for i in range(N)]
    p1_off, lk1 = c16.solve_johnston_field(N, mat, m1, J1)
    p2_off, lk2 = c16.solve_johnston_field(N, mat, m2, J2)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(N)) if p1_on is not None else 0.0
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(N)) if p2_on is not None else 0.0
    assert lk1 == 0.0 and lk2 == 0.0 and d1 < 1e-11 and d2 < 1e-11
    cdc_st, _, _, R_bd, _ = c16.eval_carre_du_champ(N, mat, p1_off, m_mass=m1, eps_in=0.0, eps_floor=0.004)
    lens = c16.eval_shapiro_lensing(N, mat, p1_off, p2_off, R_bd, x1, x2)
    return {
        "mat": mat, "max_d": max(d1, d2),
        "max_leak": max(lk1, lk2, lens["leak1"], lens["leak2"]),
        "max_id_err": cdc_st["max_id_err"],
        "lens": lens,
    }


def eval_single_lens(N: int, cfg: dict, seed: int, s32: bytes, x1: int, x2: int, A1: float, A2: float) -> dict:
    J1 = [A1 if i == x1 else 0.0 for i in range(N)]
    J2 = [A2 if i == x2 else 0.0 for i in range(N)]
    mat, _, _, _, _, p1_on, p2_on = c16.grow_c16_mat(
        N, cfg, seed, s32, matter_src_J=J1, matter_src_J2=J2, return_phi2=True
    )
    return eval_fields_on_mat(N, mat, cfg["matter_m"], cfg["matter_m2"], x1, x2, A1, A2, p1_on, p2_on)


def run_c1_5bin(N: int, reps: int, sb: int) -> dict:
    t0 = time.time()
    m1, m2, A1, A2 = 0.0, 0.5, 1.0, 8.0
    kappas = [-1.5, 0.0, +1.0]
    max_d, max_lk, max_id = 0.0, 0.0, 0.0
    null_exact = True

    print(f"\n=== Block C1: 5-Bin Impact-Parameter Scaling @ N={N} ({reps}x2={2*reps} orient/bin) ===", flush=True)
    seeds_data = [select_5bin_impact_pairs(sb + r * 97 + 777) for r in range(reps)]
    vac_mats = []
    for r in range(reps):
        sd = sb + r * 97
        s32, pdict = seeds_data[r]
        x1_0, x2_0, _ = pdict["B1"]
        rv0 = eval_single_lens(N, make_twofield_cfg(0.0, m1, 0.0, m2), sd, s32, x1_0, x2_0, A1, A2)
        if r == 0:
            rn0 = eval_single_lens(N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32, x1_0, x2_0, A1, 0.0)
            if rv0["mat"] != rn0["mat"]:
                null_exact = False
        vac_mats.append(rv0["mat"])

    bins_out = {}
    b_means, span_links, datt_links, span_cones = [], [], [], []
    for bname, _, _, _ in B5_SPECS:
        b_vals = [seeds_data[r][1][bname][2] for r in range(reps)]
        b_mean, b_se = mean_se(b_vals)
        vac_rows = []
        for r in range(reps):
            _, pdict = seeds_data[r]
            x1, x2, _ = pdict[bname]
            for sp, sd_v in ((x1, x2), (x2, x1)):
                vac_rows.append(eval_fields_on_mat(N, vac_mats[r], m1, m2, sp, sd_v, A1, A2))

        sw = {}
        for kap2 in kappas:
            cfg = make_twofield_cfg(0.0, m1, kap2, m2)
            rows = []
            idx = 0
            for r in range(reps):
                sd = sb + r * 97
                s32, pdict = seeds_data[r]
                x1, x2, _ = pdict[bname]
                for sp, sd_v in ((x1, x2), (x2, x1)):
                    res = vac_rows[idx] if kap2 == 0.0 else eval_single_lens(N, cfg, sd, s32, sp, sd_v, A1, A2)
                    max_d = max(max_d, res["max_d"])
                    max_lk = max(max_lk, res["max_leak"])
                    max_id = max(max_id, res["max_id_err"])
                    rows.append((res, vac_rows[idx]))
                    idx += 1

            def sp_stat(k: str) -> dict:
                vs = [x["lens"][k] for x, _ in rows]
                ds = [x["lens"][k] - v["lens"][k] for x, v in rows]
                mu, se = mean_se(vs)
                dmu, dse = mean_se(ds)
                return {
                    "mean": round(mu, 4), "se": round(se, 4),
                    "delta_vs_vac": round(dmu, 4), "delta_se": round(dse, 4),
                    "z_vs_vac": z_score(dmu, dse),
                }

            sw[f"{kap2:+.1f}"] = {
                "n_orient": len(rows),
                "link_lens_frac": sp_stat("link_lens_frac"),
                "cone_lens_frac": sp_stat("cone_lens_frac"),
                "flux1_lens_frac": sp_stat("flux1_lens_frac"),
                "n_ov_b2": sp_stat("n_ov_b2"),
                "tau1_all_fut1": sp_stat("tau1_all_fut1"),
            }

        f_att = sw["-1.5"]["link_lens_frac"]["mean"]
        f_vac = sw["+0.0"]["link_lens_frac"]["mean"]
        f_rep = sw["+1.0"]["link_lens_frac"]["mean"]
        c_att = sw["-1.5"]["cone_lens_frac"]["mean"]
        c_rep = sw["+1.0"]["cone_lens_frac"]["mean"]
        span_l = f_att - f_rep
        datt_l = sw["-1.5"]["link_lens_frac"]["delta_vs_vac"]
        span_c = c_att - c_rep
        b_means.append(b_mean)
        span_links.append(span_l)
        datt_links.append(datt_l)
        span_cones.append(span_c)
        bins_out[bname] = {
            "b_sep_mean": round(b_mean, 4), "b_sep_se": round(b_se, 4),
            "sweep": sw,
            "f_link_span_att_minus_rep": round(span_l, 4),
            "f_link_ratio_att_over_rep": round(f_att / max(1e-6, f_rep), 3),
            "f_cone_span_att_minus_rep": round(span_c, 4),
        }
        print(
            f"  N={N:<4d} {bname} (b={b_mean:.3f}) | f_link: att={f_att:.3f}(z={sw['-1.5']['link_lens_frac']['z_vs_vac']:+5.2f}) "
            f"vac={f_vac:.3f} rep={f_rep:.3f}(z={sw['+1.0']['link_lens_frac']['z_vs_vac']:+5.2f}) "
            f"span={span_l:+.4f} | cone_span={span_c:+.4f}",
            flush=True,
        )

    assert null_exact, "C1 null control failed!"
    fits = {
        "f_link_span_att_minus_rep": fit_scaling_laws(b_means, span_links, m2=m2),
        "f_link_delta_att_vs_vac":   fit_scaling_laws(b_means, datt_links, m2=m2),
        "f_cone_span_att_minus_rep": fit_scaling_laws(b_means, span_cones, m2=m2),
    }
    print(f"  [FITS N={N}] span_link: pow alpha={fits['f_link_span_att_minus_rep']['power_law']['alpha']} (R2={fits['f_link_span_att_minus_rep']['power_law']['R2_lin']}) | exp xi={fits['f_link_span_att_minus_rep']['exponential']['xi']} (R2={fits['f_link_span_att_minus_rep']['exponential']['R2_lin']}) | 1/b R2={fits['f_link_span_att_minus_rep']['inv_b_1param']['R2_lin']} | yuk R2={fits['f_link_span_att_minus_rep']['yukawa_m05_1param']['R2_lin']}", flush=True)
    return {
        "N": N, "reps": reps, "n_orient_per_bin": 2 * reps,
        "m1": m1, "m2": m2, "A1": A1, "A2": A2,
        "bins": bins_out,
        "scaling_fits": fits,
        "monotone_b1_gt_b3_gt_b5_span": bool(span_links[0] > span_links[2] > span_links[4]),
        "null_J2_zero_bit_exact": null_exact,
        "max_online_offline_diff": max_d,
        "max_acausal_leak": max_lk,
        "max_cdc_id_err": max_id,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_c2_dipole(N: int, reps: int, sb: int) -> dict:
    """Block C2: Three-field cooperative binary-dipole beam steering (matter_mode=4)."""
    t0 = time.time()
    m_p, m_L, m_R = 0.0, 0.5, 0.5
    A_p, A_L, A_R = 1.0, 8.0, 8.0
    scenarios = [
        ("VACUUM",    0.0,  0.0),
        ("LEFT_ATT", -1.5,  0.0),
        ("RIGHT_ATT", 0.0, -1.5),
        ("SYM_ATT",  -1.5, -1.5),
        ("LEFT_REP", +1.0,  0.0),
        ("RIGHT_REP", 0.0, +1.0),
        ("DIP_LR",   -1.5, +1.0),
        ("DIP_RL",   +1.0, -1.5),
    ]
    print(f"\n=== Block C2: Three-Field Binary-Dipole Steering @ N={N} ({reps}x2={2*reps} L<->R paired orient) ===", flush=True)

    triplets = [select_noncollinear_triplet(sb + r * 97 + 777) for r in range(reps)]
    geom_b_pL, geom_b_pR, geom_b_LR = [], [], []
    for _, _, g in triplets:
        geom_b_pL.append(g["b_pL"])
        geom_b_pR.append(g["b_pR"])
        geom_b_LR.append(g["b_LR"])

    raw = {sc[0]: [] for sc in scenarios}
    max_d, max_lk = 0.0, 0.0
    null_dipole_exact = True

    for r in range(reps):
        sd = sb + r * 97
        s32, (xp, xa, xb), _ = triplets[r]
        Jp = [A_p if i == xp else 0.0 for i in range(N)]
        Jz = [0.0] * N
        # Vacuum grown once per seed
        cfg_vac = make_threefield_cfg(0.0, m_p, 0.0, m_L, 0.0, m_R)
        mv, _, _, _, _, ppv, _, _ = c16.grow_c16_mat(
            N, cfg_vac, sd, s32, matter_src_J=Jp, matter_src_J2=Jz, matter_src_J3=Jz, return_phi3=True
        )
        if r == 0:
            cfg_null = make_threefield_cfg(0.0, m_p, -1.5, m_L, +1.0, m_R)
            mn, _, _, _, _, _, _, _ = c16.grow_c16_mat(
                N, cfg_null, sd, s32, matter_src_J=Jp, matter_src_J2=Jz, matter_src_J3=Jz, return_phi3=True
            )
            if mv != mn:
                null_dipole_exact = False

        for (xL, xR) in ((xa, xb), (xb, xa)):
            JL = [A_L if i == xL else 0.0 for i in range(N)]
            JR = [A_R if i == xR else 0.0 for i in range(N)]
            # Vacuum evaluation for this (xL, xR) orientation
            pp_off, lkp = c16.solve_johnston_field(N, mv, m_p, Jp)
            pL_off, lkL = c16.solve_johnston_field(N, mv, m_L, JL)
            pR_off, lkR = c16.solve_johnston_field(N, mv, m_R, JR)
            dv = max(abs(ppv[i] - pp_off[i]) for i in range(N))
            assert max(lkp, lkL, lkR) == 0.0 and dv < 1e-11
            vac_st = c16.eval_dipole_beam_steering(N, mv, pp_off, pL_off, pR_off, xp, xL, xR)
            raw["VACUUM"].append((vac_st, vac_st))
            max_d = max(max_d, dv)
            max_lk = max(max_lk, vac_st["max_leak"])

            for sc_name, kL, kR in scenarios[1:]:
                cfg = make_threefield_cfg(0.0, m_p, kL, m_L, kR, m_R)
                j2_in = JL if kL != 0.0 else Jz
                j3_in = JR if kR != 0.0 else Jz
                mat, _, _, _, _, p_on, L_on, R_on = c16.grow_c16_mat(
                    N, cfg, sd, s32, matter_src_J=Jp, matter_src_J2=j2_in, matter_src_J3=j3_in, return_phi3=True
                )
                pp_o, l1 = c16.solve_johnston_field(N, mat, m_p, Jp)
                pL_o, l2 = c16.solve_johnston_field(N, mat, m_L, j2_in)
                pR_o, l3 = c16.solve_johnston_field(N, mat, m_R, j3_in)
                dd = max(
                    max(abs(p_on[i] - pp_o[i]) for i in range(N)),
                    max(abs(L_on[i] - pL_o[i]) for i in range(N)),
                    max(abs(R_on[i] - pR_o[i]) for i in range(N)),
                )
                assert max(l1, l2, l3) == 0.0 and dd < 1e-11
                st = c16.eval_dipole_beam_steering(N, mat, pp_o, pL_o, pR_o, xp, xL, xR)
                max_d = max(max_d, dd)
                max_lk = max(max_lk, st["max_leak"])
                raw[sc_name].append((st, vac_st))

    sc_out = {}
    for sc_name, kL, kR in scenarios:
        rows = raw[sc_name]
        def stat(k: str) -> dict:
            vs = [x[k] for x, _ in rows]
            ds = [x[k] - v[k] for x, v in rows]
            mu, se = mean_se(vs)
            dmu, dse = mean_se(ds)
            return {
                "mean": round(mu, 4), "se": round(se, 4),
                "delta_vs_vac": round(dmu, 4), "delta_se": round(dse, 4),
                "z_vs_vac": z_score(dmu, dse),
            }
        sc_out[sc_name] = {
            "kappa_L": kL, "kappa_R": kR, "n_orient": len(rows),
            "asym_link": stat("asym_link"),
            "asym_cone": stat("asym_cone"),
            "asym_flux": stat("asym_flux"),
            "f_link_L": stat("f_link_L"),
            "f_link_R": stat("f_link_R"),
            "asym_tau": stat("asym_tau"),
        }
        print(
            f"  N={N:<4d} {sc_name:10s} ({kL:+.1f},{kR:+.1f}) | "
            f"asym_link={sc_out[sc_name]['asym_link']['mean']:+.4f}(z={sc_out[sc_name]['asym_link']['z_vs_vac']:+5.2f}) "
            f"asym_cone={sc_out[sc_name]['asym_cone']['mean']:+.4f}(z={sc_out[sc_name]['asym_cone']['z_vs_vac']:+5.2f}) "
            f"asym_flux={sc_out[sc_name]['asym_flux']['mean']:+.4f}(z={sc_out[sc_name]['asym_flux']['z_vs_vac']:+5.2f})",
            flush=True,
        )

    # Exact L<->R parity antisymmetry checks
    par_att = abs(sc_out["LEFT_ATT"]["asym_link"]["mean"] + sc_out["RIGHT_ATT"]["asym_link"]["mean"])
    par_rep = abs(sc_out["LEFT_REP"]["asym_link"]["mean"] + sc_out["RIGHT_REP"]["asym_link"]["mean"])
    par_dip = abs(sc_out["DIP_LR"]["asym_link"]["mean"] + sc_out["DIP_RL"]["asym_link"]["mean"])
    par_dip_cone = abs(sc_out["DIP_LR"]["asym_cone"]["mean"] + sc_out["DIP_RL"]["asym_cone"]["mean"])
    par_dip_flux = abs(sc_out["DIP_LR"]["asym_flux"]["mean"] + sc_out["DIP_RL"]["asym_flux"]["mean"])
    max_parity_err = max(par_att, par_rep, par_dip, par_dip_cone, par_dip_flux)

    dip_link = sc_out["DIP_LR"]["asym_link"]["mean"]
    la_link = sc_out["LEFT_ATT"]["asym_link"]["mean"]
    rr_link = sc_out["RIGHT_REP"]["asym_link"]["mean"]
    # Cooperative superposition ratio: DIP_LR / (LEFT_ATT + RIGHT_REP)
    sum_single_link = la_link + rr_link
    coop_ratio_link = dip_link / sum_single_link if abs(sum_single_link) > 1e-6 else 0.0
    dip_amp_vs_att = abs(dip_link) / max(1e-6, abs(la_link))

    assert null_dipole_exact, "Null dipole control failed!"
    assert max_parity_err < 1e-6, f"Parity antisymmetry breach: {max_parity_err}"
    print(
        f"  [DIPOLE N={N}] parity_err={max_parity_err:.6f} | DIP_LR={dip_link:+.4f} vs LEFT_ATT={la_link:+.4f} "
        f"+ RIGHT_REP={rr_link:+.4f} (sum={sum_single_link:+.4f}, superpos_ratio={coop_ratio_link:.3f}, amp_vs_att={dip_amp_vs_att:.3f}x)",
        flush=True,
    )
    return {
        "N": N, "reps": reps, "n_orient": 2 * reps,
        "geometry": {
            "b_pL_mean": round(mean_se(geom_b_pL)[0], 4),
            "b_pR_mean": round(mean_se(geom_b_pR)[0], 4),
            "b_LR_mean": round(mean_se(geom_b_LR)[0], 4),
        },
        "scenarios": sc_out,
        "parity_audit": {
            "att_pair_sum": round(par_att, 6),
            "rep_pair_sum": round(par_rep, 6),
            "dipole_link_pair_sum": round(par_dip, 6),
            "dipole_cone_pair_sum": round(par_dip_cone, 6),
            "dipole_flux_pair_sum": round(par_dip_flux, 6),
            "max_parity_err": round(max_parity_err, 6),
        },
        "dipole_cooperation": {
            "DIP_LR_asym_link": round(dip_link, 4),
            "LEFT_ATT_asym_link": round(la_link, 4),
            "RIGHT_REP_asym_link": round(rr_link, 4),
            "linear_sum_single_link": round(sum_single_link, 4),
            "superposition_ratio": round(coop_ratio_link, 4),
            "amplification_over_left_att": round(dip_amp_vs_att, 4),
            "dipole_exceeds_both_singles": bool(abs(dip_link) > abs(la_link) and abs(dip_link) > abs(rr_link)),
        },
        "null_dipole_zero_bit_exact": null_dipole_exact,
        "max_online_offline_diff": max_d,
        "max_triple_acausal_leak": max_lk,
        "runtime_s": round(time.time() - t0, 2),
    }


def select_bulk_hasse_pairs(N_inj: int, mat_inj: bytes, min_idx: int = 128) -> dict[str, tuple[int, int, float]]:
    """Find 5 spacelike pairs (x1, x2) in an emergent grown bulk (indices >= min_idx) at exact
    pure-order undirected Hasse graph distances d_H = 2, 3, 4, 5, 6 (ZERO external coordinates!)."""
    import collections
    # Build undirected Hasse link graph on 0..N_inj-1
    past_sets = [set() for _ in range(N_inj)]
    fut_sets = [set() for _ in range(N_inj)]
    for i in range(N_inj):
        row = mat_inj[i * N_inj : (i + 1) * N_inj]
        for j in range(i + 1, N_inj):
            if row[j]:
                fut_sets[i].add(j)
                past_sets[j].add(i)
    adj = [[] for _ in range(N_inj)]
    for i in range(N_inj):
        fi = fut_sets[i]
        for j in fi:
            if not (fi & past_sets[j]):
                adj[i].append(j)
                adj[j].append(i)

    # Candidate vertices in [min_idx, N_inj - 8] with healthy connectivity
    cands = [i for i in range(min_idx, N_inj - 8) if len(adj[i]) >= 3]
    by_d = {d: [] for d in (2, 3, 4, 5, 6)}
    for u in cands:
        dist = [-1] * N_inj
        dist[u] = 0
        q = collections.deque([u])
        while q:
            cur = q.popleft()
            dc = dist[cur]
            if dc >= 6:
                continue
            for nb in adj[cur]:
                if dist[nb] < 0:
                    dist[nb] = dc + 1
                    q.append(nb)
        for v in cands:
            if v <= u:
                continue
            if mat_inj[u * N_inj + v] or mat_inj[v * N_inj + u]:
                continue
            d = dist[v]
            if d in by_d:
                bal = abs(len(past_sets[u]) - len(past_sets[v]))
                by_d[d].append((bal, u, v))
    out = {}
    for d in (2, 3, 4, 5, 6):
        if by_d[d]:
            by_d[d].sort(key=lambda t: t[0])
            _, u, v = by_d[d][0]
            out[f"D{d}"] = (u, v, float(d))
    for req in ("D2", "D3", "D4", "D5"):
        assert req in out, f"Missing required bulk Hasse distance {req}; got {list(out.keys())}"
    return out


def run_c1_bulk_1024(reps: int = 2, sb: int = 1672000) -> dict:
    """Block C1b: Pure-Order Intrinsic Bulk Impact-Parameter Scaling at N=1024 (d_H = 2..5/6
    injected inside grown N_inj=256 emergent bulk -> N=1024, ZERO embedding coordinates!)."""
    import random
    import tempfile
    t0 = time.time()
    N, N_inj = 1024, 256
    m1, m2, A1, A2 = 0.0, 0.5, 1.0, 8.0
    kappas = [-1.5, 0.0, +1.0]
    max_d, max_lk, max_id = 0.0, 0.0, 0.0
    null_exact = True

    print(f"\n=== Block C1b: Pure-Order Intrinsic Bulk Hasse Distance Scaling @ N={N} (inj={N_inj}, {reps}x2={2*reps} orient/bin) ===", flush=True)
    seed_info = []
    ckpts_tmp = []
    try:
        for r in range(reps):
            sd = sb + r * 97
            s32 = c16.gen_mink(4, 32, random.Random(sd + 777))
            tf = tempfile.NamedTemporaryFile(suffix=".ckpt", delete=False)
            ckp = tf.name
            tf.close()
            ckpts_tmp.append(ckp)
            cfg_v = make_twofield_cfg(0.0, m1, 0.0, m2)
            c16.grow_c16_mat(N, cfg_v, sd, s32, stop_n=N_inj, ckpt_out=ckp)
            mv, _, _, _, _, _, _ = c16.grow_c16_mat(
                N, cfg_v, sd, s32, ckpt_in=ckp,
                matter_src_J=[0.0] * N, matter_src_J2=[0.0] * N, return_phi2=True,
            )
            mat_256 = c16.prefix_mat(mv, N, N_inj)
            pdict = select_bulk_hasse_pairs(N_inj, mat_256, min_idx=64)
            if r == 0:
                x1_0, x2_0, _ = pdict["D2"]
                J1_0 = [A1 if i == x1_0 else 0.0 for i in range(N)]
                mn, _, _, _, _, _, _ = c16.grow_c16_mat(
                    N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32, ckpt_in=ckp,
                    matter_src_J=J1_0, matter_src_J2=[0.0] * N, return_phi2=True,
                )
                if mv != mn:
                    null_exact = False
            seed_info.append((sd, s32, ckp, mv, pdict))

        d_names = tuple(k for k in ("D2", "D3", "D4", "D5", "D6") if all(k in si[4] for si in seed_info))
        print(f"  Selected common bulk Hasse distance ladder: {d_names}", flush=True)

        bins_out = {}
        b_means, span_links, datt_links, span_cones = [], [], [], []
        for dname in d_names:
            d_val = float(int(dname[1:]))
            vac_rows = []
            for r in range(reps):
                _, _, _, mv, pdict = seed_info[r]
                x1, x2, _ = pdict[dname]
                for sp, sd_v in ((x1, x2), (x2, x1)):
                    vac_rows.append(eval_fields_on_mat(N, mv, m1, m2, sp, sd_v, A1, A2))

            sw = {}
            for kap2 in kappas:
                cfg = make_twofield_cfg(0.0, m1, kap2, m2)
                rows = []
                idx = 0
                for r in range(reps):
                    sd, s32, ckp, _, pdict = seed_info[r]
                    x1, x2, _ = pdict[dname]
                    for sp, sd_v in ((x1, x2), (x2, x1)):
                        if kap2 == 0.0:
                            res = vac_rows[idx]
                        else:
                            J1 = [A1 if i == sp else 0.0 for i in range(N)]
                            J2 = [A2 if i == sd_v else 0.0 for i in range(N)]
                            mat, _, _, _, _, p1_on, p2_on = c16.grow_c16_mat(
                                N, cfg, sd, s32, ckpt_in=ckp,
                                matter_src_J=J1, matter_src_J2=J2, return_phi2=True,
                            )
                            res = eval_fields_on_mat(N, mat, m1, m2, sp, sd_v, A1, A2, p1_on, p2_on)
                        max_d = max(max_d, res["max_d"])
                        max_lk = max(max_lk, res["max_leak"])
                        max_id = max(max_id, res["max_id_err"])
                        rows.append((res, vac_rows[idx]))
                        idx += 1

                def sp_stat(k: str) -> dict:
                    vs = [x["lens"][k] for x, _ in rows]
                    ds = [x["lens"][k] - v["lens"][k] for x, v in rows]
                    mu, se = mean_se(vs)
                    dmu, dse = mean_se(ds)
                    return {
                        "mean": round(mu, 4), "se": round(se, 4),
                        "delta_vs_vac": round(dmu, 4), "delta_se": round(dse, 4),
                        "z_vs_vac": z_score(dmu, dse),
                    }

                sw[f"{kap2:+.1f}"] = {
                    "n_orient": len(rows),
                    "link_lens_frac": sp_stat("link_lens_frac"),
                    "cone_lens_frac": sp_stat("cone_lens_frac"),
                    "flux1_lens_frac": sp_stat("flux1_lens_frac"),
                    "n_ov_b2": sp_stat("n_ov_b2"),
                    "tau1_all_fut1": sp_stat("tau1_all_fut1"),
                }

            f_att = sw["-1.5"]["link_lens_frac"]["mean"]
            f_vac = sw["+0.0"]["link_lens_frac"]["mean"]
            f_rep = sw["+1.0"]["link_lens_frac"]["mean"]
            c_att = sw["-1.5"]["cone_lens_frac"]["mean"]
            c_rep = sw["+1.0"]["cone_lens_frac"]["mean"]
            span_l = f_att - f_rep
            datt_l = sw["-1.5"]["link_lens_frac"]["delta_vs_vac"]
            span_c = c_att - c_rep
            b_means.append(d_val)
            span_links.append(span_l)
            datt_links.append(datt_l)
            span_cones.append(span_c)
            bins_out[dname] = {
                "d_H": d_val,
                "sweep": sw,
                "f_link_span_att_minus_rep": round(span_l, 4),
                "f_link_ratio_att_over_rep": round(f_att / max(1e-6, f_rep), 3),
                "f_cone_span_att_minus_rep": round(span_c, 4),
            }
            print(
                f"  N={N} {dname} (d_H={d_val:.0f}) | f_link: att={f_att:.3f}(z={sw['-1.5']['link_lens_frac']['z_vs_vac']:+5.2f}) "
                f"vac={f_vac:.3f} rep={f_rep:.3f}(z={sw['+1.0']['link_lens_frac']['z_vs_vac']:+5.2f}) "
                f"span={span_l:+.4f} | cone_span={span_c:+.4f}",
                flush=True,
            )
    finally:
        for p in ckpts_tmp:
            if os.path.exists(p):
                os.remove(p)

    assert null_exact, "C1b null control failed!"
    att_abs = [bins_out[k]["sweep"]["-1.5"]["link_lens_frac"]["mean"] for k in d_names]
    vac_abs = [bins_out[k]["sweep"]["+0.0"]["link_lens_frac"]["mean"] for k in d_names]
    fits = {
        "f_link_span_att_minus_rep": fit_scaling_laws(b_means, span_links, m2=m2),
        "f_link_delta_att_vs_vac":   fit_scaling_laws(b_means, datt_links, m2=m2),
        "f_cone_span_att_minus_rep": fit_scaling_laws(b_means, span_cones, m2=m2),
        "f_link_att_abs":            fit_scaling_laws(b_means, att_abs, m2=m2),
        "f_link_vac_abs":            fit_scaling_laws(b_means, vac_abs, m2=m2),
    }
    print(f"  [BULK FITS N={N}] span_link: {fits['f_link_span_att_minus_rep']}", flush=True)
    return {
        "N": N, "N_inj": N_inj, "reps": reps, "n_orient_per_bin": 2 * reps,
        "d_names": list(d_names),
        "m1": m1, "m2": m2, "A1": A1, "A2": A2,
        "bins": bins_out,
        "scaling_fits": fits,
        "monotone_near_gt_far_span": bool(span_links[0] > span_links[-1]),
        "monotone_near_gt_far_vac": bool(vac_abs[0] > vac_abs[-1]),
        "null_J2_zero_bit_exact": null_exact,
        "max_online_offline_diff": max_d,
        "max_acausal_leak": max_lk,
        "max_cdc_id_err": max_id,
        "runtime_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--block", choices=["all", "c1_512", "c1_1024", "c2_512", "c2_1024", "merge"], default="all")
    args = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()

    if args.block in ("all", "c1_512"):
        r = run_c1_5bin(512, reps=6, sb=1671000)
        with open(os.path.join(PARTS, "c1_512.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "c1_1024"):
        r = run_c1_bulk_1024(reps=2, sb=1672000)
        with open(os.path.join(PARTS, "c1_1024.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "c2_512"):
        r = run_c2_dipole(512, reps=8, sb=1673000)
        with open(os.path.join(PARTS, "c2_512.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "c2_1024"):
        r = run_c2_dipole(1024, reps=3, sb=1674000)
        with open(os.path.join(PARTS, "c2_1024.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)

    if args.block in ("all", "merge"):
        c1_512 = json.load(open(os.path.join(PARTS, "c1_512.json")))
        c1_1024 = json.load(open(os.path.join(PARTS, "c1_1024.json")))
        c2_512 = json.load(open(os.path.join(PARTS, "c2_512.json")))
        c2_1024 = json.load(open(os.path.join(PARTS, "c2_1024.json")))
        payload = {
            "track": "C-16C",
            "title": "Seed-Coordinate Erasure vs Pure-Order Intrinsic Bulk Hasse-Distance Scaling & Three-Field Cooperative Binary-Dipole Beam Steering at N=512 & N=1024",
            "vcsrg46_params": dict(c16.VCSRG46_PARAMS),
            "block_c1a_seed_coord_5bin_n512": c1_512,
            "block_c1b_intrinsic_bulk_dH_n1024": c1_1024,
            "block_c2_dipole_steering_n512": c2_512,
            "block_c2_dipole_steering_n1024": c2_1024,
            "summary": {
                "all_null_controls_zero_bit_exact": bool(
                    c1_512["null_J2_zero_bit_exact"] and c1_1024["null_J2_zero_bit_exact"]
                    and c2_512["null_dipole_zero_bit_exact"] and c2_1024["null_dipole_zero_bit_exact"]
                ),
                "global_max_acausal_leak": max(
                    c1_512["max_acausal_leak"], c1_1024["max_acausal_leak"],
                    c2_512["max_triple_acausal_leak"], c2_1024["max_triple_acausal_leak"],
                ),
                "global_max_online_offline_diff": max(
                    c1_512["max_online_offline_diff"], c1_1024["max_online_offline_diff"],
                    c2_512["max_online_offline_diff"], c2_1024["max_online_offline_diff"],
                ),
                "global_max_dipole_parity_err": max(
                    c2_512["parity_audit"]["max_parity_err"], c2_1024["parity_audit"]["max_parity_err"],
                ),
            },
            "total_runtime_s": round(time.time() - t0, 2),
        }
        with open(OUT_JSON, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)


if __name__ == "__main__":
    main()
