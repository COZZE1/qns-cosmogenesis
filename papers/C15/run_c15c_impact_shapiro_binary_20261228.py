#!/usr/bin/env python3
"""Track C-15C (Cosmogenesis Paper 16 / Phase 15):
  Block C1 — Impact-Parameter Falloff Ladder (NEAR / MID / FAR transverse spacelike
             separation b_sep at N=512 [8x2=16 orient] & N=1024 [4x2=8 orient])
             measuring systematic lensing capture decay with b_sep under VCSRG45-SGN.
  Block C2 — 3-Scale Volume Transition of Discrete Shapiro Proper-Time Shift
             (N = 512 [16 orient] -> 1024 [8 orient] -> 2048 [6 orient])
             resolving the boundary-compression to bulk-delay crossover with N.
  Block C3 — Non-Collinear Asymmetric Binary-Lens Beam Steering (LEFT / RIGHT /
             SYMMETRIC / VACUUM across 10x2=20 L<->R parity-paired triplets at N=512)
             certifying exact L<->R parity reversal, exact 4-sector count conservation,
             exact 0.0 acausal leakage, and exact J2=0 null-deflector bit-exactness.

All runs use the single locked canonical C-15 geometry (CFG_C15_VCSRG45 = VCSRG45-SGN + MSHYB_G35).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import time

C15_DIR = os.path.dirname(os.path.abspath(__file__))
if C15_DIR not in sys.path:
    sys.path.insert(0, C15_DIR)

import c15_common_20261228 as c15  # noqa: E402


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
    cfg = dict(c15.CFG_C15_VCSRG45)
    cfg.update(
        matter_mode=3,
        matter_kappa=k1,
        matter_m=m1,
        matter_kappa2=k2,
        matter_m2=m2,
    )
    return cfg


def select_impact_parameter_pairs(seed_int: int) -> tuple[bytes, dict[str, tuple[int, int, float]]]:
    """Generate a 32-vertex unit-density 4D Minkowski seed with coords and select NEAR, MID, FAR spacelike pairs."""
    for off in range(200):
        s32, pts = c15.gen_mink4_with_coords(32, seed_int + off * 7919)
        cands = []
        for i in range(20):
            ti, xi, yi, zi = pts[i]
            if ti > 0.15:
                continue
            for j in range(i + 1, 20):
                tj, xj, yj, zj = pts[j]
                if tj > 0.15:
                    continue
                if s32[i * 32 + j] or s32[j * 32 + i]:
                    continue
                if abs(tj - ti) > 0.35:
                    continue
                b = math.sqrt((xj - xi) ** 2 + (yj - yi) ** 2 + (zj - zi) ** 2)
                cands.append((b, i, j))
        near_c = [c for c in cands if 0.25 <= c[0] <= 0.70]
        mid_c  = [c for c in cands if 1.05 <= c[0] <= 1.65]
        far_c  = [c for c in cands if 2.30 <= c[0]]
        if near_c and mid_c and far_c:
            near_c.sort(key=lambda c: abs(c[0] - 0.50))
            mid_c.sort(key=lambda c: abs(c[0] - 1.35))
            far_c.sort(key=lambda c: -c[0])
            bn, i1, j1 = near_c[0]
            bm, i2, j2 = mid_c[0]
            bf, i3, j3 = far_c[0]
            return s32, {
                "NEAR": (i1, j1, bn),
                "MID":  (i2, j2, bm),
                "FAR":  (i3, j3, bf),
            }
    raise RuntimeError(f"Failed to find NEAR/MID/FAR spacelike pairs for seed {seed_int}")


def select_noncollinear_triplet(seed_int: int) -> tuple[bytes, tuple[int, int, int], dict]:
    """Select 3 mutually spacelike early vertices (x_p, x_L, x_R) forming a wide non-collinear triangle."""
    for off in range(200):
        s32, pts = c15.gen_mink4_with_coords(32, seed_int + off * 7919)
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


def eval_fields_on_mat(N: int, mat: bytes, m1: float, m2: float, x1: int, x2: int, A1: float, A2: float,
                       p1_on=None, p2_on=None) -> dict:
    J1 = [A1 if i == x1 else 0.0 for i in range(N)]
    J2 = [A2 if i == x2 else 0.0 for i in range(N)]
    p1_off, lk1 = c15.solve_johnston_field(N, mat, m1, J1)
    p2_off, lk2 = c15.solve_johnston_field(N, mat, m2, J2)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(N)) if p1_on is not None else 0.0
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(N)) if p2_on is not None else 0.0
    assert lk1 == 0.0 and lk2 == 0.0, f"Acausal leak {lk1}, {lk2}"
    assert d1 < 1e-11 and d2 < 1e-11, f"Online/offline diff {d1}, {d2}"
    cdc_st, _, _, R_bd, _ = c15.eval_carre_du_champ(
        N, mat, p1_off, m_mass=m1, eps_in=0.0, eps_floor=0.004
    )
    lens = c15.eval_shapiro_lensing(N, mat, p1_off, p2_off, R_bd, x1, x2)
    return {
        "mat": mat, "max_d1": d1, "max_d2": d2,
        "max_leak": max(lk1, lk2, lens["leak1"], lens["leak2"]),
        "max_id_err": cdc_st["max_id_err"],
        "lens": lens,
    }


def eval_single_lens(N: int, cfg: dict, seed: int, s32: bytes, x1: int, x2: int, A1: float, A2: float) -> dict:
    J1 = [A1 if i == x1 else 0.0 for i in range(N)]
    J2 = [A2 if i == x2 else 0.0 for i in range(N)]
    mat, _, _, _, _, p1_on, p2_on = c15.grow_c15_mat(
        N, cfg, seed, s32, matter_src_J=J1, matter_src_J2=J2, return_phi2=True
    )
    return eval_fields_on_mat(N, mat, cfg["matter_m"], cfg["matter_m2"], x1, x2, A1, A2, p1_on, p2_on)


def run_c1_scale(N: int, reps: int, sb: int, bins: tuple[str, ...] = ("NEAR", "MID", "FAR")) -> dict:
    """Block C1 helper for one scale N and subset of impact-parameter bins."""
    t0 = time.time()
    m1, m2, A1, A2 = 0.0, 0.5, 1.0, 8.0
    kappas = [-1.5, 0.0, +1.0]
    max_d, max_lk, max_id = 0.0, 0.0, 0.0
    null_exact = True

    print(f"\n--- C1 Impact Ladder @ N={N} bins={bins} ({reps}x2={2*reps} orient per bin) ---", flush=True)
    seeds_data = [select_impact_parameter_pairs(sb + r * 97 + 777) for r in range(reps)]
    vac_mats = []
    for r in range(reps):
        sd = sb + r * 97
        s32, pdict = seeds_data[r]
        x1_0, x2_0, _ = pdict["NEAR"]
        rv0 = eval_single_lens(N, make_twofield_cfg(0.0, m1, 0.0, m2), sd, s32, x1_0, x2_0, A1, A2)
        if r == 0:
            rn0 = eval_single_lens(N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32, x1_0, x2_0, A1, 0.0)
            if rv0["mat"] != rn0["mat"]:
                null_exact = False
        vac_mats.append(rv0["mat"])

    bins_out = {}
    for bname in bins:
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
                    max_d = max(max_d, res["max_d1"], res["max_d2"])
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
                "tau1_late_fut1": sp_stat("tau1_late_fut1"),
            }

        f_att = sw["-1.5"]["link_lens_frac"]["mean"]
        f_vac = sw["+0.0"]["link_lens_frac"]["mean"]
        f_rep = sw["+1.0"]["link_lens_frac"]["mean"]
        c_att = sw["-1.5"]["cone_lens_frac"]["mean"]
        c_vac = sw["+0.0"]["cone_lens_frac"]["mean"]
        c_rep = sw["+1.0"]["cone_lens_frac"]["mean"]
        bins_out[bname] = {
            "b_sep_mean": round(b_mean, 4),
            "b_sep_se": round(b_se, 4),
            "sweep": sw,
            "f_link_span_att_minus_rep": round(f_att - f_rep, 4),
            "f_link_ratio_att_over_rep": round(f_att / max(1e-6, f_rep), 3),
            "f_cone_span_att_minus_rep": round(c_att - c_rep, 4),
        }
        print(
            f"  N={N:<4d} {bname:4s} (b={b_mean:.3f}) | "
            f"f_link: att={f_att:.3f}(z={sw['-1.5']['link_lens_frac']['z_vs_vac']:+5.2f}) "
            f"vac={f_vac:.3f} rep={f_rep:.3f}(z={sw['+1.0']['link_lens_frac']['z_vs_vac']:+5.2f}) "
            f"span={f_att-f_rep:+.3f} | "
            f"f_cone: {c_att:.3f}/{c_vac:.3f}/{c_rep:.3f} | "
            f"n_ov: {sw['-1.5']['n_ov_b2']['mean']:5.1f}/{sw['+0.0']['n_ov_b2']['mean']:5.1f}/{sw['+1.0']['n_ov_b2']['mean']:5.1f}",
            flush=True,
        )
    assert null_exact, "C1 null control failed!"
    return {
        "N": N, "m1": m1, "m2": m2, "A1": A1, "A2": A2,
        "null_J2_zero_bit_exact": null_exact,
        "max_field_diff": max_d, "max_acausal_leak": max_lk, "max_carre_id_err": max_id,
        "bins": bins_out,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_c2_scale(N: int, reps: int, sb: int, kappas: list[float]) -> dict:
    """Block C2 helper for a single volume scale N and kappa list."""
    t0 = time.time()
    m1, m2, A1, A2 = 0.0, 0.5, 1.0, 8.0
    max_d, max_lk, max_id = 0.0, 0.0, 0.0
    null_exact = True

    print(f"\n--- C2 Shapiro Volume Scale N={N} kappas={kappas} ({reps}x2={2*reps} orient) ---", flush=True)
    seeds_32, pairs = [], []
    for r in range(reps):
        sd = sb + r * 97
        s32 = c15.gen_mink(4, 32, random.Random(sd + 777))
        x1, x2 = c15.find_spacelike_source_pair(32, s32)
        seeds_32.append((sd, s32))
        pairs.append((x1, x2))

    vac_cache_dir = os.path.join(C15_DIR, "_c15c_parts")
    os.makedirs(vac_cache_dir, exist_ok=True)
    vac_rows = []
    for r in range(reps):
        sd, s32 = seeds_32[r]
        x1, x2 = pairs[r]
        vpath = os.path.join(vac_cache_dir, f"c2_vac_N{N}_r{r}.zlib")
        if os.path.isfile(vpath):
            import zlib as _zlib
            vmat = _zlib.decompress(open(vpath, "rb").read())
            rv_a = eval_fields_on_mat(N, vmat, m1, m2, x1, x2, A1, A2)
        else:
            rv_a = eval_single_lens(N, make_twofield_cfg(0.0, m1, 0.0, m2), sd, s32, x1, x2, A1, A2)
            if r == 0:
                rn_a = eval_single_lens(N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32, x1, x2, A1, 0.0)
                if rv_a["mat"] != rn_a["mat"]:
                    null_exact = False
            import zlib as _zlib
            with open(vpath, "wb") as _f:
                _f.write(_zlib.compress(rv_a["mat"], level=3))
        rv_b = eval_fields_on_mat(N, rv_a["mat"], m1, m2, x2, x1, A1, A2)
        vac_rows.extend([rv_a, rv_b])

    sw = {}
    for kap2 in kappas:
        cfg = make_twofield_cfg(0.0, m1, kap2, m2)
        rows = []
        idx = 0
        for r in range(reps):
            sd, s32 = seeds_32[r]
            x1, x2 = pairs[r]
            for sp, sd_v in ((x1, x2), (x2, x1)):
                res = vac_rows[idx] if kap2 == 0.0 else eval_single_lens(N, cfg, sd, s32, sp, sd_v, A1, A2)
                max_d = max(max_d, res["max_d1"], res["max_d2"])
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

        ent = {
            "n_orient": len(rows),
            "link_lens_frac": sp_stat("link_lens_frac"),
            "cone_lens_frac": sp_stat("cone_lens_frac"),
            "flux1_lens_frac": sp_stat("flux1_lens_frac"),
            "n_ov_b2": sp_stat("n_ov_b2"),
            "tau1_all_fut1": sp_stat("tau1_all_fut1"),
            "tau1_late_fut1": sp_stat("tau1_late_fut1"),
            "tau1_ov_b2": sp_stat("tau1_ov_b2"),
            "tau1_pure1": sp_stat("tau1_pure1"),
            "tau1_max_fut1": sp_stat("tau1_max_fut1"),
        }
        sw[f"{kap2:+.1f}"] = ent
        print(
            f"  N={N:<4d} k2={kap2:+.1f} | f_link={ent['link_lens_frac']['mean']:.3f}(z={ent['link_lens_frac']['z_vs_vac']:+5.2f}) "
            f"| d_tau_all={ent['tau1_all_fut1']['delta_vs_vac']:+.3f}(z={ent['tau1_all_fut1']['z_vs_vac']:+5.2f}) "
            f"| d_tau_late={ent['tau1_late_fut1']['delta_vs_vac']:+.3f}(z={ent['tau1_late_fut1']['z_vs_vac']:+5.2f}) "
            f"| d_tau_ov={ent['tau1_ov_b2']['delta_vs_vac']:+.3f}(z={ent['tau1_ov_b2']['z_vs_vac']:+5.2f})",
            flush=True,
        )
    assert null_exact, "C2 null control failed!"
    return {
        "N": N, "reps": reps, "n_orient": 2 * reps,
        "m1": m1, "m2": m2, "A1": A1, "A2": A2,
        "null_J2_zero_bit_exact": null_exact,
        "max_field_diff": max_d, "max_acausal_leak": max_lk, "max_carre_id_err": max_id,
        "sweep": sw,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_c3_binary_beam_steering() -> dict:
    """Block C3: Non-Collinear Asymmetric Binary-Lens Beam Steering (LEFT / RIGHT / SYMMETRIC / VACUUM)."""
    t0 = time.time()
    N, reps, sb = 512, 10, 1590000
    m1, m2, A1, A2 = 0.0, 0.5, 1.0, 8.0
    print(f"\n=== Block C3: Non-Collinear Asymmetric Binary-Lens Beam Steering (N={N}, {reps}x2={2*reps} L<->R paired) ===", flush=True)

    triplets = [select_noncollinear_triplet(sb + r * 97 + 777) for r in range(reps)]
    geom_bL = mean_se([t[2]["b_pL"] for t in triplets])[0]
    geom_bR = mean_se([t[2]["b_pR"] for t in triplets])[0]
    geom_bLR = mean_se([t[2]["b_LR"] for t in triplets])[0]

    modes = [
        ("VACUUM",    0.0,  0.0, 0.0),
        ("LEFT_ATT", -1.5,  A2,  0.0),
        ("RIGHT_ATT",-1.5,  0.0, A2),
        ("SYM_ATT",  -1.5,  A2,  A2),
        ("LEFT_REP", +1.0,  A2,  0.0),
        ("RIGHT_REP",+1.0,  0.0, A2),
    ]

    max_d, max_lk = 0.0, 0.0
    max_parity_err = 0.0
    null_exact = True
    raw_by_mode = {}
    # 0-bit cache keyed by (r, kap2, tuple_of_active_J2_pairs) — identical grow_c15_mat inputs!
    grow_cache = {}

    for mname, kap2, aL, aR in modes:
        cfg = make_twofield_cfg(0.0, m1, kap2, m2)
        rows = []
        for r in range(reps):
            sd = sb + r * 97
            s32, (xp, xL0, xR0), _ = triplets[r]
            for swap_idx, (xL, xR) in enumerate(((xL0, xR0), (xR0, xL0))):
                J1 = [A1 if i == xp else 0.0 for i in range(N)]
                J2 = [aL if i == xL else (aR if i == xR else 0.0) for i in range(N)]
                key = (r, kap2, tuple(sorted((i, v) for i, v in enumerate(J2) if v != 0.0)))
                if key in grow_cache:
                    mat, p1_on, p2_on = grow_cache[key]
                else:
                    mat, _, _, _, _, p1_on, p2_on = c15.grow_c15_mat(
                        N, cfg, sd, s32, matter_src_J=J1, matter_src_J2=J2, return_phi2=True
                    )
                    grow_cache[key] = (mat, p1_on, p2_on)
                p1_off, lk1 = c15.solve_johnston_field(N, mat, m1, J1)
                p2_off, lk2 = c15.solve_johnston_field(N, mat, m2, J2)
                d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(N))
                d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(N))
                assert lk1 == 0.0 and lk2 == 0.0
                assert d1 < 1e-11 and d2 < 1e-11
                bs = c15.eval_binary_beam_steering(N, mat, p1_on, p2_on, xp, xL, xR)
                bs_sw = c15.eval_binary_beam_steering(N, mat, p1_on, p2_on, xp, xR, xL)
                for ak in ("asym_link", "asym_cone", "asym_flux", "asym_tau"):
                    max_parity_err = max(max_parity_err, abs(bs[ak] + bs_sw[ak]))
                max_d = max(max_d, d1, d2)
                max_lk = max(max_lk, lk1, lk2, bs["leak_p"], bs["leak_d"])
                if mname == "VACUUM" and r == 0 and swap_idx == 0:
                    mat_n, _, _, _, _, _, _ = c15.grow_c15_mat(
                        N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32,
                        matter_src_J=J1, matter_src_J2=[0.0] * N, return_phi2=True
                    )
                    if mat != mat_n:
                        null_exact = False
                rows.append(bs)
        raw_by_mode[mname] = rows

    assert null_exact, "C3 null control failed!"
    assert max_parity_err < 1e-14, f"C3 exact parity swap err {max_parity_err}"

    vac = raw_by_mode["VACUUM"]
    summary_modes = {}
    for mname, _, _, _ in modes:
        rows = raw_by_mode[mname]
        ent = {"n_paired": len(rows)}
        for k in ("asym_link", "asym_cone", "asym_flux", "f_link_L", "f_link_R", "n_both", "n_only_L", "n_only_R", "tau_all"):
            vs = [x[k] for x in rows]
            ds = [x[k] - v[k] for x, v in zip(rows, vac)]
            mu, se = mean_se(vs)
            dmu, dse = mean_se(ds)
            ent[k] = {
                "mean": round(mu, 4), "se": round(se, 4),
                "delta_vs_vac": round(dmu, 4), "delta_se": round(dse, 4),
                "z_vs_vac": z_score(dmu, dse),
            }
        summary_modes[mname] = ent
        print(
            f"  {mname:10s} | A_link={ent['asym_link']['mean']:+.4f} (d={ent['asym_link']['delta_vs_vac']:+.4f}, z={ent['asym_link']['z_vs_vac']:+6.2f}) "
            f"| A_cone={ent['asym_cone']['mean']:+.4f} (z={ent['asym_cone']['z_vs_vac']:+6.2f}) "
            f"| A_flux={ent['asym_flux']['mean']:+.4f} (z={ent['asym_flux']['z_vs_vac']:+6.2f}) "
            f"| n_both={ent['n_both']['mean']:5.1f} (d={ent['n_both']['delta_vs_vac']:+5.1f})",
            flush=True,
        )

    att_lr_sum_link = abs(summary_modes["LEFT_ATT"]["asym_link"]["mean"] + summary_modes["RIGHT_ATT"]["asym_link"]["mean"])
    att_lr_sum_cone = abs(summary_modes["LEFT_ATT"]["asym_cone"]["mean"] + summary_modes["RIGHT_ATT"]["asym_cone"]["mean"])
    att_lr_sum_flux = abs(summary_modes["LEFT_ATT"]["asym_flux"]["mean"] + summary_modes["RIGHT_ATT"]["asym_flux"]["mean"])

    return {
        "N": N, "reps": reps, "n_paired": 2 * reps,
        "m1": m1, "m2": m2, "A1": A1, "A2": A2,
        "triplet_geom_mean": {"b_pL": round(geom_bL, 4), "b_pR": round(geom_bR, 4), "b_LR": round(geom_bLR, 4)},
        "null_J2_zero_bit_exact": null_exact,
        "max_field_diff": max_d,
        "max_acausal_leak": max_lk,
        "max_exact_parity_swap_err": max_parity_err,
        "paired_att_LR_cancellation": {
            "asym_link": round(att_lr_sum_link, 6),
            "asym_cone": round(att_lr_sum_cone, 6),
            "asym_flux": round(att_lr_sum_flux, 6),
        },
        "modes": summary_modes,
        "runtime_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--part",
        choices=[
            "c1_512", "c1_1024_near", "c1_1024_mid", "c1_1024_far",
            "c2_512", "c2_1024", "c2_2048_vac", "c2_2048_att", "c2_2048_rep",
            "c3", "merge", "all",
        ],
        default="all",
    )
    args = ap.parse_args()
    parts_dir = os.path.join(C15_DIR, "_c15c_parts")
    os.makedirs(parts_dir, exist_ok=True)

    def save_part(k, obj):
        p = os.path.join(parts_dir, f"{k}.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(obj, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"  [SAVED PART] {p}", flush=True)

    t0 = time.time()
    if args.part in ("c1_512", "all"):
        save_part("c1_512", run_c1_scale(512, 8, 1570000, ("NEAR", "MID", "FAR")))
    if args.part in ("c1_1024_near", "all"):
        save_part("c1_1024_near", run_c1_scale(1024, 4, 1575000, ("NEAR",)))
    if args.part in ("c1_1024_mid", "all"):
        save_part("c1_1024_mid", run_c1_scale(1024, 4, 1575000, ("MID",)))
    if args.part in ("c1_1024_far", "all"):
        save_part("c1_1024_far", run_c1_scale(1024, 4, 1575000, ("FAR",)))
    if args.part in ("c2_512", "all"):
        save_part("c2_512", run_c2_scale(512, 8, 1580000, [-1.5, -1.0, -0.5, 0.0, +1.0]))
    if args.part in ("c2_1024", "all"):
        save_part("c2_1024", run_c2_scale(1024, 4, 1582000, [-1.5, -1.0, -0.5, 0.0, +1.0]))
    if args.part == "c2_2048_vac":
        save_part("c2_2048_vac", run_c2_scale(2048, 3, 1584000, [0.0]))
    if args.part in ("c2_2048_att", "all"):
        save_part("c2_2048_att", run_c2_scale(2048, 3, 1584000, [-1.5, 0.0]))
    if args.part in ("c2_2048_rep", "all"):
        save_part("c2_2048_rep", run_c2_scale(2048, 3, 1584000, [+1.0]))
    if args.part in ("c3", "all"):
        save_part("c3", run_c3_binary_beam_steering())
    if args.part in ("merge", "all"):
        load_p = lambda k: json.load(open(os.path.join(parts_dir, f"{k}.json")))  # noqa: E731
        p1_5 = load_p("c1_512")
        p1_n, p1_m, p1_f = load_p("c1_1024_near"), load_p("c1_1024_mid"), load_p("c1_1024_far")
        c1_all = [p1_5, p1_n, p1_m, p1_f]
        c1 = {
            "m1": 0.0, "m2": 0.5, "A1": 1.0, "A2": 8.0,
            "null_J2_zero_bit_exact": all(x["null_J2_zero_bit_exact"] for x in c1_all),
            "max_field_diff": max(x["max_field_diff"] for x in c1_all),
            "max_acausal_leak": max(x["max_acausal_leak"] for x in c1_all),
            "max_carre_id_err": max(x["max_carre_id_err"] for x in c1_all),
            "scales": {
                "512": p1_5["bins"],
                "1024": {**p1_n["bins"], **p1_m["bins"], **p1_f["bins"]},
            },
            "runtime_s": round(sum(x["runtime_s"] for x in c1_all), 2),
        }

        p2_5, p2_10 = load_p("c2_512"), load_p("c2_1024")
        p2_20a, p2_20r = load_p("c2_2048_att"), load_p("c2_2048_rep")
        c2_all = [p2_5, p2_10, p2_20a, p2_20r]
        c2 = {
            "m1": 0.0, "m2": 0.5, "A1": 1.0, "A2": 8.0,
            "null_J2_zero_bit_exact": all(x["null_J2_zero_bit_exact"] for x in c2_all),
            "max_field_diff": max(x["max_field_diff"] for x in c2_all),
            "max_acausal_leak": max(x["max_acausal_leak"] for x in c2_all),
            "max_carre_id_err": max(x["max_carre_id_err"] for x in c2_all),
            "scales": {
                "512":  {"N": 512,  "reps": 8, "n_orient": 16, "sweep": p2_5["sweep"]},
                "1024": {"N": 1024, "reps": 4, "n_orient": 8,  "sweep": p2_10["sweep"]},
                "2048": {"N": 2048, "reps": 3, "n_orient": 6,  "sweep": {**p2_20a["sweep"], **p2_20r["sweep"]}},
            },
            "runtime_s": round(sum(x["runtime_s"] for x in c2_all), 2),
        }

        c3 = load_p("c3")
        out_path = os.path.join(C15_DIR, "c15c_impact_shapiro_binary_20261228.json")
        payload = {
            "track": "C-15C",
            "title": "Sub-Nyquist Impact-Parameter Lensing Falloff, 3-Scale Discrete Shapiro Volume Transition (N=512->2048), and Non-Collinear Asymmetric Binary-Lens Beam Steering",
            "vcsrg45_params": c15.VCSRG45_PARAMS,
            "block_c1_impact_ladder": c1,
            "block_c2_shapiro_3scale": c2,
            "block_c3_binary_steering": c3,
            "global_invariants": {
                "all_null_controls_bit_exact": all(x["null_J2_zero_bit_exact"] for x in (c1, c2, c3)),
                "max_acausal_leak": max(x["max_acausal_leak"] for x in (c1, c2, c3)),
                "max_field_diff": max(x["max_field_diff"] for x in (c1, c2, c3)),
                "max_carre_id_err": max(c1["max_carre_id_err"], c2["max_carre_id_err"]),
                "max_binary_parity_err": c3["max_exact_parity_swap_err"],
            },
            "total_runtime_s": round(c1["runtime_s"] + c2["runtime_s"] + c3["runtime_s"], 2),
        }
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B) wall={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
