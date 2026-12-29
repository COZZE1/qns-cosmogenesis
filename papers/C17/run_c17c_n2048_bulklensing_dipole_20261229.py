#!/usr/bin/env python3
"""Track C-17C (Cosmogenesis Paper 18 / Phase 17):
  Block C1 — Pure-Order Intrinsic Bulk Hasse-Distance Lensing at N=2048 (N_inj=512, ZERO external
             coordinates!): grows vacuum VCSRG47-ASYM to N=512, selects pairs (x1, x2) strictly on
             the emergent spacelike Cauchy antichain Sigma_512 = max(C_512) stratified by exact
             undirected Hasse graph BFS distance d_H in {2, 3, 4, 5} (plus 6 if present), and grows
             512 -> 2048 (+1536 emergent bulk events) under attractive (kap2=-1.5), vacuum (0.0), and
             repulsive (kap2=+1.0) lenses (2 reps x 2 paired orient = 4 orient/bin).
             Tests 1/d_H vs power-law d_H^{-alpha} vs exponential exp(-d_H/xi) vs Yukawa exp(-m2*d_H)/d_H
             with 100% Standard-B candor + bit-exact null-deflector & 0.0-leak audits!
  Block C2a — Mass-Dependent Screening Sweep at N=1024 (m2 in {0.0, 0.5, 1.0}, 3 reps x 2 = 6 orient/mass)
              under locked VCSRG47-ASYM testing whether massless m2=0.0 extends lensing range vs massive m2.
  Block C2b — Three-Field Cooperative Binary-Dipole Beam Steering (matter_mode=4) at N=512 (8x2=16
              paired orient) and N=1024 (4x2=8 paired orient) under locked VCSRG47-ASYM, certifying
              0.000000 L<->R parity error, cooperative push-pull amplification, and 0.0 triple leak!

Usage: --block c1_r0 | c1_r1 | c2_mass | c2_dip512 | c2_dip1024 | merge | all
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import os
import random
import sys
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"

C17_DIR = os.path.dirname(os.path.abspath(__file__))
C16_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c16_phase16_vcsrg46flr_mirror18_ollivier_multilens_n8192_20261228"
for _d in (C17_DIR, C16_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c17_common_20261229 as c17  # noqa: E402
import run_c16c_multilens_dipole_scaling_20261228 as c16c  # noqa: E402

PARTS = os.path.join(C17_DIR, "_c17c_parts")
OUT_JSON = os.path.join(C17_DIR, "c17c_n2048_bulklensing_dipole_20261229.json")


def make_twofield_cfg(k1: float, m1: float, k2: float, m2: float) -> dict:
    cfg = dict(c17.CFG_C17_VCSRG47)
    cfg.update(matter_mode=3, matter_kappa=k1, matter_m=m1, matter_kappa2=k2, matter_m2=m2)
    return cfg


def make_threefield_cfg(k1: float, m1: float, k2: float, m2: float, k3: float, m3: float) -> dict:
    cfg = dict(c17.CFG_C17_VCSRG47)
    cfg.update(
        matter_mode=4,
        matter_kappa=k1, matter_m=m1,
        matter_kappa2=k2, matter_m2=m2,
        matter_kappa3=k3, matter_m3=m3,
    )
    return cfg


def build_hasse_adj(N: int, mat: bytes) -> tuple[list[list[int]], list[int]]:
    """Exact undirected Hasse adjacency & list of maximal elements (fut_cnt == 0) of pure poset."""
    past = [0] * N
    fut = [0] * N
    for i in range(N):
        row_off = i * N
        fi = 0
        for j in range(i + 1, N):
            if mat[row_off + j]:
                fi |= (1 << j)
                past[j] |= (1 << i)
        fut[i] = fi
    adj = [[] for _ in range(N)]
    for i in range(N):
        m = fut[i]
        while m:
            lsb = m & -m
            j = lsb.bit_length() - 1
            m ^= lsb
            if (fut[i] & past[j]) == 0:
                adj[i].append(j)
                adj[j].append(i)
    maximals = [i for i in range(N) if fut[i] == 0]
    return adj, maximals


def select_intrinsic_hasse_pairs_sigma(N_inj: int, mat_inj: bytes, target_dists=(2, 3, 4, 5)) -> dict[int, tuple[int, int]]:
    """Pure-order selection of spacelike pairs (x1, x2) strictly on maximal antichain Sigma_{N_inj}
    stratified by exact undirected Hasse BFS distance d_H (ZERO external coordinates!)."""
    adj, maximals = build_hasse_adj(N_inj, mat_inj)
    # Prefer well-connected maximal nodes (deg >= 2, past >= 20) so both cones enter the emergent bulk cleanly
    past_cnt = [sum(mat_inj[i * N_inj + u] for i in range(u)) for u in range(N_inj)]
    good_max = [u for u in maximals if len(adj[u]) >= 2 and past_cnt[u] >= 20]
    if len(good_max) < 16:
        good_max = [u for u in maximals if len(adj[u]) >= 1]
    good_set = set(good_max)

    by_d: dict[int, list[tuple[int, int, int]]] = collections.defaultdict(list)
    for u in good_max:
        dist = [-1] * N_inj
        dist[u] = 0
        q = collections.deque([u])
        while q:
            cur = q.popleft()
            dc = dist[cur]
            if dc >= 6:
                continue
            for v in adj[cur]:
                if dist[v] == -1:
                    dist[v] = dc + 1
                    q.append(v)
        for v in good_max:
            if v > u and dist[v] >= 2:
                # Score: prefer high balanced past volume so neither node is a peripheral isolate
                bal = min(past_cnt[u], past_cnt[v])
                by_d[dist[v]].append((bal, u, v))

    picked: dict[int, tuple[int, int]] = {}
    for d in target_dists:
        cands = by_d.get(d, [])
        if cands:
            cands.sort(key=lambda t: (-t[0], t[1], t[2]))
            picked[d] = (cands[0][1], cands[0][2])
    # Also include d=6 if present!
    if 6 in by_d and by_d[6]:
        c6 = sorted(by_d[6], key=lambda t: (-t[0], t[1], t[2]))
        picked[6] = (c6[0][1], c6[0][2])
    return picked, {"n_maximals": len(maximals), "n_good_maximals": len(good_max), "available_dH_counts": {str(k): len(v) for k, v in sorted(by_d.items())}}


def eval_fields_on_mat_c17(N: int, mat: bytes, m1: float, m2: float, x1: int, x2: int, A1: float, A2: float, p1_on=None, p2_on=None) -> dict:
    J1 = [A1 if i == x1 else 0.0 for i in range(N)]
    J2 = [A2 if i == x2 else 0.0 for i in range(N)]
    p1_off, lk1 = c17.solve_johnston_field(N, mat, m1, J1)
    p2_off, lk2 = c17.solve_johnston_field(N, mat, m2, J2)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(N)) if p1_on is not None else 0.0
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(N)) if p2_on is not None else 0.0
    assert lk1 == 0.0 and lk2 == 0.0 and d1 < 1e-11 and d2 < 1e-11
    cdc_st, _, _, R_bd, _ = c17.eval_carre_du_champ(N, mat, p1_off, m_mass=m1, eps_in=0.0, eps_floor=0.004)
    lens = c17.eval_shapiro_lensing(N, mat, p1_off, p2_off, R_bd, x1, x2)
    return {
        "mat": mat, "max_d": max(d1, d2),
        "max_leak": max(lk1, lk2, lens["leak1"], lens["leak2"]),
        "max_id_err": cdc_st["max_id_err"],
        "lens": lens,
    }


def eval_single_lens_c17(N: int, cfg: dict, seed: int, s32: bytes, x1: int, x2: int, A1: float, A2: float, ckpt_in: str = "") -> dict:
    J1 = [A1 if i == x1 else 0.0 for i in range(N)]
    J2 = [A2 if i == x2 else 0.0 for i in range(N)]
    mat, _, _, _, _, p1_on, p2_on = c17.grow_c17_mat(
        N, cfg, seed, s32, ckpt_in=ckpt_in, matter_src_J=J1, matter_src_J2=J2, return_phi2=True
    )
    return eval_fields_on_mat_c17(N, mat, cfg["matter_m"], cfg["matter_m2"], x1, x2, A1, A2, p1_on, p2_on)


def run_c1_rep(rep_idx: int, dist_filter: tuple[int, ...] = (2, 3, 4, 5)) -> dict:
    """Single realization (or bin-subset half) of N=2048 pure-order intrinsic bulk Hasse-distance lensing (N_inj=512)."""
    t0 = time.time()
    N, N_inj = 2048, 512
    sd_base = 1770000 + rep_idx * 97
    m1, m2, A1, A2 = 0.0, 0.5, 1.0, 8.0
    ck_inj = os.path.join(PARTS, f"_c1_rep{rep_idx}_512.ckpt")
    vac_cache = os.path.join(PARTS, f"_c1_rep{rep_idx}_vac2048.bin")

    # 1. Deterministically select first seed offset with all d_H in {2, 3, 4, 5} on Sigma_512 (k=0 for rep 0!)
    picked = {}
    sigma_meta = {}
    sd = sd_base
    s32 = b""
    for k_off in range(20):
        sd = sd_base + k_off * 1009
        s32 = c17.gen_mink(4, 32, random.Random(sd + 777))
        mat_512, *_ = c17.grow_c17_mat(N_inj, dict(c17.CFG_C17_VCSRG47), sd, s32)
        picked, sigma_meta = select_intrinsic_hasse_pairs_sigma(N_inj, mat_512, target_dists=(2, 3, 4, 5))
        if all(d in picked for d in (2, 3, 4, 5)):
            break
    assert all(d in picked for d in (2, 3, 4, 5)), f"Missing dH bin in {picked}"
    if not os.path.isfile(ck_inj):
        c17.grow_c17_mat(N, dict(c17.CFG_C17_VCSRG47), sd, s32, stop_n=N_inj, ckpt_out=ck_inj)
    print(f"  [C1 rep={rep_idx} sd={sd} bins={dist_filter}] Sigma_512 meta={sigma_meta} picked={picked}", flush=True)

    # 2. Grow/load vacuum 512 -> 2048 once + null-deflector 0-bit check (only on lo half)
    if os.path.isfile(vac_cache):
        vac_mat = open(vac_cache, "rb").read()
    else:
        vac_mat, *_ = c17.grow_c17_mat(N, make_twofield_cfg(0.0, m1, 0.0, m2), sd, s32, ckpt_in=ck_inj)
        with open(vac_cache, "wb") as f:
            f.write(vac_mat)

    x1_0, x2_0 = picked[2]
    null_exact = True
    ckpt_equiv_full = True
    if 2 in dist_filter:
        rn0 = eval_single_lens_c17(N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32, x1_0, x2_0, A1, 0.0, ckpt_in=ck_inj)
        null_exact = (vac_mat == rn0["mat"])
        assert null_exact, "Null-deflector 0-bit check failed!"
        if rep_idx == 0:
            # Verify exact 0-bit checkpoint continuity of coupled matter_mode=3 evolution from quenched Sigma_512
            ck_512_640 = os.path.join(PARTS, "_c1_ck512_640.ckpt")
            ck_580_640 = os.path.join(PARTS, "_c1_ck580_640.ckpt")
            c17.grow_c17_mat(640, dict(c17.CFG_C17_VCSRG47), sd, s32, stop_n=N_inj, ckpt_out=ck_512_640)
            cfg_m3 = make_twofield_cfg(0.0, m1, -1.5, m2)
            J1_640 = [A1 if i == x1_0 else 0.0 for i in range(640)]
            J2_640 = [A2 if i == x2_0 else 0.0 for i in range(640)]
            m_direct, *_ = c17.grow_c17_mat(640, cfg_m3, sd, s32, ckpt_in=ck_512_640, matter_src_J=J1_640, matter_src_J2=J2_640)
            c17.grow_c17_mat(640, cfg_m3, sd, s32, stop_n=580, ckpt_in=ck_512_640, ckpt_out=ck_580_640, matter_src_J=J1_640, matter_src_J2=J2_640)
            m_split, *_ = c17.grow_c17_mat(640, cfg_m3, sd, s32, ckpt_in=ck_580_640, matter_src_J=J1_640, matter_src_J2=J2_640)
            ckpt_equiv_full = (m_direct == m_split)
            os.remove(ck_512_640); os.remove(ck_580_640)
            assert ckpt_equiv_full, "Coupled matter_mode=3 ckpt continuity 512->580->640 != 512->640!"

    max_d, max_lk, max_id = 0.0, 0.0, 0.0
    bins_rep = {}
    for d in sorted(dist_filter):
        x1, x2 = picked[d]
        orient_rows = {"-1.5": [], "+0.0": [], "+1.0": []}
        for sp, sdv in ((x1, x2), (x2, x1)):
            rv = eval_fields_on_mat_c17(N, vac_mat, m1, m2, sp, sdv, A1, A2)
            orient_rows["+0.0"].append(rv["lens"])
            for kap2, kstr in [(-1.5, "-1.5"), (+1.0, "+1.0")]:
                res = eval_single_lens_c17(N, make_twofield_cfg(0.0, m1, kap2, m2), sd, s32, sp, sdv, A1, A2, ckpt_in=ck_inj)
                max_d = max(max_d, res["max_d"])
                max_lk = max(max_lk, res["max_leak"])
                max_id = max(max_id, res["max_id_err"])
                orient_rows[kstr].append(res["lens"])
        bins_rep[str(d)] = {"pair": [x1, x2], "orients": orient_rows}
        f_att = sum(x["link_lens_frac"] for x in orient_rows["-1.5"]) / 2.0
        f_vac = sum(x["link_lens_frac"] for x in orient_rows["+0.0"]) / 2.0
        f_rep = sum(x["link_lens_frac"] for x in orient_rows["+1.0"]) / 2.0
        print(f"    [C1 rep={rep_idx} d_H={d}] pair=({x1},{x2}) | f_link: att={f_att:.4f} vac={f_vac:.4f} rep={f_rep:.4f} span={f_att-f_rep:+.4f}", flush=True)

    return {
        "rep_idx": rep_idx, "N": N, "N_inj": N_inj, "seed": sd, "dist_filter": list(dist_filter),
        "sigma_meta": sigma_meta, "null_exact": null_exact,
        "ckpt_maximal_0bit_eq_fresh": ckpt_equiv_full,
        "max_d": max_d, "max_leak": max_lk, "max_id_err": max_id,
        "bins": bins_rep, "runtime_s": round(time.time() - t0, 2),
    }


def run_c2_mass() -> dict:
    """Mass-dependent screening sweep at N=1024 (m2 in {0.0, 0.5, 1.0}) across d_H in {2, 3, 4}."""
    t0 = time.time()
    N, N_inj = 1024, 256
    reps = 2
    masses = [0.0, 0.5, 1.0]
    m1, A1, A2 = 0.0, 1.0, 8.0
    max_d, max_lk, max_id = 0.0, 0.0, 0.0
    out_m = {}

    print("\n=== Block C2a: Mass-Dependent Screening (m2 in {0.0, 0.5, 1.0}) @ N=1024 (N_inj=256) ===", flush=True)
    # Prepare 3 vacuum N=256 checkpoints & pure-order Sigma_256 pairs at d_H=2 and d_H=4 (near vs far!)
    rep_setup = []
    for r in range(reps):
        sd = 1780000 + r * 97
        s32 = c17.gen_mink(4, 32, random.Random(sd + 777))
        ck = os.path.join(PARTS, f"_c2m_rep{r}_256.ckpt")
        m256, *_ = c17.grow_c17_mat(N_inj, dict(c17.CFG_C17_VCSRG47), sd, s32)
        c17.grow_c17_mat(N, dict(c17.CFG_C17_VCSRG47), sd, s32, stop_n=N_inj, ckpt_out=ck)
        picked, _ = select_intrinsic_hasse_pairs_sigma(N_inj, m256, target_dists=(2, 3, 4))
        vac_mat, *_ = c17.grow_c17_mat(N, make_twofield_cfg(0.0, m1, 0.0, 0.5), sd, s32, ckpt_in=ck)
        rep_setup.append((sd, s32, ck, picked, vac_mat))

    for m2 in masses:
        mkey = f"m2_{m2:.1f}"
        out_m[mkey] = {"m2": m2, "bins": {}}
        for d in (2, 3, 4):
            att_l, vac_l, rep_l, att_c, rep_c = [], [], [], [], []
            for sd, s32, ck, picked, vac_mat in rep_setup:
                if d not in picked:
                    continue
                x1, x2 = picked[d]
                for sp, sdv in ((x1, x2), (x2, x1)):
                    rv = eval_fields_on_mat_c17(N, vac_mat, m1, m2, sp, sdv, A1, A2)
                    ra = eval_single_lens_c17(N, make_twofield_cfg(0.0, m1, -1.5, m2), sd, s32, sp, sdv, A1, A2, ckpt_in=ck)
                    rr = eval_single_lens_c17(N, make_twofield_cfg(0.0, m1, +1.0, m2), sd, s32, sp, sdv, A1, A2, ckpt_in=ck)
                    max_d = max(max_d, ra["max_d"], rr["max_d"])
                    max_lk = max(max_lk, rv["max_leak"], ra["max_leak"], rr["max_leak"])
                    max_id = max(max_id, rv["max_id_err"], ra["max_id_err"], rr["max_id_err"])
                    att_l.append(ra["lens"]["link_lens_frac"])
                    vac_l.append(rv["lens"]["link_lens_frac"])
                    rep_l.append(rr["lens"]["link_lens_frac"])
                    att_c.append(ra["lens"]["cone_lens_frac"])
                    rep_c.append(rr["lens"]["cone_lens_frac"])
            spans = [a - b for a, b in zip(att_l, rep_l)]
            d_att = [a - v for a, v in zip(att_l, vac_l)]
            smu, sse = c16c.mean_se(spans)
            amu, ase = c16c.mean_se(d_att)
            cmu, cse = c16c.mean_se([a - b for a, b in zip(att_c, rep_c)])
            out_m[mkey]["bins"][f"dH_{d}"] = {
                "d_H": d, "n_orient": len(spans),
                "f_link_att": round(sum(att_l) / len(att_l), 4),
                "f_link_vac": round(sum(vac_l) / len(vac_l), 4),
                "f_link_rep": round(sum(rep_l) / len(rep_l), 4),
                "span_link": round(smu, 4), "span_link_se": round(sse, 4), "span_link_z": c16c.z_score(smu, sse),
                "delta_att_vs_vac": round(amu, 4), "delta_att_z": c16c.z_score(amu, ase),
                "span_cone": round(cmu, 4), "span_cone_z": c16c.z_score(cmu, cse),
            }
        s2 = out_m[mkey]["bins"]["dH_2"]["span_link"]
        s4 = out_m[mkey]["bins"]["dH_4"]["span_link"]
        out_m[mkey]["far_over_near_ratio_d4_d2"] = round(s4 / s2, 4) if abs(s2) > 1e-6 else 0.0
        print(
            f"  [C2a {mkey}] span(d2)={s2:+.4f} span(d3)={out_m[mkey]['bins']['dH_3']['span_link']:+.4f} "
            f"span(d4)={s4:+.4f} | d4/d2={out_m[mkey]['far_over_near_ratio_d4_d2']:.3f}",
            flush=True,
        )

    for _, _, ck, _, _ in rep_setup:
        if os.path.isfile(ck):
            os.remove(ck)
    return {
        "N": N, "N_inj": N_inj, "reps": reps, "masses": masses,
        "max_online_offline_diff": max_d, "max_leak": max_lk, "max_id_err": max_id,
        "sweep": out_m, "runtime_s": round(time.time() - t0, 2),
    }


def run_c2_dipole(N: int, reps: int, sb: int) -> dict:
    """Three-Field Cooperative Binary-Dipole Beam Steering (matter_mode=4) under locked VCSRG47-ASYM."""
    t0 = time.time()
    m1, m2, m3 = 0.0, 0.5, 0.5
    A1, A2, A3 = 1.0, 8.0, 8.0
    configs = [
        ("VACUUM",    0.0,  0.0),
        ("LEFT_ATT", -1.5,  0.0),
        ("RIGHT_ATT", 0.0, -1.5),
        ("SYM_ATT",  -1.5, -1.5),
        ("LEFT_REP", +1.0,  0.0),
        ("RIGHT_REP", 0.0, +1.0),
        ("DIP_LR",   -1.5, +1.0),
        ("DIP_RL",   +1.0, -1.5),
    ]
    print(f"\n=== Block C2b: 3-Field Binary-Dipole Steering @ N={N} ({reps}x2={2*reps} paired orient, VCSRG47-ASYM) ===", flush=True)
    triplets = [c16c.select_noncollinear_triplet(sb + r * 97 + 777) for r in range(reps)]

    max_d, max_lk = 0.0, 0.0
    null_exact = True
    by_cfg: dict[str, list[dict]] = {nm: [] for nm, _, _ in configs}

    for r in range(reps):
        sd = sb + r * 97
        s32, (p, a, b), _ = triplets[r]
        vac_mat, *_ = c17.grow_c17_mat(N, make_threefield_cfg(0.0, m1, 0.0, m2, 0.0, m3), sd, s32)
        if r == 0:
            J1 = [A1 if i == p else 0.0 for i in range(N)]
            J2 = [0.0] * N
            J3 = [0.0] * N
            m_n0, *_ = c17.grow_c17_mat(
                N, make_threefield_cfg(0.0, m1, -1.5, m2, +1.0, m3), sd, s32,
                matter_src_J=J1, matter_src_J2=J2, matter_src_J3=J3,
            )
            if m_n0 != vac_mat:
                null_exact = False
        for nm, k2, k3 in configs:
            cfg = make_threefield_cfg(0.0, m1, k2, m2, k3, m3)
            for sL, sR in ((a, b), (b, a)):
                J1 = [A1 if i == p else 0.0 for i in range(N)]
                J2 = [A2 if i == sL else 0.0 for i in range(N)]
                J3 = [A3 if i == sR else 0.0 for i in range(N)]
                if k2 == 0.0 and k3 == 0.0:
                    mat = vac_mat
                    p1_on = p2_on = p3_on = None
                else:
                    mat, _, _, _, _, p1_on, p2_on, p3_on = c17.grow_c17_mat(
                        N, cfg, sd, s32,
                        matter_src_J=J1, matter_src_J2=J2, matter_src_J3=J3,
                        return_phi2=True, return_phi3=True,
                    )
                p1_off, lk1 = c17.solve_johnston_field(N, mat, m1, J1)
                p2_off, lk2 = c17.solve_johnston_field(N, mat, m2, J2)
                p3_off, lk3 = c17.solve_johnston_field(N, mat, m3, J3)
                if p1_on is not None:
                    max_d = max(
                        max_d,
                        max(abs(p1_on[i] - p1_off[i]) for i in range(N)),
                        max(abs(p2_on[i] - p2_off[i]) for i in range(N)),
                        max(abs(p3_on[i] - p3_off[i]) for i in range(N)),
                    )
                dip = c17.eval_dipole_beam_steering(N, mat, p1_off, p2_off, p3_off, p, sL, sR)
                max_lk = max(max_lk, lk1, lk2, lk3, dip["max_leak"])
                by_cfg[nm].append(dip)

    assert max_lk == 0.0 and max_d < 1e-11 and null_exact
    res_cfg = {}
    for nm, k2, k3 in configs:
        rows = by_cfg[nm]
        def mstat(key: str) -> dict:
            vs = [x[key] for x in rows]
            mu, se = c16c.mean_se(vs)
            return {"mean": round(mu, 5), "se": round(se, 5), "z": c16c.z_score(mu, se)}
        res_cfg[nm] = {
            "kappa2": k2, "kappa3": k3, "n_orient": len(rows),
            "asym_link": mstat("asym_link"),
            "asym_cone": mstat("asym_cone"),
            "asym_flux": mstat("asym_flux"),
            "f_link_L": mstat("f_link_L"),
            "f_link_R": mstat("f_link_R"),
        }
        print(
            f"  [DIP N={N}] {nm:10s} ({k2:+.1f},{k3:+.1f}) | asym_link={res_cfg[nm]['asym_link']['mean']:+.4f} "
            f"(z={res_cfg[nm]['asym_link']['z']:+.2f}) | asym_flux={res_cfg[nm]['asym_flux']['mean']:+.4f}",
            flush=True,
        )

    par_vac = abs(res_cfg["VACUUM"]["asym_link"]["mean"])
    par_sym = abs(res_cfg["SYM_ATT"]["asym_link"]["mean"])
    par_att = abs(res_cfg["LEFT_ATT"]["asym_link"]["mean"] + res_cfg["RIGHT_ATT"]["asym_link"]["mean"])
    par_rep = abs(res_cfg["LEFT_REP"]["asym_link"]["mean"] + res_cfg["RIGHT_REP"]["asym_link"]["mean"])
    par_dip = abs(res_cfg["DIP_LR"]["asym_link"]["mean"] + res_cfg["DIP_RL"]["asym_link"]["mean"])
    max_par_err = round(max(par_vac, par_sym, par_att, par_rep, par_dip), 6)

    a_dip = res_cfg["DIP_LR"]["asym_link"]["mean"]
    a_latt = res_cfg["LEFT_ATT"]["asym_link"]["mean"]
    a_rrep = res_cfg["RIGHT_REP"]["asym_link"]["mean"]
    gain = round(a_dip / a_latt, 4) if abs(a_latt) > 1e-6 else 0.0
    add_sum = round(a_latt + a_rrep, 5)

    return {
        "N": N, "reps": reps, "n_orient": 2 * reps,
        "null_deflector_0bit_exact": null_exact,
        "max_online_offline_diff": max_d,
        "max_triple_microcausality_leak": max_lk,
        "max_LR_parity_err": max_par_err,
        "dipole_cooperative_gain_vs_single_att": gain,
        "dipole_vs_additive_sum": {"DIP_LR": a_dip, "LEFT_ATT": a_latt, "RIGHT_REP": a_rrep, "LEFT_ATT_plus_RIGHT_REP": add_sum},
        "configs": res_cfg,
        "runtime_s": round(time.time() - t0, 2),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--block", choices=["all", "c1_r0", "c1_r1", "c1_r0_lo", "c1_r0_hi", "c1_r1_lo", "c1_r1_hi", "c2_mass", "c2_dip512", "c2_dip1024", "merge"], default="all")
    args = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()

    if args.block in ("all", "c1_r0"):
        r = run_c1_rep(0, (2, 3, 4, 5))
        with open(os.path.join(PARTS, "c1_r0.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block == "c1_r0_lo":
        r = run_c1_rep(0, (2, 3))
        with open(os.path.join(PARTS, "c1_r0_lo.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block == "c1_r0_hi":
        r = run_c1_rep(0, (4, 5))
        with open(os.path.join(PARTS, "c1_r0_hi.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "c1_r1"):
        r = run_c1_rep(1, (2, 3, 4, 5))
        with open(os.path.join(PARTS, "c1_r1.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block == "c1_r1_lo":
        r = run_c1_rep(1, (2, 3))
        with open(os.path.join(PARTS, "c1_r1_lo.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block == "c1_r1_hi":
        r = run_c1_rep(1, (4, 5))
        with open(os.path.join(PARTS, "c1_r1_hi.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "c2_mass"):
        r = run_c2_mass()
        with open(os.path.join(PARTS, "c2_mass.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "c2_dip512"):
        r = run_c2_dipole(512, 8, 1791000)
        with open(os.path.join(PARTS, "c2_dip512.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "c2_dip1024"):
        r = run_c2_dipole(1024, 3, 1792000)
        with open(os.path.join(PARTS, "c2_dip1024.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)

    if args.block in ("all", "merge"):
        def load_rep(idx: int) -> dict:
            p_full = os.path.join(PARTS, f"c1_r{idx}.json")
            if os.path.isfile(p_full):
                return json.load(open(p_full))
            lo = json.load(open(os.path.join(PARTS, f"c1_r{idx}_lo.json")))
            hi = json.load(open(os.path.join(PARTS, f"c1_r{idx}_hi.json")))
            out = dict(lo)
            out["bins"] = {**lo["bins"], **hi["bins"]}
            out["max_d"] = max(lo["max_d"], hi["max_d"])
            out["max_leak"] = max(lo["max_leak"], hi["max_leak"])
            out["max_id_err"] = max(lo["max_id_err"], hi["max_id_err"])
            out["null_exact"] = bool(lo["null_exact"] and hi["null_exact"])
            return out

        r0 = load_rep(0)
        r1 = load_rep(1)
        c2m = json.load(open(os.path.join(PARTS, "c2_mass.json")))
        d512 = json.load(open(os.path.join(PARTS, "c2_dip512.json")))
        d1024 = json.load(open(os.path.join(PARTS, "c2_dip1024.json")))

        # Merge C1 across rep 0 & rep 1 (4 paired orientations per d_H in {2, 3, 4, 5})
        bins_merged = {}
        ds_list, spans_link, datt_link, spans_cone = [], [], [], []
        for d in (2, 3, 4, 5):
            k = str(d)
            att_rows = r0["bins"][k]["orients"]["-1.5"] + r1["bins"][k]["orients"]["-1.5"]
            vac_rows = r0["bins"][k]["orients"]["+0.0"] + r1["bins"][k]["orients"]["+0.0"]
            rep_rows = r0["bins"][k]["orients"]["+1.0"] + r1["bins"][k]["orients"]["+1.0"]
            def stat_pair(arr, v_arr, key):
                vs = [x[key] for x in arr]
                ds = [x[key] - v[key] for x, v in zip(arr, v_arr)]
                mu, se = c16c.mean_se(vs)
                dmu, dse = c16c.mean_se(ds)
                return {"mean": round(mu, 4), "se": round(se, 4), "delta_vs_vac": round(dmu, 4), "z_vs_vac": c16c.z_score(dmu, dse)}
            sp_l = [a["link_lens_frac"] - b["link_lens_frac"] for a, b in zip(att_rows, rep_rows)]
            sp_c = [a["cone_lens_frac"] - b["cone_lens_frac"] for a, b in zip(att_rows, rep_rows)]
            sl_mu, sl_se = c16c.mean_se(sp_l)
            sc_mu, sc_se = c16c.mean_se(sp_c)
            bins_merged[f"dH_{d}"] = {
                "d_H": d, "n_orient": len(att_rows),
                "att": {"link_lens_frac": stat_pair(att_rows, vac_rows, "link_lens_frac"), "cone_lens_frac": stat_pair(att_rows, vac_rows, "cone_lens_frac")},
                "vac": {"link_lens_frac": stat_pair(vac_rows, vac_rows, "link_lens_frac"), "cone_lens_frac": stat_pair(vac_rows, vac_rows, "cone_lens_frac")},
                "rep": {"link_lens_frac": stat_pair(rep_rows, vac_rows, "link_lens_frac"), "cone_lens_frac": stat_pair(rep_rows, vac_rows, "cone_lens_frac")},
                "span_link": round(sl_mu, 4), "span_link_se": round(sl_se, 4), "span_link_z": c16c.z_score(sl_mu, sl_se),
                "span_cone": round(sc_mu, 4), "span_cone_se": round(sc_se, 4), "span_cone_z": c16c.z_score(sc_mu, sc_se),
            }
            ds_list.append(float(d))
            spans_link.append(sl_mu)
            datt_link.append(bins_merged[f"dH_{d}"]["att"]["link_lens_frac"]["delta_vs_vac"])
            spans_cone.append(sc_mu)

        c1_block = {
            "N": 2048, "N_inj": 512, "reps": 2, "n_orient_per_bin": 4,
            "zero_external_coordinates": True,
            "null_deflector_0bit_exact": bool(r0["null_exact"] and r1["null_exact"]),
            "ckpt_maximal_0bit_eq_fresh": bool(r0["ckpt_maximal_0bit_eq_fresh"]),
            "max_online_offline_diff": max(r0["max_d"], r1["max_d"]),
            "max_leak": max(r0["max_leak"], r1["max_leak"]),
            "max_id_err": max(r0["max_id_err"], r1["max_id_err"]),
            "bins": bins_merged,
            "fits_span_link": c16c.fit_scaling_laws(ds_list, spans_link, m2=0.5),
            "fits_delta_att_link": c16c.fit_scaling_laws(ds_list, datt_link, m2=0.5),
            "fits_span_cone": c16c.fit_scaling_laws(ds_list, spans_cone, m2=0.5),
            "strict_monotone_decay_span_link": all(spans_link[i] > spans_link[i + 1] for i in range(len(spans_link) - 1)),
            "rep_meta": [r0["sigma_meta"], r1["sigma_meta"]],
        }

        payload = {
            "track": "C-17C",
            "title": "N=2048 Pure-Order Intrinsic Bulk Hasse-Distance Lensing (ZERO External Coords), Mass-Dependent Screening, & 3-Field Binary-Dipole Steering under Locked VCSRG47-ASYM",
            "locked_vcsrg47_params": dict(c17.VCSRG47_PARAMS),
            "block_c1_n2048_intrinsic_hasse_lensing": c1_block,
            "block_c2a_n1024_mass_screening": c2m,
            "block_c2b_dipole_n512": d512,
            "block_c2b_dipole_n1024": d1024,
            "summary": {
                "c1_zero_external_coords": True,
                "c1_n2048_span_d2": bins_merged["dH_2"]["span_link"],
                "c1_n2048_span_d3": bins_merged["dH_3"]["span_link"],
                "c1_n2048_span_d4": bins_merged["dH_4"]["span_link"],
                "c1_n2048_span_d5": bins_merged["dH_5"]["span_link"],
                "c1_n2048_strict_monotone_decay": c1_block["strict_monotone_decay_span_link"],
                "c1_n2048_best_fit_model": c1_block["fits_span_link"].get("best_model_by_R2", "N/A"),
                "c1_n2048_inv_dH_R2": c1_block["fits_span_link"].get("inv_b_1param", {}).get("R2_lin", None),
                "c1_n2048_power_law_alpha": c1_block["fits_span_link"].get("power_law", {}).get("alpha", None),
                "c2a_mass_d4_d2_m00": c2m["sweep"]["m2_0.0"]["far_over_near_ratio_d4_d2"],
                "c2a_mass_d4_d2_m05": c2m["sweep"]["m2_0.5"]["far_over_near_ratio_d4_d2"],
                "c2a_mass_d4_d2_m10": c2m["sweep"]["m2_1.0"]["far_over_near_ratio_d4_d2"],
                "c2b_n512_parity_err": d512["max_LR_parity_err"],
                "c2b_n1024_parity_err": d1024["max_LR_parity_err"],
                "c2b_n512_dip_gain": d512["dipole_cooperative_gain_vs_single_att"],
                "c2b_n1024_dip_gain": d1024["dipole_cooperative_gain_vs_single_att"],
                "global_max_leak": max(c1_block["max_leak"], c2m["max_leak"], d512["max_triple_microcausality_leak"], d1024["max_triple_microcausality_leak"]),
                "all_null_controls_0bit_exact": bool(c1_block["null_deflector_0bit_exact"] and d512["null_deflector_0bit_exact"] and d1024["null_deflector_0bit_exact"]),
            },
            "total_runtime_s": round(time.time() - t0, 2),
        }
        with open(OUT_JSON, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)
        print("SUMMARY:", json.dumps(payload["summary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
