#!/usr/bin/env python3
"""Track C-11C: Mirror #13 Curvature-Corrected Discrete Carre du Champ Calibration
& First Dynamical Retarded Johnston Scalar Matter-Action Backreaction in Sequential Growth.

Blocks:
  C1a: Flat M^4 exact continuum signature & finite-size convergence of Gamma_B^cov(phi, phi)
       across N in {512, 1024, 2048} and eps in {0.06, 0.12, 0.20} on constant (1),
       timelike (t), spacelike (x), and null (t-x) modes, plus exact algebraic identity
       and shift-invariance certification.
  C1b: Retarded Johnston scalar phi = K_m J & discrete stress-energy trace T_hat across
       6 flat/curved GR and emergent causal-set geometries (N=512, 8 reps, 0.0 acausal leakage).
  C2:  Dynamical retarded matter-action backreaction on canonical LOC_G35 CSRG41 with paired
       RNG seeds:
         - Exact J=0 null-source 0-bit identity certification (kappa=+2.0 vs vacuum).
         - C2a: Dimension-blind link-kinetic+mass perturbative sweep (mode=1, amp=4.0) at
                N=512 (8 paired reps) and N=1024 (4 paired reps), kappa in {-2,-1,0,+1,+2}.
         - C2b: Dimension-blind strong-source focusing-to-pinchoff phase diagram (mode=1,
                amp=10.0) at N=512 (8 paired reps), kappa in {-2,-1,-0.5,0,+0.5,+1,+2}.
         - C2c: Signed BD4 Carre-du-Champ perturbative sweep (mode=2, amp=3.0) at N=512
                (8 paired reps), kappa in {-2,-1,0,+1,+2}.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import random
import sys
import time

C11_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C11_DIR)

import c11_common_20261227 as c11  # noqa: E402

OUT_JSON = os.path.join(C11_DIR, "c11c_matter_backreaction_20261227.json")

_BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}
BASE_LOC_CSRG = {
    **_BH28,
    "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0,
    "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74,
    "gate_mode": 2, "gate_d0": 3.5, "gate_w": 0.3, "gate_alpha": 0.05,
}


def mean_se(xs: list[float]) -> tuple[float, float]:
    n = len(xs)
    if n == 0:
        return 0.0, 0.0
    m = sum(xs) / n
    if n == 1:
        return m, 0.0
    v = sum((x - m) ** 2 for x in xs) / (n * (n - 1))
    return m, math.sqrt(max(0.0, v))


def pearson(xs: list[float], ys: list[float]) -> float:
    n = len(xs)
    if n < 3:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    vx = sum((x - mx) ** 2 for x in xs)
    vy = sum((y - my) ** 2 for y in ys)
    if vx <= 1e-18 or vy <= 1e-18:
        return 0.0
    cov = sum((xs[i] - mx) * (ys[i] - my) for i in range(n))
    return cov / math.sqrt(vx * vy)


def block_c1a_flat_signature() -> dict:
    print("=== [C-11C Block C1a] Mirror #13 Carre du Champ Flat M^4 Signature & Convergence ===", flush=True)
    out = {}
    max_id_err_all = 0.0
    max_const_all = 0.0
    max_shift_err_all = 0.0
    for N, reps in ((512, 8), (1024, 8), (2048, 4)):
        out[str(N)] = {}
        mats_pts = [c11.gen_mink4_with_coords(N, 1140000 + N * 10 + r) for r in range(reps)]
        for eps in (0.06, 0.12, 0.20):
            gt_l, gx_l, gn_l, bt2_l, bx2_l, r_l = [], [], [], [], [], []
            for r, (mat, pts) in enumerate(mats_pts):
                phi_c = [1.0] * N
                phi_t = [p[0] for p in pts]
                phi_x = [p[1] for p in pts]
                phi_n = [p[0] - p[1] for p in pts]
                phi_t2 = [p[0] ** 2 for p in pts]
                phi_x2 = [p[1] ** 2 for p in pts]
                sc, *_ = c11.eval_carre_du_champ(N, mat, phi_c, 0.5, eps_in=eps)
                st, g_t, *_ = c11.eval_carre_du_champ(N, mat, phi_t, 0.5, eps_in=eps)
                sx, *_ = c11.eval_carre_du_champ(N, mat, phi_x, 0.5, eps_in=eps)
                sn, *_ = c11.eval_carre_du_champ(N, mat, phi_n, 0.5, eps_in=eps)
                st2, *_ = c11.eval_carre_du_champ(N, mat, phi_t2, 0.5, eps_in=eps)
                sx2, *_ = c11.eval_carre_du_champ(N, mat, phi_x2, 0.5, eps_in=eps)
                # Shift invariance check on replica 0
                if r == 0:
                    st_sh, g_tsh, *_ = c11.eval_carre_du_champ(N, mat, [v + 5.0 for v in phi_t], 0.5, eps_in=eps)
                    sh_err = max(abs(g_t[i] - g_tsh[i]) for i in range(N))
                    max_shift_err_all = max(max_shift_err_all, sh_err)
                    max_id_err_all = max(max_id_err_all, st_sh["max_id_err"])
                assert sc["mean_abs_gamma_bulk"] == 0.0
                max_const_all = max(max_const_all, sc["mean_abs_gamma_bulk"])
                max_id_err_all = max(max_id_err_all, sc["max_id_err"], st["max_id_err"], sx["max_id_err"], sn["max_id_err"])
                gt_l.append(st["mean_gamma_bulk"])
                gx_l.append(sx["mean_gamma_bulk"])
                gn_l.append(sn["mean_gamma_bulk"])
                bt2_l.append(st2["mean_Bphi_bulk"])
                bx2_l.append(sx2["mean_Bphi_bulk"])
                r_l.append(st["mean_Rbd_bulk"])
            mt, set_ = mean_se(gt_l)
            mx, sex_ = mean_se(gx_l)
            mn, sen_ = mean_se(gn_l)
            mbt2, _ = mean_se(bt2_l)
            mbx2, _ = mean_se(bx2_l)
            mr, _ = mean_se(r_l)
            row = {
                "N": N, "reps": reps, "eps": eps,
                "gamma_timelike_mean": round(mt, 5), "gamma_timelike_se": round(set_, 5),
                "gamma_spacelike_mean": round(mx, 5), "gamma_spacelike_se": round(sex_, 5),
                "gamma_null_mean": round(mn, 5), "gamma_null_se": round(sen_, 5),
                "B_t2_mean": round(mbt2, 5), "B_x2_mean": round(mbx2, 5),
                "R_BD_mean": round(mr, 5),
            }
            out[str(N)][f"eps_{eps:.2f}"] = row
            print(
                f"  M^4 N={N:4d} eps={eps:.2f} (reps={reps}) | G(t)={mt:+.3f}±{set_:.3f} "
                f"G(x)={mx:+.3f}±{sex_:.3f} G(t-x)={mn:+.3f}±{sen_:.3f} | B(t2)={mbt2:+.3f} B(x2)={mbx2:+.3f}",
                flush=True,
            )
    assert max_const_all == 0.0 and max_id_err_all < 1e-11 and max_shift_err_all < 1e-10
    return {
        "grid": out,
        "max_const_gamma_err": max_const_all,
        "max_algebraic_identity_err": max_id_err_all,
        "max_shift_invariance_err": max_shift_err_all,
    }


def bulk_and_cone_metrics(N: int, mat: bytes, phi: list[float], x0: int, m_mass: float = 0.5) -> dict:
    st, gam, bphi, rbd, ttr = c11.eval_carre_du_champ(N, mat, phi, m_mass=m_mass)
    in_c = [bool(mat[x0 * N + j]) for j in range(N)]
    leak = max((abs(phi[j]) for j in range(N) if not in_c[j]), default=0.0)
    assert leak == 0.0, f"Acausal phi leakage: {leak}"

    # Bulk mask matching Mirror #9
    pc = [0] * N
    fc = [0] * N
    mv = memoryview(mat)
    for i in range(N):
        row = i * N
        fi = 0
        for j in range(i + 1, N):
            if mv[row + j]:
                fi += 1
                pc[j] += 1
        fc[i] = fi
    pc_thr = max(10, sorted(pc)[int(0.65 * N)])
    b_in = [j for j in range(N) if pc[j] >= pc_thr and fc[j] >= 4 and in_c[j]]
    b_out = [j for j in range(N) if pc[j] >= pc_thr and fc[j] >= 4 and not in_c[j]]

    # Proper-time distance tau(x0, j) inside J+(x0) via DP
    tau = [0] * N
    for j in range(x0 + 1, N):
        if not in_c[j]:
            continue
        best = 1
        for k in range(x0 + 1, j):
            if tau[k] > 0 and mv[k * N + j]:
                if tau[k] + 1 > best:
                    best = tau[k] + 1
        tau[j] = best

    shell_R = {}
    shell_T = {}
    for s_tag, pred in (("tau1", lambda t: t == 1), ("tau2", lambda t: t == 2),
                        ("tau3", lambda t: t == 3), ("tau4p", lambda t: t >= 4)):
        idxs = [j for j in range(x0 + 1, N) if in_c[j] and pred(tau[j])]
        shell_R[s_tag] = (sum(rbd[j] for j in idxs) / len(idxs)) if idxs else None
        shell_T[s_tag] = (sum(ttr[j] for j in idxs) / len(idxs)) if idxs else None

    r_in = (sum(rbd[j] for j in b_in) / len(b_in)) if b_in else None
    r_out = (sum(rbd[j] for j in b_out) / len(b_out)) if b_out else None
    t_in = (sum(ttr[j] for j in b_in) / len(b_in)) if b_in else None
    g_in = (sum(gam[j] for j in b_in) / len(b_in)) if b_in else None
    c_in = pearson([rbd[j] for j in b_in], [ttr[j] for j in b_in]) if len(b_in) >= 5 else None
    return {
        "n_cone_total": sum(in_c),
        "cone_frac_post32": sum(1 for j in range(32, N) if in_c[j]) / float(N - 32),
        "n_bulk_in": len(b_in),
        "n_bulk_out": len(b_out),
        "R_bulk_all": st["mean_Rbd_bulk"],
        "R_in": r_in,
        "R_out": r_out,
        "T_in": t_in,
        "Gamma_in": g_in,
        "corr_in_R_T": c_in,
        "max_id_err": st["max_id_err"],
        "acausal_phi_leakage": leak,
        "max_abs_phi": max(abs(v) for v in phi),
        "shell_R": shell_R,
        "shell_T": shell_T,
    }


def block_c1b_gr_and_emergent_T() -> dict:
    print("\n=== [C-11C Block C1b] Retarded Johnston Scalar T_hat on Curved GR & Emergent Sets (N=512, 8 reps) ===", flush=True)
    geoms = [
        ("MINK_4D", lambda r: c11.gen_mink(4, 512, random.Random(1145000 + r))),
        ("DS4_L060", lambda r: c11.gen_ds4_c9(512, 0.60, 1145100 + r)),
        ("ADS4_H070", lambda r: c11.gen_ads4_c9(512, 0.70, 1145200 + r)),
        ("PPW4_plus", lambda r: c11.gen_ppw4_pol_c9(512, 2.0, 2.0, 0.0, 1145300 + r)),
        ("SCHW_M015", lambda r: c11.gen_weak_schw_c9(512, 0.15, 2.2, 1145400 + r)),
        ("C11_LOC_G35_CSRG41", lambda r: c11.grow_c11_mat(512, BASE_LOC_CSRG, 1145500 + r * 97)[0]),
    ]
    out = {}
    J = [0.0] * 512
    J[16] = 4.0
    for nm, gen_fn in geoms:
        rows = []
        for r in range(8):
            mat = gen_fn(r)
            phi, leak = c11.solve_johnston_field(512, mat, 0.5, J)
            assert leak == 0.0
            rows.append(bulk_and_cone_metrics(512, mat, phi, 16, 0.5))
        rin_v = [x["R_in"] for x in rows if x["R_in"] is not None]
        tin_v = [x["T_in"] for x in rows if x["T_in"] is not None]
        gin_v = [x["Gamma_in"] for x in rows if x["Gamma_in"] is not None]
        rall_v = [x["R_bulk_all"] for x in rows]
        c_v = [x["corr_in_R_T"] for x in rows if x["corr_in_R_T"] is not None]
        mr, ser = mean_se(rall_v)
        mt, set_ = mean_se(tin_v)
        mg, seg = mean_se(gin_v)
        mc, sec = mean_se(c_v)
        out[nm] = {
            "reps": 8,
            "mean_cone_frac": round(sum(x["cone_frac_post32"] for x in rows) / 8.0, 4),
            "R_bulk_mean": round(mr, 4), "R_bulk_se": round(ser, 4),
            "Gamma_in_mean": round(mg, 5), "Gamma_in_se": round(seg, 5),
            "T_in_mean": round(mt, 5), "T_in_se": round(set_, 5),
            "corr_in_R_T_mean": round(mc, 4), "corr_in_R_T_se": round(sec, 4),
            "max_acausal_leakage": max(x["acausal_phi_leakage"] for x in rows),
            "max_id_err": max(x["max_id_err"] for x in rows),
        }
        print(
            f"  {nm:20s} | cone={out[nm]['mean_cone_frac']:.3f} R_bulk={mr:+.3f}±{ser:.3f} | "
            f"Gamma_in={mg:+.4f} T_in={mt:+.4f} corr(R,T)={mc:+.3f} | leak={out[nm]['max_acausal_leakage']:.1e}",
            flush=True,
        )
    return out


def run_backreaction_sweep(label: str, N: int, reps: int, seed_base: int,
                           matter_mode: int, amp: float, kappas: list[float]) -> dict:
    print(f"\n=== [C-11C {label}] N={N}, reps={reps}, matter_mode={matter_mode}, amp={amp} ===", flush=True)
    x0 = 16
    J = [0.0] * N
    J[x0] = amp
    seeds = [seed_base + r * 97 for r in range(reps)]
    seed_mats = [c11.gen_mink(4, 32, random.Random(s + 777)) for s in seeds]

    # Run vacuum baseline (kappa = 0.0) first on every paired seed
    vac_rows = []
    vac_mats = []
    for r in range(reps):
        cfg0 = dict(BASE_LOC_CSRG, matter_mode=matter_mode, matter_kappa=0.0, matter_m=0.5)
        m0, _, _, _, _, phi0 = c11.grow_c11_mat(N, cfg0, seeds[r], seed_mats[r], matter_src_J=J)
        phi_off, leak = c11.solve_johnston_field(N, m0, 0.5, J)
        assert leak == 0.0 and max(abs(phi0[i] - phi_off[i]) for i in range(N)) < 1e-13
        vac_mats.append(m0)
        bm = bulk_and_cone_metrics(N, m0, phi0, x0, 0.5)
        bm["d_MM"] = c11.xray_c9(N, m0, seeds[r] + 5)["d_MM"]
        vac_rows.append(bm)

    # Exact J=0 null-source control at kappa = +2.0 across ALL paired seeds
    null_zero_bit_ok = True
    for r in range(reps):
        cfg_null = dict(BASE_LOC_CSRG, matter_mode=matter_mode, matter_kappa=2.0, matter_m=0.5)
        mn, _, _, _, _, phin = c11.grow_c11_mat(N, cfg_null, seeds[r], seed_mats[r], matter_src_J=[0.0] * N)
        if mn != vac_mats[r] or max(abs(v) for v in phin) != 0.0:
            null_zero_bit_ok = False
    assert null_zero_bit_ok, f"{label}: J=0 null-source control violated bit-identity!"

    sweep_out = {}
    for kappa in kappas:
        k_key = f"k_{kappa:+.1f}"
        d_l, cone_l, cone_rat_l, rin_l, rout_l = [], [], [], [], []
        dr_in_l, dr_out_l, corr_l, nin_l, nout_l, tin_l = [], [], [], [], [], []
        shell_dR = {s: [] for s in ("tau1", "tau2", "tau3", "tau4p")}
        max_leak = 0.0
        max_phi_diff = 0.0
        max_id_err = 0.0
        n_pinched = 0

        for r in range(reps):
            if kappa == 0.0:
                bm = vac_rows[r]
                m = vac_mats[r]
            else:
                cfg = dict(BASE_LOC_CSRG, matter_mode=matter_mode, matter_kappa=kappa, matter_m=0.5)
                m, _, _, _, _, phi = c11.grow_c11_mat(N, cfg, seeds[r], seed_mats[r], matter_src_J=J)
                phi_off, leak = c11.solve_johnston_field(N, m, 0.5, J)
                max_leak = max(max_leak, leak)
                max_phi_diff = max(max_phi_diff, max(abs(phi[i] - phi_off[i]) for i in range(N)))
                assert leak == 0.0 and max_phi_diff < 1e-13
                bm = bulk_and_cone_metrics(N, m, phi, x0, 0.5)
                bm["d_MM"] = c11.xray_c9(N, m, seeds[r] + 5)["d_MM"]

            v0 = vac_rows[r]
            d_l.append(bm["d_MM"])
            cone_l.append(bm["cone_frac_post32"])
            cone_rat_l.append(bm["n_cone_total"] / max(1.0, float(v0["n_cone_total"])))
            nin_l.append(float(bm["n_bulk_in"]))
            nout_l.append(float(bm["n_bulk_out"]))
            max_id_err = max(max_id_err, bm["max_id_err"])
            if bm["n_bulk_in"] == 0:
                n_pinched += 1
            if bm["R_in"] is not None:
                rin_l.append(bm["R_in"])
                if v0["R_in"] is not None:
                    dr_in_l.append(bm["R_in"] - v0["R_in"])
            if bm["R_out"] is not None:
                rout_l.append(bm["R_out"])
                if v0["R_out"] is not None:
                    dr_out_l.append(bm["R_out"] - v0["R_out"])
            if bm["T_in"] is not None:
                tin_l.append(bm["T_in"])
            if bm["corr_in_R_T"] is not None:
                corr_l.append(bm["corr_in_R_T"])
            for s in shell_dR:
                if bm["shell_R"][s] is not None and v0["shell_R"][s] is not None:
                    shell_dR[s].append(bm["shell_R"][s] - v0["shell_R"][s])

        md, sed = mean_se(d_l)
        mc, sec = mean_se(cone_l)
        mcr, secr = mean_se(cone_rat_l)
        mrin, serin = mean_se(rin_l)
        mrout, serout = mean_se(rout_l)
        mdrin, sedrin = mean_se(dr_in_l)
        mdrout, sedrout = mean_se(dr_out_l)
        mcorr, secorr = mean_se(corr_l)
        mtin, _ = mean_se(tin_l)

        row = {
            "kappa": kappa,
            "d_MM_mean": round(md, 4), "d_MM_se": round(sed, 4),
            "cone_frac_mean": round(mc, 4), "cone_frac_se": round(sec, 4),
            "cone_vol_ratio_vs_vac_mean": round(mcr, 4), "cone_vol_ratio_vs_vac_se": round(secr, 4),
            "n_bulk_in_mean": round(sum(nin_l) / reps, 2),
            "n_bulk_out_mean": round(sum(nout_l) / reps, 2),
            "n_reps_cone_pinched": n_pinched,
            "R_in_mean": round(mrin, 4) if rin_l else None,
            "R_in_se": round(serin, 4) if rin_l else None,
            "R_out_mean": round(mrout, 4) if rout_l else None,
            "R_out_se": round(serout, 4) if rout_l else None,
            "paired_dR_in_mean": round(mdrin, 4) if dr_in_l else None,
            "paired_dR_in_se": round(sedrin, 4) if dr_in_l else None,
            "paired_dR_out_mean": round(mdrout, 4) if dr_out_l else None,
            "paired_dR_out_se": round(sedrout, 4) if dr_out_l else None,
            "T_in_mean": round(mtin, 5) if tin_l else None,
            "corr_in_R_T_mean": round(mcorr, 4) if corr_l else None,
            "corr_in_R_T_se": round(secorr, 4) if corr_l else None,
            "paired_shell_dR": {s: round(mean_se(vs)[0], 4) if vs else None for s, vs in shell_dR.items()},
            "max_acausal_phi_leakage": max_leak,
            "max_online_offline_phi_diff": max_phi_diff,
            "max_id_err": max_id_err,
        }
        sweep_out[k_key] = row
        s_drin = f"{mdrin:+.3f}±{sedrin:.3f}" if dr_in_l else "PINCHED"
        s_drout = f"{mdrout:+.3f}±{sedrout:.3f}" if dr_out_l else "NONE"
        s_corr = f"{mcorr:+.3f}±{secorr:.3f}" if corr_l else "N/A"
        print(
            f"  k={kappa:+4.1f} | d={md:.3f} | cone={mc:.3f} (x{mcr:.2f}, pinch={n_pinched}/{reps}) | "
            f"dR_in={s_drin:13s} dR_out={s_drout:13s} | corr(R,T)={s_corr} | leak={max_leak:.1e}",
            flush=True,
        )
    return {
        "label": label, "N": N, "reps": reps, "x0": x0,
        "matter_mode": matter_mode, "source_amp": amp, "m_mass": 0.5,
        "null_source_J0_zero_bit_exact": null_zero_bit_ok,
        "sweep": sweep_out,
    }


def main():
    t0 = time.time()
    c1a = block_c1a_flat_signature()
    c1b = block_c1b_gr_and_emergent_T()
    c2a_512 = run_backreaction_sweep("C2a_MODE1_PERT_N512", 512, 8, 1150000, 1, 4.0, [-2.0, -1.0, 0.0, 1.0, 2.0])
    c2a_1024 = run_backreaction_sweep("C2a_MODE1_PERT_N1024", 1024, 4, 1152000, 1, 4.0, [-2.0, -1.0, 0.0, 1.0, 2.0])
    c2b_512 = run_backreaction_sweep("C2b_MODE1_STRONG_N512", 512, 8, 1154000, 1, 10.0, [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0])
    c2c_512 = run_backreaction_sweep("C2c_MODE2_CDC_N512", 512, 8, 1156000, 2, 3.0, [-2.0, -1.0, 0.0, 1.0, 2.0])

    payload = {
        "track": "C-11C",
        "title": "Mirror #13 Curvature-Corrected Discrete Carre du Champ Calibration & Dynamical Retarded Matter Backreaction",
        "block_c1a_flat_signature": c1a,
        "block_c1b_gr_and_emergent_T": c1b,
        "block_c2_dynamical_backreaction": {
            "C2a_mode1_pert_N512": c2a_512,
            "C2a_mode1_pert_N1024": c2a_1024,
            "C2b_mode1_strong_N512": c2b_512,
            "C2c_mode2_cdc_N512": c2c_512,
        },
        "total_runtime_s": round(time.time() - t0, 2),
    }
    raw = json.dumps(payload, indent=2, sort_keys=True).encode("utf-8")
    with open(OUT_JSON, "wb") as f:
        f.write(raw)
    sha = hashlib.sha256(raw).hexdigest()
    print(f"\n[C-11C COMPLETE] {OUT_JSON} ({len(raw)} B, sha256={sha[:16]}...) in {payload['total_runtime_s']}s", flush=True)


if __name__ == "__main__":
    main()
