#!/usr/bin/env python3
"""
Disjoint Dev-Seed N=4,096 Screen & Checkpointed N=8,192 Verifier for P33 Model Class II
Decoupled Dual-Channel Pure-Order Cover Action (gm=70, 71, 72, ...).
ZERO v2.1 sealed seeds touched; inv_mm === 0 asserted on every run.
"""
from __future__ import annotations
import os, sys, json, base64, hashlib, time, multiprocessing as mp, numpy as np

FROZ = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/qns_v2_1_frozen_gm50_20270101"
OUTD = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/qns_p33_decoupled_action_dev_20270102"
SO_33 = os.path.join(OUTD, "libc33_p33_decoupled_core.so")

with open(os.path.join(FROZ, "prereg_v2_1_fresh_seeds_20270101.json"), "r", encoding="utf-8") as _f:
    V21_MANIFEST = json.load(_f)
V21_SEEDS = set()
for pr in V21_MANIFEST["pairs_8k"] + [V21_MANIFEST["pair_16k"]]:
    for k in ("arm_4D", "arm_UV"):
        V21_SEEDS.add(pr[k]["run_seed"])
        if "mink4_seed" in pr[k]:
            V21_SEEDS.add(pr[k]["mink4_seed"])
        if "seed_base" in pr[k]:
            V21_SEEDS.add(pr[k]["seed_base"])


def get_seed_bank():
    sys.path.insert(0, FROZ)
    import c21_desktop_lib as dlib
    with open(os.path.join(FROZ, "blind_cov44_uv_seed_v1_5.json"), "r", encoding="utf-8") as _f:
        s_buv1 = json.load(_f)["seeds"][0]["b64"]
    return {
        "B4D1":    ("4D", 2026401, base64.b64encode(dlib.gen_mink4_seed(32, 2026401 + 777)).decode()),
        "F4D1":    ("4D", 2026101, base64.b64encode(dlib.gen_mink4_seed(32, 2026101 + 777)).decode()),
        "D31_4D1": ("4D", 3100101, base64.b64encode(dlib.gen_mink4_seed(32, 3100101 + 777)).decode()),
        "D32_4D2": ("4D", 3100102, base64.b64encode(dlib.gen_mink4_seed(32, 3100102 + 777)).decode()),
        "BUV1":    ("UV", 2026901, s_buv1),
        "D31_UV1": ("UV", 3100201, base64.b64encode(dlib.gen_uv_2d_seed(32, 3100201 + 777)).decode()),
    }


def worker_4k(job):
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    tag, arm, gm, N, seed, s32_b64 = job
    assert seed not in V21_SEEDS, f"FATAL LEAKAGE: seed {seed} in v2.1!"
    sys.path.insert(0, FROZ)
    import c21_desktop_lib as dlib
    import desktop_p30_pd_gm50 as p30

    lib = dlib.load_lib(SO_33)
    p30.bind_extra_p30(lib)
    s32 = base64.b64decode(s32_b64)
    cfg = dict(dlib.CFG_PHASE21_BASE, gate_mode=gm, gate_d0=-999.0)

    lib.c18_reset_inv_mm_audit(1)
    t0 = time.time()
    m, tr, gt, dl = dlib.grow_mat(lib, N, cfg, seed, s32)
    inv_calls = int(lib.c18_get_inv_mm_calls())
    assert inv_calls == 0, f"FATAL inv_mm={inv_calls}"
    lib.c18_reset_inv_mm_audit(0)

    A_full = np.frombuffer(m, dtype=np.uint8).reshape(N, N)
    snaps = {}
    for sn in [1024, 1536, 2048, 3072, N]:
        A = A_full[:sn, :sn]
        A32 = A.astype(np.float32)
        P2 = A32 @ A32
        tp = int(A.sum())
        n0 = int(((A == 1) & (P2 < 0.5)).sum())
        n1 = int(((A == 1) & (P2 >= 0.5) & (P2 < 1.5)).sum())
        f0 = n0 / max(1, tp)
        I4 = (n0 * n0) / (sn * max(1, tp))
        b_gs_cum = 1.0 - 2.0 * (n1 / max(1, n0))
        n_lo = (3 * sn) // 4
        n0_l = int(((A[:, n_lo:] == 1) & (P2[:, n_lo:] < 0.5)).sum())
        n1_l = int(((A[:, n_lo:] == 1) & (P2[:, n_lo:] >= 0.5) & (P2[:, n_lo:] < 1.5)).sum())
        b_gs_sh = 1.0 - 2.0 * (n1_l / max(1, n0_l))
        snaps[sn] = {
            "I4": round(I4, 3), "f0": round(f0, 5), "k_in": round(n0 / sn, 2),
            "b_cum": round(b_gs_cum, 4), "b_sh": round(b_gs_sh, 4),
            "lam": round(float(tr[sn - 1]), 3), "gate": round(float(gt[sn - 1]), 3),
            "beff": round(float(dl[sn - 1]), 4),
        }

    ev4 = dlib.eval_4gates_and_m22(lib, N, m, seed)
    sub_off = p30.detailed_subdiamond_eval(lib, dlib, N, m, seed + 17000)
    k_in, d_glob, Xi, rho = p30.fast_xray_kin_dglob(lib, N, m, seed)

    s10_p = s11_p = s11_mssa = s11_n3d = 0
    for sb in [seed + 17000, 70001, 71001, 72001, 73001]:
        sd = p30.detailed_subdiamond_eval(lib, dlib, N, m, sb)
        if sd["Sub_G10"]:
            s10_p += 1
        if sd["Sub_G11"]:
            s11_p += 1
        if "minSSA_nonneg" in sd["g11_failed_clauses"]:
            s11_mssa += 1
        if sd["near11"] == "MINK_3D":
            s11_n3d += 1

    lam_m = float(np.mean(tr[N // 2:N]))
    gt_m = float(np.mean(gt[N // 2:N]))
    gt_std = float(np.std(gt[N // 2:N]))
    dt = time.time() - t0
    return {
        "tag": tag, "arm": arm, "gm": gm, "N": N, "seed": seed, "inv_mm": inv_calls,
        "mat_sha256": hashlib.sha256(m).hexdigest(),
        "wall_s": round(dt, 1),
        "lam1k": snaps[1024]["lam"], "I4_2k": snaps[2048]["I4"], "I4": snaps[N]["I4"],
        "f0": snaps[N]["f0"], "k_in": round(k_in, 2), "d_glob": round(d_glob, 3),
        "lam_m": round(lam_m, 3), "gate_m": round(gt_m, 3), "gate_std": round(gt_std, 4),
        "lfeff_m": round(lam_m * gt_m, 3),
        "gate_e": snaps[N]["gate"], "beff_e": snaps[N]["beff"],
        "b_cum": snaps[N]["b_cum"], "b_sh": snaps[N]["b_sh"],
        "R": ev4["R_C10"], "G9": ev4["G9_pass"],
        "k2": ev4["k2"], "M12": ev4["M12_nearest"], "G12": ev4["G12_pass"],
        "S10": ev4["Sub_G10"], "S11": ev4["Sub_G11"], "near11": sub_off["near11"],
        "m11": sub_off["m11_margin_d3_minus_d4"], "f11": sub_off["g11_failed_clauses"],
        "4of4": ev4["zero_deficit_4of4"],
        "s10_5s": f"{s10_p}/5", "s11_5s": f"{s11_p}/5", "mSSA": s11_mssa, "n3D": s11_n3d,
        "snaps": snaps,
    }


def run_8k_ckpt(tag, gm, stops):
    os.environ["OMP_NUM_THREADS"] = "2"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ.setdefault("OMP_STACKSIZE", "32M")
    sys.path.insert(0, FROZ)
    import c21_desktop_lib as dlib
    import desktop_p30_pd_gm50 as p30

    bank = get_seed_bank()
    arm, run_seed, b64 = bank[tag]
    assert run_seed not in V21_SEEDS
    s32 = base64.b64decode(b64)
    lib = dlib.load_lib(SO_33)
    p30.bind_extra_p30(lib)
    N_max = 8192
    cfg = dict(dlib.CFG_PHASE21_BASE, gate_mode=gm, gate_d0=-999.0)

    ck_dir = os.path.join(OUTD, f"ckpts_8k_{tag}_gm{gm}")
    os.makedirs(ck_dir, exist_ok=True)
    prev_ckpt = ""
    for cand_n in [2048, 3072, 4096, 5120, 6144, 7168]:
        cp = os.path.join(ck_dir, f"{tag}_gm{gm}_{cand_n}.ckpt")
        if cand_n < stops[0] and os.path.exists(cp):
            prev_ckpt = cp

    mat, tr, gt, dl = b"", [], [], []
    for sn in stops:
        ck_out = os.path.join(ck_dir, f"{tag}_gm{gm}_{sn}.ckpt") if sn < N_max else ""
        if ck_out and os.path.exists(ck_out):
            print(f"[SKIP EXISTS] {ck_out}", flush=True)
            prev_ckpt = ck_out
            continue
        t0 = time.time()
        lib.c18_reset_inv_mm_audit(1)
        mat, tr, gt, dl = dlib.grow_mat(lib, N_max, cfg, run_seed, s32, stop_n=sn, ckpt_in=prev_ckpt, ckpt_out=ck_out)
        inv_c = int(lib.c18_get_inv_mm_calls())
        assert inv_c == 0, f"FATAL inv_mm={inv_c}"
        dt = time.time() - t0
        w0 = max(32, sn - 512)
        print(f"[CHUNK] {tag} gm={gm} -> N={sn}/{N_max} ({dt:.1f}s) "
              f"lam_e={tr[sn-1]:.4f}(m={np.mean(tr[w0:sn]):.3f}) "
              f"gt_e={gt[sn-1]:.4f}(m={np.mean(gt[w0:sn]):.3f}) "
              f"beff_e={dl[sn-1]:+.4f}(m={np.mean(dl[w0:sn]):+.3f}) inv_mm={inv_c}", flush=True)
        prev_ckpt = ck_out

    if stops[-1] == N_max:
        t_ev = time.time()
        lib.c18_reset_inv_mm_audit(0)
        k_in, d_glob, xi, rho = p30.fast_xray_kin_dglob(lib, N_max, mat, run_seed)
        I4 = (2.0 * xi / rho) if rho > 1e-12 else 0.0
        f0 = (2.0 * k_in) / (rho * (N_max - 1)) if rho > 1e-12 else 0.0
        ev = dlib.eval_4gates_and_m22(lib, N_max, mat, run_seed)
        calib = p30.calibrate_mink4_tail_envelope(dlib, M=256)
        sub_off = p30.detailed_subdiamond_eval(lib, dlib, N_max, mat, run_seed + 17000, max_diams=6)
        nk = p30.eval_sub_nk_tail(N_max, mat, sub_off["sub_indices"], calib)
        sub5 = [sub_off] + [p30.detailed_subdiamond_eval(lib, dlib, N_max, mat, sb, max_diams=6)
                            for sb in (70001, 71001, 72001, 73001)]
        s5_g10 = sum(1 for x in sub5 if x["Sub_G10"])
        s5_g11 = sum(1 for x in sub5 if x["Sub_G11"])
        s5_mssa = sum(1 for x in sub5 if "minSSA_nonneg" in x.get("g11_failed_clauses", []))
        s5_n3d = sum(1 for x in sub5 if x.get("near11") == "MINK_3D")
        s5_4of4 = sum(1 for x in sub5 if ev["G9_pass"] and ev["G12_pass"] and x["Sub_G10"] and x["Sub_G11"])
        gb = p30.compute_grokbot_da_de(gt, dl, N_max, k_in, sub_off["n_sub"], d_glob, gm)
        trace = {sn: {"lam": round(float(tr[sn-1]), 4), "gate": round(float(gt[sn-1]), 4), "beff": round(float(dl[sn-1]), 4)}
                 for sn in range(1024, N_max + 1, 1024)}
        res = {
            "tag": tag, "arm": arm, "gm": gm, "N": N_max, "run_seed": run_seed, "inv_mm_calls": 0,
            "mat_sha256": hashlib.sha256(mat).hexdigest(),
            "k_in": round(k_in, 3), "d_glob": round(d_glob, 4), "I4": round(I4, 4), "f0": round(f0, 5),
            "lam_e": round(float(tr[N_max-1]), 4), "gate_e": round(float(gt[N_max-1]), 4), "beff_e": round(float(dl[N_max-1]), 4),
            "lam_m_half": round(float(np.mean(tr[N_max//2:N_max])), 4),
            "gate_m_half": round(float(np.mean(gt[N_max//2:N_max])), 4),
            "gate_std_half": round(float(np.std(gt[N_max//2:N_max])), 4),
            "gates": ev, "sub_off": {k: v for k, v in sub_off.items() if k != "sub_indices"},
            "sub5": {"G10": f"{s5_g10}/5", "G11": f"{s5_g11}/5", "mSSA": s5_mssa, "n3D": s5_n3d, "4of4": f"{s5_4of4}/5"},
            "nk_tail": nk, "grokbot": gb, "trace_1k": trace, "eval_wall_s": round(time.time() - t_ev, 1),
        }
        out_p = os.path.join(OUTD, f"p33_8k_{tag}_gm{gm}.json")
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2)
        print(f"\n=== P33 N=8,192 VERDICT: {tag} gm={gm} ===", flush=True)
        print(f"I4={res['I4']:.3f} f0={res['f0']:.5f} k_in={res['k_in']:.2f} d={res['d_glob']:.3f} "
              f"gtM={res['gate_m_half']:.3f}(sd={res['gate_std_half']:.3f}) gtE={res['gate_e']:.3f} bE={res['beff_e']:+.3f} | "
              f"R={ev['R_C10']:+.4f}({'T' if ev['G9_pass'] else 'F'}) k2={ev['k2']:.3f}({ev['M12_nearest']},{'T' if ev['G12_pass'] else 'F'}) "
              f"S10={'T' if ev['Sub_G10'] else 'F'}({res['sub5']['G10']}) S11={'T' if ev['Sub_G11'] else 'F'}({res['sub5']['G11']},m={sub_off['m11_margin_d3_minus_d4']:+.2f},mSSA={s5_mssa},n3D={s5_n3d}) "
              f"nk={nk['ens_tail_L1_prob']:.3f}({'T' if nk['ens_pass_2x_L1_shape'] else 'F'}) 4/4={'PASS' if ev['zero_deficit_4of4'] else 'FAIL'}", flush=True)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "4k":
        spec = sys.argv[2]
        out_tag = sys.argv[3]
        bank = get_seed_bank()
        jobs = []
        for item in spec.split(","):
            t, g = item.split(":")
            arm, sd, b64 = bank[t]
            jobs.append((t, arm, int(g), 4096, sd, b64))
        print(f"Running {len(jobs)} N=4096 P33 decoupled-action jobs (inv_mm===0, 0 v2.1 seeds)...", flush=True)
        ctx = mp.get_context("spawn")
        res = []
        with ctx.Pool(2) as pool:
            for r in pool.imap(worker_4k, jobs):
                res.append(r)
                print(
                    f"{r['tag']:<8} gm={r['gm']} | lam1k={r['lam1k']:.2f} I4@2k={r['I4_2k']:5.2f} I4@4k={r['I4']:5.2f} "
                    f"f0={r['f0']:.4f} d={r['d_glob']:.3f} gtM={r['gate_m']:.3f}(sd={r['gate_std']:.3f}) gtE={r['gate_e']:.3f} b_e={r['beff_e']:+.3f} bsh={r['b_sh']:+.3f} | "
                    f"R={r['R']:+.3f}({'T' if r['G9'] else 'F'}) k2={r['k2']:.3f}({r['M12']},{'T' if r['G12'] else 'F'}) "
                    f"S10={'T' if r['S10'] else 'F'}({r['s10_5s']}) S11={'T' if r['S11'] else 'F'}({r['s11_5s']},m={r['m11']:+.2f},mSSA={r['mSSA']},n3D={r['n3D']}) "
                    f"4/4={'PASS' if r['4of4'] else 'FAIL'} ({r['wall_s']}s)",
                    flush=True
                )
        out_p = os.path.join(OUTD, f"p33_4k_{out_tag}.json")
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(res, f, indent=2)
        print(f"SAVED {out_p}", flush=True)
    elif mode == "8k":
        tag, gm = sys.argv[2], int(sys.argv[3])
        stops = [int(x) for x in sys.argv[4].split(",")]
        run_8k_ckpt(tag, gm, stops)
