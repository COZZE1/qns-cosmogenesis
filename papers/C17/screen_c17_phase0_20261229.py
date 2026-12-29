#!/usr/bin/env python3
"""Phase-0 parameter lock screening for VCSRG47-ASYM (mode == 47).

Screens lam_flr in {0.35, 0.45, 0.55} (zero new parameters beyond C-16's lam_flr!)
using exact matched C-16D seeds (S978: 978001/978778; U2: 1360001/1360555) across:
  (A) Matched N=2048 fresh runs on BOTH 4D (S978) & UV (U2)
  (B) Obstruction #16 stress-discharge recovery from C16_S978_4096.ckpt (4096 -> 4352)
  (C) Fresh N=4096 matched runs on BOTH S978 & U2 for the top-2 candidates
using 2-core OMP=1 parallelism (safe < 420s wall clock).
"""
from __future__ import annotations

import json
import os
import random
import subprocess
import sys
import time

C17_DIR = os.path.dirname(os.path.abspath(__file__))
C16_S978_CKPT = (
    "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/"
    "c16_phase16_vcsrg46flr_mirror18_ollivier_multilens_n8192_20261228/_c16d_ckpts/"
    "C16_VCSRG46_N4096_S978_4096.ckpt"
)


def run_worker_one(mode_tag: str, lam_flr: float, N: int, arm: str, out_json: str) -> None:
    import c17_common_20261229 as c17
    t0 = time.time()
    cfg = dict(c17.CFG_C17_VCSRG47, vcsrg_lam_flr=lam_flr)
    if arm == "S978":
        seed = 978001
        s32 = c17.gen_mink(4, 32, random.Random(seed + 777))
    elif arm == "U2":
        seed = 1360001
        s32 = c17.draw_cov44_uv_seeds(1, seed_base=1360555)[0][0]
    else:
        raise ValueError(arm)

    if mode_tag == "STRESS":
        _, tr, *_ = c17.grow_c17_mat(8192, cfg, 978001, None, stop_n=4352, ckpt_in=C16_S978_CKPT)
        lam_start = float(tr[4095])
        lam_end = float(tr[4351])
        lam_min = float(min(tr[4096:4352]))
        lam_max = float(max(tr[4096:4352]))
        res = {
            "mode_tag": mode_tag, "lam_flr": lam_flr, "N": 4352, "arm": arm,
            "lam_start": round(lam_start, 5), "lam_end": round(lam_end, 5),
            "lam_delta": round(lam_end - lam_start, 5),
            "lam_min": round(lam_min, 5), "lam_max": round(lam_max, 5),
            "wall_s": round(time.time() - t0, 2),
        }
    else:
        mat, tr, _, gt, dl, _ = c17.grow_c17_mat(N, cfg, seed, s32)
        m9 = c17.eval_mirror9_c10_ensemble(N, [mat], seed + 5000)
        m12 = c17.eval_mirror12_ensemble(N, [mat], seed + 9000)
        xmin = 512 if N == 2048 else 1024
        sub_r, _ = c17.eval_subdiamond_qft_c11(
            N, mat, seed + 17000, x_min=xmin, M_min=200, M_max=310, M_target=256, max_ov=0.25, max_diams=4,
        )
        m17 = c17.eval_mirror17_single(N, mat)
        m19 = c17.eval_mirror19_single(N, mat, max_diams=128, check_dense_spec=False)
        xr = c17.xray_c9(N, mat, seed + 1)
        lam_end = float(tr[N - 1])
        lam_tail = tr[max(0, N - 256):N]
        res = {
            "mode_tag": mode_tag, "lam_flr": lam_flr, "N": N, "arm": arm,
            "d_MM": round(float(xr["d_MM"]), 4),
            "lam_end": round(lam_end, 5),
            "lam_tail_mean": round(sum(lam_tail) / len(lam_tail), 5),
            "lam_max": round(float(max(tr[:N])), 5),
            "gate_end": round(float(gt[N - 1]), 4),
            "G9_pass": bool(m9["classification"]["gate9_pass"]),
            "R_C10": round(float(m9["adaptive_eps"]["mean_R_bulk"]), 5),
            "H_LC": round(float(m9["adaptive_eps"]["huygens_ratio"]), 4),
            "G12_pass": bool(m12["classification"]["gate12_pass"]),
            "k2": round(float(m12["stats"]["kappa2"]), 5),
            "G10_sub": bool(sub_r["G10_subdiam"]),
            "G11_sub": bool(sub_r["G11_subdiam"]),
            "n_sub": int(sub_r["n_subdiamonds"]),
            "lam2": round(float(m17["lam2_fiedler"]), 5),
            "M19_S_SA2": m19["S_SA2"], "M19_c4f": m19["S4_cyc4_frac"],
            "M19_W_mid": m19["W_mid_mean"], "M19_f_geo": m19["f_geo_mean"],
            "wall_s": round(time.time() - t0, 2),
        }
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"  [DONE] {mode_tag} lam_flr={lam_flr:.2f} {arm}@{N}: {res}", flush=True)


def run_pair(jobA, jobB):
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    procs = []
    for jb in (jobA, jobB):
        if jb is None:
            continue
        cmd = [sys.executable, os.path.abspath(__file__), "--worker", *map(str, jb)]
        procs.append(subprocess.Popen(cmd, env=env))
    for p in procs:
        rc = p.wait()
        if rc != 0:
            raise RuntimeError(f"Worker failed with rc={rc}")


def main() -> None:
    if len(sys.argv) >= 2 and sys.argv[1] == "--worker":
        run_worker_one(sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6])
        return

    t0 = time.time()
    tmp_dir = os.path.join(C17_DIR, "_c17_p0_tmp")
    os.makedirs(tmp_dir, exist_ok=True)
    lams = [0.35, 0.45, 0.55]
    results = {"N2048": {}, "STRESS_4096_4352": {}, "N4096": {}}

    print("=== Phase-0 Block A: N=2048 matched S978 & U2 for lam_flr in {0.35, 0.45, 0.55} ===", flush=True)
    for lf in lams:
        pA = os.path.join(tmp_dir, f"n2048_S978_{lf:.2f}.json")
        pB = os.path.join(tmp_dir, f"n2048_U2_{lf:.2f}.json")
        run_pair(("FRESH", lf, 2048, "S978", pA), ("FRESH", lf, 2048, "U2", pB))
        results["N2048"][f"{lf:.2f}"] = {
            "S978": json.load(open(pA)),
            "U2": json.load(open(pB)),
        }

    print("=== Phase-0 Block B: Obstruction #16 Stress-Discharge (C16_S978_4096.ckpt 4096->4352) ===", flush=True)
    pS0 = os.path.join(tmp_dir, "stress_0.35.json")
    pS1 = os.path.join(tmp_dir, "stress_0.45.json")
    pS2 = os.path.join(tmp_dir, "stress_0.55.json")
    run_pair(("STRESS", 0.35, 4352, "S978", pS0), ("STRESS", 0.45, 4352, "S978", pS1))
    run_pair(("STRESS", 0.55, 4352, "S978", pS2), None)
    for lf, p in [(0.35, pS0), (0.45, pS1), (0.55, pS2)]:
        results["STRESS_4096_4352"][f"{lf:.2f}"] = json.load(open(p))

    def score_cand(lf_s: str):
        d = results["N2048"][lf_s]
        s, u = d["S978"], d["U2"]
        passes = sum([s["G9_pass"], s["G12_pass"], s["G10_sub"], s["G11_sub"],
                      u["G9_pass"], u["G12_pass"], u["G10_sub"], u["G11_sub"]])
        pen = max(0.0, s["lam_end"] - 1.3) + max(0.0, abs(s["R_C10"]) - 0.35) + max(0.0, abs(u["R_C10"]) - 0.35)
        return (-passes, pen)

    ranked = sorted([f"{x:.2f}" for x in lams], key=score_cand)
    top2 = ranked[:2]
    print(f"=== Phase-0 Block C: Fresh N=4096 matched S978 & U2 for top-2 candidates {top2} ===", flush=True)
    for lf_s in top2:
        lf = float(lf_s)
        pA = os.path.join(tmp_dir, f"n4096_S978_{lf:.2f}.json")
        pB = os.path.join(tmp_dir, f"n4096_U2_{lf:.2f}.json")
        run_pair(("FRESH", lf, 4096, "S978", pA), ("FRESH", lf, 4096, "U2", pB))
        results["N4096"][lf_s] = {
            "S978": json.load(open(pA)),
            "U2": json.load(open(pB)),
        }

    results["ranked_n2048"] = ranked
    results["total_wall_s"] = round(time.time() - t0, 2)
    out_path = os.path.join(C17_DIR, "c17_phase0_screen_20261229.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"=== PHASE-0 SCREEN COMPLETE ({results['total_wall_s']}s) -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
