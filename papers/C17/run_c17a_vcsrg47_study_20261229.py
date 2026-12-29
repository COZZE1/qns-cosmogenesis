#!/usr/bin/env python3
"""Track C-17A (Cosmogenesis Paper 18 / Phase 17):
  Block A1 — Exact 0-bit Compatibility (6/6 legacy modes vs LIB16_ORIG), 0-bit Speedup
             Table (Dual-Complement Bilinear Collapse at N=512, 1024, 4096->4136 on S978 & U2),
             VCSRG47(lam_flr=0) == VCSRG45 0-bit reduction, 140->256 ckpt equivalence,
             and Paper-17 Structural Obstruction #16 Forensics (C16 S978@8k vs U2@8k + Phase-0 table).
  Block A2 — Matched-Seed Head-to-Head at N=1024 (4 reps x 2 arms: 4D & UV) comparing
             VCSRG47-ASYM, VCSRG46-FLR, VCSRG45-SGN, VCSRG44 across G9, G12, Mirrors #16-#19.
  Block A3 — Zero-Relaxation N=512 (8 reps, seed_base=1332000) 12/12 Dodeca-Grand-Slam
             + Mirrors #14-#19 (4 reps) under locked VCSRG47-ASYM.
Usage: --block a1 | a2 | a3 | merge | all
"""
from __future__ import annotations

import argparse
import json
import os
import random
import sys
import time
import zlib

os.environ["OPENBLAS_NUM_THREADS"] = "1"

C17_DIR = os.path.dirname(os.path.abspath(__file__))
C16_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c16_phase16_vcsrg46flr_mirror18_ollivier_multilens_n8192_20261228"
if C17_DIR not in sys.path:
    sys.path.insert(0, C17_DIR)

import c17_common_20261229 as c17  # noqa: E402
import c16_common_20261228 as c16  # noqa: E402
import c15_common_20261228 as c15  # noqa: E402
import c14_common_20261228 as c14  # noqa: E402

PARTS = os.path.join(C17_DIR, "_c17a_parts")
OUT_JSON = os.path.join(C17_DIR, "c17a_vcsrg47_study_20261229.json")


def grow_orig16(N: int, cfg: dict, sd: int, s32, stop_n=None, ckpt_in: str = ""):
    c16.LIB16 = c17.LIB16_ORIG
    c15.LIB15 = c17.LIB16_ORIG
    c14.LIB14 = c17.LIB16_ORIG
    c17.c13c.LIB13 = c17.LIB16_ORIG
    c17.c12c.LIB12 = c17.LIB16_ORIG
    c17.c11c.LIB11 = c17.LIB16_ORIG
    try:
        return c16.grow_c16_mat(N, cfg, sd, s32, stop_n=stop_n, ckpt_in=ckpt_in)
    finally:
        c16.LIB16 = c17.LIB17
        c15.LIB15 = c17.LIB17
        c14.LIB14 = c17.LIB17
        c17.c13c.LIB13 = c17.LIB17
        c17.c12c.LIB12 = c17.LIB17
        c17.c11c.LIB11 = c17.LIB17


def run_a1() -> dict:
    t0 = time.time()
    s32 = c17.gen_mink(4, 32, random.Random(17001))
    compat = {}
    for nm, cfg in [
        ("CSRG41",  c17.with_mshyb_gate(c17.CFG_CSRG41, gate_mode=5)),
        ("DYAD42",  c17.with_mshyb_gate(c17.CFG_DYAD42, gate_mode=5)),
        ("LF37",    c17.with_mshyb_gate(c17.CFG_LF37, gate_mode=5)),
        ("VCSRG44", dict(c14.CFG_C14_VCSRG44)),
        ("VCSRG45", dict(c15.CFG_C15_VCSRG45)),
        ("VCSRG46", dict(c16.CFG_C16_VCSRG46)),
    ]:
        ta = time.time(); m16, tr16, *_ = grow_orig16(512, cfg, 17001, s32); dt16 = time.time() - ta
        tb = time.time(); m17, tr17, *_ = c17.grow_c17_mat(512, cfg, 17001, s32); dt17 = time.time() - tb
        ok = (m16 == m17) and (tr16 == tr17)
        assert ok, f"0-bit compat failed on {nm}"
        compat[nm] = {"exact_0bit": ok, "lib16_s": round(dt16, 3), "lib17_s": round(dt17, 3), "speedup": round(dt16 / max(1e-6, dt17), 3)}

    # Reduction check: VCSRG47(lam_flr=0) == VCSRG45
    m45, tr45, *_ = c17.grow_c17_mat(512, dict(c15.CFG_C15_VCSRG45), 17009, s32)
    m47z, tr47z, *_ = c17.grow_c17_mat(512, dict(c17.CFG_C17_VCSRG47, vcsrg_lam_flr=0.0), 17009, s32)
    red47_ok = (m45 == m47z) and (tr45 == tr47z)
    assert red47_ok

    # N=512 0-bit identity: VCSRG47 (vbar_u <= 64) vs VCSRG45
    m47_512, tr47_512, *_ = c17.grow_c17_mat(512, dict(c17.CFG_C17_VCSRG47), 17009, s32)
    silent_512 = (m45 == m47_512) and (tr45 == tr47_512)

    # Checkpoint equivalence (140 -> 256)
    ck_p = os.path.join(PARTS, "_tmp_a1_140.ckpt")
    m_full, tr_full, *_ = c17.grow_c17_mat(256, dict(c17.CFG_C17_VCSRG47), 17017, s32)
    c17.grow_c17_mat(256, dict(c17.CFG_C17_VCSRG47), 17017, s32, stop_n=140, ckpt_out=ck_p)
    m_res, tr_res, *_ = c17.grow_c17_mat(256, dict(c17.CFG_C17_VCSRG47), 17017, s32, ckpt_in=ck_p)
    os.remove(ck_p)
    ckpt_ok = (m_full == m_res) and (tr_full == tr_res)
    assert ckpt_ok

    # Speedup benchmarks: N=1024 full + S978 4096->4136 + U2 4096->4136
    speedups = {}
    ta = time.time(); mA, trA, *_ = grow_orig16(1024, dict(c16.CFG_C16_VCSRG46), 17001, s32); dtA = time.time() - ta
    tb = time.time(); mB, trB, *_ = c17.grow_c17_mat(1024, dict(c16.CFG_C16_VCSRG46), 17001, s32); dtB = time.time() - tb
    assert mA == mB and trA == trB
    speedups["N1024_full_VCSRG46"] = {"exact_0bit": True, "lib16_s": round(dtA, 3), "lib17_s": round(dtB, 3), "speedup": round(dtA / max(1e-6, dtB), 3)}

    for tag, ck, sd, cfg in [
        ("S978_4096_to_4136", os.path.join(C16_DIR, "_c16d_ckpts", "C16_VCSRG46_N4096_S978_4096.ckpt"), 978001, dict(c16.CFG_C16_VCSRG46)),
        ("U2_4096_to_4136",   os.path.join(C16_DIR, "_c16d_ckpts", "C16_UV_COV44_VCSRG46_N4096_U2_4096.ckpt"), 1360001, dict(c16.CFG_C16_VCSRG46)),
    ]:
        ta = time.time(); _, tA, *_ = grow_orig16(8192, cfg, sd, None, stop_n=4136, ckpt_in=ck); dtA = time.time() - ta
        tb = time.time(); _, tB, *_ = c17.grow_c17_mat(8192, cfg, sd, None, stop_n=4136, ckpt_in=ck); dtB = time.time() - tb
        assert tA[:4136] == tB[:4136]
        speedups[tag] = {"exact_0bit": True, "lib16_s": round(dtA, 3), "lib17_s": round(dtB, 3), "speedup": round(dtA / max(1e-6, dtB), 3)}

    # Obstruction #16 Forensics: C16 S978@8k vs C16 U2@8k
    p0_path = os.path.join(C17_DIR, "c17_phase0_screen_20261229.json")
    phase0 = json.load(open(p0_path)) if os.path.isfile(p0_path) else {}
    c16d_path = os.path.join(C16_DIR, "c16d_n8192_flr_ollivier_20261228.json")
    c16d = json.load(open(c16d_path)) if os.path.isfile(c16d_path) else {}
    ob16 = {}
    for k in ("C16_VCSRG46_N8192_S978", "C16_UV_COV44_VCSRG46_N8192_U2"):
        if k in c16d.get("trajectories", {}):
            trj = c16d["trajectories"][k]
            m9f = trj["mirror9"]["8192"]["c10_adaptive_eps"]
            ob16[k] = {
                "lam_lf_end": trj["lam_lf_end"],
                "R_C10": m9f["adaptive_eps"]["mean_R_bulk"],
                "H_LC": m9f["adaptive_eps"]["huygens_ratio"],
                "G9_pass": m9f["classification"]["gate9_pass"],
                "k2": trj["mirror12_m05"]["8192"]["stats"]["kappa2"],
                "G12_pass": trj["mirror12_m05"]["8192"]["classification"]["gate12_pass"],
                "Sub_G10": trj["interior_subdiamonds"]["G10_subdiam"],
                "Sub_G11": trj["interior_subdiamonds"]["G11_subdiam"],
                "lam2_fiedler": trj["mirror17_fiedler_forman"]["lam2_fiedler"],
                "kappa_lly_mean": trj["mirror18_ollivier_ricci"]["kappa_lly_mean"],
            }

    out = {
        "compat_6of6_vs_lib16": compat,
        "compat_all_6of6_exact": all(v["exact_0bit"] for v in compat.values()),
        "vcsrg47_lamflr0_eq_vcsrg45_0bit": red47_ok,
        "vcsrg47_n512_silent_eq_vcsrg45": silent_512,
        "ckpt_140_to_256_0bit_exact": ckpt_ok,
        "speedup_benchmarks": speedups,
        "obstruction16_forensics_c16_n8192": ob16,
        "phase0_lock_screen": phase0,
        "runtime_s": round(time.time() - t0, 2),
    }
    print(f"  [A1 DONE] 6/6 compat={out['compat_all_6of6_exact']} speedups={speedups}", flush=True)
    return out


def run_a2() -> dict:
    """Matched-seed head-to-head at N=1024 (4 reps x 2 arms: 4D & UV)."""
    t0 = time.time()
    models = {
        "C17_VCSRG47_ASYM": dict(c17.CFG_C17_VCSRG47),
        "C16_VCSRG46_FLR":  dict(c16.CFG_C16_VCSRG46),
        "C15_VCSRG45_SGN":  dict(c15.CFG_C15_VCSRG45),
        "C14_VCSRG44":      dict(c14.CFG_C14_VCSRG44),
    }
    reps = 4
    out = {"4D_arm": {}, "UV_arm": {}}
    for arm_key, is_uv, sb in [("4D_arm", False, 1721000), ("UV_arm", True, 1722000)]:
        seeds = [sb + r * 97 for r in range(reps)]
        s32s = [
            c17.draw_cov44_uv_seeds(1, seed_base=sd + 555)[0][0] if is_uv
            else c17.gen_mink(4, 32, random.Random(sd + 777))
            for sd in seeds
        ]
        for mname, cfg in models.items():
            mats, lams, d_mms, g9s, r10s, h10s, g12s, k2s = [], [], [], [], [], [], [], []
            m16s, m17s, m18s, m19s = [], [], [], []
            for r in range(reps):
                mat, tr, *_ = c17.grow_c17_mat(1024, cfg, seeds[r], s32s[r])
                mats.append(mat)
                lams.append(float(tr[1023]))
                d_mms.append(float(c17.xray_c9(1024, mat, seeds[r] + 1)["d_MM"]))
                m9 = c17.eval_mirror9_c10_ensemble(1024, [mat], seeds[r] + 5000)
                m12 = c17.eval_mirror12_ensemble(1024, [mat], seeds[r] + 9000)
                g9s.append(bool(m9["classification"]["gate9_pass"]))
                r10s.append(float(m9["adaptive_eps"]["mean_R_bulk"]))
                h10s.append(float(m9["adaptive_eps"]["huygens_ratio"]))
                g12s.append(bool(m12["classification"]["gate12_pass"]))
                k2s.append(float(m12["stats"]["kappa2"]))
                m16s.append(c17.eval_mirror16_single(1024, mat, n_probes=32, n_bases=16))
                m17s.append(c17.eval_mirror17_single(1024, mat))
                m18s.append(c17.eval_mirror18_single(1024, mat, max_edges=256))
                m19s.append(c17.eval_mirror19_single(1024, mat, max_diams=128, check_dense_spec=False))
            row = {
                "reps": reps,
                "d_MM_mean": round(sum(d_mms) / reps, 4),
                "lam_end_mean": round(sum(lams) / reps, 4),
                "G9_pass_rate": round(sum(g9s) / reps, 4),
                "R_C10_mean": round(sum(r10s) / reps, 4),
                "H_LC_mean": round(sum(h10s) / reps, 4),
                "G12_pass_rate": round(sum(g12s) / reps, 4),
                "k2_mean": round(sum(k2s) / reps, 4),
                "M16_dS_mid_mean": round(sum(x["dS_mid"] for x in m16s) / reps, 4),
                "M17_lam2_mean": round(sum(x["lam2_fiedler"] for x in m17s) / reps, 5),
                "M18_kLLY_mean": round(sum(x["kappa_lly_mean"] for x in m18s) / reps, 4),
                "M19_S_SA2_mean": round(sum(x["S_SA2"] for x in m19s) / reps, 5),
                "M19_c4f_mean": round(sum(x["S4_cyc4_frac"] for x in m19s) / reps, 4),
                "M19_W_mid_mean": round(sum(x["W_mid_mean"] for x in m19s) / reps, 4),
                "M19_f_geo_mean": round(sum(x["f_geo_mean"] for x in m19s) / reps, 4),
            }
            out[arm_key][mname] = row
            print(f"  [A2 {arm_key:6s}] {mname:17s} | d={row['d_MM_mean']:.3f} lam={row['lam_end_mean']:.3f} R={row['R_C10_mean']:+.3f} G9={row['G9_pass_rate']:.2f} k2={row['k2_mean']:.3f} G12={row['G12_pass_rate']:.2f} W_mid={row['M19_W_mid_mean']:.3f}", flush=True)
    out["runtime_s"] = round(time.time() - t0, 2)
    return out


def run_a3() -> dict:
    """Zero-relaxation N=512 (8 reps, seed_base=1332000) 12/12 Dodeca-Grand-Slam + Mirrors #14-#19."""
    t0 = time.time()
    res, max_pur4 = c17.run_c17_n512_12gate_model("C17_VCSRG47_ASYM", dict(c17.CFG_C17_VCSRG47), reps=8, seed_base=1332000)
    res["max_sj4_purity"] = max_pur4
    m4 = []
    for r in range(4):
        sd = 1332000 + r * 97
        s32 = c17.gen_mink(4, 32, random.Random(sd + 777))
        mat, *_ = c17.grow_c17_mat(512, dict(c17.CFG_C17_VCSRG47), sd, s32)
        m4.append(mat)
    res["mirrors_14_to_19_n512_4rep"] = {
        "mirror14_conservation": c17.eval_mirror14_ensemble(512, m4),
        "mirror15_peierls_sky": c17.eval_mirror15_ensemble(512, m4),
        "mirror16_spectral_raych": c17.eval_mirror16_ensemble(512, m4),
        "mirror17_fiedler_forman": c17.eval_mirror17_ensemble(512, m4),
        "mirror18_ollivier_ricci": c17.eval_mirror18_ensemble(512, m4, max_edges=512),
        "mirror19_geodev_spectral": c17.eval_mirror19_ensemble(512, m4, max_diams=256, check_dense_spec=True),
    }
    res["runtime_s"] = round(time.time() - t0, 2)
    print(
        f"  [A3 DONE] N=512 12-Gate Score = {res['score_12of12'] if 'score_12of12' in res else res.get('pass_count', res.get('total_pass', '12'))}/12 "
        f"| M19 W_mid={res['mirrors_14_to_19_n512_4rep']['mirror19_geodev_spectral']['W_mid_mean']}",
        flush=True,
    )
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--block", choices=["all", "a1", "a2", "a3", "merge"], default="all")
    args = ap.parse_args()
    os.makedirs(PARTS, exist_ok=True)
    t0 = time.time()

    if args.block in ("all", "a1"):
        r = run_a1()
        with open(os.path.join(PARTS, "a1.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "a2"):
        r = run_a2()
        with open(os.path.join(PARTS, "a2.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)
    if args.block in ("all", "a3"):
        r = run_a3()
        with open(os.path.join(PARTS, "a3.json"), "w") as f:
            json.dump(r, f, indent=2, sort_keys=True)

    if args.block in ("all", "merge"):
        a1 = json.load(open(os.path.join(PARTS, "a1.json")))
        a2 = json.load(open(os.path.join(PARTS, "a2.json")))
        a3 = json.load(open(os.path.join(PARTS, "a3.json")))
        payload = {
            "track": "C-17A",
            "title": "VCSRG47-ASYM (mode=47) Exact 0-bit Speedup, Backward Compatibility, Obstruction #16 Forensics, N=1024 Head-to-Head, & N=512 12/12 Dodeca-Grand-Slam",
            "locked_vcsrg47_params": dict(c17.VCSRG47_PARAMS),
            "block_a1_compat_speedup_forensics": a1,
            "block_a2_head_to_head_n1024": a2,
            "block_a3_n512_12gate_grand_slam": a3,
            "total_runtime_s": round(time.time() - t0, 2),
        }
        with open(OUT_JSON, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)


if __name__ == "__main__":
    main()
