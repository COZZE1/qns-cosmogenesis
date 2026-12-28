#!/usr/bin/env python3
"""Track C-13A (Cosmogenesis Paper 14 / Phase 13):
Structural Obstruction #13 Diagnosis (Local-Gate Negative-Curvature Shutdown Loop & Cap
Saturation) and Pure-Order Uncapped UV-AND / IR-OR Multi-Scale Hybrid Gate (MSHYB_G35).

Block A1: 0-bit backward compatibility vs LIB12_ORIG (3/3), MSHYB checkpoint split exactness,
          matter_mode=3->1 reduction & 0.0 online=offline verification, plus Obstruction #13
          quantitative diagnosis on saved C-12 N=4096/8192 causal sets.
Block A2: Head-to-head N=1024 Pareto dominance sweep (4 reps x 3 families x 4 gates:
          UNGATED, GLOB_G35, SCOV_LOC_G35, MSHYB_G35) on BOTH Arm UV (Cov(4,4) 2D) & Arm 4D.
Block A3: Zero-relaxation 12-Gate Dodeca Audit at N=512 (8 reps, uncapped MSHYB_G35) +
          Mirror #14 & Mirror #15 evaluation on emergent N=512 ensembles.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import random
import sys
import tempfile
import time
import zlib
import numpy as np

C13_DIR = os.path.dirname(os.path.abspath(__file__))
C12_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c12_phase12_scovgate_mirror14_twosource_n8192_20261227"
for _d in (C13_DIR, C12_DIR):
    if _d not in sys.path:
        sys.path.insert(0, _d)

import c12_common_20261227 as c12  # noqa: E402
import c13_common_20261227 as c13  # noqa: E402


def mm_rho(d: float) -> float:
    return math.exp(math.lgamma(d + 1.0) + math.lgamma(0.5 * d) - math.log(2.0) - math.lgamma(1.5 * d))


def inv_mm(rho: float) -> float:
    if rho <= 1e-12:
        return 10.0
    if rho >= 0.999999:
        return 1.0
    lo, hi = 1.001, 10.0
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if mm_rho(mid) > rho:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def run_a1() -> dict:
    t0 = time.time()
    print("=== Block A1: 0-Bit Compatibility, Ckpt Exactness, Two-Field Check & Obstruction #13 Diagnosis ===", flush=True)
    compat = {}
    s32 = c13.gen_mink(4, 32, random.Random(13001))
    for name, base_cfg in [("CSRG41", c13.CFG_CSRG41), ("DYAD42", c13.CFG_DYAD42), ("LF37", c13.CFG_LF37)]:
        cfg12 = c13.with_gate(base_cfg, gate_mode=4, d0=3.5, w=0.3, alpha=0.05,
                              scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=128, scov_hi_cap=384)
        c12.LIB12 = c13.LIB12_ORIG
        c13.c11c.LIB11 = c13.LIB12_ORIG
        m12, _, _, g12, _, _ = c12.grow_c12_mat(256, cfg12, 13001, s32)
        c12.LIB12 = c13.LIB13
        c13.c11c.LIB11 = c13.LIB13
        m13, _, _, g13, _, _ = c13.grow_c13_mat(256, cfg12, 13001, s32)
        ok = (m12 == m13 and g12 == g13)
        assert ok, f"0-bit compat failed for {name}"
        compat[name] = {
            "N": 256,
            "zero_bit_diff_vs_c12": True,
            "mat_sha256_prefix": hashlib.sha256(m13).hexdigest()[:16],
        }
        print(f"  [COMPAT] {name:8s}: PASS ({compat[name]['mat_sha256_prefix']})", flush=True)

    # Checkpoint split exactness for MSHYB_G35 (gate_mode=5, uncapped)
    cfg_hyb = c13.with_mshyb_gate(c13.CFG_CSRG41, gate_mode=5)
    s32b = c13.gen_mink(4, 32, random.Random(13009))
    m_full, _, _, gt_f, dl_f, _ = c13.grow_c13_mat(256, cfg_hyb, 13009, s32b)
    with tempfile.NamedTemporaryFile(suffix=".ckpt", delete=False) as tf:
        ckp = tf.name
    try:
        c13.grow_c13_mat(256, cfg_hyb, 13009, s32b, stop_n=140, ckpt_out=ckp)
        m_sp, _, _, gt_s, dl_s, _ = c13.grow_c13_mat(256, cfg_hyb, 13009, s32b, ckpt_in=ckp)
        ckpt_ok = (m_full == m_sp and gt_f == gt_s and dl_f == dl_s)
        assert ckpt_ok, "MSHYB ckpt split failed"
    finally:
        if os.path.exists(ckp):
            os.remove(ckp)

    # Two-field reduction & online==offline verification
    x1, x2 = c13.find_spacelike_source_pair(32, s32b)
    J1 = [8.0 if i == x1 else 0.0 for i in range(256)]
    J2_z = [0.0] * 256
    J2_on = [8.0 if i == x2 else 0.0 for i in range(256)]
    cfg_m1 = dict(cfg_hyb, matter_mode=1, matter_kappa=-1.5, matter_m=0.5)
    cfg_m3z = dict(cfg_hyb, matter_mode=3, matter_kappa=-1.5, matter_m=0.5, matter_kappa2=-1.5, matter_m2=2.0)
    m_m1, _, _, _, _, p1_m1 = c13.grow_c13_mat(256, cfg_m1, 13009, s32b, matter_src_J=J1)
    m_m3z, _, _, _, _, p1_m3z, p2_m3z = c13.grow_c13_mat(
        256, cfg_m3z, 13009, s32b, matter_src_J=J1, matter_src_J2=J2_z, return_phi2=True
    )
    m3_red_ok = (m_m1 == m_m3z and p1_m1 == p1_m3z and max(abs(x) for x in p2_m3z) == 0.0)
    assert m3_red_ok
    cfg_m3 = dict(cfg_hyb, matter_mode=3, matter_kappa=-1.5, matter_m=0.0, matter_kappa2=-1.5, matter_m2=2.0)
    m_m3, _, _, _, _, p1_on, p2_on = c13.grow_c13_mat(
        256, cfg_m3, 13009, s32b, matter_src_J=J1, matter_src_J2=J2_on, return_phi2=True
    )
    p1_off, lk1 = c13.solve_johnston_field(256, m_m3, 0.0, J1)
    p2_off, lk2 = c13.solve_johnston_field(256, m_m3, 2.0, J2_on)
    d1 = max(abs(p1_on[i] - p1_off[i]) for i in range(256))
    d2 = max(abs(p2_on[i] - p2_off[i]) for i in range(256))
    assert lk1 == 0.0 and lk2 == 0.0 and d1 < 1e-13 and d2 < 1e-13

    # Quantitative Diagnosis of Obstruction #13 on saved C-12 N=4096 & N=8192 posets
    obs13 = {}
    targets = [
        ("C12_SCOV_CSRG_N4096_S978", "C12_SCOV_CSRG_N4096_S978.zlib", 4096),
        ("C12_SCOV_CSRG_N4096_R1", "C12_SCOV_CSRG_N4096_R1.zlib", 4096),
        ("C12_UV_COV44_SCOV_N4096_U2", "C12_UV_COV44_SCOV_N4096_U2.zlib", 4096),
        ("C12_SCOV_CSRG_N8192_S978", "C12_SCOV_CSRG_N8192_S978.zlib", 8192),
    ]
    for label, fn, N in targets:
        zpath = os.path.join(C12_DIR, "_c12_mats", fn)
        raw = zlib.decompress(open(zpath, "rb").read())
        A = np.frombuffer(raw, dtype=np.uint8).reshape(N, N)
        pc = A.sum(axis=0)
        tot_pairs = int(pc.sum())
        n_min = int((pc == 0).sum())
        vbar = tot_pairs / max(1, N - n_min)
        rho = 2.0 * tot_pairs / (N * (N - 1))
        d_glob = inv_mm(rho)
        u_glob = max(0.0, min(1.0, (d_glob - 3.5) / 0.3))
        g_glob = u_glob * u_glob * (3.0 - 2.0 * u_glob)

        tops = list(range(N - 128, N))
        A_f = A.astype(np.float32)
        I_sub = A_f @ A_f[:, tops]
        rng = random.Random(13013)
        band_stats = {}
        for bname, wlo, whi in [
            ("capped_128_384", 128, 384),
            ("uncap_025_100v", max(12, int(0.25 * vbar)), max(64, int(1.00 * vbar))),
        ]:
            xs, ys_i = np.where((A[:, tops] == 1) & (I_sub >= wlo) & (I_sub <= whi))
            ds = []
            if len(xs) > 0:
                for idx in rng.sample(range(len(xs)), min(64, len(xs))):
                    x = int(xs[idx])
                    y = tops[int(ys_i[idx])]
                    iv = np.where((A[x, :] == 1) & (A[:, y] == 1))[0]
                    k = len(iv)
                    if k < 12:
                        continue
                    sub = A[np.ix_(iv, iv)]
                    r = 2.0 * float(sub.sum()) / (k * (k - 1))
                    ds.append(inv_mm(r))
            d_loc_m = float(np.mean(ds)) if ds else 0.0
            u_l = max(0.0, min(1.0, (d_loc_m - 3.5) / 0.3))
            g_l = u_l * u_l * (3.0 - 2.0 * u_l)
            band_stats[bname] = {
                "window": [wlo, whi],
                "n_cand": int(len(xs)),
                "mean_dloc": round(d_loc_m, 4),
                "implied_g_loc": round(g_l, 4),
            }
        obs13[label] = {
            "N": N,
            "vbar": round(vbar, 2),
            "cap_384_exceeded": bool(vbar > 384.0),
            "d_MM_global": round(d_glob, 4),
            "implied_g_glob": round(g_glob, 4),
            "bands": band_stats,
            "implied_g_mshyb_ir": round(max(g_glob, band_stats["uncap_025_100v"]["implied_g_loc"]), 4),
        }
        print(
            f"  [OBS13] {label:28s}: vbar={vbar:5.1f} d_glob={d_glob:.3f}(g={g_glob:.3f}) "
            f"d_loc_uncap={band_stats['uncap_025_100v']['mean_dloc']:.3f}(g={band_stats['uncap_025_100v']['implied_g_loc']:.3f}) "
            f"-> g_MSHYB={obs13[label]['implied_g_mshyb_ir']:.3f}",
            flush=True,
        )

    return {
        "c12_zero_bit_compat": compat,
        "mshyb_ckpt_split_140_256_exact": ckpt_ok,
        "twofield_m3_to_m1_exact": m3_red_ok,
        "twofield_online_offline_max_diff": [float(d1), float(d2)],
        "twofield_acausal_leak": [float(lk1), float(lk2)],
        "obstruction13_diagnosis": obs13,
        "runtime_s": round(time.time() - t0, 2),
    }


def run_a2_arm(arm: str, reps: int = 4, only_fams: list[str] | None = None) -> dict:
    t0 = time.time()
    print(f"\n=== Block A2 ({arm}): N=1024 Pareto Dominance Sweep ({reps} reps x 3 families x 4 gates) ===", flush=True)
    N = 1024
    sb = 1320000 if arm == "UV" else 1325000
    if arm == "UV":
        seeds_32, uv_meta = c13.draw_cov44_uv_seeds(reps, 32, sb)
    else:
        seeds_32 = [c13.gen_mink(4, 32, random.Random(sb + r * 97 + 777)) for r in range(reps)]
        uv_meta = None

    families = [("CSRG41", c13.CFG_CSRG41), ("DYAD42", c13.CFG_DYAD42), ("LF37", c13.CFG_LF37)]
    gates = [
        ("UNGATED", lambda c: c13.with_gate(c, gate_mode=0)),
        ("GLOB_G35", lambda c: c13.with_gate(c, gate_mode=1, d0=3.5, w=0.3, alpha=0.05)),
        ("SCOV_LOC_G35", lambda c: c13.with_gate(c, gate_mode=4, d0=3.5, w=0.3, alpha=0.05,
                                                 scov_lo_frac=0.25, scov_hi_frac=1.00, scov_lo_cap=128, scov_hi_cap=384)),
        ("MSHYB_G35", lambda c: c13.with_mshyb_gate(c, gate_mode=5, d0=3.5, w=0.3, alpha=0.05,
                                                    scov_lo_frac=0.25, scov_hi_frac=1.00,
                                                    scov_lo_cap=0, scov_hi_cap=0, mshyb_v0=128.0, mshyb_vw=128.0)),
    ]

    parts_dir = os.path.join(C13_DIR, "_c13a_parts")
    os.makedirs(parts_dir, exist_ok=True)
    rows = {}
    max_pur4 = 0.0
    for fi, (fname, fcfg) in enumerate(families):
        fcache = os.path.join(parts_dir, f"{arm.lower()}_{fname}.json")
        if only_fams is not None and fname not in only_fams:
            if os.path.isfile(fcache):
                cd = json.load(open(fcache))
                rows[fname] = cd["gates"]
                max_pur4 = max(max_pur4, cd.get("max_sj4_purity", 0.0))
            continue
        if os.path.isfile(fcache):
            cd = json.load(open(fcache))
            rows[fname] = cd["gates"]
            max_pur4 = max(max_pur4, cd.get("max_sj4_purity", 0.0))
            print(f"  [CACHED] {arm} {fname}", flush=True)
            continue

        f_rows = {}
        f_pur = 0.0
        for gi, (gname, gfn) in enumerate(gates):
            cfg = gfn(fcfg)
            mats, ds, dlocs, gbars, gends = [], [], [], [], []
            for r in range(reps):
                sd = sb + 100 + r * 97
                mat, _, _, gt, dl, _ = c13.grow_c13_mat(N, cfg, sd, seeds_32[r])
                mats.append(mat)
                ds.append(c13.xray_c9(N, mat, sd + 19)["d_MM"])
                dlocs.append(dl[-1])
                gbars.append(sum(gt[32:]) / (N - 32))
                gends.append(gt[-1])
            m9 = c13.eval_mirror9_c10_ensemble(N, mats, sb + 500 + fi * 40 + gi * 10)
            m12 = c13.eval_mirror12_ensemble(N, mats, sb + 800 + fi * 40 + gi * 10)
            sub_g10, sub_g11, sub_n = None, None, 0
            if gname in ("SCOV_LOC_G35", "MSHYB_G35"):
                s10_l, s11_l = [], []
                for r in range(reps):
                    sq, ps = c13.eval_subdiamond_qft_c11(
                        N, mats[r], sb + 900 + fi * 40 + gi * 10 + r,
                        x_min=32, M_min=160, M_max=280, M_target=220, max_ov=0.35, max_diams=3,
                    )
                    if sq["n_subdiamonds"] > 0:
                        f_pur = max(f_pur, ps)
                        s10_l.append(bool(sq["G10_subdiam"]))
                        s11_l.append(bool(sq["G11_subdiam"]))
                sub_n = len(s10_l)
                sub_g10 = (sum(s10_l) >= max(1, (sub_n + 1) // 2)) if sub_n > 0 else False
                sub_g11 = (sum(s11_l) >= max(1, (sub_n + 1) // 2)) if sub_n > 0 else False

            entry = {
                "d_1024": round(sum(ds) / reps, 4),
                "d_loc_end": round(sum(dlocs) / reps, 4),
                "g_mean": round(sum(gbars) / reps, 4),
                "g_end": round(sum(gends) / reps, 4),
                "R_C10": round(m9["adaptive_eps"]["mean_R_bulk"], 4),
                "H_C10": round(m9["adaptive_eps"]["huygens_ratio"], 4),
                "G9_C10": bool(m9["classification"]["gate9_pass"]),
                "kappa2": round(m12["stats"]["kappa2"], 4),
                "m12_nearest": m12["classification"]["nearest_manifold"],
                "G12": bool(m12["classification"]["gate12_pass"]),
                "sub_n": sub_n,
                "sub_G10": sub_g10,
                "sub_G11": sub_g11,
                "max_acausal": float(max(m9["adaptive_eps"]["acausal_leakage"], m12["stats"]["acausal_leakage"])),
            }
            f_rows[gname] = entry
            print(
                f"  [{arm}] {fname:6s} {gname:12s} | d={entry['d_1024']:.3f} g={entry['g_mean']:.3f}/{entry['g_end']:.3f} "
                f"| R={entry['R_C10']:+.3f}({entry['G9_C10']}) k2={entry['kappa2']:.3f}({entry['G12']}) Sub={sub_g10}/{sub_g11}",
                flush=True,
            )
        with open(fcache, "w", encoding="utf-8") as f:
            json.dump({"gates": f_rows, "max_sj4_purity": f_pur}, f, indent=2, sort_keys=True)
        rows[fname] = f_rows
        max_pur4 = max(max_pur4, f_pur)

    return {
        "arm": arm, "N": N, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "uv_seed_meta": uv_meta, "max_sj4_purity": max_pur4, "results": rows,
    }


def run_a3(reps: int = 8) -> dict:
    t0 = time.time()
    print(f"\n=== Block A3: Zero-Relaxation 12-Gate Dodeca Audit at N=512 ({reps} reps, MSHYB_G35) + M14/M15 ===", flush=True)
    sb = 1330000
    uv_seeds, uv_meta = c13.draw_cov44_uv_seeds(reps, 32, 1335000)
    models = [
        ("REF_MINK4D", None, None, False, False),
        ("C13_MSHYB_DYAD42", c13.with_mshyb_gate(c13.CFG_DYAD42, gate_mode=5), None, False, False),
        ("C13_MSHYB_CSRG41", c13.with_mshyb_gate(c13.CFG_CSRG41, gate_mode=5), None, False, False),
        ("C13_MSHYB_LF37", c13.with_mshyb_gate(c13.CFG_LF37, gate_mode=5), None, False, False),
        ("C13_MSHYB_CSRG41_UV", c13.with_mshyb_gate(c13.CFG_CSRG41, gate_mode=5), uv_seeds, True, True),
    ]
    res = {}
    max_pur = 0.0
    for idx, (name, cfg, uvs, e_sl, e_sd) in enumerate(models):
        r, p = c13.run_c13_n512_12gate_model(
            name, cfg, reps, sb + idx * 1000, uv_seeds=uvs, eval_ir_slice=e_sl, eval_ir_subdiam=e_sd
        )
        em_mats = []
        for rr in range(4):
            sd = sb + idx * 1000 + rr * 97
            if cfg is None:
                em_mats.append(c13.gen_mink(4, 512, random.Random(sd)))
            else:
                s_in = uvs[rr] if uvs is not None else c13.gen_mink(4, 32, random.Random(sd + 777))
                m, _, _, _, _, _ = c13.grow_c13_mat(512, cfg, sd, s_in)
                em_mats.append(m)
        r["mirror14_4rep"] = c13.eval_mirror14_ensemble(512, em_mats, eps_in=0.0, eps_floor=0.004, n_cuts=12)
        r["mirror15_4rep"] = c13.eval_mirror15_ensemble(512, em_mats, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
        res[name] = r
        max_pur = max(max_pur, p)
        print(
            f"  [M14/M15] {name:20s}: score={r['gates_passed_12']}/12 "
            f"M14_GS={r['mirror14_4rep']['max_green_stokes_err']:.2e} "
            f"M15_jP={r['mirror15_4rep']['max_j_peierls_err']:.2e} "
            f"SkyS3={r['mirror15_4rep']['sky_S3_mean']:.4f}",
            flush=True,
        )
    return {
        "N": 512, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "uv_seed_meta": uv_meta, "max_sj_purity": max_pur, "models": res,
    }


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["a1", "uv", "4d", "a3", "merge", "all"], default="all")
    ap.add_argument("--families", nargs="*", default=None)
    args = ap.parse_args()
    parts_dir = os.path.join(C13_DIR, "_c13a_parts")
    os.makedirs(parts_dir, exist_ok=True)

    def save_part(k, obj):
        p = os.path.join(parts_dir, f"{k}.json")
        with open(p, "w", encoding="utf-8") as f:
            json.dump(obj, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"  [SAVED PART] {p}", flush=True)

    t0 = time.time()
    if args.part in ("a1", "all"):
        save_part("a1", run_a1())
    if args.part in ("uv", "all"):
        obj = run_a2_arm("UV", reps=4, only_fams=args.families)
        if len(obj["results"]) == 3:
            save_part("uv", obj)
    if args.part in ("4d", "all"):
        obj = run_a2_arm("4D", reps=4, only_fams=args.families)
        if len(obj["results"]) == 3:
            save_part("4d", obj)
    if args.part in ("a3", "all"):
        save_part("a3", run_a3(reps=8))
    if args.part in ("merge", "all"):
        parts = {k: json.load(open(os.path.join(parts_dir, f"{k}.json"))) for k in ("a1", "uv", "4d", "a3")}
        out_path = os.path.join(C13_DIR, "c13a_mshyb_gate_study_20261227.json")
        payload = {
            "track": "C-13A",
            "title": "Structural Obstruction #13 & Pure-Order Uncapped UV-AND/IR-OR Hybrid Gate (MSHYB_G35)",
            "mshyb_params": {
                "gate_mode": 5, "d0": 3.5, "w": 0.3, "alpha": 0.05,
                "scov_lo_frac": 0.25, "scov_hi_frac": 1.00,
                "scov_lo_cap": 0, "scov_hi_cap": 0,
                "mshyb_v0": 128.0, "mshyb_vw": 128.0,
            },
            "block_a1_compat_and_obstruction13": parts["a1"],
            "block_a2_arm_uv_n1024": parts["uv"],
            "block_a2_arm_4d_n1024": parts["4d"],
            "block_a3_n512_12gate": parts["a3"],
            "total_runtime_s": round(sum(parts[k].get("runtime_s", 0.0) for k in parts), 2),
        }
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[SAVED] {out_path} ({os.path.getsize(out_path):,} B) wall={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
