#!/usr/bin/env python3
"""Track C-12A (Cosmogenesis Paper 13 / Phase 12):
Structural Obstruction #12 Diagnosis & Pure-Order Scale-Covariant Sub-Diamond Gate (SCOV_LOC_G35).

Block A1:
  - 0-bit backward compatibility vs C-11 across all 3 controller families (CSRG41, DYAD42, LF37)
    under LOC_G35 (gate_mode=2) and UNGATED (gate_mode=0) at N=256.
  - 0-bit checkpoint split exactness (140 -> 256) under SCOV_LOC_G35 (gate_mode=4) + two-source matter.
  - Quantitative diagnosis of Structural Obstruction #12: mass-shell sub-diamond d_MM(M) across
    M in [12,32], [32,64], [64,128], [128,256], [256,512] on flat M^4 (N=512, 1024, 4096) vs saved
    Paper-12 N=4096 emergent trajectories (proving fixed [12,64] drops into the UV link halo at large N).
Block A2 (N=1024, 4 reps, disjoint seeds 1310500+ UV, 1320500+ 4D):
  - Controlled comparison of UNGATED, GLOB_G35, fixed LOC_G35, and scale-covariant SCOV_LOC_G35
    across all 3 controller families (CSRG41, DYAD42, LF37) on Arm UV (Cov(4,4) seeds) and Arm 4D.
Block A3 (N=512, 8 reps, fresh disjoint seeds 1330000+):
  - Zero-relaxation 12-Gate Dodeca audit of SCOV_LOC_G35 across DYAD42, CSRG41, LF37,
    and Cov(4,4) UV-seeded CSRG41 (including late-epoch tail-slice and interior sub-diamond G10/G11).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import random
import sys
import tempfile
import time
import zlib

C12_DIR = os.path.dirname(os.path.abspath(__file__))
C11_DIR = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/c11_phase11_locgate_subdiamond_matterbackreaction_n4096uv_20261227"
if C12_DIR not in sys.path:
    sys.path.insert(0, C12_DIR)

import c12_common_20261227 as c12  # noqa: E402
import c11_common_20261227 as c11  # noqa: E402

PARTS_DIR = os.path.join(C12_DIR, "_c12a_parts")
FAMILIES = [
    ("CSRG41", c12.CFG_CSRG41),
    ("DYAD42", c12.CFG_DYAD42),
    ("LF37", c12.CFG_LF37),
]


def mm_rho(d: float) -> float:
    return math.gamma(d + 1.0) * math.gamma(d / 2.0) / (2.0 * math.gamma(1.5 * d))


def inv_mm(rho: float) -> float:
    if rho <= 1e-9:
        return 10.0
    if rho >= 0.9999:
        return 1.0
    lo, hi = 1.0, 10.0
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if mm_rho(mid) > rho:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def shell_spectrum_on_mat(N: int, mat: bytes, seed: int = 42) -> dict:
    """Measure Myrheim-Meyer dimension across logarithmic sub-diamond mass shells & C-exact windows."""
    import numpy as np

    arr = np.frombuffer(mat, dtype=np.uint8).reshape(N, N)
    tot_pairs = int(arr.sum())
    n_min = int((arr.sum(axis=0) == 0).sum())
    vbar = tot_pairs / max(1, N - n_min)
    d_glob = inv_mm(2.0 * tot_pairs / (N * (N - 1)))

    rng = np.random.default_rng(seed)
    shells = [(12, 32), (32, 64), (64, 128), (128, 256), (256, 512)]
    res = {f"{lo}_{hi}": [] for lo, hi in shells}
    late_ns = rng.choice(np.arange(int(0.75 * N), N), size=min(60, N // 4), replace=False)
    for n in late_ns:
        p_idx = np.flatnonzero(arr[:, n])
        if len(p_idx) < 20:
            continue
        sub = arr[np.ix_(p_idx, p_idx)]
        Ms = sub.sum(axis=1)
        for lo, hi in shells:
            cand = np.flatnonzero((Ms >= lo) & (Ms <= hi))
            if len(cand) == 0:
                continue
            pick = rng.choice(cand, size=min(4, len(cand)), replace=False)
            for ci in pick:
                d_idx = np.flatnonzero(sub[ci])
                M = len(d_idx)
                if M < 10:
                    continue
                Dmat = sub[np.ix_(d_idx, d_idx)]
                d_est = inv_mm(2.0 * float(Dmat.sum()) / (M * (M - 1)))
                if 1.5 <= d_est <= 8.0:
                    res[f"{lo}_{hi}"].append(d_est)

    # Also test exact C sample_newborn_meso_d window [12, 64] vs SCOV [0.25*vbar, 1.0*vbar] on tail 150 births
    def tail_win(lo: int, hi: int) -> tuple[float, int]:
        vals = []
        for n in range(max(32, N - 150), N):
            p_idx = np.flatnonzero(arr[:, n])
            if len(p_idx) < lo + 2:
                continue
            sub = arr[np.ix_(p_idx, p_idx)]
            Ms = sub.sum(axis=1)
            cands = np.flatnonzero((Ms >= lo) & (Ms <= hi))
            if len(cands) == 0:
                continue
            n_take = min(4, len(cands))
            ds = []
            for t in range(n_take):
                ci = cands[0] if n_take == 1 else cands[(t * (len(cands) - 1)) // (n_take - 1)]
                d_idx = np.flatnonzero(sub[ci])
                M = len(d_idx)
                if M < 8:
                    continue
                Dmat = sub[np.ix_(d_idx, d_idx)]
                d_est = inv_mm(2.0 * float(Dmat.sum()) / (M * (M - 1)))
                if 1.5 <= d_est <= 8.0:
                    ds.append(d_est)
            if ds:
                vals.append(float(np.mean(ds)))
        return (round(float(np.mean(vals)), 4) if vals else 0.0), len(vals)

    w_fix, n_fix = tail_win(12, 64)
    slo = max(12, min(128, int(0.25 * vbar)))
    shi = max(64, min(384, int(1.00 * vbar)))
    w_scov, n_scov = tail_win(slo, shi)

    return {
        "N": N, "d_glob": round(d_glob, 4), "vbar": round(vbar, 2),
        "shells": {k: {"mean_d": round(float(np.mean(v)), 4), "n": len(v)} if v else {"mean_d": None, "n": 0}
                   for k, v in res.items()},
        "tail_fixed_12_64_d": w_fix, "tail_fixed_12_64_n": n_fix,
        "tail_scov_window": [slo, shi], "tail_scov_d": w_scov, "tail_scov_n": n_scov,
    }


def run_a1(scov_kw: dict) -> dict:
    t0 = time.time()
    print("=== Block A1: 0-Bit C-11 Compat, SCOV Checkpoint Exactness & Obstruction #12 ===", flush=True)
    compat = {}
    for fname, base in FAMILIES:
        s32 = c12.gen_mink(4, 32, random.Random(1301001))
        # Compare C-12 lib vs original C-11 lib (LIB11_ORIG) under gate_mode=2 (LOC_G35)
        cfg2 = c12.with_gate(base, gate_mode=2)
        m12, tr12, _, gt12, dl12, _ = c12.grow_c12_mat(256, cfg2, 1301100, s32)
        orig_lib = c11.LIB11
        c11.LIB11 = c12.LIB11_ORIG
        try:
            m11, tr11, _, gt11, dl11, _ = c11.grow_c11_mat(256, cfg2, 1301100, s32)
        finally:
            c11.LIB11 = orig_lib
        bit_eq = (m12 == m11)
        tr_diff = max(abs(tr12[i] - tr11[i]) for i in range(256))
        gt_diff = max(abs(gt12[i] - gt11[i]) for i in range(256))
        dl_diff = max(abs(dl12[i] - dl11[i]) for i in range(256))
        assert bit_eq and tr_diff == 0.0 and gt_diff == 0.0 and dl_diff == 0.0
        compat[fname] = {
            "bit_identical_to_c11": bit_eq,
            "max_trace_diff": tr_diff, "max_gate_diff": gt_diff, "max_dloc_diff": dl_diff,
        }
        print(f"  [C-11 COMPAT] {fname:8s} | bit_eq={bit_eq} tr={tr_diff:.1e} gt={gt_diff:.1e} dl={dl_diff:.1e}", flush=True)

    # Checkpoint split exactness (140 -> 256) with SCOV_LOC_G35 + two-source matter simultaneously!
    s32_ck = c12.gen_mink(4, 32, random.Random(1302001))
    x1, x2 = c12.find_spacelike_source_pair(32, s32_ck)
    src_J = [(8.0 if i == x1 else (-8.0 if i == x2 else 0.0)) for i in range(256)]
    cfg_ck = c12.with_gate(c12.CFG_CSRG41, gate_mode=4, **scov_kw)
    cfg_ck.update(matter_mode=1, matter_kappa=-1.5, matter_m=0.5)
    m_full, tr_f, _, gt_f, dl_f, ph_f = c12.grow_c12_mat(256, cfg_ck, 1302100, s32_ck, matter_src_J=src_J)
    with tempfile.NamedTemporaryFile(suffix=".ckpt", delete=False) as tf:
        ck_path = tf.name
    try:
        c12.grow_c12_mat(256, cfg_ck, 1302100, s32_ck, stop_n=140, ckpt_out=ck_path, matter_src_J=src_J)
        m_sp, tr_s, _, gt_s, dl_s, ph_s = c12.grow_c12_mat(256, cfg_ck, 1302100, s32_ck, ckpt_in=ck_path, matter_src_J=src_J)
    finally:
        if os.path.exists(ck_path):
            os.remove(ck_path)
    ph_off, leak_ck = c12.solve_johnston_field(256, m_full, 0.5, src_J)
    ck_ok = (m_full == m_sp)
    ck_phi_diff = max(abs(ph_f[i] - ph_s[i]) for i in range(256))
    on_off_diff = max(abs(ph_f[i] - ph_off[i]) for i in range(256))
    assert ck_ok and ck_phi_diff == 0.0 and on_off_diff < 1e-12 and leak_ck == 0.0
    print(f"  [CKPT 140->256 SCOV+2SRC] bit_eq={ck_ok} phi_ckpt_diff={ck_phi_diff:.1e} on_off={on_off_diff:.2e} leak={leak_ck:.1e}", flush=True)

    # Structural Obstruction #12: Mass-shell d_MM(M) on flat M^4 vs saved Paper-12 N=4096 sets
    obs12 = {}
    for N in (512, 1024, 4096):
        m_flat = c12.gen_mink(4, N, random.Random(1303000 + N))
        obs12[f"FLAT_MINK4D_N{N}"] = shell_spectrum_on_mat(N, m_flat, seed=42 + N)
        o = obs12[f"FLAT_MINK4D_N{N}"]
        print(f"  [OBS12] FLAT_MINK4D_N{N:<4d} vbar={o['vbar']:5.1f} | fix[12,64]={o['tail_fixed_12_64_d']:.3f} | scov{o['tail_scov_window']}={o['tail_scov_d']:.3f}", flush=True)
    c11_mats = os.path.join(C11_DIR, "_c11_mats")
    for fn in sorted(os.listdir(c11_mats)):
        if not fn.endswith(".zlib"):
            continue
        raw = zlib.decompress(open(os.path.join(c11_mats, fn), "rb").read())
        N = int(round(len(raw) ** 0.5))
        tag = fn.replace(".zlib", "")
        obs12[tag] = shell_spectrum_on_mat(N, raw, seed=99)
        o = obs12[tag]
        print(f"  [OBS12] {tag:28s} vbar={o['vbar']:5.1f} | fix[12,64]={o['tail_fixed_12_64_d']:.3f} | scov{o['tail_scov_window']}={o['tail_scov_d']:.3f}", flush=True)

    return {
        "runtime_s": round(time.time() - t0, 2),
        "c11_compat": compat,
        "checkpoint_140_to_256_scov_twosource": {
            "bit_identical": ck_ok,
            "spacelike_pair": [x1, x2],
            "max_trace_diff": max(abs(tr_f[i] - tr_s[i]) for i in range(256)),
            "max_gate_diff": max(abs(gt_f[i] - gt_s[i]) for i in range(256)),
            "max_dloc_diff": max(abs(dl_f[i] - dl_s[i]) for i in range(256)),
            "max_phi_ckpt_diff": ck_phi_diff,
            "max_online_offline_phi_diff": on_off_diff,
            "acausal_leak": leak_ck,
        },
        "obstruction12_mass_shell_spectrum": obs12,
    }


def run_a2_arm(arm: str, scov_kw: dict, reps: int = 4) -> dict:
    t0 = time.time()
    print(f"\n=== Block A2 Arm {arm} (N=1024, {reps} reps, disjoint seeds) ===", flush=True)
    uv_seeds, uv_meta = (c12.draw_cov44_uv_seeds(reps, 32, 1310000) if arm == "UV" else (None, None))
    seed_base = 1310500 if arm == "UV" else 1320500
    gate_variants = [
        ("UNGATED", 0),
        ("GLOB_G35", 1),
        ("LOC_G35", 2),
        ("SCOV_LOC_G35", 4),
    ]
    rows = {}
    max_pur4 = 0.0
    for fname, base in FAMILIES:
        rows[fname] = {}
        for gname, gmode in gate_variants:
            cfg = c12.with_gate(base, gate_mode=gmode, **(scov_kw if gmode == 4 else {}))
            mats, tail256 = [], []
            d1024_l, gbar_l, gend_l, dloc_l = [], [], [], []
            for r in range(reps):
                sd = seed_base + r * 97
                s32 = uv_seeds[r] if arm == "UV" else None
                m, _, _, gt, dl, _ = c12.grow_c12_mat(1024, cfg, sd, s32)
                mats.append(m)
                tail256.append(c12.slice_mat(m, 1024, 768, 1024))
                d1024_l.append(c12.xray_c9(1024, m, sd + 5)["d_MM"])
                gbar_l.append(sum(gt[32:]) / (1024 - 32))
                gend_l.append(gt[-1])
                dloc_l.append(dl[-1])

            m9_c9 = c12.eval_mirror9_ensemble_c9(1024, mats, seed_base + 5000)
            m9_c10 = c12.eval_mirror9_c10_ensemble(1024, mats, seed_base + 5000)
            m12 = c12.eval_mirror12_ensemble(1024, mats, seed_base + 7000)
            m10_tail, p10_t = c12.eval_mirror10_ensemble_c9(256, tail256, seed_base + 9000)
            m11_tail, p11_t = c12.eval_mirror11_ensemble_c9(256, tail256, seed_base + 11000)
            max_pur4 = max(max_pur4, p10_t, p11_t)

            # Interior open sub-diamond QFT audit (x_min=32, M in [140,320], 1 per rep -> aggregated)
            sub_m10_l, sub_m11_l, sub_sizes = [], [], []
            for r, m in enumerate(mats):
                ds = c12.extract_interior_subdiamonds(1024, m, x_min=32, M_min=140, M_max=320, M_target=256, max_ov=0.25, max_diams=1, seed=seed_base + 13000 + r)
                if ds:
                    d0 = ds[0]
                    sub_sizes.append(d0["M"])
                    r10 = c12.eval_mirror10_single_c9(d0["M"], d0["mat"], 0.0, seed_base + 15000 + r * 37)
                    r11 = c12.eval_mirror11_single_c9(d0["M"], d0["mat"], 0.0, seed_base + 17000 + r * 43)
                    sub_m10_l.append(r10); sub_m11_l.append(r11)
                    max_pur4 = max(max_pur4, r10["sj4_purity_err"], r11["sj4_purity_err"])

            sub_g10, sub_g11 = False, False
            if sub_m10_l:
                ns = len(sub_m10_l)
                a10 = {k: round(sum(x[k] for x in sub_m10_l) / ns, 5) for k in sub_m10_l[0]}
                a10["kg_residual"] = float(max(x["kg_residual"] for x in sub_m10_l))
                a10["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in sub_m10_l))
                a10["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in sub_m10_l))
                a11 = {k: round(sum(x[k] for x in sub_m11_l) / ns, 5) for k in sub_m11_l[0]}
                a11["kg_residual"] = float(max(x["kg_residual"] for x in sub_m11_l))
                a11["acausal_E_leakage"] = float(max(x["acausal_E_leakage"] for x in sub_m11_l))
                a11["max_comm_cross"] = float(max(x["max_comm_cross"] for x in sub_m11_l))
                a11["sj4_purity_err"] = float(max(x["sj4_purity_err"] for x in sub_m11_l))
                vmi = [x["min_MI_spacelike"] for x in sub_m11_l if x["min_MI_spacelike"] > -0.5]
                vssa = [x["min_SSA_spacelike"] for x in sub_m11_l if x["min_SSA_spacelike"] > -0.5]
                a11["min_MI_spacelike"] = round(float(min(vmi)), 6) if len(vmi) >= max(1, ns // 2) else -1.0
                a11["min_SSA_spacelike"] = round(float(min(vssa)), 6) if len(vssa) >= max(1, ns // 2) else -1.0
                sub_g10 = bool(c12.classify_mirror10(a10)["gate10_pass"])
                sub_g11 = bool(c12.classify_mirror11(a11)["gate11_pass"])

            entry = {
                "d_1024": round(sum(d1024_l) / reps, 4),
                "d_loc_end": round(sum(dloc_l) / reps, 4),
                "g_mean": round(sum(gbar_l) / reps, 4),
                "g_end": round(sum(gend_l) / reps, 4),
                "R_C9": round(m9_c9["rg_matched"]["mean_R_bulk"], 4),
                "H_C9": round(m9_c9["rg_matched"]["huygens_ratio"], 4),
                "G9_C9": bool(m9_c9["classification"]["gate9_pass"]),
                "R_C10": round(m9_c10["adaptive_eps"]["mean_R_bulk"], 4),
                "H_C10": round(m9_c10["adaptive_eps"]["huygens_ratio"], 4),
                "G9_C10": bool(m9_c10["classification"]["gate9_pass"]),
                "kappa2": round(m12["stats"]["kappa2"], 4),
                "m12_nearest": m12["classification"]["nearest_manifold"],
                "G12": bool(m12["classification"]["gate12_pass"]),
                "tail_G10": bool(m10_tail["classification"]["gate10_pass"]),
                "tail_G11": bool(m11_tail["classification"]["gate11_pass"]),
                "sub_n": len(sub_m10_l),
                "sub_mean_M": round(sum(sub_sizes) / len(sub_sizes), 1) if sub_sizes else 0.0,
                "sub_G10": sub_g10,
                "sub_G11": sub_g11,
                "max_acausal": float(max(
                    m9_c10["adaptive_eps"]["acausal_leakage"],
                    m12["stats"]["acausal_leakage"],
                    m10_tail["rg_matched"]["acausal_E_leakage"],
                    m11_tail["rg_matched"]["acausal_E_leakage"],
                )),
                "max_kg_res": float(max(
                    m10_tail["rg_matched"]["kg_residual"],
                    m11_tail["rg_matched"]["kg_residual"],
                )),
            }
            rows[fname][gname] = entry
            print(
                f"  [{arm}] {fname:6s} {gname:12s} | d={entry['d_1024']:.2f} dloc={entry['d_loc_end']:.2f} "
                f"g={entry['g_mean']:.3f}/{entry['g_end']:.3f} | R10={entry['R_C10']:+.2f}({entry['G9_C10']}) "
                f"k2={entry['kappa2']:.3f}({entry['G12']}) | T={entry['tail_G10']}/{entry['tail_G11']} "
                f"Sub={entry['sub_G10']}/{entry['sub_G11']}",
                flush=True,
            )
    return {
        "arm": arm, "N": 1024, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "uv_seed_meta": uv_meta, "max_sj4_purity": max_pur4, "results": rows,
    }


def run_a3(scov_kw: dict, reps: int = 8) -> dict:
    t0 = time.time()
    print(f"\n=== Block A3: Zero-Relaxation 12-Gate Dodeca Audit at N=512 ({reps} reps, SCOV_LOC_G35) ===", flush=True)
    sb = 1330000
    uv_seeds, uv_meta = c12.draw_cov44_uv_seeds(reps, 32, 1335000)
    models = [
        ("REF_MINK4D", None, None, False, False),
        ("C12_SCOV_DYAD42", c12.with_gate(c12.CFG_DYAD42, gate_mode=4, **scov_kw), None, False, False),
        ("C12_SCOV_CSRG41", c12.with_gate(c12.CFG_CSRG41, gate_mode=4, **scov_kw), None, False, False),
        ("C12_SCOV_LF37", c12.with_gate(c12.CFG_LF37, gate_mode=4, **scov_kw), None, False, False),
        ("C12_SCOV_CSRG41_UV", c12.with_gate(c12.CFG_CSRG41, gate_mode=4, **scov_kw), uv_seeds, True, True),
    ]
    res = {}
    max_pur = 0.0
    for idx, (name, cfg, uvs, e_sl, e_sd) in enumerate(models):
        r, p = c12.run_c12_n512_12gate_model(
            name, cfg, reps, sb + idx * 1000, uv_seeds=uvs, eval_ir_slice=e_sl, eval_ir_subdiam=e_sd
        )
        res[name] = r
        max_pur = max(max_pur, p)
    return {
        "N": 512, "reps": reps, "runtime_s": round(time.time() - t0, 2),
        "uv_seed_meta": uv_meta, "max_sj_purity": max_pur, "models": res,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["a1", "uv", "4d", "a3", "merge", "all"], default="all")
    ap.add_argument("--lo-frac", type=float, default=0.25)
    ap.add_argument("--hi-frac", type=float, default=1.00)
    ap.add_argument("--lo-cap", type=int, default=128)
    ap.add_argument("--hi-cap", type=int, default=384)
    args = ap.parse_args()
    scov_kw = dict(
        scov_lo_frac=args.lo_frac, scov_hi_frac=args.hi_frac,
        scov_lo_cap=args.lo_cap, scov_hi_cap=args.hi_cap,
    )
    os.makedirs(PARTS_DIR, exist_ok=True)

    def save_part(k, obj):
        p = os.path.join(PARTS_DIR, f"{k}.json")
        with open(p, "w") as f:
            json.dump(obj, f, indent=2, sort_keys=True)
            f.write("\n")

    if args.part in ("a1", "all"):
        save_part("a1", run_a1(scov_kw))
    if args.part in ("uv", "all"):
        save_part("uv", run_a2_arm("UV", scov_kw, reps=4))
    if args.part in ("4d", "all"):
        save_part("4d", run_a2_arm("4D", scov_kw, reps=4))
    if args.part in ("a3", "all"):
        save_part("a3", run_a3(scov_kw, reps=8))
    if args.part in ("merge", "all"):
        parts = {k: json.load(open(os.path.join(PARTS_DIR, f"{k}.json"))) for k in ("a1", "uv", "4d", "a3")}
        out_path = os.path.join(C12_DIR, "c12a_scov_gate_study_20261227.json")
        payload = {
            "track": "C-12A",
            "title": "Structural Obstruction #12 & Pure-Order Scale-Covariant Sub-Diamond Gate (SCOV_LOC_G35)",
            "scov_params": scov_kw,
            "block_a1_compat_and_obstruction12": parts["a1"],
            "block_a2_arm_uv_n1024": parts["uv"],
            "block_a2_arm_4d_n1024": parts["4d"],
            "block_a3_n512_12gate": parts["a3"],
        }
        with open(out_path, "w") as f:
            json.dump(payload, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"\n[MERGED] {out_path} ({os.path.getsize(out_path):,} B)", flush=True)


if __name__ == "__main__":
    main()
