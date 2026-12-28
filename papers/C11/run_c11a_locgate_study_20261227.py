#!/usr/bin/env python3
"""Track C-11A: Local Alexandrov Sub-Diamond Dimension Gate (LOC_G35) & 12-Gate Dodeca Audit.

Frozen gate from disjoint Phase-0 screen:
  LOC_G35: gate_mode=2 (newborn mesoscale sub-diamond EMA M in [12,64]), d0=3.2, w=0.5, alpha=0.05.

Blocks:
  A1: 0-bit backward compatibility vs C-10 + bit-exact checkpoint split certification.
  A2: Controlled 2-arm (UV Cov(4,4) vs 4D control) x 3-model (CSRG41, DYAD42, LF37) x
      3-gate (UNGATED, Paper-11 GLOB_G35, C-11 LOC_G35) study at N=1024 (4 reps, disjoint seeds).
      Evaluates adaptive Mirror #9, Mirror #12, and BOTH tail-slab and interior open sub-diamond QFT.
  A3: Zero-relaxation 12-gate Dodeca audit at N=512 (8 reps, disjoint seeds) for REF_MINK4D,
      C11_LOC_G35_CSRG41, C11_LOC_G35_DYAD42, C11_LOC_G35_LF37, and C11_LOC_G35_CSRG41_UV.
"""
from __future__ import annotations

import ctypes
import hashlib
import json
import math
import os
import random
import sys
import tempfile
import time

C11_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, C11_DIR)

import c11_common_20261227 as c11  # noqa: E402

OUT_JSON = os.path.join(C11_DIR, "c11a_locgate_study_20261227.json")

_B = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.22, "w2": 1.8, "beta_hom": 20.0, "macro_w": 2.5, "beta_r2": 24.0}
_BH28 = {"K_cand": 16, "eta": 0.6, "pmin_mode": 4, "w1": 0.20, "w2": 1.8, "beta_hom": 22.0, "macro_w": 2.0, "beta_r2": 24.0}

MODELS = {
    "CSRG41": {**_BH28, "mode": 41, "p0": 0.32, "c0": 2.0, "c_lo": 0.05, "c_hi": 25.0, "k_rho": 0.12, "extra_rg": 0.78, "vol_pow": 0.74},
    "DYAD42": {**_B, "mode": 42, "p0": 0.33, "vol_pow": 2.0, "k_r": 3.2, "extra_rg": 0.80},
    "LF37":   {**_BH28, "mode": 37, "p0": 0.28, "k_r": 24.0, "extra_rg": 0.81},
}

GATES = {
    "UNGATED":  {"gate_mode": 0, "gate_d0": 3.5, "gate_w": 0.3, "gate_alpha": 0.05},
    "GLOB_G35": {"gate_mode": 1, "gate_d0": 3.5, "gate_w": 0.3, "gate_alpha": 0.05},
    "LOC_G35":  {"gate_mode": 2, "gate_d0": 3.5, "gate_w": 0.3, "gate_alpha": 0.05},
}


def block_a1_bit_compat() -> dict:
    print("=== [C-11A Block A1] 0-Bit Backward Compatibility & Checkpoint Exactness ===", flush=True)
    seed = 1100001
    s32 = c11.gen_mink(4, 32, random.Random(seed + 777))
    s_arr = (ctypes.c_uint8 * (32 * 32)).from_buffer_copy(s32)
    compat = {}
    for nm, base in MODELS.items():
        out10 = (ctypes.c_uint8 * (256 * 256))()
        tr10 = (ctypes.c_double * 256)()
        bs10 = (ctypes.c_double * 4)()
        gt10 = (ctypes.c_double * 256)()
        c11.LIB10_ORIG.grow_c10_trajectory_ckpt(
            256, 32, s_arr, *c11._cfg_args(base), seed, out10, tr10, bs10,
            256, b"", b"", 0, 3.0, 0.5, gt10,
        )
        m11, tr11, _, _, _, _ = c11.grow_c11_mat(256, base, seed, s32)
        b_ok = (m11 == bytes(out10)) and all(tr11[i] == float(tr10[i]) for i in range(256))
        assert b_ok, f"0-bit backward compatibility failed for {nm}!"
        compat[nm] = {"N": 256, "zero_bit_diff_vs_c10": True, "mat_sha256_prefix": hashlib.sha256(m11).hexdigest()[:16]}

    # Checkpoint bit-exactness for LOC_G35 + matter_mode=1
    J = [0.0] * 256
    J[16] = 3.0
    cfg_ck = dict(MODELS["CSRG41"], **GATES["LOC_G35"], matter_mode=1, matter_kappa=1.0, matter_m=0.5)
    m_full, tr_full, _, gt_full, dl_full, phi_full = c11.grow_c11_mat(256, cfg_ck, seed + 17, s32, matter_src_J=J)
    with tempfile.NamedTemporaryFile(delete=False) as tf:
        ck = tf.name
    try:
        c11.grow_c11_mat(256, cfg_ck, seed + 17, s32, stop_n=140, ckpt_out=ck, matter_src_J=J)
        m_res, tr_res, _, gt_res, dl_res, phi_res = c11.grow_c11_mat(256, cfg_ck, seed + 17, s32, ckpt_in=ck, matter_src_J=J)
    finally:
        if os.path.exists(ck):
            os.remove(ck)
    ck_ok = (m_full == m_res and tr_full == tr_res and gt_full == gt_res and dl_full == dl_res and phi_full == phi_res)
    assert ck_ok, "Checkpoint resume bit-identity failed!"
    phi_off, leak = c11.solve_johnston_field(256, m_full, 0.5, J)
    max_phi_diff = max(abs(phi_full[i] - phi_off[i]) for i in range(256))
    assert leak == 0.0 and max_phi_diff < 1e-13
    print(f"  [PASS] 3/3 models 0-bit identical to C-10; ckpt 140->256 0-bit exact; online/offline phi diff={max_phi_diff:.2e}", flush=True)
    return {
        "c10_zero_bit_compat": compat,
        "ckpt_split_140_256_zero_bit_exact": True,
        "online_vs_offline_phi_max_diff": max_phi_diff,
        "johnston_acausal_leakage": leak,
    }


def eval_arm_n1024(arm: str, reps: int, seed_base: int, uv_seeds: list[bytes] | None) -> tuple[dict, float]:
    print(f"\n=== [C-11A Block A2] Arm {arm} Head-to-Head (N=1024, {reps} reps) ===", flush=True)
    arm_res = {}
    max_pur4 = 0.0
    for m_idx, (m_name, m_cfg) in enumerate(MODELS.items()):
        arm_res[m_name] = {}
        for g_idx, (g_name, g_cfg) in enumerate(GATES.items()):
            t0 = time.time()
            cfg = dict(m_cfg, **g_cfg)
            mats_1024, mats_tail = [], []
            d_1024_l, d_256_l, d_loc_end_l, g_mean_l, g_end_l, lam_end_l = [], [], [], [], [], []
            sub_m10_l, sub_m11_l, sub_M_l, sub_d_l = [], [], [], []
            for r in range(reps):
                seed = seed_base + r * 97
                s32 = uv_seeds[r] if uv_seeds is not None else None
                m, tr, _, gt, dl, _ = c11.grow_c11_mat(1024, cfg, seed, s32)
                mats_1024.append(m)
                mats_tail.append(c11.slice_mat(m, 1024, 768, 1024))
                m256 = c11.prefix_mat(m, 1024, 256)
                d_256_l.append(c11.xray_c9(256, m256, seed + 1)["d_MM"])
                d_1024_l.append(c11.xray_c9(1024, m, seed + 2)["d_MM"])
                g_mean_l.append(sum(gt[32:]) / (1024 - 32))
                g_end_l.append(gt[1023])
                d_loc_end_l.append(dl[1023])
                lam_end_l.append(tr[1023])

                # Interior open Alexandrov sub-diamond strictly disjoint from [0..31]
                ds = c11.extract_interior_subdiamonds(
                    1024, m, x_min=32, M_min=140, M_max=320, M_target=256,
                    max_ov=0.25, max_diams=2, seed=seed_base + 50000 + m_idx * 1000 + g_idx * 100 + r,
                )
                for di, d_item in enumerate(ds):
                    sub_M_l.append(d_item["M"])
                    sub_d_l.append(c11.xray_c9(d_item["M"], d_item["mat"], seed + 40 + di)["d_MM"])
                    r10 = c11.eval_mirror10_single_c9(d_item["M"], d_item["mat"], 0.0, seed + 100 + di * 37)
                    r11 = c11.eval_mirror11_single_c9(d_item["M"], d_item["mat"], 0.0, seed + 200 + di * 43)
                    sub_m10_l.append(r10); sub_m11_l.append(r11)
                    max_pur4 = max(max_pur4, r10["sj4_purity_err"], r11["sj4_purity_err"])

            m9_c9 = c11.eval_mirror9_ensemble_c9(1024, mats_1024, seed_base + 7000 + m_idx * 300 + g_idx * 30)
            m9_c10 = c11.eval_mirror9_c10_ensemble(1024, mats_1024, seed_base + 7000 + m_idx * 300 + g_idx * 30)
            m12 = c11.eval_mirror12_ensemble(1024, mats_1024, seed_base + 9000 + m_idx * 300 + g_idx * 30)
            m10_tail, p10t = c11.eval_mirror10_ensemble_c9(256, mats_tail, seed_base + 11000 + m_idx * 300 + g_idx * 30)
            m11_tail, p11t = c11.eval_mirror11_ensemble_c9(256, mats_tail, seed_base + 13000 + m_idx * 300 + g_idx * 30)
            max_pur4 = max(max_pur4, p10t, p11t)

            sub_qft = {"n_subdiamonds": len(sub_m10_l), "G10_subdiam": False, "G11_subdiam": False}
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
                c10s = c11.classify_mirror10(a10)
                c11s = c11.classify_mirror11(a11)
                sub_qft = {
                    "n_subdiamonds": ns,
                    "mean_M": round(sum(sub_M_l) / ns, 2),
                    "mean_d_MM_subdiam": round(sum(sub_d_l) / ns, 4),
                    "mirror10": {"rg_matched": a10, "classification": c10s},
                    "mirror11": {"rg_matched": a11, "classification": c11s},
                    "G10_subdiam": bool(c10s["gate10_pass"]),
                    "G11_subdiam": bool(c11s["gate11_pass"]),
                }

            avg = lambda xs: sum(xs) / len(xs)
            cell = {
                "runtime_s": round(time.time() - t0, 2),
                "d_256": round(avg(d_256_l), 4),
                "d_1024": round(avg(d_1024_l), 4),
                "d_loc_end": round(avg(d_loc_end_l), 4),
                "gate_traj_mean": round(avg(g_mean_l), 4),
                "gate_end_mean": round(avg(g_end_l), 4),
                "trace_end_mean": round(avg(lam_end_l), 4),
                "mirror9_c9": m9_c9,
                "mirror9_c10_adaptive": m9_c10,
                "mirror12": m12,
                "tail_slab_768_1024": {
                    "mirror10": m10_tail, "mirror11": m11_tail,
                    "G10_tail": bool(m10_tail["classification"]["gate10_pass"]),
                    "G11_tail": bool(m11_tail["classification"]["gate11_pass"]),
                },
                "interior_subdiamond": sub_qft,
                "G9_c9": bool(m9_c9["classification"]["gate9_pass"]),
                "G9_c10": bool(m9_c10["classification"]["gate9_pass"]),
                "G12": bool(m12["classification"]["gate12_pass"]),
            }
            arm_res[m_name][g_name] = cell
            print(
                f"  {arm:3s} | {m_name:6s} {g_name:8s} | d={cell['d_256']:.2f}->{cell['d_1024']:.2f} "
                f"dloc={cell['d_loc_end']:.2f} gbar={cell['gate_traj_mean']:.3f} gend={cell['gate_end_mean']:.3f} | "
                f"G9(c9/c10)={int(cell['G9_c9'])}/{int(cell['G9_c10'])} G12={int(cell['G12'])}(k2={m12['stats']['kappa2']:.3f}) | "
                f"tail10/11={int(cell['tail_slab_768_1024']['G10_tail'])}/{int(cell['tail_slab_768_1024']['G11_tail'])} "
                f"sub10/11={int(sub_qft['G10_subdiam'])}/{int(sub_qft['G11_subdiam'])}(n={sub_qft['n_subdiamonds']})",
                flush=True,
            )
    return arm_res, max_pur4


def block_a3_dodeca_n512() -> tuple[dict, float]:
    print("\n=== [C-11A Block A3] Zero-Relaxation 12-Gate Dodeca Audit (N=512, 8 reps) ===", flush=True)
    uv8, uv8_sum = c11.draw_cov44_uv_seeds(8, 32, 1106000)
    print(f"  UV Cov(4,4) 8 seeds: mean_d={uv8_sum['mean_d_MM']}, dim>=3={uv8_sum['golumbic_dim_ge_3']}", flush=True)
    models_a3 = [
        ("REF_MINK4D", None, None, False, False),
        ("C11_LOC_G35_CSRG41", dict(MODELS["CSRG41"], **GATES["LOC_G35"]), None, False, False),
        ("C11_LOC_G35_DYAD42", dict(MODELS["DYAD42"], **GATES["LOC_G35"]), None, False, False),
        ("C11_LOC_G35_LF37", dict(MODELS["LF37"], **GATES["LOC_G35"]), None, False, False),
        ("C11_LOC_G35_CSRG41_UV", dict(MODELS["CSRG41"], **GATES["LOC_G35"]), uv8, True, True),
    ]
    out = {"uv8_seed_summary": uv8_sum, "models": {}}
    max_pur = 0.0
    for idx, (nm, cfg, uvs, do_ir, do_sub) in enumerate(models_a3):
        res, pur = c11.run_c11_n512_12gate_model(
            nm, cfg, reps=8, seed_base=1105000 + idx * 1000,
            uv_seeds=uvs, eval_ir_slice=do_ir, eval_ir_subdiam=do_sub,
        )
        out["models"][nm] = res
        max_pur = max(max_pur, pur)
    return out, max_pur


PARTS_A = os.path.join(C11_DIR, "_c11a_parts")


def save_part(name: str, obj) -> None:
    os.makedirs(PARTS_A, exist_ok=True)
    with open(os.path.join(PARTS_A, f"{name}.json"), "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, sort_keys=True)


def load_part(name: str):
    with open(os.path.join(PARTS_A, f"{name}.json"), encoding="utf-8") as f:
        return json.load(f)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["a1", "uv", "4d", "a3", "merge", "all"], default="all")
    args = ap.parse_args()
    t0 = time.time()

    if args.part in ("a1", "all"):
        a1 = block_a1_bit_compat()
        save_part("a1", a1)
    if args.part in ("uv", "all"):
        uv4, uv4_sum = c11.draw_cov44_uv_seeds(4, 32, 1101000)
        print(f"\n  Arm UV Cov(4,4) 4 seeds: mean_d={uv4_sum['mean_d_MM']}, dim>=3={uv4_sum['golumbic_dim_ge_3']}", flush=True)
        arm_uv, pur_uv = eval_arm_n1024("UV", 4, 1101500, uv4)
        save_part("uv", {"uv4_seed_summary": uv4_sum, "arm_UV": arm_uv, "max_sj4_purity": pur_uv})
    if args.part in ("4d", "all"):
        arm_4d, pur_4d = eval_arm_n1024("4D", 4, 1102500, None)
        save_part("4d", {"arm_4D": arm_4d, "max_sj4_purity": pur_4d})
    if args.part in ("a3", "all"):
        a3, pur_a3 = block_a3_dodeca_n512()
        save_part("a3", {"block_a3_n512_dodeca": a3, "max_sj_purity": pur_a3})
    if args.part in ("merge", "all"):
        a1 = load_part("a1")
        uv = load_part("uv")
        f4 = load_part("4d")
        a3 = load_part("a3")
        payload = {
            "track": "C-11A",
            "title": "Local Alexandrov Sub-Diamond Dimension Gate (LOC_G35) & Zero-Relaxation 12-Gate Dodeca Audit",
            "frozen_gate_LOC_G35": GATES["LOC_G35"],
            "block_a1_bit_compat": a1,
            "block_a2_n1024_head_to_head": {
                "reps": 4,
                "uv4_seed_summary": uv["uv4_seed_summary"],
                "arm_UV": uv["arm_UV"],
                "arm_4D": f4["arm_4D"],
            },
            "block_a3_n512_dodeca": a3["block_a3_n512_dodeca"],
            "max_sj_purity": max(uv["max_sj4_purity"], f4["max_sj4_purity"], a3["max_sj_purity"]),
            "total_runtime_s": round(time.time() - t0, 2),
        }
        raw = json.dumps(payload, indent=2, sort_keys=True).encode("utf-8")
        with open(OUT_JSON, "wb") as f:
            f.write(raw)
        sha = hashlib.sha256(raw).hexdigest()
        print(f"\n[C-11A COMPLETE] {OUT_JSON} ({len(raw)} B, sha256={sha[:16]}...) in {payload['total_runtime_s']}s", flush=True)


if __name__ == "__main__":
    main()
