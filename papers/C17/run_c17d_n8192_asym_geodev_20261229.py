#!/usr/bin/env python3
"""Track C-17D (Cosmogenesis Paper 18 / Phase 17):
Matched-Seed Multi-Rep N=4096 (128x) & Dual N=8192 (256x) Asymmetric Sag-Only Equilibrium
VCSRG47-ASYM (4D S978/R1/R2 & Cov(4,4) UV U1/U2/U3) Audited Across ALL 19 MIRRORS
(Mirrors #1-#19, including Mirror #18 Optimal-Transport Ollivier-Ricci & Mirror #19
Exact Triangle-Free Spectral Action Moments + Time-Symmetric Alexandrov Geodesic Deviation).

Usage: --run TAG [--stop-n K] | --eval-only TAG | --merge
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import math
import os
import random
import sys
import time
import zlib

os.environ["OPENBLAS_NUM_THREADS"] = "1"

C17_DIR = os.path.dirname(os.path.abspath(__file__))
if C17_DIR not in sys.path:
    sys.path.insert(0, C17_DIR)

import c17_common_20261229 as c17  # noqa: E402

PARTS = os.path.join(C17_DIR, "_c17d_parts")
MATS = os.path.join(C17_DIR, "_c17_mats")
CKPTS = os.path.join(C17_DIR, "_c17d_ckpts")
OUT_JSON = os.path.join(C17_DIR, "c17d_n8192_asym_geodev_20261229.json")

TRAJ_SPECS = {
    "C17_VCSRG47_N4096_S978":        (4096, 978001,  False, 0),
    "C17_VCSRG47_N4096_R1":          (4096, 1043001, False, 0),
    "C17_VCSRG47_N4096_R2":          (4096, 1044001, False, 0),
    "C17_UV_COV44_VCSRG47_N4096_U1": (4096, 1160001, True,  1160555),
    "C17_UV_COV44_VCSRG47_N4096_U2": (4096, 1360001, True,  1360555),
    "C17_UV_COV44_VCSRG47_N4096_U3": (4096, 1361001, True,  1361555),
    "C17_VCSRG47_N8192_S978":        (8192, 978001,  False, 0),
    "C17_UV_COV44_VCSRG47_N8192_U2": (8192, 1360001, True,  1360555),
}

CKPT_SOURCES = {
    "C17_VCSRG47_N8192_S978":        "C17_VCSRG47_N4096_S978_4096.ckpt",
    "C17_UV_COV44_VCSRG47_N8192_U2": "C17_UV_COV44_VCSRG47_N4096_U2_4096.ckpt",
}


def eval_both_m9(N: int, mat: bytes, seed: int) -> dict:
    return {
        "c9_fixed_floor": c17.eval_mirror9_ensemble_c9(N, [mat], seed),
        "c10_adaptive_eps": c17.eval_mirror9_c10_ensemble(N, [mat], seed),
    }


def evaluate_large_mat(name: str, mat: bytes, N: int, seed: int, extra: dict) -> dict:
    t0 = time.time()
    pre = lambda n: mat if n == N else c17.prefix_mat(mat, N, n)  # noqa: E731
    ns = [n for n in (32, 64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    xr = {}
    for i, n in enumerate(ns):
        x = c17.xray_c9(n, pre(n), seed + 1 + i)
        xr[str(n)] = {k: round(x[k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
    alpha = round(math.log(max(1.0, xr[str(N)]["h"]) / max(1.0, xr["32"]["h"])) / math.log(N / 32.0), 4)

    dbg_octaves = {}
    for n_bg in [n for n in (512, 1024, 2048, 4096) if n <= N]:
        a_bg = (ctypes.c_uint8 * (n_bg * n_bg)).from_buffer_copy(pre(n_bg))
        g = (ctypes.c_double * 12)()
        c17.LIB17.eval_geodesic_vol_tau_c5(n_bg, a_bg, g)
        dbg_octaves[str(n_bg)] = {"d_BG": round(float(g[2]), 4), "R2_BG": round(float(g[3]), 4)}
    nb = min(N, 4096)

    m9_ns = [n for n in ns if n >= (512 if N == 8192 else 1024)]
    m9 = {str(n): eval_both_m9(n, pre(n), seed + 5000 + 2000 * k) for k, n in enumerate(m9_ns)}
    m12 = {str(n): c17.eval_mirror12_ensemble(n, [pre(n)], seed + 9000 + n) for n in m9_ns}
    m16_oct = {str(n): c17.eval_mirror16_single(n, pre(n), n_probes=64, n_bases=32) for n in m9_ns}
    m17_oct = {str(n): c17.eval_mirror17_single(n, pre(n)) for n in m9_ns}
    m18_oct = {str(n): c17.eval_mirror18_single(n, pre(n), max_edges=(256 if n >= 4096 else 512)) for n in m9_ns}
    m19_oct = {str(n): c17.eval_mirror19_single(n, pre(n), max_diams=256, check_dense_spec=False) for n in m9_ns}
    vcov_final = c17.vol_cov_link_ratio_c15(N, mat)

    ir_tail = c17.slice_mat(mat, N, N - 256, N)
    d_tail = c17.xray_c9(256, ir_tail, seed + 12000)["d_MM"]
    m10_t, p10t = c17.eval_mirror10_ensemble_c9(256, [ir_tail], seed + 13000)
    m11_t, p11t = c17.eval_mirror11_ensemble_c9(256, [ir_tail], seed + 15000)

    xmin = 1024 if N == 4096 else 2048
    max_d = 4 if N == 4096 else 6
    sub_r, ps = c17.eval_subdiamond_qft_c11(
        N, mat, seed + 17000, x_min=xmin, M_min=200, M_max=310, M_target=256, max_ov=0.25, max_diams=max_d,
    )
    if sub_r["n_subdiamonds"] == 0:
        sub_r, ps = c17.eval_subdiamond_qft_c11(
            N, mat, seed + 17500, x_min=max(32, xmin // 2), M_min=160, M_max=310, M_target=256, max_ov=0.35, max_diams=max_d,
        )

    m14 = c17.eval_mirror14_single(N, mat, eps_in=0.0, eps_floor=0.004, n_cuts=8 if N == 4096 else 6)
    m15 = c17.eval_mirror15_single(N, mat, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
    m16_final = m16_oct[str(N)]
    m17_final = m17_oct[str(N)]
    m18_final = m18_oct[str(N)]
    m19_final = m19_oct[str(N)]

    max_pur4 = max(p10t, p11t, ps)
    out = {
        "name": name, "N": N, "seed": seed, "mat_sha256": hashlib.sha256(mat).hexdigest(),
        **extra,
        "eval_s": round(time.time() - t0, 1),
        "checkpoints": xr,
        f"alpha_h_32_{N}": alpha,
        f"d_BG_{nb}": dbg_octaves[str(nb)]["d_BG"],
        f"R2_BG_{nb}": dbg_octaves[str(nb)]["R2_BG"],
        "d_BG_octaves": dbg_octaves,
        "vcov_link_scaling": vcov_final,
        "mirror9": m9,
        "mirror12_m05": m12,
        "mirror14_conservation": m14,
        "mirror15_peierls_sky": m15,
        "mirror16_spectral_raych": m16_final,
        "mirror16_octaves": m16_oct,
        "mirror17_fiedler_forman": m17_final,
        "mirror17_octaves": m17_oct,
        "mirror18_ollivier_ricci": m18_final,
        "mirror18_octaves": m18_oct,
        "mirror19_geodev_spectral": m19_final,
        "mirror19_octaves": m19_oct,
        f"tail_slab_{N-256}_{N}": {
            "d_MM": round(d_tail, 4),
            "G10_tail": bool(m10_t["classification"]["gate10_pass"]),
            "G11_tail": bool(m11_t["classification"]["gate11_pass"]),
            "mirror10": m10_t, "mirror11": m11_t,
        },
        "interior_subdiamonds": sub_r,
        "max_sj4_purity": max_pur4,
    }
    m9f = m9[str(N)]["c10_adaptive_eps"]
    m12f = m12[str(N)]
    print(
        f"  [DONE] {name:30s} N={N} | d={xr['32']['d_MM']:.2f}->{xr[str(N)]['d_MM']:.2f} dBG={dbg_octaves[str(nb)]['d_BG']:.2f} | "
        f"g_end={extra.get('gate_end', 0):.3f} lam={extra.get('lam_lf_end', 0):.2f} f0/fp={vcov_final['f0_over_f0pred_med']:.3f} | "
        f"R10={m9f['adaptive_eps']['mean_R_bulk']:+.3f} H10={m9f['adaptive_eps']['huygens_ratio']:.2f} G9={m9f['classification']['gate9_pass']} | "
        f"k2={m12f['stats']['kappa2']:.3f} G12={m12f['classification']['gate12_pass']} | "
        f"Sub={sub_r['G10_subdiam']}/{sub_r['G11_subdiam']}(n={sub_r['n_subdiamonds']}) | "
        f"M17 lam2={m17_final['lam2_fiedler']:.4f} | M18 kLLY={m18_final['kappa_lly_mean']:+.4f} | "
        f"M19 W_mid={m19_final['W_mid_mean']:.3f} c4f={m19_final['S4_cyc4_frac']:.3f}",
        flush=True,
    )
    return out


def find_latest_ckpt(tag: str, target_n: int) -> tuple[int, str]:
    best_k, best_p = 0, ""
    if os.path.isdir(CKPTS):
        for fn in os.listdir(CKPTS):
            if fn.startswith(tag + "_") and fn.endswith(".ckpt"):
                try:
                    k = int(fn[len(tag) + 1 : -5])
                except ValueError:
                    continue
                if best_k < k <= target_n:
                    best_k = k
                    best_p = os.path.join(CKPTS, fn)
    if best_k == 0 and tag in CKPT_SOURCES:
        src_p = os.path.join(CKPTS, CKPT_SOURCES[tag])
        if os.path.isfile(src_p) and 4096 < target_n:
            return 4096, src_p
    return best_k, best_p


def run_one(tag: str, stop_n_override: int | None = None):
    os.makedirs(PARTS, exist_ok=True)
    os.makedirs(MATS, exist_ok=True)
    os.makedirs(CKPTS, exist_ok=True)
    N, seed, is_uv, uv_sb = TRAJ_SPECS[tag]
    cfg = dict(c17.CFG_C17_VCSRG47)
    stop_n = N if stop_n_override is None else int(stop_n_override)
    assert 32 < stop_n <= N

    if is_uv:
        s32 = c17.draw_cov44_uv_seeds(1, seed_base=uv_sb)[0][0]
    else:
        s32 = c17.gen_mink(4, 32, random.Random(seed + 777))

    prev_k, ckpt_in = find_latest_ckpt(tag, stop_n)
    ckpt_out = ""
    if stop_n < N or tag in ("C17_VCSRG47_N4096_S978", "C17_UV_COV44_VCSRG47_N4096_U2"):
        ckpt_out = os.path.join(CKPTS, f"{tag}_{stop_n}.ckpt")

    print(f"=== [C-17D] {tag}: N={N}, stop_n={stop_n}, resume_from={prev_k} ({os.path.basename(ckpt_in) if ckpt_in else 'fresh'}) ===", flush=True)
    t0 = time.time()
    mat, tr, _, gt, dl, _ = c17.grow_c17_mat(
        N, cfg, seed, seed_mat_32=s32, stop_n=stop_n, ckpt_in=ckpt_in, ckpt_out=ckpt_out,
    )
    grow_s = round(time.time() - t0, 1)
    print(f"  [GROW] {tag} {prev_k}->{stop_n} done in {grow_s}s | lam={tr[stop_n-1]:.3f} g={gt[stop_n-1]:.3f} dloc={dl[stop_n-1]:.2f}", flush=True)

    if stop_n < N:
        return

    zpath = os.path.join(MATS, f"{tag}.zlib")
    with open(zpath, "wb") as f:
        f.write(zlib.compress(mat, level=6))
    extra = {
        "is_uv_seed": is_uv,
        "uv_seed_base": uv_sb if is_uv else None,
        "grow_chunk_s": grow_s,
        "lam_lf_end": round(float(tr[N - 1]), 4),
        "lam_lf_mid": round(float(tr[N // 2]), 4),
        "gate_end": round(float(gt[N - 1]), 4),
        "gate_mean_late": round(float(sum(gt[N // 2 : N]) / (N - N // 2)), 4),
        "d_loc_end": round(float(dl[N - 1]), 4),
        "mat_zlib_bytes": os.path.getsize(zpath),
    }
    res = evaluate_large_mat(tag, mat, N, seed, extra)
    part_path = os.path.join(PARTS, f"{tag}.json")
    with open(part_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"  [SAVED PART] {part_path}", flush=True)


def eval_only(tag: str, extra_override: dict | None = None):
    """Evaluate an already-saved .zlib matrix across all 19 mirrors without re-growing."""
    os.makedirs(PARTS, exist_ok=True)
    N, seed, is_uv, uv_sb = TRAJ_SPECS[tag]
    zpath = os.path.join(MATS, f"{tag}.zlib")
    assert os.path.isfile(zpath), f"Missing {zpath}"
    mat = zlib.decompress(open(zpath, "rb").read())
    extra = {
        "is_uv_seed": is_uv,
        "uv_seed_base": uv_sb if is_uv else None,
        "mat_zlib_bytes": os.path.getsize(zpath),
    }
    if extra_override:
        extra.update(extra_override)
    res = evaluate_large_mat(tag, mat, N, seed, extra)
    part_path = os.path.join(PARTS, f"{tag}.json")
    with open(part_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"  [SAVED PART] {part_path}", flush=True)


def merge_all():
    trajs = {}
    for tag in TRAJ_SPECS:
        p = os.path.join(PARTS, f"{tag}.json")
        assert os.path.isfile(p), f"Missing part {p}"
        trajs[tag] = json.load(open(p, "r", encoding="utf-8"))

    arm4d_4k = [trajs[k] for k in ("C17_VCSRG47_N4096_S978", "C17_VCSRG47_N4096_R1", "C17_VCSRG47_N4096_R2")]
    armuv_4k = [trajs[k] for k in ("C17_UV_COV44_VCSRG47_N4096_U1", "C17_UV_COV44_VCSRG47_N4096_U2", "C17_UV_COV44_VCSRG47_N4096_U3")]
    s978_8k = trajs["C17_VCSRG47_N8192_S978"]
    u2_8k = trajs["C17_UV_COV44_VCSRG47_N8192_U2"]

    def arm_sum(lst, N_key="4096"):
        return {
            "n_reps": len(lst),
            "G9_pass_count": sum(1 for x in lst if x["mirror9"][N_key]["c10_adaptive_eps"]["classification"]["gate9_pass"]),
            "G12_pass_count": sum(1 for x in lst if x["mirror12_m05"][N_key]["classification"]["gate12_pass"]),
            "Sub_G10_pass_count": sum(1 for x in lst if x["interior_subdiamonds"]["G10_subdiam"]),
            "Sub_G11_pass_count": sum(1 for x in lst if x["interior_subdiamonds"]["G11_subdiam"]),
            "mean_d_MM": round(sum(x["checkpoints"][N_key]["d_MM"] for x in lst) / len(lst), 4),
            "mean_R_C10": round(sum(x["mirror9"][N_key]["c10_adaptive_eps"]["adaptive_eps"]["mean_R_bulk"] for x in lst) / len(lst), 4),
            "mean_k2": round(sum(x["mirror12_m05"][N_key]["stats"]["kappa2"] for x in lst) / len(lst), 4),
            "mean_lam_end": round(sum(x["lam_lf_end"] for x in lst) / len(lst), 4),
            "mean_M17_lam2": round(sum(x["mirror17_fiedler_forman"]["lam2_fiedler"] for x in lst) / len(lst), 5),
            "mean_M18_kLLY": round(sum(x["mirror18_ollivier_ricci"]["kappa_lly_mean"] for x in lst) / len(lst), 4),
            "mean_M19_W_mid": round(sum(x["mirror19_geodev_spectral"]["W_mid_mean"] for x in lst) / len(lst), 4),
            "mean_M19_c4f": round(sum(x["mirror19_geodev_spectral"]["S4_cyc4_frac"] for x in lst) / len(lst), 4),
        }

    def n8k_brief(x):
        m9f = x["mirror9"]["8192"]["c10_adaptive_eps"]
        m12f = x["mirror12_m05"]["8192"]
        sub = x["interior_subdiamonds"]
        m17 = x["mirror17_fiedler_forman"]
        m18 = x["mirror18_ollivier_ricci"]
        m19 = x["mirror19_geodev_spectral"]
        return {
            "d_MM": x["checkpoints"]["8192"]["d_MM"],
            "d_BG_4096": x["d_BG_4096"],
            "lam_lf_end": x["lam_lf_end"],
            "gate_end": x["gate_end"],
            "G9_pass": m9f["classification"]["gate9_pass"],
            "R_C10": m9f["adaptive_eps"]["mean_R_bulk"],
            "H_LC": m9f["adaptive_eps"]["huygens_ratio"],
            "G12_pass": m12f["classification"]["gate12_pass"],
            "k2": m12f["stats"]["kappa2"],
            "Sub_G10": sub["G10_subdiam"],
            "Sub_G11": sub["G11_subdiam"],
            "n_sub": sub["n_subdiamonds"],
            "min_sub_z": min((sd["min_z"] for sd in sub.get("subdiamonds", [])), default=0.0),
            "M17_lam2": m17["lam2_fiedler"],
            "M18_kLLY": m18["kappa_lly_mean"],
            "M18_gap": m18["max_duality_gap"],
            "M19_S_SA2": m19["S_SA2"],
            "M19_c4f": m19["S4_cyc4_frac"],
            "M19_W_mid": m19["W_mid_mean"],
            "M19_f_geo": m19["f_geo_mean"],
            "M19_tri_err": m19["tri_cube_zero_err"],
            "M19_ls_err": m19["layer_sum_max_err"],
            "zero_deficit_grand_slam": bool(
                m9f["classification"]["gate9_pass"]
                and m12f["classification"]["gate12_pass"]
                and sub["G10_subdiam"]
                and sub["G11_subdiam"]
            ),
        }

    all_t = list(trajs.values())
    summary = {
        "arm_4D_N4096_3rep": arm_sum(arm4d_4k),
        "arm_UV_N4096_3rep": arm_sum(armuv_4k),
        "N8192_S978": n8k_brief(s978_8k),
        "N8192_U2": n8k_brief(u2_8k),
        "global_max_sj4_purity": max(x["max_sj4_purity"] for x in all_t),
        "global_max_m18_duality_gap": max(x["mirror18_ollivier_ricci"]["max_duality_gap"] for x in all_t),
        "global_max_m19_tri_err": max(x["mirror19_geodev_spectral"]["tri_cube_zero_err"] for x in all_t),
        "global_max_m19_layer_sum_err": max(x["mirror19_geodev_spectral"]["layer_sum_max_err"] for x in all_t),
        "dual_arm_zero_deficit_n8192_achieved": bool(
            n8k_brief(s978_8k)["zero_deficit_grand_slam"] and n8k_brief(u2_8k)["zero_deficit_grand_slam"]
        ),
    }

    payload = {
        "track": "C-17D",
        "title": "Matched-Seed 3x4096 4D + 3x4096 UV + Dual N=8192 (256x) VCSRG47-ASYM 19-Mirror Audit",
        "locked_vcsrg47_params": dict(c17.VCSRG47_PARAMS),
        "trajectories": trajs,
        "summary": summary,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[SAVED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)
    print("SUMMARY:", json.dumps(summary, indent=2), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", choices=list(TRAJ_SPECS.keys()))
    ap.add_argument("--eval-only", choices=list(TRAJ_SPECS.keys()))
    ap.add_argument("--stop-n", type=int, default=None)
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.run:
        run_one(args.run, args.stop_n)
    elif args.eval_only:
        eval_only(args.eval_only)
    elif args.merge:
        merge_all()
    else:
        ap.error("Specify --run TAG, --eval-only TAG, or --merge")


if __name__ == "__main__":
    main()
