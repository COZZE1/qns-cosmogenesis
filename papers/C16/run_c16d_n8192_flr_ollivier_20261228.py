#!/usr/bin/env python3
"""Track C-16D (Cosmogenesis Paper 17 / Phase 16):
Matched-Seed Multi-Rep N=4096 (128x) & Dual N=8192 (256x) Self-Damped Equilibrium VCSRG46-FLR
(4D S978/R1/R2 & Cov(4,4) UV U1/U2/U3) Audited Across ALL 18 Mirrors (Mirrors #1-#18, including
Mirror #18 Exact Triangle-Free Ollivier-Ricci & Lin-Lu-Yau Optimal-Transport Curvature).

Usage: --run TAG [--stop-n K] | --merge
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import math
import os
import sys
import time
import zlib

os.environ["OPENBLAS_NUM_THREADS"] = "1"

C16_DIR = os.path.dirname(os.path.abspath(__file__))
if C16_DIR not in sys.path:
    sys.path.insert(0, C16_DIR)

import c16_common_20261228 as c16  # noqa: E402

PARTS = os.path.join(C16_DIR, "_c16d_parts")
MATS = os.path.join(C16_DIR, "_c16_mats")
CKPTS = os.path.join(C16_DIR, "_c16d_ckpts")
OUT_JSON = os.path.join(C16_DIR, "c16d_n8192_flr_ollivier_20261228.json")

TRAJ_SPECS = {
    "C16_VCSRG46_N4096_S978":        (4096, 978001,  False, 0),
    "C16_VCSRG46_N4096_R1":          (4096, 1043001, False, 0),
    "C16_VCSRG46_N4096_R2":          (4096, 1044001, False, 0),
    "C16_UV_COV44_VCSRG46_N4096_U1": (4096, 1160001, True,  1160555),
    "C16_UV_COV44_VCSRG46_N4096_U2": (4096, 1360001, True,  1360555),
    "C16_UV_COV44_VCSRG46_N4096_U3": (4096, 1361001, True,  1361555),
    "C16_VCSRG46_N8192_S978":        (8192, 978001,  False, 0),
    "C16_UV_COV44_VCSRG46_N8192_U2": (8192, 1360001, True,  1360555),
}

CKPT_SOURCES = {
    "C16_VCSRG46_N8192_S978":        "C16_VCSRG46_N4096_S978_4096.ckpt",
    "C16_UV_COV44_VCSRG46_N8192_U2": "C16_UV_COV44_VCSRG46_N4096_U2_4096.ckpt",
}


def eval_both_m9(N: int, mat: bytes, seed: int) -> dict:
    return {
        "c9_fixed_floor": c16.eval_mirror9_ensemble_c9(N, [mat], seed),
        "c10_adaptive_eps": c16.eval_mirror9_c10_ensemble(N, [mat], seed),
    }


def evaluate_large_mat(name: str, mat: bytes, N: int, seed: int, extra: dict) -> dict:
    t0 = time.time()
    pre = lambda n: mat if n == N else c16.prefix_mat(mat, N, n)  # noqa: E731
    ns = [n for n in (32, 64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    xr = {}
    for i, n in enumerate(ns):
        x = c16.xray_c9(n, pre(n), seed + 1 + i)
        xr[str(n)] = {k: round(x[k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
    alpha = round(math.log(max(1.0, xr[str(N)]["h"]) / max(1.0, xr["32"]["h"])) / math.log(N / 32.0), 4)

    dbg_octaves = {}
    for n_bg in [n for n in (512, 1024, 2048, 4096) if n <= N]:
        a_bg = (ctypes.c_uint8 * (n_bg * n_bg)).from_buffer_copy(pre(n_bg))
        g = (ctypes.c_double * 12)()
        c16.LIB16.eval_geodesic_vol_tau_c5(n_bg, a_bg, g)
        dbg_octaves[str(n_bg)] = {"d_BG": round(float(g[2]), 4), "R2_BG": round(float(g[3]), 4)}
    nb = min(N, 4096)

    m9_ns = [n for n in ns if n >= (512 if N == 8192 else 1024)]
    m9 = {str(n): eval_both_m9(n, pre(n), seed + 5000 + 2000 * k) for k, n in enumerate(m9_ns)}
    m12 = {str(n): c16.eval_mirror12_ensemble(n, [pre(n)], seed + 9000 + n) for n in m9_ns}
    m16_oct = {str(n): c16.eval_mirror16_single(n, pre(n), n_probes=64, n_bases=32) for n in m9_ns}
    m17_oct = {str(n): c16.eval_mirror17_single(n, pre(n)) for n in m9_ns}
    m18_oct = {str(n): c16.eval_mirror18_single(n, pre(n), max_edges=(256 if n >= 4096 else 512)) for n in m9_ns}
    vcov_final = c16.vol_cov_link_ratio_c15(N, mat)

    ir_tail = c16.slice_mat(mat, N, N - 256, N)
    d_tail = c16.xray_c9(256, ir_tail, seed + 12000)["d_MM"]
    m10_t, p10t = c16.eval_mirror10_ensemble_c9(256, [ir_tail], seed + 13000)
    m11_t, p11t = c16.eval_mirror11_ensemble_c9(256, [ir_tail], seed + 15000)

    xmin = 1024 if N == 4096 else 2048
    max_d = 4 if N == 4096 else 6
    sub_r, ps = c16.eval_subdiamond_qft_c11(
        N, mat, seed + 17000, x_min=xmin, M_min=200, M_max=310, M_target=256, max_ov=0.25, max_diams=max_d,
    )
    if sub_r["n_subdiamonds"] == 0:
        sub_r, ps = c16.eval_subdiamond_qft_c11(
            N, mat, seed + 17500, x_min=max(32, xmin // 2), M_min=160, M_max=310, M_target=256, max_ov=0.35, max_diams=max_d,
        )

    m14 = c16.eval_mirror14_single(N, mat, eps_in=0.0, eps_floor=0.004, n_cuts=8 if N == 4096 else 6)
    m15 = c16.eval_mirror15_single(N, mat, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
    m16_final = m16_oct[str(N)]
    m17_final = m17_oct[str(N)]
    m18_final = m18_oct[str(N)]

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
        f"M17 lam2={m17_final['lam2_fiedler']:.4f} | M18 kLLY={m18_final['kappa_lly_mean']:+.4f} gap={m18_final['max_duality_gap']}",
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
    cfg = dict(c16.CFG_C16_VCSRG46)
    stop_n = N if stop_n_override is None else int(stop_n_override)
    assert 32 < stop_n <= N

    if is_uv:
        s32 = c16.draw_cov44_uv_seeds(1, seed_base=uv_sb)[0][0]
    else:
        import random
        s32 = c16.gen_mink(4, 32, random.Random(seed + 777))

    prev_k, ckpt_in = find_latest_ckpt(tag, stop_n)
    ckpt_out = ""
    if stop_n < N or tag in ("C16_VCSRG46_N4096_S978", "C16_UV_COV44_VCSRG46_N4096_U2"):
        ckpt_out = os.path.join(CKPTS, f"{tag}_{stop_n}.ckpt")

    print(f"=== [C-16D] {tag}: N={N}, stop_n={stop_n}, resume_from={prev_k} ({os.path.basename(ckpt_in) if ckpt_in else 'fresh'}) ===", flush=True)
    t0 = time.time()
    mat, tr, _, gt, dl, _ = c16.grow_c16_mat(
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


def merge_all():
    trajs = {}
    for tag in TRAJ_SPECS:
        p = os.path.join(PARTS, f"{tag}.json")
        assert os.path.isfile(p), f"Missing part {p}"
        trajs[tag] = json.load(open(p, "r", encoding="utf-8"))

    arm4d_4k = [trajs[k] for k in ("C16_VCSRG46_N4096_S978", "C16_VCSRG46_N4096_R1", "C16_VCSRG46_N4096_R2")]
    armuv_4k = [trajs[k] for k in ("C16_UV_COV44_VCSRG46_N4096_U1", "C16_UV_COV44_VCSRG46_N4096_U2", "C16_UV_COV44_VCSRG46_N4096_U3")]
    s978_8k = trajs["C16_VCSRG46_N8192_S978"]
    u2_8k   = trajs["C16_UV_COV44_VCSRG46_N8192_U2"]

    def block_stats(lst: list[dict], N_s: str) -> dict:
        return {
            "n_reps": len(lst),
            "G9_pass_count": sum(1 for r in lst if r["mirror9"][N_s]["c10_adaptive_eps"]["classification"]["gate9_pass"]),
            "G12_pass_count": sum(1 for r in lst if r["mirror12_m05"][N_s]["classification"]["gate12_pass"]),
            "G10_sub_pass_count": sum(1 for r in lst if r["interior_subdiamonds"]["G10_subdiam"]),
            "G11_sub_pass_count": sum(1 for r in lst if r["interior_subdiamonds"]["G11_subdiam"]),
            "d_MM_mean": round(sum(r["checkpoints"][N_s]["d_MM"] for r in lst) / len(lst), 4),
            "R_C10_mean": round(sum(r["mirror9"][N_s]["c10_adaptive_eps"]["adaptive_eps"]["mean_R_bulk"] for r in lst) / len(lst), 4),
            "kappa2_mean": round(sum(r["mirror12_m05"][N_s]["stats"]["kappa2"] for r in lst) / len(lst), 4),
            "lam_lf_end_mean": round(sum(r["lam_lf_end"] for r in lst) / len(lst), 4),
            "m18_kappa_lly_mean": round(sum(r["mirror18_ollivier_ricci"]["kappa_lly_mean"] for r in lst) / len(lst), 5),
        }

    all_t = list(trajs.values())
    summary = {
        "n_trajectories": len(all_t),
        "block_d1_4d_n4096": block_stats(arm4d_4k, "4096"),
        "block_d2_uv_n4096": block_stats(armuv_4k, "4096"),
        "s978_8k_G9": bool(s978_8k["mirror9"]["8192"]["c10_adaptive_eps"]["classification"]["gate9_pass"]),
        "s978_8k_G12": bool(s978_8k["mirror12_m05"]["8192"]["classification"]["gate12_pass"]),
        "s978_8k_G10_sub": bool(s978_8k["interior_subdiamonds"]["G10_subdiam"]),
        "s978_8k_G11_sub": bool(s978_8k["interior_subdiamonds"]["G11_subdiam"]),
        "u2_8k_G9": bool(u2_8k["mirror9"]["8192"]["c10_adaptive_eps"]["classification"]["gate9_pass"]),
        "u2_8k_G12": bool(u2_8k["mirror12_m05"]["8192"]["classification"]["gate12_pass"]),
        "u2_8k_G10_sub": bool(u2_8k["interior_subdiamonds"]["G10_subdiam"]),
        "u2_8k_G11_sub": bool(u2_8k["interior_subdiamonds"]["G11_subdiam"]),
        "global_max_sj4_purity": max(r["max_sj4_purity"] for r in all_t),
        "global_max_m18_duality_gap": max(r["mirror18_ollivier_ricci"]["max_duality_gap"] for r in all_t),
        "global_max_m17_triangles": max(r["mirror17_fiedler_forman"]["n_triangles"] for r in all_t),
    }

    payload = {
        "track": "C-16D",
        "title": "Matched-Seed Multi-Rep N=4096 (3x4D + 3xUV) & Dual N=8192 (256x) Self-Damped Equilibrium VCSRG46-FLR Audited Across All 18 Mirrors",
        "vcsrg46_params": dict(c16.VCSRG46_PARAMS),
        "trajectories": trajs,
        "summary": summary,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"\n[MERGED C-16D] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)
    print("SUMMARY:", json.dumps(summary, indent=2), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", choices=list(TRAJ_SPECS.keys()), default=None)
    ap.add_argument("--stop-n", type=int, default=None)
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.run:
        run_one(args.run, stop_n_override=args.stop_n)
    if args.merge:
        merge_all()


if __name__ == "__main__":
    main()
