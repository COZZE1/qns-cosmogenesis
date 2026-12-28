#!/usr/bin/env python3
"""Track C-15D (Cosmogenesis Paper 16 / Phase 15):
Matched-Seed Multi-Rep N=4096 (128x) & Dual N=8192 (256x) Simultaneous Obstruction #14 + #15
Cure via Signed Monotone VCSRG45-SGN + MSHYB_G35 (4D S978/R1/R2 & Cov(4,4) UV U1/U2/U3)
Audited Across ALL 17 Mirrors (Mirrors #1-#17, including Normalized Hasse-Link Laplacian
Fiedler Connectivity lambda_2, Exact 4-Cycle Augmented Forman-Ricci Curvature, and Heat-Kernel
von Neumann Spectral Entropy S_vN(t)).

Trajectories (exact matched seeds vs C-13D & C-14D; chunked bit-exact checkpoints; compressed mats in _c15_mats/):
  Block D1 (Matched-seed 4D N=4096):
    1) C15_VCSRG45_N4096_S978        : 4D seed, seed 978001  (saves 4096 ckpt -> N=8192!)
    2) C15_VCSRG45_N4096_R1          : 4D seed, seed 1043001
    3) C15_VCSRG45_N4096_R2          : 4D seed, seed 1044001
  Block D2 (Matched-seed N=4096 128x Cov(4,4) UV-to-IR Thaw — Obstruction #15 Cure!):
    4) C15_UV_COV44_VCSRG45_N4096_U1 : Cov(4,4) UV seed (1160555 / 1160001)
    5) C15_UV_COV44_VCSRG45_N4096_U2 : Cov(4,4) UV seed (1360555 / 1360001, saves 4096 ckpt -> N=8192!)
    6) C15_UV_COV44_VCSRG45_N4096_U3 : Cov(4,4) UV seed (1361555 / 1361001)
  Block D3 (Dual N=8192 256x — Simultaneous 4D S978 + Cov(4,4) UV U2 Dual-Obstruction Cure!):
    7) C15_VCSRG45_N8192_S978        : Bit-exact continuation of S978 4096 -> 8192
    8) C15_UV_COV44_VCSRG45_N8192_U2 : Bit-exact continuation of U2 4096 -> 8192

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

C15_DIR = os.path.dirname(os.path.abspath(__file__))
if C15_DIR not in sys.path:
    sys.path.insert(0, C15_DIR)

import c15_common_20261228 as c15  # noqa: E402

PARTS = os.path.join(C15_DIR, "_c15d_parts")
MATS = os.path.join(C15_DIR, "_c15_mats")
CKPTS = os.path.join(C15_DIR, "_c15d_ckpts")
OUT_JSON = os.path.join(C15_DIR, "c15d_n8192_dualcure_uv_thaw_20261228.json")

TRAJ_SPECS = {
    "C15_VCSRG45_N4096_S978":        (4096, 978001,  False, 0),
    "C15_VCSRG45_N4096_R1":          (4096, 1043001, False, 0),
    "C15_VCSRG45_N4096_R2":          (4096, 1044001, False, 0),
    "C15_UV_COV44_VCSRG45_N4096_U1": (4096, 1160001, True,  1160555),
    "C15_UV_COV44_VCSRG45_N4096_U2": (4096, 1360001, True,  1360555),
    "C15_UV_COV44_VCSRG45_N4096_U3": (4096, 1361001, True,  1361555),
    "C15_VCSRG45_N8192_S978":        (8192, 978001,  False, 0),
    "C15_UV_COV44_VCSRG45_N8192_U2": (8192, 1360001, True,  1360555),
}

CKPT_SOURCES = {
    "C15_VCSRG45_N8192_S978":        "C15_VCSRG45_N4096_S978_4096.ckpt",
    "C15_UV_COV44_VCSRG45_N8192_U2": "C15_UV_COV44_VCSRG45_N4096_U2_4096.ckpt",
}


def eval_both_m9(N: int, mat: bytes, seed: int) -> dict:
    m9_c9 = c15.eval_mirror9_ensemble_c9(N, [mat], seed)
    m9_c10 = c15.eval_mirror9_c10_ensemble(N, [mat], seed)
    return {"c9_fixed_floor": m9_c9, "c10_adaptive_eps": m9_c10}


def evaluate_large_mat(name: str, mat: bytes, N: int, seed: int, extra: dict) -> dict:
    t0 = time.time()
    pre = lambda n: mat if n == N else c15.prefix_mat(mat, N, n)  # noqa: E731
    ns = [n for n in (32, 64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    xr = {}
    for i, n in enumerate(ns):
        x = c15.xray_c9(n, pre(n), seed + 1 + i)
        xr[str(n)] = {k: round(x[k], 4) for k in ("d_MM", "h", "k_in", "min_frac", "rho")}
    alpha = round(math.log(max(1.0, xr[str(N)]["h"]) / max(1.0, xr["32"]["h"])) / math.log(N / 32.0), 4)

    dbg_octaves = {}
    for n_bg in [n for n in (512, 1024, 2048, 4096) if n <= N]:
        a_bg = (ctypes.c_uint8 * (n_bg * n_bg)).from_buffer_copy(pre(n_bg))
        g = (ctypes.c_double * 12)()
        c15.LIB15.eval_geodesic_vol_tau_c5(n_bg, a_bg, g)
        dbg_octaves[str(n_bg)] = {"d_BG": round(float(g[2]), 4), "R2_BG": round(float(g[3]), 4)}
    nb = min(N, 4096)

    m9_ns = [n for n in ns if n >= (512 if N == 8192 else 1024)]
    m9 = {str(n): eval_both_m9(n, pre(n), seed + 5000 + 2000 * k) for k, n in enumerate(m9_ns)}
    m12 = {str(n): c15.eval_mirror12_ensemble(n, [pre(n)], seed + 9000 + n) for n in m9_ns}
    m16_oct = {str(n): c15.eval_mirror16_single(n, pre(n), n_probes=64, n_bases=32) for n in m9_ns}
    m17_oct = {str(n): c15.eval_mirror17_single(n, pre(n)) for n in m9_ns}
    vcov_final = c15.vol_cov_link_ratio_c15(N, mat)

    ir_tail = c15.slice_mat(mat, N, N - 256, N)
    d_tail = c15.xray_c9(256, ir_tail, seed + 12000)["d_MM"]
    m10_t, p10t = c15.eval_mirror10_ensemble_c9(256, [ir_tail], seed + 13000)
    m11_t, p11t = c15.eval_mirror11_ensemble_c9(256, [ir_tail], seed + 15000)

    xmin = 1024 if N == 4096 else 2048
    max_d = 4 if N == 4096 else 6
    sub_r, ps = c15.eval_subdiamond_qft_c11(
        N, mat, seed + 17000, x_min=xmin, M_min=200, M_max=310, M_target=256, max_ov=0.25, max_diams=max_d,
    )
    if sub_r["n_subdiamonds"] == 0:
        sub_r, ps = c15.eval_subdiamond_qft_c11(
            N, mat, seed + 17500, x_min=max(32, xmin // 2), M_min=160, M_max=310, M_target=256, max_ov=0.35, max_diams=max_d,
        )

    m14 = c15.eval_mirror14_single(N, mat, eps_in=0.0, eps_floor=0.004, n_cuts=8 if N == 4096 else 6)
    m15 = c15.eval_mirror15_single(N, mat, m1=0.5, m2=1.5, eps_in=0.0, eps_floor=0.004)
    m16_final = m16_oct[str(N)]
    m17_final = m17_oct[str(N)]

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
        f"M17 lam2={m17_final['lam2_fiedler']:.4f} phiD={m17_final['phi_diam']:.3f} Faug={m17_final['Faug_mean']:+.1f}",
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
    target_n = N if stop_n_override is None else int(stop_n_override)
    assert 32 < target_n <= N, f"Invalid stop_n {target_n} for N={N}"

    cfg = dict(c15.CFG_C15_VCSRG45)

    s32 = None
    uv_meta = None
    if is_uv:
        uvs, uv_meta = c15.draw_cov44_uv_seeds(1, 32, uv_sb)
        s32 = uvs[0]

    prev_k, ck_in = find_latest_ckpt(tag, target_n)
    t0 = time.time()
    print(f"=== Growing {tag} (N={N}, resume={prev_k} -> {target_n}, seed={seed}, is_uv={is_uv}) ===", flush=True)

    if target_n < N:
        ck_out = os.path.join(CKPTS, f"{tag}_{target_n}.ckpt")
        c15.grow_c15_mat(N, cfg, seed, s32, stop_n=target_n, ckpt_in=ck_in, ckpt_out=ck_out)
        print(f"  [SAVED CKPT] {ck_out} ({os.path.getsize(ck_out):,} B) in {time.time()-t0:.1f}s", flush=True)
        return

    keep_4k = (N == 4096) and (tag in ("C15_VCSRG45_N4096_S978", "C15_UV_COV44_VCSRG45_N4096_U2"))
    ck_keep = os.path.join(CKPTS, f"{tag}_4096.ckpt") if keep_4k else ""
    mat, tr, _, gt, dl, _ = c15.grow_c15_mat(N, cfg, seed, s32, stop_n=N, ckpt_in=ck_in, ckpt_out=ck_keep)

    grow_s = round(time.time() - t0, 1)
    zpath = os.path.join(MATS, f"{tag}.zlib")
    with open(zpath, "wb") as f:
        f.write(zlib.compress(mat, level=6))

    ns_all = [n for n in (64, 128, 256, 512, 1024, 2048, 4096, 8192) if n <= N]
    trace_milestones = {
        str(n): {
            "d_loc": round(dl[n - 1], 4),
            "gate": round(gt[n - 1], 4),
            "lam_lf": round(tr[n - 1], 4),
        }
        for n in ns_all
    }
    extra = {
        "grow_s": grow_s,
        "resumed_from_n": prev_k,
        "is_uv": is_uv,
        "uv_seed_meta": uv_meta,
        "gate_mean_32_N": round(sum(gt[32:]) / (N - 32), 4),
        "gate_end": round(gt[-1], 4),
        "dloc_end": round(dl[-1], 4),
        "lam_lf_end": round(tr[-1], 4),
        "trace_milestones": trace_milestones,
        "zlib_path": zpath,
    }
    res = evaluate_large_mat(tag, mat, N, seed, extra)
    part_path = os.path.join(PARTS, f"{tag}.json")
    with open(part_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"  [SAVED PART] {part_path} ({os.path.getsize(part_path):,} B, grow_last={grow_s}s)", flush=True)


def summarize_block(entries: dict, N: int) -> dict:
    vals = list(entries.values())
    nr = len(vals)
    return {
        "n_reps": nr,
        "mean_d_N": round(sum(v["checkpoints"][str(N)]["d_MM"] for v in vals) / nr, 4),
        "mean_d_BG": round(sum(v[f"d_BG_{min(N, 4096)}"] for v in vals) / nr, 4),
        "mean_gate_32_N": round(sum(v["gate_mean_32_N"] for v in vals) / nr, 4),
        "mean_gate_end": round(sum(v["gate_end"] for v in vals) / nr, 4),
        "mean_dloc_end": round(sum(v["dloc_end"] for v in vals) / nr, 4),
        "mean_lam_end": round(sum(v["lam_lf_end"] for v in vals) / nr, 4),
        "mean_f0_over_f0pred": round(sum(v["vcov_link_scaling"]["f0_over_f0pred_med"] for v in vals) / nr, 4),
        "mean_R_bulk_adaptive": round(sum(v["mirror9"][str(N)]["c10_adaptive_eps"]["adaptive_eps"]["mean_R_bulk"] for v in vals) / nr, 4),
        "mean_H_LC_adaptive": round(sum(v["mirror9"][str(N)]["c10_adaptive_eps"]["adaptive_eps"]["huygens_ratio"] for v in vals) / nr, 4),
        "mean_kappa2": round(sum(v["mirror12_m05"][str(N)]["stats"]["kappa2"] for v in vals) / nr, 4),
        "G9_adaptive_pass": sum(int(v["mirror9"][str(N)]["c10_adaptive_eps"]["classification"]["gate9_pass"]) for v in vals),
        "G12_pass": sum(int(v["mirror12_m05"][str(N)]["classification"]["gate12_pass"]) for v in vals),
        "G10_subdiam_pass": sum(int(v["interior_subdiamonds"]["G10_subdiam"]) for v in vals),
        "G11_subdiam_pass": sum(int(v["interior_subdiamonds"]["G11_subdiam"]) for v in vals),
        "max_m14_green_stokes_err": max(v["mirror14_conservation"]["max_green_stokes_err"] for v in vals),
        "max_m15_bd_peierls_err": max(v["mirror15_peierls_sky"]["bd_peierls_err"] for v in vals),
        "max_m15_j_peierls_err": max(v["mirror15_peierls_sky"]["j_peierls_err_max"] for v in vals),
        "mean_sky_S3": round(sum(v["mirror15_peierls_sky"]["sky_S3"] for v in vals) / nr, 4),
        "max_m16_dirichlet_err": max(v["mirror16_spectral_raych"]["lap_dirichlet_err"] for v in vals),
        "max_m16_heat_mono_viol": max(v["mirror16_spectral_raych"]["heat_mono_viol"] for v in vals),
        "max_m16_heat_conv_viol": max(v["mirror16_spectral_raych"]["heat_conv_viol"] for v in vals),
        "max_m16_chain_link_err": max(v["mirror16_spectral_raych"]["chain_link_exact_err"] for v in vals),
        "mean_m16_dS_ir": round(sum(v["mirror16_spectral_raych"]["dS_ir"] for v in vals) / nr, 4),
        "mean_m16_Theta23": round(sum(v["mirror16_spectral_raych"]["Theta_23"] for v in vals) / nr, 4),
        "max_m17_triangles": max(v["mirror17_fiedler_forman"]["n_triangles"] for v in vals),
        "max_m17_handshaking_err": max(
            max(v["mirror17_fiedler_forman"]["handshaking_diam_err"],
                v["mirror17_fiedler_forman"]["handshaking_W_err"],
                v["mirror17_fiedler_forman"]["forman_sum_err"])
            for v in vals
        ),
        "max_m17_null_err": max(v["mirror17_fiedler_forman"]["null_vec_err"] for v in vals),
        "mean_m17_lam2": round(sum(v["mirror17_fiedler_forman"]["lam2_fiedler"] for v in vals) / nr, 5),
        "mean_m17_phi_diam": round(sum(v["mirror17_fiedler_forman"]["phi_diam"] for v in vals) / nr, 4),
        "mean_m17_Faug": round(sum(v["mirror17_fiedler_forman"]["Faug_mean"] for v in vals) / nr, 2),
        "mean_m17_Sn8": round(sum(v["mirror17_fiedler_forman"]["S_vn_norm_t8"] for v in vals) / nr, 4),
    }


def merge_all():
    loaded = {}
    for tag in TRAJ_SPECS:
        p = os.path.join(PARTS, f"{tag}.json")
        assert os.path.isfile(p), f"Missing part file: {p}"
        loaded[tag] = json.load(open(p, encoding="utf-8"))

    b1 = {k: loaded[k] for k in ("C15_VCSRG45_N4096_S978", "C15_VCSRG45_N4096_R1", "C15_VCSRG45_N4096_R2")}
    b2 = {k: loaded[k] for k in ("C15_UV_COV44_VCSRG45_N4096_U1", "C15_UV_COV44_VCSRG45_N4096_U2", "C15_UV_COV44_VCSRG45_N4096_U3")}
    b3 = {k: loaded[k] for k in ("C15_VCSRG45_N8192_S978", "C15_UV_COV44_VCSRG45_N8192_U2")}

    payload = {
        "track": "C-15D",
        "title": "Matched-Seed N=4096 (128x) & Dual N=8192 (256x) Simultaneous Obstruction #14 & #15 Cure via Signed Monotone VCSRG45-SGN + MSHYB_G35 (All 17 Mirrors)",
        "vcsrg45_params": c15.VCSRG45_PARAMS,
        "block_d1_4d_n4096": b1,
        "block_d2_uv_cov44_n4096": b2,
        "block_d3_dual_n8192": b3,
        "summary_d1_4d_3rep_n4096": summarize_block(b1, 4096),
        "summary_d2_uv_3rep_n4096": summarize_block(b2, 4096),
        "summary_d3_n8192": summarize_block(b3, 8192),
        "global_max_sj4_purity": max(v["max_sj4_purity"] for v in loaded.values()),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
        f.write("\n")
    print(f"[MERGED] {OUT_JSON} ({os.path.getsize(OUT_JSON):,} B)", flush=True)
    print("D1 (4D 4k):", json.dumps(payload["summary_d1_4d_3rep_n4096"], indent=2))
    print("D2 (UV 4k):", json.dumps(payload["summary_d2_uv_3rep_n4096"], indent=2))
    print("D3 (Dual 8k):", json.dumps(payload["summary_d3_n8192"], indent=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", choices=list(TRAJ_SPECS.keys()))
    ap.add_argument("--stop-n", type=int, default=None)
    ap.add_argument("--merge", action="store_true")
    args = ap.parse_args()
    if args.run:
        run_one(args.run, args.stop_n)
    elif args.merge:
        merge_all()
    else:
        ap.error("Specify --run TAG or --merge")


if __name__ == "__main__":
    main()
