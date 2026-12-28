#!/usr/bin/env python3
"""C-10 screen: Mirror #9 fixed-floor (C-9) vs adaptive eps on flat 4D sprinklings, N = 512..4096."""
from __future__ import annotations

import ctypes
import random
import sys
import os
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c10_common_20261227 import LIB10, gen_mink, eval_mirror9_c10_single, classify_mirror9  # noqa: E402

KEYS = ("mean_R_bulk", "huygens_ratio", "wf_decay_exp", "acausal_leakage", "kbar_links")


def m9_c7(N, mat, seed):
    arr = (ctypes.c_uint8 * (N * N)).from_buffer_copy(mat)
    o = (ctypes.c_double * 16)(); LIB10.eval_mirror9_c7(N, arr, 0.0, seed, o)
    return {"mean_R_bulk": o[0], "huygens_ratio": o[7], "wf_decay_exp": o[9], "acausal_leakage": o[6], "kbar_links": o[15],
            "huygens_shell_ratio": o[8], "quad_cancel_ratio": o[10], "Q2_matched": o[12], "Q3_matched": o[13], "cv_vol_tau4": o[14]}


def main():
    Ns = [int(x) for x in sys.argv[1:]] or [512, 1024, 2048]
    for N in Ns:
        t0 = time.time()
        mat = gen_mink(4, N, random.Random(4242 + N))
        tg = time.time() - t0
        a = m9_c7(N, mat, 11)
        b = eval_mirror9_c10_single(N, mat, 0.0, 11)
        ca = classify_mirror9({k: float(v) for k, v in a.items()})
        cb = classify_mirror9(b)
        print(f"N={N} (gen {tg:.0f}s, tot {time.time()-t0:.0f}s) kbar={b['kbar_links']:.2f} eps_c9={max(0.04, 0.55/b['kbar_links']):.4f} eps_c10={b['eps_used']:.4f}\n"
              f"   C9 : R={a['mean_R_bulk']:+.3f} huy={a['huygens_ratio']:.3f} wf={a['wf_decay_exp']:.3f} near={ca['nearest_manifold']} G9={ca['gate9_pass']}\n"
              f"   C10: R={b['mean_R_bulk']:+.3f} huy={b['huygens_ratio']:.3f} wf={b['wf_decay_exp']:.3f} near={cb['nearest_manifold']} G9={cb['gate9_pass']} leak={b['acausal_leakage']}",
              flush=True)


if __name__ == "__main__":
    main()
