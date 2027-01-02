#!/usr/bin/env python3
"""
4-Part Forensic Self-Test for P33 Model Class II Decoupled Pure-Order Core (c33):
  1. 0-bit backward compatibility of gm=50 vs frozen c30_p30_purecover_pd_16k_core.so
  2. Triple-poison inv_mm === 0 audit for gm=70, 71, 72
  3. gate_d0 = -999.0 vs +999.0 0-bit invariance for gm=70, 71, 72
  4. Checkpoint split exactness (N=512 continuous vs split at 384) for gm=70, 71, 72
"""
from __future__ import annotations
import os, sys, hashlib, tempfile, subprocess

FROZ = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/qns_v2_1_frozen_gm50_20270101"
OUTD = "/home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/qns_p33_decoupled_action_dev_20270102"
C_30 = os.path.join(FROZ, "c30_p30_purecover_pd_16k_core.c")
SO_30 = "/tmp/libc30_ref_p33.so"
SO_33 = os.path.join(OUTD, "libc33_p33_decoupled_core.so")

os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, FROZ)
import c21_desktop_lib as dlib
import desktop_p30_pd_gm50 as p30


def run_once(lib, N, gm, seed, s32, gate_d0=-999.0, stop_n=None, ckpt_in="", ckpt_out=""):
    cfg = dict(dlib.CFG_PHASE21_BASE, gate_mode=gm, gate_d0=gate_d0)
    lib.c18_reset_inv_mm_audit(1)
    mat, tr, gt, dl = dlib.grow_mat(lib, N, cfg, seed, s32, stop_n=stop_n, ckpt_in=ckpt_in, ckpt_out=ckpt_out)
    inv_c = int(lib.c18_get_inv_mm_calls())
    lib.c18_reset_inv_mm_audit(0)
    return mat, tr, gt, dl, inv_c


def main():
    if not os.path.exists(SO_30):
        subprocess.run(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", C_30, "-o", SO_30, "-lm"], check=True)
    lib30 = dlib.load_lib(SO_30)
    p30.bind_extra_p30(lib30)
    lib33 = dlib.load_lib(SO_33)
    p30.bind_extra_p30(lib33)

    s32_4d = dlib.gen_mink4_seed(32, 2026401 + 777)
    N = 512

    # 1. gm=50 0-bit identity against frozen c30
    m30, _, gt30, dl30, inv30 = run_once(lib30, N, 50, 2026401, s32_4d)
    m33, _, gt33, dl33, inv33 = run_once(lib33, N, 50, 2026401, s32_4d)
    assert inv30 == 0 and inv33 == 0, f"gm=50 inv_mm mismatch: {inv30}, {inv33}"
    assert m30 == m33, "FATAL: c33 gm=50 mat differs from frozen c30!"
    assert list(gt30) == list(gt33) and list(dl30) == list(dl33), "FATAL: c33 gm=50 traces differ from c30!"
    print(f"[PASS 1/4] gm=50 0-bit identical to frozen c30 (sha256={hashlib.sha256(m33).hexdigest()[:16]}, inv_mm=0)", flush=True)

    # 2, 3, 4: inv_mm===0, gate_d0 invariance, ckpt-split-384 0-bit exactness for gm=70, 71, 72
    with tempfile.TemporaryDirectory() as td:
        for gm in (70, 71, 72, 73, 74, 75):
            m_neg, tr_neg, gt_neg, dl_neg, inv_neg = run_once(lib33, N, gm, 2026401, s32_4d, gate_d0=-999.0)
            m_pos, tr_pos, gt_pos, dl_pos, inv_pos = run_once(lib33, N, gm, 2026401, s32_4d, gate_d0=+999.0)
            assert inv_neg == 0 and inv_pos == 0, f"FATAL gm={gm} inv_mm={inv_neg}/{inv_pos}"
            assert m_neg == m_pos, f"FATAL gm={gm} gate_d0 sensitivity!"
            assert list(gt_neg) == list(gt_pos) and list(dl_neg) == list(dl_pos), f"FATAL gm={gm} trace gate_d0 sensitivity!"

            ckp = os.path.join(td, f"gm{gm}_384.ckpt")
            _, _, _, _, inv_a = run_once(lib33, N, gm, 2026401, s32_4d, gate_d0=-999.0, stop_n=384, ckpt_out=ckp)
            m_sp, tr_sp, gt_sp, dl_sp, inv_b = run_once(lib33, N, gm, 2026401, s32_4d, gate_d0=-999.0, stop_n=N, ckpt_in=ckp)
            assert inv_a == 0 and inv_b == 0, f"FATAL gm={gm} split inv_mm={inv_a}/{inv_b}"
            assert m_sp == m_neg, f"FATAL gm={gm} ckpt-split-384 mat mismatch!"
            assert list(gt_sp) == list(gt_neg) and list(dl_sp) == list(dl_neg), f"FATAL gm={gm} ckpt-split-384 trace mismatch!"
            assert list(tr_sp) == list(tr_neg), f"FATAL gm={gm} ckpt-split-384 lam mismatch!"
            print(
                f"[PASS gm={gm}] inv_mm=0, gate_d0(±999) 0-bit exact, ckpt-split-384 0-bit exact "
                f"(sha256={hashlib.sha256(m_neg).hexdigest()[:16]}, gtE={gt_neg[N-1]:.4f}, lamE={tr_neg[N-1]:.4f})",
                flush=True,
            )

    print("ALL 4 FORENSIC SELF-TESTS PASSED (100% CLEAN)!", flush=True)


if __name__ == "__main__":
    main()
