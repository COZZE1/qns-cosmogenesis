#!/usr/bin/env python3
"""Zero-Dependency Zero-Trust Verifier & SSOT Builder for Cosmogenesis Paper 12 (C-11 V1: Phase 11).

Runs cleanly under `python3 -I -W error`.
Audits all 4 sealed tracks (C-11A, C-11B, C-11C, C-11D) with:
  * 7/7 0-Diff integrity, physics, purity, acausal, algebraic-identity & Standard-B checks
  * 8/8 negative mutation killgates (each mutating an in-memory copy and verifying active rejection)
  * Sealed SSOT output: C11_Phase11_V1_SSOT_20261227.json
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import os
import sys

C11_DIR = os.path.dirname(os.path.abspath(__file__))

TRACK_FILES = {
    "c11a": "c11a_locgate_study_20261227.json",
    "c11b": "c11b_subdiamond_and_gr1024_20261227.json",
    "c11c": "c11c_matter_backreaction_20261227.json",
    "c11d": "c11d_n4096_locgate_uv_and_n8192_ir_20261227.json",
}

EXPECTED_SHA256 = {
    "c11a": "5b68b072365b2411aafa42eb955e2c426f0381b3bce087c626d521a4d98d3224",
    "c11b": "58b5ab843d691cf9717da7b432aa0e3fbb121b5cdf371fac3b46f4283d571046",
    "c11c": "65192c6c055e5c31f14094da9752f60892a8b48fce98c1616c7f826c4463368f",
    "c11d": "7969695be75b4d1258a70320f8dd1ad04f52fb09e0e2f58c9a0b230ada89bc20",
}

STANDARD_B_FLAGS = {
    "three_plus_one_derived": False,
    "einstein_equations_derived": False,
    "nonlinear_spin2_graviton_derived": False,
    "continuum_4d_qft_derived": False,
    "hawking_unruh_derived": False,
}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def walk_bounds(obj, stats: dict) -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                if k in ("sj4_purity_err", "max_sj4_purity", "max_sj_purity"):
                    stats["max_purity"] = max(stats["max_purity"], float(v))
                elif k == "kg_residual":
                    stats["max_kg_res"] = max(stats["max_kg_res"], float(v))
                elif k in ("acausal_leakage", "acausal_E_leakage", "acausal_phi_leakage",
                           "max_acausal_leakage", "max_acausal_phi_leakage", "johnston_acausal_leakage",
                           "max_comm_cross"):
                    stats["max_acausal"] = max(stats["max_acausal"], float(v))
                elif k in ("max_id_err", "max_algebraic_identity_err"):
                    stats["max_id_err"] = max(stats["max_id_err"], float(v))
                elif k == "max_const_gamma_err":
                    stats["max_const_err"] = max(stats["max_const_err"], float(v))
            else:
                walk_bounds(v, stats)
    elif isinstance(obj, list):
        for item in obj:
            walk_bounds(item, stats)


def audit_bundle(data: dict, std_b: dict, check_hashes: bool = True) -> dict:
    # Check 1: Track files & SHA-256 integrity + recursive physical invariants
    hashes = {}
    if check_hashes:
        for tag, fn in TRACK_FILES.items():
            fp = os.path.join(C11_DIR, fn)
            if not os.path.exists(fp):
                raise AssertionError(f"Missing track file: {fn}")
            got = sha256_file(fp)
            if got != EXPECTED_SHA256[tag]:
                raise AssertionError(f"SHA256 mismatch on {fn}: {got} != {EXPECTED_SHA256[tag]}")
            hashes[tag] = got
    bounds = {"max_purity": 0.0, "max_kg_res": 0.0, "max_acausal": 0.0, "max_id_err": 0.0, "max_const_err": 0.0}
    walk_bounds(data, bounds)
    if bounds["max_purity"] >= 1e-4:
        raise AssertionError(f"SJ purity bound exceeded: {bounds['max_purity']}")
    if bounds["max_kg_res"] >= 1e-10:
        raise AssertionError(f"KG residual bound exceeded: {bounds['max_kg_res']}")
    if bounds["max_acausal"] != 0.0:
        raise AssertionError(f"Acausal leakage non-zero: {bounds['max_acausal']}")
    if bounds["max_id_err"] >= 1e-11:
        raise AssertionError(f"Carre du Champ algebraic identity error too large: {bounds['max_id_err']}")
    if bounds["max_const_err"] != 0.0:
        raise AssertionError(f"Constant-field Carre du Champ non-zero: {bounds['max_const_err']}")

    # Check 2: Track C-11A (0-bit compat, checkpoint exactness, LOC_G35 inertness & UV rescue)
    a = data["c11a"]
    a1 = a["block_a1_bit_compat"]
    for nm in ("CSRG41", "DYAD42", "LF37"):
        if not a1["c10_zero_bit_compat"][nm]["zero_bit_diff_vs_c10"]:
            raise AssertionError(f"C-10 0-bit compat failed for {nm}")
    if not a1["ckpt_split_140_256_zero_bit_exact"]:
        raise AssertionError("Checkpoint split not 0-bit exact")
    if a1["online_vs_offline_phi_max_diff"] >= 1e-13:
        raise AssertionError("Online vs offline Johnston phi mismatch")

    arm4d = a["block_a2_n1024_head_to_head"]["arm_4D"]
    armuv = a["block_a2_n1024_head_to_head"]["arm_UV"]
    # LOC_G35 strictly improves 4D gate inertness over GLOB_G35 on all 3 models
    for nm in ("CSRG41", "DYAD42", "LF37"):
        if arm4d[nm]["LOC_G35"]["gate_traj_mean"] <= arm4d[nm]["GLOB_G35"]["gate_traj_mean"]:
            raise AssertionError(f"Arm 4D LOC_G35 did not improve inertness over GLOB_G35 for {nm}")
    if arm4d["DYAD42"]["LOC_G35"]["gate_end_mean"] < 0.99:
        raise AssertionError("DYAD42 LOC_G35 not locked at 1.0 on Arm 4D")
    # Arm UV: 0/3 ungated pass G9, 3/3 LOC_G35 pass G9 (c9 & c10), CSRG41 LOC_G35 passes sub10/11
    for nm in ("CSRG41", "DYAD42", "LF37"):
        if armuv[nm]["UNGATED"]["G9_c10"]:
            raise AssertionError(f"Unexpected ungated UV G9 pass on {nm}")
        if not (armuv[nm]["LOC_G35"]["G9_c9"] and armuv[nm]["LOC_G35"]["G9_c10"]):
            raise AssertionError(f"LOC_G35 failed UV G9 rescue on {nm}")
    if not (armuv["CSRG41"]["LOC_G35"]["interior_subdiamond"]["G10_subdiam"]
            and armuv["CSRG41"]["LOC_G35"]["interior_subdiamond"]["G11_subdiam"]):
        raise AssertionError("CSRG41 LOC_G35 UV failed interior sub-diamond G10/G11")

    a3 = a["block_a3_n512_dodeca"]["models"]
    if a3["REF_MINK4D"]["gates_passed_12"] != 12:
        raise AssertionError("REF_MINK4D failed 12/12 Dodeca sanity check")
    if a3["C11_LOC_G35_DYAD42"]["gates_passed_11"] != 11:
        raise AssertionError("C11_LOC_G35_DYAD42 failed 11/11 Paper-10 gates")
    uv_a3 = a3["C11_LOC_G35_CSRG41_UV"]
    if not (uv_a3["gates"]["G9_Mirror9"]
            and uv_a3["ir_late_epoch_256_512"]["mirror10_ir256_512"]["classification"]["gate10_pass"]
            and uv_a3["ir_late_epoch_256_512"]["mirror11_ir256_512"]["classification"]["gate11_pass"]
            and uv_a3["ir_subdiamond_512"]["mirror10_subdiam"]["classification"]["gate10_pass"]
            and uv_a3["ir_subdiamond_512"]["mirror11_subdiam"]["classification"]["gate11_pass"]):
        raise AssertionError("C11_LOC_G35_CSRG41_UV failed N=512 G9 + IR G10/G11 recovery")

    # Check 3: Track C-11B Block B1 & B2 (Flat M^4 4/4 T/T interior sub-diamonds + saved sets)
    b = data["c11b"]
    b1 = b["block_b1_flat_scale_sweep"]
    for n_str in ("1024", "2048", "4096", "8192"):
        row = b1[n_str]
        if row["tail_slab"]["G10_tail"] or row["tail_slab"]["G11_tail"]:
            raise AssertionError(f"Expected tail-slab F/F at M^4 N={n_str}")
        sub = row["interior_subdiamond"]
        if not (sub["G10_subdiam"] and sub["G11_subdiam"] and sub["disjoint_from_uv32"]):
            raise AssertionError(f"Flat M^4 interior sub-diamond failed T/T at N={n_str}")
    b2 = b["block_b2_saved_c10_mats"]
    if not (b2["REF_MINK4D_N8192"]["interior_subdiamond"]["G10_subdiam"]
            and b2["REF_MINK4D_N8192"]["interior_subdiamond"]["G11_subdiam"]):
        raise AssertionError("Saved REF_MINK4D_N8192 failed sub-diamond T/T")
    if not (b2["C8_DU_LFRAC_M24_N4096"]["interior_subdiamond"]["G10_subdiam"]
            and b2["C8_DU_LFRAC_M24_N4096"]["interior_subdiamond"]["G11_subdiam"]):
        raise AssertionError("Saved C8_DU_LFRAC_M24_N4096 failed sub-diamond T/T")
    if not b2["C9_DU_RELLF_CSRG_N8192"]["interior_subdiamond"]["G10_subdiam"]:
        raise AssertionError("Saved C9_DU_RELLF_CSRG_N8192 failed sub-diamond G10 recovery")

    # Check 4: Track C-11B Block B3 (All 15 GR spacetimes under Mirror #12 at N=1024)
    b3s = b["block_b3_gr1024_mirror12"]["summary"]
    if b3s["flat_self_match"] != "4/4":
        raise AssertionError(f"GR1024 flat self-match != 4/4: {b3s['flat_self_match']}")
    if not b3s["kr3_rejected"]:
        raise AssertionError("KR_3 not rejected by Mirror #12 at N=1024")
    if b3s["curved_nb_ge_100"] != 10 or b3s["curved_gate12_pass"] != 10:
        raise AssertionError(f"Curved GR1024 Mirror #12 not 10/10: {b3s}")
    if not b3s["ds_mink_ads_kappa2_ladder"]:
        raise AssertionError("dS < M^4 < AdS kappa2 ladder violated at N=1024")

    # Check 5: Track C-11C Block C1 (Mirror #13 Carre du Champ mostly-plus signature & GR T_hat)
    c = data["c11c"]
    g2048 = c["block_c1a_flat_signature"]["grid"]["2048"]["eps_0.12"]
    if not (g2048["gamma_timelike_mean"] < -0.5 and g2048["gamma_spacelike_mean"] > 0.3
            and abs(g2048["gamma_null_mean"]) < 0.25 and g2048["B_t2_mean"] < -1.5):
        raise AssertionError(f"Mirror #13 flat signature check failed at N=2048 eps=0.12: {g2048}")
    if len(c["block_c1b_gr_and_emergent_T"]) != 6:
        raise AssertionError("Expected 6 geometries in Block C1b")

    # Check 6: Track C-11C Block C2 (Dynamical matter backreaction: J=0 bit-exact + monotonic cone lensing)
    c2 = c["block_c2_dynamical_backreaction"]
    for k_sw, sw in c2.items():
        if not sw["null_source_J0_zero_bit_exact"]:
            raise AssertionError(f"J=0 null-source bit-identity failed in {k_sw}")
    strong_sw = c2["C2b_mode1_strong_N512"]["sweep"]
    k_ord = ["k_-2.0", "k_-1.0", "k_-0.5", "k_+0.0", "k_+0.5", "k_+1.0", "k_+2.0"]
    ratios = [strong_sw[k]["cone_vol_ratio_vs_vac_mean"] for k in k_ord]
    for i in range(len(ratios) - 1):
        if not (ratios[i] > ratios[i + 1]):
            raise AssertionError(f"Strong matter cone lensing not strictly monotonic: {ratios}")
    if strong_sw["k_-2.0"]["paired_dR_in_mean"] <= 0.3 or strong_sw["k_+0.5"]["paired_dR_in_mean"] >= -0.2:
        raise AssertionError("Strong matter paired dR_in focusing/defocusing sign violated")
    pert1024 = c2["C2a_mode1_pert_N1024"]["sweep"]
    for k in ("k_-2.0", "k_-1.0", "k_+0.0", "k_+1.0", "k_+2.0"):
        if pert1024[k]["n_reps_cone_pinched"] != 0:
            raise AssertionError(f"Unexpected cone pinch in perturbative N=1024 sweep at {k}")
        if not (3.5 <= pert1024[k]["d_MM_mean"] <= 4.2):
            raise AssertionError(f"4D stability lost in perturbative N=1024 sweep at {k}")

    # Check 7: Track C-11D (3-rep 4D N=4096 + first-ever N=4096 Cov(4,4) UV thaw + N=8192 audit) + Standard-B
    d = data["c11d"]
    s4 = d["summary_4d_3rep_n4096"]
    if s4["n_reps"] != 3 or s4["G12_pass"] != 3 or s4["G9_adaptive_pass"] < 2:
        raise AssertionError(f"4D 3-rep N=4096 summary failed: {s4}")
    if not (d["trajectories_n4096"]["C11_LOC_G35_CSRG_N4096_R1"]["interior_subdiamond"]["G10_subdiam"]
            and d["trajectories_n4096"]["C11_LOC_G35_CSRG_N4096_R1"]["interior_subdiamond"]["G11_subdiam"]):
        raise AssertionError("C11_LOC_G35_CSRG_N4096_R1 failed sub-diamond T/T")
    uv4k = d["trajectories_n4096"]["C11_UV_COV44_LOC_G35_N4096"]
    dloc_seq = [uv4k["dloc_profile"][k] for k in ("64", "128", "256", "512", "1024", "2048", "4096")]
    for i in range(len(dloc_seq) - 1):
        if not (dloc_seq[i] < dloc_seq[i + 1]):
            raise AssertionError(f"N=4096 UV thaw d_loc not strictly monotonic: {dloc_seq}")
    if not (uv4k["gate_profile"]["64"] == 0.0 and uv4k["gate_profile"]["4096"] > 0.80):
        raise AssertionError("N=4096 UV thaw gate did not transition 0.0 -> >0.80")
    if not (uv4k["mirror12_m05"]["4096"]["classification"]["gate12_pass"]
            and uv4k["interior_subdiamond"]["G11_subdiam"]
            and uv4k["interior_subdiamond"]["disjoint_from_uv32"]):
        raise AssertionError("N=4096 UV thaw failed G12 or sub-diamond G11")
    n8_ref = d["saved_n8192_subdiamond_audit"]["REF_MINK4D_N8192"]
    if not (n8_ref["interior_subdiamond"]["G10_subdiam"] and n8_ref["interior_subdiamond"]["G11_subdiam"]):
        raise AssertionError("N=8192 REF_MINK4D failed sub-diamond T/T")

    for k, v in STANDARD_B_FLAGS.items():
        if std_b.get(k) is not False:
            raise AssertionError(f"Standard-B violation: {k} = {std_b.get(k)}")

    return {"hashes": hashes, "bounds": bounds, "checks_passed": 7}


def run_killgates(data: dict) -> list[dict]:
    mutations = [
        ("K1_c10_bit_compat_breach",
         lambda d, s: d["c11a"]["block_a1_bit_compat"]["c10_zero_bit_compat"]["CSRG41"].__setitem__("zero_bit_diff_vs_c10", False)),
        ("K2_arm4d_locgate_inertness_breach",
         lambda d, s: d["c11a"]["block_a2_n1024_head_to_head"]["arm_4D"]["CSRG41"]["LOC_G35"].__setitem__("gate_traj_mean", 0.50)),
        ("K3_flat_subdiamond_fail",
         lambda d, s: d["c11b"]["block_b1_flat_scale_sweep"]["8192"]["interior_subdiamond"].__setitem__("G10_subdiam", False)),
        ("K4_gr1024_mirror12_drop",
         lambda d, s: d["c11b"]["block_b3_gr1024_mirror12"]["summary"].__setitem__("curved_gate12_pass", 9)),
        ("K5_carre_du_champ_const_nonzero",
         lambda d, s: d["c11c"]["block_c1a_flat_signature"].__setitem__("max_const_gamma_err", 1e-6)),
        ("K6_matter_acausal_leakage",
         lambda d, s: d["c11c"]["block_c2_dynamical_backreaction"]["C2b_mode1_strong_N512"]["sweep"]["k_-2.0"].__setitem__("max_acausal_phi_leakage", 1e-9)),
        ("K7_uv4096_dloc_nonmonotone",
         lambda d, s: d["c11d"]["trajectories_n4096"]["C11_UV_COV44_LOC_G35_N4096"]["dloc_profile"].__setitem__("4096", 3.10)),
        ("K8_standard_b_einstein_claim",
         lambda d, s: s.__setitem__("einstein_equations_derived", True)),
    ]
    results = []
    for name, mutate in mutations:
        dc = copy.deepcopy(data)
        sc = copy.deepcopy(STANDARD_B_FLAGS)
        mutate(dc, sc)
        caught = False
        reason = ""
        try:
            audit_bundle(dc, sc, check_hashes=False)
        except AssertionError as e:
            caught = True
            reason = str(e)
        if not caught:
            raise AssertionError(f"KILLGATE FAILED TO CATCH MUTATION: {name}")
        results.append({"killgate": name, "caught": True, "reason": reason})
    return results


def main() -> int:
    data = {}
    for tag, fn in TRACK_FILES.items():
        with open(os.path.join(C11_DIR, fn), encoding="utf-8") as f:
            data[tag] = json.load(f)

    audit = audit_bundle(data, copy.deepcopy(STANDARD_B_FLAGS), check_hashes=True)
    kg = run_killgates(data)

    # Build canonical SSOT JSON
    a = data["c11a"]
    b = data["c11b"]
    c = data["c11c"]
    d = data["c11d"]
    ssot = {
        "paper": "Cosmogenesis Paper 12 (C-11 V1 — Phase 11)",
        "author": "Nanjie Ma",
        "orcid": "0009-0002-4415-1209",
        "affiliation": "Quantum Narrative School (QNS)",
        "status": "READY_FOR_HOLDER_REVIEW",
        "auto_upload_to_zenodo": "NEVER_AUTO_UPLOAD_TO_ZENODO",
        "standard_b_flags": STANDARD_B_FLAGS,
        "track_sha256": audit["hashes"],
        "global_invariants": audit["bounds"],
        "checks_passed": "7/7 0-Diff",
        "killgates_passed": f"{len(kg)}/8",
        "killgate_details": kg,
        "headline_metrics": {
            "c11a_c10_zero_bit_compat": "3/3",
            "c11a_arm4d_csrg41_gmean_glob_vs_loc": [
                a["block_a2_n1024_head_to_head"]["arm_4D"]["CSRG41"]["GLOB_G35"]["gate_traj_mean"],
                a["block_a2_n1024_head_to_head"]["arm_4D"]["CSRG41"]["LOC_G35"]["gate_traj_mean"],
            ],
            "c11a_arm4d_dyad42_gend_glob_vs_loc": [
                a["block_a2_n1024_head_to_head"]["arm_4D"]["DYAD42"]["GLOB_G35"]["gate_end_mean"],
                a["block_a2_n1024_head_to_head"]["arm_4D"]["DYAD42"]["LOC_G35"]["gate_end_mean"],
            ],
            "c11a_armuv_loc_g9_pass": "3/3",
            "c11a_n512_uv_ir_g10_g11": "True/True (tail & sub-diamond)",
            "c11b_flat_subdiamond_sweep_1024_8192": "4/4 T/T (vs 0/4 tail-slab)",
            "c11b_gr1024_curved_mirror12": "10/10 pass (4/4 flat self-match, KR3 rejected, dS<M4<AdS)",
            "c11c_mirror13_n2048_eps012": c["block_c1a_flat_signature"]["grid"]["2048"]["eps_0.12"],
            "c11c_strong_cone_lensing_ratio_range": [
                c["block_c2_dynamical_backreaction"]["C2b_mode1_strong_N512"]["sweep"]["k_-2.0"]["cone_vol_ratio_vs_vac_mean"],
                c["block_c2_dynamical_backreaction"]["C2b_mode1_strong_N512"]["sweep"]["k_+2.0"]["cone_vol_ratio_vs_vac_mean"],
            ],
            "c11d_4d_3rep_n4096": d["summary_4d_3rep_n4096"],
            "c11d_uv_cov44_n4096_dloc_64_to_4096": [
                d["trajectories_n4096"]["C11_UV_COV44_LOC_G35_N4096"]["dloc_profile"]["64"],
                d["trajectories_n4096"]["C11_UV_COV44_LOC_G35_N4096"]["dloc_profile"]["4096"],
            ],
            "c11d_uv_cov44_n4096_gate_64_to_4096": [
                d["trajectories_n4096"]["C11_UV_COV44_LOC_G35_N4096"]["gate_profile"]["64"],
                d["trajectories_n4096"]["C11_UV_COV44_LOC_G35_N4096"]["gate_profile"]["4096"],
            ],
            "c11d_uv_cov44_n4096_kappa2": d["trajectories_n4096"]["C11_UV_COV44_LOC_G35_N4096"]["mirror12_m05"]["4096"]["stats"]["kappa2"],
        },
    }
    ssot_path = os.path.join(C11_DIR, "C11_Phase11_V1_SSOT_20261227.json")
    raw = json.dumps(ssot, indent=2, sort_keys=True).encode("utf-8")
    with open(ssot_path, "wb") as f:
        f.write(raw)
    sha = hashlib.sha256(raw).hexdigest()
    print(f"[PYTHON ZERO-TRUST AUDIT PASS] 7/7 0-Diff | 8/8 Killgates Caught | SSOT={ssot_path} ({len(raw)} B, sha256={sha})")
    print(f"  Global invariants: max_purity={audit['bounds']['max_purity']:.3e}, max_kg={audit['bounds']['max_kg_res']:.3e}, "
          f"max_acausal={audit['bounds']['max_acausal']:.1f}, max_id_err={audit['bounds']['max_id_err']:.3e}, "
          f"max_const_err={audit['bounds']['max_const_err']:.1f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
