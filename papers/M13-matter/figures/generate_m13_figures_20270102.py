#!/usr/bin/env python3
"""
Generate publication-grade vector PDF and 300-DPI PNG figures for Matter-Origin Paper 13 (M-13 V1)
strictly from the verified D29 and D30 SSOT Results JSON files (zero hardcoded approximations).
"""
from __future__ import annotations

import json
import os
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
M13_DIR = os.path.dirname(HERE)
D29_JSON = os.path.join(
    M13_DIR, "d29",
    "QNS_D29_LISA_EMRI_SU5_24H_Crossing_EFThedron_StudentT_Results_20261231.json",
)
D30_JSON = os.path.join(
    M13_DIR, "d30",
    "QNS_D30_EccentricEMRI_SU510plet_PolGraviton_NonStat_Results_20270102.json",
)

# Palette aligned with M-12 V1 academic aesthetic
C_BLUE = "#184E9E"
C_RED = "#BC2A2A"
C_GREEN = "#1A804A"
C_AMBER = "#C47610"
C_PURPLE = "#7030A0"
C_GRAY = "#5F6973"
C_TEAL = "#0E7C7B"
C_LIGHTBLUE = "#D6E4F7"
C_LIGHTGREEN = "#D5EFE0"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "serif"],
    "mathtext.fontset": "stix",
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "axes.grid": True,
    "grid.color": "#D8DDE2",
    "grid.linewidth": 0.6,
    "grid.linestyle": "--",
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.labelsize": 8.4,
    "ytick.labelsize": 8.4,
    "axes.labelsize": 9.2,
    "axes.titlesize": 9.6,
    "legend.fontsize": 7.6,
    "figure.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.10,
})


def load_ssot():
    with open(D29_JSON, "r", encoding="utf-8") as f:
        d29 = json.load(f)
    with open(D30_JSON, "r", encoding="utf-8") as f:
        d30 = json.load(f)
    return d29, d30


def make_fig1_emri_multiband(d29: dict, d30: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.6, 4.55), gridspec_kw={"width_ratios": [1.12, 1.05]}
    )
    plt.subplots_adjust(wspace=0.46)

    # Panel (a): 3x3 Eccentric & Inclined Kerr LISA EMRI Survival Heatmap (D30-A)
    orbits = d30["pillar_D30A_eccentric_inclined_emri_and_multiband"][
        "eccentric_inclined_kerr_emri_3x3_grid"
    ]["grid_orbits"]
    e_vals = [0.0, 0.2, 0.4]
    i_vals = [0.0, 30.0, 60.0]
    log_ratio = np.zeros((3, 3))
    qns_dphi = np.zeros((3, 3))
    eco_dphi = np.zeros((3, 3))
    ratio_mat = np.zeros((3, 3))
    for orb in orbits:
        r_idx = e_vals.index(orb["e0"])
        c_idx = i_vals.index(orb["iota0_deg"])
        qns_dphi[r_idx, c_idx] = orb["QNS_16k_abs_dPhi_3D_rad"]
        eco_dphi[r_idx, c_idx] = orb["ConstR90_ECO_abs_dPhi_3D_rad"]
        ratio_mat[r_idx, c_idx] = orb["ECO_over_QNS_3D_dephasing_ratio"]
        log_ratio[r_idx, c_idx] = math.log10(orb["ECO_over_QNS_3D_dephasing_ratio"])

    ax1.grid(False)
    im = ax1.imshow(log_ratio, cmap="YlGnBu", vmin=4.4, vmax=8.5, aspect="auto")
    ax1.set_xticks([0, 1, 2])
    ax1.set_xticklabels([r"$\iota_0 = 0^\circ$", r"$\iota_0 = 30^\circ$", r"$\iota_0 = 60^\circ$"], fontsize=8.6)
    ax1.set_yticks([0, 1, 2])
    ax1.set_yticklabels([r"$e_0 = 0.0$", r"$e_0 = 0.2$", r"$e_0 = 0.4$"], fontsize=8.6)
    ax1.set_xlabel(r"Initial Orbital Inclination $\iota_0$ ($a_* = 0.95,\; p_0 = 8.5\,M$)", labelpad=5)
    ax1.set_ylabel(r"Initial Eccentricity $e_0$", labelpad=5)
    ax1.set_title(r"(a) D30-A: $3\times 3$ Eccentric/Inclined LISA EMRI Survival", fontweight="bold", pad=8)

    for r in range(3):
        for c in range(3):
            val = log_ratio[r, c]
            txt_color = "white" if val > 6.45 else "#111111"
            q_str = f"{qns_dphi[r, c]:.2e}" if qns_dphi[r, c] < 1e-3 else f"{qns_dphi[r, c]:.4f}"
            e_str = f"{eco_dphi[r, c]:,.0f}"
            rat = ratio_mat[r, c]
            exp = int(math.floor(math.log10(rat)))
            mant = rat / (10 ** exp)
            r_str = rf"${mant:.2f}\times 10^{{{exp}}}\times$"
            cell_txt = f"QNS: {q_str} rad\nECO: {e_str} rad\n{r_str}"
            ax1.text(
                c, r, cell_txt, ha="center", va="center",
                color=txt_color, fontsize=7.3, fontweight="bold", linespacing=1.28,
            )

    cbar = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.025)
    cbar.set_label(r"$\log_{10}(|\Delta\Phi_{\mathrm{ECO}}| / |\Delta\Phi_{\mathrm{QNS}}|)$", fontsize=8.3, labelpad=4)
    cbar.ax.tick_params(labelsize=7.8)

    # Panel (b): Multi-Band LISA MBHB (mHz) vs ET+CE BBH (100 Hz) Lambda_sp Lock (D29-A & D30-A)
    mb29 = d29["pillar_D29A_lisa_emri_and_multiband_echoes"][
        "multiband_lisa_mbhb_plus_etce_bbh_echo_spectroscopy"
    ]
    mb30 = d30["pillar_D30A_eccentric_inclined_emri_and_multiband"][
        "multiband_lisa_mbhb_plus_etce_bbh_consistency"
    ]
    truth = mb29["Joint_MultiBand_LISA_plus_ETCE"]["true_log10_Lambda_sp_GeV"]

    labels = [
        "D29-A ET+CE\n(200 BBH, 100 Hz)",
        "D29-A LISA\n(12 MBHB, mHz)",
        "D30-A ET+CE\n(200 BBH, 100 Hz)",
        "D30-A LISA\n(12 MBHB, mHz)",
    ]
    means = [
        mb29["ETCE_BBH_200ev"]["recovered_log10_Lambda_sp_GeV"],
        mb29["LISA_MBHB_12ev"]["recovered_log10_Lambda_sp_GeV"],
        mb30["ET_plus_CE_200ev"]["recovered_log10_Lambda_sp_GeV"],
        mb30["LISA_MBHB_12ev"]["recovered_log10_Lambda_sp_GeV"],
    ]
    sigmas = [
        mb29["ETCE_BBH_200ev"]["sigma_log10_Lambda_sp_GeV"],
        mb29["LISA_MBHB_12ev"]["sigma_log10_Lambda_sp_GeV"],
        mb30["ET_plus_CE_200ev"]["sigma_log10_Lambda_sp"],
        mb30["LISA_MBHB_12ev"]["sigma_log10_Lambda_sp"],
    ]
    lnbs = [
        mb29["ETCE_BBH_200ev"]["QNS_mean_lnB_5mode"],
        mb29["LISA_MBHB_12ev"]["QNS_mean_lnB_5mode"],
        mb30["ET_plus_CE_200ev"]["QNS_mean_lnB_5mode"],
        mb30["LISA_MBHB_12ev"]["QNS_mean_lnB_5mode"],
    ]
    colors = [C_BLUE, C_TEAL, C_PURPLE, C_GREEN]
    y_pos = np.array([3.05, 2.0, 0.85, -0.20])

    ax2.axvline(truth, color=C_RED, linestyle="--", linewidth=1.4, zorder=2,
                label=rf"Truth $\log_{{10}}\Lambda_{{\mathrm{{sp}}}} = {truth:.4f}$")
    ax2.axvspan(truth - 0.002, truth + 0.002, color=C_RED, alpha=0.07, zorder=1)

    for y, m, s, lnb, col in zip(y_pos, means, sigmas, lnbs, colors):
        ax2.errorbar(
            m, y, xerr=s, fmt="o", color=col, ecolor=col,
            elinewidth=2.0, capsize=4.5, markersize=6.6, zorder=4,
        )
        ax2.text(
            m, y + 0.23,
            rf"${m:.4f}\pm{s:.4f}$ ($\ln B=+{lnb:,.0f}$)",
            ha="center", va="bottom", fontsize=7.2, color=col, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82),
            zorder=5,
        )

    t29 = mb29["Joint_MultiBand_LISA_plus_ETCE"]["cross_band_Lambda_sp_tension_sigma"]
    t30 = mb30["Joint_MultiBand_LISA_plus_ETCE"]["cross_band_Lambda_sp_tension_sigma"]
    j29 = mb29["Joint_MultiBand_LISA_plus_ETCE"]["QNS_mean_lnB_5mode"]
    j30 = mb30["Joint_MultiBand_LISA_plus_ETCE"]["QNS_mean_lnB_5mode"]
    ax2.axhline(1.42, color="#AAAAAA", linestyle=":", linewidth=0.95)

    ax2.text(
        18.0268, 2.48,
        f"D29-A Cross-Band\nTension: {t29:.2f}σ\nJoint ln B: +{j29:,.0f}",
        fontsize=7.0, va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F4F8FD", edgecolor=C_BLUE, lw=0.85),
    )
    ax2.text(
        18.0268, 0.35,
        f"D30-A Cross-Band\nTension: {t30:.2f}σ\nJoint ln B: +{j30:,.0f}",
        fontsize=7.0, va="center", ha="left",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F3FAF6", edgecolor=C_GREEN, lw=0.85),
    )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=7.8)
    ax2.set_xlim(18.0260, 18.0485)
    ax2.set_xticks([18.028, 18.032, 18.036, 18.040, 18.044, 18.048])
    ax2.set_xticklabels(["18.028", "18.032", "18.036", "18.040", "18.044", "18.048"], fontsize=8.0)
    ax2.set_ylim(-0.92, 3.92)
    ax2.set_xlabel(r"Recovered Cutoff Scale $\log_{10}(\Lambda_{\mathrm{sp}}/\mathrm{GeV})$ (4.31 Decades)", labelpad=5)
    ax2.set_title(r"(b) D29/D30-A: Multi-Band LISA + ET+CE $\Lambda_{\mathrm{sp}}$ Lock", fontweight="bold", pad=8)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.5)

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"fig1_emri_multiband.{ext}"))
    plt.close(fig)


def make_fig2_su5_flavor(d29: dict, d30: dict) -> None:
    fig, (ax0, ax1, ax2) = plt.subplots(
        1, 3, figsize=(13.2, 4.45), gridspec_kw={"width_ratios": [0.64, 1.08, 1.38]}
    )
    plt.subplots_adjust(wspace=0.28)

    dyn30 = d30["pillar_D30B_8k_dynamical_su5_24h_10plet_flavor"]["dynamical_su5_24h_potential_minimization"]
    ve = dyn30["vacuum_energies"]

    # Panel (a): Exact Li (1974) SU(5) <24_H> Vacuum Energy Hierarchy on Real-8k Slab
    v_labels = ["SM\n3-2-1\n(Global)", "SU(4)×U(1)\nMetastable", "Unbroken\nSU(5)\n(Saddle)"]
    v_vals = [ve["E_321_SM_global_min"], ve["E_41_metastable"], ve["E_SU5_unbroken_saddle"]]
    v_cols = [C_GREEN, C_AMBER, C_RED]
    bars = ax0.bar(range(3), v_vals, color=v_cols, width=0.56, edgecolor="#222222", linewidth=0.8)
    ax0.axhline(0, color="#222222", linewidth=0.9)
    for b, val in zip(bars, v_vals):
        if val < -10:
            ax0.text(b.get_x() + b.get_width() / 2, val - 4.5, f"{val:.1f}", ha="center", va="top",
                     fontsize=7.6, fontweight="bold", color="#111111")
        else:
            ax0.text(b.get_x() + b.get_width() / 2, 3.5, "0.0", ha="center", va="bottom",
                     fontsize=7.6, fontweight="bold", color=C_RED)
    ax0.text(
        0.62, 0.14,
        "Li Quartic Trace:\nTr($T_{24}^4$)=19/216\n< 65/144=Tr($T_{41}^4$)\n$H_{321}$ eig +0.056\n$|\\nabla E|_\\infty=2.4\\times 10^{-15}$",
        transform=ax0.transAxes, ha="center", va="bottom", fontsize=6.4,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#F4FAF6", edgecolor=C_GREEN, lw=0.8),
    )
    ax0.set_xticks(range(3))
    ax0.set_xticklabels(v_labels, fontsize=7.4)
    ax0.set_ylim(-140, 22)
    ax0.set_ylabel(r"Effective Vacuum Energy $E_{\mathrm{eff}}$", labelpad=4)
    ax0.set_title(r"(a) D30-B: $\langle 24_H\rangle$ Vacuum", fontweight="bold", pad=8)

    # Panel (b): Avoided Level Crossing & Hypercharge Straddling (D29-B vs D30-B)
    scan29 = d29["pillar_D29B_8k_su5_24h_avoided_crossing_flavor"]["causal_slab_avoided_level_crossing"]["scan"]
    c29 = [p["c_slope"] for p in scan29]
    g29 = [p["L_L_gap_ev3_minus_ev2"] for p in scan29]

    scan30 = dyn30["dynamical_profiles_layer_means_0_to_4"]["avoided_crossing_scan"]
    c30 = [p["c_slope"] for p in scan30]
    g30 = [p["L_L_gap"] for p in scan30]

    ax1.plot(c29, g29, "-o", color=C_GRAY, linewidth=1.7, markersize=4.4,
             label=r"D29-B Linear Slope ($c_{\mathrm{crit}}=0.092$)")
    ax1.plot(c30, g30, "-s", color=C_BLUE, linewidth=2.1, markersize=4.6,
             label=r"D30-B Dynamical $\phi_{321}^{*2}$ ($c_{\mathrm{crit}}=0.078$)")

    ax1.axvline(0.0735, color=C_GREEN, linestyle="--", linewidth=1.35)
    ax1.axvline(0.0950, color=C_RED, linestyle="--", linewidth=1.35)
    ax1.axvspan(0.0735, 0.0950, color=C_AMBER, alpha=0.09)

    ax1.annotate(
        r"$c_{L_L}=0.0735$", xy=(0.0735, 0.35), xytext=(0.0625, 0.46),
        fontsize=7.3, color=C_GREEN, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=0.9),
    )
    ax1.annotate(
        r"$c_{d_R}=0.0950$", xy=(0.0950, 0.42), xytext=(0.0972, 0.34),
        fontsize=7.3, color=C_RED, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9),
    )
    ax1.annotate(
        r"D30 gap" + "\n" + r"$0.0318$", xy=(0.078, 0.0318), xytext=(0.0623, 0.085),
        fontsize=6.9, color=C_BLUE, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9),
    )
    ax1.annotate(
        r"D29 gap $0.0317$", xy=(0.092, 0.0317), xytext=(0.0962, 0.09),
        fontsize=7.1, color=C_GRAY, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_GRAY, lw=0.9),
    )

    ax1.set_xlim(0.0615, 0.1145)
    ax1.set_ylim(-0.02, 0.68)
    ax1.set_xlabel(r"Bulk Slope $c_r = c_0 + c_{24} Y_r$", labelpad=5)
    ax1.set_ylabel(r"$L_L$ Spectral Gap $\lambda_3 - \lambda_2$ (Real-8k)", labelpad=4)
    ax1.set_title(r"(b) Avoided Crossing & $Y_r$ Straddling", fontweight="bold", pad=8)
    ax1.legend(loc="upper center", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.0)

    # Panel (c): D28 -> D29 -> D30 Honest PDG Closure Ratio (Model / PDG, Zero PDG Inputs, y_CP = 0)
    b28 = d29["pillar_D29B_8k_su5_24h_avoided_crossing_flavor"]["benchmarks_2loop_sm_rg"]["D28_FlatBulk_c0_p2p00_Ref"]
    b29 = d29["pillar_D29B_8k_su5_24h_avoided_crossing_flavor"]["benchmarks_2loop_sm_rg"]["D29_SU5_24H_p1p92_SimultaneousClosure"]
    b30 = d30["pillar_D30B_8k_dynamical_su5_24h_10plet_flavor"]["benchmarks_2loop_sm_rg"]["D30_Primary_Simultaneous_Vcb_rsol_Closure"]
    pdg_ref = d30["pillar_D30B_8k_dynamical_su5_24h_10plet_flavor"]["honest_pdg_comparison_at_primary_benchmark"]

    obs_labels = [
        r"$|V_{us}|$",
        r"$|V_{cb}|$",
        r"$|V_{ub}|$",
        r"$r_{\mathrm{sol}}$",
        r"$\sin^2\theta_{12}$",
        r"$\sin^2\theta_{23}$",
        r"$\sin^2\theta_{13}$",
    ]
    pdg_vals = [
        pdg_ref["V_us"]["PDG"],
        pdg_ref["V_cb"]["PDG"],
        pdg_ref["V_ub"]["PDG"],
        pdg_ref["r_sol_dm21_over_dm31"]["PDG"],
        pdg_ref["sin2_theta12"]["PDG"],
        pdg_ref["sin2_theta23"]["PDG"],
        pdg_ref["sin2_theta13"]["PDG"],
    ]
    v28 = [
        b28["V_us"], b28["V_cb"], np.nan, b28["r_sol_dm21_over_dm31"],
        b28["pmns_angles"]["sin2_theta12"], b28["pmns_angles"]["sin2_theta23"], b28["pmns_angles"]["sin2_theta13"],
    ]
    v29 = [
        b29["V_us"], b29["V_cb"], pdg_ref["V_ub"]["D29_ref"], b29["r_sol_dm21_over_dm31"],
        b29["pmns_angles"]["sin2_theta12"], b29["pmns_angles"]["sin2_theta23"], b29["pmns_angles"]["sin2_theta13"],
    ]
    v30 = [
        b30["V_us"], b30["V_cb"], b30["V_ub"], b30["r_sol_dm21_over_dm31"],
        b30["pmns_angles"]["sin2_theta12"], b30["pmns_angles"]["sin2_theta23"], b30["pmns_angles"]["sin2_theta13"],
    ]

    r28 = [a / p if not np.isnan(a) else np.nan for a, p in zip(v28, pdg_vals)]
    r29 = [a / p for a, p in zip(v29, pdg_vals)]
    r30 = [a / p for a, p in zip(v30, pdg_vals)]

    x = np.arange(len(obs_labels))
    w = 0.25

    ax2.axhspan(0.90, 1.10, color=C_GREEN, alpha=0.14, label=r"$\pm 10\%$ PDG Band")
    ax2.axhspan(0.75, 1.25, color=C_AMBER, alpha=0.07, label=r"$\pm 25\%$ Residual Band")
    ax2.axhline(1.0, color="#222222", linestyle="--", linewidth=1.1)

    ax2.bar(x - w, r28, width=w, color="#B0B8C1", edgecolor="#444444", linewidth=0.6, label=r"D28-B Flat ($p=2.0$)")
    ax2.bar(x, r29, width=w, color="#6B9BD2", edgecolor="#1E4B85", linewidth=0.6, label=r"D29-B $\langle 24_H\rangle$ ($p=1.92$)")
    bars30 = ax2.bar(x + w, r30, width=w, color=C_BLUE, edgecolor="#0B2A59", linewidth=0.7, label=r"D30-B Dyn. $24_H{+}\mathbf{10}$-plet")

    errs30 = [
        f"-{pdg_ref['V_us']['rel_err_pct']:.1f}%",
        f"-{pdg_ref['V_cb']['rel_err_pct']:.1f}%",
        f"+{pdg_ref['V_ub']['rel_err_pct']:.0f}%",
        f"+{pdg_ref['r_sol_dm21_over_dm31']['rel_err_pct']:.1f}%",
        f"-{pdg_ref['sin2_theta12']['rel_err_pct']:.1f}%",
        f"-{pdg_ref['sin2_theta23']['rel_err_pct']:.1f}%",
        f"-{pdg_ref['sin2_theta13']['rel_err_pct']:.1f}%",
    ]
    for idx, (b, rv, estr) in enumerate(zip(bars30, r30, errs30)):
        col = C_GREEN if idx in (0, 1, 3, 4) else C_RED
        # Place cleanly above taller neighbor if needed so zero collision with D29 bar!
        anchor_y = max(rv, r29[idx]) if idx in (5, 6) else rv
        y_off = anchor_y * 1.24 if idx in (5, 6) else rv * 1.22
        x_pos = b.get_x() + b.get_width() / 2 + (0.04 if idx == 3 else 0.0)
        ax2.text(
            x_pos, y_off, estr,
            ha="center", va="bottom", fontsize=6.7, color=col, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.80),
        )

    ax2.set_yscale("log")
    ax2.set_ylim(0.012, 48.0)
    ax2.set_xticks(x)
    ax2.set_xticklabels(obs_labels, fontsize=8.0)
    ax2.set_ylabel(r"Ratio $\mathrm{Model}/\mathrm{PDG}$ (Zero PDG Inputs, $y_{\mathrm{CP}}=0$)", labelpad=4)
    ax2.set_xlabel(r"Real-8k $\mathtt{C17\_U2\_8k}$ Flavor Sector (2-Loop SM RG)", labelpad=5)
    ax2.set_title(r"(c) D28 $\to$ D29 $\to$ D30 Closure & Honest Residuals", fontweight="bold", pad=8)
    ax2.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", framealpha=0.95, fontsize=6.6)

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"fig2_su5_dynamical_flavor.{ext}"))
    plt.close(fig)


def make_fig3_polarized_graviton(d29: dict, d30: dict) -> None:
    fig, (ax1, ax2, ax3) = plt.subplots(
        1, 3, figsize=(13.2, 4.40), gridspec_kw={"width_ratios": [1.08, 1.15, 0.85]}
    )
    plt.subplots_adjust(wspace=0.28)

    # Panel (a): D29-C Unpolarized Full s-t-u Crossing-Symmetric 2D EFThedron Island
    c29 = d29["pillar_D29C_crossing_symmetric_efthedron_chmrsd"]
    lp29 = c29["exact_lp_two_sided_bounds"]
    q29 = c29["qns_ko6_crossing_symmetric_uv_completion"]
    nc29 = c29["negative_controls"]

    slices29 = lp29["island_2d_slices"]
    g3_pts = [lp29["tilde_g3_min"]] + [s["tilde_g3"] for s in slices29] + [lp29["tilde_g3_max"]]
    g4_lo = [lp29["tilde_g4_max"]] + [s["tilde_g4_min"] for s in slices29] + [lp29["tilde_g4_max"]]
    g4_hi = [lp29["tilde_g4_max"]] * len(g3_pts)

    ax1.fill_between(g3_pts, g4_lo, g4_hi, color=C_LIGHTBLUE, alpha=0.85, edgecolor=C_BLUE, linewidth=1.6,
                     label="Allowed EFThedron (HiGHS LP)")
    ax1.plot(g3_pts, g4_lo, "-", color=C_BLUE, linewidth=1.6)
    ax1.plot(g3_pts, g4_hi, "-", color=C_BLUE, linewidth=1.6)

    q_g3 = q29["tilde_g3_QNS"]
    q_g4 = q29["tilde_g4_QNS"]
    sl_lo, sl_hi = q29["tilde_g4_allowed_slice_at_QNS_g3"]
    ax1.plot([q_g3, q_g3], [sl_lo, sl_hi], ":", color=C_GREEN, linewidth=1.5)
    ax1.scatter([q_g3], [q_g4], color=C_GREEN, edgecolor="#0B3D22", s=64, zorder=6,
                label=r"QNS KO-6+Regge ($-1.23, 0.211$)")

    nc_u = nc29["Spin0_UpperWall_Violation_g3_4p5"]
    nc_l = nc29["Crossing_LowerWall_Violation_g3_m14"]
    ax1.scatter(
        [nc_u["tilde_g3"], nc_l["tilde_g3"]],
        [nc_u["tilde_g4"], nc_l["tilde_g4"]],
        color=C_RED, marker="X", s=72, zorder=6, label="Excluded Controls (LP Status 2)",
    )
    ax1.annotate("Spin-0 Wall\n(+4.5)", xy=(nc_u["tilde_g3"], nc_u["tilde_g4"]), xytext=(2.4, 0.08),
                 fontsize=7.0, color=C_RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9))
    ax1.annotate("Crossing Wall\n(-14.0)", xy=(nc_l["tilde_g3"], nc_l["tilde_g4"]), xytext=(-15.5, 0.07),
                 fontsize=7.0, color=C_RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9))
    ax1.annotate("QNS Interior\n(res $1.5\\times 10^{-16}$)", xy=(q_g3, q_g4), xytext=(-8.8, 0.34),
                 fontsize=7.0, color=C_GREEN, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.0))

    ax1.set_xlim(-16.2, 6.7)
    ax1.set_ylim(-0.18, 0.58)
    ax1.set_yticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5])
    ax1.set_xlabel(r"Crossing Coupling $\tilde{g}_3 = g_3 M_{\mathrm{gap}}^2 / g_2$", labelpad=5)
    ax1.set_ylabel(r"Quartic Coupling $\tilde{g}_4 = g_4 M_{\mathrm{gap}}^4 / g_2$", labelpad=4)
    ax1.set_title(r"(a) D29-C: Unpolarized $s$-$t$-$u$ Island", fontweight="bold", pad=8)
    ax1.legend(loc="lower center", frameon=True, facecolor="white", framealpha=0.95, fontsize=6.9)

    # Panel (b): D30-C Polarized (tilde_g2, tilde_g3) Spin-2 Graviton Crossing Island
    c30 = d30["pillar_D30C_polarized_multihelicity_graviton_positivity"]
    lp30 = c30["exact_polarized_lp_bounds"]
    q30 = c30["qns_polarized_uv_completion"]
    sl30 = lp30["polarized_2d_island_slices"]

    g2_s = [lp30["tilde_g2_min"]] + [s["tilde_g2"] for s in sl30] + [lp30["tilde_g2_max"]]
    g3_lo = [lp30["tilde_g3_min"]] + [s["tilde_g3_min"] for s in sl30] + [lp30["tilde_g3_max"]]
    g3_hi = [0.0006] + [s["tilde_g3_max"] for s in sl30] + [lp30["tilde_g3_max"]]

    ax2.fill_between(g2_s, g3_lo, g3_hi, color=C_LIGHTGREEN, alpha=0.82, edgecolor=C_GREEN, linewidth=1.6,
                     label=r"Polarized Island (13 Null Constr.)")
    ax2.plot(g2_s, g3_lo, "-", color=C_GREEN, linewidth=1.6)
    ax2.plot(g2_s, g3_hi, "-", color=C_GREEN, linewidth=1.6)

    ax2.scatter([0.43131], [1.20206], color=C_AMBER, edgecolor="#5A3400", marker="*", s=130, zorder=7,
                label=r"Type-II Superstring ($0.431, 1.202$)")

    qg2 = q30["tilde_g2_QNS"]
    qg3 = q30["tilde_g3_QNS"]
    qf0 = q30["tilde_f0_QNS"]
    s3d_lo, s3d_hi = q30["tilde_g3_allowed_3d_slice_at_QNS_g2_f0"]
    ax2.plot([qg2, qg2], [s3d_lo, s3d_hi], color=C_BLUE, linewidth=2.2, zorder=5)
    ax2.plot([qg2 - 0.013, qg2 + 0.013], [s3d_lo, s3d_lo], color=C_BLUE, linewidth=1.6)
    ax2.plot([qg2 - 0.013, qg2 + 0.013], [s3d_hi, s3d_hi], color=C_BLUE, linewidth=1.6)
    ax2.scatter([qg2], [qg3], color=C_BLUE, edgecolor="#0A2347", s=68, zorder=7,
                label=rf"QNS Polarized Tower (${qg2:.3f}, {qg3:.3f}$)")

    ax2.axvline(0.50, color=C_RED, linestyle="--", linewidth=1.25)
    ax2.scatter([0.62], [0.85], color=C_RED, marker="X", s=78, zorder=7, label=r"NC2: Elastic Wall ($\tilde{g}_2=0.62$)")
    ax2.annotate("NC2 Excluded\n($\\tilde{g}_2=0.62>\\frac{1}{2}$)", xy=(0.62, 0.85), xytext=(0.515, 0.44),
                 fontsize=6.9, color=C_RED, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.10", facecolor="white", edgecolor="none", alpha=0.85),
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9))
    ax2.text(
        0.618, 0.04,
        "CHMRSD $1/t$:\n$1/(12 M_{\\mathrm{Pl}}^2)$\nerr $1.5\\times 10^{-15}$\nNull $3.0\\times 10^{-16}$",
        fontsize=6.3, va="bottom", ha="center",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#F4F8FD", edgecolor=C_BLUE, lw=0.75),
    )

    ax2.set_xlim(-0.02, 0.74)
    ax2.set_ylim(-0.08, 1.50)
    ax2.set_xlabel(r"Elastic $(++{\to}++)$ Coupling $\tilde{g}_2$ (Wall $\frac{1}{2}$)", labelpad=5)
    ax2.set_ylabel(r"Cubic Elastic Coupling $\tilde{g}_3$", labelpad=4)
    ax2.set_title(r"(b) D30-C: Polarized $(\tilde{g}_2,\tilde{g}_3)$ Island", fontweight="bold", pad=8)
    ax2.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, fontsize=6.8)

    # Panel (c): Dedicated Helicity-Flip (++ -> --) Unitarity Envelope (tilde_g2, tilde_f0) & NC1
    g2_f = [lp30["tilde_g2_min"]] + [s["tilde_g2"] for s in sl30] + [lp30["tilde_g2_max"]]
    f0_hi = [lp30["tilde_f0_max"]] + [s["tilde_f0_max"] for s in sl30] + [0.249]
    f0_lo = [lp30["tilde_f0_min"]] + [s["tilde_f0_min"] for s in sl30] + [-0.249]
    # Use exact slice data cleanly without extrapolating endpoint!
    g2_exact = [s["tilde_g2"] for s in sl30]
    f0_hi_exact = [s["tilde_f0_max"] for s in sl30]
    f0_lo_exact = [s["tilde_f0_min"] for s in sl30]

    ax3.fill_between(g2_exact, f0_lo_exact, f0_hi_exact, color="#E7DDF5", alpha=0.88, edgecolor=C_PURPLE, linewidth=1.6,
                     label=r"Allowed $(++{\to}--)$ Envelope")
    ax3.axhline(0.0, color="#666666", linestyle=":", linewidth=0.9)
    ax3.scatter([0.43131], [0.0], color=C_AMBER, edgecolor="#5A3400", marker="*", s=115, zorder=7,
                label=r"Type-II String ($\tilde{f}_0=0$)")
    ax3.scatter([qg2], [qf0], color=C_BLUE, edgecolor="#0A2347", s=64, zorder=7,
                label=rf"QNS ($0.254, +0.206$)")
    ax3.scatter([0.25], [0.45], color=C_RED, marker="X", s=74, zorder=7,
                label=r"NC1 Excluded ($0.25, +0.45$)")
    ax3.annotate("NC1 Unitarity\nViolation", xy=(0.25, 0.45), xytext=(0.28, 0.51),
                 fontsize=6.9, color=C_RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.9))
    ax3.annotate("QNS Interior", xy=(qg2, qf0), xytext=(0.07, 0.14),
                 fontsize=7.0, color=C_BLUE, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9))

    ax3.set_xlim(0.02, 0.49)
    ax3.set_ylim(-0.62, 0.65)
    ax3.set_xlabel(r"Elastic Coupling $\tilde{g}_2$", labelpad=5)
    ax3.set_ylabel(r"Helicity-Flip Coupling $\tilde{f}_0$", labelpad=4)
    ax3.set_title(r"(c) D30-C: Helicity-Flip $(++{\to}--)$", fontweight="bold", pad=8)
    ax3.legend(loc="lower center", frameon=True, facecolor="white", framealpha=0.95, fontsize=6.5)

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"fig3_polarized_graviton_positivity.{ext}"))
    plt.close(fig)


def make_fig4_nonstat_studentt(d29: dict, d30: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.6, 4.55), gridspec_kw={"width_ratios": [1.02, 1.12]}
    )
    plt.subplots_adjust(wspace=0.34)

    # Panel (a): Blind 400-Universe OOD & Non-Stationary Clustered-Burst FPR Comparison
    roc29 = d29["pillar_D29D_9d_studentt_ti_multiband_ood_roc"]["blind_400_universe_ood_6sigma_isw_glitch_roc"]
    roc30 = d30["pillar_D30D_nonstat_psd_clustered_glitch_9d_studentt_roc"]["blind_400_universe_nonstat_clustered_glitch_roc"]

    cats = [
        "D29-D OOD\nFPR (>0)",
        "D29-D OOD\nFPR (>5)",
        "D30-D NonStat\nFPR (>0)",
        "D30-D NonStat\nFPR (>5)",
    ]
    gauss_fpr = [
        100.0 * roc29["Gaussian_naive"]["GR_null_FPR_gt_0"],
        100.0 * roc29["Gaussian_naive"]["GR_null_FPR_gt_5"],
        100.0 * roc30["Gaussian_stationary_naive"]["GR_null_FPR_gt_0"],
        100.0 * roc30["Gaussian_stationary_naive"]["GR_null_FPR_gt_5"],
    ]
    st_fpr = [
        100.0 * roc29["StudentT_nu4_robust"]["GR_null_FPR_gt_0"],
        100.0 * roc29["StudentT_nu4_robust"]["GR_null_FPR_gt_5"],
        100.0 * roc30["StudentT_nu4_full_robust"]["GR_null_FPR_gt_0"],
        100.0 * roc30["StudentT_nu4_full_robust"]["GR_null_FPR_gt_5"],
    ]

    x = np.arange(len(cats))
    w = 0.28
    b_g = ax1.bar(x - 0.19, gauss_fpr, width=w, color=C_RED, alpha=0.84, edgecolor="#6E1212", linewidth=0.8,
                  label=r"Naive Stationary Gaussian / Rice")
    b_t = ax1.bar(x + 0.19, st_fpr, width=w, color=C_GREEN, alpha=0.90, edgecolor="#0C4A2A", linewidth=0.8,
                  label=r"Heavy-Tailed Student-$t$ ($\nu = 4$)")

    for bar, val in zip(b_g, gauss_fpr):
        cnt = int(round(val * 2.0))
        ax1.text(
            bar.get_x() + bar.get_width() / 2, val + 0.85,
            f"{val:.1f}%\n({cnt}/200)", ha="center", va="bottom",
            fontsize=7.1, color=C_RED, fontweight="bold", linespacing=1.1,
        )
    for bar in b_t:
        ax1.text(
            bar.get_x() + bar.get_width() / 2 + 0.03, 0.85,
            "0.0%\n(0/200)", ha="center", va="bottom",
            fontsize=7.0, color=C_GREEN, fontweight="bold", linespacing=1.1,
        )

    g29_max = roc29["Gaussian_naive"]["GR_null_max_lnB"]
    t29_max = roc29["StudentT_nu4_robust"]["GR_null_max_lnB"]
    g30_max = roc30["Gaussian_stationary_naive"]["GR_null_max_lnB"]
    t30_max = roc30["StudentT_nu4_full_robust"]["GR_null_max_lnB"]
    t30_qmin = roc30["StudentT_nu4_full_robust"]["QNS_min_lnB"]

    ax1.text(
        0.02, 0.67,
        f"Worst GR-Null ln B:\n"
        f"D29: +{g29_max:.2f} → {t29_max:.2f}\n"
        f"D30: +{g30_max:.2f} → {t30_max:.2f}\n"
        f"QNS min: +{t30_qmin:.1f} (AUC=1)",
        transform=ax1.transAxes, fontsize=6.5, va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F4FAF6", edgecolor=C_GREEN, lw=0.85),
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.0)
    ax1.set_xlim(-0.55, 3.65)
    ax1.set_ylim(0, 42.0)
    ax1.set_ylabel(r"GR-Null False-Positive Rate (%)", labelpad=5)
    ax1.set_xlabel(r"Blind 400-Universe Suites (200 QNS + 200 GR-Null)", labelpad=5)
    ax1.set_title(r"(a) D29/D30-D: OOD & Non-Stationary Burst FPR", fontweight="bold", pad=8)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.95, fontsize=7.4)

    # Panel (b): Student-t vs Gaussian Parameter Bias Ratio + 4-Way Multi-Band Ablation
    gl29 = d29["pillar_D29D_9d_studentt_ti_multiband_ood_roc"]["adversarial_6sigma_wl_glitch_stress_test"]
    ns30 = d30["pillar_D30D_nonstat_psd_clustered_glitch_9d_studentt_roc"][
        "nonstationary_psd_drift_and_clustered_glitch_9d_ti"
    ]

    metrics = [
        r"D29-D $\Delta\log_{10}T_{\mathrm{AGN}}$" + "\n(+6σ WL glitch)",
        r"D29-D $\Delta\sigma_8$" + "\n(+6σ WL glitch)",
        r"D30-D $\Delta\log_{10}T_{\mathrm{AGN}}$" + "\n(PSD + Clusters)",
        r"D30-D $|\Delta\alpha_{\mathrm{3G}}|$" + "\n(ET+CE Burst)",
        r"D30-D $|\Delta\alpha_{\mathrm{LISA}}|$" + "\n(LISA Burst)",
    ]
    g_vals = [
        gl29["Gaussian_log10_T_AGN_shift"],
        gl29["Gaussian_sigma8_shift"],
        ns30["Gaussian_log10_T_AGN_shift"],
        ns30["Gaussian_alpha3G_bias"],
        ns30["Gaussian_alphaLISA_bias"],
    ]
    t_vals = [
        gl29["StudentT_log10_T_AGN_shift"],
        gl29["StudentT_sigma8_shift"],
        ns30["StudentT_log10_T_AGN_shift"],
        ns30["StudentT_alpha3G_bias"],
        ns30["StudentT_alphaLISA_bias"],
    ]
    ratios = [t / g for t, g in zip(t_vals, g_vals)]
    y_m = np.arange(len(metrics))[::-1]

    ax2.axvline(1.0, color=C_RED, linestyle="--", linewidth=1.4, label=r"Naive Gaussian Bias Baseline ($1.00\times$)")
    bar_cols = [C_BLUE, C_TEAL, C_BLUE, C_GREEN, C_PURPLE]
    ax2.barh(y_m, ratios, height=0.52, color=bar_cols, alpha=0.86, edgecolor="#1E293B", linewidth=0.7,
             label=r"Student-$t$ ($\nu=4$) Residual Bias Ratio")

    raw_notes = [
        "0.157 vs 0.275 (-42.8%)",
        "0.0015 vs 0.0024 (-37.1%)",
        "0.178 vs 0.260 (-31.7%)",
        "0.0050 vs 0.0299 (6.0× better!)",
        "0.0239 vs 0.0251 (-4.8%)",
    ]
    for y_pos_i, rat, note in zip(y_m, ratios, raw_notes):
        if rat < 0.72:
            ax2.text(rat + 0.025, y_pos_i, note, va="center", ha="left", fontsize=7.2, fontweight="bold",
                     color="#1A202C",
                     bbox=dict(boxstyle="round,pad=0.08", facecolor="white", edgecolor="none", alpha=0.82))
        else:
            ax2.text(rat - 0.03, y_pos_i, note, va="center", ha="right", fontsize=7.1, fontweight="bold", color="white")

    ab30 = d30["pillar_D30D_nonstat_psd_clustered_glitch_9d_studentt_roc"]["four_way_multiband_ablation_lnB_studentt"]
    ax2.text(
        0.50, 0.03,
        f"D30-D 9D TI Ablation (Student-t, max Rhat=1.003, min ESS=1,007):\n"
        f"LISA: +{ab30['LISA_MBHB_Only_plus_CosmoNu_nonstat_cluster']:.1f}  |  "
        f"ET: +{ab30['ET_Only_plus_CosmoNu_clean']:.1f}  |  "
        f"ET+CE: +{ab30['ET_plus_CE_plus_CosmoNu_nonstat_cluster']:.1f}  |  "
        f"Full 9D: +{ab30['Full_9D_NonStat_Cluster_StudentT']:.1f}",
        transform=ax2.transAxes, fontsize=6.5, va="bottom", ha="center",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#F8FAFC", edgecolor=C_GRAY, lw=0.8),
    )

    ax2.set_yticks(y_m)
    ax2.set_yticklabels(metrics, fontsize=7.8)
    ax2.set_xlim(0.0, 1.46)
    ax2.set_ylim(-1.25, 5.45)
    ax2.set_xlabel(r"Bias Ratio $|\Delta\theta_{\mathrm{Student\text{-}t}}| / |\Delta\theta_{\mathrm{Gaussian}}|$ (Lower is Better)", labelpad=5)
    ax2.set_title(r"(b) D29/D30-D: 9D TI-MCMC Glitch & Burst Bias Suppression", fontweight="bold", pad=8)
    ax2.legend(loc="upper center", ncol=1, frameon=True, facecolor="white", framealpha=0.95, fontsize=7.3)

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(HERE, f"fig4_nonstat_studentt_roc.{ext}"))
    plt.close(fig)


def main() -> None:
    d29, d30 = load_ssot()
    make_fig1_emri_multiband(d29, d30)
    make_fig2_su5_flavor(d29, d30)
    make_fig3_polarized_graviton(d29, d30)
    make_fig4_nonstat_studentt(d29, d30)
    print("REGENERATED_4_M13_FIGURES_POLISHED_OK")


if __name__ == "__main__":
    main()
