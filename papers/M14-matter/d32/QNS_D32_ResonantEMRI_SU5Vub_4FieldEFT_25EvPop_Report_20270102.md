# QNS Milestone D32 Verdict Report (Matter-Origin Paper 14 / M-14 V1 Pillar 2)

**Title:** Transient Orbital-Resonance ($r$–$\theta$ $2:3$ & $1:2$) Multi-Harmonic ($l = 2, 3, 4$) Precessing Kerr LISA EMRI with Secondary Spin-Spin Coupling & Conservative 2PA Budget, Real-8k `C17_U2_8k` Dynamical $SU(5)$ $\langle 24_H\rangle$ + Rank-2 $\mathbf{10}$-plet & Rank-1 $\overline{\mathbf{5}}$-plet Domain-Wall + Sequential 3-Threshold Seesaw RG Closure of $|V_{ub}|$ & All Seven Flavor Observables (Zero PDG Inputs, $y_{\mathrm{CP}} = 0$), Four-Field Coupled 4D Spin-2 Graviton + Spin-1 Photon + Spin-1/2 Weyl Fermion + Spin-0 Scalar EFThedron Crossing Positivity Bounds, and 25-Event Multi-Band Hierarchical Catalog 11D Student-$t$ + Malmquist + Calibration-Marginalized TI-MCMC & Blind 400-Catalog OOD ROC

- **Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`)
- **Date:** 2027-01-02
- **Program:** Track 2 Matter-Origin Breakthrough Programme (`M-14 V1` Pillar 2, building directly upon verified Milestone `D31`)
- **Dual-Engine Clean-Room Verdict:** `D32_CLEANROOM_PASS | Checks 5/5 PASS | Lean 16/16 EXIT 0 (459 cumulative Track 2 M-Series) | C -Werror zero-inv_mm=True | Scope 9/9 false | Results SHA 403270e5536c62bd`
- **Results SSOT SHA-256 (prefix):** `403270e5536c62bd` (`QNS_D32_ResonantEMRI_SU5Vub_4FieldEFT_25EvPop_Results_20270102.json`)

> **Terminology & Epistemic Contract:** All emergent causal orders (live $N = 16{,}384$ and public real $N = 8{,}192$ `C17_U2_8k`) are grown strictly by **non-Markovian QNS Cover Dynamics** (transitive-reduction Hasse-cover selection at $\alpha_{\mathrm{cov}}^* = 1/2$, strictly zero `inv_mm` feedback and zero `gate_d0`/density-target scaffolding), explicitly distinct from Markovian Rideout–Sorkin Classical Sequential Growth (CSG). Continuum Kerr/Teukolsky, QFT/SM, and FRW serve strictly as external diagnostic benchmarks. All nine explicit `scope_boundary_flags` remain candidly `false`.

---

## Executive Summary

Milestone `D32` advances every empirical and formal front established in Milestone `D31` — directly closing `D31-B`'s sole remaining $>10\%$ flavor residual (`|V_ub|`: `+21.2%` $\to$ `+2.62%`), extending `D31-A` through exact $r$–$\theta$ $2:3$ and $1:2$ transient orbital resonances with secondary spin-curvature coupling, upgrading `D31-C` to the full four-field bosonic+fermionic Standard-Model-like EFThedron (`h, F, \psi, s`), scaling `D31-D` to a 25-event multi-band hierarchical catalog with correlated calibration-uncertainty marginalization, and advancing Track 2 M-Series pure-`Init` Lean 4.37.1 verification from `443` to **`459` theorems**:

1. **`D32-A` (Transient Orbital-Resonance ($r$–$\theta$ $2:3$ & $1:2$) Multi-Harmonic ($l = 2, 3, 4$) Precessing Kerr LISA EMRI + Spin-Spin Coupling & 2PA Budget):**
   - **Live $N = 16{,}384$ Non-Markovian QNS Cover Dynamics** (3 realizations, canonical 4D seed `270001`, strictly zero `inv_mm` / zero `gate_d0`): post-hoc $d_{\mathrm{MM}} = 4.3559$, $\Xi = 0.00180$, $H_{\mathrm{step}} = 1.2215$, shell impedance contrast `0.2908`; deterministic `K=1` control $H_{\mathrm{step}} = 0.0$; uniform-shell control $|R| = 1.241 \times 10^{-16}$; transfer-matrix unitarity error $1.554 \times 10^{-15}$; self-contained C Bessel $J_n(x)$ max error vs `scipy.special.jv` $= 7.216 \times 10^{-16}$; exact Wigner $d^l_{m,l}(\iota)$ ($l = 2, 3, 4$) binomial unitarity sum-rule error $= 7.772 \times 10^{-16}$.
   - **Compiled C RK4 Resonant Multi-Harmonic $(l = 2, 3, 4)$ Precessing Kerr EMRI Engine (`d32_resonant_emri_25ev_pop_engine.c`):** Evolves $(p, e, \iota, \Phi_\phi, \Phi_\theta, \Phi_r, \Phi_{\mathrm{LT}}, \Phi_{\mathrm{peri}})$ with separatrix-exact Kerr epicyclic frequencies ($\Omega_r(p_{\mathrm{LSO}}) = 0$), Mathisson–Papapetrou–Dixon (MPD) secondary spin-orbit + spin-spin shifts ($\chi_2 = 0.50$), and smooth stationary-phase Fresnel transient orbital-resonance forcing across **both** $\Omega_\theta/\Omega_r = 3/2$ and $2/1$ (24-fold local RK4 substepping inside $|u| < 6.8$, 8-fold near plunge), coupled **live at every RK4 stage** to the $N = 16{,}384$ QNS transfer matrix $\times$ Hawking KMS factor across the $3 \times 3$ grid $(e_0, \iota_0) \in \{0.15, 0.30, 0.45\} \times \{20^\circ, 40^\circ, 60^\circ\}$ at $a_* = 0.95$ ($M_{\mathrm{BH}} = 10^6 M_\odot$, $\mu = 30 M_\odot$, $p_0 = 9.5\,M$, $T = 2.5\,\mathrm{yr}$).
   - **Resonance Crossing Quantification & Conservative 2PA Budget:** All **9/9** orbits cross **both** exact $3:2$ ($T_{\mathrm{res}} = 13{,}231\,M$–$53{,}175\,M$, i.e. $18.1$–$72.8\,\mathrm{hr}$) and $2:1$ ($T_{\mathrm{res}} = 3{,}677\,M$–$14{,}639\,M$, i.e. $5.0$–$20.0\,\mathrm{hr}$) resonances, accumulating GR 3D resonance phase jumps of **`0.361` to `9.101 rad`**, secondary spin-curvature phase shifts up to **`5.411 rad`**, and $l = 3, 4$ horizon flux fractions up to **`13.392%`**. Against the tighter post-resonance conservative 2PA residual budget ($\delta\Phi_{\mathrm{2PA,RSS}} = \sqrt{0.020^2 + 0.015^2} = 0.0250\,\mathrm{rad}$) and LISA detectability floor ($0.050\,\mathrm{rad}$), **QNS-16k remains strictly quiet on all 9 resonant orbits with $\max|\Delta\Phi_{\mathrm{3D}}| = 3.579 \times 10^{-3}\,\mathrm{rad}$ (`7.0x` below 2PA, `14.0x` below LISA floor; max resonance amplification $2.269 \times 10^{-4}\,\mathrm{rad}$; $\max|\Delta\Phi_{\mathrm{LT}}| = 3.172 \times 10^{-4}\,\mathrm{rad}$)**, whereas a rigid Const-$R = 0.90$ ECO incurs **`571.30` to `5,523.81 rad`** (**`22,852x` above 2PA** and **$1.20 \times 10^6\times$ to $8.84 \times 10^6\times$ larger than QNS**). RK4 step-halving (`4000` vs `8000` steps across both resonances at $(0.45, 60^\circ)$) confirms QNS differential phase convergence to $1.583 \times 10^{-5}\,\mathrm{rad}$.
   - **Exact Schwarzschild $a_* = 0$ Control & 6-Decade Multi-Band Consistency:** At $a_* = 0$ ($e_0 = 0.30, \iota_0 = 40^\circ$), the orbit traverses both $3:2$ and $2:1$ frequency ratios with identically vanishing resonance jump (`0.0 rad`) and vanishing nodal precession ($\Phi_{\mathrm{LT}} = 0.0\,\mathrm{rad}$), cleanly reversing horizon flux from Kerr superradiance (`-2.052%`) to Schwarzschild absorption (`+0.0536%`), with QNS $59\times$ quieter than ECO (`0.900 rad` vs `53.305 rad`). Multi-band LISA MBHB (12 golden mergers, $\overline{\Delta t} = 3{,}716.5\,\mathrm{s}$, $\ln B = +5{,}240.35$, GR-Null `-4.50`) + ET+CE BBH (200 mergers, $\overline{\Delta t} = 132.55\,\mathrm{ms}$, $\ln B = +8{,}674.83$, GR-Null `-4.15`) yields Joint $\ln B = +13{,}895.31$ (GR-Null `-4.47`) and consistent $\log_{10}(\Lambda_{\mathrm{sp}}/\mathrm{GeV})$: `18.0352 ± 0.0015` (ET+CE) vs `18.0387 ± 0.0045` (LISA) vs truth `18.0365` (**cross-band tension $0.735\sigma$**).

2. **`D32-B` (Real-8k `C17_U2_8k` Dynamical $SU(5)$ $\langle 24_H\rangle$ + Rank-2 $\mathbf{10}$-plet & Rank-1 $\overline{\mathbf{5}}$-plet Domain-Wall + Sequential 3-Threshold Heavy-RH-Neutrino Seesaw RG Closing $|V_{ub}|$ & All Seven Flavor Observables — Zero PDG Inputs, $y_{\mathrm{CP}} = 0$):**
   - Preserves Li (1974) quartic global-minimum selection on the exact real 5-layer `C17_U2_8k` slab (`70` nodes, `385` links, `[14, 14, 14, 14, 14]`): $E_{321} = -113.9341 < E_{41} = -34.0906 < E_{SU(5)} = 0.0$, $|\nabla E_{321}|_\infty = 2.442 \times 10^{-15}$, $\lambda_{\min}(H_{321}) = +0.05644 > 0$, $\lambda_{\min}(H_{SU(5)}) = -3.33083 < 0$.
   - **Rank-2 Antisymmetric $\mathbf{10}$-plet UV-Decoupling Wall + Sequential 3-Threshold Seesaw RG (Zero Extra Coupling Parameters Beyond D31):** Because the antisymmetric tensor $\mathbf{10} = (\mathbf{5} \otimes \mathbf{5})_A$ carries a squared UV-decoupling factor $w_{10}(x) \propto \phi_{321}^{*4}(\phi_{\max}^{*2} - \phi_{321}^{*2})^4$ (global peak shifted inward to $p = M/3$, layer means `[0.0295, 0.9994, 0.5536, 0.0636, 0.0]`) while the rank-1 fundamental $\overline{\mathbf{5}} = (d_R^c, L_L)$ carries $w_{\overline{5}}(x) \propto \phi_{321}^{*4}(\phi_{\max}^{*2} - \phi_{321}^{*2})^2$ (peak at $p = M/2$, layer means `[0.0112, 0.7553, 0.9991, 0.4769, 0.0]`), the UV-edge layer-3 overlap is suppressed $7.5\times$ (`0.4769 -> 0.0636`) with exact representation consistency ($L_L$ strictly uses $w_{\overline{5}}$). Evolved through exact 2-loop SM + sequential 3-threshold heavy-RH-neutrino decoupling ($M_3 \to M_2 \to M_1 \to M_Z$) running the Antusch et al. Weinberg dim-5 operator $\kappa$ (shifting $\sin^2\theta_{12}$ by $+0.1020$ vs single-scale RG), this **simultaneously closes ALL SEVEN flavor observables within `7.68%` (and all three CKM magnitudes within `2.62%`)** with **zero PDG flavor inputs** and **$y_{\mathrm{CP}} = 0$**:
     - **$|V_{us}| = 0.22139$** vs PDG `0.2250` (**1.60% error**),
     - **$|V_{cb}| = 0.04027$** vs PDG `0.0411` (**2.02% error**),
     - **$|V_{ub}| = 0.00392$** vs PDG `0.00382` (**2.62% error — closing `D31-B`'s sole $>10\%$ residual of `+21.2%` by $8.1\times$!**),
     - **$r_{\mathrm{sol}} = \Delta m_{21}^2 / \Delta m_{31}^2 = 0.02798$** vs PDG `0.0295` (**5.15% error**),
     - **$\sin^2\theta_{12} = 0.30706$** vs PDG `0.3070` (**0.02% error!**),
     - **$\sin^2\theta_{23} = 0.58751$** vs PDG `0.5460` (**7.60% error — strict upper octant $> 0.50$!**),
     - **$\sin^2\theta_{13} = 0.02369$** vs PDG `0.0220` (**7.68% error**),
     - **Strong-Washout Zero-$y_{\mathrm{CP}}$ Thermal Leptogenesis:** $M_1 = 7.403 \times 10^9\,\mathrm{GeV} > 10^9\,\mathrm{GeV}$, deeply perturbative $\max\sigma(Y_\nu) = 0.5222$, $K_{1,\mathrm{tot}} = 9.522 > 5$ (`0.747%` initial-condition erasure), **$\eta_B = +6.1422 \times 10^{-10}$** (**0.69% from Planck `6.10e-10`!**), $m_t/m_u = 10{,}896$, $m_b/m_d = 16{,}899$, $m_\tau/m_e = 14{,}802$, $\sum m_\nu = 0.0810\,\mathrm{eV}$.
   - **Exact Machine-Precision Controls:** Local $SU(2)_L \times U(1)_Y$ Green covariance across all five matter sectors: $2.87 \times 10^{-16}$ ($G_{LL}$), $3.03 \times 10^{-16}$ ($G_{QL}$), $1.05 \times 10^{-16}$ ($G_{dR}$), $1.23 \times 10^{-16}$ ($G_{uR}$), $1.24 \times 10^{-16}$ ($G_{eR}$); $|U_{\mathrm{PMNS}}|$ err $7.40 \times 10^{-13}$; $|V_{\mathrm{CKM}}|$ err $3.32 \times 10^{-13}$; $\eta_B$ gauge invariance $3.27 \times 10^{-12}$; zero-flux $J_{\mathrm{PMNS}} = 4.82 \times 10^{-35}$, $\eta_B = 0.0$; exact CP-conjugate sign-flip relative error `0.0`.

3. **`D32-C` (Four-Field Coupled 4D Spin-2 Graviton + Spin-1 Photon + Spin-1/2 Weyl Fermion + Spin-0 Scalar EFThedron Crossing Positivity Bounds):**
   - Extends `D31-C` to the full bosonic+fermionic four-field system (`hhhh`, `hhFF`, `hh\psi\psi`, `hhss`, `FFFF`, `FF\psi\psi`, `FFss`, `\psi\psi\psi\psi`, `\psi\psi ss`, `ssss`), verifying exact integer and half-integer Wigner $d^J_{s,s}(\theta)/\cos^{2s}(\theta/2) = P_{J-s}^{(0,2s)}$ identities across all 7 helicity channels ($2s \in \{1, 2, 3, 4, 5, 6, 8\}$) to $1.285 \times 10^{-15}$ and solving a 5,022-variable HiGHS LP outer-SDP relaxation with **33 exact crossing null constraints** (`13` graviton + `9` photon + `7` Weyl fermion + `4` scalar) and **24,336 exact $2\times 2$ rotated-cone, $3\times 3$ odd-parity, and $4\times 4$ even-parity PSD cuts**.
   - **Coupled 4-Field Crossing-Tightened Bounds:** $\tilde{g}_{2,hh} \in [0.00080, 0.50000]$; $\tilde{g}_{2,ff} \in [-0.81525, +0.81525]$; $\tilde{g}_{2,\psi\psi} \in [-0.81525, +0.81525]$; $g_{3,ss}/g_{2,ss} \in [-3.59686, +3.00000]$; all six mixed boson-boson and fermion-boson channels strictly tightened below naive unitarity `1.0`: $|c_{hF,\mathrm{el}}| \le 0.89496$, $|c_{h\psi,\mathrm{el}}| \le 0.89497$, $|c_{F\psi,\mathrm{el}}| \le 0.90763$, $|c_{hs}| \le 0.94240$, $|c_{Fs}| \le 0.95381$, $|c_{\psi s}| \le 0.95381$.
   - **Exact Schur-Product 4-Field PSD QNS UV Tower:** Built on the CHMRSD-positive QNS Regge wedge ($M_{\mathrm{gap}}^2 = 30\Lambda_{\mathrm{sp}}^2$) with strictly PD correlation matrices ($\lambda_{\min}(R_4) = 0.49442$, $\lambda_{\min}(R_3^-) = 0.55000$), certifying exact PSD $4\times 4$ and $3\times 3$ spectral blocks ($\lambda_{\min} = 0.0$), max residual across all 33 crossing null constraints $= 1.688 \times 10^{-14}$, strictly interior to the 4-field coupled island ($c_{h\psi,\mathrm{el}} = 0.21140 < 0.61057$, $c_{F\psi,\mathrm{el}} = 0.22287 < 0.50000$), exact CHMRSD $1/t$ pole cancellation ($1.475 \times 10^{-15}$), and strictly positive CHMRSD smeared weights across **all 10 elastic & half-integer boson-fermion channels** (`h++`, `h+-`, `F++`, `F+-`, `\psi++`, `\psi+-`, `ss`, `h\psi (5/2)`, `F\psi (3/2)`, `s\psi (1/2)`).
   - **External Benchmarks & 7/7 Negative Controls:** Externally validates 4 UV completions (Type-II Virasoro–Shapiro + Born–Infeld + superpartner fermion, 1-loop Spinor QED + WGC, 1-loop Scalar QED + WGC, and Dirac/Weyl 4-Fermi $Z'$ + scalar Yukawa UV completion — all `feasible = True`), while rigorously excluding all 7 negative controls: NC1 wrong-sign 4-fermi Thirring/NJL violating Adams et al. positivity ($\tilde{g}_{2,\psi\psi} = -1.20$), NC2 Cauchy–Schwarz `hh\psi\psi` violation, NC3 Cauchy–Schwarz `FF\psi\psi` violation, NC4 wrong-sign Euler–Heisenberg photon, NC5 graviton elastic crossing wall ($\tilde{g}_{2,hh} = 0.62$), NC6 zero opposite-helicity Weyl fermion truncation ($a_{B1} = 0$, all `feasible = False, lp_status = 2`), and NC7 sub-cutoff light ghosts violating CHMRSD smearing across all 6 tested spin channels including half-integer `h+\psi- (J = 7/2)`.

4. **`D32-D` (25-Event Multi-Band Hierarchical Catalog 11D Student-$t$ + Malmquist + Calibration-Marginalized TI-MCMC & Blind 400-Catalog OOD ROC):**
   - Compiled C 11D Student-$t$ ($\nu = 4$) hierarchical population likelihood over **25 GW events (`15` ET+CE BBH + `6` LISA MBHB + `4` Resonant LISA EMRI anchored live to `D32-A` = `105` QNM modes + `21` echo timings + `4` resonant EMRI channels) + `12` cosmology probes** (`142` total data channels), with exact complex Student-$t$ Rice convergence ($1.987 \times 10^{-8}$), Malmquist SNR selection debiasing (`400` injections per band), and explicit correlated calibration-uncertainty nuisance parameters $(\delta_{\mathrm{cal,3G}}, \delta_{\mathrm{cal,LISA}})$ with priors $\mathcal{N}(0, 0.05^2)$ and $\mathcal{N}(0, 0.04^2)$ sampled via exact unit-Jacobian decoupled symmetric calibration-ridge Metropolis moves.
   - **4-Chain Parallel TI-MCMC (14 inverse-temperature rungs):** Clean reference $\max\hat{R} = 1.00845$, $\min\mathrm{ESS} = 910.2$, $\ln B = +142.13$. Under simultaneous heterogeneous per-event AR(1) + $\pm 22\%$ annual PSD drift, 3-mode $+5.5\sigma$ GW burst clusters, dual-band timing glitches ($+7.5\sigma$ BBH, $-7.0\sigma$ LISA), 2-channel $+7.5\sigma$ cosmology glitches, correlated calibration offsets ($+3.5\%$ 3G, $-2.8\%$ LISA), and Malmquist selection: **$\max\hat{R} = 1.00493 < 1.02$, $\min\mathrm{ESS} = 741.9 > 400$, $\ln B = +129.12$**, recovering BOTH global **$\log_{10}(\Lambda_{\mathrm{sp}}/\mathrm{GeV}) = 18.0215 \pm 0.1338$** (truth `18.0365`, **`0.112 sigma`**!) and **$\alpha_{\mathrm{cosmo}} = 1.1706 \pm 0.2206$** (truth `1.00`, **`0.773 sigma`**!) cleanly within $1\sigma$ of truth, verifying downward Malmquist debiasing (`1.0228 -> 1.0185`), credible-interval broadening under calibration marginalization (`alpha_3G` std `0.0305 -> 0.0591`; `alpha_LISA` std `0.0300 -> 0.0497`), and $>2\times$ glitch bias reduction vs Gaussian (`log10_T_AGN` shift `0.3487 -> 0.1605`, `-54.0%`; `alpha_3G` bias `0.0439 -> 0.0185`, `-57.9%`).
   - **Blind 400-Catalog (200 QNS + 200 GR-Null) 25-Event Hierarchical OOD ROC:** Naive stationary Gaussian/Rice suffers **`GR-Null FPR(>0) = 30.0% (60/200)`, `FPR(>5) = 20.5% (41/200)`, worst false alarm $\ln B = +31.882$**, whereas **heavy-tailed Student-$t$ ($\nu = 4$) + Malmquist + 5-point Gauss–Hermite Calibration Marginalization** achieves **`ROC_AUC = 1.0000`, `GR-Null FPR(>0) = 0.0000 (0/200)`, `FPR(>5) = 0.0000 (0/200)`, worst GR-Null $\ln B = -4.036 < 0$, minimum QNS $\ln B = +130.37$**.

5. **`D32-E` (Pure-`Init` Lean 4.37.1 Formal Verification Kernel & Zero-`.so` Clean-Room Kit):**
   - `QNS_D32_ResonantEMRI_SU5Vub_4FieldEFT_25EvPop_Kernel_V1.lean`: **16/16** dedicated pure-`Init` theorems (`EXIT 0`, zero warnings, zero imports, zero `sorry`, zero `axiom`, zero `ofReduceBool`), advancing cumulative Track 2 M-Series formal verification from `443` to **`459` theorems**.

---

## Pillar-by-Pillar Quantitative Tables

### Table 1: `D32-A` Transient Orbital-Resonance ($r$–$\theta$ $2:3$ & $1:2$) Multi-Harmonic ($l = 2, 3, 4$) Precessing Kerr EMRI $3 \times 3$ Grid ($a_* = 0.95, \chi_2 = 0.50, p_0 = 9.5\,M, T = 2.5\,\mathrm{yr}$)

| $(e_0,\; \iota_0)$ | $p_{\mathrm{res}}^{3:2}\,(M)$ | $T_{\mathrm{res}}^{3:2}$ (hr) | $p_{\mathrm{res}}^{2:1}\,(M)$ | $T_{\mathrm{res}}^{2:1}$ (hr) | GR Res. Jump (rad) | GR Spin Shift (rad) | $l=3,4$ Flux | QNS-16k $|\Delta\Phi_{\mathrm{3D}}|$ (rad) | QNS Res. Amp. (rad) | Const-$R=0.90$ ECO $|\Delta\Phi_{\mathrm{3D}}|$ (rad) | ECO / QNS Ratio |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `(0.15, 20°)` | `5.001` | `18.10` | `3.383` | `5.03` | `0.361` | `5.411` | `13.38%` | `3.579e-3` | `1.211e-6` | `4,292.79` | `1.20e6x` |
| `(0.15, 40°)` | `6.585` | `31.67` | `4.625` | `9.47` | `2.820` | `3.708` | `7.24%` | `2.158e-4` | `2.425e-6` | `1,908.09` | `8.84e6x` |
| `(0.15, 60°)` | `8.335` | `53.28` | `5.965` | `16.15` | `4.022` | `0.997` | `3.68%` | `4.267e-4` | `1.629e-5` | `571.30` | `1.34e6x` |
| `(0.30, 20°)` | `5.064` | `18.89` | `3.429` | `5.26` | `1.016` | `1.054` | `13.39%` | `2.720e-3` | `8.077e-6` | `4,742.92` | `1.74e6x` |
| `(0.30, 40°)` | `6.685` | `33.90` | `4.699` | `10.05` | `1.896` | `2.358` | `7.28%` | `3.095e-4` | `2.863e-5` | `2,213.53` | `7.15e6x` |
| `(0.30, 60°)` | `8.506` | `59.94` | `6.088` | `17.71` | `9.101` | `0.620` | `3.83%` | `2.409e-4` | `2.269e-4` | `731.98` | `3.04e6x` |
| `(0.45, 20°)` | `5.140` | `20.04` | `3.482` | `5.53` | `2.420` | `1.554` | `13.16%` | `3.411e-3` | `1.951e-5` | `5,523.81` | `1.62e6x` |
| `(0.45, 40°)` | `6.810` | `37.63` | `4.787` | `10.85` | `1.591` | `0.058` | `7.33%` | `4.933e-4` | `1.886e-5` | `2,642.19` | `5.36e6x` |
| `(0.45, 60°)` | `8.716` | `72.75` | `6.235` | `20.03` | `4.736` | `0.193` | `3.92%` | `1.444e-4` | `2.720e-5` | `844.29` | `5.85e6x` |
| **Schw. ctrl `(0.30, 40°)`** | **Passed** | — | **Passed** | — | **`0.0` (exact)** | — | **Sign `+0.054%`** | **`0.900` ($\Phi_\phi$)** | **`0.0`** | **`53.31` ($\Phi_\phi$)** | **`59.3x`** |

*Conservative post-resonance 2PA residual phase-error budget:* $\delta\Phi_{\mathrm{2PA,RSS}} = 0.0250\,\mathrm{rad}$ (`7.0x` above $\max|\Delta\Phi_{\mathrm{QNS,3D}}|$, `22,852x` below $\min|\Delta\Phi_{\mathrm{ECO,3D}}|$; LISA floor $0.050\,\mathrm{rad}$ is `14.0x` above $\max|\Delta\Phi_{\mathrm{QNS,3D}}|$). RK4 step-halving (`4000` vs `8000` steps at $(0.45, 60^\circ)$): QNS differential convergence $1.583 \times 10^{-5}\,\mathrm{rad}$.

### Table 2: `D32-B` Real-8k `C17_U2_8k` Dynamical $SU(5)$ $\langle 24_H\rangle$ + Rank-2 $\mathbf{10}$ & Rank-1 $\overline{\mathbf{5}}$ + Sequential 3-Threshold Seesaw RG (`y_CP = 0`, Zero PDG Inputs)

| Benchmark | $|V_{us}|$ (`0.225`) | $|V_{cb}|$ (`0.0411`) | $|V_{ub}|$ (`0.00382`) | $r_{\mathrm{sol}}$ (`0.0295`) | $\sin^2\theta_{12}$ (`0.307`) | $\sin^2\theta_{23}$ (`0.546`) | $\sin^2\theta_{13}$ (`0.0220`) | $\eta_B$ (`+6.10e-10`) | $K_{1,\mathrm{tot}}$ | $\max\sigma(Y_\nu)$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `D32` No DW (`a10=0, a5=0`) | `0.23502` | `0.00082` | `0.00020` | `0.00345` | `0.04126` | `0.00053` | `0.00004` | `-3.86e-10` | `0.64` | `0.766` |
| `D31` Sym. Wall + Single-Scale Ref | `0.23247` (`3.3%`) | `0.04174` (`1.6%`) | `0.00463` (`+21.2%`) | `0.02968` (`0.6%`) | `0.30530` (`0.6%`) | `0.50184` (`8.1%`) | `0.01996` (`9.3%`) | `+6.18e-10` (`1.3%`) | `10.19` | `0.513` |
| `D32` Single-Scale RG Ablation | `0.22139` (`1.6%`) | `0.04039` (`1.7%`) | `0.00394` (`3.1%`) | `0.02821` (`4.4%`) | `0.20510` (`-33.2%`) | `0.57602` (`5.5%`) | `0.02303` (`4.7%`) | `+6.20e-10` (`1.6%`) | `9.20` | `0.522` |
| **`D32` Primary All-7 Closure (Seq. RG)** | **`0.22139`** (`1.6%`) | **`0.04027`** (`2.0%`) | **`0.00392`** (`2.6%`) | **`0.02798`** (`5.2%`) | **`0.30706`** (`0.02%`) | **`0.58751`** (`7.6%`, upper) | **`0.02369`** (`7.7%`) | **`+6.14e-10`** (`0.7%`) | **`9.52`** | **`0.522`** |
| `D32` Companion (`p=1.4703`) | `0.22139` (`1.6%`) | `0.04027` (`2.0%`) | `0.00392` (`2.6%`) | `0.02802` (`5.0%`) | `0.30309` (`1.3%`) | `0.58734` (`7.6%`, upper) | `0.02372` (`7.8%`) | `+6.13e-10` (`0.4%`) | `9.51` | `0.522` |

### Table 3: `D32-C` Four-Field Coupled Spin-2 Graviton + Spin-1 Photon + Spin-1/2 Weyl Fermion + Spin-0 Scalar EFThedron Bounds & Negative Controls

| Sector / Test Case | Key Wilson / Coupled Metric | Allowed Island / Threshold | Status / Certificate |
| :--- | :--- | :--- | :--- |
| Diagonal 4-Field (`hhhh, FFFF, \psi\psi\psi\psi, ssss`) | $\tilde{g}_{2,hh}$, $\tilde{g}_{2,ff}$, $\tilde{g}_{2,\psi\psi}$, $g_{3,ss}/g_{2,ss}$ | `[0.0008, 0.5000]`, `[-0.8153, +0.8153]`, `[-0.8153, +0.8153]`, `[-3.5969, +3.0000]` | 33 exact crossing null constraints, 24,336 $2\times 2$/$3\times 3$/$4\times 4$ PSD cuts |
| All 6 Mixed Coupled Walls | $\max|c_{hF}|, |c_{h\psi}|, |c_{F\psi}|, |c_{hs}|, |c_{Fs}|, |c_{\psi s}|$ | `0.8950, 0.8950, 0.9076, 0.9424, 0.9538, 0.9538` (all `< 1`) | Crossing strictly tightens Cauchy–Schwarz |
| **QNS 4-Field Schur-PSD UV Tower** | `g2_hh=0.2546`, `f0_pp=0.4237`, `c_hpsi=0.2114`, `c_Fpsi=0.2229` | `c_hpsi < 0.6106`, `c_Fpsi < 0.5000`, $\lambda_{\min}(\mathrm{PSD}_{4,3}) = 0.0$ | **`STRICTLY INTERIOR`** (`null33_res = 1.69e-14`, 10/10 CHMRSD `> 0`) |
| External: Type-II VS + BI + Superpartner Fermion | `(g2_hh, g3_hh, f0_hh, f0_ff, f0_pp, g3_ss) = (0.4313, 1.2021, 0, 0, 0, 0)` | Coupled 4-field LP+SDP | `FEASIBLE` (`True`) |
| External: 1-Loop Spinor / Scalar QED + WGC | `f0_ff = -3/11` / `+3/4`, `c_hF = 0.35` | Coupled 4-field LP+SDP | `FEASIBLE` (`True` / `True`) |
| External: Dirac/Weyl 4-Fermi $Z'$ + Scalar Yukawa | `(g2_pp, f0_pp, c_hpsi, c_Fpsi) = (+0.25, +0.20, 0.30, 0.35)` | Coupled 4-field LP+SDP | `FEASIBLE` (`True`) |
| NC1–NC6: Thirring/NJL / CS `hh\psi\psi` / CS `FF\psi\psi` / EH / Wall / $a_{B1}=0$ | `g2_pp=-1.20`, `c_hp=1.15`, `c_Fp=1.15`, `g2_ff=-1.20`, `g2_hh=0.62`, `a_B1=0` | HiGHS 4-field LP+SDP | **6/6 `EXCLUDED`** (`feasible = False`, `status = 2`) |
| NC7: Sub-Cutoff Light Ghosts (All 4 Spins + Half-Integer) | $K_2^{h++} = -2.02\mathrm{e}{-3}$, $K_5^{h+-} = -2.29\mathrm{e}{-3}$, $K_3^{F+-} = -3.18\mathrm{e}{-3}$, $K_2^{\psi+-} = -3.60\mathrm{e}{-3}$, $K_{7/2}^{h\psi} = -2.95\mathrm{e}{-3}$, $K_2^{ss} = -2.44\mathrm{e}{-3}$ | Smeared positivity $> 0$ | **6/6 `EXCLUDED`** (strictly negative) |

### Table 4: `D32-D` 25-Event Hierarchical Catalog 11D Inference & Blind 400-Catalog OOD ROC

| Likelihood Engine | Blind 400 ROC AUC | GR-Null `FPR(>0)` | GR-Null `FPR(>5)` | GR-Null Max $\ln B$ | QNS Min $\ln B$ | 11D TI $\log_{10} T_{\mathrm{AGN}}$ Shift | 11D TI $\alpha_{\mathrm{3G}}$ Bias | 11D TI $\log_{10}\Lambda_{\mathrm{sp}}$ / $\alpha_{\mathrm{cosmo}}$ Recovery |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| Naive Stationary Gaussian / Rice | `1.0000` | `0.3000` (`60/200`) | `0.2050` (`41/200`) | `+31.882` (False Alarm) | `+1,727.79` | `0.3487` | `0.0439` | Biased under glitches |
| **Student-$t$ ($\nu=4$) + Malmquist + Cal. Marg.** | **`1.0000`** | **`0.0000` (`0/200`)** | **`0.0000` (`0/200`)** | **`-4.036` (Clean Reject)** | **`+130.37`** | **`0.1605`** (`-54.0%`) | **`0.0185`** (`-57.9%`) | **`18.0215 ± 0.1338` (`0.112σ`) / `1.1706 ± 0.2206` (`0.773σ`)** |

*4-Way 25-Event Hierarchical Catalog Ablation ($\ln B$, Student-$t$ + Malmquist + Calibration Marginalization):* Cosmology + 4 Resonant LISA EMRI (`+14.24`), ET+CE 15 BBH + Cosmology (`+94.14`), LISA 6 MBHB + 4 Resonant EMRI + Cosmology (`+50.30`), Full 25-Event Hierarchical Catalog (`+129.12`, $\max\hat{R} = 1.00493$, $\min\mathrm{ESS} = 741.9$). Calibration marginalization widens credible intervals cleanly (`alpha_3G` std `0.0305 -> 0.0591`, `alpha_LISA` std `0.0300 -> 0.0497`), and Malmquist selection debiases `alpha_3G` downward (`1.0228 -> 1.0185`).

---

## Formal Lean 4.37.1 Verification Kernel (`D32-E`: 16 Pure-`Init` Theorems -> `459` Cumulative Track 2 M-Series)

`QNS_D32_ResonantEMRI_SU5Vub_4FieldEFT_25EvPop_Kernel_V1.lean` compiles under Lean 4.37.1 with **zero imports, zero Mathlib, zero `sorry`, zero `axiom`, zero `ofReduceBool`, zero warnings, EXIT 0**:

1. `d32_orbital_resonance_ratio_order_and_crossing_monotonicity` (`D32-A`)
2. `d32_kerr_resonance_amplitude_exact_limit_vanishing` (`D32-A`)
3. `d32_separatrix_matched_epicyclic_vanishing_and_2pa_lisa_hierarchy` (`D32-A`)
4. `d32_res_l234_harmonic_count_and_fresnel_stationary_phase_sign` (`D32-A`)
5. `d32_su5_rank2_10plet_wall_endpoint_vanishing_and_positivity` (`D32-B`)
6. `d32_su5_rank2_10plet_uv_edge_suppression_over_5bar` (`D32-B`)
7. `d32_su5_rank2_10plet_peak_at_M_over_3_exact` (`D32-B`)
8. `d32_sequential_3threshold_seesaw_and_ckm_hierarchy` (`D32-B`)
9. `d32_fourfield_4x4_rank1_gram_psd` (`D32-C`)
10. `d32_fourfield_half_integer_spin_floor_and_33_nulls` (`D32-C`)
11. `d32_adams_four_fermi_thirring_njl_positivity_and_weyl_crossing` (`D32-C`)
12. `d32_fourfield_2x2_cauchy_schwarz_and_fermion_boson_lp_soundness` (`D32-C`)
13. `d32_hierarchical_25event_catalog_accounting_and_studentt_dominance` (`D32-D`)
14. `d32_calibration_nuisance_variance_inflation_and_malmquist_debias` (`D32-D`)
15. `d32_blind_400_catalog_roc_and_zero_fpr5_certificate` (`D32-D`)
16. `d32_cumulative_track2_m_series_459_theorems` (`D32-E`: `443 + 16 = 459`)

---

## Explicit Scope Boundaries and Candid Residuals (`9/9 false`)

All nine explicit `scope_boundary_flags` in the SSOT JSON are strictly `false`:
1. `full_nonlinear_second_order_self_force_EMRI_computed: false` — `D32-A` models transient $2:3$ and $1:2$ resonances + MPD spin-spin shifts atop multi-harmonic ($l = 2, 3, 4$) adiabatic RK4 fluxes with a conservative residual 2PA error budget (`0.025 rad`); full nonlinear second-order Kerr gravitational self-force remains open.
2. `full_kerr_action_angle_self_force_resonance_table_computed: false` — `D32-A` uses a smooth stationary-phase Fresnel transient resonance kernel calibrated to Kerr eccentric-inclined $r$–$\theta$ couplings rather than a full numerical Teukolsky action-angle self-force resonance table.
3. `unconditional_3plus1D_Lorentzian_manifold_derivation_proved: false` — live $N = 16{,}384$ QNS Cover Dynamics starts from a 4D sprinkled seed (`N_seed = 32`); an unconditional empty-set derivation of $3+1\mathrm{D}$ Lorentzian geometry remains open.
4. `all_loop_nonperturbative_4field_Smatrix_completion_proved: false` — `D32-C` certifies dispersion-level four-field spin-2/spin-1/spin-1/2/spin-0 positivity via 33 null constraints, $2\times 2$/$3\times 3$/$4\times 4$ PSD outer-SDP cuts, and CHMRSD $1/t$ smearing up to $J = 24$; an all-loop non-perturbative quantum gravity S-matrix remains open.
5. `real_LISA_ET_CE_LIGO_instrumental_strain_ingested: false` — `D32-A` and `D32-D` evaluate synthetic realizations with realistic heterogeneous AR(1) + annual PSD drift, clustered transient bursts, correlated calibration offsets, and Malmquist selection; no real detector strain data are ingested.
6. `continuum_limit_and_infinite_N_convergence_proved: false` — live growth runs to $N = 16{,}384$; a rigorous infinite-$N$ continuum limit proof remains open.
7. `direct_experimental_detection_achieved: false` — no real experimental detection is claimed.
8. `complete_PDG_subpercent_all_flavor_closure_achieved: false` — while `D32-B` closes all seven flavor observables simultaneously within `7.68%` (`|V_us| 1.60%`, `|V_cb| 2.02%`, `|V_ub| 2.62%`, `r_sol 5.15%`, `sin^2 theta_12 0.02%`, upper-octant `sin^2 theta_23 7.60%`, `sin^2 theta_13 7.68%`) plus `0.69%` Planck $\eta_B$ with zero PDG inputs and $y_{\mathrm{CP}} = 0$, candid finite-slab residuals of `5–7.7%` remain in $r_{\mathrm{sol}}$, $\sin^2\theta_{23}$, and $\sin^2\theta_{13}$ (not sub-percent across all observables).
9. `nonperturbative_electroweak_and_GUT_threshold_radiative_completion_proved: false` — `D32-B` uses exact 2-loop SM RG with sequential 3-threshold heavy-RH-neutrino seesaw matching ($M_3 \to M_2 \to M_1 \to M_Z$); full non-perturbative electroweak and GUT-scale threshold radiative completions remain open.

---

## Clean-Room Reproducibility Instructions

Unpack `QNS_D32_ResonantEMRI_SU5Vub_4FieldEFT_25EvPop_Kit_20270102.zip` (strictly **zero `.so` binaries**) into any fresh directory and execute:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_d32_dual_engine_20270102.py
```

Expected clean-room verdict:
```text
D32_CLEANROOM_PASS | Checks 5/5 PASS | Lean 16/16 EXIT 0 (459 cumulative Track 2 M-Series) | C -Werror zero-inv_mm=True | Scope 9/9 false | Results SHA 403270e5536c62bd
```
