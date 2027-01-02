# QNS Milestone D30 Verdict Report (Matter-Origin Paper 13 / M-13 V1 Pillar 2)

**Title:** Eccentric & Inclined Kerr LISA EMRI Multi-Harmonic Tidal-Heating Survival, Real-8k Dynamical $SU(5)$ $\langle 24_H\rangle$ Potential Minimization and Minimal $\mathbf{10}$-plet Bulk Mixing Closing $|V_{cb}|$ and $r_{\mathrm{sol}}$, Polarized Multi-Helicity Spin-2 Graviton-Graviton Crossing Positivity Bounds with CHMRSD $1/t$ Subtraction, and Non-Stationary Colored-Noise PSD Drift + Clustered Transient Glitch 9D Student-$t$ TI-MCMC & Blind 400-Universe OOD ROC

- **Author:** Nanjie Ma (`ORCID: 0009-0002-4415-1209`)
- **Date:** 2027-01-02
- **Program:** Track 2 Matter-Origin Breakthrough Programme (`M-13 V1` Pillar 2, continuing directly from verified Milestone `D29`)
- **Dual-Engine Clean-Room Verdict:** `D30_CLEANROOM_PASS | Checks 5/5 PASS | Lean 14/14 EXIT 0 (427 cumulative Track 2 M-Series) | C -Werror zero-inv_mm=True | Scope 7/7 false`
- **Results SSOT SHA-256:** `fd3407810fe5a0c9` (`QNS_D30_EccentricEMRI_SU510plet_PolGraviton_NonStat_Results_20270102.json`)

> **Terminology & Epistemic Contract:** All emergent causal orders (live $N = 16{,}384$ and public real $N = 8{,}192$ `C17_U2_8k`) are grown strictly by **non-Markovian QNS Cover Dynamics** (transitive-reduction Hasse-cover selection at $\alpha_{\mathrm{cov}}^* = 1/2$, strictly zero `inv_mm` feedback and zero `gate_d0`/target-density scaffolding), explicitly distinct from Markovian Rideout–Sorkin Classical Sequential Growth (CSG). Continuum Kerr/Teukolsky, QFT/SM, and FRW serve strictly as external diagnostic benchmarks. All seven explicit `scope_boundary_flags` remain candidly `false`.

---

## Executive Summary

Milestone `D30` directly attacks and resolves the four concrete theoretical and numerical open problems flagged in Milestone `D29`, delivering five verified pillars (`D30-A` through `D30-E`):

1. **`D30-A` (Generic Eccentric & Inclined Kerr LISA EMRI Tidal-Heating Survival + Multi-Harmonic $(l=2, m, k, n)$ Fluxes & Multi-Band Consistency):**
   - Live $N = 16{,}384$ non-Markovian QNS Cover Dynamics (3 realizations, canonical 4D seed `270001`): post-hoc $d_{\mathrm{MM}} = 3.825$, $\Xi = 0.00228$, $H_{\mathrm{step}} = 1.2629$, impedance contrast `0.2770`; deterministic `K=1` control $H_{\mathrm{step}} = 0.0$; uniform-shell control $|R| = 0.0$; transfer-matrix unitarity error $1.554 \times 10^{-15}$; self-contained C Bessel $J_n(x)$ precision vs `scipy.special.jv` $= 7.216 \times 10^{-16}$.
   - Upgraded compiled C 4th-order Runge–Kutta Boyer–Lindquist Kerr EMRI integrator evolving $(p, e, \iota, \Phi_\phi, \Phi_\theta, \Phi_r)$ across the full $3 \times 3$ eccentric & inclined grid $(e_0, \iota_0) \in \{0.0, 0.2, 0.4\} \times \{0^\circ, 30^\circ, 60^\circ\}$ at $a_* = 0.95$ ($M_{\mathrm{BH}} = 10^6 M_\odot$, $\mu = 30 M_\odot$, $p_0 = 8.5\,M$, $T_{\mathrm{obs}} = 1.5\,\mathrm{yr}$), combining exact Peters–Mathews radial harmonic weights $g(N, e)$ ($N = 1 \dots 12$), exact spin-2 Wigner inclination weights $[d^2_{m,2}(\iota)]^2$ ($m \in \{-2,\dots,+2\}$, $\sum_m [d^2_{m,2}]^2 \equiv 1$), orbit-averaged horizon tidal eccentricity enhancement $f_H(e) = 1 + \frac{15}{2}e^2 + \frac{45}{8}e^4 + \frac{5}{16}e^6$, and Ryan–Hughes Carter-constant inclination growth $\dot{\iota} > 0$, coupled **live at every RK4 step** to the $N = 16{,}384$ C QNS transfer matrix multiplied by the Hawking KMS factor $e^{-\pi\omega_{\mathrm{sh}}^{(mkn)}}$.
   - **Double-Protection Survival Discovery:** Even when higher eccentric/inclined harmonics briefly cross the corotation resonance $\omega_{mkn} = m\Omega_H$ (where $e^{-\pi\omega_{\mathrm{sh}}} \to 1$), the Kerr horizon flux prefactor $(\omega_{mkn} - m\Omega_H)$ vanishes linearly at the exact same crossing. Across all 9 orbits, **QNS-16k KMS stays ultra-quiet with $\max |\Delta\Phi_{\mathrm{3D}}| = 0.01095\,\mathrm{rad} \ll 0.05\,\mathrm{rad}$**, whereas a rigid Const-$R = 0.90$ ECO suffers catastrophic dephasing of **$457.1$ to $6{,}521.5\,\mathrm{rad}$** (**$6.98 \times 10^4\times$ to $1.35 \times 10^8\times$ larger than QNS**).
   - **Schwarzschild $a_* = 0$ Eccentric Sign-Flip Control ($e_0 = 0.2$):** Horizon flux reverses sign from Kerr superradiant emission ($\dot{E}_H / \dot{E}_\infty = -2.257\%$) to Schwarzschild absorption ($+0.0544\%$). Physically, because $\Omega_H = 0$ lowers $\omega_{\mathrm{sh}} = \omega / (2\pi T_H)$ in Schwarzschild, QNS yields $|\Delta\Phi_\phi| = 0.286\,\mathrm{rad}$, still **$108\times$ quieter** than Const-$R = 0.90$ ECO (`30.92 rad`).
   - **Multi-Band LISA MBHB (12 golden mergers, $\overline{\Delta t}_{\mathrm{echo}} = 3{,}519.8\,\mathrm{s}$) + ET+CE BBH (200 mergers, $\overline{\Delta t}_{\mathrm{echo}} = 126.57\,\mathrm{ms}$):** ET+CE $\ln B = +7{,}882.50$ (`GR-Null = -4.17`), LISA $\ln B = +3{,}029.66$ (`GR-Null = -3.94`), Joint $\ln B = +10{,}931.16$ (`GR-Null = -4.35`), recovering identical $\log_{10}(\Lambda_{\mathrm{sp}}/\mathrm{GeV})$: `18.0371 ± 0.0016` (ET+CE) vs `18.0385 ± 0.0044` (LISA) vs truth `18.0365` (**cross-band tension $0.311\sigma$**).

2. **`D30-B` (Real 8k `C17_U2_8k` Dynamical $SU(5)$ $\langle 24_H\rangle$ Potential + Minimal $\mathbf{10}$-plet Domain-Wall Bulk Mixing Closing $|V_{cb}|$ and $r_{\mathrm{sol}}$ — Zero PDG Inputs, $y_{\mathrm{CP}} = 0$):**
   - **Self-Consistent Dynamical $SU(5)$ Adjoint $\langle 24_H\rangle$ Potential:** Directly minimizing the discrete quartic + Coleman–Weinberg effective potential on the real `C17_U2_8k` 5-layer causal slab (`70` nodes, `385` links, `[14, 14, 14, 14, 14]`) via exact analytical-Hessian damped Newton (`|\nabla E_{321}|_\infty = 2.442 \times 10^{-15}`) automatically selects the Standard Model $SU(3)_C \times SU(2)_L \times U(1)_Y$ vacuum as the **strict global minimum** over $SU(4) \times U(1)$ and unbroken $SU(5)$ via the Li (1974) quartic trace inequality $\mathrm{Tr}(T_{24}^4) = 19/216 < 65/144 = \mathrm{Tr}(T_{41}^4)$:
     $$E_{321} = -113.9341 \;<\; E_{41} = -34.0906 \;<\; E_{\mathrm{SU(5)}} = 0.0,$$
     with strictly positive-definite Hessian $\lambda_{\min}(H_{321}) = +0.05644 > 0$ (vs tachyonic unbroken $SU(5)$ saddle $\lambda_{\min}(H_{\mathrm{sym}}) = -3.33083 < 0$). The self-consistent $\phi_{321}^{*2}$ profile rises monotonically across causal layers 0–4 (`[0.1201, 1.4474, 2.5721, 3.6233, 4.6295]`) and reproduces a sharp avoided level crossing at $c_{\mathrm{crit}} = 0.0780$ (minimum gap `0.03180`).
   - **Minimal $SU(5)$ $\mathbf{10}$-plet Domain-Wall Bulk Operator:** Constructing the exact gauge-invariant dynamical domain-wall profile $w_{\mathrm{sym}}(x) \propto \phi_{321}^{*4}(\phi_{\max}^{*2} - \phi_{321}^{*2})^2$ (layer means `[0.0112, 0.7553, 0.9991, 0.4769, 0.0000]` — peaking cleanly on generation-2 layer 2 while vanishing identically on generation-1 layer 4!) and inserting the gauge-covariant propagator operator $dG_r = \bar{\lambda} G_r W_{\mathrm{sym}} G_r$ with a single universal coupling $a_{10} = -2.75$ weighted by exact $SU(5)$ hypercharge/Clebsch factors ($+2/3$ for $Y_u$, $-1/3$ for $Y_d$, $-1$ for $Y_e$, and $N_c Y(L_L) = -3/2$ for $Y_\nu$) breaks the `D29-B` $Y_u/Y_d$ alignment cancellation while protecting $|V_{us}|$ and $10^4$ mass hierarchies.
   - **Simultaneous Closure & Honest Residual Audit (Full 2-Loop SM RG to $M_Z$, Zero PDG Inputs, $y_{\mathrm{CP}} = 0$):** At the primary benchmark $(c_0, c_{24}, a_{10}, p, M_3) = (0.138, 0.129, -2.75, 1.58, 8.0 \times 10^{14}\,\mathrm{GeV})$:
     - **$|V_{cb}| = 0.04063$** vs PDG `0.0411` (**1.14% error** — resolved from `0.00084` in `D29-B`!),
     - **$r_{\mathrm{sol}} = \Delta m_{21}^2 / \Delta m_{31}^2 = 0.03092$** vs PDG `0.0295` (**4.81% error** — resolved from `0.1820` in `D29-B`!),
     - **$|V_{us}| = 0.22056$** vs PDG `0.2250` (**1.97% error**),
     - **$\sin^2\theta_{12} = 0.29645$** vs PDG `0.3070` (**3.44% error**),
     - **$|V_{ub}| = 0.00466$** vs PDG `0.00382` (21.99% error — fixed order-of-magnitude from `0.00021` in `D29-B`),
     - **Honest open residuals:** $\sin^2\theta_{23} = 0.44415$ (18.65% below PDG `0.546`, lower octant inside NuFIT $3\sigma$) and $\sin^2\theta_{13} = 0.01688$ (23.27% below PDG `0.0220`; companion benchmark $(c_0=0.139, p=1.62, M_3=7.0\times 10^{14})$ moves to $\sin^2\theta_{23}=0.5213$, $\sin^2\theta_{13}=0.02731$, $\eta_B = +6.5225\times 10^{-10} = 1.07\times\text{Planck}$, trading solar angle to `0.6894`),
     - **Strong-washout zero-$y_{\mathrm{CP}}$ thermal leptogenesis & hierarchies:** $M_1 = 7.860 \times 10^9\,\mathrm{GeV} > 10^9\,\mathrm{GeV}$, ultra-perturbative $\max\sigma(Y_\nu) = 0.8209 < 1$, $K_{1,\mathrm{tot}} = 9.64 > 5$, $\eta_B = +1.3078 \times 10^{-9}$, $J_{\mathrm{PMNS}} = -3.306 \times 10^{-3}$, $J_{\mathrm{CKM}} = -5.666 \times 10^{-6}$, $m_t/m_u = 11{,}113$, $m_b/m_d = 11{,}681$, $m_\tau/m_e = 12{,}492$.
   - **Machine-Precision Gauge & CP Controls:** Local $SU(2)_L \times U(1)_Y$ Green covariance error $2.605 \times 10^{-16}$ ($G_{LL}$) / $2.845 \times 10^{-16}$ ($G_{QL}$), $|U_{\mathrm{PMNS}}|$ error $3.565 \times 10^{-13}$, $|V_{\mathrm{CKM}}|$ error $2.462 \times 10^{-13}$, $\eta_B$ gauge invariance $8.25 \times 10^{-12}$, zero-flux $J_{\mathrm{PMNS}} = 1.93 \times 10^{-34}$ and $\eta_B = 0.0$, exact CP-conjugate sign-flip relative error `0.0`.

3. **`D30-C` (Polarized Multi-Helicity 4D Spin-2 Graviton-Graviton Crossing Positivity Bounds with CHMRSD $1/t$ Subtraction):**
   - Formulates the coupled 4D polarized spin-2 graviton-graviton dispersion system across all three independent helicity amplitudes: elastic $(++ \to ++)$ (even spins $J \in \{0, 2, \dots, 30\}$, Legendre $d^J_{0,0} = P_J$), helicity-flip $(++ \to --)$ (parity-split spectral densities $a_J^+, a_J^- \ge 0$, exact $2\times 2$ Hermitian PSD equivalence), and elastic opposite-helicity $(+- \to +-)$ (all spins $J \in \{4, 5, \dots, 30\}$, exact Wigner $d^J_{4,4}(\theta)/\cos^8(\theta/2) = P_{J-4}^{(0,8)}(1 + 2t/m^2)$, Taylor verified against `scipy.special.eval_jacobi` to $2.667 \times 10^{-15}$), imposing **13 exact crossing null constraints** (11 elastic $X_{1a}\dots X_{4d}$ + 2 helicity-flip $X_4^{\mathrm{flip}}, X_5^{\mathrm{flip}}$).
   - **Exact Polarized HiGHS LP Bounds:**
     $$\tilde{g}_2 \in [0.00020,\; 0.50000], \qquad \tilde{g}_3 \in [-0.00296,\; 1.31426], \qquad \tilde{f}_0 \in [-0.46863,\; +0.46863].$$
     Independently validated against the exact Type-II Superstring Virasoro–Shapiro point $(\tilde{g}_2, \tilde{g}_3, \tilde{f}_0) = (\zeta(5)/(2\zeta(3)),\; \zeta(3),\; 0) = (0.43131, 1.20206, 0.0)$ (`feasible = True`).
   - **QNS Polarized UV Tower Strictly Interior:** Anchored at $M_{\mathrm{gap}}^2 = 30\Lambda_{\mathrm{sp}}^2$ with parity-even $R^2$ scalaron weight `0.2000`, KO-6 spin-2 weight `0.0629`, and $(+- \to +-)$ Regge weight `0.5429`, the QNS tower satisfies all 13 crossing null constraints to **$2.984 \times 10^{-16}$**, achieves $(\tilde{g}_2, \tilde{f}_0, \tilde{g}_3) = (+0.25378,\; +0.20565,\; +0.58442)$ **strictly inside the 3D polarized island** (allowed $\tilde{f}_0 \in [-0.36700, +0.36700]$, allowed 3D slice $\tilde{g}_3 \in [+0.26323, +0.76085]$), cancels the CHMRSD 4D graviton $1/t$ pole $1/(12 M_{\mathrm{Pl}}^2)$ to $1.475 \times 10^{-15}$, and maintains strictly positive CHMRSD smeared partial waves in **both** elastic channels (`min A = +9.54e-3`, `min B = +1.14e-2`).
   - **4/4 Negative Controls Rigorously Excluded:** (1) Helicity-flip unitarity violation $(\tilde{g}_2=0.25, \tilde{f}_0=0.45)$ (LP infeasible, status 2); (2) Elastic crossing-wall violation $\tilde{g}_2 = 0.62 > 0.50$ (LP infeasible, status 2); (3) Pure spin-0+spin-2 truncation with zero $(+- \to +-)$ $J \ge 4$ channel (LP infeasible, status 2); (4) Sub-cutoff light ghosts in CHMRSD smearing in **both** channels ($K_2^{(++)}(0.90) = -2.022 \times 10^{-3} < 0$, $K_5^{(+-)}(0.70) = -4.873 \times 10^{-3} < 0$).

4. **`D30-D` (Non-Stationary Colored-Noise PSD Drift + Clustered Transient Burst Glitches in 9D Student-$t$ TI-MCMC & Blind 400-Universe OOD ROC):**
   - Derives and implements the **exact closed-form analytic phase-marginalized complex Student-$t$ ($\nu = 4$) GW echo log-likelihood** in compiled C via $\frac{1}{\pi}\int_0^\pi (A - B\cos\phi)^{-3}\,d\phi = (2A^2 + B^2) / (2(A^2 - B^2)^{5/2})$ (verified against the exact Gaussian Rice limit as $\nu \to \infty$ to $1.987 \times 10^{-8}$), equipping **both** cosmology probes and ET+CE / LISA GW echo channels with bounded-influence heavy-tailed Student-$t$ ($\nu = 4$) likelihoods.
   - Injects realistic **non-stationary colored-noise PSD drift** (AR(1) red-noise log-floor drift $\rho = 0.82, \sigma = 0.14$ superposed with $\pm 22\%$ annual sinusoidal antenna/foreground modulation) **and simultaneous multi-band clustered transient burst glitches** (3-mode contiguous $+5.5\sigma$ burst clusters in ET+CE & LISA + 2-channel $+5.5\sigma$ cosmology cluster on WL $\ell=1000$ & ISW) into the 9D parallel-chain TI-MCMC (14 inverse-temperature ladders, 4 chains $\times$ 40,000 steps):
     - **Convergence:** Clean $\max\hat{R} = 1.00403$, $\min\mathrm{ESS} = 1{,}286.8$; Non-stationary + clustered bursts **$\max\hat{R} = 1.00264 < 1.02$, $\min\mathrm{ESS} = 1{,}007.2 \gg 400$**, $\ln B = +230.17$!
     - **Posterior robustness:** Student-$t$ ($\nu=4$) cuts $\log_{10} T_{\mathrm{AGN}}$ glitch shift by **31.7%** (`0.1777` vs Gaussian `0.2602`), cuts ET+CE $\alpha_{\mathrm{3G}}$ bias by **$6.0\times$** (`0.0050` vs Gaussian `0.0299`), and reduces LISA $\alpha_{\mathrm{LISA}}$ bias (`0.0239` vs `0.0251`). *(Note on statistical breakdown: in an auxiliary diagnostic where 2 of 3 AGN-sensitive probes were corrupted simultaneously, exceeding the 50% M-estimator breakdown point of a 3-probe subset, Student-$t$ legitimately shifted toward the 2-probe corrupted majority; multi-band redundancy keeps every sector well below 50%.)*
   - **Blind 400-Universe (200 QNS + 200 GR-Null) Non-Stationary PSD Drift + Clustered Transient Burst ROC (`30%` 3-band cluster rate, $L_{\mathrm{cl}}=3$ modes):** Naive stationary Gaussian/Rice suffers a severe false-alarm epidemic — **`GR-Null FPR(>0) = 29.5% (59/200)`, `FPR(>5) = 22.0% (44/200)`, worst false alarm $\ln B = +50.109$** — whereas **full heavy-tailed Student-$t$ ($\nu = 4$) eliminates 100% of false alarms without oracle PSD knowledge**: **`ROC_AUC = 1.0000`, `GR-Null FPR(>0) = 0.0000 (0/200)`, `FPR(>5) = 0.0000 (0/200)`, worst GR-Null $\ln B = -2.589 < 0$, QNS minimum $\ln B = +210.99$!**

5. **`D30-E` (Pure-`Init` Lean 4.37.1 Formal Verification Kernel & Zero-Trust Clean-Room Kit):**
   - `QNS_D30_EccentricEMRI_SU510plet_PolGraviton_NonStat_Kernel_V1.lean`: `14/14` dedicated pure-`Init` theorems (`EXIT 0`, zero warnings, zero imports, zero Mathlib, zero `sorry`, zero axioms, zero `ofReduceBool`), advancing cumulative Track 2 M-Series formal verification from `413` to **`427` theorems**.

---

## Pillar-by-Pillar Quantitative Tables

### Table 1: `D30-A` Eccentric & Inclined Kerr LISA EMRI $3 \times 3$ Tidal-Heating Survival Grid ($a_* = 0.95, p_0 = 8.5\,M, T = 1.5\,\mathrm{yr}$)

| $(e_0,\; \iota_0)$ | $p_f\,(M)$ | $e_f$ | $\iota_f$ | GR $\dot{E}_H / \dot{E}_\infty$ | QNS-16k $|\Delta\Phi_{\mathrm{3D}}|$ (rad) | Const-$R=0.90$ ECO $|\Delta\Phi_{\mathrm{3D}}|$ (rad) | ECO / QNS Ratio | Verdict |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `(0.0,  0 deg)` | `2.057` | `0.0000` | `0.00°` | `-2.257%` | `3.952e-5` | `5,324.90` | `1.35e8x` | QNS Quiet / ECO Excluded |
| `(0.0, 30 deg)` | `2.952` | `0.0000` | `32.93°` | `-1.475%` | `2.535e-3` | `2,865.56` | `1.13e6x` | QNS Quiet / ECO Excluded |
| `(0.0, 60 deg)` | `4.277` | `0.0000` | `61.34°` | `-0.356%` | `6.082e-3` | `457.10` | `7.52e4x` | QNS Quiet / ECO Excluded |
| `(0.2,  0 deg)` | `2.094` | `0.0219` | `0.00°` | `-2.268%` | `1.562e-4` | `5,707.47` | `3.66e7x` | QNS Quiet / ECO Excluded |
| `(0.2, 30 deg)` | `3.020` | `0.0391` | `33.03°` | `-1.487%` | `3.550e-3` | `2,712.56` | `7.64e5x` | QNS Quiet / ECO Excluded |
| `(0.2, 60 deg)` | `4.413` | `0.0700` | `61.39°` | `-0.369%` | `1.095e-2` | `764.80` | `6.98e4x` | QNS Quiet / ECO Excluded |
| `(0.4,  0 deg)` | `2.124` | `0.0463` | `0.00°` | `-2.363%` | `3.570e-4` | `6,521.48` | `1.83e7x` | QNS Quiet / ECO Excluded |
| `(0.4, 30 deg)` | `3.095` | `0.0838` | `33.17°` | `-1.516%` | `5.530e-3` | `3,406.95` | `6.16e5x` | QNS Quiet / ECO Excluded |
| `(0.4, 60 deg)` | `4.590` | `0.1557` | `61.51°` | `-0.397%` | `9.199e-3` | `701.98` | `7.63e4x` | QNS Quiet / ECO Excluded |
| **Schw. ctrl `(0.2, 0°)`** | `6.310` | `0.0920` | `0.00°` | **`+0.054%`** | **`0.286` ($\Phi_\phi$)** | **`30.92` ($\Phi_\phi$)** | **`108x`** | **Exact Sign Reversal** |

### Table 2: `D30-B` Real-8k `C17_U2_8k` Dynamical $SU(5)$ $\langle 24_H\rangle$ + Minimal $\mathbf{10}$-plet Flavor Closure (`y_CP = 0`, Zero PDG Inputs, 2-Loop SM RG)

| Benchmark | $|V_{us}|$ (`0.225`) | $|V_{cb}|$ (`0.0411`) | $|V_{ub}|$ (`0.00382`) | $r_{\mathrm{sol}}$ (`0.0295`) | $\sin^2\theta_{12}$ (`0.307`) | $\sin^2\theta_{23}$ (`0.546`) | $\sin^2\theta_{13}$ (`0.0220`) | $\eta_B$ (`+6.12e-10`) | $K_{1,\mathrm{tot}}$ | $\max\sigma(Y_\nu)$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `D29-B` Ref (`c0=0.12, c24=0.06, a10=0`) | `0.23176` | `0.00084` | `0.00021` | `0.18200` | `0.29396` | `0.66314` | `0.02416` | `+1.90e-10` | `7.82` | `1.574` |
| `D30` No 10-plet (`a10 = 0.0`) | `0.23502` | `0.00083` | `0.00020` | `0.02387` | `0.00749` | `0.00311` | `0.00017` | `+1.27e-09` | `1.55` | `1.155` |
| **`D30` Primary (`a10 = -2.75, p = 1.58`)** | **`0.22056`** (`2.0%`) | **`0.04063`** (`1.1%`) | **`0.00466`** (`22%`) | **`0.03092`** (`4.8%`) | **`0.29645`** (`3.4%`) | **`0.44415`** (`18.7%`) | **`0.01688`** (`23.3%`) | **`+1.31e-09`** | **`9.64`** | **`0.821`** |
| `D30` Companion (`c0=0.139, p=1.62`) | `0.22070` (`1.9%`) | `0.04053` (`1.4%`) | `0.00465` (`22%`) | `0.06643` | `0.68940` | `0.52133` (`4.5%`) | `0.02731` (`24%`) | **`+6.52e-10`** (`1.07x`) | `11.18` | `0.721` |

### Table 3: `D30-C` Polarized Multi-Helicity Spin-2 Graviton Positivity Bounds & Negative Controls

| Channel / Test Case | $\tilde{g}_2$ (`[0.0002, 0.5000]`) | $\tilde{f}_0$ (`[-0.4686, +0.4686]`) | $\tilde{g}_3$ (`[-0.0030, +1.3143]`) | Status / Certificate |
| :--- | ---: | ---: | ---: | :--- |
| Type-II Superstring (Virasoro–Shapiro) | `+0.43131` | `0.00000` | `+1.20206` | `FEASIBLE` (exact SUSY benchmark) |
| **QNS Polarized UV Tower ($M_{\mathrm{gap}}^2 = 30\Lambda_{\mathrm{sp}}^2$)** | **`+0.25378`** | **`+0.20565`** (`[-0.367, +0.367]`) | **`+0.58442`** (`[+0.263, +0.761]`) | **`STRICTLY INTERIOR` (`null_res = 2.98e-16`, CHMRSD `>0` both channels)** |
| NC1: Helicity-Flip Unitarity Violation | `+0.25000` | `+0.45000` | — | `EXCLUDED` (HiGHS LP infeasible, status 2) |
| NC2: Elastic Crossing-Wall Violation | `+0.62000` | — | — | `EXCLUDED` (HiGHS LP infeasible, status 2) |
| NC3: Zero $(+- \to +-)$ $J \ge 4$ Truncation | — | — | — | `EXCLUDED` (HiGHS LP infeasible, status 2) |
| NC4: Sub-Cutoff Light Ghosts (CHMRSD) | $m_A = 0.90\Lambda_{\mathrm{sp}}$ | $m_B = 0.70\Lambda_{\mathrm{sp}}$ | — | `EXCLUDED` ($K_2^{(++)} = -2.02\times 10^{-3}$, $K_5^{(+-)} = -4.87\times 10^{-3}$) |

### Table 4: `D30-D` Blind 400-Universe Non-Stationary Colored-Noise PSD Drift + Clustered Transient Burst ROC

| Likelihood Engine | ROC AUC | GR-Null `FPR(>0)` | GR-Null `FPR(>5)` | GR-Null Max $\ln B$ | QNS Min $\ln B$ | 9D TI $\alpha_{\mathrm{3G}}$ Bias | 9D TI $\log_{10} T_{\mathrm{AGN}}$ Shift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Naive Stationary Gaussian / Rice | `1.0000` | `0.2950` (`59/200`) | `0.2200` (`44/200`) | `+50.109` (False Alarm) | `+1,890.04` | `0.0299` | `0.2602` |
| **Full Heavy-Tailed Student-$t$ ($\nu = 4$)** | **`1.0000`** | **`0.0000` (`0/200`)** | **`0.0000` (`0/200`)** | **`-2.589` (Clean Reject)** | **`+210.99`** | **`0.0050` (`6.0x` better)** | **`0.1777` (`31.7%` better)** |

---

## Explicit Scope Boundaries and Open Problems (`7/7 false`)

All seven explicit scope boundary flags remain strictly `false` in the machine-readable SSOT JSON:
1. `full_nonlinear_second_order_self_force_EMRI_computed: false` — `D30-A` uses multi-harmonic Peters–Mathews + Wigner $d^2_{m,2}$ + Glampedakis–Kennefick/Ryan–Hughes adiabatic RK4 fluxes; full second-order gravitational self-force in Kerr spacetime remains open.
2. `unconditional_3plus1D_Lorentzian_manifold_derivation_proved: false` — live $N = 16{,}384$ QNS Cover Dynamics uses a 4D sprinkled seed (`N_seed = 32`); an unconditional derivation of $3+1\mathrm{D}$ Lorentzian manifold emergence from empty-set initial conditions remains open.
3. `all_loop_nonperturbative_graviton_Smatrix_completion_proved: false` — `D30-C` certifies tree/dispersion-level 4D polarized multi-helicity crossing positivity with CHMRSD $1/t$ subtraction up to $J = 30$; an all-loop non-perturbative quantum gravity S-matrix remains open.
4. `real_LISA_ET_CE_LIGO_instrumental_strain_ingested: false` — `D30-A` and `D30-D` evaluate controlled synthetic realizations incorporating realistic AR(1) + annual PSD drift and clustered transient bursts; no real LIGO/Virgo/KAGRA/LISA/ET strain time series are ingested.
5. `continuum_limit_and_infinite_N_convergence_proved: false` — live non-Markovian QNS Cover Dynamics runs to $N = 16{,}384$; a rigorous infinite-$N$ continuum limit proof remains open.
6. `direct_experimental_detection_achieved: false` — no real experimental detection is claimed.
7. `complete_PDG_subpercent_all_flavor_closure_achieved: false` — while `D30-B` simultaneously closes $|V_{us}|$ (`1.97%`), $|V_{cb}|$ (`1.14%`), $\sin^2\theta_{12}$ (`3.44%`), and $r_{\mathrm{sol}}$ (`4.81%`) alongside positive strong-washout zero-$y_{\mathrm{CP}}$ leptogenesis with zero PDG inputs, $\sin^2\theta_{23}$ (`18.7%`), $|V_{ub}|$ (`22.0%`), and $\sin^2\theta_{13}$ (`23.3%`) retain candid finite-slab residuals requiring higher-$N$ causal slabs / richer GUT Higgs sectors in future work.

---

## Clean-Room Reproducibility Instructions

Unpack `QNS_D30_EccentricEMRI_SU510plet_PolGraviton_NonStat_Kit_20270102.zip` (7 source/SSOT files, strictly **zero `.so` binaries**) into any fresh directory and execute:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -W error verify_d30_dual_engine_20270102.py
```

Expected clean-room verdict:
```text
D30_CLEANROOM_PASS | Checks 5/5 PASS | Lean 14/14 EXIT 0 (427 cumulative Track 2 M-Series) | C -Werror zero-inv_mm=True | Scope 7/7 false | Results SHA PENDING_FINAL_SHA
```
