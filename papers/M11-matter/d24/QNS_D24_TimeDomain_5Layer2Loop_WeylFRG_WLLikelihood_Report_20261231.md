# QNS Milestone D24 Technical Report (Matter-Origin Paper 11 / M-11 V1 Pillar 2)

**Date:** 2026-12-31  
**Author:** Nanjie Ma (ORCID: 0009-0002-4415-1209)  
**Verdict:** `D24_CLEANROOM_PASS` (`5/5` empirical checks PASS | `12/12` zero-import pure-`Init` Lean 4.37.1 theorems EXIT 0 — **`353`** cumulative Track 2 `M-Series` / **`527`** grand dual-track total | Live C `-Werror` zero-`inv_mm` $N = 4{,}096$ + 1+1D PDE PASS | `7/7` explicit `scope_boundary_flags: false` | `0` legacy jargon)  
**SSOT Results SHA-256:** `a9a5068e22532292ae32e474843c529037300966302925860ee42b35e0860529`

---

## 0. Terminology & Architectural Separation

All live emergent causal orders ($N = 4{,}096$ in Pillar `D24-A` and public $N = 8{,}192$ `C17_U2_8k` in Pillar `D24-B`) are generated strictly by **non-Markovian QNS Cover Dynamics** (transitive-reduction Hasse-cover selection at $\alpha_{\mathrm{cov}}^* = 1/2$, strictly zero `inv_mm` dimensional-inversion feedback and zero `rho_target` scaffolding), explicitly distinct from Markovian Causal Set Theory (CST) Rideout–Sorkin Classical Sequential Growth (CSG). External `MINK_4D_8k` and continuum Regge–Wheeler, Kerr, and Friedmann–Robertson–Walker (FRW) spacetimes serve strictly as independent external diagnostic benchmarks.

---

## 1. Pillar D24-A: Live Zero-`inv_mm` $N = 4{,}096$ Cover Dynamics, Explicit 1+1D Time-Domain RW/Kerr Echo PDE & 3G Matched-Filter Recovery

Upgrading `D23-A`'s frequency-domain KMS redshift bridge to explicit time-domain wave propagation and colored-noise 3G detector data analysis, we implemented a unified bit-parallel C engine ([`d24_timedomain_echo_wave_and_cover_4096.c`](file:///home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/qns_d24_timedomain_echoes_5layer_2loop_weyl_frg_wl_likelihood_20261231/d24_timedomain_echo_wave_and_cover_4096.c), compiled cleanly with `gcc -O3 -shared -fPIC -Wall -Wextra -Werror`, strictly zero `inv_mm` / zero `rho_target`). The engine executes three kernels directly in C:
1. **Live $N = 32 \to 4{,}096$ Non-Markovian Cover Dynamics:** `d_MM_posthoc_diag = 4.1237`, `Xi = 0.005857`, `mean_H_step = 0.29652`, 16-shell horizon `shell_impedance_contrast = 0.42064`, `zero_audit_token = 0.0`, `K_cand = 1` deterministic control `mean_H_step = 0.0`, and exact unitary layered transfer matrix (`max_transfer_unitarity_err = 6.661e-16`).
2. **Explicit 1+1D Leapfrog Time-Domain Echo PDE:** Solves $(\partial_t^2 - \partial_{r^*}^2 + V_{\mathrm{eff}}(r^*))\psi = 0$ on a tortoise grid with exact $\ell = 2$ Regge–Wheeler potential (or Kerr Pöschl–Teller effective angular-momentum barrier), exact outgoing Sommerfeld right boundary condition, and exact Mur partial-reflection left boundary condition:
   $$u^{n+1}_0 = u^{n}_1 + \frac{\mathrm{CFL} - \beta}{\mathrm{CFL} + \beta}\left(u^{n+1}_1 - u^{n}_0\right), \qquad \beta = \frac{1 - R_{\mathrm{wall}}}{1 + R_{\mathrm{wall}}},$$
   which reduces identically to an absorbing GR horizon at $R_{\mathrm{wall}} = 0$ ($\beta = 1$), a Neumann mirror at $R_{\mathrm{wall}} = +1$ ($\beta = 0$), and a Dirichlet mirror at $R_{\mathrm{wall}} = -1$ ($\beta \to \infty$).
3. **Time-Domain Linearity, Geometric Echo Progression & Colored-Noise 3G Matched Filter:**

| Regge–Wheeler PDE Control ($R_{\mathrm{wall}}$) | 1st Echo Peak $e_1$ | 2nd Echo Peak $e_2$ | $e_1 / R_{\mathrm{wall}}$ | $e_2 / e_1$ | $t_{\mathrm{echo},1}$ ($M$) | $\Delta t_{2-1}$ ($M$) |
|---|---:|---:|---:|---:|---:|---:|
| `GR Absorbing (R = 0.00)` | `4.822e-05` (RMS tail) | — | — | — | — | — |
| `R = 0.030` | `0.007812` | `4.100e-05` | **`0.260410`** | `0.00522` | `253.35` | `263.50` |
| `R = 0.100` | `0.026041` | `4.520e-04` | **`0.260406`** | `0.01735` | `253.35` | `263.55` |
| `R = 0.300` | `0.078118` | `4.063e-03` | **`0.260393`** | `0.05201` | `253.35` | `263.55` |

- **Machine-Clean PDE Linearity & Geometric Decay:** Across a $10\times$ span in $R_{\mathrm{wall}}$, $e_1 / R_{\mathrm{wall}}$ is constant to **`6.607e-05` (`0.0066%`)**, while $e_2 / e_1 = 0.1734\,R_{\mathrm{wall}}$ confirms exact secondary barrier transmission/reflection cavity decay with zero numerical boundary ringing (`GR_absorbing_echo1_window_rms = 4.822e-05`).
- **3G Colored-Noise Matched-Filter Injection-Recovery (ET-D / Cosmic Explorer / aLIGO PSD):**

| Kerr Benchmark | $a_*$ | $\tilde{\omega}_{\mathrm{sh}}$ | Live 4k $\|R_{\mathrm{micro}}\|$ ($\phi$, rad) | KMS Factor | $\|R_{\mathrm{bridge}}\|$ | LIGO KMS (Elastic Ctrl) | **ET KMS** | **CE KMS** | GR Null SNR | Noisy ET Lag Err | $90^\circ$ Phase Overlap | $5\%$ Delay Overlap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Schwarzschild` | $0.00$ | $1.49469$ | $0.47364$ (`+2.832`) | $0.009134$ | $0.004326$ | **`0.083σ`** (`9.138σ`) | `0.66σ` | `1.10σ` | `0.0122` | `4.479%` (`10.75M`) | `2.400e-17` | `0.3699` |
| `GW150914` | $0.67$ | $0.63832$ | $0.24174$ (`-0.950`) | $0.134612$ | $0.032541$ | **`0.364σ`** (`2.711σ`) | `2.91σ` | `4.85σ` | `0.0177` | `0.229%` (`0.55M`) | `2.328e-18` | `0.1365` |
| **`NearExt_a098`** | **$0.98$** | **$0.12593$** | **$0.14542$ (`-0.917`)** | **$0.673257$** | **$0.097905$** | **`1.039σ`** (`1.543σ`) | **`8.31σ`** | **`13.85σ`** | **`0.0357`** | **`0.000%` (`0.00M`)** | **`1.249e-17`** | **`0.0049`** |

- **Key Physical Takeaway:** In full time-domain colored-noise matched filtering, `Schwarzschild` remains strictly invisible to LIGO (`0.083σ` KMS vs `9.138σ` elastic-only no-KMS control), GR absorbing horizons produce zero false-positive echo (`0.0122–0.0357σ`), and `NearExt_a098` is cleanly detected at **`8.31σ` (ET)** and **`13.85σ` (CE)** with **`0.000%` time-delay recovery error** in noisy ET realizations (`noisy_ET_recovered_SNR = 15.77σ`), exact quadrature orthogonality (`1.249e-17` at $90^\circ$ Hilbert phase shift), and sharp template-delay specificity (`0.0049` overlap at $5\%$ lag mistuning).

---

## 2. Pillar D24-B: True 5-Layer Real-8k Causal-Depth Flavor Separation ($\Delta h = 1$ vs $\Delta h = 2$) & Full 2-Loop SM RG with Seesaw Threshold

Testing whether fermion mass hierarchies amplify purely from **discrete causal depth** ($\Delta h = 1 \to \Delta h = 2$) at **strictly fixed mediator parameters** $(\kappa_H = 1.5, \mu^2/\bar{\lambda} = 0.5)$ and **zero PDG inputs**, we extracted balanced 70-node 5-layer connected Hasse slabs (`[14, 14, 14, 14, 14]`) from real public $N = 8{,}192$ `C17_U2_8k` ($h_{\max} = 17$, `385` Hasse links) and external benchmark `MINK_4D_8k` ($h_{\max} = 7$, `367` Hasse links):

| Real 8k Poset (Role) | Gen. Placement | $m_u(3/1)$ | $m_d(3/1)$ | $m_e(3/1)$ | $V_{us}$ | $V_{cb}$ | $V_{ub}$ | CKM Corner | PMNS/CKM | $\|J_{\mathrm{CKM}}\|$ | Local $SU(2)_L\times U(1)_Y$ Err |
|---|---|---:|---:|---:|---:|---:|---:|:---:|---:|---:|---:|
| **`C17_U2_8k`** (QNS Cover) | $\Delta h = 1$ (`[2,1,0]`) | $2{,}841.49$ | $2{,}617.81$ | $2{,}976.00$ | $0.13973$ | $0.00124$ | $0.00045$ | **True** | $12.45\times$ | `6.785e-08` | `3.100e-13` |
| **`C17_U2_8k`** (QNS Cover) | **$\Delta h = 2$ (`[4,2,0]`)** | **$12{,}255.90$** | **$11{,}412.79$** | **$13{,}617.41$** | **$0.05618$** | **$0.00064$** | **$0.00015$** | **True** | **$45.99\times$** | **`2.756e-09`** | **`3.364e-12`** |
| `MINK_4D_8k` (Ext. Bench.) | $\Delta h = 1$ (`[2,1,0]`) | $7{,}055.56$ | $6{,}613.85$ | $7{,}737.87$ | $0.01412$ | $0.00059$ | $0.00053$ | True | $168.36\times$ | `4.015e-09` | `2.305e-12` |
| `MINK_4D_8k` (Ext. Bench.) | $\Delta h = 2$ (`[4,2,0]`) | $7{,}246.32$ | $7{,}044.21$ | $7{,}749.47$ | $0.01504$ | $0.00068$ | $0.00064$ | True | $16.37\times$ | `5.260e-09` | `2.371e-12` |

- **New Geometric Discovery (Deep Cover Posets vs Shallow Lightcones):** On `C17_U2_8k` ($h_{\max} = 17$), purely doubling the topological causal-layer separation (`[2,1,0] -> [4,2,0]`) with zero change in mediator couplings amplifies `m_u(3/1)` by **`4.31×`** (`2,841.5 -> 12,255.9`, `m_e(3/1) = 13,617.4`) and strengthens PMNS/CKM inversion from **`12.45×` to `45.99×`**, while maintaining exact local $SU(2)_L \times U(1)_Y$ gauge invariance (`3.364e-12`) and exact zero-flux (`|J_CKM| = 0.0`, `|J_PMNS| = 3.081e-33`) / equal-hypercharge (`-2.220e-15`) negative controls. By contrast, external shallow `MINK_4D_8k` ($h_{\max} = 7$) saturates at **`1.03×`** (`7,055.6 -> 7,246.3`) because long-range lightcone Hasse links shortcut across the 5-layer slab.
- **Full 2-Loop SM Complex Matrix RG with Explicit Seesaw Threshold ($M_1 = 4.543 \times 10^{12}\,\mathrm{GeV}$):**

| RG Configuration ($\Lambda_{\mathrm{sp}} \to M_1 \to M_Z$) | $[g_1, g_2, g_3, \lambda_H](M_Z)$ | $V_{us}$ Shift | $V_{cb}(M_Z/UV)$ | $V_{ub}(M_Z/UV)$ | $J(M_Z/UV)$ | $J / (V_{cb} V_{ub})$ | Max PMNS Shift |
|---|---|---:|---:|---:|---:|---:|---:|
| `KO6_NO_1loop` | `[0.46143, 0.65184, 1.21770, 0.21185]` | `0.0007%` | `0.85300` | `0.85317` | `0.72779` | `1.00004` | `0.0001°` |
| **`KO6_NO_2loop`** | **`[0.46055, 0.64856, 1.25534, 0.22876]`** | **`0.0007%`** | **`0.84470`** | **`0.84488`** | **`0.71370`** | **`1.00005`** | **`0.0001°`** |
| `Degenerate_IO_2loop_Control` | `[0.46057, 0.64857, 1.25527, 0.21756]` | `0.0007%` | `0.84824` | `0.84841` | `0.71969` | `1.00004` | **`1.2485°`** |

- Upgrading from 1-loop to full 2-loop SM matrix RGEs across the explicit Type-I seesaw threshold $M_1 = 4.543\times 10^{12}\,\mathrm{GeV}$ produces a clean, perturbative **`0.973%`** 2-loop shift on $|V_{cb}|$ (`0.8530 -> 0.8447`), preserves the exact Babu–Pendleton scaling law $J/(V_{cb}V_{ub}) = 1.00005$ and $V_{us}$ stability (`0.0007%`), and confirms minimal KO-6 Normal Ordering PMNS stability (`0.0001°`) versus a **`12,485×`** larger instability (`1.2485°`) in the degenerate Inverted Ordering 2-loop control.

---

## 3. Pillar D24-C: Coupled 4-Coupling Weyl$^2$ + $f(R)$ Litim-FRG Fixed Point (KO-6 Matter) & Spin-2 Ghost-Pole Audit vs $\Lambda_{\mathrm{sp}}$

Closing `D23-D`'s scalar-only $f(R)$ boundary by adding the transverse-traceless spin-2 Weyl-squared operator $\alpha_C C_{\mu\nu\rho\sigma}^2$, we solve the coupled 4-coupling Benedetti–Machado–Saueressig Litim-FRG system $(g_N, \lambda, \alpha_{R^2}, \alpha_{C^2})$ including exact universal 1-loop Weyl matter beta contributions $b_C^{\mathrm{tot}} = \frac{133}{10} + \frac{1}{120}(N_S + 6 N_D + 12 N_V)$:

| Matter Content $(N_S, N_D, N_V)$ | $b_C^{\mathrm{tot}}$ | Converged | Residual | $(g_N^*, \lambda^*, \alpha_{R^2}^*, \alpha_{C^2}^*)$ | Rel / Irrel | Critical Exponents $\mathrm{Re}(\theta_i)$ | $m_2 / M_{\mathrm{Pl}}$ | $m_2 / \Lambda_{\mathrm{sp}}$ | Ghost-Free $<\Lambda_{\mathrm{sp}}$ |
|---|---:|:---:|---:|---|:---:|---|---:|---:|:---:|
| `Bosonic_ND0` `(4,0,12)` | `14.5333` | **True** | `1.53e-16` | `(0.6598, 0.3498, +0.0142, +0.2215)` | **`2 / 2`** | `[1.251, 1.251, -1.257, -3.564]` | `1.503` | `3.364×` | **True** |
| **`QNS_KO6_SM+3nuR` `(4,24,12)`** | **`15.7333`** | **True** | **`2.20e-15`** | **`(2.8841, -1.6074, -0.0383, +0.0316)`** | **`2 / 2`** | **`[3.618, 1.450, -0.176, -0.913]`** | **`3.975`** | **`8.900×`** | **True** |
| `ExcessFermion_ND45` `(4,45,12)` | `16.7833` | **False** | `0.3231` | — (no NGFP) | — | — | — | — | — |
| `ExcessFermion_ND70` `(4,70,12)` | `18.0333` | **False** | `1.7270` | — ($\alpha_{C^2} < 0$) | — | — | `null` | `null` | **False** |

- **Double UV Predictivity & Spin-2 Ghost Decoupling Above $\Lambda_{\mathrm{sp}}$:** With the exact KO-6 spectrum ($N_S=4, N_D=24, N_V=12$), the coupled 4-coupling system hits a machine-precision NGFP (`residual = 2.197e-15`) with **all real critical exponents**, strictly **`2` UV-relevant** (`g_N*, lambda*`) and **`2` UV-irrelevant** (`R^2` and `C^2` both UV-predictive!). The spin-2 Stelle ghost-free threshold below the species scale is $\alpha_C < \alpha_C^{\mathrm{crit}} = M_{\mathrm{Pl}}^2 / (2\Lambda_{\mathrm{sp}}^2) = 2.5058$ ($\lambda_C > 0.199536$). KO-6 sits at $\alpha_C(\Lambda_{\mathrm{sp}}) = 0.03164 \implies m_2 = \mathbf{8.900\,\Lambda_{\mathrm{sp}}}$ (`3.975 M_Pl`), and even after 1-loop Weyl RG running to $M_{\mathrm{Pl}}$ ($\alpha_C(M_{\mathrm{Pl}}) = 0.11193$), the pole stays at $m_2 = \mathbf{4.732\,\Lambda_{\mathrm{sp}}}$ — strictly decoupled above the EFT cutoff $\Lambda_{\mathrm{sp}}$. Conversely, a light-ghost control ($\alpha_C = 5\times 10^5$) places the ghost at $m_2 = 2.435\times 10^{15}\,\mathrm{GeV} = 0.00224\,\Lambda_{\mathrm{sp}}$, violating sub-$\Lambda_{\mathrm{sp}}$ unitarity by **`446.7×`**, and excess-fermion controls (`N_D = 45, 70`) fail to converge to any viable NGFP.

---

## 4. Pillar D24-D: Nonlinear $P_{\mathrm{NL}}(k,z)$ (Takahashi-Halofit + BAHAMAS AGN), Limber $C_\ell^{\kappa\kappa}$ & 6-Probe Joint $\chi^2$ Likelihood

Upgrading `D23-C` to the full nonlinear weak-lensing angular power spectrum $C_\ell^{\kappa\kappa}$ via the exact Takahashi (2012) Halofit prescription (exact Eq. A4 spectral curvature $C_{\mathrm{curv}} = d_1^2 - d_2$, `halofit_nl_boost(k=1, z=0) = 6.075×` at $k_\sigma = 0.3717\,h\,\mathrm{Mpc}^{-1}$) combined with BAHAMAS $\log_{10} T_{\mathrm{AGN}} = 8.0$ baryonic feedback (`baryon_suppression(k=1, z=0) = 0.7579`) and Limber projection across $\ell \in [30, 2000]$:

| Cosmological Hypothesis | $C_{30}^{\kappa\kappa}$ Supp. | $C_{1000}^{\kappa\kappa}$ Supp. | $S_8^{\mathrm{CMB}}$ | $S_8^{\mathrm{CMBL}}$ | $S_8^{\mathrm{WL}}$ | $f_{\mathrm{gas}}/f_b$ | **Current 6-Probe $\chi^2$** | $\Delta\chi^2_{\mathrm{curr}}$ vs H2 | **Future SO+Rubin $\chi^2$** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `H1: QNS KO-6 DMO (No AGN)` | `0.00%` | `0.00%` | `0.832` | `0.8320` | `0.8320` | `0.95` | `38.75` | `+35.56` | `160.63` |
| **`H2: QNS KO-6 + BAHAMAS AGN 8.0`** | **`0.65%`** | **`21.85%`** | **`0.832`** | **`0.8278`** | **`0.7494`** | **`0.62`** | **`3.19`** | **`0.00`** | **`0.28`** |
| `H3: White-Noise CSG (tau=0 Ctrl)` | `0.65%` | `21.85%` | `0.832` | `0.8320` | `0.7494` | `0.62` | `31.88` | `+28.69` | `29.00` |
| `H4: Scale-Indep. ModGrav (mu=0.88)` | **`11.86%`** | `16.27%` | `0.832` | `0.7635` | `0.7635` | `0.95` | `26.61` | **`+23.42`** | **`77.95`** |

- **Sharp Scale-Dependent Multi-Probe Discrimination:** Because external baryonic AGN expulsion acts selectively inside nonlinear halos while leaving linear growth ($k < 0.1\,h\,\mathrm{Mpc}^{-1}$) untouched, `H2 (QNS KO-6 + BAHAMAS AGN)` suppresses $C_\ell^{\kappa\kappa}$ by only **`0.65%` at $\ell = 30$** (`S8_CMBL = 0.8278`) while suppressing nonlinear scales by **`21.85%` at $\ell = 1000$** (`S8_WL = 0.7494`, a **`33.6×`** nonlinear/linear selectivity ratio). By contrast, `H4 (Scale-Independent ModGrav, mu = 0.88)` drags down linear CMB lensing at $\ell = 30$ by **`11.86%`** (`S8_CMBL = 0.7635`) and keeps gas un-ejected ($f_{\mathrm{gas}}/f_b = 0.95$), suffering $\Delta\chi^2 = \mathbf{23.42}$ against current 6-probe data and projected **`8.81σ` exclusion** ($\Delta\chi^2 = 77.67$) under Simons Observatory + Rubin LSST. Meanwhile `H3 (White-Noise Markovian CSG, tau=0)` is penalized by $\Delta\chi^2 = \mathbf{28.69}$ via excessive ISW/cluster dispersion.

---

## 5. Formal Verification Kernel (Lean 4.37.1 — Advancing to `353` M-Series / `527` Grand Total)

[`QNS_D24_TimeDomain_5Layer2Loop_WeylFRG_WLLikelihood_Kernel_V1.lean`](file:///home/antigravity/qns_work/Submission_Package/05_Core_Source_Code/QNM_Breakthrough_Programme/qns_d24_timedomain_echoes_5layer_2loop_weyl_frg_wl_likelihood_20261231/QNS_D24_TimeDomain_5Layer2Loop_WeylFRG_WLLikelihood_Kernel_V1.lean) compiles with `EXIT 0` under Lean 4.37.1 using **zero imports (pure `Init`)**, zero `sorry`, zero `axiom`, and zero `Lean.ofReduceBool`, certifying **12 new theorems** (`341 + 12 = 353` Track 2 `M-Series`, `353 + 174 = 527` Grand Dual-Track Total):
1. `d24_mur_partial_reflection_bc_limits`
2. `d24_timedomain_echo_geometric_progression`
3. `d24_hilbert_quadrature_zero_overlap`
4. `d24_five_layer_double_hop_depth_identity`
5. `d24_local_gauge_hypercharge_and_2loop_bp_scaling`
6. `d24_universal_1loop_weyl_beta_ko6_exact`
7. `d24_coupled_4coupling_frg_predictive_counting`
8. `d24_spin2_stelle_ghost_free_species_bound`
9. `d24_takahashi_halofit_curvature_sign_identity`
10. `d24_scale_dependent_agn_vs_modgrav_separation`
11. `d24_multiprobe_joint_chi2_discrimination`
12. `d24_grand_527_theorems_and_scope_guard`

---

## 6. Explicit Scope Boundaries and Open Problems (`7/7` Strictly `false`)

All seven `scope_boundary_flags` in the SSOT JSON remain strictly `false`:
1. `unconditional_full_3p1d_nonlinear_bh_merger_simulation_from_cover_dynamics: false` — Pillar `D24-A` couples live $N = 4{,}096$ non-Markovian Cover Dynamics impedance with an explicit 1+1D time-domain Regge–Wheeler/Kerr echo PDE and 3G colored-noise matched filtering; full 3+1D nonlinear binary black-hole merger simulation from discrete Cover Dynamics remains open.
2. `unconditional_exact_pdg_22_flavor_parameters_zero_free_params: false` — Real 5-layer `C17_U2_8k` causal depth amplifies hierarchies to $>1.2\times 10^4$ at fixed mediator screening with zero PDG inputs and 2-loop seesaw-threshold RG consistency, but exact zero-parameter reproduction of all 22 PDG flavor observables remains open.
3. `unconditional_all_orders_lorentzian_weyl_ghost_freedom_proof: false` — Pillar `D24-C` proves spin-2 Stelle ghost decoupling ($m_2 = 8.90\,\Lambda_{\mathrm{sp}}$ at $\Lambda_{\mathrm{sp}}$, $4.73\,\Lambda_{\mathrm{sp}}$ at $M_{\mathrm{Pl}}$) within the 4-coupling Euclidean Litim-FRG + 1-loop Weyl truncation; a non-perturbative all-orders Lorentzian unitarity proof remains open.
4. `unconditional_microscopic_cover_dynamics_hydrodynamic_agn_derivation: false` — Pillar `D24-D` integrates Takahashi-Halofit with external BAHAMAS hydrodynamical AGN calibrations rather than deriving galactic AGN plasma outflows microscopically from Cover Dynamics.
5. `unconditional_s8_tension_full_resolution_claim: false` — The multi-probe $\chi^2 = 3.19$ corridor is a falsifiable consistency test of minimal QNS GR + external AGN feedback, not an unconditional claim that the $S_8$ tension is closed.
6. `unconditional_electroweak_hierarchy_problem_closed: false` — The bare ratio $v_{\mathrm{EW}}^2 / \Lambda_{\mathrm{sp}}^2 \sim 5\times 10^{-32}$ remains an open fine-tuning boundary.
7. `unconditional_n_to_infinity_continuum_4d_gr_closure: false` — Finite-$N$ ($N = 4{,}096\text{--}8{,}192$) non-Markovian Cover Dynamics orders verify emergent 4D causal geometry numerically, while an unconditional $N \to \infty$ continuum-limit theorem remains open.

---

## 7. Reproducibility Kit Manifest & Clean-Room Audit

The 7-file self-contained Reproducibility Kit (`QNS_D24_TimeDomain_5Layer2Loop_WeylFRG_WLLikelihood_Kit_20261231.zip`) contains:
1. `d24_timedomain_echo_wave_and_cover_4096.c`
2. `run_d24_timedomain_echoes_5layer_2loop_weyl_frg_wl_likelihood_20261231.py`
3. `QNS_D24_TimeDomain_5Layer2Loop_WeylFRG_WLLikelihood_Results_20261231.json`
4. `QNS_D24_TimeDomain_5Layer2Loop_WeylFRG_WLLikelihood_Kernel_V1.lean`
5. `verify_d24_dual_engine_20261231.py`
6. `QNS_D24_DualEngine_Audit_20261231.json`
7. `QNS_D24_TimeDomain_5Layer2Loop_WeylFRG_WLLikelihood_Report_20261231.md`

Independent clean-room verification command (executed from a blank `/tmp` extraction directory):
```bash
python3 -I -W error verify_d24_dual_engine_20261231.py
```
Expected verdict: `D24_CLEANROOM_PASS | Checks 5/5 PASS | Lean 12/12 EXIT 0 (353 cumulative M-Series / 527 total) | C -Werror zero-inv_mm=True | Scope 7/7 false | Results SHA a9a5068e22532292`.
