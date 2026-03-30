# Paper A — Full Simulation Audit Report

**Generated:** 2026-03-30 19:38:42  
**Script:** `run_full_audit.py`  
**Monte Carlo shots:** 5,000,000  

---

## 1. Base Parameters

| Parameter | Symbol | Value | Unit |
|-----------|--------|-------|------|
| Bath temperature | $T$ | 10.0 | mK |
| Resonator frequency | $\nu_r$ | 7.0 | GHz |
| Pointer photon number | $\bar{n}$ | 1.0 | — |
| Heat capacity | $C$ | 1e-18 | J/K |
| Thermal conductance | $G$ | 1e-12 | W/K |
| Cavity quality factor | $Q_{\mathrm{cav}}$ | 5e+07 | — |
| Coupler isolation | — | 40 | dB |
| NEP | — | 60 | zW/$\sqrt{\mathrm{Hz}}$ |
| Calorimetric resolution | $\varepsilon$ | 0.32 | zJ |
| Conservative shot noise | $\sigma_Q$ | 0.60 | zJ |
| Reversal window | $\tau_{\mathrm{rev}}$ | 100 | ns |
| Pair repetition rate | $f_{\mathrm{rep}}$ | 1e+05 | pairs/s |
| Capture efficiency | — | 0.998 | — |
| QP heating (mitigated) | $\delta Q_{\mathrm{qp}}$ | 1e-06 | zJ |
| SNR target | — | 10 | — |

## 2. Derived Energy Scales

| Quantity | Value | Unit | Paper ref |
|---------|-------|------|-----------|
| $k_BT \ln 2$ | 9.5699e-05 | zJ | Sec 8.1 |
| $h\nu$ (7 GHz) | 4.6382e-03 | zJ | Sec 8.1 |
| $\bar{n} h\nu$ | 4.6382e-03 | zJ | Sec 8.1 |
| $h\nu / k_BT\ln 2$ | 48.5 | — | Sec 8.1 |
| $\tau_{\mathrm{th}}$ | 1.00 | us | Sec 6 |
| $\Delta T$ (Landauer) | 95.7 | nK | Sec 6 |
| $\Delta T$ (photon) | 4.64 | uK | Sec 6 |

## 3. Leakage Budget

| Source | Value (zJ) | Fraction of $\Delta Q_{\mathrm{target}}$ |
|--------|-----------|----------------------------------------|
| Cavity photon decay | 4.08e-07 | 0.43% |
| Coupler isolation | 4.64e-07 | 0.48% |
| Quasiparticle | 1.00e-06 | 1.04% |
| Transfer leakage | 9.28e-06 | 9.69% |
| **TOTAL** | **1.11e-05** | **11.65%** |
| Requirement (< 15%) | 1.44e-05 | 15.00% |

Leakage requirement: **PASS**

## 4. Sensitivity Analysis

| Scenario | $\Delta Q$ | $\sigma_Q$ | $N_{\mathrm{pairs}}$ | $t_{\mathrm{int}}$ |
|----------|-----------|-----------|----------------------|----------------------|
| Quantum-scale | 4.64e-03 zJ | 0.32 zJ | 9.52e+05 | 9.5 s |
| Landauer (opt) | 9.57e-05 zJ | 0.32 zJ | 2.24e+09 | 6.2 hours |
| Landauer (cons) | 9.57e-05 zJ | 0.60 zJ | 7.86e+09 | 21.8 hours |

## 5. Temperature Table (reproducing Table I)

$\sigma_Q = 0.6$ zJ, SNR = 10, $f_{\mathrm{rep}} = 10^5$ pairs/s

| $T$ (mK) | $k_BT\ln 2$ (zJ) | $N_{\mathrm{pairs}}$ | $t_{\mathrm{int}}$ |
|----------|------------------|----------------------|----------------------|
| 10 | 9.57e-05 | 7.86e+09 | 21.8 hours |
| 50 | 4.78e-04 | 3.14e+08 | 52 min |
| 100 | 9.57e-04 | 7.86e+07 | 13 min |

## 6. Fidelity Requirements

Condition: $(1 - \mathcal{F}) \times Q_{\mathrm{pointer}} \ll k_BT\ln 2$

| $\bar{n}$ | $Q_{\mathrm{pointer}}$ (zJ) | $\mathcal{F}_{\mathrm{required}}$ | Paper value |
|-----------|-------------------------|--------------------------------|-------------|
| 1 | 4.6382e-03 | 0.9794 | ~0.98 |
| 10 | 4.6382e-02 | 0.9979 | ~0.998 |

## 7. Control Predictions

### Control 1: Ground-State Baseline
- $I(X;Y) = 0.000$ bits
- $\Delta Q = 4.6271e-03$ zJ (nonzero: pointer absorption baseline)
- Bound: 0.0000e+00 zJ
- Residual: 4.6271e-03 zJ
- Bound satisfied: True

### Control 2: Measurement-Strength Scaling
- $\bar{n}$ swept from 0.01 to 5.00
- $I(X;Y)$ range: [0.0091, 0.9908] bits
- All operating points satisfy bound: **True**
- Minimum residual: 3.44e-05 zJ
- Interpretation: reduced-model support for pointwise bound consistency across the sweep; not a near-floor Landauer validation.

### Control 3: Reversal-Delay Timing Proxy
- Heuristic proxy $\tau_c = 11.37$ $\mu$s
- Recovery fidelity at 100 ns: 0.9999
- Reduced-model note: this is a timing proxy for reversibility loss, not a direct computation of the manuscript's calorimetric $t_Q$ marker.

### Control 4: Prior Variation
- Symmetric readout: all satisfy bound = **True**
- Asymmetric readout: all satisfy bound = **True**

## 8. Monte Carlo Support

| Metric | $\sigma_Q = 0.32$ zJ | $\sigma_Q = 0.60$ zJ |
|--------|---------------------|---------------------|
| $N$ shots | 5,000,000 | 5,000,000 |
| $\langle\Delta Q\rangle$ (zJ) | 5.1467e-03 | 4.9127e-03 |
| Expected (zJ) | 4.6271e-03 | 4.6271e-03 |
| $\sigma_{\mathrm{shot}}$ (zJ) | 4.5249e-01 | 8.4803e-01 |
| stderr (zJ) | 2.0236e-04 | 3.7925e-04 |
| SNR (measured) | 25.4 | 13.0 |
| SNR (analytic) | 22.9 | 12.2 |
| Ratio | 1.1124 | 1.0623 |
| Bound satisfied | True | True |

## 9. Consistency Report

Covered numerical checks and physical invariants only; a clean table here does not prove full manuscript parity.

**61 covered checks passed, 0 flagged issues**

| # | Status | Check |
|---|--------|-------|
| 1 | PASS | kBT_ln2 [zJ] |
| 2 | PASS | E_photon [zJ] |
| 3 | PASS | hv / kBT_ln2 |
| 4 | PASS | tau_th [us] |
| 5 | PASS | DeltaT_Landauer [nK] |
| 6 | PASS | tau_cav [ms] |
| 7 | PASS | frac_loss_cav |
| 8 | PASS | delta_Q_cav [zJ] |
| 9 | PASS | delta_Q_coupler [zJ] |
| 10 | PASS | delta_Q_transfer [zJ] |
| 11 | PASS | delta_Q_leak_total [zJ] |
| 12 | PASS | Leakage < 0.15 * DeltaQ_target |
| 13 | PASS | N_quantum (sigma=0.32) |
| 14 | PASS | N_landauer (sigma=0.32) |
| 15 | PASS | N_landauer (sigma=0.6) |
| 16 | PASS | Table T=10mK: kBTln2 [zJ] |
| 17 | PASS | Table T=10mK: N_pairs |
| 18 | PASS | Table T=50mK: kBTln2 [zJ] |
| 19 | PASS | Table T=50mK: N_pairs |
| 20 | PASS | Table T=100mK: kBTln2 [zJ] |
| 21 | PASS | Table T=100mK: N_pairs |
| 22 | PASS | F_required (n=1) |
| 23 | PASS | F_required (n=10) |
| 24 | PASS | Pointer energy (single-photon) [zJ] |
| 25 | PASS | Crosstalk < DeltaQ_target |
| 26 | PASS | Abstract N range covers computed values |
| 27 | PASS | DeltaQ_signal >> DeltaQ_bound (quantum regime) |
| 28 | PASS | t_quantum [s] |
| 29 | PASS | t_Landauer_opt [hours] |
| 30 | PASS | t_Landauer_cons [hours] |
| 31 | PASS | f_cutoff (tau=1us) [kHz] |
| 32 | PASS | f_cutoff (tau=30us) [kHz] |
| 33 | PASS | CMRR [dB] |
| 34 | PASS | delta_Q_xt [zJ] |
| 35 | PASS | kappa_OFF/2pi [Hz] |
| 36 | PASS | QuTiP tau_c [us] |
| 37 | PASS | QuTiP tau_c margin |
| 38 | PASS | QuTiP Q_bath [zJ] |
| 39 | PASS | QuTiP qubit entropy within [0,1] bit |
| 40 | PASS | QuTiP C_rel within [0,1] bit |
| 41 | PASS | QuTiP S_q(t=0) [bits] |
| 42 | PASS | QuTiP hv/kBTln2 energy ratio |
| 43 | PASS | QuTiP bound-satisfaction ratio |
| 44 | PASS | QuTiP Landauer bound satisfied |
| 45 | PASS | QuTiP F(100ns) > 0.99 |
| 46 | PASS | QuTiP tau_c grid convergence (under 3%) |
| 47 | PASS | n_th at 100mK |
| 48 | PASS | n_th at 50mK |
| 49 | PASS | DeltaT_Landauer rounded [nK] |
| 50 | PASS | Q_cal [zJ] |
| 51 | PASS | kBT_ln2 [J] |
| 52 | PASS | E_photon [J] |
| 53 | PASS | sigma_Q_opt [J] |
| 54 | PASS | Q_pointer (n=10) [zJ] |
| 55 | PASS | Coupler 30dB degradation factor |
| 56 | PASS | P1 lock-in modulation [W] |
| 57 | PASS | 30us bolometer multiplier |
| 58 | PASS | Crosstalk (n=10) < DeltaQ_target |
| 59 | PASS | ON 99% decay within 0.5 us |
| 60 | PASS | F(100ns) photon-loss analytical > 0.999 |
| 61 | PASS | Landauer integration at 30us: days to weeks |

## 10. Generated Figures

### fig1_energy_scales.png

![fig1_energy_scales.png](fig1_energy_scales.png)

Energy scale hierarchy comparing Landauer floor, leakage, pointer energy, and detector noise at T = 10 mK.

### fig2_leakage_budget.png

![fig2_leakage_budget.png](fig2_leakage_budget.png)

OFF-branch leakage budget breakdown (pie chart) and comparison to the 15% requirement (bar chart).

### fig3_control2_measurement_strength.png

![fig3_control2_measurement_strength.png](fig3_control2_measurement_strength.png)

Control 2: ΔQ and I(X;Y) vs pointer photon number n̄ in the reduced model, supporting pointwise bound consistency across the sweep.

### fig4_control3_reversal_delay.png

![fig4_control3_reversal_delay.png](fig4_control3_reversal_delay.png)

Control 3: ΔQ and recovery fidelity vs reversal delay τ_d in a heuristic timing-proxy model; this is not a direct t_Q extraction.

### fig5_control4_prior_variation.png

![fig5_control4_prior_variation.png](fig5_control4_prior_variation.png)

Control 4: ΔQ vs preparation prior p(1) for symmetric and asymmetric readout models.

### fig6_temperature_scaling.png

![fig6_temperature_scaling.png](fig6_temperature_scaling.png)

Required shot count and integration time vs bath temperature.

### fig7_monte_carlo.png

![fig7_monte_carlo.png](fig7_monte_carlo.png)

Monte Carlo support (5,000,000 shots) showing ΔQ histograms are consistent with the analytic Gaussian model.

### fig8_thermal_response.png

![fig8_thermal_response.png](fig8_thermal_response.png)

Calorimeter impulse response ΔT(t) for photon, Landauer, and leakage energy scales.

### fig9_information_theory.png

![fig9_information_theory.png](fig9_information_theory.png)

Information-theoretic quantities: binary entropy, readout error probability, and mutual information vs n̄.

---
*End of audit report.*