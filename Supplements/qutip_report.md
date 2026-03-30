# QuTiP Lindblad Simulation Report

## Model Parameters

| Parameter | Value | Unit |
|-----------|-------|------|
| Resonator frequency | 7.0 | GHz |
| Dispersive shift chi/2pi | 2.0 | MHz |
| Pointer n_bar | 1.0 | photons |
| ON-branch kappa/2pi | 5.0 | MHz |
| OFF-branch Q_storage | 5e+07 | (dimensionless) |
| OFF-branch kappa/2pi | 140 | Hz |
| Bath temperature | 10 | mK |
| Thermal n_th | 2.57e-15 | photons |
| Qubit T1 | 50 | us |
| Qubit T2 | 50 | us |
| Fock truncation | 10 | levels |
| Photon energy hv | 4.6382e-03 | zJ |

## Key Results

### Heat to bath (ON branch)
- Q_bath(end) = **4.6382e-03 zJ**
- Pointer energy hv = 4.6382e-03 zJ
- k_BT ln 2 = 9.5699e-05 zJ
- I(X;Y) from model = **0.603 bits**
- Energy ratio Q/k_BT_ln2 = **48.5x**
- Bound-satisfaction ratio Q/(k_BT_ln2 * MI) = **80.4x**
- Landauer bound satisfied: **True**

### Qubit-marginal coherence (C_rel)
- C_rel(t=0) = 0.0133 bits
- C_rel(end) = 0.0238 bits
- Delta C_rel = -0.0106 bits
- **Note**: qubit-marginal C_rel is not monotonically decreasing
  in this entangled model (the qubit starts mixed after premeasurement).
  The coherence-based bound Q >= kBT ln2 * C_rel is not the appropriate
  test here; the Landauer bound Q >= kBT ln2 * I(X;Y) is the primary metric.

### Reversibility time tau_c (OFF branch)
- **tau_c = 7.8 us** (F < 0.9 criterion)
- Manuscript estimate: 8 to 15 us (baseline parameters)
- Margin over 100 ns reversal window: **78x**
- Storage cavity lifetime: 1137 us

## Interpretation

The ON branch deposits Q = 4.64e-03 zJ into the bath, 
which is 80x the Landauer floor. 
This is expected: in the deep-quantum regime (hv >> kBT ln2), 
the deposited energy is dominated by the pointer photon energy, not the 
near-floor Landauer minimum. This supports internal consistency of the 
model rather than isolating a close-to-saturation Landauer signal.

The OFF branch maintains reversal fidelity F > 0.9 for delays up to 
tau_c = 7.8 us, providing 78x margin 
over the 100 ns reversal window. 
This is consistent with the manuscript estimate of 8 to 15 us for baseline parameters.

## Qubit Entropy vs n_bar (Simplified-Bound Validity)

| n_bar | S_q(t=0) [bits] | S_q(end) [bits] | S_q(min) [bits] | Delta S_q | Simplified OK? |
|-------|-----------------|-----------------|-----------------|-----------|----------------|
| 0.01 | 0.080 | 0.296 | 0.073 | 0.2158 | NO |
| 0.05 | 0.276 | 0.402 | 0.240 | 0.1257 | NO |
| 0.10 | 0.439 | 0.506 | 0.384 | 0.0671 | NO |
| 0.20 | 0.646 | 0.655 | 0.579 | 0.0089 | NO |
| 0.30 | 0.770 | 0.754 | 0.705 | 0.0159 | NO |
| 0.50 | 0.900 | 0.872 | 0.850 | 0.0285 | NO |
| 0.70 | 0.956 | 0.930 | 0.922 | 0.0254 | YES |
| 1.00 | 0.987 | 0.970 | 0.970 | 0.0171 | YES |
| 2.00 | 1.000 | 0.993 | 0.993 | 0.0072 | YES |
| 5.00 | 1.000 | 0.993 | 0.993 | 0.0065 | YES |

**Threshold:** Simplified bound (Eq. 3) is valid for n_bar >= 0.70 (where S_q >= 0.9 bit throughout Stage 2).
For n_bar < 0.70, the full bound including Delta S_sys correction must be used.


## Thermal Photon Occupation vs Temperature

| T (mK) | n_th | Negligible? |
|--------|------|-------------|
| 10 | 2.57e-15 | Yes |
| 50 | 1.21e-03 | **No** |
| 100 | 3.60e-02 | **No** |
| 200 | 2.29e-01 | **No** |

For elevated-temperature operation (50-100 mK), n_th is no longer negligible and the heat formula Q_bath = hbar*omega_r*(n(0)-n(t)) must be corrected for thermal photon exchange.


## Model Assumptions

1. **Finite Fock space** (N=10): adequate for n_bar=1.
2. **Markovian bath**: Lindblad master equation (kappa << omega_r).
3. **Dispersive approximation**: chi << omega_r.
4. **Premeasurement state prepared directly**: no explicit drive simulation.
5. **Reversal = controlled displacement**: idealized; real protocol uses echo.
6. **Q_bath from photon counting**: Q = hbar*omega_r*(n(0)-n(t)).

## Figures

- `qutip_time_resolved.png`: ON-branch time-resolved observables
- `qutip_tau_c_extraction.png`: OFF-branch reversal fidelity and tau_c