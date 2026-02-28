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
- Ratio Q/k_BT_ln2 = **48.5x**
- Landauer bound satisfied: **True**

### Qubit-marginal coherence (C_rel)
- C_rel(t=0) = 0.0191 bits
- C_rel(end) = 0.0344 bits
- Delta C_rel = -0.0152 bits
- **Note**: qubit-marginal C_rel is not monotonically decreasing
  in this entangled model (the qubit starts mixed after premeasurement).
  The coherence-based bound Q >= kBT * C_rel is not the appropriate
  test here; the Landauer bound Q >= kBT ln2 * I(X;Y) is the primary metric.

### Reversibility time tau_c (OFF branch)
- **tau_c = 7.8 us** (F < 0.9 criterion)
- Manuscript estimate: 10 to 50 us
- Margin over 100 ns reversal window: **78x**
- Storage cavity lifetime: 1137 us

## Interpretation

The ON branch deposits Q = 4.64e-03 zJ into the bath, 
which is 48x the Landauer floor. 
This is expected: in the deep-quantum regime (hv >> kBT ln2), 
the deposited energy is dominated by the pointer photon energy, not the 
Landauer minimum. The bound is trivially satisfied.

The OFF branch maintains reversal fidelity F > 0.9 for delays up to 
tau_c = 7.8 us, providing 78x margin 
over the 100 ns reversal window. 
This is below the manuscript estimate of 10 to 50 us, 
suggesting the estimate may need revision for the chosen parameters.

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