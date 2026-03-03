# Calorimetric Signature of Quantum Measurement

Simulation code and publication figures for:

> **"Calorimetric Signature of Quantum Measurement:
> A Record-Formation Heat Bound and Differential Microcalorimetry Test"**
>
> Moses Rahnama, Mina Analytics (2026)

---

## What this paper proposes

Quantum measurement is treated as a **boundary event**: a physically
identifiable, irreversible transition where a reversible system/pointer
correlation is forced into objective classical record stabilization.
Under six explicit operational conditions (C1 to C6), the
record-formation channel must dissipate at least k_B T ln 2 of heat
per bit of classical mutual information I(X;Y).

The paper proposes a matched ON/OFF differential microcalorimetry
experiment in circuit QED. The primary Phase 1 signature is the
**temporal coincidence** of heat onset and reversibility loss
(Control 3, reversal-delay sweep), which is not predicted by energy
conservation alone.

---

## Repository structure

```
.
├── Simulations/
│   ├── simulation.py           54-check consistency engine (single source of truth)
│   ├── qutip_simulation.py     Lindblad master-equation simulation (ON + OFF branches)
│   ├── run_full_audit.py       Full audit: 9 figures + 5M-shot Monte Carlo
│   ├── manuscript_parity.py    Regex parity check against manuscript equations
│   ├── parity_ledger.json      Tracked equation/number inventory
│   ├── audit_report.md         Latest consistency report (54/54 passed)
│   ├── qutip_report.md         Latest Lindblad simulation report
│   ├── fig1 through fig9 .png  Diagnostic figures
│   └── qutip_*.png             QuTiP simulation figures
│
├── figures/                    Publication figures (PDF + PNG)
│   ├── fig_sensitivity.*       Delta Q vs measurement strength
│   ├── fig_temperature.*       Temperature scaling of shot count
│   ├── fig_qutip_on.*          ON-branch Lindblad dynamics
│   └── fig_qutip_tauc.*        OFF-branch reversal fidelity
│
├── generate_paper_figures.py   Generates fig_sensitivity + fig_temperature
├── generate_qutip_figures.py   Generates fig_qutip_on + fig_qutip_tauc
└── README.md                   This file
```

---

## Requirements

- Python 3.10+
- numpy, scipy, matplotlib
- qutip >= 5.0 (for Lindblad simulations)

```bash
pip install numpy scipy matplotlib qutip
```

---

## How to regenerate everything

### Step 1: Run the 54-check consistency pipeline

```bash
cd Simulations
python simulation.py
```

Verifies every computable number in the paper (energy scales, leakage
budgets, shot counts, temperature tables, fidelity requirements) against
base physical parameters. Exit code 0 means all 54 checks passed.

### Step 2: Run the Lindblad simulation

```bash
cd Simulations
python qutip_simulation.py
```

Runs the full qubit-resonator-bath master equation for both the ON branch
(record formation) and OFF branch (reversal fidelity sweep). Outputs:
- `qutip_time_resolved.png` (ON-branch dynamics)
- `qutip_tau_c_extraction.png` (OFF-branch reversal fidelity and tau_c)
- `qutip_report.md`

Runtime: about 2 to 5 minutes.

### Step 3: Run the full audit (9 diagnostic figures + Monte Carlo)

```bash
cd Simulations
python run_full_audit.py
```

Generates `fig1` through `fig9` (PNG), `audit_report.md`, and runs a
5,000,000-shot Monte Carlo validation.

### Step 4: Regenerate publication figures

```bash
# From the repository root:
python generate_paper_figures.py
python generate_qutip_figures.py
```

### Overriding default parameters

```bash
python Simulations/simulation.py --T 50 --nbar 2
python Simulations/qutip_simulation.py --nbar 2 --T 50
```

---

## Script summary

| Script | Purpose | Runtime |
|--------|---------|---------|
| `simulation.py` | 54-check consistency verification | < 1 min |
| `qutip_simulation.py` | Lindblad master equation (ON + OFF) | 2 to 5 min |
| `run_full_audit.py` | Full audit: 9 figures + Monte Carlo (5M shots) | 5 to 10 min |
| `manuscript_parity.py` | Regex parity check vs manuscript | < 1 min |
| `generate_paper_figures.py` | Publication figures: sensitivity + temperature | < 1 min |
| `generate_qutip_figures.py` | Publication figures: QuTiP ON + tau_c | 2 to 5 min |

---

## Key results (from latest audit, 2026-03-03)

- **54/54 consistency checks passed** (0 issues)
- Landauer floor: 9.57 x 10^-5 zJ at 10 mK
- Pointer energy: 4.64 x 10^-3 zJ (48.5x above floor)
- OFF-branch tau_c: 7.8 us (78x margin over 100 ns reversal window)
- Lindblad bound satisfied: Q/k_BT ln 2 = 48.5x
- Monte Carlo (5M shots): analytic SNR confirmed within 2.6 sigma

---

## License

Copyright 2026 Moses Rahnama, Mina Analytics. All rights reserved.
