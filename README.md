# Calorimetric Signature of Quantum Measurement

Simulation code, supplementary material, and publication figures for:

> **"Calorimetric Signature of Quantum Measurement:
> A Record-Formation Heat Bound and Differential Microcalorimetry Test"**
>
> Moses Rahnama, Mina Analytics (2026)

---

## Repository Structure

```
.
├── Simulations/            # Full simulation pipeline + outputs
│   ├── simulation.py           54-check numerical consistency engine
│   ├── qutip_simulation.py     Lindblad master-equation simulation
│   ├── run_full_audit.py       End-to-end audit (9 figures + Monte Carlo)
│   ├── audit_report.md/.pdf    Consistency pipeline output
│   ├── qutip_report.md/.pdf    Lindblad simulation output
│   ├── fig1 -- fig9 .png       Diagnostic figures
│   ├── qutip_*.png             QuTiP simulation figures
│   └── README.md
│
├── Supplements/            # Archival copies bundled with arXiv submission
│   ├── simulation.py           (identical to Simulations/)
│   ├── qutip_simulation.py     (identical to Simulations/)
│   ├── run_full_audit.py       (identical to Simulations/)
│   ├── audit_report.pdf        (identical to Simulations/)
│   ├── qutip_report.pdf        (identical to Simulations/)
│   ├── README.txt              Original supplement readme
│   └── README.md
│
├── figures/                # Publication figures used in the manuscript
│   ├── fig_sensitivity.png     ΔQ vs measurement strength
│   ├── fig_temperature.png     Temperature scaling of shot count
│   ├── fig_qutip_on.png        ON-branch Lindblad dynamics
│   ├── fig_qutip_tauc.png      OFF-branch reversal fidelity
│   └── README.md
│
├── generate_paper_figures.py   Generates fig_sensitivity + fig_temperature
├── generate_qutip_figures.py   Generates fig_qutip_on + fig_qutip_tauc
└── README.md                   This file
```

---

## Requirements

- Python 3.10+
- numpy
- scipy
- matplotlib
- qutip >= 5.0 (for Lindblad simulations)

```bash
pip install numpy scipy matplotlib qutip
```

---

## How to Regenerate Everything

### Step 1: Run the 54-check consistency pipeline

```bash
cd Simulations
python simulation.py
```

This verifies every computable number in the paper (energy scales, leakage
budgets, shot counts, temperature tables, fidelity requirements) against base
physical parameters. Exit code 0 means all 54 checks passed.

### Step 2: Run the Lindblad simulation

```bash
cd Simulations
python qutip_simulation.py
```

This runs the full qubit-resonator-bath master equation for both the ON branch
(record formation) and OFF branch (reversal fidelity sweep). Outputs:
- `qutip_time_resolved.png` -- ON-branch dynamics
- `qutip_tau_c_extraction.png` -- OFF-branch reversal fidelity and tau_c
- `qutip_report.md`

Runtime: approximately 2 to 5 minutes.

### Step 3: Run the full audit (all 9 diagnostic figures + Monte Carlo)

```bash
cd Simulations
python run_full_audit.py
```

Generates `fig1` through `fig9` (PNG), `audit_report.md`, and runs a
5,000,000-shot Monte Carlo validation.

### Step 4: Regenerate publication figures

```bash
# From the repository root:
python generate_paper_figures.py    # -> figures/fig_sensitivity.png, fig_temperature.png
python generate_qutip_figures.py    # -> figures/fig_qutip_on.png, fig_qutip_tauc.png
```

### Overriding default parameters

```bash
python Simulations/simulation.py --T 50 --nbar 2
python Simulations/qutip_simulation.py --nbar 2 --T 50
```

---

## Summary of What Each Script Does

| Script | What it does | Runtime |
|--------|-------------|---------|
| `simulation.py` | Verifies all 54 computable numbers in the paper | < 1 min |
| `qutip_simulation.py` | Lindblad master equation (ON + OFF branches) | 2--5 min |
| `run_full_audit.py` | Full audit: 9 figures + Monte Carlo (5M shots) | 5--10 min |
| `generate_paper_figures.py` | Publication figures: sensitivity + temperature | < 1 min |
| `generate_qutip_figures.py` | Publication figures: QuTiP ON + tau_c | 2--5 min |

---

## License

Copyright 2026 Moses Rahnama, Mina Analytics. All rights reserved.
