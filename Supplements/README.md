# Supplements

Supplementary material submitted alongside the arXiv manuscript for
**"Calorimetric Signature of Quantum Measurement"** (Paper A).

These files are the archival copies bundled with the paper submission.
The identical source scripts also appear in [`../Simulations/`](../Simulations/)
with their full generated outputs.

---

## Files

| File | Description |
|------|-------------|
| `simulation.py` | Numerical consistency checker (54 checks). Verifies every computable number in the paper against base physical parameters. |
| `qutip_simulation.py` | Lindblad master-equation simulation of the full measurement protocol (Stage 1 + Stage 2). Computes Q_bath(t), entropy, reversal fidelity, and extracts the reversibility time tau_c. |
| `run_full_audit.py` | Generates 9 diagnostic figures and a full audit report in Markdown. |
| `audit_report.pdf` | Output of the 54-check consistency pipeline. |
| `qutip_report.pdf` | Output of the Lindblad simulation. |
| `README.txt` | Original plain-text readme included with the arXiv supplement package. |

---

## Requirements

- Python 3.10+
- numpy
- scipy
- matplotlib
- qutip (version 5+)

```bash
pip install numpy scipy matplotlib qutip
```

## Usage

```bash
# Quick consistency check
python simulation.py

# Lindblad simulation standalone
python qutip_simulation.py

# Full audit with all figures
python run_full_audit.py

# Override parameters
python simulation.py --T 50 --nbar 2
python qutip_simulation.py --nbar 2 --T 50
```

## Output

- `simulation.py` prints a consistency report to stdout. Exit code 0 = all checks passed; exit code 1 = issues found.
- `qutip_simulation.py` generates `qutip_time_resolved.png`, `qutip_tau_c_extraction.png`, and `qutip_report.md`.
- `run_full_audit.py` generates fig1 through fig9 (PNG) and `audit_report.md`.
