Supplementary Code for:
"Calorimetric Signature of Quantum Measurement:
 A Record-Formation Heat Bound and Differential Microcalorimetry Test"

Moses Rahnama, Mina Analytics (2026)

================================================================
FILES
================================================================

simulation.py          Numerical consistency checker (54 checks).
                       Verifies every computable number in the paper
                       against base physical parameters.

qutip_simulation.py    Lindblad master equation simulation of the
                       full measurement protocol (Stage 1 + Stage 2).
                       Computes Q_bath(t), entropy, reversal fidelity,
                       and extracts the reversibility time tau_c.

run_full_audit.py      Generates 9 diagnostic figures and a full
                       audit report in Markdown.

manuscript_parity.py   Manuscript–code parity audit. Extracts every displayed
                       equation block from the LaTeX source and requires each
                       block to be explicitly covered by an executable check
                       or marked informational (translated into Python with a
                       self-consistency sanity check). Optional inline-math
                       inventory is provided for completeness review.

audit_report.pdf       Output of the 54-check consistency pipeline.
qutip_report.pdf       Output of the Lindblad simulation.

================================================================
REQUIREMENTS
================================================================

Python 3.10+
numpy
scipy
matplotlib
qutip (version 5+)

Install:  pip install numpy scipy matplotlib qutip

================================================================
USAGE
================================================================

Quick consistency check (no QuTiP needed for core checks):
    python simulation.py

Full consistency check including live Lindblad validation:
    python simulation.py

    (Requires qutip. Runs the OFF-branch reversal sweep and
     ON-branch heat calculation as part of the 54-check pipeline.
     Takes approximately 2 to 5 minutes.)

Lindblad simulation standalone:
    python qutip_simulation.py

Full audit with all figures:
    python run_full_audit.py

Manuscript parity audit:
    python manuscript_parity.py
    python manuscript_parity.py --inline-inventory
    python manuscript_parity.py --write-ledger parity_ledger.json
    python manuscript_parity.py --inline-inventory --strict-inline

Override parameters:
    python simulation.py --T 50 --nbar 2
    python qutip_simulation.py --nbar 2 --T 50

================================================================
OUTPUT
================================================================

simulation.py prints a consistency report to stdout.
Exit code 0 = all checks passed; exit code 1 = issues found.

qutip_simulation.py generates:
    qutip_time_resolved.png   (ON-branch dynamics)
    qutip_tau_c_extraction.png (OFF-branch reversal fidelity)
    qutip_report.md

run_full_audit.py generates:
    fig1 through fig9 (PNG)
    audit_report.md
