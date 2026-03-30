"""
Full Audit Run for Paper A
==========================
Generates all figures, tables, and a detailed audit report.
Outputs saved to the same directory.

Usage:
    python run_full_audit.py
"""

import numpy as np
import matplotlib
matplotlib.use('Agg')  # non-interactive backend
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from pathlib import Path
import sys
import os
import datetime
import argparse

# Import the simulation module
sys.path.insert(0, str(Path(__file__).parent))
from simulation import (
    Params, DerivedQuantities, ControlPredictions, ConsistencyReport,
    monte_carlo, binary_entropy, mutual_information_bsc,
    readout_error_prob, MI_vs_nbar,
    k_B, h_pl, hbar, ln2, ZJ, uK, us, ns, ms
)

OUT = Path(__file__).parent
MC_SHOTS = 5_000_000

# ── Plot style ──────────────────────────────────────────────
plt.rcParams.update({
    'font.size': 11,
    'axes.labelsize': 13,
    'axes.titlesize': 13,
    'legend.fontsize': 10,
    'figure.figsize': (8, 5),
    'figure.dpi': 150,
    'savefig.dpi': 150,
    'axes.grid': True,
    'grid.alpha': 0.3,
})


# ============================================================
# Figure 1: Energy Scale Hierarchy
# ============================================================
def fig1_energy_scales(dq: DerivedQuantities):
    """Bar chart comparing all energy scales in the experiment."""
    labels = [
        r'$k_BT\ln 2$' + '\n(Landauer floor)',
        r'$\delta Q_{\mathrm{leak}}$' + '\n(OFF leakage)',
        r'$h\nu$ (1 photon)' + '\n(pointer energy)',
        r'$\sigma_Q$ (opt)' + '\n(shot noise)',
        r'$\sigma_Q$ (cons)' + '\n(shot noise)',
    ]
    values_zJ = [
        dq.kBT_ln2 / ZJ,
        dq.delta_Q_leak / ZJ,
        dq.E_photon / ZJ,
        dq.p.epsilon_cal / ZJ,
        dq.p.sigma_Q_cons / ZJ,
    ]

    fig, ax = plt.subplots(figsize=(10, 5))
    colors = ['#2196F3', '#FF9800', '#4CAF50', '#9C27B0', '#E91E63']
    bars = ax.barh(range(len(labels)), values_zJ, color=colors, edgecolor='black', linewidth=0.5)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels)
    ax.set_xscale('log')
    ax.set_xlabel('Energy (zJ)')
    ax.set_title('Figure 1: Energy Scale Hierarchy at T = 10 mK')

    for bar, val in zip(bars, values_zJ):
        ax.text(val * 1.5, bar.get_y() + bar.get_height()/2,
                f'{val:.2e} zJ', va='center', fontsize=9)

    ax.set_xlim(1e-6, 10)
    ax.axvline(dq.kBT_ln2 / ZJ, color='blue', ls='--', alpha=0.5, label='Landauer floor')
    ax.legend(loc='lower right')
    fig.tight_layout()
    fig.savefig(OUT / 'fig1_energy_scales.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig1_energy_scales.png'


# ============================================================
# Figure 2: Leakage Budget Breakdown
# ============================================================
def fig2_leakage_budget(dq: DerivedQuantities):
    """Pie chart + bar chart of leakage sources vs requirement."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # Pie chart
    sources = ['Cavity decay', 'Coupler isolation', 'Quasiparticle', 'Transfer']
    values = [
        dq.delta_Q_cav / ZJ,
        dq.delta_Q_coupler / ZJ,
        dq.p.delta_Q_qp / ZJ,
        dq.delta_Q_transfer / ZJ,
    ]
    colors = ['#FF6384', '#36A2EB', '#FFCE56', '#4BC0C0']
    wedges, texts, autotexts = ax1.pie(
        values, labels=sources, autopct='%1.1f%%', colors=colors,
        textprops={'fontsize': 9})
    ax1.set_title('Leakage Budget Breakdown')

    # Bar chart: total vs requirement
    categories = ['Total\nleakage', '15% of\n' + r'$\Delta Q_{\mathrm{target}}$',
                  r'$\Delta Q_{\mathrm{target}}$' + '\n' + r'$(k_BT\ln 2)$']
    vals = [dq.delta_Q_leak / ZJ, 0.15 * dq.kBT_ln2 / ZJ, dq.kBT_ln2 / ZJ]
    bar_colors = ['#FF6384', '#FFA726', '#66BB6A']
    ax2.bar(categories, vals, color=bar_colors, edgecolor='black', linewidth=0.5)
    ax2.set_ylabel('Energy (zJ)')
    ax2.set_title('Leakage vs Requirement')
    ax2.set_yscale('log')
    for i, v in enumerate(vals):
        ax2.text(i, v * 1.3, f'{v:.2e}', ha='center', fontsize=9)

    fig.suptitle('Figure 2: OFF-Branch Leakage Budget', fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUT / 'fig2_leakage_budget.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig2_leakage_budget.png'


# ============================================================
# Figure 3: Control 2 — Measurement-Strength Scaling
# ============================================================
def fig3_control2(cp: ControlPredictions, dq: DerivedQuantities):
    """ΔQ and I(X;Y) vs n̄, with Landauer bound overlay."""
    c2 = cp.control2(n_bar_array=np.linspace(0.01, 5.0, 200))

    fig, ax1 = plt.subplots(figsize=(9, 5.5))
    color_dq = '#1565C0'
    color_mi = '#C62828'
    color_bound = '#2E7D32'

    ax1.plot(c2['n_bar'], c2['DeltaQ_zJ'], color=color_dq, lw=2,
             label=r'$\Delta Q$ (pointer absorption)')
    ax1.plot(c2['n_bar'], c2['bound_zJ'], color=color_bound, lw=2, ls='--',
             label=r'$k_BT\ln 2 \cdot I(X;Y)$ (Landauer bound)')
    ax1.fill_between(c2['n_bar'], c2['bound_zJ'], c2['DeltaQ_zJ'],
                     alpha=0.15, color='green', label='Residual (must be ≥ 0)')
    ax1.set_xlabel(r'Pointer photon number $\bar{n}$')
    ax1.set_ylabel('Energy (zJ)', color=color_dq)
    ax1.set_yscale('log')
    ax1.set_ylim(1e-7, 0.1)
    ax1.tick_params(axis='y', labelcolor=color_dq)

    ax2 = ax1.twinx()
    ax2.plot(c2['n_bar'], c2['MI'], color=color_mi, lw=2, ls=':',
             label=r'$I(X;Y)$ (bits)')
    ax2.set_ylabel(r'$I(X;Y)$ (bits)', color=color_mi)
    ax2.set_ylim(0, 1.1)
    ax2.tick_params(axis='y', labelcolor=color_mi)

    # Combined legend
    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc='center right', fontsize=9)

    ax1.set_title('Figure 3: Control 2 — Measurement-Strength Scaling\n'
                  r'(uniform prior $p(0)=p(1)=0.5$, dispersive readout at 7 GHz, T = 10 mK)')
    fig.tight_layout()
    fig.savefig(OUT / 'fig3_control2_measurement_strength.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig3_control2_measurement_strength.png'


# ============================================================
# Figure 4: Control 3 — Reversal-Delay Timing Sweep
# ============================================================
def fig4_control3(cp: ControlPredictions):
    """ΔQ and fidelity vs reversal delay τ_d in a reduced proxy model."""
    c3 = cp.control3(tau_d_array=np.logspace(-9, -4, 300))

    fig, ax1 = plt.subplots(figsize=(9, 5.5))
    color_dq = '#1565C0'
    color_f = '#C62828'

    ax1.semilogx(c3['tau_d'] * 1e6, c3['DeltaQ_zJ'], color=color_dq, lw=2,
                 label=r'$\Delta Q$')
    ax1.axvline(c3['tau_c'] * 1e6, color='gray', ls=':', lw=1.5,
                label=rf'$\tau_c = {c3["tau_c"]*1e6:.1f}$ μs')
    ax1.set_xlabel(r'Reversal delay $\tau_d$ (μs)')
    ax1.set_ylabel(r'$\Delta Q$ (zJ)', color=color_dq)
    ax1.tick_params(axis='y', labelcolor=color_dq)

    ax2 = ax1.twinx()
    ax2.semilogx(c3['tau_d'] * 1e6, c3['fidelity'], color=color_f, lw=2, ls='--',
                 label=r'Recovery fidelity $\mathcal{F}$')
    ax2.axhline(0.9, color=color_f, ls=':', alpha=0.5, lw=1)
    ax2.set_ylabel(r'Fidelity $\mathcal{F}$', color=color_f)
    ax2.set_ylim(-0.05, 1.1)
    ax2.tick_params(axis='y', labelcolor=color_f)

    lines1, labels1 = ax1.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax1.legend(lines1 + lines2, labels1 + labels2, loc='center left', fontsize=9)

    ax1.set_title('Figure 4: Control 3 — Reversal-Delay Timing Proxy\n'
                  r'(reduced model: $\Delta Q$ degrades as reversibility proxy falls)')
    fig.tight_layout()
    fig.savefig(OUT / 'fig4_control3_reversal_delay.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig4_control3_reversal_delay.png'


# ============================================================
# Figure 5: Control 4 — Prior Variation
# ============================================================
def fig5_control4(cp: ControlPredictions, dq: DerivedQuantities):
    """ΔQ vs p(1) for symmetric and asymmetric readout models."""
    c4 = cp.control4(p1_array=np.linspace(0.0, 1.0, 201))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5.5))

    # Left: symmetric model
    ax1.plot(c4['p1'], c4['DeltaQ_symmetric_zJ'] * 1e3, 'b-', lw=2,
             label=r'$\Delta Q$ (symmetric readout)')
    ax1.plot(c4['p1'], c4['bound_zJ'] * 1e3, 'g--', lw=2,
             label=r'$k_BT\ln 2 \cdot I(X;Y)$ (bound)')
    ax1.fill_between(c4['p1'], c4['bound_zJ'] * 1e3,
                     c4['DeltaQ_symmetric_zJ'] * 1e3,
                     alpha=0.15, color='green')
    ax1.set_xlabel(r'Preparation prior $p(1)$')
    ax1.set_ylabel(r'Energy ($10^{-3}$ zJ)')
    ax1.set_title('Model A: Symmetric dispersive readout\n'
                  r'($\bar{n}_0 = \bar{n}_1 = \bar{n}$, ΔQ constant)')
    ax1.legend(fontsize=9)

    # Right: asymmetric model
    ax2.plot(c4['p1'], c4['DeltaQ_asymmetric_zJ'] * 1e3, 'b-', lw=2,
             label=r'$\Delta Q$ (asymmetric readout)')
    ax2.plot(c4['p1'], c4['bound_zJ'] * 1e3, 'g--', lw=2,
             label=r'$k_BT\ln 2 \cdot I(X;Y)$ (bound)')
    ax2.fill_between(c4['p1'], c4['bound_zJ'] * 1e3,
                     c4['DeltaQ_asymmetric_zJ'] * 1e3,
                     where=np.array(c4['DeltaQ_asymmetric_zJ']) >= np.array(c4['bound_zJ']),
                     alpha=0.15, color='green', label='Bound satisfied')
    violated = np.array(c4['DeltaQ_asymmetric_zJ']) < np.array(c4['bound_zJ'])
    if np.any(violated):
        ax2.fill_between(c4['p1'], c4['bound_zJ'] * 1e3,
                         c4['DeltaQ_asymmetric_zJ'] * 1e3,
                         where=violated, alpha=0.3, color='red', label='Bound violated')
    ax2.set_xlabel(r'Preparation prior $p(1)$')
    ax2.set_ylabel(r'Energy ($10^{-3}$ zJ)')
    ax2.set_title('Model B: Asymmetric readout\n'
                  r'($\Delta Q \propto p(1)$, as described in paper)')
    ax2.legend(fontsize=9)

    fig.suptitle('Figure 5: Control 4 — Prior Variation at Fixed Strength '
                 r'($\bar{n} = 1$, T = 10 mK)', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT / 'fig5_control4_prior_variation.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig5_control4_prior_variation.png'


# ============================================================
# Figure 6: Shot Count vs Temperature
# ============================================================
def fig6_temperature_scaling(dq: DerivedQuantities):
    """N_pairs and integration time vs temperature."""
    temps_mK = np.linspace(5, 200, 100)
    table = dq.temperature_table(temps_mK=list(temps_mK))

    N_arr = np.array([r['N_pairs'] for r in table])
    t_arr = np.array([r['t_hours'] for r in table])
    kBTln2_arr = np.array([r['kBTln2_zJ'] for r in table])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

    # Left: N vs T
    ax1.semilogy(temps_mK, N_arr, 'b-', lw=2)
    for T_mark, marker in [(10, 'o'), (50, 's'), (100, 'D')]:
        row = dq.temperature_table([T_mark])[0]
        ax1.plot(T_mark, row['N_pairs'], marker, color='red', ms=10, zorder=5)
        ax1.annotate(f"  {row['N_pairs']:.1e}", (T_mark, row['N_pairs']),
                     fontsize=9, color='red')
    ax1.set_xlabel('Temperature (mK)')
    ax1.set_ylabel(r'$N_{\mathrm{pairs}}$ (SNR = 10, $\sigma_Q$ = 0.6 zJ)')
    ax1.set_title('Required shot count')

    # Right: integration time vs T
    ax2.semilogy(temps_mK, t_arr, 'g-', lw=2)
    ax2.axhline(1, color='gray', ls=':', alpha=0.5)
    ax2.text(150, 1.2, '1 hour', fontsize=9, color='gray')
    ax2.axhline(24, color='gray', ls=':', alpha=0.5)
    ax2.text(150, 28, '1 day', fontsize=9, color='gray')
    for T_mark, marker in [(10, 'o'), (50, 's'), (100, 'D')]:
        row = dq.temperature_table([T_mark])[0]
        ax2.plot(T_mark, row['t_hours'], marker, color='red', ms=10, zorder=5)
        label = f"  {row['t_hours']:.1f} h" if row['t_hours'] >= 1 else \
                f"  {row['t_hours']*60:.0f} min"
        ax2.annotate(label, (T_mark, row['t_hours']), fontsize=9, color='red')
    ax2.set_xlabel('Temperature (mK)')
    ax2.set_ylabel(r'Integration time (hours) at $10^5$ pairs/s')
    ax2.set_title('Integration time')

    fig.suptitle(r'Figure 6: Temperature Scaling ($\sigma_Q = 0.6$ zJ, SNR = 10)',
                 fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT / 'fig6_temperature_scaling.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig6_temperature_scaling.png'


# ============================================================
# Figure 7: Monte Carlo Support
# ============================================================
def fig7_monte_carlo(dq: DerivedQuantities, N_shots: int):
    """Histogram of ΔQ from Monte Carlo, with analytic prediction overlay."""
    mc_opt = monte_carlo(dq, N_shots=N_shots, sigma_Q=dq.p.epsilon_cal, seed=42)
    mc_cons = monte_carlo(dq, N_shots=N_shots, sigma_Q=dq.p.sigma_Q_cons, seed=123)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

    for ax, mc, sigma_label in [(ax1, mc_opt, '0.32'),
                                 (ax2, mc_cons, '0.6')]:
        # Re-run to get raw shots for histogram
        rng = np.random.default_rng(42 if sigma_label == '0.32' else 123)
        sig = dq.p.epsilon_cal if sigma_label == '0.32' else dq.p.sigma_Q_cons
        Q_ON = dq.E_pointer + rng.normal(0, sig, N_shots)
        Q_OFF = dq.delta_Q_leak + rng.normal(0, sig, N_shots)
        DQ = (Q_ON - Q_OFF) / ZJ

        ax.hist(DQ, bins=100, density=True, alpha=0.7, color='steelblue',
                edgecolor='none', label='MC histogram')

        # Analytic Gaussian
        mu = mc['expected_DeltaQ_zJ']
        sigma_pair = np.sqrt(2) * sig / ZJ
        x = np.linspace(mu - 4*sigma_pair, mu + 4*sigma_pair, 300)
        pdf = (1/(sigma_pair * np.sqrt(2*np.pi))) * np.exp(-0.5*((x-mu)/sigma_pair)**2)
        ax.plot(x, pdf, 'r-', lw=2, label='Analytic Gaussian')

        ax.axvline(mu, color='red', ls='--', lw=1, alpha=0.7,
                   label=f'Expected: {mu:.4e} zJ')
        ax.axvline(dq.kBT_ln2/ZJ, color='green', ls=':', lw=2,
                   label=f'Landauer: {dq.kBT_ln2/ZJ:.2e} zJ')

        ax.set_xlabel(r'$\Delta Q$ per pair (zJ)')
        ax.set_ylabel('Probability density')
        ax.set_title(rf'$\sigma_Q = {sigma_label}$ zJ  |  SNR = {mc["SNR_measured"]:.1f}')
        ax.legend(fontsize=8)

    fig.suptitle(f'Figure 7: Monte Carlo Support ({N_shots:,} ON/OFF pairs)',
                 fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT / 'fig7_monte_carlo.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig7_monte_carlo.png', mc_opt, mc_cons


# ============================================================
# Figure 8: Thermal Impulse Response
# ============================================================
def fig8_thermal_response(dq: DerivedQuantities):
    """Calorimeter impulse response for different energy depositions."""
    t = np.linspace(0, 5 * dq.tau_th, 500)

    fig, ax = plt.subplots(figsize=(9, 5))
    energies = [
        (dq.E_photon, r'$h\nu$ (1 photon)', '#1565C0'),
        (dq.kBT_ln2, r'$k_BT\ln 2$ (Landauer)', '#C62828'),
        (dq.delta_Q_leak, r'$\delta Q_{\mathrm{leak}}$ (OFF leakage)', '#FF9800'),
    ]
    for E, label, color in energies:
        DT = (E / dq.p.C_cal) * np.exp(-t / dq.tau_th)
        ax.plot(t / us, DT / uK, color=color, lw=2, label=f'{label}: ΔT₀ = {E/dq.p.C_cal/uK:.3f} μK')

    ax.set_xlabel(r'Time ($\mu$s)')
    ax.set_ylabel(r'$\Delta T$ ($\mu$K)')
    ax.set_title(f'Figure 8: Calorimeter Impulse Response\n'
                 rf'($C = {dq.p.C_cal:.0e}$ J/K, $\tau_{{\mathrm{{th}}}} = {dq.tau_th/us:.0f}$ μs)')
    ax.legend()
    ax.set_yscale('log')
    ax.set_ylim(1e-5, 100)
    fig.tight_layout()
    fig.savefig(OUT / 'fig8_thermal_response.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig8_thermal_response.png'


# ============================================================
# Figure 9: I(X;Y) — Information Theory
# ============================================================
def fig9_information_theory():
    """Information-theoretic quantities: H_b(p), I(X;Y) vs n̄, error prob."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(15, 4.5))

    # Binary entropy
    p = np.linspace(0.001, 0.999, 200)
    Hb = [binary_entropy(pi) for pi in p]
    ax1.plot(p, Hb, 'b-', lw=2)
    ax1.set_xlabel(r'$p$')
    ax1.set_ylabel(r'$H_b(p)$ (bits)')
    ax1.set_title('Binary entropy')

    # Error probability vs n̄
    nb = np.linspace(0.01, 5, 200)
    pe = [readout_error_prob(n) for n in nb]
    ax2.semilogy(nb, pe, 'r-', lw=2)
    ax2.set_xlabel(r'$\bar{n}$')
    ax2.set_ylabel(r'$p_{\mathrm{err}}$')
    ax2.set_title('Readout error probability')
    ax2.set_ylim(1e-6, 1)

    # I(X;Y) vs n̄
    mi = MI_vs_nbar(nb)
    ax3.plot(nb, mi, 'g-', lw=2)
    ax3.set_xlabel(r'$\bar{n}$')
    ax3.set_ylabel(r'$I(X;Y)$ (bits)')
    ax3.set_title(r'Mutual information (uniform prior)')
    ax3.set_ylim(0, 1.05)

    fig.suptitle('Figure 9: Information-Theoretic Quantities', fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(OUT / 'fig9_information_theory.png', bbox_inches='tight')
    plt.close(fig)
    return 'fig9_information_theory.png'


# ============================================================
# Detailed Audit Report (Markdown)
# ============================================================
def write_audit_report(dq: DerivedQuantities, cp: ControlPredictions,
                       report: ConsistencyReport,
                       mc_opt: dict, mc_cons: dict,
                       figures: list,
                       mc_shots: int):
    """Write a comprehensive Markdown audit report."""
    p = dq.p
    lines = []
    L = lines.append

    L(f'# Paper A — Full Simulation Audit Report')
    L(f'')
    L(f'**Generated:** {datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")}  ')
    L(f'**Script:** `run_full_audit.py`  ')
    L(f'**Monte Carlo shots:** {mc_shots:,}  ')
    L(f'')
    L(f'---')
    L(f'')

    # ── Parameters ──
    L(f'## 1. Base Parameters')
    L(f'')
    L(f'| Parameter | Symbol | Value | Unit |')
    L(f'|-----------|--------|-------|------|')
    L(f'| Bath temperature | $T$ | {p.T*1e3:.1f} | mK |')
    L(f'| Resonator frequency | $\\nu_r$ | {p.nu_r/1e9:.1f} | GHz |')
    L(f'| Pointer photon number | $\\bar{{n}}$ | {p.n_bar:.1f} | — |')
    L(f'| Heat capacity | $C$ | {p.C_cal:.0e} | J/K |')
    L(f'| Thermal conductance | $G$ | {p.G_cal:.0e} | W/K |')
    L(f'| Cavity quality factor | $Q_{{\\mathrm{{cav}}}}$ | {p.Q_cav:.0e} | — |')
    L(f'| Coupler isolation | — | {p.isolation_dB:.0f} | dB |')
    L(f'| NEP | — | {p.NEP/ZJ:.0f} | zW/$\\sqrt{{\\mathrm{{Hz}}}}$ |')
    L(f'| Calorimetric resolution | $\\varepsilon$ | {p.epsilon_cal/ZJ:.2f} | zJ |')
    L(f'| Conservative shot noise | $\\sigma_Q$ | {p.sigma_Q_cons/ZJ:.2f} | zJ |')
    L(f'| Reversal window | $\\tau_{{\\mathrm{{rev}}}}$ | {p.tau_reversal/ns:.0f} | ns |')
    L(f'| Pair repetition rate | $f_{{\\mathrm{{rep}}}}$ | {p.f_rep:.0e} | pairs/s |')
    L(f'| Capture efficiency | — | {p.capture_eff:.3f} | — |')
    L(f'| QP heating (mitigated) | $\\delta Q_{{\\mathrm{{qp}}}}$ | {p.delta_Q_qp/ZJ:.0e} | zJ |')
    L(f'| SNR target | — | {p.SNR_target:.0f} | — |')
    L(f'')

    # ── Energy scales ──
    L(f'## 2. Derived Energy Scales')
    L(f'')
    L(f'| Quantity | Value | Unit | Paper ref |')
    L(f'|---------|-------|------|-----------|')
    L(f'| $k_BT \\ln 2$ | {dq.kBT_ln2/ZJ:.4e} | zJ | Sec 8.1 |')
    L(f'| $h\\nu$ (7 GHz) | {dq.E_photon/ZJ:.4e} | zJ | Sec 8.1 |')
    L(f'| $\\bar{{n}} h\\nu$ | {dq.E_pointer/ZJ:.4e} | zJ | Sec 8.1 |')
    L(f'| $h\\nu / k_BT\\ln 2$ | {dq.ratio_hv:.1f} | — | Sec 8.1 |')
    L(f'| $\\tau_{{\\mathrm{{th}}}}$ | {dq.tau_th/us:.2f} | us | Sec 6 |')
    L(f'| $\\Delta T$ (Landauer) | {dq.DeltaT_landauer/1e-9:.1f} | nK | Sec 6 |')
    L(f'| $\\Delta T$ (photon) | {dq.DeltaT_photon/uK:.2f} | uK | Sec 6 |')
    L(f'')

    # ── Leakage ──
    L(f'## 3. Leakage Budget')
    L(f'')
    L(f'| Source | Value (zJ) | Fraction of $\\Delta Q_{{\\mathrm{{target}}}}$ |')
    L(f'|--------|-----------|----------------------------------------|')
    L(f'| Cavity photon decay | {dq.delta_Q_cav/ZJ:.2e} | {dq.delta_Q_cav/dq.kBT_ln2:.2%} |')
    L(f'| Coupler isolation | {dq.delta_Q_coupler/ZJ:.2e} | {dq.delta_Q_coupler/dq.kBT_ln2:.2%} |')
    L(f'| Quasiparticle | {p.delta_Q_qp/ZJ:.2e} | {p.delta_Q_qp/dq.kBT_ln2:.2%} |')
    L(f'| Transfer leakage | {dq.delta_Q_transfer/ZJ:.2e} | {dq.delta_Q_transfer/dq.kBT_ln2:.2%} |')
    L(f'| **TOTAL** | **{dq.delta_Q_leak/ZJ:.2e}** | **{dq.delta_Q_leak/dq.kBT_ln2:.2%}** |')
    L(f'| Requirement (< 15%) | {0.15*dq.kBT_ln2/ZJ:.2e} | 15.00% |')
    L(f'')
    status = '**PASS**' if dq.delta_Q_leak < 0.15 * dq.kBT_ln2 else '**FAIL**'
    L(f'Leakage requirement: {status}')
    L(f'')

    # ── Sensitivity ──
    L(f'## 4. Sensitivity Analysis')
    L(f'')
    L(f'| Scenario | $\\Delta Q$ | $\\sigma_Q$ | $N_{{\\mathrm{{pairs}}}}$ | $t_{{\\mathrm{{int}}}}$ |')
    L(f'|----------|-----------|-----------|----------------------|----------------------|')
    L(f'| Quantum-scale | {dq.DeltaQ_signal/ZJ:.2e} zJ | 0.32 zJ | {dq.N_quantum_opt:.2e} | {dq.t_quantum_opt_s:.1f} s |')
    L(f'| Landauer (opt) | {dq.DeltaQ_bound/ZJ:.2e} zJ | 0.32 zJ | {dq.N_landauer_opt:.2e} | {dq.t_landauer_opt_s/3600:.1f} hours |')
    L(f'| Landauer (cons) | {dq.DeltaQ_bound/ZJ:.2e} zJ | 0.60 zJ | {dq.N_landauer_cons:.2e} | {dq.t_landauer_cons_s/3600:.1f} hours |')
    L(f'')

    # ── Temperature table ──
    L(f'## 5. Temperature Table (reproducing Table I)')
    L(f'')
    L(f'$\\sigma_Q = 0.6$ zJ, SNR = 10, $f_{{\\mathrm{{rep}}}} = 10^5$ pairs/s')
    L(f'')
    L(f'| $T$ (mK) | $k_BT\\ln 2$ (zJ) | $N_{{\\mathrm{{pairs}}}}$ | $t_{{\\mathrm{{int}}}}$ |')
    L(f'|----------|------------------|----------------------|----------------------|')
    for row in dq.temperature_table():
        t_str = f"{row['t_hours']:.1f} hours" if row['t_hours'] >= 1 else \
                f"{row['t_hours']*60:.0f} min"
        L(f'| {row["T_mK"]:.0f} | {row["kBTln2_zJ"]:.2e} | {row["N_pairs"]:.2e} | {t_str} |')
    L(f'')

    # ── Fidelity ──
    L(f'## 6. Fidelity Requirements')
    L(f'')
    L(f'Condition: $(1 - \\mathcal{{F}}) \\times Q_{{\\mathrm{{pointer}}}} \\ll k_BT\\ln 2$')
    L(f'')
    L(f'| $\\bar{{n}}$ | $Q_{{\\mathrm{{pointer}}}}$ (zJ) | $\\mathcal{{F}}_{{\\mathrm{{required}}}}$ | Paper value |')
    L(f'|-----------|-------------------------|--------------------------------|-------------|')
    L(f'| 1 | {dq.E_pointer/ZJ:.4e} | {dq.F_req_single:.4f} | ~0.98 |')
    L(f'| 10 | {10*dq.E_photon/ZJ:.4e} | {dq.F_req_10:.4f} | ~0.998 |')
    L(f'')

    # ── Control predictions ──
    L(f'## 7. Control Predictions')
    L(f'')
    c1 = cp.control1()
    L(f'### Control 1: Ground-State Baseline')
    L(f'- $I(X;Y) = {c1["MI"]:.3f}$ bits')
    L(f'- $\\Delta Q = {c1["DeltaQ_zJ"]:.4e}$ zJ (nonzero: pointer absorption baseline)')
    L(f'- Bound: {c1["bound"]/ZJ:.4e} zJ')
    L(f'- Residual: {c1["residual_zJ"]:.4e} zJ')
    L(f'- Bound satisfied: {c1["bound_satisfied"]}')
    L(f'')

    c2 = cp.control2()
    L(f'### Control 2: Measurement-Strength Scaling')
    L(f'- $\\bar{{n}}$ swept from {c2["n_bar"][0]:.2f} to {c2["n_bar"][-1]:.2f}')
    L(f'- $I(X;Y)$ range: [{c2["MI"][0]:.4f}, {c2["MI"][-1]:.4f}] bits')
    L(f'- All operating points satisfy bound: **{c2["all_satisfied"]}**')
    L(f'- Minimum residual: {c2["min_residual_zJ"]:.2e} zJ')
    L(f'- Interpretation: reduced-model support for pointwise bound consistency across the sweep; not a near-floor Landauer validation.')
    L(f'')

    c3 = cp.control3()
    idx_100ns = int(np.argmin(np.abs(c3['tau_d'] - 100e-9)))
    L(f'### Control 3: Reversal-Delay Timing Proxy')
    L(f'- Heuristic proxy $\\tau_c = {c3["tau_c"]/1e-6:.2f}$ $\\mu$s')
    L(f'- Recovery fidelity at 100 ns: {c3["fidelity"][idx_100ns]:.4f}')
    L(f"- Reduced-model note: this is a timing proxy for reversibility loss, not a direct computation of the manuscript's calorimetric $t_Q$ marker.")
    L(f'')

    c4 = cp.control4()
    L(f'### Control 4: Prior Variation')
    L(f'- Symmetric readout: all satisfy bound = **{c4["sym_all_satisfied"]}**')
    L(f'- Asymmetric readout: all satisfy bound = **{c4["asym_all_satisfied"]}**')
    if not c4['asym_all_satisfied']:
        L(f'- ⚠ Asymmetric model violates bound near p(1) → 0')
    L(f'')

    # ── Monte Carlo ──
    L(f'## 8. Monte Carlo Support')
    L(f'')
    L(f'| Metric | $\\sigma_Q = 0.32$ zJ | $\\sigma_Q = 0.60$ zJ |')
    L(f'|--------|---------------------|---------------------|')
    L(f'| $N$ shots | {MC_SHOTS:,} | {MC_SHOTS:,} |')
    L(f'| $\\langle\\Delta Q\\rangle$ (zJ) | {mc_opt["mean_DeltaQ_zJ"]:.4e} | {mc_cons["mean_DeltaQ_zJ"]:.4e} |')
    L(f'| Expected (zJ) | {mc_opt["expected_DeltaQ_zJ"]:.4e} | {mc_cons["expected_DeltaQ_zJ"]:.4e} |')
    L(f'| $\\sigma_{{\\mathrm{{shot}}}}$ (zJ) | {mc_opt["std_shot_zJ"]:.4e} | {mc_cons["std_shot_zJ"]:.4e} |')
    L(f'| stderr (zJ) | {mc_opt["stderr_zJ"]:.4e} | {mc_cons["stderr_zJ"]:.4e} |')
    L(f'| SNR (measured) | {mc_opt["SNR_measured"]:.1f} | {mc_cons["SNR_measured"]:.1f} |')
    L(f'| SNR (analytic) | {mc_opt["SNR_analytic"]:.1f} | {mc_cons["SNR_analytic"]:.1f} |')
    L(f'| Ratio | {mc_opt["SNR_ratio"]:.4f} | {mc_cons["SNR_ratio"]:.4f} |')
    L(f'| Bound satisfied | {mc_opt["bound_satisfied"]} | {mc_cons["bound_satisfied"]} |')
    L(f'')

    # ── Consistency report ──
    L(f'## 9. Consistency Report')
    L(f'')
    L(f'Covered numerical checks and physical invariants only; a clean table here does not prove full manuscript parity.')
    L(f'')
    n_ok = sum(1 for s, _, _ in report.checks if s == 'OK')
    n_fail = sum(1 for s, _, _ in report.checks if s != 'OK')
    L(f'**{n_ok} covered checks passed, {n_fail} flagged issues**')
    L(f'')
    L(f'| # | Status | Check |')
    L(f'|---|--------|-------|')
    for i, (status, name, msg) in enumerate(report.checks, 1):
        icon = 'PASS' if status == 'OK' else 'FAIL'
        L(f'| {i} | {icon} | {name} |')
    L(f'')

    # ── Figures ──
    L(f'## 10. Generated Figures')
    L(f'')
    descriptions = {
        'fig1_energy_scales.png': 'Energy scale hierarchy comparing Landauer floor, leakage, pointer energy, and detector noise at T = 10 mK.',
        'fig2_leakage_budget.png': 'OFF-branch leakage budget breakdown (pie chart) and comparison to the 15% requirement (bar chart).',
        'fig3_control2_measurement_strength.png': 'Control 2: ΔQ and I(X;Y) vs pointer photon number n̄ in the reduced model, supporting pointwise bound consistency across the sweep.',
        'fig4_control3_reversal_delay.png': 'Control 3: ΔQ and recovery fidelity vs reversal delay τ_d in a heuristic timing-proxy model; this is not a direct t_Q extraction.',
        'fig5_control4_prior_variation.png': 'Control 4: ΔQ vs preparation prior p(1) for symmetric and asymmetric readout models.',
        'fig6_temperature_scaling.png': 'Required shot count and integration time vs bath temperature.',
        'fig7_monte_carlo.png': f'Monte Carlo support ({mc_shots:,} shots) showing ΔQ histograms are consistent with the analytic Gaussian model.',
        'fig8_thermal_response.png': 'Calorimeter impulse response ΔT(t) for photon, Landauer, and leakage energy scales.',
        'fig9_information_theory.png': 'Information-theoretic quantities: binary entropy, readout error probability, and mutual information vs n̄.',
    }
    for fname in figures:
        desc = descriptions.get(fname, '')
        L(f'### {fname}')
        L(f'')
        L(f'![{fname}]({fname})')
        L(f'')
        L(f'{desc}')
        L(f'')

    L(f'---')
    L(f'*End of audit report.*')

    report_path = OUT / 'audit_report.md'
    report_path.write_text('\n'.join(lines), encoding='utf-8')
    return report_path


# ============================================================
# Main
# ============================================================
def main():
    parser = argparse.ArgumentParser(description='Paper A full audit run')
    parser.add_argument('--mc', type=int, default=MC_SHOTS,
                        help='Monte Carlo ON/OFF pairs for figure + report')
    args = parser.parse_args()

    print('=' * 60)
    print('  Paper A: Full Audit Run')
    print('=' * 60)

    p = Params()
    dq = DerivedQuantities(p)
    cp = ControlPredictions(dq)
    report = ConsistencyReport(dq)

    figures = []

    print('\n[1/9] Energy scales...')
    figures.append(fig1_energy_scales(dq))

    print('[2/9] Leakage budget...')
    figures.append(fig2_leakage_budget(dq))

    print('[3/9] Control 2 — measurement strength...')
    figures.append(fig3_control2(cp, dq))

    print('[4/9] Control 3 — reversal delay...')
    figures.append(fig4_control3(cp))

    print('[5/9] Control 4 — prior variation...')
    figures.append(fig5_control4(cp, dq))

    print('[6/9] Temperature scaling...')
    figures.append(fig6_temperature_scaling(dq))

    print(f'[7/9] Monte Carlo ({args.mc:,} shots)...')
    fname7, mc_opt, mc_cons = fig7_monte_carlo(dq, args.mc)
    figures.append(fname7)

    print('[8/9] Thermal response...')
    figures.append(fig8_thermal_response(dq))

    print('[9/9] Information theory...')
    figures.append(fig9_information_theory())

    print('\nWriting audit report...')
    report_path = write_audit_report(dq, cp, report, mc_opt, mc_cons, figures, args.mc)

    print(f'\n  All outputs saved to: {OUT}')
    print(f'  Audit report: {report_path.name}')
    print(f'  Figures: {len(figures)} PNG files')

    # Print consistency summary
    n_ok = sum(1 for s, _, _ in report.checks if s == 'OK')
    n_fail = sum(1 for s, _, _ in report.checks if s != 'OK')
    print(f'\n  Consistency: {n_ok} covered checks passed, {n_fail} flagged issues')
    if n_fail == 0:
        print('  NO ISSUES IN COVERED CHECKS.')
    else:
        print('  ISSUES FOUND. See audit_report.md')

    print('\n' + '=' * 60)


if __name__ == '__main__':
    main()
