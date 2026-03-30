"""
Generate publication-quality figures for Paper A.
Outputs saved alongside the .tex file for \includegraphics.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).parent / 'Simulations'))
from simulation import (
    Params, DerivedQuantities, ControlPredictions,
    MI_vs_nbar, k_B, h_pl, ln2, ZJ, us
)

OUT = Path(__file__).parent
p = Params()
dq = DerivedQuantities(p)
cp = ControlPredictions(dq)

# ── Publication style ──
plt.rcParams.update({
    'font.family': 'serif',
    'font.size': 10,
    'axes.labelsize': 11,
    'axes.titlesize': 11,
    'legend.fontsize': 8.5,
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'axes.grid': True,
    'grid.alpha': 0.25,
    'grid.linewidth': 0.5,
    'lines.linewidth': 1.5,
})

# ============================================================
# Figure 1: Sensitivity — ΔQ vs measurement strength
# ============================================================
print('Generating fig_sensitivity.pdf ...')

c2 = cp.control2(n_bar_array=np.linspace(0.005, 5.0, 300))

fig, ax1 = plt.subplots(figsize=(3.375, 2.8))  # single-column revtex width
color_dq = '#1565C0'
color_mi = '#C62828'
color_bound = '#2E7D32'

ax1.plot(c2['n_bar'], c2['DeltaQ_zJ'], color=color_dq, lw=1.5,
         label=r'$\Delta Q$ (ON$-$OFF)')
ax1.plot(c2['n_bar'], c2['bound_zJ'], color=color_bound, lw=1.5, ls='--',
         label=r'$k_BT\ln 2 \cdot I(X;Y)$')
ax1.fill_between(c2['n_bar'], c2['bound_zJ'], c2['DeltaQ_zJ'],
                 alpha=0.12, color='green')
ax1.set_xlabel(r'Pointer photon number $\bar{n}$')
ax1.set_ylabel(r'Energy (zJ)', color=color_dq)
ax1.set_yscale('log')
ax1.set_ylim(1e-7, 0.1)
ax1.tick_params(axis='y', labelcolor=color_dq)

ax2 = ax1.twinx()
ax2.plot(c2['n_bar'], c2['MI'], color=color_mi, lw=1.2, ls=':',
         label=r'$I(X;Y)$')
ax2.set_ylabel(r'$I(X;Y)$ (bits)', color=color_mi)
ax2.set_ylim(0, 1.1)
ax2.tick_params(axis='y', labelcolor=color_mi)

# Combined legend
lines1, labels1 = ax1.get_legend_handles_labels()
lines2, labels2 = ax2.get_legend_handles_labels()
ax1.legend(lines1 + lines2, labels1 + labels2, loc='lower right',
           fontsize=7.5, framealpha=0.9, bbox_to_anchor=(0.98, 0.02))

fig.tight_layout()
fig.savefig(OUT / 'fig_sensitivity.pdf', bbox_inches='tight')
fig.savefig(OUT / 'fig_sensitivity.png', bbox_inches='tight')
plt.close(fig)

# ============================================================
# Figure 2: Temperature scaling — N_pairs and integration time
# ============================================================
print('Generating fig_temperature.pdf ...')

temps_mK = np.linspace(5, 200, 200)
table = dq.temperature_table(temps_mK=list(temps_mK))
N_arr = np.array([r['N_pairs'] for r in table])
t_arr = np.array([r['t_hours'] for r in table])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.75, 2.6))  # double-column

# Left: N vs T
ax1.semilogy(temps_mK, N_arr, 'b-', lw=1.5)
for T_mark, marker in [(10, 'o'), (50, 's'), (100, 'D')]:
    row = dq.temperature_table([T_mark])[0]
    ax1.plot(T_mark, row['N_pairs'], marker, color='red', ms=6, zorder=5)
    ax1.annotate(f"  {row['N_pairs']:.1e}", (T_mark, row['N_pairs']),
                 fontsize=7, color='red')
ax1.set_xlabel('Temperature (mK)')
ax1.set_ylabel(r'$N_{\mathrm{pairs}}$ (SNR$\,{=}\,$10)')
ax1.set_title(r'Required shot count')

# Right: integration time vs T
ax2.semilogy(temps_mK, t_arr, 'g-', lw=1.5)
ax2.axhline(1, color='gray', ls=':', alpha=0.5, lw=0.8)
ax2.text(155, 1.15, '1 hour', fontsize=7, color='gray')
ax2.axhline(24, color='gray', ls=':', alpha=0.5, lw=0.8)
ax2.text(155, 28, '1 day', fontsize=7, color='gray')
for T_mark, marker in [(10, 'o'), (50, 's'), (100, 'D')]:
    row = dq.temperature_table([T_mark])[0]
    ax2.plot(T_mark, row['t_hours'], marker, color='red', ms=6, zorder=5)
    label = f"  {row['t_hours']:.0f} h" if row['t_hours'] >= 1 else \
            f"  {row['t_hours']*60:.0f} min"
    ax2.annotate(label, (T_mark, row['t_hours']), fontsize=7, color='red')
ax2.set_xlabel('Temperature (mK)')
ax2.set_ylabel(r'Integration time (hours)')
ax2.set_title(r'Integration time at $10^5$ pairs/s')

fig.tight_layout()
fig.savefig(OUT / 'fig_temperature.pdf', bbox_inches='tight')
fig.savefig(OUT / 'fig_temperature.png', bbox_inches='tight')
plt.close(fig)

print('Done. Files:')
print(f'  {OUT / "fig_sensitivity.pdf"}')
print(f'  {OUT / "fig_temperature.pdf"}')
