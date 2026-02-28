"""Generate publication-quality QuTiP figures for Paper A."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent / 'Simulations'))
from qutip_simulation import QParams, run_on_branch, run_off_branch_sweep, test_bound
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).parent / 'figures'
us = 1e-6; ns = 1e-9; ZJ = 1e-21; ln2 = np.log(2)

plt.rcParams.update({
    'font.family': 'serif', 'font.size': 10, 'axes.labelsize': 11,
    'axes.titlesize': 11, 'legend.fontsize': 8.5, 'figure.dpi': 300,
    'savefig.dpi': 300, 'axes.grid': True, 'grid.alpha': 0.25,
    'lines.linewidth': 1.5,
})

p = QParams()
print('Running ON branch...')
on = run_on_branch(p)
bound = test_bound(on, p)
print('Running OFF branch...')
off = run_off_branch_sweep(p, n_delays=35)
print(f'tau_c = {off["tau_c"]/us:.1f} us')

# ── Figure: ON-branch time-resolved (single-column, 4 panels) ──
t = on['tlist'] / us
fig, axes = plt.subplots(2, 2, figsize=(6.75, 5))

axes[0,0].plot(t, on['n_photon'], 'b-', label=r'$\langle n(t)\rangle$')
axes[0,0].set_ylabel(r'$\langle n \rangle$ (photons)')
axes[0,0].set_title('(a) Resonator photon number')
axes[0,0].set_xlabel(r'Time ($\mu$s)')
axes[0,0].legend(fontsize=7, loc='upper right')

axes[0,1].plot(t, on['Q_bath']/ZJ, 'b-', label=r'$Q_{\mathrm{bath}}(t)$')
axes[0,1].axhline(bound['kBT_ln2_zJ'], color='green', ls='--', lw=1,
                  label=r'$k_BT\ln 2$')
axes[0,1].axhline(p.E_photon/ZJ, color='orange', ls=':', lw=1, label=r'$h\nu$')
axes[0,1].set_ylabel(r'$Q_{\mathrm{bath}}$ (zJ)')
axes[0,1].set_title('(b) Cumulative heat to bath')
axes[0,1].set_xlabel(r'Time ($\mu$s)')
axes[0,1].legend(fontsize=7)

axes[1,0].plot(t, on['S_qubit']/ln2, 'r-', label=r'$S_{\mathrm{qubit}}$')
axes[1,0].plot(t, on['S_res']/ln2, 'b--', label=r'$S_{\mathrm{res}}$')
axes[1,0].set_ylabel('Entropy (bits)')
axes[1,0].set_xlabel(r'Time ($\mu$s)')
axes[1,0].set_title('(c) Subsystem entropies')
axes[1,0].legend(fontsize=7)

axes[1,1].plot(t, on['off_diag'], 'r-', label=r'$|\rho_{01}|$')
ax_d = axes[1,1]
ax_d2 = ax_d.twinx()
ax_d2.plot(t, on['C_rel']/ln2, 'g--', label=r'$C_{\mathrm{rel}}$')
ax_d.set_ylabel(r'$|\rho_{01}|$ (dimensionless)')
ax_d2.set_ylabel(r'$C_{\mathrm{rel}}$ (bits)')
axes[1,1].set_xlabel(r'Time ($\mu$s)')
axes[1,1].set_title('(d) Qubit decoherence')
lines1, labels1 = ax_d.get_legend_handles_labels()
lines2, labels2 = ax_d2.get_legend_handles_labels()
ax_d.legend(lines1 + lines2, labels1 + labels2, fontsize=7, loc='upper right')

fig.tight_layout()
fig.savefig(OUT / 'fig_qutip_on.pdf', bbox_inches='tight')
fig.savefig(OUT / 'fig_qutip_on.png', bbox_inches='tight')
plt.close(fig)
print('Saved fig_qutip_on.pdf')

# ── Figure: OFF-branch reversal fidelity (single-column) ──
fig, ax = plt.subplots(figsize=(3.375, 2.8))
ax.semilogx(off['tau_delays']/us, off['fidelities'], 'b-o', ms=3)
ax.axhline(0.9, color='red', ls='--', lw=1, label=r'$\mathcal{F}=0.9$')
ax.axvline(off['tau_c']/us, color='green', ls=':', lw=1.5,
           label=rf'$\tau_c={off["tau_c"]/us:.1f}$ $\mu$s')
ax.axvline(0.1, color='gray', ls=':', lw=0.8, alpha=0.5)
ax.text(0.12, 0.2, '100 ns\nwindow', fontsize=7, color='gray')
ax.set_xlabel(r'Reversal delay $\tau_d$ ($\mu$s)')
ax.set_ylabel(r'Recovery fidelity $\mathcal{F}$')
ax.legend(fontsize=7, loc='lower left')
ax.set_ylim(-0.05, 1.05)
fig.tight_layout()
fig.savefig(OUT / 'fig_qutip_tauc.pdf', bbox_inches='tight')
fig.savefig(OUT / 'fig_qutip_tauc.png', bbox_inches='tight')
plt.close(fig)
print('Saved fig_qutip_tauc.pdf')
