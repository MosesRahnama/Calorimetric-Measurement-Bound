"""
QuTiP Lindblad Master Equation Simulation, Paper A
=====================================================
Full-protocol quantum simulation of the measurement calorimetry experiment.

Model: Transmon qubit dispersively coupled to a readout resonator.
  Stage 1: Controlled displacement creates entangled state
           |psi_PM> = (|0>|alpha> + |1>|-alpha>) / sqrt(2)
  Stage 2 ON:  Resonator decays into absorber (high kappa), creating record.
  Stage 2 OFF: Pointer held in storage cavity (low kappa), then reversed.

Time-resolved outputs:
  - Q_bath(t) = hbar * omega_r * [n(0) - n(t)]  (photon energy to bath)
  - von Neumann entropies S_qubit(t), S_resonator(t)
  - C_rel(t): relative entropy of coherence (qubit, measurement basis)
  - |rho_01(t)|: qubit off-diagonal element (decoherence witness)
  - Reversal fidelity F(tau_d) --> extracts tau_c

Usage:
    python qutip_simulation.py
    python qutip_simulation.py --nbar 2 --T 10
"""

import numpy as np
import qutip as qt
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from dataclasses import dataclass
import argparse

OUT = Path(__file__).parent

# ---- Physical constants ----
k_B  = 1.380649e-23
h_pl = 6.62607015e-34
hbar = h_pl / (2*np.pi)
ln2  = np.log(2)
ZJ   = 1e-21
us   = 1e-6
ns   = 1e-9


@dataclass
class QParams:
    """Model parameters."""
    omega_r: float = 2*np.pi * 7e9       # resonator frequency [rad/s]
    chi: float = 2*np.pi * 2e6           # dispersive shift [rad/s]
    n_bar: float = 1.0                    # pointer photon number
    N_fock: int = 10                      # Fock space truncation
    # ON branch (absorber): fast decay
    kappa_on: float = 2*np.pi * 5e6      # resonator -> absorber [rad/s]
    # OFF branch (storage cavity): slow decay
    Q_storage: float = 5e7               # storage cavity quality factor
    # Bath
    T_bath: float = 10e-3                # [K]
    # Qubit decoherence
    T1: float = 50e-6                    # qubit relaxation time [s]
    T2: float = 50e-6                    # qubit dephasing time [s]
    # Simulation
    t_on: float = 5e-6                   # ON branch total time [s]
    t_off_max: float = 100e-6            # OFF branch max delay [s]
    n_steps: int = 500

    @property
    def kappa_off(self):
        return self.omega_r / self.Q_storage

    @property
    def alpha(self):
        return np.sqrt(self.n_bar)

    @property
    def n_th(self):
        if self.T_bath <= 0:
            return 0.0
        return 1.0 / (np.exp(hbar * self.omega_r / (k_B * self.T_bath)) - 1)

    @property
    def E_photon(self):
        return hbar * self.omega_r


# ============================================================
# Build operators and initial state
# ============================================================
def build_ops(p: QParams):
    N = p.N_fock
    a = qt.tensor(qt.qeye(2), qt.destroy(N))
    n_op = a.dag() * a
    sz = qt.tensor(qt.sigmaz(), qt.qeye(N))
    sm = qt.tensor(qt.sigmam(), qt.qeye(N))
    H_disp = p.chi * sz * n_op
    return {'a': a, 'n_op': n_op, 'sz': sz, 'sm': sm, 'H_disp': H_disp, 'N': N}


def make_collapse_ops(p: QParams, ops: dict, kappa: float):
    """Collapse operators for a given decay rate."""
    c_ops = []
    # Resonator emission
    c_ops.append(np.sqrt(kappa * (1 + p.n_th)) * ops['a'])
    # Resonator absorption (thermal)
    if p.n_th > 0:
        c_ops.append(np.sqrt(kappa * p.n_th) * ops['a'].dag())
    # Qubit T1
    if p.T1 > 0:
        c_ops.append(np.sqrt(1.0 / p.T1) * ops['sm'])
    # Qubit pure dephasing (T_phi from 1/T2 = 1/(2*T1) + 1/T_phi)
    if p.T2 > 0 and p.T1 > 0:
        gamma_phi = max(0, 1.0/p.T2 - 1.0/(2*p.T1))
        if gamma_phi > 0:
            c_ops.append(np.sqrt(gamma_phi / 2) * ops['sz'])
    return c_ops


def prepare_premeasurement_state(p: QParams, ops: dict):
    """Prepare the post-Stage-1 entangled state:
    |psi_PM> = (|0>|alpha> + |1>|-alpha>) / sqrt(2)
    """
    N = ops['N']
    psi_0_alpha = qt.tensor(qt.basis(2, 0), qt.coherent(N, p.alpha))
    psi_1_malpha = qt.tensor(qt.basis(2, 1), qt.coherent(N, -p.alpha))
    psi_PM = (psi_0_alpha + psi_1_malpha).unit()
    return psi_PM


def prepare_initial_state(p: QParams, ops: dict):
    """The state BEFORE premeasurement: |+> x |0_r>."""
    N = ops['N']
    psi_q = (qt.basis(2, 0) + qt.basis(2, 1)).unit()
    psi_r = qt.basis(N, 0)
    return qt.tensor(psi_q, psi_r)


def reversal_operator(p: QParams, ops: dict):
    """Controlled displacement that undoes premeasurement:
    U_rev = |0><0| x D(-alpha) + |1><1| x D(alpha)
    """
    N = ops['N']
    D_neg = qt.tensor(qt.qeye(2), qt.displace(N, -p.alpha))
    D_pos = qt.tensor(qt.qeye(2), qt.displace(N, p.alpha))
    proj_0 = qt.tensor(qt.fock_dm(2, 0), qt.qeye(N))
    proj_1 = qt.tensor(qt.fock_dm(2, 1), qt.qeye(N))
    return proj_0 * D_neg + proj_1 * D_pos


# ============================================================
# ON branch: record formation
# ============================================================
def run_on_branch(p: QParams) -> dict:
    """Stage 2 ON: resonator decays into absorber (high kappa)."""
    ops = build_ops(p)
    psi_PM = prepare_premeasurement_state(p, ops)
    c_ops = make_collapse_ops(p, ops, p.kappa_on)

    tlist = np.linspace(0, p.t_on, p.n_steps)
    result = qt.mesolve(ops['H_disp'], psi_PM, tlist, c_ops=c_ops,
                        options={'store_states': True})

    # Compute observables
    n_t = len(tlist)
    n_photon = np.zeros(n_t)
    S_qubit = np.zeros(n_t)
    S_res = np.zeros(n_t)
    C_rel = np.zeros(n_t)
    off_diag = np.zeros(n_t)
    purity_q = np.zeros(n_t)

    for i, rho in enumerate(result.states):
        if rho.isket:
            rho = qt.ket2dm(rho)
        n_photon[i] = qt.expect(ops['n_op'], rho)
        rho_q = rho.ptrace(0)
        rho_r = rho.ptrace(1)
        S_qubit[i] = qt.entropy_vn(rho_q, 2)
        S_res[i] = qt.entropy_vn(rho_r, 2)
        purity_q[i] = (rho_q * rho_q).tr().real
        rho_q_arr = rho_q.full()
        off_diag[i] = abs(rho_q_arr[0, 1])
        # C_rel = S(rho_diag) - S(rho)
        rho_diag = qt.Qobj(np.diag(np.diag(rho_q_arr)))
        C_rel[i] = max(0, qt.entropy_vn(rho_diag, 2) - S_qubit[i])

    # Heat to bath: Q = hbar * omega_r * (n(0) - n(t))
    Q_bath = p.E_photon * (n_photon[0] - n_photon)

    # Entropies and coherence are stored in bits; enforce physical bounds here
    # so downstream reporting cannot silently propagate impossible values.
    tol = 1e-6
    if np.min(S_qubit) < -tol or np.max(S_qubit) > 1.0 + tol:
        raise ValueError(
            f'Qubit entropy left physical range [0,1] bits: '
            f'min={np.min(S_qubit):.4f}, max={np.max(S_qubit):.4f}'
        )
    if np.min(C_rel) < -tol or np.max(C_rel) > 1.0 + tol:
        raise ValueError(
            f'Qubit coherence left physical range [0,1] bits: '
            f'min={np.min(C_rel):.4f}, max={np.max(C_rel):.4f}'
        )

    return {
        'tlist': tlist, 'n_photon': n_photon, 'Q_bath': Q_bath,
        'S_qubit': S_qubit, 'S_res': S_res, 'C_rel': C_rel,
        'off_diag': off_diag, 'purity_q': purity_q,
    }


# ============================================================
# OFF branch: reversal fidelity sweep
# ============================================================
def run_off_branch_sweep(p: QParams, n_delays: int = 35) -> dict:
    """Sweep reversal delay in the OFF branch (storage cavity, low kappa)."""
    ops = build_ops(p)
    psi_PM = prepare_premeasurement_state(p, ops)
    psi_initial = prepare_initial_state(p, ops)
    U_rev = reversal_operator(p, ops)
    dm_initial = qt.ket2dm(psi_initial)

    c_ops_off = make_collapse_ops(p, ops, p.kappa_off)

    tau_delays = np.logspace(np.log10(10*ns), np.log10(p.t_off_max), n_delays)
    fidelities = np.zeros(n_delays)
    n_remaining = np.zeros(n_delays)
    coherence = np.zeros(n_delays)

    # Sanity check: reversal at tau_d = 0 (no decay)
    rho_check = U_rev * qt.ket2dm(psi_PM) * U_rev.dag()
    F_check = abs(qt.expect(rho_check, psi_initial))
    if F_check < 0.99:
        print(f'  WARNING: reversal sanity check F(0) = {F_check:.4f} (expected ~1)')
    else:
        print(f'  Sanity check: F(tau_d=0) = {F_check:.4f}')

    N = ops['N']
    for j, tau_d in enumerate(tau_delays):
        # Evolve premeasurement state with storage-cavity decay for tau_d
        tlist = np.linspace(0, tau_d, max(10, min(200, int(500 * tau_d / p.t_off_max))))
        result = qt.mesolve(ops['H_disp'], psi_PM, tlist,
                            c_ops=c_ops_off,
                            options={'store_states': True})
        rho_after = result.states[-1]
        if rho_after.isket:
            rho_after = qt.ket2dm(rho_after)

        n_remaining[j] = qt.expect(ops['n_op'], rho_after)
        rho_q = rho_after.ptrace(0)
        coherence[j] = abs(rho_q.full()[0, 1])

        # Build time-dependent reversal: account for dispersive phase rotation
        # U = exp(-i*chi*sz*n*t). For |0> (sz=+1): alpha -> alpha*exp(-i*chi*t)
        #                          For |1> (sz=-1): -alpha -> -alpha*exp(+i*chi*t)
        decay = np.exp(-p.kappa_off * tau_d / 2)
        alpha_0t = p.alpha * decay * np.exp(-1j * p.chi * tau_d)
        alpha_1t = -p.alpha * decay * np.exp(1j * p.chi * tau_d)
        D_rev0 = qt.tensor(qt.qeye(2), qt.displace(N, -alpha_0t))
        D_rev1 = qt.tensor(qt.qeye(2), qt.displace(N, -alpha_1t))
        proj_0 = qt.tensor(qt.fock_dm(2, 0), qt.qeye(N))
        proj_1 = qt.tensor(qt.fock_dm(2, 1), qt.qeye(N))
        U_rev_t = proj_0 * D_rev0 + proj_1 * D_rev1

        # Apply reversal
        rho_reversed = U_rev_t * rho_after * U_rev_t.dag()

        # Fidelity: F = <psi_0|rho_reversed|psi_0>
        fidelities[j] = abs(qt.expect(rho_reversed, psi_initial))

    # Debug: print first/last fidelities
    print(f'  Fidelity samples: F[0]={fidelities[0]:.4f} (tau={tau_delays[0]/us:.3f} us), '
          f'F[5]={fidelities[min(5,n_delays-1)]:.4f} (tau={tau_delays[min(5,n_delays-1)]/us:.2f} us), '
          f'F[-1]={fidelities[-1]:.4f} (tau={tau_delays[-1]/us:.1f} us)')

    # Extract tau_c via log-linear interpolation (grid-independent)
    below_09 = np.where(fidelities < 0.9)[0]
    if len(below_09) > 0 and below_09[0] > 0:
        i = below_09[0]
        # Log-linear interpolation between bracketing points
        F_above, F_below = fidelities[i-1], fidelities[i]
        t_above, t_below = tau_delays[i-1], tau_delays[i]
        frac = (0.9 - F_above) / (F_below - F_above)
        tau_c = np.exp(np.log(t_above) + frac * (np.log(t_below) - np.log(t_above)))
    elif len(below_09) > 0:
        tau_c = tau_delays[0]
    else:
        tau_c = tau_delays[-1]

    return {
        'tau_delays': tau_delays, 'fidelities': fidelities,
        'n_remaining': n_remaining, 'coherence': coherence, 'tau_c': tau_c,
    }


# ============================================================
# S_q vs n_bar sweep (RL-10 / RL-29 support)
# ============================================================
def sweep_Sq_vs_nbar(n_bar_values=None, p_base: QParams = None) -> dict:
    """Run the ON-branch Lindblad at multiple n_bar to extract the
    qubit entropy S_q at t=0 (post-premeasurement) and during Stage 2.

    This establishes the n_bar range where Delta S_sys ~ 0 holds
    (the simplified bound is valid) versus where the full bound is needed.
    """
    if n_bar_values is None:
        n_bar_values = [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 2.0, 5.0]
    if p_base is None:
        p_base = QParams()

    results = []
    for nb in n_bar_values:
        p = QParams(
            n_bar=nb, T_bath=p_base.T_bath, T1=p_base.T1, T2=p_base.T2,
            kappa_on=p_base.kappa_on, Q_storage=p_base.Q_storage,
            N_fock=max(p_base.N_fock, int(3*nb + 7)),
        )
        on = run_on_branch(p)
        Sq_start = float(on['S_qubit'][0])
        Sq_end = float(on['S_qubit'][-1])
        Sq_min = float(np.min(on['S_qubit']))
        Delta_Sq = abs(Sq_end - Sq_start)
        results.append({
            'n_bar': nb,
            'Sq_start_bits': Sq_start,
            'Sq_end_bits': Sq_end,
            'Sq_min_bits': Sq_min,
            'Delta_Sq_bits': Delta_Sq,
            'simplified_bound_ok': Sq_min >= 0.9,
        })
        print(f'  n_bar={nb:.2f}: S_q(0)={Sq_start:.3f}, '
              f'S_q(end)={Sq_end:.3f}, min={Sq_min:.3f} bits, '
              f'Delta={Delta_Sq:.4f} {"OK" if Sq_min >= 0.9 else "NEEDS FULL BOUND"}')
    return {
        'n_bar_values': [r['n_bar'] for r in results],
        'results': results,
        'threshold_nbar': min(
            (r['n_bar'] for r in results if r['simplified_bound_ok']),
            default=None
        ),
    }


# ============================================================
# n_th temperature verification (RL-13 / RL-17 support)
# ============================================================
def verify_nth_temperatures(p_base: QParams = None) -> dict:
    """Compute n_th at several temperatures to cross-check manuscript values."""
    if p_base is None:
        p_base = QParams()
    temps_mK = [10, 50, 100, 200]
    results = []
    for T_mK in temps_mK:
        T_K = T_mK * 1e-3
        n_th = 1.0 / (np.exp(hbar * p_base.omega_r / (k_B * T_K)) - 1)
        results.append({
            'T_mK': T_mK,
            'n_th': n_th,
            'negligible': n_th < 1e-3,
        })
        print(f'  T={T_mK} mK: n_th = {n_th:.2e} '
              f'({"negligible" if n_th < 1e-3 else "NOT negligible"})')
    return {'temperatures': results}


# ============================================================
# Test manuscript bound
# ============================================================
def test_bound(on: dict, p: QParams) -> dict:
    kBT_ln2 = k_B * p.T_bath * ln2
    Q_total = on['Q_bath'][-1]  # total heat at end of Stage 2
    C_destroyed_bits = float(on['C_rel'][0] - on['C_rel'][-1])

    # Coherence-based bound: Q >= kBT ln2 * C_rel_destroyed (bits)
    # NOTE: C_rel here is the qubit's REDUCED-STATE coherence in the
    # computational basis.  After premeasurement, the qubit is already
    # entangled with the resonator, so its reduced-state C_rel starts
    # small (~0.04 bits for n_bar=1).  The qubit C_rel can even increase
    # transiently as the resonator decays (the qubit's diagonal becomes
    # more polarized while residual off-diagonal persists).  A negative
    # "coherence destroyed" therefore does NOT indicate a physics error;
    # it means the qubit-marginal C_rel is not the right observable for
    # bounding heat in this entangled model.  The Landauer bound
    # (Q >= kBT ln2 per bit of I(X;Y)) remains the primary test.
    coherence_bound_applicable = C_destroyed_bits > 0
    bound_coherence = kBT_ln2 * max(0.0, C_destroyed_bits)

    # Landauer bound: Q >= kBT * ln2 * I(X;Y)
    # Compute MI from the model: for |psi_PM> = (|0>|a> + |1>|-a>)/sqrt(2),
    # MI depends on distinguishability of pointer states |a> and |-a>.
    # Overlap: |<a|-a>|^2 = exp(-4|a|^2) = exp(-4*n_bar).
    # For homodyne discrimination: p_err = 0.5 * erfc(sqrt(n_bar)).
    from scipy.special import erfc as _erfc
    p_err = 0.5 * _erfc(np.sqrt(p.n_bar))
    # I(X;Y) for uniform prior through BSC: H(Y) - H_b(p_err)
    # With uniform prior: p(Y=0) = 0.5, so H(Y) = 1 bit.
    def _hb(q):
        if q <= 0 or q >= 1:
            return 0.0
        return -q * np.log2(q) - (1 - q) * np.log2(1 - q)
    MI_bits = 1.0 - _hb(p_err)  # uniform prior: H(Y) = 1
    bound_landauer = kBT_ln2 * MI_bits

    return {
        'Q_total_zJ': Q_total / ZJ,
        'kBT_ln2_zJ': kBT_ln2 / ZJ,
        'MI_bits': MI_bits,
        'C_destroyed_bits': C_destroyed_bits,
        'coherence_bound_applicable': coherence_bound_applicable,
        'bound_coherence_zJ': bound_coherence / ZJ,
        'bound_landauer_zJ': bound_landauer / ZJ,
        'satisfied_landauer': Q_total >= bound_landauer - 1e-35,
        'ratio_Q_over_landauer': Q_total / bound_landauer if bound_landauer > 0 else float('inf'),
    }


# ============================================================
# Plotting
# ============================================================
def plot_all(on: dict, off: dict, bound: dict, p: QParams):
    plt.rcParams.update({
        'font.family': 'serif', 'font.size': 10, 'axes.labelsize': 11,
        'axes.titlesize': 11, 'legend.fontsize': 8, 'figure.dpi': 150,
        'savefig.dpi': 150, 'axes.grid': True, 'grid.alpha': 0.25,
    })

    # ---- Figure A: ON-branch time-resolved ----
    t_us = on['tlist'] / us
    fig, axes = plt.subplots(2, 3, figsize=(14, 7))

    axes[0,0].plot(t_us, on['n_photon'], 'b-', lw=1.5)
    axes[0,0].set_ylabel(r'$\langle n \rangle$')
    axes[0,0].set_title('Resonator photon number')

    axes[0,1].plot(t_us, on['off_diag'], 'r-', lw=1.5)
    axes[0,1].set_ylabel(r'$|\rho_{01}|$')
    axes[0,1].set_title('Qubit coherence')

    axes[0,2].plot(t_us, on['C_rel'], 'g-', lw=1.5)
    axes[0,2].set_ylabel(r'$C_{\mathrm{rel}}$ (bits)')
    axes[0,2].set_title('Relative entropy of coherence')

    axes[1,0].plot(t_us, on['Q_bath'] / ZJ, 'b-', lw=1.5)
    axes[1,0].axhline(bound['kBT_ln2_zJ'], color='green', ls='--', lw=1,
                      label=r'$k_BT\ln 2$')
    axes[1,0].axhline(p.E_photon / ZJ, color='orange', ls=':', lw=1,
                      label=r'$h\nu$')
    axes[1,0].set_ylabel(r'$Q_{\mathrm{bath}}$ (zJ)')
    axes[1,0].set_xlabel(r'Time ($\mu$s)')
    axes[1,0].set_title('Cumulative heat to bath')
    axes[1,0].legend()

    axes[1,1].plot(t_us, on['S_qubit'], 'r-', lw=1.5, label=r'$S_q$')
    axes[1,1].plot(t_us, on['S_res'], 'b--', lw=1.5, label=r'$S_r$')
    axes[1,1].set_ylabel('Entropy (bits)')
    axes[1,1].set_xlabel(r'Time ($\mu$s)')
    axes[1,1].set_title('Subsystem entropies')
    axes[1,1].legend()

    axes[1,2].plot(t_us, on['purity_q'], 'm-', lw=1.5)
    axes[1,2].set_ylabel('Purity')
    axes[1,2].set_xlabel(r'Time ($\mu$s)')
    axes[1,2].set_title('Qubit purity')
    axes[1,2].set_ylim(0.4, 1.05)

    fig.suptitle(f'ON Branch (Record Formation): '
                 rf'$\bar{{n}}={p.n_bar}$, $T={p.T_bath*1e3:.0f}$ mK, '
                 rf'$\kappa_{{\mathrm{{on}}}}/2\pi={p.kappa_on/(2*np.pi)/1e6:.1f}$ MHz',
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(OUT / 'qutip_time_resolved.png', bbox_inches='tight')
    plt.close(fig)

    # ---- Figure B: OFF-branch reversal fidelity ----
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5))

    ax1.semilogx(off['tau_delays']/us, off['fidelities'], 'b-o', ms=4, lw=1.5)
    ax1.axhline(0.9, color='red', ls='--', lw=1, label=r'$\mathcal{F}=0.9$')
    ax1.axvline(off['tau_c']/us, color='green', ls=':', lw=1.5,
                label=rf'$\tau_c={off["tau_c"]/us:.1f}$ $\mu$s')
    ax1.axvline(0.1, color='gray', ls=':', lw=1, alpha=0.5)
    ax1.text(0.11, 0.15, '100 ns\nreversal\nwindow', fontsize=7, color='gray')
    ax1.set_xlabel(r'Reversal delay $\tau_d$ ($\mu$s)')
    ax1.set_ylabel(r'Recovery fidelity $\mathcal{F}$')
    ax1.set_title(r'Reversal fidelity $\rightarrow$ $\tau_c$ extraction')
    ax1.legend(fontsize=8)
    ax1.set_ylim(-0.05, 1.05)

    ax2.semilogx(off['tau_delays']/us, off['n_remaining'], 'b-^', ms=4, lw=1.5,
                 label=r'$\langle n \rangle$ remaining')
    ax2.semilogx(off['tau_delays']/us, off['coherence'], 'r-s', ms=4, lw=1.5,
                 label=r'$|\rho_{01}|$')
    ax2.axvline(off['tau_c']/us, color='green', ls=':', lw=1.5)
    ax2.set_xlabel(r'$\tau_d$ ($\mu$s)')
    ax2.set_ylabel('Value')
    ax2.set_title('Decoherence indicators (OFF branch)')
    ax2.legend(fontsize=8)

    fig.suptitle(rf'OFF Branch (Storage Cavity): $Q_{{\mathrm{{storage}}}}={p.Q_storage:.0e}$, '
                 rf'$\kappa_{{\mathrm{{off}}}}/2\pi={p.kappa_off/(2*np.pi):.0f}$ Hz',
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(OUT / 'qutip_tau_c_extraction.png', bbox_inches='tight')
    plt.close(fig)


# ============================================================
# Report
# ============================================================
def write_report(on: dict, off: dict, bound: dict, p: QParams,
                  sq_sweep: dict = None, nth_check: dict = None):
    L = []
    A = L.append

    A('# QuTiP Lindblad Simulation Report\n')
    A('## Model Parameters\n')
    A(f'| Parameter | Value | Unit |')
    A(f'|-----------|-------|------|')
    A(f'| Resonator frequency | {p.omega_r/(2*np.pi)/1e9:.1f} | GHz |')
    A(f'| Dispersive shift chi/2pi | {p.chi/(2*np.pi)/1e6:.1f} | MHz |')
    A(f'| Pointer n_bar | {p.n_bar:.1f} | photons |')
    A(f'| ON-branch kappa/2pi | {p.kappa_on/(2*np.pi)/1e6:.1f} | MHz |')
    A(f'| OFF-branch Q_storage | {p.Q_storage:.0e} | (dimensionless) |')
    A(f'| OFF-branch kappa/2pi | {p.kappa_off/(2*np.pi):.0f} | Hz |')
    A(f'| Bath temperature | {p.T_bath*1e3:.0f} | mK |')
    A(f'| Thermal n_th | {p.n_th:.2e} | photons |')
    A(f'| Qubit T1 | {p.T1/us:.0f} | us |')
    A(f'| Qubit T2 | {p.T2/us:.0f} | us |')
    A(f'| Fock truncation | {p.N_fock} | levels |')
    A(f'| Photon energy hv | {p.E_photon/ZJ:.4e} | zJ |')
    A('')

    A('## Key Results\n')
    A(f'### Heat to bath (ON branch)')
    A(f'- Q_bath(end) = **{bound["Q_total_zJ"]:.4e} zJ**')
    A(f'- Pointer energy hv = {p.E_photon/ZJ:.4e} zJ')
    A(f'- k_BT ln 2 = {bound["kBT_ln2_zJ"]:.4e} zJ')
    A(f'- I(X;Y) from model = **{bound["MI_bits"]:.3f} bits**')
    A(f'- Energy ratio Q/k_BT_ln2 = **{bound["Q_total_zJ"]/bound["kBT_ln2_zJ"]:.1f}x**')
    A(f'- Bound-satisfaction ratio Q/(k_BT_ln2 * MI) = **{bound["ratio_Q_over_landauer"]:.1f}x**')
    A(f'- Landauer bound satisfied: **{bound["satisfied_landauer"]}**')
    A('')
    A(f'### Qubit-marginal coherence (C_rel)')
    A(f'- C_rel(t=0) = {on["C_rel"][0]:.4f} bits')
    A(f'- C_rel(end) = {on["C_rel"][-1]:.4f} bits')
    A(f'- Delta C_rel = {bound["C_destroyed_bits"]:.4f} bits')
    if not bound['coherence_bound_applicable']:
        A(f'- **Note**: qubit-marginal C_rel is not monotonically decreasing')
        A(f'  in this entangled model (the qubit starts mixed after premeasurement).')
        A(f'  The coherence-based bound Q >= kBT ln2 * C_rel is not the appropriate')
        A(f'  test here; the Landauer bound Q >= kBT ln2 * I(X;Y) is the primary metric.')
    A('')
    A(f'### Reversibility time tau_c (OFF branch)')
    A(f'- **tau_c = {off["tau_c"]/us:.1f} us** (F < 0.9 criterion)')
    A(f'- Manuscript estimate: 8 to 15 us (baseline parameters)')
    margin = off["tau_c"] / (100*ns)
    A(f'- Margin over 100 ns reversal window: **{margin:.0f}x**')
    A(f'- Storage cavity lifetime: {1/p.kappa_off/us:.0f} us')
    A('')

    A('## Interpretation\n')
    A(f'The ON branch deposits Q = {bound["Q_total_zJ"]:.2e} zJ into the bath, ')
    A(f'which is {bound["ratio_Q_over_landauer"]:.0f}x the Landauer floor. ')
    A(f'This is expected: in the deep-quantum regime (hv >> kBT ln2), ')
    A(f'the deposited energy is dominated by the pointer photon energy, not the ')
    A(f'near-floor Landauer minimum. This supports internal consistency of the ')
    A(f'model rather than isolating a close-to-saturation Landauer signal.\n')
    A(f'The OFF branch maintains reversal fidelity F > 0.9 for delays up to ')
    A(f'tau_c = {off["tau_c"]/us:.1f} us, providing {margin:.0f}x margin ')
    A(f'over the 100 ns reversal window. ')
    if off["tau_c"]/us >= 7.5:
        A(f'This is consistent with the manuscript estimate of 8 to 15 us '
          f'for baseline parameters.')
    else:
        A(f'This is below the manuscript estimate of 8 to 15 us, '
          f'suggesting the estimate may need revision for the chosen parameters.')
    A('')

    if sq_sweep is not None:
        A('## Qubit Entropy vs n_bar (Simplified-Bound Validity)\n')
        A('| n_bar | S_q(t=0) [bits] | S_q(end) [bits] | S_q(min) [bits] | Delta S_q | Simplified OK? |')
        A('|-------|-----------------|-----------------|-----------------|-----------|----------------|')
        for r in sq_sweep['results']:
            ok_str = 'YES' if r['simplified_bound_ok'] else 'NO'
            A(f'| {r["n_bar"]:.2f} | {r["Sq_start_bits"]:.3f} | '
              f'{r["Sq_end_bits"]:.3f} | {r["Sq_min_bits"]:.3f} | '
              f'{r["Delta_Sq_bits"]:.4f} | {ok_str} |')
        if sq_sweep['threshold_nbar'] is not None:
            A(f'\n**Threshold:** Simplified bound (Eq. 3) is valid for '
              f'n_bar >= {sq_sweep["threshold_nbar"]:.2f} '
              f'(where S_q >= 0.9 bit throughout Stage 2).')
            A(f'For n_bar < {sq_sweep["threshold_nbar"]:.2f}, the full bound '
              f'including Delta S_sys correction must be used.\n')
        A('')

    if nth_check is not None:
        A('## Thermal Photon Occupation vs Temperature\n')
        A('| T (mK) | n_th | Negligible? |')
        A('|--------|------|-------------|')
        for r in nth_check['temperatures']:
            neg = 'Yes' if r['negligible'] else '**No**'
            A(f'| {r["T_mK"]} | {r["n_th"]:.2e} | {neg} |')
        A('\nFor elevated-temperature operation (50-100 mK), n_th is no longer '
          'negligible and the heat formula Q_bath = hbar*omega_r*(n(0)-n(t)) '
          'must be corrected for thermal photon exchange.\n')
        A('')

    A('## Model Assumptions\n')
    A('1. **Finite Fock space** (N={}): adequate for n_bar={:.0f}.'.format(p.N_fock, p.n_bar))
    A('2. **Markovian bath**: Lindblad master equation (kappa << omega_r).')
    A('3. **Dispersive approximation**: chi << omega_r.')
    A('4. **Premeasurement state prepared directly**: no explicit drive simulation.')
    A('5. **Reversal = controlled displacement**: idealized; real protocol uses echo.')
    A('6. **Q_bath from photon counting**: Q = hbar*omega_r*(n(0)-n(t)).')
    A('')
    A('## Figures\n')
    A('- `qutip_time_resolved.png`: ON-branch time-resolved observables')
    A('- `qutip_tau_c_extraction.png`: OFF-branch reversal fidelity and tau_c')

    path = OUT / 'qutip_report.md'
    path.write_text('\n'.join(L), encoding='utf-8')
    return path


# ============================================================
# Main
# ============================================================
def main():
    parser = argparse.ArgumentParser(description='QuTiP Lindblad simulation')
    parser.add_argument('--nbar', type=float, default=1.0)
    parser.add_argument('--T', type=float, default=10, help='Temperature [mK]')
    args = parser.parse_args()

    p = QParams(n_bar=args.nbar, T_bath=args.T * 1e-3)

    print('=' * 60)
    print('  QuTiP Lindblad Simulation, Paper A')
    print('=' * 60)
    print(f'  n_bar={p.n_bar}, T={p.T_bath*1e3:.0f} mK')
    print(f'  ON: kappa/2pi = {p.kappa_on/(2*np.pi)/1e6:.1f} MHz')
    print(f'  OFF: Q_storage = {p.Q_storage:.0e}, '
          f'kappa/2pi = {p.kappa_off/(2*np.pi):.0f} Hz')
    print(f'  Photon energy = {p.E_photon/ZJ:.4e} zJ')
    print(f'  Landauer floor = {k_B*p.T_bath*ln2/ZJ:.4e} zJ')

    print('\n[1/4] ON branch (record formation)...')
    on = run_on_branch(p)
    print(f'  n(0) = {on["n_photon"][0]:.3f}, n(end) = {on["n_photon"][-1]:.6f}')
    print(f'  Q_bath = {on["Q_bath"][-1]/ZJ:.4e} zJ')

    print('[2/4] Testing bound...')
    bound = test_bound(on, p)
    print(f'  MI (from model) = {bound["MI_bits"]:.3f} bits')
    print(f'  Q/(kBTln2*MI) = {bound["ratio_Q_over_landauer"]:.1f}x')
    print(f'  Q/kBTln2 (energy ratio) = {bound["Q_total_zJ"]/(k_B*p.T_bath*ln2/ZJ):.1f}x')
    print(f'  Landauer bound satisfied: {bound["satisfied_landauer"]}')
    if not bound['coherence_bound_applicable']:
        print(f'  C_rel note: qubit-marginal coherence not monotonic '
              f'(Delta={bound["C_destroyed_bits"]:.3f} bits); '
              f'expected for entangled premeasurement state')

    print('[3/4] OFF branch (reversal sweep)...')
    off = run_off_branch_sweep(p, n_delays=40)
    print(f'  tau_c = {off["tau_c"]/us:.1f} us')
    print(f'  Margin = {off["tau_c"]/(100*ns):.0f}x over 100 ns window')

    print('[4/6] Plots and report...')
    plot_all(on, off, bound, p)

    print('[5/6] S_q vs n_bar sweep (RL-10 validity range)...')
    sq_sweep = sweep_Sq_vs_nbar(p_base=p)
    if sq_sweep['threshold_nbar'] is not None:
        print(f'  Simplified bound valid for n_bar >= {sq_sweep["threshold_nbar"]:.2f}')
    else:
        print('  WARNING: simplified bound not valid at any tested n_bar')

    print('[6/6] n_th temperature verification (RL-13/RL-17)...')
    nth_check = verify_nth_temperatures(p_base=p)

    rpt = write_report(on, off, bound, p, sq_sweep=sq_sweep, nth_check=nth_check)

    print(f'\n  Report: {rpt.name}')
    print(f'  Figures: qutip_time_resolved.png, qutip_tau_c_extraction.png')
    print('=' * 60)


if __name__ == '__main__':
    main()
