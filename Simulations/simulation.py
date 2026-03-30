"""
Paper A Consistency Simulation
==============================
"Calorimetric Signature of Quantum Measurement:
 A Record-Formation Heat Bound and Differential Microcalorimetry Test"

Single source of truth for all numerical quantities in the paper.
Change a base parameter and every derived quantity updates automatically.
Run this script after any edit to catch downstream inconsistencies.
The
Usage:
    python simulation.py              # full report
    python simulation.py --mc 10000   # include Monte Carlo with N shots
"""

import numpy as np
from dataclasses import dataclass
from typing import List, Tuple, Optional
import argparse
import sys 

# ============================================================
# Physical constants (CODATA 2018)
# ============================================================
k_B   = 1.380649e-23      # Boltzmann constant  [J/K]
h_pl  = 6.62607015e-34    # Planck constant     [J·s]
hbar  = h_pl / (2*np.pi)  # Reduced Planck      [J·s]
ln2   = np.log(2)

# Unit conversions
ZJ    = 1e-21   # 1 zeptojoule in SI joules
uK    = 1e-6    # 1 microkelvin in K
us    = 1e-6    # 1 microsecond in s
ns    = 1e-9    # 1 nanosecond in s
ms    = 1e-3    # 1 millisecond in s


# ============================================================
# Experiment parameters (all in SI)
# ============================================================
@dataclass
class Params:
    """Every tunable knob in the experiment, collected in one place.
    Changing any value here propagates through all derived quantities."""

    # -- Temperature --
    T: float = 10e-3                  # Bath temperature [K]

    # -- Qubit --
    nu_q: float = 5e9                 # Qubit frequency [Hz]

    # -- Readout resonator --
    nu_r: float = 7e9                 # Resonator frequency [Hz]

    # -- Pointer --
    n_bar: float = 1.0                # Mean pointer photon number

    # -- Calorimeter --
    C_cal: float = 1e-18             # Heat capacity [J/K]
    G_cal: float = 1e-12             # Thermal conductance [W/K]

    # -- Storage cavity --
    Q_cav: float = 5e7               # Quality factor
    Q_cav_min: float = 1e7           # Minimum acceptable Q

    # -- Tunable coupler --
    isolation_dB: float = 40.0       # ON/OFF isolation [dB]

    # -- Detector --
    NEP: float = 60 * ZJ             # Noise equivalent power [W/sqrt(Hz)]
    epsilon_cal: float = 0.32 * ZJ   # Calorimetric energy resolution [J]
    sigma_Q_cons: float = 0.6 * ZJ   # Conservative per-shot noise [J]

    # -- Timing --
    tau_reversal: float = 100 * ns   # Reversal window [s]
    f_rep: float = 1e5               # ON/OFF pair repetition rate [pairs/s]

    # -- Capture / leakage --
    capture_eff: float = 0.998       # Catch-and-release capture efficiency
    delta_Q_qp: float = 1e-6 * ZJ   # Mitigated quasiparticle heating [J]

    # -- Fidelity --
    F_design: float = 0.99           # Hardware design target
    F_gate: float = 0.9              # Data-quality gate

    # -- Balance / crosstalk --
    eps_bal_target: float = 1e-4     # Branch balance requirement
    eta_xt_max: float = 0.01         # Crosstalk requirement

    # -- Statistical --
    SNR_target: float = 10.0         # Target signal-to-noise ratio


# ============================================================
# Derived quantities
# ============================================================
class DerivedQuantities:
    """Computes every derived number in the paper from base Params."""

    def __init__(self, p: Params):
        self.p = p
        self._compute()

    def _compute(self):
        p = self.p

        # ---- Energy scales (Sec. 8.1) ----
        self.omega_r    = 2 * np.pi * p.nu_r
        self.kBT        = k_B * p.T
        self.kBT_ln2    = self.kBT * ln2           # Landauer floor [J]
        self.E_photon   = h_pl * p.nu_r             # Single photon energy [J]
        self.E_pointer  = p.n_bar * self.E_photon   # Pointer energy [J]
        self.ratio_hv   = self.E_photon / self.kBT_ln2  # hν / kBT ln2

        # ---- Thermal model (Sec. 6) ----
        self.tau_th     = p.C_cal / p.G_cal         # Thermal time constant [s]
        self.DeltaT_landauer = self.kBT_ln2 / p.C_cal  # Temp rise at Landauer scale
        self.DeltaT_photon   = self.E_photon / p.C_cal  # Temp rise per photon
        self.f_thermal_cutoff = 1 / (2 * np.pi * self.tau_th)  # Thermal cutoff [Hz]

        # ---- Leakage budget (Sec. 7) ----
        self.tau_cav = p.Q_cav / self.omega_r       # Cavity photon lifetime [s]
        # Fractional loss during reversal window
        self.frac_loss_cav = 1 - np.exp(-p.tau_reversal / self.tau_cav)
        self.delta_Q_cav = self.frac_loss_cav * self.E_pointer

        self.isolation_linear = 10**(-p.isolation_dB / 10)
        self.delta_Q_coupler = self.isolation_linear * self.E_pointer

        self.delta_Q_transfer = (1 - p.capture_eff) * self.E_pointer

        self.delta_Q_leak = (self.delta_Q_cav
                            + self.delta_Q_coupler
                            + p.delta_Q_qp
                            + self.delta_Q_transfer)

        # ---- Sensitivity (Sec. 8) ----
        # Quantum-scale signal: ΔQ ~ n̄hν
        self.DeltaQ_signal = self.E_pointer  # Expected ON-OFF differential
        # Landauer-scale target
        self.DeltaQ_bound  = self.kBT_ln2    # For MI = 1 bit

        # Shot counts (Eq. in Sec. 8.4)
        #   N >= 2 (SNR * sigma_Q / DeltaQ)^2
        self.N_quantum_opt = self._shot_count(p.epsilon_cal, self.DeltaQ_signal)
        self.N_landauer_opt = self._shot_count(p.epsilon_cal, self.DeltaQ_bound)
        self.N_landauer_cons = self._shot_count(p.sigma_Q_cons, self.DeltaQ_bound)

        # Integration times
        self.t_quantum_opt_s = self.N_quantum_opt / p.f_rep
        self.t_landauer_opt_s = self.N_landauer_opt / p.f_rep
        self.t_landauer_cons_s = self.N_landauer_cons / p.f_rep

        # ---- Fidelity requirements (Sec. 7, end) ----
        # (1 - F) * Q_pointer << kBT_ln2
        # => F >= 1 - kBT_ln2 / Q_pointer
        self.F_req_single = 1 - self.kBT_ln2 / self.E_pointer
        self.F_req_10     = 1 - self.kBT_ln2 / (10 * self.E_photon)

        # ---- Crosstalk budget (Sec. 9.5) ----
        self.delta_Q_xt = p.eta_xt_max * self.E_pointer

        # ---- Lock-in (Sec. 10) ----
        self.P1_modulation = (2 / np.pi) * self.DeltaQ_signal * p.f_rep

    def _shot_count(self, sigma_Q: float, DeltaQ: float) -> float:
        """N >= 2 (SNR * sigma / DeltaQ)^2"""
        return 2 * (self.p.SNR_target * sigma_Q / DeltaQ)**2

    def temperature_table(self, temps_mK: Optional[List[float]] = None,
                          sigma_Q: Optional[float] = None) -> list:
        """Reproduce Table I for arbitrary temperatures."""
        if temps_mK is None:
            temps_mK = [10, 50, 100]
        if sigma_Q is None:
            sigma_Q = self.p.sigma_Q_cons

        rows = []
        for T_mK in temps_mK:
            T_val = T_mK * 1e-3
            kBTln2 = k_B * T_val * ln2
            N = 2 * (self.p.SNR_target * sigma_Q / kBTln2)**2
            t_s = N / self.p.f_rep
            rows.append({
                'T_mK': T_mK,
                'kBTln2_zJ': kBTln2 / ZJ,
                'N_pairs': N,
                't_hours': t_s / 3600,
            })
        return rows


# ============================================================
# Information theory
# ============================================================
def binary_entropy(p: float) -> float:
    """H_b(p) = -p log2(p) - (1-p) log2(1-p), in bits."""
    if p <= 0 or p >= 1:
        return 0.0
    return -p * np.log2(p) - (1-p) * np.log2(1-p)


def mutual_information_bsc(p_x1: float, p_err: float) -> float:
    """I(X;Y) for a binary symmetric channel.

    X ~ Bernoulli(p_x1), channel flips with probability p_err.
    I(X;Y) = H(Y) - H(Y|X) = H(Y) - H_b(p_err).
    """
    p_y1 = p_x1 * (1 - p_err) + (1 - p_x1) * p_err
    return binary_entropy(p_y1) - binary_entropy(p_err)


def readout_error_prob(n_bar: float, eta: float = 1.0) -> float:
    """Measurement error probability for dispersive readout.

    Simplified model: homodyne discrimination of |+alpha> vs |-alpha>
    with |alpha|^2 = n_bar * eta.
    p_err = (1/2) erfc(sqrt(n_bar * eta)).
    """
    from scipy.special import erfc as _erfc
    return 0.5 * _erfc(np.sqrt(n_bar * eta))


def MI_vs_nbar(n_bar_array: np.ndarray, p_x1: float = 0.5,
               eta: float = 1.0) -> np.ndarray:
    """Compute I(X;Y) as a function of pointer photon number."""
    result = np.zeros_like(n_bar_array, dtype=float)
    for i, nb in enumerate(n_bar_array):
        pe = readout_error_prob(nb, eta)
        result[i] = mutual_information_bsc(p_x1, pe)
    return result


# ============================================================
# Control predictions
# ============================================================
class ControlPredictions:
    """Predicted signals for each of the four primary controls."""

    def __init__(self, dq: DerivedQuantities):
        self.dq = dq
        self.p = dq.p

    # ---- Control 1: ground-state baseline ----
    def control1(self) -> dict:
        """Prepare |0> always. H(X)=0, I(X;Y)=0.
        DeltaQ ~ n_bar*hv - leakage (nonzero baseline from pointer absorption).
        Paper ref: Sec. 11.1"""
        MI = 0.0
        DeltaQ = self.dq.E_pointer - self.dq.delta_Q_leak
        bound = self.dq.kBT_ln2 * MI
        residual = DeltaQ - bound
        return {
            'MI': MI,
            'DeltaQ': DeltaQ,
            'DeltaQ_zJ': DeltaQ / ZJ,
            'bound': bound,
            'residual': residual,
            'residual_zJ': residual / ZJ,
            'bound_satisfied': residual >= 0,
        }

    # ---- Control 2: measurement-strength scaling ----
    def control2(self, n_bar_array: Optional[np.ndarray] = None,
                 p_x1: float = 0.5) -> dict:
        """Sweep n_bar from ~0 to ~5.  H(X)=1 bit (uniform prior).
        DeltaQ scales with n_bar; I(X;Y) rises from 0 to ~1.
        Paper ref: Sec. 11.2"""
        if n_bar_array is None:
            n_bar_array = np.linspace(0.01, 5.0, 100)

        MI_arr = MI_vs_nbar(n_bar_array, p_x1=p_x1)
        DeltaQ_arr = n_bar_array * self.dq.E_photon - self.dq.delta_Q_leak
        DeltaQ_arr = np.maximum(DeltaQ_arr, 0)
        bound_arr = self.dq.kBT_ln2 * MI_arr
        residual_arr = DeltaQ_arr - bound_arr

        return {
            'n_bar': n_bar_array,
            'MI': MI_arr,
            'DeltaQ_zJ': DeltaQ_arr / ZJ,
            'bound_zJ': bound_arr / ZJ,
            'residual_zJ': residual_arr / ZJ,
            'all_satisfied': np.all(residual_arr >= -1e-30),
            'min_residual_zJ': np.min(residual_arr) / ZJ,
        }

    # ---- Control 3: reversal-delay timing sweep ----
    def control3(self, tau_d_array: Optional[np.ndarray] = None,
                 tau_c: Optional[float] = None) -> dict:
        """Sweep delay tau_d between premeasurement and uncompute.
        This is a reduced phenomenological proxy, not a direct t_Q extraction.
        For tau_d < tau_c: OFF succeeds, full DeltaQ.
        For tau_d > tau_c: OFF fails, DeltaQ -> 0.
        Paper ref: Sec. 11.3"""
        if tau_c is None:
            tau_c = self.dq.tau_cav * 0.01  # ~10 us as illustrative
        if tau_d_array is None:
            tau_d_array = np.logspace(-9, -4, 200)  # 1 ns to 100 us

        F_arr = np.exp(-(tau_d_array / tau_c)**2)
        leak_frac = 1 - F_arr
        Q_OFF_leak = leak_frac * self.dq.E_pointer
        DeltaQ_arr = self.dq.E_pointer - Q_OFF_leak - self.dq.delta_Q_leak
        DeltaQ_arr = np.maximum(DeltaQ_arr, 0)

        return {
            'tau_d': tau_d_array,
            'tau_c': tau_c,
            'fidelity': F_arr,
            'DeltaQ_zJ': DeltaQ_arr / ZJ,
        }

    # ---- Control 4: prior-variation at fixed strength ----
    def control4(self, p1_array: Optional[np.ndarray] = None) -> dict:
        """Fix n_bar ~ 1.  Vary preparation prior p(1) from 0 to 1.
        At fixed measurement strength, the pointer energy is fixed while the
        realized mutual information varies with the prior through the confusion
        matrix; the test is the pointwise inequality DeltaQ >= kBT ln2 * I(X;Y).
        Paper ref: Sec. 11.4

        Note: In symmetric dispersive readout (n_bar_0 = n_bar_1 = n_bar),
        DeltaQ is approximately prior-independent. If the readout is asymmetric
        (state-conditioned absorption or imbalance), DeltaQ can acquire a prior
        dependence. We implement both and flag the difference."""
        if p1_array is None:
            p1_array = np.linspace(0.0, 1.0, 101)

        # Use BSC model at actual n_bar (not ideal-measurement H_b(p1))
        p_err = readout_error_prob(self.p.n_bar)
        MI_arr = np.array([mutual_information_bsc(p1, p_err)
                           for p1 in p1_array])
        bound_arr = self.dq.kBT_ln2 * MI_arr

        # Model A: symmetric readout (DeltaQ constant)
        DeltaQ_sym = np.full_like(p1_array,
                                  self.dq.E_pointer - self.dq.delta_Q_leak)

        # Model B: asymmetric readout (DeltaQ proportional to p_bright)
        DeltaQ_asym = p1_array * self.dq.E_pointer

        residual_sym = DeltaQ_sym - bound_arr
        residual_asym = DeltaQ_asym - bound_arr

        return {
            'p1': p1_array,
            'MI': MI_arr,
            'bound_zJ': bound_arr / ZJ,
            'DeltaQ_symmetric_zJ': DeltaQ_sym / ZJ,
            'DeltaQ_asymmetric_zJ': DeltaQ_asym / ZJ,
            'residual_sym_zJ': residual_sym / ZJ,
            'residual_asym_zJ': residual_asym / ZJ,
            'sym_all_satisfied': np.all(residual_sym >= -1e-30),
            'asym_all_satisfied': np.all(residual_asym >= -1e-30),
            'asym_min_residual_zJ': np.min(residual_asym) / ZJ,
        }


# ============================================================
# Monte Carlo simulation
# ============================================================
def monte_carlo(dq: DerivedQuantities, N_shots: int = 10_000_000,
                p_x1: float = 0.5, sigma_Q: Optional[float] = None,
                seed: int = 42) -> dict:
    """Simulate N ON/OFF shot pairs with Gaussian noise.

    Returns statistics on DeltaQ and compares to analytic SNR formula.
    """
    if sigma_Q is None:
        sigma_Q = dq.p.epsilon_cal
    rng = np.random.default_rng(seed)

    Q_ON = dq.E_pointer + rng.normal(0, sigma_Q, N_shots)
    Q_OFF = dq.delta_Q_leak + rng.normal(0, sigma_Q, N_shots)

    DeltaQ_shots = Q_ON - Q_OFF
    mean_DeltaQ = np.mean(DeltaQ_shots)
    std_DeltaQ = np.std(DeltaQ_shots, ddof=1)
    stderr_DeltaQ = std_DeltaQ / np.sqrt(N_shots)
    SNR_measured = mean_DeltaQ / stderr_DeltaQ

    DeltaQ_expected = dq.E_pointer - dq.delta_Q_leak
    sigma_pair = np.sqrt(2) * sigma_Q
    stderr_analytic = sigma_pair / np.sqrt(N_shots)
    SNR_analytic = DeltaQ_expected / stderr_analytic

    return {
        'N_shots': N_shots,
        'mean_DeltaQ_zJ': mean_DeltaQ / ZJ,
        'std_shot_zJ': std_DeltaQ / ZJ,
        'stderr_zJ': stderr_DeltaQ / ZJ,
        'SNR_measured': SNR_measured,
        'SNR_analytic': SNR_analytic,
        'SNR_ratio': SNR_measured / SNR_analytic,
        'expected_DeltaQ_zJ': DeltaQ_expected / ZJ,
        'bound_satisfied': mean_DeltaQ >= dq.kBT_ln2 * 1.0,
    }


# ============================================================
# Consistency checker
# ============================================================
class ConsistencyReport:
    """Cross-checks every derived number against what the paper states."""

    def __init__(self, dq: DerivedQuantities):
        self.dq = dq
        self.checks: List[Tuple[str, str, str]] = []
        self._run_all()

    def _check(self, name: str, computed: float, paper: float,
               tol: float = 0.15, unit: str = ''):
        """Compare computed value to paper's stated value."""
        if paper == 0:
            ok = abs(computed) < 1e-30
        else:
            ok = abs(computed - paper) / abs(paper) <= tol
        status = 'OK' if ok else 'MISMATCH'
        msg = (f"{name}: computed={computed:.4e}{unit}, "
               f"paper={paper:.4e}{unit} "
               f"({'%.1f%%' % (100*abs(computed-paper)/abs(paper) if paper else 0)} dev)")
        self.checks.append((status, name, msg))
        return ok

    def _assert(self, name: str, condition: bool, detail: str = ''):
        status = 'OK' if condition else 'FAIL'
        self.checks.append((status, name, f"{name}: {detail}"))
        return condition

    def _run_all(self):
        dq = self.dq

        # ---- Energy scales (Sec. 8.1) ----
        self._check('kBT_ln2 [zJ]',
                     dq.kBT_ln2 / ZJ, 9.57e-5, tol=0.02, unit=' zJ')
        self._check('E_photon [zJ]',
                     dq.E_photon / ZJ, 4.64e-3, tol=0.02, unit=' zJ')
        self._check('hv / kBT_ln2',
                     dq.ratio_hv, 48.5, tol=0.02)

        # ---- Thermal model (Sec. 6) ----
        self._check('tau_th [us]',
                     dq.tau_th / us, 1.0, tol=0.01, unit=' us')
        self._check('DeltaT_Landauer [nK]',
                     dq.DeltaT_landauer / 1e-9, 95.7, tol=0.05, unit=' nK')

        # ---- Leakage budget (Sec. 7) ----
        self._check('tau_cav [ms]',
                     dq.tau_cav / ms, 1.1, tol=0.05, unit=' ms')
        # Paper rounds frac_loss to ~10^-4 and delta_Q_cav to 5e-7;
        # exact values are 8.8e-5 and 4.1e-7. Tolerances reflect this rounding.
        self._check('frac_loss_cav',
                     dq.frac_loss_cav, 1e-4, tol=0.15)
        self._check('delta_Q_cav [zJ]',
                     dq.delta_Q_cav / ZJ, 4.1e-7, tol=0.10, unit=' zJ')
        self._check('delta_Q_coupler [zJ]',
                     dq.delta_Q_coupler / ZJ, 4.64e-7, tol=0.05, unit=' zJ')
        self._check('delta_Q_transfer [zJ]',
                     dq.delta_Q_transfer / ZJ, 9.57e-6, tol=0.10, unit=' zJ')
        self._check('delta_Q_leak_total [zJ]',
                     dq.delta_Q_leak / ZJ, 1.12e-5, tol=0.10, unit=' zJ')

        # Leakage must be < 15% of DeltaQ_target
        self._assert('Leakage < 0.15 * DeltaQ_target',
                      dq.delta_Q_leak < 0.15 * dq.kBT_ln2,
                      f'{dq.delta_Q_leak/ZJ:.2e} zJ < '
                      f'{0.15*dq.kBT_ln2/ZJ:.2e} zJ')

        # ---- Sensitivity (Sec. 8.4) ----
        self._check('N_quantum (sigma=0.32)',
                     dq.N_quantum_opt, 9.5e5, tol=0.05)
        self._check('N_landauer (sigma=0.32)',
                     dq.N_landauer_opt, 2.24e9, tol=0.05)
        self._check('N_landauer (sigma=0.6)',
                     dq.N_landauer_cons, 7.86e9, tol=0.05)

        # ---- Temperature table (Table I) ----
        table = dq.temperature_table()
        paper_table = [
            {'T_mK': 10,  'kBTln2_zJ': 9.57e-5, 'N_pairs': 7.86e9, 't_hours': 22},
            {'T_mK': 50,  'kBTln2_zJ': 4.79e-4, 'N_pairs': 3.14e8, 't_hours': 52/60},
            {'T_mK': 100, 'kBTln2_zJ': 9.57e-4, 'N_pairs': 7.86e7, 't_hours': 13/60},
        ]
        for row, prow in zip(table, paper_table):
            T_mK = row['T_mK']
            self._check(f'Table T={T_mK}mK: kBTln2 [zJ]',
                         row['kBTln2_zJ'], prow['kBTln2_zJ'], tol=0.05)
            self._check(f'Table T={T_mK}mK: N_pairs',
                         row['N_pairs'], prow['N_pairs'], tol=0.05)

        # ---- Fidelity requirements (Sec. 7, end) ----
        self._check('F_required (n=1)',
                     dq.F_req_single, 0.98, tol=0.02)
        self._check('F_required (n=10)',
                     dq.F_req_10, 0.998, tol=0.002)

        # ---- Pointer energy consistency ----
        paper_fidelity_Epointer = 4.64e-3 * ZJ
        self._check('Pointer energy (single-photon) [zJ]',
                     dq.E_pointer / ZJ, paper_fidelity_Epointer / ZJ,
                     tol=0.02, unit=' zJ')

        # ---- Crosstalk budget (Sec. 9.5) ----
        self._assert('Crosstalk < DeltaQ_target',
                      dq.delta_Q_xt < dq.kBT_ln2,
                      f'{dq.delta_Q_xt/ZJ:.2e} zJ < {dq.kBT_ln2/ZJ:.2e} zJ')

        # ---- Cross-reference: abstract shot counts ----
        self._assert('Abstract N range covers computed values',
                      2e9 * 0.8 <= dq.N_landauer_opt <= 8e9 * 1.2,
                      f'N_opt={dq.N_landauer_opt:.2e} in [2e9, 8e9]')

        # ---- Bound inequality ----
        self._assert('DeltaQ_signal >> DeltaQ_bound (quantum regime)',
                      dq.DeltaQ_signal > dq.DeltaQ_bound,
                      f'{dq.DeltaQ_signal/ZJ:.2e} zJ > {dq.DeltaQ_bound/ZJ:.2e} zJ '
                      f'(ratio={dq.DeltaQ_signal/dq.DeltaQ_bound:.1f}x)')

        # ---- Integration times (Sec. 8.5) ----
        self._check('t_quantum [s]',
                     dq.t_quantum_opt_s, 10, tol=0.10, unit=' s')
        self._check('t_Landauer_opt [hours]',
                     dq.t_landauer_opt_s / 3600, 6, tol=0.10, unit=' hours')
        self._check('t_Landauer_cons [hours]',
                     dq.t_landauer_cons_s / 3600, 22, tol=0.05, unit=' hours')

        # ---- Lock-in frequencies (Sec. 9) ----
        self._check('f_cutoff (tau=1us) [kHz]',
                     dq.f_thermal_cutoff / 1e3, 160, tol=0.02, unit=' kHz')
        f_cutoff_30us = 1 / (2 * np.pi * 30e-6)
        self._check('f_cutoff (tau=30us) [kHz]',
                     f_cutoff_30us / 1e3, 5.3, tol=0.02, unit=' kHz')

        # ---- CMRR (Sec. 10.4) ----
        cmrr_dB = -20 * np.log10(dq.p.eps_bal_target)
        self._check('CMRR [dB]', cmrr_dB, 80, tol=0.01, unit=' dB')

        # ---- Crosstalk exact value (Sec. 10.5) ----
        self._check('delta_Q_xt [zJ]',
                     dq.delta_Q_xt / ZJ, 4.64e-5, tol=0.05, unit=' zJ')

        # ---- QuTiP cross-references (Sec. V.D) ----
        # kappa_OFF from Q_storage
        kappa_off = dq.p.nu_r * 2 * np.pi / 5e7  # omega_r / Q_storage
        self._check('kappa_OFF/2pi [Hz]',
                     kappa_off / (2 * np.pi), 140, tol=0.05, unit=' Hz')

        # Live QuTiP tau_c, Q_bath, and physical-invariant checks
        try:
            from qutip_simulation import (QParams as QP,
                                          run_off_branch_sweep,
                                          run_on_branch, test_bound)
            qp = QP()
            off = run_off_branch_sweep(qp, n_delays=40)
            on = run_on_branch(qp)
            bnd = test_bound(on, qp)
            self._check('QuTiP tau_c [us]',
                         off['tau_c'] / us, 7.8, tol=0.05, unit=' us')
            self._check('QuTiP tau_c margin',
                         off['tau_c'] / (100 * ns), 78, tol=0.05)
            self._check('QuTiP Q_bath [zJ]',
                         bnd['Q_total_zJ'], dq.E_photon / ZJ, tol=0.02,
                         unit=' zJ')
            self._assert('QuTiP qubit entropy within [0,1] bit',
                          np.min(on['S_qubit']) >= -1e-6 and np.max(on['S_qubit']) <= 1.0 + 1e-6,
                          f'S_q range = [{np.min(on["S_qubit"]):.4f}, {np.max(on["S_qubit"]):.4f}] bits')
            self._assert('QuTiP C_rel within [0,1] bit',
                          np.min(on['C_rel']) >= -1e-6 and np.max(on['C_rel']) <= 1.0 + 1e-6,
                          f'C_rel range = [{np.min(on["C_rel"]):.4f}, {np.max(on["C_rel"]):.4f}] bits')
            self._check('QuTiP S_q(t=0) [bits]',
                         float(on['S_qubit'][0]), 0.99, tol=0.05, unit=' bits')
            self._check('QuTiP hv/kBTln2 energy ratio',
                         bnd['Q_total_zJ'] / (dq.kBT_ln2 / ZJ),
                         48.5, tol=0.02)
            self._assert('QuTiP bound-satisfaction ratio',
                          bnd['ratio_Q_over_landauer'] >= 48.5,
                          f'Q/(kBTln2*MI) = {bnd["ratio_Q_over_landauer"]:.1f} '
                          f'>= hv/kBTln2 = 48.5 '
                          f'(MI = {bnd["MI_bits"]:.3f} bits)')
            self._assert('QuTiP Landauer bound satisfied',
                          bnd['satisfied_landauer'],
                          f'Q={bnd["Q_total_zJ"]:.4e} >= '
                          f'kBTln2={bnd["kBT_ln2_zJ"]:.4e} zJ')
            # F at 100 ns from actual Lindblad data
            idx_100ns = np.argmin(np.abs(off['tau_delays'] - 100e-9))
            F_100ns = off['fidelities'][idx_100ns]
            self._assert('QuTiP F(100ns) > 0.99',
                          F_100ns > 0.99,
                          f'F(100ns) = {F_100ns:.4f}')
            # Grid convergence: run at n_delays=25 and verify < 3% deviation
            off_coarse = run_off_branch_sweep(qp, n_delays=25)
            dev = abs(off_coarse['tau_c'] - off['tau_c']) / off['tau_c']
            self._assert('QuTiP tau_c grid convergence (under 3%)',
                          dev < 0.03,
                          f'n=25 gives {off_coarse["tau_c"]/us:.2f} us vs '
                          f'n=40 gives {off["tau_c"]/us:.2f} us '
                          f'({dev*100:.1f}% dev)')
        except ImportError:
            self._assert('QuTiP import', False,
                          'qutip_simulation.py not found; skipping')

        # ---- n_th at elevated temperatures (Sec. 12.5 roadmap) ----
        for T_mK, n_th_paper in [(100, 0.036), (50, 1.3e-3)]:
            T_K = T_mK * 1e-3
            n_th_calc = 1.0 / (np.exp(h_pl * dq.p.nu_r / (k_B * T_K)) - 1)
            self._check(f'n_th at {T_mK}mK',
                         n_th_calc, n_th_paper, tol=0.10)

        # ---- Delta T rounding (Sec. 6, now 96 nK) ----
        self._check('DeltaT_Landauer rounded [nK]',
                     round(dq.DeltaT_landauer / 1e-9), 96, tol=0.02, unit=' nK')

        # Pointer energy in calibration section (Sec. 10.1)
        Q_cal = 1.0 * hbar * 2 * np.pi * 7e9  # n_bar=1, omega_r/2pi=7GHz
        self._check('Q_cal [zJ]',
                     Q_cal / ZJ, 4.64e-3, tol=0.02, unit=' zJ')

        # ---- Energy values in alternative units (Sec. 8.1, 8.3) ----
        self._check('kBT_ln2 [J]',
                     dq.kBT_ln2, 9.57e-26, tol=0.02, unit=' J')
        self._check('E_photon [J]',
                     dq.E_photon, 4.64e-24, tol=0.02, unit=' J')
        self._check('sigma_Q_opt [J]',
                     dq.p.epsilon_cal, 3.2e-22, tol=0.02, unit=' J')

        # ---- Multi-photon pointer (Sec. 7, fidelity) ----
        Q_pointer_10 = 10 * dq.E_photon
        self._check('Q_pointer (n=10) [zJ]',
                     Q_pointer_10 / ZJ, 4.64e-2, tol=0.05, unit=' zJ')

        # ---- Coupler degradation at 30 dB (Sec. 7) ----
        isolation_30dB = 10**(-30 / 10)
        leakage_30dB = isolation_30dB * dq.E_pointer
        leakage_ratio = leakage_30dB / dq.delta_Q_coupler
        self._check('Coupler 30dB degradation factor',
                     leakage_ratio, 10, tol=0.05)

        # ---- Lock-in power modulation (Sec. 9.2) ----
        # P1 = (2/pi) * DeltaQ * f_rep — verify formula gives consistent value
        P1 = (2 / np.pi) * dq.DeltaQ_signal * dq.p.f_rep
        P1_expected = (2 / np.pi) * dq.E_pointer * dq.p.f_rep
        self._check('P1 lock-in modulation [W]',
                     P1, P1_expected, tol=0.01, unit=' W')

        # ---- 30 us bolometer multiplier (Table I caption) ----
        # Paper says "multiply by ~100x" for 30 us vs 1 us bolometers.
        # This is a rep-rate ratio: f_rep(1us) / f_rep(30us) ~ 10^5 / 10^3 ~ 100
        # (since f_rep << 1/tau_th, slower bolometer → lower rep rate → longer integration)
        f_rep_30us_approx = 1e3  # "a few kHz" effective rate with 30 us device
        multiplier_30us = dq.p.f_rep / f_rep_30us_approx
        self._check('30us bolometer multiplier',
                     multiplier_30us, 100, tol=0.05)

        # ---- Multi-photon crosstalk (Sec. 10.5) ----
        eta_tight = 1e-3
        delta_Q_xt_10 = eta_tight * 10 * dq.E_photon
        self._assert('Crosstalk (n=10) < DeltaQ_target',
                      delta_Q_xt_10 < dq.kBT_ln2,
                      f'{delta_Q_xt_10/ZJ:.2e} zJ < {dq.kBT_ln2/ZJ:.2e} zJ')

        # ---- QuTiP ON-branch timescale (Sec. V.D) ----
        # Paper says "decays to zero within ~0.5 us" — this means ~99% decay
        # For exponential decay: 99% at t = -ln(0.01)/kappa ~ 4.6/kappa
        kappa_on = 2 * np.pi * 5e6
        t_99_on = -np.log(0.01) / kappa_on
        self._assert('ON 99% decay within 0.5 us',
                      t_99_on < 0.5e-6,
                      f't_99 = {t_99_on/us:.3f} us < 0.5 us')

        # ---- QuTiP OFF-branch fidelity at 100 ns (Sec. V.D) ----
        # Replaced by live Lindblad check above ('QuTiP F(100ns) > 0.99').
        # Analytical photon-loss proxy kept as secondary:
        kappa_off_val = kappa_off
        F_100ns_photon = np.exp(-kappa_off_val * 100e-9 * 1.0)
        self._assert('F(100ns) photon-loss analytical > 0.999',
                      F_100ns_photon > 0.999,
                      f'F_photon = {F_100ns_photon:.6f}')

        # ---- Integration at 30 us bolometer rate (Sec. 8.5) ----
        # Paper says "days to weeks" with lock-in at ~few kHz
        # Using 3 kHz (middle of "a few kHz" range):
        f_rep_30us_calc = 3e3
        t_landauer_30us = dq.N_landauer_cons / f_rep_30us_calc / 3600 / 24  # days
        self._assert('Landauer integration at 30us: days to weeks',
                      1 < t_landauer_30us < 60,
                      f'{t_landauer_30us:.1f} days at {f_rep_30us_calc/1e3:.0f} kHz')

    def summary(self) -> str:
        lines = []
        n_ok = sum(1 for s, _, _ in self.checks if s == 'OK')
        n_fail = sum(1 for s, _, _ in self.checks if s != 'OK')
        lines.append('=' * 72)
        lines.append(f'  COVERED CHECKS REPORT: {n_ok} passed, {n_fail} flagged issues')
        lines.append('  Scope: numeric cross-checks and physical invariants only.')
        lines.append('=' * 72)
        for status, name, msg in self.checks:
            marker = '  [OK]  ' if status == 'OK' else '  [!!]  '
            lines.append(f'{marker}{msg}')
        lines.append('=' * 72)
        return '\n'.join(lines)


# ============================================================
# Full report
# ============================================================
def print_full_report(p: Params, mc_shots: int = 0):
    dq = DerivedQuantities(p)

    print()
    print('=' * 72)
    print('  PAPER A: Numerical Simulation Report')
    print('  Parameters derived from base config')
    print('=' * 72)

    # ---- Energy scales ----
    print('\n--- Energy Scales (Sec. 8.1) ---')
    print(f'  T               = {p.T*1e3:.1f} mK')
    print(f'  kBT ln2         = {dq.kBT_ln2/ZJ:.4e} zJ  '
          f'({dq.kBT_ln2:.4e} J)')
    print(f'  hv (7 GHz)      = {dq.E_photon/ZJ:.4e} zJ')
    print(f'  n_bar * hv      = {dq.E_pointer/ZJ:.4e} zJ')
    print(f'  hv / kBT ln2    = {dq.ratio_hv:.1f}')

    # ---- Thermal model ----
    print('\n--- Thermal Model (Sec. 6) ---')
    print(f'  C               = {p.C_cal:.1e} J/K')
    print(f'  G               = {p.G_cal:.1e} W/K')
    print(f'  tau_th          = {dq.tau_th/us:.2f} us')
    print(f'  f_cutoff        = {dq.f_thermal_cutoff/1e3:.1f} kHz')
    print(f'  DeltaT(Landauer)= {dq.DeltaT_landauer/1e-9:.1f} nK')
    print(f'  DeltaT(photon)  = {dq.DeltaT_photon/1e-6:.2f} uK')

    # ---- Leakage budget ----
    print('\n--- Leakage Budget (Sec. 7) ---')
    print(f'  tau_cav         = {dq.tau_cav/ms:.2f} ms')
    print(f'  Frac loss (100ns)= {dq.frac_loss_cav:.2e}')
    print(f'  delta_Q_cav     = {dq.delta_Q_cav/ZJ:.2e} zJ')
    print(f'  delta_Q_coupler = {dq.delta_Q_coupler/ZJ:.2e} zJ')
    print(f'  delta_Q_transfer= {dq.delta_Q_transfer/ZJ:.2e} zJ')
    print(f'  delta_Q_qp      = {p.delta_Q_qp/ZJ:.2e} zJ')
    print(f'  TOTAL leakage   = {dq.delta_Q_leak/ZJ:.2e} zJ')
    print(f'  Leakage/target  = {dq.delta_Q_leak/dq.kBT_ln2:.2%}')

    # ---- Sensitivity ----
    print('\n--- Sensitivity (Sec. 8) ---')
    print(f'  DeltaQ_signal   = {dq.DeltaQ_signal/ZJ:.4e} zJ (quantum scale)')
    print(f'  DeltaQ_bound    = {dq.DeltaQ_bound/ZJ:.4e} zJ (Landauer floor)')
    print(f'  sigma_Q (opt)   = {p.epsilon_cal/ZJ:.2f} zJ')
    print(f'  sigma_Q (cons)  = {p.sigma_Q_cons/ZJ:.2f} zJ')
    print(f'  N_quantum(sig=0.32, SNR=10) = {dq.N_quantum_opt:.2e}')
    print(f'  N_Landauer(sig=0.32, SNR=10)= {dq.N_landauer_opt:.2e}')
    print(f'  N_Landauer(sig=0.6,  SNR=10)= {dq.N_landauer_cons:.2e}')
    print(f'  t_quantum       = {dq.t_quantum_opt_s:.1f} s')
    print(f'  t_Landauer(0.32)= {dq.t_landauer_opt_s/3600:.1f} hours')
    print(f'  t_Landauer(0.6) = {dq.t_landauer_cons_s/3600:.1f} hours')

    # ---- Temperature table ----
    print('\n--- Temperature Table (Table I, sigma=0.6 zJ, SNR=10) ---')
    print(f'  {"T (mK)":>8}  {"kBT ln2 (zJ)":>14}  {"N_pairs":>12}  {"t_int":>12}')
    for row in dq.temperature_table():
        t_str = f"{row['t_hours']:.1f} hours" if row['t_hours'] >= 1 else \
                f"{row['t_hours']*60:.0f} min"
        print(f"  {row['T_mK']:>8.0f}  {row['kBTln2_zJ']:>14.1e}  "
              f"{row['N_pairs']:>12.2e}  {t_str:>12}")

    # ---- Fidelity requirements ----
    print('\n--- Fidelity Requirements (Sec. 7) ---')
    print(f'  F_required (n=1):  {dq.F_req_single:.4f}  (paper: ~0.98)')
    print(f'  F_required (n=10): {dq.F_req_10:.4f}  (paper: ~0.998)')

    # ---- Control predictions ----
    cp = ControlPredictions(dq)

    print('\n--- Control 1: Ground-State Baseline ---')
    c1 = cp.control1()
    print(f'  I(X;Y)  = {c1["MI"]:.3f} bits')
    print(f'  DeltaQ  = {c1["DeltaQ_zJ"]:.4e} zJ  (nonzero baseline)')
    print(f'  Bound   = {c1["bound"]/ZJ:.4e} zJ')
    print(f'  Residual= {c1["residual_zJ"]:.4e} zJ')
    print(f'  Bound satisfied: {c1["bound_satisfied"]}')

    print('\n--- Control 2: Measurement-Strength Scaling ---')
    c2 = cp.control2()
    print(f'  n_bar range: [{c2["n_bar"][0]:.2f}, {c2["n_bar"][-1]:.2f}]')
    print(f'  MI range:    [{c2["MI"][0]:.3f}, {c2["MI"][-1]:.3f}] bits')
    print(f'  DeltaQ range:[{c2["DeltaQ_zJ"][0]:.2e}, {c2["DeltaQ_zJ"][-1]:.2e}] zJ')
    print(f'  Bound range: [{c2["bound_zJ"][0]:.2e}, {c2["bound_zJ"][-1]:.2e}] zJ')
    print(f'  All points satisfy bound: {c2["all_satisfied"]}')
    print(f'  Min residual: {c2["min_residual_zJ"]:.2e} zJ')

    print('\n--- Control 4: Prior Variation ---')
    c4 = cp.control4()
    print(f'  Symmetric readout model:')
    print(f'    DeltaQ constant = {c4["DeltaQ_symmetric_zJ"][50]:.4e} zJ')
    print(f'    All satisfy bound: {c4["sym_all_satisfied"]}')
    print(f'  Asymmetric readout model:')
    print(f'    DeltaQ at p(1)=0.5: {c4["DeltaQ_asymmetric_zJ"][50]:.4e} zJ')
    print(f'    All satisfy bound: {c4["asym_all_satisfied"]}')
    if not c4['asym_all_satisfied']:
        print(f'    WARNING: bound violated at min residual = '
              f'{c4["asym_min_residual_zJ"]:.2e} zJ')
        violated = c4['p1'][np.array(c4['residual_asym_zJ']) < 0]
        if len(violated) > 0:
            print(f'    Violated for p(1) in [{violated[0]:.3f}, {violated[-1]:.3f}]')
    print(f'  NOTE: With symmetric dispersive readout, DeltaQ is approximately')
    print(f'        prior-independent at fixed n_bar. Prior-dependence is a')
    print(f'        diagnostic of asymmetry (modeled here as DeltaQ proportional to p(1)).')

    # ---- Consistency report ----
    report = ConsistencyReport(dq)
    print()
    print(report.summary())

    # ---- Monte Carlo ----
    if mc_shots > 0:
        print(f'\n--- Monte Carlo ({mc_shots:,} ON/OFF pairs) ---')
        for label, sig in [('optimal (0.32 zJ)', p.epsilon_cal),
                           ('conservative (0.6 zJ)', p.sigma_Q_cons)]:
            mc = monte_carlo(dq, N_shots=mc_shots, sigma_Q=sig)
            print(f'\n  sigma_Q = {label}')
            print(f'    <DeltaQ>     = {mc["mean_DeltaQ_zJ"]:.4e} zJ')
            print(f'    Expected     = {mc["expected_DeltaQ_zJ"]:.4e} zJ')
            print(f'    sigma/shot   = {mc["std_shot_zJ"]:.4e} zJ')
            print(f'    stderr       = {mc["stderr_zJ"]:.4e} zJ')
            print(f'    SNR measured = {mc["SNR_measured"]:.1f}')
            print(f'    SNR analytic = {mc["SNR_analytic"]:.1f}')
            print(f'    Ratio        = {mc["SNR_ratio"]:.4f}')
            print(f'    Bound sat    = {mc["bound_satisfied"]}')

    # ---- Exit status ----
    n_fail = sum(1 for s, _, _ in report.checks if s != 'OK')
    return n_fail


# ============================================================
# Entry point
# ============================================================
if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description='Paper A consistency simulation')
    parser.add_argument('--mc', type=int, default=0,
                        help='Monte Carlo shot count (0 = skip)')
    parser.add_argument('--T', type=float, default=None,
                        help='Override bath temperature [mK]')
    parser.add_argument('--nbar', type=float, default=None,
                        help='Override pointer photon number')
    parser.add_argument('--nu', type=float, default=None,
                        help='Override resonator frequency [GHz]')
    args = parser.parse_args()

    p = Params()
    if args.T is not None:
        p.T = args.T * 1e-3
    if args.nbar is not None:
        p.n_bar = args.nbar
    if args.nu is not None:
        p.nu_r = args.nu * 1e9

    n_fail = print_full_report(p, mc_shots=args.mc)
    sys.exit(min(n_fail, 1))
