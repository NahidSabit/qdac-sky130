"""Single-transmon X(pi) gate driven through quantised, imperfect DACs.

The transmon is truncated to three levels so leakage to |2> is captured. In
the frame rotating at the qubit frequency (RWA),

    H(t) = alpha |2><2| + (Omega_x(t)/2)(a + a^dag) + (Omega_y(t)/2) i(a^dag - a)

with anharmonicity ``alpha`` (rad/s). The I/Q envelopes come from two DAC
channels (in-phase Gaussian, quadrature DRAG derivative). Each DAC sample is
held for one sample period (zero-order hold) and propagated exactly with a
matrix exponential, so quantisation and static DAC errors enter the gate
directly.

Gate quality is the average gate fidelity on the qubit subspace,
F = (Tr(M M^dag) + |Tr M|^2) / (d (d + 1)), M = P U_ideal^dag U P, d = 2,
which counts leakage as error.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize_scalar

from .dac_model import SegmentedDac

TWO_PI = 2 * np.pi

_a = np.diag(np.sqrt([1.0, 2.0]), 1)          # 3-level annihilation operator
_X = _a + _a.T
_Y = 1j * (_a.T - _a)
_U_X_IDEAL = np.array([[0, -1j], [-1j, 0]])   # exp(-i pi X / 2)


@dataclass
class PulseSetup:
    alpha: float = -TWO_PI * 300e6   # anharmonicity [rad/s]
    duration: float = 20e-9          # gate length [s]
    f_sample: float = 2e9            # DAC sample rate [S/s]
    sigma_frac: float = 0.25         # Gaussian sigma / duration
    drag_beta: float = 0.5           # DRAG coefficient (in units of 1/alpha)

    @property
    def n_samples(self) -> int:
        return int(round(self.duration * self.f_sample))

    def envelopes(self, amp: float) -> tuple[np.ndarray, np.ndarray]:
        """Ideal (continuous-valued) I and Q samples, in rad/s, at sample centres."""
        dt = 1 / self.f_sample
        t = (np.arange(self.n_samples) + 0.5) * dt
        tc, s = self.duration / 2, self.sigma_frac * self.duration
        g = np.exp(-((t - tc) ** 2) / (2 * s ** 2))
        g0 = np.exp(-(tc ** 2) / (2 * s ** 2))
        g = (g - g0) / (1 - g0)                     # zero at both edges
        dg = -(t - tc) / s ** 2 * np.exp(-((t - tc) ** 2) / (2 * s ** 2)) / (1 - g0)
        return amp * g, -self.drag_beta * amp * dg / self.alpha


def evolve(omega_x: np.ndarray, omega_y: np.ndarray, setup: PulseSetup) -> np.ndarray:
    dt = 1 / setup.f_sample
    h0 = np.diag([0.0, 0.0, setup.alpha])
    u = np.eye(3, dtype=complex)
    for ox, oy in zip(omega_x, omega_y):
        h = h0 + 0.5 * ox * _X + 0.5 * oy * _Y
        u = expm(-1j * h * dt) @ u
    return u


def avg_gate_fidelity(u: np.ndarray, target: np.ndarray = _U_X_IDEAL) -> float:
    m = target.conj().T @ u[:2, :2]
    d = 2
    return float((np.trace(m @ m.conj().T).real + abs(np.trace(m)) ** 2) / (d * (d + 1)))


def _quantise(x: np.ndarray, full_scale: float, dac: SegmentedDac | None, n_bits: int | None):
    """Map a bipolar envelope onto a DAC. Mid-scale code represents zero.

    ``full_scale`` is the |amplitude| at the top code. ``dac=None`` and
    ``n_bits=None`` means an ideal, infinite-resolution channel.
    """
    if n_bits is None:
        return x
    n_codes = 2 ** n_bits
    mid = (n_codes - 1) / 2
    codes = np.clip(np.round(mid + x / full_scale * mid), 0, n_codes - 1).astype(int)
    if dac is None:
        level = codes.astype(float)
        zero = mid
        lsb = 1.0
    else:
        level = dac.output(codes)
        # end-point calibrated gain/offset: the controller trims these
        lo, hi = dac.output(np.array([0, n_codes - 1]))
        lsb = (hi - lo) / (n_codes - 1)
        zero = lo + mid * lsb
    return (level - zero) / lsb / mid * full_scale


def gate_infidelity(n_bits: int | None, sigma_unit: float = 0.0, seed: int = 0,
                    setup: PulseSetup | None = None, n_lsb: int = 4,
                    headroom: float = 1.25) -> float:
    """1 - F for a calibrated X gate played through two n-bit DACs.

    The pulse amplitude is re-calibrated for every DAC instance (as in a real
    lab, where a Rabi scan sets the pi amplitude), so only errors that
    calibration of a single scalar cannot remove are counted.
    """
    setup = setup or PulseSetup()
    rng = np.random.default_rng(seed)
    dac_i = dac_q = None
    if n_bits is not None and sigma_unit > 0:
        dac_i = SegmentedDac(n_bits, min(n_lsb, n_bits), sigma_unit, seed=int(rng.integers(1 << 31)))
        dac_q = SegmentedDac(n_bits, min(n_lsb, n_bits), sigma_unit, seed=int(rng.integers(1 << 31)))

    # nominal pi amplitude for the Gaussian area, used to set full-scale
    gi, _ = setup.envelopes(1.0)
    amp0 = np.pi / (gi.sum() / setup.f_sample)
    fs = headroom * amp0

    def infid(amp):
        x, y = setup.envelopes(amp)
        xq = _quantise(x, fs, dac_i, n_bits)
        yq = _quantise(y, fs, dac_q, n_bits)
        return 1 - avg_gate_fidelity(evolve(xq, yq, setup))

    res = minimize_scalar(infid, bounds=(0.9 * amp0, 1.1 * amp0), method="bounded",
                          options={"xatol": amp0 * 1e-7})
    return float(res.fun)


def leakage(n_bits: int | None = None, setup: PulseSetup | None = None) -> float:
    """Population left in |2> after the gate starting from |0> (ideal DAC)."""
    setup = setup or PulseSetup()
    gi, _ = setup.envelopes(1.0)
    amp0 = np.pi / (gi.sum() / setup.f_sample)
    x, y = setup.envelopes(amp0)
    u = evolve(x, y, setup)
    return float(abs(u[2, 0]) ** 2)


def evolve_fine(omega_x: np.ndarray, omega_y: np.ndarray, dt: float, alpha: float) -> np.ndarray:
    """Propagate arbitrary finely sampled I/Q drive (e.g. a SPICE waveform)."""
    h0 = np.diag([0.0, 0.0, alpha])
    u = np.eye(3, dtype=complex)
    for ox, oy in zip(omega_x, omega_y):
        u = expm(-1j * (h0 + 0.5 * ox * _X + 0.5 * oy * _Y) * dt) @ u
    return u


def calibrated_infidelity(wave_i: np.ndarray, wave_q: np.ndarray, dt: float,
                          alpha: float = -TWO_PI * 300e6) -> tuple[float, float]:
    """Best X-gate infidelity over one common I/Q scale factor (a Rabi
    calibration). Waveforms are in arbitrary units around zero."""
    area = np.sum(wave_i) * dt
    k0 = np.pi / area

    def infid(k):
        return 1 - avg_gate_fidelity(evolve_fine(k * wave_i, k * wave_q, dt, alpha))

    res = minimize_scalar(infid, bounds=(0.9 * k0, 1.1 * k0), method="bounded",
                          options={"xatol": k0 * 1e-7})
    return float(res.fun), float(res.x)
