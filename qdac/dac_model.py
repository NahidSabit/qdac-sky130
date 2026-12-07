"""Behavioural model of a segmented current-steering DAC.

Each current cell is modelled by its weight in unit currents and a random
relative error. Static linearity metrics (INL/DNL, end-point fit) and the
yield sizing rule follow the usual current-steering DAC treatment
(Pelgrom et al., JSSC 1989; Van den Bosch et al., JSSC 2001). The analytic
rule is checked against Monte Carlo in ``tests/test_dac_model.py``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import norm


@dataclass
class SegmentedDac:
    """``n_bits`` DAC with ``n_lsb`` binary LSBs and unary MSBs."""

    n_bits: int = 8
    n_lsb: int = 4
    sigma_unit: float = 0.0      # relative std-dev of one unit current
    seed: int | None = None
    unary_order: np.ndarray | None = None   # switching sequence of unary cells
    unary_gradient: np.ndarray | None = None  # deterministic error per unary cell

    def __post_init__(self):
        rng = np.random.default_rng(self.seed)
        self.n_unary = 2 ** (self.n_bits - self.n_lsb) - 1
        self.w_unary = 2 ** self.n_lsb
        # A cell of M units has relative sigma sigma_unit/sqrt(M).
        self.binary = np.array([
            2 ** k * (1 + rng.normal(0, self.sigma_unit / np.sqrt(2 ** k)))
            for k in range(self.n_lsb)
        ])
        u = self.w_unary * (1 + rng.normal(0, self.sigma_unit / np.sqrt(self.w_unary),
                                           self.n_unary))
        if self.unary_gradient is not None:
            u = u * (1 + np.asarray(self.unary_gradient))
        if self.unary_order is not None:
            u = u[np.asarray(self.unary_order)]
        self.unary = u

    @property
    def n_codes(self) -> int:
        return 2 ** self.n_bits

    def output(self, codes) -> np.ndarray:
        """Output current in unit-current LSBs for integer ``codes``."""
        codes = np.asarray(codes, dtype=int)
        lsb = codes & (2 ** self.n_lsb - 1)
        msb = codes >> self.n_lsb
        out = np.zeros(codes.shape, dtype=float)
        for k in range(self.n_lsb):
            out += ((lsb >> k) & 1) * self.binary[k]
        cum = np.concatenate([[0.0], np.cumsum(self.unary)])
        return out + cum[msb]

    def transfer(self) -> np.ndarray:
        return self.output(np.arange(self.n_codes))


def inl_dnl(transfer: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """End-point INL and DNL in LSB from a measured transfer curve."""
    t = np.asarray(transfer, dtype=float)
    n = len(t)
    lsb = (t[-1] - t[0]) / (n - 1)
    ideal = t[0] + lsb * np.arange(n)
    return (t - ideal) / lsb, np.diff(t) / lsb - 1


def sigma_unit_for_yield(n_bits: int, inl_spec: float = 0.5, yield_: float = 0.997) -> float:
    """Required relative unit-current sigma for INL < ``inl_spec`` with the
    given yield, using sigma_u <= INL / (C * sqrt(2^N)) with
    C = inverse normal CDF of (1 + yield)/2 (worst-case INL at mid-scale).
    """
    c = norm.ppf(0.5 + yield_ / 2)
    return 2 * inl_spec / (c * np.sqrt(2 ** n_bits))


def inl_yield(n_bits: int, n_lsb: int, sigma_unit: float, inl_spec: float = 0.5,
              n_trials: int = 2000, seed: int = 0) -> float:
    """Monte Carlo fraction of DACs with |INL| < ``inl_spec``."""
    rng = np.random.default_rng(seed)
    ok = 0
    for _ in range(n_trials):
        dac = SegmentedDac(n_bits, n_lsb, sigma_unit, seed=int(rng.integers(1 << 31)))
        inl, _ = inl_dnl(dac.transfer())
        ok += np.max(np.abs(inl)) < inl_spec
    return ok / n_trials


def sfdr_db(dac: SegmentedDac, n_samples: int = 4096, cycles: int = 127) -> float:
    """Static-error SFDR for a full-scale coherent sine (no dynamic effects)."""
    t = np.arange(n_samples)
    x = 0.5 + 0.5 * np.sin(2 * np.pi * cycles * t / n_samples)
    codes = np.clip(np.round(x * (dac.n_codes - 1)), 0, dac.n_codes - 1).astype(int)
    y = dac.output(codes)
    spec = np.abs(np.fft.rfft((y - y.mean()) * np.hanning(n_samples))) ** 2
    k = cycles
    sig = spec[k - 2:k + 3].sum()
    spec_noise = spec.copy()
    spec_noise[:3] = 0
    spec_noise[k - 2:k + 3] = 0
    return 10 * np.log10(sig / spec_noise.max())
