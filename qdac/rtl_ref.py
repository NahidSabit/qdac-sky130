"""Bit-accurate Python reference for rtl/pulse_sequencer.v.

Generates the DRAG pulse that the RTL testbench plays and the DAC codes the
hardware must produce, and writes them as $readmemh files.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .transmon import PulseSetup


def to_int8(x: np.ndarray, full_scale: float) -> np.ndarray:
    return np.clip(np.round(x / full_scale * 127), -128, 127).astype(int)


def sequencer_codes(samples: np.ndarray, gain: int) -> np.ndarray:
    """Mirror of the RTL datapath: (s * gain + 64) >>> 7, saturate, offset-binary."""
    s = np.asarray(samples, dtype=int)
    prod = s * int(gain)
    rnd = (prod + 64) >> 7            # numpy >> on ints is arithmetic
    sat = np.clip(rnd, -128, 127)
    return (sat + 128).astype(int)


def drag_samples(setup: PulseSetup | None = None) -> tuple[np.ndarray, np.ndarray]:
    setup = setup or PulseSetup()
    x, y = setup.envelopes(1.0)
    fs = np.max(np.abs(x))
    return to_int8(x, fs), to_int8(y, fs)


def write_vectors(outdir: str | Path, gain: int = 115) -> dict:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    si, sq = drag_samples()
    ei, eq = sequencer_codes(si, gain), sequencer_codes(sq, gain)

    def hexfile(name, vals):
        (out / name).write_text("\n".join(f"{v & 0xFF:02x}" for v in vals) + "\n")

    hexfile("samples_i.hex", si)
    hexfile("samples_q.hex", sq)
    hexfile("expected_i.hex", ei)
    hexfile("expected_q.hex", eq)
    hexfile("gain.hex", [gain])
    return {"samples_i": si, "samples_q": sq, "expected_i": ei, "expected_q": eq}
