"""Netlist generators for the segmented current-steering DAC (SKY130).

Architecture (8 bits, 4 MSB unary + 4 LSB binary):

* 15 unary MSB cells, each worth 16 unit currents, driven by a
  binary-to-thermometer decoder.
* 4 binary LSB cells worth 1, 2, 4 and 8 unit currents.
* Every cell is an NMOS current source + cascode + differential switch pair
  that steers its current into ``outp`` or ``outn``; resistive loads to VDD
  turn the currents into a differential output voltage.

Local mismatch
--------------
The SkyWater models apply local variation through Spectre ``vary`` statements
on global parameters, which ngspice does not resample per instance. Instead we
draw a threshold-voltage offset for every current-source transistor from the
PDK's own Pelgrom coefficient (``sky130_fd_pr__nfet_01v8__vth0_slope``) and
insert it as a DC source in series with the gate. A cell built from ``M``
parallel unit devices gets ``sigma / sqrt(M)``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from . import spice

N_BITS = 8
N_LSB = 4                      # binary-weighted LSBs
N_UNARY = 2 ** (N_BITS - N_LSB) - 1   # 15 thermometer-coded MSB cells
UNARY_WEIGHT = 2 ** N_LSB      # 16 unit currents per MSB cell


def avt_nfet() -> float:
    """Single-device Vth Pelgrom coefficient of nfet_01v8 in V*um.

    Read straight from the PDK mismatch file so the number is traceable.
    """
    f = (spice.pdk_path() / "cells" / "nfet_01v8"
         / "sky130_fd_pr__nfet_01v8__mismatch.corner.spice")
    m = re.search(r"sky130_fd_pr__nfet_01v8__vth0_slope\s*=\s*([-\d.eE+]+)", f.read_text())
    return float(m.group(1))


@dataclass
class DacDesign:
    """Sizing and bias of the DAC. Lengths/widths in micrometres."""

    w_cs: float = 2.0      # current-source width
    l_cs: float = 8.0      # current-source length (long for matching and r_out)
    w_cas: float = 2.0     # cascode
    l_cas: float = 0.5
    w_sw: float = 1.0      # switches (minimum length for speed)
    l_sw: float = 0.15
    i_unit: float = 4e-6   # unit current [A]
    v_cas: float = 1.2     # cascode gate bias [V]
    r_load: float = 400.0  # load resistor on each output [ohm]
    c_load: float = 0.5e-12  # load capacitance on each output [F]
    vdd: float = 1.8

    @property
    def full_scale(self) -> float:
        return (2 ** N_BITS - 1) * self.i_unit

    def sigma_vt(self, mult: int = 1) -> float:
        return avt_nfet() / np.sqrt(self.w_cs * self.l_cs * mult)


@dataclass
class CellOffsets:
    """Vth offsets [V] for the 4 binary cells and 15 unary cells."""

    binary: np.ndarray = field(default_factory=lambda: np.zeros(N_LSB))
    unary: np.ndarray = field(default_factory=lambda: np.zeros(N_UNARY))

    @classmethod
    def draw(cls, design: DacDesign, rng: np.random.Generator) -> "CellOffsets":
        b = np.array([rng.normal(0, design.sigma_vt(2 ** k)) for k in range(N_LSB)])
        u = rng.normal(0, design.sigma_vt(UNARY_WEIGHT), N_UNARY)
        return cls(b, u)


def unit_cell_subckt(d: DacDesign) -> str:
    return f"""
.subckt dac_cell outp outn dp dn vbias vcas MUL=1 DVT=0
VOS vbias g {{DVT}}
XCS ncas g 0 0 sky130_fd_pr__nfet_01v8 w={d.w_cs}u l={d.l_cs}u m={{MUL}}
XCA nsw vcas ncas 0 sky130_fd_pr__nfet_01v8 w={d.w_cas}u l={d.l_cas}u m={{MUL}}
XSP outp dp nsw 0 sky130_fd_pr__nfet_01v8 w={d.w_sw}u l={d.l_sw}u m={{MUL}}
XSN outn dn nsw 0 sky130_fd_pr__nfet_01v8 w={d.w_sw}u l={d.l_sw}u m={{MUL}}
.ends dac_cell
"""


def _bias(d: DacDesign) -> str:
    return f"""
VDD vdd 0 {d.vdd}
VCAS vcas 0 {d.v_cas}
IREF vdd vbias {d.i_unit}
XREF vbias vbias 0 0 sky130_fd_pr__nfet_01v8 w={d.w_cs}u l={d.l_cs}u
"""


def _core(d: DacDesign, off: CellOffsets) -> str:
    s = []
    for k in range(N_LSB):
        s.append(f"XB{k} outp outn b{k} bn{k} vbias vcas dac_cell MUL={2**k} DVT={off.binary[k]:.6e}")
    for j in range(N_UNARY):
        s.append(f"XU{j} outp outn t{j} tn{j} vbias vcas dac_cell MUL={UNARY_WEIGHT} DVT={off.unary[j]:.6e}")
    s.append(f"RLP vdd outp {d.r_load}\nRLN vdd outn {d.r_load}")
    s.append(f"CLP outp 0 {d.c_load}\nCLN outn 0 {d.c_load}")
    return "\n".join(s) + "\n"


def _code_decoder(vdd: float) -> str:
    """Behavioural decoder: node ``code`` (a voltage equal to the code) ->
    binary LSB and thermometer MSB switch drives."""
    s = []
    for k in range(N_LSB):
        # comparisons on the raw floor() result are unreliable in ngspice
        # B-sources, so threshold the arithmetic value at 0.5
        bit = (f"((floor(v(code)/{2**k}+1e-3) - 2*floor(v(code)/{2**(k+1)}+1e-3)) > 0.5 ? 1 : 0)")
        s.append(f"BB{k} b{k} 0 V={vdd}*{bit}")
        s.append(f"BBN{k} bn{k} 0 V={vdd}*(1-{bit})")
    for j in range(N_UNARY):
        on = f"(v(code) > {(j + 1) * UNARY_WEIGHT - 0.5} ? 1 : 0)"
        s.append(f"BT{j} t{j} 0 V={vdd}*{on}")
        s.append(f"BTN{j} tn{j} 0 V={vdd}*(1-{on})")
    return "\n".join(s) + "\n"


def static_sweep_netlist(d: DacDesign, off: CellOffsets | None = None,
                         corner: str = "tt", temp: float = 27.0) -> str:
    """DC sweep of all 256 codes; writes ``static.txt`` (code, v_diff, i_vdd)."""
    off = off or CellOffsets()
    return (
        "* 8-bit segmented current-steering DAC: static transfer curve\n"
        + spice.model_lib(corner)
        + f".temp {temp}\n"
        + unit_cell_subckt(d) + _bias(d) + _core(d, off)
        + "VCODE code 0 0\n" + _code_decoder(d.vdd)
        + ".control\n"
        + f"dc VCODE 0 {2**N_BITS - 1} 1\n"
        + "let vdiff = v(outn) - v(outp)\n"
        + "let ivdd = -i(VDD)\n"
        + "wrdata static.txt vdiff ivdd\n"
        + ".endc\n.end\n"
    )


def unit_cell_mc_netlist(d: DacDesign, offsets: np.ndarray, v_out: float = 1.5,
                         corner: str = "tt") -> str:
    """Many unit cells sharing one bias, each with its own Vth offset; every cell
    sinks current from its own ideal source at ``v_out``. Writes ``cells.txt``."""
    s = ["* unit-cell Monte Carlo (Pelgrom Vth offsets)", spice.model_lib(corner),
         unit_cell_subckt(d), _bias(d), f"VON on 0 {d.vdd}", "VOFF off 0 0", f"VSINK sink 0 {v_out}"]
    for k, dv in enumerate(offsets):
        s.append(f"VM{k} o{k} 0 {v_out}")
        s.append(f"X{k} o{k} sink on off vbias vcas dac_cell MUL=1 DVT={dv:.6e}")
    s.append(".control\nop")
    s.append("wrdata cells.txt " + " ".join(f"i(VM{k})" for k in range(len(offsets))))
    s.append(".endc\n.end\n")
    return "\n".join(s)


def output_impedance_netlist(d: DacDesign, corner: str = "tt") -> str:
    """Sweep the output node of one ON unit cell to extract r_out. Writes rout.txt."""
    return "\n".join([
        "* unit-cell output impedance", spice.model_lib(corner), unit_cell_subckt(d), _bias(d),
        f"VON on 0 {d.vdd}", "VOFF off 0 0", "VSINK sink 0 1.5", "VO o 0 1.5",
        "X0 o sink on off vbias vcas dac_cell MUL=1 DVT=0",
        ".control", "dc VO 1.2 1.8 0.01", "let iout = -i(VO)", "wrdata rout.txt iout", ".endc", ".end", "",
    ])


def transient_netlist(d: DacDesign, codes: np.ndarray, f_s: float,
                      t_rise: float = 50e-12, corner: str = "tt") -> str:
    """Play a code sequence at sample rate ``f_s`` through the DAC core.

    Switch drives are PWL sources with finite edges (ideal retiming latches);
    writes ``tran.txt`` (time, v_diff).
    """
    codes = np.asarray(codes, dtype=int)
    T = 1.0 / f_s
    t_end = (len(codes) + 2) * T

    def pwl(levels):
        pts = [(0.0, levels[0])]
        for n in range(1, len(levels)):
            if levels[n] != levels[n - 1]:
                pts.append((n * T, levels[n - 1]))
                pts.append((n * T + t_rise, levels[n]))
        pts.append((t_end, levels[-1]))
        return " ".join(f"{t:.4e} {v:.3f}" for t, v in pts)

    s = ["* DAC transient playback", spice.model_lib(corner), unit_cell_subckt(d), _bias(d),
         _core(d, CellOffsets())]
    for k in range(N_LSB):
        bits = (codes >> k) & 1
        s.append(f"VB{k} b{k} 0 PWL({pwl(bits * d.vdd)})")
        s.append(f"VBN{k} bn{k} 0 PWL({pwl((1 - bits) * d.vdd)})")
    msb = codes >> N_LSB
    for j in range(N_UNARY):
        on = (msb >= j + 1).astype(int)
        s.append(f"VT{j} t{j} 0 PWL({pwl(on * d.vdd)})")
        s.append(f"VTN{j} tn{j} 0 PWL({pwl((1 - on) * d.vdd)})")
    s += [".control", f"tran {T/200:.3e} {t_end:.4e}", "let vdiff = v(outn) - v(outp)",
          "wrdata tran.txt vdiff", ".endc", ".end", ""]
    return "\n".join(s)
