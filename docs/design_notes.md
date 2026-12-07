# Design notes

## 1. Specification from the qubit side

The target is a single-qubit X(π) gate on a transmon with anharmonicity α/2π = −300 MHz, using a 20 ns Gaussian envelope (σ = 5 ns, truncated and shifted to zero at both ends) with a first-order DRAG quadrature, sampled at 2 GS/s (40 samples per gate).

The transmon is truncated to three levels and simulated in the frame rotating at the qubit frequency:

H(t) = α|2⟩⟨2| + ½Ω<sub>x</sub>(t)(a + a†) + ½Ω<sub>y</sub>(t)·i(a† − a),  Ω<sub>y</sub> = −β Ω̇<sub>x</sub>/α.

A β scan reproduces the known DRAG behaviour: β = 0.5 minimises the phase error (infidelity 2.5 × 10⁻⁶) and β = 1 minimises leakage. β = 0.5 is used throughout. Average gate fidelity on the qubit subspace, F = (Tr MM† + |Tr M|²)/6 with M = P U<sub>ideal</sub>† U P, counts leakage as error.

Each DAC sample is held for one sample period and propagated with an exact matrix exponential, so quantisation and static DAC error enter the unitary directly. For every DAC instance the pulse amplitude is re-optimised, mimicking a Rabi calibration; only errors that a single scale factor cannot remove are counted.

## 2. Static accuracy budget

For a DAC built from unit currents with relative spread σ<sub>u</sub>, the INL at mid-scale has standard deviation about σ<sub>u</sub>√(2<sup>N</sup>)/2 LSB. Requiring C·σ<sub>INL</sub> < 0.5 LSB, with C = Φ⁻¹((1 + Y)/2), gives

σ<sub>u</sub> < 1 / (C √(2<sup>N</sup>)),

which is 2.11 % for N = 8 and Y = 99.7 %. Because the worst code is not always mid-scale, the rule is optimistic: a behavioural Monte Carlo with bisection (3000 dies per point) finds 1.71 %. The Monte Carlo number is used as the budget.

## 3. Unit-cell sizing

The current-source mismatch is dominated by threshold-voltage mismatch:

σ(I)/I ≈ (g<sub>m</sub>/I<sub>D</sub>) · σ<sub>VT</sub>,  σ<sub>VT</sub> = A<sub>VT</sub>/√(WL).

A<sub>VT</sub> = 3.356 mV·µm is read from `sky130_fd_pr__nfet_01v8__mismatch.corner.spice` (`vth0_slope`, the coefficient used by the long-channel bins). With I<sub>u</sub> = 4 µA and W/L = 1/4 (ratio kept constant across the sweep), g<sub>m</sub>/I<sub>D</sub> ≈ 5 V⁻¹:

| W / L [µm] | WL [µm²] | σ<sub>VT</sub> [mV] | σ(I)/I SPICE MC | Prediction |
|---|---|---|---|---|
| 1 / 4 | 4 | 1.68 | 0.70 % | 0.79 % |
| 2 / 8 | 16 | 0.84 | 0.40 % | 0.42 % |
| 4 / 16 | 64 | 0.42 | 0.19 % | 0.21 % |

All three meet the 1.71 % budget. 2/8 µm was chosen to keep margin for effects not modelled here (β mismatch, and the larger mismatch generally reported for CMOS at cryogenic temperatures). Section 6 shows that, for the gate, this margin is more than needed.

### Mismatch Monte Carlo method

The raw SkyWater models describe local variation through Spectre `vary` statements on global parameters (`*_slope_spectre`), which ngspice evaluates once, not per instance. So every current-source transistor gets an explicit offset ΔV<sub>T</sub> ~ N(0, σ<sub>VT</sub>/√M) (M = number of unit devices in the cell), inserted as a DC source in series with its gate. Cells of the DAC and the unit-cell Monte Carlo use the same subcircuit, so the numbers are consistent.

## 4. Output stage and dynamics

Each output has a 400 Ω load to VDD and 0.5 pF of load capacitance. Full scale (1.01 mA) gives 0.81 V<sub>pp</sub> differential, and the low node stays at 1.40 V, which keeps the switch and cascode saturated. The cascoded cell has 5.3 GΩ output resistance at 4 µA, so the code-dependent output impedance causes negligible INL (< 0.0001 LSB, and the differential output cancels the even-order part).

The output pole (about 0.2 ns plus device capacitance) sets settling: a 1-LSB major-carry step settles to ±0.5 LSB in 273 ps, and large steps inside the Gaussian leave up to 2.2 LSB of error at the end of a 500 ps sample. That error is linear and the same on every pulse, so it is absorbed by calibration: the gate driven by the SPICE waveform has infidelity 2.8 × 10⁻⁶, against 3.6 × 10⁻⁶ for an ideal zero-order hold at the same scaling.

## 5. Layout and gradients

The 255 unit sources (+1 spare) form a 16 × 16 array. Linear gradients cancel exactly when every unary cell takes point-symmetric quadruplets of units; dealing the quadruplets inner-to-outer in snake order balances the mean radius² of each cell, which suppresses the quadratic term. A greedy switching sequence then orders the unary cells to keep the running error close to the end-point line.

For 1 % linear plus 1 % quadratic gradients (worst direction of 36), the MSB-segment INL falls from 0.73 LSB (row-by-row placement) to 0.036 LSB (common centroid) and 0.0086 LSB (with sequence). The sequence is applied in RTL through the `UNARY_SEQ` parameter of `dac_frontend`.

## 6. Results in context

* Ideal 8-bit quantisation alone gives 8.5 × 10⁻⁶; this design's mismatch raises the median to 8.9 × 10⁻⁶ (95th percentile 1.1 × 10⁻⁵).
* 9 bits reach 3.0 × 10⁻⁶, within 20 % of the 2.5 × 10⁻⁶ DRAG floor.
* The cheapest improvement is therefore resolution, or a separate full scale for the Q channel, which currently uses only ±5 codes.

These coherent errors are well below typical decoherence-limited gate errors of today's devices, but they add up in a large system and are set by design choices made early, which is why the trade-off is worth making explicit.
