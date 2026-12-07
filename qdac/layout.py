"""Floorplan of the current-source array and gradient-error study.

The 255 unit current sources plus one spare sit in a 16 x 16 array:
15 unary MSB cells x 16 units = 240, binary LSBs 1+2+4+8 = 15, and 1 spare.

Process gradients across the die (oxide thickness, doping, stress, IR drop on
the source line) make unit currents depend on position. We model the relative
error as

    eps(x, y) = g1 * (x cos(theta) + y sin(theta)) + g2 * (x^2 + y^2 - c)

over normalised coordinates in [-1, 1]. Three schemes are compared:

* ``sequential``: unary cell j fills row j (the naive layout);
* ``centroid``:   every unary cell takes 4 point-symmetric quadruplets, so
  linear gradients cancel exactly; quadruplets are dealt to cells so the
  mean radius^2 per cell is balanced (reduces the quadratic term);
* ``centroid+seq``: centroid placement plus a switching sequence that keeps
  the running sum of residual cell errors near zero (greedy, in the spirit
  of Q^2 random-walk switching).

``write_gds`` writes the floorplan (unit-cell outlines and labels, not a
DRC-clean transistor layout) for viewing in KLayout.
"""

from __future__ import annotations

import numpy as np

N = 16                      # array is N x N units
N_UNARY = 15
UNARY_W = 16
BINARY_W = [1, 2, 4, 8]
SPARE = -1


def _coords():
    c = (np.arange(N) - (N - 1) / 2) / ((N - 1) / 2)   # [-1, 1]
    return np.meshgrid(c, c, indexing="xy")


def sequential_map() -> np.ndarray:
    """Cell id per array site: 0..14 unary, 100+k binary bit k, -1 spare."""
    m = np.full((N, N), SPARE, dtype=int)
    for j in range(N_UNARY):
        m[j, :] = j
    row = []
    for k, w in enumerate(BINARY_W):
        row += [100 + k] * w
    row += [SPARE]
    m[N - 1, :] = row
    return m


def centroid_map() -> np.ndarray:
    """Point-symmetric quadruplets with balanced mean radius^2 per cell."""
    h = N // 2
    # base sites in the upper-right quadrant; each defines a quadruplet
    base = [(i, j) for i in range(h) for j in range(h)]
    r2 = np.array([(i + 0.5) ** 2 + (j + 0.5) ** 2 for i, j in base])
    order = np.argsort(r2)                 # inner -> outer
    m = np.full((N, N), SPARE, dtype=int)

    # 64 quadruplets: 60 for unary (4 each), 4 for the binary bits + spare.
    # Give the binary group the 4 quadruplets nearest the middle of the
    # radius distribution, then snake-deal the rest to the 15 unary cells.
    mid = len(order) // 2
    binary_sets = list(order[mid - 2: mid + 2])
    unary_sets = [q for q in order if q not in binary_sets]
    owner = {}
    for n, q in enumerate(unary_sets):
        rnd, pos = divmod(n, N_UNARY)
        cell = pos if rnd % 2 == 0 else N_UNARY - 1 - pos
        owner[q] = cell

    def put(q, ids):
        i, j = base[q]
        sites = [(h + i, h + j), (h - 1 - i, h + j), (h + i, h - 1 - j), (h - 1 - i, h - 1 - j)]
        for (r, c), cid in zip(sites, ids):
            m[r, c] = cid

    for q, cell in owner.items():
        put(q, [cell] * 4)
    # binary: 16 sites = 1+2+4+8 + 1 spare, spread over the 4 quadruplets
    bin_ids = [103] * 8 + [102] * 4 + [101] * 2 + [100] + [SPARE]
    for n, q in enumerate(binary_sets):
        put(q, [bin_ids[n], bin_ids[n + 4], bin_ids[n + 8], bin_ids[n + 12]])
    return m


def cell_errors(m: np.ndarray, g1: float, g2: float, theta: float) -> np.ndarray:
    """Relative error of each unary cell (mean over its unit sites)."""
    x, y = _coords()
    r2 = x ** 2 + y ** 2
    eps = g1 * (x * np.cos(theta) + y * np.sin(theta)) + g2 * (r2 - r2.mean())
    return np.array([eps[m == j].mean() for j in range(N_UNARY)])


def greedy_sequence(err: np.ndarray) -> np.ndarray:
    """Order unary cells so the running error sum stays close to its ideal
    straight line (end-point INL), choosing the best next cell greedily."""
    remaining = list(range(len(err)))
    total = err.sum()
    seq, run = [], 0.0
    for n in range(len(err)):
        target = total * (n + 1) / len(err)
        best = min(remaining, key=lambda j: abs(run + err[j] - target))
        seq.append(best)
        run += err[best]
        remaining.remove(best)
    return np.array(seq)


def unary_inl(err: np.ndarray, order: np.ndarray | None = None) -> float:
    """Worst |INL| (in unary-cell LSBs x 16 = DAC LSBs) of the MSB segment."""
    e = err if order is None else err[order]
    cum = np.concatenate([[0.0], np.cumsum(UNARY_W * (1 + e))])
    n = np.arange(len(cum))
    line = cum[0] + (cum[-1] - cum[0]) * n / n[-1]
    return float(np.max(np.abs(cum - line)))


def gradient_study(g1: float = 0.01, g2: float = 0.01, n_theta: int = 36) -> dict:
    """Worst-case MSB-segment INL over gradient direction for each scheme."""
    seq_m, cc_m = sequential_map(), centroid_map()
    out = {"sequential": [], "centroid": [], "centroid+seq": []}
    for th in np.linspace(0, 2 * np.pi, n_theta, endpoint=False):
        out["sequential"].append(unary_inl(cell_errors(seq_m, g1, g2, th)))
        e = cell_errors(cc_m, g1, g2, th)
        out["centroid"].append(unary_inl(e))
        out["centroid+seq"].append(unary_inl(e, greedy_sequence(e)))
    return {k: float(np.max(v)) for k, v in out.items()}


def write_gds(path: str, m: np.ndarray, pitch_x: float = 6.0, pitch_y: float = 12.0,
              cell_name: str = "dac_ccs_array") -> None:
    """Write the array floorplan as GDS (requires gdstk).

    Layer 1/datatype n: unit cells of unary cell n; layer 2: binary bits;
    layer 3: spare; layer 4: dummy ring; layer 10: labels.
    Pitch is set by a unit cell with a 2/8 um current source, 2/0.5 um cascode
    and two 1/0.15 um switches, plus routing.
    """
    import gdstk

    lib = gdstk.Library()
    top = lib.new_cell(cell_name)
    for r in range(-1, N + 1):
        for c in range(-1, N + 1):
            x0, y0 = c * pitch_x, (N - 1 - r) * pitch_y
            box = (x0 + 0.3, y0 + 0.3), (x0 + pitch_x - 0.3, y0 + pitch_y - 0.3)
            if r in (-1, N) or c in (-1, N):
                top.add(gdstk.rectangle(*box, layer=4))
                continue
            cid = int(m[r, c])
            if cid >= 100:
                layer, dt, lab = 2, cid - 100, f"B{cid - 100}"
            elif cid == SPARE:
                layer, dt, lab = 3, 0, "S"
            else:
                layer, dt, lab = 1, cid, f"U{cid}"
            top.add(gdstk.rectangle(*box, layer=layer, datatype=dt))
            top.add(gdstk.Label(lab, (x0 + pitch_x / 2, y0 + pitch_y / 2), layer=10))
    lib.write_gds(path)
