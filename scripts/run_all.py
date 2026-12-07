#!/usr/bin/env python3
"""Run every experiment in the project and regenerate results/ and figures.

    python scripts/run_all.py            # everything (about 10 minutes)
    python scripts/run_all.py --skip-spice   # behavioural parts only

Outputs:
    results/summary.json      key numbers quoted in the README
    docs/figures/*.png        plots
    layout/dac_ccs_array.gds  current-source array floorplan
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.ticker import NullFormatter, ScalarFormatter  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qdac import circuits, dac_model, layout, spice, transmon  # noqa: E402

FIG = ROOT / "docs" / "figures"
RES = ROOT / "results"
WORK = ROOT / "build"
FIG.mkdir(parents=True, exist_ok=True)
RES.mkdir(exist_ok=True)

plt.rcParams.update({"figure.dpi": 130, "font.size": 9, "axes.grid": True,
                     "grid.alpha": 0.3})

summary: dict = {}


def plain_log_axes(ax, which="xy"):
    """Plain-number tick labels on log axes, no minor-tick labels."""
    for name in which:
        axis = ax.xaxis if name == "x" else ax.yaxis
        axis.set_major_formatter(ScalarFormatter())
        axis.set_minor_formatter(NullFormatter())


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# --------------------------------------------------------------------------
# 1. Unit current cell: mismatch Monte Carlo and output impedance (SPICE)
# --------------------------------------------------------------------------
def unit_cell(n_mc: int = 150):
    log("unit cell: Monte Carlo over three current-source sizes")
    rng = np.random.default_rng(1)
    sizes = [(1.0, 4.0), (2.0, 8.0), (4.0, 16.0)]
    rows = []
    for w, l in sizes:
        d = circuits.DacDesign(w_cs=w, l_cs=l)
        sig_vt = d.sigma_vt()
        dv = rng.normal(0, sig_vt, n_mc)
        r = spice.run(circuits.unit_cell_mc_netlist(d, np.concatenate([[0.0, 1e-3], dv])),
                      ["cells.txt"], workdir=WORK / f"mc_{w}x{l}")["cells.txt"]
        i = -r[0, 1::2]
        i0, i1, imc = i[0], i[1], i[2:]
        gm_over_i = (i0 - i1) / i0 / 1e-3            # sensitivity to +1 mV Vth
        rows.append({
            "w_um": w, "l_um": l, "area_um2": w * l, "i_nominal_uA": i0 * 1e6,
            "sigma_vt_mV": sig_vt * 1e3, "gm_over_id": gm_over_i,
            "sigma_i_rel_spice": float(imc.std(ddof=1) / imc.mean()),
            "sigma_i_rel_pred": float(gm_over_i * sig_vt),
        })
        log(f"  W/L={w}/{l}: sigma(I)/I = {rows[-1]['sigma_i_rel_spice']*100:.3f}% "
            f"(gm/I * sigma_Vt = {rows[-1]['sigma_i_rel_pred']*100:.3f}%)")
    summary["unit_cell_mc"] = rows

    d = circuits.DacDesign()
    r = spice.run(circuits.output_impedance_netlist(d), ["rout.txt"], workdir=WORK / "rout")["rout.txt"]
    v, i = r[:, 0], r[:, 1]
    k = np.argmin(abs(v - 1.5))
    rout = (v[k + 5] - v[k - 5]) / (i[k + 5] - i[k - 5])
    summary["unit_cell_rout_Mohm"] = float(rout / 1e6)
    log(f"  unit-cell output resistance at 1.5 V: {rout/1e6:.1f} MOhm")

    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    a = [r_["area_um2"] for r_ in rows]
    ax[0].loglog(a, [r_["sigma_i_rel_spice"] * 100 for r_ in rows], "o-", label="SPICE Monte Carlo")
    ax[0].loglog(a, [r_["sigma_i_rel_pred"] * 100 for r_ in rows], "s--", label=r"$(g_m/I_D)\,\sigma_{V_T}$")
    req = dac_model.sigma_unit_for_yield(8) * 100
    ax[0].axhline(summary.get("sigma_required_mc", req / 100) * 100, color="r", ls=":",
                  label="8-bit INL budget (99.7% yield)")
    ax[0].set_xlabel(r"current-source area W$\cdot$L [$\mu$m$^2$]")
    ax[0].set_ylabel(r"$\sigma(I)/I$ [%]")
    ax[0].legend(fontsize=7)
    ax[0].set_title("Unit-cell mismatch (SKY130 nfet_01v8)")
    ax[0].set_xticks(a)
    ax[0].set_yticks([0.2, 0.5, 1, 2])
    plain_log_axes(ax[0])
    ax[1].plot(v, i * 1e6)
    ax[1].set_xlabel("output node voltage [V]")
    ax[1].set_ylabel(r"cell current [$\mu$A]")
    ax[1].set_title(f"Cascoded cell: $r_{{out}}$ = {rout/1e6:.0f} M$\\Omega$")
    fig.tight_layout()
    fig.savefig(FIG / "unit_cell.png")
    plt.close(fig)


# --------------------------------------------------------------------------
# 2. INL yield: analytic sizing rule vs Monte Carlo (behavioural)
# --------------------------------------------------------------------------
def inl_yield():
    log("INL yield vs unit-current sigma (behavioural Monte Carlo)")
    sig = np.array([0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0]) / 100
    y = [dac_model.inl_yield(8, 4, s, n_trials=1500, seed=3) for s in sig]
    # bisection for the sigma that gives 99.7 % yield
    lo, hi = 0.2e-2, 2.5e-2
    for _ in range(10):
        mid = 0.5 * (lo + hi)
        if dac_model.inl_yield(8, 4, mid, n_trials=3000, seed=4) >= 0.997:
            lo = mid
        else:
            hi = mid
    summary["sigma_required_analytic"] = float(dac_model.sigma_unit_for_yield(8))
    summary["sigma_required_mc"] = float(lo)
    summary["inl_yield_curve"] = {"sigma": sig.tolist(), "yield": y}
    log(f"  required sigma(I)/I for 99.7% yield: MC {lo*100:.2f}%, "
        f"analytic {summary['sigma_required_analytic']*100:.2f}%")
    fig, ax = plt.subplots(figsize=(3.6, 2.8))
    ax.plot(sig * 100, np.array(y) * 100, "o-")
    ax.axhline(99.7, color="r", ls=":")
    ax.axvline(lo * 100, color="r", ls=":")
    ax.set_xlabel(r"$\sigma(I_{unit})/I_{unit}$ [%]")
    ax.set_ylabel("dies with |INL| < 0.5 LSB [%]")
    ax.set_title("8-bit INL yield (4+4 segmentation)")
    fig.tight_layout()
    fig.savefig(FIG / "inl_yield.png")
    plt.close(fig)


# --------------------------------------------------------------------------
# 3. Transistor-level DAC: static linearity, Monte Carlo, corners (SPICE)
# --------------------------------------------------------------------------
def dac_static(n_mc: int = 40):
    log("transistor-level DAC: nominal static sweep")
    d = circuits.DacDesign()
    r = spice.run(circuits.static_sweep_netlist(d), ["static.txt"], workdir=WORK / "static")["static.txt"]
    v, idd = r[:, 1], r[:, 3]
    inl, dnl = dac_model.inl_dnl(v)
    summary["dac_nominal"] = {
        "lsb_mV": float((v[-1] - v[0]) / 255 * 1e3),
        "swing_diff_Vpp": float(v[-1] - v[0]),
        "full_scale_mA": float(np.mean(idd) * 1e3),
        "power_mW": float(np.mean(idd) * d.vdd * 1e3),
        "inl_max_lsb": float(np.max(np.abs(inl))),
        "dnl_max_lsb": float(np.max(np.abs(dnl))),
    }
    log(f"  {summary['dac_nominal']}")

    log(f"transistor-level DAC: {n_mc}-run mismatch Monte Carlo")
    rng = np.random.default_rng(7)
    inls, dnls, curves = [], [], []
    for k in range(n_mc):
        off = circuits.CellOffsets.draw(d, rng)
        rr = spice.run(circuits.static_sweep_netlist(d, off), ["static.txt"],
                       workdir=WORK / "mc_dac")["static.txt"]
        a, b = dac_model.inl_dnl(rr[:, 1])
        inls.append(np.max(np.abs(a)))
        dnls.append(np.max(np.abs(b)))
        curves.append(a)
    # behavioural model fed with the SPICE unit-cell sigma, for comparison
    s_u = next(r_ for r_ in summary["unit_cell_mc"] if r_["w_um"] == d.w_cs)["sigma_i_rel_spice"]
    beh = [np.max(np.abs(dac_model.inl_dnl(dac_model.SegmentedDac(8, 4, s_u, seed=s).transfer())[0]))
           for s in range(2000)]
    summary["dac_mc"] = {
        "runs": n_mc,
        "inl_max_mean": float(np.mean(inls)), "inl_max_p95": float(np.percentile(inls, 95)),
        "inl_max_worst": float(np.max(inls)), "dnl_max_worst": float(np.max(dnls)),
        "frac_inl_below_half_lsb": float(np.mean(np.array(inls) < 0.5)),
        "behavioural_inl_max_mean": float(np.mean(beh)),
        "behavioural_inl_max_p95": float(np.percentile(beh, 95)),
    }
    log(f"  {summary['dac_mc']}")

    log("transistor-level DAC: process corners x temperature")
    corners = {}
    for c in spice.CORNERS:
        for t in (-40, 27, 125):
            rr = spice.run(circuits.static_sweep_netlist(d, corner=c, temp=t), ["static.txt"],
                           workdir=WORK / "corner")["static.txt"]
            a, b = dac_model.inl_dnl(rr[:, 1])
            corners[f"{c}_{t}C"] = {"full_scale_mA": float(np.mean(rr[:, 3]) * 1e3),
                                    "inl_max_lsb": float(np.max(np.abs(a))),
                                    "dnl_max_lsb": float(np.max(np.abs(b)))}
    summary["dac_corners"] = corners
    fsr = [c["full_scale_mA"] for c in corners.values()]
    log(f"  full-scale current over corners: {min(fsr):.3f} - {max(fsr):.3f} mA; "
        f"worst INL {max(c['inl_max_lsb'] for c in corners.values()):.4f} LSB")

    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    for a in curves[:12]:
        ax[0].plot(a, lw=0.6, alpha=0.8)
    ax[0].set_xlabel("code")
    ax[0].set_ylabel("INL [LSB]")
    ax[0].set_title(f"SPICE Monte Carlo INL ({min(12, n_mc)} of {n_mc} dies)")
    ax[1].hist(inls, bins=12, alpha=0.7, density=True, label=f"SPICE ({n_mc} dies)")
    ax[1].hist(beh, bins=40, histtype="step", density=True, lw=1.2,
               label="behavioural model (2000)")
    ax[1].axvline(0.5, color="r", ls=":")
    ax[1].set_xlabel("max |INL| [LSB]")
    ax[1].set_ylabel("density")
    ax[1].legend(fontsize=7)
    ax[1].set_title("Max |INL| distribution")
    fig.tight_layout()
    fig.savefig(FIG / "dac_mc_inl.png")
    plt.close(fig)


# --------------------------------------------------------------------------
# 4. Transient: qubit pulse playback and major-carry glitch (SPICE)
# --------------------------------------------------------------------------
def dac_transient():
    log("transient: DRAG pulse playback at 2 GS/s and 127->128 step")
    d = circuits.DacDesign()
    setup = transmon.PulseSetup()
    from qdac import rtl_ref
    si, _ = rtl_ref.drag_samples(setup)
    codes = np.concatenate([[128] * 4, si + 128, [128] * 4])
    r = spice.run(circuits.transient_netlist(d, codes, setup.f_sample), ["tran.txt"],
                  workdir=WORK / "tran")["tran.txt"]
    t, v = r[:, 0], r[:, 1]
    T = 1 / setup.f_sample
    lsb = summary["dac_nominal"]["lsb_mV"] * 1e-3
    v0 = np.interp(0.5 * T, t, v)
    ideal = (codes - 128) * lsb + v0
    # settling: error at the end of each sample period vs ideal level
    t_end = (np.arange(len(codes)) + 0.98) * T
    err = np.interp(t_end, t, v) - ideal
    # end-to-end: drive the transmon with the SPICE I and Q waveforms
    _, sq = rtl_ref.drag_samples(setup)
    codes_q = np.concatenate([[128] * 4, sq + 128, [128] * 4])
    rq = spice.run(circuits.transient_netlist(d, codes_q, setup.f_sample), ["tran.txt"],
                   workdir=WORK / "tran_q")["tran.txt"]
    dt = 5e-12
    tg = np.arange(0, len(codes) * T, dt) + dt / 2
    wi = np.interp(tg, t, v) - v0
    wq = np.interp(tg, rq[:, 0], rq[:, 1]) - np.interp(0.5 * T, rq[:, 0], rq[:, 1])
    zi = (codes[np.minimum((tg // T).astype(int), len(codes) - 1)] - 128).astype(float)
    zq = (codes_q[np.minimum((tg // T).astype(int), len(codes) - 1)] - 128).astype(float)
    inf_spice, _ = transmon.calibrated_infidelity(wi, wq, dt, setup.alpha)
    inf_zoh, _ = transmon.calibrated_infidelity(zi, zq, dt, setup.alpha)
    summary["pulse_playback"] = {
        "max_end_of_sample_error_lsb": float(np.max(np.abs(err)) / lsb),
        "infidelity_ideal_zoh_8b": inf_zoh,
        "infidelity_spice_waveform": inf_spice,
    }

    # major-carry step 127 -> 128: settling to 0.5 LSB and glitch area
    codes2 = np.array([127] * 3 + [128] * 6)
    T2 = 1e-9
    r2 = spice.run(circuits.transient_netlist(d, codes2, 1 / T2), ["tran.txt"],
                   workdir=WORK / "glitch")["tran.txt"]
    t2, v2 = r2[:, 0], r2[:, 1]
    vf = v2[-1]
    vi = np.interp(2.9e-9, t2, v2)
    after = t2 >= 3e-9
    outside = np.where(after & (np.abs(v2 - vf) > 0.5 * lsb))[0]
    t_settle = (t2[outside[-1]] - 3e-9) if len(outside) else 0.0
    # glitch: excursion in the wrong direction (below the old level) right
    # after the edge, from switch charge feed-through / clock coupling
    win = after & (t2 < 4e-9)
    glitch = max(0.0, (vi - np.min(v2[win])) / lsb)
    summary["major_carry"] = {"settling_0p5lsb_ps": float(t_settle * 1e12),
                              "glitch_peak_lsb": float(glitch),
                              "step_mV": float((vf - vi) * 1e3)}
    log(f"  {summary['pulse_playback']}  {summary['major_carry']}")

    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax[0].plot(t * 1e9, v * 1e3, label="SPICE output")
    ax[0].step((np.arange(len(codes))) * T * 1e9, ideal * 1e3, where="post", lw=0.8,
               ls="--", label="ideal ZOH")
    ax[0].set_xlabel("time [ns]")
    ax[0].set_ylabel("differential output [mV]")
    ax[0].set_title("Gaussian (I) envelope of a 20 ns X gate")
    ax[0].legend(fontsize=7)
    m = (t2 > 2.5e-9) & (t2 < 4.5e-9)
    ax[1].plot((t2[m] - 3e-9) * 1e12, (v2[m] - vf) / lsb)
    ax[1].axhspan(-0.5, 0.5, color="g", alpha=0.15, label=r"$\pm$0.5 LSB")
    ax[1].set_xlabel("time after clock edge [ps]")
    ax[1].set_ylabel("error vs final value [LSB]")
    ax[1].set_title("Major-carry transition 127 to 128")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "transient.png")
    plt.close(fig)


# --------------------------------------------------------------------------
# 5. System level: how DAC specs set the qubit gate error (behavioural)
# --------------------------------------------------------------------------
def gate_error(n_seeds: int = 40):
    log("system: X-gate infidelity vs DAC resolution and mismatch")
    setup = transmon.PulseSetup()
    floor = transmon.gate_infidelity(None, setup=setup)
    bits = list(range(4, 13))
    ideal_q = [transmon.gate_infidelity(b, setup=setup) for b in bits]
    sig = [0.0025, 0.005, 0.01, 0.02, 0.04, 0.08]
    med, p95 = [], []
    for s in sig:
        vals = [transmon.gate_infidelity(8, s, seed=k, setup=setup) for k in range(n_seeds)]
        med.append(float(np.median(vals)))
        p95.append(float(np.percentile(vals, 95)))
    s_spice = next(r_ for r_ in summary.get("unit_cell_mc", [{"w_um": 2.0, "sigma_i_rel_spice": 0.005}])
                   if r_["w_um"] == 2.0)["sigma_i_rel_spice"]
    at_design = [transmon.gate_infidelity(8, s_spice, seed=k, setup=setup) for k in range(n_seeds)]
    # bits needed so quantisation adds < 10 % to the coherent-error floor
    need = next((b for b, e in zip(bits, ideal_q) if e - floor < 0.1 * floor), None)
    summary["gate"] = {
        "drag_floor_infidelity": float(floor),
        "leakage_ideal": float(transmon.leakage(setup=setup)),
        "bits": bits, "infidelity_vs_bits": [float(x) for x in ideal_q],
        "bits_for_10pct_of_floor": need,
        "sigma_unit": sig, "infidelity_8b_median": med, "infidelity_8b_p95": p95,
        "design_sigma_unit": float(s_spice),
        "design_infidelity_median": float(np.median(at_design)),
        "design_infidelity_p95": float(np.percentile(at_design, 95)),
    }
    log(f"  floor {floor:.2e}; 8-bit ideal {ideal_q[4]:.2e}; design point median "
        f"{np.median(at_design):.2e}")

    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax[0].semilogy(bits, ideal_q, "o-", label="ideal quantiser")
    ax[0].axhline(floor, color="k", ls=":", label="infinite resolution")
    ax[0].set_xlabel("DAC resolution [bits]")
    ax[0].set_ylabel("X-gate infidelity 1-F")
    ax[0].set_title("Resolution (20 ns DRAG, 2 GS/s)")
    ax[0].legend(fontsize=7)
    ax[1].loglog(np.array(sig) * 100, med, "o-", label="median (40 dies)")
    ax[1].loglog(np.array(sig) * 100, p95, "s--", label="95th percentile")
    ax[1].axvline(s_spice * 100, color="g", ls=":", label="this design (SPICE)")
    ax[1].axhline(ideal_q[4], color="k", ls=":", lw=0.8)
    ax[1].set_xlabel(r"unit-current mismatch $\sigma(I)/I$ [%]")
    ax[1].set_ylabel("X-gate infidelity 1-F")
    ax[1].set_title("8-bit DAC with mismatch")
    ax[1].set_xticks([0.25, 0.5, 1, 2, 4, 8])
    plain_log_axes(ax[1], "x")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "gate_error.png")
    plt.close(fig)


# --------------------------------------------------------------------------
# 6. Layout: gradient cancellation and GDS floorplan
# --------------------------------------------------------------------------
def floorplan():
    log("layout: gradient study and GDS floorplan")
    res = {f"g1={g1},g2={g2}": layout.gradient_study(g1, g2)
           for g1, g2 in [(0.01, 0.0), (0.0, 0.01), (0.01, 0.01)]}
    summary["layout_gradient_inl_lsb"] = res
    log(f"  {res}")
    out = ROOT / "layout"
    out.mkdir(exist_ok=True)
    try:
        layout.write_gds(str(out / "dac_ccs_array.gds"), layout.centroid_map())
    except ImportError:
        log("  gdstk not installed; skipping GDS")

    fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9))
    for a_, (name, m) in zip(ax[:2], [("sequential", layout.sequential_map()),
                                      ("common centroid", layout.centroid_map())]):
        img = np.where(m >= 100, 16 + (m - 100), np.where(m < 0, np.nan, m)).astype(float)
        a_.imshow(img, cmap="tab20", interpolation="nearest")
        a_.set_title(f"{name} placement")
        a_.set_xticks([])
        a_.set_yticks([])
        a_.grid(False)
    k = res["g1=0.01,g2=0.01"]
    ax[2].bar(range(3), [k["sequential"], k["centroid"], k["centroid+seq"]])
    ax[2].set_yscale("log")
    ax[2].set_xticks(range(3), ["sequential", "centroid", "centroid\n+ sequence"], fontsize=7)
    ax[2].set_ylabel("worst MSB INL [LSB]")
    ax[2].set_title("1% linear + 1% quadratic gradient")
    fig.tight_layout()
    fig.savefig(FIG / "layout.png")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-spice", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    if args.skip_spice and (RES / "summary.json").exists():
        # keep the SPICE results from the last full run
        summary.update(json.loads((RES / "summary.json").read_text()))
    inl_yield()
    if not args.skip_spice:
        if not spice.have_ngspice():
            sys.exit("ngspice not found; install it or use --skip-spice")
        unit_cell()
        dac_static()
        dac_transient()
    gate_error()
    floorplan()
    summary["runtime_s"] = round(time.time() - t0, 1)
    (RES / "summary.json").write_text(json.dumps(summary, indent=2))
    log(f"done in {summary['runtime_s']} s -> results/summary.json")


if __name__ == "__main__":
    main()
