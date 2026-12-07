"""Thin ngspice wrapper for the SKY130 open-source PDK.

The SkyWater primitive models in ``skywater-pdk-libs-sky130_fd_pr`` are written
for Spectre/HSPICE, so ngspice must run in HSPICE-compatibility mode
(``ngbehavior=hsa``). This module builds a minimal model library for the two
devices this project uses (``nfet_01v8`` and ``pfet_01v8``), runs netlists in
batch mode, and parses the ``wrdata`` output files.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

CORNERS = ("tt", "ss", "ff", "sf", "fs")

SPICEINIT = "set ngbehavior=hsa\nset ng_nomodcheck\nset num_threads=4\n"


def pdk_path() -> Path:
    """Location of the sky130_fd_pr checkout (see scripts/fetch_pdk.sh)."""
    env = os.environ.get("SKY130_FD_PR")
    path = Path(env) if env else Path(__file__).resolve().parents[1] / "pdk" / "sky130_fd_pr"
    if not (path / "cells" / "nfet_01v8").is_dir():
        raise FileNotFoundError(
            f"SKY130 models not found at {path}. Run scripts/fetch_pdk.sh "
            "or set SKY130_FD_PR."
        )
    return path


def model_lib(corner: str = "tt", mismatch: bool = False) -> str:
    """Return SPICE text that includes nfet_01v8/pfet_01v8 at a process corner.

    ``mismatch=True`` switches on the per-instance local-variation (Pelgrom)
    terms in the SkyWater models, so every transistor instance draws its own
    random threshold-voltage and mobility offsets.
    """
    if corner not in CORNERS:
        raise ValueError(f"unknown corner {corner!r}; choose from {CORNERS}")
    p = pdk_path()
    mm = 1 if mismatch else 0
    lines = [
        f"* SKY130 nfet_01v8/pfet_01v8, corner={corner}, mismatch={mm}",
        f".param mc_mm_switch={mm}",
        ".param mc_pr_switch=0",
        f'.include "{p}/models/parameters/lod.spice"',
        f'.include "{p}/models/parameters/invariant.spice"',
    ]
    for dev in ("nfet_01v8", "pfet_01v8"):
        lines.append(f'.include "{p}/cells/{dev}/sky130_fd_pr__{dev}__{corner}.corner.spice"')
    for dev in ("nfet_01v8", "pfet_01v8"):
        lines.append(f'.include "{p}/cells/{dev}/sky130_fd_pr__{dev}__mismatch.corner.spice"')
    return "\n".join(lines) + "\n"


def have_ngspice() -> bool:
    return shutil.which("ngspice") is not None


def run(netlist: str, outputs: list[str], workdir: str | Path | None = None,
        timeout: int = 600) -> dict[str, np.ndarray]:
    """Run ``netlist`` in ngspice batch mode.

    ``outputs`` lists file names that the netlist's ``.control`` block writes
    with ``wrdata``. Each is returned as a 2-D array (one row per point).
    """
    tmp = None
    if workdir is None:
        tmp = tempfile.TemporaryDirectory()
        workdir = tmp.name
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / ".spiceinit").write_text(SPICEINIT)
    (workdir / "circuit.sp").write_text(netlist)
    proc = subprocess.run(
        ["ngspice", "-b", "circuit.sp"], cwd=workdir, capture_output=True,
        text=True, timeout=timeout,
    )
    (workdir / "ngspice.log").write_text(proc.stdout + proc.stderr)
    result = {}
    for name in outputs:
        f = workdir / name
        if not f.exists():
            tail = "\n".join((proc.stdout + proc.stderr).splitlines()[-25:])
            raise RuntimeError(f"ngspice did not produce {name}:\n{tail}")
        result[name] = np.atleast_2d(np.loadtxt(f))
    if tmp is not None:
        tmp.cleanup()
    return result
