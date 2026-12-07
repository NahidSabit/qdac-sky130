import numpy as np
import pytest

from qdac import circuits, dac_model, spice

try:
    spice.pdk_path()
    HAVE_PDK = spice.have_ngspice()
except FileNotFoundError:
    HAVE_PDK = False

pytestmark = pytest.mark.skipif(not HAVE_PDK, reason="ngspice or SKY130 models missing")


def test_nominal_dac_is_linear_and_monotonic(tmp_path):
    d = circuits.DacDesign()
    r = spice.run(circuits.static_sweep_netlist(d), ["static.txt"], workdir=tmp_path)["static.txt"]
    v = r[:, 1]
    assert np.all(np.diff(v) > 0)
    inl, dnl = dac_model.inl_dnl(v)
    assert np.max(np.abs(inl)) < 0.01 and np.max(np.abs(dnl)) < 0.01
    assert 0.95e-3 < np.mean(r[:, 3]) < 1.05e-3        # ~1 mA full scale


def test_vth_offset_moves_cell_current(tmp_path):
    d = circuits.DacDesign()
    r = spice.run(circuits.unit_cell_mc_netlist(d, np.array([0.0, 5e-3, -5e-3])),
                  ["cells.txt"], workdir=tmp_path)["cells.txt"]
    i = -r[0, 1::2]
    assert i[1] < i[0] < i[2]


def test_avt_is_read_from_pdk():
    assert 1e-3 < circuits.avt_nfet() < 1e-2
