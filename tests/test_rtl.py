import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from qdac import rtl_ref

RTL = Path(__file__).resolve().parents[1] / "rtl"


def test_reference_rounding_and_saturation():
    s = np.array([0, 1, -1, 127, -128, 64])
    assert list(rtl_ref.sequencer_codes(s, 128)) == [128, 129, 127, 255, 0, 192]
    assert list(rtl_ref.sequencer_codes(np.array([127, -128]), 255)) == [255, 0]
    assert list(rtl_ref.sequencer_codes(np.array([3]), 64)) == [130]   # 1.5 rounds up


def test_drag_samples_shape():
    i, q = rtl_ref.drag_samples()
    assert len(i) == len(q) == 40
    assert i.max() == 127 and abs(q).max() < 20
    assert np.allclose(q, -q[::-1], atol=1)    # derivative is antisymmetric


@pytest.mark.skipif(shutil.which("iverilog") is None, reason="iverilog not installed")
@pytest.mark.parametrize("target", ["sim-frontend", "sim-qctrl"])
def test_rtl_testbenches_pass(target):
    out = subprocess.run(["make", "-C", str(RTL), target], capture_output=True, text=True)
    assert "PASS" in out.stdout, out.stdout + out.stderr
