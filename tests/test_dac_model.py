import numpy as np
import pytest

from qdac import dac_model as dm


def test_ideal_dac_is_exact():
    dac = dm.SegmentedDac(8, 4, 0.0)
    assert np.array_equal(dac.transfer(), np.arange(256))
    inl, dnl = dm.inl_dnl(dac.transfer())
    assert np.max(np.abs(inl)) < 1e-12 and np.max(np.abs(dnl)) < 1e-12


@pytest.mark.parametrize("n_bits,n_lsb", [(6, 2), (8, 4), (10, 5), (8, 8)])
def test_segmentation_preserves_codes(n_bits, n_lsb):
    dac = dm.SegmentedDac(n_bits, n_lsb, 0.0)
    assert np.array_equal(dac.transfer(), np.arange(2 ** n_bits))


def test_mismatch_is_reproducible_and_monotonic_for_small_sigma():
    a = dm.SegmentedDac(8, 4, 0.01, seed=5).transfer()
    b = dm.SegmentedDac(8, 4, 0.01, seed=5).transfer()
    assert np.array_equal(a, b)
    assert np.all(np.diff(a) > 0)


def test_cell_sigma_scales_with_sqrt_of_weight():
    s = 0.02
    unary = np.concatenate([dm.SegmentedDac(8, 4, s, seed=k).unary for k in range(400)])
    rel = unary / 16 - 1
    assert abs(rel.std() - s / 4) < 0.1 * s / 4


def test_inl_endpoints_are_zero():
    inl, _ = dm.inl_dnl(dm.SegmentedDac(8, 4, 0.02, seed=1).transfer())
    assert abs(inl[0]) < 1e-12 and abs(inl[-1]) < 1e-12


def test_analytic_sizing_rule_is_close_to_monte_carlo():
    # the mid-scale rule ignores the max over all codes, so it is slightly
    # optimistic; MC yield at the analytic sigma should still be high
    s = dm.sigma_unit_for_yield(8, 0.5, 0.997)
    y = dm.inl_yield(8, 4, s, n_trials=1500, seed=2)
    assert 0.95 < y < 0.999


def test_sfdr_improves_with_matching():
    good = np.mean([dm.sfdr_db(dm.SegmentedDac(8, 4, 0.002, seed=k)) for k in range(5)])
    bad = np.mean([dm.sfdr_db(dm.SegmentedDac(8, 4, 0.05, seed=k)) for k in range(5)])
    assert good > bad
