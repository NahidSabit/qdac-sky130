import numpy as np

from qdac import layout as L


def test_every_cell_has_the_right_number_of_units():
    for m in (L.sequential_map(), L.centroid_map()):
        assert all((m == j).sum() == 16 for j in range(15))
        assert [(m == 100 + k).sum() for k in range(4)] == [1, 2, 4, 8]
        assert (m == L.SPARE).sum() == 1


def test_centroid_cancels_linear_gradients_exactly():
    m = L.centroid_map()
    for th in np.linspace(0, 2 * np.pi, 13):
        assert np.max(np.abs(L.cell_errors(m, 0.05, 0.0, th))) < 1e-12


def test_greedy_sequence_is_a_permutation_and_helps():
    e = L.cell_errors(L.centroid_map(), 0.0, 0.02, 0.0)
    seq = L.greedy_sequence(e)
    assert sorted(seq) == list(range(15))
    assert L.unary_inl(e, seq) <= L.unary_inl(e)


def test_centroid_beats_sequential():
    r = L.gradient_study(0.01, 0.01, n_theta=12)
    assert r["centroid+seq"] < r["centroid"] < r["sequential"]


def test_gds_writer(tmp_path):
    import pytest
    gdstk = pytest.importorskip("gdstk")
    p = tmp_path / "a.gds"
    L.write_gds(str(p), L.centroid_map())
    lib = gdstk.read_gds(str(p))
    assert lib.cells[0].name == "dac_ccs_array"
