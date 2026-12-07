import numpy as np

from qdac import transmon as tm


def test_evolution_is_unitary():
    s = tm.PulseSetup()
    x, y = s.envelopes(3e8)
    u = tm.evolve(x, y, s)
    assert np.allclose(u.conj().T @ u, np.eye(3), atol=1e-10)


def test_ideal_drag_x_gate_is_high_fidelity():
    assert tm.gate_infidelity(None) < 1e-5


def test_drag_half_beta_beats_no_drag():
    no_drag = tm.gate_infidelity(None, setup=tm.PulseSetup(drag_beta=0.0))
    drag = tm.gate_infidelity(None, setup=tm.PulseSetup(drag_beta=0.5))
    assert drag < no_drag / 100


def test_more_bits_do_not_hurt():
    assert tm.gate_infidelity(10) < tm.gate_infidelity(6)


def test_fidelity_of_identity_target():
    assert abs(tm.avg_gate_fidelity(np.eye(3), np.eye(2)) - 1) < 1e-12


def test_fine_and_zoh_evolution_agree():
    s = tm.PulseSetup()
    x, y = s.envelopes(3e8)
    reps = 50
    u1 = tm.evolve(x, y, s)
    u2 = tm.evolve_fine(np.repeat(x, reps), np.repeat(y, reps), 1 / s.f_sample / reps, s.alpha)
    assert np.allclose(u1, u2, atol=1e-9)
