import numpy as np
import qutip as qt

import exact
from freefermions import (
    AdiabaticEvolution,
    CorrelationFunctions,
    IsingHamiltonian,
    SuddenQuench,
)

L = 6
INITIAL = (1.0, 0.0, 2.0)  # Jx, Jy, hz
FINAL = (1.0, 0.3, 0.5)


def quench():
    H0 = IsingHamiltonian(L, *INITIAL, pbc=False)
    H1 = IsingHamiltonian(L, *FINAL, pbc=False)
    return H0, H1, SuddenQuench(H0, H1)


def test_time_zero_is_the_initial_ground_state():
    H0, _, q = quench()
    start, reference = q.evolve(0.0), CorrelationFunctions(H0)
    assert np.allclose(start.xx_correlator_matrix(), reference.xx_correlator_matrix(), atol=1e-12)
    assert np.allclose(start.zz_correlator_matrix(), reference.zz_correlator_matrix(), atol=1e-12)


def test_correlators_match_exact_evolution():
    _, _, q = quench()
    _, psi0 = exact.ground_state(exact.ising_hamiltonian(L, *INITIAL, pbc=False))
    H1_exact = exact.ising_hamiltonian(L, *FINAL, pbc=False)

    for t in (0.4, 1.3):
        XX_exact, ZZ_exact = exact.correlators(exact.evolve(H1_exact, psi0, t), L)
        corr = q.evolve(t)
        assert np.abs(corr.xx_correlator_matrix() - XX_exact).max() < 1e-9
        assert np.abs(corr.zz_correlator_matrix() - ZZ_exact).max() < 1e-9


def test_energy_is_conserved_and_matches_exact_value():
    _, _, q = quench()
    _, psi0 = exact.ground_state(exact.ising_hamiltonian(L, *INITIAL, pbc=False))
    expected = qt.expect(exact.ising_hamiltonian(L, *FINAL, pbc=False), psi0)

    result = q.time_series(np.linspace(0.0, 3.0, 7), observables=["energy"], progress=False)
    assert np.allclose(result["energy"], expected, atol=1e-9)


def test_time_series_shapes():
    _, _, q = quench()
    times = np.linspace(0.0, 1.0, 3)
    result = q.time_series(
        times, observables=["energy", "occupation", "entropy", "mz", "xx"], progress=False
    )
    assert result["energy"].shape == (3,)
    assert result["occupation"].shape == (3, L)
    assert result["entropy"].shape == (3, L - 1)
    assert result["mz"].shape == (3, L)
    assert result["xx"].shape == (3, L, L)


def test_entropy_matches_exact_evolution():
    _, _, q = quench()
    _, psi0 = exact.ground_state(exact.ising_hamiltonian(L, *INITIAL, pbc=False))
    psi = exact.evolve(exact.ising_hamiltonian(L, *FINAL, pbc=False), psi0, 1.3)
    expected = [exact.entropy(psi, l) for l in range(1, L)]
    assert np.allclose(q.evolve(1.3).entanglement_entropy_profile(), expected, atol=1e-8)


def test_energy_of_the_ground_state_is_the_ground_state_energy():
    H0, _, _ = quench()
    assert np.isclose(CorrelationFunctions(H0).energy(H0), H0.ground_state_energy())


def test_slow_ramp_follows_the_ground_state():
    H_start = IsingHamiltonian(L, 1.0, 0.0, 2.0, pbc=False)
    H_end = IsingHamiltonian(L, 1.0, 0.0, 1.5, pbc=False)

    def excess_energy(total_time, num_steps):
        ramp = AdiabaticEvolution(H_start, H_end, total_time=total_time)
        corr = ramp.evolve(dt=total_time / num_steps, num_steps=num_steps)
        assert np.isclose(ramp.current_time, total_time)
        return corr.energy(H_end) - H_end.ground_state_energy()

    slow, fast = excess_energy(20.0, 400), excess_energy(1.0, 20)
    assert 0 <= slow < 1e-4
    assert fast > 10 * slow
