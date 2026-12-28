import exact
import numpy as np
import qutip as qt

from freefermions import (
    CorrelationFunctions,
    FermionicHamiltonian,
    RampEvolution,
    SuddenQuench,
    XYHamiltonian,
)

L = 6
INITIAL = (1.0, 0.0, 2.0)  # Jx, Jy, hz
FINAL = (1.0, 0.3, 0.5)


def make_quench():
    H0 = XYHamiltonian(L, *INITIAL, pbc=False)
    H1 = XYHamiltonian(L, *FINAL, pbc=False)
    return H0, H1, SuddenQuench(H0, H1)


def test_time_zero_is_the_initial_ground_state():
    H0, _, quench = make_quench()
    start, reference = quench.evolve_to(0.0), CorrelationFunctions(H0)
    assert np.allclose(start.xx_correlator_matrix(), reference.xx_correlator_matrix(), atol=1e-12)
    assert np.allclose(start.zz_correlator_matrix(), reference.zz_correlator_matrix(), atol=1e-12)


def test_correlators_match_exact_evolution():
    _, _, quench = make_quench()
    _, psi0 = exact.ground_state(exact.xy_hamiltonian(L, *INITIAL, pbc=False))
    H1_exact = exact.xy_hamiltonian(L, *FINAL, pbc=False)

    for t in (0.4, 1.3):
        XX_exact, ZZ_exact = exact.correlators(exact.evolve(H1_exact, psi0, t), L)
        corr = quench.evolve_to(t)
        assert np.abs(corr.xx_correlator_matrix() - XX_exact).max() < 1e-9
        assert np.abs(corr.zz_correlator_matrix() - ZZ_exact).max() < 1e-9


def test_energy_is_conserved_and_matches_exact_value():
    _, _, quench = make_quench()
    _, psi0 = exact.ground_state(exact.xy_hamiltonian(L, *INITIAL, pbc=False))
    expected = qt.expect(exact.xy_hamiltonian(L, *FINAL, pbc=False), psi0)

    result = quench.time_series(np.linspace(0.0, 3.0, 7), observables=["energy"], progress=False)
    assert np.allclose(result["energy"], expected, atol=1e-9)


def test_time_series_shapes():
    _, _, quench = make_quench()
    times = np.linspace(0.0, 1.0, 3)
    result = quench.time_series(
        times, observables=["energy", "occupation", "entropy", "mz", "xx"], progress=False
    )
    assert result["energy"].shape == (3,)
    assert result["occupation"].shape == (3, L)
    assert result["entropy"].shape == (3, L - 1)
    assert result["mz"].shape == (3, L)
    assert result["xx"].shape == (3, L, L)


def test_entropy_matches_exact_evolution():
    _, _, quench = make_quench()
    _, psi0 = exact.ground_state(exact.xy_hamiltonian(L, *INITIAL, pbc=False))
    psi = exact.evolve(exact.xy_hamiltonian(L, *FINAL, pbc=False), psi0, 1.3)
    expected = [exact.entropy(psi, ell) for ell in range(1, L)]
    assert np.allclose(quench.evolve_to(1.3).entanglement_entropy_profile(), expected, atol=1e-8)


def test_energy_of_the_ground_state_is_the_ground_state_energy():
    H0, _, _ = make_quench()
    assert np.isclose(CorrelationFunctions(H0).energy(H0), H0.ground_state_energy())


def test_quench_from_the_lowest_state_of_a_sector_matches_exact_evolution():
    # In the odd sector at hz > Jx the vacuum is even: the initial state holds one quasiparticle.
    n, parity, t = 6, 1, 0.7
    H0 = XYHamiltonian(n, 1.0, 0.0, 1.5, parity=parity, pbc=True)
    H1 = XYHamiltonian(n, 1.0, 0.3, 0.6, parity=parity, pbc=True)
    assert H0.vacuum_parity() != parity

    corr = SuddenQuench(H0, H1, parity=parity).evolve_to(t)

    psi0 = exact.lowest_state_by_parity(exact.xy_hamiltonian(n, 1.0, 0.0, 1.5, pbc=True), n, parity)
    psi = exact.evolve(exact.xy_hamiltonian(n, 1.0, 0.3, 0.6, pbc=True), psi0, t)
    XX_exact, ZZ_exact = exact.correlators(psi, n)

    assert np.allclose(corr.zz_correlator_matrix(), ZZ_exact, atol=1e-10)
    assert np.allclose(corr.xx_correlator_matrix(), XX_exact, atol=1e-10)


def test_energy_with_complex_matrices_matches_exact_diagonalization():
    rng = np.random.default_rng(0)
    n = 4

    def random_hamiltonian():
        M = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        N = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
        return FermionicHamiltonian(M + M.conj().T, N - N.T)

    H0, H1 = random_hamiltonian(), random_hamiltonian()
    E0_exact, psi = exact.ground_state(exact.quadratic_hamiltonian(H0.A, H0.B))
    corr = CorrelationFunctions(H0)

    assert np.isclose(H0.ground_state_energy(), E0_exact)
    assert np.isclose(corr.energy(H0), E0_exact)
    assert np.isclose(corr.energy(H1), qt.expect(exact.quadratic_hamiltonian(H1.A, H1.B), psi))


def test_ramp_starts_from_the_lowest_state_of_the_requested_parity():
    H0 = XYHamiltonian(6, 1.0, 0.0, 1.5, parity=1, pbc=True)
    H1 = XYHamiltonian(6, 1.0, 0.0, 2.0, parity=1, pbc=True)
    ramp = RampEvolution(H0, H1, total_time=1.0, parity=1)
    assert np.allclose(ramp.correlations.G, CorrelationFunctions(H0, parity=1).G)
    assert not np.allclose(ramp.correlations.G, CorrelationFunctions(H0).G)


def test_slow_ramp_follows_the_ground_state():
    H0 = XYHamiltonian(L, 1.0, 0.0, 2.0, pbc=False)
    H1 = XYHamiltonian(L, 1.0, 0.0, 1.5, pbc=False)

    def excess_energy(total_time, num_steps):
        ramp = RampEvolution(H0, H1, total_time=total_time)
        corr = ramp.evolve(dt=total_time / num_steps, num_steps=num_steps)
        assert np.isclose(ramp.current_time, total_time)
        return corr.energy(H1) - H1.ground_state_energy()

    slow, fast = excess_energy(20.0, 400), excess_energy(1.0, 20)
    assert 0 <= slow < 1e-4
    assert fast > 10 * slow


def test_stored_correlators_follow_the_documented_convention():
    # G[i, j] = <c†_j c_i> and F[i, j] = <c_j c_i>, with n_i = (1 - Z_i) / 2 so
    # that c†_i lowers spin i. On neighbouring sites the Jordan-Wigner string
    # gives c†_i c_{i+1} = s-_i s+_{i+1} and c_i c_{i+1} = -s+_i s+_{i+1}.
    # A time-evolved state is needed: for real states G = G^T hides the order.
    _, _, quench = make_quench()
    corr = quench.evolve_to(1.3)
    _, psi0 = exact.ground_state(exact.xy_hamiltonian(L, *INITIAL, pbc=False))
    psi = exact.evolve(exact.xy_hamiltonian(L, *FINAL, pbc=False), psi0, 1.3)
    lower, raise_ = exact.site_ops(qt.sigmam(), L), exact.site_ops(qt.sigmap(), L)

    assert abs(corr.G[1, 2].imag) > 1e-3  # the check is sensitive to the index order
    for i in range(L - 1):
        assert np.isclose(corr.G[i + 1, i], qt.expect(lower[i] * raise_[i + 1], psi), atol=1e-9)
        assert np.isclose(corr.F[i + 1, i], -qt.expect(raise_[i] * raise_[i + 1], psi), atol=1e-9)
