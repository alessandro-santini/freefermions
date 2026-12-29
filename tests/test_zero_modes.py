"""States of Hamiltonians with zero or almost-zero quasiparticle energies."""

import exact
import numpy as np
import pytest

from freefermions import CorrelationFunctions, FermionicHamiltonian, XYHamiltonian

CASES = {
    "XX ring, two zero modes": XYHamiltonian(6, 1.0, 1.0, 0.0, parity=0),
    "XX ring, odd sector": XYHamiltonian(8, 1.0, 1.0, 0.0, parity=1),
    "two open Ising chains": XYHamiltonian(
        9, np.array([1, 1, 1, 1, 0, 1, 1, 1, 1]), 0.0, 0.0, pbc=False
    ),
    "ring with one cut bond": XYHamiltonian(9, np.array([1, 1, 1, 1, 0, 1, 1, 1, 1]), 0.0, 0.0),
    "Hamiltonian in small units": XYHamiltonian(12, 1e-8, 0.0, 1.5e-8, pbc=False),
    "H = 0": FermionicHamiltonian(np.zeros((4, 4)), np.zeros((4, 4))),
    "edge mode, energy 1e-7": XYHamiltonian(20, 1.0, 0.0, 0.5, pbc=False),
    "edge mode, energy 1e-10": XYHamiltonian(32, 1.0, 0.0, 0.5, pbc=False),
    "edge mode, energy 1e-13": XYHamiltonian(44, 1.0, 0.0, 0.5, pbc=False),
}


@pytest.mark.parametrize("H", CASES.values(), ids=CASES.keys())
def test_quasiparticles_are_fermions(H):
    """The Bogoliubov transformation is unitary and diagonalizes H."""
    W = np.block([[H.U, H.V.conj()], [H.V, H.U.conj()]])
    np.testing.assert_allclose(W.conj().T @ W, np.eye(2 * H.L), atol=1e-10)

    modes = np.vstack([H.U, H.V])
    np.testing.assert_allclose(H.bdg_matrix @ modes, modes * H.energies, atol=1e-10)
    assert CorrelationFunctions(H).energy(H) == pytest.approx(H.ground_state_energy())


def with_phases(H):
    """The same Hamiltonian after c_i -> exp(i θ_i) c_i: same energies, complex A and B."""
    phases = np.exp(1j * np.random.default_rng(1).uniform(0, 2 * np.pi, H.L))
    return FermionicHamiltonian(
        phases[:, None] * H.A * phases.conj(), np.outer(phases, phases) * H.B
    )


def disordered_chain():
    """An open XY chain with couplings from 1e-6 to 1e3, some of them cut."""
    rng = np.random.default_rng(2988)
    J = 10 ** rng.uniform(-6, 3, 24) * (rng.random(24) > 0.1)
    Jy, hz = J * rng.uniform(-1, 1, 24), rng.normal(0, 5, 24) * (rng.random(24) > 0.2)
    return XYHamiltonian(24, J, Jy, hz, pbc=False)


def random_hamiltonian(L, dtype):
    rng = np.random.default_rng(L)
    A, B = rng.normal(size=(2, L, L)) + 1j * rng.normal(size=(2, L, L))
    if dtype is float:
        A, B = A.real, B.real
    return FermionicHamiltonian(A + A.conj().T, B - B.T)


ALL = CASES | {
    "disordered chain": disordered_chain(),
    "large units": XYHamiltonian(50, 1e3, 1e3, 0.0),
    "flat ring": XYHamiltonian(12, 1.0, 0.0, 0.0),
    "one site": XYHamiltonian(1, 0.0, 0.0, -0.7),
    "random, real": random_hamiltonian(7, float),
}


@pytest.mark.parametrize("H", ALL.values(), ids=ALL.keys())
def test_the_eigenvectors_are_exact_pairs(H):
    """All the eigenvectors of the BdG matrix, at the rounding error and in any units."""
    for G in (H, with_phases(H)):
        L, largest = G.L, max(G.energies.max(), 1e-300)
        R = np.block([[G.U, G.V.conj()], [G.V, G.U.conj()]])
        np.testing.assert_allclose(R.conj().T @ R, np.eye(2 * L), atol=1e-13)
        for vectors, values in (
            (R, np.concatenate([G.energies, -G.energies])),
            (G.bdg_eigenvectors, G.bdg_eigenvalues),
        ):
            np.testing.assert_allclose(vectors.conj().T @ vectors, np.eye(2 * L), atol=1e-13)
            error = G.bdg_matrix @ vectors - vectors * values
            assert np.abs(error).max() < 1e-13 * largest
        assert np.all(np.diff(G.bdg_eigenvalues) >= 0) and np.all(np.diff(G.energies) >= 0)
        assert np.allclose(G.energies, H.energies, rtol=0, atol=1e-13 * largest)


@pytest.mark.parametrize("dtype", [float, complex])
@pytest.mark.parametrize("L", [1, 2, 3, 4, 5])
def test_energies_match_exact_diagonalization(L, dtype):
    H = random_hamiltonian(L, dtype)
    signs = 1 - 2 * (np.arange(2**L)[:, None] >> np.arange(L) & 1)
    levels = np.linalg.eigvalsh(exact.quadratic_hamiltonian(H.A, H.B).full())
    np.testing.assert_allclose(np.sort(signs @ H.energies), levels, atol=1e-13 * levels[-1])


def test_small_energies_of_very_different_sizes():
    # singular values of A + B with 50 digits; the second one is below the rounding error
    expected = [0.0, 2.2425925252695182e-13, 1.6957450843512818e-10, 1.5905883437544051e-08]
    for H in (disordered_chain(), with_phases(disordered_chain())):
        assert np.abs(H.energies[:4] - expected).max() < 1e-14 * H.energies.max()


@pytest.mark.parametrize("unit", [1e3, 1.0, 1e-8, 1e-100])
def test_the_zero_modes_do_not_depend_on_the_units(unit):
    almost = XYHamiltonian(6, unit, 0.0, 0.1 * unit, pbc=False)
    exactly = XYHamiltonian(50, unit, unit, 0.0)
    for H in (almost, with_phases(almost)):
        assert H.energies[0] / unit == pytest.approx(9.9e-7, rel=1e-3)
    for H in (exactly, with_phases(exactly)):
        assert np.sum(H.energies == 0) == 2


def test_the_flat_ring_of_640_sites():
    # numpy.linalg.eigh does not converge on its complex BdG matrix on macOS
    assert np.allclose(XYHamiltonian(640, 1.0, 0.0, 0.0).energies, 1.0, atol=1e-13)
