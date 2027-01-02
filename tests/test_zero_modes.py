"""States of Hamiltonians with zero or almost-zero quasiparticle energies."""

import exact
import numpy as np
import pytest

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    IsingChain,
    XYChain,
    expect,
)
from freefermions import quantum_info as qi

CASES = {
    "periodic XX chain, two zero modes": XYChain(6, 1.0, 1.0, 0.0, pbc=True).even,
    "periodic XX chain, odd sector": XYChain(8, 1.0, 1.0, 0.0, pbc=True).odd,
    "two open Ising chains": XYChain(9, np.array([1, 1, 1, 1, 0, 1, 1, 1, 1]), 0.0, 0.0, pbc=False),
    "periodic chain with one cut bond": XYChain(
        9, np.array([1, 1, 1, 1, 0, 1, 1, 1, 1]), 0.0, 0.0, pbc=True
    ).even,
    "Hamiltonian in small units": XYChain(12, 1e-8, 0.0, 1.5e-8, pbc=False),
    "H = 0": FermionicHamiltonian(np.zeros((4, 4)), np.zeros((4, 4))),
    "edge mode, energy 1e-7": XYChain(20, 1.0, 0.0, 0.5, pbc=False),
    "edge mode, energy 1e-10": XYChain(32, 1.0, 0.0, 0.5, pbc=False),
    "edge mode, energy 1e-13": XYChain(44, 1.0, 0.0, 0.5, pbc=False),
}


@pytest.mark.parametrize("H", CASES.values(), ids=CASES.keys())
def test_quasiparticles_are_fermions(H):
    """The Bogoliubov transformation is unitary and diagonalizes H."""
    W = np.block([[H.U, H.V.conj()], [H.V, H.U.conj()]])
    np.testing.assert_allclose(W.conj().T @ W, np.eye(2 * H.L), atol=1e-10)

    modes = np.vstack([H.U, H.V])
    np.testing.assert_allclose(H.bdg_matrix @ modes, modes * H.energies, atol=1e-10)
    assert expect(H, GaussianState.ground(H)) == pytest.approx(H.ground_state_energy())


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
    Jy, h = J * rng.uniform(-1, 1, 24), rng.normal(0, 5, 24) * (rng.random(24) > 0.2)
    return XYChain(24, J, Jy, h, pbc=False)


def random_hamiltonian(L, dtype):
    rng = np.random.default_rng(L)
    A, B = rng.normal(size=(2, L, L)) + 1j * rng.normal(size=(2, L, L))
    if dtype is float:
        A, B = A.real, B.real
    return FermionicHamiltonian(A + A.conj().T, B - B.T)


def equal_imaginary_parts(sign):
    """Random A and B with Im A = Im B or Im A = -Im B: one block of the 2L x 2L matrix vanishes."""
    H = random_hamiltonian(5, complex)
    return FermionicHamiltonian(H.A, H.B.real + 1j * sign * H.A.imag)


def almost_cut_site():
    """A site with couplings of 1e-160, whose squares vanish in double precision."""
    H = random_hamiltonian(6, complex)
    A, B = H.A.copy(), H.B.copy()
    for matrix in (A, B):
        matrix[0] *= 1e-160
        matrix[:, 0] *= 1e-160
    A[0, 0] = 0
    return FermionicHamiltonian(A, B)


ALL = CASES | {
    "disordered chain": disordered_chain(),
    "large units": XYChain(50, 1e3, 1e3, 0.0, pbc=True).even,
    "flat periodic chain": XYChain(12, 1.0, 0.0, 0.0, pbc=True).even,
    "one site": XYChain(1, 0.0, 0.0, -0.7, pbc=True).even,
    "random, real": random_hamiltonian(7, float),
    "Im A = Im B": equal_imaginary_parts(1),
    "Im A = -Im B": equal_imaginary_parts(-1),
    "almost cut site": almost_cut_site(),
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
    almost = XYChain(6, unit, 0.0, 0.1 * unit, pbc=False)
    exactly = XYChain(50, unit, unit, 0.0, pbc=True).even
    for H in (almost, with_phases(almost)):
        assert H.energies[0] / unit == pytest.approx(9.9e-7, rel=1e-3)
    for H in (exactly, with_phases(exactly)):
        assert np.sum(H.energies == 0) == 2


def test_the_flat_periodic_chain_of_640_sites():
    # numpy.linalg.eigh does not converge on its complex BdG matrix on macOS
    assert np.allclose(XYChain(640, 1.0, 0.0, 0.0, pbc=True).even.energies, 1.0, atol=1e-13)


def test_only_the_energies_below_the_rounding_error_are_set_to_zero():
    # L = 2: the limit is 4 times the machine precision times the largest energy
    eps = np.finfo(float).eps
    for factor, expected in ((3, 0.0), (5, 5 * eps)):
        H = FermionicHamiltonian(np.diag([1.0, factor * eps]), np.zeros((2, 2)))
        assert H.energies[0] == expected
    assert not np.signbit(XYChain(6, 1.0, 1.0, 0.0, pbc=True).even.bdg_eigenvalues[4:]).any()


# ---------- Matrices for which numpy.linalg.svd fails or is not accurate ----------
def very_disordered_chain(L, seed):
    """An XY chain with couplings and fields over many orders of magnitude, some of them cut."""
    rng = np.random.default_rng(seed)
    lo, hi = rng.choice([-15, -10, -6, -3]), rng.choice([0, 3, 5])
    J = 10 ** rng.uniform(lo, hi, L) * (rng.random(L) > rng.choice([0, 0.02, 0.1, 0.3]))
    h = 10 ** rng.uniform(lo, hi, L) * rng.choice([-1, 1], L)
    h *= rng.random(L) > rng.choice([0, 0.02, 0.2])
    Jy = J * rng.uniform(-1, 1, L)
    H = XYChain(L, J, Jy, h, pbc=bool(seed % 2))
    return exact.fermions(H._sector(seed % 4 // 2)) if seed % 2 else H


def check_modes_and_ground_states(H):
    modes, L = np.vstack([H.U, H.V]), H.L
    R = np.block([[H.U, H.V.conj()], [H.V, H.U.conj()]])
    assert np.abs(R.conj().T @ R - np.eye(2 * L)).max() < 1e-14
    assert np.abs(H.bdg_matrix @ modes - modes * H.energies).max() < 1e-13 * H.energies.max()
    for parity in (None, 0, 1):
        state = GaussianState.ground(H, parity)
        assert np.abs(1 - np.linalg.svd(state.covariance, compute_uv=False)).max() < 3e-14
        assert qi.entropy_renyi(state, 0) == 0


@pytest.mark.parametrize(
    "L, seed",
    # it does not converge for the first two with Accelerate and for the third with OpenBLAS; for the
    # others its vectors are orthonormal within 1e-13 to 5e-10
    [(120, 163), (250, 1062), (120, 2684), (60, 301), (120, 1221), (120, 3185)],
)
def test_modes_of_very_disordered_chains(L, seed):
    check_modes_and_ground_states(very_disordered_chain(L, seed))


@pytest.mark.parametrize("dtype", [float, complex])
def test_when_the_singular_value_decomposition_does_not_converge(monkeypatch, dtype):
    H = random_hamiltonian(6, dtype)
    svd, calls = np.linalg.svd, []

    def fails_once(C):
        calls.append(C)
        if len(calls) == 1:
            raise np.linalg.LinAlgError("SVD did not converge")
        return svd(C)

    monkeypatch.setattr(np.linalg, "svd", fails_once)
    again = FermionicHamiltonian(H.A, H.B)
    monkeypatch.undo()
    assert len(calls) == 2
    np.testing.assert_allclose(again.energies, H.energies, atol=1e-14 * H.energies.max())
    check_modes_and_ground_states(again)


@pytest.mark.parametrize("seed", range(4))
def test_strong_disorder(seed):
    """
    The entropies of an open XY chain without field are the sums of those of two Ising chains.

    With strong disorder the lowest energies are far below the rounding errors. See arXiv:0709.3927.
    """
    L = 100
    Jx, Jy = np.random.default_rng(seed).uniform(size=(2, L)) ** 4
    even = np.arange(L) % 2 == 0
    parts = []
    for J in (np.where(even, Jy, Jx), np.where(even, Jx, Jy)):
        ising = IsingChain(L // 2, np.append(J[1 : L - 1 : 2], 0), J[: L - 1 : 2], pbc=False)
        parts.append(qi.entropy_profile(GaussianState.ground(ising)))
    state = GaussianState.ground(XYChain(L, Jx, Jy, 0.0, pbc=False))
    np.testing.assert_allclose(qi.entropy_profile(state)[1::2], parts[0] + parts[1], atol=1e-9)


@pytest.mark.parametrize("seed", range(8))
def test_sign_of_the_edge_mode(seed, monkeypatch):
    """
    One energy is below the rounding errors, and with the wrong sign the state has the other parity.

    A - B is triangular, and the sign of its determinant is that of the product of the fields.
    """

    def slower_svd(*args, **kwargs):
        raise AssertionError("not needed for a single low energy")

    monkeypatch.setattr("scipy.linalg.svd", slower_svd)
    L = 80
    J, h = np.random.default_rng(seed).choice([-1.0, 1.0], size=(2, L)) * [[1.0], [0.4]]
    H = IsingChain(L, J, h, pbc=False)
    G = GaussianState.ground(H).covariance[::2, 1::2]
    C = (H.A - H.B).real
    assert np.sign(np.linalg.det(G)) == np.prod(np.sign(np.diag(C)))
