import copy
import pickle
from fractions import Fraction

import exact
import numpy as np
import pytest
import qutip as qt

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    IsingChain,
    LongRangeKitaevChain,
    PeriodicSpinChain,
    XYChain,
    expect,
)
from freefermions.correlators import xx, zz
from freefermions.dynamics import sesolve
from freefermions.quantum_info import entropy_profile


@pytest.mark.parametrize("kac_normalize", [True, False])
def test_kitaev_with_large_exponent_is_the_nearest_neighbour_ising_chain(kac_normalize):
    L, h = 10, 0.7
    kitaev = LongRangeKitaevChain(L, J=1.0, h=h, alpha=60.0, pbc=False, kac_normalize=kac_normalize)
    ising = XYChain(L, 1.0, 0.0, h, pbc=False)

    assert np.allclose(kitaev.A, ising.A, atol=1e-12)
    assert np.allclose(kitaev.B, ising.B, atol=1e-12)
    assert np.isclose(kitaev.ground_state_energy(), ising.ground_state_energy())


@pytest.mark.parametrize("alpha", [0.5, 1.5, 3.0])
@pytest.mark.parametrize("pbc", [True, False])
def test_kitaev_matrices_have_the_required_symmetries(alpha, pbc):
    chain = both_sectors(LongRangeKitaevChain(8, J=1.0, h=0.4, alpha=alpha, pbc=pbc))
    for H in (chain.even, chain.odd):
        assert np.allclose(H.A, H.A.conj().T)
        assert np.allclose(H.B, -H.B.T)


def both_sectors(H):
    """The periodic chain, or an open one as a periodic chain whose two sectors are the same."""
    return H if isinstance(H, PeriodicSpinChain) else PeriodicSpinChain(H, H)


def test_parity_sectors_differ_only_with_periodic_boundaries():
    chain = XYChain(8, 1.0, 0.0, 0.5, pbc=True)
    assert not np.allclose(chain.even.A, chain.odd.A)
    assert isinstance(XYChain(8, 1.0, 0.0, 0.5, pbc=False), FermionicHamiltonian)


@pytest.mark.parametrize("h", [0.5, 1.5], ids=["ordered", "disordered"])
@pytest.mark.parametrize("L", [6, 7])
def test_parity_label_is_the_fermion_parity_of_the_exact_ground_state(L, h):
    # (-1)^N_f = prod_i Z_i, since n_i = (1 - Z_i) / 2.
    parity = np.argmin(XYChain(L, 1.0, 0.0, h, pbc=True).sector_energies())
    _, psi = exact.ground_state(exact.xy_hamiltonian(L, 1.0, 0.0, h, pbc=True))
    parity_operator = qt.tensor([qt.sigmaz()] * L)
    assert np.isclose(qt.expect(parity_operator, psi), (-1) ** parity)


# (L, Jx, Jy, h): in several of these a Bogoliubov vacuum has the wrong parity
# for its sector, and the lowest state of the sector holds one quasiparticle.
SECTOR_CASES = [
    (5, -1.0, 0.0, 0.5),
    (6, 1.0, 0.0, 1.5),
    (6, 1.0, 1.0, 3.0),
    (7, 0.7, -0.3, 0.4),
    (4, 1.0, 0.5, 0.2),
    (6, -1.0, 0.4, 0.8),
    (2, 1.0, 0.3, 0.5),
]


@pytest.mark.parametrize("pbc", [True, False])
@pytest.mark.parametrize("L, Jx, Jy, h", SECTOR_CASES)
def test_energies_of_both_parity_sectors_match_exact_diagonalization(L, Jx, Jy, h, pbc):
    energies = both_sectors(XYChain(L, Jx, Jy, h, pbc=pbc)).sector_energies()
    expected = exact.lowest_energy_by_parity(exact.xy_hamiltonian(L, Jx, Jy, h, pbc), L)
    for energy, energy_exact in zip(energies, expected, strict=True):
        assert np.isclose(energy, energy_exact)


# (L, Jx, Jy, h, parity): the vacuum of the sector has the other parity, and the
# quasiparticle of lowest energy is not degenerate.
ONE_QUASIPARTICLE_CASES = [
    (6, 1.0, 0.0, 1.5, 1),
    (5, -1.0, 0.0, 0.5, 0),
    (6, 1.0, 0.4, 2.0, 1),
]


@pytest.mark.parametrize("L, Jx, Jy, h, parity", ONE_QUASIPARTICLE_CASES)
def test_correlations_of_the_lowest_state_of_a_sector_match_exact_diagonalization(
    L, Jx, Jy, h, parity
):
    H = XYChain(L, Jx, Jy, h, pbc=True)._sector(parity)
    assert H.vacuum_parity() != parity

    state = GaussianState.ground(H, parity=parity)

    H_exact = exact.xy_hamiltonian(L, Jx, Jy, h, pbc=True)
    psi = exact.lowest_state_by_parity(H_exact, L, parity)
    XX_exact, ZZ_exact = exact.correlators(psi, L)

    assert np.isclose(expect(H, state), qt.expect(H_exact, psi))
    assert np.allclose(zz(state), ZZ_exact, atol=1e-10)
    assert np.allclose(xx(state), XX_exact, atol=1e-10)
    assert np.allclose(
        entropy_profile(state),
        [exact.entropy(psi, ell) for ell in range(1, L)],
        atol=1e-8,
    )


def test_requesting_the_parity_of_the_vacuum_gives_the_vacuum():
    H = XYChain(6, 1.0, 0.0, 0.5, pbc=True).even
    assert H.vacuum_parity() == 0
    assert np.allclose(GaussianState.ground(H, parity=0).G, GaussianState.ground(H).G)


@pytest.mark.parametrize("kac_normalize", [True, False])
@pytest.mark.parametrize("pbc", [True, False])
@pytest.mark.parametrize("alpha", [0.5, 1.5])
@pytest.mark.parametrize("L", [5, 6])
def test_long_range_kitaev_matches_the_equivalent_spin_chain(L, alpha, pbc, kac_normalize):
    h, J = 0.7, 0.9
    H = LongRangeKitaevChain(L, J=J, h=h, alpha=alpha, pbc=pbc, kac_normalize=kac_normalize)
    reference = exact.kitaev_cluster_hamiltonian(L, h, alpha, J, pbc, kac_normalize)
    expected = exact.lowest_energy_by_parity(reference, L)
    for energy, energy_exact in zip(both_sectors(H).sector_energies(), expected, strict=True):
        assert np.isclose(energy, energy_exact)


@pytest.mark.parametrize("parity", [0, 1])
def test_kitaev_and_xy_label_the_parity_sectors_in_the_same_way(parity):
    L, h = 10, 0.7
    kitaev = LongRangeKitaevChain(L, J=1.0, h=h, alpha=60.0, pbc=True, kac_normalize=False)._sector(
        parity
    )
    xy = XYChain(L, 1.0, 0.0, h, pbc=True)._sector(parity)
    assert np.allclose(kitaev.A, xy.A, atol=1e-12)
    assert np.allclose(kitaev.B, xy.B, atol=1e-12)


def test_kitaev_with_periodic_boundaries_matches_exact_diagonalization_at_large_exponent():
    # For a very large exponent only nearest neighbours couple and the model
    # is the transverse-field Ising chain, where the free-fermion map is exact.
    L, h = 8, 0.6
    energies = LongRangeKitaevChain(
        L, J=1.0, h=h, alpha=60.0, pbc=True, kac_normalize=False
    ).sector_energies()
    E0, parity = min(energies), np.argmin(energies)
    E0_exact, psi = exact.ground_state(exact.xy_hamiltonian(L, 1.0, 0.0, h, pbc=True))
    assert np.isclose(E0, E0_exact, rtol=1e-10)
    assert np.isclose(qt.expect(qt.tensor([qt.sigmaz()] * L), psi), (-1) ** parity)


@pytest.mark.parametrize("L", [9, 10])
@pytest.mark.parametrize("parity", [0, 1])
def test_kitaev_with_periodic_boundaries_is_translation_invariant(L, parity):
    H = LongRangeKitaevChain(L, J=1.0, h=0.7, alpha=1.5, pbc=True)._sector(parity)
    # Shift by one site; the fermion that crosses the boundary picks up the
    # boundary sign (antiperiodic in the even sector, periodic in the odd one).
    shift = np.roll(np.eye(L), 1, axis=0)
    shift[0, -1] *= -((-1) ** parity)
    assert np.allclose(shift @ H.A @ shift.T, H.A)
    assert np.allclose(shift @ H.B @ shift.T, H.B)


def test_the_ising_chain_is_the_xy_chain_with_one_coupling():
    J, h = np.random.default_rng(0).normal(size=(2, 5))
    H, xy = (
        both_sectors(chain)
        for chain in (IsingChain(5, J, h, pbc=True), XYChain(5, J, 0.0, h, pbc=True))
    )
    for sector, expected in ((H.even, xy.even), (H.odd, xy.odd)):
        assert np.array_equal(sector.bdg_matrix, expected.bdg_matrix)
    assert np.array_equal(IsingChain(5, J, h).bdg_matrix, XYChain(5, J, 0.0, h).bdg_matrix)


@pytest.mark.parametrize("pbc", [True, False])
def test_the_ising_chain_matches_exact_diagonalization(pbc):
    L = 6
    J, h = np.random.default_rng(1).normal(size=(2, L))
    X, Z = exact.site_ops(qt.sigmax(), L), exact.site_ops(qt.sigmaz(), L)
    spins = -sum(J[i] * X[i] * X[(i + 1) % L] for i in range(L if pbc else L - 1))
    spins -= sum(h[i] * Z[i] for i in range(L))
    levels = spins.eigenenergies(eigvals=1)
    chain = both_sectors(IsingChain(L, J, h, pbc=pbc))
    energies = chain.sector_energies()
    E0, E1, parity = min(energies), max(energies), np.argmin(energies)
    assert np.isclose(E0, levels[0], rtol=0, atol=1e-12)
    psi = exact.lowest_state_by_parity(spins, L, 1 - parity)
    assert np.isclose(E1, qt.expect(spins, psi), rtol=0, atol=1e-12)


def test_the_errors_of_the_ising_chain_name_its_arguments():
    with pytest.raises(TypeError, match=r"^h must be real"):
        IsingChain(4, 1.0, None)
    with pytest.raises(ValueError, match=r"^J must be one number or L = 4 numbers"):
        IsingChain(4, np.ones(3), 1.0)


MODELS = {
    "XY": lambda x, L=4: XYChain(L, x, x, x, pbc=True).even,
    "Ising": lambda x, L=4: IsingChain(L, x, x, pbc=True).even,
    "Kitaev": lambda x, L=4: LongRangeKitaevChain(L, J=1.0, h=x, alpha=1.5, pbc=True).even,
}


@pytest.mark.parametrize("model", MODELS.values(), ids=MODELS.keys())
def test_every_real_number_is_accepted_as_a_uniform_value(model):
    reference = model(np.full(4, 2.0))
    numbers = (2, 2.0, np.int64(2), np.uint8(2), np.float32(2), np.array(2), Fraction(2))
    for x in (*numbers, [2, 2, 2, 2], [Fraction(2)] * 4):
        assert np.array_equal(model(x).bdg_matrix, reference.bdg_matrix)


@pytest.mark.parametrize("model", MODELS.values(), ids=MODELS.keys())
def test_wrong_inputs_of_the_models_raise_an_error(model):
    for x in (1 + 1j, np.complex64(1), np.full(4, 1 + 1j), "1", None, ["1"] * 4, [None] * 4):
        with pytest.raises(TypeError, match=r"^(Jx|J|h) must be real"):
            model(x)
    for x in (np.ones(3), np.ones(1), np.ones((4, 1))):
        with pytest.raises(ValueError, match="one number or L = 4 numbers"):
            model(x)
    for L in (0, -1):
        with pytest.raises(ValueError, match="L must be at least 1"):
            model(1.0, L)
    for L in (4.0, True):
        with pytest.raises(TypeError, match="L must be an integer"):
            model(1.0, L)
    for x in (np.nan, np.inf):
        with pytest.raises(ValueError, match=r"^(Jx|J|h) must be finite"):
            model(x)


@pytest.mark.parametrize("pbc", [False, True])
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_wrong_couplings_of_the_kitaev_chain_raise_an_error(L, pbc):
    # 1**nan is 1: with a distance of 1 only, alpha = nan gave a Hamiltonian
    def model(J=1.0, alpha=1.5):
        return LongRangeKitaevChain(L, J=J, h=1.0, alpha=alpha, pbc=pbc)

    for x in (np.nan, -np.inf, np.float32(np.nan)):
        with pytest.raises(ValueError, match=r"^alpha must be a finite number or infinity"):
            model(alpha=x)
    for x in (np.nan, np.inf, -np.inf):
        with pytest.raises(ValueError, match=r"^J must be finite"):
            model(J=x)
    for x in ("1", None, 1j):
        with pytest.raises(TypeError, match=r"^alpha must be a real number"):
            model(alpha=x)
    for x in (2, np.uint8(2), np.float32(2), Fraction(2)):
        chain, same = both_sectors(model(alpha=x)), both_sectors(model(alpha=2.0))
        assert np.array_equal(chain.even.bdg_matrix, same.even.bdg_matrix)
        assert np.array_equal(chain.odd.bdg_matrix, same.odd.bdg_matrix)


@pytest.mark.parametrize("pbc", [False, True])
def test_kitaev_with_infinite_exponent_is_the_ising_chain(pbc):
    kitaev = LongRangeKitaevChain(5, J=1.0, h=0.7, alpha=np.inf, pbc=pbc, kac_normalize=False)
    chain, ising = both_sectors(kitaev), both_sectors(IsingChain(5, 1.0, 0.7, pbc=pbc))
    assert np.array_equal(chain.even.bdg_matrix, ising.even.bdg_matrix)
    assert np.array_equal(chain.odd.bdg_matrix, ising.odd.bdg_matrix)


def test_the_parity_of_a_state_must_be_none_0_or_1():
    H = XYChain(4, 1.0, 0.3, 0.5, pbc=True).even
    for function in (H.bogoliubov_matrices, lambda parity: GaussianState.ground(H, parity)):
        for parity in (2, -1):
            with pytest.raises(
                ValueError, match=r"parity must be None, 0 \(even\) or 1 \(odd\), got"
            ):
                function(parity)


def test_without_pairing_terms_b_is_not_needed():
    X, Y = np.random.default_rng(0).normal(size=(2, 3, 3))
    A = X + X.T + 1j * (Y - Y.T)
    for matrix in (A, A.real):
        H, same = FermionicHamiltonian(matrix), FermionicHamiltonian(matrix, np.zeros((3, 3)))
        for name in ("A", "B", "bdg_matrix", "energies", "U", "V"):
            assert np.array_equal(getattr(H, name), getattr(same, name))
    with pytest.raises(ValueError, match="A must be Hermitian"):
        FermionicHamiltonian(np.array([[0.0, 1.0], [0.0, 0.0]]))


def test_the_arrays_of_the_caller_do_not_change():
    J = np.ones(4)
    XYChain(4, J, J, J, pbc=False)
    A, B = np.diag(J), np.zeros((4, 4))
    FermionicHamiltonian(A, B)
    A[0, 0], B[0, 0] = 1.0, 0.0  # they can still be modified
    assert np.array_equal(J, np.ones(4))


def test_a_hamiltonian_is_read_only():
    H = XYChain(4, 1.0, 0.3, 0.5, pbc=True).even
    late = FermionicHamiltonian(H.A, H.B, auto_diagonalize=False)
    for same in (H, late, copy.copy(H), copy.deepcopy(H), pickle.loads(pickle.dumps(H))):
        matrices = (same.A, same.B, same.bdg_matrix, same.bdg_eigenvectors, same.bdg_eigenvalues)
        for array in (*matrices, same.energies, same.U, same.V, *same.diagonalize()):
            with pytest.raises(ValueError, match="read-only"):
                array[0] = 0
    U, _ = H.bogoliubov_matrices()
    U[0] = 0  # a copy
    assert H.U[0].any()


def test_the_matrices_of_a_hamiltonian_cannot_be_replaced():
    H, other = XYChain(4, 1.0, 0.3, 0.5), XYChain(4, 1.0, 0.3, 2.0)
    late = FermionicHamiltonian(H.A, H.B, auto_diagonalize=False)
    for same in (H, late, copy.copy(H), copy.deepcopy(H), pickle.loads(pickle.dumps(H))):
        for name in ("L", "A", "B", "bdg_matrix"):
            with pytest.raises(AttributeError, match=f"^{name} cannot be changed"):
                setattr(same, name, getattr(other, name))
        assert np.array_equal(same.A, H.A) and np.array_equal(same.energies, H.energies)


@pytest.mark.parametrize("dtype", [bool, np.uint8, np.uint64, np.int8, int, np.float32])
def test_matrices_of_integers_and_booleans(dtype):
    # numpy gives 255 for the opposite of an unsigned 1, and an error for that of a boolean
    A = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    exact, H = FermionicHamiltonian(A.astype(float)), FermionicHamiltonian(A.astype(dtype))
    assert np.array_equal(H.bdg_matrix, exact.bdg_matrix)
    state = GaussianState.from_correlations(np.diag([1.0, 0.0, 0.0]))
    later = sesolve([[H, lambda t: 1.0]], state, [0.0, 0.5]).final_state
    assert np.allclose(later.covariance, state.evolve(exact, 0.5).covariance, atol=1e-12)


def test_integers_do_not_overflow():
    H = FermionicHamiltonian(np.diag(np.array([-128, 1], dtype=np.int8)))
    assert np.array_equal(H.bdg_matrix.diagonal(), [-128, 1, 128, -1])
    with pytest.raises(ValueError, match="B must be antisymmetric"):
        FermionicHamiltonian(np.eye(2), np.array([[0, 1], [255, 0]], dtype=np.uint8))


def test_a_hamiltonian_without_sites_raises_an_error():
    with pytest.raises(ValueError, match="at least one site"):
        FermionicHamiltonian(np.zeros((0, 0)), np.zeros((0, 0)))


def test_the_matrices_can_be_lists():
    A, B = [[1.0, 2j], [-2j, 0.5]], [[0, 1], [-1, 0]]
    H, expected = FermionicHamiltonian(A, B), FermionicHamiltonian(np.array(A), np.array(B))
    assert np.array_equal(H.bdg_matrix, expected.bdg_matrix)
    assert np.array_equal(FermionicHamiltonian(A).A, expected.A)
    with pytest.raises(ValueError, match="A must be a square matrix, got shape"):
        FermionicHamiltonian([1.0, 2.0])


def test_a_matrix_that_is_not_square_raises_an_error():
    for A in (np.array([1.0, 2.0, 3.0]), np.ones((2, 3)), np.array(1.0), np.ones((1, 2, 2))):
        for B in (None, np.zeros_like(A)):
            with pytest.raises(ValueError, match="A must be a square matrix, got shape"):
                FermionicHamiltonian(A, B)


def test_matrices_of_different_shapes_raise_an_error():
    for shape in ((3, 3), (2, 3), (1, 2), (1, 1), (2,), ()):
        with pytest.raises(ValueError, match=r"same shape, got \(2, 2\) and \("):
            FermionicHamiltonian(np.eye(2), np.zeros(shape))


@pytest.mark.parametrize("unit", [1e-5, 1.0, 1e9])
def test_the_symmetry_of_the_matrices_is_checked_in_the_units_of_the_hamiltonian(unit):
    A, B = np.eye(2), np.array([[0.0, 1.0], [-1.0, 0.0]])
    corner, zero = np.array([[0.0, 1.0], [0.0, 0.0]]), np.zeros((2, 2))
    FermionicHamiltonian(unit * (A + 1e-9 * corner), unit * (B + 1e-9 * corner))
    # the largest element of the two matrices together
    FermionicHamiltonian(unit * 1e-9 * corner, unit * B)
    FermionicHamiltonian(unit * A, unit * 1e-9 * corner)
    for wrong in (1e-7, 1.0):
        with pytest.raises(ValueError, match="A must be Hermitian"):
            FermionicHamiltonian(unit * (A + wrong * corner), unit * B)
        with pytest.raises(ValueError, match="B must be antisymmetric"):
            FermionicHamiltonian(unit * A, unit * (B + wrong * np.eye(2)))
    with pytest.raises(ValueError, match="A must be Hermitian"):
        FermionicHamiltonian(1e-9 * (A + corner), zero)
    # the tolerance is the same where the elements are not zero
    A = np.ones((2, 2))
    FermionicHamiltonian(unit * (A + 1e-9 * corner), unit * (B + 1e-9 * corner))
    with pytest.raises(ValueError, match="A must be Hermitian"):
        FermionicHamiltonian(unit * (A + 1e-7 * corner), unit * B)
    with pytest.raises(ValueError, match="B must be antisymmetric"):
        FermionicHamiltonian(unit * A, unit * (B + 1e-7 * corner))


def test_matrices_of_rounding_errors_and_zero_matrices_are_accepted():
    zero, noise = np.zeros((3, 3)), 1e-16 * np.random.default_rng(0).normal(size=(3, 3))
    assert np.array_equal(FermionicHamiltonian(zero, zero).energies, np.zeros(3))
    FermionicHamiltonian(noise, noise)
    FermionicHamiltonian(1e-9 * np.eye(3), noise)


@pytest.mark.parametrize("imaginary", [0, 1j])
def test_the_symmetric_part_of_the_matrices_is_used(imaginary):
    A, B, errors = np.random.default_rng(3).normal(size=(3, 4, 4))
    A, B = A + A.T + imaginary * (A - A.T), B - B.T + imaginary * (B - B.T)
    hermitian = FermionicHamiltonian(A + 1e-9 * (errors + errors.T) / 2, B)
    assert np.abs(hermitian.energies - FermionicHamiltonian(A, B).energies).max() > 1e-11
    changed = FermionicHamiltonian(A + 1e-9 * errors, B)
    assert np.allclose(changed.energies, hermitian.energies, rtol=0, atol=1e-14)


@pytest.mark.parametrize("value", [np.inf, np.nan])
def test_elements_that_are_not_finite_raise_an_error(value):
    for A, B in ((np.diag([value, 1.0]), np.zeros((2, 2))), (np.eye(2), np.diag([value, 0]))):
        with pytest.raises(ValueError, match="must be finite"):
            FermionicHamiltonian(A, B, auto_diagonalize=False)
