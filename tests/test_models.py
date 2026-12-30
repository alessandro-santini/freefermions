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
    KitaevChain,
    XYChain,
    expect,
    ground_state_energy_and_parity,
    parity_sector_hamiltonians,
)
from freefermions.correlators import xx, zz
from freefermions.quantum_info import entropy_profile


@pytest.mark.parametrize("kac_normalize", [True, False])
def test_kitaev_with_large_exponent_is_the_nearest_neighbour_ising_chain(kac_normalize):
    L, hz = 10, 0.7
    kitaev = KitaevChain(L, hz, alpha=60.0, pbc=False, kac_normalize=kac_normalize)
    ising = XYChain(L, 1.0, 0.0, hz, pbc=False)

    assert np.allclose(kitaev.A, ising.A, atol=1e-12)
    assert np.allclose(kitaev.B, ising.B, atol=1e-12)
    assert np.isclose(kitaev.ground_state_energy(), ising.ground_state_energy())


@pytest.mark.parametrize("alpha", [0.5, 1.5, 3.0])
@pytest.mark.parametrize("pbc", [True, False])
def test_kitaev_matrices_have_the_required_symmetries(alpha, pbc):
    H = KitaevChain(8, 0.4, alpha, pbc=pbc, parity=0 if pbc else None)
    assert np.allclose(H.A, H.A.conj().T)
    assert np.allclose(H.B, -H.B.T)


def test_parity_sectors_differ_only_with_periodic_boundaries():
    even, odd = parity_sector_hamiltonians(XYChain, 8, 1.0, 0.0, 0.5, pbc=True)
    assert not np.allclose(even.A, odd.A)

    even, odd = parity_sector_hamiltonians(XYChain, 8, 1.0, 0.0, 0.5, pbc=False)
    assert np.allclose(even.A, odd.A) and np.allclose(even.B, odd.B)


def test_the_functions_of_both_sectors_are_for_rings_unless_pbc_is_false():
    J, h = np.random.default_rng(4).normal(size=(2, 5))
    for model, args in ((XYChain, (J, 0.3, h)), (IsingChain, (J, h)), (KitaevChain, (h, 1.5))):
        sectors = [model(5, *args, pbc=True, parity=parity) for parity in (0, 1)]
        energies = ground_state_energy_and_parity(model, 5, *args)
        assert energies == ground_state_energy_and_parity(model, 5, *args, pbc=True)
        # the parity was ignored, and a function of the user can have other arguments
        for found in (
            parity_sector_hamiltonians(model, 5, *args),
            parity_sector_hamiltonians(model, 5, *args, parity=1),
            parity_sector_hamiltonians(lambda parity, sectors=sectors: sectors[parity]),
        ):
            for H, expected in zip(found, sectors, strict=True):
                assert np.array_equal(H.bdg_matrix, expected.bdg_matrix)
    H, _ = parity_sector_hamiltonians(IsingChain, 5, J, h, False)
    assert np.array_equal(H.bdg_matrix, IsingChain(5, J, h).bdg_matrix)
    with pytest.raises(TypeError, match="multiple values for argument 'parity'"):
        parity_sector_hamiltonians(XYChain, 5, J, 0.3, h, 0)


@pytest.mark.parametrize("hz", [0.5, 1.5], ids=["ordered", "disordered"])
@pytest.mark.parametrize("L", [6, 7])
def test_parity_label_is_the_fermion_parity_of_the_exact_ground_state(L, hz):
    # (-1)^N_f = prod_i Z_i, since n_i = (1 - Z_i) / 2.
    _, _, parity = ground_state_energy_and_parity(XYChain, L, 1.0, 0.0, hz, pbc=True)
    _, psi = exact.ground_state(exact.xy_hamiltonian(L, 1.0, 0.0, hz, pbc=True))
    parity_operator = qt.tensor([qt.sigmaz()] * L)
    assert np.isclose(qt.expect(parity_operator, psi), (-1) ** parity)


# (L, Jx, Jy, hz): in several of these a Bogoliubov vacuum has the wrong parity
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
@pytest.mark.parametrize("L, Jx, Jy, hz", SECTOR_CASES)
def test_energies_of_both_parity_sectors_match_exact_diagonalization(L, Jx, Jy, hz, pbc):
    E0, E_other, parity = ground_state_energy_and_parity(XYChain, L, Jx, Jy, hz, pbc=pbc)

    sector_energies = exact.lowest_energy_by_parity(exact.xy_hamiltonian(L, Jx, Jy, hz, pbc), L)

    assert np.isclose(E0, min(sector_energies))
    assert np.isclose(E_other, max(sector_energies))
    assert np.isclose(sector_energies[parity], min(sector_energies))


# (L, Jx, Jy, hz, parity): the vacuum of the sector has the other parity, and the
# quasiparticle of lowest energy is not degenerate.
ONE_QUASIPARTICLE_CASES = [
    (6, 1.0, 0.0, 1.5, 1),
    (5, -1.0, 0.0, 0.5, 0),
    (6, 1.0, 0.4, 2.0, 1),
]


@pytest.mark.parametrize("L, Jx, Jy, hz, parity", ONE_QUASIPARTICLE_CASES)
def test_correlations_of_the_lowest_state_of_a_sector_match_exact_diagonalization(
    L, Jx, Jy, hz, parity
):
    H = XYChain(L, Jx, Jy, hz, parity=parity, pbc=True)
    assert H.vacuum_parity() != parity

    state = GaussianState.ground(H, parity=parity)

    H_exact = exact.xy_hamiltonian(L, Jx, Jy, hz, pbc=True)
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
    H = XYChain(6, 1.0, 0.0, 0.5, parity=0, pbc=True)
    assert H.vacuum_parity() == 0
    assert np.allclose(GaussianState.ground(H, parity=0).G, GaussianState.ground(H).G)


@pytest.mark.parametrize("kac_normalize", [True, False])
@pytest.mark.parametrize("pbc", [True, False])
@pytest.mark.parametrize("alpha", [0.5, 1.5])
@pytest.mark.parametrize("L", [5, 6])
def test_long_range_kitaev_matches_the_equivalent_spin_chain(L, alpha, pbc, kac_normalize):
    hz, J = 0.7, 0.9
    E0, E_other, parity = ground_state_energy_and_parity(
        KitaevChain, L, hz, alpha, J=J, pbc=pbc, kac_normalize=kac_normalize
    )

    reference = exact.kitaev_cluster_hamiltonian(L, hz, alpha, J, pbc, kac_normalize)
    sector_energies = exact.lowest_energy_by_parity(reference, L)

    assert np.isclose(E0, min(sector_energies))
    assert np.isclose(E_other, max(sector_energies))
    assert np.isclose(sector_energies[parity], min(sector_energies))


@pytest.mark.parametrize("parity", [0, 1])
def test_kitaev_and_xy_label_the_parity_sectors_in_the_same_way(parity):
    L, hz = 10, 0.7
    kitaev = KitaevChain(L, hz, alpha=60.0, parity=parity, pbc=True, kac_normalize=False)
    xy = XYChain(L, 1.0, 0.0, hz, parity=parity, pbc=True)
    assert np.allclose(kitaev.A, xy.A, atol=1e-12)
    assert np.allclose(kitaev.B, xy.B, atol=1e-12)


def test_kitaev_with_periodic_boundaries_matches_exact_diagonalization_at_large_exponent():
    # For a very large exponent only nearest neighbours couple and the model
    # is the transverse-field Ising chain, where the free-fermion map is exact.
    L, hz = 8, 0.6
    E0, _, parity = ground_state_energy_and_parity(
        KitaevChain, L, hz, 60.0, pbc=True, kac_normalize=False
    )
    E0_exact, psi = exact.ground_state(exact.xy_hamiltonian(L, 1.0, 0.0, hz, pbc=True))
    assert np.isclose(E0, E0_exact, rtol=1e-10)
    assert np.isclose(qt.expect(qt.tensor([qt.sigmaz()] * L), psi), (-1) ** parity)


@pytest.mark.parametrize("L", [9, 10])
@pytest.mark.parametrize("parity", [0, 1])
def test_kitaev_with_periodic_boundaries_is_translation_invariant(L, parity):
    H = KitaevChain(L, 0.7, 1.5, parity=parity, pbc=True)
    # Shift by one site; the fermion that crosses the boundary picks up the
    # boundary sign (antiperiodic in the even sector, periodic in the odd one).
    shift = np.roll(np.eye(L), 1, axis=0)
    shift[0, -1] *= -((-1) ** parity)
    assert np.allclose(shift @ H.A @ shift.T, H.A)
    assert np.allclose(shift @ H.B @ shift.T, H.B)


def test_the_ising_chain_is_the_xy_chain_with_one_coupling():
    J, h = np.random.default_rng(0).normal(size=(2, 5))
    for pbc, parity in ((True, 0), (True, 1), (False, None)):
        H = IsingChain(5, J, h, pbc, parity)
        assert np.array_equal(H.bdg_matrix, XYChain(5, J, 0.0, h, parity, pbc).bdg_matrix)
    assert np.array_equal(IsingChain(5, J, h).bdg_matrix, XYChain(5, J, 0.0, h).bdg_matrix)


@pytest.mark.parametrize("pbc", [True, False])
def test_the_ising_chain_matches_exact_diagonalization(pbc):
    L = 6
    J, h = np.random.default_rng(1).normal(size=(2, L))
    X, Z = exact.site_ops(qt.sigmax(), L), exact.site_ops(qt.sigmaz(), L)
    spins = -sum(J[i] * X[i] * X[(i + 1) % L] for i in range(L if pbc else L - 1))
    spins -= sum(h[i] * Z[i] for i in range(L))
    levels = spins.eigenenergies(eigvals=1)
    E0, E1, parity = ground_state_energy_and_parity(IsingChain, L, J, h, pbc=pbc)
    assert np.isclose(E0, levels[0], rtol=0, atol=1e-12)
    psi = exact.lowest_state_by_parity(spins, L, 1 - parity)
    assert np.isclose(E1, qt.expect(spins, psi), rtol=0, atol=1e-12)
    sectors = parity_sector_hamiltonians(IsingChain, L, J, h, pbc=pbc)
    H = IsingChain(L, J, h, pbc=pbc, parity=parity if pbc else None)
    assert np.array_equal(sectors[parity].bdg_matrix, H.bdg_matrix)


def test_the_errors_of_the_ising_chain_name_its_arguments():
    with pytest.raises(TypeError, match=r"^h must be real"):
        IsingChain(4, 1.0, None)
    with pytest.raises(ValueError, match=r"^J must be one number or L = 4 numbers"):
        IsingChain(4, np.ones(3), 1.0)
    for more in ((1,), (0.5, 1)):  # the arguments in the order of XYChain
        with pytest.raises(TypeError, match=r"^pbc must be True or False, got .* before parity"):
            IsingChain(4, 1.0, 0.0, *more)


MODELS = {
    "XY": lambda x, L=4: XYChain(L, x, x, x, parity=0, pbc=True),
    "Ising": lambda x, L=4: IsingChain(L, x, x, pbc=True, parity=0),
    "Kitaev": lambda x, L=4: KitaevChain(L, x, 1.5, parity=0, pbc=True),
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
        with pytest.raises(TypeError, match=r"^(Jx|J|hz) must be real"):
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
        with pytest.raises(ValueError, match=r"^(Jx|J|hz) must be finite"):
            model(x)


def test_the_parity_of_the_models_must_be_none_0_or_1():
    message = r"parity must be None, 0 \(even\) or 1 \(odd\), got"
    for parity in (2, -1):
        for pbc in (True, False):
            with pytest.raises(ValueError, match=message):
                XYChain(4, 1.0, 0.0, 0.5, parity=parity, pbc=pbc)
            with pytest.raises(ValueError, match=message):
                KitaevChain(4, 0.5, 1.5, parity=parity, pbc=pbc)
            with pytest.raises(ValueError, match=message):
                IsingChain(4, 1.0, 0.5, parity=parity, pbc=pbc)


def test_the_parity_of_a_state_must_be_none_0_or_1():
    H = XYChain(4, 1.0, 0.3, 0.5, parity=0, pbc=True)
    for function in (H.bogoliubov_matrices, lambda parity: GaussianState.ground(H, parity)):
        for parity in (2, -1):
            with pytest.raises(
                ValueError, match=r"parity must be None, 0 \(even\) or 1 \(odd\), got"
            ):
                function(parity)


def test_the_arrays_of_the_caller_do_not_change():
    J = np.ones(4)
    XYChain(4, J, J, J, pbc=False)
    A, B = np.diag(J), np.zeros((4, 4))
    FermionicHamiltonian(A, B)
    A[0, 0], B[0, 0] = 1.0, 0.0  # they can still be modified
    assert np.array_equal(J, np.ones(4))


def test_a_hamiltonian_is_read_only():
    H = XYChain(4, 1.0, 0.3, 0.5, parity=0, pbc=True)
    late = FermionicHamiltonian(H.A, H.B, auto_diagonalize=False)
    for same in (H, late, H.copy(), copy.deepcopy(H), pickle.loads(pickle.dumps(H))):
        matrices = (same.A, same.B, same.bdg_matrix, same.bdg_eigenvectors, same.bdg_eigenvalues)
        for array in (*matrices, same.energies, same.U, same.V, *same.diagonalize()):
            with pytest.raises(ValueError, match="read-only"):
                array[0] = 0
    U, _ = H.bogoliubov_matrices()
    U[0] = 0  # a copy
    assert H.U[0].any()


def test_a_hamiltonian_without_sites_raises_an_error():
    with pytest.raises(ValueError, match="at least one site"):
        FermionicHamiltonian(np.zeros((0, 0)), np.zeros((0, 0)))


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
