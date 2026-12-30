"""Gaussian states, pure and mixed, against exact density matrices of small chains."""

import copy
import pickle

import exact
import numpy as np
import pytest
import qutip as qt

from freefermions import (
    FermionicHamiltonian,
    Floquet,
    GaussianState,
    XYChain,
    correlators,
    expect,
    states,
)
from freefermions.dynamics import sesolve
from freefermions.measurement import measure_occupation

# the warning of ptrace for sites that are not neighbors
pytestmark = pytest.mark.filterwarnings("ignore:sel is not a block")

SIZES = [2, 3, 4, 5, 6]
BETAS = [0.0, 0.3, 50.0, np.inf]

ZERO_MODES = {  # Hamiltonian, number of zero modes
    "periodic XX chain": (exact.fermions(XYChain(6, 1.0, 1.0, 0.0, pbc=True).even), 2),
    "periodic XX chain, large couplings": (
        exact.fermions(XYChain(6, 1e3, 1e3, 0.0, pbc=True).even),
        2,
    ),
    "ordered open Ising chain": (XYChain(6, 1.0, 0.0, 0.0, pbc=False), 1),
    "H = 0": (FermionicHamiltonian(np.zeros((3, 3)), np.zeros((3, 3))), 3),
}


def random_hamiltonian(L, seed=0):
    rng = np.random.default_rng([L, seed])
    A, B = rng.normal(size=(2, L, L)) + 1j * rng.normal(size=(2, L, L))
    return FermionicHamiltonian(A + A.conj().T, B - B.T)


def exact_hamiltonian(H):
    return exact.quadratic_hamiltonian(H.A, H.B)


def close(x, y, tol=1e-12):
    return np.abs(np.asarray(x) - np.asarray(y)).max() < tol


def some_states(L):
    """(Gaussian state, exact density matrix): pure of both parities, evolved, and mixed."""
    H, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    pairs = []
    for parity in (0, 1):
        psi = exact.lowest_state_by_parity(exact_hamiltonian(H), L, parity)
        pairs.append((GaussianState.ground(H, parity), qt.ket2dm(psi)))
    rho = exact.thermal_state(exact_hamiltonian(H), 0.3)
    U = (-0.7j * exact_hamiltonian(H1)).expm()
    pairs.append((GaussianState.thermal(H, 0.3), rho))
    pairs.append((GaussianState.thermal(H, 0.3).evolve(H1, 0.7), U * rho * U.dag()))
    pairs.append((pairs[0][0].evolve(H1, 0.7), U * pairs[0][1] * U.dag()))
    return pairs


# ---------- Constructors and data ----------
@pytest.mark.parametrize("L", SIZES)
def test_covariance_and_correlations_match_exact_states(L):
    c = exact.fermion_ops(L)
    for state, rho in some_states(L):
        assert state.L == L
        assert close(state.covariance, exact.covariance(rho, L))
        G = [[qt.expect(c[j].dag() * c[i], rho) for j in range(L)] for i in range(L)]
        F = [[qt.expect(c[j] * c[i], rho) for j in range(L)] for i in range(L)]
        assert close(state.G, G)
        assert close(state.F, F)


@pytest.mark.parametrize("L", [2, 4])
def test_the_covariance_matrix_defines_the_whole_density_matrix(L):
    for state, rho in some_states(L):
        assert close(exact.gaussian_state(state.covariance).full(), rho.full())


@pytest.mark.parametrize("L", SIZES)
def test_purity_and_parity_match_exact_states(L):
    P = qt.tensor([qt.sigmaz()] * L)
    for state, rho in some_states(L):
        assert close(state.purity(), rho.purity())
        assert close(state.parity_expectation, qt.expect(P, rho))
        assert isinstance(state.purity(), float) and isinstance(state.parity_expectation, float)
        assert state.is_pure is bool(rho.purity() > 1 - 1e-9)


@pytest.mark.parametrize("parity", [0, 1])
def test_ground_has_the_requested_parity(parity):
    state = GaussianState.ground(random_hamiltonian(5), parity)
    assert close(state.parity_expectation, (-1) ** parity)


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("L", SIZES)
def test_thermal_state_matches_the_exact_one(L, beta):
    H = random_hamiltonian(L)
    rho = exact.thermal_state(exact_hamiltonian(H), beta)
    state = GaussianState.thermal(H, beta)
    assert close(state.covariance, exact.covariance(rho, L))
    assert close(state.purity(), rho.purity())
    assert close(expect(H, state), qt.expect(exact_hamiltonian(H), rho), 1e-11)


def test_infinite_temperature_is_the_maximally_mixed_state():
    state = GaussianState.thermal(random_hamiltonian(4), 0)
    assert np.array_equal(state.covariance, np.zeros((8, 8)))
    assert not state.is_pure
    assert close(state.purity(), 2.0**-4)


def test_without_zero_modes_zero_temperature_is_the_ground_state():
    H = random_hamiltonian(5)
    for beta in (1e4, 1.7e308, np.inf):
        with np.errstate(over="raise"):
            state = GaussianState.thermal(H, beta)
        assert state.is_pure
        assert close(state.covariance, GaussianState.ground(H).covariance)


@pytest.mark.parametrize("beta", [1e17, np.inf])
@pytest.mark.parametrize("H, modes", ZERO_MODES.values(), ids=ZERO_MODES.keys())
def test_zero_modes_stay_equally_mixed_at_zero_temperature(H, modes, beta):
    state = GaussianState.thermal(H, beta)
    rho = exact.thermal_state(exact_hamiltonian(H), np.inf)
    assert close(state.covariance, exact.covariance(rho, H.L))
    assert close(state.purity(), 2.0**-modes)
    assert close(state.parity_expectation, 0)

    ground = GaussianState.ground(H)
    assert ground.is_pure and not state.is_pure
    scale = max(1.0, np.abs(H.energies).max())
    assert close(expect(H, ground) / scale, H.ground_state_energy() / scale)
    assert close(expect(H, state) / scale, H.ground_state_energy() / scale)


@pytest.mark.parametrize("parity", [0, 1])
@pytest.mark.parametrize("H, modes", ZERO_MODES.values(), ids=ZERO_MODES.keys())
def test_ground_with_zero_modes_is_a_lowest_state_of_the_requested_parity(H, modes, parity):
    # the state is not unique: H rho = E0 rho and P rho = +-rho hold for every choice
    rho = exact.gaussian_state(GaussianState.ground(H, parity).covariance)
    scale = max(1.0, np.abs(H.energies).max())
    error = (exact_hamiltonian(H) - H.ground_state_energy()) * rho / scale
    assert close(error.full(), 0)
    P = qt.tensor([qt.sigmaz()] * H.L)
    assert close((P * rho).full(), (-1) ** parity * rho.full())


@pytest.mark.parametrize("beta", [1e17, np.inf])
def test_zero_modes_with_a_rounding_error_are_zero_modes(beta):
    # the computed value of these two energies is above 1e-14, because the couplings are large
    H = XYChain(50, 1e3, 1e3, 0.0, pbc=True).even
    assert np.sum(H.energies < 1e-10) == 2
    assert close(GaussianState.thermal(H, beta).purity(), 0.25)


@pytest.mark.parametrize("beta", [0.7, 50.0])
def test_thermal_state_with_a_small_splitting(beta):
    H = XYChain(6, 1.0, 0.0, 0.3, pbc=False)
    assert 0 < H.energies.min() < 1e-2
    rho = exact.thermal_state(exact.xy_hamiltonian(6, 1.0, 0.0, 0.3, pbc=False), beta)
    assert close(GaussianState.thermal(H, beta).covariance, exact.covariance(rho, 6), 1e-11)


@pytest.mark.parametrize("L", SIZES)
def test_a_state_is_rebuilt_from_its_covariance_and_from_its_correlations(L):
    for state, _ in some_states(L):
        for same in (
            GaussianState.from_covariance(state.covariance),
            GaussianState.from_correlations(state.G, state.F),
        ):
            assert close(same.covariance, state.covariance, 1e-14)
            assert same.is_pure == state.is_pure


def test_random_states():
    pure = [GaussianState.random(3, rng=seed) for seed in range(20)]
    assert all(state.is_pure for state in pure)
    assert {round(state.parity_expectation) for state in pure} == {-1, 1}

    mixed = GaussianState.random(3, pure=False, rng=0)
    assert not mixed.is_pure
    rho = exact.gaussian_state(mixed.covariance)
    assert rho.eigenenergies().min() > 0
    assert close(exact.covariance(rho, 3), mixed.covariance)

    again = GaussianState.random(3, pure=False, rng=np.random.default_rng(0))
    assert np.array_equal(again.covariance, mixed.covariance)
    assert not close(GaussianState.random(3).covariance, GaussianState.random(3).covariance, 1e-3)


# ---------- Overlap ----------
@pytest.mark.parametrize("L", SIZES)
def test_overlap_matches_the_trace_of_the_product(L):
    pairs = some_states(L)
    mixed = GaussianState.random(L, pure=False, rng=L)
    pairs.append((mixed, exact.gaussian_state(mixed.covariance)))
    for state1, rho1 in pairs:
        for state2, rho2 in pairs:
            overlap = state1.overlap(state2)
            assert isinstance(overlap, float)
            assert close(overlap, (rho1 * rho2).tr())


def test_overlap_of_orthogonal_states_vanishes_to_machine_precision():
    H = random_hamiltonian(6)
    assert abs(GaussianState.ground(H, 0).overlap(GaussianState.ground(H, 1))) < 1e-14


def test_overlap_of_large_states_does_not_underflow():
    # the determinant is 2^-1200, below the smallest double, and the overlap 2^-600
    state = GaussianState.from_covariance(np.zeros((1200, 1200)))
    assert np.isclose(state.overlap(state), 2.0**-600, rtol=1e-10, atol=0)
    assert np.isclose(state.purity(), 2.0**-600, rtol=1e-10, atol=0)


# ---------- Partial trace ----------
@pytest.mark.parametrize("first, last", [(0, 1), (0, 3), (1, 2), (1, 4), (2, 5), (4, 5), (3, 3)])
def test_ptrace_of_a_contiguous_block_is_the_one_of_the_spins(first, last):
    block = range(first, last + 1)
    for state, rho in some_states(6):
        reduced = rho.ptrace(list(block))
        kept = state.ptrace(block)
        assert len(block) == kept.L
        assert close(kept.covariance, exact.covariance(reduced, len(block)))
        assert close(kept.purity(), reduced.purity())


@pytest.mark.parametrize("sites", [(1, 2), (0, 2), (0, 1, 3)])
def test_ptrace_is_the_partial_trace_of_the_fermions(sites):
    for state, rho in some_states(4):
        reduced = exact.gaussian_state(state.ptrace(list(sites)).covariance)
        assert close(reduced.full(), exact.fermionic_ptrace(rho, sites, 4).full())


def test_ptrace_of_separate_sites_is_not_the_one_of_the_spins():
    state, rho = some_states(4)[2]
    reduced = exact.gaussian_state(state.ptrace([0, 2]).covariance)
    assert not close(reduced.full(), rho.ptrace([0, 2]).full(), 1e-3)
    assert not close(state.ptrace([0, 2]).purity(), rho.ptrace([0, 2]).purity(), 1e-3)


def test_ptrace_accepts_an_integer_a_list_or_a_range_in_any_order():
    state = GaussianState.random(4, pure=False, rng=0)
    M = state.covariance
    assert np.array_equal(state.ptrace(2).covariance, M[4:6, 4:6])
    assert np.array_equal(state.ptrace(np.int64(2)).covariance, M[4:6, 4:6])
    assert np.array_equal(state.ptrace([1, 2]).covariance, M[2:6, 2:6])
    assert np.array_equal(state.ptrace(range(1, 3)).covariance, M[2:6, 2:6])
    assert np.array_equal(state.ptrace([2, 0]).covariance, state.ptrace([0, 2]).covariance)
    assert np.array_equal(state.ptrace(np.array([2, 1])).covariance, M[2:6, 2:6])
    assert np.array_equal(state.ptrace(range(4)).covariance, M)


# ---------- Evolution ----------
@pytest.mark.parametrize("L", SIZES)
def test_evolution_composes_and_can_be_reversed(L):
    H = random_hamiltonian(L)
    for state in (GaussianState.random(L, rng=1), GaussianState.random(L, pure=False, rng=1)):
        evolved = state.evolve(H, 0.4).evolve(H, 0.5)
        assert close(evolved.covariance, state.evolve(H, 0.9).covariance, 1e-11)
        assert close(evolved.evolve(H, -0.9).covariance, state.covariance, 1e-11)
        assert evolved.is_pure == state.is_pure


@pytest.mark.parametrize("name", ["periodic XX chain", "ordered open Ising chain", "H = 0"])
def test_evolution_with_zero_modes_and_degenerate_levels(name):
    H, _ = ZERO_MODES[name]
    U = (-0.7j * exact_hamiltonian(H)).expm()
    for state, rho in some_states(H.L):
        assert close(state.evolve(H, 0.7).covariance, exact.covariance(U * rho * U.dag(), H.L))


def test_thermal_state_is_stationary():
    H = random_hamiltonian(5)
    state = GaussianState.thermal(H, 0.2)
    assert close(state.evolve(H, 1.7).covariance, state.covariance)


def test_a_state_stays_valid_and_pure_after_many_operations():
    H = random_hamiltonian(4)
    state = GaussianState.ground(H, 1)
    for _ in range(2000):
        state = state.evolve(H, 0.37)
    assert state.is_pure
    assert close(GaussianState.from_covariance(state.covariance).covariance, state.covariance)
    assert close(state.covariance, GaussianState.ground(H, 1).covariance, 1e-10)


# ---------- Correlations and energy ----------
@pytest.mark.parametrize("L", SIZES)
def test_correlators_match_exact_states(L):
    for state, rho in some_states(L):
        XX, ZZ = exact.correlators(rho, L)
        YY = exact.yy_correlations(rho, L)
        for function, expected in (
            (correlators.xx, XX),
            (correlators.yy, YY),
            (correlators.zz, ZZ),
        ):
            matrix = function(state)
            assert matrix.dtype == float and matrix.shape == (L, L)
            assert close(matrix, expected)
            if function is not correlators.zz:
                for i in range(L):
                    assert close(function(state, i), expected[i])
            for i in range(L):
                for j in range(L):
                    element = function(state, i, j)
                    assert isinstance(element, float)
                    assert close(element, expected[i, j])
        mz = correlators.magnetization_z(state)
        assert mz.dtype == float
        assert close(mz, [qt.expect(Z, rho) for Z in exact.site_ops(qt.sigmaz(), L)])


@pytest.mark.parametrize("L", SIZES)
def test_expect_matches_exact_states(L):
    H = random_hamiltonian(L, seed=2)
    for state, rho in some_states(L):
        assert isinstance(expect(H, state), float)
        assert close(expect(H, state), qt.expect(exact_hamiltonian(H), rho), 1e-11)


def test_expect_gives_an_occupation_up_to_one_half():
    state = GaussianState.thermal(random_hamiltonian(4), 0.3)
    A = np.zeros((4, 4))
    A[2, 2] = 0.5
    n_2 = FermionicHamiltonian(A, np.zeros((4, 4)))
    assert close(expect(n_2, state) + 0.5, state.G[2, 2])


@pytest.mark.parametrize("parity", [None, 0, 1])
@pytest.mark.parametrize("L", [2, 5, 6, 21])
def test_ground_states_and_quenches_agree_with_the_bogoliubov_matrices(L, parity):
    H, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    ground, UV = GaussianState.ground(H, parity), np.vstack(H.bogoliubov_matrices(parity))
    R, phases = H1.bdg_eigenvectors, np.exp(-1.4j * H1.bdg_eigenvalues)
    for state, (U, V) in (
        (ground, np.split(UV, 2)),
        (ground.evolve(H1, 0.7), np.split((R * phases) @ R.conj().T @ UV, 2)),
    ):
        G, F = V.conj() @ V.T, V.conj() @ U.T
        assert close(state.G, G, 1e-11)
        assert close(state.F, F, 1e-11)
        assert close(GaussianState.from_correlations(G, F).covariance, state.covariance, 1e-11)


# ---------- Immutability ----------
def test_states_cannot_be_changed():
    M = np.array(GaussianState.random(3, rng=0).covariance)
    state = GaussianState.from_covariance(M)
    M[0, 1] = 7.0  # the state holds a copy
    assert state.covariance[0, 1] != 7.0

    for same in (state, copy.deepcopy(state), pickle.loads(pickle.dumps(state))):
        for name in ("covariance", "G", "F"):
            with pytest.raises(ValueError, match="read-only"):
                getattr(same, name)[0, 1] = 0.0
            with pytest.raises(AttributeError):
                setattr(same, name, 0)
        with pytest.raises(ValueError, match="read-only"):
            same.covariance.base[0, 1] = 5.0
        with pytest.raises(AttributeError):
            same.other = 0
        assert np.array_equal(same.covariance, state.covariance)


def test_repr_gives_the_number_of_sites():
    assert repr(GaussianState.random(3, rng=0)) == "GaussianState(L=3)"


# ---------- Errors ----------
def antisymmetric(*rows):
    upper = np.array(rows, dtype=float)
    return upper - upper.T


def test_a_state_is_built_only_by_its_constructors():
    with pytest.raises(TypeError, match="from_covariance"):
        GaussianState(np.zeros((2, 2)))


@pytest.mark.parametrize("parity", [2, -1, "even"])
def test_ground_rejects_an_invalid_parity(parity):
    with pytest.raises(ValueError, match="parity"):
        GaussianState.ground(random_hamiltonian(2), parity)


@pytest.mark.parametrize("beta", [-0.1, -np.inf, np.nan])
def test_thermal_rejects_an_invalid_beta(beta):
    with pytest.raises(ValueError, match="beta"):
        GaussianState.thermal(random_hamiltonian(2), beta)


@pytest.mark.parametrize(
    "M, message",
    [
        (np.zeros((3, 3)), "2L x 2L"),
        (np.zeros((2, 4)), "2L x 2L"),
        (np.zeros(4), "2L x 2L"),
        (np.zeros((0, 0)), "2L x 2L"),
        (np.full((2, 2), np.nan), "finite"),
        (1j * antisymmetric([0, 0.5], [0, 0]), "real"),
        (np.array([[0, 0.5], [0.5, 0]]), "antisymmetric"),
        (np.array([[0.1, 0.5], [-0.5, 0]]), "antisymmetric"),
        (antisymmetric([0, 1.001], [0, 0]), "singular value"),
    ],
)
def test_from_covariance_rejects_invalid_matrices(M, message):
    with pytest.raises(ValueError, match=message):
        GaussianState.from_covariance(M)


HALF = np.eye(2) / 2


@pytest.mark.parametrize(
    "G, F, message",
    [
        (np.zeros((2, 3)), np.zeros((2, 3)), "L x L"),
        (np.zeros(2), np.zeros(2), "L x L"),
        (np.zeros((0, 0)), np.zeros((0, 0)), "L x L"),
        (HALF, np.zeros((3, 3)), "L x L"),
        (HALF, np.full((2, 2), np.inf), "finite"),
        (np.array([[0.5, 0.1], [0.2, 0.5]]), np.zeros((2, 2)), "Hermitian"),
        (HALF, np.array([[0, 0.1], [0.1, 0]]), "antisymmetric"),
        (np.diag([1.1, 0.5]), np.zeros((2, 2)), r"\[0, 1\]"),
        (np.diag([-0.1, 0.5]), np.zeros((2, 2)), r"\[0, 1\]"),
        (np.zeros((2, 2)), antisymmetric([0, 0.1], [0, 0]), "compatible"),
    ],
)
def test_from_correlations_rejects_invalid_matrices(G, F, message):
    with pytest.raises(ValueError, match=message):
        GaussianState.from_correlations(G, F)


def test_without_pairing_f_is_not_needed():
    G = GaussianState.thermal(FermionicHamiltonian(random_hamiltonian(3).A), 0.4).G
    state = GaussianState.from_correlations(G)
    assert np.array_equal(
        state.covariance, GaussianState.from_correlations(G, np.zeros((3, 3))).covariance
    )
    assert close(state.G, G) and close(state.F, 0)
    for wrong in (np.zeros((2, 3)), np.zeros(2)):
        with pytest.raises(ValueError, match="L x L"):
            GaussianState.from_correlations(wrong)


def test_rounding_errors_are_accepted_by_the_constructors():
    M = antisymmetric([0, 1 + 1e-9], [0, 0])
    M[0, 1] += 1e-9
    state = GaussianState.from_covariance(M.astype(complex))  # with a zero imaginary part
    assert state.covariance.dtype == np.float64
    assert np.array_equal(state.covariance, -state.covariance.T)
    assert state.is_pure
    assert GaussianState.from_correlations([[1 + 1e-9]], [[0]]).is_pure


def test_inputs_in_single_precision_are_converted_to_double_precision():
    state = GaussianState.from_covariance(np.array([[0, 1], [-1, 0]], np.float32))
    assert state.covariance.dtype == np.float64
    assert state.is_pure

    G, F = np.diag([1, 0]).astype(np.complex64), np.zeros((2, 2), np.float32)
    single = GaussianState.from_correlations(G, F)
    assert single.covariance.dtype == np.float64
    assert single.is_pure


def test_almost_pure_states_are_told_from_pure_ones():
    assert GaussianState.from_covariance(antisymmetric([0, 1 - 1e-11], [0, 0])).is_pure
    assert not GaussianState.from_covariance(antisymmetric([0, 1 - 1e-9], [0, 0])).is_pure


@pytest.mark.parametrize("sel", [[], range(0), [0, 0], [3], [-1], 3, -1, [0, 1, 5]])
def test_ptrace_rejects_invalid_sites(sel):
    with pytest.raises(ValueError, match="sel"):
        GaussianState.random(3, rng=0).ptrace(sel)


@pytest.mark.parametrize(
    "sel", [[0, 0.5], 0.5, None, "a", True, [True, False], np.array([True, False])]
)
def test_ptrace_rejects_sites_that_are_not_integers(sel):
    with pytest.raises(TypeError, match="sel is not an integer"):
        GaussianState.random(3, rng=0).ptrace(sel)


def test_arguments_of_the_wrong_kind_are_named():
    state, H = GaussianState.random(2, rng=0), random_hamiltonian(2)
    calls = [
        (
            lambda: expect(state, H),
            "oper must be a FermionicHamiltonian or a PeriodicSpinChain, got GaussianState",
        ),
        (lambda: expect(H, state.G), "state must be a GaussianState, got ndarray"),
        (lambda: state.overlap(H), "other must be a GaussianState"),
        (lambda: state.evolve(state, 1.0), "H must be a FermionicHamiltonian"),
        (lambda: state.evolve(H, 1j), "t must be a real number, got 1j"),
        (lambda: state.evolve(H, np.complex128(1j)), "t must be a real number"),
        (lambda: GaussianState.thermal(H, "1"), "beta must be a real number, got '1'"),
        (lambda: GaussianState.random(2.0), "L must be an integer, got 2.0"),
        (lambda: GaussianState.thermal(state, 1.0), "H must be a FermionicHamiltonian"),
        (lambda: GaussianState.ground(state), "H must be a FermionicHamiltonian"),
        (lambda: correlators.xx(H), "state must be a GaussianState"),
        (lambda: correlators.yy(H), "state must be a GaussianState"),
        (lambda: correlators.zz(H, 0, 1), "state must be a GaussianState"),
        (lambda: correlators.magnetization_z(H), "state must be a GaussianState"),
    ]
    for call, message in calls:
        with pytest.raises(TypeError, match=message):
            call()


def test_sizes_must_agree():
    state, H = GaussianState.random(3, rng=0), random_hamiltonian(2)
    with pytest.raises(ValueError, match="same number of sites"):
        state.overlap(GaussianState.random(2, rng=0))
    with pytest.raises(ValueError, match="same number of sites"):
        state.evolve(H, 1.0)
    with pytest.raises(ValueError, match="same number of sites"):
        expect(H, state)


@pytest.mark.parametrize("t", [np.nan, np.inf])
def test_evolve_rejects_an_invalid_time(t):
    with pytest.raises(ValueError, match="t must be"):
        GaussianState.random(2, rng=0).evolve(random_hamiltonian(2), t)


@pytest.mark.parametrize("L", [0, -1])
def test_random_rejects_an_invalid_size(L):
    with pytest.raises(ValueError, match="L must be"):
        GaussianState.random(L)


@pytest.mark.parametrize("function", [correlators.xx, correlators.yy, correlators.zz])
def test_correlators_reject_invalid_sites(function):
    state = GaussianState.random(3, rng=0)
    for i, j in ((None, 1), (0, None)):
        if j is None and function is not correlators.zz:  # the row of the site i
            assert function(state, i, j).shape == (3,)
            continue
        with pytest.raises(ValueError, match="both"):
            function(state, i, j)
    if function is not correlators.zz:
        with pytest.raises(ValueError, match="3 in the argument i is not between 0 and 2"):
            function(state, 3)
        with pytest.raises(TypeError, match="state must be a GaussianState"):
            function(state.covariance, 0)
    for i, j in ((0, 3), (3, 3), (-1, 1)):
        with pytest.raises(ValueError, match=r"in the argument [ij] is not between 0 and 2"):
            function(state, i, j)
    with pytest.raises(TypeError, match=r"0\.5 in the argument i "):
        function(state, 0.5, 1)
    with pytest.raises(TypeError, match=r"0\.5 in the argument j "):
        function(state, 1, 0.5)
    with pytest.raises(TypeError, match=r"True in the argument i "):
        function(state, True, 0)


@pytest.mark.parametrize("pure", [True, False])
def test_the_parity_is_computed_once_and_is_that_of_each_state(monkeypatch, pure):
    H, calls = random_hamiltonian(4), []
    pfaffian = states.pfaffian
    monkeypatch.setattr(states, "pfaffian", lambda M: calls.append(1) or pfaffian(M))
    state = GaussianState.random(4, pure=pure, rng=1)
    before = state.evolve(H, 0.7)  # it does not know the parity
    assert not calls
    P = state.parity_expectation
    for same in (state, state.evolve(H, 0.7), Floquet(H, 1.0).evolve(state, 3)):
        assert same.parity_expectation == P
    assert len(calls) == 1
    # these states compute their own, also if they come from a state that knows it
    _, measured = measure_occupation(state, 1, rng=0)
    other = GaussianState.ground(H, parity=int(P > 0))
    solved = sesolve(H, state, [0.0, 0.7]).final_state
    new = (before, state.ptrace([0, 2]), measured, other, solved, state.evolve(H, 0.7).ptrace(1))
    for each in (
        *new,
        state.evolve(H, 0.7),
        copy.deepcopy(state),
        pickle.loads(pickle.dumps(state)),
    ):
        assert close(each.parity_expectation, pfaffian(each.covariance).real)
    assert not close(state.ptrace([0, 2]).parity_expectation, P, 1e-3)
    assert close(state.evolve(H, -1e4).parity_expectation, P)
