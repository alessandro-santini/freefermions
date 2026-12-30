"""Floquet: one period of a drive against exact many-body propagators, and many periods."""

import copy
import itertools
import pickle

import exact
import numpy as np
import pytest
import qutip as qt
from test_sesolve import ARGS
from test_states import close, exact_hamiltonian, random_hamiltonian

from freefermions import FermionicHamiltonian, Floquet, GaussianState, IsingChain, XYChain
from freefermions.dynamics import sesolve
from freefermions.floquet import _majorana_modes


def two_pieces(H0, H1, t_jump):
    """H0 until t_jump and then H1. Defined in one period only, which is enough."""
    return [[H0, lambda t: t < t_jump], [H1, lambda t: t >= t_jump]]


def exact_two_pieces(H0, H1, t0, t1):
    """The many-body propagator of a time t0 with H0 and then t1 with H1."""
    return (-1j * t1 * H1).expm() * (-1j * t0 * H0).expm()


def check_the_floquet_states(floquet, U, tol=1e-11):
    """
    All the 2^L states with some modes filled are eigenstates of the exact propagator U.

    Its eigenvalues, divided by that of the state with no filled mode, are exp(-i T sum of the
    quasienergies). Returns the state with no filled mode.
    """
    L, T = floquet.L, floquet.T
    phases = {}
    for r in range(L + 1):
        for filled in itertools.combinations(range(L), r):
            state = floquet.eigenstate(filled)
            rho = exact.gaussian_state(state.covariance)
            phases[filled] = (U * rho).tr()
            assert close(abs(phases[filled]), 1, tol)
            assert close((U * rho).full(), phases[filled] * rho.full(), tol)
            expected = np.exp(-1j * T * floquet.quasienergies[list(filled)].sum())
            assert close(phases[filled] / phases[()], expected, tol)
            assert close(floquet.evolve(state, 7).covariance, state.covariance, tol)
    assert close(sum(np.array([*phases.values()])), U.tr(), 1e-9)  # they are all different
    return floquet.eigenstate([])


# ---------- Against exact many-body propagators ----------
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_two_constant_pieces_match_the_exact_propagator(L):
    H0, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    floquet = Floquet(two_pieces(H0, H1, 0.4), 1.1, jumps=[0.4], options={"atol": 1.0})
    U = exact_two_pieces(exact_hamiltonian(H0), exact_hamiltonian(H1), 0.4, 0.7)
    check_the_floquet_states(floquet, U)
    for state in (GaussianState.random(L, rng=0), GaussianState.random(L, pure=False, rng=0)):
        rho = exact.gaussian_state(state.covariance)
        for n in (0, 1, 2, 3, 40):
            expected = exact.covariance(U**n * rho * (U**n).dag(), L)
            assert close(floquet.evolve(state, n).covariance, expected, 1e-11)


@pytest.mark.parametrize("L", [2, 3])
def test_smooth_drive_matches_qutip(L):
    def f(t, w, a):
        return a * np.sin(w * t) + 0.3 * np.cos(2 * w * t)

    T = 2 * np.pi / ARGS["w"]
    H0, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    options = {"method": "vern9", "atol": 1e-12, "rtol": 1e-12, "nsteps": 100000}
    H_exact = [exact_hamiltonian(H0), [exact_hamiltonian(H1), f]]
    basis = qt.FloquetBasis(H_exact, T, args=ARGS, options=options)
    floquet = Floquet([H0, [H1, f]], T, args=ARGS, options={"atol": 1e-11})
    vacuum = check_the_floquet_states(floquet, basis.U(T), 1e-9)

    # the many-body quasienergies of QuTiP are sums of ours, from that of the state without
    # filled modes, all of them folded
    energy = -np.angle((basis.U(T) * exact.gaussian_state(vacuum.covariance)).tr()) / T
    subsets = itertools.product([0, 1], repeat=L)
    sums = np.array([energy + floquet.quasienergies @ filled for filled in subsets])
    differences = np.exp(-1j * T * basis.e_quasi)[:, None] - np.exp(-1j * T * sums)
    assert np.abs(differences).min(axis=0).max() < 1e-9
    assert np.abs(differences).min(axis=1).max() < 1e-9


@pytest.mark.parametrize("parity", [0, 1])
def test_periodic_spin_chain_of_one_sector(parity):
    # the eigenphases of the spins in one sector are those of the states with this parity
    L, T = 4, 1.3
    H0 = XYChain(L, 1.0, 0.3, 0.4, pbc=True)._sector(parity)
    H1 = XYChain(L, 0.2, 0.0, 1.1, pbc=True)._sector(parity)
    floquet = Floquet(two_pieces(H0, H1, 0.5), T, jumps=[0.5])
    H0, H1 = exact.fermions(H0), exact.fermions(H1)
    both = Floquet(two_pieces(H0, H1, 0.5), T, jumps=[0.5])  # on the states of both parities
    H0_exact = exact.xy_hamiltonian(L, 1.0, 0.3, 0.4, pbc=True)
    H1_exact = exact.xy_hamiltonian(L, 0.2, 0.0, 1.1, pbc=True)
    U = exact_two_pieces(H0_exact, H1_exact, 0.5, 0.8)
    states = 0
    for r in range(L + 1):
        for filled in itertools.combinations(range(L), r):
            state = both.eigenstate(filled)
            if state.parity_expectation * (-1) ** parity < 0:
                with pytest.raises(ValueError, match="add or remove one"):
                    floquet.eigenstate(filled)
            else:
                assert np.array_equal(floquet.eigenstate(filled).covariance, state.covariance)
                rho = exact.gaussian_state(state.covariance)
                assert close(abs((U * rho).tr()), 1)
                states += 1
    assert states == 2 ** (L - 1)


# ---------- Modes at 0 and at pi/T ----------
@pytest.mark.parametrize("angle", [0.3, np.pi / 2, 2.0])
def test_open_ising_chain_with_edge_modes_at_zero_and_at_pi(angle):
    # The bonds rotate their two Majorana operators by pi, and the field those of a site by the
    # angle: the first and the last site give one mode at 0 and one at pi/T, the others pi - angle.
    L, T = 4, 2.0
    bonds = XYChain(L, np.pi / 2, 0.0, 0.0, pbc=False)
    field = XYChain(L, 0.0, 0.0, angle / 2, pbc=False)
    floquet = Floquet(two_pieces(bonds, field, 1.0), T, jumps=[1.0])
    expected = sorted([0.0, np.pi - angle, np.pi - angle, np.pi])
    assert close(T * floquet.quasienergies, expected, 1e-14)
    U = exact_two_pieces(exact_hamiltonian(bonds), exact_hamiltonian(field), 1.0, 1.0)
    check_the_floquet_states(floquet, U)


def test_long_chain_with_edge_modes_almost_at_zero_and_at_pi():
    # inside the same phase the distances from 0 and pi are exponentially small in L
    L, T = 60, 2.0
    bonds = XYChain(L, 1.4, 0.0, 0.0, pbc=False)
    field = XYChain(L, 0.0, 0.0, 0.7, pbc=False)
    floquet = Floquet(two_pieces(bonds, field, 1.0), T, jumps=[1.0])
    angles = T * floquet.quasienergies
    assert angles[0] < 1e-13 and np.pi - angles[-1] < 1e-13
    assert angles[1] > 0.1 and np.pi - angles[-2] > 0.1
    for filled in ([], [0], [L - 1], [0, 3, L - 1]):
        state = floquet.eigenstate(filled)
        M = state.covariance
        assert close(M @ M.T, np.eye(2 * L), 1e-13)
        assert close(floquet.evolve(state, 1).covariance, M, 1e-12)


@pytest.mark.parametrize(
    "angles",
    [
        [0.0, 0.0, 0.0],
        [np.pi, np.pi],
        [np.pi / 2] * 3,
        [0.0, 1e-15, 1e-12, 3e-10, 1e-7, 1e-5, 1e-2, 1.0, 1.0, 1.0 + 1e-9, np.pi / 2, np.pi / 2],
        [1e-9, 1.3, 1.7, np.pi - 1e-3, np.pi - 1e-6, np.pi - 1e-11, np.pi - 1e-14, np.pi, np.pi],
    ],
)
def test_modes_of_an_orthogonal_matrix_with_known_angles(angles):
    size = 2 * len(angles)
    blocks = np.zeros((size, size))
    for k, x in enumerate(angles):
        blocks[2 * k : 2 * k + 2, 2 * k : 2 * k + 2] = [
            [np.cos(x), np.sin(x)],
            [-np.sin(x), np.cos(x)],
        ]
    O = np.linalg.qr(np.random.default_rng(0).normal(size=(size, size)))[0]
    Q = O @ blocks @ O.T
    found, y = _majorana_modes(Q)
    assert close(found, angles, 1e-14)
    assert close(Q @ y, y * np.exp(-1j * found), 1e-14)
    pairs = np.hstack([y, y.conj()])
    assert close(pairs.conj().T @ pairs, 2 * np.eye(size), 2e-14)


# ---------- Many periods, and the origin of time ----------
def test_stroboscopic_evolution_agrees_with_sesolve():
    L, T, t0 = 5, 0.9, 0.35
    H = [random_hamiltonian(L), [random_hamiltonian(L, 1), lambda t: np.cos(2 * np.pi * t / T)]]
    state = GaussianState.random(L, pure=False, rng=0)
    floquet = Floquet(H, T, t0=t0, options={"atol": 1e-10})
    tlist = t0 + T * np.arange(5)
    for n, later in enumerate(sesolve(H, state, tlist, options={"atol": 1e-10}).states):
        assert close(floquet.evolve(state, n).covariance, later.covariance, 1e-8)


def test_a_million_periods():
    L, n = 3, 10**6
    H0, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    floquet = Floquet(two_pieces(H0, H1, 0.4), 1.1, jumps=[0.4])
    state = GaussianState.random(L, rng=0)
    later = floquet.evolve(state, n)
    U = exact_two_pieces(exact_hamiltonian(H0), exact_hamiltonian(H1), 0.4, 0.7).full()
    values, vectors = np.linalg.eig(U)
    U_n = qt.Qobj(
        (vectors * (values / abs(values)) ** n) @ np.linalg.inv(vectors), dims=[[2] * L] * 2
    )
    rho = exact.gaussian_state(state.covariance)
    assert close(later.covariance, exact.covariance(U_n * rho * U_n.dag(), L), 1e-7)
    assert close(later.covariance @ later.covariance.T, np.eye(2 * L), 1e-13)
    assert close(floquet.evolve(later, -n).covariance, state.covariance, 1e-12)


def test_another_origin_of_time_changes_the_modes_and_not_the_quasienergies():
    H = [random_hamiltonian(3), [random_hamiltonian(3, 1), lambda t: np.cos(2 * np.pi * t)]]
    options = {"atol": 1e-11}
    first, second = (Floquet(H, 1.0, t0=t0, options=options) for t0 in (0.0, 0.3))
    assert close(first.quasienergies, second.quasienergies, 1e-9)
    evolved = sesolve(H, first.eigenstate([1]), [0.0, 0.3], options=options).final_state
    assert not close(first.eigenstate([1]).covariance, evolved.covariance, 1e-2)
    assert close(second.eigenstate([1]).covariance, evolved.covariance, 1e-9)


def test_constant_hamiltonian_gives_its_folded_excitation_energies():
    H = random_hamiltonian(4)
    state = GaussianState.random(4, rng=0)
    # one period much shorter than the inverse of the energies, and a longer one
    for T, folded in ((0.1, False), (1.5, True)):
        floquet = Floquet(H, T)
        angles = np.abs((2 * H.energies * T + np.pi) % (2 * np.pi) - np.pi)
        assert close(T * floquet.quasienergies, np.sort(angles), 1e-13)
        assert close(floquet.quasienergies, 2 * H.energies, 1e-12) is not folded
        vacuum = floquet.eigenstate([])
        assert close(vacuum.covariance, GaussianState.ground(H).covariance, 1e-12) is not folded
        assert close(floquet.evolve(state, 20).covariance, state.evolve(H, 20 * T).covariance)


def test_the_propagator_and_the_forms_of_the_hamiltonian():
    H0, H1 = random_hamiltonian(3), random_hamiltonian(3, seed=1)
    state = GaussianState.random(3, rng=0)

    def whole(t, w):
        return FermionicHamiltonian(H0.A + np.cos(w * t) * H1.A, H0.B + np.cos(w * t) * H1.B)

    args = {"w": 2 * np.pi}
    first = Floquet([H0, [H1, lambda t, w: np.cos(w * t)]], 1.0, args=args)
    second = Floquet(whole, 1.0, args=args)
    assert close(first.propagator, second.propagator)
    Q = first.propagator
    assert close(Q @ Q.T, np.eye(6), 1e-14)
    later = sesolve(whole, state, [0.0, 1.0], args=args).final_state
    assert close(Q @ state.covariance @ Q.T, later.covariance)
    assert close(first.evolve(state, 1).covariance, later.covariance)
    assert close(
        Floquet([H0, H1], 0.7).evolve(state, 2).covariance,
        sesolve([H0, H1], state, [0, 1.4]).final_state.covariance,
    )
    for array in (first.propagator, first.quasienergies):
        with pytest.raises(ValueError, match="read-only"):
            array[0] = 1


# ---------- Wrong arguments ----------
H2, H3 = random_hamiltonian(2), random_hamiltonian(3)


@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ({"T": 0.0}, ValueError, "T must be"),
        ({"T": -1.0}, ValueError, "T must be"),
        ({"T": np.nan}, ValueError, "T must be"),
        ({"T": np.inf}, ValueError, "T must be"),
        ({"T": "1.0"}, TypeError, "T must be a real number"),
        ({"T": np.array([1.0, 2.0])}, TypeError, "T must be a real number"),
        ({"t0": np.inf}, ValueError, "t0"),
        ({"t0": 1j}, TypeError, "t0 must be a real number"),
        ({"jumps": [None]}, TypeError, "jumps must be a real number"),
        ({"jumps": [0.0]}, ValueError, "jumps"),
        ({"jumps": [0.3, 1.0]}, ValueError, "jumps"),
        ({"jumps": [np.nan]}, ValueError, "jumps"),
        (
            {"options": {"store_states": True}},
            ValueError,
            r"unknown options \['store_states'\], the options are \['atol', 'max_step'\]",
        ),
        ({"options": {"atol": -1.0}}, ValueError, "atol"),
        ({"H": H2.A}, TypeError, "FermionicHamiltonian"),
        ({"H": []}, ValueError, "empty"),
        ({"H": [H2.A]}, TypeError, "FermionicHamiltonian"),
        ({"H": [H2, [H3, np.cos]]}, ValueError, "number of sites"),
        ({"H": lambda t: H2 if t < 0.5 else H3}, ValueError, "number of sites"),
        ({"H": lambda t: None}, TypeError, "FermionicHamiltonian"),
        ({"H": [H2, [H2, lambda t: 1j]]}, ValueError, "coefficient"),
    ],
)
def test_wrong_drives(arguments, error, message):
    with pytest.raises(error, match=message):
        Floquet(**({"H": [H2, [H2, np.cos]], "T": 1.0} | arguments))


@pytest.mark.parametrize(
    "filled, error, message",
    [
        ([2], ValueError, "between 0 and 1"),
        ([-1], ValueError, "between 0 and 1"),
        ([1, 1], ValueError, "repeated"),
        ([0.5], TypeError, "modes must be an integer"),
        ([True, False], TypeError, "modes must be an integer"),
        (np.array([True, False]), TypeError, "modes must be an integer"),
    ],
)
def test_wrong_modes(filled, error, message):
    with pytest.raises(error, match=message):
        Floquet(H2, 1.0).eigenstate(filled)
    assert not hasattr(Floquet, "mode_state")  # its old name


def test_the_period_cannot_be_changed():
    floquet = Floquet(IsingChain(4, 1.0, 0.5), 1.0)
    for same in (floquet, copy.copy(floquet), pickle.loads(pickle.dumps(floquet))):
        for name in ("L", "T", "t0"):
            with pytest.raises(AttributeError, match=f"^{name} cannot be changed"):
                setattr(same, name, 2)
        assert (same.L, same.T, same.t0) == (4, 1.0, 0.0)


def test_wrong_states_and_numbers_of_periods():
    floquet = Floquet(H2, 1.0)
    state = GaussianState.random(2, rng=0)
    with pytest.raises(TypeError, match="state"):
        floquet.evolve(H2, 1)
    with pytest.raises(ValueError, match="same number of sites, got 3 and 2"):
        floquet.evolve(GaussianState.random(3, rng=0), 1)
    with pytest.raises(TypeError, match="n must be an integer"):
        floquet.evolve(state, 1.5)
    with pytest.raises(TypeError, match="n must be an integer"):
        floquet.evolve(state, True)
