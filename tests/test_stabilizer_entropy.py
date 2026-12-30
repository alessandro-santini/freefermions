"""Stabilizer entropies against the sum over all the products of Pauli matrices."""

import itertools
import warnings

import exact
import numpy as np
import pytest
from test_states import close, random_hamiltonian, some_states

from freefermions import GaussianState, GaussianSum, IsingChain, XYChain
from freefermions import quantum_info as qi
from freefermions._kernels import HAVE_NUMBA, _log_probabilities, pfaffian
from freefermions.quantum_info import stabilizer_entropy

# the warning of ptrace for sites that are not neighbors
pytestmark = pytest.mark.filterwarnings("ignore:sel is not a block")


def kernel_matrix(M):
    return np.linalg.solve(np.eye(len(M)) + M, M)


def even_strings(L):
    """All the sets of an even number of Majorana operators, as rows of 0 and 1."""
    strings = np.array(list(itertools.product((0, 1), repeat=2 * L)))
    return strings[strings.sum(axis=1) % 2 == 0]


def squared_average(M, string):
    kept = np.flatnonzero(string)
    return pfaffian(M[np.ix_(kept, kept)]).real ** 2 if kept.size else 1.0


def exact_value(squares, alpha):
    """
    The entropy for the squared averages of all the strings, and two numbers on the samples.

    They are the standard deviation of one sample, that is the error times the square root of the
    number of samples, and in the same way the standard deviation of the estimate of this number.
    """
    squares = squares[squares > 1e-28]
    p = squares / squares.sum()
    f = -np.log(squares) if alpha == 1 else squares
    mean = p @ f
    z = f - mean
    deviation = np.sqrt(p @ z**2)
    if deviation < 1e-12:  # all the strings have the same average
        return mean if alpha == 1 else -np.log(mean), 0.0, 0.0
    change = (z**2 - deviation**2) / (2 * deviation)
    if alpha == 1:
        return mean, deviation, np.sqrt(p @ change**2)
    change = change / mean - deviation * z / mean**2
    return -np.log(mean), deviation / mean, np.sqrt(p @ change**2)


def all_probabilities(M):
    """The strings of the kernel for all the even sets: 0 includes an operator and 1 excludes it."""
    strings = even_strings(len(M) // 2)
    return strings, np.exp(_log_probabilities(kernel_matrix(M), 1.0 - strings))


def states_and_matrices(L):
    """Pure, evolved, thermal and random mixed states, with their density matrices."""
    H = random_hamiltonian(L)
    states = [
        *(state for state, _ in some_states(L)),
        GaussianState.random(L, rng=1).evolve(H, 3.0),
        *(GaussianState.thermal(H, beta) for beta in (0.0, 1e-3, 0.3, 3.0, 30.0, np.inf)),
        GaussianState.random(L, pure=False, rng=2),
    ]
    return [(state, exact.gaussian_state(state.covariance)) for state in states]


# ---------- Probabilities of the strings ----------
@pytest.mark.parametrize("L", [1, 2, 3])
def test_every_string_has_the_probability_of_its_pfaffian(L):
    for state, _ in states_and_matrices(L):
        M = state.covariance
        strings, p = all_probabilities(M)
        squares = np.array([squared_average(M, string) for string in strings])
        possible = squares > 1e-14  # an impossible string cannot be forced: another one is drawn
        assert close(p[possible], squares[possible] / np.linalg.det(np.eye(2 * L) + M), 1e-14)
        assert close(squares.sum(), np.linalg.det(np.eye(2 * L) + M))


@pytest.mark.parametrize("L", [2, 3, 4, 5])
def test_the_strings_are_the_products_of_pauli_matrices(L):
    for state, rho in states_and_matrices(L):
        squares = np.sort([squared_average(state.covariance, s) for s in even_strings(L)])
        spins = np.sort(exact.pauli_averages(rho, L) ** 2)
        assert close(squares, spins[-squares.size :])
        assert close(spins[: -squares.size], 0)


@pytest.mark.parametrize("pure", [True, False])
def test_the_probability_of_a_long_string_has_no_loss_of_precision(pure):
    L = 60
    M = GaussianState.random(L, pure=pure, rng=4).covariance
    uniform = np.random.default_rng(5).random((20, 2 * L))
    strings = np.zeros((20, 2 * L))
    for x, u in zip(strings, uniform, strict=True):  # the same rule, one operator at a time
        K = kernel_matrix(M)
        for m in range(2 * L):
            x[m] = u[m] < K[m, m]
            K -= np.outer(K[:, m], K[m]) / (K[m, m] - 1 + x[m])
    log_p = _log_probabilities(kernel_matrix(M), uniform)
    assert close(_log_probabilities(kernel_matrix(M), 1 - strings), log_p, 1e-10)
    log_determinant = np.linalg.slogdet(np.eye(2 * L) + M)[1]
    expected = [np.log(squared_average(M, x)) - log_determinant for x in strings]
    assert close(log_p, expected, 1e-10)


# ---------- Entropies ----------
@pytest.mark.parametrize("alpha", [1, 2])
@pytest.mark.parametrize("L", [2, 3, 4, 5])
def test_entropy_matches_the_exact_sum(L, alpha):
    for state, rho in states_and_matrices(L):
        expected, deviation, spread = exact_value(exact.pauli_averages(rho, L) ** 2, alpha)
        value, error = stabilizer_entropy(state, alpha, shots=1000, rng=1)
        assert isinstance(value, float)
        assert isinstance(error, float)
        assert abs(value - expected) <= 4.5 * deviation / 1000**0.5 + 1e-12
        assert abs(error * 1000**0.5 - deviation) <= 4.5 * spread / 1000**0.5 + 1e-12


@pytest.mark.parametrize("alpha", [1, 2])
def test_stabilizer_states_have_no_entropy(alpha):
    product = GaussianState.from_correlations(np.diag([1, 0, 0, 1, 1, 0]), np.zeros((6, 6)))
    states = [
        product,
        product.ptrace([1, 2]),
        GaussianState.ground(IsingChain(6, 1.0, 0.0, pbc=True), parity=0),  # GHZ state
        GaussianState.thermal(random_hamiltonian(5), 0),  # maximally mixed: only the identity
    ]
    for state in states:
        value, error = stabilizer_entropy(state, alpha, shots=50, rng=0)
        assert close(value, 0, 1e-13)
        assert close(error, 0, 1e-13)


def test_a_mixture_of_stabilizer_states_can_have_entropy():
    # Spins in a field: the eigenstates of H are product states, and each spin has the averages 1 and m.
    state = GaussianState.thermal(XYChain(4, 0.0, 0.0, 1.0, pbc=False), beta=1.0)
    square = np.tanh(1.0) ** 2
    for alpha, one_spin in (
        (1, -square * np.log(square) / (1 + square)),
        (2, -np.log((1 + square**2) / (1 + square))),
    ):
        value, error = stabilizer_entropy(state, alpha, shots=4000, rng=0)
        assert 0 < error < 0.02
        assert abs(value - 4 * one_spin) < 4 * error


@pytest.mark.parametrize("sites", [range(3), range(2, 5), range(4, 6), [3]])
def test_entropy_of_a_block_is_the_one_of_the_spins(sites):
    for state, rho in states_and_matrices(6)[::3]:
        reduced = state.ptrace(sites)
        spins = exact.pauli_averages(rho.ptrace(list(sites)), len(sites)) ** 2
        fermions = [squared_average(reduced.covariance, s) for s in even_strings(len(sites))]
        for alpha in (1, 2):
            expected, deviation, _ = exact_value(spins, alpha)
            assert close(exact_value(np.array(fermions), alpha)[0], expected, 1e-11)
            value, _ = stabilizer_entropy(reduced, alpha, shots=500, rng=3)
            assert abs(value - expected) <= 4.5 * deviation / 500**0.5 + 1e-12


def test_entropy_of_separate_sites_is_not_the_one_of_the_spins():
    state = GaussianState.random(6, rng=5)
    reduced = state.ptrace([1, 3])
    rho = exact.gaussian_state(state.covariance).ptrace([1, 3])
    fermions, spins = (
        exact_value(exact.pauli_averages(r, 2) ** 2, 1)[0]
        for r in (exact.gaussian_state(reduced.covariance), rho)
    )
    assert abs(fermions - spins) > 0.2
    value, error = stabilizer_entropy(reduced, shots=4000, rng=0)
    assert 0 < error < 0.02
    assert abs(value - fermions) < 4 * error


def test_the_entropies_of_two_independent_parts_add():
    parts = [
        GaussianState.random(L, pure=pure, rng=L).covariance for L, pure in ((2, True), (3, 0))
    ]
    M = np.zeros((10, 10))
    M[:4, :4], M[4:, 4:] = parts
    uniform = np.random.default_rng(0).random((50, 10))
    separately = _log_probabilities(kernel_matrix(parts[0]), uniform[:, :4].copy())
    separately += _log_probabilities(kernel_matrix(parts[1]), uniform[:, 4:].copy())
    assert close(_log_probabilities(kernel_matrix(M), uniform), separately)


def test_the_second_entropy_of_a_long_chain():
    # Five independent parts, whose exact entropies add. The identity is not drawn: its probability is 2^-20.
    M, expected = np.zeros((40, 40)), 0.0
    for part in range(5):
        block = slice(8 * part, 8 * part + 8)
        M[block, block] = GaussianState.random(4, rng=part).covariance
        rho = exact.gaussian_state(M[block, block])
        expected += exact_value(exact.pauli_averages(rho, 4) ** 2, 2)[0]
    value, error = stabilizer_entropy(GaussianState.from_covariance(M), 2, shots=3000, rng=0)
    assert 0 < error < 0.1
    assert abs(value - expected) < 4 * error


def test_a_clifford_rotation_does_not_change_the_entropy():
    # exp(i pi/4 Z) on two of the four spins maps X into Y and Y into -X
    state = GaussianState.random(4, rng=7)
    rotated = state.evolve(XYChain(4, 0.0, 0.0, [1.0, 0.0, 1.0, 0.0], pbc=False), np.pi / 4)
    assert abs(rotated.covariance - state.covariance).max() > 0.1
    probabilities = [np.sort(all_probabilities(s.covariance)[1]) for s in (state, rotated)]
    assert close(*probabilities)


def test_random_states_agree_with_the_published_fit():
    # Collura et al., arXiv:2412.05367: L ln 2 - 0.50 ln L - 0.78 on average for alpha = 1
    L = 40
    values = [
        stabilizer_entropy(GaussianState.random(L, rng=k), shots=100, rng=k)[0] for k in range(20)
    ]
    assert abs(np.mean(values) - (L * np.log(2) - 0.50 * np.log(L) - 0.78)) < 0.1


# ---------- Random numbers, warnings and errors ----------
def test_the_result_depends_only_on_the_seed(monkeypatch):
    state = GaussianState.random(6, rng=0)
    expected = stabilizer_entropy(state, 2, shots=300, rng=5)
    assert stabilizer_entropy(state, 2, shots=300, rng=np.random.default_rng(5)) == expected
    assert stabilizer_entropy(state, 2, shots=300, rng=6) != expected
    monkeypatch.setattr(qi, "_SHOTS_AT_A_TIME", 70)
    assert stabilizer_entropy(state, 2, shots=300, rng=5) == expected


@pytest.mark.skipif(not HAVE_NUMBA, reason="needs numba")
def test_the_result_does_not_depend_on_the_number_of_threads():
    import numba

    state = GaussianState.random(6, rng=0)
    expected = stabilizer_entropy(state, shots=300, rng=5)
    threads = numba.get_num_threads()
    numba.set_num_threads(1)
    try:
        assert stabilizer_entropy(state, shots=300, rng=5) == expected
    finally:
        numba.set_num_threads(threads)


def test_a_large_error_gives_a_warning():
    state = GaussianState.random(30, rng=0)
    with pytest.warns(RuntimeWarning, match="relative error of the average is"):
        stabilizer_entropy(state, 2, shots=20, rng=0)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        stabilizer_entropy(state, 1, shots=20, rng=0)
        stabilizer_entropy(GaussianState.random(5, rng=0), 2, rng=0)


def test_wrong_arguments():
    state = GaussianState.random(3, rng=0)
    for alpha in (0, 0.5, 3, np.inf):
        with pytest.raises(ValueError, match="alpha must be 1 or 2, got"):
            stabilizer_entropy(state, alpha)
    for alpha in ("2", np.array([1, 2])):
        with pytest.raises(TypeError, match="alpha must be a real number, got"):
            stabilizer_entropy(state, alpha)
    for shots in (-1, 0, 1):
        with pytest.raises(ValueError, match="shots must be at least 2, got"):
            stabilizer_entropy(state, shots=shots)
    with pytest.raises(TypeError, match="shots must be an integer"):
        stabilizer_entropy(state, shots=10.5)
    with pytest.raises(TypeError, match="GaussianSum is not a Gaussian state"):
        stabilizer_entropy(GaussianSum.mixture([state, state], [0.5, 0.5]))
