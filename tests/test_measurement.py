"""Measurements of the occupations and sampling, against exact density matrices of small chains."""

import itertools
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from test_states import ZERO_MODES, close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    IsingChain,
    XYChain,
    _kernels,
    correlators,
)
from freefermions.measurement import (
    full_counting_statistics,
    measure_occupation,
    sample_occupations,
)


def product_state(occupations):
    """The pure state with the given occupations, 0 or 1."""
    J = np.array([[0.0, 1.0], [-1.0, 0.0]])
    return GaussianState.from_covariance(np.kron(np.diag(1 - 2 * np.array(occupations)), J))


def pair_state(p, q=None):
    """sqrt(q) |00> + sqrt(p) |11>, up to a phase, with q = 1 - p."""
    q = 1 - p if q is None else q
    m, f = q - p, 2 * np.sqrt(p * q)
    M = np.array([[0, m, 0, f], [0, 0, f, 0], [0, 0, 0, m], [0, 0, 0, 0]])
    return GaussianState.from_covariance(M - M.T)


def projectors(site, L):
    """The projectors on an empty and on a full site."""
    c = exact.fermion_ops(L)[site]
    return c * c.dag(), c.dag() * c


def bitstring_probabilities(rho):
    """Exact probability of each string of occupations, the site 0 first. A spin down is 1."""
    return rho.diag().real


# ---------- One measurement ----------
@pytest.mark.parametrize("L", [1, 2, 3, 4, 5])
def test_measurement_matches_the_exact_projection(L):
    for state, rho in some_states(L):
        for site, outcome in itertools.product(range(L), (0, 1)):
            projector = projectors(site, L)[outcome]
            p = qt.expect(projector, rho)
            if p < 1e-12:
                continue
            result, after = measure_occupation(state, site, outcome=outcome)
            assert result == outcome and type(result) is int
            exact_after = projector * rho * projector / p
            assert close(after.covariance, exact.covariance(exact_after, L), 1e-14 / p)
            if L <= 3:
                difference = exact.gaussian_state(after.covariance) - exact_after
                assert close(difference.full(), 0, 1e-13 / p)


@pytest.mark.parametrize("H, modes", ZERO_MODES.values(), ids=ZERO_MODES.keys())
def test_measurement_of_a_mixture_of_degenerate_states(H, modes):
    state = GaussianState.thermal(H, np.inf)
    rho = exact.thermal_state(exact_hamiltonian(H), np.inf)
    for outcome in (0, 1):
        projector = projectors(1, H.L)[outcome]
        _, after = measure_occupation(state, 1, outcome=outcome)
        exact_after = projector * rho * projector / qt.expect(projector, rho)
        assert close(after.covariance, exact.covariance(exact_after, H.L))


def test_a_sampled_outcome_has_the_right_probability_and_state():
    state = GaussianState.thermal(random_hamiltonian(4), 0.3)
    p = state.G[2, 2].real
    rng = np.random.default_rng(1)
    outcomes = []
    for _ in range(4000):
        outcome, after = measure_occupation(state, 2, rng=rng)
        assert np.array_equal(
            after.covariance, measure_occupation(state, 2, outcome=outcome)[1].covariance
        )
        outcomes.append(outcome)
    assert 0.1 < p < 0.9
    assert abs(np.mean(outcomes) - p) < 4 * np.sqrt(p * (1 - p) / 4000)
    assert measure_occupation(state, 2, rng=5)[0] == measure_occupation(state, 2, rng=5)[0]


def test_a_second_measurement_changes_nothing():
    state = GaussianState.random(6, rng=2)
    before = state.covariance.copy()
    outcome, once = measure_occupation(state, 3, rng=0)
    again, twice = measure_occupation(once, 3)
    assert again == outcome
    assert close(once.G[3, 3], outcome)
    assert np.array_equal(twice.covariance, once.covariance)
    assert np.array_equal(state.covariance, before)


@pytest.mark.filterwarnings("ignore:the outcome:RuntimeWarning")
@pytest.mark.parametrize("p", [1e-3, 1e-5, 1e-7, 1e-9, 1e-11, 2e-12])
def test_the_error_after_an_unlikely_outcome_is_the_rounding_error_over_p(p):
    _, after = measure_occupation(pair_state(p), 0, outcome=1)
    assert close(after.covariance, product_state([1, 1]).covariance, 1e-15 / p)


def test_an_error_of_a_pure_state_is_not_amplified():
    # the exact state after this outcome is |11>: an error of 5e-9 in 1 - M_01 = 2e-5 would give
    # an error of 5e-4 without the bound on the rows of M
    M = pair_state(1e-5).covariance.copy()
    M[0, 1] += 5e-9
    M[1, 0] -= 5e-9
    _, after = measure_occupation(GaussianState.from_covariance(M), 0, outcome=1)
    assert close(after.covariance, product_state([1, 1]).covariance, 2e-8)


def test_a_state_with_amplified_errors_is_accepted():
    # with M_01 = -(1 - s) and no error the outcome 0 leaves the site 1 empty, M_23 = 1
    s = 1e-5
    M = np.zeros((4, 4))
    M[0, 1] = -(1 - s) - 5e-9
    M[0, 3] = M[1, 2] = np.sqrt(s)
    _, after = measure_occupation(GaussianState.from_covariance(M - M.T), 0, outcome=0)
    assert 1 + 1e-4 < after.covariance[2, 3] < 1 + 1e-3
    with pytest.raises(ValueError, match="singular values"):
        GaussianState.from_covariance(after.covariance)


def test_an_unlikely_outcome_gives_a_warning_only_if_it_is_forced():
    with pytest.warns(RuntimeWarning, match="outcome 1 of the site 0 has probability 9e-07"):
        measure_occupation(pair_state(0.9e-6), 0, outcome=1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        measure_occupation(pair_state(1.1e-6), 0, outcome=1)
        measure_occupation(pair_state(0.9e-6), 0, outcome=0)
        measure_occupation(pair_state(0.9e-6), 0, rng=0)


@pytest.mark.parametrize("number", [np.uint8, np.uint64, np.int8, np.bool_, bool, float])
def test_the_type_of_a_forced_outcome_does_not_change_the_result(number):
    for occupation in (0, 1):  # the outcome is certain
        result, _ = measure_occupation(product_state([occupation]), 0, outcome=number(occupation))
        assert result == occupation and type(result) is int
        with pytest.raises(ValueError, match="below 1e-12"):
            measure_occupation(product_state([occupation]), 0, outcome=number(1 - occupation))
    state = GaussianState.random(3, rng=0)
    for outcome in (0, 1):
        _, after = measure_occupation(state, 1, outcome=number(outcome), strength=0.4)
        _, reference = measure_occupation(state, 1, outcome=outcome, strength=0.4)
        assert np.array_equal(after.covariance, reference.covariance)


@pytest.mark.filterwarnings("ignore:the outcome:RuntimeWarning")
def test_an_outcome_of_almost_zero_probability_cannot_be_forced():
    for outcome in (0, 1):
        with pytest.raises(ValueError, match=f"outcome {outcome} .* site 1 .* below 1e-12"):
            measure_occupation(product_state([0, 1 - outcome]), 1, outcome=outcome)
    measure_occupation(pair_state(1.1e-12), 0, outcome=1)
    with pytest.raises(ValueError, match="probability below 1e-12"):
        measure_occupation(pair_state(0.9e-12), 0, outcome=1)

    # a full chain stays full if H conserves the number of fermions: only rounding errors
    hopping = FermionicHamiltonian(random_hamiltonian(5).A, np.zeros((5, 5)))
    state = product_state([1] * 5)
    for _ in range(100):
        state = state.evolve(hopping, 0.7)
    for site in range(5):
        with pytest.raises(ValueError, match="probability below 1e-12"):
            measure_occupation(state, site, outcome=0)

    # with the strength s the outcome opposite to the state has the probability (1 - s) / 2
    measure_occupation(product_state([0]), 0, outcome=1, strength=1 - 4e-12)
    with pytest.raises(ValueError, match="probability below 1e-12"):
        measure_occupation(product_state([0]), 0, outcome=1, strength=1 - 1e-12)
    with pytest.warns(RuntimeWarning, match="has probability 5e-07"):
        measure_occupation(product_state([0]), 0, outcome=1, strength=1 - 1e-6)


# ---------- Weak measurements ----------
def weak_operators(site, L, strength):
    """The square roots of (1 + s Z) / 2 and of (1 - s Z) / 2, which are diagonal."""
    empty, full = projectors(site, L)
    small, large = np.sqrt((1 - strength) / 2), np.sqrt((1 + strength) / 2)
    return large * empty + small * full, small * empty + large * full


@pytest.mark.filterwarnings("ignore:the outcome:RuntimeWarning")
@pytest.mark.parametrize("strength", [1e-9, 0.01, 0.4, 0.9, 1 - 1e-7])
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_a_weak_measurement_matches_the_exact_one(L, strength):
    for state, rho in some_states(L):
        for site, outcome in itertools.product(range(L), (0, 1)):
            K = weak_operators(site, L, strength)[outcome]
            p = qt.expect(K * K, rho)
            exact_after = K * rho * K / p
            result, after = measure_occupation(state, site, outcome=outcome, strength=strength)
            assert result == outcome and type(result) is int
            assert close(after.covariance, exact.covariance(exact_after, L), 1e-14 / p)
            assert np.array_equal(after.covariance, -after.covariance.T)
            if L <= 3:
                difference = exact.gaussian_state(after.covariance) - exact_after
                assert close(difference.full(), 0, 1e-13 / p)


def test_the_outcome_of_a_weak_measurement_has_the_exact_probability():
    state, rho = some_states(3)[3]
    for site, strength in itertools.product(range(3), (0.1, 0.6)):
        K = weak_operators(site, 3, strength)[1]
        p = qt.expect(K * K, rho)
        for seed in range(300):
            outcome, _ = measure_occupation(state, site, rng=seed, strength=strength)
            assert outcome == (np.random.default_rng(seed).random() < p)


@pytest.mark.parametrize("strength", [0.2, 0.8, 1.0])
def test_the_average_over_the_outcomes_is_dephasing(strength):
    # sqrt(1 - strength^2) = exp(-rate t / 2), with t = 1. For strength 1 the rate is infinite: 100 is enough
    rate = -np.log1p(-(strength**2)) if strength < 1 else 100.0
    for state, rho in some_states(3):
        number = projectors(1, 3)[1]
        dephased = qt.liouvillian(None, [np.sqrt(rate) * number]).expm()(rho)
        average = 0
        for outcome in (0, 1):
            K = weak_operators(1, 3, strength)[outcome]
            _, after = measure_occupation(state, 1, outcome=outcome, strength=strength)
            average += qt.expect(K * K, rho) * exact.gaussian_state(after.covariance)
        assert close(average.full(), dephased.full())


def test_strength_1_is_the_projective_measurement():
    state = GaussianState.random(6, rng=2)
    for seed in range(10):
        outcome, after = measure_occupation(state, 3, rng=seed)
        for strength in (1, 1.0, np.float64(1)):
            same, again = measure_occupation(state, 3, rng=seed, strength=strength)
            assert same == outcome and np.array_equal(after.covariance, again.covariance)
        _, close_to_1 = measure_occupation(state, 3, outcome=outcome, strength=np.nextafter(1, 0))
        assert close(close_to_1.covariance, after.covariance, 1e-7)  # sqrt(1 - strength^2) = 1e-8


@pytest.mark.filterwarnings("ignore:the outcome:RuntimeWarning")
@pytest.mark.parametrize("rest", [1e-3, 1e-6, 1e-9, 1e-11])
@pytest.mark.parametrize("p", [1e-3, 1e-6, 1e-9, 1e-11])
def test_the_error_after_an_unlikely_weak_measurement(p, rest):
    strength = 1 - rest
    full, empty = p * (1 + strength) / 2, (1 - p) * (1 - strength) / 2  # with the outcome 1
    expected = pair_state(full / (full + empty), empty / (full + empty))
    _, after = measure_occupation(pair_state(p), 0, outcome=1, strength=strength)
    assert close(after.covariance, expected.covariance, 1e-15 / (full + empty))


def test_an_error_of_a_pure_state_is_not_amplified_by_a_weak_measurement():
    # as in the projective case: without the bound on the rows of M the error would be 5e-4
    M = pair_state(1e-5).covariance.copy()
    M[0, 1] += 5e-9
    M[1, 0] -= 5e-9
    _, after = measure_occupation(GaussianState.from_covariance(M), 0, outcome=1, strength=1 - 1e-9)
    exact_after = pair_state(1 - 5e-5, 5e-5)  # (1 - 1e-5) * 5e-10 / 1e-5, to first order
    assert close(after.covariance, exact_after.covariance, 1e-6)


@pytest.mark.parametrize("x", [-300.0, -20.0, -1.0, 1e-9, 3.0, 18.0, 25.0, 800.0])
def test_the_update_for_a_parameter_tanh_x(x):
    # tanh(x) = 1 from x = 19 on, but the correlations between the sites are of order exp(-x)
    M = pair_state(0.3).covariance.copy()
    with np.errstate(over="ignore"):
        root = 1 / np.cosh(x)
    _kernels._measure_site(M, 0, np.tanh(x), root)
    # the two occupations have the weights 0.7 e^x and 0.3 e^-x: here both are divided by e^|x|
    small = np.exp(-2 * abs(x))
    empty, full = (0.7, 0.3 * small) if x > 0 else (0.7 * small, 0.3)
    assert close(M[0, 1], (empty - full) / (empty + full), 1e-15)
    correlation = 2 * 0.21**0.5 * np.exp(-abs(x)) / (empty + full)
    assert abs(M[0, 3] - correlation) <= 1e-14 * correlation
    assert np.array_equal(M, -M.T)


@pytest.mark.parametrize("x", [1.0, 20.0, 300.0])
def test_an_occupation_that_is_certain_does_not_change(x):
    # the operator exp(-x σ^z / 2) on a state with σ^z = 1: the probability is about exp(-2x)
    state = GaussianState.from_correlations(np.diag([0.0, 1.0]), np.zeros((2, 2)))
    for site, sign in ((0, -1), (1, 1)):
        M = state.covariance.copy()
        _kernels._measure_site(M, site, sign * np.tanh(x), 1 / np.cosh(x))
        assert close(M, state.covariance)


def test_a_pure_state_stays_pure_in_a_monitored_evolution():
    H = random_hamiltonian(6)
    state = GaussianState.random(6, rng=0)
    rng = np.random.default_rng(1)
    for _ in range(3000):
        state = state.evolve(H, 0.1)
        _, state = measure_occupation(state, int(rng.integers(6)), rng=rng, strength=0.3)
    assert close(state.covariance @ state.covariance, -np.eye(12), 1e-11)


def test_a_weak_measurement_keeps_the_parity():
    state = GaussianState.ground(random_hamiltonian(5), parity=1)
    for site in range(5):
        _, state = measure_occupation(state, site, rng=site, strength=0.5)
    assert close(state.parity_expectation, -1)


# ---------- All the sites ----------
@pytest.mark.parametrize("L", [2, 3, 4])
def test_measuring_all_the_sites_gives_the_exact_distribution(L):
    order = np.random.default_rng(L).permutation(L)
    for state, rho in some_states(L):
        exact_p = bitstring_probabilities(rho)
        for bits, expected in zip(itertools.product((0, 1), repeat=L), exact_p, strict=True):
            p, after = 1.0, state
            for site in order:
                occupation = after.G[site, site].real
                p_site = occupation if bits[site] else 1 - occupation
                p *= p_site
                if p_site < 1e-12:
                    break
                _, after = measure_occupation(after, site, outcome=bits[site])
            assert close(p, expected)


@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_the_samples_follow_the_exact_distribution(L):
    shots = 4000
    for k, (state, rho) in enumerate(some_states(L)):
        samples = sample_occupations(state, shots, rng=k)
        assert samples.shape == (shots, L)
        p = bitstring_probabilities(rho)
        counts = np.bincount(samples @ 2 ** np.arange(L)[::-1], minlength=2**L)
        possible = p > 1e-12
        assert counts[~possible].sum() == 0
        chi2 = np.sum((counts - shots * p)[possible] ** 2 / (shots * p[possible]))
        # its average is 2^L - 1 or less, and its standard deviation sqrt(2 (2^L - 1)) if all the
        # expected counts are large
        assert chi2 < 2**L - 1 + 5 * np.sqrt(2 * 2**L)


def test_one_sample_is_a_sequence_of_measurements():
    state = GaussianState.random(12, pure=False, rng=3)
    samples = sample_occupations(state, 5, rng=7)
    rng = np.random.default_rng(7)
    for sample in samples:
        after = state
        for site in range(12):
            outcome, after = measure_occupation(after, site, rng=rng)
            assert outcome == sample[site]


@pytest.mark.skipif(not _kernels.HAVE_NUMBA, reason="there is only the numpy version")
def test_the_samples_are_the_same_without_numba():
    state = GaussianState.random(40, rng=4)
    compiled = sample_occupations(state, 20, rng=0)
    uniform = np.random.default_rng(0).random((20, 40))
    without = [_kernels._sample_sites.py_func(state.covariance, u) for u in uniform]
    assert np.array_equal(without, compiled)


def test_the_samples_do_not_depend_on_how_the_shots_are_divided(monkeypatch):
    state, uniform = GaussianState.random(5, pure=False, rng=1), np.random.default_rng(3)
    one_by_one = [_kernels._sample_sites(state.covariance, uniform.random(5)) for _ in range(23)]
    for together in (1000, 23, 10, 1):
        monkeypatch.setattr("freefermions.measurement._MOST_SHOTS", together)
        monkeypatch.setattr("freefermions.measurement._FEWEST_SHOTS", 1)
        samples = sample_occupations(state, 23, rng=3)
        assert samples.dtype.kind == "i"
        assert np.array_equal(samples, one_by_one)


@pytest.mark.parametrize("parity", [0, 1])
def test_samples_of_a_long_chain(parity):
    H = XYChain(60, 1.0, 0.3, 0.7, pbc=True)._sector(parity)
    state = GaussianState.ground(H, parity)
    samples = sample_occupations(state, 400, rng=parity)
    assert np.all(samples.sum(axis=1) % 2 == parity)
    Z = 1 - 2 * samples
    assert abs(Z.mean() - correlators.magnetization_z(state).mean()) < 0.03
    assert abs((Z[:, 1:] * Z[:, :-1]).mean() - correlators.zz(state, 0, 1)) < 0.03


# ---------- Number of fermions of some sites ----------
def counting(state, sel=None):
    """The distribution, after the checks that hold for every state."""
    p = full_counting_statistics(state, sel)
    assert p.dtype == float and p.min() >= 0 and close(p.sum(), 1)
    return p


def independent(probabilities):
    """Distribution of the number of successes of independent trials."""
    p = np.ones(1)
    for x in probabilities:
        p = np.convolve(p, [1 - x, x])
    return p


@pytest.mark.parametrize("L", [1, 2, 3, 4, 5, 6])
def test_the_counting_statistics_matches_the_exact_one(L):
    bits = np.array(list(itertools.product((0, 1), repeat=L)))
    for state, rho in some_states(L):
        exact_p = bitstring_probabilities(rho)
        for size in range(1, L + 1):
            for sites in itertools.combinations(range(L), size):
                expected = np.bincount(bits[:, sites].sum(axis=1), exact_p, minlength=size + 1)
                with warnings.catch_warnings():
                    warnings.simplefilter("error")  # also for sites that are not neighbors
                    p = counting(state, sites[::-1])
                assert p.shape == (size + 1,) and close(p, expected, 1e-13)
        assert np.array_equal(p, counting(state))
        assert np.array_equal(counting(state, 0), counting(state, [0]))


def test_the_samples_follow_the_counting_statistics():
    state, sites, shots = GaussianState.random(14, pure=False, rng=5), [0, 1, 4, 8, 13], 20000
    numbers = sample_occupations(state, shots, rng=0)[:, sites].sum(axis=1)
    p = counting(state, sites)
    error = np.sqrt(p * (1 - p) / shots)
    assert np.all(np.abs(np.bincount(numbers, minlength=6) / shots - p) < 4 * error)


@pytest.mark.parametrize("L", [100, 300])
def test_average_and_variance_of_the_number_in_long_blocks(L):
    critical = GaussianState.ground(IsingChain(L, 1.0, 1.0))
    for state in (
        critical,
        critical.evolve(IsingChain(L, 1.0, 0.3), 7.0),
        GaussianState.thermal(XYChain(L, 1.0, 0.2, 0.7), 1.0),
        GaussianState.random(L, rng=0),
        GaussianState.random(L, pure=False, rng=0),
    ):
        mz = correlators.magnetization_z(state)
        covariance = (correlators.zz(state) - np.outer(mz, mz)) / 4
        for sites in (range(L), range(L // 4, 3 * L // 4), range(0, L, 3)):
            p, n = counting(state, sites), np.arange(len(sites) + 1)
            average = np.sum((1 - mz[sites]) / 2)
            assert close(p @ n, average, 1e-12 * L)
            assert close(p @ (n - average) ** 2, covariance[np.ix_(sites, sites)].sum(), 1e-12 * L)


def test_counting_statistics_after_many_evolutions():
    # the singular values of M grow above 1, here to about 1 + 1e-12
    state = GaussianState.ground(IsingChain(60, 1.0, 1.0, pbc=True), parity=0)
    H = IsingChain(60, 1.0, 0.4)
    for _ in range(2000):
        state = state.evolve(H, 0.7)
    p = counting(state)
    assert abs(p.sum() - 1) < 1e-14
    assert close(p[1::2], 0, 1e-11)
    # and to 1 + 1e-9, still accepted as a state
    larger = GaussianState.from_covariance((1 + 1e-9) * GaussianState.random(40, rng=0).covariance)
    assert abs(counting(larger).sum() - 1) < 1e-14


def test_counting_statistics_of_a_product_state():
    occupations = np.random.default_rng(0).integers(2, size=200)
    p = counting(product_state(occupations), range(50, 200))
    assert np.array_equal(p, np.arange(151) == occupations[50:].sum())


def test_counting_statistics_of_a_state_with_all_the_pairs():
    # each pair of momenta k, -k is full with the probability <n_k>, or empty
    state = GaussianState.ground(IsingChain(300, 1.0, 1.1, pbc=True), parity=0)
    p = counting(state)
    assert close(p[::2], independent(np.linalg.eigvalsh(state.G)[::2]))
    assert close(p[1::2], 0)
    odd = GaussianState.ground(random_hamiltonian(100), parity=1)
    assert close(counting(odd)[::2], 0)


def test_counting_statistics_of_a_critical_xx_chain():
    # infinite chain, half full: the variance is [ln(2 l) + 1 + Euler's constant] / pi^2
    for size in (50, 100, 200):
        d = np.subtract.outer(np.arange(size), np.arange(size))
        state = GaussianState.from_correlations(np.sinc(d / 2) / 2)
        p, n = counting(state), np.arange(size + 1)
        assert close(p, independent(np.linalg.eigvalsh(state.G)))
        variance = p @ (n - size / 2) ** 2
        assert abs(variance - (np.log(2 * size) + 1 + np.euler_gamma) / np.pi**2) < 1 / size**2


def state_of_contraction(R, seed=0):
    """
    A state whose number of fermions has the generating function det[(1 + z)/2 + (1 - z)/2 R].

    R is any real matrix with singular values up to 1. The modes are random combinations of the sites.
    """
    rng = np.random.default_rng(seed)
    U = np.linalg.qr([1, 1j] @ rng.normal(size=(len(R), 2, len(R))))[0]
    G = (np.eye(len(R)) - (R + R.T) / 2) / 2
    return GaussianState.from_correlations(U @ G @ U.conj().T, U @ (R.T - R) @ U.T / 4)


@pytest.mark.parametrize("size", [2, 3, 10, 100])
def test_counting_statistics_where_the_eigenvalues_are_defective(size):
    # one Jordan block: the computed eigenvalues have errors of order eps^(1 / size)
    state = state_of_contraction(0.2 * np.eye(size) + 0.7 * np.eye(size, k=1))
    assert close(counting(state), independent([0.4] * size))
    # many blocks of size 2
    state = state_of_contraction(np.kron(np.eye(size), [[0.6, 0.4], [-0.4, -0.2]]))
    assert close(counting(state), independent([0.4] * (2 * size)))


def test_counting_statistics_of_a_state_close_to_a_product_state():
    # elements whose squares underflow
    M = np.triu(product_state([0, 1, 1, 0]).covariance + 1e-161 * np.triu(np.ones((8, 8)), 2))
    p = counting(GaussianState.from_covariance(M - M.T))
    assert close(p, [0, 0, 1, 0, 0])


# ---------- Inputs ----------
def test_the_options_are_given_by_name():
    state = GaussianState.random(3, rng=0)
    for call in (
        lambda: measure_occupation(state, 1, 0),
        lambda: measure_occupation(state, 1, None, 7),
        lambda: measure_occupation(state, i=1),
        lambda: sample_occupations(state, 10, 7),
        lambda: GaussianState.random(3, False),
        lambda: GaussianState.random(3, True, 7),
    ):
        with pytest.raises(TypeError, match=r"positional argument|keyword argument 'i'"):
            call()


def test_wrong_inputs():
    state = product_state([0, 1, 0])
    for site in (-1, 3):
        with pytest.raises(
            ValueError, match=f"site {site} in the argument site .* between 0 and 2"
        ):
            measure_occupation(state, site)
    for site in (1.0, None, "1", True, np.True_):
        with pytest.raises(TypeError, match="in the argument site is not an integer"):
            measure_occupation(state, site)
    for outcome in (-1, 2, 0.5):
        with pytest.raises(ValueError, match="outcome must be None, 0 or 1"):
            measure_occupation(state, 0, outcome=outcome)
    for strength in (0, 0.0, -0.5, 1 + 1e-12, 2, np.inf, np.nan):
        with pytest.raises(ValueError, match="strength must be larger than 0 and at most 1, got"):
            measure_occupation(state, 0, strength=strength)
    for strength in (True, np.True_, "1", None, 1j, [0.5, 0.5]):
        with pytest.raises(TypeError, match="strength must be a real number, got"):
            measure_occupation(state, 0, strength=strength)
    for function in (measure_occupation, sample_occupations):
        with pytest.raises(TypeError, match="state must be a GaussianState"):
            function(state.covariance, 1)
    with pytest.raises(TypeError, match="state must be a GaussianState"):
        full_counting_statistics(state.covariance)
    for sel, message in (([], "at least one"), ([1, 1], "repeated"), ([0, 3], "between 0 and 2")):
        with pytest.raises(ValueError, match=message):
            full_counting_statistics(state, sel)
    for shots in (0, -5):
        with pytest.raises(ValueError, match="shots must be at least 1"):
            sample_occupations(state, shots)
    for shots in (10.0, True):
        with pytest.raises(TypeError, match="shots must be an integer"):
            sample_occupations(state, shots)
