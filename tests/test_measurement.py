"""Measurements of the occupations and sampling, against exact density matrices of small chains."""

import itertools
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from test_states import ZERO_MODES, close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import FermionicHamiltonian, GaussianState, XYHamiltonian, _kernels, correlators
from freefermions.measurement import measure_occupation, sample_occupations


def product_state(occupations):
    """The pure state with the given occupations, 0 or 1."""
    J = np.array([[0.0, 1.0], [-1.0, 0.0]])
    return GaussianState.from_covariance(np.kron(np.diag(1 - 2 * np.array(occupations)), J))


def pair_state(p):
    """sqrt(1 - p) |00> + sqrt(p) |11>, up to a phase."""
    m, f = 1 - 2 * p, 2 * np.sqrt(p * (1 - p))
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
            result, after = measure_occupation(state, site, outcome)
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
        _, after = measure_occupation(state, 1, outcome)
        exact_after = projector * rho * projector / qt.expect(projector, rho)
        assert close(after.covariance, exact.covariance(exact_after, H.L))


def test_a_sampled_outcome_has_the_right_probability_and_state():
    state = GaussianState.thermal(random_hamiltonian(4), 0.3)
    p = state.G[2, 2].real
    rng = np.random.default_rng(1)
    outcomes = []
    for _ in range(4000):
        outcome, after = measure_occupation(state, 2, rng=rng)
        assert np.array_equal(after.covariance, measure_occupation(state, 2, outcome)[1].covariance)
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
        measure_occupation(pair_state(0.9e-6), 0, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        measure_occupation(pair_state(1.1e-6), 0, 1)
        measure_occupation(pair_state(0.9e-6), 0, 0)
        measure_occupation(pair_state(0.9e-6), 0, rng=0)


@pytest.mark.filterwarnings("ignore:the outcome:RuntimeWarning")
def test_an_outcome_of_zero_probability_cannot_be_forced():
    for outcome in (0, 1):
        with pytest.raises(ValueError, match=f"outcome {outcome} .* site 1 has zero probability"):
            measure_occupation(product_state([0, 1 - outcome]), 1, outcome)
    measure_occupation(pair_state(1.1e-12), 0, 1)
    with pytest.raises(ValueError, match="zero probability"):
        measure_occupation(pair_state(0.9e-12), 0, 1)

    # a full chain stays full if H conserves the number of fermions: only rounding errors
    hopping = FermionicHamiltonian(random_hamiltonian(5).A, np.zeros((5, 5)))
    state = product_state([1] * 5)
    for _ in range(100):
        state = state.evolve(hopping, 0.7)
    for site in range(5):
        with pytest.raises(ValueError, match="zero probability"):
            measure_occupation(state, site, 0)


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
                _, after = measure_occupation(after, site, bits[site])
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
def test_the_samples_are_the_same_without_numba(monkeypatch):
    state = GaussianState.random(40, rng=4)
    compiled = sample_occupations(state, 20, rng=0)
    monkeypatch.setattr(_kernels, "_project_site", _kernels._project_site.py_func)
    monkeypatch.setattr("freefermions.measurement._sample_sites", _kernels._sample_sites.py_func)
    assert np.array_equal(sample_occupations(state, 20, rng=0), compiled)


@pytest.mark.parametrize("parity", [0, 1])
def test_samples_of_a_long_chain(parity):
    H = XYHamiltonian(60, 1.0, 0.3, 0.7, parity=parity)
    state = GaussianState.ground(H, parity)
    samples = sample_occupations(state, 400, rng=parity)
    assert np.all(samples.sum(axis=1) % 2 == parity)
    Z = 1 - 2 * samples
    assert abs(Z.mean() - correlators.magnetization_z(state).mean()) < 0.03
    assert abs((Z[:, 1:] * Z[:, :-1]).mean() - correlators.zz(state, 0, 1)) < 0.03


# ---------- Inputs ----------
def test_wrong_inputs():
    state = product_state([0, 1, 0])
    for site in (-1, 3):
        with pytest.raises(ValueError, match=f"site {site} in the argument i .* between 0 and 2"):
            measure_occupation(state, site)
    for site in (1.0, None, "1", True, np.True_):
        with pytest.raises(TypeError, match="in the argument i is not an integer"):
            measure_occupation(state, site)
    for outcome in (-1, 2, 0.5):
        with pytest.raises(ValueError, match="outcome must be None, 0 or 1"):
            measure_occupation(state, 0, outcome)
    for function in (measure_occupation, sample_occupations):
        with pytest.raises(TypeError, match="state must be a GaussianState"):
            function(state.covariance, 1)
    for shots in (0, -5):
        with pytest.raises(ValueError, match="shots must be at least 1"):
            sample_occupations(state, shots)
    for shots in (10.0, True):
        with pytest.raises(TypeError, match="shots must be an integer"):
            sample_occupations(state, shots)
