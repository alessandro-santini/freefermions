"""Relative entropy and entanglement Hamiltonian against exact density matrices of small chains."""

import re
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from test_states import close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    GaussianSum,
    IsingChain,
    XYChain,
    thermodynamics,
)
from freefermions import quantum_info as qi

# the warning of ptrace for sites that are not neighbors
pytestmark = pytest.mark.filterwarnings("ignore:sel is not a block")


def mixed_states(L):
    """(Gaussian state, exact density matrix): random, thermal and evolved states."""
    states = [GaussianState.random(L, pure=False, rng=seed) for seed in range(3)]
    pairs = [(state, exact.gaussian_state(state.covariance)) for state in states]
    return pairs + [pair for pair in some_states(L) if not pair[0].is_pure]


def product_state(*lam):
    return GaussianState.from_covariance(np.kron(np.diag(lam), [[0, 1], [-1, 0]]))


def rotated_state(lam, seed=0):
    """A state with the given singular values, whose elements of M are not exact."""
    O = np.linalg.qr(np.random.default_rng(seed).normal(size=(2 * len(lam), 2 * len(lam))))[0]
    return GaussianState.from_covariance(O @ np.kron(np.diag(lam), [[0, 1], [-1, 0]]) @ O.T)


def binary(p, q):
    """Relative entropy of one mode with the occupations p and q."""
    return p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))


# ---------- Relative entropy ----------
@pytest.mark.parametrize("L", [1, 2, 3, 4, 5])
def test_relative_entropy_matches_qutip(L):
    first = mixed_states(L) if L > 1 else []
    states = [GaussianState.random(L, pure=pure, rng=5) for pure in (True, False)]
    first += [(state, exact.gaussian_state(state.covariance)) for state in states]
    for state1, rho1 in first + (some_states(L) if L > 1 else []):  # pure ones too
        for state2, rho2 in mixed_states(L) if L > 1 else first[1:]:
            for base in (np.e, 2):
                value = qi.entropy_relative(state1, state2, base)
                assert isinstance(value, float) and value >= 0
                assert close(value, qt.entropy_relative(rho1, rho2, base), 1e-10)


def test_relative_entropy_of_equal_states_vanishes():
    H = XYChain(100, 1.0, 0.3, 1.3, pbc=False)
    ising = GaussianState.ground(IsingChain(200, 1.0, 1.0))
    states = [GaussianState.random(100, pure=pure, rng=1) for pure in (True, False)]
    states += [GaussianState.thermal(H, beta) for beta in (0, 1.0, 10.0, np.inf)]
    states += [ising, ising.ptrace(range(100)), GaussianState.ground(IsingChain(200, 1.0, 2.0))]
    for state in states:
        assert 0 <= qi.entropy_relative(state, state) < 1e-10


def test_pure_states_with_the_rounding_errors_of_many_evolutions_are_equal():
    H = IsingChain(50, 1.0, 1.0)
    start = GaussianState.ground(IsingChain(50, 1.0, 2.0))
    state, once = start, start.evolve(H, 30.0)
    for _ in range(300):
        state = state.evolve(H, 0.1)
    for pair in ((state, once), (once, state)):
        assert qi.entropy_relative(*pair) < 1e-9
    assert qi.entropy_relative(start, once) == np.inf


def test_relative_entropy_of_thermal_states_of_a_long_chain():
    # with the same H it is ln Z(beta2) - ln Z(beta1) + (beta2 - beta1) <H>_1
    H = XYChain(300, 1.0, 0.3, 1.3, pbc=False)
    for beta1, beta2 in ((1.0, 0.7), (0.0, 2.0), (30.0, 1.0)):
        log_Z = [thermodynamics.log_partition_function(H, beta) for beta in (beta1, beta2)]
        expected = log_Z[1] - log_Z[0] + (beta2 - beta1) * thermodynamics.internal_energy(H, beta1)
        value = qi.entropy_relative(
            GaussianState.thermal(H, beta1), GaussianState.thermal(H, beta2)
        )
        assert np.isclose(value, expected, rtol=1e-11, atol=0)


def test_mutual_information_is_a_relative_entropy():
    state = GaussianState.thermal(random_hamiltonian(6), 0.3)
    M = np.zeros((12, 12))
    M[:4, :4], M[4:, 4:] = state.covariance[:4, :4], state.covariance[4:, 4:]
    product = GaussianState.from_covariance(M)
    assert close(
        qi.entropy_relative(state, product), qi.entropy_mutual(state, range(2), range(2, 6))
    )


def test_relative_entropy_with_pure_modes_in_the_second_state():
    ground, excited = (GaussianState.ground(random_hamiltonian(4), parity) for parity in (0, 1))
    assert qi.entropy_relative(ground, excited) == np.inf
    assert qi.entropy_relative(GaussianState.random(4, pure=False, rng=0), ground) == np.inf
    # two modes that are pure in both states, and two that are mixed
    first, second = rotated_state([1, 1, 0.3, 0.5]), rotated_state([1, 1, 0.8, 0.5])
    expected = binary(0.35, 0.1)
    assert close(qi.entropy_relative(first, second), expected)
    rho1, rho2 = (exact.gaussian_state(state.covariance) for state in (first, second))
    assert close(qt.entropy_relative(rho1, rho2), expected, 1e-10)
    with pytest.warns(RuntimeWarning, match="2 of the 4 modes of state2"):
        assert qi.entropy_relative(rotated_state([0.999, 1, 0.3, 0.5]), second) == np.inf


@pytest.mark.parametrize(
    "h, ell, expected",  # computed with 80 digits
    [(1.01, 6, 0.00157089692539), (1.1, 6, 0.133709135364), (1.1, 12, 0.667274104779)],
)
def test_infinite_relative_entropy_of_blocks_warns_with_a_lower_bound(h, ell, expected):
    block, other = (
        GaussianState.ground(IsingChain(24, 1.0, field)).ptrace(range(ell)) for field in (1.0, h)
    )
    for base in (np.e, 2):
        with pytest.warns(RuntimeWarning, match="at least") as record:
            assert qi.entropy_relative(block, other, base) == np.inf
        bound = float(re.search(r"at least about (\S+)$", str(record[0].message)).group(1))
        assert 0.9 * expected < bound * np.log(base) < expected


def test_the_infinite_relative_entropy_is_the_only_one_with_a_warning():
    ground = GaussianState.ground(IsingChain(24, 1.0, 1.0))
    block, other = (
        GaussianState.ground(IsingChain(24, 1.0, h)).ptrace(range(5)) for h in (1.0, 1.01)
    )
    partly_pure = rotated_state([1, 1, 0.3, 0.5])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # no pure mode in the second state: the value computed with 80 digits
        assert close(qi.entropy_relative(block, other), 0.00104966745361, 1e-8)
        assert np.isfinite(qi.entropy_relative(ground.ptrace(range(12)), ground.ptrace(range(12))))
        assert np.isfinite(qi.entropy_relative(partly_pure, partly_pure))
        # a pure second state: infinite also in the exact calculation
        assert (
            qi.entropy_relative(GaussianState.thermal(IsingChain(24, 1.0, 1.0), 1.0), ground)
            == np.inf
        )


def test_occupations_at_the_level_of_the_rounding_errors_are_zero():
    pure = product_state(1, 0.5)
    with pytest.warns(RuntimeWarning, match="1 of the 2 modes of state2"):
        assert qi.entropy_relative(product_state(1 - 2e-9, 0.5), pure) == np.inf
    assert close(qi.entropy_relative(product_state(1 - 2e-14, 0.5), pure), 0)
    # with the mode of occupation 1e-9 in the second state the result is -ln(1 - 1e-9)
    assert close(qi.entropy_relative(pure, product_state(1 - 2e-9, 0.5)), 1e-9, 1e-14)


# ---------- Entanglement Hamiltonian ----------
def exact_log(rho):
    """-ln(rho) without the part proportional to the identity."""
    values, vectors = np.linalg.eigh(rho.full())
    log = -np.log(values)
    return (vectors * (log - log.mean())) @ vectors.conj().T


@pytest.mark.parametrize("L", [2, 3, 4, 5])
def test_entanglement_hamiltonian_matches_the_logarithm_of_the_density_matrix(L):
    for state, rho in mixed_states(L):
        H = qi.entanglement_hamiltonian(state)
        assert isinstance(H, FermionicHamiltonian)
        exact_H = exact_hamiltonian(H)
        assert close(exact_H.full(), exact_log(rho), 1e-10)
        # the constant is ln Z
        log_Z = np.log((-exact_H).expm().tr().real)
        assert close(rho.full(), (-exact_H - log_Z).expm().full(), 1e-11)
        assert close(log_Z, np.log(2 * np.cosh(H.energies)).sum(), 1e-11)


@pytest.mark.parametrize("block", [range(2), range(1, 3), range(3, 5), [2]])
def test_entanglement_hamiltonian_of_a_block_is_the_one_of_the_spins(block):
    for state, rho in some_states(5):
        H = qi.entanglement_hamiltonian(state.ptrace(block))
        assert close(exact_hamiltonian(H).full(), exact_log(rho.ptrace(list(block))), 1e-9)


def test_entanglement_hamiltonian_of_separate_sites_is_the_one_of_the_fermions():
    state, rho = some_states(4)[2]
    H = exact_hamiltonian(qi.entanglement_hamiltonian(state.ptrace([0, 2]))).full()
    assert close(H, exact_log(exact.fermionic_ptrace(rho, [0, 2], 4)), 1e-10)
    assert not close(H, exact_log(rho.ptrace([0, 2])), 1e-3)


@pytest.mark.parametrize("beta", [0.0, 1e-6, 0.1, 0.5])
def test_entanglement_hamiltonian_of_a_thermal_state_is_beta_H(beta):
    for H in (random_hamiltonian(5), XYChain(100, 1.0, 0.3, 1.3, pbc=False)):
        HE = qi.entanglement_hamiltonian(GaussianState.thermal(H, beta))
        # an error of 1e-16 on M, multiplied by the largest exp(2 beta e_k)
        tol = 2e-15 * np.exp(2 * beta * H.energies.max())
        assert close(HE.A, beta * H.A, tol) and close(HE.B, beta * H.B, tol)


@pytest.mark.parametrize("L", [1, 4, 30, 100])
def test_thermal_state_of_the_entanglement_hamiltonian_is_the_state(L):
    state = GaussianState.random(L, pure=False, rng=L)
    H = qi.entanglement_hamiltonian(state)
    assert close(GaussianState.thermal(H, 1).covariance, state.covariance, 1e-12)
    assert close(2 * H.energies, qi.entanglement_spectrum(state), 1e-9)


@pytest.mark.parametrize("chain", [IsingChain(200, 1.0, 1.0), XYChain(200, 1.0, 1.0, 0.0)])
def test_modes_that_are_pure_up_to_rounding_have_the_largest_energy(chain):
    state = GaussianState.ground(chain).ptrace(range(100))
    pure = np.isinf(qi.entanglement_spectrum(state)).sum()
    assert pure > 50
    with pytest.warns(RuntimeWarning, match=f"{pure} of the 100 modes.*first two or three sites"):
        H = qi.entanglement_hamiltonian(state)
    assert np.allclose(H.energies[-pure:], np.arctanh(1 - 1e-13), rtol=1e-2)
    assert close(GaussianState.thermal(H, 1).covariance, state.covariance, 1e-12)


@pytest.mark.parametrize("L", [1, 5, 100])
def test_entanglement_hamiltonian_of_a_pure_state_raises(L):
    for state in (GaussianState.random(L, rng=0), product_state(*np.ones(L))):
        with pytest.raises(ValueError, match="pure"):
            qi.entanglement_hamiltonian(state)


# ---------- Errors ----------
def test_arguments_of_the_wrong_kind_raise():
    state = GaussianState.random(2, pure=False, rng=0)
    mixture = GaussianSum.mixture([state], [1.0])
    for other in (XYChain(2, 1.0, 0.0, 0.5), mixture):
        for call in (
            lambda x: qi.entropy_relative(x, state),
            lambda x: qi.entropy_relative(state, x),
            qi.entanglement_hamiltonian,
        ):
            with pytest.raises(TypeError, match="GaussianState"):
                call(other)
    with pytest.raises(ValueError, match="same number of sites"):
        qi.entropy_relative(state, GaussianState.random(3, rng=0))
    with pytest.raises(ValueError, match="base must be e or 2"):
        qi.entropy_relative(state, state, base=10)
