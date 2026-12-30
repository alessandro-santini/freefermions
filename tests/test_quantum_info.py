"""Entropies, entanglement spectrum and fidelity against exact density matrices of small chains."""

import functools
import itertools
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from test_states import close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    XYChain,
    thermodynamics,
)
from freefermions import quantum_info as qi

ALPHAS = [0, 0.3, 0.5, 0.99, 1, 1.01, 1.7, 2, 30.0, np.inf]


def exact_renyi(rho, alpha):
    p = rho.eigenenergies()
    if alpha == 1:
        return -np.sum(p * np.log(p))
    if np.isinf(alpha):
        return -np.log(p.max())
    return np.log(np.sum(p**alpha)) / (1 - alpha)


def mixed_states(L):
    """Pairs (Gaussian state, exact density matrix) without pure modes."""
    states = [GaussianState.random(L, pure=False, rng=seed) for seed in range(3)]
    return [(state, exact.gaussian_state(state.covariance)) for state in states]


# ---------- Entropies ----------
@pytest.mark.parametrize("L", [2, 3, 4, 5, 6])
def test_entropy_of_every_block_matches_the_one_of_the_spins(L):
    for state, rho in some_states(L):
        for first in range(L):
            for last in range(first, L):
                block = range(first, last + 1)
                reduced = rho.ptrace(list(block))
                for base in (np.e, 2):
                    entropy = qi.entropy_vn(state.ptrace(block), base)
                    assert isinstance(entropy, float)
                    assert close(entropy, qt.entropy_vn(reduced, base), 1e-11)


@pytest.mark.parametrize("alpha", ALPHAS)
def test_renyi_entropy_matches_exact_states(alpha):
    for L in (1, 2, 4):
        for state, rho in mixed_states(L):
            entropy = qi.entropy_renyi(state, alpha)
            assert isinstance(entropy, float)
            assert close(entropy, exact_renyi(rho, alpha), 1e-11)


@pytest.mark.parametrize("L", [1, 3, 5, 6])
def test_renyi_entropy_of_the_spins_of_any_sites(L):
    states = [*some_states(L), *mixed_states(L)]
    for state, rho in states if L < 6 else states[1:4]:
        for size in range(1, L + 1):
            for sites in itertools.combinations(range(L), size):
                entropy = qi.entropy_renyi_spin(state, sites[::-1])
                assert isinstance(entropy, float)
                assert close(entropy, exact_renyi(rho.ptrace(list(sites)), 2), 1e-12)


def test_renyi_entropy_of_the_spins_of_large_blocks():
    # a block of neighbors, also with a purity that a float cannot hold
    state = GaussianState.thermal(XYChain(1100, 1.0, 0.3, 0.4), 0.01)
    for block in (range(300, 340), range(1100)):
        expected = qi.entropy_renyi(state.ptrace(block), 2)
        assert close(qi.entropy_renyi_spin(state, block) / expected, 1.0)
    # far blocks are independent
    far = [*range(100, 120), *range(900, 930)]
    parts = qi.entropy_renyi_spin(state, far[:20]) + qi.entropy_renyi_spin(state, far[20:])
    assert close(qi.entropy_renyi_spin(state, far), parts, 1e-11)
    # the sites and the complementary ones have the same entropy in a pure state
    pure = GaussianState.random(40, rng=0)
    sites = [0, 1, 2, 3, 10, 11, 25, 26, 27]
    others = np.setdiff1d(range(40), sites)
    assert close(qi.entropy_renyi_spin(pure, sites), qi.entropy_renyi_spin(pure, others), 1e-11)


def test_renyi_entropy_of_the_spins_refuses_wrong_arguments():
    state = GaussianState.random(20, rng=0)
    with pytest.raises(ValueError, match="alpha must be 2"):
        qi.entropy_renyi_spin(state, [0, 2], 3)
    with pytest.raises(ValueError, match="9 separate blocks"):
        qi.entropy_renyi_spin(state, range(0, 18, 2))
    with pytest.raises(ValueError, match="between 0 and 19"):
        qi.entropy_renyi_spin(state, [0, 20])


def test_renyi_entropy_is_smooth_at_alpha_1():
    # S_alpha = S_1 - (alpha - 1) V / 2 + ..., where V is the variance of ln(rho)
    state, rho = mixed_states(4)[0]
    p = rho.eigenenergies()
    S = -np.sum(p * np.log(p))
    V = np.sum(p * np.log(p) ** 2) - S**2
    for shift, tol in ((1e-5, 1e-8), (1e-8, 1e-12), (1e-12, 1e-12), (1e-15, 1e-12)):
        for alpha in (1 - shift, 1 + shift):
            assert close(qi.entropy_renyi(state, alpha), S - (alpha - 1) * V / 2, tol)


def test_renyi_entropy_at_special_values():
    state = GaussianState.random(5, pure=False, rng=3)
    assert qi.entropy_renyi(state, 1) == qi.entropy_vn(state)
    assert close(qi.entropy_renyi(state, 2), -np.log(state.purity()))
    assert close(qi.entropy_renyi(state, 1e-12), 5 * np.log(2), 1e-9)
    assert close(qi.entropy_renyi(state, 1e300), qi.entropy_renyi(state, np.inf))
    mixed = GaussianState.thermal(random_hamiltonian(5), 0)
    assert all(close(qi.entropy_renyi(mixed, alpha), 5 * np.log(2)) for alpha in ALPHAS)


def test_zero_modes_carry_the_entropy_ln_2():
    state = GaussianState.thermal(
        XYChain(6, 1.0, 1.0, 0.0, pbc=True).even, np.inf
    )  # two zero modes
    for alpha in ALPHAS:
        assert close(qi.entropy_renyi(state, alpha), 2 * np.log(2))


def test_renyi_entropy_decreases_with_alpha():
    # 20 pure and 20 mixed modes, rotated so that no element of M is exact
    lam = np.append(np.ones(20), np.linspace(0, 0.99, 20))
    p = (1 + lam[20:]) / 2
    O = np.linalg.qr(np.random.default_rng(0).normal(size=(80, 80)))[0]
    state = GaussianState.from_covariance(O @ np.kron(np.diag(lam), [[0, 1], [-1, 0]]) @ O.T)
    alphas = [0, 0.001, 0.05, 0.3, 0.5, 0.9, 1, 1.1, 2, 10, np.inf]
    entropies = np.array([qi.entropy_renyi(state, alpha) for alpha in alphas])
    assert np.all(np.diff(entropies) < 1e-11)
    assert close(entropies[0], 20 * np.log(2))
    for alpha, entropy in zip(alphas[1:6], entropies[1:6], strict=True):
        assert close(entropy, np.sum(np.log(p**alpha + (1 - p) ** alpha)) / (1 - alpha))


# ---------- Modes that are almost pure ----------
def product_state(*lam):
    return GaussianState.from_covariance(np.kron(np.diag(lam), [[0, 1], [-1, 0]]))


@pytest.mark.parametrize("distance", [1e-9, 1e-11, 1e-12, 2e-13])
def test_a_mode_that_is_almost_pure_is_mixed(distance):
    # is_pure is True for the last three, but the distance is above the rounding errors
    lam1, lam2 = 1 - distance, 0.3
    p1, p2 = (1 - lam1) / 2, (1 - lam2) / 2
    state = product_state(lam1)
    S = 2 * np.log1p(np.sqrt(p1) / np.sqrt(1 - p1)) + np.log1p(-p1)
    assert np.isclose(qi.entropy_renyi(state, 0.5), S, rtol=1e-3, atol=0)
    assert close(qi.entropy_renyi(state, 0), np.log(2))
    assert close(qi.entanglement_spectrum(state), np.log((1 - p1) / p1), 1e-3)
    expected = np.sqrt(p1 * p2) + np.sqrt((1 - p1) * (1 - p2))
    assert close(qi.fidelity(state, product_state(lam2)), expected, 1e-9)
    assert close(qi.fidelity(product_state(lam2), state), expected, 1e-9)


@pytest.mark.parametrize("distance", [7e-14, 2e-14, 0.0, -1e-9])
def test_a_mode_that_is_pure_up_to_rounding_is_pure(distance):
    state, other = product_state(1 - distance, 0.5), product_state(0.3, 0.5)
    for alpha in (0.1, 0.5):
        S = np.log(0.75**alpha + 0.25**alpha) / (1 - alpha)
        assert close(qi.entropy_renyi(state, alpha), S)
    assert close(qi.entropy_renyi(state, 0), np.log(2))
    assert close(qi.entanglement_spectrum(state)[0], np.log(3))
    assert qi.entanglement_spectrum(state)[1] == np.inf
    # M is used as it is given, with its distance of at most 1e-9
    assert close(qi.fidelity(state, other), np.sqrt(0.65), 1e-9)


def test_cold_thermal_state_of_a_long_chain():
    # is_pure is True, and z_k = 2 beta e_k goes from 24 to 48
    H = XYChain(400, 1.0, 0.0, 3.0, pbc=False)
    beta1, beta2 = 5.99, 0.5
    cold, warm = GaussianState.thermal(H, beta1), GaussianState.thermal(H, beta2)
    assert cold.is_pure

    def log_Z(beta):
        return np.logaddexp(beta * H.energies, -beta * H.energies).sum()

    log_f = log_Z((beta1 + beta2) / 2) - (log_Z(beta1) + log_Z(beta2)) / 2
    assert abs(np.log(qi.fidelity(cold, warm)) - log_f) < 1e-5
    assert abs(qi.entropy_renyi(cold, 0.5) - 2 * log_Z(beta1 / 2) + log_Z(beta1)) < 1e-4
    z, expected = qi.entanglement_spectrum(cold), 2 * beta1 * np.sort(H.energies)
    assert np.abs(z - expected)[expected < 28].max() < 0.05
    assert np.all(np.isinf(z[expected > 32]))


@pytest.mark.parametrize("L", [4, 400])
def test_pure_states_have_no_entropy(L):
    H, H1 = (XYChain(L, 1.0, 0.0, h, pbc=False) for h in (1.0, 0.4))
    state = GaussianState.ground(H)
    for pure in (state, state.evolve(H1, 3.0)):
        for alpha in ALPHAS:
            assert 0 <= qi.entropy_renyi(pure, alpha) < 1e-10
        assert 0 <= qi.entropy_vn(pure) < 1e-10


@pytest.mark.parametrize("seed, parity", [(172, 1), (2034, None)])
def test_a_ground_state_with_a_mode_of_small_energy_is_pure(seed, parity):
    # The lowest energy is 4e-6 and 1e-6 of the largest one. In the first state its quasiparticle is
    # exchanged with the hole. The vector of this mode is orthogonal to the others within 1e-12.
    H = XYChain(60, *np.random.default_rng([60, seed]).uniform(size=(3, 60)), pbc=False)
    states = [GaussianState.ground(H, parity), GaussianState.thermal(H, np.inf)]
    warm = GaussianState.thermal(H, 0.5)
    for state in states:
        assert np.abs(1 - np.linalg.svd(state.covariance, compute_uv=False)).max() < 1e-14
        assert qi.entropy_renyi(state, 0) == 0
        assert np.all(np.isinf(qi.entanglement_spectrum(state)))
        assert np.isclose(qi.fidelity(state, warm), np.sqrt(state.overlap(warm)), rtol=1e-12)


def test_singular_values_above_1_are_clipped():
    M = np.kron(np.diag([1 + 1e-9, 0.5]), [[0, 1], [-1, 0]])
    state = GaussianState.from_covariance(M)
    expected = -0.75 * np.log(0.75) - 0.25 * np.log(0.25)
    assert close(qi.entropy_vn(state), expected)
    assert close(qi.entropy_renyi(state, 0), np.log(2))
    assert np.isfinite(qi.fidelity(state, GaussianState.random(2, pure=False, rng=0)))


@pytest.mark.parametrize("beta", [0, 0.3, 2.0, 50.0, np.inf])
def test_entropy_of_a_thermal_state_agrees_with_thermodynamics(beta):
    H = random_hamiltonian(6)
    # the same quasiparticles, with the lowest energy set to zero
    U, V = H.U, H.V
    energies = np.where(H.energies == H.energies.min(), 0.0, H.energies)
    A = (U * energies) @ U.conj().T - (V.conj() * energies) @ V.T
    B = (U * energies) @ V.conj().T - (V.conj() * energies) @ U.T
    zero_mode = FermionicHamiltonian(A, B)
    for hamiltonian in (H, zero_mode):
        entropy = qi.entropy_vn(GaussianState.thermal(hamiltonian, beta))
        assert close(entropy, thermodynamics.entropy(hamiltonian, beta))
    if beta == np.inf:
        assert close(entropy, np.log(2))


# ---------- Mutual information ----------
@pytest.mark.parametrize("selA, selB", [(0, 1), ([0, 1], [2, 3]), ([3], range(1, 3)), ([1, 2], 0)])
def test_mutual_information_of_neighbouring_blocks_matches_the_spins(selA, selB):
    kept = sorted(int(site) for site in np.append(selA, selB))
    A, B = ([kept.index(site) for site in np.atleast_1d(sel)] for sel in (selA, selB))
    for state, rho in some_states(4):
        for base in (np.e, 2):
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                mutual = qi.entropy_mutual(state, selA, selB, base)
            assert isinstance(mutual, float)
            assert close(mutual, qt.entropy_mutual(rho.ptrace(kept), A, B, base), 1e-11)


@pytest.mark.parametrize("selA, selB", [([0], [2]), ([0, 2], [1]), ([0, 1], [3]), ([1], [0, 3])])
def test_mutual_information_of_separate_sites_is_the_one_of_the_fermions(selA, selB):
    differences = []
    for state, rho in some_states(4):
        with pytest.warns(UserWarning, match="fermions"):
            mutual = qi.entropy_mutual(state, selA, selB)
        fermions = spins = 0.0
        for sel, sign in ((selA, 1), (selB, 1), (sorted(selA + selB), -1)):
            fermions += sign * qt.entropy_vn(exact.fermionic_ptrace(rho, sel, 4))
            spins += sign * qt.entropy_vn(rho.ptrace(sel))
        assert close(mutual, fermions, 1e-11)
        differences.append(abs(mutual - spins))
    assert max(differences) > 1e-3


def test_mutual_information_of_a_pure_state_is_twice_the_entropy():
    state = GaussianState.random(6, rng=2)
    S = qi.entropy_vn(state.ptrace(range(2)))
    assert close(qi.entropy_mutual(state, range(2), range(2, 6)), 2 * S)


@pytest.mark.parametrize(
    "selA, selB, message",
    [
        ([], [1], "selA must hold at least one"),
        ([1], range(0), "selB must hold at least one"),
        ([0, 1], [1, 2], "in common"),
        (0, 0, "in common"),
        ([0, 0], [1], "selA holds repeated"),
        ([0], [4], "selB is not between 0 and 3"),
        ([-1], [0], "selA is not between 0 and 3"),
    ],
)
def test_mutual_information_rejects_invalid_sites(selA, selB, message):
    with pytest.raises(ValueError, match=message):
        qi.entropy_mutual(GaussianState.random(4, rng=0), selA, selB)


# ---------- Entropy profile ----------
@pytest.mark.parametrize("parity", [None, 0, 1])
def test_profile_of_pure_states_holds_the_entropies_of_the_blocks(parity):
    for H in (random_hamiltonian(9), XYChain(24, 1.0, 0.0, 1.0, pbc=True)._sector(parity or 0)):
        ground = GaussianState.ground(H, parity)
        for state in (ground, ground.evolve(random_hamiltonian(H.L, seed=1), 0.7)):
            profile = qi.entropy_profile(state)
            assert profile.shape == (H.L - 1,) and profile.dtype == float
            blocks = [qi.entropy_vn(state.ptrace(range(ell))) for ell in range(1, H.L)]
            assert close(profile, blocks, 1e-11)


def test_profile_of_mixed_states_holds_the_entropies_of_the_blocks():
    H, H1 = random_hamiltonian(7), random_hamiltonian(7, seed=1)
    for state in (GaussianState.thermal(H, 0.3), GaussianState.thermal(H, 0.3).evolve(H1, 0.7)):
        blocks = [qi.entropy_vn(state.ptrace(range(ell))) for ell in range(1, 7)]
        assert close(qi.entropy_profile(state), blocks, 1e-11)
    # is_pure accepts this state, but its two parts have entropies that differ by up to 4e-9
    state = GaussianState.from_covariance(GaussianState.ground(H).covariance * (1 - 5e-11))
    blocks = [qi.entropy_vn(state.ptrace(range(ell))) for ell in range(1, 7)]
    assert state.is_pure and qi.entropy_vn(state) > 1e-9
    assert close(qi.entropy_profile(state), blocks, 1e-11)
    assert qi.entropy_profile(GaussianState.random(1, rng=0)).shape == (0,)


def test_profile_of_almost_pure_states_is_exact_within_1e_10():
    def largest_error(M):
        state = GaussianState.from_covariance(M)
        blocks = [qi.entropy_vn(state.ptrace(range(ell))) for ell in range(1, state.L)]
        return np.abs(qi.entropy_profile(state) - blocks).max()

    # An entropy of 3e-10, all of it in the first site
    M = GaussianState.ground(FermionicHamiltonian(np.eye(4), np.zeros((4, 4)))).covariance.copy()
    M[:2, :2] *= 1 - 2.4e-11
    assert largest_error(M) < 1e-10
    # Rounded matrices, whose λ_q are also above 1
    for seed in (23, 456, 502, 961):
        assert largest_error(GaussianState.random(3, rng=seed).covariance.round(9)) < 1e-10


@pytest.mark.parametrize("ell", [-1, 0, 6])
def test_blocks_of_an_invalid_size_raise(ell):
    with pytest.raises(ValueError, match="sel"):
        qi.entropy_vn(GaussianState.random(5, rng=0).ptrace(range(ell)))


# ---------- Entanglement spectrum ----------
@pytest.mark.parametrize("block", [range(3), range(1, 4), [2]])
def test_entanglement_spectrum_gives_the_eigenvalues_of_the_reduced_state(block):
    for state, rho in some_states(5):
        z = qi.entanglement_spectrum(state.ptrace(block))
        assert z.shape == (len(block),) and np.all(np.diff(z) >= 0) and z[0] >= 0
        weights = np.ones(1)
        for value in z:
            p = 1 / (1 + np.exp(-value))
            weights = np.concatenate([p * weights, (1 - p) * weights])
        assert close(np.sort(weights), rho.ptrace(list(block)).eigenenergies())


def test_entanglement_spectrum_of_thermal_and_pure_states():
    H = random_hamiltonian(5)
    z = qi.entanglement_spectrum(GaussianState.thermal(H, 0.3))
    assert close(z, 0.6 * np.sort(H.energies), 1e-10)
    pure = qi.entanglement_spectrum(
        GaussianState.ground(XYChain(100, 1.0, 0.0, 1.0, pbc=True).even)
    )
    assert np.array_equal(pure, np.full(100, np.inf))
    zero_modes = GaussianState.thermal(XYChain(6, 1.0, 1.0, 0.0, pbc=True).even, np.inf)
    assert close(qi.entanglement_spectrum(zero_modes)[:2], 0)
    assert np.all(np.isinf(qi.entanglement_spectrum(zero_modes)[2:]))


# ---------- Fidelity ----------
def exact_root(rho):
    values, vectors = np.linalg.eigh(rho.full())
    return (vectors * np.sqrt(np.maximum(values, 0))) @ vectors.conj().T


@pytest.mark.parametrize("L", [1, 2, 3, 4, 5])
def test_fidelity_matches_exact_states(L):
    pairs = mixed_states(L)[:2]
    if L > 1:
        pairs += some_states(L)
    for state1, rho1 in pairs:
        for state2, rho2 in pairs:
            fidelity = qi.fidelity(state1, state2)
            assert isinstance(fidelity, float) and 0 <= fidelity <= 1
            if state1.is_pure or state2.is_pure:
                expected = np.sqrt(max((rho1 * rho2).tr().real, 0))
            else:
                expected = np.linalg.svd(
                    exact_root(rho1) @ exact_root(rho2), compute_uv=False
                ).sum()
            # sqrt of a rounding error: orthogonal pure states give about 1e-8 and not 0
            assert close(fidelity**2, expected**2)
            assert close(fidelity, expected, 1e-7)
            assert close(fidelity, qi.fidelity(state2, state1), 1e-7)
            # QuTiP drops the eigenvalues below 1e-12 before their square root
            assert close(fidelity, qt.fidelity(rho1, rho2), 2**L * 1e-6)


def test_fidelity_of_pure_states_is_the_modulus_of_the_scalar_product():
    H, H1 = random_hamiltonian(5), random_hamiltonian(5, seed=1)
    for parity in (0, 1):
        psi1 = exact.lowest_state_by_parity(exact_hamiltonian(H), 5, parity)
        psi2 = exact.lowest_state_by_parity(exact_hamiltonian(H1), 5, parity)
        state1, state2 = GaussianState.ground(H, parity), GaussianState.ground(H1, parity)
        assert close(qi.fidelity(state1, state2), abs(psi1.overlap(psi2)))


def test_fidelity_with_zero_modes():
    H = XYChain(6, 1.0, 0.0, 0.0, pbc=False)
    cold, ground = GaussianState.thermal(H, np.inf), GaussianState.ground(H)
    assert close(qi.fidelity(cold, ground), np.sqrt(0.5))
    assert close(qi.fidelity(cold, cold), 1)


def test_fidelity_of_orthogonal_states_vanishes():
    # one site filled in the first state and empty in the second: 1 - M1 M2 is singular
    for others in ([], [(0.3, 0.6)]):
        state1, state2 = (
            GaussianState.from_correlations(np.diag(n), np.zeros((len(n), len(n))))
            for n in zip((1.0, 0.0), *others, strict=True)
        )
        assert qi.fidelity(state1, state2) == 0
    H = random_hamiltonian(6)
    assert qi.fidelity(GaussianState.ground(H, 0), GaussianState.ground(H, 1)) < 1e-7


@pytest.mark.parametrize("beta", [0.1, 1.0, 20.0, 200.0, 1e4])
def test_fidelity_of_a_state_with_itself_is_1(beta):
    state = GaussianState.thermal(XYChain(100, 1.0, 0.0, 1.0, pbc=False), beta)
    assert abs(qi.fidelity(state, state) - 1) < 1e-11


@functools.cache
def long_chain():
    return XYChain(600, 1.0, 0.3, 1.3, pbc=False)


@pytest.mark.parametrize("beta1, beta2", [(0.0, 1e4), (0.5, 0.7), (3.0, 0.2), (1.0, 1.0)])
def test_fidelity_of_thermal_states_of_a_long_chain(beta1, beta2):
    # with the same H the states commute: f = Z(beta) / sqrt(Z(beta1) Z(beta2)), with the
    # average beta. The determinant is about 2^-1200 in the first case
    H = long_chain()

    def log_Z(beta):
        return np.logaddexp(beta * H.energies, -beta * H.energies).sum()

    expected = log_Z((beta1 + beta2) / 2) - (log_Z(beta1) + log_Z(beta2)) / 2
    fidelity = qi.fidelity(GaussianState.thermal(H, beta1), GaussianState.thermal(H, beta2))
    assert np.isclose(np.log(fidelity), expected, rtol=1e-10, atol=1e-10)


# ---------- Errors ----------
@pytest.mark.parametrize("alpha", [-0.1, -np.inf, np.nan])
def test_renyi_rejects_an_invalid_alpha(alpha):
    with pytest.raises(ValueError, match="alpha"):
        qi.entropy_renyi(GaussianState.random(2, rng=0), alpha)


@pytest.mark.parametrize("base", [0, 1, 10, -2, np.nan])
def test_invalid_bases_raise(base):
    state = GaussianState.random(2, rng=0)
    with pytest.raises(ValueError, match="base"):
        qi.entropy_vn(state, base)
    with pytest.raises(ValueError, match="base"):
        qi.entropy_mutual(state, 0, 1, base)


@pytest.mark.parametrize("sel", [None, 0.5, [0, 1.0], ["a"], True])
def test_mutual_information_rejects_sites_that_are_not_integers(sel):
    state = GaussianState.random(4, rng=0)
    with pytest.raises(TypeError, match="selA is not an integer"):
        qi.entropy_mutual(state, sel, 3)
    with pytest.raises(TypeError, match="selB is not an integer"):
        qi.entropy_mutual(state, 3, sel)


def test_fidelity_needs_the_same_number_of_sites():
    with pytest.raises(ValueError, match="same number of sites"):
        qi.fidelity(GaussianState.random(2, rng=0), GaussianState.random(3, rng=0))


def test_arguments_of_the_wrong_kind_raise():
    H, state = XYChain(2, 1.0, 0.0, 0.5, pbc=True).even, GaussianState.random(2, rng=0)
    for call in (
        lambda: qi.entropy_vn(H),
        lambda: qi.entropy_renyi(H, 2),
        lambda: qi.entropy_mutual(H, 0, 1),
        lambda: qi.entropy_profile(H),
        lambda: qi.entanglement_spectrum(H),
        lambda: qi.fidelity(H, state),
        lambda: qi.fidelity(state, H),
    ):
        with pytest.raises(TypeError, match="GaussianState"):
            call()
