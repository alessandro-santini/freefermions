"""Integer-order Rényi entropies of two disjoint blocks of spins against exact diagonalization."""

import exact
import numpy as np
import pytest
from test_states import close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import GaussianState, GaussianSum, PeriodicSpinChain, XYChain
from freefermions import quantum_info as qi


def exact_spin_renyi(rho, selA, selB, alpha):
    sites = sorted([*np.atleast_1d(selA).tolist(), *np.atleast_1d(selB).tolist()])
    eigenvalues = rho.ptrace(sites).eigenenergies()
    return float(np.log(np.sum(eigenvalues**alpha)) / (1 - alpha))


@pytest.mark.parametrize(
    "L, selA, selB",
    [
        (4, 0, 2),
        (5, [1], [3]),
        (6, [0, 1], [3, 4]),
        (6, [4, 5], [1]),
    ],
)
@pytest.mark.parametrize("alpha", [2, 3, 4])
def test_disjoint_spin_renyi_matches_qutip_and_differs_from_fermions(L, selA, selB, alpha):
    H = random_hamiltonian(L, seed=L + 5)
    Hex = exact_hamiltonian(H)
    pairs = [
        *some_states(L),
        (GaussianState.ground(H, 0), exact.lowest_state_by_parity(Hex, L, 0).proj()),
        (GaussianState.thermal(H, 0.7), exact.thermal_state(Hex, L and 0.7)),
    ]
    differences = []
    for state, rho in pairs:
        entropy = qi.entropy_renyi_spin(state, selA, selB, alpha)
        expected = exact_spin_renyi(rho, selA, selB, alpha)
        assert isinstance(entropy, float) and entropy >= 0.0
        assert close(entropy, expected, 1e-11)
        assert close(entropy, qi.entropy_renyi_spin(state, selB, selA, alpha), 1e-12)
        kept = [*np.atleast_1d(selA).tolist(), *np.atleast_1d(selB).tolist()]
        fermionic = qi.entropy_renyi(state.ptrace(kept), alpha)
        differences.append(abs(entropy - fermionic))
    assert max(differences) > 1e-3


def test_order_five_matches_exact_density_matrix():
    state = GaussianState.random(5, pure=False, rng=7)
    rho = exact.gaussian_state(state.covariance)
    assert close(
        qi.entropy_renyi_spin(state, [0], [3], alpha=5), exact_spin_renyi(rho, [0], [3], 5), 1e-11
    )


@pytest.mark.parametrize("beta", [0.0, 1e-4, 2e-3, 0.8, np.inf])
@pytest.mark.parametrize("alpha", [2, 3, 4])
def test_singular_and_nearly_singular_intervening_block_in_xx_chain(beta, alpha):
    # At half filling <Z_j> = 0, so M_C = 0 on a single intervening site and near 0 for small beta
    H = XYChain(6, 1.0, 1.0, 0.0, pbc=False)
    state = GaussianState.ground(H, parity=0) if beta == 1e-4 else GaussianState.thermal(H, beta)
    if beta == 1e-4:
        # Perturb with tiny field across the _SCHUR_THRESHOLD boundary
        H_small = XYChain(6, 1.0, 1.0, 0.5, pbc=False)
        state = GaussianState.thermal(H_small, 1e-3)
    rho = exact.gaussian_state(state.covariance)
    for selA, selB in (([0], [2]), ([1, 2], [4])):
        assert close(
            qi.entropy_renyi_spin(state, selA, selB, alpha),
            exact_spin_renyi(rho, selA, selB, alpha),
            1e-11,
        )


def test_adjacent_blocks_match_contiguous_renyi_entropy():
    state = GaussianState.random(6, pure=False, rng=3)
    for alpha in (2, 3, 4):
        assert close(
            qi.entropy_renyi_spin(state, [1, 2], [3, 4], alpha),
            qi.entropy_renyi(state.ptrace([1, 2, 3, 4]), alpha),
            1e-12,
        )


def test_pure_state_blocks_touching_both_ends_equal_the_intervening_block():
    H = random_hamiltonian(24, seed=12)
    pure = GaussianState.ground(H, parity=0)
    for alpha in (2, 3):
        assert close(
            qi.entropy_renyi_spin(pure, range(7), range(15, 24), alpha),
            qi.entropy_renyi(pure.ptrace(range(7, 15)), alpha),
            1e-10,
        )


def test_long_chain_does_not_overflow_or_underflow():
    H = XYChain(120, 1.0, 0.3, 1.0, pbc=False)
    ground = GaussianState.ground(H)
    mixed = GaussianState.thermal(H, 0.0)
    assert close(
        qi.entropy_renyi_spin(ground, range(40), range(80, 120), alpha=2),
        qi.entropy_renyi(ground.ptrace(range(40, 80)), 2),
        1e-10,
    )
    assert close(
        qi.entropy_renyi_spin(mixed, range(20, 45), range(70, 95), alpha=3),
        50 * np.log(2),
        1e-10,
    )


@pytest.mark.parametrize(
    "selA, selB, alpha, error, message",
    [
        ([], [2], 2, ValueError, "selA must hold at least one"),
        ([0], [], 2, ValueError, "selB must hold at least one"),
        ([0, 1], [1, 2], 2, ValueError, "in common"),
        ([0, 2], [4], 2, ValueError, "block of neighboring sites"),
        ([0], [2, 4], 2, ValueError, "block of neighboring sites"),
        ([0], [2], 1, ValueError, "at least 2"),
        ([0], [2], 0, ValueError, "at least 2"),
        ([0], [2], -2, ValueError, "at least 2"),
        ([0], [2], 2.5, TypeError, "alpha must be an integer"),
        ([0], [2], True, TypeError, "alpha must be an integer"),
        (0.5, [2], 2, TypeError, "selA is not an integer"),
    ],
)
def test_invalid_arguments_raise(selA, selB, alpha, error, message):
    state = GaussianState.random(6, rng=0)
    with pytest.raises(error, match=message):
        qi.entropy_renyi_spin(state, selA, selB, alpha)


def test_invalid_state_raises():
    H = random_hamiltonian(4)
    mixture = GaussianSum.thermal(PeriodicSpinChain(H, H), 0.5)
    for bad in (H, mixture):
        with pytest.raises(TypeError, match="GaussianState"):
            qi.entropy_renyi_spin(bad, 0, 2)
