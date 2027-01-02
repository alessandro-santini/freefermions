"""The exponentials of the steps with short-range couplings, against SciPy and the dense ones."""

import numpy as np
import pytest
from scipy.linalg import expm
from test_states import close

from freefermions import GaussianState, IsingChain, LongRangeKitaevChain, dynamics
from freefermions.dynamics import (
    dephasing,
    fermion_gain,
    fermion_loss,
    mcsolve,
    mesolve,
    sesolve,
    ssesolve,
)
from freefermions.floquet import Floquet

L, T = 48, 1.5
KEEP = {"keep_runs_results": True}


def antisymmetric(norm, seed=0):
    """A random matrix with four elements in each row, as for a periodic chain."""
    X = np.zeros((200, 200))
    i = np.arange(200)
    for shift in (1, 3):
        X[i, (i + shift) % 200] = np.random.default_rng(seed + shift).normal(size=200)
    X = X - X.T
    return norm / np.linalg.norm(X, 1) * X


@pytest.mark.parametrize("norm", [0, 1e-9, 0.3, 1, 2.5, 7.9, 8.1, 30])
def test_exponential(norm):
    X = antisymmetric(norm)
    assert dynamics._sparse(X) is not None
    Q = dynamics._expm(X)
    assert close(Q, expm(X), 1e-13)
    assert close(Q @ Q.T, np.eye(200), 1e-13)
    damping = np.diag(np.random.default_rng(1).uniform(size=200)) * norm / 8
    for Y in (X - damping, X - 1j * antisymmetric(norm, seed=5) - damping):
        assert close(dynamics._expm(Y), expm(Y), 1e-13 * np.exp(norm))


def test_only_short_range_couplings_are_sparse():
    for H, sparse in (
        (IsingChain(L, 1.0, 0.5, pbc=False), True),
        (IsingChain(L, 1.0, 0.5, pbc=True).even, True),
        (IsingChain(10, 1.0, 0.5, pbc=False), False),
        (LongRangeKitaevChain(L, J=1.0, h=0.5, alpha=1.5), False),
    ):
        N = dynamics._generator(H, H)
        assert (dynamics._sparse(N) is not None) == sparse


def final_state(solver):
    bonds, field = IsingChain(L, 1.0, 0.0, pbc=False), IsingChain(L, 0.0, 1.0, pbc=False)
    H = [bonds, [field, lambda t: 2 - t]]
    state0 = GaussianState.ground(IsingChain(L, 1.0, 2.0, pbc=False))
    jumps = [fermion_loss(0, 1.0), fermion_gain(L - 1, 0.5)]
    if solver == "sesolve":
        return sesolve(H, state0, [0, T]).states[-1].covariance
    if solver == "mesolve":
        return mesolve(H, state0, [0, T], jumps).states[-1].covariance
    if solver == "mcsolve":
        result = mcsolve(H, state0, [0, T], jumps, ntraj=1, seeds=3, options=KEEP)
        assert len(result.collapse[0]) > 0
        return result.runs_states[0][-1].covariance
    if solver == "ssesolve":
        c_ops = [dephasing(j, 0.5) for j in range(L)]
        result = ssesolve(H, state0, [0, T], c_ops, ntraj=1, seeds=1, options=KEEP)
        return result.runs_states[0][-1].covariance
    return Floquet([bonds, [field, lambda t: np.cos(2 * np.pi * t / T)]], T).propagator


@pytest.mark.parametrize("solver", ["sesolve", "mesolve", "mcsolve", "ssesolve", "Floquet"])
def test_the_solvers_give_the_same_results_with_dense_products(solver, monkeypatch):
    found, sparse = [], dynamics._sparse
    monkeypatch.setattr(dynamics, "_sparse", lambda X: found.append(sparse(X)) or found[-1])
    result = final_state(solver)
    assert any(X is not None for X in found)
    monkeypatch.setattr(dynamics, "_sparse", lambda X: None)
    assert close(result, final_state(solver), 1e-11)
