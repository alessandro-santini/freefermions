"""The new interface against the results of version 0.4.3, stored in tests/data/version_0_4_3.npz."""

import numpy as np
from data.version_0_4_3 import DATA, RAMP_STEPS, RAMP_TIME, SIZES, TIMES, hamiltonians, post_quench

from freefermions import GaussianState, expect
from freefermions.correlators import magnetization_z, xx, zz
from freefermions.dynamics import sesolve
from freefermions.quantum_info import entropy_profile


def rows(state):
    """The rows of `data.version_0_4_3.rows`, from a GaussianState."""
    L, i = state.L, state.L // 3
    G, F = state.G[i], state.F[i]
    correlations = [[f(state, i, j) for j in range(L)] for f in (xx, zz)]
    last = [magnetization_z(state), [*entropy_profile(state), 0.0]]
    return np.array([G.real, G.imag, F.real, F.imag, *correlations, *last])


def ramp(H0, H1):
    """The steps of RampEvolution, each with the Hamiltonian at its middle, as a list for sesolve."""
    dt = RAMP_TIME / RAMP_STEPS

    def s(t):
        middle = (np.floor(t / dt) + 0.5) * dt
        return (1 - np.cos(np.pi * middle / RAMP_TIME)) / 2

    return [[H0, lambda t: 1 - s(t)], [H1, s]], dt * np.arange(RAMP_STEPS + 1)


def test_results_of_version_0_4_3():
    with np.load(DATA) as data:
        old = dict(data)
    new = {}
    for name, H, parity in (item for L in SIZES for item in hamiltonians(L)):
        H1 = post_quench(name, H, parity)
        state0 = GaussianState.ground(H, parity=parity)
        quench = sesolve(H1, state0, [0.0, *TIMES]).states[1:]
        steps, tlist = ramp(H, H1)
        after_ramp = sesolve(steps, state0, tlist, options={"max_step": RAMP_TIME}).states[-1]
        new[f"{name} energies"] = np.sort(H.energies)
        new[f"{name} ground"] = rows(state0)
        for t, state in zip(TIMES, quench, strict=True):
            new[f"{name} quench {t}"] = rows(state)
        new[f"{name} energy after the quench"] = expect(H1, quench[-1])
        new[f"{name} ramp"] = rows(after_ramp)
    assert set(new) == set(old)
    for key, values in new.items():
        # the largest difference is 2e-12, on an entropy, and 5e-14 on the other quantities
        np.testing.assert_allclose(values, old[key], rtol=0, atol=1e-10, err_msg=key)
