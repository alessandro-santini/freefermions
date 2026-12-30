"""mcsolve against exact density matrices and QuTiP on small chains, with spin operators for the jumps."""

import types

import exact
import numpy as np
import pytest
import qutip as qt
from test_mesolve import KEEP, PRECISE, exact_jumps, on_all_sites, random_jumps
from test_sesolve import ARGS, drive, pulse
from test_states import close, exact_hamiltonian, random_hamiltonian

from freefermions import FermionicHamiltonian, GaussianState, LongRangeKitaevChain, XYChain
from freefermions import dynamics as dynamics_module
from freefermions.correlators import zz
from freefermions.dynamics import (
    dephasing,
    fermion_gain,
    fermion_loss,
    mcsolve,
    mesolve,
    sesolve,
    spin_raising,
    steadystate,
)


def open_chain(L, seed=0):
    """Random complex A and B, with no coupling between the first and the last site."""
    H = random_hamiltonian(L, seed)
    A, B = H.A.copy(), H.B.copy()
    if L > 2:
        A[0, -1] = A[-1, 0] = B[0, -1] = B[-1, 0] = 0
    return FermionicHamiltonian(A, B)


def all_kinds_of_jumps(L):
    """Jump operators of every kind, and the same operators on the Hilbert space of the spins."""
    Sp, c = exact.site_ops(qt.sigmap(), L), exact.fermion_ops(L)
    ours, theirs = [], []
    for j in range(L):
        ours += [spin_raising(j, 0.3 + 0.1 * j), dephasing(j, 0.5 - 0.1 * j)]
        theirs += [(0.3 + 0.1 * j) ** 0.5 * Sp[j], (0.5 - 0.1 * j) ** 0.5 * c[j].dag() * c[j]]
    linear = [(0.2 * u, 0.2 * v) for u, v in random_jumps(L)]
    ours += linear + on_all_sites(fermion_loss, 0.2, L) + on_all_sites(fermion_gain, 0.1, L)
    theirs += exact_jumps(linear, L) + [0.2**0.5 * op for op in c]
    return ours, theirs + [0.1**0.5 * op.dag() for op in c]


def exact_trajectory(H, jumps, rho, tlist, collapse, seed):
    """
    The density matrices at the times in tlist, for jumps at the given times.

    It also draws the same random numbers as the library, and checks that they give these jumps.
    """
    rng = np.random.default_rng(seed)
    dissipation = -0.5j * sum(L.dag() * L for L in jumps)

    def propagator(t0, t1):
        if isinstance(H, qt.Qobj):
            return (-1j * (t1 - t0) * (H + dissipation)).expm()
        effective = qt.QobjEvo(H, args=ARGS) + dissipation
        options = PRECISE | {"normalize_output": False}
        return qt.sesolve(effective, qt.qeye(rho.dims[0]), [t0, t1], options=options).states[-1]

    events = [(t, 0, None) for t in tlist[1:]] + [(t, 1, k) for t, k in collapse]
    t, rhos, no_jump, threshold = tlist[0], [rho], 1.0, np.exp(-rng.exponential())
    for time, is_jump, k in sorted(events, key=lambda event: event[:2]):
        if time > t:
            U = propagator(t, time)
            rho = U * rho * U.dag()
            no_jump, rho, t = no_jump * rho.tr().real, rho / rho.tr(), time
        if is_jump:
            assert abs(no_jump / threshold - 1) < 2e-8
            weights = np.array([qt.expect(L.dag() * L, rho) for L in jumps]).real
            u = rng.random()
            assert weights[:k].sum() / weights.sum() < u < weights[: k + 1].sum() / weights.sum()
            rho = jumps[k] * rho * jumps[k].dag()
            rho, no_jump, threshold = rho / rho.tr(), 1.0, np.exp(-rng.exponential())
        else:
            assert no_jump > threshold
            rhos.append(rho)
    return rhos


# ---------- One trajectory, without statistical error ----------
ISING = XYChain(6, 1.0, 0.0, 0.0, pbc=False)  # one zero mode
XX_CHAIN = exact.fermions(XYChain(6, 1.0, 1.0, 0.0, pbc=True).even)  # two zero modes
TRAJECTORIES = {  # Hamiltonian, initial state, whether the chain is open
    **{
        f"L={L}, {'pure' if pure else 'mixed'}": (
            open_chain(L),
            GaussianState.random(L, pure=pure, rng=3),
            True,
        )
        for L in (1, 2, 3, 4)
        for pure in (True, False)
    },
    "beta=0": (open_chain(3), GaussianState.thermal(open_chain(3), 0.0), True),
    "beta=50, L=5": (open_chain(5), GaussianState.thermal(open_chain(5, seed=1), 50.0), True),
    "zero mode, even": (ISING, GaussianState.ground(ISING, parity=0), True),
    "zero mode, odd": (ISING, GaussianState.ground(ISING, parity=1), True),
    "zero mode, beta=inf": (ISING, GaussianState.thermal(ISING, np.inf), True),
    "two zero modes, periodic chain": (XX_CHAIN, GaussianState.thermal(XX_CHAIN, np.inf), False),
}


def test_the_advice_for_spin_raising_in_an_open_chain_that_couples_its_ends():
    L, tlist = 4, [0.0, 1.0, 3.0]
    H, state0 = LongRangeKitaevChain(L, J=1.0, h=0.3, alpha=1.5), GaussianState.random(L, rng=1)
    c_ops = [spin_raising(j, 2.0) for j in range(L)]
    with pytest.raises(ValueError, match="use mcsolve, with one more site at the end of the chain"):
        mcsolve(H, state0, tlist, c_ops, ntraj=1)
    longer = FermionicHamiltonian(np.pad(H.A, (0, 1)), np.pad(H.B, (0, 1)))
    start = GaussianState.from_correlations(np.pad(state0.G, (0, 1)), np.pad(state0.F, (0, 1)))
    options = {"keep_runs_results": True}
    result = mcsolve(longer, start, tlist, c_ops, ntraj=1, seeds=[5], options=options)
    jumps = [2.0**0.5 * op for op in exact.site_ops(qt.sigmap(), L)]
    rho0 = exact.gaussian_state(state0.covariance)
    exact_states = exact_trajectory(
        exact_hamiltonian(H), jumps, rho0, tlist, result.collapse[0], result.seeds[0]
    )
    assert len(result.collapse[0]) > 1
    for state, rho in zip(result.runs_states[0], exact_states, strict=True):
        reduced = state.ptrace(range(L))
        assert close(exact.gaussian_state(reduced.covariance).full(), rho.full(), 1e-9)


@pytest.mark.parametrize("case", TRAJECTORIES)
def test_a_trajectory_matches_the_exact_one(case):
    H, state0, is_open = TRAJECTORIES[case]
    L, tlist = H.L, [0.3, 0.7, 2.3]
    c_ops, jumps = all_kinds_of_jumps(L)
    if not is_open:  # without spin_raising
        c_ops, jumps = c_ops[1 : 2 * L : 2] + c_ops[2 * L :], jumps[1 : 2 * L : 2] + jumps[2 * L :]
    result = mcsolve(H, state0, tlist, c_ops, ntraj=3, seeds=5, options=KEEP)
    rho0 = exact.gaussian_state(state0.covariance)
    assert sum(len(collapse) for collapse in result.collapse) >= 5
    for states, collapse, seed in zip(
        result.runs_states, result.collapse, result.seeds, strict=True
    ):
        assert states[0] is state0
        rhos = exact_trajectory(exact_hamiltonian(H), jumps, rho0, tlist, collapse, seed)
        for state, rho in zip(states, rhos, strict=True):
            # the whole density matrix: every trajectory stays Gaussian
            assert close(exact.gaussian_state(state.covariance).full(), rho.full(), 1e-9)


@pytest.mark.parametrize("L", [2, 3])
def test_a_trajectory_with_a_time_dependent_hamiltonian(L):
    H0, H1, H2 = (open_chain(L, seed) for seed in (1, 2, 3))
    H = [H0, [H1, drive], [H2, pulse]]
    H_exact = [exact_hamiltonian(H0), [exact_hamiltonian(H1), drive]]
    H_exact.append([exact_hamiltonian(H2), pulse])
    c_ops, jumps = all_kinds_of_jumps(L)
    state0, tlist = GaussianState.random(L, rng=3), [0.3, 0.7, 1.8]
    options = KEEP | {"atol": 1e-10}
    result = mcsolve(H, state0, tlist, c_ops, ntraj=6, args=ARGS, seeds=1, options=options)
    rho0 = exact.gaussian_state(state0.covariance)
    assert sum(len(collapse) for collapse in result.collapse) >= 3
    for states, collapse, seed in zip(
        result.runs_states, result.collapse, result.seeds, strict=True
    ):
        rhos = exact_trajectory(H_exact, jumps, rho0, tlist, collapse, seed)
        for state, rho in zip(states, rhos, strict=True):
            assert close(state.covariance, exact.covariance(rho, L), 1e-8)


def test_atol_bounds_the_error_without_jumps():
    H, state0 = [[open_chain(3), np.cos]], GaussianState.random(3, rng=0)
    c_ops = [spin_raising(1, 1e-9)]  # never jumps, but the integrator is that of an open system
    exact_M = sesolve(H, state0, [0, 3], options={"atol": 1e-12}).final_state.covariance
    for atol in (1e-3, 1e-6):
        options = KEEP | {"atol": atol, "max_step": 1.0}
        result = mcsolve(H, state0, [0, 3], c_ops, ntraj=1, seeds=0, options=options)
        assert result.collapse == [[]]
        M = result.runs_states[0][-1].covariance
        assert np.linalg.norm(M - exact_M, 2) < 2 * atol


def test_atol_bounds_the_error_with_jumps_inside_a_step():
    H = [open_chain(3), [open_chain(3, seed=1), lambda t: np.cos(3 * t)]]
    state0, c_ops = GaussianState.random(3, rng=0), [dephasing(j, 0.5) for j in range(3)]

    def run(atol, max_step):
        options = KEEP | {"atol": atol, "max_step": max_step}
        return mcsolve(H, state0, [0, 2], c_ops, ntraj=40, seeds=0, options=options)

    result, precise = run(1e-2, 2.0), run(1e-6, 0.05)
    assert sum(len(collapse) for collapse in result.collapse) > 40
    for states, expected in zip(result.runs_states, precise.runs_states, strict=True):
        assert np.linalg.norm(states[-1].covariance - expected[-1].covariance, 2) < 1e-2


def test_a_jump_without_probability_does_not_happen(monkeypatch):
    # the site is empty up to the rounding errors, and the random number asks for a jump at once
    draws = iter([0.0, 1e9])
    rng = types.SimpleNamespace(exponential=lambda: next(draws), random=lambda: 0.5)
    monkeypatch.setattr(dynamics_module.np.random, "default_rng", lambda seed: rng)
    H = FermionicHamiltonian(np.zeros((1, 1)), np.zeros((1, 1)))
    state0 = GaussianState.from_correlations(np.array([[1e-14]]), np.zeros((1, 1)))
    assert mcsolve(H, state0, [0, 1], spin_raising(0, 1.0), ntraj=1).collapse == [[]]


def test_a_search_of_the_jump_that_does_not_end_is_an_error(monkeypatch):
    monkeypatch.setattr(dynamics_module, "_MAX_TRIALS", 1)
    H, state0 = open_chain(3), GaussianState.random(3, rng=0)
    with pytest.raises(RuntimeError, match="next jump"):
        mcsolve(H, state0, [0, 10], dephasing(1, 1.0), ntraj=1, seeds=0)


# ---------- Averages, within the statistical error ----------
def deviations(result, expected):
    """Differences from the exact averages, in units of the standard errors, after the first time."""
    pairs = zip(result.expect, result.standard_error, expected, strict=True)
    return np.concatenate([np.ravel((x[1:] - y[1:]) / error[1:]) for x, error, y in pairs])


def upper(matrix):
    return matrix[np.triu_indices(len(matrix), 1)]


OBSERVABLES = [  # all the two-point functions of the fermions, and the ZZ correlations of the spins
    lambda t, state: upper(state.covariance),
    lambda t, state: upper(zz(state)),
]


@pytest.mark.parametrize("driven", [False, True])
def test_the_averages_are_those_of_the_lindblad_equation(driven):
    L, tlist = 3, [0.0, 0.5, 2.0]
    H, H1, state0 = open_chain(L), open_chain(L, seed=1), GaussianState.random(L, rng=1)
    H_t = [H, [H1, drive]] if driven else H
    H_exact = exact_hamiltonian(H)
    if driven:
        H_exact = [H_exact, [exact_hamiltonian(H1), drive]]
    c_ops = [op for j in range(L) for op in (spin_raising(j, 0.6), dephasing(j, 0.4))]
    Sp, Sz = exact.site_ops(qt.sigmap(), L), exact.site_ops(qt.sigmaz(), L)
    jumps = [op for j in range(L) for op in (0.6**0.5 * Sp[j], 0.4**0.5 * (1 - Sz[j]) / 2)]
    rho0 = exact.gaussian_state(state0.covariance)
    rhos = qt.mesolve(H_exact, rho0, tlist, jumps, args=ARGS, options=PRECISE).states
    expected = [
        np.array([upper(exact.covariance(rho, L)) for rho in rhos]),
        np.array([upper(exact.correlators(rho, L)[1]) for rho in rhos]),
    ]
    result = mcsolve(H_t, state0, tlist, c_ops, e_ops=OBSERVABLES, ntraj=300, args=ARGS, seeds=0)
    z = deviations(result, expected)
    assert np.abs(z).max() < 4 and np.mean(z**2) < 1.7
    assert max(error.max() for error in result.standard_error) < 0.06


def test_loss_and_gain_have_the_averages_of_mesolve():
    # on a closed chain of fermions too, whose Hamiltonian does not change after the jumps
    L, tlist = 4, [0.0, 0.5, 2.0]
    H = exact.fermions(XYChain(L, 1.0, 0.4, 0.3, pbc=True).even)
    state0 = GaussianState.random(L, rng=1)
    c_ops = [(0.4 * u, 0.4 * v) for u, v in random_jumps(L)]
    c_ops += on_all_sites(fermion_loss, 0.3, L)
    observables = OBSERVABLES[:1]
    expected = mesolve(H, state0, tlist, c_ops, e_ops=observables).expect
    result = mcsolve(H, state0, tlist, c_ops, e_ops=observables, ntraj=2000, seeds=0)
    z = deviations(result, expected)
    assert np.abs(z).max() < 4 and np.mean(z**2) < 1.7


def test_the_raising_of_a_spin_is_not_the_loss_of_a_fermion():
    # the raising of a spin in the middle of the chain changes the two-point functions across this site
    H = XYChain(4, 1.0, 0.4, 0.3, pbc=False)
    state0, tlist = GaussianState.ground(H), [0.0, 1.0]
    e_ops = OBSERVABLES[0]
    lost = mesolve(H, state0, tlist, fermion_loss(1, 1.0), e_ops=e_ops).expect
    raised = mcsolve(H, state0, tlist, spin_raising(1, 1.0), e_ops=e_ops, ntraj=300, seeds=0)
    assert np.nanmax(np.abs(raised.expect[0][1] - lost[0][1]) / raised.standard_error[0][1]) > 20
    loss = mcsolve(H, state0, tlist, fermion_loss(1, 1.0), e_ops=e_ops, ntraj=300, seeds=0)
    assert np.nanmax(np.abs(loss.expect[0][1] - lost[0][1]) / loss.standard_error[0][1]) < 4


def test_an_open_chain_with_coupled_ends_and_one_more_site():
    H, state0 = random_hamiltonian(3), GaussianState.random(3, pure=False, rng=0)
    larger_H = FermionicHamiltonian(np.pad(H.A, (0, 1)), np.pad(H.B, (0, 1)))
    larger_state = GaussianState.from_correlations(
        np.pad(state0.G, (0, 1)), np.pad(state0.F, (0, 1))
    )
    c_ops, tlist = [spin_raising(j, 0.9) for j in range(3)], [0.0, 0.6, 2.0]
    with pytest.raises(ValueError, match="one more site"):
        mcsolve(H, state0, tlist, c_ops, ntraj=1)
    result = mcsolve(larger_H, larger_state, tlist, c_ops, ntraj=3, seeds=0, options=KEEP)
    jumps = [0.9**0.5 * op for op in exact.site_ops(qt.sigmap(), 3)]
    rho0 = exact.gaussian_state(state0.covariance)
    for states, collapse, seed in zip(
        result.runs_states, result.collapse, result.seeds, strict=True
    ):
        rhos = exact_trajectory(exact_hamiltonian(H), jumps, rho0, tlist, collapse, seed)
        for state, rho in zip(states, rhos, strict=True):
            assert close(state.ptrace(range(3)).covariance, exact.covariance(rho, 3), 1e-10)


# ---------- Limits ----------
def test_without_jumps_it_is_sesolve():
    H, state0, tlist = random_hamiltonian(3), GaussianState.random(3, rng=0), [0.0, 1.0, 3.0]
    for H_t in (H, [H, [random_hamiltonian(3, seed=1), np.cos]]):
        expected = sesolve(H_t, state0, tlist, e_ops=H).expect[0]
        for c_ops in ((), None, [dephasing(1, 0.0)]):
            result = mcsolve(H_t, state0, tlist, c_ops, e_ops=H, ntraj=2)
            assert result.collapse == [[], []]
            assert close(result.expect[0], expected, 1e-7)
            assert close(result.standard_error[0], 0, 1e-12)


@pytest.mark.parametrize("rate", [1e-3, 1.0, 1e3])
def test_a_chain_that_reaches_its_dark_state(rate):
    # B = 0: every jump removes one of the fermions, and the empty chain does not change any more
    A = open_chain(5).A
    H = FermionicHamiltonian(A, np.zeros((5, 5)))
    state0 = GaussianState.from_correlations(np.diag([1.0, 0, 1, 1, 0]), np.zeros((5, 5)))
    c_ops = [spin_raising(j, rate) for j in range(5)]
    result = mcsolve(H, state0, [0.0, 100 / rate], c_ops, ntraj=5, seeds=0, options=KEEP)
    for collapse, states in zip(result.collapse, result.runs_states, strict=True):
        assert len(collapse) == 3
        assert close(states[-1].G, 0)


def test_very_strong_and_very_weak_rates():
    # strong monitoring of all the sites: the occupations stay at 0 or 1
    H, state0 = open_chain(4), GaussianState.random(4, rng=0)
    c_ops = [dephasing(j, 1e5) for j in range(4)]
    result = mcsolve(H, state0, [0.0, 0.1], c_ops, ntraj=2, seeds=0, options=KEEP)
    for states in result.runs_states:
        n = np.diag(states[-1].G).real
        assert close(n * (1 - n), 0, 1e-3) and states[-1].is_pure
    result = mcsolve(H, state0, [0.0, 1e6], [dephasing(1, 1e-6)], ntraj=2, seeds=0, options=KEEP)
    assert all(states[-1].is_pure for states in result.runs_states)


@pytest.mark.parametrize("driven", [False, True])
def test_the_states_stay_valid_after_many_jumps(driven):
    L = 12
    H = exact.fermions(XYChain(L, 1.0, 0.4, 0.3, pbc=True).even)
    H_t = [[H, lambda t: 1.0]] if driven else H
    c_ops = on_all_sites(dephasing, 2.0, L) + on_all_sites(fermion_loss, 0.5, L)
    for state0 in (GaussianState.ground(H), GaussianState.thermal(H, 0.2)):
        result = mcsolve(H_t, state0, [0.0, 20.0], c_ops, ntraj=1, seeds=0, options=KEEP)
        assert len(result.collapse[0]) > 100
        singular_values = np.linalg.svd(result.runs_states[0][-1].covariance, compute_uv=False)
        assert singular_values.max() < 1 + 1e-12
        if state0.is_pure:
            assert singular_values.min() > 1 - 1e-12


def test_dephasing_on_a_periodic_chain_keeps_the_parity():
    H = XYChain(6, 1.0, 0.4, 0.3, pbc=True).odd
    state0 = GaussianState.ground(H, parity=1)
    c_ops = [dephasing(j, 1.0) for j in range(6)]
    result = mcsolve(H, state0, [0.0, 3.0], c_ops, ntraj=2, seeds=0, options=KEEP)
    for states in result.runs_states:
        assert close(states[-1].parity_expectation, -1)


# ---------- Interface ----------
def test_seeds():
    H, state0, tlist = open_chain(3), GaussianState.random(3, rng=0), [0.0, 1.0, 2.0]
    c_ops = [spin_raising(j, 1.0) for j in range(3)]

    def run(seeds, ntraj=4):
        return mcsolve(H, state0, tlist, c_ops, e_ops=H, ntraj=ntraj, seeds=seeds)

    first = run(7)
    for seeds in (7, first.seeds, np.random.SeedSequence(7)):
        again = run(seeds)
        assert np.array_equal(again.expect[0], first.expect[0])
        assert again.collapse == first.collapse
    assert run(8).collapse != first.collapse and run(None).collapse != run(None).collapse
    one_by_one = [run([seed], ntraj=1).collapse[0] for seed in (3, 4)]
    for seeds in ([3, 4], (3, 4), np.array([3, 4]), range(3, 5)):
        assert run(seeds, ntraj=2).collapse == one_by_one
    for seeds in ([1, 2, 3], (1, 2, 3), np.arange(3)):
        with pytest.raises(ValueError, match="seeds"):
            run(seeds)


def test_the_result():
    H, state0, tlist = open_chain(3), GaussianState.random(3, rng=0), [0.0, 1.0, 2.0]
    c_ops = [spin_raising(1, 1.0), dephasing(0, 1.0)]
    e_ops = {"energy": H, "G": lambda t, state: state.G}
    options = {"keep_runs_results": True}
    result = mcsolve(H, state0, tlist, c_ops, e_ops=e_ops, ntraj=5, seeds=0, options=options)
    assert list(result.e_data) == ["energy", "G"] and result.runs_states == []
    assert np.array_equal(result.times, tlist)
    for name, runs in zip(e_ops, result.runs_expect, strict=True):
        assert runs.shape[:2] == (5, 3)
        assert close(result.e_data[name], runs.mean(axis=0))
    for error, runs in zip(result.standard_error, result.runs_expect, strict=True):
        assert close(error, runs.std(axis=0, ddof=1) / 5**0.5)
        assert close(error[0], 0)  # the initial state is the same in all the trajectories
    for collapse in result.collapse:
        assert all(0 < t < 2 and k in (0, 1) for t, k in collapse)
        assert collapse == sorted(collapse)

    averages = mcsolve(H, state0, tlist, c_ops, e_ops=e_ops, ntraj=5, seeds=0)
    assert np.array_equal(averages.expect[1], result.expect[1])
    assert averages.runs_expect == [] and averages.runs_states == []
    one = mcsolve(H, state0, tlist, c_ops, e_ops=H, ntraj=1, seeds=0)
    assert np.isnan(one.standard_error[0]).all()


def test_wrong_arguments():
    H, state0 = open_chain(4), GaussianState.random(4, rng=0)
    chain = exact.fermions(XYChain(4, 1.0, 0.0, 0.3, pbc=True).even)
    c_op = spin_raising(1, 1.0)
    for ntraj in (0, -1):
        with pytest.raises(ValueError, match="ntraj must be at least 1"):
            mcsolve(H, state0, [0, 1], c_op, ntraj=ntraj)
    with pytest.raises(TypeError):
        mcsolve(H, state0, [0, 1], c_op, ntraj=2.5)
    with pytest.raises(ValueError, match="store_states"):
        mcsolve(H, state0, [0, 1], c_op, ntraj=1, options={"store_states": True})
    with pytest.raises(ValueError, match="unknown options"):
        mcsolve(H, state0, [0, 1], c_op, ntraj=1, options={"improved_sampling": True})
    for H_t in (chain, [H, [chain, np.cos]], lambda t: chain):
        with pytest.raises(ValueError, match="periodic"):
            mcsolve(H_t, state0, [0, 1], c_op, ntraj=1)
    for wrong in (spin_raising(4, 1.0), dephasing(4, 1.0)):
        with pytest.raises(ValueError, match="between 0 and 3"):
            mcsolve(H, state0, [0, 1], wrong)
    with pytest.raises(TypeError, match="state0"):
        mcsolve(H, H, [0, 1], c_op)


def test_mesolve_refuses_dephasing():
    H, state0 = open_chain(4), GaussianState.random(4, rng=0)
    for c_ops in (dephasing(0, 1.0), [fermion_loss(0, 1.0), dephasing(3, 1.0)]):
        with pytest.raises(ValueError, match="mcsolve"):
            mesolve(H, state0, [0, 1], c_ops)
        with pytest.raises(ValueError, match="mcsolve"):
            steadystate(H, c_ops)
