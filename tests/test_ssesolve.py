"""ssesolve against exact density matrices and QuTiP on small chains."""

import itertools
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from scipy.integrate import trapezoid
from test_mcsolve import KEEP, OBSERVABLES, deviations, upper
from test_mesolve import PRECISE
from test_sesolve import ARGS, drive
from test_states import ZERO_MODES, close, exact_hamiltonian, random_hamiltonian

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    IsingChain,
    XYChain,
    _kernels,
    dynamics,
)
from freefermions.dynamics import dephasing, fermion_loss, mcsolve, sesolve, spin_raising, ssesolve
from freefermions.quantum_info import entropy_vn

RECORDS = KEEP | {"store_measurement": True}


def signs(site, L):
    """The diagonal of sigma^z on a site."""
    return exact.site_ops(qt.sigmaz(), L)[site].diag().real


def exact_propagator(H, t0, t1):
    if isinstance(H, qt.Qobj):
        return (-1j * (t1 - t0) * H).expm().full()
    identity = qt.qeye(H[0].dims[0])
    return qt.sesolve(H, identity, [t0, t1], args=ARGS, options=PRECISE).states[-1].full()


def exact_trajectory(H, ops, rho, tlist, edges, seed):
    """
    The density matrices at the times in tlist and the records, with the steps between the edges.

    It draws the same random numbers as the library. The operator of a record y of Z is
    exp(sqrt(rate) y Z / 2), and that of L + L† = sqrt(rate) (1 - Z) is sqrt(rate) dt - y.
    """
    rng = np.random.default_rng(seed)
    L = len(rho.dims[0])
    rho = rho.full()
    rhos, records = [rho], []
    for t0, t1 in itertools.pairwise(edges):
        dt, middle = t1 - t0, (t0 + t1) / 2
        U = exact_propagator(H, t0, middle)
        rho = U @ rho @ U.conj().T
        uniform, normal = rng.random(len(ops)), rng.standard_normal(len(ops))
        record = []
        for (site, rate), u, xi in zip(ops, uniform, normal, strict=True):
            Z = signs(site, L)
            z = 1 if u < (1 + np.sum(Z * np.diag(rho).real)) / 2 else -1
            y = z * rate**0.5 * dt + dt**0.5 * xi
            K = np.exp(rate**0.5 * y * Z / 2)
            rho = K[:, None] * rho * K
            rho /= np.trace(rho).real
            record.append(rate**0.5 * dt - y)
        records.append(record)
        U = exact_propagator(H, middle, t1)
        rho = U @ rho @ U.conj().T
        if np.isclose(tlist, t1, rtol=0, atol=1e-12).any():
            rhos.append(rho)
    return rhos, np.array(records).T


# ---------- One trajectory, without statistical error ----------
@pytest.mark.parametrize("driven", [False, True])
@pytest.mark.parametrize("pure", [True, False])
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_a_trajectory_matches_the_exact_one(L, pure, driven):
    H, state0 = random_hamiltonian(L), GaussianState.random(L, pure=pure, rng=3)
    H_t, H_exact = H, exact_hamiltonian(H)
    if driven:
        H1 = random_hamiltonian(L, seed=1)
        H_t, H_exact = [H, [H1, drive]], [H_exact, [exact_hamiltonian(H1), drive]]
    # different rates, a zero rate, and the first site twice
    ops = [(j, 0.4 + 0.5 * j) for j in range(L)] + [(0, 0.0), (0, 1.3)]
    tlist = [0.2, 0.7, 2.0]
    options = RECORDS | {"max_step": 0.3, "atol": 1e-9}
    c_ops = [dephasing(*op) for op in ops]
    result = ssesolve(H_t, state0, tlist, c_ops, ntraj=2, args=ARGS, seeds=4, options=options)
    edges = np.concatenate([[0.2, 0.45], np.linspace(0.7, 2.0, 6)])  # of the steps
    assert result.collapse == [[], []]
    rho0 = exact.gaussian_state(state0.covariance)
    for states, record, seed in zip(
        result.runs_states, result.measurement, result.seeds, strict=True
    ):
        rhos, expected = exact_trajectory(H_exact, ops, rho0, tlist, edges, seed)
        # the integral of dY over the 2 steps of the first interval, and over the 5 of the second
        integral = np.add.reduceat(expected, [0, 2], axis=1)
        assert record.shape == (len(ops), 2)
        assert close(record * np.diff(tlist), integral, 1e-8 if driven else 1e-12)
        for state, rho in zip(states, rhos, strict=True):
            rho = qt.Qobj(rho, dims=rho0.dims)
            assert close(state.covariance, exact.covariance(rho, L), 1e-7 if driven else 1e-11)


@pytest.mark.parametrize("pure", [True, False])
def test_a_long_trajectory_matches_the_exact_one(pure):
    # the correction of the rounding errors acts every 100 steps, on the pure states only
    H, state0 = random_hamiltonian(3), GaussianState.random(3, pure=pure, rng=2)
    ops, options = [(j, 0.5 + 0.3 * j) for j in range(3)], RECORDS | {"max_step": 0.01}
    c_ops = [dephasing(*op) for op in ops]
    tlist = np.linspace(0, 2.5, 251)  # one step for each interval
    result = ssesolve(H, state0, tlist, c_ops, ntraj=1, seeds=3, options=options)
    rho0 = exact.gaussian_state(state0.covariance)
    rhos, records = exact_trajectory(exact_hamiltonian(H), ops, rho0, tlist, tlist, result.seeds[0])
    expected = exact.covariance(qt.Qobj(rhos[-1], dims=rho0.dims), 3)
    assert close(result.measurement[0] * 0.01, records)
    assert close(result.runs_states[0][-1].covariance, expected, 1e-11)


def test_the_correction_of_a_pure_state():
    pure = GaussianState.random(4, rng=0).covariance
    for deviation in (1e-3, -1e-3):
        corrected = dynamics._purified((1 + deviation) * pure)
        expected = 1 - 1.5 * deviation**2 - deviation**3 / 2
        assert close(corrected, expected * pure, 1e-14)
    # a deviation in the initial state is removed after 100 steps
    state0 = GaussianState.from_covariance((1 - 5e-11) * pure)
    H, options = random_hamiltonian(4), RECORDS | {"max_step": 0.01}
    result = ssesolve(H, state0, [0, 0.99, 1], dephasing(0, 1e-3), ntraj=1, options=options)
    before, after = (
        np.linalg.norm(state.covariance @ state.covariance + np.eye(8), 2)
        for state in result.runs_states[0][1:]
    )
    assert before > 5e-11 and after < 1e-13


@pytest.mark.parametrize("H", [H for H, _ in list(ZERO_MODES.values())[::2]])
def test_a_mixture_of_degenerate_states(H):
    state0 = GaussianState.thermal(H, np.inf)
    ops = [(j, 1.0) for j in range(H.L)]
    options = RECORDS | {"max_step": 0.5}
    c_ops = [dephasing(*op) for op in ops]
    result = ssesolve(H, state0, [0.0, 1.0], c_ops, ntraj=1, seeds=0, options=options)
    rho0 = exact.gaussian_state(state0.covariance)
    rhos, _ = exact_trajectory(
        exact_hamiltonian(H), ops, rho0, [0.0, 1.0], [0, 0.5, 1], result.seeds[0]
    )
    covariance = exact.covariance(qt.Qobj(rhos[-1], dims=rho0.dims), H.L)
    assert close(result.runs_states[0][-1].covariance, covariance, 1e-11)


def test_the_record_is_that_of_qutip():
    # for short steps QuTiP gives the same state from the current
    H, rate = XYChain(2, 1.0, 0.3, 0.4, pbc=False), 1.0
    c_ops = [dephasing(0, rate), dephasing(1, rate)]
    options = RECORDS | {"max_step": 1e-3}
    state0 = GaussianState.ground(XYChain(2, 1.0, 0.3, 2.0, pbc=False))
    times = np.linspace(0.0, 0.5, 501)
    result = ssesolve(H, state0, times, c_ops, ntraj=1, seeds=1, options=options)
    current = result.measurement[0]
    psi0 = exact.gaussian_state(state0.covariance).eigenstates()[1][-1]
    numbers = [c.dag() * c for c in exact.fermion_ops(2)]
    solver = qt.SSESolver(exact_hamiltonian(H), numbers, heterodyne=False, options={"dt": 1e-3})
    covariances = [
        exact.covariance(
            solver.run_from_experiment(psi0, times, record, measurement=True).final_state, 2
        )
        for record in (current, rate**0.5 - current)
    ]
    final = result.runs_states[0][-1].covariance
    assert close(final, covariances[0], 2e-3)
    assert not close(final, covariances[1], 0.2)


def test_the_measurement_has_the_shape_the_scale_and_the_average_of_qutip():
    H, rates = XYChain(2, 1.0, 1.0, 0.0, pbc=False), [0.5, 2.0]
    tlist = [0.0, 0.05, 0.15, 0.2]
    state0 = GaussianState.from_correlations(np.diag([1.0, 0.0]))
    psi0 = qt.basis([2, 2], [1, 0])  # a spin down is a fermion
    c_ops = [dephasing(j, rate) for j, rate in enumerate(rates)]
    options = {"store_measurement": True}
    ours = ssesolve(H, state0, tlist, c_ops, ntraj=2000, seeds=0, options=options).measurement
    numbers = [c.dag() * c for c in exact.fermion_ops(2)]
    theirs = qt.ssesolve(
        exact_hamiltonian(H),
        psi0,
        tlist,
        [rate**0.5 * n for rate, n in zip(rates, numbers, strict=True)],
        ntraj=2000,
        seeds=1,
        options={"store_measurement": "middle", "dt": 1e-3, "progress_bar": "", "map": "serial"},
    ).measurement
    assert len(ours) == len(theirs) == 2000
    assert ours[0].shape == theirs[0].shape == (2, 3)
    ours, theirs = np.array(ours), np.array(theirs)
    error = np.sqrt((ours.var(axis=0) + theirs.var(axis=0)) / 2000)
    # twelve numbers: more than 5 standard errors happen by chance once in 10^5 seeds
    assert np.abs((ours.mean(axis=0) - theirs.mean(axis=0)) / error).max() < 5
    # the exact average of the current, 2 sqrt(rate) <n>, over each interval
    fine = np.linspace(0, 0.2, 201)
    rhos = lindblad(exact_hamiltonian(H), rates, qt.ket2dm(psi0), fine)
    for j, rate in enumerate(rates):
        current = 2 * rate**0.5 * np.array(qt.expect(numbers[j], rhos))
        average = [
            trapezoid(current[a : b + 1], fine[a : b + 1]) / (fine[b] - fine[a])
            for a, b in ((0, 50), (50, 150), (150, 200))
        ]
        assert np.abs((ours.mean(axis=0)[j] - average) / error[j]).max() < 5
    # in short intervals the noise dominates, with variance 1 / dt
    for values in (ours, theirs):
        assert np.abs(values.var(axis=0) * np.diff(tlist) - 1).max() < 0.2


# ---------- One measurement, averaged exactly over its records ----------
def test_the_measurement_is_exact_for_any_step():
    nodes, weights = np.polynomial.hermite_e.hermegauss(120)
    state0 = GaussianState.random(2, pure=False, rng=5)
    rho0 = exact.gaussian_state(state0.covariance)
    sites, m = np.array([1]), state0.covariance[2, 3]

    def measured(dt, rate, u, xi):
        M = state0.covariance.copy()
        root = np.array([rate**0.5])
        y = _kernels._monitor_sites(M, sites, root, dt, np.array([u]), np.array([xi]))
        return M, y[0]

    # the average is the dephasing
    rate, dt = 0.7, 0.9
    average, square = 0, 0
    for u, p in ((0.0, (1 + m) / 2), (1.0, (1 - m) / 2)):
        for xi, w in zip(nodes, weights / weights.sum(), strict=True):
            M, _ = measured(dt, rate, u, xi)
            average += p * w * exact.gaussian_state(M).full()
            square += p * w * M[2, 3] ** 2
    number = exact.fermion_ops(2)[1].dag() * exact.fermion_ops(2)[1]
    dephased = (dt * qt.liouvillian(None, [rate**0.5 * number])).expm()(rho0)
    assert close(average, dephased.full(), 1e-9)

    # two measurements are one, with the sum of the times and of the records
    M, first = measured(0.3, rate, 0.0, 0.4)
    record = _kernels._monitor_sites(
        M, sites, np.array([rate**0.5]), 0.6, np.array([1.0]), np.array([-1.2])
    )
    xi = (first + record[0] - rate**0.5 * 0.9) / 0.9**0.5
    once, total = measured(0.9, rate, 0.0, xi)
    assert close(total, first + record[0])
    assert close(once, M)

    # an average that is not linear in the state, after one step or after thirty
    H, c_op = FermionicHamiltonian(np.zeros((2, 2)), np.zeros((2, 2))), dephasing(1, rate)
    for steps in (1, 30):
        options = {"max_step": dt / steps}
        e_op = lambda t, state: state.covariance[2, 3] ** 2  # noqa: E731
        result = ssesolve(
            H, state0, [0, dt], c_op, e_ops=e_op, ntraj=1500, seeds=0, options=options
        )
        assert abs(result.expect[0][1] - square) < 5 * result.standard_error[0][1]
        assert result.standard_error[0][1] < 0.01


# ---------- Averages ----------
def averaged_steps(H, rates, rho, T, steps):
    """The exact average over the records of `steps` steps of the library, for the time T."""
    L, dt = len(rates), T / steps
    U = (-0.5j * dt * H).expm().full()
    factor = 1.0
    for site, rate in enumerate(rates):
        Z = signs(site, L)
        factor = factor * np.exp(-rate * dt * (Z[:, None] != Z) / 2)
    rho = rho.full()
    for _ in range(steps):
        rho = U @ (factor * (U @ rho @ U.conj().T)) @ U.conj().T
    return rho


def lindblad(H, rates, rho, tlist, args=None):
    numbers = [c.dag() * c for c in exact.fermion_ops(len(rates))]
    c_ops = [rate**0.5 * n for rate, n in zip(rates, numbers, strict=True)]
    return qt.mesolve(H, rho, tlist, c_ops, args=args, options=PRECISE).states


def test_the_error_of_the_averages_is_of_order_dt_squared():
    H, rates = exact_hamiltonian(random_hamiltonian(3)), [0.5, 1.5, 0.0]
    rho = exact.gaussian_state(GaussianState.random(3, rng=1).covariance)
    expected = lindblad(H, rates, rho, [0.0, 1.0])[-1].full()
    errors = [
        np.linalg.norm(averaged_steps(H, rates, rho, 1.0, steps) - expected) for steps in (40, 80)
    ]
    assert errors[0] < 0.01
    assert 3.9 < errors[0] / errors[1] < 4.1


def test_the_averages_with_long_steps_are_those_of_the_exact_steps():
    # here the error of the steps is larger than the statistical one
    H, rates = random_hamiltonian(2, seed=9), [3.0, 3.0]
    state0 = GaussianState.random(2, pure=False, rng=1)
    rho0 = exact.gaussian_state(state0.covariance)
    steps = averaged_steps(exact_hamiltonian(H), rates, rho0, 1.2, 2)
    exact_rho = lindblad(exact_hamiltonian(H), rates, rho0, [0.0, 1.2])[-1]
    c_ops = [dephasing(j, rate) for j, rate in enumerate(rates)]
    options = {"max_step": 0.6}
    result = ssesolve(
        H, state0, [0, 1.2], c_ops, e_ops=OBSERVABLES, ntraj=2000, seeds=0, options=options
    )

    def expected(rho):
        zz = exact.correlators(rho, 2)[1]
        return [np.array([upper(x)] * 2) for x in (exact.covariance(rho, 2), zz)]

    # seven numbers: more than 5 standard errors happen by chance once in 10^5 seeds
    assert np.abs(deviations(result, expected(qt.Qobj(steps, dims=rho0.dims)))).max() < 5
    assert np.abs(deviations(result, expected(exact_rho))).max() > 5


@pytest.mark.parametrize("driven", [False, True])
def test_the_averages_are_those_of_the_lindblad_equation(driven):
    L, tlist, rates = 3, [0.0, 0.5, 2.0], [0.4, 0.8, 1.2]
    H, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    state0 = GaussianState.random(L, pure=False, rng=1)
    H_t, H_exact = H, exact_hamiltonian(H)
    if driven:
        H_t, H_exact = [H, [H1, drive]], [H_exact, [exact_hamiltonian(H1), drive]]
    rhos = lindblad(H_exact, rates, exact.gaussian_state(state0.covariance), tlist, ARGS)
    expected = [
        np.array([upper(exact.covariance(rho, L)) for rho in rhos]),
        np.array([upper(exact.correlators(rho, L)[1]) for rho in rhos]),
    ]
    c_ops = [dephasing(j, rate) for j, rate in enumerate(rates)]
    result = ssesolve(H_t, state0, tlist, c_ops, e_ops=OBSERVABLES, ntraj=1000, args=ARGS, seeds=0)
    # 36 numbers: more than 5 standard errors happen by chance once in 5 * 10^4 seeds
    assert np.abs(deviations(result, expected)).max() < 5
    assert max(error.max() for error in result.standard_error) < 0.035


def test_mcsolve_has_the_same_averages_and_another_entropy():
    L = 8
    H = XYChain(L, 1.0, 1.0, 0.0, pbc=False)
    neel = GaussianState.from_correlations(np.diag([1.0, 0.0] * (L // 2)), np.zeros((L, L)))
    c_ops = [dephasing(j, 2.0) for j in range(L)]
    e_ops = [
        lambda t, state: np.diag(state.G).real,
        lambda t, state: entropy_vn(state.ptrace(range(L // 2))),
    ]
    monitored, jumps = (
        solver(H, neel, [0.0, 1.0], c_ops, e_ops=e_ops, ntraj=1000, seeds=0)
        for solver in (ssesolve, mcsolve)
    )
    occupations, entropy = (
        (x[1] - y[1]) / np.hypot(dx[1], dy[1])
        for x, y, dx, dy in zip(
            monitored.expect,
            jumps.expect,
            monitored.standard_error,
            jumps.standard_error,
            strict=True,
        )
    )
    assert np.abs(occupations).max() < 5
    assert entropy < -4  # with 10000 trajectories the difference is 0.117, here 8 standard errors


# ---------- Limits ----------
def test_without_operators_it_is_sesolve():
    H, state0, tlist = random_hamiltonian(3), GaussianState.random(3, rng=0), [0.0, 1.0, 3.0]
    for H_t in (H, [H, [random_hamiltonian(3, seed=1), np.cos]]):
        expected = sesolve(H_t, state0, tlist).final_state.covariance
        for c_ops in ((), None, [dephasing(1, 0.0)]):
            result = ssesolve(H_t, state0, tlist, c_ops, ntraj=1, options=RECORDS)
            assert close(result.runs_states[0][-1].covariance, expected, 1e-5)
            assert result.measurement[0].shape == (len(c_ops or ()), 2)


def test_very_strong_and_very_weak_rates():
    H, state0 = random_hamiltonian(4), GaussianState.random(4, rng=0)
    options = RECORDS | {"max_step": 0.1}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for rate in (1e3, 1e5, 1e12):  # the last steps are projective measurements
            c_ops = [dephasing(j, rate) for j in range(4)]
            zero = FermionicHamiltonian(np.zeros((4, 4)), np.zeros((4, 4)))
            result = ssesolve(zero, state0, [0, 1], c_ops, ntraj=5, seeds=0, options=options)
            for states, current in zip(result.runs_states, result.measurement, strict=True):
                n = np.diag(states[-1].G).real
                assert close(n * (1 - n), 0) and states[-1].is_pure
                assert close(current[:, 0] / rate**0.5, 2 * n, 0.2)
        weak = ssesolve(H, state0, [0, 1], dephasing(1, 1e-300), ntraj=1, options=options)
        without = ssesolve(H, state0, [0, 1], ntraj=1, options=options)
        assert close(weak.runs_states[0][-1].covariance, without.runs_states[0][-1].covariance)
        one_time = ssesolve(H, state0, [0.5], dephasing(1, 1.0), ntraj=2, options=options)
        assert one_time.measurement[0].shape == (1, 0)
        assert not hasattr(one_time, "measurement_times")


@pytest.mark.parametrize("rate", [1e-3, 1.0, 1e2, 1e4, 1e15])
def test_an_occupation_that_is_certain_does_not_change(rate):
    occupations = np.array([0.0, 1.0, 1.0])
    state0 = GaussianState.from_correlations(np.diag(occupations), np.zeros((3, 3)))
    # the worst noise for a step: x has the opposite sign of the occupation, and |x| = xi^2 / 4
    roots, sites = np.full(3, rate**0.5), np.arange(3)
    for xi, dt in ((-6.0, 9 / rate), (6.0, 9 / rate), (0.0, 1.0), (6.0, 1.0), (-6.0, 1.0)):
        for uniform in (0.0, 1 - 2**-53):
            M = state0.covariance.copy()
            u, normal = np.full(3, uniform), np.full(3, xi)
            _kernels._monitor_sites(M, sites, roots, dt, u, normal)
            assert close(M, state0.covariance)
    H = FermionicHamiltonian(np.diag([0.3, 1.0, -2.0]), np.zeros((3, 3)))
    c_ops = [dephasing(j, rate) for j in range(3)]
    options = KEEP | {"max_step": 0.01}
    result = ssesolve(H, state0, [0, 1], c_ops, ntraj=5, seeds=0, options=options)
    for states in result.runs_states:
        assert close(states[-1].covariance, state0.covariance)


@pytest.fixture
def steps(monkeypatch):
    """The lengths of all the steps of the last trajectory of `ssesolve`."""
    lengths, trajectory = [], dynamics._monitored_trajectory

    def watched(M, steps, *rest):
        lengths[:] = [dt for dt, propagators in steps for _ in propagators[1:]]
        return trajectory(M, steps, *rest)

    monkeypatch.setattr(dynamics, "_monitored_trajectory", watched)
    return lengths


def test_the_states_stay_valid_after_thousands_of_steps(steps):
    L = 12
    H = exact.fermions(XYChain(L, 1.0, 0.4, 0.3, pbc=True).even)
    c_ops = [dephasing(j, 1.0) for j in range(L)]
    options = KEEP | {"max_step": 0.05}
    for state0 in (GaussianState.ground(H), GaussianState.thermal(H, 0.2)):
        result = ssesolve(H, state0, [0.0, 250.0], c_ops, ntraj=1, seeds=0, options=options)
        assert len(steps) == 5000
        state = result.runs_states[0][-1]
        singular_values = np.linalg.svd(state.covariance, compute_uv=False)
        assert singular_values.max() < 1 + 1e-12
        if state0.is_pure:
            assert singular_values.min() > 1 - 1e-12
            assert close(state.parity_expectation, state0.parity_expectation, 1e-10)


# ---------- Interface ----------
def test_the_default_step(steps):
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    fastest = 2 * H.energies.max()

    def run(H, c_ops, tlist, **options):
        ssesolve(H, state0, tlist, c_ops, ntraj=1, e_ops=[], options=options)
        return np.array(steps)

    weak, strong = dephasing(0, 0.1), [dephasing(0, 10 * fastest), dephasing(0, 10 * fastest)]
    for H_t in (H, [[H, lambda t: 1.0]], [[H, lambda t: t / 7]]):
        dt = run(H_t, weak, [0.0, 7.0])
        assert close(dt, 0.2 / fastest, 0.05 / fastest) and dt.max() <= 0.2 / fastest + 1e-12
    dt = run(H, strong, [0.0, 1.0])
    assert close(dt, 0.01 / fastest, 1e-3 / fastest)
    assert close(run(H, weak, [0.0, 0.3, 1.0], max_step=0.1), 0.1)
    assert close(run(H, weak, [0.0, 0.3, 1.0], max_step=5), [0.3, 0.7])


@pytest.mark.parametrize("drive_of_H1", ["sine", "pulse"])
def test_the_default_step_follows_the_hamiltonian(drive_of_H1):
    # H1 vanishes, or almost, at 101 equally spaced times. The average over the records is exact:
    # each measurement multiplies the elements of M between two sites
    L, rate, tlist = 3, 0.5, np.array([0.0, 3.3, 5.05, 5.2, 10.0])
    if drive_of_H1 == "sine":
        f = lambda t: 4 * np.sin(10 * np.pi * t)  # noqa: E731
    else:
        f = lambda t: 8 * np.exp(-(((t - 5.05) / 0.017) ** 2))  # noqa: E731
        tlist = tlist[[0, 1, 3, 4]]
    H0, H1 = IsingChain(L, 0.0, 0.1, pbc=False), XYChain(L, 1.0, 0.5, 0.0, pbc=False)
    state0 = GaussianState.random(L, rng=1)
    generator = dynamics._prepare_hamiltonian([H0, [H1, f]], state0, {}, lambda H: H)
    steps = dynamics._monitoring_steps(generator, tlist, rate, None, 1e-6)
    same_site = np.kron(np.eye(L), np.ones((2, 2)))
    M, matrices = state0.covariance, []
    for dt, propagators in steps:
        factor = same_site + (1 - same_site) * np.exp(-rate * dt)
        for Q in propagators[:-1]:
            M = factor * (Q @ M @ Q.T)
        M = propagators[-1] @ M @ propagators[-1].T
        matrices.append(M)
    H = [exact_hamiltonian(H0), [exact_hamiltonian(H1), f]]
    options = PRECISE | {"max_step": 0.01}
    numbers = [rate**0.5 * c.dag() * c for c in exact.fermion_ops(L)]
    rho0 = exact.gaussian_state(state0.covariance)
    rhos = qt.mesolve(H, rho0, tlist, numbers, options=options).states[1:]
    expected = [exact.covariance(rho, L) for rho in rhos]
    assert close(matrices, expected, 0.002)
    assert not close(state0.covariance, expected[-1], 0.1)


@pytest.mark.parametrize("time", [0.3, 1.0])
def test_two_times_next_to_each_other(time):
    # the midpoint of their interval is rounded to one of them: up for 0.3, down for 1.0
    after = np.nextafter(time, 2)
    assert (time + after) / 2 == (after if time == 0.3 else time)
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    tlist, c_ops = [0.0, time, after, 1.5], [dephasing(j, 0.5) for j in range(3)]
    options = {"max_step": 0.05, "keep_runs_results": True}

    def run(H):
        result = ssesolve(H, state0, tlist, c_ops, ntraj=1, seeds=1, options=options)
        return [state.covariance for state in result.runs_states[0]]

    matrices = run([[H, lambda t: 1.0]])
    assert close(matrices, run(H), 1e-10)
    assert close(matrices[1], matrices[2], 1e-7)


def test_seeds_and_results():
    H, state0, tlist = random_hamiltonian(3), GaussianState.random(3, rng=0), [0.0, 1.0, 2.0]
    c_ops = [dephasing(j, 1.0) for j in range(3)]

    def run(seeds, **options):
        return ssesolve(
            H, state0, tlist, c_ops, e_ops={"H": H}, ntraj=4, seeds=seeds, options=options
        )

    first = run(7, keep_runs_results=True, store_measurement=True)
    assert first.runs_states == [] and first.runs_expect[0].shape == (4, 3)
    assert np.array_equal(first.runs_expect[0].mean(axis=0).shape, (3,))
    assert close(first.e_data["H"], first.runs_expect[0].mean(axis=0))
    assert close(first.standard_error[0], first.runs_expect[0].std(axis=0, ddof=1) / 2)
    for seeds in (7, first.seeds):
        again = run(seeds)
        assert np.array_equal(again.expect[0], first.expect[0])
        assert again.measurement == [] and again.runs_expect == []
    assert not np.array_equal(run(8).expect[0], first.expect[0])
    assert len({record[0, 0] for record in first.measurement}) == 4


@pytest.mark.skipif(not _kernels.HAVE_NUMBA, reason="there is only the numpy version")
def test_the_results_are_the_same_without_numba(monkeypatch):
    H, state0 = random_hamiltonian(6), GaussianState.random(6, rng=0)
    c_ops = [dephasing(j, 1.0) for j in range(6)]

    def run():
        return ssesolve(H, state0, [0, 3], c_ops, ntraj=2, seeds=0, options=RECORDS)

    compiled = run()
    monkeypatch.setattr(_kernels, "_measure_site", _kernels._measure_site.py_func)
    monkeypatch.setattr(dynamics, "_monitor_sites", _kernels._monitor_sites.py_func)
    plain = run()
    assert close(plain.measurement, compiled.measurement, 1e-12)
    for one, other in zip(plain.runs_states, compiled.runs_states, strict=True):
        assert close(one[-1].covariance, other[-1].covariance, 1e-10)


def test_wrong_arguments():
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    for wrong in (spin_raising(1, 0.5), [spin_raising(1, 0.5)], fermion_loss(1, 0.1), [1.0], [H]):
        with pytest.raises(ValueError, match=r"sc_ops accepts only the operators dephasing"):
            ssesolve(H, state0, [0, 1], wrong, ntraj=1)
    with pytest.raises(TypeError, match="sc_ops must be a list"):
        ssesolve(H, state0, [0, 1], 1.0, ntraj=1)
    with pytest.raises(ValueError, match="site 3 in the argument site of dephasing"):
        ssesolve(H, state0, [0, 1], dephasing(3, 1.0), ntraj=1)
    with pytest.raises(ValueError, match="ntraj"):
        ssesolve(H, state0, [0, 1], ntraj=0)
    with pytest.raises(ValueError, match="store_measurement must be True or False"):
        ssesolve(H, state0, [0, 1], ntraj=1, options={"store_measurement": "start"})
    with pytest.raises(ValueError, match="max_step must be a positive number"):
        ssesolve(H, state0, [0, 1], ntraj=1, options={"max_step": 0})
    with pytest.raises(ValueError, match="unknown options"):
        mcsolve(H, state0, [0, 1], ntraj=1, options={"store_measurement": True})
    with pytest.raises(TypeError, match="state0 must be a GaussianState"):
        ssesolve(H, H, [0, 1])
