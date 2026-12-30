"""ssesolve against exact density matrices and QuTiP on small chains."""

import itertools
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from test_mcsolve import KEEP, OBSERVABLES, deviations, upper
from test_mesolve import PRECISE
from test_sesolve import ARGS, drive
from test_states import ZERO_MODES, close, exact_hamiltonian, random_hamiltonian

from freefermions import FermionicHamiltonian, GaussianState, XYHamiltonian, _kernels, dynamics
from freefermions.dynamics import dephasing, fermion_loss, mcsolve, sesolve, spin_decay, ssesolve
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

    It draws the same random numbers as the library. The operator of a record dY is
    exp(sqrt(rate) dY Z / 2).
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
            dY = z * rate**0.5 * dt + dt**0.5 * xi
            K = np.exp(rate**0.5 * dY * Z / 2)
            rho = K[:, None] * rho * K
            rho /= np.trace(rho).real
            record.append(dY)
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
    edges = result.measurement_times
    assert close(edges, np.concatenate([[0.2, 0.45], np.linspace(0.7, 2.0, 6)]))
    assert result.collapse == [[], []]
    rho0 = exact.gaussian_state(state0.covariance)
    for states, record, seed in zip(
        result.runs_states, result.measurement, result.seeds, strict=True
    ):
        rhos, expected = exact_trajectory(H_exact, ops, rho0, tlist, edges, seed)
        assert record.shape == (len(ops), len(edges) - 1)
        assert close(record, expected, 1e-8 if driven else 1e-12)
        for state, rho in zip(states, rhos, strict=True):
            rho = qt.Qobj(rho, dims=rho0.dims)
            assert close(state.covariance, exact.covariance(rho, L), 1e-7 if driven else 1e-11)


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


def test_the_record_is_that_of_qutip_with_the_opposite_noise():
    # for short steps QuTiP gives the same state from the record sqrt(rate) - dY/dt
    H, rate = XYHamiltonian(2, 1.0, 0.3, 0.4, pbc=False), 1.0
    c_ops = [dephasing(0, rate), dephasing(1, rate)]
    options = RECORDS | {"max_step": 1e-3}
    state0 = GaussianState.ground(XYHamiltonian(2, 1.0, 0.3, 2.0, pbc=False))
    result = ssesolve(H, state0, [0.0, 0.5], c_ops, ntraj=1, seeds=1, options=options)
    dY, times = result.measurement[0], result.measurement_times
    psi0 = exact.gaussian_state(state0.covariance).eigenstates()[1][-1]
    numbers = [c.dag() * c for c in exact.fermion_ops(2)]
    solver = qt.SSESolver(exact_hamiltonian(H), numbers, heterodyne=False, options={"dt": 1e-3})
    covariances = [
        exact.covariance(
            solver.run_from_experiment(psi0, times, record, measurement=True).final_state, 2
        )
        for record in (rate**0.5 - dY / 1e-3, rate**0.5 + dY / 1e-3)
    ]
    final = result.runs_states[0][-1].covariance
    assert close(final, covariances[0], 2e-3)
    assert not close(final, covariances[1], 0.2)


# ---------- One measurement, averaged exactly over its records ----------
def test_the_measurement_is_exact_for_any_step():
    nodes, weights = np.polynomial.hermite_e.hermegauss(120)
    state0 = GaussianState.random(2, pure=False, rng=5)
    rho0 = exact.gaussian_state(state0.covariance)
    sites, m = np.array([1]), state0.covariance[2, 3]

    def measured(dt, rate, u, xi):
        M = state0.covariance.copy()
        root = np.array([rate**0.5])
        dY = _kernels._monitor_sites(M, sites, root, dt, np.array([u]), np.array([xi]))
        return M, dY[0]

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
        assert abs(result.expect[0][1] - square) < 4 * result.standard_error[0][1]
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
    H, rates = random_hamiltonian(2), [2.0, 1.0]
    state0 = GaussianState.random(2, pure=False, rng=1)
    rho0 = exact.gaussian_state(state0.covariance)
    steps = averaged_steps(exact_hamiltonian(H), rates, rho0, 1.2, 2)
    exact_rho = lindblad(exact_hamiltonian(H), rates, rho0, [0.0, 1.2])[-1]
    c_ops = [dephasing(j, rate) for j, rate in enumerate(rates)]
    options = {"max_step": 0.6}
    result = ssesolve(
        H, state0, [0, 1.2], c_ops, e_ops=OBSERVABLES, ntraj=3000, seeds=0, options=options
    )

    def expected(rho):
        zz = exact.correlators(rho, 2)[1]
        return [np.array([upper(x)] * 2) for x in (exact.covariance(rho, 2), zz)]

    z = deviations(result, expected(qt.Qobj(steps, dims=rho0.dims)))
    assert np.abs(z).max() < 4 and np.mean(z**2) < 1.9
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
    result = ssesolve(H_t, state0, tlist, c_ops, e_ops=OBSERVABLES, ntraj=500, args=ARGS, seeds=0)
    z = deviations(result, expected)
    assert np.abs(z).max() < 4 and np.mean(z**2) < 1.7
    assert max(error.max() for error in result.standard_error) < 0.05


def test_mcsolve_has_the_same_averages_and_another_entropy():
    L, tlist = 6, [0.0, 2.0]
    H = XYHamiltonian(L, 1.0, 1.0, 0.0, pbc=False)
    neel = GaussianState.from_correlations(np.diag([1.0, 0.0] * (L // 2)), np.zeros((L, L)))
    c_ops = [dephasing(j, 2.0) for j in range(L)]
    e_ops = [*OBSERVABLES, lambda t, state: entropy_vn(state.ptrace(range(L // 2)))]
    monitored, jumps = (
        solver(H, neel, tlist, c_ops, e_ops=e_ops, ntraj=1000, seeds=0)
        for solver in (ssesolve, mcsolve)
    )
    z = []
    for k in range(3):
        difference = monitored.expect[k][1] - jumps.expect[k][1]
        error = np.hypot(monitored.standard_error[k][1], jumps.standard_error[k][1])
        z.append(np.max(np.abs(difference[error > 1e-6] / error[error > 1e-6])))
    assert max(z[:2]) < 4
    assert z[2] > 5


# ---------- Limits ----------
def test_without_operators_it_is_sesolve():
    H, state0, tlist = random_hamiltonian(3), GaussianState.random(3, rng=0), [0.0, 1.0, 3.0]
    for H_t in (H, [H, [random_hamiltonian(3, seed=1), np.cos]]):
        expected = sesolve(H_t, state0, tlist).final_state.covariance
        for c_ops in ((), None, [dephasing(1, 0.0)]):
            result = ssesolve(H_t, state0, tlist, c_ops, ntraj=1, options=RECORDS)
            assert close(result.runs_states[0][-1].covariance, expected, 1e-5)
            assert result.measurement[0].shape == (
                len(c_ops or ()),
                len(result.measurement_times) - 1,
            )


def test_very_strong_and_very_weak_rates():
    H, state0 = random_hamiltonian(4), GaussianState.random(4, rng=0)
    options = RECORDS | {"max_step": 0.1}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for rate in (1e3, 1e5, 1e12):  # the last steps are projective measurements
            c_ops = [dephasing(j, rate) for j in range(4)]
            zero = FermionicHamiltonian(np.zeros((4, 4)), np.zeros((4, 4)))
            result = ssesolve(zero, state0, [0, 1], c_ops, ntraj=5, seeds=0, options=options)
            for states, dY in zip(result.runs_states, result.measurement, strict=True):
                n = np.diag(states[-1].G).real
                assert close(n * (1 - n), 0) and states[-1].is_pure
                assert close(dY.sum(axis=1) / rate**0.5, 1 - 2 * n, 0.2)
        weak = ssesolve(H, state0, [0, 1], dephasing(1, 1e-300), ntraj=1, options=options)
        without = ssesolve(H, state0, [0, 1], ntraj=1, options=options)
        assert close(weak.runs_states[0][-1].covariance, without.runs_states[0][-1].covariance)
        one_time = ssesolve(H, state0, [0.5], dephasing(1, 1.0), ntraj=2, options=options)
        assert one_time.measurement[0].shape == (1, 0)
        assert np.array_equal(one_time.measurement_times, [0.5])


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


def test_the_states_stay_valid_after_thousands_of_steps():
    L = 12
    H = XYHamiltonian(L, 1.0, 0.4, 0.3)
    c_ops = [dephasing(j, 1.0) for j in range(L)]
    options = KEEP | {"max_step": 0.05}
    for state0 in (GaussianState.ground(H), GaussianState.thermal(H, 0.2)):
        result = ssesolve(H, state0, [0.0, 250.0], c_ops, ntraj=1, seeds=0, options=options)
        assert len(result.measurement_times) == 5001
        state = result.runs_states[0][-1]
        singular_values = np.linalg.svd(state.covariance, compute_uv=False)
        assert singular_values.max() < 1 + 1e-12
        if state0.is_pure:
            assert singular_values.min() > 1 - 1e-12
            assert close(state.parity_expectation, state0.parity_expectation, 1e-10)


# ---------- Interface ----------
def test_the_default_step():
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    fastest = 2 * H.energies.max()

    def steps(H, c_ops, tlist, **options):
        result = ssesolve(H, state0, tlist, c_ops, ntraj=1, e_ops=[], options=options)
        return np.diff(result.measurement_times)

    weak, strong = dephasing(0, 0.1), [dephasing(0, 10 * fastest), dephasing(0, 10 * fastest)]
    for H_t in (H, [[H, lambda t: 1.0]], [[H, lambda t: t / 7]]):
        dt = steps(H_t, weak, [0.0, 7.0])
        assert close(dt, 0.2 / fastest, 0.05 / fastest) and dt.max() <= 0.2 / fastest + 1e-12
    dt = steps(H, strong, [0.0, 1.0])
    assert close(dt, 0.01 / fastest, 1e-3 / fastest)
    assert close(steps(H, weak, [0.0, 0.3, 1.0], max_step=0.1), 0.1)
    assert close(steps(H, weak, [0.0, 0.3, 1.0], max_step=5), [0.3, 0.7])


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
    for wrong in (spin_decay(1, 0.5), [spin_decay(1, 0.5)], fermion_loss([0.1] * 3), [1.0], [H]):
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
