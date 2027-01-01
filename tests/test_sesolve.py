"""sesolve against QuTiP on small chains."""

from fractions import Fraction

import exact
import numpy as np
import pytest
import qutip as qt
from test_states import close, exact_hamiltonian, random_hamiltonian

from freefermions import (
    FermionicHamiltonian,
    Floquet,
    GaussianState,
    XYChain,
    correlators,
    expect,
)
from freefermions.dynamics import mcsolve, sesolve


def drive(t, w, a):
    return a * np.cos(w * t)


def pulse(t, w, a):
    return a * np.exp(-((t - w) ** 2))


ARGS = {"w": 1.7, "a": 0.8}
TIMES = [0.3, 0.5, 1.6]  # not uniform, and not from zero


def exact_propagators(H, tlist, args=None):
    """The unitaries of a time-dependent Hamiltonian of QuTiP at the times in tlist."""
    options = {"method": "vern9", "atol": 1e-12, "rtol": 1e-12, "nsteps": 100000}
    first = H[0][0] if isinstance(H[0], list) else H[0]
    identity = qt.qeye(first.dims[0])
    return qt.sesolve(H, identity, tlist, args=args, options=options).states


def random_drive(L):
    """The same H(t), with random complex matrices, for sesolve and for QuTiP."""
    H0, H1, H2 = (random_hamiltonian(L, seed) for seed in (1, 2, 3))
    ours = [H0, [H1, drive], [H2, pulse]]
    return ours, [
        exact_hamiltonian(H0),
        [exact_hamiltonian(H1), drive],
        [exact_hamiltonian(H2), pulse],
    ]


# ---------- Order of the integrator: first, since the other tests are slow if it is wrong ----------
def test_the_steps_are_of_fourth_order():
    H, H_exact = random_drive(3)
    state0 = GaussianState.random(3, rng=0)
    rho0 = exact.gaussian_state(state0.covariance)
    U = exact_propagators(H_exact, [0.0, 1.0], ARGS)[-1]
    M = exact.covariance(U * rho0 * U.dag(), 3)
    errors = []
    for steps in (20, 40, 80):
        options = {"max_step": 1 / steps, "atol": 1e3}  # atol is never reached: equal steps
        state = sesolve(H, state0, [0.0, 1.0], args=ARGS, options=options).final_state
        errors.append(np.abs(state.covariance - M).max())
    assert 15 < errors[0] / errors[1] < 17
    assert 15 < errors[1] / errors[2] < 17


# ---------- Against exact evolution ----------
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_random_time_dependent_hamiltonian_matches_qutip(L):
    H, H_exact = random_drive(L)
    unitaries = exact_propagators(H_exact, TIMES, ARGS)
    Hi, X = random_hamiltonian(L), random_hamiltonian(L, seed=4)
    pairs = [
        (GaussianState.thermal(Hi, beta), exact.thermal_state(exact_hamiltonian(Hi), beta))
        for beta in (0.0, 0.2, np.inf)
    ]
    for parity in (0, 1):
        psi = exact.lowest_state_by_parity(exact_hamiltonian(Hi), L, parity)
        pairs.append((GaussianState.ground(Hi, parity), qt.ket2dm(psi)))

    for state0, rho0 in pairs:
        options = {"atol": 1e-10, "store_states": True}
        result = sesolve(H, state0, TIMES, e_ops=X, args=ARGS, options=options)
        rhos = [U * rho0 * U.dag() for U in unitaries]
        for state, rho in zip(result.states, rhos, strict=True):
            assert close(state.covariance, exact.covariance(rho, L), 1e-9)
        assert close(result.expect[0], qt.expect(exact_hamiltonian(X), rhos), 1e-8)


@pytest.mark.parametrize("parity", [0, 1])
def test_driven_periodic_spin_chain_matches_qutip(parity):
    # each sector has its own boundary term, so a wrong sector gives another result
    L, tlist = 4, np.linspace(0.0, 2.0, 5)
    H0 = XYChain(L, 1.0, 0.3, 0.4, pbc=True)._sector(parity)
    H1 = XYChain(L, 0.0, 0.0, 1.0, pbc=True)._sector(parity)
    Hi = XYChain(L, 1.0, 0.0, 1.5, pbc=True)._sector(parity)
    H0_exact = exact.xy_hamiltonian(L, 1.0, 0.3, 0.4, pbc=True)
    H1_exact = exact.xy_hamiltonian(L, 0.0, 0.0, 1.0, pbc=True)
    psi0 = exact.lowest_state_by_parity(exact.xy_hamiltonian(L, 1.0, 0.0, 1.5, pbc=True), L, parity)

    H = [H0, [H1, drive]]
    states = sesolve(H, GaussianState.ground(Hi, parity), tlist, args=ARGS).states
    unitaries = exact_propagators([H0_exact, [H1_exact, drive]], tlist, ARGS)
    for state, U in zip(states, unitaries, strict=True):
        assert close(state.covariance, exact.covariance(U * psi0, L), 1e-7)
        assert close(state.parity_expectation, (-1) ** parity, 1e-12)


def test_zero_modes_of_the_state_and_of_the_hamiltonian():
    L, tlist = 6, [0.0, 0.8]
    H0, H1 = exact.fermions(XYChain(L, 1.0, 1.0, 0.0, pbc=True).even), random_hamiltonian(L)
    state0 = GaussianState.thermal(H0, np.inf)
    rho0 = exact.thermal_state(exact_hamiltonian(H0), np.inf)
    state = sesolve([H0, [H1, np.sin]], state0, tlist, options={"atol": 1e-10}).final_state
    U = exact_propagators(
        [exact_hamiltonian(H0), [exact_hamiltonian(H1), lambda t: np.sin(t)]], tlist
    )[-1]
    assert close(state.covariance, exact.covariance(U * rho0 * U.dag(), L), 1e-9)


# ---------- Quenches and ramps ----------
@pytest.mark.parametrize("H1_as_list", [False, True])
def test_sudden_quench_matches_exact_evolution(H1_as_list):
    L, tlist = 4, [0.0, 0.7, 30.0]
    H0, H1, H2 = (random_hamiltonian(L, seed) for seed in range(3))
    H = [H1, H2] if H1_as_list else H1
    H_exact = exact_hamiltonian(H1) + H1_as_list * exact_hamiltonian(H2)
    psi0 = exact.lowest_state_by_parity(exact_hamiltonian(H0), L, 1)
    states = sesolve(H, GaussianState.ground(H0, parity=1), tlist).states
    for t, state in zip(tlist, states, strict=True):
        assert close(state.covariance, exact.covariance(exact.evolve(H_exact, psi0, t), L))


def test_quench_of_a_periodic_chain_from_a_state_with_one_quasiparticle():
    # In the odd sector at h > Jx the vacuum is even: the initial state holds one quasiparticle.
    L, parity, t = 6, 1, 0.7
    H0 = XYChain(L, 1.0, 0.0, 1.5, pbc=True)._sector(parity)
    H1 = XYChain(L, 1.0, 0.3, 0.6, pbc=True)._sector(parity)
    assert H0.vacuum_parity() != parity
    state = sesolve(H1, GaussianState.ground(H0, parity), [0.0, t]).final_state

    psi0 = exact.lowest_state_by_parity(exact.xy_hamiltonian(L, 1.0, 0.0, 1.5, pbc=True), L, parity)
    psi = exact.evolve(exact.xy_hamiltonian(L, 1.0, 0.3, 0.6, pbc=True), psi0, t)
    XX, ZZ = exact.correlators(psi, L)
    assert close(correlators.xx(state), XX, 1e-10)
    assert close(correlators.zz(state), ZZ, 1e-10)


def test_constant_hamiltonian_counts_the_time_from_the_first_point():
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    expected = state0.evolve(H, 0.7).covariance
    for form in (H, [H]):
        assert close(sesolve(form, state0, [0.3, 1.0]).final_state.covariance, expected)


@pytest.mark.parametrize("schedule", ["linear", "cosine"])
def test_ramp_is_the_limit_of_steps_with_a_constant_hamiltonian(schedule):
    # the integrator of version 0.4.3: in each step H has its value at the middle
    L, T = 5, 1.5
    H0, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)

    def s(t):
        return t / T if schedule == "linear" else (1 - np.cos(np.pi * t / T)) / 2

    H = [[H0, lambda t: 1 - s(t)], [H1, s]]
    state0 = GaussianState.ground(H0, parity=1)
    G = sesolve(H, state0, [0.0, T], options={"atol": 1e-10}).final_state.G
    errors = []
    for steps in (400, 800):
        state, dt = state0, T / steps
        for n in range(steps):
            x = s((n + 0.5) * dt)
            middle = FermionicHamiltonian((1 - x) * H0.A + x * H1.A, (1 - x) * H0.B + x * H1.B)
            state = state.evolve(middle, dt)
        errors.append(np.abs(state.G - G).max())
    assert errors[1] < 2e-4
    assert 3.9 < errors[0] / errors[1] < 4.1  # order dt^2


def test_slow_ramp_follows_the_ground_state():
    H0 = XYChain(6, 1.0, 0.0, 2.0, pbc=False)
    H1 = XYChain(6, 1.0, 0.0, 1.5, pbc=False)

    def excess_energy(T):
        H = [[H0, lambda t: 1 - t / T], [H1, lambda t: t / T]]
        result = sesolve(H, GaussianState.ground(H0), [0.0, T], e_ops=H1)
        return result.expect[0][-1] - H1.ground_state_energy()

    slow, fast = excess_energy(20.0), excess_energy(1.0)
    assert 0 <= slow < 1e-4
    assert fast > 10 * slow


# ---------- Length of the steps ----------
def test_atol_bounds_the_error_at_the_final_time():
    H, _ = random_drive(4)
    state0 = GaussianState.random(4, rng=1)
    tlist = np.linspace(0.0, 5.0, 4)
    reference = sesolve(H, state0, tlist, args=ARGS, options={"max_step": 2e-3, "atol": 1e-12})
    for atol in (1e-4, 1e-7, 1e-10):
        state = sesolve(H, state0, tlist, args=ARGS, options={"atol": atol}).final_state
        error = np.linalg.norm(state.covariance - reference.final_state.covariance, 2)
        assert 1e-3 * atol < error < 2 * atol


def test_piecewise_constant_protocol_is_exact():
    # the coefficients jump at the points of tlist: no time-step error, whatever atol is
    H0, H1 = random_hamiltonian(5), random_hamiltonian(5, seed=1)
    tlist = np.arange(7) * 0.9
    kick = lambda t: float(int(t / 0.9) % 2)  # noqa: E731
    state0 = GaussianState.random(5, pure=False, rng=0)
    H = [[H0, lambda t: 1 - kick(t)], [H1, kick]]
    result = sesolve(H, state0, tlist, options={"atol": 1.0})
    state = state0
    for n in range(6):
        state = state.evolve((H0, H1)[n % 2], 0.9)
        assert close(result.states[n + 1].covariance, state.covariance, 1e-12)


@pytest.mark.parametrize("commuting", [False, True])
@pytest.mark.parametrize("jump", [0.05, 0.4, 0.5, 0.97])
def test_jump_that_is_not_a_point_of_tlist(jump, commuting):
    H0, H1 = random_hamiltonian(3), random_hamiltonian(3, seed=1)
    if commuting:
        H1 = FermionicHamiltonian(2 * H0.A, 2 * H0.B)
    state0 = GaussianState.random(3, rng=0)
    H = [[H0, lambda t: t < jump], [H1, lambda t: t >= jump]]
    state = sesolve(H, state0, [0.0, 1.0], options={"atol": 1e-8}).final_state
    expected = state0.evolve(H0, jump).evolve(H1, 1 - jump)
    assert close(state.covariance, expected.covariance, 2e-8)


def test_a_smooth_pulse_between_two_points_of_tlist():
    # its width at half maximum is 0.035 of the interval
    H0, H1 = random_hamiltonian(3), random_hamiltonian(3, seed=1)
    state0 = GaussianState.random(3, rng=0)

    def f(t):
        return np.exp(-((t - 1.0) ** 2) / (2 * 0.03**2))

    state = sesolve([H0, [H1, f]], state0, [0.0, 2.0], options={"atol": 1e-8}).final_state
    H_exact = [exact_hamiltonian(H0), [exact_hamiltonian(H1), f]]
    U = exact_propagators(H_exact, [0.0, 0.9, 1.0, 1.1, 2.0])[-1]
    rho = U * exact.gaussian_state(state0.covariance) * U.dag()
    assert close(state.covariance, exact.covariance(rho, 3), 2e-8)


@pytest.mark.parametrize("start, stop", [(0.23, 0.33), (0.4, 0.6), (0.45, 0.55), (0.952, 0.96)])
def test_two_jumps_between_two_points_of_tlist(start, stop):
    H0, H1 = random_hamiltonian(3), random_hamiltonian(3, seed=1)
    both = FermionicHamiltonian(H0.A + H1.A, H0.B + H1.B)
    state0 = GaussianState.random(3, rng=0)
    H = [H0, [H1, lambda t: start <= t < stop]]
    state = sesolve(H, state0, [0.0, 1.0], options={"atol": 1e-8}).final_state
    expected = state0.evolve(H0, start).evolve(both, stop - start).evolve(H0, 1.0 - stop)
    assert close(state.covariance, expected.covariance, 2e-8)


def test_the_rounding_errors_do_not_stop_the_evolution():
    H0, H1 = random_hamiltonian(3), random_hamiltonian(3, seed=1)
    state0 = GaussianState.random(3, rng=0)
    # a constant function over a very long time: the phases are known up to about 1e-5
    twice = FermionicHamiltonian(2 * H0.A, 2 * H0.B)
    state = sesolve([H0, [H0, lambda t: 1.0]], state0, [0.0, 1e10]).final_state
    assert close(state.covariance, state0.evolve(twice, 1e10).covariance, 1e-3)
    # a late time, known up to 2e-6
    late = sesolve([H0, [H1, lambda t: np.cos(t - 1e10)]], state0, [1e10, 1e10 + 1]).final_state
    early = sesolve([H0, [H1, np.cos]], state0, [0.0, 1.0]).final_state
    assert close(late.covariance, early.covariance, 1e-4)


def test_a_long_evolution_stays_pure():
    H = [random_hamiltonian(2), [random_hamiltonian(2, seed=1), np.cos]]
    state0 = GaussianState.random(2, rng=0)
    result = sesolve(H, state0, [0.0, 30.0], options={"max_step": 0.01})
    M = result.final_state.covariance
    assert result.final_state.is_pure
    assert close(M @ M.T, np.eye(4), 1e-14)  # 3000 steps: 4e-14 without the correction of Q


# ---------- Forms of H and of the observables ----------
def test_the_forms_of_the_hamiltonian_are_equivalent():
    H0, H1 = random_hamiltonian(3), random_hamiltonian(3, seed=1)
    state0 = GaussianState.random(3, rng=0)

    def callable_form(t, w):
        return FermionicHamiltonian(H0.A + np.cos(w * t) * H1.A, H0.B + np.cos(w * t) * H1.B)

    def f(t, w):
        return np.cos(w * t)

    forms = [
        [H0, [H1, f]],
        [[H1, f], H0],
        [[H0, lambda t, w: 1], [H1, f]],
        callable_form,
    ]
    G = [sesolve(H, state0, [0, 1], args={"w": 2.0}).final_state.G for H in forms]
    for other in G[1:]:
        assert close(other, G[0])


def test_each_function_receives_only_the_arguments_in_its_signature():
    H0, H1 = random_hamiltonian(2), random_hamiltonian(2, seed=1)
    state0 = GaussianState.random(2, rng=0)
    received = {}

    def f(t, w):
        return np.cos(w * t)

    def g(t, a, b=0.5):
        return a * b * t

    def everything(t, **kwargs):
        received.update(kwargs)
        return 1.0

    def whole(t, w):
        return H0 if w == 2.0 else H1

    args = {"w": 2.0, "a": 0.3, "unused": 7, "order": 1.5}  # np.sin has an option `order`
    H = [[H0, everything], [H1, f], [H1, g], [H1, np.sin]]
    state = sesolve(H, state0, [0.0, 1.0], args=args).final_state
    assert received == args
    H = [H0, [H1, lambda t: np.cos(2 * t) + 0.15 * t + np.sin(t)]]
    assert close(state.G, sesolve(H, state0, [0.0, 1.0]).final_state.G, 1e-8)
    state = sesolve(whole, state0, [0.0, 1.0], args=args).final_state
    assert close(state.G, state0.evolve(H0, 1.0).G)


def test_the_default_tolerance():
    H, state0 = [random_hamiltonian(2), [H2, np.cos]], GaussianState.random(2, rng=0)

    def final(options):
        return sesolve(H, state0, [0.0, 1.0], options=options).final_state

    def final_of_a_trajectory(options):
        options = options | {"keep_runs_results": True}
        return mcsolve(H, state0, [0.0, 1.0], ntraj=1, options=options).runs_states[0][-1]

    for f in (final, final_of_a_trajectory):
        # max_step: the steps depend only on the tolerance
        default, same, other = (
            f({"max_step": 1.0} | atol).covariance for atol in ({}, {"atol": 1e-6}, {"atol": 1e-4})
        )
        assert np.array_equal(default, same)
        assert not np.array_equal(default, other)


def test_a_wrong_name_in_args():
    H, state0, args = random_hamiltonian(2), GaussianState.random(2, rng=0), {"a": 0.3}
    called = r"is called as f\(t, \*\*args\) and the names in args are \['a'\]: .*'w'"
    with pytest.raises(TypeError, match=f"^a coefficient of H {called}"):
        sesolve([[H, lambda t, w: w * t]], state0, [0.0, 1.0], args=args)
    with pytest.raises(TypeError, match=f"^the function H {called}"):
        sesolve(lambda t, w: H, state0, [0.0, 1.0], args=args)
    with pytest.raises(TypeError, match=f"^the function H {called}"):
        Floquet(lambda t, w: H, 1.0, args=args)


def test_a_type_error_inside_a_coefficient_does_not_change():
    def inner(w):
        return w

    for f, message in ((lambda t: abs("1"), "bad operand"), (lambda t: inner(), "inner")):
        with pytest.raises(TypeError, match=message) as error:
            sesolve([[H2, f]], STATE2, [0.0, 1.0])
        assert "in args" not in str(error.value)


def test_expectation_values_follow_the_form_of_e_ops():
    H, X = random_hamiltonian(3), random_hamiltonian(3, seed=1)
    state0 = GaussianState.random(3, pure=False, rng=0)
    tlist = [0.0, 0.5, 2.0]
    states = sesolve(H, state0, tlist).states
    values = [expect(X, state) for state in states]

    def occupations(t, state):
        return t + np.diag(state.G).real

    single = sesolve(H, state0, tlist, e_ops=X)
    assert list(single.e_data) == [0]
    several = sesolve(H, state0, tlist, e_ops=[X, occupations])
    assert list(several.e_data) == [0, 1]
    named = sesolve(H, state0, tlist, e_ops={"n": occupations, "X": X})
    assert list(named.e_data) == ["n", "X"]
    for result in (single, several):
        assert close(result.expect[0], values)
    assert close(named.e_data["X"], values)
    assert named.expect[0].shape == (3, 3)
    assert close(named.expect[0][2], 2.0 + np.diag(states[2].G).real)
    assert np.array_equal(named.expect[0], several.expect[1])


def test_the_occupation_as_a_hamiltonian_misses_one_half():
    A = np.zeros((3, 3))
    A[1, 1] = 0.5
    n_1 = FermionicHamiltonian(A, np.zeros((3, 3)))
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    e_ops = [n_1, lambda t, state: state.G[1, 1].real]
    shifted, occupation = sesolve(H, state0, [0.0, 1.0], e_ops=e_ops).expect
    assert close(shifted + 0.5, occupation)


# ---------- Result and options ----------
def test_states_are_stored_as_in_qutip():
    H, state0, tlist = random_hamiltonian(2), GaussianState.random(2, rng=0), [0.0, 0.5, 1.0]

    def run(e_ops, **options):
        return sesolve(H, state0, tlist, e_ops=e_ops, options=options)

    for result in (run(None), run([]), run(H, store_states=True)):
        assert len(result.states) == 3
        assert result.states[0] is state0
        assert result.final_state is result.states[-1]
    assert run(None).expect == [] and run(None).e_data == {}
    for result in (run(H), run(None, store_states=False)):
        assert result.states == [] and result.final_state is None
    result = run(H, store_final_state=True)
    assert result.states == []
    assert close(result.final_state.covariance, run(None).final_state.covariance)
    assert np.array_equal(result.times, tlist)


def test_a_single_time_returns_the_initial_state():
    state0 = GaussianState.random(2, rng=0)
    for H in (random_hamiltonian(2), [[random_hamiltonian(2), np.cos]]):
        result = sesolve(H, state0, [0.5])
        assert result.final_state is state0


def test_progress_bar(capsys):
    H, state0 = random_hamiltonian(2), GaussianState.random(2, rng=0)
    sesolve(H, state0, [0.0, 1.0])
    assert capsys.readouterr().err == ""
    sesolve(H, state0, [0.0, 1.0], options={"progress_bar": "tqdm"})
    assert "sesolve" in capsys.readouterr().err


# ---------- Wrong arguments ----------
H2, STATE2 = random_hamiltonian(2), GaussianState.random(2, rng=0)
H3 = random_hamiltonian(3)
INFINITE = FermionicHamiltonian(np.eye(2), np.zeros((2, 2)))
INFINITE.__dict__["bdg_matrix"] = np.diag([np.inf, 1.0, -1.0, -1.0])  # no other way to get one


@pytest.mark.parametrize(
    "tlist, message",
    [
        ([], "tlist"),
        (1.0, "tlist"),
        ([[0.0, 1.0]], "tlist"),
        ([0.0, 1.0j], "tlist"),
        (["a", "b"], "tlist"),
        ([0.0, 1.0, 1.0], "increasing"),
        ([0.0, -1.0], "increasing"),
        ([0.0, np.nan], "finite"),
        ([0.0, np.inf], "finite"),
    ],
)
def test_wrong_times(tlist, message):
    for H in (H2, [[H2, np.cos]]):
        with pytest.raises(ValueError, match=message):
            sesolve(H, STATE2, tlist)


@pytest.mark.parametrize(
    "H, error, message",
    [
        (H3, ValueError, "number of sites"),
        ([H2, H3], ValueError, "number of sites"),
        ([H2, [H3, np.cos]], ValueError, "number of sites"),
        (lambda t: H3, ValueError, "number of sites"),
        (
            lambda t: H2.A,
            TypeError,
            "^the function H must return a FermionicHamiltonian, got ndarray$",
        ),
        ([[INFINITE, np.cos]], ValueError, "finite"),
        (H2.A, TypeError, "FermionicHamiltonian"),
        ([], ValueError, "empty"),
        ([H2, H2.A], TypeError, "FermionicHamiltonian"),
        ([H2, np.cos], TypeError, "FermionicHamiltonian"),
        ([[H2, 0.5]], TypeError, "function"),
        ([[H2, np.cos, np.sin]], TypeError, "FermionicHamiltonian"),
        ([H2, [H2, lambda t: 1j * t]], ValueError, "coefficient"),
        ([H2, [H2, lambda t: 1 + 0j]], ValueError, "coefficient"),
        ([H2, [H2, lambda t: np.nan]], ValueError, "coefficient"),
        ([H2, [H2, lambda t: np.inf]], ValueError, "coefficient"),
        ([H2, [H2, lambda t: None]], ValueError, "coefficient"),
        ([H2, [H2, lambda t: [t, t]]], ValueError, "coefficient"),
    ],
)
def test_wrong_hamiltonians(H, error, message):
    with pytest.raises(error, match=message):
        sesolve(H, STATE2, [0.0, 1.0])


@pytest.mark.parametrize(
    "e_ops, error, message",
    [
        (H3, ValueError, "number of sites"),
        ([H2, "n"], TypeError, "e_ops"),
        ({"a": H2.A}, TypeError, "e_ops"),
    ],
)
def test_wrong_observables(e_ops, error, message):
    with pytest.raises(error, match=message):
        sesolve(H2, STATE2, [0.0, 1.0], e_ops=e_ops)


@pytest.mark.parametrize(
    "options, message",
    [
        ({"rtol": 1e-6}, "rtol"),
        ({"atol": 0.0}, "atol"),
        ({"atol": np.nan}, "atol"),
        ({"atol": "x"}, "atol"),
        ({"max_step": -1.0}, "max_step"),
        ({"max_step": None}, "max_step"),
        ({"progress_bar": "text"}, "progress_bar must be .*True.*False"),
    ],
)
def test_wrong_options(options, message):
    with pytest.raises(ValueError, match=message):
        sesolve(H2, STATE2, [0.0, 1.0], options=options)


@pytest.mark.parametrize("number", [np.float32, np.float16, Fraction])
def test_the_type_of_the_options_does_not_change_the_result(number):
    # in single precision 1e6 + 0.01 is 1e6, and the evolution did not end
    H, tlist = [[H2, lambda t: np.cos(t)]], [1e6, 1e6 + 1]
    options = {"max_step": number(0.01), "atol": number(1e-3)}
    same = {name: float(value) for name, value in options.items()}
    state, reference = (sesolve(H, STATE2, tlist, options=o).final_state for o in (options, same))
    assert np.array_equal(state.covariance, reference.covariance)


@pytest.mark.parametrize(
    "length, options", [(1e-9, {}), (1e-9, {"max_step": 1e-11}), (1e-7, {"max_step": 1e-11})]
)
def test_steps_shorter_than_the_rounding_errors_of_the_time(length, options):
    # two floats near 1e6 differ by 1.2e-10
    H, tlist = random_hamiltonian(2), [1e6, 1e6 + length]
    strong = 0.1 / length  # so that the state changes in this time
    state = sesolve([[H, lambda t: strong]], STATE2, tlist, options=options).final_state
    assert close(state.G, STATE2.evolve(H, strong * (tlist[1] - tlist[0])).G, 1e-10)


def test_the_initial_state_must_be_a_gaussian_state():
    with pytest.raises(TypeError, match="state0"):
        sesolve(H2, H2, [0.0, 1.0])


def test_a_coefficient_that_is_not_a_function_of_time_stops():
    noise = np.random.default_rng(0)
    with pytest.raises(RuntimeError, match="too irregular"):
        sesolve([H2, [H2, lambda t: noise.normal()]], STATE2, [0.0, 1.0])
