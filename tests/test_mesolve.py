"""mesolve and steadystate against QuTiP and exact density matrices of small chains."""

import exact
import numpy as np
import pytest
import qutip as qt
from test_sesolve import ARGS, drive, random_drive
from test_states import close, exact_hamiltonian, random_hamiltonian

from freefermions import FermionicHamiltonian, GaussianState, LongRangeKitaevChain, XYChain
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

KEEP = {"keep_runs_results": True, "store_states": True}
PRECISE = {"method": "vern9", "atol": 1e-12, "rtol": 1e-12, "nsteps": 100000}


def random_jumps(L, number=2, seed=0):
    """Random complex pairs (u, v)."""
    rng = np.random.default_rng([L, seed, 5])
    return list(rng.normal(size=(number, 2, L)) + 1j * rng.normal(size=(number, 2, L)))


def on_all_sites(c_op, rate, L):
    return [c_op(j, rate) for j in range(L)]


def as_pairs(c_ops):
    return [(u, v) for u, v in c_ops]


def exact_jumps(c_ops, L):
    c = exact.fermion_ops(L)
    return [sum(u[j] * c[j] + v[j] * c[j].dag() for j in range(L)) for u, v in c_ops]


def exact_evolution(H, c_ops, rho, t):
    """exp(L t) rho, with L the Lindblad superoperator."""
    superoperator = (qt.liouvillian(H, c_ops) * t).expm()
    return qt.vector_to_operator(superoperator * qt.operator_to_vector(rho))


def largest_singular_value(state):
    return np.linalg.norm(state.covariance, 2)


# ---------- Against exact evolution ----------
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_constant_hamiltonian_matches_the_exact_evolution(L):
    H, H0 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    c_ops = as_pairs(random_jumps(L))
    tlist = [0.3, 0.4, 1.0, 4.0]
    pairs = [
        (GaussianState.thermal(H0, beta), exact.thermal_state(exact_hamiltonian(H0), beta))
        for beta in (0.0, 0.2)
    ]
    for parity in (0, 1):
        psi = exact.lowest_state_by_parity(exact_hamiltonian(H0), L, parity)
        pairs.append((GaussianState.ground(H0, parity), qt.ket2dm(psi)))
    for state0, rho0 in pairs:
        result = mesolve(H, state0, tlist, c_ops)
        assert result.states[0] is state0
        for t, state in zip(tlist[1:], result.states[1:], strict=True):
            rho = exact_evolution(exact_hamiltonian(H), exact_jumps(c_ops, L), rho0, t - 0.3)
            # the whole density matrix: the state stays Gaussian
            assert close(exact.gaussian_state(state.covariance).full(), rho.full(), 1e-12)


@pytest.mark.parametrize("L", [1, 2, 3])
def test_time_dependent_hamiltonian_matches_qutip(L):
    H, H_exact = random_drive(L)
    X, tlist, c_ops = random_hamiltonian(L, seed=4), [0.3, 0.5, 1.6], as_pairs(random_jumps(L))
    for pure in (True, False):
        state0 = GaussianState.random(L, pure=pure, rng=0)
        rho0 = exact.gaussian_state(state0.covariance)
        jumps = exact_jumps(c_ops, L)
        rhos = qt.mesolve(H_exact, rho0, tlist, jumps, args=ARGS, options=PRECISE).states
        options = {"atol": 1e-10, "store_states": True}
        result = mesolve(H, state0, tlist, c_ops, e_ops=X, args=ARGS, options=options)
        for state, rho in zip(result.states, rhos, strict=True):
            assert close(state.covariance, exact.covariance(rho, L), 1e-9)
        assert close(result.expect[0], qt.expect(exact_hamiltonian(X), rhos), 1e-8)


@pytest.mark.parametrize("parity", [0, 1])
def test_a_periodic_chain_is_that_of_the_fermions_and_not_of_the_spins(parity):
    # a jump changes the parity, and with it the boundary term of the spin chain
    L, t = 3, 1.0
    H = exact.fermions(XYChain(L, 1.0, 0.3, 0.4, pbc=True)._sector(parity))
    c_ops = on_all_sites(fermion_loss, 0.5, L)
    jumps = [0.5**0.5 * c for c in exact.fermion_ops(L)]
    state0 = GaussianState.ground(H, parity)
    rho0 = exact.gaussian_state(state0.covariance)
    M = mesolve(H, state0, [0.0, t], c_ops).final_state.covariance
    fermions = exact_evolution(exact_hamiltonian(H), jumps, rho0, t)
    assert close(M, exact.covariance(fermions, L), 1e-12)
    spins = exact_evolution(exact.xy_hamiltonian(L, 1.0, 0.3, 0.4, pbc=True), jumps, rho0, t)
    assert np.abs(M - exact.covariance(spins, L)).max() > 0.01


def test_one_site_with_loss_and_gain():
    # n(t) = n_ss + (n_0 - n_ss) exp(-(loss + gain) t), with n_ss = gain / (loss + gain)
    H = FermionicHamiltonian(np.array([[0.7]]), np.zeros((1, 1)))
    state0 = GaussianState.from_correlations(np.array([[0.9]]), np.zeros((1, 1)))
    c_ops = [fermion_loss(0, 0.6), fermion_gain(0, 0.2)]
    tlist = [0.0, 0.5, 2.0]
    n = mesolve(H, state0, tlist, c_ops, e_ops=lambda t, state: state.G[0, 0].real).expect[0]
    assert close(n, 0.25 + 0.65 * np.exp(-0.8 * np.array(tlist)))


@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_loss_and_gain_match_the_exact_evolution(L):
    H, state0, tlist = random_hamiltonian(L), GaussianState.random(L, pure=False, rng=1), [0.0, 0.8]
    rho0, c, one = exact.gaussian_state(state0.covariance), exact.fermion_ops(L), L // 2
    loss, gain = [0.3 + 0.2 * j for j in range(L)], [0.7 - 0.1 * j for j in range(L)]
    # on one site and on all of them: the operators, those of the exact evolution and the pairs (u, v)
    e, zero = np.eye(L), np.zeros(L)
    cases = [
        (fermion_loss(one, 0.6), [0.6**0.5 * c[one]], [(0.6**0.5 * e[one], zero)]),
        (fermion_gain(one, 0.6), [0.6**0.5 * c[one].dag()], [(zero, 0.6**0.5 * e[one])]),
        (
            [fermion_loss(j, loss[j]) for j in range(L)]
            + [fermion_gain(j, gain[j]) for j in range(L)],
            [loss[j] ** 0.5 * c[j] for j in range(L)]
            + [gain[j] ** 0.5 * c[j].dag() for j in range(L)],
            [(loss[j] ** 0.5 * e[j], zero) for j in range(L)]
            + [(zero, gain[j] ** 0.5 * e[j]) for j in range(L)],
        ),
    ]
    for c_ops, jumps, pairs in cases:
        rho = exact_evolution(exact_hamiltonian(H), jumps, rho0, 0.8)
        state = mesolve(H, state0, tlist, c_ops).final_state
        assert close(exact.gaussian_state(state.covariance).full(), rho.full())
        assert np.array_equal(
            state.covariance, mesolve(H, state0, tlist, pairs).final_state.covariance
        )


@pytest.mark.parametrize("rate, t", [(1e3, 1.0), (1e3, 1e4), (0.1, 1e6), (1e-3, 1.0)])
def test_strong_losses_and_long_times(rate, t):
    # exp(-X^T t) would overflow, or lose all the digits
    L = 3
    H, c_ops = random_hamiltonian(L), [(u * rate**0.5, v * rate**0.5) for u, v in random_jumps(L)]
    state0 = GaussianState.random(L, rng=0)
    state = mesolve(H, state0, [0.0, t], c_ops).final_state
    jumps = exact_jumps(c_ops, L)
    if rate * t > 1e4:
        rho = qt.steadystate(exact_hamiltonian(H), jumps)
    else:
        rho0 = exact.gaussian_state(state0.covariance)
        rho = exact_evolution(exact_hamiltonian(H), jumps, rho0, t)
    assert close(state.covariance, exact.covariance(rho, L), 1e-9)


def test_the_state_stays_valid_and_the_undamped_modes_stay_pure():
    # the loss on the site in the middle of a uniform chain does not act on half of its modes
    L = 21
    H = XYChain(L, 1.0, 1.0, 0.3, pbc=False)
    tlist = [0.0, 1.0, 1e2, 1e4]
    state0 = GaussianState.ground(random_hamiltonian(L))
    for H_t in (H, [[H, lambda t: 1.0]]):
        options = {"store_states": True, "atol": 1e-6}
        times = tlist if H_t is H else tlist[:3]
        for state in mesolve(H_t, state0, times, fermion_loss(L // 2, 1.0), options=options).states:
            singular_values = np.linalg.svd(state.covariance, compute_uv=False)
            assert singular_values[0] < 1 + 1e-11
            assert singular_values[L // 2] > 1 - 1e-11


# ---------- Integrator ----------
def test_the_steps_are_of_fourth_order():
    H, _ = random_drive(3)
    c_ops, state0 = as_pairs(random_jumps(3)), GaussianState.random(3, rng=0)

    def run(**options):
        result = mesolve(H, state0, [0.0, 1.0], c_ops, args=ARGS, options=options)
        return result.final_state.covariance

    M = run(atol=1e-12)
    errors = [np.abs(run(max_step=1 / steps, atol=1e3) - M).max() for steps in (20, 40, 80)]
    assert 14 < errors[0] / errors[1] < 18
    assert 14 < errors[1] / errors[2] < 18


def test_atol_bounds_the_error_at_the_final_time():
    H, _ = random_drive(4)
    c_ops = [(0.2 * u, 0.2 * v) for u, v in random_jumps(4)]
    state0, tlist = GaussianState.random(4, rng=1), np.linspace(0.0, 3.0, 4)

    def run(**options):
        return mesolve(H, state0, tlist, c_ops, args=ARGS, options=options).final_state.covariance

    reference = run(atol=1e-12, max_step=2e-3)
    for atol in (1e-4, 1e-7, 1e-10):
        assert np.linalg.norm(run(atol=atol) - reference, 2) < np.sqrt(5) * atol


@pytest.mark.parametrize("rate", [1.0, 1e3])
def test_a_very_long_evolution_ends(rate):
    # the rounding errors of a long step must not make it be refused at any length
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    c_ops = [(u * rate**0.5, v * rate**0.5) for u, v in random_jumps(3)]
    state = mesolve([[H, lambda t: 1.0]], state0, [0.0, 1e10], c_ops).final_state
    assert close(state.covariance, steadystate(H, c_ops).covariance, 1e-8)


def test_piecewise_constant_protocol_is_exact():
    H0, H1 = random_hamiltonian(4), random_hamiltonian(4, seed=1)
    c_ops, tlist = as_pairs(random_jumps(4)), np.arange(5) * 0.3
    kick = lambda t: float(int(t / 0.3) % 2)  # noqa: E731
    state = GaussianState.random(4, rng=0)
    H = [[H0, lambda t: 1 - kick(t)], [H1, kick]]
    states = mesolve(H, state, tlist, c_ops, options={"atol": 1.0}).states
    for n in range(4):
        state = mesolve((H0, H1)[n % 2], state, [0.0, 0.3], c_ops).final_state
        assert close(states[n + 1].covariance, state.covariance, 1e-12)


def test_without_jumps_it_is_sesolve():
    H, state0, tlist = random_hamiltonian(3), GaussianState.random(3, rng=0), [0.0, 1.0, 2.0]
    for H_t in (H, [H, [random_hamiltonian(3, seed=1), np.cos]]):
        expected = sesolve(H_t, state0, tlist, e_ops=H).expect[0]
        for c_ops in (None, [], fermion_loss(1, 0.0)):
            assert np.array_equal(mesolve(H_t, state0, tlist, c_ops, e_ops=H).expect[0], expected)


# ---------- Steady state ----------
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_steady_state_matches_qutip(L):
    for seed in range(3):
        H = random_hamiltonian(L, seed)
        c_ops = as_pairs(random_jumps(L, number=1 + seed, seed=seed))
        rho = qt.steadystate(exact_hamiltonian(H), exact_jumps(c_ops, L))
        state = steadystate(H, c_ops)
        assert close(exact.gaussian_state(state.covariance).full(), rho.full(), 1e-11)
        # it does not change in time, and every state reaches it
        assert close(mesolve(H, state, [0, 1], c_ops).final_state.covariance, state.covariance)
        far = mesolve(H, GaussianState.random(L, rng=seed), [0, 1e4], c_ops).final_state
        assert close(far.covariance, state.covariance, 1e-11)


def test_steady_state_of_loss_and_gain_on_every_site():
    # with the same rates on all the sites and B = 0 it does not depend on H
    A = random_hamiltonian(5).A
    H = FermionicHamiltonian(A, np.zeros((5, 5)))
    state = steadystate(H, on_all_sites(fermion_loss, 0.6, 5) + on_all_sites(fermion_gain, 0.2, 5))
    assert close(state.G, 0.25 * np.eye(5))
    empty = steadystate(H, on_all_sites(fermion_loss, 0.3, 5))
    assert close(empty.G, 0) and empty.is_pure
    full = steadystate(H, on_all_sites(fermion_gain, 0.3, 5))
    assert close(full.G, np.eye(5)) and full.is_pure


def test_steady_state_where_the_eigenvectors_are_not_a_basis():
    # two sites with hopping, loss and gain only on the first: at the total rate 8 the eigenvalues of
    # X are all equal to -2, with only two eigenvectors
    H = XYChain(2, 1.0, 1.0, 0.0, pbc=False)
    c_ops, c = [fermion_loss(0, 7.9), fermion_gain(0, 0.1)], exact.fermion_ops(2)[0]
    rho = qt.steadystate(exact_hamiltonian(H), [7.9**0.5 * c, 0.1**0.5 * c.dag()])
    assert close(steadystate(H, c_ops).covariance, exact.covariance(rho, 2), 1e-12)


def test_steady_state_of_a_long_chain_with_slow_modes():
    # loss at the first site only: the rates are of order L^-3, and the state is the vacuum of c
    L = 100
    H = XYChain(L, 1.0, 1.0, 0.3, pbc=False)
    state = steadystate(H, fermion_loss(0, 1.0))
    assert close(state.G, 0, 1e-9)
    assert largest_singular_value(state) < 1 + 1e-14


def test_the_error_of_the_steady_state_is_not_larger_than_its_estimate():
    # B = 0 and the same rates on all the sites: G = gain / (loss + gain), exactly
    eps = np.finfo(float).eps
    for L in (5, 40):
        A = random_hamiltonian(L).A
        state = steadystate(
            FermionicHamiltonian(A, np.zeros((L, L))),
            on_all_sites(fermion_loss, 1e-6, L) + on_all_sites(fermion_gain, 3e-6, L),
        )
        norm_X, r = 2 * np.linalg.norm(A, 2), 2e-6
        assert np.linalg.norm(state.G - 0.75 * np.eye(L), 2) < eps * norm_X / r


def test_a_mode_slower_than_the_rounding_errors_is_refused():
    # two sites that are not coupled, the second with rates below the threshold: the steady state
    # is unique, but what is computed is n_1 = 0.53 in place of 2/3
    H = FermionicHamiltonian(np.diag([1.0, 0.5]), np.zeros((2, 2)))
    c_ops = [fermion_loss(0, 1.0), fermion_loss(1, 1e-16), fermion_gain(1, 2e-16)]
    with pytest.raises(ValueError, match="the steady state cannot be computed"):
        steadystate(H, c_ops)


def test_the_steady_state_is_valid_with_very_slow_modes():
    # independent modes in a random basis, only with losses, one of them at the rate 1e-11: the
    # steady state is the empty chain, and without the cut a singular value is larger than 1
    L, rng = 5, np.random.default_rng(0)
    for _ in range(4):
        O = np.linalg.qr(rng.normal(size=(L, L)) + 1j * rng.normal(size=(L, L)))[0]
        A = (O * np.linspace(0.5, 1.0, L)) @ O.conj().T
        H = FermionicHamiltonian((A + A.conj().T) / 2, np.zeros((L, L)))
        rates = [1e-11, 0.5, 0.6, 0.7, 0.8]
        c_ops = [(rate**0.5 * w.conj(), np.zeros(L)) for rate, w in zip(rates, O.T, strict=True)]
        with pytest.warns(RuntimeWarning, match="slowest mode"):
            state = steadystate(H, c_ops)
        assert largest_singular_value(state) < 1 + 1e-14
        assert close(state.G, 0, 1e-4)


def test_a_very_slow_mode_gives_a_warning():
    # two sites that are not coupled, one with rates of 1e-10
    H = FermionicHamiltonian(np.diag([1.0, 0.5]), np.zeros((2, 2)))
    c_ops = [fermion_loss(0, 1.0), fermion_loss(1, 1e-10), fermion_gain(1, 2e-10)]
    with pytest.warns(RuntimeWarning, match="slowest mode"):
        state = steadystate(H, c_ops)
    assert close(state.G, np.diag([0.0, 2 / 3]), 1e-5)


def test_the_steady_state_must_be_unique():
    L = 5
    uniform = XYChain(L, 1.0, 1.0, 0.3, pbc=False)
    middle = fermion_loss(2, 1.0)
    empty = FermionicHamiltonian(np.zeros((L, L)), np.zeros((L, L)))
    zero_mode = XYChain(L, 1.0, 0.0, 0.0, pbc=False)  # b_0 commutes with H
    only_a0 = [(np.eye(L)[2], np.eye(L)[2])]
    for H, c_ops in (
        (uniform, middle),
        (uniform, []),
        (empty, []),
        (empty, middle),
        (zero_mode, only_a0),
    ):
        with pytest.raises(ValueError, match="the steady state cannot be computed"):
            steadystate(H, c_ops)
    with pytest.raises(ValueError, match="the steady state cannot be computed"):
        steadystate(uniform)


# ---------- Raising of a spin ----------
@pytest.mark.parametrize("L", [1, 2, 4])
def test_spin_raising_at_the_ends_of_an_open_chain(L):
    H = XYChain(L, 1.0, 0.4, 0.3, pbc=False)
    H1 = XYChain(L, 0.0, 0.0, 1.0, pbc=False)
    spin = exact.site_ops(qt.sigmap(), L)
    c_ops = [spin_raising(0, 0.7), spin_raising(L - 1, 0.4), fermion_gain(0, 0.2)]
    jumps = [0.7**0.5 * spin[0], 0.4**0.5 * spin[-1], 0.2**0.5 * spin[0].dag()]
    state0, tlist = GaussianState.random(L, rng=2), [0.0, 0.5, 2.0]
    rho0 = exact.gaussian_state(state0.covariance)
    H_exact = [exact_hamiltonian(H), [exact_hamiltonian(H1), drive]]
    rhos = qt.mesolve(H_exact, rho0, tlist, jumps, args=ARGS, options=PRECISE).states
    options = {"atol": 1e-10}
    states = mesolve([H, [H1, drive]], state0, tlist, c_ops, args=ARGS, options=options).states
    for state, rho in zip(states, rhos, strict=True):
        assert close(exact.gaussian_state(state.covariance).full(), rho.full(), 1e-9)
    rho = qt.steadystate(exact_hamiltonian(H), jumps)
    assert close(steadystate(H, c_ops).covariance, exact.covariance(rho, L), 1e-11)


def test_the_advice_for_spin_raising_in_an_open_chain_that_couples_its_ends():
    H, state0, tlist = (
        LongRangeKitaevChain(4, J=1.0, h=0.3, alpha=1.5),
        GaussianState.random(4, rng=1),
        [0, 1.5],
    )
    with pytest.raises(ValueError, match="give fermion_loss in its place on the two end sites"):
        mesolve(H, state0, tlist, [spin_raising(0, 0.7), spin_raising(3, 0.4)])
    c_ops = [fermion_loss(0, 0.7), fermion_loss(3, 0.4)]
    spin = exact.site_ops(qt.sigmap(), 4)
    jumps = [0.7**0.5 * spin[0], 0.4**0.5 * spin[-1]]
    state = mesolve(H, state0, tlist, c_ops).final_state
    rho = exact_evolution(exact_hamiltonian(H), jumps, exact.gaussian_state(state0.covariance), 1.5)
    assert close(exact.gaussian_state(state.covariance).full(), rho.full(), 1e-10)
    rho = qt.steadystate(exact_hamiltonian(H), jumps)
    assert close(steadystate(H, c_ops).covariance, exact.covariance(rho, 4), 1e-10)


def test_spin_raising_elsewhere_is_refused():
    H, state0 = XYChain(4, 1.0, 0.0, 0.3, pbc=False), GaussianState.random(4, rng=0)
    chain = exact.fermions(XYChain(4, 1.0, 0.0, 0.3, pbc=True).even)
    for site in (1, 2):
        with pytest.raises(ValueError, match="mcsolve"):
            mesolve(H, state0, [0, 1], [spin_raising(site, 1.0)])
        with pytest.raises(ValueError, match="mcsolve"):
            steadystate(H, [spin_raising(site, 1.0)])
    with pytest.raises(ValueError, match="between 0 and 3"):
        mesolve(H, state0, [0, 1], [spin_raising(4, 1.0)])
    for H_t in (chain, [H, [chain, np.cos]], lambda t: chain):
        with pytest.raises(ValueError, match="periodic"):
            mesolve(H_t, state0, [0, 1], [spin_raising(0, 1.0)])
    with pytest.raises(ValueError, match="periodic"):
        steadystate(chain, [spin_raising(0, 1.0)])


def test_the_old_name_of_spin_raising_is_an_error():
    with pytest.raises(ImportError, match="spin_decay"):
        from freefermions.dynamics import spin_decay  # noqa: F401


# ---------- Wrong arguments ----------
OPERATORS = [fermion_loss, fermion_gain, spin_raising, dephasing]


@pytest.mark.parametrize("c_op", OPERATORS, ids=lambda c_op: c_op.__name__)
def test_wrong_site_and_rate(c_op):
    for rate in (-1.0, np.nan, np.inf, [1.0], 1j, "a"):
        with pytest.raises(ValueError, match="rate"):
            c_op(0, rate)
    with pytest.raises(ValueError, match="site"):
        c_op(-1, 1.0)
    for site in (0.0, 0.5, "0", True):
        with pytest.raises(TypeError, match="in the argument site is not an integer"):
            c_op(site, 1.0)
    # one call for all the sites
    name = c_op.__name__
    for arguments in (([0.1] * 4,), (np.ones(4),), ([0, 1], 0.1), (range(4), [0.1] * 4)):
        with pytest.raises(TypeError, match=rf"\[{name}\(j, 0\.1\) for j in range\(L\)\]"):
            c_op(*arguments)
    with pytest.raises(TypeError, match=rf"{name}\(\) missing 1 .* argument: 'rate'"):
        c_op(0)


@pytest.mark.parametrize("c_op", OPERATORS, ids=lambda c_op: c_op.__name__)
def test_one_operator_outside_the_chain_or_without_the_list(c_op):
    H, state0 = XYChain(3, 1.0, 0.4, 0.3), GaussianState.random(3, rng=0)

    def run(c_ops):
        return mcsolve(H, state0, [0, 1], c_ops, ntraj=2, seeds=0, options=KEEP).runs_states

    for one, other in zip(run(c_op(2, 0.7)), run([c_op(2, 0.7)]), strict=True):
        assert np.array_equal(one[-1].covariance, other[-1].covariance)
    with pytest.raises(ValueError, match=f"site 3 in the argument site of {c_op.__name__}"):
        run(c_op(3, 0.7))


def test_a_single_operator_does_not_need_a_list():
    for L in (1, 2, 3):
        H = XYChain(L, 1.0, 0.4, 0.3, pbc=False)
        state0, (u, v) = GaussianState.thermal(H, 0.5), random_jumps(L, number=1)[0]
        for single in (spin_raising(0, 0.7), (u, v), [u.tolist(), v.tolist()], np.array([u, v])):
            M = mesolve(H, state0, [0, 1], single).final_state.covariance
            expected = mesolve(H, state0, [0, 1], [single]).final_state.covariance
            assert np.array_equal(M, expected)
        two = [spin_raising(0, 0.7), spin_raising(L - 1, 0.7)]  # two operators, not a pair (u, v)
        state = mesolve(H, state0, [0, 1], two).final_state
        assert not close(state.covariance, mesolve(H, state0, [0, 1], two[:1]).states[1].covariance)


@pytest.mark.filterwarnings("error")
def test_jump_operators_in_single_precision():
    H, state0 = random_hamiltonian(2), GaussianState.random(2, rng=0)
    single = [np.array([0.1, 0.7], dtype=np.float32), np.array([0.3, 0.2j], dtype=np.complex64)]
    double = [w.astype(complex) for w in single]
    M, expected = (mesolve(H, state0, [0, 1], [c]).final_state.covariance for c in (single, double))
    assert np.array_equal(M, expected)


def test_a_list_of_lists_of_operators():
    H, state0 = random_hamiltonian(3), GaussianState.random(3, rng=0)
    loss, gain = on_all_sites(fermion_loss, 0.1, 3), on_all_sites(fermion_gain, 0.1, 3)
    for c_ops in ([loss, gain], [loss], [loss, gain, gain], (loss, spin_raising(0, 0.1))):
        for solve in (
            lambda c_ops: mesolve(H, state0, [0, 1], c_ops),
            lambda c_ops: mcsolve(H, state0, [0, 1], c_ops, ntraj=1),
            lambda c_ops: steadystate(H, c_ops),
        ):
            with pytest.raises(TypeError, match=r"c_ops holds a list of operators.*with \+"):
                solve(c_ops)


U2 = np.array([1.0, 2.0j])


@pytest.mark.parametrize(
    "c_ops, error",
    [
        ([(U2, np.zeros(3))], ValueError),
        ([(U2, 0.0)], ValueError),
        ([(U2, U2 * np.nan)], ValueError),
        ([(U2, ["a", "b"])], ValueError),
        ([(U2, U2 * 1e200)], ValueError),
        ((U2, np.zeros(3)), ValueError),  # one pair without the list
        ([U2], ValueError),
        ([(U2,)], TypeError),
        ([(U2, U2, U2)], TypeError),
        ([1.0], TypeError),
        (1.0, TypeError),
        ({"loss": 1.0}, TypeError),
    ],
)
def test_wrong_jump_operators(c_ops, error):
    H, state0 = random_hamiltonian(2), GaussianState.random(2, rng=0)
    with pytest.raises(error, match="c_ops"):
        mesolve(H, state0, [0.0, 1.0], c_ops)
    with pytest.raises(error, match="c_ops"):
        steadystate(H, c_ops)


def test_vectors_for_a_chain_of_another_length():
    H, state0 = random_hamiltonian(5), GaussianState.random(5, rng=0)
    with pytest.raises(ValueError, match=r"5 elements.*got shape \(3,\)"):
        mesolve(H, state0, [0.0, 1.0], [(np.ones(3), np.zeros(3))])


def test_wrong_states_and_hamiltonians():
    H, state0 = random_hamiltonian(2), GaussianState.random(2, rng=0)
    c_ops = on_all_sites(fermion_loss, 1.0, 2)
    with pytest.raises(TypeError, match="state0"):
        mesolve(H, H, [0.0, 1.0], c_ops)
    H3 = random_hamiltonian(3)
    for H_t in (H3, [H3, [H3, np.cos]]):
        with pytest.raises(ValueError, match="state0 and all the terms of H"):
            mesolve(H_t, state0, [0.0, 1.0], c_ops)
    with pytest.raises(TypeError, match="H must be"):
        steadystate([H], c_ops)
