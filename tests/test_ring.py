"""Periodic spin chains, with the Hamiltonians of both parity sectors, against exact diagonalization."""

import copy
import pickle

import exact
import numpy as np
import pytest
import qutip as qt

from freefermions import (
    FermionicHamiltonian,
    Floquet,
    GaussianState,
    GaussianSum,
    IsingChain,
    KitaevChain,
    PeriodicSpinChain,
    XYChain,
    expect,
    states,
    thermodynamics,
)
from freefermions.correlators import xx, zz
from freefermions.dynamics import (
    dephasing,
    fermion_gain,
    fermion_loss,
    mcsolve,
    mesolve,
    sesolve,
    spin_raising,
    ssesolve,
    steadystate,
)

# (Jx, Jy, h): Ising, XX and XY, with both signs, and without a field, where levels are degenerate
UNIFORM = [
    (1.0, 0.0, 0.6),
    (-1.0, 0.0, 0.6),
    (1.0, 0.0, 0.0),
    (1.0, 1.0, 0.3),
    (-1.0, -1.0, 0.3),
    (1.0, 1.0, 0.0),
    (1.0, 0.4, -0.8),
    (-1.0, 0.5, 1.4),
]


def random_couplings(L, seed):
    return tuple(np.random.default_rng(seed).normal(size=(3, L)))


def chain_and_spins(L, couplings):
    chain = XYChain(L, *couplings, pbc=True)
    return chain, exact.xy_hamiltonian(L, *couplings, pbc=True)


def parity_operator(L):
    return qt.tensor([qt.sigmaz()] * L)


def check_state(state, psi, L, atol=1e-10):
    """The state has the averages of two and of more fermions of the exact one."""
    XX, ZZ = exact.correlators(psi, L)
    assert np.allclose(state.covariance, exact.covariance(psi, L), rtol=0, atol=atol)
    assert np.allclose(xx(state), XX, rtol=0, atol=atol)
    assert np.allclose(zz(state), ZZ, rtol=0, atol=atol)


# ---------- The object and the models ----------
def test_the_periodic_chain_holds_the_two_sectors_of_the_models():
    J, Jy, h = random_couplings(5, 0)
    for model, args in ((XYChain, (J, Jy, h)), (IsingChain, (J, h)), (KitaevChain, (h, 1.5))):
        chain = model(5, *args, pbc=True)
        assert isinstance(chain, PeriodicSpinChain) and chain.L == 5
        for parity, H in enumerate((chain.even, chain.odd)):
            expected = model(5, *args, pbc=True, parity=parity)
            assert isinstance(expected, FermionicHamiltonian)
            assert np.array_equal(H.bdg_matrix, expected.bdg_matrix)
        opened = model(5, *args)
        assert isinstance(opened, FermionicHamiltonian)
        assert np.array_equal(opened.bdg_matrix, model(5, *args, pbc=False).bdg_matrix)
        assert not np.allclose(opened.A, chain.even.A)


def test_the_periodic_chain_is_read_only():
    chain = XYChain(4, 1.0, 0.3, 0.5, pbc=True)
    for name in ("even", "odd", "L"):
        with pytest.raises(AttributeError):
            setattr(chain, name, chain.odd)
    for same in (copy.deepcopy(chain), pickle.loads(pickle.dumps(chain))):
        assert np.array_equal(same.odd.A, chain.odd.A)
    assert repr(chain) == "PeriodicSpinChain(L=4)"


def test_the_names_of_a_single_hamiltonian_point_to_the_sectors():
    chain = XYChain(4, 1.0, 0.3, 0.5, pbc=True)
    for name in ("A", "bdg_matrix", "energies", "ground_state_energy", "bogoliubov_matrices"):
        assert hasattr(chain.even, name)
        with pytest.raises(AttributeError, match=rf"no {name}: .*H\.even .*sector_energies"):
            getattr(chain, name)
    with pytest.raises(AttributeError, match=r"no unknown$"):
        chain.unknown  # noqa: B018


def test_wrong_sectors_raise_an_error():
    H = XYChain(4, 1.0, 0.3, 0.5)
    with pytest.raises(TypeError, match="odd must be a FermionicHamiltonian, got ndarray"):
        PeriodicSpinChain(H, H.A)
    with pytest.raises(ValueError, match="the same number of sites, got 4 and 5"):
        PeriodicSpinChain(H, XYChain(5, 1.0, 0.3, 0.5))


def test_a_parity_without_periodic_boundaries_raises_an_error():
    for parity in (0, 1, True):
        for call in (
            lambda p: XYChain(4, 1.0, 0.0, 0.5, parity=p),
            lambda p: XYChain(4, 1.0, 0.0, 0.5, p),
            lambda p: IsingChain(4, 1.0, 0.5, parity=p),
            lambda p: IsingChain(4, 1.0, 0.5, False, p),
            lambda p: KitaevChain(4, 0.5, 1.5, parity=p, pbc=False),
        ):
            with pytest.raises(
                ValueError, match=r"parity .* give also pbc=True.* leave parity out"
            ):
                call(parity)


def test_the_boundaries_of_the_models_must_be_a_boolean():
    for call in (
        lambda: XYChain(4, 1.0, 0.0, 0.5, True, 0),  # the order of IsingChain
        lambda: XYChain(4, 1.0, 0.0, 0.5, pbc=None),
        lambda: KitaevChain(4, 0.5, 1.5, 1.0, True, 1),
        lambda: IsingChain(4, 1.0, 0.5, 0, True),  # the order of XYChain
    ):
        with pytest.raises(TypeError, match=r"^pbc must be True or False, got .* before parity"):
            call()


# ---------- Ground state ----------
@pytest.mark.parametrize("L", range(3, 9))
def test_ground_state(L):
    for couplings in (*UNIFORM, random_couplings(L, L)):
        chain, spins = chain_and_spins(L, couplings)
        levels = exact.levels_by_parity(spins, L)
        lowest = np.array([sector[0] for sector in levels])
        assert np.allclose(chain.sector_energies(), lowest, rtol=0, atol=1e-11)

        state = GaussianState.ground(chain)
        parity = int(lowest[1] < lowest[0] - 1e-9)  # the even one if they are equal
        assert np.isclose(state.parity_expectation, (-1) ** parity)
        assert np.isclose(expect(chain, state), min(lowest), rtol=0, atol=1e-11)
        for p in (0, 1):
            state = GaussianState.ground(chain, parity=p)
            assert np.isclose(state.parity_expectation, (-1) ** p)
            if levels[p][1] - levels[p][0] > 1e-6:
                check_state(state, exact.lowest_state_by_parity(spins, L, p), L)
            elif L < 7:  # one of the lowest states: no other has this energy
                rho = exact.gaussian_state(state.covariance)
                assert np.isclose(qt.expect(spins, rho), lowest[p], rtol=0, atol=1e-10)


def test_the_ground_state_of_a_periodic_chain_can_be_odd():
    chain = XYChain(10, 1.0, 1.0, 0.3, pbc=True)
    even, odd = chain.sector_energies()
    assert (round(even, 4), round(odd, 4)) == (-12.9107, -12.9443)
    state = GaussianState.ground(chain)
    assert round(expect(chain, state), 4) == -12.9443
    assert np.isclose(state.parity_expectation, -1)


def test_the_ground_state_is_even_if_the_two_sectors_have_the_same_energy():
    for L in (7, 60, 99, 200):
        for h in (0.0, 0.3, 0.5):
            for sign in (1, -1) if h == 0 or L % 2 == 0 else (1,):
                chain = IsingChain(L, 1.7 * sign, h, pbc=True)
                even, odd = chain.sector_energies()
                if L > 7 or h == 0:
                    assert np.isclose(even, odd, rtol=1e-14, atol=0)
                assert np.isclose(GaussianState.ground(chain).parity_expectation, 1)
    # an odd state that is lower by about the rounding errors, and by more
    H = IsingChain(8, 1.0, 0.0, pbc=True, parity=0)
    odd = IsingChain(8, 1.0, 0.0, pbc=True, parity=1)
    for change, parity in ((1e-15, 1), (1e-13, -1)):
        chain = PeriodicSpinChain(
            H, FermionicHamiltonian((1 + change) * odd.A, (1 + change) * odd.B)
        )
        assert np.isclose(GaussianState.ground(chain).parity_expectation, parity)


def test_the_long_range_periodic_kitaev_chain():
    L, h, alpha = 6, 0.4, 1.3
    chain = KitaevChain(L, h, alpha, J=-0.9, pbc=True)
    spins = exact.kitaev_cluster_hamiltonian(L, h, alpha, -0.9, pbc=True, kac_normalize=True)
    levels = exact.levels_by_parity(spins, L)
    assert np.allclose(chain.sector_energies(), [sector[0] for sector in levels], atol=1e-11)
    state = GaussianState.ground(chain)
    assert np.allclose(state.covariance, exact.covariance(exact.ground_state(spins)[1], L))
    energy = exact.thermodynamics(np.concatenate(levels), 0.7)[1]
    assert np.isclose(thermodynamics.internal_energy(chain, 0.7), energy)


# ---------- Finite temperature ----------
@pytest.mark.parametrize("L", range(3, 9))
def test_thermodynamics(L):
    for couplings in (*UNIFORM, random_couplings(L, 10 + L)):
        chain, spins = chain_and_spins(L, couplings)
        levels = np.concatenate(exact.levels_by_parity(spins, L))
        for beta in (0.0, 0.3, 4.0, np.inf):
            log_z, energy, entropy, heat = exact.thermodynamics(levels, beta)
            assert np.isclose(thermodynamics.log_partition_function(chain, beta), log_z)
            assert np.isclose(thermodynamics.internal_energy(chain, beta), energy, atol=1e-10)
            assert np.isclose(thermodynamics.entropy(chain, beta), entropy, atol=1e-10)
            assert np.isclose(thermodynamics.specific_heat(chain, beta), heat, atol=1e-10)
            free = -np.inf if beta == 0 else energy - entropy / beta
            assert np.isclose(thermodynamics.free_energy(chain, beta), free)


@pytest.mark.parametrize("L", [3, 6])
def test_thermal_state_and_its_quench(L):
    for couplings in ((-1.0, 0.0, 0.6), (1.0, 1.0, 0.0), random_couplings(L, 20 + L)):
        chain, spins = chain_and_spins(L, couplings)
        rho = exact.thermal_state(spins, 0.8)
        state = GaussianSum.thermal(chain, 0.8)
        check_state(state, rho, L)
        assert np.array_equal(GaussianSum.thermal(chain, beta=0.8).covariance, state.covariance)
        energy = thermodynamics.internal_energy(chain, 0.8)
        assert np.isclose(expect(chain, state), energy, rtol=0, atol=1e-11)

        after, spins = chain_and_spins(L, random_couplings(L, 30 + L))
        U = (-1.3j * spins).expm()
        later, rho = state.evolve(after, 1.3), U * rho * U.dag()
        check_state(later, rho, L)
        assert np.isclose(expect(after, later), qt.expect(spins, rho), rtol=0, atol=1e-10)


# ---------- Dynamics ----------
@pytest.mark.parametrize("parity", [0, 1])
@pytest.mark.parametrize("L", range(3, 9))
def test_quench(L, parity):
    t = 1.7
    for before, after in (
        ((1.0, 0.0, 1.5), (-1.0, 0.0, 0.4)),
        (random_couplings(L, 40 + L), (-1.0, -1.0, 0.3)),
        (random_couplings(L, 50 + L), random_couplings(L, 60 + L)),
    ):
        chain0, spins0 = chain_and_spins(L, before)
        chain1, spins1 = chain_and_spins(L, after)
        psi = exact.evolve(spins1, exact.lowest_state_by_parity(spins0, L, parity), t)
        state = GaussianState.ground(chain0, parity)
        later = state.evolve(chain1, t)
        check_state(later, psi, L)
        for solved in (sesolve(chain1, state, [0, t]), sesolve([chain1], state, [0, t])):
            assert np.allclose(solved.final_state.covariance, later.covariance, atol=1e-11)
        assert np.isclose(expect(chain1, later), qt.expect(spins1, psi), rtol=0, atol=1e-10)


@pytest.mark.parametrize("parity", [0, 1])
def test_driven_periodic_chain(parity):
    L, tlist = 5, [0.0, 0.8, 2.0]
    chain0, spins0 = chain_and_spins(L, random_couplings(L, 1))
    chain1, spins1 = chain_and_spins(L, random_couplings(L, 2))

    def f(t, w):
        return np.sin(w * t)

    def H(t, w):
        return PeriodicSpinChain(
            *(
                FermionicHamiltonian(a.A + f(t, w) * b.A, a.B + f(t, w) * b.B)
                for a, b in ((chain0.even, chain1.even), (chain0.odd, chain1.odd))
            )
        )

    args = {"w": 3.0}
    psi0 = exact.lowest_state_by_parity(spins0, L, parity)
    exactly = qt.sesolve(
        [spins0, [spins1, f]], psi0, tlist, args=args, options={"atol": 1e-10, "rtol": 1e-10}
    )
    state0 = GaussianState.ground(chain0, parity)
    e_ops = [chain0, chain1, lambda t, state: expect(chain0, state)]
    for form in ([chain0, [chain1, f]], H):
        result = sesolve(
            form, state0, tlist, e_ops=e_ops, args=args, options={"store_states": True}
        )
        for state, psi in zip(result.states, exactly.states, strict=True):
            check_state(state, psi, L, atol=1e-6)
        for values, spins in zip(result.expect, (spins0, spins1, spins0), strict=True):
            assert np.allclose(values, qt.expect(spins, exactly.states), rtol=0, atol=1e-5)


@pytest.mark.parametrize("parity", [0, 1])
def test_floquet(parity):
    chain, other = (XYChain(5, *random_couplings(5, seed), pbc=True) for seed in (4, 5))
    T, state = 1.1, GaussianState.ground(chain, parity)

    def f(t):
        return np.cos(2 * np.pi * t / T)

    sector, driven = ((chain.even, other.even), (chain.odd, other.odd))[parity]
    for H, H_sector in ((chain, sector), ([chain, [other, f]], [sector, [driven, f]])):
        floquet = Floquet(H, T)
        assert floquet.L == 5
        later = floquet.evolve(state, 3)
        expected = sesolve(H_sector, state, [0.0, 3 * T], options={"atol": 1e-9}).final_state
        assert np.allclose(later.covariance, expected.covariance, rtol=0, atol=1e-5)
        same = pickle.loads(pickle.dumps(floquet)).evolve(state, 3)
        assert np.array_equal(same.covariance, later.covariance)
        for use in (
            lambda drive: drive.quasienergies,
            lambda drive: drive.propagator,
            lambda drive: drive.mode_state([0]),
        ):
            with pytest.raises(ValueError, match=r"H\.even or H\.odd"):
                use(floquet)
    assert np.array_equal(
        Floquet(chain, T).evolve(state, 3).covariance,
        Floquet(sector, T).evolve(state, 3).covariance,
    )


def test_floquet_computes_only_the_sector_that_is_used():
    chain, calls = XYChain(4, 1.0, 0.3, 0.4, pbc=True), []

    def H(t):
        calls.append(t)
        return chain

    floquet = Floquet(H, 1.0)
    before = len(calls)
    floquet.evolve(GaussianState.ground(chain, 1), 2)
    once = len(calls)
    assert before < 10 < once
    floquet.evolve(GaussianState.ground(chain, 1), 5)
    assert len(calls) == once


@pytest.mark.parametrize("parity", [0, 1])
def test_dephasing_of_a_periodic_chain(parity):
    L, tlist = 4, [0.0, 0.5, 1.5]
    chain, spins = chain_and_spins(L, random_couplings(L, 3))
    chain0, spins0 = chain_and_spins(L, (1.0, 0.2, 1.3))
    rates = [0.8, 0.0, 0.3, 0.5]
    n = [c.dag() * c for c in exact.fermion_ops(L)]
    rho0 = qt.ket2dm(exact.lowest_state_by_parity(spins0, L, parity))
    jumps = [np.sqrt(g) * n_j for g, n_j in zip(rates, n, strict=True)]
    exactly = qt.mesolve(spins, rho0, tlist, jumps, e_ops=[spins, spins0]).expect
    state0 = GaussianState.ground(chain0, parity)
    ops = [dephasing(j, g) for j, g in enumerate(rates)]
    sector, sector0 = ((chain.even, chain0.even), (chain.odd, chain0.odd))[parity]
    for solver in (mcsolve, ssesolve):
        result = solver(chain, state0, tlist, ops, e_ops=[chain, chain0], ntraj=300, seeds=1)
        for values, errors, expected in zip(
            result.expect, result.standard_error, exactly, strict=True
        ):
            assert np.all(np.abs(values - expected) < 4 * errors + 0.002)
        same = solver(sector, state0, tlist, ops, e_ops=[chain], ntraj=300, seeds=1)
        assert np.array_equal(same.expect[0], result.expect[0])
        for H, H_sector in (
            ([chain, [chain0, np.cos]], [sector, [sector0, np.cos]]),
            (lambda t: chain if t < 0.2 else chain0, lambda t: sector if t < 0.2 else sector0),
        ):
            driven, same = (
                solver(form, state0, [0, 0.2, 0.5], ops, e_ops=[chain], ntraj=2, seeds=0)
                for form in (H, H_sector)
            )
            assert np.array_equal(driven.expect[0], same.expect[0])


# ---------- Errors ----------
PERIODIC = IsingChain(4, 1.0, 0.5, pbc=True)
EVOLUTIONS = {
    "evolve": lambda H, state: state.evolve(H, 1.0),
    "expect": lambda H, state: expect(H, state),
    "sesolve": lambda H, state: sesolve(H, state, [0, 1]),
    "function": lambda H, state: sesolve(lambda t: H, state, [0, 1]),
    "e_ops": lambda H, state: sesolve(H.even, state, [0, 1], e_ops=H),
    "mcsolve": lambda H, state: mcsolve(H, state, [0, 1], dephasing(0, 1.0), ntraj=1),
    "ssesolve": lambda H, state: ssesolve(H, state, [0, 1], dephasing(0, 1.0), ntraj=1),
    "Floquet": lambda H, state: Floquet(H, 1.0).evolve(state, 1),
}


@pytest.mark.parametrize("evolution", EVOLUTIONS.values(), ids=EVOLUTIONS.keys())
def test_a_state_without_definite_parity_raises_an_error(evolution):
    for beta in (1.0, 12.0):  # the second one is not pure by 7e-7
        mixed = GaussianState.thermal(PERIODIC.even, beta)
        with pytest.raises(ValueError, match=r"no definite parity.*GaussianSum.*H\.even or"):
            evolution(PERIODIC, mixed)
    with pytest.raises(ValueError, match="the same number of sites"):
        evolution(PERIODIC, GaussianState.random(5, rng=0))


def test_the_parity_of_a_state_after_many_evolutions():
    chain = XYChain(100, 1.0, 0.3, 0.5, pbc=True)
    state = GaussianState.ground(chain, 1)
    for _ in range(300):
        state = state.evolve(chain, 0.7)
    assert np.isclose(expect(chain, state), chain.sector_energies()[1])


def test_the_parity_of_a_state_is_computed_once_for_many_evolutions(monkeypatch):
    calls, parity = [], states._definite_parity
    pfaffian = states.pfaffian
    monkeypatch.setattr(states, "pfaffian", lambda M: calls.append(1) or pfaffian(M))
    state, floquet = GaussianState.ground(PERIODIC, 1), Floquet([PERIODIC, [PERIODIC, np.cos]], 1.0)
    for n in range(5):
        state = floquet.evolve(state, n).evolve(PERIODIC, 0.3)
        assert np.isclose(expect(PERIODIC, state), expect(PERIODIC.odd, state))
    assert parity(state) == 1 and len(calls) == 1


def test_periodic_chains_and_single_sectors_together_raise_an_error():
    field, state = IsingChain(4, 0.0, 1.0), GaussianState.ground(PERIODIC)

    def changes(t):
        return PERIODIC if t < 0.5 else field

    for H in ([PERIODIC, [field, np.cos]], [field, [PERIODIC, np.cos]], [PERIODIC, field], changes):
        for solve in (
            lambda H: sesolve(H, state, [0, 1]),
            lambda H: mcsolve(H, state, [0, 1], ntraj=1),
            lambda H: ssesolve(H, state, [0, 1], ntraj=1),
            lambda H: Floquet(H, 1.0).evolve(state, 1),
        ):
            with pytest.raises(ValueError, match=r"open chains or single sectors .*pbc=True"):
                solve(H)
    with pytest.raises(ValueError, match=r"all the terms with pbc=True"):
        Floquet([PERIODIC, [field, np.cos]], 1.0)


def test_a_periodic_chain_is_refused_where_the_parity_changes():
    state, tlist = GaussianState.ground(PERIODIC), [0, 1]
    loss, gain = [fermion_loss(j, 0.1) for j in range(4)], fermion_gain(0, 0.1)
    message = r"changes the parity.*physical fermions.*H\.even or H\.odd"
    for H in (PERIODIC, [PERIODIC, [PERIODIC, np.cos]], lambda t: PERIODIC):
        for solve in (
            lambda H: mesolve(H, state, tlist, loss),
            lambda H: mcsolve(H, state, tlist, [*loss, dephasing(0, 1.0)], ntraj=1),
            lambda H: mcsolve(H, state, tlist, gain, ntraj=1),
            lambda H: mcsolve(H, state, tlist, spin_raising(0, 1.0), ntraj=1),
        ):
            with pytest.raises(ValueError, match=message):
                solve(H)
    for solve in (
        lambda: steadystate(PERIODIC, loss),
        lambda: mesolve(PERIODIC.even, state, tlist, loss, e_ops=[PERIODIC]),
        lambda: mcsolve(PERIODIC.even, state, tlist, loss, e_ops=[PERIODIC], ntraj=1),
    ):
        with pytest.raises(ValueError, match=message):
            solve()
    # a closed chain of fermions
    assert mesolve(PERIODIC.odd, state, tlist, loss).final_state.L == 4


def test_the_solver_for_a_periodic_chain_where_the_parity_is_conserved():
    state, tlist = GaussianState.ground(PERIODIC), [0, 1]
    for c_ops, solver in ((None, "sesolve"), ([], "sesolve"), ([dephasing(0, 1.0)], "mcsolve")):
        for solve in (
            lambda c_ops: mesolve(PERIODIC, state, tlist, c_ops),
            lambda c_ops: mesolve(lambda t: PERIODIC, state, tlist, c_ops),
            lambda c_ops: steadystate(PERIODIC, c_ops),
        ):
            with pytest.raises(ValueError, match=rf" {solver}, which") as e:
                solve(c_ops)
            assert "H.even" not in str(e.value)


def test_the_thermal_state_of_a_periodic_chain_is_a_sum():
    with pytest.raises(TypeError, match=r"use GaussianSum\.thermal\(H, beta\)"):
        GaussianState.thermal(PERIODIC, 1.0)
    H = IsingChain(4, 1.0, 0.5)
    for wrong in (H, (PERIODIC.even, PERIODIC.odd), 1.0):
        with pytest.raises(TypeError, match=r"needs a PeriodicSpinChain.* GaussianState\.thermal"):
            GaussianSum.thermal(wrong, 1.0)
    with pytest.raises(ValueError, match="one for each parity of the chain"):
        expect(
            IsingChain(3, 1.0, 0.5, pbc=True), GaussianSum.thermal(PERIODIC, 1.0).ptrace([0, 1, 2])
        )


def test_the_two_hamiltonians_of_a_periodic_chain_in_a_tuple_raise_an_error():
    pair, state = (PERIODIC.even, PERIODIC.odd), GaussianState.ground(PERIODIC)
    for call in (
        lambda H: thermodynamics.free_energy(H, 1.0),
        lambda H: GaussianState.ground(H),
        lambda H: state.evolve(H, 1.0),
        lambda H: expect(H, state),
    ):
        with pytest.raises(TypeError, match=r"got tuple: .* give PeriodicSpinChain\(even, odd\)"):
            call(pair)
    for solve in (
        lambda H: sesolve(H, state, [0, 1]),
        lambda H: mesolve(H, state, [0, 1]),
        lambda H: mcsolve(H, state, [0, 1], ntraj=1),
        lambda H: ssesolve(H, state, [0, 1], ntraj=1),
        lambda H: Floquet(H, 1.0),
    ):
        with pytest.raises(TypeError, match=r"PeriodicSpinChain\(even, odd\), .* list \[H0, H1\]"):
            solve(pair)
    both = FermionicHamiltonian(PERIODIC.even.A + PERIODIC.odd.A, PERIODIC.even.B + PERIODIC.odd.B)
    summed = sesolve(list(pair), state, [0, 1]).final_state  # a list is a sum
    assert np.allclose(summed.covariance, state.evolve(both, 1).covariance, rtol=0, atol=1e-12)
