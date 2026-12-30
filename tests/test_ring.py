"""Rings of spins, with the Hamiltonians of both parity sectors, against exact diagonalization."""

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
    RingHamiltonian,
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
    spin_decay,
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


def ring_and_spins(L, couplings):
    ring = XYChain(L, *couplings, pbc=True)
    return ring, exact.xy_hamiltonian(L, *couplings, pbc=True)


def parity_operator(L):
    return qt.tensor([qt.sigmaz()] * L)


def check_state(state, psi, L, atol=1e-10):
    """The state has the averages of two and of more fermions of the exact one."""
    XX, ZZ = exact.correlators(psi, L)
    assert np.allclose(state.covariance, exact.covariance(psi, L), rtol=0, atol=atol)
    assert np.allclose(xx(state), XX, rtol=0, atol=atol)
    assert np.allclose(zz(state), ZZ, rtol=0, atol=atol)


# ---------- The object and the models ----------
def test_the_ring_holds_the_two_sectors_of_the_models():
    J, Jy, h = random_couplings(5, 0)
    for model, args in ((XYChain, (J, Jy, h)), (IsingChain, (J, h)), (KitaevChain, (h, 1.5))):
        ring = model(5, *args, pbc=True)
        assert isinstance(ring, RingHamiltonian) and ring.L == 5
        for parity, H in enumerate((ring.even, ring.odd)):
            expected = model(5, *args, pbc=True, parity=parity)
            assert isinstance(expected, FermionicHamiltonian)
            assert np.array_equal(H.bdg_matrix, expected.bdg_matrix)
        opened = model(5, *args)
        assert isinstance(opened, FermionicHamiltonian)
        assert np.array_equal(opened.bdg_matrix, model(5, *args, pbc=False).bdg_matrix)
        assert not np.allclose(opened.A, ring.even.A)


def test_the_ring_is_read_only():
    ring = XYChain(4, 1.0, 0.3, 0.5, pbc=True)
    for name in ("even", "odd", "L"):
        with pytest.raises(AttributeError):
            setattr(ring, name, ring.odd)
    for same in (copy.deepcopy(ring), pickle.loads(pickle.dumps(ring))):
        assert np.array_equal(same.odd.A, ring.odd.A)
    assert repr(ring) == "RingHamiltonian(L=4)"


def test_the_names_of_a_single_hamiltonian_point_to_the_sectors():
    ring = XYChain(4, 1.0, 0.3, 0.5, pbc=True)
    for name in ("A", "bdg_matrix", "energies", "ground_state_energy", "bogoliubov_matrices"):
        assert hasattr(ring.even, name)
        with pytest.raises(AttributeError, match=rf"no {name}: .*ring\.even .*sector_energies"):
            getattr(ring, name)
    with pytest.raises(AttributeError, match=r"no unknown$"):
        ring.unknown  # noqa: B018


def test_wrong_sectors_raise_an_error():
    H = XYChain(4, 1.0, 0.3, 0.5)
    with pytest.raises(TypeError, match="odd must be a FermionicHamiltonian, got ndarray"):
        RingHamiltonian(H, H.A)
    with pytest.raises(ValueError, match="the same number of sites, got 4 and 5"):
        RingHamiltonian(H, XYChain(5, 1.0, 0.3, 0.5))


def test_a_parity_without_a_ring_raises_an_error():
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
        ring, spins = ring_and_spins(L, couplings)
        levels = exact.levels_by_parity(spins, L)
        lowest = np.array([sector[0] for sector in levels])
        assert np.allclose(ring.sector_energies(), lowest, rtol=0, atol=1e-11)

        state = GaussianState.ground(ring)
        parity = int(lowest[1] < lowest[0] - 1e-9)  # the even one if they are equal
        assert np.isclose(state.parity_expectation, (-1) ** parity)
        assert np.isclose(expect(ring, state), min(lowest), rtol=0, atol=1e-11)
        for p in (0, 1):
            state = GaussianState.ground(ring, parity=p)
            assert np.isclose(state.parity_expectation, (-1) ** p)
            if levels[p][1] - levels[p][0] > 1e-6:
                check_state(state, exact.lowest_state_by_parity(spins, L, p), L)
            elif L < 7:  # one of the lowest states: no other has this energy
                rho = exact.gaussian_state(state.covariance)
                assert np.isclose(qt.expect(spins, rho), lowest[p], rtol=0, atol=1e-10)


def test_the_ground_state_of_a_ring_can_be_odd():
    ring = XYChain(10, 1.0, 1.0, 0.3, pbc=True)
    even, odd = ring.sector_energies()
    assert (round(even, 4), round(odd, 4)) == (-12.9107, -12.9443)
    state = GaussianState.ground(ring)
    assert round(expect(ring, state), 4) == -12.9443
    assert np.isclose(state.parity_expectation, -1)


def test_the_ground_state_is_even_if_the_two_sectors_have_the_same_energy():
    for L in (7, 60, 99, 200):
        for h in (0.0, 0.3, 0.5):
            for sign in (1, -1) if h == 0 or L % 2 == 0 else (1,):
                ring = IsingChain(L, 1.7 * sign, h, pbc=True)
                even, odd = ring.sector_energies()
                if L > 7 or h == 0:
                    assert np.isclose(even, odd, rtol=1e-14, atol=0)
                assert np.isclose(GaussianState.ground(ring).parity_expectation, 1)
    # an odd state that is lower by about the rounding errors, and by more
    H = IsingChain(8, 1.0, 0.0, pbc=True, parity=0)
    odd = IsingChain(8, 1.0, 0.0, pbc=True, parity=1)
    for change, parity in ((1e-15, 1), (1e-13, -1)):
        ring = RingHamiltonian(H, FermionicHamiltonian((1 + change) * odd.A, (1 + change) * odd.B))
        assert np.isclose(GaussianState.ground(ring).parity_expectation, parity)


def test_the_long_range_kitaev_ring():
    L, h, alpha = 6, 0.4, 1.3
    ring = KitaevChain(L, h, alpha, J=-0.9, pbc=True)
    spins = exact.kitaev_cluster_hamiltonian(L, h, alpha, -0.9, pbc=True, kac_normalize=True)
    levels = exact.levels_by_parity(spins, L)
    assert np.allclose(ring.sector_energies(), [sector[0] for sector in levels], atol=1e-11)
    state = GaussianState.ground(ring)
    assert np.allclose(state.covariance, exact.covariance(exact.ground_state(spins)[1], L))
    energy = exact.thermodynamics(np.concatenate(levels), 0.7)[1]
    assert np.isclose(thermodynamics.internal_energy(ring, 0.7), energy)


# ---------- Finite temperature ----------
@pytest.mark.parametrize("L", range(3, 9))
def test_thermodynamics(L):
    for couplings in (*UNIFORM, random_couplings(L, 10 + L)):
        ring, spins = ring_and_spins(L, couplings)
        levels = np.concatenate(exact.levels_by_parity(spins, L))
        for beta in (0.0, 0.3, 4.0, np.inf):
            log_z, energy, entropy, heat = exact.thermodynamics(levels, beta)
            assert np.isclose(thermodynamics.log_partition_function(ring, beta), log_z)
            assert np.isclose(thermodynamics.internal_energy(ring, beta), energy, atol=1e-10)
            assert np.isclose(thermodynamics.entropy(ring, beta), entropy, atol=1e-10)
            assert np.isclose(thermodynamics.specific_heat(ring, beta), heat, atol=1e-10)
            free = -np.inf if beta == 0 else energy - entropy / beta
            assert np.isclose(thermodynamics.free_energy(ring, beta), free)


@pytest.mark.parametrize("L", [3, 6])
def test_thermal_state_and_its_quench(L):
    for couplings in ((-1.0, 0.0, 0.6), (1.0, 1.0, 0.0), random_couplings(L, 20 + L)):
        ring, spins = ring_and_spins(L, couplings)
        rho = exact.thermal_state(spins, 0.8)
        state = GaussianSum.thermal(ring, 0.8)
        check_state(state, rho, L)
        assert np.array_equal(GaussianSum.thermal(ring, beta=0.8).covariance, state.covariance)
        energy = thermodynamics.internal_energy(ring, 0.8)
        assert np.isclose(expect(ring, state), energy, rtol=0, atol=1e-11)

        after, spins = ring_and_spins(L, random_couplings(L, 30 + L))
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
        ring0, spins0 = ring_and_spins(L, before)
        ring1, spins1 = ring_and_spins(L, after)
        psi = exact.evolve(spins1, exact.lowest_state_by_parity(spins0, L, parity), t)
        state = GaussianState.ground(ring0, parity)
        later = state.evolve(ring1, t)
        check_state(later, psi, L)
        for solved in (sesolve(ring1, state, [0, t]), sesolve([ring1], state, [0, t])):
            assert np.allclose(solved.final_state.covariance, later.covariance, atol=1e-11)
        assert np.isclose(expect(ring1, later), qt.expect(spins1, psi), rtol=0, atol=1e-10)


@pytest.mark.parametrize("parity", [0, 1])
def test_driven_ring(parity):
    L, tlist = 5, [0.0, 0.8, 2.0]
    ring0, spins0 = ring_and_spins(L, random_couplings(L, 1))
    ring1, spins1 = ring_and_spins(L, random_couplings(L, 2))

    def f(t, w):
        return np.sin(w * t)

    def H(t, w):
        return RingHamiltonian(
            *(
                FermionicHamiltonian(a.A + f(t, w) * b.A, a.B + f(t, w) * b.B)
                for a, b in ((ring0.even, ring1.even), (ring0.odd, ring1.odd))
            )
        )

    args = {"w": 3.0}
    psi0 = exact.lowest_state_by_parity(spins0, L, parity)
    exactly = qt.sesolve(
        [spins0, [spins1, f]], psi0, tlist, args=args, options={"atol": 1e-10, "rtol": 1e-10}
    )
    state0 = GaussianState.ground(ring0, parity)
    e_ops = [ring0, ring1, lambda t, state: expect(ring0, state)]
    for form in ([ring0, [ring1, f]], H):
        result = sesolve(
            form, state0, tlist, e_ops=e_ops, args=args, options={"store_states": True}
        )
        for state, psi in zip(result.states, exactly.states, strict=True):
            check_state(state, psi, L, atol=1e-6)
        for values, spins in zip(result.expect, (spins0, spins1, spins0), strict=True):
            assert np.allclose(values, qt.expect(spins, exactly.states), rtol=0, atol=1e-5)


@pytest.mark.parametrize("parity", [0, 1])
def test_floquet(parity):
    ring, other = (XYChain(5, *random_couplings(5, seed), pbc=True) for seed in (4, 5))
    T, state = 1.1, GaussianState.ground(ring, parity)

    def f(t):
        return np.cos(2 * np.pi * t / T)

    sector, driven = ((ring.even, other.even), (ring.odd, other.odd))[parity]
    for H, H_sector in ((ring, sector), ([ring, [other, f]], [sector, [driven, f]])):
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
            with pytest.raises(ValueError, match=r"ring\.even or ring\.odd"):
                use(floquet)
    assert np.array_equal(
        Floquet(ring, T).evolve(state, 3).covariance, Floquet(sector, T).evolve(state, 3).covariance
    )


def test_floquet_computes_only_the_sector_that_is_used():
    ring, calls = XYChain(4, 1.0, 0.3, 0.4, pbc=True), []

    def H(t):
        calls.append(t)
        return ring

    floquet = Floquet(H, 1.0)
    before = len(calls)
    floquet.evolve(GaussianState.ground(ring, 1), 2)
    once = len(calls)
    assert before < 10 < once
    floquet.evolve(GaussianState.ground(ring, 1), 5)
    assert len(calls) == once


@pytest.mark.parametrize("parity", [0, 1])
def test_dephasing_of_a_ring(parity):
    L, tlist = 4, [0.0, 0.5, 1.5]
    ring, spins = ring_and_spins(L, random_couplings(L, 3))
    ring0, spins0 = ring_and_spins(L, (1.0, 0.2, 1.3))
    rates = [0.8, 0.0, 0.3, 0.5]
    n = [c.dag() * c for c in exact.fermion_ops(L)]
    rho0 = qt.ket2dm(exact.lowest_state_by_parity(spins0, L, parity))
    jumps = [np.sqrt(g) * n_j for g, n_j in zip(rates, n, strict=True)]
    exactly = qt.mesolve(spins, rho0, tlist, jumps, e_ops=[spins, spins0]).expect
    state0 = GaussianState.ground(ring0, parity)
    ops = [dephasing(j, g) for j, g in enumerate(rates)]
    sector, sector0 = ((ring.even, ring0.even), (ring.odd, ring0.odd))[parity]
    for solver in (mcsolve, ssesolve):
        result = solver(ring, state0, tlist, ops, e_ops=[ring, ring0], ntraj=300, seeds=1)
        for values, errors, expected in zip(
            result.expect, result.standard_error, exactly, strict=True
        ):
            assert np.all(np.abs(values - expected) < 4 * errors + 0.002)
        same = solver(sector, state0, tlist, ops, e_ops=[ring], ntraj=300, seeds=1)
        assert np.array_equal(same.expect[0], result.expect[0])
        for H, H_sector in (
            ([ring, [ring0, np.cos]], [sector, [sector0, np.cos]]),
            (lambda t: ring if t < 0.2 else ring0, lambda t: sector if t < 0.2 else sector0),
        ):
            driven, same = (
                solver(form, state0, [0, 0.2, 0.5], ops, e_ops=[ring], ntraj=2, seeds=0)
                for form in (H, H_sector)
            )
            assert np.array_equal(driven.expect[0], same.expect[0])


# ---------- Errors ----------
RING = IsingChain(4, 1.0, 0.5, pbc=True)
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
        mixed = GaussianState.thermal(RING.even, beta)
        with pytest.raises(ValueError, match=r"no definite parity.*GaussianSum.*ring\.even or"):
            evolution(RING, mixed)
    with pytest.raises(ValueError, match="the same number of sites"):
        evolution(RING, GaussianState.random(5, rng=0))


def test_the_parity_of_a_state_after_many_evolutions():
    ring = XYChain(100, 1.0, 0.3, 0.5, pbc=True)
    state = GaussianState.ground(ring, 1)
    for _ in range(300):
        state = state.evolve(ring, 0.7)
    assert np.isclose(expect(ring, state), ring.sector_energies()[1])


def test_the_parity_of_a_state_is_computed_once_for_many_evolutions(monkeypatch):
    calls, parity = [], states._definite_parity
    pfaffian = states.pfaffian
    monkeypatch.setattr(states, "pfaffian", lambda M: calls.append(1) or pfaffian(M))
    state, floquet = GaussianState.ground(RING, 1), Floquet([RING, [RING, np.cos]], 1.0)
    for n in range(5):
        state = floquet.evolve(state, n).evolve(RING, 0.3)
        assert np.isclose(expect(RING, state), expect(RING.odd, state))
    assert parity(state) == 1 and len(calls) == 1


def test_rings_and_single_sectors_together_raise_an_error():
    field, state = IsingChain(4, 0.0, 1.0), GaussianState.ground(RING)

    def changes(t):
        return RING if t < 0.5 else field

    for H in ([RING, [field, np.cos]], [field, [RING, np.cos]], [RING, field], changes):
        for solve in (
            lambda H: sesolve(H, state, [0, 1]),
            lambda H: mcsolve(H, state, [0, 1], ntraj=1),
            lambda H: ssesolve(H, state, [0, 1], ntraj=1),
            lambda H: Floquet(H, 1.0).evolve(state, 1),
        ):
            with pytest.raises(ValueError, match=r"open chains or single sectors .*pbc=True"):
                solve(H)
    with pytest.raises(ValueError, match=r"all the terms with pbc=True"):
        Floquet([RING, [field, np.cos]], 1.0)


def test_a_ring_is_refused_where_the_parity_changes():
    state, tlist = GaussianState.ground(RING), [0, 1]
    loss, gain = fermion_loss([0.1] * 4), fermion_gain([0.1] * 4)
    message = r"changes the parity.*physical fermions.*ring\.even or ring\.odd"
    for H in (RING, [RING, [RING, np.cos]], lambda t: RING):
        for solve in (
            lambda H: mesolve(H, state, tlist, loss),
            lambda H: mcsolve(H, state, tlist, [*loss, dephasing(0, 1.0)], ntraj=1),
            lambda H: mcsolve(H, state, tlist, gain, ntraj=1),
            lambda H: mcsolve(H, state, tlist, spin_decay(0, 1.0), ntraj=1),
        ):
            with pytest.raises(ValueError, match=message):
                solve(H)
    for solve in (
        lambda: steadystate(RING, loss),
        lambda: mesolve(RING.even, state, tlist, loss, e_ops=[RING]),
        lambda: mcsolve(RING.even, state, tlist, loss, e_ops=[RING], ntraj=1),
    ):
        with pytest.raises(ValueError, match=message):
            solve()
    assert mesolve(RING.odd, state, tlist, loss).final_state.L == 4  # a ring of fermions


def test_the_solver_for_a_ring_where_the_parity_is_conserved():
    state, tlist = GaussianState.ground(RING), [0, 1]
    for c_ops, solver in ((None, "sesolve"), ([], "sesolve"), ([dephasing(0, 1.0)], "mcsolve")):
        for solve in (
            lambda c_ops: mesolve(RING, state, tlist, c_ops),
            lambda c_ops: mesolve(lambda t: RING, state, tlist, c_ops),
            lambda c_ops: steadystate(RING, c_ops),
        ):
            with pytest.raises(ValueError, match=rf" {solver}, which") as e:
                solve(c_ops)
            assert "ring.even" not in str(e.value)


def test_the_thermal_state_of_a_ring_is_a_sum():
    with pytest.raises(TypeError, match=r"use GaussianSum\.thermal\(ring, beta\)"):
        GaussianState.thermal(RING, 1.0)
    H = IsingChain(4, 1.0, 0.5)
    for wrong in (H, (RING.even, RING.odd), 1.0):
        with pytest.raises(TypeError, match=r"needs a RingHamiltonian.* GaussianState\.thermal"):
            GaussianSum.thermal(wrong, 1.0)
    with pytest.raises(ValueError, match="one for each parity of the chain"):
        expect(IsingChain(3, 1.0, 0.5, pbc=True), GaussianSum.thermal(RING, 1.0).ptrace([0, 1, 2]))


def test_the_two_hamiltonians_of_a_ring_in_a_tuple_raise_an_error():
    pair, state = (RING.even, RING.odd), GaussianState.ground(RING)
    for call in (
        lambda H: thermodynamics.free_energy(H, 1.0),
        lambda H: GaussianState.ground(H),
        lambda H: state.evolve(H, 1.0),
        lambda H: expect(H, state),
    ):
        with pytest.raises(TypeError, match=r"got tuple: .* give RingHamiltonian\(even, odd\)"):
            call(pair)
    for solve in (
        lambda H: sesolve(H, state, [0, 1]),
        lambda H: mesolve(H, state, [0, 1]),
        lambda H: mcsolve(H, state, [0, 1], ntraj=1),
        lambda H: ssesolve(H, state, [0, 1], ntraj=1),
        lambda H: Floquet(H, 1.0),
    ):
        with pytest.raises(TypeError, match=r"RingHamiltonian\(even, odd\), .* list \[H0, H1\]"):
            solve(pair)
    both = FermionicHamiltonian(RING.even.A + RING.odd.A, RING.even.B + RING.odd.B)
    summed = sesolve(list(pair), state, [0, 1]).final_state  # a list is a sum
    assert np.allclose(summed.covariance, state.evolve(both, 1).covariance, rtol=0, atol=1e-12)
