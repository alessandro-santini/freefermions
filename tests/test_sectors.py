"""The sectors H.even and H.odd of a periodic spin chain act only on the states of their parity."""

import copy
import pickle

import exact
import numpy as np
import pytest
import qutip as qt

import freefermions
from freefermions import (
    FermionicHamiltonian,
    Floquet,
    GaussianState,
    GaussianSum,
    IsingChain,
    LongRangeKitaevChain,
    PeriodicSpinChain,
    XYChain,
    expect,
    thermodynamics,
)
from freefermions.correlators import magnetization_x, xx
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


def sectors(chain):
    return chain.even, chain.odd


def random_couplings(L, seed):
    return tuple(np.random.default_rng(seed).normal(size=(3, L)))


def cases(L):
    """Pairs (periodic chain, the same with matrices of size 2^L)."""
    couplings = [random_couplings(L, seed) for seed in range(6)]
    # both vacua are even; a zero mode in the odd sector; two zero modes in one of them; no field
    couplings += [(1.0, 0.0, 1.5), (1.0, 0.0, 1.0), (1.0, 1.0, 0.0), (-1.0, 0.0, 0.0)]
    for c in couplings:
        yield XYChain(L, *c, pbc=True), exact.xy_hamiltonian(L, *c, pbc=True)
    for alpha, kac in ((0.7, False), (2.0, True)):
        spins = exact.kitaev_cluster_hamiltonian(L, 0.6, alpha, -0.9, True, kac)
        yield (
            LongRangeKitaevChain(L, J=-0.9, h=0.6, alpha=alpha, pbc=True, kac_normalize=kac),
            spins,
        )


# ---------- The lowest state of a sector ----------
@pytest.mark.parametrize("L", range(2, 7))
def test_the_lowest_state_of_a_sector_matches_exact_diagonalization(L):
    vacua, zero_modes, compared = set(), 0, 0
    for chain, spins in cases(L):
        levels = exact.levels_by_parity(spins, L)
        for parity, H in enumerate(sectors(chain)):
            assert np.isclose(H.ground_state_energy(), levels[parity][0], rtol=0, atol=1e-11)
            vacua.add((parity, H.vacuum_parity()))
            zero_modes += H.energies[0] < 1e-12
            for state in (GaussianState.ground(H), GaussianState.ground(H, parity=parity)):
                assert np.isclose(state.parity_expectation, (-1) ** parity)
                rho = exact.gaussian_state(state.covariance)
                assert np.isclose(qt.expect(spins, rho), levels[parity][0], rtol=0, atol=1e-10)
                assert np.isclose(expect(H, state), levels[parity][0], rtol=0, atol=1e-11)
                if levels[parity][1] - levels[parity][0] > 1e-6:
                    psi = exact.lowest_state_by_parity(spins, L, parity)
                    assert np.allclose(state.covariance, exact.covariance(psi, L), atol=1e-9)
                    compared += 1
            _, V = H.bogoliubov_matrices()
            assert np.allclose(GaussianState.ground(H).G, V.conj() @ V.T)
    assert vacua == {(0, 0), (0, 1), (1, 0), (1, 1)} and zero_modes and compared > 10


@pytest.mark.parametrize("parity", [0, 1])
@pytest.mark.parametrize("L", range(2, 7))
def test_the_quench_in_a_sector_matches_exact_diagonalization(L, parity):
    # the lowest state is not degenerate
    H0, spins0 = (f(L, 0.8, 0.3, 1.7, pbc=True) for f in (XYChain, exact.xy_hamiltonian))
    H1, spins1 = (f(L, *random_couplings(L, 7), pbc=True) for f in (XYChain, exact.xy_hamiltonian))
    psi = exact.evolve(spins1, exact.lowest_state_by_parity(spins0, L, parity), 1.3)
    M = exact.covariance(psi, L)
    H0, H1 = sectors(H0)[parity], sectors(H1)[parity]
    state = GaussianState.ground(H0)
    assert np.allclose(state.evolve(H1, 1.3).covariance, M, atol=1e-10)
    assert np.allclose(sesolve([H1], state, [0, 1.3]).final_state.covariance, M, atol=1e-10)
    assert np.allclose(Floquet(H1, 1.3).evolve(state, 1).covariance, M, atol=1e-10)
    assert np.isclose(expect(H1, state.evolve(H1, 1.3)), qt.expect(spins1, psi))


def test_the_parity_is_an_attribute_of_the_sectors():
    H = FermionicHamiltonian(np.eye(3), np.zeros((3, 3)))
    assert H.parity is None and IsingChain(3, 1.0, 0.5).parity is None
    chain = PeriodicSpinChain(H, H)
    assert H.parity is None  # that of the user does not change
    assert (chain.even.parity, chain.odd.parity) == (0, 1)
    late = PeriodicSpinChain(*[FermionicHamiltonian(H.A, H.B, auto_diagonalize=False)] * 2)
    for whole in (chain, late, copy.deepcopy(chain), pickle.loads(pickle.dumps(chain))):
        for parity, sector in enumerate(sectors(whole)):
            for same in (
                sector,
                copy.copy(sector),
                copy.deepcopy(sector),
                pickle.loads(pickle.dumps(sector)),
            ):
                assert same.parity == parity
                assert np.array_equal(same.A, H.A) and not same.A.flags.writeable
                assert np.isclose(GaussianState.ground(same).parity_expectation, (-1) ** parity)
    with pytest.raises(AttributeError):
        chain.even.parity = 1
    for name in ("parity", "vacuum_parity"):
        with pytest.raises(AttributeError, match=rf"no {name} of its own.*parity_expectation"):
            getattr(chain, name)
    # the sectors of two chains together, but not one in the place of the other
    assert PeriodicSpinChain(chain.even, late.odd).odd.parity == 1
    with pytest.raises(ValueError, match="even is the odd sector of a periodic spin chain"):
        PeriodicSpinChain(chain.odd, chain.even)


def test_the_energy_of_the_ground_state_of_a_periodic_chain():
    parities = set()
    for L in range(2, 7):
        for chain, spins in cases(L):
            E0 = exact.ground_state(spins)[0]
            state = GaussianState.ground(chain)
            assert np.isclose(chain.ground_state_energy(), E0, rtol=0, atol=1e-11)
            assert np.isclose(expect(chain, state), E0, rtol=0, atol=1e-11)
            parities.add(round(state.parity_expectation))
    assert parities == {1, -1}


def test_the_energies_of_the_excitations_are_distances_of_levels():
    H, spins = (f(4, *random_couplings(4, 3), pbc=False) for f in (XYChain, exact.xy_hamiltonian))
    levels = np.linalg.eigvalsh(spins.full())
    sums = [
        levels[0] + sum(e for k, e in enumerate(H.excitation_energies) if n >> k & 1)
        for n in range(16)
    ]
    assert np.allclose(np.sort(sums), levels, rtol=0, atol=1e-11)
    assert np.array_equal(H.excitation_energies, 2 * H.energies)
    with pytest.raises(ValueError, match="read-only"):
        H.excitation_energies[0] = 0
    with pytest.raises(AttributeError):
        H.excitation_energies = levels
    # with a short period they are not folded
    assert np.allclose(Floquet(H, 0.1).quasienergies, H.excitation_energies)


# ---------- States of the other parity ----------
CHAIN, OTHER = (XYChain(4, *random_couplings(4, seed), pbc=True) for seed in (0, 1))
USES = {
    "evolve": lambda H, state: state.evolve(H, 1.0),
    "expect": lambda H, state: expect(H, state),
    "sesolve": lambda H, state: sesolve(H, state, [0, 1]),
    "list": lambda H, state: sesolve([H, [H, np.cos]], state, [0, 1]),
    "function": lambda H, state: sesolve(lambda t: H, state, [0, 1]),
    "e_ops": lambda H, state: sesolve(IsingChain(4, 1.0, 0.5), state, [0, 1], e_ops=H),
    "mcsolve": lambda H, state: mcsolve(H, state, [0, 1], dephasing(0, 1.0), ntraj=1),
    "ssesolve": lambda H, state: ssesolve(H, state, [0, 1], dephasing(0, 1.0), ntraj=1),
    "Floquet": lambda H, state: Floquet(H, 1.0).evolve(state, 1),
    "driven Floquet": lambda H, state: Floquet([H, [H, np.cos]], 1.0).evolve(state, 1),
}
NAMES = ("even", "odd")


@pytest.mark.parametrize("parity", [0, 1])
@pytest.mark.parametrize("use", USES.values(), ids=USES.keys())
def test_a_sector_refuses_the_states_of_the_other_parity(use, parity):
    H = sectors(CHAIN)[parity]
    use(H, GaussianState.ground(H))
    wrong = GaussianState.ground(OTHER, parity=1 - parity)
    message = (
        f"{NAMES[parity]} sector of a periodic spin chain.* only on the states with "
        f"{NAMES[parity]} parity.* not {NAMES[1 - parity]}.*give the PeriodicSpinChain"
    )
    with pytest.raises(ValueError, match=message):
        use(H, wrong)
    for mixed in (GaussianState.thermal(H, 1.0), GaussianState.random(4, pure=False, rng=0)):
        with pytest.raises(
            ValueError, match=r"no definite parity.*FermionicHamiltonian\(H\.even\.A, "
        ):
            use(H, mixed)


@pytest.mark.parametrize("parity", [0, 1])
def test_a_sector_has_no_lowest_state_of_the_other_parity(parity):
    H = sectors(CHAIN)[parity]
    for lowest in (
        lambda p: GaussianState.ground(H, p),
        lambda p: GaussianState.ground(H, parity=p),
        H.bogoliubov_matrices,
    ):
        lowest(parity)
        with pytest.raises(ValueError, match=f"{NAMES[parity]} sector of a periodic spin chain"):
            lowest(1 - parity)


def test_a_sum_needs_the_whole_periodic_chain():
    state = GaussianSum.thermal(CHAIN, 1.0)
    for H in sectors(OTHER):
        for use in (USES["evolve"], USES["expect"]):
            with pytest.raises(ValueError, match=r"GaussianSum.*give the PeriodicSpinChain"):
                use(H, state)
    # a Hamiltonian that is not a sector acts on both parities, as an open chain
    H, spins = (f(4, 0.7, 0.2, 0.9, pbc=False) for f in (XYChain, exact.xy_hamiltonian))
    rho = exact.thermal_state(exact.xy_hamiltonian(4, *random_couplings(4, 0), pbc=True), 1.0)
    later = (-1j * spins).expm() * rho * (1j * spins).expm()
    assert np.allclose(state.evolve(H, 1.0).covariance, exact.covariance(later, 4), atol=1e-10)
    assert np.isclose(expect(H, state), qt.expect(spins, rho))


# ---------- Several terms ----------
def test_terms_of_different_kinds_raise_an_error():
    H, even, odd, plain = CHAIN, CHAIN.even, OTHER.odd, IsingChain(4, 0.0, 1.0)
    for a, b in ((even, odd), (even, plain), (odd, plain), (even, H), (odd, H), (H, plain)):
        for first, second in ((a, b), (b, a)):
            for form in (
                [first, [second, np.cos]],
                [[first, np.cos], [second, np.sin]],
                [first, second],
                lambda t, x=first, y=second: x if t < 0.5 else y,
            ):
                for solve in (
                    lambda H: sesolve(H, GaussianState.ground(CHAIN, 0), [0, 0.5, 1]),
                    lambda H: mcsolve(H, GaussianState.ground(CHAIN, 0), [0, 0.5, 1], ntraj=1),
                    lambda H: ssesolve(H, GaussianState.ground(CHAIN, 0), [0, 0.5, 1], ntraj=1),
                    lambda H: Floquet(H, 1.0).evolve(GaussianState.ground(CHAIN, 0), 1),
                ):
                    with pytest.raises(ValueError, match=r"different kinds|sector of a periodic"):
                        solve(form)


def test_a_function_that_changes_kind_only_after_the_first_time_raises_an_error():
    chain = CHAIN
    for first, second in ((chain.even, chain.odd), (chain, chain.odd)):
        with pytest.raises(ValueError, match=r"different kinds|sector of a periodic"):
            Floquet(lambda t, x=first, y=second: x if t == 0 else y, 1.0).evolve(
                GaussianState.ground(chain, 0), 1
            )
    for later in (chain, chain.even):
        with pytest.raises(ValueError, match="a periodic spin chain"):
            Floquet(lambda t, y=later: IsingChain(4, 1.0, 1.0) if t == 0 else y, 1.0)


def test_the_message_for_different_kinds_says_what_to_do():
    message = r"different kinds.*pbc=True.*same sector.*PeriodicSpinChain\(H, H\)"
    with pytest.raises(ValueError, match=message):
        sesolve(
            [CHAIN.even, [IsingChain(4, 0.0, 1.0), np.cos]],
            GaussianState.ground(CHAIN.even),
            [0, 1],
        )


# ---------- Jumps ----------
def test_a_sector_is_refused_where_the_parity_changes():
    state, tlist = GaussianState.ground(CHAIN), [0, 1]
    message = (
        r"changes the parity.*physical fermions.*FermionicHamiltonian\(H\.even\.A, H\.even\.B\)"
    )
    small = IsingChain(2, 1.0, 0.5, pbc=True).even
    for H in sectors(CHAIN):
        for form in (H, [H, [H, np.cos]], lambda t, H=H: H):
            for c_ops in (fermion_loss(0, 0.1), fermion_gain(0, 0.1), spin_raising(0, 0.1)):
                for solve in (
                    lambda H, c_ops: mesolve(H, state, tlist, c_ops),
                    lambda H, c_ops: mcsolve(H, state, tlist, c_ops, ntraj=1),
                ):
                    with pytest.raises(ValueError, match=message):
                        solve(form, c_ops)
        with pytest.raises(ValueError, match=message):
            steadystate(H, fermion_loss(0, 0.1))
        with pytest.raises(ValueError, match="sesolve, which"):
            mesolve(H, state, tlist)
        with pytest.raises(ValueError, match="mcsolve, which"):
            mesolve(H, state, tlist, dephasing(0, 1.0))
    with pytest.raises(ValueError, match=message):  # it looks like an open chain
        mesolve(small, GaussianState.ground(small), tlist, spin_raising(0, 0.1))
    # a closed chain of fermions
    fermions = FermionicHamiltonian(CHAIN.odd.A, CHAIN.odd.B)
    assert mesolve(fermions, state, tlist, fermion_loss(0, 0.1)).final_state.L == 4


def test_the_magnetization_of_an_open_chain_refuses_a_sector():
    for L in (2, 3):
        for J in (0.0, 1.0):
            for edge_hx in (1.0, 0.0):
                with pytest.raises(ValueError, match="H0 must be the Hamiltonian of an open chain"):
                    magnetization_x(IsingChain(L, J, 0.5, pbc=True).even, edge_hx=edge_hx)


# ---------- Floquet and thermodynamics ----------
@pytest.mark.parametrize("parity", [0, 1])
def test_the_states_of_the_modes_have_the_parity_of_the_sector(parity):
    floquet = Floquet(sectors(CHAIN)[parity], 0.9)
    filled = {}
    for modes in ([], [0]):
        try:
            state = floquet.eigenstate(modes)
        except ValueError as error:
            assert f"{NAMES[1 - parity]} parity" in str(error) and "add or remove one" in str(error)
        else:
            filled[len(modes)] = state
    ((_, state),) = filled.items()  # one of the two
    assert np.isclose(state.parity_expectation, (-1) ** parity)
    assert np.allclose(floquet.evolve(state, 3).covariance, state.covariance)


def test_the_thermal_state_of_a_sector_has_both_parities():
    H = FermionicHamiltonian(CHAIN.even.A, CHAIN.even.B)
    state = GaussianState.thermal(CHAIN.even, 0.7)
    assert np.array_equal(state.covariance, GaussianState.thermal(H, 0.7).covariance)
    assert np.isclose(expect(H, state), thermodynamics.internal_energy(CHAIN.even, 0.7))


def test_at_zero_temperature_the_functions_of_a_sector_are_those_of_its_vacuum():
    chain = IsingChain(6, 1.0, 1.5, pbc=True)
    H = chain.odd  # its vacuum is even
    vacuum = -H.energies.sum()
    assert H.vacuum_parity() == 0 and vacuum < H.ground_state_energy() - 0.1
    assert np.isclose(thermodynamics.internal_energy(H, np.inf), vacuum)
    assert np.isclose(thermodynamics.free_energy(H, np.inf), vacuum)
    assert np.isclose(GaussianState.thermal(H, np.inf).parity_expectation, 1)
    whole = thermodynamics.internal_energy(chain, np.inf)
    assert np.isclose(whole, chain.ground_state_energy())


# ---------- The long-range chain ----------
def test_the_coupling_of_the_neighbors_is_J_for_both_boundaries():
    for pbc in (False, True):
        H, ising = (
            LongRangeKitaevChain(6, J=0.7, h=0.6, alpha=60.0, pbc=pbc, kac_normalize=False),
            IsingChain(6, J=0.7, h=0.6, pbc=pbc),
        )
        for a, b in zip(sectors(H), sectors(ising), strict=True) if pbc else ((H, ising),):
            assert np.allclose(a.bdg_matrix, b.bdg_matrix, rtol=0, atol=1e-12)


def test_the_default_kac_normalization_is_that_of_version_0_4_3():
    """The coupling of a large exponent is J in an open chain, and J / 2 in a periodic one."""
    for pbc, J in ((False, 0.7), (True, 0.35)):
        chain = LongRangeKitaevChain(6, J=0.7, h=0.6, alpha=60.0, pbc=pbc)
        ising = IsingChain(6, J, 0.6, pbc=pbc)
        assert np.isclose(chain.ground_state_energy(), ising.ground_state_energy(), rtol=1e-12)


def test_the_ising_limit_with_periodic_boundaries_begins_at_three_sites():
    for L in (2, 3):
        chain = LongRangeKitaevChain(L, J=0.7, h=0.6, alpha=60.0, pbc=True, kac_normalize=False)
        ising = IsingChain(L, J=0.35 if L == 2 else 0.7, h=0.6, pbc=True)  # with two sites, 2 bonds
        assert np.allclose(chain.sector_energies(), ising.sector_energies(), rtol=0, atol=1e-12)


def test_the_couplings_of_the_long_range_chain_cannot_be_arrays():
    h = np.random.default_rng(0).normal(size=4)
    LongRangeKitaevChain(4, J=1.0, h=h, alpha=2.0)
    message = r"{} .*one number.*FermionicHamiltonian\(A, B\)"
    for pbc in (False, True):
        for wrong in (np.ones(4), [1.0] * 4, np.ones(1), np.ones((4, 4))):
            with pytest.raises(ValueError, match=message.format("J")):
                LongRangeKitaevChain(4, J=wrong, h=1.0, alpha=2.0, pbc=pbc)
            with pytest.raises(ValueError, match=message.format("alpha")):
                LongRangeKitaevChain(4, J=1.0, h=1.0, alpha=wrong, pbc=pbc)
    for wrong in (1j, "1", None):
        with pytest.raises(TypeError, match="J must be a real number"):
            LongRangeKitaevChain(4, J=wrong, h=1.0, alpha=2.0)


# ---------- Old calls ----------
OLD_CALLS = {
    "XYChain, hz": lambda: XYChain(4, 1.0, 0.0, hz=0.5),
    "XYChain, parity": lambda: XYChain(4, 1.0, 0.0, 0.5, parity=0, pbc=True),
    "XYChain, parity by position": lambda: XYChain(4, 1.0, 0.0, 0.5, 0),
    "XYChain, pbc by position": lambda: XYChain(4, 1.0, 0.0, 0.5, True),
    "XYChain, parity and pbc by position": lambda: XYChain(4, 1.0, 0.0, 0.5, 0, True),
    "IsingChain, hz": lambda: IsingChain(4, 1.0, hz=0.5),
    "IsingChain, parity": lambda: IsingChain(4, 1.0, 0.5, pbc=True, parity=1),
    "IsingChain, pbc by position": lambda: IsingChain(4, 1.0, 0.5, True),
    "IsingChain, XYChain order": lambda: IsingChain(4, 1.0, 0.0, 0.5),
    "long range, old order": lambda: LongRangeKitaevChain(4, 0.5, 1.5),
    "long range, old order with J": lambda: LongRangeKitaevChain(4, 0.5, 1.5, 1.0),
    "long range, order of IsingChain": lambda: LongRangeKitaevChain(4, 1.0, 0.5, alpha=1.5),
    "long range, hz": lambda: LongRangeKitaevChain(4, J=1.0, hz=0.5, alpha=1.5),
    "long range, without J": lambda: LongRangeKitaevChain(4, h=0.5, alpha=1.5),
    "long range, parity": lambda: LongRangeKitaevChain(4, J=1.0, h=0.5, alpha=1.5, parity=0),
}


@pytest.mark.parametrize("call", OLD_CALLS.values(), ids=OLD_CALLS.keys())
def test_an_old_call_of_a_chain_raises_an_error(call):
    with pytest.raises(TypeError, match=r"unexpected keyword|positional argument|missing 1"):
        call()


def test_other_old_calls_raise_an_error():
    with pytest.raises(AttributeError, match="copy"):
        IsingChain(4, 1.0, 0.5).copy()
    with pytest.raises(AttributeError, match="copy"):
        CHAIN.copy()


@pytest.mark.parametrize(
    "name",
    [
        "XYHamiltonian",
        "LongRangeKitaevHamiltonian",
        "IsingHamiltonian",
        "KitaevLongRange",
        "KitaevHamiltonian",
        "KitaevChain",
    ],
)
def test_an_old_name_of_a_chain_raises_an_error(name):
    with pytest.raises(ImportError, match=name):
        exec(f"from freefermions import {name}")
    with pytest.raises(AttributeError, match=name):
        getattr(freefermions, name)


def test_the_message_of_an_old_name_shows_a_call_with_the_same_result():
    """The call in the message, with the parity, is the Hamiltonian of version 0.4.3."""
    message = freefermions._REMOVED["LongRangeKitaevHamiltonian"]
    call = "LongRangeKitaevChain(L, J=J, h=hz, alpha=alpha, pbc=True).even"
    assert (
        call in message
        and "XYChain(L, Jx, Jy, hz, pbc=True).even" in (freefermions._REMOVED["XYHamiltonian"])
    )
    H = eval(call, vars(freefermions) | {"L": 5, "J": 0.8, "hz": 0.4, "alpha": 1.5})
    spins = exact.kitaev_cluster_hamiltonian(5, 0.4, 1.5, 0.8, True, True)
    lowest = exact.levels_by_parity(spins, 5)[0][0]
    assert np.isclose(H.ground_state_energy(), lowest)
    assert np.isclose(xx(GaussianState.ground(H), 0, 1), xx(GaussianState.ground(H, 0), 0, 1))


def test_the_boundaries_of_the_chains_must_be_a_boolean():
    for wrong in (0, 1, None, "open"):
        for call in (
            lambda pbc: XYChain(4, 1.0, 0.0, 0.5, pbc=pbc),
            lambda pbc: IsingChain(4, 1.0, 0.5, pbc=pbc),
            lambda pbc: LongRangeKitaevChain(4, J=1.0, h=0.5, alpha=1.5, pbc=pbc),
        ):
            with pytest.raises(TypeError, match=r"^pbc must be True or False, got"):
                call(wrong)
        with pytest.raises(TypeError, match=r"^kac_normalize must be True or False, got"):
            LongRangeKitaevChain(4, J=1.0, h=0.5, alpha=1.5, kac_normalize=wrong)
