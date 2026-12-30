"""Thermal states of periodic spin chains and mixtures, against exact density matrices."""

import copy
import pickle
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from test_states import close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    GaussianSum,
    LongRangeKitaevChain,
    PeriodicSpinChain,
    XYChain,
    correlators,
    expect,
    measurement,
    quantum_info,
)
from freefermions import thermodynamics as th
from freefermions.dynamics import mcsolve, mesolve, sesolve

# the warning of ptrace for sites that are not neighbors
pytestmark = pytest.mark.filterwarnings("ignore:sel is not a block")

BETAS = [0.0, 1e-3, 0.3, 2.0, 15.0, 300.0]


def random_couplings(L):
    """Jx, Jy and h of the sites of a periodic chain."""
    return tuple(np.random.default_rng(L).normal(size=(3, L)))


PERIODIC = {  # L, (Jx, Jy, h)
    **{f"random, {L} sites": (L, random_couplings(L)) for L in range(2, 9)},
    "critical Ising, one zero mode": (6, (1.0, 0.0, 1.0)),
    "critical Ising, negative field": (5, (1.0, 0.0, -1.0)),
    "1e-9 above the critical field": (4, (1.0, 0.0, 1.0 + 1e-9)),
    "1e-3 below the critical field": (6, (1.0, 0.0, 1.0 - 1e-3)),
    "disordered Ising": (6, (1.0, 0.0, 1.7)),
    "ordered Ising, negative field": (5, (1.0, 0.0, -0.4)),
    "Ising without field": (4, (1.0, 0.0, 0.0)),
    "XX without field, two zero modes in the odd sector": (4, (1.0, 1.0, 0.0)),
    "XX without field, two zero modes in the even sector": (6, (1.0, 1.0, 0.0)),
    "XX in a field": (7, (1.0, 1.0, 0.3)),
    # both vacua have the wrong parity, and the lowest states hold one quasiparticle
    "frustrated Ising": (7, (-1.0, 0.0, 0.3)),
    "frustrated XY": (5, (-1.0, -0.2, 0.1)),
}


def spin_averages(rho, L):
    """XX, ZZ, YY, magnetization and covariance matrix of a density matrix."""
    mz = [qt.expect(Z, rho) for Z in exact.site_ops(qt.sigmaz(), L)]
    YY = exact.yy_correlations(rho, L)
    return *exact.correlators(rho, L), YY, np.array(mz), exact.covariance(rho, L)


def averages(state):
    return (
        correlators.xx(state),
        correlators.zz(state),
        correlators.yy(state),
        correlators.magnetization_z(state),
        state.covariance,
    )


def assert_same_averages(state, rho, tol=1e-12):
    for value, expected in zip(averages(state), spin_averages(rho, state.L), strict=True):
        assert value.dtype == float
        assert value.shape == expected.shape
        assert close(value, expected, tol)


def random_periodic_chain(L, seed=0):
    return PeriodicSpinChain(random_hamiltonian(L, seed), random_hamiltonian(L, seed + 10))


def exact_periodic_chain(chain):
    """The operator equal to `chain.even` on the states with P = 1 and to `chain.odd` on the others."""
    P = qt.tensor([qt.sigmaz()] * chain.L)
    even, odd = exact_hamiltonian(chain.even), exact_hamiltonian(chain.odd)
    return even * (1 + P) / 2 + odd * (1 - P) / 2


# ---------- Thermal states ----------
@pytest.mark.parametrize("L, couplings", PERIODIC.values(), ids=PERIODIC.keys())
def test_thermal_states_of_periodic_chains_match_exact_diagonalization(L, couplings):
    chain = XYChain(L, *couplings, pbc=True)
    H = exact.xy_hamiltonian(L, *couplings, pbc=True)
    for beta in BETAS:
        state = GaussianSum.thermal(chain, beta)
        rho = exact.thermal_state(H, beta)
        assert state.L == L
        assert_same_averages(state, rho)
        energy = expect(chain, state)
        assert isinstance(energy, float)
        assert close(energy, qt.expect(H, rho), 1e-11)
        assert close(energy, th.internal_energy(chain, beta), 1e-11)


def test_yy_is_xx_of_the_chain_with_the_two_couplings_exchanged():
    L, (Jx, Jy, h) = PERIODIC["random, 6 sites"]
    rho = exact.thermal_state(exact.xy_hamiltonian(L, Jx, Jy, h, pbc=True), 0.7)
    for thermal, pbc in ((GaussianSum.thermal, True), (GaussianState.thermal, False)):
        state = thermal(XYChain(L, Jx, Jy, h, pbc=pbc), 0.7)
        exchanged = thermal(XYChain(L, Jy, Jx, h, pbc=pbc), 0.7)
        assert close(correlators.yy(state), correlators.xx(exchanged))
        assert not close(correlators.yy(state), correlators.xx(state), 0.1)
        if pbc:
            assert close(correlators.yy(state), exact.yy_correlations(rho, L))


@pytest.mark.parametrize("L, h", [(5, 0.4), (6, 0.4), (6, -0.9)])
def test_thermal_states_of_the_long_range_periodic_kitaev_chain(L, h):
    chain = LongRangeKitaevChain(L, J=1.0, h=h, alpha=1.5, pbc=True, kac_normalize=True)
    H = exact.kitaev_cluster_hamiltonian(L, h, 1.5, 1.0, pbc=True, kac_normalize=True)
    for beta in BETAS:
        assert_same_averages(GaussianSum.thermal(chain, beta), exact.thermal_state(H, beta))


@pytest.mark.parametrize("L", [1, 2, 3, 4, 5])
def test_thermal_states_of_random_complex_sectors(L):
    for seed in range(3):
        chain = random_periodic_chain(L, seed)
        H = exact_periodic_chain(chain)
        for beta in BETAS:
            state = GaussianSum.thermal(chain, beta)
            assert_same_averages(state, exact.thermal_state(H, beta))


@pytest.mark.parametrize("L", [2, 5, 8])
def test_the_weights_of_the_four_terms_add_up_to_the_partition_function(L):
    for chain in (random_periodic_chain(L), XYChain(L, 1.0, 0.0, 1.0, pbc=True)):
        for beta in (0.0, 0.1, 1.0):
            weights = []
            for sign, H in ((1, chain.even), (-1, chain.odd)):
                weight = np.prod(2 * np.cosh(beta * H.energies)) / 2
                # with P the weight is (-1)^(p + p_0) times the product of the sinh
                parity = GaussianState.thermal(H, beta).parity_expectation
                sinh = np.prod(2 * np.sinh(beta * H.energies)) / 2
                assert close(abs(weight * parity) / weight, sinh / weight)
                weights += [weight, sign * weight * parity]
            log_z = th.log_partition_function(chain, beta)
            assert close(np.log(np.sum(weights)), log_z)


def test_a_zero_mode_and_a_very_small_energy_give_the_same_state():
    for beta in (0.5, 5.0, 50.0):
        states = [
            GaussianSum.thermal(XYChain(8, 1.0, 0.0, h, pbc=True), beta)
            for h in (1.0, 1.0 - 1e-14, 1.0 + 1e-14)
        ]
        for state in states[1:]:
            for value, expected in zip(averages(state), averages(states[0]), strict=True):
                assert close(value, expected, 1e-11)


@pytest.mark.parametrize("beta", [0.0, 0.7, 40.0, 1e3])
def test_an_open_chain_gives_the_gaussian_thermal_state(beta):
    H = XYChain(12, 1.0, 0.3, 0.6, pbc=False)
    single = GaussianState.thermal(H, beta)
    state = GaussianSum.thermal(PeriodicSpinChain(H, H), beta)
    for value, expected in zip(averages(state), averages(single), strict=True):
        assert close(value, expected)


def test_the_difference_from_a_single_gaussian_state_vanishes_for_long_chains():
    differences = []
    for L in (8, 16, 32):
        chain = XYChain(L, 1.0, 0.0, 0.5, pbc=True)
        exactly = correlators.xx(GaussianSum.thermal(chain, 1.0), 0, 3)
        single = correlators.xx(GaussianState.thermal(chain.even, 1.0), 0, 3)
        differences.append(abs(exactly - single))
    assert differences[0] > 1e-2
    assert differences[0] > 10 * differences[1] > 1000 * differences[2]


@pytest.mark.parametrize(
    "L, h, betas",
    [
        (15, 0.3, (1.0, 5.0, 20.0, 1e3, 1e6, 1e17)),
        (41, 0.3, (1.0, 5.0, 20.0, 1e3, 1e6, 1e17)),
        (41, 0.01, (5.0, 20.0)),  # all the energies are close: states with many quasiparticles
    ],
)
def test_low_temperature_of_a_long_frustrated_periodic_chain(L, h, betas):
    # the lowest states hold one quasiparticle, and the vacuum has a lower energy
    couplings = (-1.0, 0.0, h)
    chain = XYChain(L, *couplings, pbc=True)
    for beta in betas:
        state = GaussianSum.thermal(chain, beta)
        energy = th.internal_energy(chain, beta)
        assert close(expect(chain, state), energy, 1e-12 * state.L)
        XX, ZZ = correlators.xx(state), correlators.zz(state)
        mz = correlators.magnetization_z(state)
        assert close(-couplings[0] * XX[0, 1] - couplings[2] * mz[0], energy / state.L)
        for matrix in (XX, ZZ):  # translation invariance, also across the boundary
            for d in range(1, state.L):
                assert close(matrix.diagonal(d), matrix[0, d])
                assert close(matrix[0, d], matrix[0, state.L - d])


def test_very_low_temperature_is_the_ground_state():
    for couplings in ((1.0, 0.0, 1.7), (1.0, 0.3, 1.8)):  # the ground state is even
        chain = XYChain(8, *couplings, pbc=True)
        ground = GaussianState.ground(chain.even, 0)
        for beta in (1e3, 1e8, 1e17, 1e300):
            state = GaussianSum.thermal(chain, beta)
            for value, expected in zip(averages(state), averages(ground), strict=True):
                assert close(value, expected)


@pytest.mark.parametrize("beta", [1e3, 1e9, 1e17, 1e300])
def test_two_lowest_states_of_equal_energy_are_equally_mixed(beta):
    # the lowest states hold a quasiparticle of momentum k or -k, whose computed energies differ
    L, couplings = 7, (-1.0, -0.2, 0.1)
    chain = XYChain(L, *couplings, pbc=True)
    rho = exact.thermal_state(exact.xy_hamiltonian(L, *couplings, pbc=True), np.inf)
    assert_same_averages(GaussianSum.thermal(chain, beta), rho)


def independent_sites(energies):
    return FermionicHamiltonian(np.diag(energies), np.zeros((len(energies), len(energies))))


@pytest.mark.parametrize("scale", [1.0, 1e150, 1e-150])
def test_levels_are_equal_within_the_rounding_error_as_in_the_thermodynamics(scale):
    # One fermion on one of 5 sites in the odd sector; the even one has a much higher energy. The
    # distance of two levels is 2 (ε_k - ε_q), and below 8 L machine precisions they are equal.
    eps = np.finfo(float).eps
    even = independent_sites(scale * np.full(5, 0.1))
    for distances, equal in (
        ([0, 1, 2, 3, 4], 5),
        ([0, 0, 15, 30, 30], 3),
        ([0, 40, 40, 50, 60], 1),
    ):
        odd = independent_sites(scale * (1 + eps * np.array(distances)))
        chain = PeriodicSpinChain(even, odd)
        for beta in (1e18 / scale, 1e100 / scale):
            state = GaussianSum.thermal(chain, beta)
            expected = np.where(np.arange(5) < equal, 1 - 2 / equal, 1)
            assert close(correlators.magnetization_z(state), expected)
            assert close(th.entropy(chain, beta), np.log(equal))


# ---------- Mixtures ----------
@pytest.mark.parametrize("L", [2, 3, 5])
def test_a_mixture_is_the_sum_of_the_density_matrices(L):
    states, matrices = zip(*some_states(L), strict=True)
    p = np.arange(1, len(states) + 1) / sum(range(len(states) + 1))
    rho = sum(weight * matrix for weight, matrix in zip(p, matrices, strict=True))
    mixture = GaussianSum.mixture(states, p)
    assert_same_averages(mixture, rho)
    H = random_hamiltonian(L, seed=2)
    assert close(expect(H, mixture), qt.expect(exact_hamiltonian(H), rho), 1e-11)
    c = exact.fermion_ops(L)
    assert close(mixture.G, [[qt.expect(y.dag() * x, rho) for y in c] for x in c])
    assert close(mixture.F, [[qt.expect(y * x, rho) for y in c] for x in c])


# ---------- Single elements ----------
def test_single_elements_are_those_of_the_matrices():
    state = GaussianSum.thermal(random_periodic_chain(5), 0.4)
    for function in (correlators.xx, correlators.yy, correlators.zz):
        matrix = function(state)
        assert np.array_equal(matrix, matrix.T)
        for i in range(5):
            for j in range(5):
                element = function(state, i, j)
                assert isinstance(element, float)
                assert close(element, matrix[i, j], 1e-14)
            if function is not correlators.zz:
                row = function(state, i)
                assert row.shape == (5,) and close(row, matrix[i], 1e-14)


# ---------- Partial trace ----------
@pytest.mark.parametrize("sites", [(1, 2), (0, 2), (4,), (0, 1, 3), (0, 1, 2, 3, 4)])
def test_reduced_states_are_partial_traces_of_the_fermions(sites):
    L, couplings = PERIODIC["random, 5 sites"]
    spins = exact.xy_hamiltonian(L, *couplings, pbc=True)
    chain = XYChain(L, *couplings, pbc=True)
    pairs = [(GaussianSum.thermal(chain, b), exact.thermal_state(spins, b)) for b in (0.3, 2.0)]
    complex_chain = random_periodic_chain(L)
    H = exact_periodic_chain(complex_chain)
    pairs.append((GaussianSum.thermal(complex_chain, 0.2), exact.thermal_state(H, 0.2)))
    states, matrices = zip(*some_states(L), strict=True)
    pairs.append(
        (GaussianSum.mixture(states[1:3], [0.4, 0.6]), 0.4 * matrices[1] + 0.6 * matrices[2])
    )
    for state, rho in pairs:
        reduced = state.ptrace(list(sites))
        assert len(sites) == reduced.L
        assert_same_averages(reduced, exact.fermionic_ptrace(rho, sites, L))


@pytest.mark.parametrize("L, name", [(4, "odd"), (6, "even")])
def test_reduced_states_with_two_zero_modes(L, name):
    chain = XYChain(L, 1.0, 1.0, 0.0, pbc=True)
    assert np.sum(getattr(chain, name).energies < 1e-12) == 2
    rho = exact.thermal_state(exact.xy_hamiltonian(L, 1.0, 1.0, 0.0, pbc=True), 3.0)
    state = GaussianSum.thermal(chain, 3.0)
    for sites in ([0, 1, 2], [1, 3]):
        assert_same_averages(state.ptrace(sites), exact.fermionic_ptrace(rho, sites, L))


def test_partial_traces_compose_and_ignore_the_order_of_the_sites():
    state = GaussianSum.thermal(random_periodic_chain(6), 0.2)
    reduced = state.ptrace([4, 1, 2, 5])
    for same in (reduced.ptrace([1, 0, 3]), state.ptrace([1, 2, 5])):
        for value, expected in zip(averages(same), averages(state.ptrace([5, 2, 1])), strict=True):
            assert close(value, expected, 1e-14)
    assert state.ptrace(3).L == 1


@pytest.mark.parametrize("separate", [[0, 2], [3, 0], (0, 1, 3), [0, 3]])
def test_ptrace_of_separate_sites_gives_one_warning(separate):
    chain = random_periodic_chain(4)
    for state in (GaussianState.random(4, rng=0), GaussianSum.thermal(chain, 0.2)):
        with pytest.warns(UserWarning, match="not a block of neighboring sites") as record:
            state.ptrace(separate)
        assert len(record) == 1 and record[0].filename == __file__
    state = GaussianState.random(4, rng=0)
    for call in (
        lambda: quantum_info.entropy_vn(state.ptrace(separate)),
        lambda: quantum_info.entropy_mutual(state, separate[:1], separate[1:]),
        lambda: quantum_info.entropy_mutual(
            state, separate, [site for site in range(4) if site not in separate]
        ),
    ):
        with pytest.warns(UserWarning, match="neighboring sites") as record:
            call()
        assert len(record) == 1 and record[0].filename == __file__


def test_no_warning_without_separate_sites():
    state = GaussianState.random(4, rng=0)
    thermal = GaussianSum.thermal(random_periodic_chain(4), 0.2)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for each in (state, thermal):
            for sites in (2, [2], [2, 1], range(1, 4), range(4), np.array([3, 2])):
                each.ptrace(sites)
            for function in (correlators.xx, correlators.yy, correlators.zz):
                function(each)
                function(each, 0, 3)
            correlators.yy(each, 0)
            assert each.G.shape == (4, 4)
        thermal.ptrace([1, 2]).evolve(random_hamiltonian(2), 0.7)
        quantum_info.entropy_vn(state.ptrace([1, 2]))
        quantum_info.entropy_mutual(state, 2, [0, 1])


# ---------- Evolution ----------
@pytest.mark.parametrize("L", [2, 4, 5])
def test_evolution_after_a_quench_of_a_periodic_chain(L):
    first, second = random_couplings(L), tuple(np.random.default_rng([L, 1]).normal(size=(3, L)))
    H0, H1 = (exact.xy_hamiltonian(L, *couplings, pbc=True) for couplings in (first, second))
    before, after = (XYChain(L, *c, pbc=True) for c in (first, second))
    for beta in (0.0, 0.6, 30.0):
        U = (-1.3j * H1).expm()
        rho = U * exact.thermal_state(H0, beta) * U.dag()
        state = GaussianSum.thermal(before, beta).evolve(after, 1.3)
        assert_same_averages(state, rho)
        assert close(expect(after, state), qt.expect(H1, rho), 1e-11)
        assert_same_averages(state.ptrace([0, 1]), exact.fermionic_ptrace(rho, (0, 1), L))


@pytest.mark.parametrize("L", [2, 3, 4])
def test_evolution_of_any_sum_with_random_complex_hamiltonians(L):
    initial, final = random_periodic_chain(L), random_periodic_chain(L, seed=5)
    H0, H1 = exact_periodic_chain(initial), exact_periodic_chain(final)
    states, matrices = zip(*some_states(L), strict=True)
    p = [0.1, 0.2, 0.3, 0.0, 0.4]
    mixed = sum(weight * matrix for weight, matrix in zip(p, matrices, strict=True))
    single, U1 = exact.fermions(final.even), (-0.7j * exact_hamiltonian(final.even)).expm()
    U = (-0.7j * H1).expm()
    for state, rho in (
        (GaussianSum.thermal(initial, 0.3), exact.thermal_state(H0, 0.3)),
        (GaussianSum.mixture(states, p), mixed),
    ):
        assert_same_averages(state.evolve(final, 0.7), U * rho * U.dag())
        assert_same_averages(state.evolve(single, 0.7), U1 * rho * U1.dag())
        both = (U1 * U) * rho * (U1 * U).dag()
        assert_same_averages(state.evolve(final, 0.7).evolve(single, 0.7), both)


def test_a_thermal_state_is_stationary():
    chain = XYChain(6, 1.0, 0.2, 0.7, pbc=True)
    state = GaussianSum.thermal(chain, 0.8)
    for value, expected in zip(averages(state.evolve(chain, 3.0)), averages(state), strict=True):
        assert close(value, expected)


def test_a_part_of_the_chain_evolves_with_its_own_hamiltonian():
    H = random_hamiltonian(2)
    state = GaussianSum.thermal(random_periodic_chain(4), 0.2).ptrace([1, 3])
    rho = exact.thermal_state(exact_periodic_chain(random_periodic_chain(4)), 0.2)
    U = (-0.9j * exact_hamiltonian(H)).expm()
    rho = U * exact.fermionic_ptrace(rho, (1, 3), 4) * U.dag()
    assert_same_averages(state.evolve(H, 0.9), rho)
    mixture = GaussianSum.mixture([GaussianState.random(4, rng=0)], [1.0]).ptrace([1, 3])
    both = PeriodicSpinChain(H, H)
    for part in (state, mixture):
        for call in (lambda s: s.evolve(both, 0.9), lambda s: expect(both, s)):
            with pytest.raises(ValueError, match="one Hamiltonian"):
                call(part)


# ---------- Interface ----------
def test_sums_cannot_be_changed():
    state = GaussianSum.thermal(random_periodic_chain(3), 0.3)
    for same in (state, copy.deepcopy(state), pickle.loads(pickle.dumps(state))):
        for name in ("covariance", "G", "F"):
            with pytest.raises(ValueError, match="read-only"):
                getattr(same, name)[0, 1] = 0.0
            with pytest.raises(AttributeError):
                setattr(same, name, 0)
        assert close(correlators.xx(same), correlators.xx(state), 1e-15)
    assert repr(state) == "GaussianSum(L=3)"


def test_quantities_that_are_not_linear_are_refused():
    H = random_hamiltonian(3)
    state, single = (
        GaussianSum.thermal(random_periodic_chain(3), 0.3),
        GaussianState.random(3, rng=0),
    )
    for name in ("is_pure", "purity", "overlap", "parity_expectation"):
        with pytest.raises(AttributeError, match=f"GaussianSum has no {name}: .* GaussianState"):
            getattr(state, name)
    for call in (
        lambda: single.overlap(state),
        lambda: quantum_info.entropy_vn(state),
        lambda: quantum_info.entropy_renyi(state, 2),
        lambda: quantum_info.entropy_mutual(state, 0, 1),
        lambda: quantum_info.entropy_profile(state),
        lambda: quantum_info.entanglement_spectrum(state),
        lambda: quantum_info.fidelity(single, state),
        lambda: measurement.measure_occupation(state, 0),
        lambda: measurement.sample_occupations(state, 1),
        lambda: measurement.full_counting_statistics(state),
        lambda: sesolve(H, state, [0.0, 1.0]),
        lambda: mesolve(H, state, [0.0, 1.0]),
        lambda: mcsolve(H, state, [0.0, 1.0]),
    ):
        with pytest.raises(TypeError, match=r"must be a GaussianState, .* a GaussianSum is not"):
            call()


def test_wrong_arguments_are_named():
    H, state = random_hamiltonian(2), GaussianState.random(2, rng=0)
    both = PeriodicSpinChain(H, H)
    chain = GaussianSum.thermal(both, 0.3)
    two = r"got tuple: for the .* of the two parities give PeriodicSpinChain\(even, odd\)"
    calls = [
        (TypeError, lambda: GaussianSum(), "GaussianSum.thermal"),
        (TypeError, lambda: GaussianSum.thermal((H, H), 1.0), r"tuple: .* PeriodicSpinChain\(even"),
        (TypeError, lambda: GaussianSum.thermal(H, 1.0), "Hamiltonian: .* GaussianState.thermal"),
        (TypeError, lambda: GaussianSum.thermal(both, 1j), "beta must be a real number"),
        (ValueError, lambda: GaussianSum.thermal(both, -1.0), "beta"),
        (ValueError, lambda: GaussianSum.thermal(both, np.nan), "beta"),
        (ValueError, lambda: GaussianSum.thermal(both, np.inf), "GaussianState.ground"),
        (ValueError, lambda: GaussianSum.thermal(both, 1.7e308), "GaussianState.ground"),
        (TypeError, lambda: GaussianSum.mixture([state, H], [0.5, 0.5]), "must be a GaussianState"),
        (ValueError, lambda: GaussianSum.mixture([], []), "at least one state"),
        (ValueError, lambda: GaussianSum.mixture([state], [0.5, 0.5]), "one probability for each"),
        (ValueError, lambda: GaussianSum.mixture([state] * 2, [0.5, 0.6]), "sum to 1"),
        (ValueError, lambda: GaussianSum.mixture([state] * 2, [1.5, -0.5]), "negative"),
        (ValueError, lambda: GaussianSum.mixture([state] * 2, [np.nan, 1.0]), "sum to 1"),
        (
            ValueError,
            lambda: GaussianSum.mixture([state, GaussianState.random(3)], [0.5, 0.5]),
            "same number",
        ),
        (
            TypeError,
            lambda: chain.evolve(1.0, 1.0),
            "H must be a FermionicHamiltonian or a PeriodicSpinChain, got float",
        ),
        (TypeError, lambda: chain.evolve((H, H), 1.0), two),
        (TypeError, lambda: expect((H, H), chain), two),
        (ValueError, lambda: chain.evolve(random_hamiltonian(3), 1.0), "same number of sites"),
        (ValueError, lambda: chain.evolve(random_periodic_chain(3), 1.0), "same number of sites"),
        (ValueError, lambda: chain.evolve(H, np.inf), "t must be finite"),
        (ValueError, lambda: chain.ptrace([0, 2]), "sel"),
        (
            TypeError,
            lambda: expect(1.0, chain),
            "oper must be a FermionicHamiltonian or a PeriodicSpinChain, got float",
        ),
        (TypeError, lambda: expect((H, H), state), two),
        (ValueError, lambda: expect(random_hamiltonian(3), chain), "same number of sites"),
        (ValueError, lambda: correlators.xx(chain, 0, 2), "not between 0 and 1"),
    ]
    for error, call, message in calls:
        with pytest.raises(error, match=message):
            call()
