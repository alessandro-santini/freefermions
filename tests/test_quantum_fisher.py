"""Quantum Fisher information against exact density matrices, and against known results of long chains."""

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
    IsingChain,
    PeriodicSpinChain,
    XYChain,
)
from freefermions.quantum_info import fidelity, quantum_fisher_information


def covariance_of(*lam):
    return np.kron(np.diag(lam), [[0.0, 1.0], [-1.0, 0.0]])


def states_of(L):
    """(name, Gaussian state): pure, thermal, evolved, reduced, partly pure and maximally mixed."""
    named = [(f"state {n}", state) for n, (state, _) in enumerate(some_states(L))]
    larger = GaussianState.ground(random_hamiltonian(L + 2, seed=3))
    named.append(("random", GaussianState.random(L, pure=False, rng=4)))
    named.append(("reduced", larger.ptrace(range(1, L + 1))))
    O = np.linalg.qr(np.random.default_rng(L).normal(size=(2 * L, 2 * L)))[0]
    M = O @ covariance_of(*[1.0, 0.4, 1.0, 0.0][:L]) @ O.T
    named.append(("partly pure", GaussianState.from_covariance(M)))
    named.append(("maximally mixed", GaussianState.thermal(random_hamiltonian(L), 0)))
    return named


def exact_generator(rho, G):
    """2 sum_ij |<i|G|j>|^2 (p_i - p_j)^2 / (p_i + p_j)."""
    p, vectors = np.linalg.eigh(rho)
    elements = np.abs(vectors.conj().T @ G @ vectors) ** 2
    sums, differences = p[:, None] + p, p[:, None] - p
    kept = sums > 1e-13
    return 2 * (elements[kept] * differences[kept] ** 2 / sums[kept]).sum()


def exact_ground(H, H1):
    """4 sum_n |<n|H1|0>|^2 / (E_n - E_0)^2, with matrices on all the states or on those of one parity."""
    energies, vectors = np.linalg.eigh(H)
    elements = vectors[:, 1:].conj().T @ H1 @ vectors[:, 0]
    return 4 * (np.abs(elements) ** 2 / (energies[1:] - energies[0]) ** 2).sum()


def exact_thermal(H, H1, beta):
    """The definition, with the exact derivative of exp(-beta (H + x H1)) / Z in the eigenstates of H."""
    energies, vectors = np.linalg.eigh(H)
    p = np.exp(-beta * (energies - energies[0]))
    p /= p.sum()
    elements = vectors.conj().T @ H1 @ vectors
    differences = energies[:, None] - energies
    equal = np.abs(differences) < 1e-10
    slopes = np.where(equal, -beta * p, (p[:, None] - p) / np.where(equal, 1.0, differences))
    average = (p * elements.diagonal().real).sum()
    derivative = slopes * elements + beta * average * np.diag(p)
    sums = p[:, None] + p
    return 2 * (np.abs(derivative[sums > 0]) ** 2 / sums[sums > 0]).sum()


def in_sector(matrix, L, parity):
    kept = qt.tensor([qt.sigmaz()] * L).diag().real == (-1) ** parity
    return matrix.full()[np.ix_(kept, kept)]


# ---------- A state and a generator ----------
@pytest.mark.parametrize("L", [2, 3, 4])
def test_generator_matches_the_exact_density_matrix(L):
    H1 = random_hamiltonian(L, seed=2)
    for name, state in states_of(L):
        rho = exact.gaussian_state(state.covariance).full()
        expected = exact_generator(rho, exact_hamiltonian(H1).full())
        value = quantum_fisher_information(state, H1)
        assert isinstance(value, float)
        assert close(value / max(expected, 1), expected / max(expected, 1), 1e-12), name


@pytest.mark.parametrize("L", [2, 3, 4])
def test_pure_states_give_four_times_the_variance(L):
    H1 = random_hamiltonian(L, seed=2)
    for parity in (0, 1):
        psi = exact.lowest_state_by_parity(exact_hamiltonian(random_hamiltonian(L)), L, parity)
        state = GaussianState.ground(random_hamiltonian(L), parity)
        value = quantum_fisher_information(state, H1)
        assert close(value / (4 * qt.variance(exact_hamiltonian(H1), psi)), 1, 1e-12)


@pytest.mark.parametrize("pbc", [False, True])
def test_generator_on_a_periodic_spin_chain(pbc):
    """The generator is the Hamiltonian of the spins, on a state of each parity."""
    L = 4
    H1 = IsingChain(L=L, J=1.0, h=0.6, pbc=pbc)
    G = exact.xy_hamiltonian(L, 1.0, 0.0, 0.6, pbc)
    H0 = random_hamiltonian(L)
    for parity in (0, 1):
        psi = exact.lowest_state_by_parity(exact_hamiltonian(H0), L, parity)
        value = quantum_fisher_information(GaussianState.ground(H0, parity), H1)
        assert close(value / (4 * qt.variance(G, psi)), 1, 1e-12)


def test_a_state_that_commutes_with_the_generator():
    H = random_hamiltonian(5)
    for state in (GaussianState.thermal(H, 0.3), GaussianState.ground(H)):
        assert 0 <= quantum_fisher_information(state, H) < 1e-24


def test_a_sector_needs_a_state_of_its_parity():
    ring = IsingChain(L=4, J=1.0, h=0.5, pbc=True)
    state = GaussianState.ground(random_hamiltonian(4), 0)
    value = quantum_fisher_information(state, ring.even)
    assert value == quantum_fisher_information(state, ring)
    with pytest.raises(ValueError, match="odd sector"):
        quantum_fisher_information(state, ring.odd)


# ---------- Ground states ----------
@pytest.mark.parametrize("seed", range(3))
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_ground_state_matches_the_exact_one(L, seed):
    H, H1 = random_hamiltonian(L, seed), random_hamiltonian(L, seed + 10)
    expected = exact_ground(exact_hamiltonian(H).full(), exact_hamiltonian(H1).full())
    value = quantum_fisher_information(H, H1)
    assert isinstance(value, float)
    assert close(value / max(expected, 1), expected / max(expected, 1), 1e-10)


@pytest.mark.parametrize("seed", range(4))
def test_lowest_state_of_a_sector_matches_the_exact_one(seed):
    """Random sectors: the vacuum has the parity of the sector for some of them, and not for others."""
    L, wrong = 4, 0
    ring, ring1 = (
        PeriodicSpinChain(random_hamiltonian(L, n), random_hamiltonian(L, n + 1))
        for n in (seed, seed + 20)
    )
    for parity in (0, 1):
        H, H1 = ring._sector(parity), ring1._sector(parity)
        wrong += H.vacuum_parity() != parity
        matrices = [in_sector(exact_hamiltonian(X), L, parity) for X in (H, H1)]
        for perturbation in (H1, ring1):
            value = quantum_fisher_information(H, perturbation)
            assert close(value / exact_ground(*matrices), 1, 1e-10)
    lowest = int(np.argmin(ring.sector_energies()))
    expected = quantum_fisher_information(ring._sector(lowest), ring1)
    assert quantum_fisher_information(ring, ring1) == expected


def test_the_sectors_of_the_test_above_have_vacua_of_both_kinds():
    L = 4
    wrong = [
        random_hamiltonian(L, seed + parity).vacuum_parity() != parity
        for seed in range(4)
        for parity in (0, 1)
    ]
    assert any(wrong) and not all(wrong)


@pytest.mark.parametrize("Jy, h", [(0.0, 0.6), (0.0, 1.0), (0.4, 0.3), (1.0, 0.3)])
@pytest.mark.parametrize("L", [4, 5, 6])
def test_ground_state_of_a_periodic_spin_chain(L, Jy, h):
    """The two parities have different fermions, and the lowest state of a sector can hold one excitation."""
    H = XYChain(L, 1.0, Jy, h, pbc=True)
    spins = exact.xy_hamiltonian(L, 1.0, Jy, h, True)
    field = exact.xy_hamiltonian(L, 0.0, 0.0, 1.0, False)
    parity = int(np.argmin(exact.lowest_energy_by_parity(spins, L)))
    expected = exact_ground(in_sector(spins, L, parity), in_sector(field, L, parity))
    # the field does not cross the boundary: the open and the periodic one are the same
    for pbc in (False, True):
        value = quantum_fisher_information(H, XYChain(L, 0.0, 0.0, 1.0, pbc=pbc))
        assert close(value / max(expected, 1), expected / max(expected, 1), 1e-10)


def test_a_field_that_commutes_with_the_hamiltonian():
    """The ground state of the XX chain does not change with the field between two level crossings."""
    for L in (4, 5, 20, 100):
        field = XYChain(L, 0.0, 0.0, 1.0, pbc=False)
        for h in (0.313, 1.5):
            assert quantum_fisher_information(XYChain(L, 1.0, 1.0, h, pbc=False), field) < 1e-20
        H = IsingChain(L=L, J=1.0, h=1.3, pbc=False)
        assert quantum_fisher_information(H, H) < 1e-20  # another scale of the energies


# ---------- Thermal states ----------
@pytest.mark.parametrize("beta", [0.01, 0.3, 2.0, 20.0])
@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_thermal_state_matches_the_exact_one(L, beta):
    H, H1 = random_hamiltonian(L), random_hamiltonian(L, seed=1)
    expected = exact_thermal(exact_hamiltonian(H).full(), exact_hamiltonian(H1).full(), beta)
    value = quantum_fisher_information(H, H1, beta=beta)
    assert isinstance(value, float)
    assert close(value / expected, 1, 1e-10)


@pytest.mark.parametrize("beta", [0.3, 5.0])
def test_thermal_state_with_equal_energies_and_zero_modes(beta):
    H1 = random_hamiltonian(4, seed=1)
    for H in (
        FermionicHamiltonian(np.zeros((4, 4)), np.zeros((4, 4))),
        FermionicHamiltonian(np.eye(4), np.zeros((4, 4))),
        XYChain(4, 1.0, 0.0, 0.0, pbc=False),
    ):
        expected = exact_thermal(exact_hamiltonian(H).full(), exact_hamiltonian(H1).full(), beta)
        assert close(quantum_fisher_information(H, H1, beta=beta) / expected, 1, 1e-10)


def test_limits_of_the_temperature():
    H, H1 = random_hamiltonian(20), random_hamiltonian(20, seed=1)
    ground = quantum_fisher_information(H, H1)
    for beta in (1e3, 1e100, 1e308):
        assert close(quantum_fisher_information(H, H1, beta=beta) / ground, 1, 1e-12)
    assert quantum_fisher_information(H, H1, beta=0) == 0
    # rho is close to (1 - beta H) / 2^L: F is beta^2 Tr H1^2 / 2^L
    trace = 2 * (np.abs(H1.A) ** 2).sum() + 2 * (np.abs(H1.B) ** 2).sum()
    value = quantum_fisher_information(H, H1, beta=1e-7)
    assert close(value / (1e-14 * trace / 2), 1, 1e-6)


def test_the_temperature_of_a_long_chain():
    """Against beta it is the variance of H, sum_k ε_k^2 / cosh(beta ε_k)^2."""
    for h in (1.0, 1.5):
        H = IsingChain(L=100, J=1.0, h=h, pbc=False)
        for beta in (0.5, 5.0, 33.0, 50.0, 300.0):
            value = quantum_fisher_information(H, H, beta=beta) / beta**2
            weights = np.exp(-2 * beta * H.energies)
            expected = (4 * H.energies**2 * weights / (1 + weights) ** 2).sum()
            assert abs(value - expected) < 1e-12 * expected + 1e-30  # it can be as small as 1e-130


# ---------- Properties of the families ----------
@pytest.mark.parametrize("beta", [0.3, np.inf])
def test_fidelity_of_nearby_states(beta):
    """f^2 = 1 - F d^2 / 4 for two states at the distance d."""
    H, H1, d = random_hamiltonian(6), random_hamiltonian(6, seed=1), 1e-3

    def state(x):
        moved = FermionicHamiltonian(H.A + x * H1.A, H.B + x * H1.B)
        return GaussianState.thermal(moved, beta)

    from_fidelity = 4 * (1 - fidelity(state(-d / 2), state(d / 2)) ** 2) / d**2
    value = quantum_fisher_information(H, H1, beta=beta)
    assert close(from_fidelity / value, 1, 1e-4)  # the next correction is of order d^2


def test_independent_parts_add_up():
    def together(first, second):
        blocks = [
            np.block([[x, np.zeros((len(x), len(y)))], [np.zeros((len(y), len(x))), y]])
            for x, y in ((first.A, second.A), (first.B, second.B))
        ]
        return FermionicHamiltonian(*blocks)

    H, H1 = ([random_hamiltonian(L, seed) for L in (2, 3)] for seed in (0, 2))
    for beta in (0.5, np.inf):
        parts = sum(
            quantum_fisher_information(*pair, beta=beta) for pair in zip(H, H1, strict=True)
        )
        value = quantum_fisher_information(together(*H), together(*H1), beta=beta)
        assert close(value / parts, 1, 1e-12)
    parts = sum(
        quantum_fisher_information(GaussianState.thermal(X, 0.5), X1)
        for X, X1 in zip(H, H1, strict=True)
    )
    state = GaussianState.thermal(together(*H), 0.5)
    assert close(quantum_fisher_information(state, together(*H1)) / parts, 1, 1e-12)


# ---------- Long chains ----------
def test_ground_state_of_the_periodic_ising_chain_against_the_field():
    """
    The pair of modes k and -k has the angle θ_k, tan θ_k = sin k / (h - J cos k), and F is the sum
    of (dθ_k / dh)^2 over the momenta k = (2n + 1) π / L between 0 and π.
    """
    for L in (50, 200, 400):
        k = (2 * np.arange(L // 2) + 1) * np.pi / L
        field = IsingChain(L=L, J=0.0, h=1.0, pbc=True)
        for h in (0.5, 0.9, 1.0, 1.5):
            value = quantum_fisher_information(IsingChain(L=L, J=1.0, h=h, pbc=True), field)
            expected = (np.sin(k) ** 2 / ((1 - h) ** 2 + 4 * h * np.sin(k / 2) ** 2) ** 2).sum()
            assert close(value / expected, 1)
            if h == 1:
                assert close(value / (L * (L - 1) / 8), 1)
            elif h != 0.9 and L > 50:  # the infinite chain
                limit = 1 / (4 * (1 - h**2)) if h < 1 else 1 / (4 * h**2 * (h**2 - 1))
                assert close(value / L / limit, 1)


@pytest.mark.parametrize("h", [0.0, 0.3, 0.7, 0.85, 0.87])
def test_an_ordered_open_chain_has_a_finite_value(h):
    """The energy of its edge mode vanishes as h^L, here from 1e-12 to zero within the rounding errors."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the two lowest states have the same value
        values = [
            quantum_fisher_information(IsingChain(L=L, J=1.0, h=h), IsingChain(L=L, J=0.0, h=1.0))
            for L in (200, 201, 220, 240)
        ]
    slopes = (values[2] - values[0]) / 20, (values[3] - values[2]) / 20
    # every new site adds the value of the infinite chain
    assert close(np.array(slopes) * 4 * (1 - h**2), 1, 1e-6)
    assert close((values[1] - values[0]) * 4 * (1 - h**2), 1, 1e-6)


# ---------- Ground states that are not unique ----------
def hamiltonian_with_energies(*energies, seed=0):
    """Random modes with these energies."""
    H = random_hamiltonian(len(energies), seed)
    particles, holes = np.vstack([H.U, H.V]), np.vstack([H.V, H.U]).conj()
    h = (particles * energies) @ particles.conj().T - (holes * energies) @ holes.conj().T
    A, B = np.hsplit(h[: H.L], 2)
    return FermionicHamiltonian((A + A.conj().T) / 2, (B - B.T) / 2)


def exact_by_parity(H, H1):
    matrices = [exact_hamiltonian(X) for X in (H, H1)]
    return [exact_ground(*(in_sector(X, H.L, parity) for X in matrices)) for parity in (0, 1)]


def hopping(L, i, j):
    """c†_i c_j + c†_j c_i, or the occupation 2 n_i if i = j, up to a constant."""
    A = np.zeros((L, L))
    A[i, j] = A[j, i] = 1 / (1 + (i != j))
    return FermionicHamiltonian(A, 0 * A)


def cases_with_one_zero_mode():
    # the ground state for small θ is the odd one, with 89.9, on both sides of θ = 0
    yield XYChain(6, 0.0, 0.5, np.array([0, 0, 1.0, 1, 0, 1])), XYChain(6, -0.5, 1.0, -1.0)
    # 0 for the empty chain, and 4 * 1 / (1 / 2)^2 = 16 for a fermion on the site 0
    yield FermionicHamiltonian(np.diag([0.0, 0.25]), np.zeros((2, 2))), hopping(2, 0, 1)
    for seed in range(4):
        yield (
            hamiltonian_with_energies(0, 0.7, 0.7, 1.1, seed=seed),
            random_hamiltonian(4, seed + 10),
        )


@pytest.mark.parametrize("H, H1", list(cases_with_one_zero_mode()))
def test_one_zero_mode_gives_a_warning_with_the_two_values(H, H1):
    expected = exact_by_parity(H, H1)
    with pytest.warns(RuntimeWarning, match="two states have opposite parity") as record:
        value = quantum_fisher_information(H, H1)
    parity = int(GaussianState.ground(H).parity_expectation < 0)
    assert close(value, expected[parity], 1e-10 * max(expected))
    for number in expected:
        assert f"{number:.6g}" in str(record[0].message) or number < 1e-20


@pytest.mark.parametrize("H, H1", list(cases_with_one_zero_mode()))
def test_one_zero_mode_in_a_sector_is_unique(H, H1):
    ring = PeriodicSpinChain(H, H)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        values = [quantum_fisher_information(sector, H1) for sector in (ring.even, ring.odd)]
    expected = exact_by_parity(H, H1)
    assert close(values, expected, 1e-10 * max(expected))


def test_a_zero_mode_that_makes_no_difference():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        # the field moves the energy of the zero mode of the XX chain, and not its state
        value = quantum_fisher_information(XYChain(5, 1.0, 1.0, 0.0), XYChain(5, 0.0, 0.0, 1.0))
        assert value < 1e-20
        # H1 does not act on the site 0, the only one with zero energy, nor on the sites 0 and 1
        for zero_modes in (1, 2):
            H, H1 = random_hamiltonian(4, seed=5), random_hamiltonian(4, seed=6)
            matrices = [np.array(X) for X in (H.A, H.B, H1.A, H1.B)]
            for X in matrices:
                X[:zero_modes] = X[:, :zero_modes] = 0
            rest = [
                FermionicHamiltonian(*(X[zero_modes:, zero_modes:] for X in pair))
                for pair in (matrices[:2], matrices[2:])
            ]
            value = quantum_fisher_information(
                FermionicHamiltonian(*matrices[:2]), FermionicHamiltonian(*matrices[2:])
            )
            assert close(value / quantum_fisher_information(*rest), 1, 1e-10)


def test_filled_momenta_of_an_odd_chain():
    """The lowest excitation has k or -k, and the field changes no state: only rounding errors are left."""
    for L, h in ((101, 0.7), (201, 1.1), (201, 2.0)):
        H, field = XYChain(L, -1.0, -1.0, h, pbc=True), XYChain(L, 0.0, 0.0, 1.0)
        for sector in (H, H.even, H.odd):
            assert quantum_fisher_information(sector, field) < 1e-12


def test_two_ordered_chains():
    """Two modes at the edges for each of the lowest states, and the same value for all of them."""
    L, h = 60, 0.3
    chain, field = IsingChain(L=L, J=1.0, h=h), IsingChain(L=L, J=0.0, h=1.0)
    J = np.where(np.arange(2 * L) % L == L - 1, 0.0, 1.0)
    value = quantum_fisher_information(XYChain(2 * L, J, 0.0, h), XYChain(2 * L, 0.0, 0.0, 1.0))
    assert close(value / (2 * quantum_fisher_information(chain, field)), 1, 1e-10)


def test_two_zero_modes_with_a_difference_in_one_parity_only():
    """The sites 0 and 1 have zero energy, and H1 couples each of them to two others."""
    H = FermionicHamiltonian(np.diag([0.0, 0, 1, 2, 1, 2]))
    A, B = np.zeros((6, 6)), np.zeros((6, 6))
    for site, hop, pair in ((0, 2, 3), (1, 4, 5)):
        A[site, hop] = A[hop, site] = 0.3
        B[site, pair], B[pair, site] = 0.3 * np.sqrt(2), -0.3 * np.sqrt(2)
    H1, ring = FermionicHamiltonian(A, B), PeriodicSpinChain(H, H)
    for degenerate in (H, ring.even):  # from 0.36 to 0.72 in the even states
        with pytest.raises(ValueError, match="small term that removes the degeneracy"):
            quantum_fisher_information(degenerate, H1)
    # 4 sum_n |<n|H1|0>|^2 / (E_n - E_0)^2: in the odd states one of the two sites is full, and its
    # fermion can hop, and the other is empty, and a pair can be created
    full, empty = 4 * 0.6**2 / 2**2, 4 * (0.6 * np.sqrt(2)) ** 2 / 4**2
    assert close(quantum_fisher_information(ring.odd, H1), full + empty)


def test_a_level_that_is_not_unique_gives_an_error():
    zero, one = np.zeros((2, 2)), np.eye(2)
    flat, potential = FermionicHamiltonian(zero, zero), FermionicHamiltonian(one, zero)
    pairing = FermionicHamiltonian(zero, np.array([[0.0, 1.0], [-1.0, 0.0]]))
    sector = PeriodicSpinChain(potential, potential).odd  # one fermion, on any of the two sites
    ring = XYChain(8, 1.0, 1.0, 0.0, pbc=True)
    filled = next(H for H in (ring.even, ring.odd) if (H.energies < 1e-12).sum() == 2)
    cases = [(flat, H1) for H1 in (hopping(2, 0, 1), pairing, potential)]
    cases += [(sector, hopping(2, 0, 1)), (filled, XYChain(8, 0.0, 0.0, 1.0))]
    for seed in range(4):
        cases.append(
            (hamiltonian_with_energies(0, 0, 0.7, 1.1, seed=seed), random_hamiltonian(4, 9))
        )
    # no splitting at first order: the hopping to a third site, which only one of the two modes has
    cases.append((FermionicHamiltonian(np.diag([0.0, 0, 1]), np.zeros((3, 3))), hopping(3, 0, 2)))
    for H, H1 in cases:
        with pytest.raises(ValueError, match="small term that removes the degeneracy"):
            quantum_fisher_information(H, H1)
        assert np.isfinite(quantum_fisher_information(H, H1, beta=2.0))
    assert quantum_fisher_information(sector, potential) < 1e-24  # it does not split the level


def test_a_level_with_two_opposite_momenta():
    """The lowest excitation of the sector has k or -k. The field does not split them."""
    found = 0
    for L in (5, 6):
        for Jy in (-0.4, -0.8, 0.5):
            for h in (0.1, 0.3, 0.9):
                H, field = XYChain(L, -1.0, Jy, h, pbc=True), XYChain(L, 0.0, 0.0, 1.0)
                spins = exact.xy_hamiltonian(L, -1.0, Jy, h, True)
                for parity, sector in enumerate((H.even, H.odd)):
                    if sector.vacuum_parity() == parity or np.ptp(sector.energies[:2]) > 1e-12:
                        continue
                    found += 1
                    matrix = in_sector(spins, L, parity)
                    energies, vectors = np.linalg.eigh(matrix)
                    level = energies - energies[0] < 1e-10
                    H1 = in_sector(exact_hamiltonian(field), L, parity)
                    elements = vectors[:, ~level].conj().T @ H1 @ vectors[:, 0]
                    costs = energies[~level] - energies[0]
                    expected = 4 * (np.abs(elements) ** 2 / costs**2).sum()
                    assert close(quantum_fisher_information(sector, field), expected, 1e-9)
    assert found > 3


def test_no_nan_in_the_degenerate_cases():
    H1 = random_hamiltonian(6, seed=1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for H in (
            FermionicHamiltonian(np.zeros((6, 6)), np.zeros((6, 6))),
            FermionicHamiltonian(np.eye(6), np.zeros((6, 6))),
            XYChain(6, 1.0, 0.0, 0.0, pbc=False),
            XYChain(6, 1.0, 1.0, 0.0, pbc=False),
        ):
            for beta in (0.0, 1e-300, 1.0, 1e308):
                assert quantum_fisher_information(H, H1, beta=beta) >= 0
            for beta in (0.0, 1.0, 1e308, np.inf):
                zero = FermionicHamiltonian(0 * H1.A, 0 * H1.B)
                assert quantum_fisher_information(H, zero, beta=beta) == 0
            assert quantum_fisher_information(H, H) < 1e-20


# ---------- Arguments ----------
def test_invalid_arguments():
    H, ring = random_hamiltonian(3), IsingChain(L=3, J=1.0, h=0.5, pbc=True)
    state = GaussianState.random(3, pure=False, rng=0)
    for wrong in (H.A, GaussianSum.thermal(ring, 1.0)):
        with pytest.raises(TypeError, match="state_or_H must be a GaussianState, a FermionicHam"):
            quantum_fisher_information(wrong, H)
    with pytest.raises(TypeError, match="H1 must be a FermionicHamiltonian"):
        quantum_fisher_information(H, H.A)
    for first in (state, H, ring):
        with pytest.raises(ValueError, match="same number of sites"):
            quantum_fisher_information(first, random_hamiltonian(4))
    with pytest.raises(TypeError, match="beta is only for a Hamiltonian"):
        quantum_fisher_information(state, H, beta=1.0)
    with pytest.raises(TypeError, match="not Gaussian"):
        quantum_fisher_information(ring, ring, beta=1.0)
    for beta in (-1.0, np.nan):
        with pytest.raises(ValueError, match="beta must be between 0 and infinity"):
            quantum_fisher_information(H, H, beta=beta)
    with pytest.raises(TypeError):
        quantum_fisher_information(H, H, 1.0)
    with pytest.raises(ValueError, match="no definite parity"):
        quantum_fisher_information(state, ring)
    for H1 in (ring, ring.even):  # H acts on both parities
        for beta in (1.0, np.inf):
            with pytest.raises(ValueError, match="Build H with pbc=True too"):
                quantum_fisher_information(H, H1, beta=beta)
