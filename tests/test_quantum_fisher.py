"""Quantum Fisher information against exact density matrices, and against known results of long chains."""

import exact
import numpy as np
import pytest
import qutip as qt
from test_states import close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import FermionicHamiltonian, GaussianState, GaussianSum, IsingChain
from freefermions.quantum_info import fidelity, quantum_fisher_information


def random_antisymmetric(L, seed=0):
    X = np.random.default_rng([L, seed]).normal(size=(2 * L, 2 * L))
    return X - X.T


def covariance_of(*lam):
    return np.kron(np.diag(lam), [[0.0, 1.0], [-1.0, 0.0]])


def rotation(L, seed=0):
    return np.linalg.qr(np.random.default_rng([L, seed]).normal(size=(2 * L, 2 * L)))[0]


def rotated(M, seed=0):
    O = rotation(len(M) // 2, seed)
    return O @ M @ O.T


def states_of(L):
    """(name, Gaussian state): pure, thermal, evolved, reduced, partly pure and maximally mixed."""
    named = [(f"state {n}", state) for n, (state, _) in enumerate(some_states(L))]
    larger = GaussianState.ground(random_hamiltonian(L + 2, seed=3))
    named.append(("random", GaussianState.random(L, pure=False, rng=4)))
    named.append(("reduced", larger.ptrace(range(1, L + 1))))
    lam = [1.0, 0.4, 1.0, 0.0][:L]
    named.append(("partly pure", GaussianState.from_covariance(rotated(covariance_of(*lam)))))
    named.append(("maximally mixed", GaussianState.thermal(random_hamiltonian(L), 0)))
    return named


def exact_fisher(rho, drho):
    """2 sum_ij |<i|drho|j>|^2 / (p_i + p_j), without the terms where both probabilities vanish."""
    p, vectors = np.linalg.eigh(rho)
    elements = np.abs(vectors.conj().T @ drho @ vectors) ** 2
    sums = p[:, None] + p
    kept = sums > 1e-13
    assert (
        elements[~kept].max(initial=0) < 1e-25
    )  # otherwise the quantum Fisher information is infinite
    return 2 * (elements[kept] / sums[kept]).sum()


def exact_derivative(M, dM):
    """
    Derivative of the density matrix along M + x dM.

    Its elements are polynomials of x of degree L at most, for which this difference is exact if L <= 4.
    """
    d = 1 / np.linalg.norm(dM, 2)  # M + x dM stays of order one
    rho = {n: exact.gaussian_state(M + n * d * dM).full() for n in (-2, -1, 1, 2)}
    return (8 * (rho[1] - rho[-1]) - (rho[2] - rho[-2])) / (12 * d)


def commutator(H, M):
    """dM/dt = [N, M] of the evolution with H."""
    L = H.L
    D = np.zeros((2 * L, 2 * L), dtype=complex)  # (c, c†) = D γ, with c_j = (a_j + i b_j) / 2
    j = np.arange(L)
    D[j, 2 * j], D[j, 2 * j + 1] = 0.5, 0.5j
    D[L + j, 2 * j], D[L + j, 2 * j + 1] = 0.5, -0.5j
    N = (-4j * D.conj().T @ H.bdg_matrix @ D).real
    return N @ M - M @ N


# ---------- Against exact density matrices ----------
@pytest.mark.parametrize("L", [2, 3, 4])
def test_generator_matches_the_exact_density_matrix(L):
    H = random_hamiltonian(L, seed=2)
    G = exact_hamiltonian(H).full()
    for name, state in states_of(L):
        rho = exact.gaussian_state(state.covariance).full()
        expected = exact_fisher(rho, -1j * (G @ rho - rho @ G))
        value = quantum_fisher_information(state, H)
        assert isinstance(value, float)
        assert close(value / max(expected, 1), expected / max(expected, 1), 1e-12), name
        # the same family from the derivative of its covariance matrix
        dM = commutator(H, state.covariance)
        value = quantum_fisher_information(state, derivative=dM)
        assert close(value / max(expected, 1), expected / max(expected, 1), 1e-12), name


@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_derivative_matches_the_exact_density_matrix(L):
    states = [("thermal", GaussianState.thermal(random_hamiltonian(L), 0.3))]
    states += [("random", GaussianState.random(L, pure=False, rng=4))]
    states += [("maximally mixed", GaussianState.thermal(random_hamiltonian(L), 0))]
    # half of a pure state: all its modes are mixed
    states += [("reduced", GaussianState.ground(random_hamiltonian(2 * L)).ptrace(range(L)))]
    for name, state in states:
        dM = random_antisymmetric(L)  # any one is the derivative of a family, if no mode is pure
        rho = exact.gaussian_state(state.covariance).full()
        expected = exact_fisher(rho, exact_derivative(state.covariance, dM))
        value = quantum_fisher_information(state, derivative=dM)
        assert close(value / expected, 1, 1e-10), name


@pytest.mark.parametrize("L", [1, 2, 3, 4])
def test_derivative_of_a_reduced_state(L):
    """The first L sites of an evolving pure state of L + 2. For L = 3 and 4 some modes stay pure."""
    H0, H = random_hamiltonian(L + 2), random_hamiltonian(L + 2, seed=2)
    whole = GaussianState.ground(H0)
    M, block = whole.covariance, whole.ptrace(range(L))
    dM = commutator(H, M)[: 2 * L, : 2 * L]
    drho = exact_derivative(block.covariance, dM)
    expected = exact_fisher(exact.gaussian_state(block.covariance).full(), drho)
    value = quantum_fisher_information(block, derivative=dM)
    assert close(value / expected, 1, 1e-10)
    assert value < quantum_fisher_information(whole, H)  # the part knows less than the whole


def test_derivative_of_a_partly_pure_state():
    """The two pure modes rotate, and the other two rotate and change their occupations."""
    M = rotated(covariance_of(1.0, 1.0, 0.4, 0.0))
    change = np.zeros((8, 8))
    change[4:, 4:] = random_antisymmetric(2)
    dM = commutator(random_hamiltonian(4, seed=2), M) + rotated(change)
    expected = exact_fisher(exact.gaussian_state(M).full(), exact_derivative(M, dM))
    value = quantum_fisher_information(GaussianState.from_covariance(M), derivative=dM)
    assert close(value / expected, 1, 1e-12)


@pytest.mark.parametrize("L", [2, 3, 4])
def test_pure_states_give_four_times_the_variance(L):
    H = random_hamiltonian(L, seed=2)
    G = exact_hamiltonian(H)
    for parity in (0, 1):
        psi = exact.lowest_state_by_parity(exact_hamiltonian(random_hamiltonian(L)), L, parity)
        state = GaussianState.ground(random_hamiltonian(L), parity)
        value = quantum_fisher_information(state, H)
        assert close(value / (4 * qt.variance(G, psi)), 1, 1e-12)


@pytest.mark.parametrize("pbc", [False, True])
def test_generator_on_a_periodic_spin_chain(pbc):
    """The generator is the Hamiltonian of the spins, on a state of each parity."""
    L = 4
    G = exact.xy_hamiltonian(L, 1.0, 0.0, 0.6, pbc)
    H = IsingChain(L=L, J=1.0, h=0.6, pbc=pbc)
    for parity in (0, 1):
        H0 = random_hamiltonian(L)
        psi = exact.lowest_state_by_parity(exact_hamiltonian(H0), L, parity)
        value = quantum_fisher_information(GaussianState.ground(H0, parity), H)
        assert close(value / (4 * qt.variance(G, psi)), 1, 1e-12)


# ---------- Properties ----------
def test_fidelity_of_nearby_states():
    """f^2 = 1 - F d^2 / 4, for the thermal states and the ground states of A + x A', B + x B'."""
    H, H1, d = random_hamiltonian(6), random_hamiltonian(6, seed=1), 1e-3

    def moved(x):
        return FermionicHamiltonian(H.A + x * H1.A, H.B + x * H1.B)

    for family in (
        lambda x: GaussianState.thermal(moved(x), 0.3),
        lambda x: GaussianState.ground(moved(x), 0),
    ):
        dM = (family(1e-5).covariance - family(-1e-5).covariance) / 2e-5
        value = quantum_fisher_information(family(0), derivative=dM)
        # states at the same distance on the two sides: the next correction is of order d^2
        from_fidelity = 4 * (1 - fidelity(family(-d / 2), family(d / 2)) ** 2) / d**2
        assert close(from_fidelity / value, 1, 1e-4)


def test_independent_parts_add_up():
    first, second = random_hamiltonian(2, seed=2), random_hamiltonian(3, seed=2)
    pairs = [(GaussianState.random(H.L, pure=False, rng=1), H) for H in (first, second)]

    def together(x, y):
        return np.block([[x, np.zeros((len(x), len(y)))], [np.zeros((len(y), len(x))), y]])

    M = together(*(state.covariance for state, _ in pairs))
    H = FermionicHamiltonian(together(first.A, second.A), together(first.B, second.B))
    value = quantum_fisher_information(GaussianState.from_covariance(M), H)
    parts = sum(quantum_fisher_information(state, H) for state, H in pairs)
    assert close(value / parts, 1, 1e-12)


def test_no_information():
    H = random_hamiltonian(5)
    for state in (GaussianState.thermal(H, 0.3), GaussianState.ground(H)):  # they commute with H
        assert 0 <= quantum_fisher_information(state, H) < 1e-24
        assert quantum_fisher_information(state, derivative=np.zeros((10, 10))) == 0


# ---------- Pure modes ----------
def test_a_mode_that_starts_to_be_occupied_gives_infinity():
    """One mode with the occupation x, for x >= 0: F = 1 / [x (1 - x)] grows without limit for x -> 0."""
    dM = covariance_of(-2.0)
    for x in (1e-2, 1e-6):
        state = GaussianState.from_covariance(covariance_of(1 - 2 * x))
        value = quantum_fisher_information(state, derivative=dM)
        assert close(value * x * (1 - x), 1, 1e-9)
    state = GaussianState.from_covariance(covariance_of(1.0))
    for sign in (1, -1):  # the mode is occupied for x < 0
        with pytest.warns(RuntimeWarning, match="starts to be occupied"):
            assert quantum_fisher_information(state, derivative=sign * dM) == np.inf


def test_the_occupied_mode_can_be_one_of_many():
    M = rotated(covariance_of(1.0, 1.0, 0.4, 1.0))
    dM = commutator(random_hamiltonian(4), M) + rotated(covariance_of(0.0, -0.01, 0.0, 0.0))
    with pytest.warns(RuntimeWarning, match="starts to be occupied"):
        value = quantum_fisher_information(GaussianState.from_covariance(M), derivative=dM)
    assert value == np.inf


def test_at_a_change_of_rank_the_information_is_not_continuous():
    """The occupation (1 - cos x) / 2 vanishes only at x = 0, where F jumps from 1 to 0."""
    for x, expected in ((1e-3, 1.0), (0.0, 0.0)):
        state = GaussianState.from_covariance(covariance_of(np.cos(x)))
        value = quantum_fisher_information(state, derivative=covariance_of(-np.sin(x)))
        assert close(value, expected, 1e-9)
    f = fidelity(*(GaussianState.from_covariance(covariance_of(np.cos(x))) for x in (0.0, 1e-3)))
    assert close(4 * (1 - f**2) / 1e-6, 1.0, 1e-6)


def test_a_derivative_that_no_family_of_states_has():
    state = GaussianState.random(4, rng=0)
    with pytest.raises(ValueError, match="no family of states"):
        quantum_fisher_information(state, derivative=random_antisymmetric(4))


def test_central_differences_of_pure_states():
    """An error of the derivative of order step^2 is not taken as an occupied mode."""
    H, H1 = random_hamiltonian(20), random_hamiltonian(20, seed=1)
    state = GaussianState.ground(H)
    expected = quantum_fisher_information(state, H1)
    step = 1e-5 / H1.energies.max()
    dM = (state.evolve(H1, step).covariance - state.evolve(H1, -step).covariance) / (2 * step)
    assert close(quantum_fisher_information(state, derivative=dM) / expected, 1, 1e-8)


@pytest.mark.parametrize("beta", [1.0, 3.0])
def test_a_large_step_with_almost_pure_modes_gives_a_warning(beta):
    """The error of the derivative is divided by 1 - λ_a λ_b, which is 1e-12 or less for some modes."""
    H, H1 = random_hamiltonian(20), random_hamiltonian(20, seed=1)
    state = GaussianState.thermal(H, beta)
    expected = quantum_fisher_information(state, H1)

    def difference(step):
        t = step / H1.energies.max()
        return (state.evolve(H1, t).covariance - state.evolve(H1, -t).covariance) / (2 * t)

    with pytest.warns(RuntimeWarning, match="almost pure"):
        assert quantum_fisher_information(state, derivative=difference(3e-3)) > 1.05 * expected
    assert close(quantum_fisher_information(state, derivative=difference(1e-5)) / expected, 1, 1e-8)


# ---------- Long chains ----------
def test_ground_state_of_the_periodic_ising_chain_against_the_field():
    """
    The pair of modes k and -k has the angle θ_k, tan θ_k = sin k / (h - J cos k), and F is the sum
    of (dθ_k / dh)^2 over the momenta k = (2n + 1) π / L between 0 and π.
    """
    L = 200
    k = (2 * np.arange(L // 2) + 1) * np.pi / L

    def covariance(h):
        H = IsingChain(L=L, J=1.0, h=h, pbc=True)
        return GaussianState.ground(H, parity=0).covariance

    for h in (0.5, 0.9, 1.0, 1.5):
        dM = (covariance(h + 1e-5) - covariance(h - 1e-5)) / 2e-5
        value = quantum_fisher_information(
            GaussianState.from_covariance(covariance(h)), derivative=dM
        )
        expected = (np.sin(k) ** 2 / (1 + h**2 - 2 * h * np.cos(k)) ** 2).sum()
        assert close(value / expected, 1, 1e-6)
        if h == 1:
            assert close(expected / (L * (L - 1) / 8), 1)
        elif h != 0.9:  # the infinite chain
            limit = 1 / (4 * (1 - h**2)) if h < 1 else 1 / (4 * h**2 * (h**2 - 1))
            assert close(value / L / limit, 1, 1e-6)


def test_the_temperature_of_a_long_chain():
    """For the thermal states against beta F is the variance of H, sum_k ε_k^2 / cosh(beta ε_k)^2."""
    H = IsingChain(L=100, J=1.0, h=1.0, pbc=False)
    for beta in (0.5, 5.0):
        warm, cold = (GaussianState.thermal(H, beta + x).covariance for x in (-1e-5, 1e-5))
        value = quantum_fisher_information(
            GaussianState.thermal(H, beta), derivative=(cold - warm) / 2e-5
        )
        assert close(value / (H.energies**2 / np.cosh(beta * H.energies) ** 2).sum(), 1, 1e-8)


# ---------- Arguments ----------
def test_invalid_arguments():
    state, H = GaussianState.random(3, pure=False, rng=0), random_hamiltonian(3)
    dM = random_antisymmetric(3)
    for arguments in ({}, {"generator": H, "derivative": dM}):
        with pytest.raises(TypeError, match="either a generator or a derivative"):
            quantum_fisher_information(state, **arguments)
    with pytest.raises(TypeError, match="state must be a GaussianState"):
        quantum_fisher_information(H, H)
    ring = IsingChain(L=3, J=1.0, h=0.5, pbc=True)
    with pytest.raises(TypeError, match="GaussianSum is not a Gaussian state"):
        quantum_fisher_information(GaussianSum.thermal(ring, 1.0), H)
    with pytest.raises(TypeError, match="generator must be a FermionicHamiltonian"):
        quantum_fisher_information(state, dM)
    with pytest.raises(ValueError, match="same number of sites"):
        quantum_fisher_information(state, random_hamiltonian(4))
    with pytest.raises(ValueError, match="no definite parity"):
        quantum_fisher_information(state, ring)
    for wrong, message in (
        (random_antisymmetric(2), "6 x 6"),
        (np.full((6, 6), np.nan), "finite"),
        (1j * dM, "real"),
        (np.abs(dM), "antisymmetric"),
    ):
        with pytest.raises(ValueError, match=message):
            quantum_fisher_information(state, derivative=wrong)


@pytest.mark.skipif(
    not hasattr(FermionicHamiltonian, "parity"), reason="the sectors have no parity here"
)
def test_a_sector_needs_a_state_of_its_parity():
    ring = IsingChain(L=4, J=1.0, h=0.5, pbc=True)
    state = GaussianState.ground(random_hamiltonian(4), 0)
    value = quantum_fisher_information(state, ring.even)
    assert value == quantum_fisher_information(state, ring)
    with pytest.raises(ValueError, match="odd sector"):
        quantum_fisher_information(state, ring.odd)
