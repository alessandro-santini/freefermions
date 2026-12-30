"""The many-body levels and the eigenstates of a Hamiltonian, against exact diagonalization."""

import itertools

import exact
import numpy as np
import pytest
from test_sectors import cases, sectors
from test_states import ZERO_MODES, close, exact_hamiltonian, random_hamiltonian

from freefermions import (
    FermionicHamiltonian,
    Floquet,
    GaussianState,
    IsingChain,
    PeriodicSpinChain,
    XYChain,
    expect,
    thermodynamics,
)


def one_site(h):
    return XYChain(1, 0.0, 0.0, h, pbc=True), exact.xy_hamiltonian(1, 0.0, 0.0, h, pbc=True)


def check_against_exact_levels(H, matrix, parity=None):
    """
    All the levels and the states of H, against those of a matrix of size 2^L.

    With a parity only the states of that parity. In a degenerate level the states depend on the
    choice of the modes: the sum of their projectors does not.
    """
    signs = np.diag(exact.qt.tensor([exact.qt.sigmaz()] * H.L).full()).real
    kept = np.ones(len(signs), bool) if parity is None else signs == (-1) ** parity
    levels, vectors = np.linalg.eigh(matrix.full()[np.ix_(kept, kept)])
    energies, states = H.eigenstates(parity=parity)
    tol = 1e-13 * max(1, levels.max())
    assert close(energies, levels, tol) and np.all(np.diff(energies) >= 0)
    assert np.array_equal(H.eigenenergies(parity=parity), energies)
    assert np.isclose(energies[0], H.ground_state_energy() if parity is None else levels[0])
    assert all(state.is_pure for state in states)
    assert close([expect(H, state) for state in states], energies, tol)

    rho = [exact.gaussian_state(state.covariance).full()[np.ix_(kept, kept)] for state in states]
    edges = [0, *(np.flatnonzero(np.diff(levels) > 1e-9) + 1), len(levels)]
    for start, end in itertools.pairwise(edges):
        projector = vectors[:, start:end] @ vectors[:, start:end].conj().T
        assert close(sum(rho[start:end]), projector, 1e-9)
    return len(edges) - 1 < len(levels)  # whether there is a degenerate level


# ---------- All the levels and the states ----------
@pytest.mark.parametrize("L", range(1, 7))
def test_all_the_eigenstates_of_random_hamiltonians(L):
    H = random_hamiltonian(L)
    for parity in (None, 0, 1):
        check_against_exact_levels(H, exact_hamiltonian(H), parity)


@pytest.mark.parametrize("H", [H for H, _ in ZERO_MODES.values()], ids=ZERO_MODES.keys())
def test_all_the_eigenstates_with_zero_modes(H):
    for parity in (None, 0, 1):
        assert check_against_exact_levels(H, exact_hamiltonian(H), parity)


@pytest.mark.parametrize("L", range(1, 6))
def test_all_the_eigenstates_of_periodic_chains(L):
    vacua, zero_modes, degenerate = set(), 0, 0
    for chain, spins in [one_site(0.7), one_site(-0.7), one_site(0.0)] if L == 1 else cases(L):
        degenerate += check_against_exact_levels(chain, spins)
        for parity, H in enumerate(sectors(chain)):
            vacua.add((parity, H.vacuum_parity()))
            zero_modes += H.energies[0] < 1e-12
            check_against_exact_levels(chain, spins, parity)
            E = chain.eigenenergies(parity=parity)
            assert E[0] == chain.sector_energies()[parity]
            for same in (H.eigenenergies(), H.eigenenergies(parity=parity)):
                assert np.array_equal(same, E)
            assert all(
                np.isclose(state.parity_expectation, (-1) ** parity) for state in H.eigenstates()[1]
            )
    assert zero_modes and degenerate and len(vacua) == 4


def test_the_levels_give_the_partition_function():
    for H in (random_hamiltonian(6), next(cases(6))[0], IsingChain(6, 1.0, 1.0, pbc=True)):
        levels = H.eigenenergies()
        for beta in (0.0, 0.7, 5.0):
            log_z = np.logaddexp.reduce(-beta * levels)
            assert np.isclose(log_z, thermodynamics.log_partition_function(H, beta), rtol=1e-13)


def test_the_first_state_is_the_ground_state():
    for H in (random_hamiltonian(5), *(chain for chain, _ in itertools.islice(cases(5), 6))):
        (E,), (state,) = H.eigenstates(eigvals=1)
        assert H.ground_state_energy() == E
        assert close(state.covariance, GaussianState.ground(H).covariance)


def test_the_states_of_a_hamiltonian_are_orthogonal():
    for H in (random_hamiltonian(4), next(cases(4))[0]):
        states = H.eigenstates()[1]
        assert close([[a.overlap(b) for a in states] for b in states], np.eye(16))


# ---------- Some of the levels ----------
def test_the_lowest_levels_are_the_first_of_all():
    for H in (random_hamiltonian(5), next(cases(5))[0], IsingChain(5, 1.0, 1.0, pbc=True)):
        for parity, total in ((None, 32), (0, 16), (1, 16)):
            E, states = H.eigenstates(parity=parity)
            for eigvals in (1, 2, 7, total):
                some, their_states = H.eigenstates(eigvals=eigvals, parity=parity)
                assert np.array_equal(some, E[:eigvals]) and len(their_states) == eigvals
                assert np.array_equal(H.eigenenergies(eigvals=eigvals, parity=parity), some)
                for a, b in zip(their_states, states, strict=False):  # also for equal levels
                    assert np.array_equal(a.covariance, b.covariance)
            with pytest.raises(ValueError, match=f"1 and {total}, .*got {total + 1}$"):
                H.eigenenergies(eigvals=total + 1, parity=parity)


@pytest.mark.parametrize("pbc", [False, True])
def test_a_long_chain(pbc):
    # the lowest levels hold at most three excitations, whose sums are enumerated here
    H = XYChain(200, 1.0, 0.3, 2.0, pbc=pbc)
    expected = []
    for h, parity in zip(sectors(H), (0, 1), strict=True) if pbc else ((H, None),):
        costs = h.excitation_energies
        sums = [np.zeros(1), costs]
        sums += [
            np.sum(costs[np.array([*itertools.combinations(range(n), r)])], axis=1)
            for r, n in ((2, 200), (3, 60))
        ]
        if parity is not None:
            sums = sums[parity::2]  # both vacua are even
            assert h.vacuum_parity() == 0
        expected.append(np.concatenate(sums) - h.energies.sum())
    expected = np.sort(np.concatenate(expected))[:1000]
    levels = H.eigenenergies(eigvals=1000)
    assert close(levels, expected, 1e-11) and np.all(np.diff(levels) >= 0)


def test_the_two_ground_states_of_a_long_ordered_chain():
    E, states = IsingChain(100, 1.0, 0.5, pbc=True).eigenstates(eigvals=3)
    assert E[1] - E[0] < 1e-12 and np.isclose(E[2] - E[0], 2.0, atol=1e-2)
    assert sorted(round(state.parity_expectation) for state in states[:2]) == [-1, 1]


# ---------- One choice of the excitations ----------
def test_an_excited_state_is_an_eigenstate():
    H = random_hamiltonian(4)
    matrix = exact_hamiltonian(H).full()
    for r in range(5):
        for modes in itertools.combinations(range(4), r):
            state = H.excited_state(modes)
            rho = exact.gaussian_state(state.covariance).full()
            energy = H.ground_state_energy() + H.excitation_energies[[*modes]].sum()
            assert close(matrix @ rho, energy * rho, 1e-11)
            # with a period this short the energies are not folded
            assert close(Floquet(H, 0.05).eigenstate(modes).covariance, state.covariance, 1e-11)
    assert close(H.excited_state([]).covariance, GaussianState.ground(H).covariance)


def test_an_excited_state_of_a_sector_has_its_parity():
    for chain, _ in cases(4):
        for parity, H in enumerate(sectors(chain)):
            fermions = exact.fermions(H)
            for modes in ([], [0], [2], [0, 1], [3, 1, 2]):
                if (H.vacuum_parity() + len(modes)) % 2 == parity:
                    state = H.excited_state(modes)
                    assert np.isclose(state.parity_expectation, (-1) ** parity)
                    same = fermions.excited_state(modes).covariance
                    assert np.array_equal(state.covariance, same)
                else:
                    with pytest.raises(ValueError, match="add or remove one"):
                        H.excited_state(modes)
        with pytest.raises(AttributeError, match=r"H\.even and H\.odd"):
            chain.excited_state([0])


# ---------- Wrong arguments ----------
@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ({"eigvals": -1}, ValueError, "eigvals must be"),
        ({"eigvals": 2.0}, TypeError, "eigvals must be an integer"),
        ({"eigvals": True}, TypeError, "eigvals must be an integer"),
        ({"parity": 2}, ValueError, "parity must be None, 0"),
        ({"parity": "even"}, ValueError, "parity must be None, 0"),
    ],
)
def test_wrong_arguments(arguments, error, message):
    for H in (random_hamiltonian(3), IsingChain(3, 1.0, 0.5, pbc=True)):
        for levels in (H.eigenenergies, H.eigenstates):
            with pytest.raises(error, match=message):
                levels(**arguments)


def test_the_modes_must_be_a_list():
    H = random_hamiltonian(3)
    for state in (H.excited_state, Floquet(H, 1.0).eigenstate):
        with pytest.raises(TypeError, match="modes must be a list of integers, got 1"):
            state(1)


def test_a_sector_has_no_levels_of_the_other_parity():
    for parity, H in enumerate(sectors(IsingChain(3, 1.0, 0.5, pbc=True))):
        with pytest.raises(ValueError, match="sector of a periodic spin chain"):
            H.eigenenergies(eigvals=1, parity=1 - parity)


def test_all_the_levels_only_of_short_chains():
    one = FermionicHamiltonian(np.eye(200), np.zeros((200, 200)))
    for H in (one, PeriodicSpinChain(one, one)):
        for levels in (H.eigenenergies, H.eigenstates):
            for arguments in ({}, {"parity": 0}):
                with pytest.raises(ValueError, match=r"200 sites.*give eigvals"):
                    levels(**arguments)
        assert close(H.eigenenergies(eigvals=300), [-200.0] + [-198.0] * 200 + [-196.0] * 99)


def test_the_longest_chains_with_all_the_levels():
    for pbc in (False, True):
        with pytest.raises(ValueError, match=r"with 21 sites.*only up to 20 sites"):
            IsingChain(21, 1.0, 0.5, pbc=pbc).eigenenergies()
        with pytest.raises(ValueError, match=r"with 15 sites.*only up to 14 sites"):
            IsingChain(15, 1.0, 0.5, pbc=pbc).eigenstates()
