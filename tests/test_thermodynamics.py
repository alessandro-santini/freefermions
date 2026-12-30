"""Thermodynamics of quadratic Hamiltonians and of periodic spin chains, against exact spectra."""

import warnings

import exact
import numpy as np
import pytest
from test_states import ZERO_MODES, exact_hamiltonian, random_hamiltonian

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    LongRangeKitaevChain,
    PeriodicSpinChain,
    XYChain,
    expect,
)
from freefermions import thermodynamics as th

SIZES = [2, 3, 4, 5, 6]
BETAS = [0.0, 1e-3, 0.3, 2.0, 50.0, 1e4, 1e17, np.inf]
NAMES = ["log_partition_function", "free_energy", "internal_energy", "entropy", "specific_heat"]
FUNCTIONS = [getattr(th, name) for name in NAMES]

PERIODIC = {  # Jx, Jy, h
    "critical Ising, zero mode in the odd sector": (1.0, 0.0, 1.0),
    "disordered Ising, negative field": (1.0, 0.0, -1.5),
    "antiferromagnetic XY": (-1.0, 0.3, 0.4),
    "Ising without field, degenerate": (1.0, 0.0, 0.0),
    "XX without field, zero modes": (1.0, 1.0, 0.0),
    "XX without field, large couplings": (1e3, 1e3, 0.0),
}


@pytest.fixture(autouse=True)
def no_warnings():
    """Overflows and invalid operations are errors, and so are the other warnings of numpy."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


def close(x, y, scale=1.0, tol=1e-12):
    return x == y or abs(x - y) <= tol * max(1.0, abs(scale))


def matrix_hamiltonian(*energies):
    """Independent sites with these energies."""
    return FermionicHamiltonian(np.diag(energies), np.zeros((len(energies), len(energies))))


def check(H, levels, beta):
    """The five functions of (H, beta) against the exact energy levels."""
    log_z, energy, entropy, heat = exact.thermodynamics(levels, beta)
    size = np.abs(levels).max()
    # the rounding errors of the exact levels, multiplied by beta, until only the lowest is left
    noise = size * beta if 1 < beta <= 1e4 else size
    values = [function(H, beta) for function in FUNCTIONS]
    assert all(type(value) is float for value in values)
    assert close(values[0], log_z, size * max(1.0, beta))
    if 0 < beta < np.inf:
        assert close(values[1], -log_z / beta, size / min(1.0, beta))
    else:
        assert values[1] == -np.inf if beta == 0 else close(values[1], energy, size)
    assert close(values[2], energy, size)
    assert close(values[3], entropy, noise)
    assert close(values[4], heat / H.L, noise)  # per site


# ---------- Quadratic Hamiltonians ----------
@pytest.mark.parametrize("L", SIZES)
def test_quadratic_hamiltonians_match_the_exact_spectrum(L):
    H, open_chain = random_hamiltonian(L), XYChain(L, 1.0, 0.3, 0.6, pbc=False)
    spins = exact.xy_hamiltonian(L, 1.0, 0.3, 0.6, pbc=False)
    for beta in BETAS:
        check(H, np.linalg.eigvalsh(exact_hamiltonian(H).full()), beta)
        check(open_chain, np.linalg.eigvalsh(spins.full()), beta)


@pytest.mark.parametrize("H, modes", ZERO_MODES.values(), ids=ZERO_MODES.keys())
def test_zero_modes_keep_their_entropy_at_zero_temperature(H, modes):
    E0 = H.ground_state_energy()
    for beta in (1e17, np.inf):
        assert close(th.entropy(H, beta), modes * np.log(2))
        assert th.specific_heat(H, beta) == 0
        assert th.internal_energy(H, beta) == pytest.approx(E0, rel=1e-14)
        assert th.free_energy(H, beta) == pytest.approx(E0, rel=1e-14)


def test_energies_at_the_rounding_error_are_zero_and_larger_ones_are_not():
    # the largest energy is 2000, and the computed value of the two zero ones can be above 1e-14
    H = XYChain(50, 1e3, 1e3, 0.0, pbc=True).even
    for beta in (1e13, 1e15, np.inf):
        assert close(th.entropy(H, beta), 2 * np.log(2))
        assert th.specific_heat(H, beta) == 0
    # a mode with e = 1e-13 at beta e = 1
    H = matrix_hamiltonian(1.0, 1e-13)
    assert th.entropy(H, 1e13) == pytest.approx(
        np.log1p(np.exp(-2)) + 2 / (np.exp(2) + 1), rel=0.01
    )
    assert th.specific_heat(H, 1e13) == pytest.approx(np.cosh(1) ** -2 / 2, rel=0.01)


def test_extreme_temperatures():
    H = random_hamiltonian(5)
    for either in (H, PeriodicSpinChain(H, random_hamiltonian(5, 1))):
        E0 = th.internal_energy(either, np.inf)
        assert th.free_energy(either, 1e-320) == -np.inf
        for beta in (1e300, 1e308):
            log_z, *energies, entropy, heat = (function(either, beta) for function in FUNCTIONS)
            assert log_z == pytest.approx(-E0 * beta, rel=1e-14)
            assert energies == pytest.approx([E0, E0], rel=1e-14)
            assert entropy == heat == 0


def test_when_the_hamiltonian_vanishes_ln_z_is_finite_at_any_temperature():
    zero = matrix_hamiltonian(0.0, 0.0, 0.0)
    chain = PeriodicSpinChain(zero, zero)
    for beta in (0, 1.0, 1e300, np.inf):
        assert close(th.log_partition_function(zero, beta), 3 * np.log(2))
        assert close(th.log_partition_function(chain, beta), 3 * np.log(2))
        assert close(th.entropy(chain, beta), 3 * np.log(2))


@pytest.mark.parametrize(
    "H",
    [
        random_hamiltonian(6),
        exact.fermions(XYChain(6, 1.0, 1.0, 0.0, pbc=True).even),
        XYChain(60, 1.0, 0.2, 0.7, pbc=False),
    ],
    ids=["random", "zero modes", "long chain"],
)
def test_internal_energy_and_entropy_are_those_of_the_thermal_state(H):
    for beta in (0.0, 0.2, 3.0, 1e17, np.inf):
        state = GaussianState.thermal(H, beta)
        assert close(th.internal_energy(H, beta), expect(H, state), H.L, 1e-13)
        p = (1 + np.linalg.svd(state.covariance, compute_uv=False)[::2].clip(0, 1)) / 2
        q = 1 - p[p < 1]
        entropy = -np.sum(p * np.log(p)) - np.sum(q * np.log(q))
        assert close(th.entropy(H, beta), entropy, H.L)


def test_small_entropy_and_specific_heat_keep_their_relative_accuracy():
    # one mode with beta e = 50: with y = exp(-100), S = (1 + 100) y and C = 4 50^2 y
    H = matrix_hamiltonian(0.5)
    assert th.entropy(H, 100) == pytest.approx(101 * np.exp(-100.0), rel=1e-13, abs=0)
    assert th.specific_heat(H, 100) == pytest.approx(1e4 * np.exp(-100.0), rel=1e-13, abs=0)
    # the same in two identical sectors, with one more mode that is always empty
    H = matrix_hamiltonian(0.5, 50.0)
    chain = PeriodicSpinChain(H, H)
    assert th.entropy(chain, 100) == pytest.approx(101 * np.exp(-100.0), rel=1e-12, abs=0)
    assert th.specific_heat(chain, 100) == pytest.approx(1e4 * np.exp(-100.0) / 2, rel=1e-12, abs=0)


def test_the_specific_heat_per_site_does_not_grow_with_the_chain():
    # the integral of [beta e(k) / cosh(beta e(k))]^2 over k / 2 pi, for h = 1.5 and beta = 0.7
    k = 2 * np.pi * np.arange(4096) / 4096
    x = 0.7 * np.sqrt((1.5 - np.cos(k)) ** 2 + np.sin(k) ** 2)
    expected = np.mean((x / np.cosh(x)) ** 2)
    for L in (50, 100, 400):
        chain = XYChain(L, 1.0, 0.0, 1.5, pbc=True)
        assert th.specific_heat(chain, 0.7) == pytest.approx(expected, rel=1e-6)
        assert th.specific_heat(chain.even, 0.7) == pytest.approx(expected, rel=1e-6)
        opened = th.specific_heat(XYChain(L, 1.0, 0.0, 1.5, pbc=False), 0.7)
        assert opened == pytest.approx(expected, rel=1 / L)


def test_quantities_are_the_derivatives_of_the_partition_function():
    beta, step = 0.4, 1e-4
    H = XYChain(30, 1.0, 0.3, 0.6, pbc=False)
    chain = XYChain(5, 1.0, 0.3, 0.6, pbc=True)
    log_z, free, energy, entropy, heat = FUNCTIONS
    for either in (H, chain):

        def derivative(f, x, either=either):
            return (f(either, x + step) - f(either, x - step)) / (2 * step)

        assert energy(either, beta) == pytest.approx(-derivative(log_z, beta), rel=1e-7)
        slope = -(beta**2) * derivative(energy, beta) / either.L
        assert heat(either, beta) == pytest.approx(slope, rel=1e-7)
        slope = derivative(lambda H, t: free(H, 1 / t), 1 / beta)
        assert entropy(either, beta) == pytest.approx(-slope, rel=1e-7)


# ---------- Periodic spin chains ----------
@pytest.mark.parametrize("L", [1, *SIZES])
def test_projection_of_random_hamiltonians_matches_the_exact_spectrum(L):
    for seed in range(4):
        sectors = random_hamiltonian(L, seed), random_hamiltonian(L, seed + 10)
        levels = np.concatenate(
            [exact.levels_by_parity(exact_hamiltonian(H), L)[p] for p, H in enumerate(sectors)]
        )
        chain = PeriodicSpinChain(*sectors)
        for beta in BETAS:
            check(chain, levels, beta)


@pytest.mark.parametrize("couplings", PERIODIC.values(), ids=PERIODIC.keys())
@pytest.mark.parametrize("L", SIZES)
def test_periodic_spin_chains_match_the_exact_spectrum(L, couplings):
    levels = np.linalg.eigvalsh(exact.xy_hamiltonian(L, *couplings, pbc=True).full())
    chain = XYChain(L, *couplings, pbc=True)
    for beta in BETAS:
        check(chain, levels, beta)


def test_periodic_kitaev_chain_matches_the_exact_spectrum():
    H = exact.kitaev_cluster_hamiltonian(6, 0.4, 1.5, 1.0, pbc=True, kac_normalize=True)
    chain = LongRangeKitaevChain(6, J=1.0, h=0.4, alpha=1.5, pbc=True, kac_normalize=True)
    for beta in BETAS:
        check(chain, np.linalg.eigvalsh(H.full()), beta)


def test_the_projections_of_one_hamiltonian_add_up_to_it():
    for H in (random_hamiltonian(7), XYChain(200, 1.0, 0.0, 0.5, pbc=False)):
        for beta in (0.0, 0.3, 2.0, 50.0, 1e4):
            for function in FUNCTIONS:
                scale = H.L * max(beta, 1 / beta) if beta else H.L
                assert close(
                    function(PeriodicSpinChain(H, H), beta), function(H, beta), scale, 1e-13
                )


def test_the_two_ground_states_of_a_long_ordered_periodic_chain_are_degenerate():
    # the splitting is below the rounding error of the energies, which differ by about 1e-14
    chain = XYChain(100, 1.0, 0.1, 0.3, pbc=True)
    E0 = min(chain.sector_energies())
    for beta in (1e12, 1e13, 1e14, 1e15, 1e17, np.inf):
        assert th.specific_heat(chain, beta) == 0
        assert close(th.entropy(chain, beta), np.log(2))
        assert th.free_energy(chain, beta) == pytest.approx(E0, rel=1e-13)


@pytest.mark.parametrize(
    "L, distance, error", [(20, 2.1490402067533643e-07, 1e-6), (36, 2.41117999864861e-12, 0.05)]
)
def test_a_splitting_above_the_rounding_error_is_resolved(L, distance, error):
    # distance of the two lowest levels from the energies of the momenta, with 60 digits; for L = 36
    # its rounding error is about 1 %
    chain = XYChain(L, 1.0, 0.0, 0.5, pbc=True)
    beta = 2 / distance  # beta e = 1 for a single mode with 2 e = distance
    assert th.specific_heat(chain, beta) == pytest.approx(np.cosh(1) ** -2 / L, rel=error)
    entropy = np.log1p(np.exp(-2)) + 2 / (np.exp(2) + 1)
    assert th.entropy(chain, beta) == pytest.approx(entropy, rel=error)


def one_site(a):
    return FermionicHamiltonian(np.array([[a]]), np.zeros((1, 1)))


@pytest.mark.parametrize("distance, degenerate", [(6, True), (12, False)])
def test_two_levels_are_degenerate_below_8_L_machine_precisions(distance, degenerate):
    distance *= np.finfo(float).eps
    # one site: the lowest levels of the two sectors are -1 and -1 + distance
    chain = PeriodicSpinChain(one_site(1.0), one_site(distance - 1.0))
    assert np.isclose(th.entropy(chain, np.inf), np.log(2) if degenerate else 0)
    C = th.specific_heat(chain, 2 / distance)
    assert np.isclose(C, 0 if degenerate else 1 / np.cosh(1) ** 2)


def test_ln_z_at_zero_temperature_has_the_sign_of_the_lowest_level():
    # one site with n = 0 in the even sector and n = 1 in the odd one: the levels are 1 and 2
    even, odd = one_site(-1.0), one_site(2.0)
    assert th.log_partition_function(PeriodicSpinChain(even, odd), np.inf) == -np.inf
    assert th.log_partition_function(PeriodicSpinChain(odd, even), np.inf) == np.inf


def test_lowest_level_zero_in_a_hamiltonian_that_does_not_vanish():
    # one site: the levels are 0 in the even sector and 0.7 in the odd one
    chain = PeriodicSpinChain(matrix_hamiltonian(0.0), matrix_hamiltonian(0.7))
    for beta in (1e3, 1e17, np.inf):
        for function in FUNCTIONS:
            assert abs(function(chain, beta)) < 1e-290  # exp(-700) = 1e-304


# ---------- Errors ----------
@pytest.mark.parametrize("beta", [-0.1, -np.inf, np.nan])
def test_an_invalid_beta_is_rejected(beta):
    H = random_hamiltonian(2)
    for either in (H, PeriodicSpinChain(H, H)):
        for function in FUNCTIONS:
            with pytest.raises(ValueError, match="beta"):
                function(either, beta)


def test_wrong_arguments_are_named():
    H = random_hamiltonian(2)
    for function in FUNCTIONS:
        for either in (H, PeriodicSpinChain(H, H)):
            with pytest.raises(TypeError, match="beta must be a real number, got 1j"):
                function(either, 1j)
        for wrong in (GaussianState.random(2, rng=0), (H, H)):
            with pytest.raises(TypeError, match="H must be a FermionicHamiltonian"):
                function(wrong, 1.0)
