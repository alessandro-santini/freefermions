"""Thermodynamics of quadratic Hamiltonians and of periodic spin chains, against exact spectra."""

import warnings

import exact
import numpy as np
import pytest
from test_states import ZERO_MODES, exact_hamiltonian, random_hamiltonian

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    LongRangeKitaevHamiltonian,
    XYHamiltonian,
    expect,
    ground_state_energy_and_parity,
    parity_sector_hamiltonians,
)
from freefermions import thermodynamics as th

SIZES = [2, 3, 4, 5, 6]
BETAS = [0.0, 1e-3, 0.3, 2.0, 50.0, 1e4, 1e17, np.inf]
NAMES = ["log_partition_function", "free_energy", "internal_energy", "entropy", "specific_heat"]
FUNCTIONS = [getattr(th, name) for name in NAMES]
PROJECTED = [getattr(th, f"projected_{name}") for name in NAMES]

RINGS = {  # Jx, Jy, hz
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


def check(functions, args, levels, beta):
    """The five functions of (*args, beta) against the exact energy levels."""
    log_z, energy, entropy, heat = exact.thermodynamics(levels, beta)
    size = np.abs(levels).max()
    # the rounding errors of the exact levels, multiplied by beta, until only the lowest is left
    noise = size * beta if 1 < beta <= 1e4 else size
    values = [function(*args, beta) for function in functions]
    assert all(type(value) is float for value in values)
    assert close(values[0], log_z, size * max(1.0, beta))
    if 0 < beta < np.inf:
        assert close(values[1], -log_z / beta, size / min(1.0, beta))
    else:
        assert values[1] == -np.inf if beta == 0 else close(values[1], energy, size)
    assert close(values[2], energy, size)
    assert close(values[3], entropy, noise)
    assert close(values[4], heat, noise)


# ---------- Quadratic Hamiltonians ----------
@pytest.mark.parametrize("L", SIZES)
def test_quadratic_hamiltonians_match_the_exact_spectrum(L):
    H, open_chain = random_hamiltonian(L), XYHamiltonian(L, 1.0, 0.3, 0.6, pbc=False)
    spins = exact.xy_hamiltonian(L, 1.0, 0.3, 0.6, pbc=False)
    for beta in BETAS:
        check(FUNCTIONS, (H,), np.linalg.eigvalsh(exact_hamiltonian(H).full()), beta)
        check(FUNCTIONS, (open_chain,), np.linalg.eigvalsh(spins.full()), beta)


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
    H = XYHamiltonian(50, 1e3, 1e3, 0.0)
    for beta in (1e13, 1e15, np.inf):
        assert close(th.entropy(H, beta), 2 * np.log(2))
        assert th.specific_heat(H, beta) == 0
    # a mode with e = 1e-13 at beta e = 1
    H = matrix_hamiltonian(1.0, 1e-13)
    assert th.entropy(H, 1e13) == pytest.approx(
        np.log1p(np.exp(-2)) + 2 / (np.exp(2) + 1), rel=0.01
    )
    assert th.specific_heat(H, 1e13) == pytest.approx(np.cosh(1) ** -2, rel=0.01)


def test_extreme_temperatures():
    H = random_hamiltonian(5)
    sectors = H, random_hamiltonian(5, 1)
    for functions, args in ((FUNCTIONS, (H,)), (PROJECTED, sectors)):
        E0 = functions[2](*args, np.inf)
        assert functions[1](*args, 1e-320) == -np.inf
        for beta in (1e300, 1e308):
            log_z, *energies, entropy, heat = (function(*args, beta) for function in functions)
            assert log_z == pytest.approx(-E0 * beta, rel=1e-14)
            assert energies == pytest.approx([E0, E0], rel=1e-14)
            assert entropy == heat == 0


def test_when_the_hamiltonian_vanishes_ln_z_is_finite_at_any_temperature():
    zero = matrix_hamiltonian(0.0, 0.0, 0.0)
    for beta in (0, 1.0, 1e300, np.inf):
        assert close(th.log_partition_function(zero, beta), 3 * np.log(2))
        assert close(th.projected_log_partition_function(zero, zero, beta), 3 * np.log(2))
        assert close(th.projected_entropy(zero, zero, beta), 3 * np.log(2))


@pytest.mark.parametrize(
    "H",
    [
        random_hamiltonian(6),
        XYHamiltonian(6, 1.0, 1.0, 0.0),
        XYHamiltonian(60, 1.0, 0.2, 0.7, pbc=False),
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
    assert th.projected_entropy(H, H, 100) == pytest.approx(101 * np.exp(-100.0), rel=1e-12, abs=0)
    assert th.projected_specific_heat(H, H, 100) == pytest.approx(
        1e4 * np.exp(-100.0), rel=1e-12, abs=0
    )


def test_quantities_are_the_derivatives_of_the_partition_function():
    beta, step = 0.4, 1e-4
    H = XYHamiltonian(30, 1.0, 0.3, 0.6, pbc=False)
    sectors = parity_sector_hamiltonians(XYHamiltonian, 5, 1.0, 0.3, 0.6)
    for (log_z, free, energy, entropy, heat), args in ((FUNCTIONS, (H,)), (PROJECTED, sectors)):

        def derivative(f, x, args=args):
            return (f(*args, x + step) - f(*args, x - step)) / (2 * step)

        def free_of_temperature(*args_and_t, free=free):
            *args, t = args_and_t
            return free(*args, 1 / t)

        assert energy(*args, beta) == pytest.approx(-derivative(log_z, beta), rel=1e-7)
        assert heat(*args, beta) == pytest.approx(-(beta**2) * derivative(energy, beta), rel=1e-7)
        slope = derivative(free_of_temperature, 1 / beta)
        assert entropy(*args, beta) == pytest.approx(-slope, rel=1e-7)


# ---------- Periodic spin chains ----------
@pytest.mark.parametrize("L", [1, *SIZES])
def test_projection_of_random_hamiltonians_matches_the_exact_spectrum(L):
    for seed in range(4):
        sectors = random_hamiltonian(L, seed), random_hamiltonian(L, seed + 10)
        levels = np.concatenate(
            [exact.levels_by_parity(exact_hamiltonian(H), L)[p] for p, H in enumerate(sectors)]
        )
        for beta in BETAS:
            check(PROJECTED, sectors, levels, beta)


@pytest.mark.parametrize("couplings", RINGS.values(), ids=RINGS.keys())
@pytest.mark.parametrize("L", SIZES)
def test_periodic_spin_chains_match_the_exact_spectrum(L, couplings):
    levels = np.linalg.eigvalsh(exact.xy_hamiltonian(L, *couplings, pbc=True).full())
    sectors = parity_sector_hamiltonians(XYHamiltonian, L, *couplings)
    for beta in BETAS:
        check(PROJECTED, sectors, levels, beta)


def test_periodic_kitaev_chain_matches_the_exact_spectrum():
    H = exact.kitaev_cluster_hamiltonian(6, 0.4, 1.5, 1.0, pbc=True, kac_normalize=True)
    sectors = parity_sector_hamiltonians(LongRangeKitaevHamiltonian, 6, 0.4, 1.5)
    for beta in BETAS:
        check(PROJECTED, sectors, np.linalg.eigvalsh(H.full()), beta)


def test_the_projections_of_one_hamiltonian_add_up_to_it():
    for H in (random_hamiltonian(7), XYHamiltonian(200, 1.0, 0.0, 0.5, pbc=False)):
        for beta in (0.0, 0.3, 2.0, 50.0, 1e4):
            for projected, function in zip(PROJECTED, FUNCTIONS, strict=True):
                scale = H.L * max(beta, 1 / beta) if beta else H.L
                assert close(projected(H, H, beta), function(H, beta), scale, 1e-13)


def test_the_two_ground_states_of_a_long_ordered_ring_are_degenerate():
    # the splitting is below the rounding error of the energies, which differ by about 1e-14
    sectors = parity_sector_hamiltonians(XYHamiltonian, 100, 1.0, 0.1, 0.3)
    E0 = ground_state_energy_and_parity(XYHamiltonian, 100, 1.0, 0.1, 0.3)[0]
    for beta in (1e12, 1e13, 1e14, 1e15, 1e17, np.inf):
        assert th.projected_specific_heat(*sectors, beta) == 0
        assert close(th.projected_entropy(*sectors, beta), np.log(2))
        assert th.projected_free_energy(*sectors, beta) == pytest.approx(E0, rel=1e-13)


@pytest.mark.parametrize(
    "L, distance, error", [(20, 2.1490402067533643e-07, 1e-6), (36, 2.41117999864861e-12, 0.05)]
)
def test_a_splitting_above_the_rounding_error_is_resolved(L, distance, error):
    # distance of the two lowest levels from the energies of the momenta, with 60 digits; for L = 36
    # its rounding error is about 1 %
    sectors = parity_sector_hamiltonians(XYHamiltonian, L, 1.0, 0.0, 0.5)
    beta = 2 / distance  # beta e = 1 for a single mode with 2 e = distance
    assert th.projected_specific_heat(*sectors, beta) == pytest.approx(np.cosh(1) ** -2, rel=error)
    entropy = np.log1p(np.exp(-2)) + 2 / (np.exp(2) + 1)
    assert th.projected_entropy(*sectors, beta) == pytest.approx(entropy, rel=error)


def one_site(a):
    return FermionicHamiltonian(np.array([[a]]), np.zeros((1, 1)))


@pytest.mark.parametrize("distance, degenerate", [(6, True), (12, False)])
def test_two_levels_are_degenerate_below_8_L_machine_precisions(distance, degenerate):
    distance *= np.finfo(float).eps
    # one site: the lowest levels of the two sectors are -1 and -1 + distance
    even, odd = (one_site(a) for a in (1.0, distance - 1.0))
    assert np.isclose(th.projected_entropy(even, odd, np.inf), np.log(2) if degenerate else 0)
    C = th.projected_specific_heat(even, odd, 2 / distance)
    assert np.isclose(C, 0 if degenerate else 1 / np.cosh(1) ** 2)


def test_ln_z_at_zero_temperature_has_the_sign_of_the_lowest_level():
    # one site with n = 0 in the even sector and n = 1 in the odd one: the levels are 1 and 2
    even, odd = one_site(-1.0), one_site(2.0)
    assert th.projected_log_partition_function(even, odd, np.inf) == -np.inf
    assert th.projected_log_partition_function(odd, even, np.inf) == np.inf


def test_lowest_level_zero_in_a_hamiltonian_that_does_not_vanish():
    # one site: the levels are 0 in the even sector and 0.7 in the odd one
    sectors = matrix_hamiltonian(0.0), matrix_hamiltonian(0.7)
    for beta in (1e3, 1e17, np.inf):
        for function in PROJECTED:
            assert abs(function(*sectors, beta)) < 1e-290  # exp(-700) = 1e-304


# ---------- Errors ----------
@pytest.mark.parametrize("beta", [-0.1, -np.inf, np.nan])
def test_an_invalid_beta_is_rejected(beta):
    H = random_hamiltonian(2)
    for functions, args in ((FUNCTIONS, (H,)), (PROJECTED, (H, H))):
        for function in functions:
            with pytest.raises(ValueError, match="beta"):
                function(*args, beta)


def test_wrong_arguments_are_named():
    H = random_hamiltonian(2)
    for functions, args in ((FUNCTIONS, (H,)), (PROJECTED, (H, H))):
        for function in functions:
            with pytest.raises(TypeError, match="beta must be a real number, got 1j"):
                function(*args, 1j)
    for function in FUNCTIONS:
        with pytest.raises(TypeError, match="H must be a FermionicHamiltonian"):
            function(GaussianState.random(2, rng=0), 1.0)
    for function in PROJECTED:
        with pytest.raises(TypeError, match="H_even must be a FermionicHamiltonian"):
            function((H, H), H, 1.0)
        with pytest.raises(TypeError, match="H_odd must be a FermionicHamiltonian"):
            function(H, 1.0, 1.0)
        with pytest.raises(ValueError, match="same number of sites"):
            function(H, random_hamiltonian(3), 1.0)
