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
BETAS = [0.0, 1e-3, 0.3, 2.0, 50.0, 1e4]
FUNCTIONS = [
    th.log_partition_function,
    th.free_energy,
    th.internal_energy,
    th.entropy,
    th.specific_heat,
]
PROJECTED = [
    th.projected_log_partition_function,
    th.projected_internal_energy,
    th.projected_specific_heat,
]

RINGS = {  # Jx, Jy, hz
    "ordered Ising": (1.0, 0.0, 0.5),
    "critical Ising, zero mode in the odd sector": (1.0, 0.0, 1.0),
    "disordered Ising": (1.0, 0.0, 1.5),
    "negative field": (1.0, 0.0, -1.5),
    "antiferromagnetic": (-1.0, 0.3, 0.4),
    "XY": (1.0, 0.4, 0.3),
    "XX without field, zero modes": (1.0, 1.0, 0.0),
    "Ising without field, degenerate": (1.0, 0.0, 0.0),
    "XX without field, large couplings": (1e3, 1e3, 0.0),
}


@pytest.fixture(autouse=True)
def no_warnings():
    """Overflows and invalid operations are errors, and so are the other warnings of numpy."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        yield


def close(x, y, scale=1.0, tol=1e-12):
    return abs(x - y) <= tol * max(1.0, abs(scale))


def check_unprojected(H, levels, beta):
    log_z, energy, entropy, heat = exact.thermodynamics(levels, beta)
    size = np.abs(levels).max() * max(1.0, beta)
    assert close(th.log_partition_function(H, beta), log_z, size)
    assert close(th.internal_energy(H, beta), energy, size)
    assert close(th.entropy(H, beta), entropy, size)
    assert close(th.specific_heat(H, beta), heat, size)
    if beta > 0:
        assert close(th.free_energy(H, beta), -log_z / beta, size / min(1.0, beta))


def check_projected(sectors, levels, beta):
    log_z, energy, _, heat = exact.thermodynamics(levels, beta)
    size = np.abs(levels).max() * max(1.0, beta)
    assert close(th.projected_log_partition_function(*sectors, beta), log_z, size)
    assert close(th.projected_internal_energy(*sectors, beta), energy, size)
    assert close(th.projected_specific_heat(*sectors, beta), heat, size)


# ---------- Quadratic Hamiltonians ----------
@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("L", SIZES)
def test_random_hamiltonians_match_the_exact_spectrum(L, beta):
    H = random_hamiltonian(L)
    check_unprojected(H, np.linalg.eigvalsh(exact_hamiltonian(H).full()), beta)


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("L", SIZES)
def test_open_spin_chains_match_the_exact_spectrum(L, beta):
    levels = np.linalg.eigvalsh(exact.xy_hamiltonian(L, 1.0, 0.3, 0.6, pbc=False).full())
    check_unprojected(XYHamiltonian(L, 1.0, 0.3, 0.6, pbc=False), levels, beta)


@pytest.mark.parametrize("function", FUNCTIONS)
def test_results_are_floats(function):
    for beta in (0, 1, np.float32(0.5), np.inf):
        assert type(function(random_hamiltonian(3), beta)) is float


def test_infinite_temperature():
    H = random_hamiltonian(5)
    assert close(th.log_partition_function(H, 0), 5 * np.log(2))
    assert close(th.entropy(H, 0), 5 * np.log(2))
    assert th.internal_energy(H, 0) == th.specific_heat(H, 0) == 0
    assert th.free_energy(H, 0) == th.free_energy(H, 1e-320) == -np.inf


@pytest.mark.parametrize("beta", [1e4, 1e17, 1e300, 1e308, np.inf])
def test_zero_temperature_without_zero_modes(beta):
    H = random_hamiltonian(5)
    E0 = H.ground_state_energy()
    assert th.internal_energy(H, beta) == pytest.approx(E0, rel=1e-14)
    assert th.free_energy(H, beta) == pytest.approx(E0, rel=1e-14)
    assert th.entropy(H, beta) == th.specific_heat(H, beta) == 0
    with np.errstate(over="ignore"):
        assert th.log_partition_function(H, beta) == pytest.approx(
            np.float64(-E0) * beta, rel=1e-14
        )


@pytest.mark.parametrize("beta", [1e17, np.inf])
@pytest.mark.parametrize("H, modes", ZERO_MODES.values(), ids=ZERO_MODES.keys())
def test_zero_modes_keep_their_entropy_at_zero_temperature(H, modes, beta):
    assert close(th.entropy(H, beta), modes * np.log(2))
    assert th.specific_heat(H, beta) == 0
    E0 = H.ground_state_energy()
    assert th.internal_energy(H, beta) == pytest.approx(E0, rel=1e-14)
    assert th.free_energy(H, beta) == pytest.approx(E0, rel=1e-14)


def test_without_energies_the_partition_function_does_not_depend_on_temperature():
    H = FermionicHamiltonian(np.zeros((3, 3)), np.zeros((3, 3)))
    for beta in (0, 1.0, 1e300, np.inf):
        assert close(th.log_partition_function(H, beta), 3 * np.log(2))


def test_zero_modes_with_a_rounding_error_are_zero_modes():
    # one of the two energies comes out as 1e-14 and not as 0, as for GaussianState.thermal
    H = XYHamiltonian(50, 1e3, 1e3, 0.0)
    for beta in (1e13, 1e15, np.inf):
        assert close(th.entropy(H, beta), 2 * np.log(2))
        assert th.specific_heat(H, beta) == 0


@pytest.mark.parametrize("beta", [0.0, 0.2, 3.0, 1e17, np.inf])
def test_internal_energy_and_entropy_are_those_of_the_thermal_state(beta):
    for H in (
        random_hamiltonian(6),
        XYHamiltonian(6, 1.0, 1.0, 0.0),
        XYHamiltonian(60, 1.0, 0.2, 0.7, pbc=False),
    ):
        state = GaussianState.thermal(H, beta)
        assert close(th.internal_energy(H, beta), expect(H, state), H.L, 1e-13)
        p = (1 + np.linalg.svd(state.covariance, compute_uv=False)[::2].clip(0, 1)) / 2
        q = 1 - p[p < 1]
        entropy = -np.sum(p * np.log(p)) - np.sum(q * np.log(q))
        assert close(th.entropy(H, beta), entropy, H.L)


def test_small_entropy_and_specific_heat_keep_their_relative_accuracy():
    # one mode with beta e = 50: with y = exp(-100), S = (1 + 100) y and C = 4 50^2 y
    H = FermionicHamiltonian(np.array([[0.5]]), np.array([[0.0]]))
    assert th.entropy(H, 100) == pytest.approx(101 * np.exp(-100.0), rel=1e-13, abs=0)
    assert th.specific_heat(H, 100) == pytest.approx(1e4 * np.exp(-100.0), rel=1e-13, abs=0)


def test_quantities_are_the_derivatives_of_the_partition_function():
    beta, step = 0.4, 1e-4
    H = XYHamiltonian(30, 1.0, 0.3, 0.6, pbc=False)
    sectors = parity_sector_hamiltonians(XYHamiltonian, 5, 1.0, 0.3, 0.6)
    for args, log_z, energy, heat in (
        ((H,), th.log_partition_function, th.internal_energy, th.specific_heat),
        (sectors, *PROJECTED),
    ):

        def derivative(f, args=args):
            return (f(*args, beta + step) - f(*args, beta - step)) / (2 * step)

        assert energy(*args, beta) == pytest.approx(-derivative(log_z), rel=1e-7)
        assert heat(*args, beta) == pytest.approx(-(beta**2) * derivative(energy), rel=1e-7)

    def free_energy(T):
        return th.free_energy(H, 1 / T)

    T = 1 / beta
    dF = (free_energy(T + step) - free_energy(T - step)) / (2 * step)
    assert th.entropy(H, beta) == pytest.approx(-dF, rel=1e-7)


# ---------- Periodic spin chains ----------
@pytest.mark.parametrize("beta", [*BETAS, np.inf])
@pytest.mark.parametrize("L", SIZES)
def test_projection_of_random_hamiltonians_matches_the_exact_spectrum(L, beta):
    for seed in range(4):
        sectors = random_hamiltonian(L, seed), random_hamiltonian(L, seed + 10)
        levels = np.concatenate(
            [exact.levels_by_parity(exact_hamiltonian(H), L)[p] for p, H in enumerate(sectors)]
        )
        if beta < np.inf:
            check_projected(sectors, levels, beta)
        else:
            assert th.projected_internal_energy(*sectors, beta) == pytest.approx(min(levels))


@pytest.mark.parametrize("beta", BETAS)
@pytest.mark.parametrize("couplings", RINGS.values(), ids=RINGS.keys())
@pytest.mark.parametrize("L", SIZES)
def test_periodic_spin_chains_match_the_exact_spectrum(L, couplings, beta):
    levels = np.linalg.eigvalsh(exact.xy_hamiltonian(L, *couplings, pbc=True).full())
    check_projected(parity_sector_hamiltonians(XYHamiltonian, L, *couplings), levels, beta)


@pytest.mark.parametrize("beta", BETAS)
def test_periodic_kitaev_chain_matches_the_exact_spectrum(beta):
    H = exact.kitaev_cluster_hamiltonian(6, 0.4, 1.5, 1.0, pbc=True, kac_normalize=True)
    sectors = parity_sector_hamiltonians(LongRangeKitaevHamiltonian, 6, 0.4, 1.5)
    check_projected(sectors, np.linalg.eigvalsh(H.full()), beta)


@pytest.mark.parametrize("beta", [1e15, 1e17, 1e300, 1e308, np.inf])
@pytest.mark.parametrize("couplings", RINGS.values(), ids=RINGS.keys())
@pytest.mark.parametrize("L", [5, 6, 40])
def test_periodic_spin_chains_at_zero_temperature(L, couplings, beta):
    sectors = parity_sector_hamiltonians(XYHamiltonian, L, *couplings)
    E0 = ground_state_energy_and_parity(XYHamiltonian, L, *couplings)[0]
    log_z, energy, heat = (function(*sectors, beta) for function in PROJECTED)
    assert energy == pytest.approx(E0, rel=1e-14)
    assert close(heat, 0)
    with np.errstate(over="ignore"):
        assert log_z == pytest.approx(np.float64(-E0) * beta, rel=1e-13)


@pytest.mark.parametrize("beta", BETAS)
def test_the_projections_of_one_hamiltonian_add_up_to_it(beta):
    for H in (random_hamiltonian(7), XYHamiltonian(200, 1.0, 0.0, 0.5, pbc=False)):
        for projected, function in zip(
            PROJECTED,
            (th.log_partition_function, th.internal_energy, th.specific_heat),
            strict=True,
        ):
            assert close(projected(H, H, beta), function(H, beta), H.L * max(1.0, beta), 1e-13)


def test_the_two_ground_states_of_a_long_ordered_ring_have_no_specific_heat():
    # the splitting is below the rounding error of the energies, which differ by about 1e-14
    sectors = parity_sector_hamiltonians(XYHamiltonian, 100, 1.0, 0.1, 0.3)
    for beta in 10.0 ** np.arange(12, 18):
        assert th.projected_specific_heat(*sectors, beta) == 0


def test_projected_partition_function_without_energies():
    H = FermionicHamiltonian(np.zeros((3, 3)), np.zeros((3, 3)))
    for beta in (0, 1.0, np.inf):
        assert close(th.projected_log_partition_function(H, H, beta), 3 * np.log(2))


@pytest.mark.parametrize("function", PROJECTED)
def test_projected_results_are_floats(function):
    for beta in (0, 1, np.inf):
        assert type(function(random_hamiltonian(3), random_hamiltonian(3, 1), beta)) is float


# ---------- Errors ----------
@pytest.mark.parametrize("beta", [-0.1, -np.inf, np.nan])
def test_an_invalid_beta_is_rejected(beta):
    H = random_hamiltonian(2)
    for function in FUNCTIONS:
        with pytest.raises(ValueError, match="beta"):
            function(H, beta)
    for function in PROJECTED:
        with pytest.raises(ValueError, match="beta"):
            function(H, H, beta)


@pytest.mark.parametrize("function", PROJECTED)
def test_the_two_sectors_must_have_the_same_size(function):
    with pytest.raises(ValueError, match="same number of sites"):
        function(random_hamiltonian(2), random_hamiltonian(3), 1.0)


def test_arguments_of_the_wrong_kind_are_named():
    H = random_hamiltonian(2)
    state = GaussianState.random(2, rng=0)
    for function in FUNCTIONS:
        with pytest.raises(TypeError, match="H must be a FermionicHamiltonian"):
            function(state, 1.0)
    for function in PROJECTED:
        with pytest.raises(TypeError, match="H_even must be a FermionicHamiltonian"):
            function((H, H), H, 1.0)
        with pytest.raises(TypeError, match="H_odd must be a FermionicHamiltonian"):
            function(H, 1.0, 1.0)
