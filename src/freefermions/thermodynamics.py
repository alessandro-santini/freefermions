"""
Thermodynamics of quadratic Hamiltonians and of periodic spin chains.

The functions of (H, beta) describe the thermal state of a quadratic Hamiltonian, the one of
GaussianState.thermal(H, beta). With open boundaries it is also the thermal state of the spin
chain. With periodic boundaries the spin chain has a different Hamiltonian in each parity sector:
the functions `projected_*` of (H_even, H_odd, beta) sum over the states of the two sectors.

All the quantities are those of the whole chain, not per site, and the Boltzmann constant is 1.
"""

import math

import numpy as np

from .core import FermionicHamiltonian
from .states import _check_same_size, _check_type, _rounding, _thermal_modes

# exp(-2x) is exactly zero in double precision for x above this value
_LARGE = 400.0

# (logarithm of the total weight, mean energy, variance of the energy) of a set of levels
_Levels = tuple[float, float, float]


# ---------- Quadratic Hamiltonians ----------
def log_partition_function(H: FermionicHamiltonian, beta: float) -> float:
    """
    Logarithm of the partition function Z = Tr exp(-beta H).

        ln Z = sum_k ln(2 cosh(beta ε_k))

    with ε_k in `H.energies`. It is computed without overflow, and its derivative with respect to
    beta is `-internal_energy(H, beta)`. The cost is O(L) after the diagonalization of H.

    With periodic boundaries H describes the spin chain only on the states of its parity sector,
    while this trace is over all the states: for the spin chain use
    `projected_log_partition_function`.

    Parameters
    ----------
    H : FermionicHamiltonian
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included. For beta = inf the result is
        infinity, unless H = 0.

    Returns
    -------
    log_z : float
        The logarithm of Z, equal to L ln 2 for beta = 0.

    Examples
    --------
    >>> from freefermions import XYHamiltonian, thermodynamics as th
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> round(th.log_partition_function(H, 2.0), 6)
    16.148266
    """
    _, x = _thermal_modes(H, beta)
    with np.errstate(over="ignore"):
        return float(np.sum(x) + np.sum(np.log1p(_boltzmann_factors(x))))


def free_energy(H: FermionicHamiltonian, beta: float) -> float:
    """
    Free energy F = -ln(Z) / beta.

        F = -sum_k ε_k - (1 / beta) sum_k ln(1 + exp(-2 beta ε_k))

    The first term is the ground state energy, the value for beta = inf. For beta -> 0 the free
    energy is -L ln(2) / beta, and for beta = 0 the result is minus infinity. The cost is O(L)
    after the diagonalization of H.

    With periodic boundaries this is not the free energy of the spin chain, as explained in
    `log_partition_function`.

    Parameters
    ----------
    H : FermionicHamiltonian
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    free_energy : float
        The free energy.

    Examples
    --------
    >>> import numpy as np
    >>> from freefermions import XYHamiltonian, thermodynamics as th
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> round(th.free_energy(H, 2.0), 6)
    -8.074133
    >>> abs(th.free_energy(H, np.inf) - H.ground_state_energy()) < 1e-12
    True
    """
    energies, x = _thermal_modes(H, beta)
    if beta == 0:
        return -math.inf
    return -float(energies.sum()) - float(np.log1p(_boltzmann_factors(x)).sum()) / float(beta)


def internal_energy(H: FermionicHamiltonian, beta: float) -> float:
    """
    Internal energy, the average of H in the thermal state.

        <H> = -sum_k ε_k tanh(beta ε_k)

    It is equal to `expect(H, GaussianState.thermal(H, beta))`, at a cost O(L) after the
    diagonalization of H. For beta = inf it is the ground state energy.

    With periodic boundaries this is not the internal energy of the spin chain, as explained in
    `log_partition_function`: use `projected_internal_energy`.

    Parameters
    ----------
    H : FermionicHamiltonian
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    internal_energy : float
        The internal energy.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian, expect, thermodynamics as th
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> energy = th.internal_energy(H, 2.0)
    >>> round(energy, 6)
    -7.371156
    >>> abs(energy - expect(H, GaussianState.thermal(H, 2.0))) < 1e-12
    True
    """
    energies, x = _thermal_modes(H, beta)
    return -float(np.sum(energies * np.tanh(x))) + 0.0  # 0 and not -0 at beta = 0


def entropy(H: FermionicHamiltonian, beta: float) -> float:
    """
    Entropy of the thermal state, with the natural logarithm.

        S = beta (<H> - F) = sum_k [ln(1 + exp(-2 beta ε_k)) + 2 beta ε_k / (exp(2 beta ε_k) + 1)]

    Every term is positive, so that a small entropy at low temperature is computed without
    cancellations. The cost is O(L) after the diagonalization of H.

    For beta = inf each zero mode contributes ln 2, and the other modes nothing. The energies taken
    as zero are the same as in `GaussianState.thermal`: those below the rounding error of the
    diagonalization, 2L times the machine precision times the largest ε_k.

    With periodic boundaries this is not the entropy of the spin chain, as explained in
    `log_partition_function`.

    Parameters
    ----------
    H : FermionicHamiltonian
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    entropy : float
        The entropy, from 0 to L ln 2.

    Examples
    --------
    The open Ising chain without field has one zero mode:

    >>> import numpy as np
    >>> from freefermions import XYHamiltonian, thermodynamics as th
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.0, pbc=False)
    >>> round(th.entropy(H, np.inf), 6)  # ln 2
    0.693147
    """
    _, x = _thermal_modes(H, beta)
    y = _boltzmann_factors(x)
    return float(np.sum(np.log1p(y) + 2 * np.minimum(x, _LARGE) * y / (1 + y)))


def specific_heat(H: FermionicHamiltonian, beta: float) -> float:
    """
    Specific heat d<H>/dT of the whole chain, at fixed couplings.

        C = beta^2 (<H^2> - <H>^2) = sum_k [beta ε_k / cosh(beta ε_k)]^2

    It vanishes for beta = 0 and for beta = inf, and zero modes do not contribute. The Boltzmann
    constant is 1. The cost is O(L) after the diagonalization of H.

    With periodic boundaries this is not the specific heat of the spin chain, as explained in
    `log_partition_function`: use `projected_specific_heat`.

    Parameters
    ----------
    H : FermionicHamiltonian
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    specific_heat : float
        The specific heat. Divide it by L for the value per site.

    Examples
    --------
    >>> from freefermions import XYHamiltonian, thermodynamics as th
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> round(th.specific_heat(H, 2.0), 6)
    1.709739
    """
    _, x = _thermal_modes(H, beta)
    x = np.minimum(x, _LARGE)
    return float(np.sum((x / np.cosh(x)) ** 2))


def _boltzmann_factors(x: np.ndarray) -> np.ndarray:
    """exp(-2 x), also for infinite x."""
    return np.exp(-2 * np.minimum(x, _LARGE))


# ---------- Periodic spin chains ----------
def projected_log_partition_function(
    H_even: FermionicHamiltonian, H_odd: FermionicHamiltonian, beta: float
) -> float:
    """
    Logarithm of the partition function of a periodic spin chain.

    The spin chain has the energy levels of `H_even` on the states with parity P = 1 and those of
    `H_odd` on the states with P = -1. The trace needs a projection on each sector, and both
    Hamiltonians:

        Z = sum_s Tr[(1 + s P) / 2 exp(-beta H_s)]
          = (1/2) sum_s [prod_k 2 cosh(beta ε_k) + s q prod_k 2 sinh(beta ε_k)]

    where s = 1, -1 is the sector, ε_k are the energies of its Hamiltonian H_s, and q = 1, -1 is the
    parity of the vacuum of H_s. The products are not computed: the logarithm is found by adding the
    modes one at a time, without overflow and without the cancellation between the two products. The
    cost is O(L) after the diagonalizations, plus O(L^3) for the parity of the vacua.

    The free energy of the spin chain is `-log_z / beta`, and its entropy is `log_z + beta E`,
    where E is `projected_internal_energy`: the two terms cancel at low temperature, and the error
    of the entropy is about the machine precision times `beta |E|`.

    The thermal state of a periodic spin chain is in general not Gaussian, so that the library does
    not return it as a `GaussianState`.

    Parameters
    ----------
    H_even, H_odd : FermionicHamiltonian
        Hamiltonians of the even and of the odd parity sector, in this order, as returned by
        `parity_sector_hamiltonians`.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included. For beta = inf the result is
        infinity, unless the Hamiltonian vanishes.

    Returns
    -------
    log_z : float
        The logarithm of Z, equal to L ln 2 for beta = 0.

    Examples
    --------
    The Ising chain with periodic boundaries:

    >>> from freefermions import XYHamiltonian, parity_sector_hamiltonians
    >>> from freefermions import thermodynamics as th
    >>> H_even, H_odd = parity_sector_hamiltonians(XYHamiltonian, 8, 1.0, 0.0, 0.5)
    >>> round(th.projected_log_partition_function(H_even, H_odd, 2.0), 6)
    17.734825
    """
    lowest, (log_weight, _, _) = _projected_levels(H_even, H_odd, beta)
    if lowest == 0 and math.isinf(beta):  # H = 0
        return H_even.L * math.log(2)
    return log_weight - float(beta) * lowest


def projected_internal_energy(
    H_even: FermionicHamiltonian, H_odd: FermionicHamiltonian, beta: float
) -> float:
    """
    Internal energy of a periodic spin chain, the average of its Hamiltonian.

    It is `-d ln(Z) / d beta`, with the partition function of `projected_log_partition_function`:
    the average over the states of the two parity sectors, each with its own Hamiltonian. For
    beta = inf it is the energy of the ground state of the spin chain. The cost is O(L) after the
    diagonalizations, plus O(L^3) for the parity of the vacua.

    Parameters
    ----------
    H_even, H_odd : FermionicHamiltonian
        Hamiltonians of the even and of the odd parity sector, in this order, as returned by
        `parity_sector_hamiltonians`.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    internal_energy : float
        The internal energy.

    Examples
    --------
    >>> from freefermions import XYHamiltonian, parity_sector_hamiltonians
    >>> from freefermions import thermodynamics as th
    >>> H_even, H_odd = parity_sector_hamiltonians(XYHamiltonian, 8, 1.0, 0.0, 0.5)
    >>> round(th.projected_internal_energy(H_even, H_odd, 2.0), 6)
    -8.436443
    """
    lowest, (_, mean, _) = _projected_levels(H_even, H_odd, beta)
    return lowest + mean


def projected_specific_heat(
    H_even: FermionicHamiltonian, H_odd: FermionicHamiltonian, beta: float
) -> float:
    """
    Specific heat d<H>/dT of a periodic spin chain, at fixed couplings.

    It is beta^2 times the variance of the energy over the states of the two parity sectors, each
    with its own Hamiltonian, as in `projected_log_partition_function`. It holds for the whole
    chain, and the Boltzmann constant is 1. The cost is O(L) after the diagonalizations, plus
    O(L^3) for the parity of the vacua.

    Two levels closer than 8L times the machine precision times the largest ε_k, which is a few
    times their rounding error, are taken as degenerate. This is the case of the two ground states
    of a long ordered chain.

    Parameters
    ----------
    H_even, H_odd : FermionicHamiltonian
        Hamiltonians of the even and of the odd parity sector, in this order, as returned by
        `parity_sector_hamiltonians`.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    specific_heat : float
        The specific heat. Divide it by L for the value per site.

    Examples
    --------
    >>> from freefermions import XYHamiltonian, parity_sector_hamiltonians
    >>> from freefermions import thermodynamics as th
    >>> H_even, H_odd = parity_sector_hamiltonians(XYHamiltonian, 8, 1.0, 0.0, 0.5)
    >>> round(th.projected_specific_heat(H_even, H_odd, 2.0), 6)
    0.858515
    """
    _, (_, _, variance) = _projected_levels(H_even, H_odd, beta)
    return (float(beta) * math.sqrt(variance)) ** 2 if variance else 0.0


def _projected_levels(
    H_even: FermionicHamiltonian, H_odd: FermionicHamiltonian, beta: float
) -> tuple[float, _Levels]:
    """
    Lowest energy of the periodic spin chain, and its levels with the energies measured from it.

    For beta = inf, or so large that beta times the energies overflows, only the lowest level is
    left. Its degeneracy is not counted, since it is negligible in ln Z.
    """
    _check_type("H_even", H_even, FermionicHamiltonian)
    _check_type("H_odd", H_odd, FermionicHamiltonian)
    _check_same_size(H_even, H_odd)
    beta = float(beta)
    if 4 * beta * float(H_even.energies.sum() + H_odd.energies.sum()) == math.inf:
        beta = math.inf
    rounding = max(_rounding(H_even), _rounding(H_odd))
    sectors = [_sector_levels(H, parity, beta) for parity, H in enumerate((H_even, H_odd))]
    lowest = min(energy for energy, _ in sectors)
    if math.isinf(beta):
        return lowest, (0.0, 0.0, 0.0)
    even, odd = (_shift(levels, energy - lowest, beta) for energy, levels in sectors)
    return lowest, _join(even, odd, rounding)


def _sector_levels(H: FermionicHamiltonian, parity: int, beta: float) -> tuple[float, _Levels]:
    """
    Lowest energy of H among the states of a given parity, and all their levels measured from it.

    If the vacuum has the other parity the lowest state of the sector holds the quasiparticle of
    lowest energy. Exchanging this quasiparticle with its hole, that is changing the sign of its
    energy, the states of the sector are always those with an even number of excitations. The modes
    are added one at a time to the levels with an even and with an odd number of them.
    """
    energies, _ = _thermal_modes(H, beta)
    if H.vacuum_parity() != parity:
        energies[energies.argmin()] *= -1
    even, odd = (0.0, 0.0, 0.0), (-math.inf, 0.0, 0.0)
    if not math.isinf(beta):
        rounding = _rounding(H)
        for energy in (2 * energies).tolist():
            even, odd = (
                _join(even, _shift(odd, energy, beta), rounding),
                _join(odd, _shift(even, energy, beta), rounding),
            )
    return -float(energies.sum()), even


def _shift(levels: _Levels, energy: float, beta: float) -> _Levels:
    """Levels after the addition of a constant to all the energies."""
    log_weight, mean, variance = levels
    return log_weight - beta * energy, mean + energy, variance


def _join(first: _Levels, second: _Levels, rounding: float) -> _Levels:
    """
    Union of two sets of levels.

    Mean energies that differ by less than their error are taken as equal: at very large beta the
    difference would give a specific heat. They are sums of many ε_k: in long ordered chains an
    error of 0.65 times `rounding`, that of one ε_k, was found.
    """
    log_weight = float(np.logaddexp(first[0], second[0]))
    # the two fractions of the weight, from the difference of the logarithms so that p + q = 1
    p = math.exp(-np.logaddexp(0.0, second[0] - first[0]))
    q = math.exp(-np.logaddexp(0.0, first[0] - second[0]))
    distance = first[1] - second[1]
    variance = p * first[2] + q * second[2]
    if abs(distance) > 4 * rounding:
        variance += p * q * distance**2
    return log_weight, p * first[1] + q * second[1], variance
