"""
Thermodynamics of quadratic Hamiltonians and of periodic spin chains.

The functions of (H, beta) describe the thermal state of a quadratic Hamiltonian, the one of
GaussianState.thermal(H, beta). With open boundaries it is also the thermal state of the spin
chain. With periodic boundaries the spin chain has a different Hamiltonian in each parity sector:
for a PeriodicSpinChain the same functions count the states of the two sectors, and give the exact
result for the spins, that of the state GaussianSum.thermal(H, beta).

The quantities are those of the whole chain, except the specific heat, which is per site. The Boltzmann
constant is 1.
"""

import math
from typing import TYPE_CHECKING

import numpy as np

from .core import FermionicHamiltonian, PeriodicSpinChain, _getattr_of_removed_names
from .states import _real, _rounding, _thermal_modes

_REMOVED = {
    f"projected_{name}": f"removed: use {name}(H, beta), with a chain H built with pbc=True"
    for name in (
        "log_partition_function",
        "free_energy",
        "internal_energy",
        "entropy",
        "specific_heat",
    )
}
if not TYPE_CHECKING:  # a type checker would accept any name
    __getattr__ = _getattr_of_removed_names(__name__, _REMOVED)

# exp(-2x) is exactly zero in double precision for x above this value
_LARGE = 400.0

# (entropy, mean energy, variance of the energy) of a set of levels in the thermal state
_Levels = tuple[float, float, float]


# ---------- Quadratic Hamiltonians ----------
def log_partition_function(H: FermionicHamiltonian | PeriodicSpinChain, beta: float) -> float:
    """
    Logarithm of the partition function of the whole chain, Z = Tr exp(-beta H).

        ln Z = sum_k ln(2 cosh(beta ε_k))

    with ε_k in `H.energies`. It is computed without overflow, and its derivative with respect to
    beta is `-internal_energy(H, beta)`. The cost is O(L) after the diagonalization of H.

    For a periodic spin chain the trace is over the states of the spins, with the energy levels of
    H_0 = `H.even` on the states with parity P = 1 and those of H_1 = `H.odd` on the states with
    P = -1:

        Z = sum_p Tr[(1 + (-1)^p P) / 2 exp(-beta H_p)]
          = (1/2) sum_p [prod_k 2 cosh(beta ε_k) + (-1)^(p + p_0) prod_k 2 sinh(beta ε_k)]

    where ε_k are the energies of H_p and p_0 is the parity of its vacuum. The products are not
    computed: the modes are added one at a time, without overflow and without the cancellation
    between the two products. The cost is O(L) after the diagonalizations, plus O(L^3) for the
    parity of the vacua, and it is the same for all the functions of this module. For one
    sector alone, `H.even` or `H.odd`, all these functions take the trace over the states of both
    parities. At low temperature its state is then the Bogoliubov vacuum, which can have the other
    parity, and its energy can be below `ground_state_energy()` of the sector. For the spin chain give
    the `PeriodicSpinChain`.

    Parameters
    ----------
    H : FermionicHamiltonian or PeriodicSpinChain
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included. For beta = inf the result is
        infinity if the lowest energy is negative, minus infinity if it is positive, which can
        happen only for a periodic spin chain, and the logarithm of the number of lowest states if
        it is zero.

    Returns
    -------
    log_z : float
        The logarithm of Z, equal to L ln 2 for beta = 0.

    Examples
    --------
    >>> from freefermions import IsingChain, thermodynamics as th
    >>> H = IsingChain(8, 1.0, 0.5, pbc=False)
    >>> round(th.log_partition_function(H, 2.0), 6)
    16.148266

    A periodic spin chain:

    >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
    >>> round(th.log_partition_function(H, 2.0), 6)
    17.734825
    """
    if isinstance(H, PeriodicSpinChain):
        entropy, energy, _ = _periodic_levels(H, beta)
        return entropy - float(beta) * energy if energy else entropy
    _, x = _thermal_modes(H, beta)
    with np.errstate(over="ignore"):
        return float(np.sum(x) + np.sum(np.log1p(_boltzmann_factors(x))))


def free_energy(H: FermionicHamiltonian | PeriodicSpinChain, beta: float) -> float:
    """
    Free energy of the whole chain, F = -ln(Z) / beta.

        F = -sum_k ε_k - (1 / beta) sum_k ln(1 + exp(-2 beta ε_k))

    The first term is the energy of the Bogoliubov vacuum, the value for beta = inf. For beta -> 0 the free
    energy is -L ln(2) / beta, and for beta = 0 the result is minus infinity. The cost is O(L)
    after the diagonalization of H.

    For a periodic spin chain Z is the partition function of the spins, as explained in
    `log_partition_function`, and the value for beta = inf is the energy of its ground state.
    For a single sector, `H.even` or `H.odd`, the trace is over the states of both parities, as explained
    there too.

    Parameters
    ----------
    H : FermionicHamiltonian or PeriodicSpinChain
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
    >>> from freefermions import IsingChain, thermodynamics as th
    >>> H = IsingChain(8, 1.0, 0.5, pbc=False)
    >>> round(th.free_energy(H, 2.0), 6)
    -8.074133
    >>> abs(th.free_energy(H, np.inf) - H.ground_state_energy()) < 1e-12
    True

    A periodic spin chain:

    >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
    >>> round(th.free_energy(H, 2.0), 6)
    -8.867413
    """
    if isinstance(H, PeriodicSpinChain):
        entropy, energy, _ = _periodic_levels(H, beta)
        return energy - entropy / float(beta) if beta else -math.inf
    energies, x = _thermal_modes(H, beta)
    if beta == 0:
        return -math.inf
    return -float(energies.sum()) - float(np.log1p(_boltzmann_factors(x)).sum()) / float(beta)


def internal_energy(H: FermionicHamiltonian | PeriodicSpinChain, beta: float) -> float:
    """
    Internal energy of the whole chain, the average of H in the thermal state.

        <H> = -sum_k ε_k tanh(beta ε_k)

    It is equal to `expect(H, GaussianState.thermal(H, beta))`, at a cost O(L) after the
    diagonalization of H. For beta = inf it is the energy of the Bogoliubov vacuum.

    For a periodic spin chain it is `-d ln(Z) / d beta`, with the partition function of the spins,
    as explained in `log_partition_function`: the average over the states of the two parity sectors,
    each with its own Hamiltonian. It is equal to `expect(H, GaussianSum.thermal(H, beta))`.
    For a single sector, `H.even` or `H.odd`, the average is over the states of both parities, as
    explained there too, and `expect` refuses this state.

    Parameters
    ----------
    H : FermionicHamiltonian or PeriodicSpinChain
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    internal_energy : float
        The internal energy.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, expect, thermodynamics as th
    >>> H = IsingChain(8, 1.0, 0.5, pbc=False)
    >>> energy = th.internal_energy(H, 2.0)
    >>> round(energy, 6)
    -7.371156
    >>> abs(energy - expect(H, GaussianState.thermal(H, 2.0))) < 1e-12
    True

    A periodic spin chain:

    >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
    >>> round(th.internal_energy(H, 2.0), 6)
    -8.436443
    """
    if isinstance(H, PeriodicSpinChain):
        return _periodic_levels(H, beta)[1]
    energies, x = _thermal_modes(H, beta)
    return -float(np.sum(energies * np.tanh(x))) + 0.0  # 0 and not -0 at beta = 0


def entropy(H: FermionicHamiltonian | PeriodicSpinChain, beta: float) -> float:
    """
    Entropy of the whole chain in the thermal state, with the natural logarithm.

        S = beta (<H> - F) = sum_k [ln(1 + exp(-2 beta ε_k)) + 2 beta ε_k / (exp(2 beta ε_k) + 1)]

    Every term is positive, so that a small entropy at low temperature is computed without
    cancellations. The cost is O(L) after the diagonalization of H.

    For beta = inf each zero mode contributes ln 2, and the other modes nothing. The energies taken
    as zero are the same as in `GaussianState.thermal`: those below the rounding error of the
    diagonalization, 2L times the machine precision times the largest ε_k.

    For a periodic spin chain it is the entropy of the spins, as explained in
    `log_partition_function`. It is computed without the difference of the two large terms of
    ln(Z) + beta <H>. For beta = inf it is the logarithm of the number of lowest states. Two levels whose
    distance is close to the rounding error are taken as degenerate, as explained in
    `specific_heat`: in a long ordered chain, where the two lowest levels are exponentially close,
    the result is ln 2 and not 0. For a single sector, `H.even` or `H.odd`, the states are those of both
    parities.

    Parameters
    ----------
    H : FermionicHamiltonian or PeriodicSpinChain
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
    >>> from freefermions import IsingChain, thermodynamics as th
    >>> H = IsingChain(8, 1.0, 0.0, pbc=False)
    >>> round(th.entropy(H, np.inf), 6)  # ln 2
    0.693147

    A periodic spin chain:

    >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
    >>> round(th.entropy(H, 2.0), 6)
    0.861939
    """
    if isinstance(H, PeriodicSpinChain):
        return _periodic_levels(H, beta)[0]
    _, x = _thermal_modes(H, beta)
    y = _boltzmann_factors(x)
    return float(np.sum(np.log1p(y) + 2 * np.minimum(x, _LARGE) * y / (1 + y)))


def specific_heat(H: FermionicHamiltonian | PeriodicSpinChain, beta: float) -> float:
    """
    Specific heat per site, the derivative of <H> / L with respect to the temperature 1/beta.

        C_V / L = beta^2 (<H^2> - <H>^2) / L = (1/L) sum_k [beta ε_k / cosh(beta ε_k)]^2

    where C_V is the heat capacity of the whole chain, of L sites.

    It vanishes for beta = 0 and for beta = inf, and zero modes do not contribute. The Boltzmann
    constant is 1. The cost is O(L) after the diagonalization of H.

    For a periodic spin chain it is beta^2 / L times the variance of the energy over the states of the
    two parity sectors, each with its own Hamiltonian, as in `log_partition_function`. At very low
    temperature the result depends on distances between levels that are known only up to the
    rounding error of the energies. Two levels closer than 8L times the machine precision times the
    largest ε_k are taken as degenerate and give no specific heat, and the peak due to two levels
    just above this distance is not accurate. This is the case of the two ground states of a long
    ordered chain: see the theory page on the thermodynamics. For a single sector, `H.even` or `H.odd`,
    the states are those of both parities, as explained in `log_partition_function`.

    Parameters
    ----------
    H : FermionicHamiltonian or PeriodicSpinChain
        Hamiltonian.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    specific_heat : float
        The specific heat per site.

    Examples
    --------
    >>> from freefermions import IsingChain, thermodynamics as th
    >>> H = IsingChain(8, 1.0, 0.5, pbc=False)
    >>> round(th.specific_heat(H, 2.0), 6)
    0.213717

    A periodic spin chain:

    >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
    >>> round(th.specific_heat(H, 2.0), 6)
    0.107314
    """
    if isinstance(H, PeriodicSpinChain):
        variance = _periodic_levels(H, beta)[2]
        return (float(beta) * math.sqrt(variance)) ** 2 / H.L if variance else 0.0
    _, x = _thermal_modes(H, beta)
    x = np.minimum(x, _LARGE)
    return float(np.sum((x / np.cosh(x)) ** 2)) / H.L


def _boltzmann_factors(x: np.ndarray) -> np.ndarray:
    """exp(-2 x), also for infinite x."""
    return np.exp(-2 * np.minimum(x, _LARGE))


# ---------- Periodic spin chains ----------
def _periodic_levels(H: PeriodicSpinChain, beta: float) -> _Levels:
    """The levels of the periodic spin chain: those of the two sectors, each with its parity."""
    beta = _real("beta", beta)
    even, odd = (_sector_levels(H._sector(parity), parity, beta) for parity in (0, 1))
    return _join(even, odd, beta, max(_rounding(H.even), _rounding(H.odd)))


def _sector_levels(H: FermionicHamiltonian, parity: int, beta: float) -> _Levels:
    """
    Levels of H with a given parity.

    If the vacuum has the other parity the lowest state of the sector holds the quasiparticle of
    lowest energy. Exchanging this quasiparticle with its hole, that is changing the sign of its
    energy, the states of the sector are always those with an even number of excitations. The modes
    are added one at a time to the levels with an even and with an odd number of them, with the
    energies measured from the state without excitations.
    """
    energies, _ = _thermal_modes(H, beta)
    if H.vacuum_parity() != parity:
        energies[energies.argmin()] *= -1
    rounding = _rounding(H)
    first, *others = (2 * energies).tolist()
    even, odd = (0.0, 0.0, 0.0), (0.0, first, 0.0)
    for energy in others:
        even, odd = (
            _join(even, _shift(odd, energy), beta, rounding),
            _join(odd, _shift(even, energy), beta, rounding),
        )
    return _shift(even, -float(energies.sum()))


def _shift(levels: _Levels, energy: float) -> _Levels:
    """Levels after the addition of a constant to all the energies."""
    entropy, mean, variance = levels
    return entropy, mean + energy, variance


def _compare(first: _Levels, second: _Levels, beta: float, rounding: float) -> tuple[float, float]:
    """
    Distance of the mean energies of two sets of levels, and logarithm of the ratio of their weights.

    Mean energies that differ by less than their error are taken as equal: at very large beta the
    difference would decide which set is occupied, and would give a specific heat. They are sums of
    many ε_k: in long ordered chains an error of 0.65 times `rounding`, that of one ε_k, was found.
    """
    distance = second[1] - first[1]
    if abs(distance) <= 4 * rounding:
        distance = 0.0
    # from ln Z = S - beta E for each set
    return distance, second[0] - first[0] - (beta * distance if distance else 0.0)


def _join(first: _Levels, second: _Levels, beta: float, rounding: float) -> _Levels:
    """Union of two sets of levels."""
    distance, log_ratio = _compare(first, second, beta, rounding)
    if math.isinf(log_ratio):
        return first if log_ratio < 0 else second
    minus_log_p, minus_log_q = np.logaddexp(0.0, [log_ratio, -log_ratio]).tolist()
    p, q = math.exp(-minus_log_p), math.exp(-minus_log_q)
    return (
        p * (first[0] + minus_log_p) + q * (second[0] + minus_log_q),
        p * first[1] + q * second[1],
        p * first[2] + q * second[2] + p * q * distance**2,
    )
