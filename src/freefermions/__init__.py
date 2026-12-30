"""
Ground and thermal states, correlations, entanglement, measurements, and closed and open dynamics of
spin chains that map to free fermions.

The states are Gaussian, or sums of a few Gaussian operators: every quantity follows from matrices of
size L or 2L, where L is the number of sites.

Modules:
- core: FermionicHamiltonian, a general quadratic Hamiltonian, and PeriodicSpinChain, with the two of a
  spin chain with periodic boundaries
- models: XY, Ising and long-range Kitaev chains
- states: GaussianState, a Gaussian state, pure or mixed, and GaussianSum, a weighted sum of them
- correlators: XX, YY and ZZ correlations, magnetization, expectation values
- quantum_info: entropies, entanglement spectrum and fidelity
- thermodynamics: partition function, energy, entropy and heat capacity
- dynamics: time evolution of closed, driven and open systems
- floquet: propagator of one period and quasienergies of a periodic drive
- measurement: measurements of the occupations, and sampling of all the sites
- visualization: colors for the plots

Example:
    from freefermions import GaussianState, IsingChain, correlators, expect, quantum_info

    H = IsingChain(L=100, J=1.0, h=0.5, pbc=False)
    state = GaussianState.ground(H)
    energy = expect(H, state)
    xx = correlators.xx(state)
    entropy = quantum_info.entropy_profile(state)
"""

import typing as _typing
from importlib.metadata import version as _version

from . import correlators, dynamics, measurement, quantum_info, thermodynamics
from .core import FermionicHamiltonian, PeriodicSpinChain, _getattr_of_removed_names
from .correlators import expect
from .floquet import Floquet
from .models import (
    IsingChain,
    LongRangeKitaevChain,
    XYChain,
)
from .states import GaussianState, GaussianSum

__version__ = _version("freefermions")

_REMOVED = {
    "CorrelationFunctions": "removed: use GaussianState.ground, with the functions of correlators and "
    "quantum_info",
    "SuddenQuench": "removed: use GaussianState.evolve or dynamics.sesolve",
    "RampEvolution": "removed: use dynamics.sesolve",
    "XYHamiltonian": "renamed, and its arguments parity and pbc changed: use XYChain(L, Jx, Jy, h), an "
    "open chain, or a periodic one with pbc=True. XYHamiltonian(L, Jx, Jy, hz), which was the even "
    "sector of the periodic chain, is XYChain(L, Jx, Jy, hz, pbc=True).even",
    "LongRangeKitaevHamiltonian": "renamed, and its arguments changed: use LongRangeKitaevChain(L, J=J, "
    "h=h, alpha=alpha), an open chain without the Kac normalization, which was the default. "
    "LongRangeKitaevHamiltonian(L, hz, alpha, J) is "
    "LongRangeKitaevChain(L, J=J, h=hz, alpha=alpha, pbc=True, kac_normalize=True).even",
    "ground_state_energy_and_parity": "removed: build the chain H with pbc=True, and use "
    "GaussianState.ground(H), H.ground_state_energy() and H.sector_energies()",
    "parity_sector_hamiltonians": "removed: a chain H with pbc=True holds the two Hamiltonians, "
    "in H.even and H.odd",
}

if not _typing.TYPE_CHECKING:  # a type checker would accept any name
    __getattr__ = _getattr_of_removed_names(__name__, _REMOVED)

__all__ = [
    "FermionicHamiltonian",
    "Floquet",
    "GaussianState",
    "GaussianSum",
    "IsingChain",
    "LongRangeKitaevChain",
    "PeriodicSpinChain",
    "XYChain",
    "correlators",
    "dynamics",
    "expect",
    "measurement",
    "quantum_info",
    "thermodynamics",
]
