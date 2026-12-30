"""
Ground and thermal states, correlations, entanglement, measurements, and closed and open dynamics of
spin chains that map to free fermions.

The states are Gaussian, or sums of a few Gaussian operators: every quantity follows from matrices of
size L or 2L, where L is the number of sites.

Modules:
- core: FermionicHamiltonian, a general quadratic Hamiltonian
- models: XY (Ising) and long-range Kitaev chains
- states: GaussianState, a Gaussian state, pure or mixed, and GaussianSum, a weighted sum of them
- correlators: XX and ZZ correlations, magnetization, expectation values
- quantum_info: entropies, entanglement spectrum and fidelity
- thermodynamics: partition function, energy, entropy and specific heat
- dynamics: time evolution of closed, driven and open systems
- floquet: propagator of one period and quasienergies of a periodic drive
- measurement: measurements of the occupations, and sampling of all the sites
- visualization: colors for the plots

Example:
    from freefermions import GaussianState, XYHamiltonian, correlators, expect, quantum_info

    H = XYHamiltonian(L=100, Jx=1.0, Jy=0.0, hz=0.5, pbc=False)
    state = GaussianState.ground(H)
    energy = expect(H, state)
    xx = correlators.xx(state)
    entropy = quantum_info.entropy_profile(state)
"""

import sys as _sys
import typing as _typing
from importlib.metadata import version as _version

from . import correlators, dynamics, measurement, quantum_info, thermodynamics
from .core import FermionicHamiltonian
from .correlators import expect
from .floquet import Floquet
from .models import (
    LongRangeKitaevHamiltonian,
    XYHamiltonian,
    ground_state_energy_and_parity,
    parity_sector_hamiltonians,
)
from .states import GaussianState, GaussianSum

__version__ = _version("freefermions")

_REMOVED = {
    "CorrelationFunctions": "GaussianState.ground, with the functions of correlators and quantum_info",
    "SuddenQuench": "GaussianState.evolve or dynamics.sesolve",
    "RampEvolution": "dynamics.sesolve",
}

if not _typing.TYPE_CHECKING:  # a type checker would accept any name

    def __getattr__(name):
        """Error for a name that is not in the module, with the replacement of the removed classes."""
        if name not in _REMOVED:
            raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
        message = (
            f"{name} was removed: use {_REMOVED[name]}. See "
            "https://github.com/alessandro-santini/freefermions/blob/main/CHANGELOG.md"
        )
        # Python hides an AttributeError from "from freefermions import name", which looks for the
        # name with this function of importlib; elsewhere hasattr needs an AttributeError
        if _sys._getframe(1).f_code.co_name == "_handle_fromlist":
            raise ImportError(message, name=__name__, path=__file__)
        raise AttributeError(message)


__all__ = [
    "FermionicHamiltonian",
    "Floquet",
    "GaussianState",
    "GaussianSum",
    "LongRangeKitaevHamiltonian",
    "XYHamiltonian",
    "correlators",
    "dynamics",
    "expect",
    "ground_state_energy_and_parity",
    "measurement",
    "parity_sector_hamiltonians",
    "quantum_info",
    "thermodynamics",
]
