"""
freefermions - a library for free fermion quantum systems.

Tools for quadratic fermionic Hamiltonians: ground state properties,
correlation functions, entanglement, and time evolution after quenches.

Modules:
- core: FermionicHamiltonian, a general quadratic Hamiltonian
- models: XY (Ising) and long-range Kitaev chains
- states: GaussianState, a Gaussian state, pure or mixed, and GaussianSum, a weighted sum of them
- thermodynamics: partition function, energy, entropy and specific heat
- correlators: XX and ZZ correlations, entanglement entropy, energy
- quantum_info: entropies, entanglement spectrum and fidelity of a GaussianState
- dynamics: time evolution with sesolve, open systems with mesolve, sudden quenches and ramps
- floquet: propagator of one period and quasienergies of a periodic drive
- measurement: measurements of the occupations, and sampling of all the sites
- visualization: colors for the plots

Example:
    from freefermions import XYHamiltonian, CorrelationFunctions

    H = XYHamiltonian(L=100, Jx=1.0, Jy=0.0, hz=0.5)
    corr = CorrelationFunctions(H)
    xx = corr.xx_correlator_matrix()
    zz = corr.zz_correlator_matrix()
    entropy = corr.entanglement_entropy_profile()
"""

from importlib.metadata import version as _version

from . import correlators, dynamics, measurement, quantum_info, thermodynamics
from .core import FermionicHamiltonian
from .correlators import CorrelationFunctions, expect
from .dynamics import RampEvolution, SuddenQuench
from .floquet import Floquet
from .models import (
    LongRangeKitaevHamiltonian,
    XYHamiltonian,
    ground_state_energy_and_parity,
    parity_sector_hamiltonians,
)
from .states import GaussianState, GaussianSum

__version__ = _version("freefermions")

__all__ = [
    "CorrelationFunctions",
    "FermionicHamiltonian",
    "Floquet",
    "GaussianState",
    "GaussianSum",
    "LongRangeKitaevHamiltonian",
    "RampEvolution",
    "SuddenQuench",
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
