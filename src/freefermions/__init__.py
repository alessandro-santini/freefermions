"""
freefermions - a library for free fermion quantum systems.

Tools for quadratic fermionic Hamiltonians: ground state properties,
correlation functions, entanglement, and time evolution after quenches.

Modules:
- core: FermionicHamiltonian, a general quadratic Hamiltonian
- models: Ising/XY and Kitaev long-range chains
- correlators: XX and ZZ correlations, entanglement entropy, energy
- dynamics: sudden quenches and adiabatic evolution

Example:
    from freefermions import IsingHamiltonian, CorrelationFunctions

    H = IsingHamiltonian(L=100, Jx=1.0, Jy=0.0, hz=0.5)
    corr = CorrelationFunctions(H)
    xx = corr.xx_correlator_matrix()
    zz = corr.zz_correlator_matrix()
    entropy = corr.entanglement_entropy_profile()
"""

from importlib.metadata import version

from .core import FermionicHamiltonian
from .correlators import CorrelationFunctions
from .dynamics import AdiabaticEvolution, SuddenQuench
from .models import (
    IsingHamiltonian,
    KitaevLongRange,
    both_parity_sectors,
    ground_state_energy_both_sectors,
)

__version__ = version("freefermions")

__all__ = [
    "AdiabaticEvolution",
    "CorrelationFunctions",
    "FermionicHamiltonian",
    "IsingHamiltonian",
    "KitaevLongRange",
    "SuddenQuench",
    "both_parity_sectors",
    "ground_state_energy_both_sectors",
]
