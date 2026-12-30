"""Entanglement Hamiltonian of half a chain, in the page "Entanglement Hamiltonian" of the guide."""

import warnings

import matplotlib.pyplot as plt
import numpy as np
from style import save, themes

from freefermions import GaussianState, IsingChain
from freefermions.quantum_info import entanglement_hamiltonian

L, beta = 200, 5.0
H = IsingChain(L=L, J=1.0, h=1.0, pbc=False)
sites = np.arange(1, 6)  # the first ones from the cut


def couplings(state):
    """Distances from the cut in ascending order, and there the field or the coupling of two sites."""
    with warnings.catch_warnings():  # most of the modes of the ground state are pure
        warnings.simplefilter("ignore", RuntimeWarning)
        H_E = entanglement_hamiltonian(state.ptrace(range(L // 2)))
    field = H_E.A.diagonal().real[::-1][: len(sites)]
    coupling = -(H_E.A + H_E.B).diagonal(1).real[::-1][: len(sites)]
    r = np.append(sites - 0.5, sites)
    return np.array([r, np.append(field, coupling)])[:, np.argsort(r)]


ground, thermal = couplings(GaussianState.ground(H)), couplings(GaussianState.thermal(H, beta))
good = ground[0] <= 2  # within 1 % of the exact values: see the theory page
r = np.linspace(0, 5.2, 200)

for theme, ink, colors in themes():
    plt.gcf().set_size_inches(5.2, 4.2)
    ax = plt.gca()
    ax.plot(r, np.pi * r, color=ink, label=r"$\pi r$")
    ax.plot(
        r, beta * (1 - np.exp(-np.pi * r / beta)), "--", color=ink, label="field theory, $T > 0$"
    )
    olive = {"color": colors["olive"], "markersize": 5}
    ax.plot(*ground[:, good], "o", **olive, label="ground state")
    ax.plot(*ground[:, ~good], "o", **olive, markerfacecolor="none", label="lost to rounding")
    ax.plot(*thermal, "s", color=colors["purple"], markersize=5, label=r"$\beta = 5$")
    ax.set_xlabel("distance from the cut, $r$")
    ax.set_ylabel("field and coupling")
    ax.set_xlim(0, 5.2)
    ax.set_ylim(0, 13)
    ax.legend(frameon=False, loc="upper left")
    save("entanglement-hamiltonian", theme)
