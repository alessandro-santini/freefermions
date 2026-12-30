"""Figure of the page "Thermodynamics" of the guide, for the light and the dark theme."""

import matplotlib.pyplot as plt
import numpy as np
from style import save, themes

from freefermions import IsingChain
from freefermions.thermodynamics import specific_heat

T = np.linspace(0.02, 1.5, 38)


def chain(h):
    H = IsingChain(L=200, J=1.0, h=h, pbc=False)
    return [specific_heat(H, beta) / 200 for beta in 1 / T]


def infinite_chain(h):
    """Average over the momentum k of (energy / T)^2 / cosh^2(energy / T)."""
    k = (np.arange(2000) + 0.5) * np.pi / 2000
    x = np.sqrt(1 + h**2 - 2 * h * np.cos(k)) / T[:, None]
    return np.mean((x / np.cosh(x)) ** 2, axis=1)


critical, gapped = chain(1.0), chain(2.0)


for theme, ink, colors in themes():
    ax = plt.gca()
    ax.plot(T, infinite_chain(1.0), color=ink, linewidth=1.5)
    ax.plot(T, infinite_chain(2.0), color=ink, linewidth=1.5, label="infinite chain")
    ax.plot(T, np.pi * T / 12, ":", color=ink, linewidth=1.5, label=r"$\pi T / 12$")
    ax.plot(T, critical, "o", color=colors["olive"], markersize=5, label="$h = 1$")
    ax.plot(T, gapped, "s", color=colors["purple"], markersize=5, label="$h = 2$")
    ax.set_xlabel("temperature, $T$")
    ax.set_ylabel("specific heat per site")
    ax.legend(frameon=False)
    save("thermodynamics", theme)
