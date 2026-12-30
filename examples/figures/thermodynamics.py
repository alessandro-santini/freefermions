"""Figure of the page "Thermodynamics" of the guide, for the light and the dark theme."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from freefermions import XYHamiltonian
from freefermions.thermodynamics import specific_heat
from freefermions.visualization import COLORS

FOLDER = Path(__file__).parents[2] / "docs" / "images" / "guide"

T = np.linspace(0.05, 4, 80)


def chain(h):
    H = XYHamiltonian(L=200, Jx=1.0, Jy=0.0, hz=h, pbc=False)
    return [specific_heat(H, beta) / 200 for beta in 1 / T]


def infinite_chain(h):
    """Average over the momentum k of (energy / T)^2 / cosh^2(energy / T)."""
    k = (np.arange(2000) + 0.5) * np.pi / 2000
    x = np.sqrt(1 + h**2 - 2 * h * np.cos(k)) / T[:, None]
    return np.mean((x / np.cosh(x)) ** 2, axis=1)


critical, gapped = chain(1.0), chain(2.0)

for theme, text, olive in (("light", "black", COLORS["olive"]), ("dark", "#E0E0E0", "#B8C46A")):
    names = ("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color")
    with plt.rc_context(dict.fromkeys(names, text) | {"svg.hashsalt": "guide", "font.size": 12}):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        ax.plot(T, infinite_chain(1.0), color=text, linewidth=1.5)
        ax.plot(T, infinite_chain(2.0), color=text, linewidth=1.5, label="infinite chain")
        ax.plot(T[::2], critical[::2], "o", color=olive, markersize=5, label="$h = 1$")
        ax.plot(T[::2], gapped[::2], "s", color=olive, markersize=5, mfc="none", label="$h = 2$")
        ax.set_xlabel("temperature, $T$")
        ax.set_ylabel("specific heat per site")
        ax.legend(frameon=False)
        fig.tight_layout()
        path = FOLDER / f"thermodynamics-{theme}.svg"
        fig.savefig(path, transparent=True, metadata={"Date": None})
