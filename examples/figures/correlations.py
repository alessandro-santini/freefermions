"""Figure of the page "Correlations" of the guide, for the light and the dark theme."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from freefermions import GaussianState, XYHamiltonian
from freefermions.correlators import xx
from freefermions.visualization import COLORS

FOLDER = Path(__file__).parents[2] / "docs" / "images" / "guide"

distances = np.arange(1, 31)


def correlations(h):
    H = XYHamiltonian(L=200, Jx=1.0, Jy=0.0, hz=h, parity=0)
    state = GaussianState.ground(H, parity=0)
    return [xx(state, 0, int(d)) for d in distances]


xx_critical, xx_ordered = correlations(1.0), correlations(0.5)
line = np.linspace(1, 30, 200)

for theme, text, olive in (("light", "black", COLORS["olive"]), ("dark", "#E0E0E0", "#B8C46A")):
    names = ("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color")
    with plt.rc_context(dict.fromkeys(names, text) | {"svg.hashsalt": "guide", "font.size": 12}):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        ax.plot(line, np.full(200, (1 - 0.5**2) ** 0.25), color=text, linewidth=1.5)
        ax.plot(line, 0.645 * line**-0.25, color=text, linewidth=1.5, label="infinite chain")
        ax.plot(distances, xx_ordered, "s", color=olive, markersize=5, label="$h = 0.5$")
        ax.plot(distances, xx_critical, "o", color=olive, markersize=5, label="$h = 1$")
        ax.set_xlabel("distance, $d$")
        ax.set_ylabel(r"$\langle \sigma^x_0 \sigma^x_d \rangle$")
        ax.set_ylim(0, 1)
        ax.legend(frameon=False, loc="lower center", ncols=3)
        fig.tight_layout()
        path = FOLDER / f"correlations-{theme}.svg"
        fig.savefig(path, transparent=True, metadata={"Date": None})
