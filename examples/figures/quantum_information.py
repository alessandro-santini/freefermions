"""Figure of the page "Quantum information" of the guide, for the light and the dark theme."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from freefermions import GaussianState, XYHamiltonian
from freefermions.quantum_info import entropy_profile
from freefermions.visualization import COLORS

FOLDER = Path(__file__).parents[2] / "docs" / "images" / "guide"
L = 200


def ground(h):
    H = XYHamiltonian(L=L, Jx=1.0, Jy=0.0, hz=h, pbc=False)
    return GaussianState.ground(H, parity=0)


sizes = np.arange(1, L)
S_critical, S_gapped = entropy_profile(ground(1.0)), entropy_profile(ground(1.5))
line = np.log(2 * L / np.pi * np.sin(np.pi * sizes / L)) / 12
line += S_critical[L // 2 - 1] - line[L // 2 - 1]

for theme, text, olive in (("light", "black", COLORS["olive"]), ("dark", "#E0E0E0", "#B8C46A")):
    names = ("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color")
    with plt.rc_context(dict.fromkeys(names, text) | {"svg.hashsalt": "guide", "font.size": 12}):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        ax.plot(sizes, line, color=text, linewidth=1.5, label="$c = 1/2$")
        ax.plot(sizes[::6], S_critical[::6], "o", color=olive, markersize=5, label="$h = 1$")
        ax.plot(sizes[::6], S_gapped[::6], "s", color=olive, markersize=5, label="$h = 1.5$")
        ax.set_xlabel(r"size of the block, $\ell$")
        ax.set_ylabel("entropy")
        ax.set_ylim(0, 0.75)
        ax.legend(frameon=False, loc="center", bbox_to_anchor=(0.5, 0.45), ncols=3)
        fig.tight_layout()
        path = FOLDER / f"quantum-information-{theme}.svg"
        fig.savefig(path, transparent=True, metadata={"Date": None})
