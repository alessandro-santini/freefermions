"""Figure of the page "Open systems" of the guide, for the light and the dark theme."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from freefermions import GaussianState, XYHamiltonian
from freefermions.dynamics import fermion_gain, fermion_loss, mesolve
from freefermions.visualization import COLORS

FOLDER = Path(__file__).parents[2] / "docs" / "images" / "guide"
L, loss, gain = 50, 0.3, 0.1

H = XYHamiltonian(L=L, Jx=1.0, Jy=1.0, hz=0.0, pbc=False)
full = GaussianState.from_correlations(np.eye(L), np.zeros((L, L)))
times = np.linspace(0, 15, 61)
c_ops = fermion_loss([loss] * L) + fermion_gain([gain] * L)
n = mesolve(H, full, times, c_ops, e_ops=lambda t, state: state.G[25, 25].real).expect[0]
line = np.linspace(0, 15, 200)
steady = gain / (loss + gain)

for theme, text, olive in (("light", "black", COLORS["olive"]), ("dark", "#E0E0E0", "#B8C46A")):
    names = ("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color")
    with plt.rc_context(dict.fromkeys(names, text) | {"svg.hashsalt": "guide", "font.size": 12}):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        exact = steady + (1 - steady) * np.exp(-(loss + gain) * line)
        ax.plot(line, exact, color=text, linewidth=1.5, label="exact")
        ax.plot(times[::2], n[::2], "o", color=olive, markersize=5, label="site 25")
        ax.set_xlabel("time, $t$")
        ax.set_ylabel("density")
        ax.set_ylim(0, 1.05)
        ax.legend(frameon=False)
        fig.tight_layout()
        path = FOLDER / f"open-systems-{theme}.svg"
        fig.savefig(path, transparent=True, metadata={"Date": None})
