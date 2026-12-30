"""Figure of the page "Dynamics" of the guide, for the light and the dark theme."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from freefermions import GaussianState, XYHamiltonian
from freefermions.correlators import magnetization_z
from freefermions.dynamics import sesolve
from freefermions.visualization import COLORS

FOLDER = Path(__file__).parents[2] / "docs" / "images" / "guide"

H0 = XYHamiltonian(L=100, Jx=1.0, Jy=0.0, hz=2.0, pbc=False)
H1 = XYHamiltonian(L=100, Jx=1.0, Jy=0.0, hz=0.5, pbc=False)
times = np.linspace(0, 10, 101)
result = sesolve(
    H1, GaussianState.ground(H0), times, e_ops=lambda t, state: magnetization_z(state)[50]
)

# Infinite chain: for each momentum k a spin along the direction of the field 2 turns around that
# of the field 0.5, with the frequency 4 epsilon_k
k = (np.arange(2000) + 0.5) * np.pi / 2000
angle0, angle1 = (np.arctan2(np.sin(k), h - np.cos(k)) for h in (2.0, 0.5))
energy = np.sqrt(1 + 0.5**2 - np.cos(k))
line = np.linspace(0, 10, 501)
steady = np.cos(angle0 - angle1) * np.cos(angle1)
turning = np.sin(angle0 - angle1) * np.sin(angle1)
exact = np.mean(steady - turning * np.cos(4 * energy * line[:, None]), axis=1)

for theme, text, olive in (("light", "black", COLORS["olive"]), ("dark", "#E0E0E0", "#B8C46A")):
    names = ("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color")
    with plt.rc_context(dict.fromkeys(names, text) | {"svg.hashsalt": "guide", "font.size": 12}):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        ax.plot(line, exact, color=text, linewidth=1.5, label="infinite chain")
        ax.plot(
            times[::2], result.expect[0][::2], "o", color=olive, markersize=5, label="$L = 100$"
        )
        ax.set_xlabel("time, $t$")
        ax.set_ylabel(r"$\langle \sigma^z \rangle$ in the middle")
        ax.legend(frameon=False)
        fig.tight_layout()
        path = FOLDER / f"dynamics-{theme}.svg"
        fig.savefig(path, transparent=True, metadata={"Date": None})
