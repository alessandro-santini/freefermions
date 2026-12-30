"""Figure of the page "Models and states" of the guide, for the light and the dark theme."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from freefermions import XYHamiltonian
from freefermions.visualization import COLORS

FOLDER = Path(__file__).parents[2] / "docs" / "images" / "guide"

fields = np.linspace(0, 2, 41)
lowest = np.array(
    [2 * XYHamiltonian(L=100, Jx=1.0, Jy=0.0, hz=h, pbc=False).energies[:2] for h in fields]
)

for theme, text, olive in (("light", "black", COLORS["olive"]), ("dark", "#E0E0E0", "#B8C46A")):
    names = ("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color")
    with plt.rc_context(dict.fromkeys(names, text) | {"svg.hashsalt": "guide", "font.size": 12}):
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        ax.plot(fields, 2 * abs(1 - fields), color=text, linewidth=1.5, label="$2|1 - h|$")
        ax.plot(fields, lowest[:, 0], "o", color=olive, markersize=5, label="lowest")
        ax.plot(fields, lowest[:, 1], "s", color=olive, markersize=5, mfc="none", label="second")
        ax.set_xlabel("field, $h$")
        ax.set_ylabel("excitation energy")
        ax.legend(frameon=False)
        fig.tight_layout()
        path = FOLDER / f"models-and-states-{theme}.svg"
        fig.savefig(path, transparent=True, metadata={"Date": None})
