"""Figure of the page "Models and states" of the guide, for the light and the dark theme."""

import matplotlib.pyplot as plt
import numpy as np
from style import save, themes

from freefermions import IsingChain

fields = np.linspace(0, 2, 21)
lowest = np.array(
    [IsingChain(L=100, J=1.0, h=h, pbc=False).excitation_energies[:2] for h in fields]
)


for theme, ink, colors in themes():
    ax = plt.gca()
    ax.plot(fields, 2 * abs(1 - fields), color=ink, label="$2|1 - h|$")
    # the two energies are close for h > 1: the larger markers are behind
    second = {"color": colors["purple"], "markersize": 8, "label": "second"}
    ax.plot(fields, lowest[:, 1], "s", **second)
    ax.plot(fields, lowest[:, 0], "o", color=colors["olive"], markersize=4.5, label="lowest")
    ax.set_xlabel("field, $h$")
    ax.set_ylabel("excitation energy")
    ax.legend()
    save("models-and-states", theme)
