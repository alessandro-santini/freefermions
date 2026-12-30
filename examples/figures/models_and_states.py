"""Figure of the page "Models and states" of the guide, for the light and the dark theme."""

import matplotlib.pyplot as plt
import numpy as np
from style import save, themes

from freefermions import IsingChain

fields = np.linspace(0, 2, 41)
lowest = np.array([2 * IsingChain(L=100, J=1.0, h=h, pbc=False).energies[:2] for h in fields])


for theme, ink, colors in themes():
    ax = plt.gca()
    ax.plot(fields, 2 * abs(1 - fields), color=ink, linewidth=1.5, label="$2|1 - h|$")
    ax.plot(fields, lowest[:, 0], "o", color=colors["olive"], markersize=5, label="lowest")
    ax.plot(
        fields, lowest[:, 1], "s", color=colors["purple"], markersize=5, mfc="none", label="second"
    )
    ax.set_xlabel("field, $h$")
    ax.set_ylabel("excitation energy")
    ax.legend(frameon=False)
    save("models-and-states", theme)
