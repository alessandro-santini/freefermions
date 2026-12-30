"""Figure of the page "Correlations" of the guide, for the light and the dark theme."""

import matplotlib.pyplot as plt
import numpy as np
from style import save, themes

from freefermions import GaussianState, IsingChain
from freefermions.correlators import xx

distances = np.arange(1, 31)


def correlations(h):
    state = GaussianState.ground(IsingChain(L=200, J=1.0, h=h, pbc=True))
    return [xx(state, 0, int(d)) for d in distances]


xx_critical, xx_ordered = correlations(1.0), correlations(0.5)
line = np.linspace(1, 30, 200)


for theme, ink, colors in themes():
    ax = plt.gca()
    ax.plot(line, np.full(200, (1 - 0.5**2) ** 0.25), color=ink, linewidth=1.5)
    ax.plot(line, 0.645 * line**-0.25, color=ink, linewidth=1.5, label="infinite chain")
    ax.plot(distances, xx_ordered, "s", color=colors["purple"], markersize=5, label="$h = 0.5$")
    ax.plot(distances, xx_critical, "o", color=colors["olive"], markersize=5, label="$h = 1$")
    ax.set_xlabel("distance, $d$")
    ax.set_ylabel(r"$\langle \sigma^x_0 \sigma^x_d \rangle$")
    ax.set_ylim(0, 1)
    ax.legend(frameon=False, loc="lower center", ncols=3)
    save("correlations", theme)
