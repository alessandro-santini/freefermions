"""Figure of the page "Quantum information" of the guide, for the light and the dark theme."""

import matplotlib.pyplot as plt
import numpy as np
from style import save, themes

from freefermions import GaussianState, IsingChain
from freefermions.quantum_info import entropy_profile

L = 200


def ground(h):
    H = IsingChain(L=L, J=1.0, h=h, pbc=False)
    return GaussianState.ground(H, parity=0)


sizes = np.arange(1, L)
S_critical, S_gapped = entropy_profile(ground(1.0)), entropy_profile(ground(1.5))
line = np.log(2 * L / np.pi * np.sin(np.pi * sizes / L)) / 12
line += S_critical[L // 2 - 1] - line[L // 2 - 1]


for theme, ink, colors in themes():
    ax = plt.gca()
    ax.plot(sizes, line, color=ink, linewidth=1.5, label="$c = 1/2$")
    ax.plot(sizes[::6], S_critical[::6], "o", color=colors["olive"], markersize=5, label="$h = 1$")
    ax.plot(sizes[::6], S_gapped[::6], "s", color=colors["purple"], markersize=5, label="$h = 1.5$")
    ax.set_xlabel(r"size of the block, $\ell$")
    ax.set_ylabel("entropy")
    ax.set_ylim(0, 0.75)
    ax.legend(frameon=False, loc="center", bbox_to_anchor=(0.5, 0.45), ncols=3)
    save("quantum-information", theme)
