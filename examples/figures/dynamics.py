"""Figure of the page "Dynamics" of the guide, for the light and the dark theme."""

import matplotlib.pyplot as plt
import numpy as np
from style import save, themes

from freefermions import GaussianState, IsingChain
from freefermions.correlators import magnetization_z
from freefermions.dynamics import sesolve

H0 = IsingChain(L=100, J=1.0, h=2.0, pbc=False)
H1 = IsingChain(L=100, J=1.0, h=0.2, pbc=False)
times = np.linspace(0, 15, 151)
result = sesolve(
    H1, GaussianState.ground(H0), times, e_ops=lambda t, state: magnetization_z(state)[50]
)

# Infinite chain: for each momentum k a spin along the direction of the field 2 turns around that
# of the field 0.2, with the frequency 4 epsilon_k
k = (np.arange(2000) + 0.5) * np.pi / 2000
angle0, angle1 = (np.arctan2(np.sin(k), h - np.cos(k)) for h in (2.0, 0.2))
energy = np.sqrt(1 + 0.2**2 - 0.4 * np.cos(k))
line = np.linspace(0, 15, 751)
steady = np.cos(angle0 - angle1) * np.cos(angle1)
turning = np.sin(angle0 - angle1) * np.sin(angle1)
exact = np.mean(steady - turning * np.cos(4 * energy * line[:, None]), axis=1)


for theme, ink, colors in themes():
    ax = plt.gca()
    ax.plot(line, exact, color=ink, linewidth=1.5, label="infinite chain")
    ax.axhline(steady.mean(), color=ink, linewidth=1, linestyle=":", label="limit")
    points = {"color": colors["olive"], "markersize": 5, "label": "$L = 100$"}
    ax.plot(times[::2], result.expect[0][::2], "o", **points)
    ax.set_xlabel("time, $t$")
    ax.set_ylabel(r"$\langle \sigma^z \rangle$ in the middle")
    ax.legend(frameon=False, ncols=3)
    save("dynamics", theme)
