"""
Ground state of a ring of Ising spins in the ordered phase, and a quench to the critical point.

Run with: uv run --group examples python examples/example_ising.py
"""

import matplotlib.pyplot as plt
import numpy as np

from freefermions import (
    GaussianState,
    XYHamiltonian,
    correlators,
    ground_state_energy_and_parity,
    quantum_info,
)
from freefermions.dynamics import sesolve
from freefermions.visualization import COLORS

L = 64
J = 1.0
h = 0.5

# With periodic boundaries the Hamiltonian depends on the fermion parity.
E0, _, parity = ground_state_energy_and_parity(XYHamiltonian, L, J, 0, h, pbc=True)
state = GaussianState.ground(XYHamiltonian(L, J, 0, h, parity=parity, pbc=True), parity=parity)
mz = correlators.magnetization_z(state)
zz = correlators.zz(state)
entropy = quantum_info.entropy_profile(state)
print(f"H = -J sum_i X_i X_i+1 - h sum_i Z_i, L = {L}, J = {J}, h = {h}")
print(f"energy per site   {E0 / L:.6f}, parity {parity}")
print(f"<Z_i>             {mz[0]:.6f}")
print(f"<Z_0 Z_1>         {zz[0, 1]:.6f}")
print(f"<X_0 X_1>         {correlators.xx(state, 0, 1):.6f}")
print(f"entropy of {L // 2} sites {entropy[L // 2 - 1]:.6f}")

# Quench of the field from 10 to 1
H0 = XYHamiltonian(L, J, 0, 10.0, parity=0, pbc=True)
H1 = XYHamiltonian(L, J, 0, 1.0, parity=0, pbc=True)
times = np.linspace(0, 10, 101)
e_ops = [H1, lambda t, state: correlators.magnetization_z(state)[0]]
energy, mz_t = sesolve(H1, GaussianState.ground(H0, parity=0), times, e_ops=e_ops).expect
print(f"quench to h = 1: energy {energy[0]:.6f} at t = 0 and {energy[-1]:.6f} at t = 10,")
print(f"                 ground state energy {H1.ground_state_energy():.6f}")

fig, axes = plt.subplots(1, 3, figsize=(13, 4))
distances = np.arange(1, 17)
axes[0].semilogy(distances, zz[0, distances] - mz[0] ** 2, "o", color=COLORS["olive"], markersize=4)
axes[0].set_xlabel("Distance $j$")
axes[0].set_ylabel(
    r"$\langle\sigma^z_0 \sigma^z_j\rangle - \langle\sigma^z_0\rangle \langle\sigma^z_j\rangle$"
)
axes[1].plot(np.arange(1, L), entropy, "o", color=COLORS["olive"], markersize=4)
axes[1].set_xlabel(r"Block size $\ell$")
axes[1].set_ylabel(r"$S_\ell$")
axes[2].plot(times, mz_t, color=COLORS["olive"])
axes[2].set_xlabel("Time $t$")
axes[2].set_ylabel(r"$\langle\sigma^z_i\rangle$")
for ax in axes:
    ax.grid(True)
fig.tight_layout()
plt.show()
