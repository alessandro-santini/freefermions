"""Exact diagonalization of small spin chains with QuTiP: the reference for the tests."""

import numpy as np
import qutip as qt


def site_ops(op, L):
    """The single-site operator `op` on every site of an L-site chain."""
    ops = []
    for site in range(L):
        factors = [qt.qeye(2)] * L
        factors[site] = op
        ops.append(qt.tensor(factors))
    return ops


def xy_hamiltonian(L, Jx, Jy, hz, pbc):
    """H = -sum_i [Jx X_i X_{i+1} + Jy Y_i Y_{i+1}] - hz sum_i Z_i."""
    X, Y, Z = (site_ops(op, L) for op in (qt.sigmax(), qt.sigmay(), qt.sigmaz()))
    bonds = [(i, i + 1) for i in range(L - 1)]
    if pbc and L > 2:
        bonds.append((L - 1, 0))
    H = 0
    for i, j in bonds:
        H -= Jx * X[i] * X[j] + Jy * Y[i] * Y[j]
    for i in range(L):
        H -= hz * Z[i]
    return H


def ground_state(H):
    """Ground state energy and state vector."""
    energies, states = H.eigenstates(eigvals=1)
    return float(energies[0]), states[0]


def correlators(psi, L):
    """Exact <X_i X_j> and <Z_i Z_j> matrices."""
    X, Z = site_ops(qt.sigmax(), L), site_ops(qt.sigmaz(), L)
    XX = np.array([[qt.expect(X[i] * X[j], psi) for j in range(L)] for i in range(L)])
    ZZ = np.array([[qt.expect(Z[i] * Z[j], psi) for j in range(L)] for i in range(L)])
    return XX, ZZ


def entropy(psi, ell):
    """Von Neumann entropy (natural log) of the first ell sites."""
    return qt.entropy_vn(psi.ptrace(list(range(ell))))


def evolve(H, psi, t):
    """exp(-i H t) |psi>."""
    return (-1j * t * H).expm() * psi
