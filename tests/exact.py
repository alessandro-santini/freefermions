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
    if pbc and L > 1:
        bonds.append((L - 1, 0))
    H = 0
    for i, j in bonds:
        H -= Jx * X[i] * X[j] + Jy * Y[i] * Y[j]
    for i in range(L):
        H -= hz * Z[i]
    return H


def fermion_ops(L):
    """Jordan-Wigner fermions c_i = (prod_{k<i} Z_k) sigma^+_i."""
    ops = []
    for site in range(L):
        factors = [qt.sigmaz()] * site + [qt.sigmap()] + [qt.qeye(2)] * (L - site - 1)
        ops.append(qt.tensor(factors))
    return ops


def quadratic_hamiltonian(A, B):
    """H = sum_ij A_ij (c†_i c_j - c_j c†_i) + sum_ij (B_ij c†_i c†_j + B*_ij c_j c_i)."""
    L = len(A)
    c = fermion_ops(L)
    H = 0
    for i in range(L):
        for j in range(L):
            H += A[i, j] * (c[i].dag() * c[j] - c[j] * c[i].dag())
            H += B[i, j] * c[i].dag() * c[j].dag() + np.conj(B[i, j]) * c[j] * c[i]
    return H


def lowest_energy_by_parity(H, L):
    """Lowest eigenvalue of H in the even and in the odd sector of P = prod_i Z_i."""
    parity = qt.tensor([qt.sigmaz()] * L).diag().real
    matrix = H.full()
    return tuple(
        float(np.linalg.eigvalsh(matrix[np.ix_(parity == sign, parity == sign)])[0])
        for sign in (1, -1)
    )


def kitaev_cluster_hamiltonian(L, hz, alpha, J, pbc, kac_normalize):
    """
    Spin chain equal to the long-range Kitaev chain, built without fermions.

    Without the Jordan-Wigner string, (c†_l - c_l)(c†_r + c_r) is the spin operator
    X_l Z_{l+1} ... Z_{r-1} X_r, with the Z along the shorter path from l to r. The
    coupling at distance L/2 is divided equally between the two paths.
    """
    X, Z = site_ops(qt.sigmax(), L), site_ops(qt.sigmaz(), L)

    def path(left, right):
        op, k = X[left], (left + 1) % L
        while k != right:
            op, k = op * Z[k], (k + 1) % L
        return op * X[right]

    def distance(i, j):
        return min(j - i, L - (j - i)) if pbc else j - i

    norm = sum(distance(0, j) ** (-alpha) for j in range(1, L)) if kac_normalize else 1.0
    H = 0
    for i in range(L):
        H -= hz * Z[i]
        for j in range(i + 1, L):
            coupling = J * distance(i, j) ** (-alpha) / norm
            if not pbc or j - i < L - (j - i):
                H -= coupling * path(i, j)
            elif L - (j - i) < j - i:
                H -= coupling * path(j, i)
            else:
                H -= 0.5 * coupling * (path(i, j) + path(j, i))
    return H


def lowest_state_by_parity(H, L, parity):
    """Lowest eigenstate of H in the even (parity=0) or odd (parity=1) sector of P = prod_i Z_i."""
    sector = qt.tensor([qt.sigmaz()] * L).diag().real == (-1) ** parity
    _, vectors = np.linalg.eigh(H.full()[np.ix_(sector, sector)])
    amplitudes = np.zeros(2**L, dtype=complex)
    amplitudes[sector] = vectors[:, 0]
    return qt.Qobj(amplitudes, dims=[[2] * L, [1] * L])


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
