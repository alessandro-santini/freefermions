"""Exact diagonalization of small spin chains with QuTiP: the reference for the tests."""

import numpy as np
import qutip as qt

from freefermions import FermionicHamiltonian


def site_ops(op, L):
    """The single-site operator `op` on every site of an L-site chain."""
    ops = []
    for site in range(L):
        factors = [qt.qeye(2)] * L
        factors[site] = op
        ops.append(qt.tensor(factors))
    return ops


def xy_hamiltonian(L, Jx, Jy, h, pbc):
    """H = -sum_i [Jx X_i X_{i+1} + Jy Y_i Y_{i+1} + h Z_i], with one number or L for each."""
    Jx, Jy, h = (np.broadcast_to(value, L) for value in (Jx, Jy, h))
    X, Y, Z = (site_ops(op, L) for op in (qt.sigmax(), qt.sigmay(), qt.sigmaz()))
    bonds = [(i, i + 1) for i in range(L - 1)]
    if pbc and L > 1:
        bonds.append((L - 1, 0))
    H = 0
    for i, j in bonds:
        H -= Jx[i] * X[i] * X[j] + Jy[i] * Y[i] * Y[j]
    for i in range(L):
        H -= h[i] * Z[i]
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


def fermions(sector):
    """The Hamiltonian of a sector of a periodic chain, on the states of both parities."""
    return FermionicHamiltonian(sector.A, sector.B)


def lowest_energy_by_parity(H, L):
    """Lowest eigenvalue of H in the even and in the odd sector of P = prod_i Z_i."""
    parity = qt.tensor([qt.sigmaz()] * L).diag().real
    matrix = H.full()
    return tuple(
        float(np.linalg.eigvalsh(matrix[np.ix_(parity == sign, parity == sign)])[0])
        for sign in (1, -1)
    )


def kitaev_cluster_hamiltonian(L, h, alpha, J, pbc, kac_normalize):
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
        H -= h * Z[i]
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


def yy_correlations(psi, L):
    """Exact <Y_i Y_j> matrix."""
    Y = site_ops(qt.sigmay(), L)
    return np.array([[qt.expect(Y[i] * Y[j], psi) for j in range(L)] for i in range(L)])


def entropy(psi, ell):
    """Von Neumann entropy (natural log) of the first ell sites."""
    return qt.entropy_vn(psi.ptrace(list(range(ell))))


def evolve(H, psi, t):
    """exp(-i H t) |psi>."""
    return (-1j * t * H).expm() * psi


def thermal_state(H, beta):
    """
    exp(-beta H) / Tr exp(-beta H), also for beta = inf.

    The levels closer than 1e-9 to the lowest one are taken as degenerate with it.
    """
    energies, states = np.linalg.eigh(H.full())
    gaps = energies - energies[0]
    gaps[gaps < 1e-9] = 0.0
    weights = (gaps == 0).astype(float) if np.isinf(beta) else np.exp(-beta * gaps)
    rho = (states * weights) @ states.conj().T / weights.sum()
    return qt.Qobj(rho, dims=H.dims)


def majorana_ops(L):
    """The operators a_0, b_0, a_1, b_1, ... with a_j = c_j + c†_j and b_j = i (c†_j - c_j)."""
    return [op for c in fermion_ops(L) for op in (c + c.dag(), 1j * (c.dag() - c))]


def covariance(state, L):
    """M[m, n] = <g_m g_n> / i for m != n, for a ket or a density matrix."""
    g = majorana_ops(L)
    M = np.zeros((2 * L, 2 * L))
    for m in range(2 * L):
        for n in range(m):
            M[m, n] = qt.expect(g[m] * g[n], state).imag
    return M - M.T


def gaussian_state(M):
    """
    Density matrix of the Gaussian state with covariance matrix M.

    Each pair of eigenvalues +-x of iM gives a mode d, empty with probability (1 + x) / 2,
    and rho is the product over the modes of [1 + x (d d† - d† d)] / 2.
    """
    L = len(M) // 2
    g = majorana_ops(L)
    values, vectors = np.linalg.eigh(1j * M)  # ascending: the first L are the -x
    rho = qt.qeye([2] * L)
    for x, w in zip(-values[:L], vectors[:, :L].T, strict=True):
        d = sum(w[m] * g[m] for m in range(2 * L)) / np.sqrt(2)
        rho = rho * (1 + x * (d * d.dag() - d.dag() * d)) / 2
    return rho


def fermionic_ptrace(rho, sites, L):
    """
    Reduced density matrix of the fermions of some sites, on a chain of these sites alone.

    It has the same averages as rho for all the products of the Majorana operators of the sites.
    """
    g = [op.full() for op in majorana_ops(L)]
    small = [op.full() for op in majorana_ops(len(sites))]
    kept = [g[2 * site + k] for site in sites for k in (0, 1)]
    reduced = 0
    for bits in range(2 ** len(kept)):
        product, product_small = np.eye(2**L), np.eye(2 ** len(sites))
        for m in range(len(kept)):
            if bits >> m & 1:
                product, product_small = product @ kept[m], product_small @ small[m]
        average = np.trace(rho.full() @ product.conj().T)
        reduced = reduced + average * product_small / 2 ** len(sites)
    return qt.Qobj(reduced, dims=[[2] * len(sites)] * 2)


def levels_by_parity(H, L):
    """The eigenvalues of H in the even and in the odd sector of P = prod_i Z_i."""
    parity = qt.tensor([qt.sigmaz()] * L).diag().real
    matrix = H.full()
    return tuple(
        np.linalg.eigvalsh(matrix[np.ix_(parity == sign, parity == sign)]) for sign in (1, -1)
    )


def thermodynamics(levels, beta):
    """
    ln Z, <H>, entropy and specific heat of a system with the given energy levels, also for beta = inf.

    The levels closer than 1e-9 to the lowest one are taken as degenerate with it.
    """
    lowest = min(levels)
    gaps = np.array(levels) - lowest
    gaps[gaps < 1e-9] = 0.0
    if np.isinf(beta):
        degeneracy = np.log(np.sum(gaps == 0))
        return -beta * lowest, lowest, degeneracy, 0.0
    weights = np.exp(-beta * gaps)
    log_z = np.log(weights.sum())
    p = weights / weights.sum()
    gap = p @ gaps
    heat = (beta * np.sqrt(p @ (gaps - gap) ** 2)) ** 2
    return log_z - beta * lowest, lowest + gap, log_z + beta * gap, heat


def pauli_averages(rho, L):
    """The averages of the 4^L products of Pauli matrices, in the order I, X, Y, Z of each site."""
    paulis = np.array([op.full() for op in (qt.qeye(2), qt.sigmax(), qt.sigmay(), qt.sigmaz())])
    averages = rho.full()[None]
    for _ in range(L):  # one site less in the matrices, and four times more of them
        D = averages.shape[1] // 2
        averages = np.einsum("kji,niajb->nkab", paulis, averages.reshape(-1, 2, D, 2, D))
        averages = averages.reshape(-1, D, D)
    return averages.ravel().real
