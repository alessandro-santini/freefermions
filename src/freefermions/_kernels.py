"""
Numerical kernels shared by the other modules: the Pfaffian, and the loops over
site pairs and over blocks. They are compiled when numba is installed.

Private module: it works on plain arrays and imports nothing from the package.
"""

import numpy as np

try:  # optional accelerator: pip install numba scipy
    import scipy  # noqa: F401  numba needs scipy's LAPACK and aborts without it
    from numba import njit, prange

    HAVE_NUMBA = True
except ImportError:
    HAVE_NUMBA = False
    prange = range

    def njit(*args, **kwargs):
        return lambda f: f


def _pfaffian_numpy(A):
    """In-place Parlett-Reid Pfaffian with numpy slice operations."""
    n = A.shape[0]
    if n % 2:
        return 0j
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        pivot = k + 1 + np.abs(A[k + 1 :, k]).argmax()
        if pivot != k + 1:  # swap rows and columns k+1 <-> pivot, flips the sign
            A[[k + 1, pivot], :] = A[[pivot, k + 1], :]
            A[:, [k + 1, pivot]] = A[:, [pivot, k + 1]]
            pf = -pf
        if A[k + 1, k] == 0:
            return 0j
        pf *= A[k, k + 1]
        if k + 2 < n:
            tau = A[k, k + 2 :] / A[k, k + 1]
            col = A[k + 2 :, k + 1]
            A[k + 2 :, k + 2 :] += np.outer(tau, col) - np.outer(col, tau)
    return pf


@njit(cache=True)
def _pfaffian_loops(A):
    """Same algorithm as _pfaffian_numpy with explicit loops, for numba."""
    n = A.shape[0]
    if n % 2:
        return 0j
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        pivot = k + 1
        for r in range(k + 2, n):
            if abs(A[r, k]) > abs(A[pivot, k]):
                pivot = r
        if pivot != k + 1:
            for idx in range(n):
                A[k + 1, idx], A[pivot, idx] = A[pivot, idx], A[k + 1, idx]
            for idx in range(n):
                A[idx, k + 1], A[idx, pivot] = A[idx, pivot], A[idx, k + 1]
            pf = -pf
        if A[k + 1, k] == 0:
            return 0j
        pf *= A[k, k + 1]
        tau = A[k, k + 2 :] / A[k, k + 1]
        col = A[k + 2 :, k + 1].copy()
        n_rest = n - k - 2
        for r in range(n_rest):  # rank-2 update of the upper triangle ...
            row = A[k + 2 + r, k + 2 :]
            for c in range(r + 1, n_rest):
                row[c] += tau[r] * col[c] - col[r] * tau[c]
        for r in range(n_rest):  # ... mirrored into the lower one
            for c in range(r + 1, n_rest):
                A[k + 2 + c, k + 2 + r] = -A[k + 2 + r, k + 2 + c]
    return pf


_pfaffian_inplace = _pfaffian_loops if HAVE_NUMBA else _pfaffian_numpy


def _fixed_permutation(n):
    # prange hands each thread one contiguous chunk, but the cost per item grows
    # like size^3: a fixed (seeded) shuffle spreads the expensive items over all threads.
    return np.random.default_rng(0).permutation(n)


@njit(parallel=True, cache=True)
def _xx_matrix(Gamma, rows, cols):
    """
    <sigma^x_i sigma^x_j> for the site pairs (rows[p], cols[p]), rows[p] < cols[p].

    The argument Gamma is the matrix <γ_m γ_n> = 1 + Γ, with 1 on the diagonal, while
    Γ = iM of the theory pages has zero diagonal.
    """
    XX = np.eye(Gamma.shape[0] // 2, dtype=np.complex128)
    for p in prange(rows.size):
        i, j = rows[p], cols[p]
        # operators (b_i, a_{i+1}, b_{i+1}, ..., a_j): contiguous indices 2i+1..2j
        Gamma_sub = Gamma[2 * i + 1 : 2 * j + 1, 2 * i + 1 : 2 * j + 1]
        # the antisymmetric part of 1 + Γ is Γ, whose Pfaffian is needed
        value = (-1j) ** (j - i) * _pfaffian_inplace((Gamma_sub - Gamma_sub.T) / 2)
        XX[i, j] = value
        XX[j, i] = value
    return XX


@njit(cache=True)
def _entropy(G, F, ell):
    """Entanglement entropy of sites [0, ell) from the stored correlators G, F."""
    G_sub, F_sub, I = G[:ell, :ell], F[:ell, :ell], np.eye(ell)

    # 2 ell x 2 ell matrix of the Majorana correlations of the subsystem. It is the
    # opposite of the covariance matrix M of the theory pages, <γ_m γ_n> = δ_mn + i M_mn,
    # and in the order (a_0, ..., a_{ell-1}, b_0, ..., b_{ell-1}) instead of the interleaved
    # one. The spectrum of i*cov is the same as that of iM, since it is symmetric around
    # zero, but the two matrices must not be mixed.
    cov = np.empty((2 * ell, 2 * ell), dtype=np.complex128)
    cov[:ell, :ell] = -1j * (G_sub - G_sub.T + F_sub - F_sub.conj())
    cov[:ell, ell:] = -I + G_sub + G_sub.T - F_sub - F_sub.conj()
    cov[ell:, :ell] = I - G_sub - G_sub.T - F_sub - F_sub.conj()
    cov[ell:, ell:] = -1j * (G_sub - G_sub.T - F_sub + F_sub.conj())

    # Eigenvalues of i*cov give the entanglement spectrum; clip to avoid log(0)
    occupations = (1 + np.linalg.eigvalsh(1j * cov)[ell:]) / 2
    occupations = np.minimum(np.maximum(occupations, 1e-15), 1 - 1e-15)
    return -np.sum(occupations * np.log(occupations) + (1 - occupations) * np.log(1 - occupations))


@njit(parallel=True, cache=True)
def _entropy_profile(G, F, sizes):
    S = np.empty(sizes.size)
    for p in prange(sizes.size):
        S[sizes[p] - 1] = _entropy(G, F, sizes[p])
    return S


@njit(cache=True)
def _project_site(M, j, x):
    """
    Covariance matrix after a measurement of the site j that gave σ^z_j = x, +1 or -1. In place.

    For p and q different from a = 2j and b = 2j+1

        M_pq -> M_pq + x (M_pb M_qa - M_pa M_qb) / (1 + x M_ab)

    and the site j is left without correlations: its rows and columns vanish, except M_ab = x.
    The matrix stays exactly antisymmetric. The denominator is twice the probability of x.
    """
    a, b = 2 * j, 2 * j + 1
    column_a = M[:, a].copy()
    column_b = M[:, b] * (x / (1 + x * M[a, b]))
    column_a[a : b + 1] = 0
    column_b[a : b + 1] = 0
    M += np.outer(column_b, column_a) - np.outer(column_a, column_b)
    M[a : b + 1, :] = 0
    M[:, a : b + 1] = 0
    M[a, b] = x
    M[b, a] = -x


@njit(cache=True)
def _sample_sites(M, uniform):
    """Occupations of all the sites, measured in order, from one uniform number for each site."""
    occupations = np.empty(uniform.size, dtype=np.int64)
    M = M.copy()
    for j in range(uniform.size):  # M holds only the sites from j on, given the outcomes before j
        occupations[j] = uniform[j] < (1 - M[0, 1]) / 2
        _project_site(M, 0, 1.0 - 2 * occupations[j])
        M = M[2:, 2:]
    return occupations


def pfaffian(A: np.ndarray) -> complex:
    """
    Pfaffian of an antisymmetric matrix, O(n^3).

    Parlett-Reid tridiagonalization with partial pivoting (Wimmer,
    arXiv:1102.3440): each step eliminates one 2x2 block and contributes
    a factor A[k, k+1]; each row/column swap flips the sign.
    """
    return _pfaffian_inplace(np.array(A, dtype=np.complex128))  # copy
