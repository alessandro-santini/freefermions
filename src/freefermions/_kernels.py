"""
Numerical kernels shared by the other modules: the Pfaffian, and the loops over
site pairs and over blocks. They are compiled with numba; where numba is missing
or does not load, the same code runs on numpy.

Private module: it works on plain arrays and imports nothing from the package.
"""

import functools
import os
import threading
import types
import warnings

import numpy as np

try:
    import numba  # noqa: F401  first, so that a missing numba is recognized
    import scipy  # noqa: F401  numba needs scipy's LAPACK and aborts without it
    from numba import njit, prange

    HAVE_NUMBA = True
except (ImportError, OSError) as error:  # OSError: the LLVM library does not load
    if not (isinstance(error, ModuleNotFoundError) and error.name == "numba"):
        warnings.warn(f"numba cannot be used, the slower numpy version runs: {error}", stacklevel=2)
    HAVE_NUMBA = False
    prange = range

    def njit(*args, **kwargs):
        return lambda f: f


try:
    njit(cache=True)(lambda: None)
    _CACHE = True
except RuntimeError:  # no folder is writable: compile again in every process
    _CACHE = False


# The threads of numba are not safe in two cases: two Python threads in a parallel loop at the same
# time (macOS), and a parallel loop in a forked process whose parent ran one (OpenMP on Linux). Both
# abort the process. Hence one lock for all the parallel kernels, reentrant because a signal handler
# may call them, and a version without threads for the forked processes, which needs no lock.
_parallel_lock = threading.RLock()
_forked = False


def _after_fork():
    global _forked
    _forked = True


if HAVE_NUMBA and hasattr(os, "register_at_fork"):  # not on Windows
    os.register_at_fork(after_in_child=_after_fork)


def _parallel_kernel(kernel):
    """Compile a kernel with a prange loop. For every kernel that runs in parallel."""
    if not HAVE_NUMBA:
        return kernel
    parallel = njit(parallel=True, cache=_CACHE)(kernel)
    # The cache on disk tells two functions apart by their name, not by the options of njit.
    copy = types.FunctionType(kernel.__code__, kernel.__globals__, kernel.__name__)
    copy.__qualname__ = kernel.__qualname__ + "_serial"
    serial = njit(cache=_CACHE)(copy)

    @functools.wraps(kernel)
    def run(*args, **kwargs):
        if _forked:
            return serial(*args, **kwargs)
        with _parallel_lock:
            return parallel(*args, **kwargs)

    return run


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


@njit(cache=_CACHE)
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


@_parallel_kernel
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


@njit(cache=_CACHE)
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


@_parallel_kernel
def _entropy_profile(G, F, sizes):
    S = np.empty(sizes.size)
    for p in prange(sizes.size):
        S[sizes[p] - 1] = _entropy(G, F, sizes[p])
    return S


@njit(cache=_CACHE)
def _project_site(M, j, o):
    """
    Covariance matrix after a measurement of the site j that gave σ^z_j = o, +1 or -1. In place.

    For p and q different from a = 2j and b = 2j+1

        M_pq -> M_pq + o (M_pb M_qa - M_pa M_qb) / (1 + o M_ab)

    and the site j is left without correlations: its rows and columns vanish, except M_ab = o.
    The matrix stays exactly antisymmetric. The denominator is twice the probability of o, which
    the caller must check: it cannot be zero.
    """
    a, b = 2 * j, 2 * j + 1
    column_a = M[:, a].copy()
    column_b = M[:, b].copy()
    column_a[a : b + 1] = 0
    column_b[a : b + 1] = 0
    denominator = 1 + o * M[a, b]
    if denominator < 1:
        # The rows of M have norm 1 or less, which gives a lower bound. It is reached by the pure
        # states, and it has a smaller rounding error when the probability is small. The sum is
        # that of cumsum because np.sum adds in another order with numba.
        norms = np.cumsum(column_a**2 + column_b**2)[-1]
        denominator = max(denominator, norms / (2 * (1 - o * M[a, b])))
    column_b *= o / denominator
    M += np.outer(column_b, column_a) - np.outer(column_a, column_b)
    M[a : b + 1, :] = 0
    M[:, a : b + 1] = 0
    M[a, b] = o
    M[b, a] = -o


@njit(cache=_CACHE)
def _sample_sites(M, uniform):
    """Occupations of all the sites, measured in order, from one uniform number for each site."""
    occupations = np.empty(uniform.size, dtype=np.int64)
    M = M.copy()
    for j in range(uniform.size):  # M holds only the sites from j on, given the outcomes before j
        occupations[j] = uniform[j] < (1 - M[0, 1]) / 2
        _project_site(M, 0, 1.0 - 2 * occupations[j])
        M = M[2:, 2:]
    return occupations


@_parallel_kernel
def _xx_matrix_with_parity(M, rows, cols):
    """
    <P sigma^x_i sigma^x_j> for the site pairs (rows[p], cols[p]), rows[p] < cols[p].

    M is the covariance matrix. Each average is the Pfaffian of M without the rows and the columns
    2i+1..2j, those of the operators in sigma^x_i sigma^x_j. The diagonal of the result is zero.
    """
    XX = np.zeros((M.shape[0] // 2, M.shape[0] // 2))
    for p in prange(rows.size):
        i, j = rows[p], cols[p]
        left, right = 2 * i + 1, 2 * j + 1
        rest = np.empty((M.shape[0] - right + left, M.shape[0] - right + left))
        rest[:left, :left] = M[:left, :left]
        rest[:left, left:] = M[:left, right:]
        rest[left:, :left] = M[right:, :left]
        rest[left:, left:] = M[right:, right:]
        value = _pfaffian_inplace(rest).real
        XX[i, j] = value
        XX[j, i] = value
    return XX


def pfaffian(A: np.ndarray) -> complex:
    """
    Pfaffian of an antisymmetric matrix, O(n^3).

    Parlett-Reid tridiagonalization with partial pivoting (Wimmer,
    arXiv:1102.3440): each step eliminates one 2x2 block and contributes
    a factor A[k, k+1]; each row/column swap flips the sign.
    """
    return _pfaffian_inplace(np.array(A, dtype=np.complex128))  # copy
