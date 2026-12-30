"""
Numerical kernels shared by the other modules: the Pfaffian, and the loops over
site pairs and over blocks. They are compiled with numba; where numba is missing
or does not load, the same code runs on numpy.

Private module: it works on plain arrays and imports nothing from the package.
"""

import functools
import math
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
def _xx_matrix(M, rows, cols):
    """
    <sigma^x_i sigma^x_j> for the site pairs (rows[p], cols[p]), rows[p] < cols[p].

    M is the covariance matrix. The rows and the columns 2i+1..2j of the block are those of the
    operators (b_i, a_{i+1}, b_{i+1}, ..., a_j).
    """
    XX = np.eye(M.shape[0] // 2)
    for p in prange(rows.size):
        i, j = rows[p], cols[p]
        value = _pfaffian_inplace(M[2 * i + 1 : 2 * j + 1, 2 * i + 1 : 2 * j + 1].copy()).real
        XX[i, j] = value
        XX[j, i] = value
    return XX


@_parallel_kernel
def _entropy_profile(M, sizes):
    """Von Neumann entropies of the first l sites, for l in sizes, from the covariance matrix M."""
    S = np.empty(sizes.size)
    for p in prange(sizes.size):
        ell = sizes[p]
        # the eigenvalues of iM come in pairs +-λ_q; clip to avoid log(0)
        lam = np.linalg.eigvalsh(1j * M[: 2 * ell, : 2 * ell])[ell:]
        occupations = np.minimum(np.maximum((1 + lam) / 2, 1e-15), 1 - 1e-15)
        S[ell - 1] = -np.sum(
            occupations * np.log(occupations) + (1 - occupations) * np.log(1 - occupations)
        )
    return S


@njit(cache=_CACHE)
def _set_correlations(M, a, scale, column_a, column_b):
    """Rows and columns a and a + 1 of M. Inside _measure_site numba makes its update 1.5 times slower."""
    M[:, a] = scale * column_a
    M[:, a + 1] = scale * column_b
    M[a, :] = -scale * column_a
    M[a + 1, :] = -scale * column_b


@njit(cache=_CACHE)
def _measure_site(M, j, zeta, root):
    """
    Covariance matrix after sqrt((1 + ζ σ^z_j) / 2) acts on the two sides of the state. In place.

    This is a measurement of the site j with the outcome sign(ζ) and the strength |ζ|: a projective
    one for ζ = +1 or -1. `root` is sqrt(1 - ζ^2), apart because ζ does not give it when it is small:
    for ζ = tanh(x) it is 1 / cosh(x).

    With a = 2j, b = 2j+1 and D = 1 + ζ M_ab, for p and q different from a and b

        M_pq -> M_pq + ζ (M_pb M_qa - M_pa M_qb) / D
        M_pa -> root M_pa / D, and the same for b
        M_ab -> (M_ab + ζ) / D

    The matrix stays exactly antisymmetric. D is twice the probability of the outcome, which the
    caller must check: it cannot be zero.
    """
    a, b = 2 * j, 2 * j + 1
    column_a = M[:, a].copy()
    column_b = M[:, b].copy()
    column_a[a : b + 1] = 0
    column_b[a : b + 1] = 0
    # With o = sign(ζ), D = (1 - |ζ|) + |ζ| (1 + o M_ab) is a sum of positive terms, and M_ab + ζ is
    # o times (1 + o M_ab) - (1 - |ζ|). For ζ = o the new M_ab is exactly o.
    o = 1.0 if zeta > 0 else -1.0
    projective = 1 + o * M[a, b]
    if projective < 1:
        # The rows of M have norm 1 or less, which gives a lower bound. It is reached by the pure
        # states, and it has a smaller rounding error when the probability is small. The sum is
        # that of cumsum because np.sum adds in another order with numba.
        norms = np.cumsum(column_a**2 + column_b**2)[-1]
        projective = max(projective, norms / (2 * (1 - o * M[a, b])))
    rest = root**2 / (1 + abs(zeta))  # 1 - |ζ|, with all its digits when it is small
    denominator = rest + abs(zeta) * projective
    update = column_b * (zeta / denominator)
    M += np.outer(update, column_a) - np.outer(column_a, update)
    M[a : b + 1, :] = 0
    M[:, a : b + 1] = 0
    if root > 0:
        _set_correlations(M, a, root / denominator, column_a, column_b)
    M[a, b] = o * (projective - rest) / denominator
    M[b, a] = -M[a, b]


@njit(cache=_CACHE)
def _monitor_sites(M, sites, roots, dt, uniform, normal):
    """
    Continuous monitoring of some sites for a time dt without H, one after the other. In place.

    `roots` are the square roots of the rates, and `uniform` and `normal` the random numbers, one of
    each kind for every site. It returns the records of σ^z, sqrt(g) <σ^z> dt + dW with g the rate.

    If the occupation of a site is certain, z is always its value. Only the noise can give x the
    other sign: x z = g dt + sqrt(g dt) ξ is never below -ξ^2 / 4. Then |x| stays
    far from the values, above 350, where the denominator of _measure_site vanishes.
    """
    record = np.empty(sites.size)
    for k in range(sites.size):
        a = 2 * sites[k]
        z = 1.0 if uniform[k] < (1 + M[a, a + 1]) / 2 else -1.0
        record[k] = z * roots[k] * dt + math.sqrt(dt) * normal[k]
        x = roots[k] * record[k]
        decay = math.exp(-abs(x))
        _measure_site(M, sites[k], math.tanh(x), 2 * decay / (1 + decay**2))  # 1 / cosh(x)
    return record


@njit(cache=_CACHE)
def _sample_sites(M, uniform):
    """Occupations of all the sites, measured in order, from one uniform number for each site."""
    occupations = np.empty(uniform.size, dtype=np.int64)
    M = M.copy()
    for j in range(uniform.size):  # M holds only the sites from j on, given the outcomes before j
        occupations[j] = uniform[j] < (1 - M[0, 1]) / 2
        _measure_site(M, 0, 1.0 - 2 * occupations[j], 0.0)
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
