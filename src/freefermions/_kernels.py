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


def _exchange_numpy(A, p, q):
    """Exchange the rows p < q of A, and its columns p and q. In place."""
    A[[p, q], :] = A[[q, p], :]
    A[:, [p, q]] = A[:, [q, p]]


@njit(cache=_CACHE)
def _exchange_loops(A, p, q):
    """The upper triangle of _exchange_numpy for an antisymmetric A, with explicit loops, for numba."""
    for r in range(p):
        A[r, p], A[r, q] = A[r, q], A[r, p]
    for r in range(p + 1, q):
        A[p, r], A[r, q] = -A[r, q], -A[p, r]
    for c in range(q + 1, A.shape[0]):
        A[p, c], A[q, c] = A[q, c], A[p, c]
    A[p, q] = -A[p, q]


_exchange = _exchange_loops if HAVE_NUMBA else _exchange_numpy


def _eliminate_numpy(A, k, first, second):
    """Add second first^T - first second^T to the block of A that begins at k. In place."""
    rest = A[k:, k:]
    rest += np.outer(second, first)
    rest -= np.outer(first, second)


@njit(cache=_CACHE)
def _eliminate_loops(A, k, first, second):
    """The upper triangle of _eliminate_numpy with explicit loops, for numba: no temporary arrays."""
    for r in range(first.size - 1):
        row = A[k + r, k + r + 1 :]  # contiguous, unlike the rows of A[k:, k:] for numba
        first_r, second_r = first[r], second[r]
        first_c, second_c = first[r + 1 :], second[r + 1 :]
        for c in range(row.size):
            row[c] = row[c] + second_r * first_c[c] - first_r * second_c[c]


_eliminate = _eliminate_loops if HAVE_NUMBA else _eliminate_numpy


@njit(cache=_CACHE)
def _pfaffian_loops(A):
    """Same algorithm as _pfaffian_numpy with explicit loops, for numba, on the upper triangle only."""
    n = A.shape[0]
    if n % 2:
        return 0j
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        pivot = k + 1 + np.abs(A[k, k + 1 :]).argmax()
        if A[k, pivot] == 0:
            return 0j
        if pivot != k + 1:
            _exchange_loops(A, k + 1, pivot)
            pf = -pf
        pf *= A[k, k + 1]
        first, second = A[k, k + 2 :] / A[k, k + 1], A[k + 1, k + 2 :]
        _eliminate_loops(A, k + 2, first, second)
    return pf


_pfaffian_inplace = _pfaffian_loops if HAVE_NUMBA else _pfaffian_numpy


def _fixed_permutation(n):
    # prange hands each thread one contiguous chunk, but the cost per item grows
    # like size^3: a fixed (seeded) shuffle spreads the expensive items over all threads.
    return np.random.default_rng(0).permutation(n)


@_parallel_kernel
def _xx_rows(M, rows):
    """
    <sigma^x_i sigma^x_j> for the sites i in `rows` and all the j > i, from the covariance matrix M.

    The result has one row for each i, with 1 at the site i and 0 before it.

    The block of the pair (i, j) holds the rows and the columns 2i+1..2j of M, those of the
    operators (b_i, a_{i+1}, b_{i+1}, ..., a_j). For a given i the blocks are nested, and one
    elimination of the largest gives the Pfaffians of all of them: when the operators before the
    two of the site j are eliminated, the product of the pivots times the element of these two is
    the Pfaffian of the block of j.

    A step eliminates one of these two operators together with the other one or with one of the
    two of the next site: the pivot is the largest of these elements, for the operator where it
    compares better with the largest element of its row. The operator that is left out takes the
    place of the one taken from the next site, so that the operators of the first sites are
    still eliminated before the others. If the pivot is below a tenth of the largest element of
    its row, the Pfaffians of the blocks left are computed one by one, with any pivot.

    With numba the elimination works only on the upper triangle of the block.
    """
    L = M.shape[0] // 2
    XX = np.zeros((rows.size, L))
    for p in prange(rows.size):
        i = rows[p]
        XX[p, i] = 1.0
        A = M[2 * i + 1 : 2 * L - 1, 2 * i + 1 : 2 * L - 1].copy()
        product = 1.0  # of the pivots, with the sign of the exchanges
        j = i + 1
        for k in range(0, A.shape[0], 2):
            XX[p, j] = product * A[k, k + 1]
            j += 1
            if j == L:
                break
            # sizes of the elements of the two operators: the first four are those of the two sites
            row, other = np.abs(A[k, k:]), np.abs(A[k + 1, k:])
            other[0] = row[1]  # below the diagonal
            if other[:4].max() * row.max() > row[:4].max() * other.max():
                _exchange(A, k, k + 1)
                product = -product
                row = np.abs(A[k, k:])
            if row.max() == 0:  # all the larger blocks are singular, and XX is zero
                j = L
                break
            pivot = k + row[:4].argmax()
            if row[pivot - k] <= 0.1 * row.max():  # also where the product underflows to zero
                break
            if pivot != k + 1:
                _exchange(A, k + 1, pivot)
                product = -product
            product *= A[k, k + 1]
            first, second = A[k, k + 2 :] / A[k, k + 1], A[k + 1, k + 2 :].copy()
            _eliminate(A, k + 2, first, second)
        for left in range(j, L):
            block = M[2 * i + 1 : 2 * left + 1, 2 * i + 1 : 2 * left + 1].copy()
            XX[p, left] = _pfaffian_inplace(block).real
    return XX


@_parallel_kernel
def _entropy_profile(M, sizes, pure):
    """
    Von Neumann entropies of the first l sites, for l in sizes, from the covariance matrix M.

    In a pure state they are also those of the other sites, which are used where they are fewer.
    """
    S = np.empty(sizes.size)
    for p in prange(sizes.size):
        ell = sizes[p]
        # the eigenvalues of M^T M are the λ_q^2, each of them twice; clip to avoid log(0)
        if pure and 4 * ell > M.shape[0]:
            block = M[2 * ell :, 2 * ell :].copy()
        else:
            block = M[: 2 * ell, : 2 * ell].copy()
        lam = np.sqrt(np.maximum(np.linalg.eigvalsh(block.T @ block)[::2], 0))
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
    """
    Occupations of all the sites, measured in order, from one uniform number for each site.

    The measurement of a site adds to M the antisymmetric part of an outer product of the rows a
    and b of that site (see `_measure_site`). Here M is not updated: the two rows of a site are
    computed when it is measured, from the rows kept for the sites before it.
    """
    L = uniform.size
    occupations = np.empty(L, dtype=np.int64)
    rows_a = np.zeros((L, 2 * L))  # the row a of each site when it was measured ...
    rows_b = np.zeros((L, 2 * L))  # ... and its row b times o / denominator
    for j in range(L):
        a, b = 2 * j, 2 * j + 1
        before_a, before_b = rows_a[:j], rows_b[:j]
        pair = M[a : b + 1] + before_b[:, a : b + 1].T.copy() @ before_a
        pair -= before_a[:, a : b + 1].T.copy() @ before_b
        row_a, row_b = pair[0], pair[1]
        m = row_a[b]
        occupations[j] = uniform[j] < (1 - m) / 2
        o = 1.0 - 2 * occupations[j]
        row_a[: b + 1] = 0  # the sites up to j have no correlations with the others
        row_b[: b + 1] = 0
        denominator = 1 + o * m
        if denominator < 1:  # the bound of _measure_site
            norms = np.cumsum(row_a**2 + row_b**2)[-1]
            denominator = max(denominator, norms / (2 * (1 - o * m)))
        rows_a[j] = row_a
        rows_b[j] = row_b * (o / denominator)
    return occupations


@_parallel_kernel
def _sample_shots(M, uniform):
    """The occupations of _sample_sites for each row of `uniform`, one shot for each."""
    occupations = np.empty(uniform.shape, dtype=np.int64)
    for shot in prange(uniform.shape[0]):
        occupations[shot] = _sample_sites(M, uniform[shot])
    return occupations


@njit(cache=_CACHE)
def _subtract_site_loops(K, a, d, e):
    """Same operation as _subtract_site_numpy with explicit loops, for numba."""
    for r in range(a + 2, K.shape[0]):
        f, g = K[r, a] / d, K[r, a + 1] / e
        for c in range(a + 2, K.shape[1]):
            K[r, c] -= f * K[a, c] + g * K[a + 1, c]


def _subtract_site_numpy(K, a, d, e):
    """K[r, c] -= K[r, a] K[a, c] / d + K[r, a + 1] K[a + 1, c] / e after the row a + 1. In place."""
    K[a + 2 :, a + 2 :] -= K[a + 2 :, a : a + 2] / np.array([d, e]) @ K[a : a + 2, a + 2 :]


_subtract_site = _subtract_site_loops if HAVE_NUMBA else _subtract_site_numpy


@_parallel_kernel
def _log_probabilities(K, uniform):
    """
    Logarithms of the probabilities of random strings of Majorana operators, one for each row of `uniform`.

    A string is a set of indices of the 2L operators, with K = M (1 + M)^-1 for the covariance matrix
    M. The operators are taken in order: m is in the string with the probability p = K_mm, that is if
    its uniform number, between 0 and 1, is below p. Then

        K_rc -> K_rc - K_rm K_mc / d,    d = p if m is in the string, p - 1 if not

    for r and c larger than m. d is never zero. The two operators of a site are taken together, with
    one update of the other sites: this is almost twice as fast.
    """
    log_p = np.zeros(uniform.shape[0])
    for shot in prange(uniform.shape[0]):
        rest = K.copy()
        for a in range(0, K.shape[0], 2):
            b = a + 1
            p = rest[a, a]
            included = uniform[shot, a] < p
            log_p[shot] += np.log(p if included else 1 - p)
            d = p if included else p - 1
            ratio = rest[a, b] / d
            rest[b, b:] -= rest[b, a] / d * rest[a, b:]
            rest[b + 1 :, b] -= ratio * rest[b + 1 :, a]
            p = rest[b, b]
            included = uniform[shot, b] < p
            log_p[shot] += np.log(p if included else 1 - p)
            _subtract_site(rest, a, d, p if included else p - 1)
    return log_p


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
    ACM Trans. Math. Softw. 38, 30 (2012)): each step eliminates one 2x2 block and contributes
    a factor A[k, k+1]; each row/column swap flips the sign. A real matrix
    is kept real, which is about three times faster.
    """
    dtype = float if np.asarray(A).dtype.kind in "biuf" else complex
    return _pfaffian_inplace(np.array(A, dtype=dtype))  # copy
