import numpy as np
import pytest

from freefermions import GaussianState, IsingChain
from freefermions._kernels import (
    _eliminate,
    _eliminate_numpy,
    _exchange,
    _exchange_numpy,
    _pfaffian_numpy,
)
from freefermions.correlators import pfaffian, xx


def random_antisymmetric(n, complex_valued, seed=0):
    rng = np.random.default_rng(seed)
    M = rng.normal(size=(n, n))
    if complex_valued:
        M = M + 1j * rng.normal(size=(n, n))
    return M - M.T


@pytest.mark.parametrize("n", [2, 4, 6, 10, 40])
@pytest.mark.parametrize("complex_valued", [False, True])
def test_square_is_determinant(n, complex_valued):
    A = random_antisymmetric(n, complex_valued)
    assert np.isclose(pfaffian(A) ** 2, np.linalg.det(A), rtol=1e-8)


def test_4x4_closed_form():
    # Fixes the sign, which the determinant identity cannot.
    A = random_antisymmetric(4, complex_valued=True)
    expected = A[0, 1] * A[2, 3] - A[0, 2] * A[1, 3] + A[0, 3] * A[1, 2]
    assert np.isclose(pfaffian(A), expected)


def test_zero_leading_pivot_needs_a_swap():
    A = np.zeros((4, 4))
    A[0, 3] = A[1, 2] = 1.0
    A -= A.T
    assert np.isclose(pfaffian(A), 1.0)


def test_singular_and_odd_matrices_give_zero():
    assert pfaffian(np.zeros((4, 4))) == 0
    assert pfaffian(random_antisymmetric(5, complex_valued=False)) == 0


def test_input_is_not_modified():
    A = random_antisymmetric(6, complex_valued=True)
    before = A.copy()
    pfaffian(A)
    assert np.array_equal(A, before)


@pytest.mark.parametrize("n", [2, 8, 30])
def test_compiled_and_numpy_kernels_agree(n):
    # Without numba both names run the same numpy kernel and this is trivial.
    A = random_antisymmetric(n, complex_valued=True)
    assert np.isclose(pfaffian(A), _pfaffian_numpy(A.astype(complex)), rtol=1e-10)


@pytest.mark.parametrize("n", [3, 30])
def test_compiled_and_numpy_steps_of_the_elimination_are_identical(n):
    # The compiled steps change only the upper triangle.
    A = random_antisymmetric(n, complex_valued=False)
    first, second = np.random.default_rng(1).normal(size=(2, n - 2))
    expected = A.copy()
    _exchange_numpy(expected, 0, n - 1)
    _eliminate_numpy(expected, 2, first, second)
    _exchange(A, 0, n - 1)
    _eliminate(A, 2, first, second)
    assert np.array_equal(np.triu(A), np.triu(expected))


def test_type_of_the_input():
    A = np.array([[0, 2], [-2, 0]])
    for dtype in (int, np.float32, complex, object):
        assert pfaffian(A.astype(dtype)) == 2
    assert pfaffian((1j * A).astype(object)) == 2j


# ---------- XX matrix: one elimination for all the pairs of a site ----------
def assert_the_matrix_agrees_with_the_pairs(state):
    pairs = [[1.0 if i == j else xx(state, i, j) for j in range(state.L)] for i in range(state.L)]
    assert np.allclose(xx(state), pairs, rtol=0, atol=1e-14)
    assert np.allclose([xx(state, i) for i in range(state.L)], pairs, rtol=0, atol=1e-14)


@pytest.mark.parametrize("kind", ["ordered", "critical", "evolved", "thermal", "random"])
def test_xx_matrix_and_rows_agree_with_the_pairs(kind):
    H = IsingChain(30, 1.0, 1.0 if kind == "critical" else 0.5)
    states = {
        "evolved": lambda: GaussianState.ground(IsingChain(30, 1.0, 2.0)).evolve(H, 7.0),
        "thermal": lambda: GaussianState.thermal(H, 1.0),
        "random": lambda: GaussianState.random(30, rng=0),
    }
    assert_the_matrix_agrees_with_the_pairs(states.get(kind, lambda: GaussianState.ground(H))())


def test_xx_matrix_where_the_pivots_are_too_small():
    # Each operator is correlated with one of a distant site, and little with the others: the
    # elimination stops, and the Pfaffians that are left are computed one by one
    M = np.zeros((10, 10))
    for p, q in ((1, 6), (2, 7), (3, 4), (5, 8), (0, 9)):
        M[p, q], M[q, p] = 1.0, -1.0
    X = 0.01 * random_antisymmetric(10, complex_valued=False)
    O = np.linalg.solve(np.eye(10) - X, np.eye(10) + X)  # orthogonal
    assert_the_matrix_agrees_with_the_pairs(GaussianState.from_covariance(O @ M @ O.T))


def test_xx_matrix_with_an_element_that_almost_underflows():
    M = np.zeros((8, 8))
    M[1, 5], M[5, 1] = 5e-324, -5e-324
    assert_the_matrix_agrees_with_the_pairs(GaussianState.from_covariance(M))
