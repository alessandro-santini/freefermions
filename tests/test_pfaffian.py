import numpy as np
import pytest

from freefermions._kernels import _pfaffian_numpy
from freefermions.correlators import pfaffian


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
