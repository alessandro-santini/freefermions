"""
Spin correlations and magnetization of Gaussian states, pure and mixed, and of their sums.

The functions act on a GaussianState or on a GaussianSum. The XX correlations are Pfaffians of blocks
of the covariance matrix, which include the Jordan-Wigner string.
"""

from collections.abc import Callable, Iterable

import numpy as np

from ._kernels import (
    HAVE_NUMBA,  # noqa: F401  its public place is here
    _fixed_permutation,
    _xx_matrix,
    _xx_matrix_with_parity,
    pfaffian,
)
from .core import FermionicHamiltonian, RingHamiltonian
from .states import (
    GaussianState,
    GaussianSum,
    _check_same_size,
    _check_type,
    _pfaffian_cofactors,
    _sector_of_state,
    _sector_pair,
    _site_index,
    _type_error,
)


def _site_pair(state: GaussianState, i: int | None, j: int | None) -> tuple[int, int] | None:
    """The two sites as integers i <= j, or None if none is given."""
    _check_type("state", state, GaussianState)
    return _sorted_pair(i, j, state.L)


def _sorted_pair(i: int | None, j: int | None, L: int) -> tuple[int, int] | None:
    if i is None and j is None:
        return None
    if i is None or j is None:
        raise ValueError("give both i and j for one element, or neither for the matrix")
    i, j = sorted((_site_index("i", i, L), _site_index("j", j, L)))
    return i, j


def _check_state(state: GaussianState | GaussianSum) -> None:
    if not isinstance(state, GaussianSum):
        _check_type("state", state, GaussianState)


# ---------- Functions of a sum ----------
def _without(M: np.ndarray, indices: Iterable[int]) -> np.ndarray:
    """The matrix M without these rows and columns."""
    others = np.delete(np.arange(len(M)), list(indices))
    return M[np.ix_(others, others)]


def _correlation_of_sum(
    state: GaussianSum,
    i: int | None,
    j: int | None,
    correlation: Callable,
    matrix_with_parity: Callable,
    indices: Callable,
) -> np.ndarray | float:
    """
    XX or ZZ correlations of a sum, the matrix or the element of a pair of sites.

    `correlation` is xx or zz, and `matrix_with_parity` gives the averages with P from the matrix M
    of a term. For one element these are the Pfaffian of M without the rows and the columns
    `indices(i, j)`, those of the Majorana operators in the product of the two spin operators.
    """
    pair = _sorted_pair(i, j, state.L)
    if pair is None:
        matrix = state._average(correlation, lambda M: matrix_with_parity(M, state.L))
        np.fill_diagonal(matrix, 1.0)
        return matrix
    if pair[0] == pair[1]:
        return 1.0
    return state._average(
        lambda rho: correlation(rho, *pair),
        lambda M: float(pfaffian(_without(M, indices(*pair))).real),
    )


def _xx_with_parity(M: np.ndarray, L: int) -> np.ndarray:
    """The averages <P σ^x_i σ^x_j> of the first L sites, with 0 on the diagonal."""
    rows, cols = np.triu_indices(L, 1)
    order = _fixed_permutation(rows.size)
    return _xx_matrix_with_parity(M, rows[order], cols[order])[:L, :L]


def _zz_with_parity(M: np.ndarray, L: int) -> np.ndarray:
    """
    The averages <P σ^z_i σ^z_j> of the first L sites, with 0 on the diagonal.

    For a fixed i they are derivatives of the Pfaffian of M without the site i.
    """
    ZZ = np.zeros((L, L))
    for i in range(L - 1):
        others = _pfaffian_cofactors(_without(M, [2 * i, 2 * i + 1]))[0::2, 1::2].diagonal()
        ZZ[i, i + 1 :] = ZZ[i + 1 :, i] = others[i : L - 1]
    return ZZ


def _exchange_x_and_y(state: GaussianState) -> GaussianState:
    """
    The state after a rotation of all the spins by π/2 about z, whose XX are the YY of `state`.

    The rotation takes c_j to -i c_j: G and P do not change, and F changes sign. In M the operators
    (a_j, b_j) become (b_j, -a_j).
    """
    order = np.arange(2 * state.L) ^ 1
    signs = np.tile([1, -1], state.L)
    return state._new(np.outer(signs, signs) * state.covariance[np.ix_(order, order)])


# ---------- Correlations and averages ----------
def xx(
    state: GaussianState | GaussianSum, i: int | None = None, j: int | None = None
) -> np.ndarray | float:
    """
    XX correlations `<sigma^x_i sigma^x_j>` of a Gaussian state, pure or mixed, or of a sum.

    For i < j, by the Jordan-Wigner transformation and Wick's theorem,

        <σ^x_i σ^x_j> = (-i)^(j-i) Pf(Γ_sub) = Pf(M_sub)

    where M_sub is the block of the covariance matrix M with the rows and the columns from
    2i+1 to 2j, that is the operators (b_i, a_{i+1}, b_{i+1}, ..., a_j), and Γ = iM.

    One element costs O(|i-j|^3). The matrix costs O(L^4): for each i the blocks of all the j are
    nested, and one elimination gives their Pfaffians. Where its pivots are too small the
    Pfaffians are computed one by one, up to O(L^5) if this happens for most of the pairs. The
    loop over i is compiled with numba and runs in parallel; without numba the same loop runs on
    numpy.

    For a GaussianSum the formula holds for each term. The terms of a thermal state that contain the
    parity of the chain need the Pfaffian of the other rows and columns of M: one element costs
    O(L^3), and the matrix several times that of a GaussianState.

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.
    i, j : int, optional
        Two sites, in any order.

    Returns
    -------
    correlation : np.ndarray or float
        The L x L matrix with `XX[i, j] = <sigma^x_i sigma^x_j>`, or the element of the two sites
        if they are given.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, correlators
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 0.5, pbc=False))
    >>> correlators.xx(state).shape
    (8, 8)
    >>> round(correlators.xx(state, 0, 7), 4)
    0.7433
    """
    if isinstance(state, GaussianSum):
        return _correlation_of_sum(
            state, i, j, xx, _xx_with_parity, lambda i, j: range(2 * i + 1, 2 * j + 1)
        )
    pair = _site_pair(state, i, j)
    if pair is not None:
        block = slice(2 * pair[0] + 1, 2 * pair[1] + 1)
        return float(pfaffian(state.covariance[block, block]).real)
    return _xx_matrix(state.covariance, _fixed_permutation(state.L - 1))


def yy(
    state: GaussianState | GaussianSum, i: int | None = None, j: int | None = None
) -> np.ndarray | float:
    """
    YY correlations `<sigma^y_i sigma^y_j>` of a Gaussian state, pure or mixed, or of a sum.

    They are the XX correlations of the state with all the spins rotated by π/2 about z, which has
    the same G and the opposite F. The formula and the cost are those of `xx`.

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.
    i, j : int, optional
        Two sites, in any order.

    Returns
    -------
    correlation : np.ndarray or float
        The L x L matrix with `YY[i, j] = <sigma^y_i sigma^y_j>`, or the element of the two sites
        if they are given.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, correlators
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 0.5, pbc=False))
    >>> correlators.yy(state).shape
    (8, 8)
    >>> round(correlators.yy(state, 0, 1), 4)
    -0.1277
    """
    if isinstance(state, GaussianSum):
        terms = [(a, b, _exchange_x_and_y(rho)) for a, b, rho in state._terms]
        return xx(GaussianSum._new(terms, state.L), i, j)
    pair = _site_pair(state, i, j)
    if pair is not None:  # only the sites from i to j matter
        state, i, j = state.ptrace(range(pair[0], pair[1] + 1)), 0, pair[1] - pair[0]
    return xx(_exchange_x_and_y(state), i, j)


def zz(
    state: GaussianState | GaussianSum, i: int | None = None, j: int | None = None
) -> np.ndarray | float:
    """
    ZZ correlations `<sigma^z_i sigma^z_j>` of a Gaussian state, pure or mixed, or of a sum.

    For i != j, from σ^z = 1 - 2 c†c and Wick's theorem,

        <σ^z_i σ^z_j> = <σ^z_i> <σ^z_j> + 4 (|F_ij|² - |G_ij|²)

    The cost is O(L^2). For a GaussianSum the formula holds for each term, and the terms of a thermal
    state that contain the parity of the chain need a Pfaffian: O(L^3) for one element and O(L^4)
    for the matrix.

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.
    i, j : int, optional
        Two sites, in any order.

    Returns
    -------
    correlation : np.ndarray or float
        The L x L matrix with `ZZ[i, j] = <sigma^z_i sigma^z_j>`, or the element of the two sites
        if they are given. The disconnected part `<sigma^z_i><sigma^z_j>` is included.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, correlators
    >>> state = GaussianState.thermal(IsingChain(8, 1.0, 0.5, pbc=False), beta=1.0)
    >>> correlators.zz(state).shape
    (8, 8)
    >>> round(correlators.zz(state, 0, 1), 4)
    0.1343
    """
    if isinstance(state, GaussianSum):
        return _correlation_of_sum(
            state, i, j, zz, _zz_with_parity, lambda i, j: (2 * i, 2 * i + 1, 2 * j, 2 * j + 1)
        )
    pair = _site_pair(state, i, j)
    mz = magnetization_z(state)
    ZZ = np.outer(mz, mz) + 4 * (np.abs(state.F) ** 2 - np.abs(state.G) ** 2)
    np.fill_diagonal(ZZ, 1.0)
    return ZZ if pair is None else float(ZZ[pair])


def magnetization_z(state: GaussianState | GaussianSum) -> np.ndarray:
    """
    Magnetization `<sigma^z_i> = 1 - 2 <n_i>` of a Gaussian state, pure or mixed, or of a sum.

    It is the element M_{2i, 2i+1} of the covariance matrix. The cost is O(L).

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.

    Returns
    -------
    mz : np.ndarray
        The L values.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, correlators
    >>> state = GaussianState.ground(IsingChain(4, 1.0, 2.0, pbc=True))
    >>> correlators.magnetization_z(state).round(4)
    array([0.9224, 0.9224, 0.9224, 0.9224])
    """
    _check_state(state)
    return state.covariance[0::2, 1::2].diagonal().copy()


def expect(
    oper: FermionicHamiltonian
    | RingHamiltonian
    | tuple[FermionicHamiltonian, FermionicHamiltonian],
    state: GaussianState | GaussianSum,
) -> float:
    """
    Expectation value of a quadratic observable in a Gaussian state, pure or mixed, or in a sum.

        <oper> = sum_ij A_ij (2 G_ji - δ_ij) + 2 Re sum_ij B_ij F*_ij

    The names and the order of the arguments are those of QuTiP. The observable is given as a
    `FermionicHamiltonian`, whose matrices A and B define it: it need not be the Hamiltonian of
    the state. It has no constant term: `c†_i c_i` alone is not of this form, since A_ii
    multiplies c†_i c_i - c_i c†_i = 2 n_i - 1. An occupation comes out up to 1/2, as in the
    example. The cost is O(L^2).

    Parameters
    ----------
    oper : FermionicHamiltonian, RingHamiltonian, or tuple of two
        Observable, with the same number of sites as the state. For a ring the result is the average
        of the Hamiltonian of the periodic spin chain, which is `ring.even` on the states with parity
        P = 1 and `ring.odd` on the others: a GaussianState must have a definite parity. One of the
        two alone gives its average over the states of both parities, which is not the energy of the
        ring. For a GaussianSum the pair (H_even, H_odd) of `parity_sector_hamiltonians` is the same
        as the ring.
    state : GaussianState or GaussianSum
        State of the chain.

    Returns
    -------
    value : float
        The expectation value.

    Examples
    --------
    The energy of a ground state:

    >>> import numpy as np
    >>> from freefermions import FermionicHamiltonian, GaussianState, IsingChain, expect
    >>> H = IsingChain(4, 1.0, 0.5, pbc=False)
    >>> state = GaussianState.ground(H)
    >>> abs(expect(H, state) - H.ground_state_energy()) < 1e-12
    True

    The occupation of the site 2: with A_22 = 1/2 the observable is n_2 - 1/2, and 1/2 must be
    added to its expectation value:

    >>> A = np.zeros((4, 4))
    >>> A[2, 2] = 0.5
    >>> n_2 = FermionicHamiltonian(A, np.zeros((4, 4)))
    >>> bool(abs(expect(n_2, state) + 0.5 - state.G[2, 2].real) < 1e-12)
    True
    """
    if isinstance(oper, RingHamiltonian):
        _check_state(state)
        if isinstance(state, GaussianState):
            oper = _sector_of_state(oper, state)
    if not isinstance(oper, FermionicHamiltonian):
        if isinstance(state, GaussianSum):
            pairs = zip(_sector_pair("oper", oper), state._by_parity(), strict=True)
            return sum(expect(H, part) for H, part in pairs)
        raise _type_error("oper", oper, FermionicHamiltonian)
    _check_state(state)
    _check_same_size(state, oper)
    hopping = np.sum(oper.A * (2 * state.G.T - np.eye(state.L)))
    pairing = 2 * np.sum(oper.B * state.F.conj())
    return float((hopping + pairing).real)
