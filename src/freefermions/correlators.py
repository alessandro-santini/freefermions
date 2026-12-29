"""
Spin correlations and magnetization of Gaussian states, pure and mixed.

The functions act on a GaussianState. The XX correlations are Pfaffians of blocks of its covariance
matrix, which include the Jordan-Wigner string.
"""

import numpy as np

from ._kernels import (
    HAVE_NUMBA,  # noqa: F401  its public place is here
    _fixed_permutation,
    _xx_matrix,
    pfaffian,
)
from .core import FermionicHamiltonian
from .states import GaussianState, _check_same_size, _check_type, _site_index


def _site_pair(state: GaussianState, i: int | None, j: int | None) -> tuple[int, int] | None:
    """The two sites as integers i <= j, or None if none is given."""
    _check_type("state", state, GaussianState)
    if i is None and j is None:
        return None
    if i is None or j is None:
        raise ValueError("give both i and j for one element, or neither for the matrix")
    i, j = sorted((_site_index("i", i, state.L), _site_index("j", j, state.L)))
    return i, j


def xx(state: GaussianState, i: int | None = None, j: int | None = None) -> np.ndarray | float:
    """
    XX correlations `<sigma^x_i sigma^x_j>` of a Gaussian state, pure or mixed.

    For i < j, by the Jordan-Wigner transformation and Wick's theorem,

        <σ^x_i σ^x_j> = (-i)^(j-i) Pf(Γ_sub) = Pf(M_sub)

    where M_sub is the block of the covariance matrix M with the rows and the columns from
    2i+1 to 2j, that is the operators (b_i, a_{i+1}, b_{i+1}, ..., a_j), and Γ = iM.

    One element costs O(|i-j|^3) and the matrix O(L^5). The loop over the pairs is compiled
    with numba and runs in parallel; without numba the same loop runs on numpy.

    Parameters
    ----------
    state : GaussianState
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
    >>> from freefermions import GaussianState, XYHamiltonian, correlators
    >>> state = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False))
    >>> correlators.xx(state).shape
    (8, 8)
    >>> round(correlators.xx(state, 0, 7), 4)
    0.7433
    """
    pair = _site_pair(state, i, j)
    if pair is not None:
        block = slice(2 * pair[0] + 1, 2 * pair[1] + 1)
        return float(pfaffian(state.covariance[block, block]).real)
    rows, cols = np.triu_indices(state.L, 1)
    order = _fixed_permutation(rows.size)
    return _xx_matrix(state.covariance, rows[order], cols[order])


def zz(state: GaussianState, i: int | None = None, j: int | None = None) -> np.ndarray | float:
    """
    ZZ correlations `<sigma^z_i sigma^z_j>` of a Gaussian state, pure or mixed.

    For i != j, from σ^z = 1 - 2 c†c and Wick's theorem,

        <σ^z_i σ^z_j> = <σ^z_i> <σ^z_j> + 4 (|F_ij|² - |G_ij|²)

    The cost is O(L^2).

    Parameters
    ----------
    state : GaussianState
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
    >>> from freefermions import GaussianState, XYHamiltonian, correlators
    >>> state = GaussianState.thermal(XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False), beta=1.0)
    >>> correlators.zz(state).shape
    (8, 8)
    >>> round(correlators.zz(state, 0, 1), 4)
    0.1343
    """
    pair = _site_pair(state, i, j)
    mz = magnetization_z(state)
    ZZ = np.outer(mz, mz) + 4 * (np.abs(state.F) ** 2 - np.abs(state.G) ** 2)
    np.fill_diagonal(ZZ, 1.0)
    return ZZ if pair is None else float(ZZ[pair])


def magnetization_z(state: GaussianState) -> np.ndarray:
    """
    Magnetization `<sigma^z_i> = 1 - 2 <n_i>` of a Gaussian state, pure or mixed.

    It is the element M_{2i, 2i+1} of the covariance matrix. The cost is O(L).

    Parameters
    ----------
    state : GaussianState
        State of the chain.

    Returns
    -------
    mz : np.ndarray
        The L values.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian, correlators
    >>> state = GaussianState.ground(XYHamiltonian(4, 1.0, 0.0, 2.0))
    >>> correlators.magnetization_z(state).round(4)
    array([0.9224, 0.9224, 0.9224, 0.9224])
    """
    _check_type("state", state, GaussianState)
    return state.covariance[0::2, 1::2].diagonal().copy()


def expect(oper: FermionicHamiltonian, state: GaussianState) -> float:
    """
    Expectation value of a quadratic observable in a Gaussian state, pure or mixed.

        <oper> = sum_ij A_ij (2 G_ji - δ_ij) + 2 Re sum_ij B_ij F*_ij

    The names and the order of the arguments are those of QuTiP. The observable is given as a
    `FermionicHamiltonian`, whose matrices A and B define it: it need not be the Hamiltonian of
    the state. It has no constant term: `c†_i c_i` alone is not of this form, since A_ii
    multiplies c†_i c_i - c_i c†_i = 2 n_i - 1. An occupation comes out up to 1/2, as in the
    example. The cost is O(L^2).

    Parameters
    ----------
    oper : FermionicHamiltonian
        Observable, with the same number of sites as the state.
    state : GaussianState
        State of the chain.

    Returns
    -------
    value : float
        The expectation value.

    Examples
    --------
    The energy of a ground state:

    >>> import numpy as np
    >>> from freefermions import FermionicHamiltonian, GaussianState, XYHamiltonian, expect
    >>> H = XYHamiltonian(4, 1.0, 0.0, 0.5, pbc=False)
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
    _check_type("oper", oper, FermionicHamiltonian)
    _check_type("state", state, GaussianState)
    _check_same_size(state, oper)
    hopping = np.sum(oper.A * (2 * state.G.T - np.eye(state.L)))
    pairing = 2 * np.sum(oper.B * state.F.conj())
    return float((hopping + pairing).real)
