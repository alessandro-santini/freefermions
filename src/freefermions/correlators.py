"""
Spin correlations and magnetization of Gaussian states, pure and mixed, and of their sums.

The functions act on a GaussianState or on a GaussianSum. The XX correlations are Pfaffians of blocks
of the covariance matrix, which include the Jordan-Wigner string.
"""

import math
import warnings
from collections.abc import Callable, Iterable
from typing import Any

import numpy as np

from ._kernels import (
    HAVE_NUMBA,  # noqa: F401  its public place is here
    _fixed_permutation,
    _xx_matrix_with_parity,
    _xx_rows,
    pfaffian,
)
from .core import FermionicHamiltonian, PeriodicSpinChain
from .states import (
    _INPUT_TOLERANCE,
    GaussianState,
    GaussianSum,
    _check_hamiltonian,
    _check_same_size,
    _check_type,
    _hamiltonian_of_parity,
    _pfaffian_cofactors,
    _read_only,
    _real,
    _site_index,
)


def _site_pair(state: GaussianState, i: int | None, j: int | None) -> tuple[int, int] | None:
    """The two sites as integers i <= j, or None if none is given."""
    _check_type("state", state, GaussianState)
    return _sorted_pair(i, j, state.L)


def _sorted_pair(i: int | None, j: int | None, L: int) -> tuple[int, int] | None:
    if i is None and j is None:
        return None
    if i is None or j is None:
        raise ValueError(
            "give both i and j for one element, or neither for the matrix. xx and yy accept also i "
            "alone, for the row of the site i"
        )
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


def _xx_row(state: GaussianState | GaussianSum, i: int) -> np.ndarray:
    """The correlations <σ^x_i σ^x_j> of the site i with all the j."""
    if isinstance(state, GaussianSum):
        L, i = state.L, _site_index("i", i, state.L)
        others = np.delete(np.arange(L), i)
        first, second = np.minimum(i, others), np.maximum(i, others)
        row = state._average(
            lambda rho: _xx_row(rho, i), lambda M: _xx_matrix_with_parity(M, first, second)[i, :L]
        )
        row[i] = 1.0
        return row
    _check_type("state", state, GaussianState)
    M, i = state.covariance, _site_index("i", i, state.L)
    # The blocks of the sites j < i are those of the reversed chain. The Pfaffian of a block of size
    # 2d with its operators in reverse order has the sign (-1)^d, which that of M^T = -M cancels.
    # Read-only as M: numba compiles the kernel once.
    reverse = _read_only(M.T[::-1, ::-1].copy())
    row = _xx_rows(M, np.array([i]))[0]
    row[:i] = _xx_rows(reverse, np.array([state.L - 1 - i]))[0, ::-1][:i]
    return row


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


def _exchange_x_and_y(state: GaussianState, sites: int | None = None) -> GaussianState:
    """
    The state after a rotation of all the spins by π/2 about z, whose XX are the YY of `state`.

    With `sites` only the first ones are rotated.

    The rotation takes c_j to -i c_j: G and P do not change, and F changes sign. In M the operators
    (a_j, b_j) become (b_j, -a_j).
    """
    end = 2 * (state.L if sites is None else sites)
    order, signs = np.arange(2 * state.L), np.ones(2 * state.L)
    order[:end] ^= 1
    signs[1:end:2] = -1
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

    One element costs O(|i-j|^3), a row O(L^3) and the matrix O(L^4): for each i the blocks of all
    the j are nested, and one elimination gives their Pfaffians. Where its pivots are too small the
    Pfaffians are computed one by one, up to O(L^4) for a row and O(L^5) for the matrix if this
    happens for most of the pairs. The loop over i is compiled with numba and runs in parallel; without numba the same loop
    runs on numpy.

    For a GaussianSum the formula holds for each term. The terms of a thermal state that contain the
    parity of the chain need the Pfaffian of the other rows and columns of M: one element costs
    O(L^3), a row O(L^4), and the matrix several times that of a GaussianState.

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.
    i, j : int, optional
        Two sites, in any order, or the site i alone.

    Returns
    -------
    correlation : np.ndarray or float
        The L x L matrix with `XX[i, j] = <sigma^x_i sigma^x_j>`, its row i if only i is given, or
        the element of the two sites.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, correlators
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 0.5, pbc=False))
    >>> correlators.xx(state).shape
    (8, 8)
    >>> round(correlators.xx(state, 0, 7), 4)
    0.7433
    >>> correlators.xx(state, 0)[[0, 1, 7]].round(4)
    array([1.    , 0.8487, 0.7433])
    """
    if i is not None and j is None:
        return _xx_row(state, i)
    if isinstance(state, GaussianSum):
        return _correlation_of_sum(
            state, i, j, xx, _xx_with_parity, lambda i, j: range(2 * i + 1, 2 * j + 1)
        )
    pair = _site_pair(state, i, j)
    if pair is not None:
        block = slice(2 * pair[0] + 1, 2 * pair[1] + 1)
        return float(pfaffian(state.covariance[block, block]).real)
    rows = _fixed_permutation(state.L)
    XX = _xx_rows(state.covariance, rows)[np.argsort(rows)]  # zero below the diagonal
    return XX + np.triu(XX, 1).T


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
        Two sites, in any order, or the site i alone.

    Returns
    -------
    correlation : np.ndarray or float
        The L x L matrix with `YY[i, j] = <sigma^y_i sigma^y_j>`, its row i if only i is given, or
        the element of the two sites.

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
    _check_type("state", state, GaussianState)
    if i is not None and j is not None:  # only the sites from i to j matter
        first, last = sorted((_site_index("i", i, state.L), _site_index("j", j, state.L)))
        state, i, j = state.ptrace(range(first, last + 1)), 0, last - first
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


def _with_extra_spin(H: Any, H0: FermionicHamiltonian | PeriodicSpinChain, v: complex = 0.0) -> Any:
    """
    The Hamiltonian H, with one more spin at the end, coupled to the last one if v is not zero.

    With v = -(hx + i hy) / 2 the coupling is -hx σ^x_{L-1} σ^x_L - hy σ^y_{L-1} σ^x_L. What is not a
    Hamiltonian is returned as it is: `sesolve` gives the error.
    """
    if not isinstance(H, FermionicHamiltonian | PeriodicSpinChain):
        return H
    _check_same_size(H0, H, "H0 and all the terms of H")
    name = "H0" if H is H0 else "H"
    if isinstance(H, PeriodicSpinChain) or H.parity is not None:
        raise ValueError(f"{name} must be the Hamiltonian of an open chain, not of a periodic one")
    if H.L > 2 and (H.A[0, -1] or H.B[0, -1]):
        raise ValueError(
            f"{name} couples the first and the last site, and it cannot be told from a periodic chain. If "
            "the chain is open, as a long-range one, add one more site before its first one, in H0 with "
            "a field, in H0 and H without couplings, and leave it out of the result"
        )
    A, B = (np.pad(matrix.astype(complex), (0, 1)) for matrix in (H.A, H.B))
    A[-2, -1], A[-1, -2] = v, np.conj(v)
    B[-2, -1], B[-1, -2] = v, -v
    return FermionicHamiltonian(A, B, auto_diagonalize=False)


def _warn_if_ordered(H0: Any, along_y: bool, evolves: bool) -> None:
    """
    A warning if a small field on the last site gives a large magnetization to the site in the middle.

    The field is tried along x and along y, and the magnetization is the length of the vector of its
    two components: an evolution can turn it from one axis to the other.

    With a field of 1 % of the largest energy an Ising chain with h = 0.5 J is seen as ordered from 6
    sites on, and with h = 0.8 J from 15. At the critical field the magnetization is 0.04 for 10 sites
    and 0.19 for 1000, and it is below 0.07 for larger fields. In an XX chain, whose ground state can
    be degenerate without order, it is at most 0.48 from 10 sites on.
    """
    field = float(f"{0.01 * H0.energies[-1]:.1g}")
    if field == 0:  # H0 = 0
        return
    trials = []
    for axis, hx, hy in (("x", field, 0.0), ("y", 0.0, field)):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error", RuntimeWarning)
                mx, my = (
                    _magnetization_xy(H0, None, None, hx, hy, None, None, along_y)[H0.L // 2]
                    for along_y in (False, True)
                )
        except (ValueError, RuntimeWarning):  # the two lowest levels cannot be told apart
            continue
        trials.append((math.hypot(mx, my), axis, abs(my if along_y else mx)))
    m, axis, component = max(trials, default=(0.0, "", 0.0))
    if m > 0.55:
        # if the order is along the other axis, this function gives zero also with the field, unless an
        # evolution turns the magnetization
        other = (
            f". magnetization_{axis} gives the one along {axis}"
            if component < 0.1 and not evolves
            else ""
        )
        warnings.warn(
            f"the chain looks ordered: a field of {field:g} along {axis} on the last site changes the "
            f"magnetization in the middle from 0 to {m:.2f}. Give edge_h{axis}, for example "
            f"{10 * field:g}, to choose one of the two directions{other}",
            RuntimeWarning,
            stacklevel=4,
        )


def _magnetization_xy(
    H0: Any,
    H: Any,
    tlist: Any,
    edge_hx: Any,
    edge_hy: Any,
    args: dict[str, Any] | None,
    options: dict[str, Any] | None,
    along_y: bool,
) -> np.ndarray:
    """`magnetization_x`, or `magnetization_y` if `along_y` is True."""
    from .dynamics import _check_times, _with_args, sesolve  # that module imports this one

    if not isinstance(H0, FermionicHamiltonian | PeriodicSpinChain):
        reason = (
            ". The state of an ordered chain does not know in which of the two directions it points, "
            "and this magnetization is zero in it: give the Hamiltonian"
            if isinstance(H0, GaussianState | GaussianSum)
            else ""
        )
        raise TypeError(f"H0 must be a FermionicHamiltonian, got {type(H0).__name__}{reason}")
    hx, hy = _real("edge_hx", edge_hx), _real("edge_hy", edge_hy)
    if not np.isfinite([hx, hy]).all():
        raise ValueError(f"edge_hx and edge_hy must be finite, got {hx} and {hy}")
    if (H is None) != (tlist is None):
        raise ValueError("give both H and tlist for the evolution, or neither for the ground state")
    if H is None and not (args is None and options is None):
        raise ValueError("args and options are for the evolution: give also H and tlist")

    L = H0.L
    extended = _with_extra_spin(H0, H0, -(hx + 1j * hy) / 2)
    if callable(H):
        function = _with_args("the function H", H, args or {})
        H = lambda t: _with_extra_spin(function(t), H0)  # noqa: E731
    elif isinstance(H, list | tuple):
        H = [
            [_with_extra_spin(term[0], H0), term[1]]
            if isinstance(term, list | tuple) and len(term) == 2
            else _with_extra_spin(term, H0)
            for term in H
        ]
    else:
        H = _with_extra_spin(H, H0)

    if hx == hy == 0:  # the parity is definite
        shape: tuple[int, ...] = (L,)
        if H is not None:
            times = _check_times(tlist)
            shape = (len(times), L)
            state = GaussianState.ground(extended, parity=0)
            sesolve(H, state, times[:1], args=args, options=options)  # only to check H and options
        _warn_if_ordered(H0, along_y, H is not None)
        return np.zeros(shape)

    energies = extended.energies  # the first is always zero: the two directions of the extra spin
    if energies[1] == 0:
        raise ValueError(
            "the ground state of H0 with this field on the last site is not unique within the rounding "
            "errors: the field is too small, it does not act along the direction of the order, or a "
            "part of the chain is not coupled to the last site"
        )
    # the largest error found is 0.14 eps times the ratio of the two energies: the bound is 0.5 of it
    error = np.finfo(float).eps * energies[-1] / energies[1] / 2
    if error > _INPUT_TOLERANCE:
        warnings.warn(
            f"the field on the last site separates the two lowest levels only by {2 * energies[1]:.1e}, and the "
            f"rounding errors of the magnetization can be as large as {error:.0e}",
            RuntimeWarning,
            stacklevel=3,
        )

    def average(t: float, state: GaussianState) -> np.ndarray:
        """<σ^x_j σ^x_L> for j < L."""
        if along_y:
            state = _exchange_x_and_y(state, L)
        return _xx_row(state, L)[:L]

    state = GaussianState.ground(extended, parity=0)
    if H is None:
        return average(0.0, state)
    return sesolve(H, state, tlist, e_ops=average, args=args, options=options).expect[0]


def magnetization_x(
    H0: FermionicHamiltonian,
    *,
    H: FermionicHamiltonian | list | Callable[..., FermionicHamiltonian] | None = None,
    tlist: Any = None,
    edge_hx: float = 0.0,
    edge_hy: float = 0.0,
    args: dict[str, Any] | None = None,
    options: dict[str, Any] | None = None,
) -> np.ndarray:
    """
    Magnetization `<sigma^x_i>` of an open chain with a field on its last site, also in time.

    The state is the ground state of

        H0 - hx σ^x_{L-1} - hy σ^y_{L-1},    hx = edge_hx,    hy = edge_hy

    With `H` and `tlist` this state evolves with H, without the field on the last site.

    Without the field the result is zero. The ground state has a definite parity, and σ^x_i changes the
    parity. An ordered chain has two almost degenerate lowest states, which point in the two opposite
    directions, and the field chooses one of them. In this case, without the field, there is a warning:
    the function tries a small field, 1 % of the largest energy, along x and along y, and looks at the
    site in the middle. The trial does not change the result. It does not see the order of a part of
    the chain without this site or beyond a bond that is zero, nor that of a short chain close to the
    critical field.

    A Hamiltonian is needed, and not a state as in `magnetization_z`: the average of σ^x_i, a product
    of an odd number of fermions, is zero in every `GaussianState`, which has no direction.

    The method is exact. The function adds a spin at the end of the chain, the site L, and the
    field becomes the coupling -hx σ^x_{L-1} σ^x_L - hy σ^y_{L-1} σ^x_L, quadratic in the fermions.
    σ^x_L commutes with this Hamiltonian and with H. Where it is 1 the chain is in the state above, and
    where it is -1 all the averages of σ^x_i and σ^y_i are the opposite: hence `<sigma^x_i>` is the
    correlation `<sigma^x_i sigma^x_L>` in the ground state of the L + 1 spins.

    How large the field must be: far from the last site a small field gives the spontaneous
    magnetization, if it is much larger than the distance of the two lowest levels of H0. In a finite
    chain this distance is not zero, and with a smaller field the ground state is not magnetized: for an
    Ising chain with J = 1 and h = 0.5 it is 1.4e-6 for 20 sites, and it falls as h^L.

    Precision: the rounding errors are inversely proportional to the distance of the two lowest levels
    of the Hamiltonian with the field. If they can be above 1e-8 a `RuntimeWarning` gives their size: for
    J = 1 this happens when the distance is below about 3e-8. If it is below about 1e-13 of the largest
    energy, for 200 sites, the two levels cannot be distinguished, and there is an error.

    The cost is O(L^3) for each time.

    Parameters
    ----------
    H0 : FermionicHamiltonian
        Hamiltonian of an open chain, without the field on the last site. A coupling between the first
        and the last site raises an error, also that of an open `LongRangeKitaevChain`.
    H : FermionicHamiltonian, list or callable, optional
        Hamiltonian of the evolution, constant or not, in one of the forms that `sesolve` accepts, for
        an open chain.
    tlist : array_like, optional
        Times of the results, as in `sesolve`. The state above is that at the time `tlist[0]`.
    edge_hx, edge_hy : float
        The field on the last site, along x and along y.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function.
    options : dict, optional
        The options of `sesolve`. Like `args`, only with H.

    Returns
    -------
    mx : np.ndarray
        The L values, or an array of shape (len(tlist), L) with those at each time.

    Warns
    -----
    RuntimeWarning
        Without a field, if the chain looks ordered. With a field, if the rounding errors can be
        above 1e-8.

    Examples
    --------
    The spontaneous magnetization (1 - h^2)^(1/8) of an Ising chain, and its decay after a quench of
    the field:

    >>> from freefermions import IsingChain, correlators
    >>> H0, H1 = IsingChain(40, 1.0, 0.5), IsingChain(40, 1.0, 0.8)
    >>> round(float(correlators.magnetization_x(H0, edge_hx=0.1)[20]), 4)
    0.9647
    >>> mx = correlators.magnetization_x(H0, H=H1, tlist=[0.0, 2.0, 4.0], edge_hx=0.1)
    >>> mx[:, 20].round(4)
    array([0.9647, 0.7499, 0.6999])
    """
    return _magnetization_xy(H0, H, tlist, edge_hx, edge_hy, args, options, along_y=False)


def magnetization_y(
    H0: FermionicHamiltonian,
    *,
    H: FermionicHamiltonian | list | Callable[..., FermionicHamiltonian] | None = None,
    tlist: Any = None,
    edge_hx: float = 0.0,
    edge_hy: float = 0.0,
    args: dict[str, Any] | None = None,
    options: dict[str, Any] | None = None,
) -> np.ndarray:
    """
    Magnetization `<sigma^y_i>` of an open chain with a field on its last site, also in time.

    The state, the arguments and the errors are those of `magnetization_x`, which explains why a
    Hamiltonian is needed and how large the field must be. Without a field the result is zero, and there
    is a warning if the chain looks ordered.

    Parameters
    ----------
    H0 : FermionicHamiltonian
        Hamiltonian of an open chain, without the field on the last site.
    H : FermionicHamiltonian, list or callable, optional
        Hamiltonian of the evolution.
    tlist : array_like, optional
        Times of the results. The ground state is the state at the time `tlist[0]`.
    edge_hx, edge_hy : float
        The field on the last site, along x and along y.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function.
    options : dict, optional
        The options of `sesolve`.

    Returns
    -------
    my : np.ndarray
        The L values, or an array of shape (len(tlist), L) with those at each time.

    Examples
    --------
    All the spins point along x, and a field along z makes them precess:

    >>> from freefermions import IsingChain, correlators
    >>> bonds, field = IsingChain(6, 1.0, 0.0), IsingChain(6, 0.0, 1.0)
    >>> my = correlators.magnetization_y(bonds, H=field, tlist=[0.0, 0.5], edge_hx=1.0)
    >>> round(float(my[1, 3]), 4)  # -sin(1)
    -0.8415
    """
    return _magnetization_xy(H0, H, tlist, edge_hx, edge_hy, args, options, along_y=True)


def expect(
    oper: FermionicHamiltonian | PeriodicSpinChain,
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
    oper : FermionicHamiltonian or PeriodicSpinChain
        Observable, with the same number of sites as the state. A `PeriodicSpinChain` is `oper.even`
        on the states with parity P = 1 and `oper.odd` on the others: a GaussianState must have a
        definite parity. One of the two alone needs a GaussianState of its parity, and otherwise it
        raises an error.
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
    >>> n_2 = FermionicHamiltonian(A)
    >>> bool(abs(expect(n_2, state) + 0.5 - state.G[2, 2].real) < 1e-12)
    True
    """
    _check_hamiltonian("oper", oper)
    _check_state(state)
    _check_same_size(state, oper)
    if isinstance(oper, PeriodicSpinChain) and isinstance(state, GaussianSum):
        even, odd = state._by_parity()
        return _quadratic_average(oper.even, even) + _quadratic_average(oper.odd, odd)
    return _quadratic_average(_hamiltonian_of_parity(state, oper), state)


def _quadratic_average(oper: FermionicHamiltonian, state: GaussianState | GaussianSum) -> float:
    """`expect` without the checks, and for a sector the average over all the states."""
    hopping = np.sum(oper.A * (2 * state.G.T - np.eye(state.L)))
    pairing = 2 * np.sum(oper.B * state.F.conj())
    return float((hopping + pairing).real)
