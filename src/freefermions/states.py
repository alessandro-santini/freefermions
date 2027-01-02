"""
Fermionic Gaussian states, pure and mixed.

A Gaussian state is described by the covariance matrix M of its Majorana operators, a real
antisymmetric 2L x 2L matrix. GaussianState builds it from a Hamiltonian, from the correlation
matrices or from M itself, and gives reduced states and time evolution. GaussianSum is a weighted sum
of a few of them, such as the thermal state of a periodic spin chain.
"""

import functools
import math
import operator
import warnings
from collections.abc import Callable, Iterable
from typing import Any

import numpy as np

from ._kernels import pfaffian
from .core import (
    FermionicHamiltonian,
    PeriodicSpinChain,
    _antidiagonal_blocks,
    _check_parity,
    _parity_name,
    _singular_vectors,
)

# Largest error accepted in an input matrix, the one that FermionicHamiltonian accepts in A and B.
_INPUT_TOLERANCE = 1e-8
# A state is pure if its singular values are 1 within this distance. The rounding errors of a pure
# state grow at every evolution, by about 1e-15 for L = 100 and 2e-15 to 5e-15 for L = 400: this
# leaves room for some 1e4 evolutions. A mode that is mixed by less than this contributes less than
# 2e-9 to the entropy.
_PURITY_TOLERANCE = 1e-10
# A state has a definite parity if its average of P is 1 or -1 within this distance. The average is
# the product of the L singular values: the largest error found is 7e-11, after 2000 evolutions with
# L = 100.
_PARITY_TOLERANCE = 1e-8


def _type_error(name: str, value: object, expected: type) -> TypeError:
    message = f"{name} must be a {expected.__name__}, got {type(value).__name__}"
    if isinstance(value, GaussianSum):
        message += ": a GaussianSum is not a Gaussian state, and this function needs one"
    return TypeError(message)


def _check_type(name: str, value: object, expected: type) -> None:
    if not isinstance(value, expected):
        raise _type_error(name, value, expected)


def _integer(name: str, value: Any) -> int:
    """The integer given for `name`. A boolean is refused: a list of them would be a mask."""
    try:
        if not isinstance(value, (bool, np.bool_)):  # numpy < 2.3 takes np.bool_ as an index
            return operator.index(value)
    except TypeError:
        pass
    raise TypeError(f"{name} must be an integer, got {value!r}")


def _real(name: str, value: Any) -> float:
    try:
        if not (isinstance(value, str) or np.iscomplexobj(value)):
            return float(value)
    except TypeError:
        pass
    raise TypeError(f"{name} must be a real number, got {value!r}")


def _number_of_sites(L: Any) -> int:
    L = _integer("L", L)
    if L < 1:
        raise ValueError(f"L must be at least 1, got {L}")
    return L


def _site_index(name: str, site: Any, L: int | None = None) -> int:
    """The site given in the argument `name`, checked to be on the chain if L is given."""
    try:
        index = _integer(name, site)
    except TypeError:
        raise TypeError(f"the site {site!r} in the argument {name} is not an integer") from None
    if L is not None and not 0 <= index < L:
        raise ValueError(f"the site {index} in the argument {name} is not between 0 and {L - 1}")
    return index


def _site_list(name: str, sel: int | Iterable[int], L: int) -> list[int]:
    """The sites given in the argument `name`, one or several, in ascending order."""
    sites = sel if isinstance(sel, Iterable) else [sel]
    sites = sorted(_site_index(name, site, L) for site in sites)
    if not sites:
        raise ValueError(f"{name} must hold at least one site")
    if len(set(sites)) < len(sites):
        raise ValueError(f"{name} holds repeated sites: {sel}")
    return sites


def _is_block(sites: list[int]) -> bool:
    """Whether the sites, without repetitions, are neighbors in the chain."""
    return max(sites) - min(sites) < len(sites)


def _kept_sites(sel: int | Iterable[int], L: int) -> list[int]:
    """The sites that `ptrace` keeps, in ascending order, with its warning."""
    sites = _site_list("sel", sel, L)
    if not _is_block(sites):
        warnings.warn(
            "sel is not a block of neighboring sites: the result is the state of the fermions of these "
            "sites. The occupations and the ZZ correlations are those of the spins, but in general the "
            "XX and YY correlations and the entropies are not",
            stacklevel=3,
        )
    return sites


def _read_only(array: np.ndarray) -> np.ndarray:
    view = array.view()
    view.flags.writeable = False
    return view


def _majorana_components(vectors: np.ndarray) -> np.ndarray:
    """
    Components on the Majorana operators of BdG vectors (u, v), given as columns.

    Returns y with y_{2j} = u_j + v_j and y_{2j+1} = -i (u_j - v_j), that is 2 D† (u, v), where
    (c, c†) = D γ.
    """
    u, v = np.split(vectors, 2)
    y = np.empty(vectors.shape, dtype=complex)
    y[0::2] = u + v
    y[1::2] = -1j * (u - v)
    return y


def _covariance_of_modes(U: np.ndarray, V: np.ndarray, polarization: np.ndarray) -> np.ndarray:
    """Covariance matrix of independent quasiparticles with the given values of 1 - 2<n_k>."""
    y = _majorana_components(np.vstack([U, V]))
    return ((y * polarization) @ y.conj().T).imag


def _block_of_sites(M: np.ndarray, sites: list[int]) -> np.ndarray:
    """The block of M with the rows and the columns of these sites, in this order."""
    indices = np.stack([2 * np.array(sites), 2 * np.array(sites) + 1], axis=1).ravel()
    return M[np.ix_(indices, indices)]


def _pfaffian_cofactors(M: np.ndarray) -> np.ndarray:
    """
    Antisymmetric matrix N of the derivatives of Pf(M), for a real antisymmetric M.

    For m < n, N_mn = (-1)^(m+n+1) times the Pfaffian of M without the rows and the columns m and n.
    If M can be inverted N = -Pf(M) M^-1, but it exists for every M. With M = O [[0, C], [-C^T, 0]] O^T
    and the singular values s_k of C, it is the same matrix with the product of the other singular
    values in the place of each s_k.
    """
    L = len(M) // 2
    first, second, C = _antidiagonal_blocks(np.array(M))
    f, s, g = _singular_vectors(C)
    others = np.prod(np.where(np.eye(L, dtype=bool), 1.0, s), axis=1)
    first, second = first @ f, second @ g
    # the determinant is 1 or -1
    sign = np.linalg.det(np.hstack([first, second])).round() * (-1) ** (L * (L - 1) // 2)
    half = sign * (first * others) @ second.T
    return half - half.T


def _rounding(H: FermionicHamiltonian) -> float:
    """Rounding error of the energies of H: those below it are taken as zero."""
    return 2 * H.L * float(np.finfo(float).eps * H.energies.max())


def _thermal_modes(H: FermionicHamiltonian, beta: float) -> tuple[np.ndarray, np.ndarray]:
    """
    The energies ε_k, exactly zero for the zero modes, and beta ε_k, which vanishes for them.

    The arguments are checked here. beta can be infinite, and then beta ε_k is 0 or infinity.
    """
    _check_hamiltonian("H", H)
    beta = _real("beta", beta)
    if not beta >= 0:
        raise ValueError(f"beta must be between 0 and infinity, got {beta}")
    energies = np.where(H.energies <= _rounding(H), 0.0, H.energies)
    with np.errstate(over="ignore"):
        beta_energies = np.multiply(beta, energies, out=np.zeros(H.L), where=energies > 0)
    return energies, beta_energies


class GaussianState:
    """
    Fermionic Gaussian state of L sites, pure or mixed. It cannot be modified.

    The state is described by its covariance matrix M, which is real and antisymmetric:

        <γ_m γ_n> = δ_mn + i M_mn

    where the Majorana operators a_j = c_j + c†_j and b_j = i(c†_j - c_j) are in the order
    (a_0, b_0, a_1, b_1, ...). The singular values of M are between 0 and 1, and the state is
    pure when they are all 1.

    A state is built by one of the class methods `ground`, `thermal`, `from_correlations`,
    `from_covariance` and `random`. Every operation returns a new state, and the arrays of a state
    are read-only. The memory is O(L^2).

    `measurement.sample_occupations` draws random configurations of all the sites, and
    `measurement.measure_occupation` measures one site.

    Attributes
    ----------
    L : int
        Number of sites.
    covariance : np.ndarray
        Covariance matrix M, real, 2L x 2L.
    G : np.ndarray
        Normal correlation matrix, `G[i, j] = <c†_j c_i>`, computed from M in O(L^2).
    F : np.ndarray
        Anomalous correlation matrix, `F[i, j] = <c_j c_i>`, computed from M in O(L^2).
    is_pure : bool
        Whether the state is pure: all the singular values of M are 1 within 1e-10. The rounding
        errors of repeated calls of `evolve` add up, and after some 1e4 of them a pure state may no
        longer be reported as pure; with `dynamics.sesolve` it stays pure. Computed in O(L^3).
    parity_expectation : float
        Expectation value of the fermion parity P = prod_i Z_i, equal to the Pfaffian of M. It is
        1 or -1 for a pure state and between them for a mixed one. The argument `parity` of
        `ground` is instead 0 or 1. Computed in O(L^3), only the first time: the state keeps it, and
        `evolve` hands it to the new state, since P does not change.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain
    >>> H = IsingChain(8, 1.0, 0.5, pbc=False)
    >>> state = GaussianState.thermal(H, beta=2.0)
    >>> state.is_pure
    False
    >>> block = state.ptrace(range(3))
    >>> block.L
    3
    """

    __slots__ = ("_covariance", "_parity")
    _covariance: np.ndarray
    _parity: float | None  # the average of P, None until it is needed

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        raise TypeError(
            "GaussianState has no direct constructor: use GaussianState.ground, thermal, "
            "from_correlations, from_covariance or random"
        )

    @classmethod
    def _new(cls, M: np.ndarray, parity: float | None = None) -> "GaussianState":
        """
        The state with covariance matrix M, a real matrix antisymmetric up to rounding errors.

        `parity` is the average of P, if it is known.
        """
        state = object.__new__(cls)
        state._parity = parity
        state._covariance = (M - M.T) / 2
        state._covariance.flags.writeable = False
        return state

    def __reduce__(self) -> tuple[Any, ...]:  # so that copies and pickles are read-only too
        return GaussianState._new, (self._covariance,)

    def __repr__(self) -> str:
        return f"GaussianState(L={self.L})"

    # ---------- Constructors ----------
    @classmethod
    def ground(
        cls, H: FermionicHamiltonian | PeriodicSpinChain, parity: int | None = None
    ) -> "GaussianState":
        """
        Lowest state of a Hamiltonian, or its lowest state with a given parity.

        The state is the vacuum of the quasiparticles defined by the Bogoliubov matrices U and V
        of `H.bogoliubov_matrices(parity)`: G = V* V^T and F = V* U^T. The cost is O(L^3).

        If the lowest energy is degenerate, the state is one of the degenerate lowest states, and
        with zero modes it depends on their choice.

        In a long chain with strong disorder some energies can be below the rounding errors, and
        `H.energies` is then exactly zero. In an open Ising chain, or an open XY chain with an even L
        and without field, the state is accurate also in this case. In other chains, such as the
        periodic ones, it can be another state, with other entropies, and there is no warning.

        For a periodic spin chain the state is the lowest one of the two parity sectors, its ground
        state, and `parity_expectation` tells its parity. If the energies of the two sectors differ
        by less than 8L times the machine precision times the largest ε_k, the rounding error of the
        functions of `thermodynamics`, it is the lowest state of the even sector. This is the case
        of a long ordered chain.

        Parameters
        ----------
        H : FermionicHamiltonian or PeriodicSpinChain
            Hamiltonian.
        parity : int, optional
            Fermion parity of the state (0 = even, 1 = odd). If None, the state is the Bogoliubov
            vacuum, or for a `PeriodicSpinChain` its ground state. For one of its sectors, `H.even` or
            `H.odd`, it is the lowest state with the parity of the sector, and the other parity raises
            an error.

        Returns
        -------
        state : GaussianState
            A pure state.

        Examples
        --------
        >>> from freefermions import GaussianState, IsingChain
        >>> H = IsingChain(6, 1.0, 1.5, pbc=True)
        >>> round(GaussianState.ground(H).parity_expectation, 6)
        1.0
        >>> round(GaussianState.ground(H, parity=1).parity_expectation, 6)
        -1.0
        """
        _check_hamiltonian("H", H)
        if isinstance(H, PeriodicSpinChain):
            _check_parity(parity)
            if parity is None:
                even, odd = H.sector_energies()
                # the same distance as in thermodynamics._compare
                parity = int(even - odd > 4 * max(_rounding(H.even), _rounding(H.odd)))
            H = H._sector(parity)
        return cls._new(_covariance_of_modes(*H.bogoliubov_matrices(parity), np.ones(H.L)))

    @classmethod
    def thermal(cls, H: FermionicHamiltonian, beta: float) -> "GaussianState":
        """
        Thermal state exp(-beta H) / Tr exp(-beta H).

        One quasiparticle costs the energy 2 ε_k, with ε_k in `H.energies`, hence

            <n_k> = 1 / (exp(2 beta ε_k) + 1),    1 - 2 <n_k> = tanh(beta ε_k)

        The state is computed from the eigenvectors of H, at any beta without overflow, and the
        cost is O(L^3).

        Zero modes: for beta = inf the state is the equal mixture of all the lowest states of H.
        If some ε_k vanish it is mixed, with `<n_k> = 1/2` in these modes, and it differs from
        `ground(H)`, which is one of these states if H is not a sector of a periodic chain. An ε_k below the rounding error of the
        diagonalization, 2L times the machine precision times the largest ε_k, is taken as zero.
        A larger one is not, however small: its mode is mixed for beta ε_k << 1 and empty for
        beta ε_k >> 1.

        Periodic boundaries: the quadratic Hamiltonian of a parity sector describes the spin chain
        only on the states of that parity, while this state contains both parities. The thermal
        state of the periodic spin chain is instead a sum of two terms, one for each parity, each
        projected on its sector: for beta > 0 it is in general not Gaussian, and it is not what
        this method returns. `GaussianSum.thermal` gives it. A `PeriodicSpinChain` raises an error.
        One of its sectors, `H.even` or `H.odd`, is accepted as an approximation, with the trace over
        the states of both parities: at low temperature it is the Bogoliubov vacuum, which can have the
        other parity. In this state `expect` and the evolutions
        need `FermionicHamiltonian(H.even.A, H.even.B)`, which has no parity.

        Parameters
        ----------
        H : FermionicHamiltonian
            Hamiltonian.
        beta : float
            Inverse temperature, from 0 to infinity (`np.inf`) included.

        Returns
        -------
        state : GaussianState
            The thermal state.

        Examples
        --------
        In the ordered open Ising chain without field the two lowest states are degenerate:

        >>> import numpy as np
        >>> from freefermions import GaussianState, IsingChain
        >>> H = IsingChain(6, 1.0, 0.0, pbc=False)
        >>> round(GaussianState.thermal(H, np.inf).purity(), 6)
        0.5
        >>> round(GaussianState.ground(H).purity(), 6)
        1.0
        """
        if isinstance(H, PeriodicSpinChain):
            raise TypeError(
                "the thermal state of a periodic spin chain is not Gaussian: use "
                "GaussianSum.thermal(H, beta)"
            )
        _check_type("H", H, FermionicHamiltonian)
        _, beta_energies = _thermal_modes(H, beta)
        return cls._new(_covariance_of_modes(H.U, H.V, np.tanh(beta_energies)))

    @classmethod
    def from_correlations(cls, G: np.ndarray, F: np.ndarray | None = None) -> "GaussianState":
        """
        Gaussian state with given correlation matrices.

        The conditions on G and F are checked within 1e-8. The cost is O(L^3).

        The singular values of the covariance matrix M must not exceed 1 by more than this, and the
        rounding errors of all the elements add up in them: save G and F with all their digits, since
        with 9 decimals they can be refused already for L of about 100.

        Parameters
        ----------
        G : np.ndarray
            Normal correlation matrix, `G[i, j] = <c†_j c_i>`: L x L, Hermitian, with eigenvalues
            between 0 and 1.
        F : np.ndarray, optional
            Anomalous correlation matrix, `F[i, j] = <c_j c_i>`: L x L, antisymmetric. None means
            zero. Not every F is compatible with a given G: the singular values of the covariance
            matrix of the two cannot be larger than 1.

        Returns
        -------
        state : GaussianState
            The state.

        Examples
        --------
        Two sites, the first with one fermion and the second empty:

        >>> import numpy as np
        >>> from freefermions import GaussianState
        >>> state = GaussianState.from_correlations(np.diag([1.0, 0.0]))
        >>> state.parity_expectation
        -1.0
        """
        G = np.asarray(G, dtype=complex)
        F = np.zeros_like(G) if F is None else np.asarray(F, dtype=complex)
        if G.ndim != 2 or G.shape[0] != G.shape[1] or G.shape != F.shape or G.size == 0:
            raise ValueError(f"G and F must be L x L matrices, got shapes {G.shape} and {F.shape}")
        if not (np.isfinite(G).all() and np.isfinite(F).all()):
            raise ValueError("G and F must be finite")
        if np.abs(G - G.conj().T).max() > _INPUT_TOLERANCE:
            raise ValueError("G must be Hermitian (G = G†)")
        if np.abs(F + F.T).max() > _INPUT_TOLERANCE:
            raise ValueError("F must be antisymmetric (F = -F^T)")
        occupations = np.linalg.eigvalsh(G)
        if occupations[0] < -_INPUT_TOLERANCE or occupations[-1] > 1 + _INPUT_TOLERANCE:
            raise ValueError(
                "the eigenvalues of G must be in [0, 1], "
                f"got values from {occupations[0]:.6g} to {occupations[-1]:.6g}"
            )

        L = G.shape[0]
        M = np.empty((2 * L, 2 * L))
        M[0::2, 0::2] = -2 * (G + F).imag
        M[0::2, 1::2] = np.eye(L) - 2 * (G - F).real
        M[1::2, 0::2] = -np.eye(L) + 2 * (G + F).real
        M[1::2, 1::2] = -2 * (G - F).imag
        state = cls._new(M)
        if state._singular_values()[0] > 1 + _INPUT_TOLERANCE:
            raise ValueError("G and F are not compatible: no state has both of them")
        return state

    @classmethod
    def from_covariance(cls, M: np.ndarray) -> "GaussianState":
        """
        Gaussian state with a given covariance matrix.

        The conditions on M are checked within 1e-8. The cost is O(L^3).

        The singular values of M must not exceed 1 by more than this, and the rounding errors of all
        the elements add up in them: save M with all its digits, since with 9 decimals it can be
        refused already for L of a few hundred.

        Parameters
        ----------
        M : np.ndarray
            Covariance matrix, `<γ_m γ_n> = δ_mn + i M_mn`, with the Majorana operators in the
            order (a_0, b_0, a_1, b_1, ...): 2L x 2L, real, antisymmetric, with singular values
            not larger than 1.

        Returns
        -------
        state : GaussianState
            The state, with a copy of M.

        Examples
        --------
        One site with `<Z> = M[0, 1] = 0.6`:

        >>> from freefermions import GaussianState
        >>> state = GaussianState.from_covariance([[0.0, 0.6], [-0.6, 0.0]])
        >>> round(float(state.G[0, 0].real), 6)
        0.2
        """
        M = np.asarray(M, dtype=complex)
        if M.ndim != 2 or M.shape[0] != M.shape[1] or M.shape[0] % 2 or M.size == 0:
            raise ValueError(f"M must be a 2L x 2L matrix, got shape {M.shape}")
        if not np.isfinite(M).all():
            raise ValueError("M must be finite")
        if np.abs(M.imag).max() > _INPUT_TOLERANCE:
            raise ValueError("M must be real (<γ_m γ_n> = δ_mn + i M_mn)")
        M = M.real
        if np.abs(M + M.T).max() > _INPUT_TOLERANCE:
            raise ValueError("M must be antisymmetric (M = -M^T)")
        state = cls._new(M)
        largest = state._singular_values()[0]
        if largest > 1 + _INPUT_TOLERANCE:
            raise ValueError(
                f"the singular values of M cannot be larger than 1, got {largest:.10g}"
            )
        return state

    @classmethod
    def random(
        cls, L: int, *, pure: bool = True, rng: np.random.Generator | int | None = None
    ) -> "GaussianState":
        """
        Random Gaussian state.

        M has the blocks [[0, λ_q], [-λ_q, 0]] on the diagonal, rotated by a random orthogonal
        matrix with the uniform (Haar) distribution. For a pure state λ_q = 1, and the state is
        even or odd with the same probability. For a mixed state the λ_q are independent and
        uniform between 0 and 1. The cost is O(L^3).

        Parameters
        ----------
        L : int
            Number of sites.
        pure : bool
            Whether the state is pure or mixed.
        rng : np.random.Generator or int, optional
            Random generator, or its seed.

        Returns
        -------
        state : GaussianState
            The state.

        Examples
        --------
        >>> from freefermions import GaussianState
        >>> GaussianState.random(4, rng=0).is_pure
        True
        >>> GaussianState.random(4, pure=False, rng=0).is_pure
        False
        """
        L = _number_of_sites(L)
        generator = np.random.default_rng(rng)
        O, R = np.linalg.qr(generator.normal(size=(2 * L, 2 * L)))
        O = O * np.sign(np.diag(R))  # without the signs the distribution is not uniform
        lam = np.ones(L) if pure else generator.uniform(size=L)
        half = (O[:, 0::2] * lam) @ O[:, 1::2].T
        return cls._new(half - half.T)

    # ---------- Data ----------
    @property
    def L(self) -> int:
        return self._covariance.shape[0] // 2

    @property
    def covariance(self) -> np.ndarray:
        return _read_only(self._covariance)

    @property
    def G(self) -> np.ndarray:
        M = self._covariance
        aa, ab, ba, bb = M[0::2, 0::2], M[0::2, 1::2], M[1::2, 0::2], M[1::2, 1::2]
        return _read_only((2 * np.eye(self.L) + ba - ab - 1j * (aa + bb)) / 4)

    @property
    def F(self) -> np.ndarray:
        M = self._covariance
        aa, ab, ba, bb = M[0::2, 0::2], M[0::2, 1::2], M[1::2, 0::2], M[1::2, 1::2]
        return _read_only((ba + ab - 1j * (aa - bb)) / 4)

    def _singular_values(self) -> np.ndarray:
        """Singular values of M, in descending order. They come in equal pairs."""
        return np.linalg.svd(self._covariance, compute_uv=False)

    @property
    def is_pure(self) -> bool:
        return bool(self._singular_values()[-1] > 1 - _PURITY_TOLERANCE)

    @property
    def parity_expectation(self) -> float:
        if self._parity is None:
            self._parity = float(pfaffian(self._covariance).real)
        return self._parity

    def purity(self) -> float:
        """
        Purity Tr(ρ^2).

        It is the product of (1 + λ_q^2) / 2 over the L pairs of equal singular values λ_q of M:
        1 for a pure state and 2^-L for the maximally mixed one. The cost is O(L^3).

        Returns
        -------
        purity : float
            The purity.

        Examples
        --------
        >>> from freefermions import GaussianState, IsingChain
        >>> GaussianState.thermal(IsingChain(3, 1.0, 0.5, pbc=False), beta=0).purity()
        0.125
        """
        return float(np.prod((1 + self._singular_values()[::2] ** 2) / 2))

    # ---------- Operations ----------
    def overlap(self, other: "GaussianState") -> float:
        """
        Overlap Tr(ρ_1 ρ_2) with another state.

            Tr(ρ_1 ρ_2) = sqrt(det((1 - M_1 M_2) / 2))

        The square root is the positive one. The cost is O(L^3).

        For two pure states this is `|<ψ_1|ψ_2>|^2`. QuTiP uses the same name for the complex
        amplitude `<ψ_1|ψ_2>` when both states are kets: a covariance matrix does not hold the phase
        of the state, so that only the squared modulus is defined here. For density matrices the
        two definitions agree.

        Parameters
        ----------
        other : GaussianState
            State with the same number of sites.

        Returns
        -------
        overlap : float
            The overlap, between 0 and 1.

        Examples
        --------
        >>> from freefermions import GaussianState, IsingChain
        >>> state = GaussianState.ground(IsingChain(8, 1.0, 0.5, pbc=True))
        >>> other = GaussianState.ground(IsingChain(8, 1.0, 0.8, pbc=True))
        >>> round(state.overlap(other), 4)
        0.9073
        """
        _check_type("other", other, GaussianState)
        _check_same_size(self, other)
        product = self._covariance @ other._covariance
        # the logarithm, since the determinant is the square of the overlap and can underflow
        log_determinant = np.linalg.slogdet((np.eye(2 * self.L) - product) / 2)[1]
        return math.exp(log_determinant / 2)

    def ptrace(self, sel: int | Iterable[int]) -> "GaussianState":
        """
        Reduced state of some sites, the partial trace over all the others.

        As in QuTiP, `sel` holds the sites to keep. Its order does not matter: the sites keep the
        order they have in the chain. The new covariance matrix is the block of M with the
        Majorana operators of these sites, and the cost is that of the copy.

        This is the partial trace of the fermions. For a block of neighboring sites, anywhere in
        the chain, it is also the partial trace of the spins. For sites that are not neighbors it
        differs in general from that of the spins, since the spin operators that act on two
        separate sites contain the Jordan-Wigner string of the sites in between. The occupations and
        the ZZ correlations are still those of the spins, but in general the XX and YY correlations
        and the entropies are not, and there is a warning. For the correlation of two spins use
        `correlators.xx(state, i, j)` with the state of the whole chain, and for the Rényi entropy of
        order 2 `quantum_info.entropy_renyi_spin(state, sel)`.

        Parameters
        ----------
        sel : int, or list or range of int
            Sites to keep, from 0 to L-1, without repetitions.

        Returns
        -------
        state : GaussianState
            State of the sites kept, numbered from 0.

        Warns
        -----
        UserWarning
            If the sites are not a block of neighboring sites.

        Examples
        --------
        The block of the sites 2 and 3 of a pure state is mixed, since it is entangled with the
        rest of the chain:

        >>> from freefermions import GaussianState, IsingChain
        >>> state = GaussianState.ground(IsingChain(6, 1.0, 0.5, pbc=True))
        >>> state.ptrace([2, 3]).is_pure
        False
        """
        return self._new(_block_of_sites(self._covariance, _kept_sites(sel, self.L)))

    def evolve(self, H: FermionicHamiltonian | PeriodicSpinChain, t: float) -> "GaussianState":
        """
        State after the evolution with a constant Hamiltonian for a time t.

            ρ -> exp(-i H t) ρ exp(i H t),    M -> Q M Q^T

        with ħ = 1. Q is the real orthogonal matrix of the propagator exp(-2i h t) on the
        Majorana operators, where h is `H.bdg_matrix`. It is computed from the eigenvectors of H,
        so that there is no time step, and t can be negative. The cost is O(L^3).

        The result is exact up to rounding errors. Those of the phases give M an error of about
        ε |h| t, where ε is the machine precision and |h| the largest energy. Q is orthogonal for
        any phases, so that a pure state stays pure also at long times.

        In a periodic spin chain the state evolves with the Hamiltonian of its parity, which must be
        definite: `parity_expectation` must be 1 or -1 within 1e-8, and only pure states have such a
        value. H can also be the sector of this parity alone, and the other one raises an error.

        Parameters
        ----------
        H : FermionicHamiltonian or PeriodicSpinChain
            Hamiltonian with the same number of sites as the state.
        t : float
            Time.

        Returns
        -------
        state : GaussianState
            The state at time t.

        Examples
        --------
        A quench of the field from 2.0 to 0.5:

        >>> from freefermions import GaussianState, IsingChain, expect
        >>> H0 = IsingChain(8, 1.0, 2.0, pbc=False)
        >>> H1 = IsingChain(8, 1.0, 0.5, pbc=False)
        >>> state = GaussianState.ground(H0)
        >>> later = state.evolve(H1, 1.5)
        >>> abs(expect(H1, later) - expect(H1, state)) < 1e-12
        True
        """
        _check_hamiltonian("H", H)
        _check_same_size(self, H)
        return self._evolve(_hamiltonian_of_parity(self, H), t)

    def _evolve(self, H: FermionicHamiltonian, t: float) -> "GaussianState":
        """The evolution with H on all the states, also if it is a sector."""
        t = _real("t", t)
        if not math.isfinite(t):
            raise ValueError(f"t must be finite, got {t}")
        y = _majorana_components(np.vstack([H.U, H.V]))
        z = y * np.exp(-2j * H.energies * t)
        Q = z.real @ y.real.T + z.imag @ y.imag.T  # Re(z y†)
        return self._new(Q @ self._covariance @ Q.T, self._parity)  # det(Q) = 1: P does not change


def _check_same_size(first: Any, second: Any, names: str = "both arguments") -> None:
    if first.L != second.L:
        raise ValueError(
            f"{names} must have the same number of sites, got {first.L} and {second.L}"
        )


def _definite_parity(state: GaussianState) -> int:
    """The parity of the state, 0 or 1. Without a definite one there is an error."""
    average = state.parity_expectation
    if abs(average) < 1 - _PARITY_TOLERANCE:
        raise ValueError(
            f"the state has no definite parity, the average of P is {average:.10g}, and a "
            "periodic spin chain has one Hamiltonian for each parity: the thermal state of "
            "the spin chain is GaussianSum.thermal(H, beta), with H the PeriodicSpinChain. For fermions "
            "on a closed chain, and not for spins, give FermionicHamiltonian(H.even.A, H.even.B), or the "
            "same with H.odd, which acts on the states of both parities"
        )
    return int(average < 0)


def _state_of_modes(y: np.ndarray, modes: Iterable[int], parity: int | None) -> GaussianState:
    """
    The pure state with these modes filled and the others empty.

    The columns of y are the components of all the modes on the Majorana operators. If H is a sector
    of a periodic spin chain `parity` is its parity, and a state of the other one raises an error.
    """
    if not isinstance(modes, Iterable):
        raise TypeError(f"modes must be a list of integers, got {modes!r}")
    indices = [_integer("each mode in modes", k) for k in modes]
    L = y.shape[1]
    if any(not 0 <= k < L for k in indices):
        raise ValueError(f"the modes must be between 0 and {L - 1}, got {indices}")
    if len(set(indices)) < len(indices):
        raise ValueError(f"modes holds repeated modes: {indices}")
    polarization = np.ones(L)
    polarization[indices] = -1.0
    state = GaussianState._new(((y * polarization) @ y.conj().T).imag)
    if parity is not None and _definite_parity(state) != parity:
        raise ValueError(
            f"with the modes {indices} the state has {_parity_name(1 - parity)} parity, and H is the "
            f"{_parity_name(parity)} sector of a periodic spin chain: add or remove one mode"
        )
    return state


def _hamiltonian_of_parity(
    state: Any, H: FermionicHamiltonian | PeriodicSpinChain
) -> FermionicHamiltonian:
    """
    The quadratic Hamiltonian to use on the state, after the check of its parity.

    A periodic spin chain gives the Hamiltonian of the parity of the state, a sector of it raises an
    error if the parity is the other one, and any other Hamiltonian acts on all the states.
    """
    if isinstance(H, FermionicHamiltonian) and H.parity is None:
        return H
    if isinstance(state, GaussianSum):
        raise ValueError(
            "a GaussianSum can hold states of both parities, and a sector of a periodic spin chain acts "
            "only on those of its parity: give the PeriodicSpinChain in its place"
        )
    return H._sector(_definite_parity(state))


# ---------- Sums ----------
# A term of the sum: the numbers a and b and the state ρ of the operator a ρ + b P ρ, where P is the
# parity of the whole chain. The sites of the sum come first in ρ, and those traced out after them.
_Term = tuple[float, float, GaussianState]


def _check_hamiltonian(name: str, value: object) -> None:
    """Check that the argument `name` is a Hamiltonian or a periodic spin chain."""
    if not isinstance(value, FermionicHamiltonian | PeriodicSpinChain):
        message = f"{name} must be a FermionicHamiltonian or a PeriodicSpinChain, got "
        message += type(value).__name__
        if isinstance(value, tuple | list):
            message += (
                ": for the Hamiltonians of the two parities give PeriodicSpinChain(even, odd)"
            )
        raise TypeError(message)


def _odd_quasiparticles(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Combination of thermal states for a sector whose states have an odd number of quasiparticles.

    x holds the beta ε_k, and the g_k = exp(-2 x_k) must have a small sum. The operator
    exp(-beta H) θ^N, where N is the number of quasiparticles, has the occupations of θ g_k, and its
    part with odd N, divided by θ, is a polynomial in θ^2. Its value for θ = 1 is extrapolated from
    four larger θ, where the empty state does not dominate: see the theory page on the Gaussian
    states. Returns their weights, up to a common factor, and the values of 1 - 2<n_k>.
    """
    g = np.exp(-2 * (x - x.min()))
    nodes = np.sin((2 * np.arange(4) + 1) * np.pi / 16) / 8  # θ times the sum of the g_k
    squares, target = nodes**2, (g.sum() * np.exp(-2 * x.min())) ** 2
    lagrange = [
        np.prod(np.delete(target - squares, j) / np.delete(squares[j] - squares, j))
        for j in range(4)
    ]
    theta_g = np.outer(nodes, g / g.sum())
    weights = lagrange / nodes * np.prod(1 + theta_g, axis=1)
    return weights, (1 - theta_g) / (1 + theta_g)


class GaussianSum:
    """
    Weighted sum of a few Gaussian operators. It is a density matrix, and it cannot be modified.

    There are two kinds, built by the class methods `thermal` and `mixture`: the thermal state of a
    periodic spin chain, whose Hamiltonian depends on the fermion parity, and an ordinary mixture of
    Gaussian states. Neither is a Gaussian state: Wick's theorem holds for each term of the sum and
    not for the sum. `correlators.xx`, `yy`, `zz`, `magnetization_z` and `expect` accept it and add
    the averages of the terms, and `ptrace` and `evolve` act on each term.

    The entropies, the purity, the fidelity and the overlap are not linear in the state, and the
    solvers and the measurements work on Gaussian states: they raise an error.

    Attributes
    ----------
    L : int
        Number of sites.
    covariance : np.ndarray
        The averages of two Majorana operators, `<γ_m γ_n> = δ_mn + i M_mn`, as for a `GaussianState`.
        This matrix does not determine the state, and the averages of more operators do not follow
        from it. The same holds for G and F.
    G : np.ndarray
        Normal correlation matrix, `G[i, j] = <c†_j c_i>`.
    F : np.ndarray
        Anomalous correlation matrix, `F[i, j] = <c_j c_i>`.

    Examples
    --------
    The correlation of two opposite spins of a periodic Ising chain, and its value without the
    projection on the parity sectors:

    >>> from freefermions import GaussianState, GaussianSum, IsingChain, correlators
    >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
    >>> state = GaussianSum.thermal(H, beta=1.0)
    >>> round(correlators.xx(state, 0, 4), 4)
    0.5125
    >>> round(correlators.xx(GaussianState.thermal(H.even, beta=1.0), 0, 4), 4)
    0.2779
    """

    _terms: list[_Term]
    _sites: int

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        raise TypeError(
            "GaussianSum has no direct constructor: use GaussianSum.thermal or GaussianSum.mixture"
        )

    @classmethod
    def _new(cls, terms: list[_Term], L: int) -> "GaussianSum":
        state = object.__new__(cls)
        state._terms, state._sites = terms, L
        return state

    def __repr__(self) -> str:
        return f"GaussianSum(L={self.L})"

    def __getattr__(self, name: str) -> Any:  # only for the names that do not exist
        reason = ""
        if name in ("is_pure", "purity", "overlap", "parity_expectation"):
            reason = ": it is computed only for a GaussianState"
        raise AttributeError(f"a GaussianSum has no {name}{reason}")

    # ---------- Constructors ----------
    @classmethod
    def thermal(cls, H: PeriodicSpinChain, beta: float) -> "GaussianSum":
        """
        Thermal state of a periodic spin chain.

        The spin chain has the Hamiltonian H_0 = `H.even` on the states with parity P = 1 and
        H_1 = `H.odd` on the states with P = -1:

            ρ = (1/Z) sum_p (1 + (-1)^p P) / 2 exp(-beta H_p)

        This is a sum of four Gaussian operators, two for each sector. Zero modes need no special
        care: the result holds also at a critical point. At low temperature, when the lowest states
        of a sector hold one quasiparticle, the two operators of the sector would cancel almost
        completely, and the state of the sector is written with eight operators instead of two. The
        relative weights of the energy levels have an error of about beta times the rounding error
        of the energies. Levels closer to the lowest one than this rounding error are taken as
        degenerate with it, as in the functions of `thermodynamics`. The cost is O(L^3).

        For an open chain, which has one Hamiltonian for both parities, use `GaussianState.thermal`.

        Parameters
        ----------
        H : PeriodicSpinChain
            The Hamiltonian of the spin chain, as the chains return it with `pbc=True`.
        beta : float
            Inverse temperature, from 0 included. It must be finite: the state at zero temperature is
            `GaussianState.ground(H)`.

        Returns
        -------
        state : GaussianSum
            The thermal state.

        Examples
        --------
        >>> from freefermions import GaussianSum, IsingChain, expect, thermodynamics
        >>> H = IsingChain(8, 1.0, 1.0, pbc=True)
        >>> state = GaussianSum.thermal(H, beta=0.5)
        >>> abs(expect(H, state) - thermodynamics.internal_energy(H, 0.5)) < 1e-12
        True
        """
        from .thermodynamics import _compare, _sector_levels  # that module imports this one

        if not isinstance(H, PeriodicSpinChain):
            raise TypeError(
                f"GaussianSum.thermal(H, beta) needs a PeriodicSpinChain, got {type(H).__name__}: "
                "the chains return it with pbc=True, and PeriodicSpinChain(even, odd) builds it from the "
                "Hamiltonians of the two parities. For an open chain use GaussianState.thermal(H, beta)"
            )
        sectors = H.even, H.odd
        beta = _real("beta", beta)
        beta_energies = [_thermal_modes(H_p, beta)[1] for H_p in sectors]
        if not (math.isfinite(beta) and np.isfinite(np.array(beta_energies)).all()):
            raise ValueError(
                f"beta must be finite, got {beta}: the state at zero temperature is "
                "GaussianState.ground(H)"
            )
        even, odd = (_sector_levels(H_p, parity, beta) for parity, H_p in enumerate(sectors))
        log_ratio = _compare(even, odd, beta, max(_rounding(H_p) for H_p in sectors))[1]
        probabilities = np.exp(-np.logaddexp(0.0, [log_ratio, -log_ratio])).tolist()

        terms: list[_Term] = []
        for sign, H_p, x, p in zip((1, -1), sectors, beta_energies, probabilities, strict=True):
            if p < 1e-17:
                continue
            weights = np.ones(1)
            states = [GaussianState._new(_covariance_of_modes(H_p.U, H_p.V, np.tanh(x)))]
            if p > 50 * (1 + sign * states[0].parity_expectation):  # the two operators cancel
                # the levels, at the distance 2 (ε_k - ε_q), are equal as in thermodynamics._compare
                equal = x - x.min() <= 2 * beta * _rounding(H_p)
                weights, polarizations = _odd_quasiparticles(np.where(equal, x.min(), x))
                states = [
                    GaussianState._new(_covariance_of_modes(H_p.U, H_p.V, polarization))
                    for polarization in polarizations
                ]
            traces = [1 + sign * state.parity_expectation for state in states]
            weights = p * weights / (weights @ traces)
            terms += [(w, sign * w, rho) for w, rho in zip(weights.tolist(), states, strict=True)]
        return cls._new(terms, H.L)

    @classmethod
    def mixture(
        cls, states: Iterable[GaussianState], probabilities: Iterable[float]
    ) -> "GaussianSum":
        """
        Mixture of Gaussian states, ρ = sum_n p_n ρ_n.

        Parameters
        ----------
        states : list of GaussianState
            The states ρ_n, with the same number of sites.
        probabilities : list of float
            The probabilities p_n, one for each state: not negative, with sum 1 within 1e-8. They
            are not normalized.

        Returns
        -------
        state : GaussianSum
            The mixture.

        Examples
        --------
        The equal mixture of the lowest states of the two parity sectors of an Ising chain. In the
        ordered phase their energies are almost the same:

        >>> from freefermions import GaussianState, GaussianSum, IsingChain, correlators
        >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
        >>> ground = [GaussianState.ground(H, parity) for parity in (0, 1)]
        >>> state = GaussianSum.mixture(ground, [0.5, 0.5])
        >>> round(correlators.xx(state, 0, 4), 4)
        0.9306
        """
        states = list(states)
        p = [_real("every probability", value) for value in probabilities]
        for state in states:
            _check_type("every state", state, GaussianState)
            _check_same_size(states[0], state, "the states")
        if not states:
            raise ValueError("states must hold at least one state")
        if len(p) != len(states):
            raise ValueError(f"give one probability for each state, got {len(p)} for {len(states)}")
        if min(p) < 0:
            raise ValueError(f"a probability cannot be negative, got {min(p)}")
        if not abs(sum(p) - 1) <= _INPUT_TOLERANCE:
            raise ValueError(f"the probabilities must sum to 1, got {sum(p)}")
        return cls._new([(w, 0.0, state) for w, state in zip(p, states, strict=True)], states[0].L)

    # ---------- Data ----------
    @property
    def L(self) -> int:
        return self._sites

    @functools.cached_property
    def _covariance(self) -> np.ndarray:
        size = 2 * self.L
        return np.zeros((size, size)) + self._average(
            lambda state: state.covariance, lambda M: _pfaffian_cofactors(M)[:size, :size]
        )

    @property
    def covariance(self) -> np.ndarray:
        return _read_only(self._covariance)

    @property
    def G(self) -> np.ndarray:
        return GaussianState._new(self._covariance).G  # the same relation as in a Gaussian state

    @property
    def F(self) -> np.ndarray:
        return GaussianState._new(self._covariance).F

    def _average(self, average: Callable, average_with_parity: Callable) -> Any:
        """
        Sum over the terms of Tr[(a ρ + b P ρ) O] for an operator O of the sites of the sum.

        The first function returns Tr(ρ O) from the Gaussian state of these sites, and the second
        one Tr(P ρ O) from the covariance matrix of the whole chain.
        """
        total: Any = 0.0
        for a, b, rho in self._terms:
            total = total + a * average(rho.ptrace(range(self.L)))
            if b:
                total = total + b * average_with_parity(rho.covariance)
        return total

    def _by_parity(self) -> "tuple[GaussianSum, GaussianSum]":
        """
        The two parts of ρ, with P = 1 and with P = -1. Their traces add up to 1.

        (1 + s P) / 2 (a ρ + b P ρ) = (a + s b) / 2 (1 + s P) ρ for s = 1 and s = -1.
        """
        if any(rho.L > self.L for _, _, rho in self._terms):
            raise ValueError(
                "a part of the chain has one Hamiltonian, and not one for each parity of the chain"
            )
        even, odd = (
            self._new(
                [(w, s * w, rho) for a, b, rho in self._terms if (w := (a + s * b) / 2)], self.L
            )
            for s in (1, -1)
        )
        return even, odd

    # ---------- Operations ----------
    def ptrace(self, sel: int | Iterable[int]) -> "GaussianSum":
        """
        Reduced state of some sites, the partial trace over all the others.

        This is the partial trace of the fermions, as in `GaussianState.ptrace`. For consecutive
        sites i, i+1, ..., j it is also that of the spins. For other sites it differs in general
        from it, since the string of the sites in between is lost, and there is a warning. With
        periodic boundaries this holds also for the sites L-1 and 0.

        The correlations of a reduced thermal state still need the covariance matrices of the whole
        chain, and cost as much as those of the whole state.

        Parameters
        ----------
        sel : int, or list or range of int
            Sites to keep, from 0 to L-1, without repetitions. Their order does not matter.

        Returns
        -------
        state : GaussianSum
            State of the sites kept, numbered again from 0 in ascending order.

        Warns
        -----
        UserWarning
            If the sites are not a block of neighboring sites.

        Examples
        --------
        >>> from freefermions import GaussianSum, IsingChain
        >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
        >>> GaussianSum.thermal(H, beta=1.0).ptrace([2, 3, 4])
        GaussianSum(L=3)
        """
        kept = _kept_sites(sel, self.L)
        terms = []
        for a, b, rho in self._terms:
            traced = [site for site in range(rho.L) if site not in kept]
            terms.append((a, b, GaussianState._new(_block_of_sites(rho.covariance, kept + traced))))
        return self._new(terms, len(kept))

    def evolve(self, H: FermionicHamiltonian | PeriodicSpinChain, t: float) -> "GaussianSum":
        """
        State after the evolution with a constant Hamiltonian for a time t.

        Every term evolves as in `GaussianState.evolve`, ρ -> exp(-i H t) ρ exp(i H t). In a
        `PeriodicSpinChain` each of the two Hamiltonians acts on the states of its parity, and P
        does not change. One of the two alone, `H.even` or `H.odd`, raises an error. Any other
        `FermionicHamiltonian` acts on the states of both parities. The cost is O(L^3).

        Parameters
        ----------
        H : FermionicHamiltonian or PeriodicSpinChain
            Hamiltonian with the same number of sites as the state. The state of a part of the chain,
            after `ptrace`, takes only a `FermionicHamiltonian`.
        t : float
            Time.

        Returns
        -------
        state : GaussianSum
            The state at time t.

        Examples
        --------
        A quench of the field from 2.0 to 0.5. The energy after the quench does not change:

        >>> from freefermions import GaussianSum, IsingChain, expect
        >>> before = IsingChain(8, 1.0, 2.0, pbc=True)
        >>> after = IsingChain(8, 1.0, 0.5, pbc=True)
        >>> state = GaussianSum.thermal(before, beta=1.0)
        >>> abs(expect(after, state.evolve(after, 1.5)) - expect(after, state)) < 1e-12
        True
        """
        _check_hamiltonian("H", H)
        _check_same_size(self, H)
        if isinstance(H, PeriodicSpinChain):
            even, odd = self._by_parity()
            return self._new(even._evolve(H.even, t)._terms + odd._evolve(H.odd, t)._terms, self.L)
        return self._evolve(_hamiltonian_of_parity(self, H), t)

    def _evolve(self, H: FermionicHamiltonian, t: float) -> "GaussianSum":
        """The evolution with H on all the states, also if it is a sector."""
        hamiltonians = {self.L: H}
        for _, _, rho in self._terms:
            if rho.L not in hamiltonians:  # the sites that were traced out do not evolve
                zeros = (0, rho.L - self.L)
                hamiltonians[rho.L] = FermionicHamiltonian(np.pad(H.A, zeros), np.pad(H.B, zeros))
        terms = [(a, b, rho._evolve(hamiltonians[rho.L], t)) for a, b, rho in self._terms]
        return self._new(terms, self.L)
