"""
Fermionic Gaussian states, pure and mixed.

A Gaussian state is described by the covariance matrix M of its Majorana operators, a real
antisymmetric 2L x 2L matrix. GaussianState builds it from a Hamiltonian, from the correlation
matrices or from M itself, and gives reduced states and time evolution.
"""

import math
import operator
from collections.abc import Iterable
from typing import Any

import numpy as np

from ._kernels import pfaffian
from .core import FermionicHamiltonian

# Largest error accepted in an input matrix, the one that FermionicHamiltonian accepts in A and B.
_INPUT_TOLERANCE = 1e-8
# A state is pure if its singular values are 1 within this distance. The rounding errors of a pure
# state grow at every evolution, by about 1e-15 for L = 100 and 2e-15 to 5e-15 for L = 400: this
# leaves room for some 1e4 evolutions. A mode that is mixed by less than this contributes less than
# 2e-9 to the entropy.
_PURITY_TOLERANCE = 1e-10


def _check_type(name: str, value: object, expected: type) -> None:
    if not isinstance(value, expected):
        raise TypeError(f"{name} must be a {expected.__name__}, got {type(value).__name__}")


def _integer(name: str, value: Any) -> int:
    """The integer given for `name`. A boolean is refused: a list of them would be a mask."""
    try:
        if not isinstance(value, bool):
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


def _check_parity(parity: Any, or_none: bool = False) -> None:
    if parity not in (0, 1) and not (or_none and parity is None):
        choices = "None, 0 (even)" if or_none else "0 (even)"
        raise ValueError(f"parity must be {choices} or 1 (odd), got {parity!r}")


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


def _rounding(H: FermionicHamiltonian) -> float:
    """Rounding error of the energies of H: those below it are taken as zero."""
    return 2 * H.L * float(np.finfo(float).eps * H.energies.max())


def _thermal_modes(H: FermionicHamiltonian, beta: float) -> tuple[np.ndarray, np.ndarray]:
    """
    The energies ε_k, exactly zero for the zero modes, and beta ε_k, which vanishes for them.

    The arguments are checked here. beta can be infinite, and then beta ε_k is 0 or infinity.
    """
    _check_type("H", H, FermionicHamiltonian)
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
        `ground` is instead 0 or 1. Computed in O(L^3).

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> state = GaussianState.thermal(H, beta=2.0)
    >>> state.is_pure
    False
    >>> block = state.ptrace(range(3))
    >>> block.L
    3
    """

    __slots__ = ("_covariance",)
    _covariance: np.ndarray

    def __init__(self, *args: Any, **kwargs: Any) -> None:
        raise TypeError(
            "GaussianState has no direct constructor: use GaussianState.ground, thermal, "
            "from_correlations, from_covariance or random"
        )

    @classmethod
    def _new(cls, M: np.ndarray) -> "GaussianState":
        """The state with covariance matrix M, a real matrix antisymmetric up to rounding errors."""
        state = object.__new__(cls)
        state._covariance = (M - M.T) / 2
        state._covariance.flags.writeable = False
        return state

    def __reduce__(self) -> tuple[Any, ...]:  # so that copies and pickles are read-only too
        return GaussianState._new, (self._covariance,)

    def __repr__(self) -> str:
        return f"GaussianState(L={self.L})"

    # ---------- Constructors ----------
    @classmethod
    def ground(cls, H: FermionicHamiltonian, parity: int | None = None) -> "GaussianState":
        """
        Lowest state of a Hamiltonian, or its lowest state with a given parity.

        The state is the vacuum of the quasiparticles defined by the Bogoliubov matrices U and V
        of `H.bogoliubov_matrices(parity)`: G = V* V^T and F = V* U^T. The cost is O(L^3).

        If the lowest energy is degenerate, the state is one of the degenerate lowest states, and
        with zero modes it depends on their choice.

        Parameters
        ----------
        H : FermionicHamiltonian
            Hamiltonian.
        parity : int, optional
            Fermion parity of the state (0 = even, 1 = odd). If None, the state is the Bogoliubov
            vacuum. With periodic boundaries pass the parity of the sector, so that the state is
            a state of the spin chain.

        Returns
        -------
        state : GaussianState
            A pure state.

        Examples
        --------
        >>> from freefermions import GaussianState, XYHamiltonian
        >>> H = XYHamiltonian(6, 1.0, 0.0, 1.5, parity=1)
        >>> round(GaussianState.ground(H).parity_expectation, 6)
        1.0
        >>> round(GaussianState.ground(H, parity=1).parity_expectation, 6)
        -1.0
        """
        _check_type("H", H, FermionicHamiltonian)
        _check_parity(parity, or_none=True)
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
        `ground(H)`, which is one of these states. An ε_k below the rounding error of the
        diagonalization, 2L times the machine precision times the largest ε_k, is taken as zero.
        A larger one is not, however small: its mode is mixed for beta ε_k << 1 and empty for
        beta ε_k >> 1.

        Periodic boundaries: the quadratic Hamiltonian of a parity sector describes the spin chain
        only on the states of that parity, while this state contains both parities. The thermal
        state of the periodic spin chain is instead a sum of two terms, one for each parity, each
        projected on its sector: for beta > 0 it is in general not Gaussian, and it is not what
        this method returns.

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
        >>> from freefermions import GaussianState, XYHamiltonian
        >>> H = XYHamiltonian(6, 1.0, 0.0, 0.0, pbc=False)
        >>> round(GaussianState.thermal(H, np.inf).purity(), 6)
        0.5
        >>> round(GaussianState.ground(H).purity(), 6)
        1.0
        """
        _, beta_energies = _thermal_modes(H, beta)
        return cls._new(_covariance_of_modes(H.U, H.V, np.tanh(beta_energies)))

    @classmethod
    def from_correlations(cls, G: np.ndarray, F: np.ndarray) -> "GaussianState":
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
        F : np.ndarray
            Anomalous correlation matrix, `F[i, j] = <c_j c_i>`: L x L, antisymmetric. Not every F
            is compatible with a given G: the singular values of the covariance matrix of the two
            cannot be larger than 1.

        Returns
        -------
        state : GaussianState
            The state.

        Examples
        --------
        Two sites, the first with one fermion and the second empty:

        >>> import numpy as np
        >>> from freefermions import GaussianState
        >>> state = GaussianState.from_correlations(np.diag([1.0, 0.0]), np.zeros((2, 2)))
        >>> state.parity_expectation
        -1.0
        """
        G, F = np.asarray(G, dtype=complex), np.asarray(F, dtype=complex)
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

        The tolerance holds for the singular values of M and not for each element: a matrix rounded
        to 9 decimals can be refused when L is a few hundred.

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
        cls, L: int, pure: bool = True, rng: np.random.Generator | int | None = None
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
        return float(pfaffian(self._covariance).real)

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
        >>> from freefermions import GaussianState, XYHamiltonian
        >>> GaussianState.thermal(XYHamiltonian(3, 1.0, 0.0, 0.5), beta=0).purity()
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
        >>> from freefermions import GaussianState, XYHamiltonian
        >>> state = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 0.5))
        >>> other = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 0.8))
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
        separate sites contain the Jordan-Wigner string of the sites in between.

        Parameters
        ----------
        sel : int, or list or range of int
            Sites to keep, from 0 to L-1, without repetitions.

        Returns
        -------
        state : GaussianState
            State of the sites kept, numbered from 0.

        Examples
        --------
        The block of the sites 2 and 3 of a pure state is mixed, since it is entangled with the
        rest of the chain:

        >>> from freefermions import GaussianState, XYHamiltonian
        >>> state = GaussianState.ground(XYHamiltonian(6, 1.0, 0.0, 0.5))
        >>> state.ptrace([2, 3]).is_pure
        False
        """
        kept = np.array(_site_list("sel", sel, self.L))
        indices = np.stack([2 * kept, 2 * kept + 1], axis=1).ravel()
        return self._new(self._covariance[np.ix_(indices, indices)])

    def evolve(self, H: FermionicHamiltonian, t: float) -> "GaussianState":
        """
        State after the evolution with a constant Hamiltonian for a time t.

            ρ -> exp(-i H t) ρ exp(i H t),    M -> Q M Q^T

        with ħ = 1. Q is the real orthogonal matrix of the propagator exp(-2i h t) on the
        Majorana operators, where h is `H.bdg_matrix`. It is computed from the eigenvectors of H,
        so that there is no time step, and t can be negative. The cost is O(L^3).

        The result is exact up to rounding errors. Those of the phases give M an error of about
        ε |h| t, where ε is the machine precision and |h| the largest energy. Q is orthogonal for
        any phases, so that a pure state stays pure also at long times.

        With periodic boundaries H must be the Hamiltonian of the parity sector of the state.

        Parameters
        ----------
        H : FermionicHamiltonian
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

        >>> from freefermions import GaussianState, XYHamiltonian, expect
        >>> H0 = XYHamiltonian(8, 1.0, 0.0, 2.0, pbc=False)
        >>> H1 = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
        >>> state = GaussianState.ground(H0)
        >>> later = state.evolve(H1, 1.5)
        >>> abs(expect(H1, later) - expect(H1, state)) < 1e-12
        True
        """
        _check_type("H", H, FermionicHamiltonian)
        _check_same_size(self, H)
        t = _real("t", t)
        if not math.isfinite(t):
            raise ValueError(f"t must be finite, got {t}")
        y = _majorana_components(np.vstack([H.U, H.V]))
        z = y * np.exp(-2j * H.energies * t)
        Q = z.real @ y.real.T + z.imag @ y.imag.T  # Re(z y†)
        return self._new(Q @ self._covariance @ Q.T)


def _check_same_size(first: Any, second: Any, names: str = "both arguments") -> None:
    if first.L != second.L:
        raise ValueError(
            f"{names} must have the same number of sites, got {first.L} and {second.L}"
        )
