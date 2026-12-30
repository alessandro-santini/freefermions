"""
Periodic drives: propagator of one period, quasienergies and evolution over many periods.

Floquet computes the propagator of one period of a Hamiltonian H(t + T) = H(t) with the integrator
of sesolve, and diagonalizes it once.
"""

import functools
import math
import operator
from collections.abc import Callable, Iterable
from typing import Any

import numpy as np

from .core import FermionicHamiltonian, PeriodicSpinChain, _parity_name
from .dynamics import (
    _OPTIONS,
    _check_options,
    _expm,
    _generator,
    _prepare_hamiltonian,
    _propagators,
    _with_args,
)
from .states import (
    GaussianState,
    _check_same_size,
    _check_type,
    _definite_parity,
    _hamiltonian_of_parity,
    _integer,
    _read_only,
    _real,
)


class Floquet:
    """
    One period of a periodic drive, H(t + T) = H(t), and its modes.

    The propagator of one period acts on the Majorana operators as a real orthogonal matrix Q:

        M(t0 + n T) = Q^n M(t0) (Q^n)^T

    Its eigenvalues are the pairs exp(∓2i μ_k T), so that one excitation costs 2 μ_k, up to
    multiples of 2π/T. `quasienergies` holds these energies 2 μ_k: they compare with
    `excitation_energies` of a `FermionicHamiltonian`, and not with `energies`. They are folded into
    (-π/T, π/T]. A mode and its hole have opposite quasienergies, and `quasienergies` gives the one
    between 0 and π/T.

    Filled modes: there is no lowest state, since the energies are folded, and the user chooses
    the filled modes with `mode_state(filled)`. In general the state with no filled mode is not the
    ground state of H, not even if H is constant. For a mode at 0 or at π/T, which of the two
    states is called filled is arbitrary. If two modes have equal quasienergies, as k and -k in a
    uniform periodic chain, a state with only one of them filled depends on the choice of the modes.

    Periodic boundaries: if all the terms of H are built with `pbc=True`, `evolve` uses the
    Hamiltonian of the parity of the state, which must be definite. Each of the two sectors has its
    own modes: for the propagator, the quasienergies and `mode_state` give `H1.even` or `H1.odd` in
    place of each term H1, the same parity for all of them. The states are then those with the parity
    of the sector: `evolve` raises an error for the others, and so does `mode_state`, since filling one
    more mode changes the parity.

    H(t) is computed only between t0 and t0 + T: that it is periodic is not checked. To give the same
    H to `sesolve` for several periods, write it as a function of `t % T`. The cost is O(L^3) for each
    step in the period, as in `sesolve`.

    Parameters
    ----------
    H : FermionicHamiltonian, PeriodicSpinChain, list or callable
        The Hamiltonian, in one of the forms of `sesolve`.
    T : float
        Period.
    t0 : float
        Beginning of the period, 0 by default. The modes depend on it, the quasienergies do not.
    jumps : iterable of float
        Times between t0 and t0 + T where H(t) is not continuous, or where a short pulse begins and
        ends, as the points of `tlist` in `sesolve`. A pulse shorter than about 0.002 T that is not
        given here can be skipped without a message. If H is constant between the jumps there is no
        time-step error, and `options={"max_step": T}` avoids the 100 steps of the default. A jump at
        t0 or at t0 + T, between two periods, is not to be given.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function, as in `sesolve`.
    options : dict, optional
        `atol` and `max_step`, as in `sesolve`, for the evolution over one period.

    Attributes
    ----------
    L : int
        Number of sites.
    T, t0 : float
        Period, and beginning of the period.
    propagator : np.ndarray
        The matrix Q, 2L x 2L, in the order (a_0, b_0, a_1, b_1, ...) of
        `GaussianState.covariance`.
    quasienergies : np.ndarray
        The L energies 2 μ_k of one excitation, which compare with `excitation_energies` of a
        `FermionicHamiltonian`: between 0 and π/T, in ascending order.

    Notes
    -----
    `qutip.FloquetBasis(H, T)` describes many-body states. Its `e_quasi` are the 2^L quasienergies
    of the whole system: their differences are sums of the `quasienergies` of this class with the
    signs + and -, folded. Q does not determine their common origin, but only up to π/T. When they
    are all different, its `mode(t)` are the 2^L states given by `mode_state` of a `Floquet` with
    t0 = t.

    Examples
    --------
    An open Ising chain in two alternating steps, first the bonds and then the field. It has a mode
    at 0 and another at π/T, both at the ends of the chain:

    >>> import numpy as np
    >>> from freefermions import Floquet, GaussianState, IsingChain, expect
    >>> bonds = IsingChain(20, 1.4, 0.0, pbc=False)
    >>> field = IsingChain(20, 0.0, 0.7, pbc=False)
    >>> H = [[bonds, lambda t: t < 1.0], [field, lambda t: t >= 1.0]]
    >>> floquet = Floquet(H, 2.0, jumps=[1.0], options={"max_step": 2.0})
    >>> print(np.round(floquet.quasienergies[[0, 1, -2, -1]] / (np.pi / 2.0), 3))
    [0.    0.447 0.661 1.   ]

    The state after 1000 periods:

    >>> state = GaussianState.ground(field)
    >>> later = floquet.evolve(state, 1000)
    >>> later.is_pure
    True

    A choice of the filled modes: those that lower the average of a Hamiltonian, here of `bonds`.
    The averages of the modes add up, so that they can be tried one at a time.

    >>> empty = expect(bonds, floquet.mode_state([]))
    >>> changes = [expect(bonds, floquet.mode_state([k])) - empty for k in range(20)]
    >>> lowest = floquet.mode_state([k for k in range(20) if changes[k] < 0])
    >>> bool(expect(bonds, lowest) <= empty)
    True
    """

    def __init__(
        self,
        H: FermionicHamiltonian
        | PeriodicSpinChain
        | list
        | Callable[..., FermionicHamiltonian | PeriodicSpinChain],
        T: float,
        *,
        t0: float = 0.0,
        jumps: Iterable[float] = (),
        args: dict[str, Any] | None = None,
        options: dict[str, Any] | None = None,
    ):
        self.T, self.t0 = _real("T", T), _real("t0", t0)
        if not 0 < self.T < math.inf:
            raise ValueError(f"the period T must be positive and finite, got {T!r}")
        end = self.t0 + self.T
        if not self.t0 < end < math.inf:
            raise ValueError(f"t0 must be finite, and small enough to resolve T, got {t0!r}")
        inner = sorted({_real("each time in jumps", t) for t in jumps})
        if not all(self.t0 < t < end for t in inner):
            raise ValueError(f"the jumps must be between t0 and t0 + T, got {inner}")
        settings = _check_options(options, {name: _OPTIONS[name] for name in ("atol", "max_step")})

        args = args or {}
        term: Any = _with_args("the function H", H, args)(self.t0) if callable(H) else H
        while isinstance(term, list | tuple) and term:
            term = term[0]
        self.L = int(getattr(term, "L", 1))  # if it is not a Hamiltonian there is an error below
        any_state = GaussianState._new(np.zeros((2 * self.L, 2 * self.L)))
        times = np.array([self.t0, *inner, end])
        self._term = term
        two_sectors = isinstance(term, PeriodicSpinChain)
        # the parities of the states on which it acts, None for a Hamiltonian that acts on both
        self._parities: tuple[int | None, ...] = (
            (0, 1) if two_sectors else (getattr(term, "parity", None),)
        )
        evolutions = {
            parity: _prepare_hamiltonian(
                H, any_state, args, operator.methodcaller("_sector", parity)
            )
            for parity in self._parities
        }

        def period(parity: int | None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            """The propagator, its angles θ_k and its modes."""
            evolution = evolutions[parity]
            if isinstance(evolution, FermionicHamiltonian):
                Q = _expm(self.T * _generator(evolution, any_state))
            else:
                *_, Q = _propagators(evolution, times, settings["atol"], settings["max_step"])
            return _read_only(Q), *_majorana_modes(Q)

        self._period = functools.cache(period)  # with two, when a state of that parity needs it
        if not two_sectors:
            self._period(*self._parities)

    def __getstate__(self) -> dict[str, Any]:  # H can hold functions that cannot be pickled
        periods = {parity: self._period(parity) for parity in self._parities}
        return self.__dict__ | {"_period": periods.__getitem__}

    def _solution(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        if len(self._parities) == 2:
            raise ValueError(
                "each parity sector of a periodic spin chain has its own propagator, quasienergies and "
                "modes: build the Floquet of one sector, with H.even or H.odd in place of each term H"
            )
        return self._period(*self._parities)

    @property
    def propagator(self) -> np.ndarray:
        return self._solution()[0]

    @property
    def quasienergies(self) -> np.ndarray:
        return _read_only(self._solution()[1] / self.T)

    def evolve(self, state: GaussianState, n: int) -> GaussianState:
        """
        State after n periods, at the time t0 + n T, from the state at the time t0.

        It is computed from the eigenvectors of the propagator, in O(L^3) for any n. A pure state
        stays pure for any n. The error grows with n: it is about 1e-15 n if H is constant between
        the `jumps`, and otherwise up to about 2 n times the option `atol`: for many periods give
        a smaller `atol`. Above n of about 1e15 the phases are lost, and the result is a valid state
        with no meaning.

        Parameters
        ----------
        state : GaussianState
            State at the time t0, pure or mixed. For a periodic spin chain it must have a definite
            parity, and the propagator of its sector is computed the first time.
        n : int
            Number of periods. If it is negative the evolution goes back in time.

        Returns
        -------
        state : GaussianState
            The state after n periods.
        """
        _check_type("state", state, GaussianState)
        _check_same_size(state, self, "the state and the drive")
        n = _integer("n", n)
        _, angles, modes = self._period(_hamiltonian_of_parity(state, self._term).parity)
        phases = np.exp(-1j * n * angles)
        Q_n = ((modes * phases) @ modes.conj().T).real
        return GaussianState._new(Q_n @ state.covariance @ Q_n.T, state._parity)

    def mode_state(self, filled: Iterable[int]) -> GaussianState:
        """
        The pure state with some modes filled and all the others empty.

        Every period leaves it unchanged, up to a phase. The cost is O(L^3).

        If H is a sector of a periodic spin chain, a choice of the modes that gives a state of the
        other parity raises an error.

        Parameters
        ----------
        filled : iterable of int
            Indices of the filled modes, in the order of `quasienergies`. It can be empty.

        Returns
        -------
        state : GaussianState
            The state at the times t0 + n T.
        """
        indices = [_integer("each mode in filled", k) for k in filled]
        if any(not 0 <= k < self.L for k in indices):
            raise ValueError(f"the modes must be between 0 and {self.L - 1}, got {indices}")
        if len(set(indices)) < len(indices):
            raise ValueError(f"filled holds repeated modes: {indices}")
        _, _, modes = self._solution()
        polarization = np.ones(self.L)
        polarization[indices] = -1.0
        state = GaussianState._new(((modes * polarization) @ modes.conj().T).imag)
        (parity,) = self._parities
        if parity is not None and _definite_parity(state) != parity:
            raise ValueError(
                f"with the modes {indices} filled the state has {_parity_name(1 - parity)} parity, and "
                f"H is the {_parity_name(parity)} sector of a periodic spin chain: fill one mode more, "
                "or one less"
            )
        return state


# ---------- Eigenvectors in exact particle-hole pairs ----------
def _antisymmetric_modes(X: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Numbers x_k >= 0 and vectors y_k such that X y_k = i x_k y_k, for a real antisymmetric X.

    The y_k and the y*_k are together an orthonormal basis, up to the machine precision, also if
    some x_k vanish or are very small. The eigenvectors of ±x are found orthogonal, but not complex
    conjugate of each other, with an error of the machine precision times |X| / x. Therefore only
    the x larger than |X| / 10 are kept, and the others are computed again in the real space
    orthogonal to them, where the norm of X is smaller.
    """
    basis = np.eye(len(X))
    numbers, modes = [np.empty(0)], [np.empty((len(X), 0), dtype=complex)]
    while basis.shape[1]:
        x, y = np.linalg.eigh(-1j * (basis.T @ X @ basis))
        if x[-1] > 0:
            large = x > 0.1 * x[-1]
            x, y = x[large], y[:, large]
        else:  # X = 0 here: any real orthonormal vectors form the pairs
            x, y = np.zeros(len(x) // 2), np.eye(len(x))[:, ::2] + 1j * np.eye(len(x))[:, 1::2]
            y /= math.sqrt(2)
        numbers.append(x)
        modes.append(basis @ y)
        rest = np.linalg.qr(np.hstack([y.real, y.imag]), mode="complete")[0][:, 2 * len(x) :]
        basis = basis @ rest
    return np.concatenate(numbers), np.hstack(modes)


def _majorana_modes(Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Modes of a real orthogonal matrix Q with determinant 1.

    Returns the angles θ_k between 0 and π, ascending, and as columns the vectors y_k with
    Q y_k = exp(-i θ_k) y_k and |y_k|^2 = 2, orthogonal to each other and to all the y*_k.

    A Cayley transform turns Q into an antisymmetric matrix with the same eigenvectors. The one with
    tan(θ/2) diverges for θ = π, and the one with cot(θ/2) for θ = 0. The space is divided in two at
    a value of cos θ between -1/2 and 1/2, the center of the largest interval without eigenvalues,
    and on each side the numbers of its transform are not larger than sqrt(3).
    """
    cosines, vectors = np.linalg.eigh((Q + Q.T) / 2)  # in equal pairs, for θ and -θ
    inner = cosines[np.abs(cosines) < 0.5]
    edges = np.concatenate([[-0.5], inner, [0.5]])
    widest = np.argmax(np.diff(edges))
    cut = (edges[widest] + edges[widest + 1]) / 2
    angles, modes = [], []
    for near_pi, basis in ((False, vectors[:, cosines > cut]), (True, vectors[:, cosines < cut])):
        block, one = basis.T @ Q @ basis, np.eye(basis.shape[1])
        if near_pi:
            X = np.linalg.solve(block - one, one + block)  # i cot(θ/2)
        else:
            X = np.linalg.solve(one + block, one - block)  # i tan(θ/2)
        x, y = _antisymmetric_modes((X - X.T) / 2)
        angles.append(np.pi - 2 * np.arctan(x) if near_pi else 2 * np.arctan(x))
        modes.append(math.sqrt(2) * basis @ y)
    theta, Y = np.concatenate(angles), np.hstack(modes)
    order = np.argsort(theta)
    return theta[order], Y[:, order]
