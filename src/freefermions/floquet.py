"""
Periodic drives: propagator of one period, quasienergies and evolution over many periods.

Floquet computes the propagator of one period of a Hamiltonian H(t + T) = H(t) with the integrator
of sesolve, and diagonalizes it once.
"""

import math
import operator
from collections.abc import Callable, Iterable
from typing import Any

import numpy as np

from .core import FermionicHamiltonian
from .dynamics import (
    _check_options,
    _expm,
    _generator,
    _own_args,
    _prepare_hamiltonian,
    _propagators,
)
from .states import GaussianState, _check_type, _read_only


class Floquet:
    """
    One period of a periodic drive, H(t + T) = H(t), and its modes.

    The propagator of one period acts on the Majorana operators as a real orthogonal matrix Q, and
    after n periods

        M(t0 + n T) = Q^n M(t0) (Q^n)^T

    The eigenvalues of Q are the pairs exp(∓2i μ_k T): the period acts on the modes as a constant
    Hamiltonian sum_k μ_k (2 n_k - 1), where one excitation costs 2 μ_k. `quasienergies` holds
    2 μ_k, the energy of the excitation, and not μ_k as `energies` of a `FermionicHamiltonian`. It
    is defined only up to multiples of 2π/T, and is folded into (-π/T, π/T]. A mode and its hole
    have opposite quasienergies: of each pair `quasienergies` gives the one between 0 and π/T, so
    that there are L of them.

    Filled modes: after folding there is no lowest state. For a constant H with an excitation
    energy 2 ε between π/T and 2π/T, the mode found here is the hole, with the quasienergy
    2π/T - 2 ε, and it is filled in the ground state. The user chooses the filled modes, with
    `mode_state(filled)`: each of the 2^L choices gives a pure state that every period leaves
    unchanged, up to a phase.

    Modes at 0 and at π/T have the same quasienergy as their holes: which of the two is called
    filled is arbitrary, as for the zero modes of a Hamiltonian, and with several of them the modes
    themselves are not unique.

    The class assumes that H is periodic and does not check it: H(t) is evaluated only between t0
    and t0 + T, so that it is enough to define it there. The matrix Q and the modes depend on t0,
    the time at which each period begins, and the quasienergies do not.

    With periodic boundaries all the terms of H must be the Hamiltonians of the same parity sector.
    The states of the spin chain are those with the parity of the sector, given by
    `parity_expectation`: filling one more mode changes it.

    The cost is O(L^3) for each step in the period, as in `sesolve`, and for one diagonalization.

    Parameters
    ----------
    H : FermionicHamiltonian, list or callable
        The Hamiltonian, in one of the forms of `sesolve`.
    T : float
        Period.
    t0 : float
        Beginning of the period, 0 by default as in QuTiP.
    jumps : iterable of float
        Times between t0 and t0 + T where H(t) is not continuous, or where a short pulse begins and
        ends: they become ends of steps, as the points of `tlist` in `sesolve`. If H is constant
        between them there is no time-step error, and `options={"max_step": T}` avoids the default
        limit of T/100 on the steps, which is not needed: for two pieces and L = 100 the time goes
        from 0.6 s to 0.03 s.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function, as in `sesolve`.
    options : dict, optional
        `atol` and `max_step`, as in `sesolve`, for the evolution over one period. After n periods
        the error of the integrator is up to n times larger.

    Attributes
    ----------
    L : int
        Number of sites.
    T, t0 : float
        Period, and beginning of the period.
    propagator : np.ndarray
        The matrix Q, 2L x 2L, real and orthogonal, in the order (a_0, b_0, a_1, b_1, ...) of
        `GaussianState.covariance`.
    quasienergies : np.ndarray
        The L excitation energies 2 μ_k, folded, between 0 and π/T, in ascending order.

    Notes
    -----
    `qutip.FloquetBasis(H, T)` describes many-body states instead. Its `e_quasi` are the 2^L
    quasienergies of the whole system: their differences are sums of the `quasienergies` of this
    class with the signs + and -, folded. Their common origin is not computed here: Q determines the
    many-body propagator only up to its sign, that is the energies up to π/T. When they are all
    different, its `mode(0)` are the 2^L states given by `mode_state` for t0 = 0. The names are
    different here because the argument of `mode` is a time, and that of `mode_state` is not.

    Examples
    --------
    An open Ising chain in two alternating steps, first the bonds and then the field. In this phase
    it has a mode at 0 and another at π/T, both at the ends of the chain:

    >>> import numpy as np
    >>> from freefermions import Floquet, GaussianState, XYHamiltonian, expect
    >>> bonds = XYHamiltonian(20, 1.4, 0.0, 0.0, pbc=False)
    >>> field = XYHamiltonian(20, 0.0, 0.0, 0.7, pbc=False)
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
        H: FermionicHamiltonian | list | Callable[..., FermionicHamiltonian],
        T: float,
        *,
        t0: float = 0.0,
        jumps: Iterable[float] = (),
        args: dict[str, Any] | None = None,
        options: dict[str, Any] | None = None,
    ):
        self.T, self.t0 = float(T), float(t0)
        if not 0 < self.T < math.inf:
            raise ValueError(f"the period T must be positive and finite, got {T!r}")
        end = self.t0 + self.T
        if not self.t0 < end < math.inf:
            raise ValueError(f"t0 must be finite, and small enough to resolve T, got {t0!r}")
        inner = sorted({float(t) for t in jumps})
        if not all(self.t0 < t < end for t in inner):
            raise ValueError(f"the jumps must be between t0 and t0 + T, got {inner}")
        unused = [name for name in options or {} if name not in ("atol", "max_step")]
        if unused:
            raise ValueError(f"the options are atol and max_step, got {unused}")
        settings = _check_options(options)

        args = args or {}
        term: Any = H(self.t0, **_own_args(H, args)) if callable(H) else H
        while isinstance(term, list | tuple) and term:
            term = term[0]
        self.L = int(getattr(term, "L", 1))  # if it is not a Hamiltonian there is an error below
        any_state = GaussianState._new(np.zeros((2 * self.L, 2 * self.L)))
        evolution = _prepare_hamiltonian(H, any_state, args)
        if isinstance(evolution, FermionicHamiltonian):
            Q = _expm(self.T * _generator(evolution, any_state))
        else:
            times = np.array([self.t0, *inner, end])
            *_, Q = _propagators(evolution, times, settings["atol"], settings["max_step"])
        self.propagator = _read_only(Q)
        self._angles, self._modes = _majorana_modes(Q)
        self.quasienergies = _read_only(self._angles / self.T)

    def evolve(self, state: GaussianState, n: int) -> GaussianState:
        """
        State after n periods, at the time t0 + n T, from the state at the time t0.

        It is computed from the eigenvectors of the propagator, in O(L^3) for any n. A pure state
        stays pure for any n. The errors are those of the propagator of one period times n: about
        1e-15 n if H is constant between the `jumps`, and otherwise up to 2 n times the option
        `atol`.

        Parameters
        ----------
        state : GaussianState
            State at the time t0, pure or mixed.
        n : int
            Number of periods. If it is negative the evolution goes back in time.

        Returns
        -------
        state : GaussianState
            The state after n periods.
        """
        _check_type("state", state, GaussianState)
        if state.L != self.L:
            raise ValueError(f"the number of sites of the state must be {self.L}, got {state.L}")
        phases = np.exp(-1j * operator.index(n) * self._angles)
        Q_n = ((self._modes * phases) @ self._modes.conj().T).real
        return GaussianState._new(Q_n @ state.covariance @ Q_n.T)

    def mode_state(self, filled: Iterable[int]) -> GaussianState:
        """
        The pure state with some modes filled and all the others empty.

        Every period leaves it unchanged, up to a phase. There is no default choice: see the
        description of the class. The cost is O(L^3).

        Parameters
        ----------
        filled : iterable of int
            Indices of the filled modes, in the order of `quasienergies`. It can be empty.

        Returns
        -------
        state : GaussianState
            The state at the times t0 + n T.
        """
        indices = list(filled)
        if any(isinstance(k, bool | np.bool_) for k in indices):
            raise TypeError("filled must hold the indices of the filled modes, not True or False")
        indices = [operator.index(k) for k in indices]
        if any(not 0 <= k < self.L for k in indices):
            raise ValueError(f"the modes must be between 0 and {self.L - 1}, got {indices}")
        if len(set(indices)) < len(indices):
            raise ValueError(f"filled holds repeated modes: {indices}")
        polarization = np.ones(self.L)
        polarization[indices] = -1.0
        return GaussianState._new(((self._modes * polarization) @ self._modes.conj().T).imag)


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
