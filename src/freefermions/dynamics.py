"""
Time evolution for free fermion systems.

This module provides tools for quantum quench dynamics in free fermion systems.
The time evolution of correlation functions can be computed exactly using the
Bogoliubov transformation.

For a sudden quench from H0 to H1:
|psi(t)> = exp(-i H1 t) |psi_0>

where |psi_0> is the ground state of H0.

The function sesolve evolves any Gaussian state, pure or mixed, with a Hamiltonian that may depend
on time. The function mesolve adds the losses and gains of an open system, described by jump
operators that are linear in the fermions, and steadystate gives the state reached at long times.
"""

import functools
import inspect
import math
import numbers
import operator
import warnings
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from typing import Any, NamedTuple

import numpy as np
from tqdm import tqdm

from .core import FermionicHamiltonian
from .correlators import CorrelationFunctions, expect
from .states import (
    _INPUT_TOLERANCE,
    GaussianState,
    _check_same_size,
    _check_type,
    _majorana_components,
)


class SuddenQuench:
    """
    Handle sudden quench dynamics from H0 to H1.

    The system starts in the ground state of H0 and evolves under H1.
    The time-evolved correlation functions are computed exactly.

    Attributes
    ----------
    H0 : FermionicHamiltonian
        Initial Hamiltonian.
    H1 : FermionicHamiltonian
        Final (post-quench) Hamiltonian.
    L : int
        System size.
    correlations : CorrelationFunctions
        Current correlation functions.
    current_time : float
        Current evolution time.
    """

    def __init__(
        self, H0: FermionicHamiltonian, H1: FermionicHamiltonian, parity: int | None = None
    ):
        """
        Parameters
        ----------
        H0 : FermionicHamiltonian
            Initial Hamiltonian (defines initial state).
        H1 : FermionicHamiltonian
            Final Hamiltonian (governs time evolution).
        parity : int, optional
            Fermion parity of the initial state: the lowest state of H0 with
            that parity. If None, it is the Bogoliubov vacuum of H0.
        """
        assert H0.L == H1.L, "Hamiltonians must have the same system size"

        self.H0 = H0
        self.H1 = H1
        self.L = H0.L

        # Full BdG eigendata of H1 for time evolution
        self._eigvals1 = H1.bdg_eigenvalues  # all 2L eigenvalues
        self._eigvecs1 = H1.bdg_eigenvectors  # 2L x 2L

        # Initial Bogoliubov amplitudes (U; V) of the initial state
        self._amplitudes0 = np.vstack(H0.bogoliubov_matrices(parity)).astype(complex)

        # Set to t=0 state
        self.evolve_to(0.0)

    def set_post_quench_hamiltonian(self, H1: FermionicHamiltonian) -> None:
        """
        Change the post-quench Hamiltonian.

        Useful for studying response to different final Hamiltonians
        starting from the same initial state.

        Parameters
        ----------
        H1 : FermionicHamiltonian
            New final Hamiltonian.
        """
        assert H1.L == self.L, "New Hamiltonian must have same system size"

        self.H1 = H1
        self._eigvals1 = H1.bdg_eigenvalues
        self._eigvecs1 = H1.bdg_eigenvectors

    def evolve_to(self, t: float) -> CorrelationFunctions:
        """
        Set the state to time t after the quench and return its correlations.

        The time t is absolute (measured from the quench), not an increment:
        the state at any time is obtained directly, without stepping. The
        Bogoliubov amplitudes (U; V) evolve as

            amplitudes(t) = R1 exp(-2i diag(E1) t) R1† amplitudes(0)

        where R1 and E1 are the eigenvectors and eigenvalues of the BdG matrix
        of H1.

        Parameters
        ----------
        t : float
            Time since the quench.

        Returns
        -------
        correlations : CorrelationFunctions
            Correlation functions at time t (a new object on every call).
        """
        self.current_time = t

        # The factor of 2 comes from the BdG doubling
        phases = np.exp(-1j * 2.0 * self._eigvals1 * t)
        amplitudes_t = self._eigvecs1 @ (
            phases[:, None] * (self._eigvecs1.conj().T @ self._amplitudes0)
        )

        U_t = amplitudes_t[: self.L, :]
        V_t = amplitudes_t[self.L :, :]
        self.correlations = CorrelationFunctions.from_bogoliubov(U_t, V_t)
        return self.correlations

    def energy(self, H: FermionicHamiltonian | None = None) -> float:
        """
        Compute energy expectation value at current time.

        Parameters
        ----------
        H : FermionicHamiltonian, optional
            Hamiltonian to compute energy with. Default is H1.

        Returns
        -------
        E : float
            Energy expectation value.
        """
        if H is None:
            H = self.H1
        return self.correlations.energy(H)

    def time_series(
        self, times: np.ndarray, observables: list[str] | None = None, progress: bool = True
    ) -> dict:
        """
        Compute time series of observables.

        Parameters
        ----------
        times : np.ndarray
            Array of times to compute observables at.
        observables : list of str, optional
            List of observables to compute. Options:

            - 'energy': Energy `<H1>`
            - 'occupation': Site occupation `<n_i>`
            - 'entropy': Entanglement entropy profile
            - 'mz': Magnetization `<sigma^z_i>`
            - 'xx': Longitudinal correlation matrix `<sigma^x_i sigma^x_j>` (shape: n_times x L x L)

            Default is ['energy', 'occupation'].
        progress : bool, optional
            Whether to show a progress bar. Default is True.

        Returns
        -------
        results : dict
            Dictionary with observable names as keys and time series as values.
            Each value has shape (len(times), ...) where ... depends on the observable.
        """
        if observables is None:
            observables = ["energy", "occupation"]

        results: dict[str, Any] = {obs: [] for obs in observables}
        results["times"] = times

        for t in tqdm(times, desc="time evolution", disable=not progress):
            self.evolve_to(t)

            if "energy" in observables:
                results["energy"].append(self.energy())

            if "occupation" in observables:
                results["occupation"].append(np.diag(self.correlations.G).real.copy())

            if "entropy" in observables:
                results["entropy"].append(self.correlations.entanglement_entropy_profile())

            if "mz" in observables:
                results["mz"].append(self.correlations.magnetization_z())

            if "xx" in observables:
                results["xx"].append(self.correlations.xx_correlator_matrix())

        # Convert lists to arrays
        for key in results:
            if key != "times":
                results[key] = np.array(results[key])

        return results


class RampEvolution:
    """
    Evolution under a Hamiltonian ramped from H0 to H1 over a time T.

    The Hamiltonian is H(t) = (1 - s) H0 + s H1 with s going from 0 to 1.
    For large T the ramp is adiabatic and can be used to prepare ground
    states; for short T it interpolates towards a sudden quench.
    """

    def __init__(
        self,
        H0: FermionicHamiltonian,
        H1: FermionicHamiltonian,
        total_time: float,
        schedule: str = "linear",
        parity: int | None = None,
    ):
        """
        Parameters
        ----------
        H0 : FermionicHamiltonian
            Initial Hamiltonian at t=0. The state starts in its ground state.
        H1 : FermionicHamiltonian
            Final Hamiltonian at t=T.
        total_time : float
            Total ramp time T.
        schedule : str
            Interpolation schedule: 'linear' or 'cosine'.
        parity : int, optional
            Fermion parity of the initial state: the lowest state of H0 with
            that parity. If None, it is the Bogoliubov vacuum of H0.
        """
        assert H0.L == H1.L

        self.H0 = H0
        self.H1 = H1
        self.total_time = total_time
        self.schedule = schedule
        self.L = H0.L

        # Bogoliubov amplitudes (U; V) of the current state
        self._amplitudes = np.vstack(H0.bogoliubov_matrices(parity)).astype(complex)

        self.current_time = 0.0
        self._update_correlations()

    def _schedule_value(self, t: float) -> float:
        """Get the interpolation parameter s(t) in [0, 1]."""
        s = t / self.total_time
        s = np.clip(s, 0, 1)

        if self.schedule == "linear":
            return s
        elif self.schedule == "cosine":
            return (1 - np.cos(np.pi * s)) / 2
        else:
            raise ValueError(f"Unknown schedule: {self.schedule}")

    def _hamiltonian_at(self, t: float) -> FermionicHamiltonian:
        """Get interpolated Hamiltonian at time t."""
        s = self._schedule_value(t)
        A = (1 - s) * self.H0.A + s * self.H1.A
        B = (1 - s) * self.H0.B + s * self.H1.B
        return FermionicHamiltonian(A, B)

    def _update_correlations(self):
        """Update correlation functions from current state."""
        self.correlations = CorrelationFunctions.from_bogoliubov(
            self._amplitudes[: self.L, :], self._amplitudes[self.L :, :]
        )

    def evolve(self, dt: float, num_steps: int = 1) -> CorrelationFunctions:
        """
        Advance the state by num_steps steps of length dt (incremental).

        Each step evolves under the Hamiltonian at the midpoint of the step.

        Parameters
        ----------
        dt : float
            Time step.
        num_steps : int
            Number of steps to take.

        Returns
        -------
        correlations : CorrelationFunctions
            Correlation functions after evolution.
        """
        for _ in range(num_steps):
            # Get Hamiltonian at midpoint
            t_mid = self.current_time + dt / 2
            H_mid = self._hamiltonian_at(t_mid)

            # Evolve by dt under H(t_mid)
            phases = np.exp(-1j * 2.0 * H_mid.bdg_eigenvalues * dt)
            self._amplitudes = H_mid.bdg_eigenvectors @ (
                phases[:, None] * (H_mid.bdg_eigenvectors.conj().T @ self._amplitudes)
            )

            self.current_time += dt

        self._update_correlations()
        return self.correlations


@dataclass
class Result:
    """
    Result of `sesolve` and `mesolve`, with the names of QuTiP.

    Attributes
    ----------
    times : np.ndarray
        The times in `tlist`.
    states : list of GaussianState
        The state at each time, or an empty list if the states are not stored.
    final_state : GaussianState or None
        The state at the last time, or None if it is not stored.
    e_data : dict
        The values of each item of `e_ops`, one for each time. The keys are those of `e_ops` if it
        is a dict, and the positions 0, 1, ... otherwise.
    expect : list of np.ndarray
        The same values as arrays, in the order of `e_ops`. The first index is the time.
    """

    times: np.ndarray
    states: list[GaussianState]
    final_state: GaussianState | None
    e_data: dict[Any, list]

    @property
    def expect(self) -> list[np.ndarray]:
        return [np.array(values) for values in self.e_data.values()]


def sesolve(
    H: FermionicHamiltonian | list | Callable[..., FermionicHamiltonian],
    state0: GaussianState,
    tlist: Any,
    *,
    e_ops: Any = None,
    args: dict[str, Any] | None = None,
    options: dict[str, Any] | None = None,
) -> Result:
    """
    Evolution of a Gaussian state, pure or mixed, with a Hamiltonian that may depend on time.

    The interface is that of `qutip.sesolve`. The state obeys i dρ/dt = [H(t), ρ] with ħ = 1, and
    its covariance matrix evolves as

        M(t) = Q(t) M Q(t)^T,    dQ/dt = N(t) Q,    N(t) = 2 D† (-2i h(t)) D

    where h is the BdG matrix, (c, c†) = D γ, and Q is real and orthogonal.

    - If H does not depend on time, every state is computed directly from the initial one with
      `GaussianState.evolve`, exactly. The cost is O(L^3) for each time in `tlist`.
    - If H depends on time, Q is a product of steps of a fourth-order Magnus integrator. The length
      of the steps is chosen from their estimated error (see `atol`). Q stays orthogonal within the
      rounding errors for any number of steps, so that a pure state stays pure. The cost is O(L^3)
      for each step. There is at least one step between two times of `tlist` and, with the default
      `max_step`, at least 100 in all.

    Discontinuities of H(t) should be points of `tlist`. Where H is constant the result has no
    time-step error, so that a protocol made of constant pieces is then exact. A discontinuity
    elsewhere is found by the step control, with many short steps.

    Short pulses: in a step dt, H is evaluated at points that are at most 0.21 dt apart. A pulse
    that is shorter than this and falls between two of them is skipped, without a message. With the
    default `max_step` this can happen to pulses shorter than 0.0021 of the time between the first
    and the last point of `tlist`. For them, put the beginning and the end of the pulse in `tlist`,
    or set `max_step` to the length of the pulse or less.

    With periodic boundaries all the terms of H must be the Hamiltonians of the parity sector of
    the state.

    Parameters
    ----------
    H : FermionicHamiltonian, list or callable
        The Hamiltonian, in one of these forms:

        - a `FermionicHamiltonian`, constant in time;
        - a list of terms, each of them a constant `FermionicHamiltonian` or a pair `[H1, f1]`,
          where the coefficient `f1(t, **args)` returns a real number:
          `[H0, [H1, f1], [H2, f2]]` or `[[H0, f0], [H1, f1]]`;
        - a function `H(t, **args)` that returns a `FermionicHamiltonian`. A list is faster. A
          `FermionicHamiltonian` is diagonalized when it is built, which is not needed here: in
          the function build it with `FermionicHamiltonian(A, B, auto_diagonalize=False)`.
    state0 : GaussianState
        State at the time `tlist[0]`.
    tlist : array_like
        Times of the results, finite and strictly increasing.
    e_ops : FermionicHamiltonian, callable, or list or dict of them, optional
        Quantities to compute at each time. A `FermionicHamiltonian` is any quadratic observable,
        computed with `expect`. A function `f(t, state)` can return a number or an array.
        A `FermionicHamiltonian` has no constant term, and it gives an occupation n_i only up to
        1/2: see the last example.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function. As in QuTiP, each
        function receives only those in its signature, or all of them if it has `**kwargs`.
    options : dict, optional
        - `atol`: bound on the estimated error of Q at the last time, in the Frobenius norm, 1e-8
          by default. The elements of M have an error of at most twice this value, if the estimate
          is right, plus the rounding errors. It is a budget for the whole evolution, much
          stricter than the option of the same name in QuTiP, which is for one step. For a
          linear ramp of an Ising chain with L = 100 and T = 10 the default gives an error of M of
          4e-11 in 654 steps, and 1e-4 an error of 7e-8 in 101 steps.
        - `max_step`: longest step, by default 1/100 of the time between the first and the last
          point of `tlist`. It has no effect if H does not depend on time.
        - `store_states`: whether to store the states. By default they are stored only without
          `e_ops`.
        - `store_final_state`: whether to store the last state also if the states are not stored,
          False by default.
        - `progress_bar`: "tqdm" or True for a progress bar, "" or False for none (default).

    Returns
    -------
    result : Result
        Object with `times`, `states`, `final_state`, `expect` and `e_data`.

    Examples
    --------
    Sudden quench: the ground state of one Hamiltonian evolves with another one. The energy is
    conserved.

    >>> import numpy as np
    >>> from freefermions import FermionicHamiltonian, GaussianState, XYHamiltonian
    >>> from freefermions.dynamics import sesolve
    >>> H0 = XYHamiltonian(8, 1.0, 0.0, 2.0, pbc=False)
    >>> H1 = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> tlist = np.linspace(0.0, 4.0, 5)
    >>> result = sesolve(H1, GaussianState.ground(H0), tlist, e_ops=[H1])
    >>> bool(np.ptp(result.expect[0]) < 1e-12)
    True

    Ramp: from H0 to H2 in a time T. The slower the ramp, the closer the final energy to that of
    the ground state of H2.

    >>> H2 = XYHamiltonian(8, 1.0, 0.0, 1.5, pbc=False)
    >>> def excess_energy(T):
    ...     H = [[H0, lambda t: 1 - t / T], [H2, lambda t: t / T]]
    ...     result = sesolve(H, GaussianState.ground(H0), [0.0, T], e_ops=[H2])
    ...     return result.expect[0][-1] - H2.ground_state_energy()
    >>> print(f"{excess_energy(1.0):.1e} {excess_energy(10.0):.1e}")
    6.8e-03 9.6e-05

    The occupation of the site 2 during a quench. With A_22 = 1/2 the observable is n_2 - 1/2, and
    1/2 must be added. A function gives n_2 directly:

    >>> A = np.zeros((8, 8))
    >>> A[2, 2] = 0.5
    >>> n_2 = FermionicHamiltonian(A, np.zeros((8, 8)))
    >>> e_ops = {"shifted": n_2, "n_2": lambda t, state: state.G[2, 2].real}
    >>> result = sesolve(H1, GaussianState.ground(H0), tlist, e_ops=e_ops)
    >>> shifted, occupation = result.expect
    >>> bool(np.allclose(shifted + 0.5, occupation))
    True
    """
    return _solve("sesolve", H, state0, tlist, [], e_ops, args, options)


def mesolve(
    H: FermionicHamiltonian | list | Callable[..., FermionicHamiltonian],
    state0: GaussianState,
    tlist: Any,
    c_ops: list | None = None,
    *,
    e_ops: Any = None,
    args: dict[str, Any] | None = None,
    options: dict[str, Any] | None = None,
) -> Result:
    """
    Evolution of a Gaussian state in an open system, with loss and gain of fermions.

    The interface is that of `qutip.mesolve`. The state obeys the Lindblad equation, with ħ = 1,

        dρ/dt = -i [H(t), ρ] + sum_k (L_k ρ L_k† - {L_k† L_k, ρ} / 2)
        L_k = sum_j (u_kj c_j + v_kj c†_j)

    The jump operators L_k are linear in the fermions and constant in time: the state then stays
    Gaussian. With L_k = sum_m l_km γ_m and J = sum_k l_k l_k†, its covariance matrix evolves as

        dM/dt = X M + M X^T - 4 Im J,    X = N(t) - 2 Re J

    where N(t) is the generator of `sesolve`.

    - If H does not depend on time, every state is computed directly from the initial one, without
      a time step. The cost is O(L^3) for each time in `tlist`, with a factor that grows as the
      logarithm of |X| t.
    - If H depends on time, the steps are those of `sesolve`, of fourth order. Each step is the
      exact evolution of an open system, so that the singular values of M do not exceed 1. If the
      rates are much larger than the couplings, the steps become as short as the inverse of the
      rates, and a larger `atol` saves many of them.

    The result is exact up to the time-step error and to the rounding errors. Those of a single
    evolution are about 1e-15 |X| t in the modes that the jump operators do not damp, where |X| is
    the largest singular value of X. In the others they do not grow with t: see `steadystate`.

    Dephasing, L_k = n_j, does not keep the state Gaussian and is not supported. Neither is the
    decay of a spin, except at the ends of an open chain: see `spin_decay`.

    Periodic boundaries: each jump changes the parity, and the Hamiltonian of a periodic spin chain
    depends on the parity. Here H stays the same after a jump: the result is that of a ring of
    fermions with a fixed boundary condition, periodic or antiperiodic, and not that of the
    periodic spin chain, whose state does not stay Gaussian. For spin chains use open boundaries.

    Parameters
    ----------
    H : FermionicHamiltonian, list or callable
        The Hamiltonian, constant or not, in one of the forms that `sesolve` accepts.
    state0 : GaussianState
        State at the time `tlist[0]`, pure or mixed.
    tlist : array_like
        Times of the results, finite and strictly increasing. Discontinuities of H(t) should be
        points of `tlist`, as in `sesolve`.
    c_ops : list, optional
        The jump operators. Each item is a pair `(u, v)` of vectors of length L, real or complex,
        with the rate included as a factor sqrt(rate), or a `spin_decay`. `fermion_loss` and
        `fermion_gain` return lists of pairs, which can be added. Without jump operators the
        function calls `sesolve`.
    e_ops : FermionicHamiltonian, callable, or list or dict of them, optional
        Quantities to compute at each time, as in `sesolve`.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function.
    options : dict, optional
        The options of `sesolve`. `atol` is the bound on the estimated error of the pair (Q, M_0)
        with M(t) = Q M Q^T + M_0, in the Frobenius norm. The elements of M(t) have an error of at
        most sqrt(5) times this value, if the estimate is right, plus the rounding errors.

    Returns
    -------
    result : Result
        Object with `times`, `states`, `final_state`, `expect` and `e_data`.

    Examples
    --------
    A chain with loss and gain of fermions on all the sites. For any H with B = 0 the density
    relaxes to gain / (loss + gain):

    >>> import numpy as np
    >>> from freefermions import GaussianState, XYHamiltonian
    >>> from freefermions.dynamics import fermion_gain, fermion_loss, mesolve
    >>> H = XYHamiltonian(8, 1.0, 1.0, 0.5, pbc=False)
    >>> c_ops = fermion_loss([0.3] * 8) + fermion_gain([0.1] * 8)
    >>> density = lambda t, state: np.trace(state.G).real / 8
    >>> result = mesolve(H, GaussianState.ground(H), [0.0, 1.0, 50.0], c_ops, e_ops=density)
    >>> [round(float(n), 4) for n in result.expect[0]]
    [0.375, 0.3338, 0.25]
    """
    if c_ops is None:
        c_ops = []
    return _solve("mesolve", H, state0, tlist, c_ops, e_ops, args, options)


def steadystate(H: FermionicHamiltonian, c_ops: list) -> GaussianState:
    """
    Steady state of an open system, the state that `mesolve` reaches at long times.

    The interface is that of `qutip.steadystate`. With the X and J of `mesolve`, the covariance
    matrix is the solution of

        X M + M X^T = 4 Im J

    It is unique, and every Gaussian state relaxes to it, if all the eigenvalues of X have a
    negative real part. Otherwise some modes are not damped, the state at long times depends on the
    initial one, and the function raises an error. An example is a uniform chain with losses only
    on its middle site, where half of the modes vanish. An eigenvalue is taken as undamped if its
    real part is above -2L ε |X|, where ε is the machine precision and |X| the largest singular
    value of X: this is the rounding error of the eigenvalues.

    M is computed as the limit of the evolution from M = 0, doubling the time until the state no
    longer changes. The cost is O(L^3), times the logarithm of |X| / r, where r is the smallest
    decay rate, the distance of the eigenvalues of X from the imaginary axis. The error is of the
    order of 1e-16 |X| / r, or smaller, and a warning says when it can be larger than 1e-8. With
    loss and gain only at the ends of a uniform chain r decreases as L^-3, and for L = 200 the
    error is about 1e-11.

    With periodic boundaries the result is that of a ring of fermions, not of spins, as in
    `mesolve`.

    Parameters
    ----------
    H : FermionicHamiltonian
        The Hamiltonian, constant in time.
    c_ops : list
        The jump operators, as in `mesolve`.

    Returns
    -------
    state : GaussianState
        The steady state.

    Examples
    --------
    Fermions enter at one end of a chain and leave at the other, with the same rate. In the
    steady state the density is 1/2 on all the sites but the two at the ends:

    >>> import numpy as np
    >>> from freefermions import XYHamiltonian
    >>> from freefermions.dynamics import fermion_gain, fermion_loss, steadystate
    >>> L = 20
    >>> H = XYHamiltonian(L, 0.5, 0.5, 0.0, pbc=False)
    >>> ends = np.eye(L)[[0, -1]]
    >>> state = steadystate(H, fermion_gain(ends[0]) + fermion_loss(ends[1]))
    >>> density = np.diag(state.G).real
    >>> [round(float(density[j]), 4) for j in (0, 1, 10, 18, 19)]
    [0.6, 0.5, 0.5, 0.5, 0.4]

    The current from j to j+1 is here -2 Im G[j, j+1], and it is the same on all the bonds. At
    the last site it is equal to the loss, 0.4:

    >>> current = -2 * np.diag(state.G, 1).imag
    >>> print(f"{current.min():.4f} {current.max():.4f}")
    0.4000 0.4000
    """
    _check_type("H", H, FermionicHamiltonian)
    L = H.L
    jumps = _jump_matrix(c_ops, L)
    N = _check_open_chain(c_ops, _generator(H, H))
    X = N - 2 * jumps.real
    norm = np.linalg.norm(X, 2)
    slowest = -np.linalg.eigvals(X).real.max()
    eps = np.finfo(float).eps
    not_unique = ValueError(
        "the steady state is not unique: at least one eigenvalue of the matrix X has a real part "
        "that vanishes within the rounding errors, so that some modes keep the memory of the "
        "initial state. Use mesolve to evolve a given state"
    )
    if slowest <= 2 * L * eps * norm:
        raise not_unique
    if eps * norm / slowest > _INPUT_TOLERANCE:
        warnings.warn(
            f"the slowest mode decays with the rate {slowest:.1e}, and the rounding errors of the "
            f"steady state can be as large as {eps * norm / slowest:.0e}",
            stacklevel=2,
        )
    propagator = _open_propagator(N, jumps, 1 / norm)
    for _ in range(64):  # 56 are enough at the threshold
        # the next change of M0 is at most |Q|^2
        if np.linalg.norm(propagator[:, : 2 * L]) < 1e-8:
            break
        propagator = _join(propagator, propagator)
    else:
        raise not_unique
    # with slow modes the rounding errors can bring the singular values above 1
    U, singular_values, Vh = np.linalg.svd(propagator[:, 2 * L :])
    return GaussianState._new((U * np.minimum(singular_values, 1)) @ Vh)


class _SpinDecay(NamedTuple):
    site: int
    rate: float


def fermion_loss(rates: Any) -> list[tuple[np.ndarray, np.ndarray]]:
    """
    Jump operators sqrt(rates[j]) c_j, which remove a fermion from the site j, for `mesolve`.

    Alone, they reduce the density on the site j as d<n_j>/dt = -rates[j] <n_j>.

    The operator c_j contains the Jordan-Wigner string of the sites before j: the loss of a fermion
    is not the decay of a spin, except at the ends of an open chain (see `spin_decay`).

    Parameters
    ----------
    rates : array_like
        One rate for each site of the chain, not negative. A rate can be zero.

    Returns
    -------
    c_ops : list
        One pair of vectors `(u, v)` for each site.

    Examples
    --------
    >>> from freefermions.dynamics import fermion_gain, fermion_loss
    >>> c_ops = fermion_loss([0.1, 0.0, 0.0]) + fermion_gain([0.0, 0.0, 0.2])
    >>> len(c_ops)
    6
    """
    u = np.diag(np.sqrt(_check_rates("rates", rates, 1)))
    return [(row, np.zeros(len(u))) for row in u]


def fermion_gain(rates: Any) -> list[tuple[np.ndarray, np.ndarray]]:
    """
    Jump operators sqrt(rates[j]) c†_j, which add a fermion on the site j, for `mesolve`.

    Alone, they increase the density on the site j as d<n_j>/dt = rates[j] (1 - <n_j>).

    Parameters
    ----------
    rates : array_like
        One rate for each site of the chain, not negative. A rate can be zero.

    Returns
    -------
    c_ops : list
        One pair of vectors `(u, v)` for each site.

    Examples
    --------
    >>> from freefermions.dynamics import fermion_gain
    >>> u, v = fermion_gain([0.0, 0.25])[1]
    >>> v.tolist()
    [0.0, 0.5]
    """
    return [(v, u) for u, v in fermion_loss(rates)]


def spin_decay(site: int, rate: float) -> _SpinDecay:
    """
    Jump operator sqrt(rate) σ^+_site: the decay of a spin from down to up, for `mesolve`.

    A spin down is a fermion, and σ^+_j = K_j c_j, where K_j is the Jordan-Wigner string. `mesolve`
    and `steadystate` accept this operator only on the two end sites of an open chain. There it is
    the same as `fermion_loss`: on the first site there is no string, and on the last one the
    string is, up to a sign, the parity, which commutes with a Gaussian state. On the other sites
    the state does not stay Gaussian. With periodic boundaries a decay changes the parity and with
    it the Hamiltonian: a Hamiltonian that couples the two end sites is refused, except for L = 2,
    where they are neighbours also in the open chain.

    Parameters
    ----------
    site : int
        The site, 0 or L-1.
    rate : float
        The rate, not negative.

    Returns
    -------
    c_op : object
        One item of the list `c_ops`.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian
    >>> from freefermions.dynamics import mesolve, spin_decay
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> result = mesolve(H, GaussianState.ground(H), [0.0, 1.0], [spin_decay(0, 0.2)])
    >>> result.final_state.is_pure
    False
    """
    site = operator.index(site)
    if site < 0:
        raise ValueError(f"the site cannot be negative, got {site}")
    return _SpinDecay(site, float(_check_rates("rate", rate, 0)))


def _solve(
    name: str,
    H: Any,
    state0: GaussianState,
    tlist: Any,
    c_ops: list,
    e_ops: Any,
    args: dict[str, Any] | None,
    options: dict[str, Any] | None,
) -> Result:
    """The evolution with sesolve, and with mesolve if some jump operator is not zero."""
    _check_type("state0", state0, GaussianState)
    times = _check_times(tlist)
    observables = _observables(e_ops, state0)
    settings = _check_options(options)
    jumps = _jump_matrix(c_ops, state0.L)
    evolution = _prepare_hamiltonian(H, state0, args or {})

    M = state0.covariance
    states: Iterator[GaussianState]
    if not jumps.any():
        if isinstance(evolution, FermionicHamiltonian):
            constant = evolution
            states = (state0.evolve(constant, t - times[0]) for t in times[1:])
        else:
            propagators = _propagators(evolution, times, settings["atol"], settings["max_step"])
            states = (GaussianState._new(Q @ M @ Q.T) for Q in propagators)
    else:
        if isinstance(evolution, FermionicHamiltonian):
            N = _check_open_chain(c_ops, _generator(evolution, state0))
            propagators = (_open_propagator(N, jumps, t - times[0]) for t in times[1:])
        else:
            generator = evolution
            propagators = _propagators(
                lambda t: _check_open_chain(c_ops, generator(t)),
                times,
                settings["atol"],
                settings["max_step"],
                jumps,
            )
        pairs = (np.hsplit(propagator, 2) for propagator in propagators)
        states = (GaussianState._new(Q @ M @ Q.T + M0) for Q, M0 in pairs)

    store_states = settings["store_states"]
    if store_states is None:
        store_states = not observables
    result = Result(times, [], None, {key: [] for key in observables})
    state = state0
    hide_bar = not settings["progress_bar"]
    for n in tqdm(range(len(times)), desc=name, disable=hide_bar):
        if n > 0:
            state = next(states)
        for key, f in observables.items():
            result.e_data[key].append(f(float(times[n]), state))
        if store_states:
            result.states.append(state)
    if store_states or settings["store_final_state"]:
        result.final_state = state
    return result


# ---------- Arguments of the solvers ----------
_OPTIONS: dict[str, Any] = {
    "atol": 1e-8,
    "max_step": None,  # 1/100 of the whole interval
    "store_states": None,
    "store_final_state": False,
    "progress_bar": "",
}


def _check_options(options: dict[str, Any] | None) -> dict[str, Any]:
    """The options, with the default values of those that are not given."""
    options = options or {}
    settings = _OPTIONS | options
    unknown = [name for name in options if name not in _OPTIONS]
    if unknown:
        raise ValueError(f"unknown options {unknown}, the options are {list(_OPTIONS)}")
    for name in ("atol", "max_step"):
        value = options.get(name, 1.0)
        if not isinstance(value, numbers.Real) or not float(value) > 0:
            raise ValueError(f"the option {name} must be a positive number, got {value!r}")
    if settings["progress_bar"] not in ("tqdm", "", True, False):
        raise ValueError(
            'the option progress_bar must be "tqdm" or True for a bar, "" or False for none, '
            f"got {settings['progress_bar']!r}"
        )
    return settings


def _check_times(tlist: Any) -> np.ndarray:
    times = np.array(tlist)
    if times.ndim != 1 or times.size == 0 or times.dtype.kind not in "iuf":
        raise ValueError("tlist must be a list of real numbers, with at least one")
    times = times.astype(float)
    if not np.isfinite(times).all():
        raise ValueError("the times in tlist must be finite")
    if np.any(np.diff(times) <= 0):
        raise ValueError("the times in tlist must be strictly increasing")
    return times


def _observables(e_ops: Any, state0: GaussianState) -> dict[Any, Callable]:
    """The items of e_ops as functions f(t, state), with their keys in the result."""
    if e_ops is None:
        e_ops = {}
    elif isinstance(e_ops, list | tuple):
        e_ops = dict(enumerate(e_ops))
    elif not isinstance(e_ops, dict):
        e_ops = {0: e_ops}
    observables: dict[Any, Callable] = {}
    for key, item in e_ops.items():
        if isinstance(item, FermionicHamiltonian):
            _check_same_size(state0, item)
            observables[key] = functools.partial(lambda oper, t, state: expect(oper, state), item)
        elif callable(item):
            observables[key] = item
        else:
            raise TypeError(
                "each item of e_ops must be a FermionicHamiltonian or a function f(t, state), "
                f"got {type(item).__name__}"
            )
    return observables


def _generator(H: FermionicHamiltonian, state0: GaussianState | FermionicHamiltonian) -> np.ndarray:
    """N = 2 D† (-2i h) D, real and antisymmetric, such that dM/dt = N M - M N."""
    _check_type("every term of H, as H0 or [H1, f1],", H, FermionicHamiltonian)
    _check_same_size(state0, H)
    if not np.isfinite(H.bdg_matrix).all():
        raise ValueError("the matrices of H must be finite")
    N = _majorana_components(_majorana_components(H.bdg_matrix).conj().T).imag
    return (N - N.T) / 2


def _own_args(f: Callable, args: dict[str, Any]) -> dict[str, Any]:
    """The items of args that f(t, ...) accepts: those in its signature, or all with **kwargs."""
    try:
        parameters = list(inspect.signature(f).parameters.values())[1:]
    except ValueError:  # some compiled functions have no signature
        return {}
    if any(parameter.kind == parameter.VAR_KEYWORD for parameter in parameters):
        return args
    names = {parameter.name for parameter in parameters}
    return {name: value for name, value in args.items() if name in names}


def _check_rates(name: str, rates: Any, ndim: int) -> np.ndarray:
    array = np.asarray(rates)
    if array.ndim != ndim or array.size == 0 or array.dtype.kind not in "iuf":
        kind = "a list of real numbers, one rate for each site" if ndim else "a real number"
        raise ValueError(f"{name} must be {kind}, got {rates!r}")
    if not np.isfinite(array).all() or (array < 0).any():
        raise ValueError(f"{name} must be finite and not negative, got {rates!r}")
    return array.astype(float)


def _jump_matrix(c_ops: Any, L: int) -> np.ndarray:
    """
    The matrix sum_k l_k l_k†, Hermitian, where L_k = sum_m l_km γ_m are the jump operators.

    From c_j = (a_j + i b_j) / 2 the operator (u, v) has the components (u_j + v_j) / 2 on a_j and
    i (u_j - v_j) / 2 on b_j.
    """
    if not isinstance(c_ops, list | tuple):
        raise TypeError(f"c_ops must be a list of jump operators, got {type(c_ops).__name__}")
    vectors = np.zeros((len(c_ops), 2 * L), dtype=complex)
    for vector, item in zip(vectors, c_ops, strict=True):
        if isinstance(item, _SpinDecay):
            if item.site not in (0, L - 1):
                if item.site >= L:
                    raise ValueError(
                        f"the site of spin_decay must be between 0 and {L - 1}, got {item.site}"
                    )
                raise ValueError(
                    f"spin_decay is accepted only on the two end sites, 0 and {L - 1}, got "
                    f"{item.site}: on the other sites it contains the Jordan-Wigner string, and "
                    "the state does not stay Gaussian. It needs an average over quantum "
                    "trajectories (mcsolve), which is not available yet"
                )
            vector[2 * item.site : 2 * item.site + 2] = np.array([0.5, 0.5j]) * item.rate**0.5
            continue
        if not isinstance(item, list | tuple | np.ndarray) or len(item) != 2:
            raise TypeError("each item of c_ops must be a pair (u, v) of vectors, or a spin_decay")
        u, v = np.asarray(item[0]), np.asarray(item[1])
        for w in (u, v):
            if w.shape != (L,) or w.dtype.kind not in "biufc" or not np.isfinite(w).all():
                raise ValueError(
                    f"u and v in each pair of c_ops must be vectors of {L} finite numbers, one for "
                    f"each site, got {w!r}"
                )
        vector[0::2] = (u + v) / 2
        vector[1::2] = 0.5j * (u - v)
    return vectors.T @ vectors.conj()


def _check_open_chain(c_ops: Any, N: np.ndarray) -> np.ndarray:
    """N, after checking that it does not couple the two end sites if c_ops holds a spin decay."""
    if len(N) > 4 and N[:2, -2:].any() and any(isinstance(item, _SpinDecay) for item in c_ops):
        raise ValueError(
            "spin_decay needs an open chain, but H couples the first and the last site. In a "
            "periodic chain each decay changes the parity, and with it H, so that the state does "
            "not stay Gaussian. If the chain is open and has a long-range coupling between its "
            "ends, use fermion_loss, which is the same as spin_decay on the end sites"
        )
    return N


def _coefficient(f: Callable, t: float, args: dict[str, Any]) -> float:
    value = f(t, **args)
    array = np.asarray(value)
    if array.ndim or array.dtype.kind not in "biuf" or not np.isfinite(array):
        raise ValueError(
            f"a coefficient of H must be a finite real number, got {value!r} at t = {t}"
        )
    return float(array)


def _prepare_hamiltonian(
    H: Any, state0: GaussianState, args: dict[str, Any]
) -> FermionicHamiltonian | Callable[[float], np.ndarray]:
    """A Hamiltonian if H does not depend on time, and otherwise the function N(t)."""
    if isinstance(H, FermionicHamiltonian):
        _check_same_size(state0, H)
        return H
    if callable(H):
        own_args = _own_args(H, args)

        def generator(t: float) -> np.ndarray:
            value = H(t, **own_args)
            if not isinstance(value, FermionicHamiltonian):
                raise TypeError(
                    f"the function H must return a FermionicHamiltonian, got {type(value).__name__}"
                )
            return _generator(value, state0)

        return generator
    if not isinstance(H, list | tuple):
        raise TypeError(
            "H must be a FermionicHamiltonian, a list of terms H0 or [H1, f1], or a function "
            f"that returns a FermionicHamiltonian, got {type(H).__name__}"
        )
    if not H:
        raise ValueError("the list of the terms of H is empty")

    constant = np.zeros((2 * state0.L, 2 * state0.L))
    driven = []
    for term in H:
        if isinstance(term, list | tuple) and len(term) == 2:
            if not callable(term[1]):
                raise TypeError(
                    f"a coefficient of H must be a function f(t, **args), got {term[1]!r}"
                )
            driven.append((_generator(term[0], state0), term[1], _own_args(term[1], args)))
        else:
            constant += _generator(term, state0)
    if not driven:
        return FermionicHamiltonian(sum(term.A for term in H), sum(term.B for term in H))
    return lambda t: sum((_coefficient(f, t, own) * N for N, f, own in driven), start=constant)


# ---------- Integrator ----------
def _expm(X: np.ndarray) -> np.ndarray:
    """
    Exponential of a real matrix, from the Padé approximant [7/7] of exp(X / 2^s) squared s times.

    With s such that the norm is at most 1, the first neglected term, (7!)^2 / (14! 15!) X^15, is
    2e-16. For an antisymmetric X the approximant is orthogonal, and for L = 100 this is about 10
    times faster than the eigenvectors of iX.
    """
    norm = np.linalg.norm(X, 1)
    squarings = max(0, math.ceil(math.log2(norm))) if norm > 0 else 0
    X = X / 2.0**squarings
    X2 = X @ X
    X4 = X2 @ X2
    X6 = X4 @ X2
    I = np.eye(len(X))
    odd = X @ (8648640 * I + 277200 * X2 + 1512 * X4 + X6)
    even = 17297280 * I + 1995840 * X2 + 25200 * X4 + 56 * X6
    result = np.linalg.solve(even - odd, even + odd)
    for _ in range(squarings):
        result = result @ result
    return result


# Two Gauss points of a step, those of its two halves, and two points next to its ends
_GAUSS = (0.5 - math.sqrt(3) / 6, 0.5 + math.sqrt(3) / 6)
_ENDS = (1e-9, 1 - 1e-9)
_POINTS = (*_GAUSS, *(g / 2 for g in _GAUSS), *((1 + g) / 2 for g in _GAUSS), *_ENDS)
# The polynomial of third degree in the four points of the halves, evaluated at the ends
_EXTRAPOLATION = np.linalg.solve(np.vander(_POINTS[2:6]).T, np.vander(_ENDS, 4).T).T


def _open_propagator(N: np.ndarray, jumps: np.ndarray, dt: float) -> np.ndarray:
    """
    The pair (Q, M0), side by side, such that M(t + dt) = Q M(t) Q^T + M0, for a constant N.

    It solves dM/dt = X M + M X^T + Y with X = N - 2 Re(jumps) and Y = -4 Im(jumps). For the time
    dt / 2^s, with s such that |X| dt / 2^s is at most 1/4, M0 is the sum of its Taylor series:
    the first neglected term, the fifteenth, is 5e-17 of the first. The time is then doubled s
    times. The exponential of the matrix [[X, Y], [0, -X^T]] also gives M0, but it contains
    exp(-X^T dt), which grows, and it loses all the digits when |X| dt is some tens.
    """
    X, term = dt * (N - 2 * jumps.real), -4 * dt * jumps.imag
    norm = max(np.linalg.norm(X, 1), np.linalg.norm(X, np.inf))
    doublings = max(0, math.ceil(math.log2(4 * norm)))
    X, term = X / 2.0**doublings, term / 2.0**doublings
    M0 = term
    for n in range(2, 15):
        term = X @ term
        term = (term - term.T) / n
        M0 = M0 + term
    propagator = np.hstack([_expm(X), M0])
    for _ in range(doublings):
        propagator = _join(propagator, propagator)
    return propagator


def _join(second: np.ndarray, first: np.ndarray) -> np.ndarray:
    """The propagator of two steps, from two orthogonal matrices or two pairs (Q, M0)."""
    if len(first) == first.shape[1]:
        return second @ first
    (Q1, M1), (Q2, M2) = np.hsplit(first, 2), np.hsplit(second, 2)
    return np.hstack([Q2 @ Q1, Q2 @ M1 @ Q2.T + M2])


def _magnus_step(
    N1: np.ndarray, N2: np.ndarray, dt: float, jumps: np.ndarray | None = None
) -> np.ndarray:
    """
    Propagator of a step dt from N(t) at its two Gauss points, with an error of order dt^5.

    It is exact if N(t) is constant.
    """
    a, b = 0.25 + math.sqrt(3) / 6, 0.25 - math.sqrt(3) / 6
    N1, N2 = a * N1 + b * N2, b * N1 + a * N2
    if jumps is None:
        return _expm(dt * N2) @ _expm(dt * N1)
    # a + b = 1/2: the jump operators act for a time dt/2 in each factor
    return _join(_open_propagator(2 * N2, jumps, dt / 2), _open_propagator(2 * N1, jumps, dt / 2))


def _step_with_error(
    generator: Callable[[float], np.ndarray], t: float, dt: float, jumps: np.ndarray | None = None
) -> tuple[np.ndarray, float]:
    """
    Propagator from t to t + dt in two halves, and an estimate of its error.

    The estimate is the difference from a single step, divided by 15. It does not see a
    discontinuity between the ends of the step and their nearest Gauss points. For this reason N(t)
    at the ends is compared with its extrapolation from the Gauss points: the difference has the
    order dt^4 if N(t) is smooth, and with the factor 1e-3 it is then negligible.

    The estimate is zero if it is at the level of the rounding errors: those of N dt, and those of
    the time, which change N(t) at late times. Both are the same for a shorter step, in proportion
    to dt, so that no step would be short enough.
    """
    N = [generator(t + x * dt) for x in _POINTS]
    whole = _magnus_step(N[0], N[1], dt, jumps)
    halves = _join(_magnus_step(N[4], N[5], dt / 2, jumps), _magnus_step(N[2], N[3], dt / 2, jumps))
    error = np.linalg.norm(whole - halves) / 15
    for at_end, weights in zip(N[6:], _EXTRAPOLATION, strict=True):
        extrapolated = sum(w * Ni for w, Ni in zip(weights, N[2:6], strict=True))
        error = max(error, 1e-3 * dt * np.linalg.norm(at_end - extrapolated))
    norm = np.linalg.norm(N[0], 1) + (0 if jumps is None else 2 * np.linalg.norm(jumps, 1))
    rounding = np.finfo(float).eps * dt * norm
    rounding += 2 * math.ulp(t) * np.linalg.norm(N[1] - N[0])
    return halves, float(error) if error > rounding else 0.0


def _propagators(
    generator: Callable[[float], np.ndarray],
    times: np.ndarray,
    atol: float,
    max_step: float | None = None,
    jumps: np.ndarray | None = None,
) -> Iterator[np.ndarray]:
    """
    The orthogonal matrices Q from times[0] to each of the following times, with dQ/dt = N(t) Q.

    The error of a product of orthogonal matrices is at most the sum of the errors of the factors:
    a step is accepted if its error is not larger than atol times its share of the total time, or
    than the rounding errors. The default max_step is 1/100 of the total time.

    With the matrix of the jump operators each Q is a pair (Q, M0), as in `_open_propagator`. The
    errors still add up at most, since the singular values of Q are not larger than 1.
    """
    total = times[-1] - times[0]
    if max_step is None:
        max_step = total / 100
    t, dt = float(times[0]), math.inf
    Q: Any = None
    short = 0
    for end in times[1:].tolist():
        while t < end:
            step = min(dt, max_step, end - t)
            t_next = end if step == end - t else t + step
            # t_next - t and not step: t is rounded
            Q_step, error = _step_with_error(generator, t, t_next - t, jumps)
            tolerance = max(atol * step / total, 1e-15 * len(Q_step))
            next_dt = step * min(5.0, max(0.2, 0.9 * (tolerance / max(error, 1e-300)) ** 0.25))
            short = short + 1 if step == dt and step < 1e-10 * total else 0
            if short > 1000:  # crossing a discontinuity takes some tens of them
                raise RuntimeError(f"H(t) is too irregular near t = {t}: the steps are too short")
            if error > tolerance and step > 16 * math.ulp(max(abs(t), abs(end))):
                dt = next_dt
                continue
            dt = next_dt if step == dt else max(dt, next_dt)
            t = t_next
            Q = Q_step if Q is None else _join(Q_step, Q)
            if jumps is None:  # the rounding errors do not accumulate
                Q = Q + Q @ (np.eye(len(Q)) - Q.T @ Q) / 2
        yield Q
