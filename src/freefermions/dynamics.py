"""
Time evolution of Gaussian states in closed and open systems.

- `sesolve` evolves a state, pure or mixed, with a Hamiltonian that may depend on time.
- `mesolve` adds the loss and the gain of fermions, with jump operators that are linear in the
  fermions, and `steadystate` gives the state reached at long times.
- `mcsolve` averages over quantum trajectories. It accepts also the raising of a spin on any site
  and the dephasing, for which the averaged state is not Gaussian.
- `ssesolve` averages over the trajectories of sites whose occupations are measured continuously.

The interface is that of QuTiP.
"""

import functools
import inspect
import itertools
import math
import numbers
import warnings
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from typing import Any

import numpy as np
from tqdm import tqdm

from ._kernels import _measure_site, _monitor_sites
from .core import FermionicHamiltonian, PeriodicSpinChain
from .correlators import _quadratic_average
from .states import (
    _INPUT_TOLERANCE,
    GaussianState,
    _check_same_size,
    _check_type,
    _hamiltonian_of_parity,
    _integer,
    _majorana_components,
    _site_index,
)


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
        The state at the last time, or None if it is not stored. With `e_ops` the states are not
        stored by default: for this one use the option `store_final_state`.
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


@dataclass
class McResult:
    """
    Result of `mcsolve` and `ssesolve`. The names are those of QuTiP, except `standard_error`.

    `expect` and `e_data` are always the averages, also with `keep_runs_results`.

    Attributes
    ----------
    times : np.ndarray
        The times in `tlist`.
    e_data : dict
        The average over the trajectories of each item of `e_ops`, an array whose first index is the
        time. The keys are those of `e_ops` if it is a dict, and the positions 0, 1, ... otherwise.
    expect : list of np.ndarray
        The same averages, in the order of `e_ops`.
    standard_error : list of np.ndarray
        The standard error of each average in `expect`: the standard deviation over the n
        trajectories, with n - 1 in its denominator, divided by sqrt(n). It is `std_expect` of QuTiP
        divided by sqrt(n - 1). It is nan for a single trajectory, where QuTiP gives 0.
    collapse : list of list
        For each trajectory, its jumps in the order of time, as pairs (time, index of the jump
        operator in `c_ops`). With `ssesolve` there are no jumps, and every list is empty.
    seeds : list of np.random.SeedSequence
        The seed of each trajectory. They can be given to the solver to repeat the same ones.
    runs_expect : list of np.ndarray
        For each item of `e_ops`, its values in every trajectory: the first index is the trajectory
        and the second the time. Empty without the option `keep_runs_results`.
    runs_states : list of list of GaussianState
        For each trajectory, its state at each time. Empty without the option `keep_runs_results`,
        and with `e_ops` it needs also the option `store_states`.
    measurement : list of np.ndarray
        For each trajectory of `ssesolve`, the measured currents dY/dt, averaged over the time between
        two points of `tlist`: the first index is the operator in `sc_ops`, and the second the
        interval, from `tlist[k]` to `tlist[k + 1]`. Empty without the option `store_measurement`.
    """

    times: np.ndarray
    e_data: dict[Any, np.ndarray]
    standard_error: list[np.ndarray]
    collapse: list[list[tuple[float, int]]]
    seeds: list[np.random.SeedSequence]
    runs_expect: list[np.ndarray]
    runs_states: list[list[GaussianState]]
    measurement: list[np.ndarray] = field(default_factory=list)

    @property
    def expect(self) -> list[np.ndarray]:
        return list(self.e_data.values())


def sesolve(
    H: FermionicHamiltonian
    | PeriodicSpinChain
    | list
    | Callable[..., FermionicHamiltonian | PeriodicSpinChain],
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
      for each step, and it is lower with short-range couplings, whose products are sparse. There
      is at least one step between two times of `tlist` and, with the default `max_step`, at least
      100 in all.

    Discontinuities of H(t) should be points of `tlist`. Where H is constant the result has no
    time-step error, so that a protocol made of constant pieces is then exact. A discontinuity
    elsewhere is found by the step control, with many short steps.

    Short pulses: a pulse shorter than 0.21 of a step can fall between the points where H is
    evaluated, and is then skipped without a message. With the default `max_step` this concerns the
    pulses shorter than 0.0021 of the total time: put their beginning and their end in `tlist`, or
    set `max_step` to the length of the pulse or less.

    Periodic spin chain: the state evolves with the Hamiltonian of its parity, which must be
    definite: only pure states have one. Every term of H must then be a `PeriodicSpinChain`, also
    the field, which is built with `pbc=True` as the bonds. All the terms can also be the same sector
    of periodic chains, `H.even` or `H.odd`: a state of the other parity raises an error, and so do
    terms of different kinds together.

    Parameters
    ----------
    H : FermionicHamiltonian, PeriodicSpinChain, list or callable
        The Hamiltonian, in one of these forms, where each `FermionicHamiltonian` can be a
        `PeriodicSpinChain`:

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
        computed with `expect`, and it can be a `PeriodicSpinChain`. A function `f(t, state)` can return
        a number or an array.
        A `FermionicHamiltonian` has no constant term, and it gives an occupation n_i only up to
        1/2: see the last example.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function. As in QuTiP, each
        function receives only those in its signature, or all of them if it has `**kwargs`.
    options : dict, optional
        - `atol`: bound on the estimated error of Q at the last time, in the Frobenius norm, 1e-6
          by default. It holds for the whole evolution, and not for one step as the option of the
          same name in QuTiP. The error of M is at most twice as large.
        - `max_step`: longest step, by default 1/100 of the time between the first and the last
          point of `tlist`. It has no effect if H does not depend on time.
          A longer one can make a smooth drive faster, when `atol` allows fewer than 100 steps.
        - `store_states`: whether to store the states. By default they are stored only without
          `e_ops`.
        - `store_final_state`: whether to store the last state also if the states are not stored,
          False by default.
        - `progress_bar`: "tqdm" or True for a progress bar, "" or False for none (default).

    Returns
    -------
    result : Result
        Object with `times`, `states`, `final_state`, `expect` and `e_data`. With `e_ops` the states are
        not stored, and `final_state` is None, without the options `store_states` or
        `store_final_state`.

    Examples
    --------
    Sudden quench: the ground state of one Hamiltonian evolves with another one. The energy is
    conserved.

    >>> import numpy as np
    >>> from freefermions import FermionicHamiltonian, GaussianState, IsingChain
    >>> from freefermions.dynamics import sesolve
    >>> H0 = IsingChain(8, 1.0, 2.0, pbc=False)
    >>> H1 = IsingChain(8, 1.0, 0.5, pbc=False)
    >>> tlist = np.linspace(0.0, 4.0, 5)
    >>> result = sesolve(H1, GaussianState.ground(H0), tlist, e_ops=[H1])
    >>> bool(np.ptp(result.expect[0]) < 1e-12)
    True

    Ramp: from H0 to H2 in a time T. The slower the ramp, the closer the final energy to that of
    the ground state of H2.

    >>> H2 = IsingChain(8, 1.0, 1.5, pbc=False)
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
    >>> n_2 = FermionicHamiltonian(A)
    >>> e_ops = {"shifted": n_2, "n_2": lambda t, state: state.G[2, 2].real}
    >>> result = sesolve(H1, GaussianState.ground(H0), tlist, e_ops=e_ops)
    >>> shifted, occupation = result.expect
    >>> bool(np.allclose(shifted + 0.5, occupation))
    True
    """
    return _solve("sesolve", H, state0, tlist, None, e_ops, args, options)


def mesolve(
    H: FermionicHamiltonian | list | Callable[..., FermionicHamiltonian],
    state0: GaussianState,
    tlist: Any,
    c_ops: Any = None,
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

    The jump operators are linear in the fermions and constant in time, so that the state stays
    Gaussian. The `dephasing` of a site does not keep it Gaussian, and neither does `spin_raising`,
    except at the ends of an open chain: for them use `mcsolve`.

    If H is constant, every state is computed directly from the initial one, and otherwise with
    the steps of `sesolve`: the cost is O(L^3) for each time or for each step. If H depends on time
    and the rates are much larger than the couplings, the steps are as short as the inverse of the
    rates.

    Periodic boundaries: a jump changes the parity, and with it the Hamiltonian of a periodic spin
    chain. Here H stays the same: the result is that of a chain of fermions with a fixed boundary
    condition, periodic or antiperiodic, and not that of the spins, whose state does not stay
    Gaussian. For this reason a `PeriodicSpinChain` raises an error, and so do its sectors `H.even`
    and `H.odd`. For spin chains use open boundaries, and for fermions on a closed chain
    `FermionicHamiltonian(A, B)`. Without jump operators `sesolve` accepts a periodic spin chain, and
    with dephasing only `mcsolve` does.

    Parameters
    ----------
    H : FermionicHamiltonian, list or callable
        The Hamiltonian, constant or not, in one of the forms that `sesolve` accepts, but not a
        `PeriodicSpinChain` or one of its sectors.
    state0 : GaussianState
        State at the time `tlist[0]`, pure or mixed.
    tlist : array_like
        Times of the results, finite and strictly increasing. Discontinuities of H(t) should be
        points of `tlist`, as in `sesolve`.
    c_ops : list, optional
        The jump operators: `fermion_loss`, `fermion_gain` and `spin_raising`, each for one site. The
        general form of an item is a pair `(u, v)` of vectors of length L, real or complex,
        with the rate included as a factor sqrt(rate). A single operator can be given without the
        list. Without jump operators the evolution is that of `sesolve`.
    e_ops : FermionicHamiltonian, callable, or list or dict of them, optional
        Quantities to compute at each time, as in `sesolve`.
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function.
    options : dict, optional
        The options of `sesolve`. `atol` bounds the estimated time-step error: that of the
        covariance matrix is at most sqrt(5) atol, in place of 2 atol in `sesolve`.

    Returns
    -------
    result : Result
        Object with `times`, `states`, `final_state`, `expect` and `e_data`. With `e_ops` the states are
        not stored, and `final_state` is None, without the options `store_states` or
        `store_final_state`.

    Examples
    --------
    A chain with loss and gain of fermions on all the sites. For any H with B = 0 the density
    relaxes to gain / (loss + gain):

    >>> import numpy as np
    >>> from freefermions import GaussianState, XYChain
    >>> from freefermions.dynamics import fermion_gain, fermion_loss, mesolve
    >>> H = XYChain(8, 1.0, 1.0, 0.5, pbc=False)
    >>> loss, gain = [fermion_loss(j, 0.3) for j in range(8)], [fermion_gain(j, 0.1) for j in range(8)]
    >>> density = lambda t, state: np.trace(state.G).real / 8
    >>> result = mesolve(H, GaussianState.ground(H), [0.0, 1.0, 50.0], loss + gain, e_ops=density)
    >>> [round(float(n), 4) for n in result.expect[0]]
    [0.375, 0.3338, 0.25]
    """
    return _solve("mesolve", H, state0, tlist, c_ops, e_ops, args, options)


def mcsolve(
    H: FermionicHamiltonian
    | PeriodicSpinChain
    | list
    | Callable[..., FermionicHamiltonian | PeriodicSpinChain],
    state0: GaussianState,
    tlist: Any,
    c_ops: Any = (),
    *,
    e_ops: Any = None,
    ntraj: int = 500,
    args: dict[str, Any] | None = None,
    options: dict[str, Any] | None = None,
    seeds: Any = None,
) -> McResult:
    """
    Quantum trajectories of an open system: averages for jumps that `mesolve` does not accept.

    The interface is that of `qutip.mcsolve`. The jump operators L_k can be the `spin_raising` of any
    site of an open chain, the `dephasing` of a site, and those of `mesolve`.
    The state averaged over the trajectories obeys the Lindblad equation of `mesolve`. In general it
    is not Gaussian, and it is not returned, but every trajectory is Gaussian:

    - without jumps the state evolves with H - (i/2) sum_k L_k† L_k and is normalized;
    - the time of a jump is that where the probability of no jump is equal to a random number,
      within a relative error of 1e-8. If H is constant there is no time step;
    - the operator L_k is chosen with a probability proportional to <L_k† L_k>, and the state
      becomes L_k ρ L_k† / <L_k† L_k>.

    What the averages mean: the average of a quantity that is linear in the density matrix, such as
    an energy, a two-point function or `zz`, is its value in the averaged state. The average of any
    other quantity, such as an entropy, is not that of the averaged state. It depends on the jump
    operators and not only on the Lindblad equation: see `dephasing`.

    The cost of a trajectory is O(L^3) for each jump, and with jump operators on all the sites the
    number of jumps grows as L. If H depends on time each jump costs several times more, and the
    matrices of all the steps are kept in memory. Between two jumps a step is not longer than 2 / g,
    where g is the largest total rate on one site: strong rates and long times need many steps.

    Periodic boundaries: the dephasing keeps the parity, and with it alone H can have them, as in
    `sesolve`. The other jumps change the parity, and a `PeriodicSpinChain` or one of its sectors
    raises an error. `spin_raising` needs an open chain. For loss and gain in a closed chain of fermions
    give `FermionicHamiltonian(A, B)`, as in `mesolve`.

    Parameters
    ----------
    H : FermionicHamiltonian, PeriodicSpinChain, list or callable
        The Hamiltonian, constant or not, in one of the forms that `sesolve` accepts.
    state0 : GaussianState
        State at the time `tlist[0]`, pure or mixed. If it is pure, every trajectory is pure.
    tlist : array_like
        Times of the results, finite and strictly increasing. Discontinuities of H(t) should be
        points of `tlist`, as in `sesolve`.
    c_ops : list, optional
        The jump operators: `spin_raising`, `dephasing` and those of `mesolve`. A single operator can
        be given without the list.
    e_ops : FermionicHamiltonian, callable, or list or dict of them, optional
        Quantities to average, as in `sesolve`. A function `f(t, state)` receives the state of one
        trajectory, and returns a number or an array. Without `e_ops` and without the option
        `keep_runs_results` the result contains only the jumps.
    ntraj : int, optional
        Number of trajectories. The standard errors decrease as 1 / sqrt(ntraj).
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function.
    options : dict, optional
        - `keep_runs_results`: whether to keep also the results of the single trajectories,
          `runs_expect` and `runs_states`, False by default.
        - `store_states`: whether the states are among them. By default they are only without
          `e_ops`.
        - `atol`, `max_step`: as in `sesolve`, used only if H depends on time. Here `atol` bounds the
          sum of the estimated errors of the propagators of the steps without jumps.
        - `progress_bar`: "tqdm" or True for a progress bar, "" or False for none (default).
    seeds : int, np.random.SeedSequence or list of them, optional
        Seed from which those of the trajectories are generated, or a list, a tuple or an array with at
        least one seed for each trajectory. The same integer, or the list `result.seeds`, gives the same
        result; a `SeedSequence` gives new trajectories at each call. To divide the trajectories among several
        processes give a different seed to each of them.

    Returns
    -------
    result : McResult
        Object with `times`, `expect`, `e_data`, `standard_error`, `collapse`, `seeds`,
        `runs_expect` and `runs_states`.

    Examples
    --------
    Every spin of a chain can jump from down to up, and initially all are down. For the total number of spins down n the
    average is n(t) = L exp(-rate t) if H conserves it, as here:

    >>> import numpy as np
    >>> from freefermions import GaussianState, XYChain
    >>> from freefermions.dynamics import mcsolve, spin_raising
    >>> L = 8
    >>> H = XYChain(L, 1.0, 1.0, 0.0, pbc=False)
    >>> down = GaussianState.from_correlations(np.eye(L))
    >>> c_ops = [spin_raising(j, 0.5) for j in range(L)]
    >>> number = lambda t, state: np.trace(state.G).real
    >>> result = mcsolve(H, down, [0.0, 1.0], c_ops, e_ops=number, ntraj=200, seeds=0)
    >>> bool(abs(result.expect[0][1] - L * np.exp(-0.5)) < 3 * result.standard_error[0][1])
    True

    Average entanglement entropy of half of a chain whose occupations are monitored:

    >>> from freefermions.dynamics import dephasing
    >>> from freefermions.quantum_info import entropy_vn
    >>> c_ops = [dephasing(j, 0.5) for j in range(L)]
    >>> half = lambda t, state: entropy_vn(state.ptrace(range(L // 2)))
    >>> neel = GaussianState.from_correlations(np.diag([1.0, 0.0] * (L // 2)))
    >>> result = mcsolve(H, neel, [0.0, 2.0], c_ops, e_ops=half, ntraj=50, seeds=0)
    >>> print(f"{result.expect[0][1]:.2f} +- {result.standard_error[0][1]:.2f}")
    1.36 +- 0.05
    """
    c_ops = _list_of_operators(c_ops)
    keeps_parity = _only_dephasing(c_ops)
    sector = (
        functools.partial(_hamiltonian_of_parity, state0)
        if keeps_parity
        else _periodic_refusal("mcsolve", c_ops)
    )
    times, observables, settings = _trajectory_arguments(
        state0, tlist, e_ops, ntraj, options, _MC_OPTIONS, sector
    )
    evolution = _prepare_hamiltonian(H, state0, args or {}, sector)
    vectors = _jump_vectors(c_ops, state0.L)
    S = (vectors.T @ vectors.conj()).imag
    # exp(-2i S dt) grows as exp(2 |S| dt): the steps keep it below e
    longest = 0.5 / max(np.linalg.norm(S, 2), 1e-300)
    segments: list[list[tuple]]
    if isinstance(evolution, FermionicHamiltonian):
        N = _check_open_chain(c_ops, _generator(evolution, state0))
        longest = min(longest, max(np.diff(times), default=1.0))
        propagator = _constant_propagator(N - 2j * S, longest)
        segments = [[pair] for pair in itertools.pairwise(times.tolist())]
    else:
        generator = evolution

        def X(t: float) -> np.ndarray:
            return _check_open_chain(c_ops, generator(t)) - 2j * S

        max_step = min(settings["max_step"] or (times[-1] - times[0]) / 100, longest)
        # /16: a step computed again inside a segment is not made of two halves
        steps = _steps(X, times, settings["atol"] / 16, max_step)
        segments = [[] for _ in times[1:]]
        for step in steps:
            segments[int(np.searchsorted(times, step[1])) - 1].append(step)
        propagator = _driven_propagator(X)

    def trajectory(rng: np.random.Generator, collapse: list) -> Iterator[np.ndarray]:
        M = state0.covariance
        return _trajectory(M, segments, propagator, c_ops, vectors, rng, collapse)

    result, events = _average(
        "mcsolve", trajectory, state0, times, observables, ntraj, settings, seeds
    )
    result.collapse = events
    return result


def ssesolve(
    H: FermionicHamiltonian
    | PeriodicSpinChain
    | list
    | Callable[..., FermionicHamiltonian | PeriodicSpinChain],
    state0: GaussianState,
    tlist: Any,
    sc_ops: Any = (),
    *,
    e_ops: Any = None,
    ntraj: int = 500,
    args: dict[str, Any] | None = None,
    options: dict[str, Any] | None = None,
    seeds: Any = None,
) -> McResult:
    """
    Stochastic Schrödinger equation of a chain whose occupations are measured continuously.

    The interface is that of `qutip.ssesolve`. Each operator in `sc_ops` is `dephasing(site, rate)`,
    that is L = sqrt(g) n with n the occupation of the site and g the rate. Its measurement gives in
    each time dt a record

        dY = <L + L†> dt + dW = 2 sqrt(g) <n> dt + dW,

    where dW is a Gaussian noise with variance dt. Given the records, the state stays Gaussian, and
    for dt -> 0 a pure one obeys

        dψ = -i H ψ dt + sum_j [ sqrt(g_j) (n_j - <n_j>) dW_j - (g_j / 2) (n_j - <n_j>)^2 dt ] ψ .

    The initial state can also be mixed. The state averaged over the trajectories is that of
    `mcsolve` with the same operators in `c_ops`. The averages of quantities that are not linear in
    the state, such as an entropy, are different: they depend on how the sites are measured, here
    continuously and there with rare jumps. See the example.

    Steps: each interval of `tlist` is divided into equal steps dt, not longer than the option
    `max_step`. In a step the state evolves with H for dt/2, then the sites are measured one after
    the other, then it evolves with H for dt/2. The measurement for a time dt is exact for any dt,
    and so is the result for H = 0. The only error is that of the division between H and the
    measurements, and on the averages it is of order dt^2. It is not controlled: compare two values
    of `max_step`. With the default it is below 0.002 on the elements of the average M, also at
    long times, well below the statistical error of 500 trajectories. A drive must be slow in a
    step: with six steps or more in a period the error is below 0.003, and with one or two it grows
    with time. For a period T_d shorter than 6 dt set `max_step` to T_d / 6. As in `sesolve`, a short
    pulse that is not in `tlist` can be missed.

    The cost of a step is O(L^2) for each site measured, and O(L^3) for H. If H depends on time, the
    matrices of all the steps are kept in memory, 32 L^2 bytes for each. The steps are the total time
    divided by dt: with couplings of order one, L = 100 and the time 10, about 200 steps and 64 MB.
    A larger `max_step` gives fewer steps, and a larger error.

    The operators keep the parity, and H can be a `PeriodicSpinChain`, or the sector of the parity of
    the state, as in `sesolve`.

    Parameters
    ----------
    H : FermionicHamiltonian, PeriodicSpinChain, list or callable
        The Hamiltonian, constant or not, in one of the forms that `sesolve` accepts.
    state0 : GaussianState
        State at the time `tlist[0]`, pure or mixed. If it is pure, every trajectory is pure.
    tlist : array_like
        Times of the results, finite and strictly increasing. Discontinuities of H(t) should be
        points of `tlist`, as in `sesolve`.
    sc_ops : list, optional
        The operators `dephasing(site, rate)`. Others are not accepted. A single one can be given
        without the list.
    e_ops : FermionicHamiltonian, callable, or list or dict of them, optional
        Quantities to average, as in `mcsolve`.
    ntraj : int, optional
        Number of trajectories. The standard errors decrease as 1 / sqrt(ntraj).
    args : dict, optional
        Keyword arguments of the coefficients, or of `H` if it is a function.
    options : dict, optional
        - `max_step`: longest step dt, by default 0.2 divided by the largest of these numbers: the
          rates, and the energy of the fastest excitation of H, 2 max(`H.energies`), at any time if H
          depends on time. The rates of several operators on the same site are added.
        - `store_measurement`: whether to store the currents in `measurement`, False by default.
        - `keep_runs_results`, `store_states`, `progress_bar`: as in `mcsolve`.
        - `atol`: bound on the sum of the estimated errors of the propagators of H, 1e-6 by default.
          It is used only if H depends on time, and does not concern the error of order dt^2.
    seeds : int, np.random.SeedSequence or list of them, optional
        Seeds of the trajectories, as in `mcsolve`.

    Returns
    -------
    result : McResult
        Object with `times`, `expect`, `e_data`, `standard_error`, `seeds`, `runs_expect`,
        `runs_states` and `measurement`. The array `measurement[n][j]` is the current dY/dt of the
        operator `j` in the trajectory `n`, averaged between two times of `tlist`: it has one
        element less than `tlist`. The noise of an average over the time T has the variance 1 / T.

    Notes
    -----
    The `measurement` of QuTiP has the same shape and the same noise. There <L + L†> is taken at one
    time of each interval, or at its two ends, and here it is averaged over the interval.

    The record of a measurement of σ^z = 1 - 2 n, sqrt(g) <σ^z> dt plus the noise, is sqrt(g) dt - dY,
    with the opposite noise.

    Examples
    --------
    The average energy is that of `mcsolve`, within the statistical errors, and the average entropy
    of half of the chain is not:

    >>> import numpy as np
    >>> from freefermions import GaussianState, IsingChain, XYChain
    >>> from freefermions.dynamics import dephasing, mcsolve, ssesolve
    >>> from freefermions.quantum_info import entropy_vn
    >>> L = 8
    >>> H = XYChain(L, 1.0, 1.0, 0.0, pbc=False)
    >>> neel = GaussianState.from_correlations(np.diag([1.0, 0.0] * (L // 2)))
    >>> half = lambda t, state: entropy_vn(state.ptrace(range(L // 2)))
    >>> ops = [dephasing(j, 2.0) for j in range(L)]
    >>> for solver in (ssesolve, mcsolve):
    ...     result = solver(H, neel, [0.0, 2.0], ops, e_ops=half, ntraj=200, seeds=0)
    ...     print(f"{result.expect[0][1]:.2f} +- {result.standard_error[0][1]:.2f}")
    0.58 +- 0.02
    0.74 +- 0.02

    The current of one site that is full and does not evolve is 2 sqrt(g), plus the noise:

    >>> options = {"store_measurement": True}
    >>> full = GaussianState.from_correlations(np.eye(1))
    >>> H = IsingChain(1, 0.0, 0.0, pbc=False)
    >>> tlist = np.linspace(0.0, 400.0, 5)
    >>> result = ssesolve(H, full, tlist, dephasing(0, 1.0), ntraj=1, seeds=0, options=options)
    >>> result.measurement[0].shape
    (1, 4)
    >>> print(f"{result.measurement[0].mean():.1f}")
    2.0
    """
    sector = functools.partial(_hamiltonian_of_parity, state0)
    times, observables, settings = _trajectory_arguments(
        state0, tlist, e_ops, ntraj, options, _SSE_OPTIONS, sector
    )
    store = settings["store_measurement"]
    if not isinstance(store, bool):
        raise ValueError(f"the option store_measurement must be True or False, got {store!r}")
    evolution = _prepare_hamiltonian(H, state0, args or {}, sector)
    generator: np.ndarray | Callable[[float], np.ndarray]
    if isinstance(evolution, FermionicHamiltonian):
        generator = _generator(evolution, state0)
    else:
        generator = evolution
    rates = np.zeros(state0.L)
    sc_ops = _list_of_operators(sc_ops, "sc_ops")
    for item in sc_ops:
        if not _is(item, "dephasing"):
            got = item.name if isinstance(item, _OneSite) else type(item).__name__
            raise ValueError(
                f"sc_ops accepts only the operators dephasing(site, rate), got {got}. For other "
                "jump operators use mcsolve"
            )
        rates[_site_index("site of dephasing", item.site, state0.L)] += item.rate
    sites = np.array([item.site for item in sc_ops], dtype=np.int64)
    roots = np.sqrt([item.rate for item in sc_ops])
    steps = _monitoring_steps(generator, times, rates.max(), settings["max_step"], settings["atol"])
    purify = state0.is_pure

    def trajectory(rng: np.random.Generator, record: list) -> Iterator[np.ndarray]:
        M = state0.covariance
        return _monitored_trajectory(M, steps, sites, roots, purify, rng, record if store else None)

    result, records = _average(
        "ssesolve", trajectory, state0, times, observables, ntraj, settings, seeds
    )
    result.collapse = [[] for _ in records]
    if store:
        shape = (len(times) - 1, len(sites))
        result.measurement = [np.reshape(currents, shape).T for currents in records]
    return result


def steadystate(H: FermionicHamiltonian, c_ops: Any = None) -> GaussianState:
    """
    Steady state of an open system, the state that `mesolve` reaches at long times.

    The interface is that of `qutip.steadystate`. The steady state is unique, and every Gaussian
    state relaxes to it, if all the modes are damped. Otherwise the state at long times depends on
    the initial one, and the function raises an error. An example is a uniform chain with an odd
    number of sites and losses only on the middle one: the modes that are odd under reflection
    vanish there.

    The accuracy depends on the smallest decay rate r. Let |X| be the largest singular value of the
    matrix X in the equation dM/dt = X M + M X^T + Y of the covariance matrix, and ε the machine
    precision. The error of M is of the order of ε |X| / r or smaller. If r is below 2L ε |X| the
    mode cannot be told from one that is not damped, and there is an error as above. The cost is
    O(L^3).

    With periodic boundaries the result is that of a chain of fermions, not of spins, as in
    `mesolve`: give `FermionicHamiltonian(A, B)`, since a `PeriodicSpinChain` and its sectors raise an
    error.

    Parameters
    ----------
    H : FermionicHamiltonian
        The Hamiltonian, constant in time.
    c_ops : list, optional
        The jump operators, as in `mesolve`. Without them the steady state is never unique, and there
        is an error.

    Returns
    -------
    state : GaussianState
        The steady state.

    Warns
    -----
    RuntimeWarning
        If ε |X| / r is larger than 1e-8.

    Examples
    --------
    Fermions enter at one end of a chain and leave at the other, with the same rate. In the
    steady state the density is 1/2 on all the sites but the two at the ends:

    >>> import numpy as np
    >>> from freefermions import XYChain
    >>> from freefermions.dynamics import fermion_gain, fermion_loss, steadystate
    >>> L = 20
    >>> H = XYChain(L, 0.5, 0.5, 0.0, pbc=False)
    >>> state = steadystate(H, [fermion_gain(0, 1.0), fermion_loss(L - 1, 1.0)])
    >>> density = np.diag(state.G).real
    >>> [round(float(density[j]), 4) for j in (0, 1, 10, 18, 19)]
    [0.6, 0.5, 0.5, 0.5, 0.4]

    The current from j to j+1 is -4 J Im G[j, j+1] for Jx = Jy = J, here with J = 0.5, and it is the
    same on all the bonds. At the last site it is equal to the loss, 0.4:

    >>> current = -2 * np.diag(state.G, 1).imag
    >>> print(f"{current.min():.4f} {current.max():.4f}")
    0.4000 0.4000
    """
    c_ops = _list_of_operators(c_ops)
    if isinstance(H, FermionicHamiltonian | PeriodicSpinChain):
        H = _periodic_refusal("steadystate", c_ops)(H)
    _check_type("H", H, FermionicHamiltonian)
    L = H.L
    jumps = _jump_matrix(c_ops, L)
    N = _check_open_chain(c_ops, _generator(H, H))
    X = N - 2 * jumps.real
    norm = np.linalg.norm(X, 2)
    slowest = -np.linalg.eigvals(X).real.max()
    eps = np.finfo(float).eps
    failure = ValueError(
        "the steady state cannot be computed: either it is not unique, because some modes are not "
        "damped, or some are damped so slowly that the rounding errors hide it. Use mesolve to "
        "evolve a given state"
    )
    if slowest <= 2 * L * eps * norm:
        raise failure
    if eps * norm / slowest > _INPUT_TOLERANCE:
        warnings.warn(
            f"the slowest mode decays with the rate {slowest:.1e}, and the rounding errors of the "
            f"steady state can be as large as {eps * norm / slowest:.0e}",
            RuntimeWarning,
            stacklevel=2,
        )

    def limit(jumps: np.ndarray) -> np.ndarray:
        """Solution of X M + M X^T = 4 Im(jumps), the limit of M0(t) at long times."""
        propagator = _open_propagator(N, jumps, 1 / norm)
        for _ in range(64):  # 56 are enough at the threshold
            # the next change of M0 is at most |Q|^2
            if np.linalg.norm(propagator[:, : 2 * L]) < 1e-8:
                M0 = propagator[:, 2 * L :]
                return (M0 - M0.T) / 2
            propagator = _join(propagator, propagator)
        raise failure

    M = limit(jumps)
    # its error grows with L, up to 90 eps |X| / r for L = 160: one correction from the residual
    XM = X @ M
    residual = XM - XM.T - 4 * jumps.imag
    M = M + limit(jumps.real - 0.25j * residual)
    # with slow modes the rounding errors can bring the singular values above 1
    U, singular_values, Vh = np.linalg.svd(M)
    return GaussianState._new((U * np.minimum(singular_values, 1)) @ Vh)


@dataclass(frozen=True)
class _OneSite:
    """The jump operator of one site that the function `name` returns."""

    name: str
    site: int
    rate: float


def _one_site(function: Callable[..., Any]) -> Callable[[int, float], _OneSite]:
    """The jump operator with the name of the function, which is only the documentation of it."""
    name = function.__name__

    @functools.wraps(function)
    def operator(site: Any, rate: Any = None) -> _OneSite:
        if np.ndim(site):
            raise TypeError(
                f"{name}(site, rate) is the operator of one site. For several sites give a list of "
                f"them, such as [{name}(j, 0.1) for j in range(L)]"
            )
        if rate is None:
            function(site)  # the TypeError of Python for a missing argument
        site = _site_index("site", site)
        if site < 0:
            raise ValueError(f"site cannot be negative, got {site}")
        if np.ndim(rate) or np.asarray(rate).dtype.kind not in "iuf":
            raise ValueError(f"rate must be a real number, got {rate!r}")
        if not 0 <= rate < math.inf:
            raise ValueError(f"rate must be finite and not negative, got {rate!r}")
        return _OneSite(name, site, float(rate))

    return operator


@_one_site
def fermion_loss(site: int, rate: float) -> Any:
    """
    Jump operator sqrt(rate) c_site, which removes a fermion from a site.

    It is an item of the argument `c_ops` of `mesolve`, `steadystate` and `mcsolve`.

    Alone, it reduces the density of the site j as d<n_j>/dt = -rate <n_j>.

    The operator c_j contains the Jordan-Wigner string of the sites before j: the loss of a fermion
    is not the raising of a spin, except at the ends of an open chain (see `spin_raising`).

    Parameters
    ----------
    site : int
        The site.
    rate : float
        The rate, not negative.

    Returns
    -------
    c_op : object
        One jump operator, alone or as an item of the list `c_ops`.

    Examples
    --------
    A chain that is full loses its fermions. The density falls as exp(-rate t):

    >>> import numpy as np
    >>> from freefermions import GaussianState, XYChain
    >>> from freefermions.dynamics import fermion_loss, mesolve
    >>> full = GaussianState.from_correlations(np.eye(4))
    >>> c_ops = [fermion_loss(j, 0.1) for j in range(4)]
    >>> result = mesolve(XYChain(4, 1.0, 1.0, 0.5), full, [0.0, 5.0], c_ops)
    >>> [round(float(n), 4) for n in np.diag(result.final_state.G).real]  # exp(-0.5)
    [0.6065, 0.6065, 0.6065, 0.6065]
    """


@_one_site
def fermion_gain(site: int, rate: float) -> Any:
    """
    Jump operator sqrt(rate) c†_site, which adds a fermion on a site.

    It is an item of the argument `c_ops` of `mesolve`, `steadystate` and `mcsolve`.

    Alone, it increases the density of the site j as d<n_j>/dt = rate (1 - <n_j>).

    Parameters
    ----------
    site : int
        The site.
    rate : float
        The rate, not negative.

    Returns
    -------
    c_op : object
        One jump operator, alone or as an item of the list `c_ops`.

    Examples
    --------
    One site with gain and loss. The density tends to gain / (gain + loss):

    >>> from freefermions import IsingChain
    >>> from freefermions.dynamics import fermion_gain, fermion_loss, steadystate
    >>> state = steadystate(IsingChain(1, 0.0, 1.0), [fermion_gain(0, 0.1), fermion_loss(0, 0.3)])
    >>> round(float(state.G[0, 0].real), 4)
    0.25
    """


@_one_site
def spin_raising(site: int, rate: float) -> Any:
    """
    Jump operator sqrt(rate) σ^+_site, which raises a spin from down to up.

    With a field h > 0 the spin up is the state of lower energy: the operator is then the decay of an
    excited spin. The opposite jump, from up to down, is `fermion_gain` at the two ends of an open
    chain. On the other sites it is not in the library.

    A spin down is a fermion, and σ^+_j = K_j c_j, where K_j is the Jordan-Wigner string. `mcsolve`
    accepts this operator on every site of an open chain. `mesolve` and `steadystate` accept it only
    on the two end sites, where it is the same process as `fermion_loss`: on the first site there is
    no string, and on the last one the string is, up to a sign, the parity, which commutes with a
    Gaussian state. On the other sites the averaged state is not Gaussian.

    With periodic boundaries the jump changes the parity and with it the Hamiltonian, so that a
    Hamiltonian that couples the two end sites is refused. This includes an open chain with a
    long-range coupling between its ends: there `fermion_loss` can be used on the end sites, where
    it is the same process.

    Parameters
    ----------
    site : int
        The site. For `mesolve` and `steadystate` only 0 or L-1.
    rate : float
        The rate, not negative.

    Returns
    -------
    c_op : object
        One jump operator, alone or as an item of the list `c_ops`.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain
    >>> from freefermions.dynamics import mesolve, spin_raising
    >>> H = IsingChain(8, 1.0, 0.5, pbc=False)
    >>> result = mesolve(H, GaussianState.ground(H), [0.0, 1.0], [spin_raising(0, 0.2)])
    >>> result.final_state.is_pure
    False
    """


@_one_site
def dephasing(site: int, rate: float) -> Any:
    """
    Jump operator sqrt(rate) n_site: the dephasing of a site, for `mcsolve` and `ssesolve`.

    The occupation n_j = c†_j c_j is (1 - σ^z_j) / 2 for the spin chain. Dephasing reduces the
    correlations of the site with the others and does not change the parity, so that it can be used
    also on a periodic chain. For the averages it is the same process as the jump operator
    sqrt(rate / 4) σ^z_j. The trajectories of the two are different: here a jump is a measurement
    of n_j that finds a fermion. With `ssesolve` there are no jumps, and n_j is measured
    continuously.

    `mesolve` and `steadystate` do not accept this operator: the averaged state is not Gaussian.

    Parameters
    ----------
    site : int
        The site.
    rate : float
        The rate, not negative.

    Returns
    -------
    c_op : object
        One jump operator, alone or as an item of the list `c_ops`.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain
    >>> from freefermions.dynamics import dephasing, mcsolve
    >>> H = IsingChain(8, 1.0, 0.5, pbc=True)
    >>> c_ops = [dephasing(j, 0.2) for j in range(8)]
    >>> result = mcsolve(H, GaussianState.ground(H), [0.0, 1.0], c_ops, e_ops=H, ntraj=20, seeds=0)
    >>> bool(result.expect[0][1] > result.expect[0][0])
    True
    """


def _solve(
    name: str,
    H: Any,
    state0: GaussianState,
    tlist: Any,
    c_ops: Any,
    e_ops: Any,
    args: dict[str, Any] | None,
    options: dict[str, Any] | None,
) -> Result:
    """The evolution with sesolve, and with mesolve if some jump operator is not zero."""
    _check_type("state0", state0, GaussianState)
    c_ops = _list_of_operators(c_ops)
    sector = (
        _periodic_refusal(name, c_ops)
        if name == "mesolve"
        else functools.partial(_hamiltonian_of_parity, state0)
    )
    times = _check_times(tlist)
    observables = _observables(e_ops, state0, sector)
    settings = _check_options(options)
    evolution = _prepare_hamiltonian(H, state0, args or {}, sector)
    jumps = _jump_matrix(c_ops, state0.L)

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


def _trajectory_arguments(
    state0: Any,
    tlist: Any,
    e_ops: Any,
    ntraj: Any,
    options: Any,
    defaults: dict[str, Any],
    sector: "_Sector",
) -> tuple[np.ndarray, dict[Any, Callable], dict[str, Any]]:
    """The times, the items of e_ops and the options of a solver that averages over trajectories."""
    _check_type("state0", state0, GaussianState)
    times = _check_times(tlist)
    observables = _observables(e_ops, state0, sector)
    settings = _check_options(options, defaults)
    if _integer("ntraj", ntraj) < 1:
        raise ValueError(f"ntraj must be at least 1, got {ntraj}")
    if settings["store_states"] and not settings["keep_runs_results"]:
        raise ValueError(
            "the option store_states needs keep_runs_results: only the states of the single "
            "trajectories can be stored, since their average is not Gaussian"
        )
    if settings["store_states"] is None:
        settings["store_states"] = not observables
    return times, observables, settings


def _average(
    name: str,
    trajectory: Callable[[np.random.Generator, list], Iterator[np.ndarray]],
    state0: GaussianState,
    times: np.ndarray,
    observables: dict[Any, Callable],
    ntraj: int,
    settings: dict[str, Any],
    seeds: Any,
) -> tuple[McResult, list[list]]:
    """
    The averages over the trajectories, and the list of the events of each trajectory.

    `trajectory(rng, events)` gives the covariance matrices at the times after the first, and adds
    to `events` what happens.
    """
    keep, keep_states = settings["keep_runs_results"], settings["store_states"]
    if not np.iterable(seeds):  # one seed for all of them, or None
        if not isinstance(seeds, np.random.SeedSequence):
            seeds = np.random.SeedSequence(seeds)
        seeds = seeds.spawn(ntraj)
    seeds = list(seeds)
    if len(seeds) < ntraj:
        raise ValueError(f"the list of seeds must hold at least {ntraj}, one for each trajectory")
    seeds = [
        seed if isinstance(seed, np.random.SeedSequence) else np.random.SeedSequence(seed)
        for seed in seeds[:ntraj]
    ]

    mean: dict[Any, Any] = dict.fromkeys(observables, 0.0)
    squares: dict[Any, Any] = dict.fromkeys(observables, 0.0)
    runs: dict[Any, list] = {key: [] for key in observables}
    result = McResult(times, {}, [], [], seeds, [], [])
    all_events = []
    hide_bar = not settings["progress_bar"]
    for n, seed in enumerate(tqdm(seeds, desc=name, disable=hide_bar), start=1):
        events: list = []
        matrices = trajectory(np.random.default_rng(seed), events)
        states = itertools.chain([state0], (GaussianState._new(M) for M in matrices))
        values: dict[Any, list] = {key: [] for key in observables}
        kept = []
        for t, state in zip(times.tolist(), states, strict=True):
            for key, f in observables.items():
                values[key].append(f(t, state))
            if keep and keep_states:
                kept.append(state)
        all_events.append(events)
        if keep and keep_states:
            result.runs_states.append(kept)
        for key, one_run in values.items():
            x = np.array(one_run)
            if keep:
                runs[key].append(x)
            # Welford's formulas for the average and for the sum of the square deviations
            difference = x - mean[key]
            mean[key] = mean[key] + difference / n
            squares[key] = squares[key] + (difference.conj() * (x - mean[key])).real
    result.e_data = mean
    for value in squares.values():
        variance = value / (ntraj - 1) if ntraj > 1 else np.full_like(value, np.nan)
        result.standard_error.append(np.sqrt(variance / ntraj))
    if keep:
        result.runs_expect = [np.array(values) for values in runs.values()]
    return result, all_events


# ---------- Arguments of the solvers ----------
_OPTIONS: dict[str, Any] = {
    "atol": 1e-6,
    "max_step": None,  # 1/100 of the whole interval
    "store_states": None,
    "store_final_state": False,
    "progress_bar": "",
}
_MC_OPTIONS: dict[str, Any] = {
    "atol": 1e-6,
    "max_step": None,
    "store_states": None,
    "keep_runs_results": False,
    "progress_bar": "",
}
_SSE_OPTIONS: dict[str, Any] = _MC_OPTIONS | {"store_measurement": False}


def _check_options(
    options: dict[str, Any] | None, defaults: dict[str, Any] = _OPTIONS
) -> dict[str, Any]:
    """The options, with the default values of those that are not given."""
    options = options or {}
    settings = defaults | options
    unknown = [name for name in options if name not in defaults]
    if unknown:
        raise ValueError(f"unknown options {unknown}, the options are {list(defaults)}")
    for name in ("atol", "max_step"):
        if name not in options:
            continue
        value = options[name]
        if not isinstance(value, numbers.Real) or not float(value) > 0:
            raise ValueError(f"the option {name} must be a positive number, got {value!r}")
        settings[name] = float(value)  # a np.float32 would round the times to its precision
    if settings.get("progress_bar", "") not in ("tqdm", "", True, False):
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


# The function that gives the quadratic Hamiltonian to use for each term of H and each item of e_ops,
# or raises an error: _hamiltonian_of_parity for the state, or the one below
_Sector = Callable[[FermionicHamiltonian | PeriodicSpinChain], FermionicHamiltonian]


def _is(item: Any, name: str) -> bool:
    """Whether the item is the jump operator of one site with this name."""
    return isinstance(item, _OneSite) and item.name == name


def _only_dephasing(c_ops: list) -> bool:
    return all(_is(item, "dephasing") for item in c_ops)


def _periodic_refusal(solver: str, c_ops: list) -> _Sector:
    """The function that raises the error of a solver that needs an open chain with these operators."""
    if not c_ops:
        reason = "without jump operators the evolution is that of sesolve, which accepts it"
    elif _only_dephasing(c_ops):
        reason = "with dephasing only use mcsolve, which accepts it"
    else:
        reason = (
            "every loss, gain or raising of a spin changes the parity, and with it the Hamiltonian. "
            "Use an open chain. Only for a closed chain of physical fermions, whose boundary condition "
            "does not change, give FermionicHamiltonian(H.even.A, H.even.B), or the same with H.odd: "
            "for spins the result would be wrong"
        )

    def refuse(H: FermionicHamiltonian | PeriodicSpinChain) -> FermionicHamiltonian:
        if isinstance(H, FermionicHamiltonian) and H.parity is None:
            return H
        raise ValueError(
            f"{solver} does not accept a periodic spin chain, or one of its sectors, here: {reason}"
        )

    return refuse


def _observables(e_ops: Any, state0: GaussianState, sector: _Sector) -> dict[Any, Callable]:
    """The items of e_ops as functions f(t, state), with their keys in the result."""
    if e_ops is None:
        e_ops = {}
    elif isinstance(e_ops, list | tuple):
        e_ops = dict(enumerate(e_ops))
    elif not isinstance(e_ops, dict):
        e_ops = {0: e_ops}
    observables: dict[Any, Callable] = {}
    for key, item in e_ops.items():
        if isinstance(item, FermionicHamiltonian | PeriodicSpinChain):
            _check_same_size(state0, item, "state0 and the items of e_ops")
            # the parity of the state does not change: its check here is enough for all the times
            oper = sector(item)
            observables[key] = functools.partial(
                lambda oper, t, state: _quadratic_average(oper, state), oper
            )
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
    _check_same_size(state0, H, "state0 and all the terms of H")
    if not np.isfinite(H.bdg_matrix).all():
        raise ValueError("the matrices of H must be finite")
    N = _majorana_components(_majorana_components(H.bdg_matrix).conj().T).imag
    return (N - N.T) / 2


def _own_args(f: Callable, args: dict[str, Any]) -> dict[str, Any]:
    """The items of args that f(t, ...) accepts: those in its signature, or all with **kwargs."""
    if isinstance(f, np.ufunc):  # as np.sin: its signature has only options, such as `order`
        return {}
    try:
        parameters = list(inspect.signature(f).parameters.values())[1:]
    except ValueError:  # some compiled functions have no signature
        return {}
    if any(parameter.kind == parameter.VAR_KEYWORD for parameter in parameters):
        return args
    names = {parameter.name for parameter in parameters}
    return {name: value for name, value in args.items() if name in names}


def _with_args(name: str, f: Callable, args: dict[str, Any]) -> Callable[[float], Any]:
    """The function t -> f(t, **args), with the items of args that f accepts."""
    own_args = _own_args(f, args)

    def call(t: float) -> Any:
        try:
            return f(t, **own_args)
        except TypeError as error:
            traceback = error.__traceback__
            if traceback is None or traceback.tb_next is not None:  # raised inside f
                raise
            raise TypeError(
                f"{name} is called as f(t, **args) and the names in args are {list(args)}: {error}"
            ) from error

    return call


def _list_of_operators(c_ops: Any, name: str = "c_ops") -> list:
    """The items of c_ops, which can also be a single operator."""

    def is_vector(w: Any) -> bool:
        return isinstance(w, list | tuple | np.ndarray) and all(np.ndim(x) == 0 for x in w)

    if c_ops is None:
        return []
    if isinstance(c_ops, _OneSite):
        return [c_ops]
    if not isinstance(c_ops, list | tuple | np.ndarray):
        raise TypeError(f"{name} must be a list of jump operators, got {type(c_ops).__name__}")
    for item in c_ops:
        if isinstance(item, list | tuple) and any(isinstance(x, _OneSite) for x in item):
            raise TypeError(
                f"{name} holds a list of operators: join the lists with +, as loss + gain"
            )
    # in a list of pairs the items hold vectors, and in a single pair (u, v) they hold numbers
    if len(c_ops) == 2 and all(is_vector(w) for w in c_ops):
        return [c_ops]
    return list(c_ops)


def _jump_vectors(c_ops: list, L: int) -> np.ndarray:
    """
    The components l_km of the jump operators L_k = sum_m l_km γ_m, one row for each operator.

    From c_j = (a_j + i b_j) / 2 the operator (u, v) has the components (u_j + v_j) / 2 on a_j and
    i (u_j - v_j) / 2 on b_j. The rows of spin_raising and dephasing are those of fermion_loss, which
    gives the same product L† L.
    """
    vectors = np.zeros((len(c_ops), 2 * L), dtype=complex)
    for vector, item in zip(vectors, c_ops, strict=True):
        if isinstance(item, _OneSite):
            _site_index(f"site of {item.name}", item.site, L)
            sign = -1 if item.name == "fermion_gain" else 1
            vector[2 * item.site : 2 * item.site + 2] = (
                np.array([0.5, 0.5j * sign]) * item.rate**0.5
            )
            continue
        if not isinstance(item, list | tuple | np.ndarray) or len(item) != 2:
            raise TypeError(
                "each item of c_ops must be a jump operator, such as fermion_loss(site, rate), or a "
                "pair (u, v) of vectors"
            )
        u, v = np.asarray(item[0]), np.asarray(item[1])
        for w in (u, v):
            if w.shape != (L,):
                raise ValueError(
                    f"u and v in each pair of c_ops must be vectors of {L} elements, got shape "
                    f"{w.shape}"
                )
            if w.dtype.kind not in "biufc" or not (abs(w.astype(complex)) < 1e100).all():
                raise ValueError(
                    f"u and v in each pair of c_ops must be numbers below 1e100, got {w!r}"
                )
        u, v = u.astype(complex), v.astype(complex)
        vector[0::2] = (u + v) / 2
        vector[1::2] = 0.5j * (u - v)
    return vectors


def _jump_matrix(c_ops: list, L: int) -> np.ndarray:
    """The matrix sum_k l_k l_k†, Hermitian, for jump operators that keep the state Gaussian."""
    vectors = _jump_vectors(c_ops, L)
    for item in c_ops:
        if _is(item, "dephasing"):
            raise ValueError(
                "with dephasing the state does not stay Gaussian. Use mcsolve, which averages over "
                "quantum trajectories"
            )
        if _is(item, "spin_raising") and item.site not in (0, L - 1):
            raise ValueError(
                f"spin_raising is accepted only on the two end sites, 0 and {L - 1}, got {item.site}: "
                "on the other sites it contains the Jordan-Wigner string, and the state does not "
                "stay Gaussian. Use mcsolve, which averages over quantum trajectories"
            )
    return vectors.T @ vectors.conj()


def _check_open_chain(c_ops: list, N: np.ndarray) -> np.ndarray:
    """N, after checking that it does not couple the two end sites if c_ops holds a spin_raising."""
    if len(N) > 4 and N[:2, -2:].any() and any(_is(item, "spin_raising") for item in c_ops):
        raise ValueError(
            "spin_raising is refused because H couples the first and the last site, and it cannot be told "
            "from a periodic chain, where each jump changes the parity and with it H. If the chain is "
            "open, as a long-range one, give fermion_loss in its place on the two end sites. For the "
            "other sites use mcsolve, with one more site at the end of the chain, empty in the initial "
            "state and without field and couplings"
        )
    return N


def _coefficient(f: Callable[[float], Any], t: float) -> float:
    value = f(t)
    array = np.asarray(value)
    if array.ndim or array.dtype.kind not in "biuf" or not np.isfinite(array):
        raise ValueError(
            f"a coefficient of H must be a finite real number, got {value!r} at t = {t}"
        )
    return float(array)


def _prepare_hamiltonian(
    H: Any, state0: GaussianState, args: dict[str, Any], sector: _Sector
) -> FermionicHamiltonian | Callable[[float], np.ndarray]:
    """
    A Hamiltonian if H does not depend on time, and otherwise the function N(t).

    `sector` gives the quadratic Hamiltonian of each term. All the terms must be of the same kind:
    periodic spin chains, even sectors, odd sectors, or Hamiltonians with no parity.
    """
    kinds = set()

    def quadratic(term: Any) -> Any:
        """The quadratic Hamiltonian of a term. What is not a Hamiltonian gives an error later."""
        if not isinstance(term, FermionicHamiltonian | PeriodicSpinChain):
            return term
        kinds.add("periodic" if isinstance(term, PeriodicSpinChain) else term.parity)
        if len(kinds) > 1:
            raise ValueError(
                "the terms of H are of different kinds: periodic spin chains, their sectors H.even and "
                "H.odd, and open chains cannot be together. Build all the terms with pbc=True, also "
                "the field, or give the same sector of all of them. A term H of your own that does not "
                "cross the boundary becomes PeriodicSpinChain(H, H)"
            )
        _check_same_size(state0, term, "state0 and all the terms of H")
        return sector(term)

    H = quadratic(H)
    if isinstance(H, FermionicHamiltonian):
        _check_same_size(state0, H, "state0 and all the terms of H")
        return H
    if callable(H):
        function = _with_args("the function H", H, args)

        def generator(t: float) -> np.ndarray:
            value = quadratic(function(t))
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
    if (
        isinstance(H, tuple)
        and [isinstance(term, FermionicHamiltonian) for term in H] == [True] * 2
    ):
        raise TypeError(
            "H is a tuple of two Hamiltonians: for those of the two parities of a chain give "
            "PeriodicSpinChain(even, odd), and for their sum the list [H0, H1]"
        )

    constant = np.zeros((2 * state0.L, 2 * state0.L))
    fixed, driven = [], []
    for term in H:
        if isinstance(term, list | tuple) and len(term) == 2:
            if not callable(term[1]):
                raise TypeError(
                    f"a coefficient of H must be a function f(t, **args), got {term[1]!r}"
                )
            coefficient = _with_args("a coefficient of H", term[1], args)
            driven.append((_generator(quadratic(term[0]), state0), coefficient))
        else:
            fixed.append(quadratic(term))
            constant += _generator(fixed[-1], state0)
    if not driven:
        A = np.sum([term.A for term in fixed], axis=0)
        B = np.sum([term.B for term in fixed], axis=0)
        return FermionicHamiltonian(A, B, auto_diagonalize=False)
    return lambda t: sum((_coefficient(f, t) * N for N, f in driven), start=constant)


# ---------- Integrator ----------
def _sparse(X: np.ndarray) -> Any:
    """
    The same matrix in sparse form if a product with it is then much faster, or None.

    This is so for chains and lattices with short-range couplings: from about 40 sites in an Ising
    chain, and from larger sizes with more elements in each row.
    """
    if 40 * np.count_nonzero(X) > X.size:
        return None
    from scipy.sparse import csr_array

    return csr_array(X)


def _expm(X: np.ndarray) -> np.ndarray:
    """
    Exponential of a matrix, from the Padé approximant [7/7] of exp(X / 2^s) squared s times.

    With s such that the norm is at most 1, the first neglected term, (7!)^2 / (14! 15!) X^15, is
    2e-16. For an antisymmetric X the approximant is orthogonal, and for L = 100 this is about 10
    times faster than the eigenvectors of iX.

    If X is sparse and its norm is not large, the exponential is instead the product of s factors
    exp(X / s), each from its Taylor series. The norm of X / s is at most 1, so that the terms of the
    series do not cancel, and the result is orthogonal within the rounding errors.
    """
    norm = np.linalg.norm(X, 1)
    sparse = _sparse(X) if norm < 8 else None
    if sparse is not None:
        factors = max(1, math.ceil(norm))
        result = np.eye(len(X), dtype=X.dtype)
        for _ in range(factors):
            term = result
            for n in range(1, 20):  # 1 / 19! is 8e-18
                term = sparse @ term / (n * factors)
                result = result + term
                if np.abs(term).max() < 1e-18:
                    break
        return result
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
    sparse = _sparse(X)
    factor = X if sparse is None else sparse
    M0 = term
    for n in range(2, 15):
        term = factor @ term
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


def _steps(
    generator: Callable[[float], np.ndarray],
    times: np.ndarray,
    atol: float,
    max_step: float | None = None,
    jumps: np.ndarray | None = None,
) -> Iterator[tuple[float, float, np.ndarray]]:
    """
    Steps (start, end, propagator) from times[0] to times[-1], of the equation dQ/dt = N(t) Q.

    A step is accepted if its error is not larger than atol times its share of the total time, or
    than the rounding errors. The default max_step is 1/100 of the total time. A step ends at each
    of the times. With the matrix of the jump operators the propagator is a pair (Q, M0), as in
    `_open_propagator`.
    """
    total = times[-1] - times[0]
    if max_step is None:
        max_step = total / 100
    t, dt = float(times[0]), math.inf
    short = 0
    for end in times[1:].tolist():
        while t < end:
            step = min(dt, max_step, end - t)
            # at least the next float: a step below the rounding errors of t would never end
            t_next = end if step == end - t else max(t + step, math.nextafter(t, math.inf))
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
            yield t, t_next, Q_step
            t = t_next


def _propagators(
    generator: Callable[[float], np.ndarray],
    times: np.ndarray,
    atol: float,
    max_step: float | None = None,
    jumps: np.ndarray | None = None,
) -> Iterator[np.ndarray]:
    """
    The orthogonal matrices Q from times[0] to each of the following times, with dQ/dt = N(t) Q.

    The error of a product of orthogonal matrices is at most the sum of the errors of the factors,
    the `_steps`. With the matrix of the jump operators each Q is a pair (Q, M0), as in
    `_open_propagator`. The errors still add up at most, since the singular values of Q are not
    larger than 1.
    """
    Q: Any = None
    ends = iter(times[1:].tolist())
    end = next(ends, None)
    for _, t, Q_step in _steps(generator, times, atol, max_step, jumps):
        Q = Q_step if Q is None else _join(Q_step, Q)
        if jumps is None:  # the rounding errors do not accumulate
            Q = Q + Q @ (np.eye(len(Q)) - Q.T @ Q) / 2
        if t == end:
            yield Q
            end = next(ends, None)


# ---------- Quantum trajectories ----------
# Precision of the time of a jump: the probability of no jump until then is the random number of the
# trajectory, within this relative error.
_JUMP_TOLERANCE = 1e-8
_MAX_TRIALS = 100  # of Newton's method for one jump, which needs only a few


def _constant_propagator(X: np.ndarray, longest: float) -> Callable:
    """
    The function (t, dt, segment) -> exp(X step), step, where step is dt or a shorter time.

    It does not use t and the segment, which are needed if X depends on time.

    For a time shorter than 1/4 of the inverse of the norm of X it adds the Taylor series, whose
    powers of X are computed only once: the first neglected term is 1e-16. For longer times it takes
    the longest of the matrices exp(2^k X dt0) that is not longer than dt. They are computed only
    once too, up to the time `longest`.
    """
    norm = np.linalg.norm(X, 1)
    dt0 = min(0.25 / norm, longest) if norm > 0 else longest
    terms = [np.eye(len(X), dtype=complex)]
    for n in range(1, 12):
        terms.append(dt0 / n * X @ terms[-1])
    series, powers = np.reshape(terms, (12, -1)), np.arange(12)
    doubled = [np.sum(terms, axis=0)]
    while dt0 * 2.0 ** len(doubled) <= longest:
        doubled.append(doubled[-1] @ doubled[-1])

    def propagator(t: float, dt: float, segment: tuple) -> tuple[np.ndarray, float]:
        if dt < dt0:
            return ((dt / dt0) ** powers @ series).reshape(X.shape), dt
        k = min(math.frexp(dt / dt0)[1], len(doubled)) - 1
        return doubled[k], dt0 * 2.0**k

    return propagator


def _driven_propagator(generator: Callable[[float], np.ndarray]) -> Callable:
    """The same function for X(t): the propagator of a whole segment, or a new step inside it."""

    def propagator(t: float, dt: float, segment: tuple) -> tuple[np.ndarray, float]:
        start, end, E = segment
        if t == start and dt >= end - start:
            return E, dt
        return _magnus_step(generator(t + _GAUSS[0] * dt), generator(t + _GAUSS[1] * dt), dt), dt

    return propagator


def _jump(M: np.ndarray, c_op: Any, vector: np.ndarray) -> np.ndarray:
    """
    Covariance matrix after a jump.

    For L = sum_m l_m γ_m, with w = (1 + iM) l, the matrix changes by 2 Im(w* w^T) / (l† w). The
    denominator is the average of L† L. It is at least |w|^2 / 2, and equal to it for a pure state.
    """
    if _is(c_op, "dephasing"):
        M = M.copy()
        _measure_site(M, c_op.site, -1.0, 0.0)
        return M
    w = vector + 1j * (M @ vector)
    w /= max(np.vdot(vector, w).real, np.vdot(w, w).real / 2) ** 0.5
    M = M + 2 * (np.outer(w.real, w.imag) - np.outer(w.imag, w.real))
    if _is(c_op, "spin_raising"):  # the string changes the sign of the sites before
        M[: 2 * c_op.site] *= -1
        M[:, : 2 * c_op.site] *= -1
    return M


def _trajectory(
    M: np.ndarray,
    segments: list[list[tuple]],
    propagator: Callable,
    c_ops: list,
    vectors: np.ndarray,
    rng: np.random.Generator,
    collapse: list[tuple[float, int]],
) -> Iterator[np.ndarray]:
    """
    One quantum trajectory: the covariance matrix at the end of each list of segments.

    `wait` is -ln of the ratio between the random number and the probability of no jump until t.
    Newton's method finds the time where it vanishes: the derivative of -ln of the probability is the
    rate of the jumps. The state moves on at every iteration that does not go beyond that time.
    """
    S = (vectors.T @ vectors.conj()).imag
    norms = (np.abs(vectors) ** 2).sum(axis=1)
    constant = float(norms.sum())

    def total_rate(M: np.ndarray) -> float:
        return max(constant + float(np.vdot(S, M)), 1e-300)

    wait = rng.exponential()
    for interval in segments:
        for segment in interval:
            t, end = segment[0], segment[1]
            trials = 0
            while True:
                if wait <= _JUMP_TOLERANCE:
                    rates = norms - 2 * ((vectors.real @ M) * vectors.imag).sum(axis=1)
                    rates[rates < 1e-12 * norms] = 0  # the rounding errors of an impossible jump
                    if rates.any():
                        cumulative = np.cumsum(rates)
                        u = rng.random() * cumulative[-1]
                        k = int(np.searchsorted(cumulative[:-1], u, side="right"))
                        M = _jump(M, c_ops[k], vectors[k])
                        collapse.append((float(t), k))
                    wait = rng.exponential()
                    trials = 0
                if t >= end:
                    break
                dt = min(end - t, wait / total_rate(M))
                while True:
                    E, step = propagator(t, dt, segment)
                    C, D = E.real.copy(), E.imag.copy()  # contiguous, for BLAS
                    A = C - D @ M
                    new = np.linalg.solve(A.T, (C @ M + D).T)  # the transpose of (C M + D) A^-1
                    new = (new.T - new) / 2
                    loss = constant * step - float(np.linalg.slogdet(A)[1]) / 2
                    trials += step == dt or loss > wait
                    if trials > _MAX_TRIALS:
                        raise RuntimeError(
                            f"Newton's method did not find the next jump after t = {t}"
                        )
                    if loss <= wait + _JUMP_TOLERANCE:
                        break
                    dt = step - (loss - wait) / total_rate(new)
                    if not 0 < dt < step:
                        dt = step / 2
                M, wait, t = new, wait - loss, min(t + step, end)
        yield M


# ---------- Continuous monitoring ----------
_PURIFY = 100  # steps between two corrections of the rounding errors of a pure state


def _largest_norm(
    generator: Callable[[float], np.ndarray], times: np.ndarray, atol: float
) -> float:
    """
    The largest norm of N(t) at the points where the integrator evaluates it.

    They follow H(t): equally spaced points can be all zeros of a periodic drive.
    """
    largest = 0.0

    def watched(t: float) -> np.ndarray:
        nonlocal largest
        N = generator(t)
        if (
            np.linalg.norm(N, 1) > largest
        ):  # it is not smaller than the other norm, which costs more
            largest = max(largest, float(np.linalg.norm(N, 2)))
        return N

    for _ in _steps(watched, times, atol):
        pass
    return largest


def _purified(M: np.ndarray) -> np.ndarray:
    """The matrix M of a pure state, without the first order of its deviation from M^2 = -1."""
    return M + M @ (np.eye(len(M)) + M @ M) / 2


def _monitoring_steps(
    generator: np.ndarray | Callable[[float], np.ndarray],
    times: np.ndarray,
    largest_rate: float,
    max_step: float | None,
    atol: float,
) -> list[tuple[float, list[np.ndarray]]]:
    """
    For each interval of `times`, the length dt of its equal steps and the propagators of H.

    The first propagator is for a time dt/2, until the first measurement, the last one too, from the
    last measurement, and the others are for the time dt between two measurements. `generator` is
    N, or the function N(t).
    """
    if max_step is None:
        if isinstance(generator, np.ndarray):
            fastest = float(np.linalg.norm(generator, 2))
        else:
            fastest = _largest_norm(generator, times, atol)
        max_step = 0.2 / max(fastest, largest_rate, 1e-300)
    # a ratio that is an integer up to the rounding errors does not need one more step
    counts = [max(1, math.ceil(dt / max_step * (1 - 1e-12))) for dt in np.diff(times)]
    lengths = [dt / n for dt, n in zip(np.diff(times).tolist(), counts, strict=True)]
    if isinstance(generator, np.ndarray):
        N = generator

        @functools.cache
        def propagators(dt: float) -> tuple[np.ndarray, np.ndarray]:
            half = _expm(N * dt / 2)
            return half, half @ half

        steps = []
        for dt, n in zip(lengths, counts, strict=True):
            half, whole = propagators(dt)
            steps.append((dt, [half] + [whole] * (n - 1) + [half]))
        return steps

    points = [times[0]]
    for t, end, dt, n in zip(times[:-1], times[1:], lengths, counts, strict=True):
        points += [*(t + (np.arange(n) + 0.5) * dt), end]
    nodes = np.array(points)
    pieces: list[Any] = [None] * (len(nodes) - 1)
    for _, t, Q in _steps(generator, nodes, atol):
        k = int(np.searchsorted(nodes, t)) - 1
        pieces[k] = Q if pieces[k] is None else Q @ pieces[k]
    # between two times as close as two floats can be, a midpoint is equal to one of them
    pieces = [np.eye(len(Q)) if piece is None else piece for piece in pieces]
    ends = np.cumsum([0] + [n + 1 for n in counts]).tolist()
    return [
        (dt, pieces[first:last])
        for dt, (first, last) in zip(lengths, itertools.pairwise(ends), strict=True)
    ]


def _monitored_trajectory(
    M: np.ndarray,
    steps: list[tuple[float, list[np.ndarray]]],
    sites: np.ndarray,
    roots: np.ndarray,
    purify: bool,
    rng: np.random.Generator,
    record: list[np.ndarray] | None,
) -> Iterator[np.ndarray]:
    """
    One trajectory of `ssesolve`: the covariance matrix at the end of each interval.

    `record` receives the average of the currents dY/dt in each interval.
    """
    count = 0
    for dt, propagators in steps:
        integral = np.zeros(len(sites))
        for Q in propagators[:-1]:
            M = Q @ M @ Q.T
            uniform, normal = rng.random(len(sites)), rng.standard_normal(len(sites))
            record_z = _monitor_sites(M, sites, roots, dt, uniform, normal)
            integral += roots * dt - record_z  # dY, the record of L + L† = sqrt(g) (1 - σ^z)
            count += 1
            if purify and count % _PURIFY == 0:
                M = _purified(M)
        if record is not None:
            record.append(integral / (dt * (len(propagators) - 1)))
        M = propagators[-1] @ M @ propagators[-1].T
        yield M
