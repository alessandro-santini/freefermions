"""
Projective measurements of the occupations n_i = c†_i c_i of a Gaussian state, pure or mixed.

The state after a measurement is Gaussian. For the spin chain n_i = (1 - σ^z_i) / 2: these are
measurements of σ^z_i, and the outcome 1 is a spin down.
"""

import operator

import numpy as np

from ._kernels import _project_site, _sample_sites
from .states import GaussianState, _check_type

# An outcome with a smaller probability cannot be forced. The probability of an impossible outcome
# is computed as about 1e-15, and as 1e-13 after 100 evolutions. Above this value the error of the
# state after the measurement, which is the error of M divided by the probability, is still small.
_SMALLEST_PROBABILITY = 1e-12


def measure_occupation(
    state: GaussianState,
    i: int,
    outcome: int | None = None,
    rng: np.random.Generator | int | None = None,
) -> tuple[int, GaussianState]:
    """
    Projective measurement of the occupation n_i = c†_i c_i of one site.

    The outcome is 1 with the probability <n_i>, which is `state.G[i, i].real`, and 0 otherwise.
    For the spin chain it is a measurement of σ^z_i = 1 - 2 n_i: the outcome 1 is a spin down. With
    x = ±1 the value of σ^z_i, a = 2i and b = 2i+1, the covariance matrix after the measurement is

        M_pq + x (M_pb M_qa - M_pa M_qb) / (1 + x M_ab)

    for p and q different from a and b, while the rows and the columns a and b vanish, except
    M_ab = x. The cost is O(L^2). As in QuTiP, the outcome comes before the new state.

    Precision: after an outcome of probability p the errors of the elements of M, about 1e-16 to
    1e-15, are divided by p. For p = 1e-7 the new state is exact up to about 1e-9 to 1e-8, and its
    singular values can be larger than 1 by as much. Such an outcome is rare, unless it is forced.

    The parity of the state, if it has one, does not change. With periodic boundaries the evolution
    can go on with the Hamiltonian of the same sector.

    Parameters
    ----------
    state : GaussianState
        State, pure or mixed. It is not modified.
    i : int
        Site, from 0 to L-1.
    outcome : int, optional
        Outcome to force, 0 or 1. If its probability is below 1e-12, the level of the rounding
        errors, it is taken as impossible and raises a ValueError. If None, the outcome is random.
    rng : np.random.Generator or int, optional
        Random generator, or its seed. For a sequence of measurements pass the same generator to
        all of them: with the same seed they would all use the same random number.

    Returns
    -------
    outcome : int
        The outcome, 0 or 1.
    new_state : GaussianState
        The state after the measurement.

    Examples
    --------
    Monitored dynamics, one measurement after each step of the evolution:

    >>> import numpy as np
    >>> from freefermions import GaussianState, XYHamiltonian
    >>> from freefermions.measurement import measure_occupation
    >>> H = XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False)
    >>> state = GaussianState.ground(H)
    >>> rng = np.random.default_rng(0)
    >>> for site in (3, 6, 1):
    ...     outcome, state = measure_occupation(state.evolve(H, 1.0), site, rng=rng)
    >>> bool(abs(state.G[1, 1].real - outcome) < 1e-12)
    True

    A given outcome:

    >>> outcome, state = measure_occupation(state, 3, outcome=1)
    >>> round(float(state.G[3, 3].real), 6)
    1.0
    """
    _check_type("state", state, GaussianState)
    i = operator.index(i)
    if not 0 <= i < state.L:
        raise ValueError(f"the site must be between 0 and {state.L - 1}, got {i}")
    if outcome not in (None, 0, 1):
        raise ValueError(f"outcome must be None, 0 or 1, got {outcome!r}")
    M = state.covariance.copy()
    probability = (1 - M[2 * i, 2 * i + 1]) / 2  # of the outcome 1
    if outcome is None:
        outcome = int(np.random.default_rng(rng).random() < probability)
    elif (probability if outcome else 1 - probability) < _SMALLEST_PROBABILITY:
        raise ValueError(f"the outcome {outcome} of the site {i} has zero probability")
    _project_site(M, i, 1.0 - 2 * outcome)
    # not from_covariance, which refuses the rounding errors of an outcome of small probability
    return int(outcome), GaussianState._new(M)


def sample_occupations(
    state: GaussianState, shots: int, rng: np.random.Generator | int | None = None
) -> np.ndarray:
    """
    Random configurations of all the occupations: bit strings of the spin chain in the Z basis.

    Each row is an independent measurement of all the sites of the state, with the exact joint
    probability. It is obtained by measuring one site after the other, as `measure_occupation`
    does. Only the sites still to measure are updated, and the cost is O(L^3) for each shot. The
    loop over the sites is compiled when numba is installed: about 1 ms for L = 100 and 60 ms for
    L = 400 on a laptop. The result for a given seed is the same without numba.

    Parameters
    ----------
    state : GaussianState
        State, pure or mixed.
    shots : int
        Number of configurations.
    rng : np.random.Generator or int, optional
        Random generator, or its seed.

    Returns
    -------
    samples : np.ndarray
        Integers 0 and 1, with the shape (shots, L). `samples[k, i]` is the occupation n_i of the
        site i in the configuration k: 0 is a spin up (σ^z_i = 1) and 1 a spin down (σ^z_i = -1).
        The values of σ^z_i are `1 - 2 * samples`.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian
    >>> from freefermions.measurement import sample_occupations
    >>> state = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 0.5), parity=0)
    >>> samples = sample_occupations(state, 100, rng=0)
    >>> samples.shape
    (100, 8)

    The state is even, and so is the number of spins down of each configuration:

    >>> bool((samples.sum(axis=1) % 2 == 0).all())
    True
    """
    _check_type("state", state, GaussianState)
    shots = operator.index(shots)
    if shots < 1:
        raise ValueError(f"shots must be at least 1, got {shots}")
    generator = np.random.default_rng(rng)
    samples = np.empty((shots, state.L), dtype=int)
    for shot in range(shots):
        samples[shot] = _sample_sites(state.covariance, generator.random(state.L))
    return samples
