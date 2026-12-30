"""
Measurements of the occupations n_i = c†_i c_i of a Gaussian state, pure or mixed.

The state after a measurement is Gaussian. For the spin chain n_i = (1 - σ^z_i) / 2: these are
measurements of σ^z_i, and the outcome 1 is a spin down.
"""

import warnings

import numpy as np

from ._kernels import _measure_site, _sample_shots
from .states import GaussianState, _check_type, _integer, _real, _site_index

# A smaller probability is taken as zero: that of an impossible outcome is computed as about 1e-15,
# and as 1e-13 after 100 evolutions.
_SMALLEST_PROBABILITY = 1e-12
# Below this value a forced outcome gives a warning. The error of the state after the measurement is
# that of M, 1e-16 or a few 1e-13 after 100 evolutions, divided by the probability: here it is
# between 1e-10 and 1e-7.
_UNLIKELY = 1e-6
# Numbers of shots that sample_occupations draws together, for a long and for a short chain
_FEWEST_SHOTS, _MOST_SHOTS = 16, 1000


def measure_occupation(
    state: GaussianState,
    site: int,
    *,
    outcome: int | None = None,
    strength: float = 1.0,
    rng: np.random.Generator | int | None = None,
) -> tuple[int, GaussianState]:
    """
    Measurement of the occupation n_i = c†_i c_i of one site i, projective or weak.

    With the default strength 1 the measurement is projective. The outcome is 1 with the probability
    <n_i>, which is `state.G[i, i].real`, and 0 otherwise, and the site is left with this occupation.
    For the spin chain it is a measurement of σ^z_i = 1 - 2 n_i: the outcome 1 is a spin down.

    With a strength s < 1 the measurement is weak: it gives less information and changes the state
    less. The outcome o = ±1 of σ^z_i, which is 1 - 2 `outcome`, has the probability
    (1 + o s <σ^z_i>) / 2, and the operator sqrt((1 + o s σ^z_i) / 2) acts on the state. The outcome
    is only a record: the site is not left with that occupation. Without the record, that is on
    average over the outcomes, the measurement is a `dephasing` of the site with the rate g for a
    time t, with sqrt(1 - s^2) = exp(-g t / 2).

    With ζ = o s, a = 2i and b = 2i+1, the covariance matrix after the measurement is

        M_pq + ζ (M_pb M_qa - M_pa M_qb) / (1 + ζ M_ab)

    for p and q different from a and b. In the rows and the columns a and b the elements M_pa and
    M_pb are multiplied by sqrt(1 - ζ^2) / (1 + ζ M_ab), and M_ab becomes (M_ab + ζ) / (1 + ζ M_ab):
    for s = 1 they are zero and o. The cost is O(L^2). As in QuTiP, the outcome comes before the new
    state.

    An outcome of small probability p amplifies the rounding errors: those of the new state are
    about the errors of M divided by p.

    The parity of the state, if it has one, does not change. With periodic boundaries the evolution
    can go on with the Hamiltonian of the same sector.

    Parameters
    ----------
    state : GaussianState
        State, pure or mixed. It is not modified.
    site : int
        The site i, from 0 to L-1.
    outcome : int, optional
        Outcome to force, 0 or 1. If None, the outcome is random. A forced outcome with a
        probability below 1e-12, the level of the rounding errors, is taken as impossible and raises
        a ValueError. For s < 1 no probability is smaller than (1 - s) / 2.
    strength : float, optional
        Strength s of the measurement, larger than 0 and at most 1. The default 1 is a projective
        measurement.
    rng : np.random.Generator or int, optional
        Random generator, or its seed. For a sequence of measurements pass the same generator to
        all of them: with the same seed they would all use the same random number.

    Returns
    -------
    outcome : int
        The outcome, 0 or 1.
    new_state : GaussianState
        The state after the measurement.

    Warns
    -----
    RuntimeWarning
        If the probability of a forced outcome is below 1e-6.

    Examples
    --------
    Monitored dynamics, one measurement after each step of the evolution:

    >>> import numpy as np
    >>> from freefermions import GaussianState, IsingChain
    >>> from freefermions.measurement import measure_occupation
    >>> H = IsingChain(8, 1.0, 0.5, pbc=False)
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

    A weak measurement of a site with <n_i> = 1/2:

    >>> state = GaussianState.thermal(H, 0)
    >>> outcome, state = measure_occupation(state, 3, outcome=1, strength=0.2)
    >>> round(float(state.G[3, 3].real), 6)
    0.6
    """
    _check_type("state", state, GaussianState)
    site = _site_index("site", site, state.L)
    if outcome not in (None, 0, 1):
        raise ValueError(f"outcome must be None, 0 or 1, got {outcome!r}")
    if isinstance(strength, (bool, np.bool_)):
        raise TypeError(f"strength must be a real number, got {strength!r}")
    strength = _real("strength", strength)
    if not 0 < strength <= 1:
        raise ValueError(f"strength must be larger than 0 and at most 1, got {strength}")
    M = state.covariance.copy()
    m = M[2 * site, 2 * site + 1]
    if outcome is None:
        outcome = int(np.random.default_rng(rng).random() < (1 - strength * m) / 2)
    else:
        probability = (1 + (1 - 2 * outcome) * strength * m) / 2
        if probability < _SMALLEST_PROBABILITY:
            raise ValueError(
                f"the outcome {outcome} of the site {site} has a probability below "
                f"{_SMALLEST_PROBABILITY:.0e}, the level of the rounding errors"
            )
        if probability < _UNLIKELY:
            warnings.warn(
                f"the outcome {outcome} of the site {site} has probability {probability:.1g}: the "
                "rounding errors of the state are divided by this number",
                RuntimeWarning,
                stacklevel=2,
            )
    root = ((1 - strength) * (1 + strength)) ** 0.5
    _measure_site(M, site, (1.0 - 2 * outcome) * strength, root)
    # not from_covariance, which refuses the rounding errors of an outcome of small probability
    return int(outcome), GaussianState._new(M)


def sample_occupations(
    state: GaussianState, shots: int, *, rng: np.random.Generator | int | None = None
) -> np.ndarray:
    """
    Random configurations of all the occupations: bit strings of the spin chain in the Z basis.

    Each row is an independent measurement of all the sites of the state, with the exact joint
    probability. It is obtained by measuring one site after the other, as `measure_occupation`
    does. For each site only its two rows of the covariance matrix are computed, and the cost is
    O(L^3) for each shot, about 0.3 ms for L = 100 with numba, and the shots are computed in parallel.
    The result for a given seed depends neither on the number of threads nor on numba.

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
    >>> from freefermions import GaussianState, IsingChain
    >>> from freefermions.measurement import sample_occupations
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 0.5, pbc=True), parity=0)
    >>> samples = sample_occupations(state, 100, rng=0)
    >>> samples.shape
    (100, 8)

    The state is even, and so is the number of spins down of each configuration:

    >>> bool((samples.sum(axis=1) % 2 == 0).all())
    True
    """
    _check_type("state", state, GaussianState)
    shots = _integer("shots", shots)
    if shots < 1:
        raise ValueError(f"shots must be at least 1, got {shots}")
    generator = np.random.default_rng(rng)
    # The shots are divided to bound the memory of the random numbers, and so that Ctrl-C does not wait
    # long: the compiled code cannot be interrupted.
    together = max(_FEWEST_SHOTS, min(_MOST_SHOTS, 10**9 // state.L**3))
    samples = np.empty((shots, state.L), dtype=int)
    for done in range(0, shots, together):
        part = samples[done : done + together]
        part[:] = _sample_shots(state.covariance, generator.random(part.shape))
    return samples
