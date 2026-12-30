"""
Entropies, entanglement spectrum, fidelity and stabilizer entropies of Gaussian states, pure and mixed.

The functions act on a GaussianState. The entropies of a part of the chain are those of its
reduced state, `state.ptrace(sites)`. All of them, except the stabilizer entropies, which are
computed by sampling, follow from the singular values λ_q of the
covariance matrix M: the mode q of the state is empty with probability (1 + λ_q) / 2 and full with
probability (1 - λ_q) / 2.
"""

import math
import warnings
from collections.abc import Iterable

import numpy as np

from ._kernels import _entropy_profile, _fixed_permutation, _log_probabilities
from .states import GaussianState, _check_same_size, _check_type, _integer, _real, _site_list

# A mode is taken as pure if 1 - λ_q is below this value. The pure states built by GaussianState
# have 1 - λ_q of about 1e-14 at most, measured for L up to 900. The tolerance of
# GaussianState.is_pure is much larger: a cold thermal state can have all its 1 - λ_q between the two.
_ROUNDING = 1e-13
# Number of strings that stabilizer_entropy draws together: it bounds the memory of the random numbers.
_SHOTS_AT_A_TIME = 1000
# Relative error of the average of stabilizer_entropy, for alpha = 2, above which there is a warning.
_LARGE_ERROR = 0.2
# entropy_profile takes a state as pure below this entropy
_SMALL_ENTROPY = 5e-11


def _mode_values(state: GaussianState) -> np.ndarray:
    """The L values λ_q in descending order, which rounding errors can make larger than 1."""
    _check_type("state", state, GaussianState)
    return state._singular_values()[::2]


def _with_pure_modes(lam: np.ndarray) -> np.ndarray:
    """The same values with exactly 1 for the modes that are pure up to rounding errors."""
    return np.where(lam > 1 - _ROUNDING, 1.0, lam)


def _entropy_of_modes(lam: np.ndarray, alpha: float) -> float:
    """
    Sum over the modes of their Rényi entropies. The modes with λ_q >= 1 contribute zero.

    With p <= 1/2 the smaller probability of a mode and r = p / (1 - p), the entropy is

        -ln(1 - p) + ln[1 + p (r^(alpha-1) - 1)] / (1 - alpha)

    whose two terms are never negative: there is no cancellation, also for alpha close to 1.
    """
    p = (1 - lam) / 2
    p = p[p > 0]
    log_empty = np.log1p(-p)
    log_ratio = np.log(p) - log_empty
    entropies = -log_empty
    if alpha == 1:
        entropies -= p * log_ratio
    elif not math.isinf(alpha):
        entropies += np.log1p(p * np.expm1((alpha - 1) * log_ratio)) / (1 - alpha)
    return float(entropies.sum())


def entropy_vn(state: GaussianState, base: float = np.e) -> float:
    """
    Von Neumann entropy -Tr(ρ ln ρ).

        S = -sum_q [p_q ln p_q + (1 - p_q) ln(1 - p_q)],    p_q = (1 + λ_q) / 2

    where the λ_q are the L singular values of the covariance matrix M, one for each pair. The
    cost is O(L^3).

    The entropy of a part of the chain is that of its reduced state, given by
    `GaussianState.ptrace`. If the state of the whole chain is pure it is the entanglement entropy
    of this part with the rest; if it is mixed it is not a measure of entanglement.

    For a block of neighboring sites, anywhere in the chain, it is also the entropy of the spins.
    For sites that are not neighbors it is the entropy of the fermions of these sites, which
    differs in general from that of the spins; there is no warning.

    The result is never negative, and for a pure state it vanishes within the rounding errors.

    Parameters
    ----------
    state : GaussianState
        State, pure or mixed.
    base : {e, 2}
        Base of the logarithm, the natural one by default.

    Returns
    -------
    entropy : float
        The entropy.

    Examples
    --------
    The entanglement entropy of the first 4 sites, and that of the sites 2 and 3, in bits:

    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 1.0, pbc=False))
    >>> round(quantum_info.entropy_vn(state.ptrace(range(4))), 4)
    0.3572
    >>> round(quantum_info.entropy_vn(state.ptrace([2, 3]), base=2), 4)
    0.7562
    """
    lam = _mode_values(state)
    if base not in (np.e, 2):
        raise ValueError(f"base must be e or 2, got {base!r}")
    return _entropy_of_modes(lam, 1.0) / math.log(base)


def entropy_renyi(state: GaussianState, alpha: float) -> float:
    """
    Rényi entropy ln Tr(ρ^alpha) / (1 - alpha), with the natural logarithm.

        S_alpha = sum_q ln[p_q^alpha + (1 - p_q)^alpha] / (1 - alpha),    p_q = (1 + λ_q) / 2

    where the λ_q are the L singular values of the covariance matrix M, one for each pair. The
    cost is O(L^3). The special values of alpha are the limits of this formula:

    - alpha = 0: the logarithm of the rank of ρ, ln 2 for each mode with λ_q < 1;
    - alpha = 1: the von Neumann entropy of `entropy_vn`;
    - alpha = inf: minus the logarithm of the largest eigenvalue of ρ.

    Values of alpha close to 1 are computed without loss of precision. As for `entropy_vn`, for
    sites that are not neighbors the result is the entropy of the fermions, and not in general
    that of the spins.

    For alpha < 1 the entropy is very sensitive to the modes that are almost pure: a mode with
    1 - λ_q = δ contributes about (δ/2)^alpha / (1 - alpha). The modes with δ < 1e-13, the level of
    the rounding errors of M, are taken as pure, so that a pure state has entropy 0. Larger errors
    are not removed: after many calls of `GaussianState.evolve` a pure state has a small positive
    entropy for alpha < 1, and alpha = 0 counts its modes as mixed. `dynamics.sesolve` instead keeps
    a pure state pure.

    Parameters
    ----------
    state : GaussianState
        State, pure or mixed.
    alpha : float
        Order of the entropy, from 0 to infinity (`np.inf`) included.

    Returns
    -------
    entropy : float
        The entropy.

    Examples
    --------
    The entropy with alpha = 2 is minus the logarithm of the purity:

    >>> import math
    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.thermal(IsingChain(8, 1.0, 1.0, pbc=False), beta=1.0)
    >>> round(quantum_info.entropy_renyi(state, 2), 4), round(-math.log(state.purity()), 4)
    (1.827, 1.827)
    """
    lam = _mode_values(state)
    alpha = _real("alpha", alpha)
    if not alpha >= 0:
        raise ValueError(f"alpha must be between 0 and infinity, got {alpha}")
    return _entropy_of_modes(_with_pure_modes(lam) if alpha < 1 else lam, alpha)


def entropy_mutual(
    state: GaussianState,
    selA: int | Iterable[int],
    selB: int | Iterable[int],
    base: float = np.e,
) -> float:
    """
    Mutual information S(A) + S(B) - S(AB) of two sets of sites.

    The three terms are the von Neumann entropies of the reduced states. The cost is O(l^3) for
    l sites in the two sets. Unlike in QuTiP, A and B need not cover the whole chain: the other
    sites are traced out.

    If A, B and their union are blocks of neighboring sites, this is also the mutual information
    of the spins. Otherwise it is that of the fermions, which differs in general from that of the
    spins, and there is a warning. The end of a periodic chain is not an exception: a block with
    the sites L-1 and 0 counts as sites that are not neighbors, since the Jordan-Wigner string
    between them crosses the chain.

    Parameters
    ----------
    state : GaussianState
        State of the chain, pure or mixed.
    selA, selB : int, or list or range of int
        Sites of the two sets, without sites in common.
    base : {e, 2}
        Base of the logarithm, the natural one by default.

    Returns
    -------
    mutual : float
        The mutual information. It is never negative, up to rounding errors.

    Warns
    -----
    UserWarning
        If A, B or their union is not a block of neighboring sites.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.thermal(IsingChain(8, 1.0, 1.0, pbc=False), beta=1.0)
    >>> round(quantum_info.entropy_mutual(state, range(4), range(4, 8)), 4)
    0.2374
    """
    _check_type("state", state, GaussianState)
    A, B = _site_list("selA", selA, state.L), _site_list("selB", selB, state.L)
    if set(A) & set(B):
        raise ValueError(f"selA and selB have sites in common: {sorted(set(A) & set(B))}")
    entropy_A, entropy_B, entropy_AB = (
        entropy_vn(state.ptrace(sites), base) for sites in (A, B, A + B)
    )
    if any(max(sites) - min(sites) >= len(sites) for sites in (A, B, A + B)):
        warnings.warn(
            "selA, selB or their union is not a block of neighboring sites: the result is the "
            "mutual information of the fermions, which differs in general from that of the spins",
            stacklevel=2,
        )
    return entropy_A + entropy_B - entropy_AB


def entropy_profile(state: GaussianState) -> np.ndarray:
    """
    Von Neumann entropies of the first l sites, for l from 1 to L-1.

    The element l-1 is `entropy_vn(state.ptrace(range(l)))`, with the natural logarithm. For a
    pure state it is the entanglement entropy of the two parts of the chain. For a mixed state it
    is the entropy of the block, which is not a measure of entanglement.

    For a pure state each entropy is computed from the smaller of the two parts, which have the same
    one. The cost is O(L^4). The loop over the blocks is compiled with numba and runs in
    parallel; without numba the same loop runs on numpy.

    Parameters
    ----------
    state : GaussianState
        State of the chain, pure or mixed.

    Returns
    -------
    S : np.ndarray
        The L-1 entropies.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.ground(IsingChain(6, 1.0, 1.0, pbc=False))
    >>> quantum_info.entropy_profile(state).round(4)
    array([0.2599, 0.3142, 0.328 , 0.3142, 0.2599])
    """
    _check_type("state", state, GaussianState)
    # The entropies of the two parts of the chain differ at most by that of the whole. A λ_q above 1
    # counts as one below by the same amount: from_covariance accepts both
    lam = 1 - np.abs(1 - _mode_values(state))
    pure = _entropy_of_modes(lam, 1.0) < _SMALL_ENTROPY
    return _entropy_profile(state.covariance, 1 + _fixed_permutation(state.L - 1), pure)


def entanglement_spectrum(state: GaussianState) -> np.ndarray:
    """
    Single-particle entanglement energies z_q of a state, usually a reduced one.

    A Gaussian state is a product over L independent fermionic modes d_q,

        ρ = exp[-sum_q z_q (d†_q d_q - 1/2)] / Z,    Z = prod_q 2 cosh(z_q / 2)

    and this function returns the L values z_q >= 0. The eigenvalues of the matrix W that defines
    the state, ρ = exp(-1/4 sum_mn γ_m W_mn γ_n) / Z, are +z_q and -z_q. They follow from the
    singular values λ_q of the covariance matrix M:

        λ_q = tanh(z_q / 2),    z_q = ln[(1 + λ_q) / (1 - λ_q)]

    The 2^L eigenvalues of ρ are the products of one factor 1 / (1 + exp(-z_q)), if the mode is
    empty, or 1 / (1 + exp(z_q)), if it is full, for each q. For the thermal state of H the z_q
    are 2 beta ε_k, with ε_k in `H.energies`. The cost is O(L^3).

    A pure mode, λ_q = 1, has z_q = inf. A mode is taken as pure if λ_q > 1 - 1e-13, the level of
    the rounding errors of M, so that the finite values are smaller than 30.7. The large ones are
    not precise: an error δ on λ_q gives δ / (1 - λ_q) on z_q.

    As for `entropy_vn`, for sites that are not neighbors this is the spectrum of the fermions,
    and not in general that of the spins.

    Parameters
    ----------
    state : GaussianState
        State, for example `state.ptrace(range(l))`.

    Returns
    -------
    z : np.ndarray
        The L values z_q, in ascending order.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 1.0, pbc=False))
    >>> quantum_info.entanglement_spectrum(state.ptrace(range(3))).round(3)
    array([ 2.091,  7.909, 16.355])
    """
    with np.errstate(divide="ignore"):  # arctanh(1) = inf
        return 2 * np.arctanh(_with_pure_modes(_mode_values(state)[::-1]))


def _root_of_mixedness(state: GaussianState) -> tuple[np.ndarray, np.ndarray]:
    """Eigenvectors and eigenvalues of sqrt(1 + M^2), a matrix that is zero for a pure state."""
    vectors, lam, _ = np.linalg.svd(state.covariance)
    return vectors, np.sqrt(1 - _with_pure_modes(lam) ** 2)


def fidelity(state1: GaussianState, state2: GaussianState) -> float:
    """
    Fidelity Tr sqrt(sqrt(ρ_1) ρ_2 sqrt(ρ_1)) of two states.

        f = [det((1 - M_1 M_2) / 2) prod_j (1 + σ_j)]^(1/4)

    where M_1 and M_2 are the covariance matrices and the σ_j the 2L singular values of
    sqrt(1 + M_2^2) (1 - M_1 M_2)^-1 sqrt(1 + M_1^2), which are between 0 and 1. If one of the two
    states is pure the σ_j vanish, and f is the square root of the overlap Tr(ρ_1 ρ_2). For two
    pure states f = `|<ψ_1|ψ_2>|`. The cost is O(L^3).

    This is the convention of QuTiP. The fidelity of Jozsa, used by other authors, is f^2.

    If 1 - M_1 M_2 is singular the two states are orthogonal, and f = 0. The determinant is
    computed from its logarithm, and does not underflow for long chains.

    Degenerate ground states: `GaussianState.ground(H)` can return the state of either parity, and
    two states of opposite parity are orthogonal. In a scan of a parameter of H pass the same
    `parity` to `ground`, otherwise the fidelity of two close Hamiltonians can be 0 instead of
    almost 1.

    Precision: the square roots amplify the rounding errors of a mode that is almost pure in one
    state and mixed in the other. The modes with 1 - λ_q < 1e-13, with λ_q the singular values of M,
    are taken as pure, so that a pure state has no error of this kind; for a cold thermal state the
    relative error can reach the order of 1e-5. Orthogonal states can give about 1e-8 instead of 0.
    See the theory page on quantum information.

    Parameters
    ----------
    state1, state2 : GaussianState
        States with the same number of sites. Their order does not matter.

    Returns
    -------
    fidelity : float
        The fidelity, between 0 and 1.

    Examples
    --------
    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 0.5, pbc=True))
    >>> other = GaussianState.ground(IsingChain(8, 1.0, 0.8, pbc=True))
    >>> round(quantum_info.fidelity(state, other), 4)
    0.9525
    >>> round(quantum_info.fidelity(state, other) ** 2, 4), round(state.overlap(other), 4)
    (0.9073, 0.9073)
    """
    _check_type("state1", state1, GaussianState)
    _check_type("state2", state2, GaussianState)
    _check_same_size(state1, state2)
    vectors1, root1 = _root_of_mixedness(state1)
    vectors2, root2 = _root_of_mixedness(state2)
    matrix = np.eye(2 * state1.L) - state1.covariance @ state2.covariance
    try:
        inverse = np.linalg.solve(matrix, vectors1 * root1)
    except np.linalg.LinAlgError:  # orthogonal states
        return 0.0
    sigma = np.linalg.svd(root2[:, None] * (vectors2.T @ inverse), compute_uv=False)
    log_determinant = np.linalg.slogdet(matrix / 2)[1]
    log_fidelity = (log_determinant + np.log1p(np.minimum(sigma, 1.0)).sum()) / 4
    return min(math.exp(log_fidelity), 1.0)


def stabilizer_entropy(
    state: GaussianState,
    alpha: float = 1,
    *,
    shots: int = 1000,
    rng: np.random.Generator | int | None = None,
) -> tuple[float, float]:
    """
    Stabilizer entropy of order 1 or 2, also called magic, by sampling products of Pauli matrices.

        S_1 = -<ln <Q>^2>,    S_2 = -ln <<Q>^2>

    Here Q is a product of Pauli matrices, one of the 4^L of the chain, and the outer averages are
    over random Q with probability p(Q) = <Q>^2 / sum_Q' <Q'>^2. For a pure state p(Q) = <Q>^2 / 2^L,
    and S_alpha = ln(sum_Q p(Q)^alpha) / (1 - alpha) - L ln 2 is the usual stabilizer Rényi entropy
    M_alpha of the spins, with the natural logarithm. It is zero for the stabilizer states, those that
    Clifford gates prepare from a product state along z, and positive for the other pure states.

    Up to a phase, a Q is a product of the Majorana operators in a set I, and <Q>^2 = Pf(M_I)^2, with
    M_I the block of the covariance matrix M. The sets are drawn one operator at a time with their
    exact probability, without a Markov chain: the samples are independent. The cost is O(L^3) for
    each of them. The loop over the samples is compiled with numba and runs in parallel; the result
    for a given seed does not depend on the number of threads. See the theory page on quantum
    information.

    For a mixed state it is zero only if every <Q> is 0, 1 or -1. It is then not a measure of magic:
    it can be positive for a mixture of stabilizer states, such as the thermal state of spins in a
    field along z.

    For a block of neighboring sites, anywhere in the chain, `state.ptrace(sites)` gives the stabilizer
    entropy of the spins. For sites that are not neighbors it is that of the fermions of these
    sites, which differs in general from that of the spins; there is no warning.

    Parameters
    ----------
    state : GaussianState
        State, pure or mixed.
    alpha : {1, 2}
        Order of the entropy.
    shots : int
        Number of samples, at least 2. The error decreases as its inverse square root.
    rng : np.random.Generator or int, optional
        Random generator, or its seed.

    Returns
    -------
    entropy : float
        The estimate of the entropy.
    error : float
        Its statistical error, one standard deviation, estimated from the same samples. For
        alpha = 2 it is the relative error of the average of <Q>^2, whose logarithm is taken.

    Warns
    -----
    RuntimeWarning
        For alpha = 2, if the relative error of the average is above 0.2.

    Notes
    -----
    For alpha = 1 the estimate has no bias. For the ground state of a critical Ising chain with 200
    sites the error of 1000 samples is 0.3 % of the entropy.

    If almost all the strings have the same average, as close to a stabilizer state or to the maximally
    mixed one, the others may not be drawn, for both orders: an entropy below about 10 / shots is not
    resolved, and its error can be zero or much too small, without a warning.

    For alpha = 2 a few rare strings, with a large <Q>^2, dominate the average of a long chain, and
    the number of samples can grow exponentially with L. If they are not in the sample the entropy is too
    large and the error too small. With 1000 samples the warning appears from about 40 sites in the
    ground state of a critical Ising chain, and from 30 in its thermal state with beta = 1. Without a
    warning the error can still be too small: increase `shots` and check that the result does not
    become smaller, or use alpha = 1.

    Examples
    --------
    The critical Ising chain, and a state where all the spins are up:

    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.ground(IsingChain(50, 1.0, 1.0, pbc=False))
    >>> entropy, error = quantum_info.stabilizer_entropy(state, shots=2000, rng=0)
    >>> print(f"{entropy:.2f} +- {error:.2f}")
    18.44 +- 0.08
    >>> state = GaussianState.ground(IsingChain(50, 0.0, 1.0, pbc=False))
    >>> entropy, error = quantum_info.stabilizer_entropy(state, rng=0)
    >>> print(f"{entropy:.2f} +- {error:.2f}")
    0.00 +- 0.00
    """
    _check_type("state", state, GaussianState)
    alpha = _real("alpha", alpha)
    if alpha not in (1, 2):
        raise ValueError(f"alpha must be 1 or 2, got {alpha!r}")
    shots = _integer("shots", shots)
    if shots < 2:
        raise ValueError(f"shots must be at least 2, got {shots}")
    generator = np.random.default_rng(rng)
    M = state.covariance
    K = np.linalg.solve(np.eye(2 * state.L) + M, M)
    log_p = np.concatenate(
        [
            _log_probabilities(
                K, generator.random((min(_SHOTS_AT_A_TIME, shots - done), 2 * state.L))
            )
            for done in range(0, shots, _SHOTS_AT_A_TIME)
        ]
    )
    log_determinant = np.log1p(_mode_values(state) ** 2).sum()  # ln det(1 + M)
    x = np.maximum(-log_p - log_determinant, 0)  # -ln(<Q>^2), without negative rounding errors
    if alpha == 1:
        return float(x.mean()), float(x.std(ddof=1) / math.sqrt(shots))
    lowest = x.min()
    squares = np.exp(lowest - x)  # <Q>^2 over the largest one, which could underflow
    average = squares.mean()
    error = float(squares.std(ddof=1) / math.sqrt(shots) / average)
    if error > _LARGE_ERROR:
        warnings.warn(
            f"the relative error of the average is {error:.2g}: a few strings of the sample dominate "
            "it, and the entropy and its error are not reliable. Use more shots, or alpha = 1",
            RuntimeWarning,
            stacklevel=2,
        )
    return float(lowest - np.log(average)), error
