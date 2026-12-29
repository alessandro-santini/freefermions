"""
Entropies, entanglement spectrum and fidelity of Gaussian states, pure and mixed.

The functions act on a GaussianState. The entropies of a part of the chain are those of its
reduced state, `state.ptrace(sites)`. All of them follow from the singular values λ_q of the
covariance matrix M: the mode q of the state is empty with probability (1 + λ_q) / 2 and full with
probability (1 - λ_q) / 2.
"""

import math
import operator
import warnings
from collections.abc import Iterable

import numpy as np

from ._kernels import _entropy_profile, _fixed_permutation
from .states import GaussianState, _check_same_size, _check_type

# A mode is taken as pure if 1 - λ_q is below this value. In a computed pure state 1 - λ_q is 1e-15
# or less for almost all the modes, but it was measured up to 4e-14 for the mode of lowest energy
# of random Hamiltonians, for L from 1 to 400. It is not the tolerance of GaussianState.is_pure,
# which is much larger: a cold thermal state can have all its 1 - λ_q between the two.
_ROUNDING = 1e-13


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

    For a block of neighbouring sites, anywhere in the chain, it is also the entropy of the spins.
    For sites that are not neighbours it is the entropy of the fermions of these sites, which
    differs in general from that of the spins. A state does not remember from which sites it comes,
    so that there is no warning here.

    The rounding errors are about 1e-14 for each mode, and the result is never negative: for a pure
    state it is between 0 and about 1e-12 for L up to 400.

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

    >>> from freefermions import GaussianState, XYHamiltonian, quantum_info
    >>> state = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 1.0, pbc=False))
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
    sites that are not neighbours the result is the entropy of the fermions, and not in general
    that of the spins.

    For alpha < 1 the entropy is very sensitive to the modes that are almost pure: a mode with
    1 - λ_q = δ contributes about (δ/2)^alpha / (1 - alpha). The modes with δ < 1e-13, the level of
    the rounding errors of M, are therefore taken as pure, so that a pure state has entropy 0. If
    such a mode is not pure, what is neglected is at most 4.5e-7 for alpha = 1/2, and more for a
    smaller alpha. For cold thermal states with L = 400 the error at alpha = 1/2 is about 2e-5.

    The rounding errors of many operations are not removed. After repeated calls of
    `GaussianState.evolve` a pure state has 1 - λ_q above 1e-13 in some modes: for L = 100 this
    happens after some tens of calls. The entropy with alpha = 1/2 is then about 2e-5 after 100
    calls and 7e-5 after 1e4, and alpha = 0 counts these modes as mixed.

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
    >>> from freefermions import GaussianState, XYHamiltonian, quantum_info
    >>> state = GaussianState.thermal(XYHamiltonian(8, 1.0, 0.0, 1.0, pbc=False), beta=1.0)
    >>> round(quantum_info.entropy_renyi(state, 2), 4), round(-math.log(state.purity()), 4)
    (1.827, 1.827)
    """
    lam = _mode_values(state)
    alpha = float(alpha)
    if not alpha >= 0:
        raise ValueError(f"alpha must be between 0 and infinity, got {alpha}")
    return _entropy_of_modes(_with_pure_modes(lam) if alpha < 1 else lam, alpha)


def _site_list(name: str, sel: int | Iterable[int]) -> list[int]:
    try:
        return [operator.index(site) for site in (sel if isinstance(sel, Iterable) else [sel])]
    except TypeError:
        raise TypeError(
            f"{name} must be an integer, or a list or range of integers, got {sel!r}"
        ) from None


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

    If A, B and their union are blocks of neighbouring sites, this is also the mutual information
    of the spins. Otherwise it is that of the fermions, which differs in general from that of the
    spins, and there is a warning. The end of a periodic chain is not an exception: a block with
    the sites L-1 and 0 counts as sites that are not neighbours, since the Jordan-Wigner string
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
        If A, B or their union is not a block of neighbouring sites.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian, quantum_info
    >>> state = GaussianState.thermal(XYHamiltonian(8, 1.0, 0.0, 1.0, pbc=False), beta=1.0)
    >>> round(quantum_info.entropy_mutual(state, range(4), range(4, 8)), 4)
    0.2374
    """
    _check_type("state", state, GaussianState)
    A, B = _site_list("selA", selA), _site_list("selB", selB)
    if set(A) & set(B):
        raise ValueError(f"selA and selB have sites in common: {sorted(set(A) & set(B))}")
    entropy_A, entropy_B, entropy_AB = (
        entropy_vn(state.ptrace(sites), base) for sites in (A, B, A + B)
    )
    if any(max(sites) - min(sites) >= len(sites) for sites in (A, B, A + B)):
        warnings.warn(
            "selA, selB or their union is not a block of neighbouring sites: the result is the "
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

    The cost is O(L^4). The loop over the blocks is compiled with numba and runs in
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
    >>> from freefermions import GaussianState, XYHamiltonian, quantum_info
    >>> state = GaussianState.ground(XYHamiltonian(6, 1.0, 0.0, 1.0, pbc=False))
    >>> quantum_info.entropy_profile(state).round(4)
    array([0.2599, 0.3142, 0.328 , 0.3142, 0.2599])
    """
    _check_type("state", state, GaussianState)
    # copies: the arrays of a state are read-only, and numba would compile the loop once more
    return _entropy_profile(state.G.copy(), state.F.copy(), 1 + _fixed_permutation(state.L - 1))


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
    the rounding errors of M: the finite values are then smaller than 30.7. A rounding error δ on
    λ_q, typically 1e-15, gives an error δ / (1 - λ_q) on z_q: it is about 1e-5 for z_q = 23.7 and
    1e-2 for z_q = 30.

    As for `entropy_vn`, for sites that are not neighbours this is the spectrum of the fermions,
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
    >>> from freefermions import GaussianState, XYHamiltonian, quantum_info
    >>> state = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 1.0, pbc=False))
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

    Precision:

    - Between a state and itself, or two states close to each other, the error is below 1e-13
      for L = 100 and about 2e-12 for L = 400.
    - The square roots amplify the errors of a mode that is almost pure in one state and mixed in
      the other. The modes with 1 - λ_q < 1e-13, with λ_q the singular values of M, are taken as
      pure: this is the level of the rounding errors, and a pure state has no error of this kind.
      For a mode that is not pure it neglects at most 2.3e-7 in ln f. Between a cold and a warm
      thermal state the relative error of f is up to 5e-7 for L = 100 and 2e-6 for L = 400.
    - After repeated calls of `GaussianState.evolve` a pure state has 1 - λ_q above 1e-13 in some
      modes, and it is taken as it is. For L = 100 the relative error of f with a warm thermal
      state is 6e-6 after 100 calls and 2e-5 after 1e4.
    - Orthogonal states can give a value of about 1e-8 instead of 0. For states that are almost
      orthogonal 1 - M_1 M_2 is almost singular, and the relative error of f is larger.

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
    >>> from freefermions import GaussianState, XYHamiltonian, quantum_info
    >>> state = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 0.5))
    >>> other = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 0.8))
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
