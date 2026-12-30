"""
Entropies, entanglement, distance and magic of Gaussian states.

The functions act on a GaussianState. The entropies of a part of the chain are those of its
reduced state, `state.ptrace(sites)`. All of them, except the stabilizer entropies, which are
computed by sampling, follow from the singular values λ_q of the
covariance matrix M: the mode q of the state is empty with probability (1 + λ_q) / 2 and full with
probability (1 - λ_q) / 2.
"""

import itertools
import math
import warnings
from collections.abc import Iterable

import numpy as np

from ._kernels import _entropy_profile, _fixed_permutation, _log_probabilities
from .core import (
    FermionicHamiltonian,
    PeriodicSpinChain,
    _antidiagonal_blocks,
    _singular_vectors,
)
from .states import (
    _PURITY_TOLERANCE,
    GaussianState,
    _block_of_sites,
    _check_hamiltonian,
    _check_same_size,
    _check_type,
    _definite_parity,
    _hamiltonian_of_parity,
    _integer,
    _is_block,
    _majorana_components,
    _real,
    _rounding,
    _site_list,
    _thermal_modes,
)

# A mode is taken as pure if 1 - λ_q is below this value. The pure states built by GaussianState
# have 1 - λ_q of about 1e-14 at most, measured for L up to 900. The tolerance of
# GaussianState.is_pure is much larger: a cold thermal state can have all its 1 - λ_q between the two.
_ROUNDING = 1e-13
# Number of strings that stabilizer_entropy draws together: it bounds the memory of the random numbers.
_SHOTS_AT_A_TIME = 1000
# Relative error of the average of stabilizer_entropy, for alpha = 2, above which there is a warning.
_LARGE_ERROR = 0.2
# entropy_renyi_spin computes 4^(n - 1) determinants for n blocks
_MOST_BLOCKS = 8
# entropy_profile takes a state as pure below this entropy
_SMALL_ENTROPY = 5e-11


def _mode_values(state: GaussianState) -> np.ndarray:
    """The L values λ_q in descending order, which rounding errors can make larger than 1."""
    _check_type("state", state, GaussianState)
    return state._singular_values()[::2]


def _with_pure_modes(lam: np.ndarray) -> np.ndarray:
    """The same values with exactly 1 for the modes that are pure up to rounding errors."""
    return np.where(lam > 1 - _ROUNDING, 1.0, lam)


def _normal_modes(state: GaussianState) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Real vectors x_q and y_q, as columns, and λ_q >= 0 with M = sum_q λ_q (x_q y_q^T - y_q x_q^T).

    The 2L vectors are orthonormal, also where the λ_q are equal or vanish.
    """
    first, second, C = _antidiagonal_blocks(np.array(state.covariance))
    f, lam, g = _singular_vectors(C)
    return first @ f, second @ g, lam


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
    differs in general from that of the spins, and `ptrace` gives a warning.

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
    that of the spins, which `entropy_renyi_spin` gives for alpha = 2.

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


def entropy_renyi_spin(state: GaussianState, sel: int | Iterable[int], alpha: float = 2) -> float:
    """
    Rényi entropy of order 2 of the spins of any sites, -ln Tr(ρ^2), with the natural logarithm.

    Here ρ is the reduced state of the spins of the sites `sel`, such as two separate
    blocks. It is not Gaussian if the sites are not neighbors, because the spin operators that act on
    two blocks contain the Jordan-Wigner string of the sites in between. For this reason the function
    takes the state of the whole chain, and not a reduced state. If the sites are a block of
    neighbors the result is `entropy_renyi(state.ptrace(sel), 2)`.

    The purity is the sum of the squared averages of the products of Pauli matrices of the sites. For
    n blocks of neighboring sites it is a sum of 4^(n - 1) determinants, each with a cost of O(l^3) for
    l sites, those between the blocks included: milliseconds for two blocks of 50 sites, several seconds
    for 8 blocks of 15. See the theory page on quantum information.

    Parameters
    ----------
    state : GaussianState
        State of the whole chain, pure or mixed.
    sel : int, or list or range of int
        Sites whose entropy is computed, from 0 to L-1, without repetitions, in any order. They can
        form at most 8 blocks of neighboring sites. The sites L-1 and 0 are not neighbors, also in a
        periodic chain.
    alpha : {2}
        Order of the entropy. Only the order 2 is available.

    Returns
    -------
    entropy : float
        The entropy.

    Examples
    --------
    Two blocks of 10 sites in a critical Ising chain. The entropy of the fermions is different:

    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.ground(IsingChain(100, 1.0, 1.0))
    >>> sites = [*range(30, 40), *range(60, 70)]
    >>> round(quantum_info.entropy_renyi_spin(state, sites), 4)
    1.1519
    """
    _check_type("state", state, GaussianState)
    if _real("alpha", alpha) != 2:
        raise ValueError(f"alpha must be 2, the only order available for the spins, got {alpha!r}")
    sites = np.array(_site_list("sel", sel, state.L))
    blocks = np.split(sites, np.flatnonzero(np.diff(sites) > 1) + 1)
    n = len(blocks)
    if n > _MOST_BLOCKS:
        raise ValueError(
            f"sel holds {n} separate blocks of neighboring sites, and the cost grows as 4^{n - 1}: "
            f"at most {_MOST_BLOCKS} are possible"
        )
    signs, logs = [], []
    # odd[j] = 1 if the products have an odd number of Majorana operators in the block j. The number
    # in the last block follows, since the total is even.
    for odd in itertools.product((0, 1), repeat=n - 1):
        between = [
            np.arange(left[-1] + 1, right[0])
            for left, right, number in zip(blocks, blocks[1:], np.cumsum(odd), strict=False)
            if number % 2  # these products contain the string of the sites between the two blocks
        ]
        kept = np.concatenate([*blocks, *between])
        M = _block_of_sites(state.covariance, list(kept))
        D = np.diag(np.repeat(np.arange(len(kept)) < len(sites), 2).astype(float))
        for x in itertools.product((1, -1), repeat=n - 1):
            of_blocks = np.repeat([*x, 1], [len(block) for block in blocks])
            rows = np.repeat(np.append(of_blocks, np.ones(len(kept) - len(sites))), 2)
            sign, log = np.linalg.slogdet(D + rows[:, None] * M)
            signs.append(sign * np.prod(np.power(x, odd)))
            logs.append(log)
    # The first determinant, det(1 + M), is at least 1: logs has a finite maximum
    largest = max(logs)
    total = np.dot(signs, np.exp(np.array(logs) - largest))
    return max(float((n - 1 + len(sites)) * math.log(2) - largest - math.log(total)), 0.0)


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
    all_sites = (A, B, sorted(A + B))
    # not with ptrace, which has its own warning
    entropy_A, entropy_B, entropy_AB = (
        entropy_vn(state._new(_block_of_sites(state.covariance, sites)), base)
        for sites in all_sites
    )
    if not all(_is_block(sites) for sites in all_sites):
        warnings.warn(
            "selA, selB or their union is not a block of neighboring sites: the result is the "
            "mutual information of the fermions, which differs in general from that of the spins",
            stacklevel=2,
        )
    return entropy_A + entropy_B - entropy_AB


def entropy_relative(state1: GaussianState, state2: GaussianState, base: float = np.e) -> float:
    """
    Relative entropy S(ρ||σ) = Tr[ρ (ln ρ - ln σ)] of the states ρ = `state1` and σ = `state2`.

        S(ρ||σ) = -S(ρ) - sum_q [(1 - n_q) ln((1 + λ_q) / 2) + n_q ln((1 - λ_q) / 2)]

    where S(ρ) is the von Neumann entropy, the λ_q are the singular values of the covariance matrix of
    σ, and n_q is the average occupation in ρ of the mode q of σ. The cost is O(L^3).

    It is zero if the two states are equal and positive otherwise. It is not symmetric. For σ the
    product of the reduced states of two parts of the chain it is their mutual information.

    If σ has a mode that is empty with certainty, λ_q = 1, and this mode is occupied in ρ, the result
    is infinite, as in QuTiP. So a pure σ gives infinity, unless ρ is the same state. Within the
    rounding errors, a mode of σ is taken as empty if λ_q > 1 - 1e-13, and as occupied in ρ if
    n_q > 1e-10, the tolerance of `GaussianState.is_pure`.

    If σ is the reduced state of a ground state, the exact value is finite, and can be small also
    where the result is infinite. From about 5 or 6 sites on some modes of a critical chain have
    λ_q > 1 - 1e-13, and double precision cannot tell them from pure ones: the same holds for the
    modes of a cold thermal state with 2 beta ε_k > 30.6. If σ has other modes that are mixed, a
    warning gives a lower bound of the exact value. For such blocks compare the states with `fidelity`,
    or use thermal states.

    Precision: each mode of σ gives an error of about 1e-16 exp(z_q) n_q, and a few times more at
    worst. For n_q close to 1/2 it is about 1e-6 at z_q = 23 and 1e-3 at z_q = 30, without a warning.

    For a block of neighboring sites, anywhere in the chain, it is also the relative entropy of the
    spins. For sites that are not neighbors it is that of the fermions of these sites, which differs in
    general from that of the spins.

    Parameters
    ----------
    state1, state2 : GaussianState
        The states ρ and σ, pure or mixed, with the same number of sites.
    base : {e, 2}
        Base of the logarithm, the natural one by default.

    Returns
    -------
    rel_ent : float
        The relative entropy, 0 or larger, and possibly `inf`. A negative rounding error is set
        to 0, as in QuTiP.

    Warns
    -----
    RuntimeWarning
        If the result is infinite and only some modes of σ are pure within the rounding errors, as in
        the reduced state of a ground state.

    Examples
    --------
    Two temperatures, and a pure state as second argument:

    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> H = IsingChain(8, 1.0, 1.0, pbc=False)
    >>> warm, cold = GaussianState.thermal(H, beta=0.5), GaussianState.thermal(H, beta=1.0)
    >>> round(quantum_info.entropy_relative(cold, warm), 4)
    0.4836
    >>> quantum_info.entropy_relative(warm, GaussianState.ground(H))
    inf
    """
    _check_type("state1", state1, GaussianState)
    _check_type("state2", state2, GaussianState)
    _check_same_size(state1, state2)
    entropy = entropy_vn(state1, base)
    x, y, lam = _normal_modes(state2)
    occupations = (1 - (x * (state1.covariance @ y)).sum(axis=0)) / 2
    mixed = lam <= 1 - _ROUNDING
    n, p = occupations[mixed], (1 - lam[mixed]) / 2
    cross_entropy = -float(((1 - n) * np.log1p(-p) + n * np.log(p)).sum())
    pure = occupations[~mixed]
    if pure.max(initial=0) <= _PURITY_TOLERANCE:
        return max(cross_entropy / math.log(base) - entropy, 0.0)
    if mixed.any():
        z = math.log(2 / _ROUNDING)
        bound = (cross_entropy + z * float(pure.sum())) / math.log(base) - entropy
        warnings.warn(
            f"{len(pure)} of the {state2.L} modes of state2, with energies z_q above {z:.1f}, cannot be told "
            "from pure ones in double precision, and they are not empty in state1: the result is inf, "
            f"but the exact value can be finite, and it is at least about {bound:.4g}",
            RuntimeWarning,
            stacklevel=2,
        )
    return math.inf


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


def entanglement_hamiltonian(state: GaussianState) -> FermionicHamiltonian:
    """
    Entanglement Hamiltonian H_E of a state, usually a reduced one: ρ = exp(-H_E) / Z.

    H_E is quadratic in the fermions, and its matrices A and B hold the couplings of the sites. Its
    energies are half of the values z_q of `entanglement_spectrum`. As every `FermionicHamiltonian` it
    has no additive constant:

        H_E = sum_q ε_q (2 η†_q η_q - 1),    ε_q = z_q / 2,    Z = prod_q 2 cosh(ε_q)

    `GaussianState.thermal(H_E, 1)` is the state again, and for the thermal state of H the result is
    beta H. The cost is O(L^3).

    A pure mode has infinite energy. As in `entanglement_spectrum`, a mode is taken as pure if
    λ_q > 1 - 1e-13, that is z_q > 30.6, the level of the rounding errors of the covariance matrix. If
    all the modes are pure there is an error. If only some are, their z_q are set to 30.6, with a
    warning: H_E still gives back the state within 1e-13.

    Precision: the rounding errors of the state, about 1e-16, become errors of about 1e-16 exp(z_q) on
    the couplings of the sites where the mode q is: 1e-8 for z_q = 20, and 1e-3 for z_q = 30. In a
    block of a ground state the modes with large z_q are far from the cut, and there the couplings are
    not reliable. In a critical chain cut in two halves, with the Hamiltonian of `IsingChain` or
    `XYChain`, those of the first two sites from the cut are right within 1 %, and those of the third
    within 10 %. The warning appears for blocks of 5 to 20 sites or longer. See the theory page on
    quantum information.

    A pure state with errors above 1e-13, after many calls of `GaussianState.evolve` or saved with few
    decimals, counts as mixed, and its H_E has no meaning. `state.is_pure` is True up to 1e-10.

    For a block of neighboring sites, anywhere in the chain, H_E is also the entanglement Hamiltonian
    of the spins of the block. For sites that are not neighbors it is that of the fermions of these
    sites, which differs in general from that of the spins.

    Parameters
    ----------
    state : GaussianState
        A mixed state, for example `state.ptrace(range(l))`.

    Returns
    -------
    H_E : FermionicHamiltonian
        The entanglement Hamiltonian.

    Warns
    -----
    RuntimeWarning
        If some modes are pure within the rounding errors, and others are not.

    Examples
    --------
    The first 4 sites of a critical Ising chain. The field on each site, in the diagonal of A,
    decreases towards the cut:

    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> state = GaussianState.ground(IsingChain(8, 1.0, 1.0, pbc=False))
    >>> H_E = quantum_info.entanglement_hamiltonian(state.ptrace(range(4)))
    >>> H_E.A.diagonal().real.round(2)
    array([8.51, 7.1 , 4.55, 1.56])
    """
    _check_type("state", state, GaussianState)
    x, y, lam = _normal_modes(state)
    pure = int((lam > 1 - _ROUNDING).sum())
    if pure == state.L:
        raise ValueError(
            "the state is pure, and its entanglement Hamiltonian is infinite: give a mixed state, such "
            "as the reduced state of a block, state.ptrace(sites)"
        )
    z = 2 * np.arctanh(np.minimum(lam, 1 - _ROUNDING))
    if pure:
        warnings.warn(
            f"{pure} of the {state.L} modes cannot be told from pure ones in double precision, and their "
            f"energies z_q are set to {z.max():.1f}. In a block of a ground state only the couplings of the first "
            "two or three sites from the cut can be trusted: see the docstring",
            RuntimeWarning,
            stacklevel=2,
        )
    # W = i X, and the elements of A and B follow from c_j = (a_j + i b_j) / 2
    X = (x * z) @ y.T
    X = X - X.T
    aa, ab, ba, bb = X[0::2, 0::2], X[0::2, 1::2], X[1::2, 0::2], X[1::2, 1::2]
    A, B = (ab - ba + 1j * (aa + bb)) / 4, (1j * (aa - bb) - ab - ba) / 4
    return FermionicHamiltonian(A, B)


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


def _fisher_of_generator(state: GaussianState, G: FermionicHamiltonian) -> float:
    """The quantum Fisher information of the states exp(-i G θ) ρ exp(i G θ)."""
    g, vectors = np.linalg.eigh(1j * state.covariance)
    g = np.sign(g) * _with_pure_modes(np.abs(g))
    # dΓ/dθ = [N, Γ], with N the matrix of the evolution with G
    N = _majorana_components(_majorana_components(G.bdg_matrix).conj().T).imag
    elements = np.abs(vectors.conj().T @ N @ vectors) * (g - g[:, None])
    denominators = 1 - np.outer(g, g)
    # two pure modes, with g_a g_b = 1, do not contribute
    terms = np.divide(
        elements**2, denominators, out=np.zeros_like(elements), where=denominators > 0
    )
    return float(terms.sum() / 2)


def _holes(particles: np.ndarray) -> np.ndarray:
    """The partners (v*, u*) of BdG vectors (u, v), given as columns."""
    u, v = np.split(particles, 2)
    return np.vstack([v, u]).conj()


def _stays_degenerate(H: FermionicHamiltonian, H1: FermionicHamiltonian, level: float) -> bool:
    """Whether a small multiple of H1 moves all the modes of H with this energy together."""
    distances = np.abs(H.bdg_eigenvalues - level)
    others = distances[distances > _rounding(H)]
    # 1e-2 of the distance from the next level: they do not cross, and a splitting of high order is seen
    small = 1e-2 * (others.min() if others.size else 1.0)
    x = small / (H1.energies.max() or 1.0)
    moved = FermionicHamiltonian(H.A + x * H1.A, H.B + x * H1.B)
    near = moved.bdg_eigenvalues[np.abs(moved.bdg_eigenvalues - level) < 2 * small]
    return bool(np.ptp(near) <= _rounding(moved))


def _fisher_of_ground_state(H: FermionicHamiltonian, H1: FermionicHamiltonian) -> float:
    """
    The quantum Fisher information of the ground states of H + θ H1, at θ = 0.

    If H is a sector of a periodic chain they are its lowest states with the parity of the sector.
    """
    rounding = _rounding(H)
    energies, particles = H.energies, np.vstack([H.U, H.V])
    # with the other parity the lowest state has one excitation, of the mode 0
    excited = H.parity is not None and H.parity != H.vacuum_parity()
    level = energies[0] if excited else 0.0
    n = int((energies - level <= rounding).sum())  # modes that can be excited or not at no cost
    if n > 1:  # another choice of these modes, a random one, so that no element vanishes by chance
        rng = np.random.default_rng(0)
        chosen = particles[:, :n]
        if level > rounding:
            particles[:, :n] = (
                chosen @ np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
            )
        else:  # the modes of zero energy mix with their holes too, as 2n real vectors do
            holes = _holes(chosen)
            real = np.hstack([chosen + holes, -1j * (chosen - holes)]) / 2
            rotation = np.linalg.qr(rng.normal(size=(2 * n, 2 * n)))[0]
            rotation[:, 0] *= np.linalg.det(rotation)  # 1 or -1: the vacuum keeps its parity
            real = real @ rotation
            particles[:, :n] = real[:, :n] + 1j * real[:, n:]

    def value(modes: list[int]) -> float:
        """The result for the state with excitations of these modes, exchanged with their holes."""
        w, half_costs = particles.copy(), energies.copy()
        w[:, modes] = _holes(w[:, modes])
        half_costs[modes] *= -1
        elements = w.conj().T @ H1.bdg_matrix @ _holes(w)
        elements = np.abs(elements - elements.T) / 2
        costs = half_costs[:, None] + half_costs
        ratios = np.divide(elements, costs, out=np.zeros_like(costs), where=costs > rounding)
        return 2 * float((ratios**2).sum())

    if n == 0:
        return value([])
    if level > rounding:
        values = [value([k]) for k in range(n)]
    elif n == 1 and H.parity is not None:
        return value([0] if excited else [])
    else:
        # a state and the one with all these modes exchanged, for each parity: see the theory page
        pairs = [([], list(range(n))), ([0], list(range(1, n)))]
        if H.parity is not None:
            pairs = [pairs[excited]]
        elif n == 1:
            pairs = [pairs[0]]
        values = [value(modes) for pair in pairs for modes in pair]
    # differences below 1e-9 (|H1| / |H|)^2 can be rounding errors
    scales = [float(np.abs(X.bdg_matrix).max() ** 2) for X in (H, H1)]
    difference = max(values) - min(values)
    unique = difference * scales[0] <= 1e-6 * max(values) * scales[0] + 1e-9 * scales[1]
    if n == 1 and not unique:
        warnings.warn(
            "the ground state of H is not unique: a mode of zero energy can be empty or full, and the two "
            f"states have opposite parity. The result {values[0]:.6g} is for the state "
            f"GaussianState.ground(H), and for the other one it is {values[1]:.6g}",
            RuntimeWarning,
            stacklevel=3,
        )
    if n > 1 and not (unique and _stays_degenerate(H, H1, level)):
        raise ValueError(
            "the ground state of H is not unique, and H1 acts in different ways on the states of the lowest "
            "level: their quantum Fisher information is not defined. Add to H a small term that "
            "removes the degeneracy, or give a finite beta"
        )
    return values[0]


def _fisher_of_thermal_state(
    H: FermionicHamiltonian, H1: FermionicHamiltonian, beta: float
) -> float:
    """The quantum Fisher information of the thermal states of H + θ H1, at θ = 0, for a finite beta."""
    energies, x = _thermal_modes(H, beta)
    particles = np.vstack([H.U, H.V])
    exponentials = np.exp(-x)
    norms = np.sqrt(1 + exponentials**2)
    fisher = 0.0
    with np.errstate(over="ignore"):  # the exact result can be too large
        for others, differences, factors in (
            (
                particles,
                np.abs(energies[:, None] - energies),
                np.maximum.outer(exponentials, exponentials),
            ),
            (_holes(particles), energies[:, None] + energies, 1.0),
        ):
            elements = np.abs(particles.conj().T @ H1.bdg_matrix @ others)
            u = beta * differences
            slopes = np.divide(
                np.tanh(u), differences, out=np.full_like(u, beta), where=differences > 0
            )
            # factors is sqrt(1 - g_a g_b), with g = tanh(beta e), and never the difference of close numbers
            factors = factors * np.sqrt(2 * (1 + np.exp(-2 * u))) / np.outer(norms, norms)
            fisher += float(((elements * factors * slopes) ** 2).sum())
    return fisher


def quantum_fisher_information(
    state_or_H: GaussianState | FermionicHamiltonian | PeriodicSpinChain,
    H1: FermionicHamiltonian | PeriodicSpinChain,
    *,
    beta: float = np.inf,
) -> float:
    """
    Quantum Fisher information of a family of states ρ(θ) at θ = 0.

        F_Q = 2 sum_ij |<i|dρ/dθ|j>|^2 / (p_i + p_j)

    where p_i and `|i>` are the eigenvalues and the eigenvectors of ρ. H1 is the Hamiltonian that
    multiplies θ, and the first argument tells which family it is:

    - `quantum_fisher_information(state, H1)`: the states exp(-i H1 θ) ρ exp(i H1 θ). For a pure state
      F_Q = 4 (<H1^2> - <H1>^2).
    - `quantum_fisher_information(H, H1)`: the ground states of H + θ H1.
    - `quantum_fisher_information(H, H1, beta=beta)`: the thermal states of H + θ H1 at the inverse
      temperature beta.

    The variance of an estimate of θ from one measurement is at least 1 / F_Q if the estimate has no
    bias. For two states at a small distance d in θ, fidelity^2 = 1 - F_Q d^2 / 4. The derivative of ρ
    is exact, from the modes of H, and no step is needed. The cost is O(L^3).

    Temperature: the thermal states of H against beta itself have the quantum Fisher information
    `quantum_fisher_information(H, H, beta=beta) / beta**2`, the variance of the energy. Against
    T = 1 / beta it is `beta**2 * quantum_fisher_information(H, H, beta=beta)`.

    Parameters
    ----------
    state_or_H : GaussianState, FermionicHamiltonian or PeriodicSpinChain
        A state, pure or mixed, or the Hamiltonian H of the ground states and of the thermal states.
    H1 : FermionicHamiltonian or PeriodicSpinChain
        The Hamiltonian that multiplies θ, with the same number of sites.
    beta : float
        Inverse temperature, from 0 to infinity (`np.inf`), only with a Hamiltonian H. By default
        the states are ground states.

    Returns
    -------
    F_Q : float
        The quantum Fisher information, 0 or larger.

    Warns
    -----
    RuntimeWarning
        If the ground state of H is not unique, and the result depends on the choice.

    Notes
    -----
    Periodic spin chains: with a `PeriodicSpinChain` H the state is `GaussianState.ground(H)`, the ground
    state of the spin chain, and θ does not change its parity. H1 can be a `PeriodicSpinChain`, or a
    `FermionicHamiltonian` that does not cross the boundary, such as a field. The thermal state is not
    Gaussian, and it raises an error. A state needs a definite parity, as in `GaussianState.evolve`.

    Ground states that are not unique: if H has one mode of zero energy, the two lowest states have opposite
    parity. The result is the same for both in an ordered open chain, and there is no warning. If it is
    not, a warning gives the two values, and the result is that of `GaussianState.ground(H)`. In a sector
    of a periodic chain the parity is fixed, and the state is unique. If the lowest level has more states and
    H1 splits it, or gives different values for them, there is an error. For beta = inf the
    states are always ground states, and not the mixtures of `GaussianState.thermal`. The result is
    that of a state at θ = 0: if two levels cross there, as in an XX chain against its field, the
    jump of the ground state from one to the other is not in it.

    Examples
    --------
    The ground state of an Ising chain against its field h, where H1 is the sum of the -Z_i:

    >>> import numpy as np
    >>> from freefermions import GaussianState, IsingChain, quantum_info
    >>> H, H1 = IsingChain(L=8, J=1.0, h=1.0), IsingChain(L=8, J=0.0, h=1.0)
    >>> round(quantum_info.quantum_fisher_information(H, H1), 4)
    4.1407

    Its thermal state, against the field and against beta:

    >>> round(quantum_info.quantum_fisher_information(H, H1, beta=2.0), 4)
    5.1178
    >>> round(quantum_info.quantum_fisher_information(H, H, beta=2.0) / 2.0**2, 4)
    0.3197

    The rotation of all the spins around z by an angle, whose generator is the sum of the Z_i / 2:

    >>> state = GaussianState.ground(H)
    >>> round(quantum_info.quantum_fisher_information(state, IsingChain(L=8, J=0.0, h=-0.5)), 4)
    6.3148
    """
    if not isinstance(state_or_H, GaussianState | FermionicHamiltonian | PeriodicSpinChain):
        raise TypeError(
            "state_or_H must be a GaussianState, a FermionicHamiltonian or a PeriodicSpinChain, got "
            f"{type(state_or_H).__name__}"
        )
    _check_hamiltonian("H1", H1)
    _check_same_size(state_or_H, H1)
    beta = _real("beta", beta)
    if isinstance(state_or_H, GaussianState):
        if beta != math.inf:
            raise TypeError("beta is only for a Hamiltonian: give H in the place of the state")
        return _fisher_of_generator(state_or_H, _hamiltonian_of_parity(state_or_H, H1))
    of_one_parity = isinstance(H1, PeriodicSpinChain) or H1.parity is not None
    if of_one_parity and isinstance(state_or_H, FermionicHamiltonian) and state_or_H.parity is None:
        raise ValueError(
            "H1 is a periodic spin chain, or one of its sectors, and H is not: H1 acts in a different way "
            "on each parity. Build H with pbc=True too, or H1 with pbc=False if it is a field"
        )
    if beta != math.inf:
        if isinstance(state_or_H, PeriodicSpinChain):
            raise TypeError(
                "the thermal state of a periodic spin chain is not Gaussian, and its quantum Fisher "
                "information is not available: use beta = inf, the ground state, or an open chain"
            )
        return _fisher_of_thermal_state(state_or_H, H1._sector(state_or_H.parity), beta)
    if isinstance(state_or_H, PeriodicSpinChain):
        state_or_H = state_or_H._sector(_definite_parity(GaussianState.ground(state_or_H)))
    return _fisher_of_ground_state(state_or_H, H1._sector(state_or_H.parity))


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
    sites, which differs in general from that of the spins.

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
