"""
Model Hamiltonians for free fermion systems.

This module provides factory functions for common spin chain models
that can be mapped to free fermions via Jordan-Wigner transformation:

- XY chain: H = -Jx XX - Jy YY - h Z
- Transverse-field Ising chain: H = -J XX - h Z
- Long-range Kitaev chain: H = -sum_{i<j} J/|i-j|^α X_i (prod_{i<k<j} Z_k) X_j - h Z,
  with the couplings divided by the sum of |i-j|^-α (Kac normalization), unless this is switched off

With periodic boundaries the Jordan-Wigner transformation introduces a sign in the boundary term
that depends on the fermion parity: the models return a PeriodicSpinChain, which holds the
Hamiltonians of the two parity sectors.
"""

import contextlib
import math
from typing import Any

import numpy as np

from .core import FermionicHamiltonian, PeriodicSpinChain
from .states import _number_of_sites, _real


def _site_values(name: str, value: float | np.ndarray, L: int) -> np.ndarray:
    """A coupling or a field on the L sites (a new array), from one real number or from L of them."""
    values = np.asarray(value)
    if values.dtype == object:  # for example fractions
        with contextlib.suppress(TypeError, ValueError):
            values = np.vectorize(float, otypes=[float])(values)
    if values.dtype.kind not in "biuf":
        raise TypeError(f"{name} must be real, one number or an array, got {value!r}")
    if values.shape not in ((), (L,)):
        raise ValueError(f"{name} must be one number or L = {L} numbers, got shape {values.shape}")
    if not np.isfinite(values).all():
        raise ValueError(f"{name} must be finite")
    return np.full(L, values, dtype=float)


def _chain(
    A: np.ndarray, B: np.ndarray, A_boundary: np.ndarray, B_boundary: np.ndarray, pbc: bool
) -> FermionicHamiltonian | PeriodicSpinChain:
    """
    The Hamiltonian of a chain, from the matrices of the open chain and of the other bonds.

    The bonds across the boundary change sign with the parity, and are given for the even one.
    """
    if not pbc:
        return FermionicHamiltonian(A, B)
    return PeriodicSpinChain(  # each sector is diagonalized when it is used
        FermionicHamiltonian(A + A_boundary, B + B_boundary, auto_diagonalize=False),
        FermionicHamiltonian(A - A_boundary, B - B_boundary, auto_diagonalize=False),
    )


def _check_boolean(name: str, value: Any) -> None:
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be True or False, got {value!r}")


def XYChain(
    L: int,
    Jx: float | np.ndarray,
    Jy: float | np.ndarray,
    h: float | np.ndarray,
    *,
    pbc: bool = False,
) -> FermionicHamiltonian | PeriodicSpinChain:
    """
    XY chain (the transverse-field Ising chain for Jy = 0).

        H = -sum_i [Jx_i X_i X_{i+1} + Jy_i Y_i Y_{i+1}] - sum_i h_i Z_i

    After Jordan-Wigner transformation:

        X_i X_{i+1} = (c†_i - c_i)(c†_{i+1} + c_{i+1})
        Y_i Y_{i+1} = -(c†_i + c_i)(c†_{i+1} - c_{i+1})
        Z_i = 1 - 2c†_i c_i

    Parameters
    ----------
    L : int
        Number of sites.
    Jx : float or np.ndarray
        XX coupling strength(s). An array has length L, and Jx[i] couples the
        sites i and i+1. The last entry is the bond between the last and the first
        site: it must be given also for an open chain, where it is not used.
    Jy : float or np.ndarray
        YY coupling strength(s), in the same form as Jx.
    h : float or np.ndarray
        Transverse field strength(s).
    pbc : bool
        If True, use periodic boundaries. The default is an open chain.

    Returns
    -------
    H : FermionicHamiltonian or PeriodicSpinChain
        The Hamiltonian. With pbc=True it is a `PeriodicSpinChain`, which holds those of the two
        parities, `even` and `odd`.

    Notes
    -----
    With periodic boundaries the term `X_{L-1} X_0` (or `Y_{L-1} Y_0`) involves a
    Jordan-Wigner string across the whole chain: it equals `-P` times the bulk
    form, where `P = prod_i Z_i` is the fermion parity. The fermions are
    antiperiodic in the even sector and periodic in the odd one.

    With periodic boundaries there are L bonds: with two sites the same pair is coupled
    twice, and with one site the bond joins the site with itself.

    Special cases:

    - `Jx = J, Jy = 0`: Transverse-field Ising model, also given by `IsingChain`
    - `Jx = Jy = J`: XX model (free fermion hopping)
    """
    L = _number_of_sites(L)
    _check_boolean("pbc", pbc)
    Jx = _site_values("Jx", Jx, L)
    Jy = _site_values("Jy", Jy, L)
    h = _site_values("h", h, L)

    # J_plus = Jx + Jy (symmetric combination)
    # J_minus = Jx - Jy (antisymmetric combination)
    J_plus = Jx + Jy
    J_minus = Jx - Jy

    # Build the A matrix (hopping)
    # H_hop = -J_+ (c†_i c_{i+1} + h.c.) corresponds to A_{i,i+1} = -J_+/2
    A = np.diag(h, k=0).astype(complex)
    A -= 0.5 * np.diag(J_plus[:-1], k=1)
    A -= 0.5 * np.diag(J_plus[:-1], k=-1)

    # Build the B matrix (pairing)
    # H_pair = -J_- (c†_i c†_{i+1} + h.c.) corresponds to B_{i,i+1} = -J_-/2
    B = np.zeros((L, L), dtype=complex)
    B -= 0.5 * np.diag(J_minus[:-1], k=1)
    B += 0.5 * np.diag(J_minus[:-1], k=-1)

    # The bond between the last and the first site, in the even sector
    A_boundary, B_boundary = np.zeros_like(A), np.zeros_like(B)
    A_boundary[0, -1] += 0.5 * J_plus[-1]
    A_boundary[-1, 0] += 0.5 * J_plus[-1]
    B_boundary[-1, 0] += 0.5 * J_minus[-1]
    B_boundary[0, -1] -= 0.5 * J_minus[-1]
    return _chain(A, B, A_boundary, B_boundary, pbc)


def IsingChain(
    L: int,
    J: float | np.ndarray,
    h: float | np.ndarray,
    *,
    pbc: bool = False,
) -> FermionicHamiltonian | PeriodicSpinChain:
    """
    Transverse-field Ising chain, the `XYChain` with Jx = J and Jy = 0.

        H = -sum_i J_i X_i X_{i+1} - sum_i h_i Z_i

    Parameters
    ----------
    L : int
        Number of sites.
    J : float or np.ndarray
        Coupling strength(s). An array has length L, and J[i] couples the sites i and
        i+1. The last entry, between the last and the first site, is not used in an open
        chain.
    h : float or np.ndarray
        Transverse field strength(s).
    pbc : bool
        If True, use periodic boundaries, with L bonds also for one and two sites, as in `XYChain`.
        The default is an open chain.

    Returns
    -------
    H : FermionicHamiltonian or PeriodicSpinChain
        The Hamiltonian. With pbc=True it is a `PeriodicSpinChain`.

    Examples
    --------
    The energies of the ground state at the critical point, for an open and for a periodic chain:

    >>> from freefermions import IsingChain
    >>> round(IsingChain(8, J=1.0, h=1.0).ground_state_energy(), 4)
    -9.838
    >>> round(IsingChain(8, J=1.0, h=1.0, pbc=True).ground_state_energy(), 4)
    -10.2517
    """
    L = _number_of_sites(L)
    return XYChain(L, _site_values("J", J, L), 0.0, h, pbc=pbc)


def LongRangeKitaevChain(
    L: int,
    *,
    J: float,
    h: float | np.ndarray,
    alpha: float,
    pbc: bool = False,
    kac_normalize: bool = True,
) -> FermionicHamiltonian | PeriodicSpinChain:
    """
    Kitaev chain with couplings that fall as a power of the distance.

        H = -sum_{i<j} J_ij X_i (prod_k Z_k) X_j - sum_i h_i Z_i,    J_ij = J / (N d_ij^α)

    where d_ij is the distance of the two sites and the product is over the sites between i and
    j, along the shorter path with periodic boundaries, and half along each path if the two are equal.
    N is the sum of d_0j^-α over the sites j > 0 (Kac normalization), or 1 with
    `kac_normalize=False`. In terms of the fermions each coupling is quadratic, a hopping and a pairing
    of the same strength,

        X_i (prod_k Z_k) X_j = (c†_i - c_i)(c†_j + c_j)    (i < j, not across the boundary)

    and the results are exact for this spin chain. It is the long-range Ising chain
    `-sum J_ij X_i X_j` with the Jordan-Wigner string between the two sites, and the two are
    different models. For large alpha only the couplings of neighbors are left: the model is then the
    usual Kitaev chain of the fermions, and for the spins the Ising chain. In an open chain this is
    `IsingChain(L, J, h)`. With `pbc=True`, from three sites on, it is `IsingChain(L, J / 2, h, pbc=True)`,
    because each site has two neighbors and N = 2: to have J there, give `kac_normalize=False`. See the
    theory page on the models.

    All the arguments after L are given by name.

    Parameters
    ----------
    L : int
        Number of sites.
    J : float
        Strength of the couplings, one number. Without the normalization it is the coupling of two
        neighbors.
    h : float or np.ndarray
        Transverse field strength(s).
    alpha : float
        Power-law exponent for the long-range coupling, one number.
        For alpha = inf only nearest neighbors are coupled, and for
        alpha = 0 all the couplings are equal.
    pbc : bool
        If True, use periodic boundaries. The distance is then the minimum of
        `|i-j|` and `L-|i-j|`. The default is an open chain.
    kac_normalize : bool
        If True, the default, divide the couplings by the sum N, so that the energy per site is
        finite in a long chain also for alpha <= 1. If False, J is the coupling of two neighbors for
        both boundaries.

    Returns
    -------
    H : FermionicHamiltonian or PeriodicSpinChain
        The Hamiltonian. With pbc=True it is a `PeriodicSpinChain`, which holds those of the two
        parities, `even` and `odd`.

    Notes
    -----
    The parity sectors arise because the Jordan-Wigner string wrapping around
    the periodic boundary gives a sign depending on total fermion number:
    couplings whose shorter path crosses the boundary are antiperiodic in the
    even sector and periodic in the odd one, as in XYChain.

    Examples
    --------
    With a large exponent the energy is that of the Ising chain:

    >>> from freefermions import IsingChain, LongRangeKitaevChain
    >>> for alpha in (1.5, 3.0, 30.0):
    ...     H = LongRangeKitaevChain(8, J=1.0, h=0.5, alpha=alpha)
    ...     print(round(H.ground_state_energy(), 4))
    -5.4348
    -6.8184
    -7.6406
    >>> round(IsingChain(8, J=1.0, h=0.5).ground_state_energy(), 4)
    -7.6406
    """
    L = _number_of_sites(L)
    _check_boolean("pbc", pbc)
    _check_boolean("kac_normalize", kac_normalize)
    h = _site_values("h", h, L)
    for name, value in (("J", J), ("alpha", alpha)):
        if np.ndim(value):
            raise ValueError(
                f"{name} of a LongRangeKitaevChain must be one number, got shape "
                f"{np.shape(value)}: the coupling of two sites depends only on their distance. For "
                "other couplings write the matrices of FermionicHamiltonian(A, B)"
            )
    J, alpha = _real("J", J), _real("alpha", alpha)
    if not math.isfinite(J):
        raise ValueError(f"J must be finite, got {J}")
    if not alpha > -math.inf:  # nan too
        raise ValueError(f"alpha must be a finite number or infinity, got {alpha}")

    # Build the coupling matrix J_{ij}
    couplings = np.zeros((L, L), dtype=float)

    for i in range(L):
        for j in range(i + 1, L):
            # With PBC the distance is the shorter way around
            dist = min(j - i, L - (j - i)) if pbc else j - i

            if dist > 0:
                couplings[i, j] = dist ** (-alpha)
                couplings[j, i] = couplings[i, j]

    # Normalization (Kac prescription)
    if kac_normalize:
        # Sum of the couplings of site 0 with all the other sites
        norm_factor = np.sum(couplings[0, :]) if pbc else np.sum(couplings[0, 1:])
        if norm_factor > 0:
            couplings = couplings / norm_factor

    couplings = J * couplings

    # Build A and B matrices
    # X_i X_j -> (c†_i - c_i)(c†_j + c_j)
    #          = c†_i c_j + c†_j c_i + c†_i c†_j + c_j c_i
    # A bond from a left site to a right site gives hopping
    # A_{left,right} = A_{right,left} = -J_{ij}/2 and pairing
    # B_{left,right} = -J_{ij}/2, B_{right,left} = +J_{ij}/2.
    #
    # With PBC a coupling whose short path crosses the boundary is a bond from
    # j to i (j is on its left along that path), and its Jordan-Wigner string
    # gives a factor -(-1)^N_f: the fermions are antiperiodic in the even
    # sector and periodic in the odd one, as in XYChain. For two sites at
    # equal distance along both paths (even L) the coupling is split equally
    # between the two bonds, which keeps the Hamiltonian translation invariant.
    A = np.diag(h).astype(complex)
    B = np.zeros((L, L), dtype=complex)
    A_boundary, B_boundary = np.zeros_like(A), np.zeros_like(B)

    for i in range(L):
        for j in range(i + 1, L):
            dist_direct = j - i
            dist_wrap = L - dist_direct

            # (matrices, left site, right site, weight) of the bonds carrying this coupling
            if not pbc or dist_direct < dist_wrap:
                bonds = [(A, B, i, j, 1.0)]
            elif dist_wrap < dist_direct:
                bonds = [(A_boundary, B_boundary, j, i, -1.0)]
            else:
                bonds = [(A, B, i, j, 0.5), (A_boundary, B_boundary, j, i, -0.5)]

            for hopping, pairing, left, right, weight in bonds:
                half = weight * couplings[i, j] / 2
                hopping[left, right] -= half
                hopping[right, left] -= half
                pairing[left, right] -= half
                pairing[right, left] += half

    return _chain(A, B, A_boundary, B_boundary, pbc)
