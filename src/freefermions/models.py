"""
Model Hamiltonians for free fermion systems.

This module provides factory functions for common spin chain models
that can be mapped to free fermions via Jordan-Wigner transformation:

- XY chain: H = -Jx XX - Jy YY - hz Z
- Transverse-field Ising chain: H = -J XX - h Z
- Long-range Kitaev chain: H = -sum_{i<j} J/|i-j|^α X_i (prod_{i<k<j} Z_k) X_j - hz Z

With periodic boundaries the Jordan-Wigner transformation introduces a sign in the boundary term
that depends on the fermion parity: the models return a RingHamiltonian, which holds the Hamiltonians
of the two parity sectors.
"""

import contextlib
import inspect
from collections.abc import Callable
from typing import Any

import numpy as np

from .core import FermionicHamiltonian, RingHamiltonian, _check_parity
from .states import _number_of_sites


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


def _check_boundaries(parity: Any, pbc: Any) -> None:
    if not isinstance(pbc, (bool, np.bool_)):  # such as the parity, if the order is confused
        raise TypeError(
            f"pbc must be True or False, got {pbc!r}: in IsingChain it comes before parity, and in "
            "the other chains after it"
        )
    _check_parity(parity)
    if parity is not None and not pbc:
        raise ValueError(
            f"parity = {parity!r} selects a sector of a ring: for a ring give also pbc=True, and for "
            "an open chain, whose Hamiltonian is the same for both parities, leave parity out"
        )


def _chain(
    A: np.ndarray,
    B: np.ndarray,
    A_ring: np.ndarray,
    B_ring: np.ndarray,
    parity: int | None,
    pbc: bool,
) -> FermionicHamiltonian | RingHamiltonian:
    """
    The Hamiltonian of a chain, from the matrices of the open chain and of the bonds of the ring.

    The bonds that cross the boundary change sign with the parity, and are given for the even one.
    """
    if not pbc:
        return FermionicHamiltonian(A, B)
    if parity is None:  # each sector is diagonalized when it is used
        return RingHamiltonian(
            FermionicHamiltonian(A + A_ring, B + B_ring, auto_diagonalize=False),
            FermionicHamiltonian(A - A_ring, B - B_ring, auto_diagonalize=False),
        )
    sign = (-1) ** parity
    return FermionicHamiltonian(A + sign * A_ring, B + sign * B_ring)


def XYChain(
    L: int,
    Jx: float | np.ndarray,
    Jy: float | np.ndarray,
    hz: float | np.ndarray,
    parity: int | None = None,
    pbc: bool = False,
) -> FermionicHamiltonian | RingHamiltonian:
    """
    XY chain (the transverse-field Ising chain for Jy = 0).

        H = -sum_i [Jx_i X_i X_{i+1} + Jy_i Y_i Y_{i+1}] - sum_i hz_i Z_i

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
    hz : float or np.ndarray
        Transverse field strength(s).
    parity : int, optional
        Only with pbc=True: return the Hamiltonian of one parity sector alone (0 = even, 1 = odd),
        in place of the ring. It gives the sign of the bond between the last and the first site.
    pbc : bool
        If True, use periodic boundaries. The default is an open chain.

    Returns
    -------
    H : FermionicHamiltonian or RingHamiltonian
        The Hamiltonian. With pbc=True and without `parity` it is a `RingHamiltonian`, which holds
        those of both sectors.

    Notes
    -----
    With periodic boundaries the term `X_{L-1} X_0` (or `Y_{L-1} Y_0`) involves a
    Jordan-Wigner string across the whole chain: it equals `-P` times the bulk
    form, where `P = prod_i Z_i` is the fermion parity. The fermions are
    antiperiodic in the even sector and periodic in the odd one.

    A ring has L bonds: with two sites the same pair is coupled twice, and with one
    site the bond joins the site with itself.

    Special cases:

    - `Jx = J, Jy = 0`: Transverse-field Ising model, also given by `IsingChain`
    - `Jx = Jy = J`: XX model (free fermion hopping)
    """
    L = _number_of_sites(L)
    _check_boundaries(parity, pbc)
    Jx = _site_values("Jx", Jx, L)
    Jy = _site_values("Jy", Jy, L)
    hz = _site_values("hz", hz, L)

    # J_plus = Jx + Jy (symmetric combination)
    # J_minus = Jx - Jy (antisymmetric combination)
    J_plus = Jx + Jy
    J_minus = Jx - Jy

    # Build the A matrix (hopping)
    # H_hop = -J_+ (c†_i c_{i+1} + h.c.) corresponds to A_{i,i+1} = -J_+/2
    A = np.diag(hz, k=0).astype(complex)
    A -= 0.5 * np.diag(J_plus[:-1], k=1)
    A -= 0.5 * np.diag(J_plus[:-1], k=-1)

    # Build the B matrix (pairing)
    # H_pair = -J_- (c†_i c†_{i+1} + h.c.) corresponds to B_{i,i+1} = -J_-/2
    B = np.zeros((L, L), dtype=complex)
    B -= 0.5 * np.diag(J_minus[:-1], k=1)
    B += 0.5 * np.diag(J_minus[:-1], k=-1)

    # The bond between the last and the first site, in the even sector
    A_ring, B_ring = np.zeros_like(A), np.zeros_like(B)
    A_ring[0, -1] += 0.5 * J_plus[-1]
    A_ring[-1, 0] += 0.5 * J_plus[-1]
    B_ring[-1, 0] += 0.5 * J_minus[-1]
    B_ring[0, -1] -= 0.5 * J_minus[-1]
    return _chain(A, B, A_ring, B_ring, parity, pbc)


def IsingChain(
    L: int,
    J: float | np.ndarray,
    h: float | np.ndarray,
    pbc: bool = False,
    parity: int | None = None,
) -> FermionicHamiltonian | RingHamiltonian:
    """
    Transverse-field Ising chain, the `XYChain` with Jx = J, Jy = 0 and hz = h.

        H = -sum_i J_i X_i X_{i+1} - sum_i h_i Z_i

    `pbc` comes before `parity`, unlike in the other models: give the two by name.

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
    parity : int, optional
        Only with pbc=True: the Hamiltonian of one parity sector alone (0 = even, 1 = odd), as in
        `XYChain`.

    Returns
    -------
    H : FermionicHamiltonian or RingHamiltonian
        The Hamiltonian. With pbc=True and without `parity` it is a `RingHamiltonian`.

    Examples
    --------
    The energies of the ground state at the critical point, for an open chain and for a ring:

    >>> from freefermions import IsingChain
    >>> round(IsingChain(8, J=1.0, h=1.0).ground_state_energy(), 4)
    -9.838
    >>> ring = IsingChain(8, J=1.0, h=1.0, pbc=True)
    >>> round(min(ring.sector_energies()), 4)
    -10.2517
    """
    L = _number_of_sites(L)
    _check_boundaries(parity, pbc)
    J, h = _site_values("J", J, L), _site_values("h", h, L)
    return XYChain(L, J, 0.0, h, parity=parity, pbc=pbc)


def KitaevChain(
    L: int,
    hz: float | np.ndarray,
    alpha: float,
    J: float = 1.0,
    parity: int | None = None,
    pbc: bool = False,
    kac_normalize: bool = True,
) -> FermionicHamiltonian | RingHamiltonian:
    """
    Long-range Kitaev chain.

        H = -sum_{i<j} J_ij X_i (prod_k Z_k) X_j - sum_i hz_i Z_i,    J_ij = J / d_ij^α

    where d_ij is the distance of the two sites and the product is over the sites between i and
    j, along the shorter path with periodic boundaries. In terms of the fermions each coupling is
    quadratic,

        X_i (prod_k Z_k) X_j = (c†_i - c_i)(c†_j + c_j)    (i < j, not across the boundary)

    and the results are exact for this spin chain. It is the long-range Ising chain
    `-sum J_ij X_i X_j` with the Jordan-Wigner string between the two sites: the two coincide only
    for nearest-neighbor couplings. See the theory page on the models.

    Parameters
    ----------
    L : int
        Number of sites.
    hz : float or np.ndarray
        Transverse field strength(s).
    alpha : float
        Power-law exponent for the long-range coupling.
        For alpha -> infinity only nearest neighbors are coupled, and for
        alpha = 0 all the couplings are equal.
    J : float
        Overall coupling strength.
    parity : int, optional
        Only with pbc=True: return the Hamiltonian of one parity sector alone (0 = even, 1 = odd),
        in place of the ring.
    pbc : bool
        If True, use periodic boundaries. The distance is then the minimum of
        `|i-j|` and `L-|i-j|`. The default is an open chain.
    kac_normalize : bool
        If True, divide the couplings by the sum of `d_0j^-α` over the sites j > 0
        (Kac normalization). For large alpha the coupling between neighbors is
        then J with open boundaries, and J/2 on a ring, where each site has two
        neighbors: the ring tends to the Ising chain with Jx = J/2.

    Returns
    -------
    H : FermionicHamiltonian or RingHamiltonian
        The Hamiltonian. With pbc=True and without `parity` it is a `RingHamiltonian`, which holds
        those of both sectors.

    Notes
    -----
    The parity sectors arise because the Jordan-Wigner string wrapping around
    the periodic boundary gives a sign depending on total fermion number:
    couplings whose shorter path crosses the boundary are antiperiodic in the
    even sector (parity=0) and periodic in the odd one, as in XYChain.
    """
    L = _number_of_sites(L)
    _check_boundaries(parity, pbc)
    hz = _site_values("hz", hz, L)

    # Build the coupling matrix J_{ij}
    couplings = np.zeros((L, L), dtype=float)

    for i in range(L):
        for j in range(i + 1, L):
            # With PBC the distance is the shorter way around the ring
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
    A = np.diag(hz).astype(complex)
    B = np.zeros((L, L), dtype=complex)
    A_ring, B_ring = np.zeros_like(A), np.zeros_like(B)

    for i in range(L):
        for j in range(i + 1, L):
            dist_direct = j - i
            dist_wrap = L - dist_direct

            # (matrices, left site, right site, weight) of the bonds carrying this coupling
            if not pbc or dist_direct < dist_wrap:
                bonds = [(A, B, i, j, 1.0)]
            elif dist_wrap < dist_direct:
                bonds = [(A_ring, B_ring, j, i, -1.0)]
            else:
                bonds = [(A, B, i, j, 0.5), (A_ring, B_ring, j, i, -0.5)]

            for hopping, pairing, left, right, weight in bonds:
                half = weight * couplings[i, j] / 2
                hopping[left, right] -= half
                hopping[right, left] -= half
                pairing[left, right] -= half
                pairing[right, left] += half

    return _chain(A, B, A_ring, B_ring, parity, pbc)


def parity_sector_hamiltonians(
    model_func: Callable[..., FermionicHamiltonian], *args: Any, **kwargs: Any
) -> tuple[FermionicHamiltonian, FermionicHamiltonian]:
    """
    Hamiltonians of both parity sectors.

    They are the attributes `even` and `odd` of the ring that the model returns with `pbc=True`.

    Parameters
    ----------
    model_func : callable
        Model function (XYChain, IsingChain or KitaevChain).
    *args, **kwargs
        Arguments to pass to model_func. Here the boundaries are periodic, unless `pbc=False` is
        given: then the two Hamiltonians are the same.

    Returns
    -------
    H_even : FermionicHamiltonian
        Hamiltonian of the even sector.
    H_odd : FermionicHamiltonian
        Hamiltonian of the odd sector.
    """
    if model_func not in (XYChain, IsingChain, KitaevChain):  # a function of the user
        return model_func(*args, **{**kwargs, "parity": 0}), model_func(
            *args, **{**kwargs, "parity": 1}
        )
    kwargs["parity"] = None
    if "pbc" not in inspect.signature(model_func).bind_partial(*args, **kwargs).arguments:
        kwargs["pbc"] = True
    H: Any = model_func(*args, **kwargs)
    return (H.even, H.odd) if isinstance(H, RingHamiltonian) else (H, H)


def ground_state_energy_and_parity(
    model_func: Callable[..., FermionicHamiltonian], *args: Any, **kwargs: Any
) -> tuple[float, float, int]:
    """
    Ground state energy and its parity, from the lowest energies of both sectors.

    The energies are those of `RingHamiltonian.sector_energies`, and `GaussianState.ground(ring)` is
    the ground state.

    Parameters
    ----------
    model_func : callable
        Model function (XYChain, IsingChain or KitaevChain).
    *args, **kwargs
        Arguments to pass to model_func, with periodic boundaries unless `pbc=False` is given.

    Returns
    -------
    E0 : float
        Ground state energy (minimum of both sectors).
    E_other : float
        Lowest energy of the other parity sector.
    gs_parity : int
        Parity of the ground state (0 or 1). It is not meaningful when the two
        energies coincide within numerical precision.
    """
    sectors = parity_sector_hamiltonians(model_func, *args, **kwargs)
    E_even, E_odd = RingHamiltonian(*sectors).sector_energies()

    if E_even <= E_odd:
        return E_even, E_odd, 0
    else:
        return E_odd, E_even, 1
