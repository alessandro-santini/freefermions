"""
Model Hamiltonians for free fermion systems.

This module provides factory functions for common spin chain models
that can be mapped to free fermions via Jordan-Wigner transformation:

- XY chain: H = -Jx XX - Jy YY - hz Z
- Transverse-field Ising chain: H = -J XX - h Z
- Long-range Kitaev chain: H = -sum_{i<j} J/|i-j|^α X_i (prod_{i<k<j} Z_k) X_j - hz Z

With periodic boundaries the Jordan-Wigner transformation
introduces a parity-dependent sign in the boundary term. The system
splits into two parity sectors that should be handled separately.
"""

import contextlib
from collections.abc import Callable
from typing import Any

import numpy as np

from .core import FermionicHamiltonian, _check_parity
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


def XYChain(
    L: int,
    Jx: float | np.ndarray,
    Jy: float | np.ndarray,
    hz: float | np.ndarray,
    parity: int = 0,
    pbc: bool = True,
) -> FermionicHamiltonian:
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
        site: it must be given also with pbc=False, where it is not used.
    Jy : float or np.ndarray
        YY coupling strength(s), in the same form as Jx.
    hz : float or np.ndarray
        Transverse field strength(s).
    parity : int
        Fermion parity sector (0 = even, 1 = odd).
        It gives the sign of the bond between the last and the first site, and
        has no effect with pbc=False.
    pbc : bool
        If True, use periodic boundaries.

    Returns
    -------
    H : FermionicHamiltonian
        The fermionic Hamiltonian.

    Notes
    -----
    With periodic boundaries the term `X_{L-1} X_0` (or `Y_{L-1} Y_0`) involves a
    Jordan-Wigner string across the whole chain: it equals `-P` times the bulk
    form, where `P = prod_i Z_i` is the fermion parity. The parity parameter
    selects the sector: the fermions are antiperiodic for parity=0 (even) and
    periodic for parity=1 (odd).

    Special cases:

    - `Jx = J, Jy = 0`: Transverse-field Ising model, also given by `IsingChain`
    - `Jx = Jy = J`: XX model (free fermion hopping)
    """
    L = _number_of_sites(L)
    _check_parity(parity)
    Jx = _site_values("Jx", Jx, L)
    Jy = _site_values("Jy", Jy, L)
    hz = _site_values("hz", hz, L)

    # For OBC, set boundary couplings to zero
    if not pbc:
        Jx[-1] = 0.0
        Jy[-1] = 0.0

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

    # Periodic boundary conditions with parity
    if pbc:
        parity_sign = (-1) ** parity
        # The boundary bond is added: for L = 2 it joins the same sites as the bulk bond.
        # Boundary hopping
        A[0, -1] += 0.5 * parity_sign * J_plus[-1]
        A[-1, 0] += 0.5 * parity_sign * J_plus[-1]
        # Boundary pairing
        B[-1, 0] += 0.5 * parity_sign * J_minus[-1]
        B[0, -1] -= 0.5 * parity_sign * J_minus[-1]

    return FermionicHamiltonian(A, B)


def IsingChain(
    L: int,
    J: float | np.ndarray,
    h: float | np.ndarray,
    pbc: bool = True,
    parity: int = 0,
) -> FermionicHamiltonian:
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
        i+1. The last entry, between the last and the first site, is not used with
        pbc=False.
    h : float or np.ndarray
        Transverse field strength(s).
    pbc : bool
        If True, use periodic boundaries.
    parity : int
        Fermion parity sector (0 = even, 1 = odd), as in `XYChain`. It has no effect
        with pbc=False.

    Returns
    -------
    H : FermionicHamiltonian
        The fermionic Hamiltonian.

    Examples
    --------
    The energy of the ground state of a ring at the critical point:

    >>> from freefermions import IsingChain
    >>> H = IsingChain(8, J=1.0, h=1.0, pbc=True, parity=0)
    >>> round(H.ground_state_energy(), 4)
    -10.2517
    """
    L = _number_of_sites(L)
    if not isinstance(pbc, (bool, np.bool_)):  # such as the parity, in the order of XYChain
        raise TypeError(f"pbc must be True or False, got {pbc!r}: it comes before parity")
    J, h = _site_values("J", J, L), _site_values("h", h, L)
    return XYChain(L, J, 0.0, h, parity=parity, pbc=pbc)


def KitaevChain(
    L: int,
    hz: float | np.ndarray,
    alpha: float,
    J: float = 1.0,
    parity: int = 0,
    pbc: bool = True,
    kac_normalize: bool = True,
) -> FermionicHamiltonian:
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
    parity : int
        Fermion parity sector (0 = even, 1 = odd).
    pbc : bool
        If True, use periodic boundaries. The distance is then the minimum of
        `|i-j|` and `L-|i-j|`.
    kac_normalize : bool
        If True, divide the couplings by the sum of `d_0j^-α` over the sites j > 0
        (Kac normalization). For large alpha the coupling between neighbors is
        then J with open boundaries, and J/2 on a ring, where each site has two
        neighbors: the ring tends to the Ising chain with Jx = J/2.

    Returns
    -------
    H : FermionicHamiltonian
        The fermionic Hamiltonian.

    Notes
    -----
    The parity sectors arise because the Jordan-Wigner string wrapping around
    the periodic boundary gives a sign depending on total fermion number:
    couplings whose shorter path crosses the boundary are antiperiodic in the
    even sector (parity=0) and periodic in the odd one, as in XYChain.
    """
    L = _number_of_sites(L)
    _check_parity(parity)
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
    boundary_sign = -((-1) ** parity)

    for i in range(L):
        for j in range(i + 1, L):
            dist_direct = j - i
            dist_wrap = L - dist_direct

            # (left site, right site, weight) of the bonds carrying this coupling
            if not pbc or dist_direct < dist_wrap:
                bonds = [(i, j, 1.0)]
            elif dist_wrap < dist_direct:
                bonds = [(j, i, boundary_sign)]
            else:
                bonds = [(i, j, 0.5), (j, i, 0.5 * boundary_sign)]

            for left, right, weight in bonds:
                half = weight * couplings[i, j] / 2
                A[left, right] -= half
                A[right, left] -= half
                B[left, right] -= half
                B[right, left] += half

    return FermionicHamiltonian(A, B)


def parity_sector_hamiltonians(
    model_func: Callable[..., FermionicHamiltonian], *args: Any, **kwargs: Any
) -> tuple[FermionicHamiltonian, FermionicHamiltonian]:
    """
    Hamiltonians of both parity sectors.

    Parameters
    ----------
    model_func : callable
        Model function (XYChain, IsingChain or KitaevChain).
    *args, **kwargs
        Arguments to pass to model_func.

    Returns
    -------
    H_even : FermionicHamiltonian
        Hamiltonian of the even sector.
    H_odd : FermionicHamiltonian
        Hamiltonian of the odd sector.
    """
    kwargs_even = kwargs.copy()
    kwargs_odd = kwargs.copy()
    kwargs_even["parity"] = 0
    kwargs_odd["parity"] = 1

    H_even = model_func(*args, **kwargs_even)
    H_odd = model_func(*args, **kwargs_odd)

    return H_even, H_odd


def _lowest_energy_with_parity(H: FermionicHamiltonian, parity: int) -> float:
    """Lowest energy of H among the states with the given fermion parity."""
    energy = H.ground_state_energy()
    if H.vacuum_parity() != parity:
        energy += 2 * np.min(np.abs(H.energies))
    return energy


def ground_state_energy_and_parity(
    model_func: Callable[..., FermionicHamiltonian], *args: Any, **kwargs: Any
) -> tuple[float, float, int]:
    """
    Ground state energy and its parity, from the lowest energies of both sectors.

    The Hamiltonian of a sector describes the spin chain only on the states of
    that parity. When its Bogoliubov vacuum has the other parity, the lowest
    state of the sector holds the quasiparticle of lowest energy.
    `GaussianState.ground(H, parity=gs_parity)` is that state, and
    `GaussianState.ground(H)` is the vacuum.

    Parameters
    ----------
    model_func : callable
        Model function (XYChain, IsingChain or KitaevChain).
    *args, **kwargs
        Arguments to pass to model_func.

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
    H_even, H_odd = parity_sector_hamiltonians(model_func, *args, **kwargs)

    E_even = _lowest_energy_with_parity(H_even, 0)
    E_odd = _lowest_energy_with_parity(H_odd, 1)

    if E_even <= E_odd:
        return E_even, E_odd, 0
    else:
        return E_odd, E_even, 1
