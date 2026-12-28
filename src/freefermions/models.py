"""
Model Hamiltonians for free fermion systems.

This module provides factory functions for common spin chain models
that can be mapped to free fermions via Jordan-Wigner transformation:

- XY chain (transverse-field Ising for Jy = 0): H = -Jx XX - Jy YY - hz Z
- Long-range Kitaev chain: H = -sum_{i<j} J/|i-j|^α X_i X_j - hz Z

For periodic boundary conditions, the Jordan-Wigner transformation
introduces a parity-dependent sign in the boundary term. The system
splits into two parity sectors that should be handled separately.
"""

import numpy as np
from typing import Union, Tuple
from .core import FermionicHamiltonian


def XYHamiltonian(
    L: int,
    Jx: Union[float, np.ndarray],
    Jy: Union[float, np.ndarray],
    hz: Union[float, np.ndarray],
    parity: int = 0,
    pbc: bool = True
) -> FermionicHamiltonian:
    """
    Create the XY chain Hamiltonian (the transverse-field Ising chain for Jy = 0).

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
        XX coupling strength(s). If array, Jx[i] couples sites i and i+1.
    Jy : float or np.ndarray
        YY coupling strength(s). If array, Jy[i] couples sites i and i+1.
    hz : float or np.ndarray
        Transverse field strength(s).
    parity : int
        Fermion parity sector (0 = even, 1 = odd).
        Only affects PBC: determines sign of boundary term.
    pbc : bool
        If True, use periodic boundary conditions.

    Returns
    -------
    H : FermionicHamiltonian
        The fermionic Hamiltonian.

    Notes
    -----
    For PBC, the boundary term `X_{L-1} X_0` (or `Y_{L-1} Y_0`) involves a
    Jordan-Wigner string across the whole chain: it equals `-P` times the bulk
    form, where `P = prod_i Z_i` is the fermion parity. The parity parameter
    selects the sector: the fermions are antiperiodic for parity=0 (even) and
    periodic for parity=1 (odd).

    Special cases:

    - `Jx = J, Jy = 0`: Transverse-field Ising model
    - `Jx = Jy = J`: XX model (free fermion hopping)
    - `Jx = -Jy = J`: XY model in rotating frame
    """
    # Convert scalar parameters to arrays
    if isinstance(Jx, (float, int)):
        Jx = np.ones(L) * Jx
    if isinstance(Jy, (float, int)):
        Jy = np.ones(L) * Jy
    if isinstance(hz, (float, int)):
        hz = np.ones(L) * hz

    Jx = np.asarray(Jx, dtype=float)
    Jy = np.asarray(Jy, dtype=float)
    hz = np.asarray(hz, dtype=float)

    assert Jx.size == L, f"Jx must have length {L}"
    assert Jy.size == L, f"Jy must have length {L}"
    assert hz.size == L, f"hz must have length {L}"

    # For OBC, set boundary couplings to zero
    if not pbc:
        Jx = Jx.copy()
        Jy = Jy.copy()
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


def LongRangeKitaevHamiltonian(
    L: int,
    hz: Union[float, np.ndarray],
    alpha: float,
    J: float = 1.0,
    parity: int = 0,
    pbc: bool = True,
    kac_normalize: bool = True
) -> FermionicHamiltonian:
    """
    Create the long-range Kitaev chain Hamiltonian.

        H = -sum_{i<j} J_{ij} X_i X_j - hz sum_i Z_i

    where `J_{ij} = J / |i-j|^α` (with optional Kac normalization).

    After Jordan-Wigner transformation and discarding the string operator
    (mean-field / free-fermion approximation), for `i < j`:

        X_i X_j -> (c†_i - c_i)(c†_j + c_j)

    Parameters
    ----------
    L : int
        Number of sites.
    hz : float or np.ndarray
        Transverse field strength(s).
    alpha : float
        Power-law exponent for the long-range coupling.
        alpha -> infinity recovers nearest-neighbor Ising.
        alpha = 0 is all-to-all coupling.
    J : float
        Overall coupling strength.
    parity : int
        Fermion parity sector (0 = even, 1 = odd).
    pbc : bool
        If True, use periodic boundary conditions.
        For PBC, distance is minimum of `|i-j|` and `L-|i-j|`.
    kac_normalize : bool
        If True, normalize couplings by Kac prescription:
        `J_{ij} -> J_{ij} / (sum_{j>0} J_{0j})`

    Returns
    -------
    H : FermionicHamiltonian
        The fermionic Hamiltonian.

    Notes
    -----
    Since the string is discarded, the fermionic model coincides with the spin
    chain only for nearest-neighbour couplings.

    The parity sectors arise because the Jordan-Wigner string wrapping around
    the periodic boundary gives a sign depending on total fermion number:
    couplings whose shorter path crosses the boundary are antiperiodic in the
    even sector (parity=0) and periodic in the odd one, as in XYHamiltonian.
    """
    # Convert scalar hz to array
    if isinstance(hz, (float, int)):
        hz = np.ones(L) * hz
    hz = np.asarray(hz, dtype=float)
    assert hz.size == L, f"hz must have length {L}"

    # Build the coupling matrix J_{ij}
    couplings = np.zeros((L, L), dtype=float)

    for i in range(L):
        for j in range(i + 1, L):
            if pbc:
                # Use chord distance for PBC
                dist = min(j - i, L - (j - i))
            else:
                dist = j - i

            if dist > 0:
                couplings[i, j] = dist ** (-alpha)
                couplings[j, i] = couplings[i, j]

    # Normalization (Kac prescription)
    if kac_normalize:
        # Sum of the couplings of site 0 with all the other sites
        if pbc:
            norm_factor = np.sum(couplings[0, :])
        else:
            norm_factor = np.sum(couplings[0, 1:])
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
    # sector and periodic in the odd one, as in XYHamiltonian. For two sites at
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
    model_func,
    *args,
    **kwargs
) -> Tuple[FermionicHamiltonian, FermionicHamiltonian]:
    """
    Get Hamiltonians for both parity sectors.

    Parameters
    ----------
    model_func : callable
        Model function (XYHamiltonian or LongRangeKitaevHamiltonian).
    *args, **kwargs
        Arguments to pass to model_func.

    Returns
    -------
    H_even : FermionicHamiltonian
        Hamiltonian in even parity sector.
    H_odd : FermionicHamiltonian
        Hamiltonian in odd parity sector.
    """
    kwargs_even = kwargs.copy()
    kwargs_odd = kwargs.copy()
    kwargs_even['parity'] = 0
    kwargs_odd['parity'] = 1

    H_even = model_func(*args, **kwargs_even)
    H_odd = model_func(*args, **kwargs_odd)

    return H_even, H_odd


def _lowest_energy_with_parity(H: FermionicHamiltonian, parity: int) -> float:
    """Lowest energy of H among the states with the given fermion parity."""
    # The Bogoliubov transformation has determinant +1 if its vacuum is even
    # and -1 if it is odd.
    transformation = np.block([[H.U, H.V.conj()], [H.V, H.U.conj()]])
    vacuum_parity = 0 if np.linalg.det(transformation).real > 0 else 1

    energy = H.ground_state_energy()
    if vacuum_parity != parity:
        energy += 2 * np.min(np.abs(H.energies))
    return energy


def ground_state_energy_and_parity(
    model_func,
    *args,
    **kwargs
) -> Tuple[float, float, int]:
    """
    Find the ground state energy and its parity by checking both sectors.

    The Hamiltonian of a sector describes the spin chain only on the states of
    that parity. When its Bogoliubov vacuum has the other parity, the lowest
    state of the sector holds the quasiparticle of lowest energy.
    `CorrelationFunctions(H)` describes the vacuum in every case.

    Parameters
    ----------
    model_func : callable
        Model function (XYHamiltonian or LongRangeKitaevHamiltonian).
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
