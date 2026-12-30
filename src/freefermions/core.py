"""
Core module for free fermion Hamiltonians.

This module provides the FermionicHamiltonian class for quadratic fermionic
Hamiltonians of the form:

H = sum_{ij} A_{ij} (c†_i c_j - c_j c†_i) + sum_{ij} (B_{ij} c†_i c†_j + B*_{ij} c_j c_i)

The Bogoliubov-de Gennes formalism is used for diagonalization. PeriodicSpinChain holds the two
Hamiltonians of this form of a spin chain with periodic boundaries.
"""

import copy
import dis
import sys
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np


def _antidiagonal_blocks(X: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Orthogonal transformation of a real antisymmetric matrix X, 2L x 2L, to two blocks C and -C^T.

        O^T X O = [[0, C], [-C^T, 0]]

    Returns the first L columns of O, the last L, and C. X is overwritten.

    Householder reflections 1 - 2 r r^T bring X to a tridiagonal form, where the elements that do
    not vanish connect an even index with an odd one.
    """
    n = len(X)
    reflections = np.zeros((n, n))  # the vectors r, as columns
    for k in range(n - 2):
        r = X[k, k + 1 :].copy()
        scale = np.abs(r).max()
        if scale == 0:
            continue
        r /= scale  # the squares of very small elements would underflow
        norm = np.linalg.norm(r)
        X[k, k + 1] = -np.copysign(norm * scale, r[0])
        r[0] += np.copysign(norm, r[0])
        r /= np.linalg.norm(r)
        rest = X[k + 1 :, k + 1 :]
        s = 2 * (rest @ r)
        rest += np.stack([r, s], axis=1) @ np.stack([s, -r])
        reflections[k + 1 :, k] = r

    # The product of all the reflections, in order, is 1 - r S^-1 r^T, where the columns of r are
    # their vectors and S is the upper triangle of r^T r with 1/2 on the diagonal.
    S = np.triu(reflections.T @ reflections, 1) + np.eye(n) / 2
    O = np.eye(n) - reflections @ np.linalg.solve(S, reflections.T)

    above = np.diagonal(X, 1)
    C = np.diag(above[::2]) - np.diag(above[1::2], -1)
    return O[:, ::2], O[:, 1::2], C


def _singular_vectors(C: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Singular value decomposition C = f diag(s) g^T of a real square matrix.

    Returns f, s (in descending order) and g. When the elements of C have very different sizes,
    numpy.linalg.svd rarely gives vectors that are orthonormal only to 1e-10, or does not converge.
    """
    try:
        f, s, gt = np.linalg.svd(C)
    except np.linalg.LinAlgError:
        # a random rotation gives a matrix with the same s and g, and elements of similar sizes
        Q = np.linalg.qr(np.random.default_rng(0).normal(size=C.shape))[0]
        f, s, gt = np.linalg.svd(Q @ C)
        f = Q.T @ f
    # a step towards the closest orthogonal matrix, which makes the deviation quadratic
    f, g = (x + x @ (np.eye(len(x)) - x.T @ x) / 2 for x in (f, gt.T))
    return f, s, g


def _set_read_only(*arrays: np.ndarray) -> None:
    for array in arrays:
        array.flags.writeable = False


def _check_parity(parity: Any) -> None:
    if parity not in (None, 0, 1):
        raise ValueError(f"parity must be None, 0 (even) or 1 (odd), got {parity!r}")


def _parity_name(parity: int) -> str:
    return "odd" if parity else "even"


def _getattr_of_removed_names(module: str, removed: dict[str, str]) -> Callable[[str], Any]:
    """The `__getattr__` of a module, with an error for its old names that gives the replacement."""

    def getattr_(name: str) -> Any:
        if name not in removed:
            raise AttributeError(f"module {module!r} has no attribute {name!r}")
        message = (
            f"{name} was {removed[name]}. See "
            "https://github.com/alessandro-santini/freefermions/blob/main/CHANGELOG.md"
        )
        # "from module import name" hides the message of an AttributeError, which hasattr needs
        frame = sys._getframe(1)
        if dis.opname[frame.f_code.co_code[frame.f_lasti]] == "IMPORT_FROM":
            raise ImportError(message, name=module)
        raise AttributeError(message)

    return getattr_


class FermionicHamiltonian:
    """
    Quadratic fermionic Hamiltonian.

        H = sum_ij A_ij (c†_i c_j - c_j c†_i) + sum_ij (B_ij c†_i c†_j + B*_ij c_j c_i)
          = sum_k ε_k (2 η†_k η_k - 1)

    with A Hermitian and B antisymmetric. One quasiparticle η_k costs the energy 2 ε_k. The arrays
    are read-only: for another Hamiltonian change a copy of A or B and build a new one.

    Attributes
    ----------
    L : int
        System size (number of sites).
    A : np.ndarray
        Hopping matrix (Hermitian).
    B : np.ndarray
        Pairing matrix (antisymmetric).
    bdg_matrix : np.ndarray
        BdG matrix `[[A, B], [-B*, -A*]]` (2L x 2L).
    energies : np.ndarray
        Half the energies of the excitations: the L values ε_k >= 0, in ascending order.
    excitation_energies : np.ndarray
        The energy of one excitation of each mode: the L values 2 ε_k, in ascending order. They have no
        sign: if B = 0, the energies of one fermion with their sign are `2 * np.linalg.eigvalsh(H.A)`.
    U, V : np.ndarray
        The modes, η_k = sum_i (U*_ik c_i + V*_ik c†_i). The column k belongs to `energies[k]`, and
        |U_ik|^2 + |V_ik|^2 is the weight of the mode k on the site i. Each
        column has an arbitrary phase, and the columns of equal energies can be any orthonormal
        combinations of them: in a uniform periodic chain k and -k have the same energy, and a column
        is in general not a plane wave. A mode of zero energy can also mix with η†_k.
    bdg_eigenvalues : np.ndarray
        All 2L eigenvalues of the BdG matrix, in ascending order.
    bdg_eigenvectors : np.ndarray
        The corresponding eigenvectors, as columns (2L x 2L).
    parity : int or None
        For `H.even` and `H.odd` of a `PeriodicSpinChain`, the parity of the states on which they act,
        0 (even) or 1 (odd). `GaussianState.ground` gives the lowest of these states, and a state of
        the other parity raises an error. None for all the other Hamiltonians, which act on the states
        of both parities. It cannot be changed: `FermionicHamiltonian(H.A, H.B)` has the same
        matrices and no parity.
    """

    _parity: int | None = None

    def __init__(self, A: np.ndarray, B: np.ndarray | None = None, auto_diagonalize: bool = True):
        """
        Parameters
        ----------
        A : np.ndarray
            Hopping matrix. Must be Hermitian.
        B : np.ndarray, optional
            Pairing matrix. Must be antisymmetric. None means zero.
        auto_diagonalize : bool
            If True, diagonalize immediately after construction. Otherwise the
            diagonalization runs when one of its results is first needed.
        """
        B = np.zeros_like(A) if B is None else B
        self._validate_matrices(A, B)

        L = A.shape[0]
        self.L = L
        self.A = A.copy()
        self.B = B.copy()

        # Build the BdG Hamiltonian
        self.bdg_matrix = np.zeros((2 * L, 2 * L), dtype=complex)
        self.bdg_matrix[:L, :L] = A
        self.bdg_matrix[:L, L:] = B
        self.bdg_matrix[L:, :L] = -B.conj()
        self.bdg_matrix[L:, L:] = -A.conj()
        _set_read_only(self.A, self.B, self.bdg_matrix)

        # (energies, U, V, bdg_eigenvalues, bdg_eigenvectors), set by diagonalize()
        self._solution: tuple[np.ndarray, ...] | None = None

        if auto_diagonalize:
            self.diagonalize()

    def __setstate__(self, state: dict[str, Any]) -> None:
        self.__dict__.update(state)  # the arrays of copies and pickles are read-only too
        _set_read_only(self.A, self.B, self.bdg_matrix, *(self._solution or ()))

    def _solved(self) -> tuple[np.ndarray, ...]:
        """The diagonalization results, computed on first use."""
        if self._solution is None:
            self.diagonalize()
        assert self._solution is not None
        return self._solution

    @property
    def parity(self) -> int | None:
        return self._parity

    def _as_sector(self, parity: int) -> "FermionicHamiltonian":
        """The same Hamiltonian, on the states of this parity alone."""
        sector = copy.copy(self)  # the arrays are shared, they are read-only
        sector._parity = parity
        return sector

    def _sector(self, parity: int | None) -> "FermionicHamiltonian":
        """This Hamiltonian, if it acts on the states of this parity."""
        if self.parity is not None and self.parity != parity:
            name, other = _parity_name(self.parity), _parity_name(1 - self.parity)
            raise ValueError(
                f"this Hamiltonian is the {name} sector of a periodic spin chain, which acts only on "
                f"the states with {name} parity, and not {other}. For the states of both parities give "
                "the PeriodicSpinChain in its place"
            )
        return self

    @property
    def energies(self) -> np.ndarray:
        return self._solved()[0]

    @property
    def excitation_energies(self) -> np.ndarray:
        excitations = 2 * self.energies
        _set_read_only(excitations)
        return excitations

    @property
    def U(self) -> np.ndarray:
        return self._solved()[1]

    @property
    def V(self) -> np.ndarray:
        return self._solved()[2]

    @property
    def bdg_eigenvalues(self) -> np.ndarray:
        return self._solved()[3]

    @property
    def bdg_eigenvectors(self) -> np.ndarray:
        return self._solved()[4]

    @staticmethod
    def _validate_matrices(A: np.ndarray, B: np.ndarray) -> None:
        """Validate that A is Hermitian and B is antisymmetric."""
        if A.size == 0:
            raise ValueError("A and B must have at least one site")
        if A.ndim != 2 or A.shape[0] != A.shape[1]:
            raise ValueError(f"A must be a square matrix, got shape {A.shape}")
        if not (np.isfinite(A).all() and np.isfinite(B).all()):
            raise ValueError("the elements of A and B must be finite")
        # Relative to the largest element, so that the units of H do not matter. The rounding errors
        # of matrices of order one, up to 1e-14, are accepted also when these matrices cancel.
        atol = max(1e-8 * max(np.abs(A).max(), np.abs(B).max(initial=0)), 1e-14)
        if not np.allclose(A, A.conj().T, atol=atol):
            raise ValueError("A must be Hermitian (A = A†)")
        if not np.allclose(B, -B.T, atol=atol):
            raise ValueError("B must be antisymmetric (B = -B^T)")
        if A.shape != B.shape:
            raise ValueError(f"A and B must have same shape, got {A.shape} and {B.shape}")

    def diagonalize(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Diagonalize the BdG matrix.

        Its eigenvalues come in pairs ±ε_k. The eigenvectors with the eigenvalues
        ε_k >= 0 are the columns of the matrix with blocks U and V.

        The energies are the singular values of a real L x L matrix, A - B if A and
        B are real, and its singular vectors give the modes: see the theory page on the
        Hamiltonians. Those below 2L times the machine precision times the largest one
        are set to zero. The cost is O(L^3).

        Returns
        -------
        energies : np.ndarray
            The L values ε_k >= 0.
        U : np.ndarray
            Particle component of Bogoliubov transformation.
        V : np.ndarray
            Hole component of Bogoliubov transformation.
        """
        L = self.L
        A, B = self.bdg_matrix[:L, :L], self.bdg_matrix[:L, L:]

        # An eigenvector (u, v) with φ = u + v and ψ = u - v gives i X z = ε z, with z = (φ, -iψ)
        # and X real and antisymmetric.
        X = np.block([[(A + B).imag, (A - B).real], [-(A + B).real, (A - B).imag]])
        X = (X - X.T) / 2

        # X = O [[0, C], [-C^T, 0]] O^T with O orthogonal, whose two halves are first and second.
        if X[:L, :L].any() or X[L:, L:].any():
            first, second, C = _antidiagonal_blocks(X)
        else:  # A and B are real
            first, second, C = np.eye(2 * L, L), np.eye(2 * L, L, -L), X[:L, L:]

        # The singular vectors f and g of C give the modes, also those of zero energy, as exact
        # particle-hole pairs. The order is reversed, so that the energies are ascending.
        f, energies, g = _singular_vectors(C)
        energies = energies[::-1].copy()
        energies[energies <= 2 * L * np.finfo(float).eps * energies[-1]] = 0.0
        phi, minus_i_psi = np.split(first @ f[:, ::-1] - 1j * (second @ g[:, ::-1]), 2)
        U = (phi + 1j * minus_i_psi) / 2
        V = (phi - 1j * minus_i_psi) / 2

        holes = np.vstack([V.conj(), U.conj()])
        bdg_eigenvalues = np.concatenate([0.0 - energies[::-1], energies])
        bdg_eigenvectors = np.hstack([holes[:, ::-1], np.vstack([U, V])])
        self._solution = (energies, U, V, bdg_eigenvalues, bdg_eigenvectors)
        _set_read_only(*self._solution)

        return energies, U, V

    def ground_state_energy(self) -> float:
        """
        Lowest energy of H, that of the Bogoliubov vacuum.

            E_0 = -sum_k ε_k

        If H is a sector of a periodic spin chain it is the lowest energy of the states with the
        parity of the sector. When the vacuum has the other parity, it is E_0 plus the lowest 2 ε_k.

        Returns
        -------
        E0 : float
            The energy.
        """
        energy = -float(np.sum(np.abs(self.energies)))
        if self.parity is not None and self.parity != self.vacuum_parity():
            energy += 2 * float(np.min(np.abs(self.energies)))
        return energy

    def vacuum_parity(self) -> int:
        """
        Fermion parity of the Bogoliubov vacuum.

        In a sector of a periodic spin chain it can differ from the `parity` of the sector: the lowest
        state of the sector then holds one quasiparticle.

        Returns
        -------
        parity : int
            0 if the vacuum holds an even number of fermions, 1 if odd. It is
            not meaningful when a quasiparticle has zero energy.
        """
        # The Bogoliubov transformation has determinant +1 if its vacuum is
        # even and -1 if it is odd.
        transformation = np.block([[self.U, self.V.conj()], [self.V, self.U.conj()]])
        return 0 if np.linalg.det(transformation).real > 0 else 1

    def bogoliubov_matrices(self, parity: int | None = None) -> tuple[np.ndarray, np.ndarray]:
        """
        Bogoliubov matrices of the lowest state with a given fermion parity.

        The lowest state is the Bogoliubov vacuum if it has the requested
        parity. Otherwise it holds the quasiparticle of lowest energy, and it
        is the vacuum of the transformation in which that quasiparticle is
        exchanged with its hole. If the lowest energy is degenerate, the state
        is one of the degenerate lowest states.

        Parameters
        ----------
        parity : int, optional
            Fermion parity of the state (0 = even, 1 = odd). If None, it is that
            of the vacuum, or that of the sector if H is a sector of a periodic
            spin chain, where the other parity raises an error.

        Returns
        -------
        U, V : np.ndarray
            Bogoliubov matrices of the state (copies).
        """
        _check_parity(parity)
        if parity is None:
            parity = self.parity
        self._sector(parity)
        U, V = self.U.copy(), self.V.copy()
        if parity is not None and parity != self.vacuum_parity():
            k = np.argmin(np.abs(self.energies))
            U[:, k], V[:, k] = self.V[:, k].conj(), self.U[:, k].conj()
        return U, V


@dataclass(frozen=True, eq=False, repr=False)
class PeriodicSpinChain:
    """
    Hamiltonian of a spin chain with periodic boundaries.

    Its fermions have one quadratic Hamiltonian on the states with an even number of fermions and
    another on those with an odd number. This object holds both, and `XYChain`, `IsingChain` and
    `LongRangeKitaevChain` return it with `pbc=True`.

    `GaussianState.ground`, `GaussianSum.thermal` and the functions of `thermodynamics` give the exact
    results of the spin chain. `expect`, `GaussianState.evolve`, `sesolve` and `Floquet` use the
    Hamiltonian of the parity of the state, and so do `mcsolve` and `ssesolve` with dephasing only.

    Parameters
    ----------
    even, odd : FermionicHamiltonian
        Hamiltonians on the states with even and with odd parity, in this order: the class cannot
        recognize them. They have the same number of sites. They are the same for a term that does not
        cross the boundary, such as a potential H: `PeriodicSpinChain(H, H)`. It does not change
        them: its sectors are copies that share the arrays.

    Attributes
    ----------
    even, odd : FermionicHamiltonian
        The two Hamiltonians. They cannot be changed. Each of them acts only on the states of its
        parity, which is its attribute `parity`: with other states there is an error.
    L : int
        Number of sites.

    Examples
    --------
    The ground state of this chain has an odd number of fermions:

    >>> from freefermions import GaussianState, XYChain, expect
    >>> H = XYChain(10, Jx=1.0, Jy=1.0, h=0.3, pbc=True)
    >>> [round(energy, 4) for energy in H.sector_energies()]
    [-12.9107, -12.9443]
    >>> state = GaussianState.ground(H)
    >>> round(state.parity_expectation), round(expect(H, state), 4)
    (-1, -12.9443)
    >>> round(H.ground_state_energy(), 4)
    -12.9443
    """

    even: FermionicHamiltonian
    odd: FermionicHamiltonian

    def __post_init__(self) -> None:
        for parity, (name, H) in enumerate((("even", self.even), ("odd", self.odd))):
            if not isinstance(H, FermionicHamiltonian):
                raise TypeError(f"{name} must be a FermionicHamiltonian, got {type(H).__name__}")
            if H.parity not in (None, parity):
                raise ValueError(
                    f"the argument {name} is the {_parity_name(1 - parity)} sector of a periodic spin "
                    "chain: give even and odd in this order"
                )
            object.__setattr__(self, name, H._as_sector(parity))  # the class is frozen
        if self.even.L != self.odd.L:
            raise ValueError(
                "even and odd must have the same number of sites, "
                f"got {self.even.L} and {self.odd.L}"
            )

    def __repr__(self) -> str:
        return f"PeriodicSpinChain(L={self.L})"

    def __getattr__(self, name: str) -> Any:  # only for the names that do not exist
        hint = ""
        if name in ("parity", "vacuum_parity"):
            hint = (
                " of its own: it holds the two sectors, H.even with parity 0 and H.odd with parity 1, and "
                "each has its vacuum, as in H.even.vacuum_parity(). The parity of the ground state is "
                "GaussianState.ground(H).parity_expectation, 1 if even and -1 if odd"
            )
        elif name in ("A", "B", "bdg_matrix") or hasattr(FermionicHamiltonian, name):
            hint = (
                ": it has one for each parity, in H.even and H.odd. The lowest energies of the two "
                "sectors are H.sector_energies()"
            )
        raise AttributeError(f"a PeriodicSpinChain has no {name}{hint}")

    @property
    def L(self) -> int:
        return self.even.L

    def _sector(self, parity: int | None) -> FermionicHamiltonian:
        if parity is None:
            raise ValueError("a periodic spin chain has a Hamiltonian only for a given parity")
        return self.odd if parity else self.even

    def ground_state_energy(self) -> float:
        """
        Energy of the ground state of the spin chain, the smaller of the two `sector_energies`.

        It is the energy of the state `GaussianState.ground(H)`.

        Returns
        -------
        E0 : float
            The energy.
        """
        return min(self.sector_energies())

    def sector_energies(self) -> tuple[float, float]:
        """
        Lowest energy of the spin chain in each parity sector.

        The Hamiltonian of a sector describes the spin chain only on the states of that parity. When
        its Bogoliubov vacuum has the other parity, the lowest state of the sector holds the
        quasiparticle of lowest energy. `GaussianState.ground(H, parity)` is that state, and
        `ground_state_energy` of `H.even` and `H.odd` gives the same two energies.

        Returns
        -------
        E_even, E_odd : float
            The two energies. The smaller one is `ground_state_energy()`.
        """
        return self.even.ground_state_energy(), self.odd.ground_state_energy()
