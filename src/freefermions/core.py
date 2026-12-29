"""
Core module for free fermion Hamiltonians.

This module provides the FermionicHamiltonian class for quadratic fermionic
Hamiltonians of the form:

H = sum_{ij} A_{ij} (c†_i c_j - c_j c†_i) + sum_{ij} (B_{ij} c†_i c†_j + B*_{ij} c_j c_i)

The Bogoliubov-de Gennes formalism is used for diagonalization.
"""

import numpy as np


def _antidiagonal_blocks(T: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Orthogonal transformation of a real antisymmetric matrix T, 2L x 2L, to two blocks C and -C^T.

    Returns the matrices P, Q (2L x L) and C (L x L) with T Q = P C and T P = -Q C^T, where the
    columns of P and Q together are orthonormal. T is overwritten.

    Householder reflections 1 - 2 v v^T bring T to a tridiagonal form, where the elements that do
    not vanish connect an even index with an odd one.
    """
    n = len(T)
    reflections = np.zeros((n, n))  # the vectors v, as columns
    for k in range(n - 2):
        v = T[k, k + 1 :].copy()
        scale = np.abs(v).max()
        if scale == 0:
            continue
        v /= scale  # the squares of very small elements would underflow
        norm = np.linalg.norm(v)
        T[k, k + 1] = -np.copysign(norm * scale, v[0])
        v[0] += np.copysign(norm, v[0])
        v /= np.linalg.norm(v)
        rest = T[k + 1 :, k + 1 :]
        w = 2 * (rest @ v)
        rest += np.stack([v, w], axis=1) @ np.stack([w, -v])
        reflections[k + 1 :, k] = v

    # The product of all the reflections, in order, is 1 - V S^-1 V^T, where V holds their vectors
    # and S is the upper triangle of V^T V with 1/2 on the diagonal.
    S = np.triu(reflections.T @ reflections, 1) + np.eye(n) / 2
    O = np.eye(n) - reflections @ np.linalg.solve(S, reflections.T)

    above = np.diagonal(T, 1)
    C = np.diag(above[::2]) - np.diag(above[1::2], -1)
    return O[:, ::2], O[:, 1::2], C


class FermionicHamiltonian:
    """
    Quadratic fermionic Hamiltonian.

        H = sum_ij A_ij (c†_i c_j - c_j c†_i) + sum_ij (B_ij c†_i c†_j + B*_ij c_j c_i)
          = sum_k ε_k (2 η†_k η_k - 1)

    with A Hermitian and B antisymmetric. One quasiparticle η_k costs the energy 2 ε_k.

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
        The L values ε_k >= 0: half the excitation energies.
    U, V : np.ndarray
        Bogoliubov transformation matrices.
    bdg_eigenvalues : np.ndarray
        All 2L eigenvalues of the BdG matrix, in ascending order.
    bdg_eigenvectors : np.ndarray
        The corresponding eigenvectors, as columns (2L x 2L).
    """

    def __init__(self, A: np.ndarray, B: np.ndarray, auto_diagonalize: bool = True):
        """
        Parameters
        ----------
        A : np.ndarray
            Hopping matrix. Must be Hermitian.
        B : np.ndarray
            Pairing matrix. Must be antisymmetric.
        auto_diagonalize : bool
            If True, diagonalize immediately after construction. Otherwise the
            diagonalization runs when one of its results is first needed.
        """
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

        # (energies, U, V, bdg_eigenvalues, bdg_eigenvectors), set by diagonalize()
        self._solution: tuple[np.ndarray, ...] | None = None

        if auto_diagonalize:
            self.diagonalize()

    def _solved(self) -> tuple[np.ndarray, ...]:
        """The diagonalization results, computed on first use."""
        if self._solution is None:
            self.diagonalize()
        assert self._solution is not None
        return self._solution

    @property
    def energies(self) -> np.ndarray:
        return self._solved()[0]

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
        if not np.allclose(A, A.conj().T):
            raise ValueError("A must be Hermitian (A = A†)")
        if not np.allclose(B, -B.T):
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

        # An eigenvector (u, v) with φ = u + v and ψ = u - v gives i T z = ε z, with z = (φ, -iψ)
        # and T real and antisymmetric.
        T = np.block([[(A + B).imag, (A - B).real], [-(A + B).real, (A - B).imag]])
        T = (T - T.T) / 2

        # T = O [[0, C], [-C^T, 0]] O^T with O orthogonal, whose two halves are first and second.
        if T[:L, :L].any() or T[L:, L:].any():
            first, second, C = _antidiagonal_blocks(T)
        else:  # A and B are real
            first, second, C = np.eye(2 * L, L), np.eye(2 * L, L, -L), T[:L, L:]

        # The singular vectors of C give the modes, also those of zero energy, as exact
        # particle-hole pairs. The order is reversed, so that the energies are ascending.
        X, energies, Yt = np.linalg.svd(C)
        energies = energies[::-1].copy()
        energies[energies <= 2 * L * np.finfo(float).eps * energies[-1]] = 0.0
        phi, minus_i_psi = np.split(first @ X[:, ::-1] - 1j * (second @ Yt[::-1].T), 2)
        U = (phi + 1j * minus_i_psi) / 2
        V = (phi - 1j * minus_i_psi) / 2

        holes = np.vstack([V.conj(), U.conj()])
        bdg_eigenvalues = np.concatenate([-energies[::-1], energies])
        bdg_eigenvectors = np.hstack([holes[:, ::-1], np.vstack([U, V])])
        self._solution = (energies, U, V, bdg_eigenvalues, bdg_eigenvectors)

        return energies, U, V

    def ground_state_energy(self) -> float:
        """
        Energy of the Bogoliubov vacuum, the lowest eigenvalue of H.

            E_0 = -sum_k ε_k

        With periodic boundaries the vacuum may not belong to the parity sector of
        H: see `ground_state_energy_and_parity`.

        Returns
        -------
        E0 : float
            The energy.
        """
        return -float(np.sum(np.abs(self.energies)))

    def vacuum_parity(self) -> int:
        """
        Fermion parity of the Bogoliubov vacuum.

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
            Fermion parity of the state (0 = even, 1 = odd). If None, the
            vacuum is returned.

        Returns
        -------
        U, V : np.ndarray
            Bogoliubov matrices of the state (copies).
        """
        U, V = self.U.copy(), self.V.copy()
        if parity is not None and parity != self.vacuum_parity():
            k = np.argmin(np.abs(self.energies))
            U[:, k], V[:, k] = self.V[:, k].conj(), self.U[:, k].conj()
        return U, V

    def copy(self) -> "FermionicHamiltonian":
        """Deep copy of the Hamiltonian."""
        return FermionicHamiltonian(self.A.copy(), self.B.copy())
