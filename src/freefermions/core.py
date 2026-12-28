"""
Core module for free fermion Hamiltonians.

This module provides the FermionicHamiltonian class for quadratic fermionic
Hamiltonians of the form:

H = sum_{ij} A_{ij} (c†_i c_j - c_j c†_i) + sum_{ij} (B_{ij} c†_i c†_j + B*_{ij} c_j c_i)

The Bogoliubov-de Gennes formalism is used for diagonalization.
"""

import numpy as np


class FermionicHamiltonian:
    """
    General quadratic fermionic Hamiltonian.

    The Hamiltonian is parametrized by two matrices:

    - A: Hermitian matrix (hopping terms)
    - B: Anti-symmetric matrix (pairing terms)

    Attributes
    ----------
    L : int
        System size (number of sites).
    A : np.ndarray
        Hopping matrix (Hermitian).
    B : np.ndarray
        Pairing matrix (anti-symmetric).
    bdg_matrix : np.ndarray
        Full BdG Hamiltonian matrix (2L x 2L).
    energies : np.ndarray
        Single-particle energies (the L positive eigenvalues).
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
            Pairing matrix. Must be anti-symmetric.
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
        """Validate that A is Hermitian and B is anti-symmetric."""
        if not np.allclose(A, A.conj().T):
            raise ValueError("A must be Hermitian (A = A†)")
        if not np.allclose(B, -B.T):
            raise ValueError("B must be anti-symmetric (B = -B^T)")
        if A.shape != B.shape:
            raise ValueError(f"A and B must have same shape, got {A.shape} and {B.shape}")

    def diagonalize(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Diagonalize the BdG Hamiltonian.

        The BdG Hamiltonian has particle-hole symmetry, so eigenvalues come
        in pairs ±ε. We extract the positive eigenvalues and the corresponding
        Bogoliubov transformation matrices U and V.

        Returns
        -------
        energies : np.ndarray
            Single-particle energies (positive eigenvalues).
        U : np.ndarray
            Particle component of Bogoliubov transformation.
        V : np.ndarray
            Hole component of Bogoliubov transformation.
        """
        L = self.L

        # Diagonalize the full BdG Hamiltonian
        eigvals, eigvecs = np.linalg.eigh(self.bdg_matrix)
        bdg_eigenvalues = eigvals.copy()
        bdg_eigenvectors = eigvecs.copy()

        # Roll to get positive eigenvalues in first L positions
        # (eigh returns sorted eigenvalues, so negative ones come first)
        eigvals = np.roll(eigvals, L)
        eigvecs = np.roll(eigvecs, L, axis=1)

        # Within a (nearly) degenerate zero-energy subspace eigh returns vectors
        # that are not particle-hole partners: rebuild them as exact pairs.
        num_zero = int(np.sum(eigvals[:L] <= 1e-6 * eigvals[L - 1]))
        if num_zero:
            eigvals[:num_zero], eigvecs[:, :num_zero] = self._pair_zero_modes(
                np.hstack([eigvecs[:, :num_zero], eigvecs[:, 2 * L - num_zero :]])
            )

        # Extract Bogoliubov matrices
        energies = eigvals[:L]
        U = eigvecs[:L, :L].copy()
        V = eigvecs[L:, :L].copy()
        self._solution = (energies, U, V, bdg_eigenvalues, bdg_eigenvectors)

        return energies, U, V

    def _pair_zero_modes(self, subspace: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """
        Particle-hole pairs spanning a subspace of 2m near-zero eigenvectors.

        In the Majorana basis the subspace is spanned by 2m real vectors, and
        the BdG matrix restricted to it is i times a real antisymmetric K. Each
        pair of real vectors with K x = e y, K y = -e x gives the mode
        (x + iy) / sqrt(2) of energy e >= 0, orthogonal to its hole.

        Returns the m energies, ascending, and the modes as columns (2L x m).
        """
        L = self.L
        I = np.eye(L)
        majorana = np.block([[I, 1j * I], [I, -1j * I]]) / np.sqrt(2)
        coords = majorana.conj().T @ subspace
        # the projector on the subspace is real in this basis
        basis = np.linalg.eigh((coords @ coords.conj().T).real)[1][:, -subspace.shape[1] :]
        bdg = majorana.conj().T @ self.bdg_matrix @ majorana

        energies: list[float] = []
        modes: list[np.ndarray] = []
        while basis.shape[1]:
            K = basis.T @ bdg.imag @ basis
            K = (K - K.T) / 2
            _, vecs = np.linalg.eigh(K.T @ K)
            x = vecs[:, 0]  # smallest energy first
            y = K @ x
            y -= x * (x @ y)
            e = float(np.linalg.norm(y))
            y = y / e if e > 1e-14 else vecs[:, 1]
            energies.append(e if e > 1e-14 else 0.0)
            modes.append(majorana @ basis @ (x + 1j * y) / np.sqrt(2))
            rest = np.linalg.svd(np.column_stack([x, y]))[0][:, 2:]
            basis = basis @ rest
        return np.array(energies), np.column_stack(modes)

    def ground_state_energy(self) -> float:
        """
        Compute the ground state energy.

        For the BdG Hamiltonian, the ground state energy is

            E_0 = -sum_k |epsilon_k|

        where `epsilon_k` are the positive single-particle energies.

        Returns
        -------
        E0 : float
            Ground state energy.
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
        """Create a deep copy of the Hamiltonian."""
        return FermionicHamiltonian(self.A.copy(), self.B.copy())
