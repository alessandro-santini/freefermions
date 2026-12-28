"""
Correlation functions for free fermion systems.

This module computes various correlation functions from the Bogoliubov
transformation matrices, including:
- Fermionic correlators: G = <c†c>, F = <cc>
- Spin correlators: <σ^x σ^x>, <σ^z σ^z>
- Entanglement entropy

The XX correlator is computed using the Pfaffian method, which properly
accounts for the Jordan-Wigner string.
"""

import numpy as np
from typing import Optional
from .core import FermionicHamiltonian


try:  # optional accelerator: pip install numba scipy
    import scipy  # noqa: F401  numba needs scipy's LAPACK and aborts without it
    from numba import njit, prange
    HAVE_NUMBA = True
except ImportError:
    HAVE_NUMBA = False
    prange = range

    def njit(*args, **kwargs):
        return lambda f: f


def _pfaffian_numpy(A):
    """In-place Parlett-Reid Pfaffian with numpy slice operations."""
    n = A.shape[0]
    if n % 2:
        return 0j
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        kp = k + 1 + np.abs(A[k + 1:, k]).argmax()
        if kp != k + 1:  # swap rows and columns k+1 <-> kp, flips the sign
            A[[k + 1, kp], :] = A[[kp, k + 1], :]
            A[:, [k + 1, kp]] = A[:, [kp, k + 1]]
            pf = -pf
        if A[k + 1, k] == 0:
            return 0j
        pf *= A[k, k + 1]
        if k + 2 < n:
            tau = A[k, k + 2:] / A[k, k + 1]
            col = A[k + 2:, k + 1]
            A[k + 2:, k + 2:] += np.outer(tau, col) - np.outer(col, tau)
    return pf


@njit(cache=True)
def _pfaffian_loops(A):
    """Same algorithm as _pfaffian_numpy with explicit loops, for numba."""
    n = A.shape[0]
    if n % 2:
        return 0j
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        kp = k + 1
        for r in range(k + 2, n):
            if abs(A[r, k]) > abs(A[kp, k]):
                kp = r
        if kp != k + 1:
            for m in range(n):
                A[k + 1, m], A[kp, m] = A[kp, m], A[k + 1, m]
            for m in range(n):
                A[m, k + 1], A[m, kp] = A[m, kp], A[m, k + 1]
            pf = -pf
        if A[k + 1, k] == 0:
            return 0j
        pf *= A[k, k + 1]
        tau = A[k, k + 2:] / A[k, k + 1]
        col = A[k + 2:, k + 1].copy()
        m = n - k - 2
        for r in range(m):  # rank-2 update of the upper triangle ...
            row = A[k + 2 + r, k + 2:]
            for c in range(r + 1, m):
                row[c] += tau[r] * col[c] - col[r] * tau[c]
        for r in range(m):  # ... mirrored into the lower one
            for c in range(r + 1, m):
                A[k + 2 + c, k + 2 + r] = -A[k + 2 + r, k + 2 + c]
    return pf


_pfaffian_inplace = _pfaffian_loops if HAVE_NUMBA else _pfaffian_numpy


def _shuffled(n):
    # prange hands each thread one contiguous chunk, but the cost per item grows
    # like size^3: a fixed shuffle spreads the expensive items over all threads.
    return np.random.default_rng(0).permutation(n)


@njit(parallel=True, cache=True)
def _xx_matrix(Gamma, I, J):
    """<sigma^x_i sigma^x_j> for the site pairs (I[p], J[p]), I[p] < J[p]."""
    XX = np.eye(Gamma.shape[0] // 2, dtype=np.complex128)
    for p in prange(I.size):
        i, j = I[p], J[p]
        # operators (b_i, a_{i+1}, b_{i+1}, ..., a_j): contiguous indices 2i+1..2j
        M = Gamma[2 * i + 1:2 * j + 1, 2 * i + 1:2 * j + 1]
        xx = (-1j) ** (j - i) * _pfaffian_inplace((M - M.T) / 2)
        XX[i, j] = xx
        XX[j, i] = xx
    return XX


@njit(cache=True)
def _entropy(G, F, l):
    """Entanglement entropy of sites [0, l) from the correlators G, F."""
    Gs, Fs, I = G[:l, :l], F[:l, :l], np.eye(l)

    # 2l x 2l Majorana covariance matrix of the subsystem
    A = np.empty((2 * l, 2 * l), dtype=np.complex128)
    A[:l, :l] = -1j * (Gs - Gs.T + Fs - Fs.conj())
    A[:l, l:] = -I + Gs + Gs.T - Fs - Fs.conj()
    A[l:, :l] = I - Gs - Gs.T - Fs - Fs.conj()
    A[l:, l:] = -1j * (Gs - Gs.T - Fs + Fs.conj())

    # Eigenvalues of i*A give the entanglement spectrum; clip to avoid log(0)
    Pq = (1 + np.linalg.eigvalsh(1j * A)[l:]) / 2
    Pq = np.minimum(np.maximum(Pq, 1e-15), 1 - 1e-15)
    return -np.sum(Pq * np.log(Pq) + (1 - Pq) * np.log(1 - Pq))


@njit(parallel=True, cache=True)
def _entropy_profile(G, F, sizes):
    S = np.empty(sizes.size)
    for p in prange(sizes.size):
        S[sizes[p] - 1] = _entropy(G, F, sizes[p])
    return S


def pfaffian(A: np.ndarray) -> complex:
    """
    Pfaffian of an antisymmetric matrix, O(n^3).

    Parlett-Reid tridiagonalization with partial pivoting (Wimmer,
    arXiv:1102.3440): each step eliminates one 2x2 block and contributes
    a factor A[k, k+1]; each row/column swap flips the sign.
    """
    return _pfaffian_inplace(np.array(A, dtype=np.complex128))  # copy


class CorrelationFunctions:
    """
    Compute and store correlation functions for free fermion ground states.

    The correlation functions are parametrized by two matrices:
    - G_{ij} = <c†_i c_j> : Normal Green's function
    - F_{ij} = <c_i c_j>  : Anomalous (pairing) correlator

    For the ground state of a quadratic Hamiltonian:
    G = V* V^T
    F = V* U^T

    Attributes
    ----------
    L : int
        System size.
    G : np.ndarray
        Normal correlation matrix <c†_i c_j>.
    F : np.ndarray
        Anomalous correlation matrix <c_i c_j>.
    """

    def __init__(self, hamiltonian: Optional[FermionicHamiltonian] = None):
        """
        Initialize correlation functions.

        Parameters
        ----------
        hamiltonian : FermionicHamiltonian, optional
            If provided, compute correlations from ground state.
        """
        self.L = None
        self.U = None
        self.V = None
        self.G = None
        self.F = None
        self._Gamma = None  # Covariance matrix for Pfaffian calculations

        if hamiltonian is not None:
            self.from_hamiltonian(hamiltonian)

    def from_hamiltonian(self, H: FermionicHamiltonian):
        """
        Initialize from a diagonalized Hamiltonian (ground state).

        Parameters
        ----------
        H : FermionicHamiltonian
            Diagonalized Hamiltonian.
        """
        if H.U is None:
            H.diagonalize()

        self.L = H.L
        self.U = H.U.copy()
        self.V = H.V.copy()
        self._compute_fermionic_correlators()

    def from_UV(self, U: np.ndarray, V: np.ndarray):
        """
        Initialize from Bogoliubov transformation matrices.

        Parameters
        ----------
        U : np.ndarray
            Particle component (L x L).
        V : np.ndarray
            Hole component (L x L).
        """
        self.L = U.shape[0]
        self.U = U.copy()
        self.V = V.copy()
        self._compute_fermionic_correlators()

    def _compute_fermionic_correlators(self):
        """
        Compute G and F from U and V matrices.

        For the ground state (vacuum of Bogoliubov quasiparticles):
        G_{ij} = <c†_i c_j> = (V* V^T)_{ij}
        F_{ij} = <c_i c_j> = (V* U^T)_{ij}
        """
        self.G = self.V.conj() @ self.V.T
        self.F = self.V.conj() @ self.U.T
        self._Gamma = None  # Reset covariance matrix

    def _build_majorana_correlator_matrix(self):
        """
        Build the full Majorana two-point correlator matrix.

        For Majorana fermions a_j = c_j + c†_j, b_j = i(c†_j - c_j), we compute
        the matrix M where M[m,n] = <γ_m γ_n> with interleaved ordering:
        γ_{2j} = a_j, γ_{2j+1} = b_j

        This matrix is used for computing XX correlators via Pfaffian.
        The off-diagonal part is antisymmetric (M[m,n] = -M[n,m] for m≠n)
        while M[m,m] = 1 (Majorana normalization).

        From the fermion correlators G = <c†c> and F = <cc>:
        <a_i a_j> = G_ij - G_ji + 2i*Im(F_ij) + δ_ij
        <b_i b_j> = G_ij - G_ji - 2i*Im(F_ij) + δ_ij
        <a_i b_j> = i[δ_ij - G_ij - G_ji - 2*Re(F_ij)]
        <b_i a_j> = -<a_i b_j>
        """
        if self._Gamma is not None:
            return

        # The formulas above are written for G_ij = <c†_i c_j> and F_ij = <c_i c_j>.
        # The stored matrices are G = V* V^T and F = V* U^T, which are the transpose
        # of the former and minus the latter. For real states G is symmetric and the
        # transpose is invisible; it matters for time-evolved states.
        G, F = self.G.T, -self.F
        I = np.eye(self.L)

        # Interleaved ordering (a_0, b_0, a_1, b_1, ..., a_{L-1}, b_{L-1})
        Gamma = np.empty((2*self.L, 2*self.L), dtype=complex)
        Gamma[0::2, 0::2] = G - G.T + 2j*F.imag + I            # <a_i a_j>
        Gamma[1::2, 1::2] = G - G.T - 2j*F.imag + I            # <b_i b_j>
        Gamma[0::2, 1::2] = 1j*(I - G - G.T - 2*F.real)        # <a_i b_j>
        Gamma[1::2, 0::2] = 1j*(G + G.T - 2*F.real - I)        # <b_i a_j>
        self._Gamma = Gamma

    # ---------- ZZ Correlator ----------
    def zz_correlator(self, i: int, j: int) -> complex:
        """
        Compute <sigma^z_i sigma^z_j>.

        Using sigma^z = 1 - 2n = 1 - 2c†c and Wick's theorem:
        <sigma^z_i sigma^z_j> = (1 - 2<n_i>)(1 - 2<n_j>) + 4*(<c†_i c_j><c_i c†_j> - <c†_i c†_j><c_i c_j>)
                              = (1 - 2G_ii)(1 - 2G_jj) + 4*(|G_ij|² - |F_ij|²)   for i != j

        Parameters
        ----------
        i, j : int
            Site indices.

        Returns
        -------
        corr : complex
            The ZZ correlation function.
        """
        if i == j:
            return 1.0 + 0j

        Gii, Gjj = self.G[i, i], self.G[j, j]
        Gij = self.G[i, j]
        Fij = self.F[i, j]

        mz_i = 1 - 2*Gii  # <sigma^z_i>
        mz_j = 1 - 2*Gjj  # <sigma^z_j>

        # Connected correlator from Wick's theorem:
        # <n_i n_j> = G_ii G_jj - |G_ij|² + |F_ij|²
        # So: <σ^z_i σ^z_j> = <σ^z_i><σ^z_j> + 4(|F_ij|² - |G_ij|²)
        connected = 4*(np.abs(Fij)**2 - np.abs(Gij)**2)

        return mz_i * mz_j + connected

    def zz_correlator_matrix(self) -> np.ndarray:
        """
        Compute the full ZZ correlation matrix.

        Returns
        -------
        ZZ : np.ndarray
            Matrix where ZZ[i,j] = <sigma^z_i sigma^z_j>.
        """
        L = self.L
        ZZ = np.zeros((L, L), dtype=complex)

        mz = np.diag(1 - 2*self.G)  # <sigma^z>
        mz_outer = np.outer(mz, mz)  # <sigma^z_i><sigma^z_j>

        # Connected part: 4*(|F_ij|² - |G_ij|²)
        connected = 4*(np.abs(self.F)**2 - np.abs(self.G)**2)

        ZZ = mz_outer + connected
        np.fill_diagonal(ZZ, 1.0)  # <sigma^z_i sigma^z_i> = 1

        return np.real_if_close(ZZ)

    # ---------- XX Correlator ----------
    def xx_correlator(self, i: int, j: int) -> complex:
        """
        Compute <sigma^x_i sigma^x_j> using the Pfaffian of Majorana correlators.

        For free fermions after Jordan-Wigner transformation:
        σ^x_i σ^x_j = a_i (∏_{k=i}^{j-1} σ^z_k) a_j

        where a_k = c_k + c†_k are Majorana fermions. Using σ^z_k = -i a_k b_k,
        this becomes:
        <σ^x_i σ^x_j> = (-i)^n <b_i a_{i+1} b_{i+1} ... a_{j-1} b_{j-1} a_j>

        where n = j - i. By Wick's theorem for Majorana fermions, this is:
        <σ^x_i σ^x_j> = (-i)^n × Pf(M_sub)

        where M_sub is the 2n × 2n antisymmetric matrix of Majorana correlators
        for the operators (b_i, a_{i+1}, b_{i+1}, ..., a_{j-1}, b_{j-1}, a_j).

        Parameters
        ----------
        i, j : int
            Site indices.

        Returns
        -------
        corr : complex
            The XX correlation function.
        """
        if i > j:
            i, j = j, i

        if i == j:
            return 1.0 + 0j

        n = j - i  # Distance

        # Build the Majorana correlator matrix if not already done
        self._build_majorana_correlator_matrix()

        # Majorana operators (b_i, a_{i+1}, b_{i+1}, ..., a_{j-1}, b_{j-1}, a_j).
        # With interleaved indexing γ_{2k} = a_k, γ_{2k+1} = b_k these are the
        # contiguous indices 2i+1 ... 2j, so the 2n × 2n submatrix is a slice.
        M_sub = self._Gamma[2*i + 1:2*j + 1, 2*i + 1:2*j + 1]

        # Make it antisymmetric (the off-diagonal parts already are)
        # The diagonal of <γ_m γ_m> = 1, but for Pfaffian we need antisymmetric matrix
        # So we use (M - M.T) / 2 for the antisymmetric part
        M_antisym = (M_sub - M_sub.T) / 2

        # Compute Pfaffian
        pf = pfaffian(M_antisym)

        # Multiply by (-i)^n
        result = ((-1j) ** n) * pf

        return result

    def xx_correlator_matrix(self) -> np.ndarray:
        """
        Compute the full XX correlation matrix.

        This computes <sigma^x_i sigma^x_j> for all pairs i, j.
        Note: one O(n³) Pfaffian per pair, O(L⁵) in total. Compiled and
        run in parallel over the pairs when numba is installed.

        Returns
        -------
        XX : np.ndarray
            Matrix where XX[i,j] = <sigma^x_i sigma^x_j>.
        """
        self._build_majorana_correlator_matrix()
        I, J = np.triu_indices(self.L, 1)
        order = _shuffled(I.size)
        return np.real_if_close(_xx_matrix(self._Gamma, I[order], J[order]))

    # ---------- Local magnetizations ----------
    def magnetization_z(self) -> np.ndarray:
        """
        Compute local z-magnetization <sigma^z_i> = 1 - 2<n_i>.

        Returns
        -------
        mz : np.ndarray
            Array of local z-magnetizations.
        """
        return np.real_if_close(1 - 2*np.diag(self.G))

    def magnetization_x(self) -> np.ndarray:
        """
        Compute local x-magnetization <sigma^x_i>.

        For translationally invariant ground states, this is typically zero
        unless there is symmetry breaking.

        Returns
        -------
        mx : np.ndarray
            Array of local x-magnetizations.
        """
        # <sigma^x_i> = <c_i + c†_i> = 0 for number-conserving states
        # For BCS-type states with pairing, this can be non-zero
        # It's related to the anomalous correlator
        L = self.L
        mx = np.zeros(L, dtype=complex)

        for i in range(L):
            # <sigma^x_i> involves a Pfaffian of a 2x2 matrix at site i
            # which simplifies to a determinant
            # Actually for a single site: <sigma^x_i> = <c_i + c†_i>
            # This is typically 0 by fermion number parity unless in a coherent state
            mx[i] = 0  # Zero for standard ground states

        return np.real_if_close(mx)

    # ---------- Entanglement Entropy ----------
    def entanglement_entropy(self, subsystem_size: int) -> float:
        """
        Compute entanglement entropy for a contiguous subsystem.

        Uses the correlation matrix method: eigenvalues of the reduced
        correlation matrix give the entanglement spectrum.

        Parameters
        ----------
        subsystem_size : int
            Size of the subsystem (sites 0 to subsystem_size-1).

        Returns
        -------
        S : float
            von Neumann entanglement entropy.
        """
        l = subsystem_size
        if l <= 0 or l >= self.L:
            return 0.0

        G, F = self.G.astype(complex), self.F.astype(complex)
        return float(_entropy(G, F, l))

    def entanglement_entropy_profile(self) -> np.ndarray:
        """
        Compute entanglement entropy for all bipartitions.

        Returns
        -------
        S : np.ndarray
            Array of entanglement entropies for subsystem sizes 1 to L-1.
        """
        G, F = self.G.astype(complex), self.F.astype(complex)
        return _entropy_profile(G, F, 1 + _shuffled(self.L - 1))

    # ---------- Energy ----------
    def energy(self, H: FermionicHamiltonian) -> float:
        """
        Compute expectation value of energy for the current state.

        Parameters
        ----------
        H : FermionicHamiltonian
            Hamiltonian to compute energy with.

        Returns
        -------
        E : float
            Energy expectation value.
        """
        # E = sum_ij A_ij (G - (I - G*))_ij + sum_ij B_ij (F - F†)_ij
        A_term = np.einsum('ij,ij->', H.A, self.G - (np.eye(self.L) - self.G.conj()))
        B_term = np.einsum('ij,ij->', H.B, self.F - self.F.conj().T)

        return float(np.real_if_close(A_term + B_term))
