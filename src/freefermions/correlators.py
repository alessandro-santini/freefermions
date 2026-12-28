"""
Correlation functions for free fermion systems.

This module computes various correlation functions from the Bogoliubov
transformation matrices, including:
- Fermionic correlators: the normal (G) and anomalous (F) correlation matrices
- Spin correlators: <σ^x σ^x>, <σ^z σ^z>
- Entanglement entropy

The XX correlator is computed using the Pfaffian method, which properly
accounts for the Jordan-Wigner string.
"""

import numpy as np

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
        pivot = k + 1 + np.abs(A[k + 1 :, k]).argmax()
        if pivot != k + 1:  # swap rows and columns k+1 <-> pivot, flips the sign
            A[[k + 1, pivot], :] = A[[pivot, k + 1], :]
            A[:, [k + 1, pivot]] = A[:, [pivot, k + 1]]
            pf = -pf
        if A[k + 1, k] == 0:
            return 0j
        pf *= A[k, k + 1]
        if k + 2 < n:
            tau = A[k, k + 2 :] / A[k, k + 1]
            col = A[k + 2 :, k + 1]
            A[k + 2 :, k + 2 :] += np.outer(tau, col) - np.outer(col, tau)
    return pf


@njit(cache=True)
def _pfaffian_loops(A):
    """Same algorithm as _pfaffian_numpy with explicit loops, for numba."""
    n = A.shape[0]
    if n % 2:
        return 0j
    pf = 1.0 + 0j
    for k in range(0, n - 1, 2):
        pivot = k + 1
        for r in range(k + 2, n):
            if abs(A[r, k]) > abs(A[pivot, k]):
                pivot = r
        if pivot != k + 1:
            for idx in range(n):
                A[k + 1, idx], A[pivot, idx] = A[pivot, idx], A[k + 1, idx]
            for idx in range(n):
                A[idx, k + 1], A[idx, pivot] = A[idx, pivot], A[idx, k + 1]
            pf = -pf
        if A[k + 1, k] == 0:
            return 0j
        pf *= A[k, k + 1]
        tau = A[k, k + 2 :] / A[k, k + 1]
        col = A[k + 2 :, k + 1].copy()
        n_rest = n - k - 2
        for r in range(n_rest):  # rank-2 update of the upper triangle ...
            row = A[k + 2 + r, k + 2 :]
            for c in range(r + 1, n_rest):
                row[c] += tau[r] * col[c] - col[r] * tau[c]
        for r in range(n_rest):  # ... mirrored into the lower one
            for c in range(r + 1, n_rest):
                A[k + 2 + c, k + 2 + r] = -A[k + 2 + r, k + 2 + c]
    return pf


_pfaffian_inplace = _pfaffian_loops if HAVE_NUMBA else _pfaffian_numpy


def _fixed_permutation(n):
    # prange hands each thread one contiguous chunk, but the cost per item grows
    # like size^3: a fixed (seeded) shuffle spreads the expensive items over all threads.
    return np.random.default_rng(0).permutation(n)


@njit(parallel=True, cache=True)
def _xx_matrix(Gamma, rows, cols):
    """<sigma^x_i sigma^x_j> for the site pairs (rows[p], cols[p]), rows[p] < cols[p]."""
    XX = np.eye(Gamma.shape[0] // 2, dtype=np.complex128)
    for p in prange(rows.size):
        i, j = rows[p], cols[p]
        # operators (b_i, a_{i+1}, b_{i+1}, ..., a_j): contiguous indices 2i+1..2j
        Gamma_sub = Gamma[2 * i + 1 : 2 * j + 1, 2 * i + 1 : 2 * j + 1]
        value = (-1j) ** (j - i) * _pfaffian_inplace((Gamma_sub - Gamma_sub.T) / 2)
        XX[i, j] = value
        XX[j, i] = value
    return XX


@njit(cache=True)
def _entropy(G, F, ell):
    """Entanglement entropy of sites [0, ell) from the stored correlators G, F."""
    G_sub, F_sub, I = G[:ell, :ell], F[:ell, :ell], np.eye(ell)

    # 2 ell x 2 ell Majorana covariance matrix of the subsystem
    cov = np.empty((2 * ell, 2 * ell), dtype=np.complex128)
    cov[:ell, :ell] = -1j * (G_sub - G_sub.T + F_sub - F_sub.conj())
    cov[:ell, ell:] = -I + G_sub + G_sub.T - F_sub - F_sub.conj()
    cov[ell:, :ell] = I - G_sub - G_sub.T - F_sub - F_sub.conj()
    cov[ell:, ell:] = -1j * (G_sub - G_sub.T - F_sub + F_sub.conj())

    # Eigenvalues of i*cov give the entanglement spectrum; clip to avoid log(0)
    occupations = (1 + np.linalg.eigvalsh(1j * cov)[ell:]) / 2
    occupations = np.minimum(np.maximum(occupations, 1e-15), 1 - 1e-15)
    return -np.sum(occupations * np.log(occupations) + (1 - occupations) * np.log(1 - occupations))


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
    Compute and store correlation functions of a free fermion state.

    The state (a ground state or a time-evolved state) is described by its
    normal and anomalous correlation matrices, stored as

    - `G[i, j] = <c†_j c_i>`: normal correlation matrix
    - `F[i, j] = <c_j c_i>`: anomalous (pairing) correlation matrix

    For the vacuum of the Bogoliubov quasiparticles defined by U and V:

        G = V* V^T
        F = V* U^T

    Attributes
    ----------
    L : int
        System size.
    U, V : np.ndarray
        Bogoliubov matrices of the state.
    G : np.ndarray
        Normal correlation matrix, `G[i, j] = <c†_j c_i>`.
    F : np.ndarray
        Anomalous correlation matrix, `F[i, j] = <c_j c_i>`.
    """

    def __init__(self, H: FermionicHamiltonian | None = None, parity: int | None = None):
        """
        Parameters
        ----------
        H : FermionicHamiltonian, optional
            If provided, compute the correlations of its ground state.
        parity : int, optional
            Fermion parity of the state (0 = even, 1 = odd): the state is the
            lowest state of H with that parity. If None, it is the Bogoliubov
            vacuum. With periodic boundaries pass the parity of the sector, so
            that the state is a state of the spin chain.
        """
        self.L: int
        self.U: np.ndarray
        self.V: np.ndarray
        self.G: np.ndarray
        self.F: np.ndarray
        # Majorana two-point matrix <γ_m γ_n>, built on demand
        self._Gamma: np.ndarray | None = None

        if H is not None:
            self._set_bogoliubov(*H.bogoliubov_matrices(parity))

    @classmethod
    def from_hamiltonian(
        cls, H: FermionicHamiltonian, parity: int | None = None
    ) -> "CorrelationFunctions":
        """Correlation functions of the lowest state of H with the given parity (see the constructor)."""
        return cls(H, parity)

    @classmethod
    def from_bogoliubov(cls, U: np.ndarray, V: np.ndarray) -> "CorrelationFunctions":
        """
        Correlation functions of the state defined by Bogoliubov matrices.

        Parameters
        ----------
        U : np.ndarray
            Particle component (L x L).
        V : np.ndarray
            Hole component (L x L).
        """
        corr = cls()
        corr._set_bogoliubov(U, V)
        return corr

    def _set_bogoliubov(self, U: np.ndarray, V: np.ndarray) -> None:
        """Store copies of U and V and compute the normal and anomalous correlators."""
        self.L = U.shape[0]
        self.U = U.copy()
        self.V = V.copy()
        self.G = self.V.conj() @ self.V.T
        self.F = self.V.conj() @ self.U.T
        self._Gamma = None  # depends on G and F

    def _majorana_correlator(self) -> np.ndarray:
        """
        The Majorana two-point matrix Γ, built once and kept in self._Gamma.

        For Majorana fermions a_j = c_j + c†_j, b_j = i(c†_j - c_j), Γ is
        the matrix Γ[m,n] = <γ_m γ_n> with interleaved ordering:
        γ_{2j} = a_j, γ_{2j+1} = b_j

        This matrix is used for computing XX correlators via Pfaffian.
        The off-diagonal part is antisymmetric (Γ[m,n] = -Γ[n,m] for m≠n)
        while Γ[m,m] = 1 (Majorana normalization).

        With n_ij = <c†_i c_j> (normal) and p_ij = <c_i c_j> (anomalous):
        <a_i a_j> = n_ij - n_ji + 2i*Im(p_ij) + δ_ij
        <b_i b_j> = n_ij - n_ji - 2i*Im(p_ij) + δ_ij
        <a_i b_j> = i[δ_ij - n_ij - n_ji - 2*Re(p_ij)]
        <b_i a_j> = -<a_i b_j>
        """
        if self._Gamma is not None:
            return self._Gamma

        # n and p above are the transpose of the stored G and minus the stored F.
        # For real states G is symmetric and the transpose is invisible; it
        # matters for time-evolved states.
        normal, anomalous = self.G.T, -self.F
        I = np.eye(self.L)

        # Interleaved ordering (a_0, b_0, a_1, b_1, ..., a_{L-1}, b_{L-1})
        Gamma = np.empty((2 * self.L, 2 * self.L), dtype=complex)
        Gamma[0::2, 0::2] = normal - normal.T + 2j * anomalous.imag + I  # <a_i a_j>
        Gamma[1::2, 1::2] = normal - normal.T - 2j * anomalous.imag + I  # <b_i b_j>
        Gamma[0::2, 1::2] = 1j * (I - normal - normal.T - 2 * anomalous.real)  # <a_i b_j>
        Gamma[1::2, 0::2] = 1j * (normal + normal.T - 2 * anomalous.real - I)  # <b_i a_j>
        self._Gamma = Gamma
        return Gamma

    # ---------- ZZ Correlator ----------
    def zz_correlator(self, i: int, j: int) -> complex:
        """
        Compute `<sigma^z_i sigma^z_j>`.

        Using `sigma^z = 1 - 2n = 1 - 2c†c` and Wick's theorem, for `i != j`:

            <sigma^z_i sigma^z_j>
                = (1 - 2<n_i>)(1 - 2<n_j>) + 4*(<c†_i c_j><c_i c†_j> - <c†_i c†_j><c_i c_j>)
                = (1 - 2G_ii)(1 - 2G_jj) + 4*(|F_ij|² - |G_ij|²)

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

        G_ii, G_jj = self.G[i, i], self.G[j, j]
        G_ij = self.G[i, j]
        F_ij = self.F[i, j]

        mz_i = 1 - 2 * G_ii  # <sigma^z_i>
        mz_j = 1 - 2 * G_jj  # <sigma^z_j>

        # Connected correlator from Wick's theorem:
        # <n_i n_j> = G_ii G_jj - |G_ij|² + |F_ij|²
        # So: <σ^z_i σ^z_j> = <σ^z_i><σ^z_j> + 4(|F_ij|² - |G_ij|²)
        connected = 4 * (np.abs(F_ij) ** 2 - np.abs(G_ij) ** 2)

        return mz_i * mz_j + connected

    def zz_correlator_matrix(self) -> np.ndarray:
        """
        Compute the full ZZ correlation matrix.

        Returns
        -------
        ZZ : np.ndarray
            Matrix where `ZZ[i,j] = <sigma^z_i sigma^z_j>`.
        """
        L = self.L
        ZZ = np.zeros((L, L), dtype=complex)

        mz = np.diag(1 - 2 * self.G)  # <sigma^z>
        disconnected = np.outer(mz, mz)  # <sigma^z_i><sigma^z_j>

        # Connected part: 4*(|F_ij|² - |G_ij|²)
        connected = 4 * (np.abs(self.F) ** 2 - np.abs(self.G) ** 2)

        ZZ = disconnected + connected
        np.fill_diagonal(ZZ, 1.0)  # <sigma^z_i sigma^z_i> = 1

        return np.real_if_close(ZZ)

    # ---------- XX Correlator ----------
    def xx_correlator(self, i: int, j: int) -> complex:
        """
        Compute `<sigma^x_i sigma^x_j>` using the Pfaffian of Majorana correlators.

        For free fermions after Jordan-Wigner transformation:

            σ^x_i σ^x_j = a_i (∏_{k=i}^{j-1} σ^z_k) a_j

        where `a_k = c_k + c†_k` are Majorana fermions. Using `σ^z_k = -i a_k b_k`,
        this becomes:

            <σ^x_i σ^x_j> = (-i)^d <b_i a_{i+1} b_{i+1} ... a_{j-1} b_{j-1} a_j>

        where `d = j - i` is the distance. By Wick's theorem for Majorana fermions:

            <σ^x_i σ^x_j> = (-i)^d × Pf(Γ_sub)

        where `Γ_sub` is the 2d × 2d antisymmetric matrix of Majorana correlators
        for the operators `(b_i, a_{i+1}, b_{i+1}, ..., a_{j-1}, b_{j-1}, a_j)`.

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

        distance = j - i

        Gamma = self._majorana_correlator()

        # Majorana operators (b_i, a_{i+1}, b_{i+1}, ..., a_{j-1}, b_{j-1}, a_j).
        # With interleaved indexing γ_{2k} = a_k, γ_{2k+1} = b_k these are the
        # contiguous indices 2i+1 ... 2j, so the submatrix is a slice.
        Gamma_sub = Gamma[2 * i + 1 : 2 * j + 1, 2 * i + 1 : 2 * j + 1]

        # The diagonal <γ_m γ_m> = 1 is not part of the Pfaffian: keep the
        # antisymmetric part only.
        Gamma_antisym = (Gamma_sub - Gamma_sub.T) / 2

        return ((-1j) ** distance) * pfaffian(Gamma_antisym)

    def xx_correlator_matrix(self) -> np.ndarray:
        """
        Compute the full XX correlation matrix.

        This computes `<sigma^x_i sigma^x_j>` for all pairs i, j.
        It needs one O(n³) Pfaffian per pair, O(L⁵) in total. The loop over the
        pairs is compiled and run in parallel when numba is installed.

        Returns
        -------
        XX : np.ndarray
            Matrix where `XX[i,j] = <sigma^x_i sigma^x_j>`.
        """
        rows, cols = np.triu_indices(self.L, 1)
        order = _fixed_permutation(rows.size)
        return np.real_if_close(_xx_matrix(self._majorana_correlator(), rows[order], cols[order]))

    # ---------- Local magnetizations ----------
    def magnetization_z(self) -> np.ndarray:
        """
        Compute local z-magnetization `<sigma^z_i> = 1 - 2<n_i>`.

        Returns
        -------
        mz : np.ndarray
            Array of local z-magnetizations.
        """
        return np.real_if_close(1 - 2 * np.diag(self.G))

    def magnetization_x(self) -> np.ndarray:
        """
        Local x-magnetization `<sigma^x_i>`: identically zero.

        `sigma^x_i` is odd under fermion parity (it is a product of an odd number
        of Majorana operators), and every state this class can represent has a
        definite parity, so the expectation value vanishes on every site, also
        in the ordered phase. To measure the order parameter use the
        long-distance limit of the XX correlator,
        `m_x^2 = lim_{|i-j| -> inf} <sigma^x_i sigma^x_j>`.

        Returns
        -------
        mx : np.ndarray
            Array of L zeros.
        """
        return np.zeros(self.L)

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
        if subsystem_size <= 0 or subsystem_size >= self.L:
            return 0.0

        G, F = self.G.astype(complex), self.F.astype(complex)
        return float(_entropy(G, F, subsystem_size))

    def entanglement_entropy_profile(self) -> np.ndarray:
        """
        Compute entanglement entropy for all bipartitions.

        Returns
        -------
        S : np.ndarray
            Array of entanglement entropies for subsystem sizes 1 to L-1.
        """
        G, F = self.G.astype(complex), self.F.astype(complex)
        return _entropy_profile(G, F, 1 + _fixed_permutation(self.L - 1))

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
        # <c†_i c_j> = G[j, i] and <c†_i c†_j> = F[i, j]*
        hopping = 2 * np.einsum("ij,ji->", H.A, self.G) - np.trace(H.A)
        pairing = 2 * np.einsum("ij,ij->", H.B, self.F.conj())

        return float(np.real(hopping + pairing))
