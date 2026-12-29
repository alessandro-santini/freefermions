"""
Spin correlations and magnetization of Gaussian states, pure and mixed, and of their sums.

The functions act on a GaussianState. The XX correlations are Pfaffians of blocks of its covariance
matrix, which include the Jordan-Wigner string. The class CorrelationFunctions holds the
correlations and the entropies of a pure state given by its Bogoliubov matrices.
"""

from collections.abc import Callable, Iterable

import numpy as np

from ._kernels import (
    HAVE_NUMBA,  # noqa: F401  its public place is here
    _entropy,
    _entropy_profile,
    _fixed_permutation,
    _pfaffian_numpy,  # noqa: F401  used by the tests
    _xx_matrix,
    _xx_matrix_with_parity,
    pfaffian,
)
from .core import FermionicHamiltonian
from .states import (
    GaussianState,
    GaussianSum,
    _check_same_size,
    _check_type,
    _pfaffian_cofactors,
    _sector_pair,
    _site_index,
    _type_error,
)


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
        # Majorana two-point matrix <γ_m γ_n> = 1 + Γ, built on demand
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
        The Majorana two-point matrix <γ_m γ_n>, built once and kept in self._Gamma.

        The Majorana fermions a_j = c_j + c†_j, b_j = i(c†_j - c_j) are in the
        interleaved ordering γ_{2j} = a_j, γ_{2j+1} = b_j.

        Despite the name of the attribute, this matrix is 1 + Γ. In the theory
        pages <γ_m γ_n> = δ_mn + Γ_mn, where Γ = iM is antisymmetric with zero
        diagonal and M is the covariance matrix. Here the diagonal is 1, since
        γ_m² = 1. The XX correlators are Pfaffians of blocks of Γ: they use the
        antisymmetric part of the stored matrix.

        With n_ij = <c†_i c_j> (normal) and p_ij = <c_i c_j> (anomalous):
        <a_i a_j> = n_ij - n_ji + 2i*Im(p_ij) + δ_ij
        <b_i b_j> = n_ij - n_ji - 2i*Im(p_ij) + δ_ij
        <a_i b_j> = i[δ_ij - n_ij - n_ji - 2*Re(p_ij)]
        <b_i a_j> = -<a_j b_i>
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

        where `Γ_sub` is the 2d × 2d block of the antisymmetric matrix
        `Γ_mn = <γ_m γ_n> - δ_mn` for the operators
        `(b_i, a_{i+1}, b_{i+1}, ..., a_{j-1}, b_{j-1}, a_j)`. Its diagonal is zero.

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
        # contiguous indices 2i+1 ... 2j, so the submatrix is a slice of 1 + Γ.
        Gamma_sub = Gamma[2 * i + 1 : 2 * j + 1, 2 * i + 1 : 2 * j + 1]

        # The diagonal <γ_m γ_m> = 1 is not part of the Pfaffian: keep the
        # antisymmetric part only, which is the block of Γ.
        Gamma_antisym = (Gamma_sub - Gamma_sub.T) / 2

        return ((-1j) ** distance) * pfaffian(Gamma_antisym)

    def xx_correlator_matrix(self) -> np.ndarray:
        """
        Compute the full XX correlation matrix.

        This computes `<sigma^x_i sigma^x_j>` for all pairs i, j.
        It needs one O(n³) Pfaffian per pair, O(L⁵) in total. The loop over the
        pairs is compiled with numba and runs in parallel; without numba the
        same loop runs on numpy.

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


# ---------- Functions of a Gaussian state ----------
def _site_pair(state: GaussianState, i: int | None, j: int | None) -> tuple[int, int] | None:
    """The two sites as integers i <= j, or None if none is given."""
    _check_type("state", state, GaussianState)
    return _sorted_pair(i, j, state.L)


def _sorted_pair(i: int | None, j: int | None, L: int) -> tuple[int, int] | None:
    if i is None and j is None:
        return None
    if i is None or j is None:
        raise ValueError("give both i and j for one element, or neither for the matrix")
    i, j = sorted((_site_index("i", i, L), _site_index("j", j, L)))
    return i, j


def _check_state(state: GaussianState | GaussianSum) -> None:
    if not isinstance(state, GaussianSum):
        _check_type("state", state, GaussianState)


# ---------- Functions of a sum ----------
def _without(M: np.ndarray, indices: Iterable[int]) -> np.ndarray:
    """The matrix M without these rows and columns."""
    others = np.delete(np.arange(len(M)), list(indices))
    return M[np.ix_(others, others)]


def _correlation_of_sum(
    state: GaussianSum,
    i: int | None,
    j: int | None,
    correlation: Callable,
    matrix_with_parity: Callable,
    indices: Callable,
) -> np.ndarray | float:
    """
    XX or ZZ correlations of a sum, the matrix or the element of a pair of sites.

    `correlation` is xx or zz, and `matrix_with_parity` gives the averages with P from the matrix M
    of a term. For one element these are the Pfaffian of M without the rows and the columns
    `indices(i, j)`, those of the Majorana operators in the product of the two spin operators.
    """
    pair = _sorted_pair(i, j, state.L)
    if pair is None:
        matrix = state._average(correlation, lambda M: matrix_with_parity(M, state.L))
        np.fill_diagonal(matrix, 1.0)
        return matrix
    if pair[0] == pair[1]:
        return 1.0
    return state._average(
        lambda rho: correlation(rho, *pair),
        lambda M: float(pfaffian(_without(M, indices(*pair))).real),
    )


def _xx_with_parity(M: np.ndarray, L: int) -> np.ndarray:
    """The averages <P σ^x_i σ^x_j> of the first L sites, with 0 on the diagonal."""
    rows, cols = np.triu_indices(L, 1)
    order = _fixed_permutation(rows.size)
    return _xx_matrix_with_parity(M, rows[order], cols[order])[:L, :L]


def _zz_with_parity(M: np.ndarray, L: int) -> np.ndarray:
    """
    The averages <P σ^z_i σ^z_j> of the first L sites, with 0 on the diagonal.

    For a fixed i they are derivatives of the Pfaffian of M without the site i.
    """
    ZZ = np.zeros((L, L))
    for i in range(L - 1):
        others = _pfaffian_cofactors(_without(M, [2 * i, 2 * i + 1]))[0::2, 1::2].diagonal()
        ZZ[i, i + 1 :] = ZZ[i + 1 :, i] = others[i : L - 1]
    return ZZ


# ---------- Correlations and averages ----------
def xx(
    state: GaussianState | GaussianSum, i: int | None = None, j: int | None = None
) -> np.ndarray | float:
    """
    XX correlations `<sigma^x_i sigma^x_j>` of a Gaussian state, pure or mixed, or of a sum.

    For i < j, by the Jordan-Wigner transformation and Wick's theorem,

        <σ^x_i σ^x_j> = (-i)^(j-i) Pf(Γ_sub) = Pf(M_sub)

    where M_sub is the block of the covariance matrix M with the rows and the columns from
    2i+1 to 2j, that is the operators (b_i, a_{i+1}, b_{i+1}, ..., a_j), and Γ = iM.

    One element costs O(|i-j|^3) and the matrix O(L^5). The loop over the pairs is compiled
    with numba and runs in parallel; without numba the same loop runs on numpy.

    For a GaussianSum the formula holds for each term. The terms of a thermal state that contain the
    parity of the chain need the Pfaffian of the other rows and columns of M: one element costs
    O(L^3), and the matrix several times that of a GaussianState.

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.
    i, j : int, optional
        Two sites, in any order.

    Returns
    -------
    correlation : np.ndarray or float
        The L x L matrix with `XX[i, j] = <sigma^x_i sigma^x_j>`, or the element of the two sites
        if they are given.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian, correlators
    >>> state = GaussianState.ground(XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False))
    >>> correlators.xx(state).shape
    (8, 8)
    >>> round(correlators.xx(state, 0, 7), 4)
    0.7433
    """
    if isinstance(state, GaussianSum):
        return _correlation_of_sum(
            state, i, j, xx, _xx_with_parity, lambda i, j: range(2 * i + 1, 2 * j + 1)
        )
    pair = _site_pair(state, i, j)
    if pair is not None:
        block = slice(2 * pair[0] + 1, 2 * pair[1] + 1)
        return float(pfaffian(state.covariance[block, block]).real)
    rows, cols = np.triu_indices(state.L, 1)
    order = _fixed_permutation(rows.size)
    # the kernel uses only the antisymmetric part of <γ_m γ_n> = 1 + Γ, which is Γ
    return _xx_matrix(1j * state.covariance, rows[order], cols[order]).real.copy()


def zz(
    state: GaussianState | GaussianSum, i: int | None = None, j: int | None = None
) -> np.ndarray | float:
    """
    ZZ correlations `<sigma^z_i sigma^z_j>` of a Gaussian state, pure or mixed, or of a sum.

    For i != j, from σ^z = 1 - 2 c†c and Wick's theorem,

        <σ^z_i σ^z_j> = <σ^z_i> <σ^z_j> + 4 (|F_ij|² - |G_ij|²)

    The cost is O(L^2). For a GaussianSum the formula holds for each term, and the terms of a thermal
    state that contain the parity of the chain need a Pfaffian: O(L^3) for one element and O(L^4)
    for the matrix.

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.
    i, j : int, optional
        Two sites, in any order.

    Returns
    -------
    correlation : np.ndarray or float
        The L x L matrix with `ZZ[i, j] = <sigma^z_i sigma^z_j>`, or the element of the two sites
        if they are given. The disconnected part `<sigma^z_i><sigma^z_j>` is included.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian, correlators
    >>> state = GaussianState.thermal(XYHamiltonian(8, 1.0, 0.0, 0.5, pbc=False), beta=1.0)
    >>> correlators.zz(state).shape
    (8, 8)
    >>> round(correlators.zz(state, 0, 1), 4)
    0.1343
    """
    if isinstance(state, GaussianSum):
        return _correlation_of_sum(
            state, i, j, zz, _zz_with_parity, lambda i, j: (2 * i, 2 * i + 1, 2 * j, 2 * j + 1)
        )
    pair = _site_pair(state, i, j)
    mz = magnetization_z(state)
    ZZ = np.outer(mz, mz) + 4 * (np.abs(state.F) ** 2 - np.abs(state.G) ** 2)
    np.fill_diagonal(ZZ, 1.0)
    return ZZ if pair is None else float(ZZ[pair])


def magnetization_z(state: GaussianState | GaussianSum) -> np.ndarray:
    """
    Magnetization `<sigma^z_i> = 1 - 2 <n_i>` of a Gaussian state, pure or mixed, or of a sum.

    It is the element M_{2i, 2i+1} of the covariance matrix. The cost is O(L).

    Parameters
    ----------
    state : GaussianState or GaussianSum
        State of the chain.

    Returns
    -------
    mz : np.ndarray
        The L values.

    Examples
    --------
    >>> from freefermions import GaussianState, XYHamiltonian, correlators
    >>> state = GaussianState.ground(XYHamiltonian(4, 1.0, 0.0, 2.0))
    >>> correlators.magnetization_z(state).round(4)
    array([0.9224, 0.9224, 0.9224, 0.9224])
    """
    _check_state(state)
    return state.covariance[0::2, 1::2].diagonal().copy()


def expect(
    oper: FermionicHamiltonian | tuple[FermionicHamiltonian, FermionicHamiltonian],
    state: GaussianState | GaussianSum,
) -> float:
    """
    Expectation value of a quadratic observable in a Gaussian state, pure or mixed, or in a sum.

        <oper> = sum_ij A_ij (2 G_ji - δ_ij) + 2 Re sum_ij B_ij F*_ij

    The names and the order of the arguments are those of QuTiP. The observable is given as a
    `FermionicHamiltonian`, whose matrices A and B define it: it need not be the Hamiltonian of
    the state. It has no constant term: `c†_i c_i` alone is not of this form, since A_ii
    multiplies c†_i c_i - c_i c†_i = 2 n_i - 1. An occupation comes out up to 1/2, as in the
    example. The cost is O(L^2).

    Parameters
    ----------
    oper : FermionicHamiltonian, or tuple of two
        Observable, with the same number of sites as the state. For a GaussianSum it can also be the
        pair (H_even, H_odd) of `parity_sector_hamiltonians`: the result is then the average of the
        Hamiltonian of the periodic spin chain, which is H_even on the states with parity P = 1 and
        H_odd on the others.
    state : GaussianState or GaussianSum
        State of the chain.

    Returns
    -------
    value : float
        The expectation value.

    Examples
    --------
    The energy of a ground state:

    >>> import numpy as np
    >>> from freefermions import FermionicHamiltonian, GaussianState, XYHamiltonian, expect
    >>> H = XYHamiltonian(4, 1.0, 0.0, 0.5, pbc=False)
    >>> state = GaussianState.ground(H)
    >>> abs(expect(H, state) - H.ground_state_energy()) < 1e-12
    True

    The occupation of the site 2: with A_22 = 1/2 the observable is n_2 - 1/2, and 1/2 must be
    added to its expectation value:

    >>> A = np.zeros((4, 4))
    >>> A[2, 2] = 0.5
    >>> n_2 = FermionicHamiltonian(A, np.zeros((4, 4)))
    >>> bool(abs(expect(n_2, state) + 0.5 - state.G[2, 2].real) < 1e-12)
    True
    """
    if not isinstance(oper, FermionicHamiltonian):
        if isinstance(state, GaussianSum):
            pairs = zip(_sector_pair("oper", oper), state._by_parity(), strict=True)
            return sum(expect(H, part) for H, part in pairs)
        raise _type_error("oper", oper, FermionicHamiltonian)
    _check_state(state)
    _check_same_size(state, oper)
    hopping = np.sum(oper.A * (2 * state.G.T - np.eye(state.L)))
    pairing = 2 * np.sum(oper.B * state.F.conj())
    return float((hopping + pairing).real)
