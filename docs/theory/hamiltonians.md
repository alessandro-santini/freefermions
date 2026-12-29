# Hamiltonians

## Quadratic Hamiltonians

The library treats Hamiltonians of the form

$$
H = \sum_{ij} A_{ij} \left( c^\dagger_i c_j - c_j c^\dagger_i \right)
  + \sum_{ij} \left( B_{ij} c^\dagger_i c^\dagger_j + B^*_{ij} c_j c_i \right),
$$

where $c_i$ are fermionic operators on the sites $i = 0, \dots, L-1$, $A$ is Hermitian and $B$ is antisymmetric. We diagonalize the Bogoliubov-de Gennes matrix

$$
\mathcal{H} = \begin{pmatrix} A & B \\ -B^* & -A^* \end{pmatrix},
$$

whose eigenvalues come in pairs $\pm\varepsilon_k$ with $\varepsilon_k \ge 0$. The eigenvectors with eigenvalues $+\varepsilon_k$ are the columns of the $2L \times L$ matrix with blocks $U$ and $V$. The ground state energy is

$$
E_0 = -\sum_k \varepsilon_k ,
$$

and one excitation costs the energy $2\varepsilon_k$. The attribute `energies` holds $\varepsilon_k$.

### Bogoliubov transformation

We collect the operators in the column vector $\Psi = (c_0, \dots, c_{L-1}, c^\dagger_0, \dots, c^\dagger_{L-1})^T$, and $\Psi^\dagger$ is the row vector of their adjoints. Then

$$
\Psi^\dagger \mathcal{H} \Psi
= \sum_{ij} \left( A_{ij} c^\dagger_i c_j + B_{ij} c^\dagger_i c^\dagger_j - B^*_{ij} c_i c_j - A^*_{ij} c_i c^\dagger_j \right)
= H ,
$$

since $-B^*_{ij} c_i c_j = B^*_{ij} c_j c_i$ and $A^*_{ij} = A_{ji}$. The Hamiltonian is the quadratic form of $\mathcal{H}$, with no additive constant.

The matrix $\mathcal{H}$ is Hermitian, because $A^\dagger = A$ and $(-B^*)^\dagger = -B^T = B$. For a vector $w = (u, v)$ with the halves $u$ and $v$, we call $\bar{w} = (v^*, u^*)$ its partner. From the blocks of $\mathcal{H}$, for every $w$

$$
\mathcal{H} w = \begin{pmatrix} A u + B v \\ -B^* u - A^* v \end{pmatrix},
\qquad
\mathcal{H} \bar{w}
= \begin{pmatrix} A v^* + B u^* \\ -B^* v^* - A^* u^* \end{pmatrix}
= -\overline{\mathcal{H} w} .
$$

Hence, if $\mathcal{H} w = \varepsilon w$, then $\mathcal{H} \bar{w} = -\varepsilon \bar{w}$: the eigenvalues come in pairs $\pm\varepsilon$.

Let $w_k = (U_{ik}, V_{ik})$, the column $k$ of the matrix with blocks $U$ and $V$, be orthonormal eigenvectors with the eigenvalues $\varepsilon_k$. Their partners $\bar{w}_k$ are orthonormal eigenvectors with the eigenvalues $-\varepsilon_k$, since $\bar{x}^\dagger \bar{y} = (x^\dagger y)^*$ for any two vectors. If all the $\varepsilon_k$ are positive, they are orthogonal to the $w_k$, since two eigenvectors of a Hermitian matrix with different eigenvalues are orthogonal. The case of vanishing eigenvalues is treated [at the end of this section](#zero-modes). The matrix of all the eigenvectors,

$$
R = \begin{pmatrix} U & V^* \\ V & U^* \end{pmatrix},
\qquad
\mathcal{H} R = R E ,
$$

is then unitary. Here $E$ is the diagonal matrix of the eigenvalues, $\varepsilon_k$ in the first $L$ places and $-\varepsilon_k$ in the last $L$. The conditions $R^\dagger R = 1$ and $R R^\dagger = 1$ are

$$
\begin{aligned}
U^\dagger U + V^\dagger V &= 1, & U^T V + V^T U &= 0, \\
U U^\dagger + V^* V^T &= 1, & U V^\dagger + V^* U^T &= 0 .
\end{aligned}
$$

We define the quasiparticle operators as the first $L$ components of $R^\dagger \Psi$,

$$
\eta_k = \sum_i \left( U^*_{ik} c_i + V^*_{ik} c^\dagger_i \right).
$$

The last $L$ components of $R^\dagger \Psi$ are $\sum_i (V_{ik} c_i + U_{ik} c^\dagger_i) = \eta^\dagger_k$, so that $R^\dagger \Psi = (\eta_0, \dots, \eta_{L-1}, \eta^\dagger_0, \dots, \eta^\dagger_{L-1})^T$ has the same structure as $\Psi$. The anticommutation relations of the fermions are $\{\Psi_a, \Psi^\dagger_b\} = \delta_{ab}$ for $a, b = 0, \dots, 2L-1$, and a unitary transformation preserves them:

$$
\{ (R^\dagger \Psi)_a, (R^\dagger \Psi)^\dagger_b \}
= \sum_{cd} R^*_{ca} R_{db} \{\Psi_c, \Psi^\dagger_d\}
= (R^\dagger R)_{ab} = \delta_{ab} ,
$$

that is $\{\eta_k, \eta^\dagger_q\} = \delta_{kq}$ and $\{\eta_k, \eta_q\} = 0$. The inverse transformation, $\Psi = R \, (R^\dagger \Psi)$, is

$$
c_i = \sum_k \left( U_{ik} \eta_k + V^*_{ik} \eta^\dagger_k \right).
$$

In terms of the quasiparticles the Hamiltonian is diagonal, since $R^\dagger \mathcal{H} R = E$:

$$
H = (R^\dagger \Psi)^\dagger \, E \, (R^\dagger \Psi)
= \sum_k \varepsilon_k \left( \eta^\dagger_k \eta_k - \eta_k \eta^\dagger_k \right)
= \sum_k \varepsilon_k \left( 2 \eta^\dagger_k \eta_k - 1 \right).
$$

The operators $n_k = \eta^\dagger_k \eta_k$ commute with each other and have the eigenvalues 0 and 1. A state $|0\rangle$ annihilated by all the $\eta_k$, the Bogoliubov vacuum, exists: starting from any state, we apply in turn each $\eta_k$ that does not annihilate it, and the result is annihilated by all of them, since $\eta_k^2 = 0$ and $\eta_k \eta_q = -\eta_q \eta_k$. The $2^L$ states $\prod_k (\eta^\dagger_k)^{n_k} |0\rangle$ with $n_k = 0, 1$ are orthonormal by the anticommutation relations, hence they are a basis, and the vacuum is the only one of them with all $n_k = 0$: it is unique up to a phase. These states are the eigenstates of $H$, with the energies $\sum_k \varepsilon_k (2 n_k - 1)$. For positive $\varepsilon_k$ the vacuum is the ground state, with the energy $E_0 = -\sum_k \varepsilon_k$, and each quasiparticle costs $2 \varepsilon_k$.

`ground_state_energy` returns $E_0$, the energy of the vacuum. With periodic boundaries the vacuum may not be a state of the spin chain: see [the section on the parity](models.md#parity-of-the-eigenstates).

### Zero modes

If $m$ of the $\varepsilon_k$ vanish, the occupations of these modes do not change the energy: the lowest level contains $2^m$ states, and the vacuum is one of them, which depends on the choice of the eigenvectors. Moreover, in the subspace of the eigenvalue zero, of dimension $2m$, an eigenvector $w$ is not automatically orthogonal to its partner $\bar{w}$. A valid choice always exists. The map $w \to \bar{w}$ sends this subspace onto itself and its square is the identity, so that every vector of the subspace is $x + i y$ with $x = (w + \bar{w})/2$ and $y = (w - \bar{w})/2i$ equal to their partners. The vectors equal to their partners form a real vector space of dimension $2m$, on which the scalar product is real, since $x^\dagger y = \bar{x}^\dagger \bar{y} = (x^\dagger y)^*$. This space has therefore an orthonormal basis $x_1, \dots, x_{2m}$, and for $k = 1, \dots, m$

$$
w_k = \frac{x_{2k-1} + i x_{2k}}{\sqrt{2}},
\qquad
\bar{w}_k = \frac{x_{2k-1} - i x_{2k}}{\sqrt{2}}
$$

are $2m$ orthonormal vectors, so that $R$ is unitary. The library builds the modes of the zero-energy subspace as such pairs.

## Jordan-Wigner transformation

We map spins to fermions with

$$
c_i = \Big( \prod_{k<i} \sigma^z_k \Big) \sigma^+_i ,
\qquad
\sigma^z_i = 1 - 2 c^\dagger_i c_i ,
$$

hence a site with spin down holds one fermion. For neighbouring sites we obtain

$$
\sigma^x_i \sigma^x_{i+1} = (c^\dagger_i - c_i)(c^\dagger_{i+1} + c_{i+1}),
\qquad
\sigma^y_i \sigma^y_{i+1} = -(c^\dagger_i + c_i)(c^\dagger_{i+1} - c_{i+1}).
$$

Here $\sigma^+_i = (\sigma^x_i + i \sigma^y_i)/2$ turns a spin down into a spin up, and we call $\sigma^-_i$ its adjoint. The string $K_i = \prod_{k<i} \sigma^z_k$ commutes with the operators of the site $i$ and $K_i^2 = 1$. The second relation above follows from $c^\dagger_i c_i = \sigma^-_i \sigma^+_i = (1 - \sigma^z_i)/2$. The $c_i$ are fermions: on the same site $\{c_i, c^\dagger_i\} = \{\sigma^+_i, \sigma^-_i\} = 1$ and $c_i^2 = 0$, while for $i < j$ the operators $c_i$ and $c^\dagger_i$ anticommute with the factor $\sigma^z_i$ of $K_j$ and commute with all the other factors of $c_j$ and $c^\dagger_j$.

Since $\sigma^x_i = \sigma^+_i + \sigma^-_i$ and $\sigma^y_i = -i (\sigma^+_i - \sigma^-_i)$, we have $c_i + c^\dagger_i = K_i \sigma^x_i$ and $c^\dagger_i - c_i = -i K_i \sigma^y_i$, that is

$$
\sigma^x_i = K_i \, (c_i + c^\dagger_i),
\qquad
\sigma^y_i = i \, K_i \, (c^\dagger_i - c_i).
$$

For $i < j$ the product of the two strings is $K_i K_j = \prod_{i \le k < j} \sigma^z_k$, and it commutes with $c_j$ and $c^\dagger_j$. Its first factor is absorbed by the operator of the site $i$: from $\sigma^z_i = 1 - 2 c^\dagger_i c_i$, $c_i c^\dagger_i c_i = c_i$ and $(c^\dagger_i)^2 = 0$,

$$
(c_i + c^\dagger_i) \, \sigma^z_i = c^\dagger_i - c_i ,
\qquad
(c^\dagger_i - c_i) \, \sigma^z_i = c^\dagger_i + c_i .
$$

Therefore

$$
\sigma^x_i \sigma^x_j = (c^\dagger_i - c_i) \Big( \prod_{i<k<j} \sigma^z_k \Big) (c^\dagger_j + c_j),
\qquad
\sigma^y_i \sigma^y_j = -(c^\dagger_i + c_i) \Big( \prod_{i<k<j} \sigma^z_k \Big) (c^\dagger_j - c_j).
$$

For $j = i+1$ the product in the middle is empty, and these are the two identities above.
