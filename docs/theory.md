# Theory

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

Let $w_k = (U_{ik}, V_{ik})$, the column $k$ of the matrix with blocks $U$ and $V$, be orthonormal eigenvectors with the eigenvalues $\varepsilon_k$. Their partners $\bar{w}_k$ are orthonormal eigenvectors with the eigenvalues $-\varepsilon_k$, since $\bar{x}^\dagger \bar{y} = (x^\dagger y)^*$ for any two vectors. If all the $\varepsilon_k$ are positive, they are orthogonal to the $w_k$, since two eigenvectors of a Hermitian matrix with different eigenvalues are orthogonal. The case of vanishing eigenvalues is treated at the end of this section. The matrix of all the eigenvectors,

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

`ground_state_energy` returns $E_0$, the energy of the vacuum. With periodic boundaries the vacuum may not be a state of the spin chain: see the section on the parity below.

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

## Models

### XY chain

$$
H = -\sum_i \left( J^x_i \sigma^x_i \sigma^x_{i+1} + J^y_i \sigma^y_i \sigma^y_{i+1} \right)
  - \sum_i h_i \sigma^z_i .
$$

The case $J^y = 0$ is the transverse-field Ising chain. The matrices are $A_{ii} = h_i$, $A_{i,i+1} = A_{i+1,i} = -(J^x_i + J^y_i)/2$ and $B_{i,i+1} = -B_{i+1,i} = -(J^x_i - J^y_i)/2$.

To obtain them we expand the two identities of the previous section,

$$
\begin{aligned}
\sigma^x_i \sigma^x_{i+1} &= c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i + c^\dagger_i c^\dagger_{i+1} + c_{i+1} c_i , \\
\sigma^y_i \sigma^y_{i+1} &= c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i - c^\dagger_i c^\dagger_{i+1} - c_{i+1} c_i ,
\end{aligned}
$$

and write the field as $-h_i \sigma^z_i = h_i (2 c^\dagger_i c_i - 1)$, which is equal to $h_i (c^\dagger_i c_i - c_i c^\dagger_i)$. For the open chain

$$
\begin{aligned}
H = {} & \sum_i h_i \left( c^\dagger_i c_i - c_i c^\dagger_i \right)
  - \sum_i (J^x_i + J^y_i) \left( c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i \right) \\
  & - \sum_i (J^x_i - J^y_i) \left( c^\dagger_i c^\dagger_{i+1} + c_{i+1} c_i \right).
\end{aligned}
$$

In the general form of the first section the two elements $A_{i,i+1} = A_{i+1,i}$ give $2 A_{i,i+1} (c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i)$, since $c^\dagger_i c_j - c_j c^\dagger_i = 2 c^\dagger_i c_j$ for $i \neq j$, and the two elements $B_{i,i+1} = -B_{i+1,i}$, which are real, give $2 B_{i,i+1} (c^\dagger_i c^\dagger_{i+1} + c_{i+1} c_i)$. The comparison gives the matrices above, and the mapping has no additive constant. The bond between the last and the first site of a periodic chain is treated below.

### Long-range Kitaev chain

$$
H = -\sum_{i<j} J_{ij} \sigma^x_i \sigma^x_j - \sum_i h_i \sigma^z_i ,
\qquad
J_{ij} = \frac{J}{d_{ij}^{\alpha}} ,
$$

where $d_{ij} = |i-j|$ with open boundaries and $d_{ij} = \min(|i-j|, L-|i-j|)$ with periodic boundaries. With `kac_normalize=True`, the default, the couplings are divided by $\sum_{j \neq 0} d_{0j}^{-\alpha}$.

For $j > i+1$ the product $\sigma^x_i \sigma^x_j$ contains the string $\prod_{i<k<j} \sigma^z_k$. The library drops the string and uses $(c^\dagger_i - c_i)(c^\dagger_j + c_j)$. The fermionic model is therefore exact only for nearest-neighbour couplings.

Each factor of the string is $\sigma^z_k = 1 - 2 c^\dagger_k c_k$, so that with the string the coupling is a product of up to $2(j-i)$ fermionic operators: the spin chain with the couplings $\sigma^x_i \sigma^x_j$, the long-range Ising chain, is a model of interacting fermions. Since the square of the string is one, the quadratic Hamiltonian that the library diagonalizes is, for open boundaries, the fermionic form of another spin chain,

$$
H_{\text{Kitaev}} = -\sum_{i<j} J_{ij} \, \sigma^x_i \Big( \prod_{i<k<j} \sigma^z_k \Big) \sigma^x_j - \sum_i h_i \sigma^z_i .
$$

All the results of the library, including the spin correlations of the following sections, are exact for $H_{\text{Kitaev}}$. The periodic chain is treated in the next section. The two spin chains differ by

$$
H_{\text{Ising}} - H_{\text{Kitaev}} = -\sum_{j > i+1} J_{ij} \, \sigma^x_i \Big( 1 - \prod_{i<k<j} \sigma^z_k \Big) \sigma^x_j ,
$$

where $\frac{1}{2} (1 - \prod_{i<k<j} \sigma^z_k)$ is the projector on the states with an odd number of fermions on the sites between $i$ and $j$. Only the couplings beyond nearest neighbours appear, and each of them acts in the same way in the two models on the states with an even number of fermions between its two sites. Hence dropping the string is a good approximation in two cases. The first is a large $\alpha$, at any field: the couplings beyond nearest neighbours are at most $|J| \, 2^{-\alpha}$, and the two Hamiltonians coincide for $\alpha \to \infty$. The second is a low density of fermions, at any $\alpha$: this is the case of a strong field, where almost all the spins are up.

As an example of the second case we compare the ground state energies for a uniform field $h > 0$ and $|J_{ij}| \ll h$, with open boundaries, in perturbation theory in the couplings. The unperturbed ground state has all the spins up, hence no fermions, and energy $-hL$. A coupling flips the spins $i$ and $j$, at the cost $4h$, and the string is one on the unperturbed state: the first order vanishes, and the second order, $-\sum_{i<j} J_{ij}^2 / 4h$, is the same in the two models. The third order is $\sum_{m \neq n} H'_{0m} H'_{mn} H'_{n0} / (4h)^2$, where $H'$ is the coupling term, $0$ is the unperturbed state, and $m$ and $n$ are states with two flipped spins. Three sites $i < j < k$ give six ordered pairs $(m, n)$, and in the Ising chain each contributes $-J_{ij} J_{jk} J_{ik} / (4h)^2$. In $H_{\text{Kitaev}}$ the coupling between $i$ and $k$ contains $\sigma^z_j$, which is $-1$ when this coupling connects the state with the spins $i$ and $j$ flipped and the state with the spins $j$ and $k$ flipped: two of the six terms change sign. Therefore

$$
E_{\text{Ising}} - E_{\text{Kitaev}} = -\frac{1}{4 h^2} \sum_{i<j<k} J_{ij} J_{jk} J_{ik} + O(J^4 / h^3) ,
$$

and the two energies differ from the third order on. When neither condition holds, that is when $\alpha$ is not large and the couplings are comparable with the field, the density of fermions is finite and the terms that are dropped are not small. There the fermionic model is not an approximation of the long-range Ising chain controlled by a small parameter, but a different model, which has the same parity symmetry and the same limit of nearest-neighbour couplings.

## Periodic boundaries and parity

The bond between the last and the first site carries the fermion parity $P = \prod_i \sigma^z_i$:

$$
\sigma^x_{L-1} \sigma^x_0 = -P \, (c^\dagger_{L-1} - c_{L-1})(c^\dagger_0 + c_0).
$$

Hence the fermions are antiperiodic in the even sector, $P = 1$, and periodic in the odd sector, $P = -1$. The argument `parity` selects the sector: `parity=0` is even and `parity=1` is odd.

In the long-range Kitaev chain every coupling whose shorter path crosses the boundary takes the same factor: for $i < j$ the library uses $-P \, (c^\dagger_j - c_j)(c^\dagger_i + c_i)$. For even $L$ the coupling at distance $L/2$ is divided equally between the two paths.

!!! warning "Parity sector"

    The Hamiltonian built with a given `parity` coincides with the spin Hamiltonian only on the states of that parity. When its Bogoliubov vacuum has the other parity, the lowest state of the sector holds the quasiparticle of lowest energy. `ground_state_energy_and_parity` takes this into account. Pass `parity` also to `CorrelationFunctions`, `SuddenQuench` and `RampEvolution` to obtain that state: without it they describe the vacuum, as `ground_state_energy` does.

### Boundary bond

From the Jordan-Wigner section, $\sigma^x_{L-1} = (c_{L-1} + c^\dagger_{L-1}) \, K_{L-1}$ and $\sigma^x_0 = c_0 + c^\dagger_0$, since $K_0 = 1$. The string of the last site is $K_{L-1} = \sigma^z_{L-1} P$, therefore

$$
\sigma^x_{L-1} \sigma^x_0
= (c_{L-1} + c^\dagger_{L-1}) \, \sigma^z_{L-1} \, P \, (c_0 + c^\dagger_0)
= (c^\dagger_{L-1} - c_{L-1}) \, P \, (c^\dagger_0 + c_0) .
$$

The parity anticommutes with every $c_i$ and $c^\dagger_i$, which change the number of fermions by one. Moving $P$ to the left gives the identity above. In the same way

$$
\sigma^y_{L-1} \sigma^y_0
= i (c^\dagger_{L-1} - c_{L-1}) \, \sigma^z_{L-1} \, P \; i (c^\dagger_0 - c_0)
= P \, (c^\dagger_{L-1} + c_{L-1})(c^\dagger_0 - c_0) ,
$$

which is again $-P$ times the form of a bond of the bulk.

Every term of the Hamiltonian is a product of two fermionic operators, possibly multiplied by $P$, hence it commutes with $P$, and $H$ does not mix the two sectors. On the states with $P = (-1)^p$ the boundary bond is $-(-1)^p$ times the form of a bond of the bulk: it is a bond of the bulk between the sites $L-1$ and $L$ with $c_L = -(-1)^p c_0$. On these states the spin chain coincides with the quadratic Hamiltonian $H^{(p)}$ whose matrices have, in addition to the elements of the open chain,

$$
\begin{aligned}
A_{L-1,0} = A_{0,L-1} &= (-1)^p \, \frac{J^x_{L-1} + J^y_{L-1}}{2} , \\
B_{L-1,0} = -B_{0,L-1} &= (-1)^p \, \frac{J^x_{L-1} - J^y_{L-1}}{2} .
\end{aligned}
$$

The same steps give the couplings of the long-range Kitaev chain across the boundary. For $i < j$ the product of the $\sigma^z_k$ along the path from $j$ to $i$ through the boundary is $\prod_{k>j} \sigma^z_k \prod_{k<i} \sigma^z_k = K_j \sigma^z_j P \, K_i$, hence

$$
\sigma^x_j \Big( \prod_{k>j} \sigma^z_k \prod_{k<i} \sigma^z_k \Big) \sigma^x_i
= (c_j + c^\dagger_j) \, \sigma^z_j \, P \, (c_i + c^\dagger_i)
= -P \, (c^\dagger_j - c_j)(c^\dagger_i + c_i) ,
$$

which is the form that the library uses. With periodic boundaries the couplings of $H_{\text{Kitaev}}$ contain therefore the string of the sites along the shorter path between the two sites, and on the states with $P = (-1)^p$ this spin chain coincides with the quadratic Hamiltonian built with the parity $p$.

### Parity of the eigenstates

The Hamiltonian $H^{(p)}$ acts on the whole space, and it coincides with the spin chain only on the states with parity $(-1)^p$: its eigenstates with this parity are eigenstates of the spin chain, while those with the other parity are in general not. Its quasiparticle operators $\eta_k$ are linear in the $c_i$ and $c^\dagger_i$, hence $P \eta_k = -\eta_k P$. Then $P |0\rangle$ is annihilated by all the $\eta_k$, and since the vacuum is unique $P |0\rangle = (-1)^{p_0} |0\rangle$: the vacuum has a definite parity $p_0$, which `vacuum_parity` returns. The eigenstate with the occupations $n_k$ has the parity $(-1)^{p_0 + \sum_k n_k}$. The eigenstates of the spin chain in the sector $p$ are therefore those with $\sum_k n_k$ even if $p_0 = p$, and odd otherwise. In the first case the lowest one is the vacuum. In the second it is $\eta^\dagger_q |0\rangle$, where $q$ is the mode of lowest energy, and its energy is $E_0 + 2 \varepsilon_q$. This state is the vacuum of the operators obtained by exchanging $\eta_q$ and $\eta^\dagger_q$, that is by replacing the column $q$ of $U$ and $V$ with the column $q$ of $V^*$ and $U^*$: this is what `bogoliubov_matrices(parity)` returns. If $\varepsilon_q = 0$ the two states have the same energy, and the parity of the vacuum depends on the choice of the zero modes.

### Momenta of the uniform chain

For uniform couplings $J^x$, $J^y$ and $h$ the Hamiltonian $H^{(p)}$ is invariant under translations with the boundary condition $c_{j+L} = -(-1)^p c_j$. We write

$$
c_j = \frac{1}{\sqrt{L}} \sum_k e^{i k j} c_k ,
\qquad
e^{i k L} = -(-1)^p ,
$$

so that the allowed momenta are

$$
k = \frac{(2n+1) \pi}{L} \quad \text{(even sector)},
\qquad
k = \frac{2 n \pi}{L} \quad \text{(odd sector)},
\qquad
n = 0, \dots, L-1 .
$$

In both sectors $-k$ is allowed if $k$ is, and the sums and the differences of two allowed momenta are multiples of $2\pi/L$. With the momenta defined modulo $2\pi$, this gives $\sum_j e^{-i(k \pm q)j} = L \, \delta_{q, \mp k}$. The terms of the Hamiltonian become

$$
\begin{aligned}
\sum_j \left( c^\dagger_j c_{j+1} + c^\dagger_{j+1} c_j \right) &= \sum_k 2 \cos k \; c^\dagger_k c_k , \\
\sum_j c^\dagger_j c^\dagger_{j+1} &= \sum_k e^{i k} c^\dagger_k c^\dagger_{-k} = i \sum_k \sin k \; c^\dagger_k c^\dagger_{-k} ,
\end{aligned}
$$

where the last step uses $c^\dagger_k c^\dagger_{-k} = -c^\dagger_{-k} c^\dagger_k$. Since $\sum_k \cos k = 0$ over the allowed momenta, for $L > 1$, we obtain

$$
H^{(p)} = \sum_k A(k) \left( c^\dagger_k c_k - c_k c^\dagger_k \right)
  + \sum_k \left[ B(k) \, c^\dagger_k c^\dagger_{-k} + B(k)^* \, c_{-k} c_k \right],
$$

$$
A(k) = h - (J^x + J^y) \cos k ,
\qquad
B(k) = -i (J^x - J^y) \sin k .
$$

This is the general form of the first section in the basis of the $c_k$. Its Bogoliubov-de Gennes matrix couples only $c_k$ with $c^\dagger_{-k}$, through the block

$$
\begin{pmatrix} A(k) & B(k) \\ B(k)^* & -A(k) \end{pmatrix},
$$

whose eigenvalues are $\pm\varepsilon(k)$. Each allowed momentum gives one quasiparticle, of energy

$$
\varepsilon(k) = \sqrt{ \left[ h - (J^x + J^y) \cos k \right]^2 + (J^x - J^y)^2 \sin^2 k } .
$$

The parity of the vacuum follows from the momenta with $k = -k$ modulo $2\pi$. We assume that no $\varepsilon(k)$ vanishes. A momentum $k \neq 0, \pi$ forms a pair with $-k$. With $n_k = c^\dagger_k c_k$, the terms of the pair are

$$
2 A(k) (n_k + n_{-k} - 1) + 2 B(k) \, c^\dagger_k c^\dagger_{-k} + 2 B(k)^* \, c_{-k} c_k .
$$

They vanish on the two states with one fermion and have the eigenvalues $\pm 2 \varepsilon(k)$ on the states with zero and two fermions: in the vacuum each pair holds an even number of fermions. For $k = 0$ and $k = \pi$ the pairing vanishes and the term is $A(k) (2 n_k - 1)$, so that the vacuum holds the fermion $c_k$ if $A(k) < 0$. The momentum $k = 0$ is allowed in the odd sector, and $k = \pi$ in the odd sector for even $L$ and in the even sector for odd $L$. The vacuum is therefore odd when an odd number of these momenta has $A(k) < 0$, and even otherwise.

For example, in the Ising chain with $J^x = J > 0$, $J^y = 0$, $h > 0$ and even $L$, the vacuum of the even sector is even. In the odd sector $A(\pi) = h + J > 0$ and $A(0) = h - J$: the vacuum is odd for $h < J$. For $h > J$ it is even, and the lowest state of the odd sector holds the quasiparticle with $k = 0$, at the energy $E_0 + 2 (h - J)$.

## Correlation matrices

A state is described by the normal and anomalous correlation matrices

$$
G_{ij} = \langle c^\dagger_j c_i \rangle ,
\qquad
F_{ij} = \langle c_j c_i \rangle .
$$

For the vacuum of the Bogoliubov quasiparticles defined by $U$ and $V$ we obtain $G = V^* V^T$ and $F = V^* U^T$.

The definitions of $G$ and $F$ hold for any state, pure or mixed. The matrix $G$ is Hermitian, since $G^*_{ij} = \langle c^\dagger_i c_j \rangle = G_{ji}$, and $F$ is antisymmetric, since $c_j c_i = -c_i c_j$. We collect them in the matrix of the correlations of $\Psi$,

$$
C_{ab} = \langle \Psi_a \Psi^\dagger_b \rangle ,
\qquad
C = \begin{pmatrix} 1 - G & -F \\ F^* & G^T \end{pmatrix},
$$

whose four blocks are $\langle c_i c^\dagger_j \rangle = \delta_{ij} - G_{ij}$, $\langle c_i c_j \rangle = F_{ji} = -F_{ij}$, $\langle c^\dagger_i c^\dagger_j \rangle = \langle c_j c_i \rangle^* = F^*_{ij}$ and $\langle c^\dagger_i c_j \rangle = G_{ji}$.

### Bogoliubov vacuum

Let the state be the vacuum of the quasiparticles $\eta_k$ defined by $U$ and $V$, a pure state. From $\eta_k |0\rangle = 0$ and the anticommutation relations, the only non-vanishing correlations of two quasiparticle operators are $\langle \eta_k \eta^\dagger_q \rangle = \delta_{kq}$: the matrix of the correlations of $R^\dagger \Psi$ is the identity in its first block and vanishes elsewhere. Since $\Psi = R \, (R^\dagger \Psi)$, we obtain

$$
C = R \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} R^\dagger
= \begin{pmatrix} U U^\dagger & U V^\dagger \\ V U^\dagger & V V^\dagger \end{pmatrix}.
$$

The comparison of the blocks gives $G^T = V V^\dagger$, that is $G = V^* V^T$, and $F = -U V^\dagger = V^* U^T$, where the last step is the condition $U V^\dagger + V^* U^T = 0$ of the first section. Explicitly, from $c_i = \sum_k (U_{ik} \eta_k + V^*_{ik} \eta^\dagger_k)$,

$$
G_{ij} = \langle c^\dagger_j c_i \rangle = \sum_k V_{jk} V^*_{ik} ,
\qquad
F_{ij} = \langle c_j c_i \rangle = \sum_k U_{jk} V^*_{ik} .
$$

In the vacuum $C$ is the projector on the columns of the matrix with blocks $U$ and $V$, which for the vacuum of a Hamiltonian are the eigenvectors of $\mathcal{H}$ with the eigenvalues $\varepsilon_k$. The two formulas hold only for such a pure state. The lowest state of the other parity, $\eta^\dagger_q |0\rangle$, is of this kind, with the column $q$ of $U$ and $V$ exchanged with that of $V^*$ and $U^*$. With zero modes the vacuum, and hence $G$ and $F$, depend on the choice of the eigenvectors of zero energy.

### Covariance matrix

A state is equivalently described by the correlations of the Majorana operators

$$
a_j = c_j + c^\dagger_j ,
\qquad
b_j = i (c^\dagger_j - c_j) ,
$$

which we order as $\gamma_{2j} = a_j$, $\gamma_{2j+1} = b_j$. They are Hermitian and $\{\gamma_m, \gamma_n\} = 2 \delta_{mn}$. The covariance matrix $M$ of a state is defined by

$$
\langle \gamma_m \gamma_n \rangle = \delta_{mn} + i M_{mn} .
$$

The anticommutator gives $M_{mn} + M_{nm} = 0$, and $\langle \gamma_m \gamma_n \rangle^* = \langle \gamma_n \gamma_m \rangle$ gives $M^*_{mn} = -M_{nm}$: the matrix $M$ is real and antisymmetric, for any state. We also use the Hermitian matrix

$$
\Gamma = i M ,
\qquad
\Gamma_{mn} = \langle \gamma_m \gamma_n \rangle - \delta_{mn} .
$$

In terms of $G$ and $F$, for example,

$$
\langle a_i a_j \rangle
= \langle c_i c_j \rangle + \langle c_i c^\dagger_j \rangle + \langle c^\dagger_i c_j \rangle + \langle c^\dagger_i c^\dagger_j \rangle
= \delta_{ij} - (G_{ij} - G^*_{ij}) - (F_{ij} - F^*_{ij}) ,
$$

and in the same way for the other three blocks:

$$
\begin{aligned}
M_{2i,2j} &= -2 \, \mathrm{Im} \, (G_{ij} + F_{ij}) , &
M_{2i,2j+1} &= \delta_{ij} - 2 \, \mathrm{Re} \, (G_{ij} - F_{ij}) , \\
M_{2i+1,2j} &= -\delta_{ij} + 2 \, \mathrm{Re} \, (G_{ij} + F_{ij}) , &
M_{2i+1,2j+1} &= -2 \, \mathrm{Im} \, (G_{ij} - F_{ij}) .
\end{aligned}
$$

These relations can be inverted, so that $M$ holds the same information as $G$ and $F$. In particular $M_{2j,2j+1} = 1 - 2 G_{jj} = \langle \sigma^z_j \rangle$.

### Gaussian states

A Gaussian state is a density matrix of the form

$$
\rho = \frac{1}{Z(W)} \exp \Big( -\frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n \Big),
$$

or a limit of such density matrices. Here $W$ is a $2L \times 2L$ matrix of numbers, and $Z(W)$ is the trace of the exponential. Since $\gamma_m \gamma_n = -\gamma_n \gamma_m$ for $m \neq n$ and $\gamma_m^2 = 1$, the symmetric part of $W$ gives only a constant, which cancels with $Z(W)$: we take $W$ antisymmetric. The exponent is then a Hermitian operator if $W$ is Hermitian. A matrix that is Hermitian and antisymmetric is imaginary, $W^* = W^T = -W$.

If $W w = -z w$, the complex conjugate of this equation is $W w^* = z w^*$: the eigenvalues of $W$ are $\pm z_q$ with $z_q \ge 0$ and $q = 1, \dots, L$. Let $w_q$ be orthonormal eigenvectors with the eigenvalues $-z_q$, orthogonal to all the $w^*_r$. This is automatic when $z_q + z_r > 0$, and for the eigenvalue zero it is the construction of the zero modes of the first section, with the map $w \to w^*$ in place of $w \to \bar{w}$. We define

$$
d_q = \frac{1}{\sqrt{2}} \sum_m w_{q,m} \, \gamma_m .
$$

From $\{\gamma_m, \gamma_n\} = 2 \delta_{mn}$,

$$
\{d_q, d^\dagger_r\} = w_r^\dagger w_q = \delta_{qr} ,
\qquad
\{d_q, d_r\} = (w^*_r)^\dagger w_q = 0 ,
$$

hence the $d_q$ are $L$ fermionic modes. The $2L$ vectors $w_q$ and $w^*_q$ are an orthonormal basis, so that

$$
\gamma_m = \sqrt{2} \sum_q \left( w^*_{q,m} \, d_q + w_{q,m} \, d^\dagger_q \right).
$$

We insert this expression in the exponent. With $\sum_n W_{mn} w_{q,n} = -z_q w_{q,m}$, its complex conjugate $\sum_n W_{mn} w^*_{q,n} = z_q w^*_{q,m}$, and the scalar products of the eigenvectors, only the terms with one $d_q$ and one $d^\dagger_q$ remain:

$$
\frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n
= \frac{1}{2} \sum_q z_q \left( d^\dagger_q d_q - d_q d^\dagger_q \right)
= \sum_q z_q \left( d^\dagger_q d_q - \tfrac{1}{2} \right).
$$

The state is therefore a product over the modes, and the trace of each factor gives

$$
\rho = \prod_q \frac{e^{-z_q ( d^\dagger_q d_q - 1/2 )}}{2 \cosh (z_q / 2)} ,
\qquad
Z(W) = \prod_q 2 \cosh \frac{z_q}{2} .
$$

The modes are independent, $\langle d^\dagger_q d_r \rangle = 0$ for $q \neq r$ and $\langle d_q d_r \rangle = 0$, and

$$
\langle d_q d^\dagger_q \rangle = \frac{1 + \tanh (z_q / 2)}{2} ,
\qquad
\langle d^\dagger_q d_q \rangle = \frac{1 - \tanh (z_q / 2)}{2} .
$$

The correlations of the Majorana operators follow from their expression in terms of the modes:

$$
\begin{aligned}
\langle \gamma_m \gamma_n \rangle
&= 2 \sum_q \left( w^*_{q,m} w_{q,n} \langle d_q d^\dagger_q \rangle + w_{q,m} w^*_{q,n} \langle d^\dagger_q d_q \rangle \right) \\
&= \delta_{mn} + \sum_q \tanh \frac{z_q}{2} \left( w^*_{q,m} w_{q,n} - w_{q,m} w^*_{q,n} \right).
\end{aligned}
$$

The last sum is the element $mn$ of the matrix $\tanh(W/2)$, which has the eigenvectors $w^*_q$ and $w_q$ with the eigenvalues $\tanh(z_q/2)$ and $-\tanh(z_q/2)$. Hence

$$
\Gamma = i M = \tanh \frac{W}{2} .
$$

The minus sign in the exponent belongs to our definition of $\Gamma$. Fagotti and Calabrese [1], in their product rule, and Fagotti and Essler [2] write the exponent with the plus sign and define $\Gamma_{mn} = \langle \gamma_n \gamma_m \rangle - \delta_{mn}$, with the two operators in the other order. With these definitions $W$ and $\Gamma$ are the opposite of ours, and the relation between them is the same.

The eigenvalues of $\Gamma$ are $\pm\tanh(z_q/2)$, between $-1$ and 1. An eigenvalue $\pm 1$ is the limit $z_q \to \infty$, in which the mode $d_q$ is empty with certainty. If this holds for all the modes the state is pure: it is their vacuum, and $\Gamma^2 = 1$.

The thermal state $e^{-\beta H} / \mathrm{Tr} \, e^{-\beta H}$ of a quadratic Hamiltonian is Gaussian, because the $c_i$ and $c^\dagger_i$ are linear in the $\gamma_m$. The comparison of $\beta H = \beta \sum_k \varepsilon_k (2 \eta^\dagger_k \eta_k - 1)$ with the sum over the modes above gives $d_k = \eta_k$ and $z_k = 2 \beta \varepsilon_k$, hence $Z(W) = \prod_k 2 \cosh \beta \varepsilon_k$. The vacuum of a set of quasiparticles $\eta_k$ is the limit $z_k \to \infty$ with these modes: the states of the library, which are vacua at all times, are Gaussian.

## Spin correlations

Since $\sigma^z_i = 1 - 2 c^\dagger_i c_i$, we have $\langle \sigma^z_i \rangle = 1 - 2 G_{ii}$ and, for $i \neq j$,

$$
\langle \sigma^z_i \sigma^z_j \rangle
= (1 - 2 G_{ii})(1 - 2 G_{jj}) + 4 \left( |F_{ij}|^2 - |G_{ij}|^2 \right).
$$

For the XX correlations we use the Majorana operators $a_j = c_j + c^\dagger_j$ and $b_j = i (c^\dagger_j - c_j)$. For $i < j$ and $d = j - i$,

$$
\sigma^x_i \sigma^x_j = (-i)^d \, b_i \, a_{i+1} b_{i+1} \cdots a_{j-1} b_{j-1} \, a_j ,
$$

therefore

$$
\langle \sigma^x_i \sigma^x_j \rangle = (-i)^d \, \mathrm{Pf}\, \Gamma ,
$$

where $\Gamma$ is the antisymmetric $2d \times 2d$ matrix of the two-point functions of the $2d$ operators in the product. The expectation value $\langle \sigma^x_i \rangle$ vanishes, since $\sigma^x_i$ is odd under parity.

### Wick's theorem

The formulas of this section and of the next one hold for the Gaussian states, pure or mixed. Let $f_1, \dots, f_N$ be linear combinations of the $c_i$ and $c^\dagger_i$, or equivalently of the $\gamma_m$, with complex coefficients. Wick's theorem states that in a Gaussian state $\langle f_1 \cdots f_N \rangle = 0$ for odd $N$, and for $N = 2n$

$$
\langle f_1 f_2 \cdots f_{2n} \rangle = \mathrm{Pf} \, Y ,
\qquad
Y_{rs} = \langle f_r f_s \rangle \quad (r < s),
\qquad
Y_{sr} = -Y_{rs} .
$$

The Pfaffian of an antisymmetric $2n \times 2n$ matrix $Y$ is the sum over the $(2n-1)!!$ ways of dividing the indices $1, \dots, 2n$ into pairs $(r_1, s_1), \dots, (r_n, s_n)$ with $r_j < s_j$,

$$
\mathrm{Pf} \, Y = \sum_{\text{pairings}} \mathrm{sgn}(r_1, s_1, \dots, r_n, s_n) \; Y_{r_1 s_1} \cdots Y_{r_n s_n} ,
$$

where $\mathrm{sgn}$ is the sign of the permutation. We collect the pairings according to the partner $s$ of the index 1, and move $s$ to the second place with $s - 2$ exchanges. This gives the expansion along the first row,

$$
\mathrm{Pf} \, Y = \sum_{s=2}^{2n} (-1)^s \, Y_{1s} \, \mathrm{Pf} \, Y^{(1s)} ,
$$

where $Y^{(1s)}$ is $Y$ without the rows and the columns 1 and $s$, and the Pfaffian of the empty matrix is 1. For $n = 2$, $\mathrm{Pf} \, Y = Y_{12} Y_{34} - Y_{13} Y_{24} + Y_{14} Y_{23}$.

To prove the theorem we consider first a state with a finite matrix $W$. For odd $N$, the exponent is a sum of products of two Majorana operators, so that $\rho$ commutes with $P$, while the product $X = f_1 \cdots f_N$ anticommutes with it. From $P^2 = 1$ and the cyclic property of the trace,

$$
\mathrm{Tr}(\rho X) = \mathrm{Tr}(\rho X P^2) = -\mathrm{Tr}(\rho P X P) = -\mathrm{Tr}(P \rho P X) = -\mathrm{Tr}(\rho X) ,
$$

which therefore vanishes.

For even $N$ the statement is linear in $f_1$, which is a linear combination of the modes $d_q$ and $d^\dagger_q$ of $W$: it is enough to take $f_1 = d_q$ or $f_1 = d^\dagger_q$. Since $d_q \, d^\dagger_q d_q = (d^\dagger_q d_q + 1) \, d_q$, the product form of $\rho$ gives $d_q \rho = e^{-z_q} \rho \, d_q$, whose adjoint is $d^\dagger_q \rho = e^{z_q} \rho \, d^\dagger_q$. In the two cases

$$
f_1 \rho = e^{\mp z_q} \rho f_1 ,
$$

with the upper sign for $d_q$ and the lower one for $d^\dagger_q$. The anticommutators $\{f_1, f_s\}$ are numbers. Moving $f_1$ to the right through the other $N - 1$ operators,

$$
f_1 f_2 \cdots f_N = \sum_{s=2}^{N} (-1)^s \{f_1, f_s\} \, f_2 \cdots f_{s-1} f_{s+1} \cdots f_N - f_2 \cdots f_N \, f_1 .
$$

The average of the last term is

$$
\mathrm{Tr}(\rho \, f_2 \cdots f_N f_1) = \mathrm{Tr}(f_1 \rho \, f_2 \cdots f_N) = e^{\mp z_q} \langle f_1 f_2 \cdots f_N \rangle ,
$$

so that

$$
\left( 1 + e^{\mp z_q} \right) \langle f_1 f_2 \cdots f_N \rangle = \sum_{s=2}^{N} (-1)^s \{f_1, f_s\} \langle f_2 \cdots f_{s-1} f_{s+1} \cdots f_N \rangle .
$$

For $N = 2$ this gives $\langle f_1 f_s \rangle$ as $\{f_1, f_s\}$ divided by $1 + e^{\mp z_q}$. Hence, for these two choices of $f_1$ and by linearity for any $f_1$,

$$
\langle f_1 f_2 \cdots f_N \rangle = \sum_{s=2}^{N} (-1)^s \langle f_1 f_s \rangle \langle f_2 \cdots f_{s-1} f_{s+1} \cdots f_N \rangle .
$$

If the theorem holds for $N - 2$ operators, the right-hand side is the expansion of $\mathrm{Pf} \, Y$ along the first row. The theorem follows by induction from $N = 2$, where it is the definition of $Y$. Both sides of the theorem are continuous functions of $\rho$, hence it holds also for the limits, in particular for the vacuum.

The operators $f_r$ need not be different, nor anticommute. For different Majorana operators, $f_r = \gamma_{m_r}$, the matrix $Y$ is the block of $\Gamma$ with the rows and the columns $m_1, \dots, m_{2n}$, since $\langle \gamma_m \gamma_n \rangle = \Gamma_{mn}$ for $m \neq n$.

### Derivation of the correlations

For $i \neq j$, $\sigma^z_i \sigma^z_j = (1 - 2 n_i)(1 - 2 n_j)$ with $n_i = c^\dagger_i c_i$, and Wick's theorem for the four operators $c^\dagger_i, c_i, c^\dagger_j, c_j$ gives

$$
\langle n_i n_j \rangle
= \langle c^\dagger_i c_i \rangle \langle c^\dagger_j c_j \rangle
- \langle c^\dagger_i c^\dagger_j \rangle \langle c_i c_j \rangle
+ \langle c^\dagger_i c_j \rangle \langle c_i c^\dagger_j \rangle
= G_{ii} G_{jj} + |F_{ij}|^2 - |G_{ij}|^2 ,
$$

since $\langle c^\dagger_i c^\dagger_j \rangle = F^*_{ij}$, $\langle c_i c_j \rangle = -F_{ij}$, $\langle c^\dagger_i c_j \rangle = G^*_{ij}$ and $\langle c_i c^\dagger_j \rangle = -G_{ij}$. Then $\langle \sigma^z_i \sigma^z_j \rangle = 1 - 2 G_{ii} - 2 G_{jj} + 4 \langle n_i n_j \rangle$ is the formula above.

For the XX correlations, the product $a_j b_j = i (c_j + c^\dagger_j)(c^\dagger_j - c_j)$ is equal to $i (1 - 2 c^\dagger_j c_j)$, that is $\sigma^z_j = -i a_j b_j$. From the Jordan-Wigner section $\sigma^x_i = a_i K_i$, hence for $i < j$

$$
\sigma^x_i \sigma^x_j
= a_i \Big( \prod_{i \le k < j} \sigma^z_k \Big) a_j
= a_i \, (-i a_i b_i) \Big( \prod_{i<k<j} (-i a_k b_k) \Big) a_j ,
$$

which is the product above since $a_i^2 = 1$. It contains $d$ factors $-i$ and the $2d$ different Majorana operators $\gamma_{2i+1}, \dots, \gamma_{2j}$, in increasing order. By Wick's theorem its average is the Pfaffian of the block of $\Gamma = i M$ with the rows and the columns $2i+1, \dots, 2j$: this block is the matrix $\Gamma$ of the formula above. Since the Pfaffian of $i$ times a matrix of size $2d$ is $i^d$ times its Pfaffian, the result is real:

$$
\langle \sigma^x_i \sigma^x_j \rangle = \mathrm{Pf} \, \big( M_{mn} \big)_{m, n = 2i+1, \dots, 2j} .
$$

A Pfaffian of size $2d$ costs $O(d^3)$ operations. The average of $\sigma^x_i = a_i K_i$, a product of $2i + 1$ Majorana operators, vanishes in every Gaussian state.

## Entanglement entropy

For the block of the first $\ell$ sites the entropy is

$$
S_\ell = -\sum_{q=1}^{\ell} \left[ p_q \ln p_q + (1 - p_q) \ln (1 - p_q) \right],
\qquad
p_q = \frac{1 + \lambda_q}{2} ,
$$

where $\pm\lambda_q$ are the eigenvalues of $i$ times the covariance matrix of the $2\ell$ Majorana operators of the block.

Here the covariance matrix is the matrix $M$ defined above, restricted to the Majorana operators $\gamma_0, \dots, \gamma_{2\ell-1}$ of the block. We call $M_\ell$ and $\Gamma_\ell = i M_\ell$ the restrictions of $M$ and $\Gamma$. The formula holds for every Gaussian state of the chain, pure or mixed. For a pure state $S_\ell$ is the entanglement entropy between the block and the rest of the chain, and it vanishes for $\ell = L$. For a mixed state it is the entropy of the block, which is not a measure of entanglement.

### Reduced density matrix

The operators of the spins of the block are functions of the $c_i$ and $c^\dagger_i$ with $i < \ell$, and vice versa, since the string of a site of the block lies in the block. The $4^\ell$ products $\gamma_{m_1} \cdots \gamma_{m_r}$ with $m_1 < \dots < m_r < 2\ell$ are, up to phases, the $4^\ell$ products of Pauli matrices of the block, hence a basis of its operators: the reduced density matrix $\rho_\ell$ of the block is determined by the averages of these products. By Wick's theorem they are functions of $\Gamma_\ell$ only. Therefore a Gaussian state of the block with the matrix $\Gamma_\ell$ is $\rho_\ell$. We now construct it.

The matrix $\Gamma_\ell$ is Hermitian and imaginary, as the matrices $W$ of the Gaussian states. Its eigenvalues are $\pm\lambda_q$ with $\lambda_q \ge 0$ and $q = 1, \dots, \ell$, and we choose the eigenvectors $w_q$, with the eigenvalues $-\lambda_q$, and define the modes $d_q = \sum_{m < 2\ell} w_{q,m} \gamma_m / \sqrt{2}$ as we did there. In the state of the chain

$$
\langle d^\dagger_q d_q \rangle = \tfrac{1}{2} \, w_q^\dagger (1 + \Gamma_\ell) \, w_q = \frac{1 - \lambda_q}{2} ,
$$

which cannot be negative: $\lambda_q \le 1$. Let then $W_\ell$ be the matrix with the eigenvectors $w_q$ and $w^*_q$ and the eigenvalues $-z_q$ and $z_q$, where $\tanh(z_q/2) = \lambda_q$. It is Hermitian and antisymmetric, and the Gaussian state of the block that it defines has $\tanh(W_\ell / 2) = \Gamma_\ell$. Therefore

$$
\rho_\ell = \frac{1}{Z(W_\ell)} \exp \Big( -\frac{1}{4} \sum_{m,n < 2\ell} \gamma_m (W_\ell)_{mn} \gamma_n \Big)
= \prod_q \left[ p_q \, d_q d^\dagger_q + (1 - p_q) \, d^\dagger_q d_q \right] ,
$$

where the second form is the product over the modes of a Gaussian state, and $p_q = \langle d_q d^\dagger_q \rangle = (1 + \lambda_q)/2$ is the probability that the mode $q$ is empty. For $\lambda_q = 1$ the first form is the limit $z_q \to \infty$, and the second holds as it is.

The eigenstates of $\rho_\ell$ are the states with definite occupations of the modes $d_q$, and its eigenvalues are the products of one factor $p_q$ or $1 - p_q$ for each mode. The entropy $-\mathrm{Tr} \, \rho_\ell \ln \rho_\ell$ is then the sum of the entropies of the modes, which is the formula above.

### Other blocks and the string

For a block of $\ell$ neighbouring sites that starts at the site $i_0 > 0$, the spin operators of the block are not functions of the fermions of the block: $\sigma^x_i = a_i K_i$ contains the string $K_{i_0}$ of the sites on the left. They are functions of the operators $\tilde{c}_i = K_{i_0} c_i$, which are the Jordan-Wigner fermions of the block alone. Since $K_{i_0}^2 = 1$ and $K_{i_0}$ commutes with the $c_i$ of the block, a product of an even number of $\tilde{c}_i$ and $\tilde{c}^\dagger_i$ is equal to the same product of the $c_i$ and $c^\dagger_i$. A product of an odd number of them is $K_{i_0}$ times the product of the $c_i$ and $c^\dagger_i$. Its average vanishes, because $K_{i_0}$ is a product of the $2 i_0$ Majorana operators of the sites on the left, and so does the average of the product without $K_{i_0}$. All the averages of the spin operators of the block are therefore those of a Gaussian state of the fermions $\tilde{c}_i$, whose covariance matrix is $M$ restricted to the Majorana operators of the block: the entropy is given by the same formula with this restriction. `entanglement_entropy` computes the case $i_0 = 0$.

The argument needs a block of neighbouring sites. For two blocks separated by other sites, the spin operators that act on both blocks, such as $\sigma^x_i \sigma^x_j$, contain the string of the sites in between, which is not a function of the fermions of the two blocks. The formula with $M$ restricted to the two blocks gives then the entropy of these fermionic modes, which differs in general from the entropy of the spins.

## Time evolution

After a sudden quench from $H_0$ to $H_1$ the state is $|\psi(t)\rangle = e^{-i H_1 t} |\psi_0\rangle$, where $|\psi_0\rangle$ is the ground state of $H_0$ and $\hbar = 1$. The Bogoliubov matrices evolve as

$$
\begin{pmatrix} U(t) \\ V(t) \end{pmatrix}
= R e^{-2 i E t} R^\dagger \begin{pmatrix} U(0) \\ V(0) \end{pmatrix},
$$

where the columns of $R$ are the eigenvectors of the Bogoliubov-de Gennes matrix of $H_1$ and $E$ is the diagonal matrix of its eigenvalues.

For a ramp of duration $T$ the Hamiltonian is $H(t) = (1 - s) H_0 + s H_1$, where $s = t/T$ for the linear schedule and $s = [1 - \cos(\pi t / T)]/2$ for the cosine schedule. Each step of length $dt$ applies the evolution above with the Hamiltonian at the middle of the step.

### Heisenberg equations

For the quadratic Hamiltonian of the first section and every site $l$,

$$
[H, c_l] = -2 \sum_j \left( A_{lj} c_j + B_{lj} c^\dagger_j \right),
$$

which follows from $[c^\dagger_i c_j - c_j c^\dagger_i, c_l] = -2 \delta_{il} c_j$, $[c^\dagger_i c^\dagger_j, c_l] = \delta_{jl} c^\dagger_i - \delta_{il} c^\dagger_j$, $[c_j c_i, c_l] = 0$ and the antisymmetry of $B$. Its adjoint is $[H, c^\dagger_l] = 2 \sum_j (A^*_{lj} c^\dagger_j + B^*_{lj} c_j)$. Together they read

$$
[H, \Psi_a] = -2 \sum_b \mathcal{H}_{ab} \Psi_b .
$$

### Evolution of the quasiparticles

Let the state $|\psi(t)\rangle$ evolve with a quadratic Hamiltonian that may depend on time, $i \, d|\psi\rangle / dt = H(t) |\psi\rangle$, and let the initial state be the vacuum of the quasiparticles $\eta_k$ with the matrices $U(0)$ and $V(0)$. We look for operators of the same form that annihilate the state at all times,

$$
\eta_k(t) = \sum_i \left[ U^*_{ik}(t) \, c_i + V^*_{ik}(t) \, c^\dagger_i \right] = w_k(t)^\dagger \Psi ,
\qquad
\eta_k(t) |\psi(t)\rangle = 0 ,
$$

where $w_k(t)$ is the column $k$ of the matrix with blocks $U(t)$ and $V(t)$. The vector $\eta_k(t) |\psi(t)\rangle$ vanishes at $t = 0$, and

$$
i \frac{d}{dt} \Big( \eta_k(t) |\psi(t)\rangle \Big)
= H(t) \, \eta_k(t) |\psi(t)\rangle
+ \Big( i \frac{d \eta_k(t)}{dt} - [H(t), \eta_k(t)] \Big) |\psi(t)\rangle .
$$

If the last bracket vanishes, this vector obeys the Schrödinger equation with a vanishing initial condition, hence it vanishes at all times. By the Heisenberg equations above,

$$
[H(t), w_k^\dagger \Psi] = -2 \, w_k^\dagger \mathcal{H}(t) \Psi = \left( -2 \, \mathcal{H}(t) \, w_k \right)^\dagger \Psi ,
$$

so that the bracket vanishes if

$$
i \frac{d}{dt} \begin{pmatrix} U(t) \\ V(t) \end{pmatrix}
= 2 \, \mathcal{H}(t) \begin{pmatrix} U(t) \\ V(t) \end{pmatrix}.
$$

We write the solution with the propagator $\mathcal{U}(t)$, the unitary $2L \times 2L$ matrix such that

$$
i \frac{d \, \mathcal{U}(t)}{dt} = 2 \, \mathcal{H}(t) \, \mathcal{U}(t) ,
\qquad
\mathcal{U}(0) = 1 ,
\qquad
\begin{pmatrix} U(t) \\ V(t) \end{pmatrix} = \mathcal{U}(t) \begin{pmatrix} U(0) \\ V(0) \end{pmatrix}.
$$

The partners evolve in the same way: from $\mathcal{H} \bar{w} = -\overline{\mathcal{H} w}$, if $w(t)$ is a solution, so is $\bar{w}(t)$. The matrix of the $w_k(t)$ and of their partners is therefore $\mathcal{U}(t)$ times its initial value and remains unitary, so that the $\eta_k(t)$ obey the anticommutation relations of quasiparticles at all times. The state at time $t$ is the vacuum of the quasiparticles defined by $U(t)$ and $V(t)$, and its correlation matrices are $G(t) = V^*(t) V^T(t)$ and $F(t) = V^*(t) U^T(t)$. The factor 2 is the same as in the energy $2 \varepsilon_k$ of one quasiparticle.

For a constant Hamiltonian $H_1$ the propagator is $\mathcal{U}(t) = e^{-2i \mathcal{H}_1 t}$. With $\mathcal{H}_1 = R E R^\dagger$ we have $\mathcal{U}(t) = R e^{-2iEt} R^\dagger$, which is the formula above, and it does not depend on the choice of the eigenvectors in a degenerate subspace.

In a ramp each step takes the Hamiltonian constant, with its value at the middle of the step, so that each step is unitary. The exact propagator of a step differs from the exponential of $-2i \int \mathcal{H}(t) \, dt$ by terms of order $dt^3$, which contain the commutators of $\mathcal{H}$ at different times, and the value at the middle of the step gives the integral up to terms of order $dt^3$. The error at a fixed final time is therefore of order $dt^2$.

### Evolution of the correlations

The correlations of any initial state, pure or mixed, evolve with the same propagator. For a density matrix with $i \, d\rho / dt = [H(t), \rho]$, the average of an operator $X$ obeys $d \langle X \rangle / dt = i \langle [H(t), X] \rangle$. With the Heisenberg equations above and their adjoint, $[H, \Psi^\dagger_b] = 2 \sum_c \Psi^\dagger_c \mathcal{H}_{cb}$, the matrix $C_{ab} = \langle \Psi_a \Psi^\dagger_b \rangle$ obeys

$$
\frac{dC}{dt} = -2i \, [\mathcal{H}(t), C] ,
\qquad
C(t) = \mathcal{U}(t) \, C(0) \, \mathcal{U}(t)^\dagger .
$$

For a vacuum, $C$ is the product of the matrix with blocks $U$ and $V$ and its adjoint, and this is the evolution of $U$ and $V$ found above.

## References

1. M. Fagotti and P. Calabrese, *Entanglement entropy of two disjoint blocks in XY chains*, [arXiv:1003.1110](https://arxiv.org/abs/1003.1110).
2. M. Fagotti and F. H. L. Essler, *Reduced density matrix after a quantum quench*, [arXiv:1302.6944](https://arxiv.org/abs/1302.6944).
