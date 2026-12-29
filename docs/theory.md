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

The matrix $\mathcal{H}$ is Hermitian, because $A^\dagger = A$ and $(-B^*)^\dagger = -B^T = B$. Let $\Sigma$ be the matrix that exchanges the two halves of a vector. Then

$$
\Sigma = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix},
\qquad
\Sigma \mathcal{H}^* \Sigma = \begin{pmatrix} -A & -B \\ B^* & A^* \end{pmatrix} = -\mathcal{H} .
$$

Hence, if $\mathcal{H} w = \varepsilon w$ with $w = (u, v)$, the complex conjugate of this equation multiplied by $\Sigma$ reads $\mathcal{H} \, \Sigma w^* = -\varepsilon \, \Sigma w^*$, where $\Sigma w^* = (v^*, u^*)$: the eigenvalues come in pairs $\pm\varepsilon$.

Let $w_k = (U_{ik}, V_{ik})$, the column $k$ of the matrix with blocks $U$ and $V$, be orthonormal eigenvectors with the eigenvalues $\varepsilon_k$. The vectors $\Sigma w^*_k$ are orthonormal eigenvectors with the eigenvalues $-\varepsilon_k$. If all the $\varepsilon_k$ are positive, they are orthogonal to the $w_k$, since two eigenvectors of a Hermitian matrix with different eigenvalues are orthogonal. The case of vanishing eigenvalues is treated at the end of this section. The matrix of all the eigenvectors,

$$
W = \begin{pmatrix} U & V^* \\ V & U^* \end{pmatrix},
\qquad
\mathcal{H} W = W \begin{pmatrix} \varepsilon & 0 \\ 0 & -\varepsilon \end{pmatrix},
\qquad
\varepsilon = \mathrm{diag}(\varepsilon_k),
$$

is then unitary. The conditions $W^\dagger W = 1$ and $W W^\dagger = 1$ are

$$
U^\dagger U + V^\dagger V = 1, \qquad U^T V + V^T U = 0,
\qquad
U U^\dagger + V^* V^T = 1, \qquad U V^\dagger + V^* U^T = 0 .
$$

We define the quasiparticle operators as the first $L$ components of $\Phi = W^\dagger \Psi$,

$$
\eta_k = \sum_i \left( U^*_{ik} c_i + V^*_{ik} c^\dagger_i \right).
$$

The last $L$ components of $\Phi$ are $\sum_i (V_{ik} c_i + U_{ik} c^\dagger_i) = \eta^\dagger_k$, so that $\Phi = (\eta_0, \dots, \eta_{L-1}, \eta^\dagger_0, \dots, \eta^\dagger_{L-1})^T$ has the same structure as $\Psi$. The anticommutation relations of the fermions are $\{\Psi_a, \Psi^\dagger_b\} = \delta_{ab}$ for $a, b = 0, \dots, 2L-1$, and a unitary transformation preserves them:

$$
\{\Phi_a, \Phi^\dagger_b\} = \sum_{cd} W^*_{ca} W_{db} \{\Psi_c, \Psi^\dagger_d\} = (W^\dagger W)_{ab} = \delta_{ab} ,
$$

that is $\{\eta_k, \eta^\dagger_q\} = \delta_{kq}$ and $\{\eta_k, \eta_q\} = 0$. The inverse transformation $\Psi = W \Phi$ is

$$
c_i = \sum_k \left( U_{ik} \eta_k + V^*_{ik} \eta^\dagger_k \right).
$$

In terms of the quasiparticles the Hamiltonian is diagonal:

$$
H = \Phi^\dagger W^\dagger \mathcal{H} W \Phi
= \sum_k \varepsilon_k \left( \eta^\dagger_k \eta_k - \eta_k \eta^\dagger_k \right)
= \sum_k \varepsilon_k \left( 2 \eta^\dagger_k \eta_k - 1 \right).
$$

The operators $n_k = \eta^\dagger_k \eta_k$ commute with each other and have the eigenvalues 0 and 1. A state $|0\rangle$ annihilated by all the $\eta_k$, the Bogoliubov vacuum, exists: starting from any state, we apply in turn each $\eta_k$ that does not annihilate it, and the result is annihilated by all of them, since $\eta_k^2 = 0$ and $\eta_k \eta_q = -\eta_q \eta_k$. The $2^L$ states $\prod_k (\eta^\dagger_k)^{n_k} |0\rangle$ with $n_k = 0, 1$ are orthonormal by the anticommutation relations, hence they are a basis, and the vacuum is the only one of them with all $n_k = 0$: it is unique up to a phase. These states are the eigenstates of $H$, with the energies $\sum_k \varepsilon_k (2 n_k - 1)$. For positive $\varepsilon_k$ the vacuum is the ground state, with the energy $E_0 = -\sum_k \varepsilon_k$, and each quasiparticle costs $2 \varepsilon_k$.

`ground_state_energy` returns $E_0$, the energy of the vacuum. With periodic boundaries the vacuum may not be a state of the spin chain: see the section on the parity below.

### Zero modes

If $m$ of the $\varepsilon_k$ vanish, the occupations of these modes do not change the energy: the lowest level contains $2^m$ states, and the vacuum is one of them, which depends on the choice of the eigenvectors. Moreover, in the subspace of the eigenvalue zero, of dimension $2m$, an eigenvector $w$ is not automatically orthogonal to its partner $\Sigma w^*$. A valid choice always exists. The map $w \to \Sigma w^*$ sends this subspace onto itself and its square is the identity, so that every vector of the subspace is $x + i y$ with $x = (w + \Sigma w^*)/2$ and $y = (w - \Sigma w^*)/2i$ invariant under the map. The invariant vectors form a real vector space of dimension $2m$, on which the scalar product is real, since $x^\dagger y = (\Sigma x^*)^\dagger (\Sigma y^*) = (x^\dagger y)^*$. This space has therefore an orthonormal basis $x_1, \dots, x_{2m}$ of invariant vectors, and for $k = 1, \dots, m$

$$
w_k = \frac{x_{2k-1} + i x_{2k}}{\sqrt{2}},
\qquad
\Sigma w^*_k = \frac{x_{2k-1} - i x_{2k}}{\sqrt{2}}
$$

are $2m$ orthonormal vectors, so that $W$ is unitary. The library builds the modes of the zero-energy subspace as such pairs.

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

Here $\sigma^+_i = (\sigma^x_i + i \sigma^y_i)/2$ turns a spin down into a spin up, and we call $\sigma^-_i$ its adjoint. The string $Q_i = \prod_{k<i} \sigma^z_k$ commutes with the operators of the site $i$ and $Q_i^2 = 1$. The second relation above follows from $c^\dagger_i c_i = \sigma^-_i \sigma^+_i = (1 - \sigma^z_i)/2$. The $c_i$ are fermions: on the same site $\{c_i, c^\dagger_i\} = \{\sigma^+_i, \sigma^-_i\} = 1$ and $c_i^2 = 0$, while for $i < j$ the operators $c_i$ and $c^\dagger_i$ anticommute with the factor $\sigma^z_i$ of $Q_j$ and commute with all the other factors of $c_j$ and $c^\dagger_j$.

Since $\sigma^x_i = \sigma^+_i + \sigma^-_i$ and $\sigma^y_i = -i (\sigma^+_i - \sigma^-_i)$, we have $c_i + c^\dagger_i = Q_i \sigma^x_i$ and $c^\dagger_i - c_i = -i Q_i \sigma^y_i$, that is

$$
\sigma^x_i = Q_i \, (c_i + c^\dagger_i),
\qquad
\sigma^y_i = i \, Q_i \, (c^\dagger_i - c_i).
$$

For $i < j$ the product of the two strings is $Q_i Q_j = \prod_{i \le k < j} \sigma^z_k$, and it commutes with $c_j$ and $c^\dagger_j$. Its first factor is absorbed by the operator of the site $i$: from $\sigma^z_i = 1 - 2 c^\dagger_i c_i$, $c_i c^\dagger_i c_i = c_i$ and $(c^\dagger_i)^2 = 0$,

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
\sigma^x_i \sigma^x_{i+1} = c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i + c^\dagger_i c^\dagger_{i+1} + c_{i+1} c_i ,
\qquad
\sigma^y_i \sigma^y_{i+1} = c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i - c^\dagger_i c^\dagger_{i+1} - c_{i+1} c_i ,
$$

and write the field as $-h_i \sigma^z_i = h_i (2 c^\dagger_i c_i - 1) = h_i (c^\dagger_i c_i - c_i c^\dagger_i)$. For the open chain

$$
H = \sum_i h_i \left( c^\dagger_i c_i - c_i c^\dagger_i \right)
  - \sum_i (J^x_i + J^y_i) \left( c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i \right)
  - \sum_i (J^x_i - J^y_i) \left( c^\dagger_i c^\dagger_{i+1} + c_{i+1} c_i \right).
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
H_K = -\sum_{i<j} J_{ij} \, \sigma^x_i \Big( \prod_{i<k<j} \sigma^z_k \Big) \sigma^x_j - \sum_i h_i \sigma^z_i .
$$

All the results of the library, including the spin correlations of the following sections, are exact for $H_K$. The two spin chains differ by

$$
H_{\text{Ising}} - H_K = -\sum_{j > i+1} J_{ij} \, \sigma^x_i \Big( 1 - \prod_{i<k<j} \sigma^z_k \Big) \sigma^x_j ,
$$

where $\frac{1}{2} (1 - \prod_{i<k<j} \sigma^z_k)$ is the projector on the states with an odd number of fermions on the sites between $i$ and $j$. Hence the two Hamiltonians coincide for nearest-neighbour couplings, which is the limit $\alpha \to \infty$, and each coupling acts in the same way on the states with an even number of fermions between its two sites. Dropping the string is a good approximation only when the fermions are dilute, that is when almost all the spins are up.

As an example we compare the ground state energies for a uniform field $h > 0$ and $|J_{ij}| \ll h$, with open boundaries, in perturbation theory in the couplings. The unperturbed ground state has all the spins up, hence no fermions, and energy $-hL$. A coupling flips the spins $i$ and $j$, at the cost $4h$, and the string is one on the unperturbed state: the first order vanishes, and the second order, $-\sum_{i<j} J_{ij}^2 / 4h$, is the same in the two models. The third order is $\sum_{m \neq n} V_{0m} V_{mn} V_{n0} / (4h)^2$, where $V$ is the coupling term, $0$ is the unperturbed state, and $m$ and $n$ are states with two flipped spins. Three sites $i < j < k$ give six ordered pairs $(m, n)$, and in the Ising chain each contributes $-J_{ij} J_{jk} J_{ik} / (4h)^2$. In $H_K$ the coupling between $i$ and $k$ contains $\sigma^z_j$, which is $-1$ when this coupling connects the state with the spins $i$ and $j$ flipped and the state with the spins $j$ and $k$ flipped: two of the six terms change sign. Therefore

$$
E_{\text{Ising}} - E_K = -\frac{1}{4 h^2} \sum_{i<j<k} J_{ij} J_{jk} J_{ik} + O(J^4 / h^3) ,
$$

and the two energies differ from the third order on. When the couplings are comparable with the field the density of fermions is finite: there the fermionic model is not an approximation of the long-range Ising chain controlled by a small parameter, but a different model, which has the same parity symmetry and the same limit of nearest-neighbour couplings.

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

From the Jordan-Wigner section, $\sigma^x_{L-1} = (c_{L-1} + c^\dagger_{L-1}) \, Q_{L-1}$ and $\sigma^x_0 = c_0 + c^\dagger_0$, since $Q_0 = 1$. The string of the last site is $Q_{L-1} = \sigma^z_{L-1} P$, therefore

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
A_{L-1,0} = A_{0,L-1} = (-1)^p \, \frac{J^x_{L-1} + J^y_{L-1}}{2} ,
\qquad
B_{L-1,0} = -B_{0,L-1} = (-1)^p \, \frac{J^x_{L-1} - J^y_{L-1}}{2} .
$$

### Parity of the eigenstates

The Hamiltonian $H^{(p)}$ acts on the whole space, and only its eigenstates with parity $(-1)^p$ are eigenstates of the spin chain. Its quasiparticle operators $\eta_k$ are linear in the $c_i$ and $c^\dagger_i$, hence $P \eta_k = -\eta_k P$. Then $P |0\rangle$ is annihilated by all the $\eta_k$, and since the vacuum is unique $P |0\rangle = (-1)^{p_0} |0\rangle$: the vacuum has a definite parity $p_0$, which `vacuum_parity` returns. The eigenstate with the occupations $n_k$ has the parity $(-1)^{p_0 + \sum_k n_k}$. The eigenstates of the spin chain in the sector $p$ are therefore those with $\sum_k n_k$ even if $p_0 = p$, and odd otherwise. In the first case the lowest one is the vacuum. In the second it is $\eta^\dagger_q |0\rangle$, where $q$ is the mode of lowest energy, and its energy is $E_0 + 2 \varepsilon_q$. This state is the vacuum of the operators obtained by exchanging $\eta_q$ and $\eta^\dagger_q$, that is by replacing the column $q$ of $U$ and $V$ with the column $q$ of $V^*$ and $U^*$: this is what `bogoliubov_matrices(parity)` returns. If $\varepsilon_q = 0$ the two states have the same energy, and the parity of the vacuum depends on the choice of the zero modes.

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

In both sectors $-k$ is allowed if $k$ is, and the sums and the differences of two allowed momenta are multiples of $2\pi/L$, hence $\sum_j e^{-i(k \pm q)j} = L \, \delta_{q, \mp k}$, with the momenta defined modulo $2\pi$. The terms of the Hamiltonian become

$$
\sum_j \left( c^\dagger_j c_{j+1} + c^\dagger_{j+1} c_j \right) = \sum_k 2 \cos k \; c^\dagger_k c_k ,
\qquad
\sum_j c^\dagger_j c^\dagger_{j+1} = \sum_k e^{i k} c^\dagger_k c^\dagger_{-k} = i \sum_k \sin k \; c^\dagger_k c^\dagger_{-k} ,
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

The parity of the vacuum follows from the momenta with $k = -k$ modulo $2\pi$. We assume that no $\varepsilon(k)$ vanishes. A momentum $k \neq 0, \pi$ forms a pair with $-k$. The terms of the pair, $2 A(k) (n_k + n_{-k} - 1) + 2 B(k) c^\dagger_k c^\dagger_{-k} + 2 B(k)^* c_{-k} c_k$ with $n_k = c^\dagger_k c_k$, vanish on the two states with one fermion and have the eigenvalues $\pm 2 \varepsilon(k)$ on the states with zero and two fermions: in the vacuum each pair holds an even number of fermions. For $k = 0$ and $k = \pi$ the pairing vanishes and the term is $A(k) (2 n_k - 1)$, so that the vacuum holds the fermion $c_k$ if $A(k) < 0$. The momentum $k = 0$ is allowed in the odd sector, and $k = \pi$ in the odd sector for even $L$ and in the even sector for odd $L$. The vacuum is therefore odd when an odd number of these momenta has $A(k) < 0$, and even otherwise.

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

Let the state be the vacuum of the quasiparticles $\eta_k$ defined by $U$ and $V$, a pure state. From $\eta_k |0\rangle = 0$ and the anticommutation relations, the only non-vanishing correlations of two quasiparticle operators are $\langle \eta_k \eta^\dagger_q \rangle = \delta_{kq}$. With $\Psi = W \Phi$ we obtain

$$
C = W \langle \Phi \Phi^\dagger \rangle W^\dagger
= W \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} W^\dagger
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

The anticommutator gives $M_{mn} + M_{nm} = 0$, and $\langle \gamma_m \gamma_n \rangle^* = \langle \gamma_n \gamma_m \rangle$ gives $M^*_{mn} = -M_{nm}$: the matrix $M$ is real and antisymmetric, for any state. In terms of $G$ and $F$, for example,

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

### Gaussian states and Wick's theorem

The formulas of this section and of the next one hold for the Gaussian states, pure or mixed. A Gaussian state is a density matrix

$$
\rho = \frac{e^{-K}}{\mathrm{Tr} \, e^{-K}} ,
$$

where $K$ is a Hermitian quadratic form of the same type as $H$, or a limit of such density matrices. As in the first section, $K = \sum_k \kappa_k (2 \eta^\dagger_k \eta_k - 1)$ with $\kappa_k \ge 0$ and the quasiparticles $\eta_k$ of $K$. The thermal state of $H$ is the case $K = \beta H$. The vacuum of a set of quasiparticles $\eta_k$ is the limit $\beta \to \infty$ of $K = \beta \sum_k (2 \eta^\dagger_k \eta_k - 1)$: the states of the library, which are vacua at all times, are Gaussian.

Let $\phi_1, \dots, \phi_N$ be linear combinations of the $c_i$ and $c^\dagger_i$ with complex coefficients. Wick's theorem states that in a Gaussian state $\langle \phi_1 \cdots \phi_N \rangle = 0$ for odd $N$, and for $N = 2n$

$$
\langle \phi_1 \phi_2 \cdots \phi_{2n} \rangle = \mathrm{Pf} \, \Gamma ,
\qquad
\Gamma_{pq} = \langle \phi_p \phi_q \rangle \quad (p < q),
\qquad
\Gamma_{qp} = -\Gamma_{pq} .
$$

The Pfaffian of an antisymmetric $2n \times 2n$ matrix is the sum over the $(2n-1)!!$ ways of dividing the indices $1, \dots, 2n$ into pairs $(p_1, q_1), \dots, (p_n, q_n)$ with $p_l < q_l$,

$$
\mathrm{Pf} \, \Gamma = \sum_{\text{pairings}} \mathrm{sgn}(p_1, q_1, \dots, p_n, q_n) \; \Gamma_{p_1 q_1} \cdots \Gamma_{p_n q_n} ,
$$

where $\mathrm{sgn}$ is the sign of the permutation. We collect the pairings according to the partner $q$ of the index 1, and move $q$ to the second place with $q - 2$ exchanges. This gives the expansion along the first row,

$$
\mathrm{Pf} \, \Gamma = \sum_{q=2}^{2n} (-1)^q \, \Gamma_{1q} \, \mathrm{Pf} \, \Gamma^{(1q)} ,
$$

where $\Gamma^{(1q)}$ is $\Gamma$ without the rows and the columns 1 and $q$, and the Pfaffian of the empty matrix is 1. For $n = 2$, $\mathrm{Pf} \, \Gamma = \Gamma_{12} \Gamma_{34} - \Gamma_{13} \Gamma_{24} + \Gamma_{14} \Gamma_{23}$.

To prove the theorem we consider first $\rho = e^{-K} / \mathrm{Tr} \, e^{-K}$. For odd $N$, $K$ is a sum of products of two fermionic operators, so that $\rho$ commutes with $P$, while the product $X = \phi_1 \cdots \phi_N$ anticommutes with it. From $P^2 = 1$ and the cyclic property of the trace, $\mathrm{Tr}(\rho X) = \mathrm{Tr}(\rho X P^2) = -\mathrm{Tr}(\rho P X P) = -\mathrm{Tr}(P \rho P X) = -\mathrm{Tr}(\rho X)$, which therefore vanishes.

For even $N$ both sides are linear in $\phi_1$, which is a linear combination of the $\eta_k$ and $\eta^\dagger_k$ of $K$: it is enough to take $\phi_1 = \xi$, where $\xi$ is one of these operators. Since $\eta_k n_k = (n_k + 1) \eta_k$ with $n_k = \eta^\dagger_k \eta_k$, we have $\eta_k \, e^{-2 \kappa_k n_k} = e^{-2 \kappa_k} \, e^{-2 \kappa_k n_k} \, \eta_k$, and therefore

$$
\xi \rho = \lambda \, \rho \, \xi ,
\qquad
\lambda = e^{-2 \kappa_k} \ \ \text{for} \ \ \xi = \eta_k ,
\qquad
\lambda = e^{2 \kappa_k} \ \ \text{for} \ \ \xi = \eta^\dagger_k .
$$

The anticommutators $\{\xi, \phi_q\}$ are numbers. Moving $\xi$ to the right through the other $N - 1$ operators,

$$
\xi \phi_2 \cdots \phi_N = \sum_{q=2}^{N} (-1)^q \{\xi, \phi_q\} \, \phi_2 \cdots \phi_{q-1} \phi_{q+1} \cdots \phi_N - \phi_2 \cdots \phi_N \, \xi .
$$

In the average of the last term, $\mathrm{Tr}(\rho \, \phi_2 \cdots \phi_N \xi) = \mathrm{Tr}(\xi \rho \, \phi_2 \cdots \phi_N) = \lambda \langle \xi \phi_2 \cdots \phi_N \rangle$, so that

$$
(1 + \lambda) \langle \xi \phi_2 \cdots \phi_N \rangle = \sum_{q=2}^{N} (-1)^q \{\xi, \phi_q\} \langle \phi_2 \cdots \phi_{q-1} \phi_{q+1} \cdots \phi_N \rangle .
$$

For $N = 2$ this is $\langle \xi \phi_q \rangle = \{\xi, \phi_q\} / (1 + \lambda)$. Hence, for $\phi_1 = \xi$ and by linearity for any $\phi_1$,

$$
\langle \phi_1 \phi_2 \cdots \phi_N \rangle = \sum_{q=2}^{N} (-1)^q \langle \phi_1 \phi_q \rangle \langle \phi_2 \cdots \phi_{q-1} \phi_{q+1} \cdots \phi_N \rangle .
$$

If the theorem holds for $N - 2$ operators, the right-hand side is the expansion of $\mathrm{Pf} \, \Gamma$ along the first row. The theorem follows by induction from $N = 2$, where it is the definition of $\Gamma$. Both sides of the theorem are continuous functions of $\rho$, hence it holds also for the limits, in particular for the vacuum.

The operators $\phi_p$ need not be different, nor anticommute. When they anticommute, as different Majorana operators do, $\Gamma_{pq} = \langle \phi_p \phi_q \rangle$ for all $p \neq q$.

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

For the XX correlations, $a_j b_j = i (c_j + c^\dagger_j)(c^\dagger_j - c_j) = i (1 - 2 c^\dagger_j c_j)$, that is $\sigma^z_j = -i a_j b_j$. From the Jordan-Wigner section $\sigma^x_i = a_i Q_i$, hence for $i < j$

$$
\sigma^x_i \sigma^x_j
= a_i \Big( \prod_{i \le k < j} \sigma^z_k \Big) a_j
= a_i \, (-i a_i b_i) \Big( \prod_{i<k<j} (-i a_k b_k) \Big) a_j ,
$$

which is the product above since $a_i^2 = 1$. It contains $d$ factors $-i$ and the $2d$ different Majorana operators $\gamma_{2i+1}, \dots, \gamma_{2j}$, in increasing order. By Wick's theorem its average is the Pfaffian of $\Gamma_{mn} = \langle \gamma_m \gamma_n \rangle = i M_{mn}$ for $m \neq n$, that is of $i$ times the covariance matrix restricted to these operators. Since $\mathrm{Pf}(i M) = i^d \, \mathrm{Pf} \, M$ for a matrix of size $2d$, the result is real:

$$
\langle \sigma^x_i \sigma^x_j \rangle = \mathrm{Pf} \, \big( M_{mn} \big)_{m, n = 2i+1, \dots, 2j} .
$$

A Pfaffian of size $2d$ costs $O(d^3)$ operations. The average of $\sigma^x_i = a_i Q_i$, a product of $2i + 1$ Majorana operators, vanishes in every Gaussian state.

## Entanglement entropy

For the block of the first $\ell$ sites the entropy is

$$
S_\ell = -\sum_{q=1}^{\ell} \left[ p_q \ln p_q + (1 - p_q) \ln (1 - p_q) \right],
\qquad
p_q = \frac{1 + \lambda_q}{2} ,
$$

where $\pm\lambda_q$ are the eigenvalues of $i$ times the covariance matrix of the $2\ell$ Majorana operators of the block.

Here the covariance matrix is the matrix $M$ defined above, restricted to the Majorana operators $\gamma_0, \dots, \gamma_{2\ell-1}$ of the block: we call this restriction $M_\ell$. The formula holds for every Gaussian state of the chain, pure or mixed. For a pure state $S_\ell$ is the entanglement entropy between the block and the rest of the chain, and it vanishes for $\ell = L$. For a mixed state it is the entropy of the block, which is not a measure of entanglement.

### Reduced density matrix

The operators of the spins of the block are functions of the $c_i$ and $c^\dagger_i$ with $i < \ell$, and vice versa, since the string of a site of the block lies in the block. The $4^\ell$ products $\gamma_{m_1} \cdots \gamma_{m_r}$ with $m_1 < \dots < m_r < 2\ell$ are, up to phases, the $4^\ell$ products of Pauli matrices of the block, hence a basis of its operators: the reduced density matrix $\rho_\ell$ of the block is determined by the averages of these products. By Wick's theorem they are functions of $M_\ell$ only. Therefore a density matrix of the block that obeys Wick's theorem and has the covariance matrix $M_\ell$ is $\rho_\ell$. We now construct it.

The matrix $i M_\ell$ is Hermitian and $(i M_\ell)^* = -i M_\ell$, so that if $w$ is an eigenvector with the eigenvalue $-\lambda$, then $w^*$ is an eigenvector with the eigenvalue $\lambda$: the eigenvalues are $\pm\lambda_q$ with $\lambda_q \ge 0$ and $q = 1, \dots, \ell$. Let $w_q$ be orthonormal eigenvectors with the eigenvalues $-\lambda_q$, orthogonal to all the $w^*_r$. This is automatic when $\lambda_q + \lambda_r > 0$, and for the eigenvalue zero it is the construction of the zero modes of the first section, with the map $w \to w^*$ in place of $w \to \Sigma w^*$. We define

$$
d_q = \frac{1}{\sqrt{2}} \sum_{m < 2\ell} w_{q,m} \, \gamma_m .
$$

From $\{\gamma_m, \gamma_n\} = 2 \delta_{mn}$,

$$
\{d_q, d^\dagger_r\} = w_r^\dagger w_q = \delta_{qr} ,
\qquad
\{d_q, d_r\} = (w^*_r)^\dagger w_q = 0 ,
$$

hence the $d_q$ are $\ell$ fermionic modes of the block. Their correlations follow from $\langle \gamma_m \gamma_n \rangle = \delta_{mn} + i M_{mn}$:

$$
\langle d^\dagger_q d_r \rangle = \tfrac{1}{2} \, w_q^\dagger (1 + i M_\ell) \, w_r = \frac{1 - \lambda_q}{2} \, \delta_{qr} ,
\qquad
\langle d_q d_r \rangle = \tfrac{1}{2} \, (w^*_q)^\dagger (1 + i M_\ell) \, w_r = 0 .
$$

Then $p_q = \langle d_q d^\dagger_q \rangle = (1 + \lambda_q)/2$ is the probability that the mode $q$ is empty, and $\lambda_q \le 1$.

Consider now the density matrix of the block

$$
\rho' = \prod_q \left[ p_q \, d_q d^\dagger_q + (1 - p_q) \, d^\dagger_q d_q \right] .
$$

For $p_q < 1$ it is $e^{-K} / \mathrm{Tr} \, e^{-K}$ with $K = \sum_q \kappa_q (2 d^\dagger_q d_q - 1)$ and $e^{2 \kappa_q} = p_q / (1 - p_q)$, and for $p_q = 1$ it is a limit of such states. It is Gaussian, since the $d_q$ are linear in the $c_i$ and $c^\dagger_i$ of the block. In $\rho'$ the modes are independent, with $\langle d^\dagger_q d_r \rangle = (1 - p_q) \, \delta_{qr}$ and $\langle d_q d_r \rangle = 0$, as in $\rho_\ell$. The $2\ell$ vectors $w_q$ and $w^*_q$ are an orthonormal basis, so that the $\gamma_m$ are linear combinations of the $d_q$ and $d^\dagger_q$,

$$
\gamma_m = \sqrt{2} \sum_q \left( w^*_{q,m} \, d_q + w_{q,m} \, d^\dagger_q \right),
$$

and the two states have the same covariance matrix. Therefore $\rho_\ell = \rho'$.

The eigenstates of $\rho_\ell$ are the states with definite occupations of the modes $d_q$, and its eigenvalues are the products of one factor $p_q$ or $1 - p_q$ for each mode. The entropy $-\mathrm{Tr} \, \rho_\ell \ln \rho_\ell$ is then the sum of the entropies of the modes, which is the formula above.

### Other blocks and the string

For a block of $\ell$ neighbouring sites that starts at the site $i_0 > 0$, the spin operators of the block are not functions of the fermions of the block: $\sigma^x_i = a_i Q_i$ contains the string $Q_{i_0}$ of the sites on the left. They are functions of the operators $\tilde{c}_i = Q_{i_0} c_i$, which are the Jordan-Wigner fermions of the block alone. Since $Q_{i_0}^2 = 1$ and $Q_{i_0}$ commutes with the $c_i$ of the block, a product of an even number of $\tilde{c}_i$ and $\tilde{c}^\dagger_i$ is equal to the same product of the $c_i$ and $c^\dagger_i$. A product of an odd number of them is $Q_{i_0}$ times the product of the $c_i$ and $c^\dagger_i$. Its average vanishes, because $Q_{i_0}$ is a product of the $2 i_0$ Majorana operators of the sites on the left, and so does the average of the product without $Q_{i_0}$. All the averages of the spin operators of the block are therefore those of a Gaussian state of the fermions $\tilde{c}_i$, whose covariance matrix is $M$ restricted to the Majorana operators of the block: the entropy is given by the same formula with this restriction. `entanglement_entropy` computes the case $i_0 = 0$.

The argument needs a block of neighbouring sites. For two blocks separated by other sites, the spin operators that act on both blocks, such as $\sigma^x_i \sigma^x_j$, contain the string of the sites in between, which is not a function of the fermions of the two blocks. The formula with $M$ restricted to the two blocks gives then the entropy of these fermionic modes, which differs in general from the entropy of the spins.

## Time evolution

After a sudden quench from $H_0$ to $H_1$ the state is $|\psi(t)\rangle = e^{-i H_1 t} |\psi_0\rangle$, where $|\psi_0\rangle$ is the ground state of $H_0$ and $\hbar = 1$. The Bogoliubov matrices evolve as

$$
\begin{pmatrix} U(t) \\ V(t) \end{pmatrix}
= W e^{-2 i E t} W^\dagger \begin{pmatrix} U(0) \\ V(0) \end{pmatrix},
$$

where the columns of $W$ are the eigenvectors of the Bogoliubov-de Gennes matrix of $H_1$ and $E$ is the diagonal matrix of its eigenvalues.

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

Let $|\psi(t)\rangle = \mathcal{U}(t) |\psi_0\rangle$ be the solution of $i \, d|\psi\rangle / dt = H(t) |\psi\rangle$, where the quadratic Hamiltonian may depend on time, and let $|\psi_0\rangle$ be the vacuum of the quasiparticles $\eta_k$ with the matrices $U(0)$ and $V(0)$. The operators $\eta_k(t) = \mathcal{U}(t) \, \eta_k \, \mathcal{U}(t)^\dagger$ annihilate $|\psi(t)\rangle$, obey the same anticommutation relations as the $\eta_k$, and

$$
\frac{d \eta_k(t)}{dt} = -i \, [H(t), \eta_k(t)] .
$$

We look for a solution of the form $\eta_k(t) = \sum_i [U^*_{ik}(t) \, c_i + V^*_{ik}(t) \, c^\dagger_i] = w_k(t)^\dagger \Psi$, where $w_k(t)$ is the column $k$ of the matrix with blocks $U(t)$ and $V(t)$. By the Heisenberg equations above,

$$
-i \, [H(t), w_k^\dagger \Psi] = 2i \, w_k^\dagger \mathcal{H}(t) \Psi = \left( -2i \, \mathcal{H}(t) \, w_k \right)^\dagger \Psi ,
$$

so that the form is preserved if

$$
i \frac{d}{dt} \begin{pmatrix} U(t) \\ V(t) \end{pmatrix}
= 2 \, \mathcal{H}(t) \begin{pmatrix} U(t) \\ V(t) \end{pmatrix}.
$$

The state at time $t$ is therefore the vacuum of the quasiparticles defined by $U(t)$ and $V(t)$, and its correlation matrices are $G(t) = V^*(t) V^T(t)$ and $F(t) = V^*(t) U^T(t)$. The factor 2 is the same as in the energy $2 \varepsilon_k$ of one quasiparticle.

For a constant Hamiltonian $H_1$ the solution is $e^{-2i \mathcal{H}_1 t}$ applied to the initial matrices. With $\mathcal{H}_1 = W E W^\dagger$ we have $e^{-2i \mathcal{H}_1 t} = W e^{-2iEt} W^\dagger$, which is the formula above, and it does not depend on the choice of the eigenvectors in a degenerate subspace.

In a ramp each step takes the Hamiltonian constant, with its value at the middle of the step, so that each step is unitary. The exact evolution over a step differs from the exponential of $-2i \int \mathcal{H}(t) \, dt$ by terms of order $dt^3$, which contain the commutators of $\mathcal{H}$ at different times, and the value at the middle of the step gives the integral up to terms of order $dt^3$. The error at a fixed final time is therefore of order $dt^2$.

### Evolution of the correlations

The same equations give the evolution of the correlations of any initial state, pure or mixed, under a constant $H_1$. In the Heisenberg picture $\Psi(t) = e^{i H_1 t} \, \Psi \, e^{-i H_1 t}$ obeys $d\Psi(t)/dt = i \, [H_1, \Psi(t)] = -2i \, \mathcal{H}_1 \Psi(t)$, hence $\Psi(t) = e^{-2i \mathcal{H}_1 t} \, \Psi$ and

$$
C(t) = \langle \Psi(t) \Psi(t)^\dagger \rangle = e^{-2i \mathcal{H}_1 t} \, C(0) \, e^{2i \mathcal{H}_1 t} .
$$

For a vacuum, $C$ is the product of the matrix with blocks $U$ and $V$ and its adjoint, and this is the evolution of $U$ and $V$ found above.
