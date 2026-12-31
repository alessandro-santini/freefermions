---
description: "Quadratic Hamiltonians: the Bogoliubov transformation, zero modes, the computation of the modes, and the Jordan-Wigner transformation."
---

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

and one excitation costs the energy $2\varepsilon_k$. The attribute `energies` holds $\varepsilon_k$, and `excitation_energies` holds $2\varepsilon_k$.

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

`ground_state_energy` returns $E_0$, the energy of the vacuum. With periodic boundaries the vacuum may not be a state of the spin chain, and for the Hamiltonian of a parity sector the function returns the lowest energy with that parity: see [the section on the parity](models.md#parity-of-the-eigenstates).

### Lowest levels

The energy of an eigenstate is $E_0$ plus the sum of the $2 \varepsilon_k$ of its excited modes. The levels in ascending order are therefore the sums of the subsets of these $L$ numbers in ascending order. `eigenenergies` and `eigenstates` find the lowest ones without the others.

The modes are in the order of their energies, $\varepsilon_0 \le \varepsilon_1 \le \dots$, and $q$ is the last mode of a subset. Each subset gives two others: one with the mode $q + 1$ added, and one with $q + 1$ in the place of $q$. The empty one gives only $\{0\}$. In this way each subset comes from exactly one other: $\{0\}$ from the empty one, and any other from the one without $q$ if it contains also $q - 1$, and otherwise from the one with $q - 1$ in the place of $q$. Going back in this way, the sum of the indices plus the number of the modes decreases at each step: every subset is therefore reached from the empty one. No step forward lowers the energy. The search keeps the subsets that were obtained and not yet taken, beginning from the empty one, and at each step it takes the lowest of them and adds those that it gives. This is the lowest of all the subsets not yet taken: any other comes, in some steps, from one of those kept, and is not lower. For $n$ levels there are $n$ steps, with at most $n + 1$ subsets in memory.

The covariance matrix of an eigenstate is the [formula for independent quasiparticles](gaussian-states.md#occupations-of-the-quasiparticles) with $n_k = 1$ for the excited modes and 0 for the others: `excited_state(modes)`.

### Zero modes

If $m$ of the $\varepsilon_k$ vanish, the occupations of these modes do not change the energy: the lowest level contains $2^m$ states, and the vacuum is one of them, which depends on the choice of the eigenvectors. Moreover, in the subspace of the eigenvalue zero, of dimension $2m$, an eigenvector $w$ is not automatically orthogonal to its partner $\bar{w}$. A valid choice always exists. The map $w \to \bar{w}$ sends this subspace onto itself and its square is the identity, so that every vector of the subspace is $x + i y$ with $x = (w + \bar{w})/2$ and $y = (w - \bar{w})/2i$ equal to their partners. The vectors equal to their partners form a real vector space of dimension $2m$, on which the scalar product is real, since $x^\dagger y = \bar{x}^\dagger \bar{y} = (x^\dagger y)^*$. This space has therefore an orthonormal basis $x_1, \dots, x_{2m}$, and for $k = 1, \dots, m$

$$
w_k = \frac{x_{2k-1} + i x_{2k}}{\sqrt{2}},
\qquad
\bar{w}_k = \frac{x_{2k-1} - i x_{2k}}{\sqrt{2}}
$$

are $2m$ orthonormal vectors, so that $R$ is unitary. The library builds the modes of the zero-energy subspace as such pairs.

### Computing the modes

The library finds the modes from a real $L \times L$ matrix, which gives them as exact pairs $w_k$, $\bar{w}_k$ even when the $\varepsilon_k$ are zero or very small. For an eigenvector $w = (u, v)$ with the eigenvalue $\varepsilon$ we define $\phi = u + v$ and $\psi = u - v$, so that $u = (\phi + \psi)/2$ and $v = (\phi - \psi)/2$.

<details markdown="1">
<summary>Derivation of the two equations</summary>

The sum and the difference of the two halves of $\mathcal{H} w = \varepsilon w$ are

$$
\begin{aligned}
(A - B^*) u + (B - A^*) v &= \varepsilon \phi , \\
(A + B^*) u + (B + A^*) v &= \varepsilon \psi .
\end{aligned}
$$

We insert $u$ and $v$. In the first equation the coefficient of $\phi$ is $\frac{1}{2} (A - A^* + B - B^*) = i \, \mathrm{Im}(A + B)$, and that of $\psi$ is $\frac{1}{2} (A + A^* - B - B^*) = \mathrm{Re}(A - B)$. In the second equation the coefficient of $\phi$ is $\frac{1}{2} (A + A^* + B + B^*) = \mathrm{Re}(A + B)$, and that of $\psi$ is $\frac{1}{2} (A - A^* - B + B^*) = i \, \mathrm{Im}(A - B)$.

</details>

Hence

$$
\begin{aligned}
i \, \mathrm{Im}(A + B) \, \phi + \mathrm{Re}(A - B) \, \psi &= \varepsilon \phi , \\
\mathrm{Re}(A + B) \, \phi + i \, \mathrm{Im}(A - B) \, \psi &= \varepsilon \psi .
\end{aligned}
$$

**Real $A$ and $B$.** This is the case of all the models of the library. Then $A$ is symmetric, and with $\mathcal{C} = A - B$ we have $\mathcal{C}^T = A + B$. The two equations become

$$
\mathcal{C} \, \psi = \varepsilon \phi ,
\qquad
\mathcal{C}^T \phi = \varepsilon \psi .
$$

Their solutions come from the singular value decomposition $\mathcal{C} = \sum_k \varepsilon_k \, \phi_k \psi_k^T$, where the $\varepsilon_k$ are the singular values of $\mathcal{C}$, which are nonnegative, and the singular vectors $\phi_k$ and $\psi_k$ are two orthonormal bases of real vectors. Since $\psi_q^T \psi_k = \delta_{qk}$ and $\phi_q^T \phi_k = \delta_{qk}$, we have $\mathcal{C} \psi_k = \varepsilon_k \phi_k$ and $\mathcal{C}^T \phi_k = \varepsilon_k \psi_k$. The corresponding eigenvectors are

$$
w_k = \frac{1}{2} \begin{pmatrix} \phi_k + \psi_k \\ \phi_k - \psi_k \end{pmatrix},
\qquad
\bar{w}_k = \frac{1}{2} \begin{pmatrix} \phi_k - \psi_k \\ \phi_k + \psi_k \end{pmatrix}.
$$

<details markdown="1">
<summary>Proof that these are all the eigenvectors</summary>

The partner has the same $\phi_k$ and the opposite $\psi_k$, and it solves the two equations with $-\varepsilon_k$. The scalar products are

$$
w_k^\dagger w_q = \frac{1}{2} \left( \phi_k^T \phi_q + \psi_k^T \psi_q \right) = \delta_{kq} ,
\qquad
\bar{w}_k^\dagger w_q = \frac{1}{2} \left( \phi_k^T \phi_q - \psi_k^T \psi_q \right) = 0 ,
$$

for any value of the $\varepsilon_k$, and $\bar{w}_k^\dagger \bar{w}_q = (w_k^\dagger w_q)^* = \delta_{kq}$. The $w_k$ and $\bar{w}_k$ are therefore $2L$ orthonormal eigenvectors of a matrix of size $2L$, that is all of them.

</details>

The energies are the singular values of $\mathcal{C}$, and the matrix $R$ is unitary with no special treatment of the zero modes.

**Complex $A$ and $B$.** We multiply the second equation by $-i$ and write both of them for the vector $z = (\phi, -i\psi)$:

$$
i \, \mathcal{X} z = \varepsilon z ,
\qquad
\mathcal{X} = \begin{pmatrix} \mathrm{Im}(A + B) & \mathrm{Re}(A - B) \\ -\mathrm{Re}(A + B) & \mathrm{Im}(A - B) \end{pmatrix}.
$$

The matrix $\mathcal{X}$ is real. It is also antisymmetric, because $\mathrm{Im} \, A$ and $B$ are antisymmetric and $\mathrm{Re} \, A$ is symmetric. An orthogonal matrix $O$ brings it to the form that it has for real $A$ and $B$,

$$
O^T \mathcal{X} O = \begin{pmatrix} 0 & \mathcal{C} \\ -\mathcal{C}^T & 0 \end{pmatrix},
$$

with $\mathcal{C}$ real.

<details markdown="1">
<summary markdown="span">Construction of the matrix $O$ with reflections</summary>

We find $O$ with a sequence of reflections. Let $x$ be the vector of the elements of the first row after the diagonal, $|x|$ its norm and $e_1 = (1, 0, \dots, 0)$. The matrix $1 - 2 r r^T$ with

$$
r = \frac{x \pm |x| e_1}{\left| x \pm |x| e_1 \right|}
$$

is symmetric and orthogonal. Since $\left| x \pm |x| e_1 \right|^2 = 2 \, (|x|^2 \pm |x| x_1) = 2 \, (x \pm |x| e_1)^T x$, it gives

$$
(1 - 2 r r^T) \, x = x - (x \pm |x| e_1) = \mp |x| e_1 ,
$$

where the sign is that of $x_1$, which avoids a cancellation. We apply this reflection to the indices after the first one, on the rows and on the columns of $\mathcal{X}$. The matrix stays antisymmetric, so that in the first row and in the first column only the elements next to the diagonal remain. We repeat this with the second row, whose elements after the diagonal are reflected in the space of the indices after the second one: the first row and the first column do not change, because their elements with these indices vanish. After $2L - 2$ steps the only nonzero elements are those between two consecutive indices, that is between an even index and an odd one. Taking all the even indices first and then the odd ones gives the form above, and $O$ is the product of the reflections, in order, and of this permutation.

</details>

As before, the singular value decomposition $\mathcal{C} = \sum_k \varepsilon_k \, f_k g_k^T$ has $\mathcal{C} g_k = \varepsilon_k f_k$ and $\mathcal{C}^T f_k = \varepsilon_k g_k$. From it we obtain the eigenvectors

$$
z_k = O \begin{pmatrix} f_k \\ -i g_k \end{pmatrix},
\qquad
i \, \mathcal{X} z_k
= O \begin{pmatrix} \mathcal{C} g_k \\ -i \, \mathcal{C}^T f_k \end{pmatrix}
= \varepsilon_k z_k ,
$$

and from them $\phi_k$, $\psi_k$ and $w_k$.

<details markdown="1">
<summary>Proof that these are all the eigenvectors</summary>

The partner $\bar{w} = (v^*, u^*)$ has $\phi^*$ in place of $\phi$ and $-\psi^*$ in place of $\psi$, hence $z^*$ in place of $z$. Since $w^\dagger w' = \frac{1}{2} (\phi^\dagger \phi' + \psi^\dagger \psi') = \frac{1}{2} z^\dagger z'$ and $O$ is real and orthogonal,

$$
w_k^\dagger w_q = \frac{1}{2} \left( f_k^T f_q + g_k^T g_q \right) = \delta_{kq} ,
\qquad
\bar{w}_k^\dagger w_q = \frac{1}{2} \left( f_k^T f_q - g_k^T g_q \right) = 0 ,
$$

again for any value of the $\varepsilon_k$. These are $2L$ orthonormal eigenvectors, hence all of them.

</details>

When the elements of $\mathcal{C}$ have very different sizes, the computed singular vectors can be orthonormal with an error much larger than the machine precision. The library replaces the matrix $f$ of the vectors $f_k$ by $f + \frac{1}{2} f (1 - f^T f)$, and in the same way that of the $g_k$, which makes this error quadratic, as shown for the [evolution](time-evolution.md#rounding-errors).

The computed energies have an error of the order of the machine precision times the largest $\varepsilon_k$. The library sets to zero those below $2L$ times this value.

## Jordan-Wigner transformation

We map spins to fermions with

$$
c_i = \Big( \prod_{k<i} \sigma^z_k \Big) \sigma^+_i ,
\qquad
\sigma^z_i = 1 - 2 c^\dagger_i c_i ,
$$

hence a site with spin down holds one fermion. For neighboring sites we obtain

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
