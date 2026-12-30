---
description: The XY chain and the long-range Kitaev chain as free fermions, periodic boundaries and the parity of the states.
---

# Models

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, and $A$ and $B$ are the matrices of the quadratic Hamiltonian $H$: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\eta_k$ are the quasiparticle operators, defined by the matrices $U$ and $V$, with the energies $\varepsilon_k$ and the occupations $n_k = \eta^\dagger_k \eta_k$; $|0\rangle$ is their vacuum, with the energy $E_0$: see [Bogoliubov transformation](hamiltonians.md#bogoliubov-transformation).
- $\sigma^x_i$, $\sigma^y_i$ and $\sigma^z_i$ are the Pauli matrices of the site $i$, and $K_i = \prod_{k<i} \sigma^z_k$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).

## XY chain

$$
H = -\sum_i \left( J^x_i \sigma^x_i \sigma^x_{i+1} + J^y_i \sigma^y_i \sigma^y_{i+1} \right)
  - \sum_i h_i \sigma^z_i .
$$

The case $J^y = 0$ is the transverse-field Ising chain. The matrices are $A_{ii} = h_i$, $A_{i,i+1} = A_{i+1,i} = -(J^x_i + J^y_i)/2$ and $B_{i,i+1} = -B_{i+1,i} = -(J^x_i - J^y_i)/2$.

<details markdown="1">
<summary>Derivation of the matrices</summary>

To obtain them we expand the two identities of the [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation),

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

In the general form of the [quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians) the two elements $A_{i,i+1} = A_{i+1,i}$ give $2 A_{i,i+1} (c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i)$, since $c^\dagger_i c_j - c_j c^\dagger_i = 2 c^\dagger_i c_j$ for $i \neq j$, and the two elements $B_{i,i+1} = -B_{i+1,i}$, which are real, give $2 B_{i,i+1} (c^\dagger_i c^\dagger_{i+1} + c_{i+1} c_i)$. The comparison gives the matrices above, and the mapping has no additive constant.

</details>

The bond between the last and the first site of a periodic chain is treated [below](#boundary-bond).

## Long-range Kitaev chain

$$
H_{\text{Kitaev}} = -\sum_{i<j} J_{ij} \, \sigma^x_i \Big( \prod_{i<k<j} \sigma^z_k \Big) \sigma^x_j - \sum_i h_i \sigma^z_i ,
\qquad
J_{ij} = \frac{J}{d_{ij}^{\alpha}} ,
$$

where $d_{ij} = |i-j|$ with open boundaries and $d_{ij} = \min(|i-j|, L-|i-j|)$ with periodic boundaries. With `kac_normalize=True`, the default, the couplings are divided by $N_\alpha = \sum_{j \neq 0} d_{0j}^{-\alpha}$, so that the energy per site stays finite in a long chain also for $\alpha \le 1$. Without the normalization $J$ is the coupling of two neighbors. For $\alpha \to \infty$ only the couplings of neighbors are left: the model is then the usual Kitaev chain of the fermions, with a hopping and a pairing of the same strength, and the Ising chain of the spins. Its coupling is $J / N_\alpha$, where $N_\alpha \to 1$ with open boundaries and $N_\alpha \to 2$ with periodic ones, for $L \ge 3$. For two sites `IsingChain` counts two bonds, and here the pair of sites counts once.

By the [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation) the product $\sigma^x_i \sigma^x_j$ contains the same string $\prod_{i<k<j} \sigma^z_k$, which commutes with the operators of the sites $i$ and $j$ and has square one. Each coupling is therefore quadratic in the fermions, $\sigma^x_i ( \prod_{i<k<j} \sigma^z_k ) \sigma^x_j = (c^\dagger_i - c_i)(c^\dagger_j + c_j)$. All the results of the library, including the [spin correlations](correlations.md#spin-correlations), are exact for this chain. This holds for open boundaries; the periodic chain is treated [in the next section](#periodic-boundaries-and-parity).

Without the string the chain is the long-range Ising chain, $H_{\text{Ising}} = -\sum_{i<j} J_{ij} \sigma^x_i \sigma^x_j - \sum_i h_i \sigma^z_i$. Each factor of the string is $\sigma^z_k = 1 - 2 c^\dagger_k c_k$, so that its couplings are products of up to $2(j-i)$ fermionic operators: it is a model of interacting fermions, which the library does not solve.

The two spin chains differ by

$$
H_{\text{Ising}} - H_{\text{Kitaev}} = -\sum_{j > i+1} J_{ij} \, \sigma^x_i \Big( 1 - \prod_{i<k<j} \sigma^z_k \Big) \sigma^x_j ,
$$

where $\frac{1}{2} (1 - \prod_{i<k<j} \sigma^z_k)$ is the projector on the states with an odd number of fermions on the sites between $i$ and $j$. Only the couplings beyond nearest neighbors appear, and each of them acts in the same way in the two models on the states with an even number of fermions between its two sites. Hence $H_{\text{Kitaev}}$ is close to $H_{\text{Ising}}$ in two cases. The first is a large $\alpha$, at any field: the couplings beyond nearest neighbors are at most $|J| \, 2^{-\alpha}$, and the two Hamiltonians coincide for $\alpha \to \infty$. The second is a low density of fermions, at any $\alpha$: this is the case of a strong positive field, where almost all the spins are up.

As an example of the second case we compare the ground state energies for a uniform field $h > 0$ and $|J_{ij}| \ll h$, with open boundaries, in perturbation theory in the couplings.

<details markdown="1">
<summary>Derivation of the third order</summary>

The unperturbed ground state has all the spins up, hence no fermions, and energy $-hL$. A coupling flips the spins $i$ and $j$, at the cost $4h$, and the string is one on the unperturbed state: the first order vanishes, and the second order, $-\sum_{i<j} J_{ij}^2 / 4h$, is the same in the two models. The third order is $\sum_{m \neq n} H'_{0m} H'_{mn} H'_{n0} / (4h)^2$, where $H'$ is the coupling term, $0$ is the unperturbed state, and $m$ and $n$ are states with two flipped spins. The other term of the third order is proportional to $H'_{00}$, which vanishes as all the diagonal elements of $H'$, and the two denominators are $E_0 - E_m = E_0 - E_n = -4h$. Three sites $i < j < k$ give six ordered pairs $(m, n)$, and in the Ising chain each contributes $-J_{ij} J_{jk} J_{ik} / (4h)^2$. In $H_{\text{Kitaev}}$ the coupling between $i$ and $k$ contains $\sigma^z_j$, which is $-1$ when this coupling connects the state with the spins $i$ and $j$ flipped and the state with the spins $j$ and $k$ flipped: two of the six terms change sign.

</details>

Therefore

$$
E_{\text{Ising}} - E_{\text{Kitaev}} = -\frac{1}{4 h^2} \sum_{i<j<k} J_{ij} J_{jk} J_{ik} + O(J^4 / h^3) ,
$$

and the two energies differ from the third order on. Outside these two cases the density of fermions is finite and the difference is not small: the two are distinct models, with the same parity symmetry and the same limit of nearest-neighbor couplings.

## Periodic boundaries and parity

The bond between the last and the first site carries the fermion parity $P = \prod_i \sigma^z_i$:

$$
\sigma^x_{L-1} \sigma^x_0 = -P \, (c^\dagger_{L-1} - c_{L-1})(c^\dagger_0 + c_0).
$$

Hence the fermions are antiperiodic in the even sector, $P = 1$, and periodic in the odd sector, $P = -1$. With `pbc=True` the models return a `PeriodicSpinChain`, which holds the quadratic Hamiltonians of both sectors, `even` and `odd`. Their attribute `parity` is 0 and 1.

In the long-range Kitaev chain every coupling whose shorter path crosses the boundary takes the same factor: for $i < j$ the library uses $-P \, (c^\dagger_j - c_j)(c^\dagger_i + c_i)$. For even $L$ the coupling at distance $L/2$ is divided equally between the two paths.

!!! warning "Parity sector"

    The Hamiltonian of a sector coincides with the spin Hamiltonian only on the states of its parity. With a state of the other parity `expect`, `evolve` and the solvers raise an error. When its Bogoliubov vacuum has the other parity, the lowest state of the sector holds the quasiparticle of lowest energy: `GaussianState.ground` and `ground_state_energy` take this into account, for a sector and for the whole `PeriodicSpinChain`. Thermal states are different: `GaussianState.thermal(H.even, beta)` contains the states of both parities, and it is only an approximation of the thermal state [of the spins](gaussian-states.md#sums-of-gaussian-operators).

### Boundary bond

<details markdown="1">
<summary>Proof of the identity for the boundary bond</summary>

From the [Jordan-Wigner section](hamiltonians.md#jordan-wigner-transformation), $\sigma^x_{L-1} = (c_{L-1} + c^\dagger_{L-1}) \, K_{L-1}$ and $\sigma^x_0 = c_0 + c^\dagger_0$, since $K_0 = 1$. The string of the last site is $K_{L-1} = \sigma^z_{L-1} P$, therefore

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

</details>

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

The other levels of the sector are found [as those of $H$](hamiltonians.md#lowest-levels), but only among the choices of the modes with the right parity. For any choice of the modes different from $q$, exactly one of the two values of $n_q$ gives it. We search therefore among the subsets of the other modes, and add $2 \varepsilon_q$ to the sum where $n_q = 1$. The two steps of the search still do not lower the energy: to replace a mode with the next one does not change $n_q$, and to add a mode $k$ changes the energy by $2 \varepsilon_k \pm 2 \varepsilon_q \ge 0$. The levels of the spin chain are those of the two sectors together. With zero modes nothing changes: whatever the choice of the modes, their vacuum has a parity, and the states with the parity of the sector are counted from it. The levels do not depend on the choice, while the states of a degenerate level do.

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

<details markdown="1">
<summary>Derivation of the terms of the Hamiltonian</summary>

In both sectors $-k$ is allowed if $k$ is, and the sums and the differences of two allowed momenta are multiples of $2\pi/L$. With the momenta defined modulo $2\pi$, this gives $\sum_j e^{-i(k \pm q)j} = L \, \delta_{q, \mp k}$. The terms of the Hamiltonian become

$$
\begin{aligned}
\sum_j \left( c^\dagger_j c_{j+1} + c^\dagger_{j+1} c_j \right) &= \sum_k 2 \cos k \; c^\dagger_k c_k , \\
\sum_j c^\dagger_j c^\dagger_{j+1} &= \sum_k e^{i k} c^\dagger_k c^\dagger_{-k} = i \sum_k \sin k \; c^\dagger_k c^\dagger_{-k} ,
\end{aligned}
$$

where the last step uses $c^\dagger_k c^\dagger_{-k} = -c^\dagger_{-k} c^\dagger_k$.

</details>

Since $\sum_k \cos k = 0$ over the allowed momenta, for $L > 1$, we obtain

$$
H^{(p)} = \sum_k A(k) \left( c^\dagger_k c_k - c_k c^\dagger_k \right)
  + \sum_k \left[ B(k) \, c^\dagger_k c^\dagger_{-k} + B(k)^* \, c_{-k} c_k \right],
$$

$$
A(k) = h - (J^x + J^y) \cos k ,
\qquad
B(k) = -i (J^x - J^y) \sin k .
$$

This is the general form of the [quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians) in the basis of the $c_k$. Its Bogoliubov-de Gennes matrix couples only $c_k$ with $c^\dagger_{-k}$, through the block

$$
\begin{pmatrix} A(k) & B(k) \\ B(k)^* & -A(k) \end{pmatrix},
$$

whose eigenvalues are $\pm\varepsilon(k)$. Each allowed momentum gives one quasiparticle, of energy

$$
\varepsilon(k) = \sqrt{ \left[ h - (J^x + J^y) \cos k \right]^2 + (J^x - J^y)^2 \sin^2 k } .
$$

The parity of the vacuum follows from the momenta with $k = -k$ modulo $2\pi$. We assume that no $\varepsilon(k)$ vanishes. A momentum $k \neq 0, \pi$ forms a pair with $-k$. The terms of the pair are

$$
2 A(k) (c^\dagger_k c_k + c^\dagger_{-k} c_{-k} - 1) + 2 B(k) \, c^\dagger_k c^\dagger_{-k} + 2 B(k)^* \, c_{-k} c_k .
$$

They vanish on the two states with one fermion and have the eigenvalues $\pm 2 \varepsilon(k)$ on the states with zero and two fermions: in the vacuum each pair holds an even number of fermions. For $k = 0$ and $k = \pi$ the pairing vanishes and the term is $A(k) (2 c^\dagger_k c_k - 1)$, so that the vacuum holds the fermion $c_k$ if $A(k) < 0$. The momentum $k = 0$ is allowed in the odd sector, and $k = \pi$ in the odd sector for even $L$ and in the even sector for odd $L$. The vacuum is therefore odd when an odd number of these momenta has $A(k) < 0$, and even otherwise.

For example, in the Ising chain with $J^x = J > 0$, $J^y = 0$, $h > 0$ and even $L$, the vacuum of the even sector is even. In the odd sector $A(\pi) = h + J > 0$ and $A(0) = h - J$: the vacuum is odd for $h < J$. For $h > J$ it is even, and the lowest state of the odd sector holds the quasiparticle with $k = 0$, at the energy $E_0 + 2 (h - J)$.
