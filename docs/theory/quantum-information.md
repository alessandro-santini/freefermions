---
description: Entanglement entropy and Hamiltonian, relative entropy, fidelity, quantum Fisher information and stabilizer entropy of Gaussian states.
---

# Quantum information

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, and $A$ and $B$ are the matrices of a quadratic Hamiltonian $H$, with the energies $\varepsilon_k$ and the Bogoliubov-de Gennes matrix $\mathcal{H}$: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^x_i$ is a Pauli matrix of the site $i$, and $K_i = \prod_{k<i} \sigma^z_k$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in the order $a_0, b_0, a_1, b_1, \dots$, $M$ is their covariance matrix and $\Gamma = i M$: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $\Psi$ is the column vector of the $c_i$ and the $c^\dagger_i$, and $D$ is the matrix of the relation $\Psi = D \gamma$: see [Occupations of the quasiparticles](gaussian-states.md#occupations-of-the-quasiparticles).
- $N$ is the real antisymmetric matrix of the evolution with a quadratic Hamiltonian, $dM/dt = [N, M]$: see [Equation for the Majorana operators](time-evolution.md#equation-for-the-majorana-operators).
- $\gamma_I$ is the ordered product of the $\gamma_m$ with $m$ in the set $I$, and $M_I$ is the block of $M$ with these rows and columns: see [Overlap](gaussian-states.md#overlap).
- $\rho$ is a Gaussian state, defined by the matrix $W$ and normalized by $Z(W)$, and $d_q$ are its modes, with the eigenvalues $\pm z_q$ and the eigenvectors $w_q$ of $W$: see [Gaussian states](gaussian-states.md#gaussian-states).

## Entanglement entropy

For the block of the first $\ell$ sites the entropy is

$$
S_\ell = -\sum_{q=1}^{\ell} \left[ p_q \ln p_q + (1 - p_q) \ln (1 - p_q) \right],
\qquad
p_q = \frac{1 + \lambda_q}{2} ,
$$

where $\pm\lambda_q$ are the eigenvalues of $i$ times the covariance matrix of the $2\ell$ Majorana operators of the block.

Here the covariance matrix is the matrix $M$ [defined with the Gaussian states](gaussian-states.md#covariance-matrix), restricted to the Majorana operators $\gamma_0, \dots, \gamma_{2\ell-1}$ of the block. We call $M_\ell$ and $\Gamma_\ell = i M_\ell$ the restrictions of $M$ and $\Gamma$. The formula holds for every Gaussian state of the chain, pure or mixed. For a pure state $S_\ell$ is the entanglement entropy between the block and the rest of the chain, and it vanishes for $\ell = L$. For a mixed state it is the entropy of the block, which is not a measure of entanglement.

### Reduced density matrix

The operators of the spins of the block are functions of the $c_i$ and $c^\dagger_i$ with $i < \ell$, and vice versa, since the string of a site of the block lies in the block. The $4^\ell$ products $\gamma_{m_1} \cdots \gamma_{m_r}$ with $m_1 < \dots < m_r < 2\ell$ are, up to phases, the $4^\ell$ products of Pauli matrices of the block, hence a basis of its operators: the reduced density matrix $\rho_\ell$ of the block is determined by the averages of these products. By [Wick's theorem](correlations.md#wicks-theorem) they are functions of $\Gamma_\ell$ only. Therefore a Gaussian state of the block with the matrix $\Gamma_\ell$ is $\rho_\ell$. We now construct it.

The matrix $\Gamma_\ell$ is Hermitian and imaginary, as the matrices $W$ of the [Gaussian states](gaussian-states.md#gaussian-states). Its eigenvalues are $\pm\lambda_q$ with $\lambda_q \ge 0$ and $q = 1, \dots, \ell$, and we choose the eigenvectors $w_q$, with the eigenvalues $-\lambda_q$, and define the modes $d_q = \sum_{m < 2\ell} w_{q,m} \gamma_m / \sqrt{2}$ as we did there. In the state of the chain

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

For a block of $\ell$ neighboring sites that starts at the site $i_0 > 0$, the spin operators of the block are not functions of the fermions of the block: $\sigma^x_i = a_i K_i$ contains the string $K_{i_0}$ of the sites on the left. They are functions of the operators $\tilde{c}_i = K_{i_0} c_i$, which are the Jordan-Wigner fermions of the block alone. Since $K_{i_0}^2 = 1$ and $K_{i_0}$ commutes with the $c_i$ of the block, a product of an even number of $\tilde{c}_i$ and $\tilde{c}^\dagger_i$ is equal to the same product of the $c_i$ and $c^\dagger_i$. A product of an odd number of them is $K_{i_0}$ times the product of the $c_i$ and $c^\dagger_i$. Its average vanishes, because $K_{i_0}$ is a product of the $2 i_0$ Majorana operators of the sites on the left, and so does the average of the product without $K_{i_0}$. All the averages of the spin operators of the block are therefore those of a Gaussian state of the fermions $\tilde{c}_i$, whose covariance matrix is $M$ restricted to the Majorana operators of the block: the entropy is given by the same formula with this restriction. `entropy_vn(state.ptrace(sites))` computes it for any block, and `entropy_profile` for all the blocks with $i_0 = 0$.

The argument needs a block of neighboring sites. For two blocks separated by other sites, the spin operators that act on both blocks, such as $\sigma^x_i \sigma^x_j$, contain the string of the sites in between, which is not a function of the fermions of the two blocks. The formula with $M$ restricted to the two blocks gives then the entropy of these fermionic modes, which differs in general from the entropy of the spins. For the order 2 the entropy of the spins [has a formula too](#renyi-entropy-of-separate-blocks-of-spins).

## Entanglement spectrum and Rényi entropies

In this section $\rho$ is any Gaussian state of $L$ sites with the covariance matrix $M$: the state of the whole chain, or the reduced state of some of its sites, for which $M$ is the restriction $M_\ell$ or $M_{\mathcal{S}}$. For sites that are not neighbors the results are those of the fermions, as above.

### Entanglement spectrum

The operator $-\ln \rho$ of a reduced state is also called the entanglement Hamiltonian, and its eigenvalues are the entanglement spectrum. For a Gaussian state it is the quadratic operator in the exponent, up to a constant: with the modes $d_q$ of the [Gaussian states](gaussian-states.md#gaussian-states),

$$
-\ln \rho = \frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n + \ln Z(W)
= \sum_q z_q \left( d^\dagger_q d_q - \tfrac{1}{2} \right) + \sum_q \ln \left( 2 \cosh \frac{z_q}{2} \right).
$$

The $2^L$ eigenvalues of $-\ln \rho$ are therefore sums of the $L$ single-particle energies $z_q \ge 0$, those of the modes that are full, plus the constant $\sum_q \ln (1 + e^{-z_q})$. `entanglement_spectrum` returns the $z_q$, which are the non-negative eigenvalues of $W$. From $\lambda_q = \tanh (z_q / 2)$,

$$
z_q = 2 \, \mathrm{artanh} \, \lambda_q
= \ln \frac{1 + \lambda_q}{1 - \lambda_q}
= \ln \frac{p_q}{1 - p_q} .
$$

For $\lambda_q = 0$ the mode is empty or full with the same probability, and $z_q = 0$. For $\lambda_q = 1$ the mode is empty with certainty, it does not contribute to the entropy, and $z_q = \infty$. An error $\delta$ on $\lambda_q$ gives an error $2 \delta / (1 - \lambda_q^2) \approx \delta / (1 - \lambda_q)$ on $z_q$, so that large values cannot be computed precisely from $M$. The library takes a mode as pure, and returns $\infty$, for $\lambda_q > 1 - 10^{-13}$: the finite values are smaller than $\ln (2 \cdot 10^{13}) \approx 30.6$. This is the level of the rounding errors of $M$.

For the thermal state of a Hamiltonian $z_k = 2 \beta \varepsilon_k$.

### Entanglement Hamiltonian

`entanglement_hamiltonian` returns the quadratic part of $-\ln \rho$ as a Hamiltonian with its matrices $A$ and $B$,

$$
\rho = \frac{e^{-H_E}}{Z} ,
\qquad
H_E = \frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n
= \sum_{ij} A_{ij} \left( c^\dagger_i c_j - c_j c^\dagger_i \right)
+ \sum_{ij} \left( B_{ij} c^\dagger_i c^\dagger_j + B^*_{ij} c_j c_i \right) .
$$

Since $z_q (d^\dagger_q d_q - \tfrac{1}{2}) = \tfrac{z_q}{2} (2 d^\dagger_q d_q - 1)$, its energies are $\varepsilon_q = z_q / 2$, and $Z = Z(W) = \prod_q 2 \cosh \varepsilon_q$. For the thermal state of $H$ it is $\beta H$. Peschel [1] derives this relation between the correlations of a block and the logarithm of its density matrix, without and with the pairing terms $B$.

The matrix $W$ is a function of the covariance matrix, $W = 2 \, \mathrm{artanh} \, \Gamma$. In the real form $M = \sum_q \lambda_q ( x_q y_q^T - y_q x_q^T )$, where the $x_q$ and $y_q$ are $2L$ real orthonormal vectors, it is

$$
W = i X , \qquad X = \sum_q z_q \left( x_q y_q^T - y_q x_q^T \right) ,
$$

and the matrices of $H_E$ are

$$
\begin{aligned}
A_{ij} &= \tfrac{1}{4} \left( X_{2i,2j+1} - X_{2i+1,2j} \right) + \tfrac{i}{4} \left( X_{2i,2j} + X_{2i+1,2j+1} \right) , \\
B_{ij} &= -\tfrac{1}{4} \left( X_{2i,2j+1} + X_{2i+1,2j} \right) + \tfrac{i}{4} \left( X_{2i,2j} - X_{2i+1,2j+1} \right) .
\end{aligned}
$$

<details markdown="1">
<summary markdown="span">Derivation of $W = i X$ and of $A$ and $B$</summary>

For each $q$ the vector $(x_q + i y_q)/\sqrt{2}$ is normalized, and $M x_q = -\lambda_q y_q$, $M y_q = \lambda_q x_q$ give

$$
\Gamma \, \frac{x_q + i y_q}{\sqrt{2}} = i \, \frac{-\lambda_q y_q + i \lambda_q x_q}{\sqrt{2}} = -\lambda_q \, \frac{x_q + i y_q}{\sqrt{2}} .
$$

These are therefore the eigenvectors $w_q$ of $\Gamma$ and of $W$, and with their complex conjugates

$$
W = \sum_q z_q \left( w^*_q w_q^T - w_q w_q^\dagger \right) = -2i \sum_q z_q \, \mathrm{Im} \, ( w_q w_q^\dagger ) = i \sum_q z_q \left( x_q y_q^T - y_q x_q^T \right) ,
$$

since $2 \, \mathrm{Im} \, (w_q w_q^\dagger) = y_q x_q^T - x_q y_q^T$.

A quadratic Hamiltonian is $\Psi^\dagger \mathcal{H} \Psi$, where the first $L$ rows of $\mathcal{H}$ hold $A$ and $B$. With $\Psi = D \gamma$ it is $\sum_{mn} \gamma_m ( D^\dagger \mathcal{H} D )_{mn} \gamma_n$, where $D^\dagger \mathcal{H} D$ is antisymmetric for the matrices $\mathcal{H}$ of this form. Hence $W = 4 D^\dagger \mathcal{H} D$, and since $D D^\dagger = 1/2$

$$
\mathcal{H} = D W D^\dagger .
$$

The rows $i$ and $L + i$ of $D$ have the elements $(1, i)/2$ and $(1, -i)/2$ in the columns $2i$ and $2i+1$, and zero in the others:

$$
\begin{aligned}
A_{ij} &= \tfrac{1}{4} \left( W_{2i,2j} - i W_{2i,2j+1} + i W_{2i+1,2j} + W_{2i+1,2j+1} \right) , \\
B_{ij} &= \tfrac{1}{4} \left( W_{2i,2j} + i W_{2i,2j+1} + i W_{2i+1,2j} - W_{2i+1,2j+1} \right) ,
\end{aligned}
$$

and $W = i X$ gives the formulas above.

</details>

### Precision of the couplings

The function $\mathrm{artanh}$ is very steep near 1. To first order an error $\delta M$ of the covariance matrix changes the element of $W$ between two modes $q$ and $q'$ by the element of $\delta M$ times $(z_q - z_{q'}) / (\lambda_q - \lambda_{q'})$, which for two equal values is $2 / (1 - \lambda_q^2) \approx e^{z_q} / 2$. Thus an error of $10^{-16}$ on $M$ gives an error of about $10^{-16} \, e^{z}$ on the couplings of the sites where the modes with the energies $z$ are. The largest error of the elements of $A$ and $B$ for a thermal state, where they are $\beta H$, follows this estimate:

| Largest $z_q$ | 5 | 10 | 15 | 20 | 25 | 30 |
|---|---|---|---|---|---|---|
| $10^{-16} \, e^{z}$ | $1 \cdot 10^{-14}$ | $2 \cdot 10^{-12}$ | $3 \cdot 10^{-10}$ | $5 \cdot 10^{-8}$ | $7 \cdot 10^{-6}$ | $1 \cdot 10^{-3}$ |
| open critical Ising chain, $L = 100$ | $1 \cdot 10^{-14}$ | $1 \cdot 10^{-12}$ | $2 \cdot 10^{-10}$ | $2 \cdot 10^{-8}$ | $9 \cdot 10^{-6}$ | $2 \cdot 10^{-3}$ |
| random complex $A$ and $B$, $L = 100$ | $2 \cdot 10^{-15}$ | $1 \cdot 10^{-13}$ | $5 \cdot 10^{-11}$ | $3 \cdot 10^{-9}$ | $6 \cdot 10^{-7}$ | $1 \cdot 10^{-4}$ |

A mode with $\lambda_q > 1 - 10^{-13}$ is taken as pure, as for the entanglement spectrum. A pure mode has infinite energy, and the library sets $z_q$ to $\ln (2 \cdot 10^{13}) \approx 30.6$ with a warning, or raises an error if all the modes are pure. The state $e^{-H_E} / Z$ is then right within $10^{-13}$, but the couplings are not, on the sites where these modes are. This is the usual case for a block of a ground state, whose $z_q$ grow fast: the calculations of Eisler and Peschel [2] use about $3 \ell / 2$ digits for a block of $\ell$ sites. The first pure mode of a critical chain appears for these sizes of the block:

| | Ising, $J = h$ | XX, $h = 0$ |
|---|---|---|
| half of an open chain | 5 | 9 |
| block in the middle of an open chain of 400 sites | 10 | 20 |

### A critical chain cut in two

The theorem of Bisognano and Wichmann gives the entanglement Hamiltonian of half of an infinite system in the ground state of a relativistic field theory: it is the integral of the density of $H$ times $2 \pi r / v$, where $r$ is the distance from the cut and $v$ the velocity of light. Giudici, Mendes-Santos, Calabrese and Dalmonte [3] test it on lattice models, also at critical points, where $v$ is the velocity of the excitations at small energy.

In the open Ising chain with $J = h = 1$ an excitation of momentum $k$ costs $2 \varepsilon(k) = 4 |\sin (k/2)|$, that is $2 |k|$ for small $k$: the velocity is $v = 2$, and the factor $2 \pi r / v$ is $\pi r$. The cut is between two sites, in the middle of a bond. The sites are then at the distances $r = \tfrac{1}{2}, \tfrac{3}{2}, \dots$ from it, and the bonds inside the block at $r = 1, 2, \dots$:

$$
H_E \simeq - \pi \sum_{j \ge 1} \left[ \left( j - \tfrac{1}{2} \right) \sigma^z_j + j \, \sigma^x_j \sigma^x_{j+1} \right] ,
$$

where the site $j = 1$ is the last one before the cut. From the matrices $A$ and $B$ the field is $A_{ii}$ and the coupling of two neighbors is $-(A_{i,i+1} + B_{i,i+1})$. For an open chain of finite length $L$ cut in the middle, field theory gives $(2 L / v) \sin (\pi r / L)$ in place of $2 \pi r / v$ [3, 4].

We compared the results with a calculation with 200 digits, for the open chain of 80 sites cut in the middle. The exact couplings are below $\pi r$ by 0.005 % for $r = 1/2$, by 0.1 % for $r = 5/2$ and by 1.4 % for $r = 19/2$, where the formula with the sine is below it by 2.3 %. The formula is not exact on a lattice: the exact $H_E$ also couples sites that are not neighbors, with elements of $A$ up to 2.0 for this chain. The couplings of the library have the errors

| $r$ | 1/2 | 1 | 3/2 | 2 | 5/2 | 3 | 7/2 |
|---|---|---|---|---|---|---|---|
| exact value | 1.5707 | 3.1411 | 4.7107 | 6.2792 | 7.8461 | 9.4112 | 10.974 |
| error | $4 \cdot 10^{-6}$ | $2 \cdot 10^{-4}$ | $4 \cdot 10^{-3}$ | $4 \cdot 10^{-2}$ | 0.2 | 0.8 | 2 |

The first two sites from the cut and the coupling to the third are right within 1 %. In a longer chain the errors are the same.

At a temperature $1 / \beta$ field theory gives $\beta \, (1 - e^{-2 \pi r / (v \beta)})$ for half of an infinite chain. It is the limit of a long block of the formula of Cardy and Tonni for an interval [4]. Near the cut it is the line $2 \pi r / v$, and far from it $\beta$, where the state of the block is the thermal state of $H$. All the $z_q$ are then smaller than about $2 \beta$ times the largest $\varepsilon_k$, 20 for $\beta = 5$, and the couplings of the whole block are right within $10^{-7}$. On the lattice they are above the formula by at most 6 %, at $r \approx 3$.

### Rényi entropies

The Rényi entropy of order $\alpha$ is

$$
S_\alpha = \frac{1}{1 - \alpha} \ln \mathrm{Tr} \, \rho^\alpha .
$$

The state is a product over the modes, $\rho = \prod_q [ p_q \, d_q d^\dagger_q + (1 - p_q) \, d^\dagger_q d_q ]$. The factors commute, and in each of them $d_q d^\dagger_q$ and $d^\dagger_q d_q$ are the projectors on the two values of the occupation. Hence $\rho^\alpha$ is the same product with $p_q^\alpha$ and $(1 - p_q)^\alpha$ in place of $p_q$ and $1 - p_q$, its trace is the product of the sums of the two, and

$$
S_\alpha = \frac{1}{1 - \alpha} \sum_q \ln \left[ p_q^\alpha + (1 - p_q)^\alpha \right].
$$

Four values of $\alpha$ are special:

- For $\alpha \to 1$, $p^\alpha = p \, [1 + (\alpha - 1) \ln p + \dots]$ gives $\ln [ p^\alpha + (1 - p)^\alpha ] = (\alpha - 1) [ p \ln p + (1 - p) \ln (1 - p) ] + \dots$, hence $S_1$ is the von Neumann entropy.
- For $\alpha \to 0$, $S_0$ is $\ln 2$ times the number of modes with $\lambda_q < 1$, the logarithm of the rank of $\rho$.
- For $\alpha = 2$, $S_2 = -\ln \mathrm{Tr} \, \rho^2$ is minus the logarithm of the [purity](gaussian-states.md#purity).
- For $\alpha \to \infty$ only the larger of the two probabilities, $p_q$, remains: $S_\infty = -\sum_q \ln p_q$ is minus the logarithm of the largest eigenvalue of $\rho$.

As it is written, the formula loses precision near $\alpha = 1$, where the logarithm and $1 - \alpha$ vanish together. We take $p_q$ out of the logarithm, with $x_q = (1 - p_q) / p_q \le 1$ and $1 + x_q = 1 / p_q$:

$$
\frac{\ln \left[ p_q^\alpha + (1 - p_q)^\alpha \right]}{1 - \alpha}
= \frac{\alpha \ln p_q + \ln (1 + x_q^\alpha)}{1 - \alpha}
= -\ln p_q + \frac{1}{1 - \alpha} \ln \frac{1 + x_q^\alpha}{1 + x_q} .
$$

The argument of the last logarithm is $1 + (x_q^\alpha - x_q) / (1 + x_q) = 1 + (1 - p_q) (x_q^{\alpha - 1} - 1)$, therefore

$$
S_\alpha = \sum_q \left\{ -\ln p_q + \frac{1}{1 - \alpha} \ln \left[ 1 + (1 - p_q) \left( e^{(\alpha - 1) \ln x_q} - 1 \right) \right] \right\} .
$$

Both terms are non-negative for every $\alpha$, since $\ln x_q \le 0$ and the sign of the logarithm is that of $1 - \alpha$: there is no cancellation. The library uses this form, with `expm1` and `log1p`, which are precise also when their results are small.

For $\alpha < 1$ the entropy is not a smooth function of $M$ at the pure modes: a mode with $1 - \lambda_q = \delta$ contributes about $(\delta / 2)^\alpha / (1 - \alpha)$, which for $\delta = 10^{-15}$ and $\alpha = 1/2$ is $4 \cdot 10^{-8}$, while the von Neumann entropy has the error $2 \cdot 10^{-14}$. For this reason the library takes $p_q = 1$ for $\alpha < 1$ if $\lambda_q > 1 - 10^{-13}$, as for the entanglement spectrum. Larger rounding errors, as those of a pure state after many calls of `evolve`, are not removed and give a small positive entropy; `sesolve` keeps a pure state pure.

### Rényi entropy of separate blocks of spins

Let the sites $\mathcal{S}$ be $n$ blocks of neighboring sites, numbered from left to right and separated by other sites. The reduced state $\rho_{\mathcal{S}}$ of their spins is not Gaussian [because of the string](#other-blocks-and-the-string), but it is a sum of a few Gaussian operators, and the traces of its integer powers can be computed [5]. For the order 2 there is a short derivation.

The $4^\ell$ products $Q$ of Pauli matrices of the $\ell$ sites of $\mathcal{S}$ are a basis of the operators, with $\mathrm{Tr} \, Q Q' = 2^\ell \delta_{QQ'}$. Therefore $\rho_{\mathcal{S}} = 2^{-\ell} \sum_Q \langle Q \rangle Q$ and

$$
\mathrm{Tr} \, \rho_{\mathcal{S}}^2 = \frac{1}{2^\ell} \sum_Q \langle Q \rangle^2 .
$$

Each $\sigma^x_i$ and $\sigma^y_i$ is, up to a phase, a Majorana operator of the site $i$ times the string $K_i$, and $\sigma^z_i = -i a_i b_i$ has no string. In the product $Q$ the matrix $\sigma^z_k$ of a site $k$ between two blocks appears once for each $\sigma^x_i$ or $\sigma^y_i$ with $i > k$. Hence, up to a phase, $Q$ is a string $\gamma_I$ of Majorana operators of $\mathcal{S}$, times $\sigma^z_k$ on all the sites between the blocks $j$ and $j + 1$ if $\gamma_I$ has an odd number of operators on their right. The average is zero if the total number is odd. If it is even, the matrices $\sigma^z_k$ on the left of the first block cancel, and between two blocks the number on the right is odd when the one on the left is. Let $o_j$ be 1 if the number of operators in the block $j$ is odd, and 0 if it is even. The sites between the blocks $j$ and $j + 1$ are then in the string if $o_1 + \dots + o_j$ is odd. We call $\mathcal{B}_o$ the set of all these sites, which depends only on $o = (o_1, \dots, o_{n-1})$. By [Wick's theorem](correlations.md#wicks-theorem)

$$
\langle Q \rangle^2 = \det M_{I \cup \mathcal{B}_o} ,
$$

where $\mathcal{B}_o$ stands for the two Majorana operators of each of its sites. For one block $\mathcal{B}_o$ is empty, and the sum of all the $\det M_I$ is $\det (1 + M)$, as for the [stabilizer entropy](#stabilizer-entropy).

For more blocks we need the sum over the sets $I$ with given $o$. Let $M_o$ be the restriction of $M$ to the sites of $\mathcal{S}$ and $\mathcal{B}_o$, let $D_o$ be the diagonal matrix with 1 on the operators of $\mathcal{S}$ and 0 on those of $\mathcal{B}_o$, and let $X$ be the diagonal matrix with $x_j = \pm 1$ on the operators of the block $j < n$, and 1 on the others. The determinant of a sum with a diagonal matrix is the sum over the sets of rows taken from the other matrix, and here the rows of $\mathcal{B}_o$ are always taken from it:

$$
\det (D_o + X M_o) = \sum_I \Big( \prod_{j < n} x_j^{|I_j|} \Big) \det M_{I \cup \mathcal{B}_o} ,
$$

where $|I_j|$ is the number of operators of $I$ in the block $j$. The sum over the signs $x_j$ with the weight $\prod_j x_j^{o_j}$ keeps only the sets with the parities $o$, and multiplies them by $2^{n-1}$. The result is

$$
\mathrm{Tr} \, \rho_{\mathcal{S}}^2 = \frac{1}{2^{\ell + n - 1}} \sum_{o} \sum_{x} \Big( \prod_{j < n} x_j^{o_j} \Big) \det (D_o + X M_o) ,
$$

with $4^{n-1}$ determinants: 4 for two blocks. The one with all $o_j = 0$ and $x_j = 1$ is the purity of the fermions, up to the factor in front.

The terms have different signs, but the sum is not small compared with them. The determinant with the signs $x$ is $2^\ell \, \mathrm{Tr} \, R \, U_x R \, U_x^\dagger$, where $U_x$ is the product of the parity operators of the blocks with $x_j = -1$, and $R$ is the partial trace of $\rho$ times the string of $\mathcal{B}_o$. This string acts only on the sites that are traced out and has the eigenvalues $\pm 1$, so that $R = R_+ - R_-$ and the partial trace of $\rho$ is $R_+ + R_-$, with $R_\pm$ positive. Hence no determinant is larger in absolute value than the first one. The sum over $x$ for $o = 0$ has only non-negative terms and contains the first one, and the sum over $x$ for any other $o$ is a sum of squares. The total is at least the first determinant: there is no cancellation between large terms.

`entropy_renyi_spin(state, sites)` computes this formula from the state of the whole chain.

## Mutual information

For two sets of sites $\mathcal{A}$ and $\mathcal{B}$ without sites in common, the mutual information is

$$
S_{\mathcal{A}} + S_{\mathcal{B}} - S_{\mathcal{A} \cup \mathcal{B}} ,
$$

where each term is the von Neumann entropy of a reduced state, and follows from the singular values of the restriction of $M$ to these sites. It is the relative entropy of $\rho_{\mathcal{A} \cup \mathcal{B}}$ and $\rho_{\mathcal{A}} \rho_{\mathcal{B}}$, hence it is not negative. If the state of the two sets together is pure, $S_{\mathcal{A} \cup \mathcal{B}} = 0$ and the mutual information is twice the entanglement entropy.

The three reduced states are also those of the spins if $\mathcal{A}$, $\mathcal{B}$ and $\mathcal{A} \cup \mathcal{B}$ are blocks of neighboring sites, that is for two adjacent blocks. In the other cases the result is the mutual information of the fermions, which differs in general from that of the spins [because of the string](#other-blocks-and-the-string).

## Relative entropy

The relative entropy of two states is

$$
S(\rho_1 \Vert \rho_2) = \mathrm{Tr} \, \rho_1 ( \ln \rho_1 - \ln \rho_2 ) .
$$

It vanishes if the two states are equal, is positive otherwise, and is not symmetric. If $\rho_1$ and $\rho_2$ are Gaussian, with the covariance matrix $\Gamma_1$ of the first and the matrix $W_2$ of the second,

$$
S(\rho_1 \Vert \rho_2) = -S(\rho_1) + \ln Z(W_2) + \frac{1}{4} \sum_{mn} (W_2)_{mn} (\Gamma_1)_{mn} ,
$$

where $S(\rho_1)$ is the von Neumann entropy. The library uses an equivalent form. Let $p_q = (1 + \lambda_q) / 2$ be the probabilities of the modes $d_q$ of $\rho_2$, and $n_q = \mathrm{Tr} \, \rho_1 d^\dagger_q d_q$ the occupations of the same modes in $\rho_1$:

$$
S(\rho_1 \Vert \rho_2) = -S(\rho_1) - \sum_q \left[ (1 - n_q) \ln p_q + n_q \ln (1 - p_q) \right] ,
\qquad
n_q = \frac{1 - x_q^T M_1 y_q}{2} ,
$$

with the vectors $x_q$ and $y_q$ [defined above](#entanglement-hamiltonian) for $M_2$.

<details markdown="1">
<summary>Derivation of the two forms</summary>

From $-\ln \rho_2 = \frac{1}{4} \sum_{mn} \gamma_m (W_2)_{mn} \gamma_n + \ln Z(W_2)$ and $\mathrm{Tr} \, \rho_1 \gamma_m \gamma_n = \delta_{mn} + (\Gamma_1)_{mn}$ we obtain the first form, since the diagonal of $W_2$ vanishes. For $\rho_1 = \rho_2$ the last term is $-\frac{1}{4} \mathrm{Tr} \, W \Gamma = -\frac{1}{2} \sum_q z_q \tanh (z_q / 2)$, because $\Gamma$ is antisymmetric, and the sum of the last two terms is the entropy: the relative entropy vanishes.

For the second form, $\rho_2 = \prod_q [ p_q \, d_q d^\dagger_q + (1 - p_q) \, d^\dagger_q d_q ]$ gives

$$
\ln \rho_2 = \sum_q \left[ \ln p_q \; d_q d^\dagger_q + \ln (1 - p_q) \; d^\dagger_q d_q \right] ,
$$

whose average in $\rho_1$ is the sum above. The occupation is $n_q = \frac{1}{2} w_q^\dagger (1 + \Gamma_1) \, w_q$ with $w_q = (x_q + i y_q) / \sqrt{2}$, and

$$
w_q^\dagger \, i M_1 \, w_q = \frac{i}{2} \left( i \, x_q^T M_1 y_q - i \, y_q^T M_1 x_q \right) = - x_q^T M_1 y_q .
$$

</details>

The second form holds also if some modes of $\rho_2$ are pure, $p_q = 1$. If such a mode is empty in $\rho_1$ too, $n_q = 0$, it does not contribute. If not, the support of $\rho_1$ is not contained in that of $\rho_2$, and the relative entropy is infinite. With rounding errors the two cases need a tolerance: the library takes a mode of $\rho_2$ as pure for $\lambda_q > 1 - 10^{-13}$, and gives an infinite result if one of these modes has $n_q > 10^{-10}$. Smaller occupations are left out, and a mode with $z_q = 50$, for example, would contribute with less than $5 \cdot 10^{-9}$. A negative result, which can only come from rounding errors, is set to zero.

Below this limit the probability $1 - p_q \approx e^{-z_q}$ has an absolute error of about $10^{-16}$, that of $M_2$, and the term $-n_q \ln (1 - p_q)$ an error of about $10^{-16} \, e^{z_q} \, n_q$. For 60 random Hamiltonians with 6 sites, each at two temperatures, the exact relative entropy follows from the energies. The median of the errors agrees with this estimate for $z_q$ from 15 to 30, and the largest is six times it.

If $\rho_2$ is the reduced state of a ground state, its $z_q$ are finite, but those above 30.6 cannot be told from infinity in double precision. If one of these modes is not empty in $\rho_1$ the result is infinite, while the exact value can be small. For the first $\ell$ sites of open Ising chains with $L = 24$, $J = 1$ and the fields $h = 1$ in $\rho_1$ and $h'$ in $\rho_2$, a calculation with 80 digits gives

| $h'$, $\ell$ | largest $z_q$ of $\rho_2$ | exact value | library | lower bound |
|---|---|---|---|---|
| 1.01, 5 | 29.0 | 0.0010497 | 0.0010497 | |
| 1.01, 6 | 36.5 | 0.0015709 | $\infty$ | 0.0015629 |
| 1.1, 6 | 37.2 | 0.13371 | $\infty$ | 0.13288 |
| 1.1, 12 | 98.6 | 0.66727 | $\infty$ | 0.60109 |

The lower bound is the same sum with $z_q = 30.6$ for these modes, since each term grows with $z_q$ if $n_q > 1 / (1 + e^{z_q})$. If $\rho_2$ has both pure and mixed modes, a warning gives this value. To compare such blocks use the [fidelity](#fidelity), in which no term diverges.

With $\rho_2 = \rho_{\mathcal{A}} \rho_{\mathcal{B}}$, whose covariance matrix has the blocks $M_{\mathcal{A}}$ and $M_{\mathcal{B}}$, the relative entropy of $\rho_{\mathcal{A} \cup \mathcal{B}}$ is the [mutual information](#mutual-information).

## Fidelity

The fidelity of two states is

$$
f = \mathrm{Tr} \sqrt{ \sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1} } .
$$

It is 1 if the two states are equal, 0 if they are orthogonal, and $|\langle \psi_1 | \psi_2 \rangle|$ if they are pure. Some authors call fidelity the square of this quantity. For two Gaussian states with the covariance matrices $M_1$ and $M_2$

$$
f = \left[ \det \frac{1 - M_1 M_2}{2} \; \prod_{j=1}^{2L} (1 + \sigma_j) \right]^{1/4} ,
$$

where the $\sigma_j$ are the singular values of the $2L \times 2L$ matrix

$$
\mathcal{N} = \sqrt{1 + M_2^2} \; \left( 1 - M_1 M_2 \right)^{-1} \sqrt{1 + M_1^2} .
$$

They are between 0 and 1. If $1 - M_1 M_2$ is singular, $f = 0$. The matrix $1 + M^2 = 1 - \Gamma^2$ has the eigenvalues $1 - \lambda_q^2$: it is positive, and it vanishes for a pure state.

### Product of Gaussian states

We take first two states with finite matrices $W_1$ and $W_2$.

<details markdown="1">
<summary markdown="span">Proof that $e^{-X} \gamma_m \, e^{X} = \sum_n ( e^{W} )_{mn} \gamma_n$ for the exponent $X = \frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n$ of a state</summary>

Let $X = \frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n$ be the exponent of a state. From $\{\gamma_m, \gamma_n\} = 2 \delta_{mn}$ we have $[\gamma_a \gamma_b, \gamma_m] = 2 \delta_{bm} \gamma_a - 2 \delta_{am} \gamma_b$, and since $W$ is antisymmetric

$$
[X, \gamma_m] = \frac{1}{2} \sum_a W_{am} \gamma_a - \frac{1}{2} \sum_b W_{mb} \gamma_b = - \sum_b W_{mb} \gamma_b ,
\qquad
e^{-X} \gamma_m \, e^{X} = \sum_n \left( e^{W} \right)_{mn} \gamma_n .
$$

The second equality is the solution of the linear differential equation that $e^{-sX} \gamma_m \, e^{sX}$ satisfies as a function of $s$, by the first one.

</details>

We apply it three times to the operator $\sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1}$, which is a positive number times $e^{-X_1/2} e^{-X_2} e^{-X_1/2}$:

$$
\sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1} \; \gamma_m \left( \sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1} \right)^{-1}
= \sum_n \left( e^{W_1/2} e^{W_2} e^{W_1/2} \right)_{mn} \gamma_n .
$$

The matrix on the right is Hermitian and positive, hence it is $e^{W'}$ with $W'$ Hermitian. Since $W_1$ and $W_2$ are imaginary, its complex conjugate is $e^{-W_1/2} e^{-W_2} e^{-W_1/2}$, which is its inverse: $W'^* = -W'$, and $W'$ is antisymmetric, as the matrices that define the Gaussian states. Let $\rho'$ be the Gaussian state defined by $W'$. The operator $\rho'^{-1} \sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1}$ commutes with all the $\gamma_m$, whose products are a basis of the operators, hence it is a number. The trace gives its value:

$$
\sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1} = \rho' \; \mathrm{Tr} \, \rho_1 \rho_2 .
$$

### Trace of the square root

Let $\lambda'_q = \tanh (z'_q / 2)$ and $p'_q = (1 + \lambda'_q)/2$ be the values of $\rho'$. As for the Rényi entropies, $\mathrm{Tr} \sqrt{\rho'} = \prod_q ( \sqrt{p'_q} + \sqrt{1 - p'_q} )$, and the square of each factor is $1 + 2 \sqrt{p'_q (1 - p'_q)} = 1 + \sqrt{1 - \lambda'^2_q}$. Therefore

$$
f^2 = \mathrm{Tr} \, \rho_1 \rho_2 \; \prod_{q=1}^{L} \left( 1 + \sigma_q \right) ,
\qquad
\sigma_q = \sqrt{1 - \lambda'^2_q} = \frac{1}{\cosh (z'_q / 2)} .
$$

<details markdown="1">
<summary>Derivation of the singular values from the two covariance matrices</summary>

We now find the $\sigma_q$ from $M_1$ and $M_2$. The matrix $\mathcal{T} = e^{W_2/2} e^{W_1/2}$ satisfies $\mathcal{T}^\dagger \mathcal{T} = e^{W'}$, so that $\mathcal{T} = \mathcal{V} e^{W'/2}$ with $\mathcal{V}$ unitary, and $(\mathcal{T}^\dagger)^{-1} = \mathcal{V} e^{-W'/2}$. Since $W_1$ and $W_2$ are imaginary, $\mathcal{T}^* = e^{-W_2/2} e^{-W_1/2} = (\mathcal{T}^\dagger)^{-1}$. The sum is

$$
\frac{\mathcal{T} + \mathcal{T}^*}{2} = \mathcal{V} \cosh \frac{W'}{2} ,
$$

whose singular values are the $\cosh (z'_q / 2) = 1 / \sigma_q$, each of them twice, because the eigenvalues of $W'$ are $\pm z'_q$. On the other hand $\tanh (W_i / 2) = \Gamma_i$ gives

$$
e^{\pm W_i/2} = \cosh \frac{W_i}{2} \, (1 \pm \Gamma_i) = (1 \pm \Gamma_i) \cosh \frac{W_i}{2} ,
\qquad
\cosh \frac{W_i}{2} = \frac{1}{\sqrt{1 - \Gamma_i^2}} = \frac{1}{\sqrt{1 + M_i^2}} ,
$$

$$
\begin{aligned}
\frac{\mathcal{T} + \mathcal{T}^*}{2}
&= \frac{1}{2} \cosh \frac{W_2}{2} \, \left[ (1 + \Gamma_2)(1 + \Gamma_1) + (1 - \Gamma_2)(1 - \Gamma_1) \right] \cosh \frac{W_1}{2} \\
&= \frac{1}{\sqrt{1 + M_2^2}} \, \left( 1 - M_2 M_1 \right) \frac{1}{\sqrt{1 + M_1^2}} ,
\end{aligned}
$$

since $\Gamma_2 \Gamma_1 = -M_2 M_1$. The inverse of the transpose of this matrix is $\mathcal{N}$, because $(M_2 M_1)^T = M_1 M_2$ and $1 + M_i^2$ is symmetric: the singular values of $\mathcal{N}$ are the $\sigma_q$, each of them twice. With the [overlap](gaussian-states.md#overlap) $\mathrm{Tr} \, \rho_1 \rho_2 = \sqrt{\det [(1 - M_1 M_2)/2]}$ and $\prod_q (1 + \sigma_q) = \prod_j (1 + \sigma_j)^{1/2}$, where $j$ counts the $2L$ singular values, the expression of $f^2$ is the square of the formula above.

</details>

The exchange of the two states transforms $\mathcal{N}$ into its transpose and does not change the determinant: the formula is symmetric.

### Pure and orthogonal states

Both sides of the formula are continuous functions of the two states as long as $1 - M_1 M_2$ is invertible, hence it holds also for the limits in which some of the $\lambda_q$ are 1. If $\rho_1$ or $\rho_2$ is pure, $\mathcal{N} = 0$ and

$$
f = \sqrt{ \mathrm{Tr} \, \rho_1 \rho_2 } .
$$

If $1 - M_1 M_2$ is singular, the overlap vanishes. Then $\sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1}$ is a positive operator with trace zero, that is zero, and $f = 0$.

### Precision

The factor $1 + \sigma_q$ needs $\sqrt{1 - \lambda'^2_q}$, which keeps only half of the digits of $\lambda'_q$ when the mode is almost pure. The matrix $\mathcal{N}$ holds the $\sigma_q$ directly, and its two square roots are both small for a mode that is almost pure in both states: the fidelity of a state with itself is 1 within the rounding errors.

The loss remains if a mode is pure in one state and mixed in the other. There an error $\delta$ on $M$ changes the exact fidelity by an amount of order $\sqrt{\delta}$, about $10^{-8}$, and no formula can avoid it. The library removes it for the modes that are pure up to the rounding errors, $\lambda_q > 1 - 10^{-13}$ as for the Rényi entropies, by taking $\lambda_q = 1$ in $\sqrt{1 + M^2}$, so that $\mathcal{N} = 0$ for a pure state. For the same reason two orthogonal states can give a fidelity of about $10^{-8}$ instead of zero. In a cold thermal state the $\lambda_q$ of some modes that are not pure are above $1 - 10^{-13}$, and the relative error of $f$ can reach the order of $10^{-5}$.

## Quantum Fisher information

Let $\rho(\theta)$ be a family of states, with the eigenvalues $p_i$ and the eigenvectors $|i\rangle$. In this section $\partial$ is the derivative with respect to $\theta$. The quantum Fisher information is

$$
F_Q = 2 \sum_{ij} \frac{\left| \langle i | \, \partial \rho \, | j \rangle \right|^2}{p_i + p_j} ,
$$

where the sum is over the pairs with $p_i + p_j > 0$. The variance of an estimate of $\theta$ without bias, from $n$ independent measurements, is at least $1 / (n F_Q)$, whatever is measured [5, 9]. For Gaussian states

$$
F_Q = \frac{1}{2} \sum_{ab} \frac{\left| \langle a | \, \partial \Gamma \, | b \rangle \right|^2}{1 - g_a g_b} ,
\qquad
\Gamma \, | a \rangle = g_a \, | a \rangle ,
$$

where the sum is over the pairs of the $2L$ eigenvectors of $\Gamma = i M$ with $g_a g_b \neq 1$. Banchi, Giorda and Zanardi [7] give this formula for the distance of two close Gaussian states, with a metric that is $2F_Q$ in their eq. 2. Carollo, Spagnolo and Valenti [6] derive the operator $\mathcal{L}$ with $\partial \rho = (\rho \mathcal{L} + \mathcal{L} \rho) / 2$, for which $F_Q = \mathrm{Tr} \, \rho \mathcal{L}^2$. The derivation below starts from the definition instead, and uses only the modes of $\rho$, so that it holds also for pure states.

`quantum_fisher_information` computes $F_Q$ at $\theta = 0$ for three families, defined by a quadratic Hamiltonian $H_1$ that multiplies $\theta$. The derivative of $\Gamma$ is known exactly, and it is not computed from the difference of two states.

### A state and a generator

The first family is $\rho(\theta) = e^{-i H_1 \theta} \rho \, e^{i H_1 \theta}$. The state evolves as with the Hamiltonian $H_1$ in the time $\theta$. With the real antisymmetric matrix $N$ of $H_1$, [defined with the time evolution](time-evolution.md#equation-for-the-majorana-operators), $\partial \Gamma = [N, \Gamma]$ and

$$
F_Q = \frac{1}{2} \sum_{ab} \left| \langle a | N | b \rangle \right|^2 \, \frac{(g_a - g_b)^2}{1 - g_a g_b} .
$$

For $g_a \ge g_b$ we have $1 - g_a g_b - (g_a - g_b) = (1 - g_a)(1 + g_b) \ge 0$. The fraction is then at most $|g_a - g_b| \le 2$, and pure modes give no loss of precision. For a pure state $F_Q = 4 ( \langle H_1^2 \rangle - \langle H_1 \rangle^2 )$.

<details markdown="1">
<summary>Derivation of the formula with the derivative of the covariance matrix, and of this one</summary>

Let $d_q$ be the modes of $\rho$, with $w_q$ and $w^*_q$ the eigenvectors of $\Gamma$ with the eigenvalues $-\lambda_q$ and $\lambda_q$. Each mode is empty with the probability $p_q = (1 + \lambda_q) / 2$, and the $|i\rangle$ are the states with definite occupations. We choose the eigenvectors with the same eigenvalue $g$ such that $\partial \Gamma$ is diagonal among them.

**The two parts of the derivative.** Let $N$ be the matrix with $\langle a | N | b \rangle = \langle a | \partial \Gamma | b \rangle / (g_b - g_a)$ if $g_a \neq g_b$, and zero otherwise. It is real and antisymmetric, as $\partial M$, and

$$
\partial \Gamma = [N, \Gamma] + \sum_q \partial \lambda_q \left( w^*_q w_q^T - w_q w_q^\dagger \right) .
$$

The state is a function of $\Gamma$ alone. The first part of $\partial \Gamma$ is the evolution with the Hamiltonian $\mathcal{G} = \frac{i}{4} \sum_{mn} \gamma_m N_{mn} \gamma_n$, and the second changes the probabilities of the modes:

$$
\partial \rho = -i \, [\mathcal{G}, \rho] + \sum_q \partial \lambda_q \, \frac{\partial \rho}{\partial \lambda_q} .
$$

The matrix of the second term is diagonal on the states $|i\rangle$. The first has the elements $-i \langle i | \mathcal{G} | j \rangle (p_j - p_i)$, which vanish on the diagonal. There are no products of the two in $F_Q$.

**Probabilities.** The second term gives $\sum_i (\partial p_i)^2 / p_i$, the Fisher information of the occupations. They are independent, and each mode gives

$$
\frac{(\partial p_q)^2}{p_q} + \frac{(\partial p_q)^2}{1 - p_q} = \frac{(\partial \lambda_q)^2}{1 - \lambda_q^2} .
$$

These are the terms $a = b$ of the formula, the same for $w_q$ and $w^*_q$. The element of $\partial \Gamma$ between $w_q$ and $w^*_q$ is zero, because $\partial \Gamma$ is antisymmetric.

**Rotation of the modes.** For every eigenvector let $\gamma_a = \langle a | \gamma \rangle / \sqrt{2} = \sum_m a^*_m \gamma_m / \sqrt{2}$. It is $d_q$ for $|a\rangle = w^*_q$ and $d^\dagger_q$ for $|a\rangle = w_q$. Then

$$
\mathcal{G} = \frac{i}{2} \sum_{ab} \langle a | N | b \rangle \, \gamma^\dagger_a \gamma_b .
$$

For two modes $q \neq r$, the operator $d^\dagger_q d_r$ comes from the pair $(a, b) = (w^*_q, w^*_r)$ and from $(w_r, w_q)$. The two terms are equal, since $N$ is antisymmetric and the $\gamma_a$ anticommute: its coefficient has the modulus $|\langle a | N | b \rangle|$. In the same way $d^\dagger_q d^\dagger_r$ comes from $(w^*_q, w_r)$ and $(w^*_r, w_q)$.

The operator $d^\dagger_q d_r$ connects the states where only $r$ is full to those where only $q$ is. Without the factors of the other modes, whose sum is 1, their probabilities are $p_q (1 - p_r)$ and $(1 - p_q) p_r$, and

$$
\frac{(p_i - p_j)^2}{p_i + p_j} = \frac{(p_q - p_r)^2}{p_q + p_r - 2 p_q p_r} = \frac{1}{2} \, \frac{(\lambda_q - \lambda_r)^2}{1 - \lambda_q \lambda_r} .
$$

For $d^\dagger_q d^\dagger_r$ the probabilities are $p_q p_r$ and $(1 - p_q)(1 - p_r)$, and the result is the same with $-\lambda_r$ in place of $\lambda_r$. In both cases it is $(g_a - g_b)^2 / [2 (1 - g_a g_b)]$. In $F_Q$ it has the factor $2 \cdot 2 \, |\langle a | N | b \rangle|^2$, where one 2 is for the exchange of $i$ and $j$. In the sum over $a$ and $b$ the same term appears four times: for $d^\dagger_q d_r$ the pairs are $(w^*_q, w^*_r)$, $(w_r, w_q)$ and their exchanges. The factor $\tfrac{1}{2}$ of the formula takes this into account. With $(g_a - g_b)^2 |\langle a | N | b \rangle|^2 = |\langle a | \partial \Gamma | b \rangle|^2$ we have the formula for any derivative. If $\mathcal{G} = H_1$ is the generator of the family there is no change of the probabilities, and it is the second formula.

**Pure modes.** If $g_a g_b = 1$ the two modes are pure. The two states have $p_i = p_j = 0$ and are not in the sum of the definition. For a pure state only one $p_i$ is not zero, and the definition gives $4 \sum_{i \neq 0} |\langle i | \mathcal{G} | 0 \rangle|^2 = 4 ( \langle \mathcal{G}^2 \rangle - \langle \mathcal{G} \rangle^2 )$.

</details>

### Thermal states

The second family is $\rho(\theta) = e^{-\beta (H + \theta H_1)} / Z$, with $\beta$ finite. Let $\mathcal{H}$ and $\mathcal{H}_1$ be the Bogoliubov-de Gennes matrices of $H$ and $H_1$, and $w_a$ the $2L$ eigenvectors of $\mathcal{H}$, with the eigenvalues $e_a$, which are the $\varepsilon_k$ and the $-\varepsilon_k$. Then

$$
F_Q = \frac{1}{2} \sum_{ab} \left| w_a^\dagger \mathcal{H}_1 w_b \right|^2
\left[ \frac{\tanh \beta (e_a - e_b)}{e_a - e_b} \right]^2
\frac{\cosh \beta (e_a - e_b)}{\cosh \beta e_a \, \cosh \beta e_b} ,
$$

where the square bracket is $\beta$ for $e_a = e_b$. All the terms are positive, and no term is the difference of two close numbers. The library computes the last fraction from the exponentials of $-2 \beta \varepsilon_k$, which cannot overflow.

<details markdown="1">
<summary>Derivation of the formula for the thermal states</summary>

In the [thermal state](gaussian-states.md#thermal-occupations-and-zero-temperature) the vectors $\sqrt{2} D^\dagger w_a$ are the eigenvectors $|a\rangle$ of $\Gamma$, with the eigenvalues $g_a = \tanh \beta e_a$. Since $\sqrt{2} D$ is unitary, $\Gamma$ is the function $\tanh \beta \mathcal{H}$ in another basis, and its derivative has the elements

$$
\langle a | \, \partial \Gamma \, | b \rangle = w_a^\dagger \mathcal{H}_1 w_b \; \frac{g_a - g_b}{e_a - e_b} .
$$

For a power $\mathcal{H}^n$ the derivative is $\sum_{m=0}^{n-1} \mathcal{H}^m \mathcal{H}_1 \mathcal{H}^{n-1-m}$, whose elements have the factor $\sum_m e_a^m e_b^{n-1-m} = (e_a^n - e_b^n) / (e_a - e_b)$. The same holds for every function of $\mathcal{H}$ that is a limit of polynomials. For $e_a = e_b$ the ratio is the derivative of the function.

The formula of $F_Q$ needs $(g_a - g_b)^2 / (1 - g_a g_b)$. From $\tanh x - \tanh y = \tanh (x - y) \, (1 - \tanh x \tanh y)$ it is

$$
\frac{(g_a - g_b)^2}{1 - g_a g_b} = \tanh^2 \beta (e_a - e_b) \; (1 - g_a g_b) ,
\qquad
1 - g_a g_b = \frac{\cosh \beta (e_a - e_b)}{\cosh \beta e_a \, \cosh \beta e_b} .
$$

</details>

The parameter can also be $\beta$ itself: $e^{-(\beta + d) H}$ is $e^{-\beta (H + \theta H)}$ with $\theta = d / \beta$, so that $H_1 = H$ and the result is divided by $\beta^2$. Only the terms with $a = b$ are not zero, and

$$
\frac{F_Q}{\beta^2} = \sum_k \frac{\varepsilon_k^2}{\cosh^2 \beta \varepsilon_k} = \langle H^2 \rangle - \langle H \rangle^2 .
$$

### Ground states

The third family is the ground state of $H + \theta H_1$. For $\beta \to \infty$ the factor $1 - g_a g_b$ is 2 if $e_a$ and $e_b$ have opposite signs, and 0 if they have the same. Let $w_k$ be the eigenvector with the eigenvalue $\varepsilon_k$ and $\bar{w}_k$ its partner, with the eigenvalue $-\varepsilon_k$. Then

$$
F_Q = 2 \sum_{kq} \frac{\left| w_k^\dagger \mathcal{H}_1 \bar{w}_q \right|^2}{(\varepsilon_k + \varepsilon_q)^2} .
$$

It is the formula $4 \sum_n |\langle n | H_1 | 0 \rangle|^2 / (E_n - E_0)^2$ of perturbation theory, where the states $|n\rangle$ have two excitations, with the energy $2 (\varepsilon_k + \varepsilon_q)$. The elements $w_k^\dagger \mathcal{H}_1 \bar{w}_q$ are antisymmetric in $k$ and $q$, and those with $k = q$ vanish.

In a periodic spin chain this is the Hamiltonian of the parity of the ground state, and $\theta$ does not change the parity. If the vacuum has the other parity, the ground state holds the excitation of lowest energy, which we call $k = 0$. It is the [vacuum with $w_0$ and $\bar{w}_0$ exchanged](gaussian-states.md#bogoliubov-vacuum). The formula is the same with this exchange and with $-\varepsilon_0$ in place of $\varepsilon_0$. The sums $\varepsilon_q - \varepsilon_0$ are not negative.

### Ground states that are not unique

If a sum $\varepsilon_k + \varepsilon_q$ vanishes the lowest level is degenerate, and the formula holds for each of its states without these terms, if $H_1$ does not mix it with the others.

- **One mode of zero energy.** The two lowest states, with this mode empty and full, have opposite parity, and $H_1$ does not mix them. The library computes both values. In an open Ising chain with $h < J$ the mode is at the edges, its energy decreases as $(h/J)^L$, and the two values become equal as fast: for $h = 0.3 J$ and the field as $H_1$ their relative difference is $8 \cdot 10^{-6}$ for $L = 16$ and $1 \cdot 10^{-12}$ for $L = 30$. If they are equal within $10^{-6}$, this is the result. If not, a warning gives both, and the result is that of `GaussianState.ground(H)`. For $\theta \neq 0$ the ground state can be the other one.
- **One mode of zero energy in a sector of a periodic chain.** The parity decides if the mode is empty or full. Any other state of the same parity has at least one excitation of positive energy: the lowest state is unique.
- **More states with the same parity.** They come from two or more modes of zero energy, or from a sector with a vacuum of the other parity, where the lowest excitation can be in several modes, as $k$ and $-k$. The library gives a result if two conditions hold: a small multiple of $H_1$ moves the energies of these modes together, and the value is the same for all the states. This is the case of a uniform periodic chain without modes of zero energy, of two chains that are not coupled, and of modes on which $H_1$ does not act. Otherwise there is an error. The ground states for $\theta > 0$ and $\theta < 0$ can then tend to different states, or $H_1$ chooses a state of the level only at a higher order.

The conditions are on the energies of the modes, which $H_1$ can split also when it does not split the states of one parity. Some cases that have a finite value are therefore refused.

To see if the value is the same for all the states, a few of them are enough, if they are chosen at random. With $\Gamma_0$ the block of $\Gamma$ for the $n$ modes of zero energy, $F_Q$ is a constant plus a linear function of $\Gamma_0$, since only the projectors $(1 \pm \Gamma_0) / 2$ appear in it. The states with $\Gamma_0$ and $-\Gamma_0$ have the same value only if the linear function vanishes for this $\Gamma_0$. If it vanishes for a random state, it does for all those of the same parity, which the rotations of the $2n$ Majorana operators transform into each other. For $n \ge 3$ it is then zero, because the matrices $\Gamma_0$ of one parity generate all the imaginary antisymmetric matrices. For $n = 2$ they generate only half of them, those equal to their dual for one parity, and to minus their dual for the other. The library therefore compares $\Gamma_0$ and $-\Gamma_0$ for a state of each parity, and in a sector only the pair with a state of its parity. For an excitation in one of several modes, with the normalized amplitudes $u$, the value is a constant plus a quadratic form in $u$, and the library compares the states of a random orthonormal basis.

An energy is taken as zero below $2L$ times the machine precision times the largest one, as for the [zero modes](gaussian-states.md#thermal-occupations-and-zero-temperature) of a thermal state. In a long chain with modes at the edges the result can jump at the length where their energies fall below this value: the terms between these modes are then no longer in the sum.

### Fidelity of close states

In the three families the rank of $\rho$ does not change, and the fidelity $f$ of two states at the distance $d$ is [8]

$$
f^2 = 1 - \frac{F_Q}{4} \, d^2 + O(d^3) .
$$

Where the rank changes, as when a pure state begins to lose fermions, $F_Q$ is not continuous and the two quantities can differ [8].

### Ground state of the Ising chain against the field

In the periodic chain with $J = 1$ and $L$ even the ground state of the even sector is a product over the pairs of momenta $k$ and $-k$, with $k = (2n + 1) \pi / L$ between 0 and $\pi$. Each pair is a system with two levels, the empty and the doubly occupied one, whose ground state points in the direction with the angle $\theta_k$, where $\tan \theta_k = \sin k / (h - \cos k)$. A rotation by the angle $\theta_k$ has the generator $\sigma^y / 2$, whose variance is $1/4$: the pair contributes $(\partial \theta_k)^2$, and

$$
F_Q = \sum_{0 < k < \pi} \left( \frac{\partial \theta_k}{\partial h} \right)^2 = \sum_{0 < k < \pi} \frac{\sin^2 k}{(1 + h^2 - 2 h \cos k)^2} .
$$

At the critical field the terms are $\frac{1}{4} \cot^2 (k/2)$, and $F_Q = L (L - 1) / 8$. Elsewhere, for $L \to \infty$ the sum becomes an integral, and

$$
\frac{F_Q}{L} = \frac{1}{4 (1 - h^2)} \quad \text{for } 0 \le h < 1 ,
\qquad
\frac{F_Q}{L} = \frac{1}{4 h^2 (h^2 - 1)} \quad \text{for } h > 1 .
$$

Zanardi, Giorda and Cozzini [9] find the first of these results for the XY chain, with a metric that is $F_Q / 4$. At the critical field the relative error of the library is below $10^{-14}$ for $L = 50$, 200, 400 and 800.

### Rotation of the spins around x

The generator $\frac{1}{2} \sum_i \sigma^x_i$ is not quadratic in the fermions, and the function does not accept it. For a pure state with a definite parity $\langle \sigma^x_i \rangle = 0$, and the variance follows from the correlations:

$$
F_Q = \sum_{ij} \langle \sigma^x_i \sigma^x_j \rangle ,
$$

which is `correlators.xx(state).sum()`. If the state is a product of groups of at most $m$ spins, or a mixture of such states, $F_Q \le m L$ for this generator [10]. A larger value then proves that at least $m + 1$ spins are entangled. In the ground state of the open critical Ising chain $F_Q / L$ is 13.2, 22.1 and 37.1 for $L = 50$, 100 and 200.

## Stabilizer entropy

The Clifford gates transform the products of Pauli matrices into each other, up to a phase. The stabilizer states are the pure states that these gates prepare from a product state along $z$. The stabilizer entropy tells how far a pure state is from them, a property also called magic or nonstabilizerness [11].

The $4^L$ strings $\gamma_I$ of Majorana operators are, up to phases, the $4^L$ products of Pauli matrices of the chain, so that the quantities of this section are those of the spins. By [Wick's theorem](correlations.md#wicks-theorem) $|\langle \gamma_I \rangle|^2 = (\mathrm{Pf} \, M_I)^2 = \det M_I$, which is zero if $I$ has an odd number of indices. We give to each string the probability

$$
p_I = \frac{|\langle \gamma_I \rangle|^2}{\sum_{I'} |\langle \gamma_{I'} \rangle|^2}
= \frac{\det M_I}{\det (1 + M)} .
$$

The sum in the denominator is $2^L \, \mathrm{Tr} \, \rho^2$, as in the [proof of the overlap](gaussian-states.md#overlap) for two equal states, that is $\prod_q (1 + \lambda_q^2)$. This is $\det (1 + M)$, since the eigenvalues of $M$ are $\pm i \lambda_q$. The stabilizer entropies of order 1 and 2 are

$$
S^{\mathrm{stab}}_1 = - \sum_I p_I \ln |\langle \gamma_I \rangle|^2 ,
\qquad
S^{\mathrm{stab}}_2 = - \ln \sum_I p_I \, |\langle \gamma_I \rangle|^2 .
$$

### Pure and mixed states

For a pure state $\det (1 + M) = 2^L$ and $|\langle \gamma_I \rangle|^2 = 2^L p_I$. The two entropies are then the cases $\alpha \to 1$ and $\alpha = 2$ of

$$
S^{\mathrm{stab}}_\alpha = \frac{1}{1 - \alpha} \ln \sum_I p_I^\alpha - L \ln 2 ,
$$

the stabilizer Rényi entropy, defined in [12] and called $M_\alpha$ in [11] and [12]. Since $|\langle \gamma_I \rangle|^2 \le 1$ they are not negative. They are zero if and only if $|\langle \gamma_I \rangle| = 1$ for all the strings with $p_I \neq 0$, that is for a stabilizer state. That Clifford operations cannot increase them is proven only for $\alpha \ge 2$ [11].

For a mixed state the library uses the definitions with $|\langle \gamma_I \rangle|^2$ above. For the order 2 this is the entropy $\tilde{M}_2$ that [12] defines for mixed states (eq. 7), where the [Rényi entropy](#renyi-entropies) $S_2 = -\ln \mathrm{Tr} \, \rho^2$ is already subtracted. Eq. 5 of [11] for a mixed state is another quantity: it is the last formula, whose value is $S^{\mathrm{stab}}_\alpha - S_2$, and it can be negative.

The states without magic of [12] are $2^{-L} (1 + \sum_Q \phi_Q \, Q)$ with the sum over some of the products $Q$ of Pauli matrices, and $S^{\mathrm{stab}}_\alpha = 0$ only if all the averages $\phi_Q$ in the sum are 1 or $-1$. Other mixtures of stabilizer states have a positive $S^{\mathrm{stab}}_\alpha$, although Clifford gates and random choices can prepare them: for a mixed state it is not a measure of magic. Take one spin with $\langle \sigma^z \rangle = m$ and $\langle \sigma^x \rangle = \langle \sigma^y \rangle = 0$, which is a mixture of up and down. The strings are 1 and $\sigma^z$, with the squared averages 1 and $m^2$, and

$$
S^{\mathrm{stab}}_1 = - \frac{m^2 \ln m^2}{1 + m^2} ,
\qquad
S^{\mathrm{stab}}_2 = \ln \frac{1 + m^2}{1 + m^4} .
$$

For $m = 1/2$ they are 0.277 and 0.163. They vanish for $m = \pm 1$, and for $m = 0$, where only the identity has an average.

### Blocks of sites

The reduced state of a block of neighboring sites is given by the restriction of $M$. The products of Pauli matrices of the block are, up to phases, the strings of the fermions $\tilde{c}_i$ of the block alone. [As we have seen](#other-blocks-and-the-string), for an even number of operators the string $K_{i_0}$ from the sites on the left cancels, and for an odd number the average is zero: the averages are the $\mathrm{Pf} \, M_I$, and the result is the stabilizer entropy of the spins, wherever the block is. For sites that are not neighbors the products of Pauli matrices contain the string of the sites in between, and the result, which is that of the fermions, differs in general from that of the spins.

### Sampling of the strings

The two entropies are averages over random strings with the probability $p_I$. We draw them one operator at a time, with the matrix

$$
\mathcal{K} = M \, (1 + M)^{-1} ,
$$

which is $(1 + M)/2$ for a pure state, where $M^2 = -1$. The matrix $1 + M$ is always invertible. For $m = 0, \dots, 2L - 1$, the operator $\gamma_m$ is in the string with the probability $p = \mathcal{K}_{mm}$. Then the elements with $r, c > m$ change,

$$
\mathcal{K}_{rc} \to \mathcal{K}_{rc} - \frac{\mathcal{K}_{rm} \, \mathcal{K}_{mc}}{d} ,
\qquad
d = \begin{cases} p & \text{if } m \in I , \\ p - 1 & \text{if } m \notin I . \end{cases}
$$

The probability $p_I$ of the string is the product of the $2L$ probabilities, each of them $p$ or $1 - p$.

<details markdown="1">
<summary markdown="span">Proof that the strings have the probability $p_I$</summary>

Let $D_I$ be the diagonal matrix with 1 for the indices in $I$ and 0 for the others. The rows of $D_I M + 1 - D_I$ are those of $M$ for the indices in $I$, and those of the identity for the others: its determinant is $\det M_I$. Since $1 - \mathcal{K} = (1 + M)^{-1}$,

$$
\left( D_I M + 1 - D_I \right) (1 - \mathcal{K}) = D_I \, \mathcal{K} + (1 - D_I) (1 - \mathcal{K}) ,
$$

$$
p_I = \frac{\det M_I}{\det (1 + M)} = \det \left[ D_I \, \mathcal{K} + (1 - D_I) (1 - \mathcal{K}) \right] .
$$

The rows of the last matrix are those of $\mathcal{K}$ for the indices in $I$, and those of $1 - \mathcal{K}$ for the others. The determinant is linear in each row, and the sum of the two possible rows $m$ is the row $m$ of the identity. The sum of $p_I$ over the two choices for the last index is then the determinant without the last row and the last column. We repeat it: the probability of the choices for the first $r$ indices is the determinant of the first $r$ rows and columns.

The Gaussian elimination without exchanges of rows gives all these determinants: the one of size $r$ is the product of the first $r$ pivots. A pivot is therefore the probability of the choice for one index, given those before it. The elimination of the row $m$ subtracts $\mathcal{K}_{rm} \mathcal{K}_{mc} / \mathcal{K}_{mm}$ from the elements of $\mathcal{K}$ if $m \in I$. If $m \notin I$ the row is that of $1 - \mathcal{K}$, with the elements $-\mathcal{K}_{mc}$ and the pivot $1 - \mathcal{K}_{mm}$, and the ratio is $\mathcal{K}_{rm} \mathcal{K}_{mc} / (\mathcal{K}_{mm} - 1)$. For a later row of $1 - \mathcal{K}$ all the elements out of the diagonal change sign, and so does the change: the rule for $\mathcal{K}$ is the same.

</details>

A string costs $O(L^3)$, as one elimination; in [11] each probability is computed with a determinant. The matrix $\mathcal{K}$ is not symmetric, and its rows and columns are both needed. After $n$ strings the logarithms of the $|\langle \gamma_I \rangle|^2 = p_I \det (1 + M)$ give the estimates, with $\ln \det (1 + M) = \sum_q \ln (1 + \lambda_q^2)$.

### Precision of the sampling

- **Rounding errors.** The divisor $d$ is, up to the sign, the probability of the choice: it is small only for a choice that is rare. For $L = 400$ the difference between $\ln p_I$ and the value from the determinant of $M_I$ is about $10^{-12}$ at most, for ground states, a state after a quench, thermal states from $\beta = 10^{-4}$ to $10^3$ and random states, pure and mixed.
- **Order 1.** The estimate is the average of $-\ln |\langle \gamma_I \rangle|^2$, and its error is the standard deviation divided by $\sqrt{n}$. The number of strings for a given error grows at most as $L^2$ [11].
- **Order 2.** The estimate is minus the logarithm of the average of $|\langle \gamma_I \rangle|^2$, and its error is the relative error of this average. The number of strings can grow exponentially with $L$ [11], since a few rare strings dominate the average. If the sample does not contain them, the entropy is too large and the error too small.
- **Rare strings, both orders.** If almost all the strings have the same average, as close to a stabilizer state or to the maximally mixed one, the others may not be in the sample. An entropy below about $10/n$ is not resolved, and its error can be zero or much too small, without a warning. For the thermal state of 4 sites with $J = h = 1$ and $\beta = 0.01$ the entropy of order 1 is 0.0064: with 1000 strings 55 % of the samples give 0 with the error 0, and with 10000 the estimate is within two errors in 93 % of the samples.

This is the relative error of order 2 with 1000 strings, the median of 20 samples, for an Ising chain with $J = 1$ and for one random pure state of each size, `GaussianState.random(L, rng=L)`. `stabilizer_entropy` gives a warning above 0.2.

| $L$ | ground state, $h = 2$ | ground state, $h = 1$ | thermal state, $h = 1$, $\beta = 1$ | random state |
|---|---|---|---|---|
| 10 | 0.02 | 0.04 | 0.06 | 0.10 |
| 20 | 0.03 | 0.08 | 0.12 | 0.12 |
| 40 | 0.05 | 0.20 | 0.28 | 0.18 |
| 80 | 0.10 | 0.34 | 0.45 | 0.19 |

The random state shows that an error below 0.2 is not a guarantee: for the one of 60 sites the average of 20 estimates is 0.6 above the estimate with 100000 strings.

For random pure states of $L$ sites the entropy of order 1 is on average $L \ln 2 - 0.50 \ln L - 0.78$, a fit of the authors of [11]. It is for the entropy without the identity and $P$, whose difference is of the order of $L / 2^L$. The library gives $L \ln 2 - 2.285(4)$, $2.744(6)$ and $3.087(16)$ for $L = 20$, 50 and 100, with 300, 100 and 40 states. The fit gives 2.278, 2.736 and 3.083.

## References

1. I. Peschel, *Calculation of reduced density matrices from correlation functions*, [J. Phys. A: Math. Gen. 36, L205 (2003)](https://doi.org/10.1088/0305-4470/36/14/101), [arXiv:cond-mat/0212631](https://arxiv.org/abs/cond-mat/0212631).
2. V. Eisler and I. Peschel, *Properties of the entanglement Hamiltonian for finite free-fermion chains*, [J. Stat. Mech. 104001 (2018)](https://doi.org/10.1088/1742-5468/aace2b), [arXiv:1805.00078](https://arxiv.org/abs/1805.00078).
3. G. Giudici, T. Mendes-Santos, P. Calabrese and M. Dalmonte, *Entanglement Hamiltonians of lattice models via the Bisognano-Wichmann theorem*, [Phys. Rev. B 98, 134403 (2018)](https://doi.org/10.1103/PhysRevB.98.134403), [arXiv:1807.01322](https://arxiv.org/abs/1807.01322).
4. J. Cardy and E. Tonni, *Entanglement Hamiltonians in two-dimensional conformal field theory*, [J. Stat. Mech. 123103 (2016)](https://doi.org/10.1088/1742-5468/2016/12/123103), [arXiv:1608.01283](https://arxiv.org/abs/1608.01283).
5. M. Fagotti and P. Calabrese, *Entanglement entropy of two disjoint blocks in XY chains*, [J. Stat. Mech. P04016 (2010)](https://doi.org/10.1088/1742-5468/2010/04/P04016), [arXiv:1003.1110](https://arxiv.org/abs/1003.1110).
6. A. Carollo, B. Spagnolo and D. Valenti, *Symmetric logarithmic derivative of fermionic Gaussian states*, [Entropy 20, 485 (2018)](https://doi.org/10.3390/e20070485), [arXiv:1912.12313](https://arxiv.org/abs/1912.12313).
7. L. Banchi, P. Giorda and P. Zanardi, *Quantum information-geometry of dissipative quantum phase transitions*, [Phys. Rev. E 89, 022102 (2014)](https://doi.org/10.1103/PhysRevE.89.022102), [arXiv:1305.4527](https://arxiv.org/abs/1305.4527).
8. D. Šafránek, *Discontinuities of the quantum Fisher information and the Bures metric*, [Phys. Rev. A 95, 052320 (2017)](https://doi.org/10.1103/PhysRevA.95.052320), [arXiv:1612.04581](https://arxiv.org/abs/1612.04581).
9. P. Zanardi, P. Giorda and M. Cozzini, *Information-theoretic differential geometry of quantum phase transitions*, [Phys. Rev. Lett. 99, 100603 (2007)](https://doi.org/10.1103/PhysRevLett.99.100603), [arXiv:quant-ph/0701061](https://arxiv.org/abs/quant-ph/0701061).
10. P. Hyllus et al., *Fisher information and multiparticle entanglement*, [Phys. Rev. A 85, 022321 (2012)](https://doi.org/10.1103/PhysRevA.85.022321), [arXiv:1006.4366](https://arxiv.org/abs/1006.4366).
11. M. Collura, J. De Nardis, V. Alba and G. Lami, *The non-stabilizerness of fermionic Gaussian states*, [Quantum 10, 2036 (2026)](https://doi.org/10.22331/q-2026-03-23-2036), [arXiv:2412.05367](https://arxiv.org/abs/2412.05367).
12. L. Leone, S. F. E. Oliviero and A. Hamma, *Stabilizer Rényi entropy*, [Phys. Rev. Lett. 128, 050402 (2022)](https://doi.org/10.1103/PhysRevLett.128.050402), [arXiv:2106.12587](https://arxiv.org/abs/2106.12587).
