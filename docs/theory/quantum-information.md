# Quantum information

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, and $A$ and $B$ are the matrices of a quadratic Hamiltonian $H$, with the energies $\varepsilon_k$ and the Bogoliubov-de Gennes matrix $\mathcal{H}$: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^x_i$ is a Pauli matrix of the site $i$, and $K_i = \prod_{k<i} \sigma^z_k$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in the order $a_0, b_0, a_1, b_1, \dots$, $M$ is their covariance matrix and $\Gamma = i M$: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $\Psi$ is the column vector of the $c_i$ and the $c^\dagger_i$, and $D$ is the matrix of the relation $\Psi = D \gamma$: see [Occupations of the quasiparticles](gaussian-states.md#occupations-of-the-quasiparticles).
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

The argument needs a block of neighboring sites. For two blocks separated by other sites, the spin operators that act on both blocks, such as $\sigma^x_i \sigma^x_j$, contain the string of the sites in between, which is not a function of the fermions of the two blocks. The formula with $M$ restricted to the two blocks gives then the entropy of these fermionic modes, which differs in general from the entropy of the spins.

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

## Mutual information

For two sets of sites $\mathcal{A}$ and $\mathcal{B}$ without sites in common, the mutual information is

$$
S_{\mathcal{A}} + S_{\mathcal{B}} - S_{\mathcal{A} \cup \mathcal{B}} ,
$$

where each term is the von Neumann entropy of a reduced state, and follows from the singular values of the restriction of $M$ to these sites. It is the relative entropy of $\rho_{\mathcal{A} \cup \mathcal{B}}$ and $\rho_{\mathcal{A}} \rho_{\mathcal{B}}$, hence it is not negative. If the state of the two sets together is pure, $S_{\mathcal{A} \cup \mathcal{B}} = 0$ and the mutual information is twice the entanglement entropy.

The three reduced states are also those of the spins if $\mathcal{A}$, $\mathcal{B}$ and $\mathcal{A} \cup \mathcal{B}$ are blocks of neighboring sites, that is for two adjacent blocks. In the other cases the result is the mutual information of the fermions, which differs in general from that of the spins [because of the string](#other-blocks-and-the-string).

## Logarithmic negativity

For a mixed state or for two disjoint sets of sites $\mathcal{A}$ and $\mathcal{B}$ whose union is not the whole chain, the von Neumann entropy is no longer a measure of entanglement. For fermions the standard partial transpose of a Gaussian density matrix is a combination of two Gaussian operators that do not commute, so its trace norm has no single-particle formula. The fermionic partial transpose $R_{\mathcal{B}}$, or partial time reversal [7], transforms instead every Gaussian state into a Gaussian operator.

In the expansion of the fermionic reduced state $\rho_{\mathcal{A} \cup \mathcal{B}} = 2^{-\ell} \sum_I \langle \gamma_I^\dagger \rangle \gamma_I$ over the even products of the $2\ell$ Majorana operators of $\mathcal{A} \cup \mathcal{B}$, with $\ell = |\mathcal{A}| + |\mathcal{B}|$, the map $R_{\mathcal{B}}$ multiplies each Majorana operator of $\mathcal{B}$ by $i$ while keeping the order of the factors:

$$
R_{\mathcal{B}}(\gamma_m) = \begin{cases} \gamma_m & \text{if } m \in \mathcal{A} , \\ i \, \gamma_m & \text{if } m \in \mathcal{B} . \end{cases}
$$

Let $T_{\mathcal{B}}$ be the diagonal $2\ell \times 2\ell$ matrix with $(T_{\mathcal{B}})_{mm} = 1$ on the indices of $\mathcal{A}$ and $(T_{\mathcal{B}})_{mm} = i$ on those of $\mathcal{B}$, and let $\Gamma = i M$ be the covariance matrix of $\rho_{\mathcal{A} \cup \mathcal{B}}$. Then $\rho_+ = \rho_{\mathcal{A} \cup \mathcal{B}}^{R_{\mathcal{B}}}$ and its adjoint $\rho_- = \rho_+^\dagger$ are normalized Gaussian operators with covariance matrices

$$
\Gamma_+ = T_{\mathcal{B}} \, \Gamma \, T_{\mathcal{B}} ,
\qquad
\Gamma_- = T_{\mathcal{B}}^* \, \Gamma \, T_{\mathcal{B}}^* = \Gamma_+^\dagger .
$$

The fermionic logarithmic negativity is $\mathcal{E} = \ln \Vert \rho_+ \Vert_1 = \ln \mathrm{Tr} \sqrt{\rho_+ \rho_-}$. Since $\rho_- = \rho_+^\dagger$, the operator $\rho_\times = \rho_+ \rho_- / \mathrm{Tr}(\rho_+ \rho_-)$ is a Hermitian, positive Gaussian density matrix with covariance matrix

$$
\Gamma_\times = 1 - (1 - \Gamma_-)(1 + \Gamma_+ \Gamma_-)^{-1}(1 - \Gamma_+) ,
$$

where $1 + \Gamma_+ \Gamma_- = 1 + \Gamma_+ \Gamma_+^\dagger \ge 1$ is always invertible. With $\mu_q$ the $\ell$ singular values of $M_\times = -i \Gamma_\times$ and $\lambda_q$ those of $M$,

$$
\mathcal{E} = \frac{S_{1/2}(\rho_\times) - S_2(\rho_{\mathcal{A} \cup \mathcal{B}})}{2}
= \sum_{q=1}^{\ell} \left[ \ln \left( \sqrt{\frac{1 + \mu_q}{2}} + \sqrt{\frac{1 - \mu_q}{2}} \right) + \frac{1}{2} \ln \frac{1 + \lambda_q^2}{2} \right] .
$$

<details markdown="1">
<summary markdown="span">Derivation of $\mathrm{Tr}(\rho_+ \rho_-)$ and $\Gamma_\times$</summary>

Each term $2^{-\ell} \langle \gamma_I^\dagger \rangle \gamma_I$ of the Majorana expansion of $\rho_{\mathcal{A} \cup \mathcal{B}}$ is Hermitian and orthogonal in trace to the others, and $R_{\mathcal{B}}$ multiplies it by $i^{|I \cap \mathcal{B}|}$, a phase of modulus 1. The phases cancel in $\mathrm{Tr}(\rho_+ \rho_-)$:

$$
\mathrm{Tr}(\rho_+ \rho_-) = \frac{1}{2^\ell} \sum_I |i^{|I \cap \mathcal{B}|}|^2 \, (\mathrm{Pf} \, M_I)^2 = \mathrm{Tr}(\rho_{\mathcal{A} \cup \mathcal{B}}^2) = \prod_{q=1}^{\ell} \frac{1 + \lambda_q^2}{2} .
$$

For two Gaussian operators with finite matrices $W_1$ and $W_2$, the product rule $e^{W_\times} = e^{W_1} e^{W_2}$ and $e^{W_j} = (1 + \Gamma_j)(1 - \Gamma_j)^{-1}$ give

$$
e^{W_\times} + 1 = (1 - \Gamma_1)^{-1} \left[ (1 + \Gamma_1)(1 + \Gamma_2) + (1 - \Gamma_1)(1 - \Gamma_2) \right] (1 - \Gamma_2)^{-1}
= 2 (1 - \Gamma_1)^{-1} (1 + \Gamma_1 \Gamma_2) (1 - \Gamma_2)^{-1} .
$$

Since $\Gamma_\times = (e^{W_\times} - 1)(e^{W_\times} + 1)^{-1} = 1 - 2 (e^{W_\times} + 1)^{-1}$, inverting both sides gives $\Gamma_\times = 1 - (1 - \Gamma_2)(1 + \Gamma_1 \Gamma_2)^{-1}(1 - \Gamma_1)$. Both sides are continuous in $\Gamma_1$ and $\Gamma_2$ whenever $1 + \Gamma_1 \Gamma_2$ is invertible, hence the expression holds also when some modes are pure, $\lambda_q = 1$, without dividing by $1 - \lambda_q$. Taking the trace of $\sqrt{\rho_+ \rho_-} = \sqrt{\mathrm{Tr}(\rho_{\mathcal{A} \cup \mathcal{B}}^2)} \, \sqrt{\rho_\times}$ gives the formula above.

</details>

When the state of $\mathcal{A} \cup \mathcal{B}$ is pure, $\Gamma^2 = 1$ and $S_2(\rho_{\mathcal{A} \cup \mathcal{B}}) = 0$. Writing $\Gamma$ in the Schmidt basis of $\mathcal{A}$ and $\mathcal{B}$ shows that the non-unit singular values of $M_\times$ coincide in pairs with those of $M_{\mathcal{A}}$, so that $S_{1/2}(\rho_\times) = 2 S_{1/2}(\rho_{\mathcal{A}})$ and $\mathcal{E} = S_{1/2}(\rho_{\mathcal{A}})$. For a product state $\rho_{\mathcal{A}} \otimes \rho_{\mathcal{B}}$ we have $\Gamma_{\mathcal{A}\mathcal{B}} = 0$, $\Gamma_+ = \Gamma_-$ and $\mu_q = 2 \lambda_q / (1 + \lambda_q^2)$, for which the two terms cancel and $\mathcal{E} = 0$. As for the Rényi entropies of order $\alpha < 1$, the modes of $\rho_\times$ with $\mu_q > 1 - 10^{-13}$ are taken as pure.

Note that this is the negativity of the fermions, and in general it differs from the partial-transpose negativity of the spins even when $\mathcal{A}$ and $\mathcal{B}$ are adjacent blocks of neighboring sites.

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

## Stabilizer entropy

The Clifford gates transform the products of Pauli matrices into each other, up to a phase. The stabilizer states are the pure states that these gates prepare from a product state along $z$. The stabilizer entropy tells how far a pure state is from them, a property also called magic or nonstabilizerness [5].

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

the stabilizer Rényi entropy, defined in [6] and called $M_\alpha$ in [5] and [6]. Since $|\langle \gamma_I \rangle|^2 \le 1$ they are not negative. They are zero if and only if $|\langle \gamma_I \rangle| = 1$ for all the strings with $p_I \neq 0$, that is for a stabilizer state. That Clifford operations cannot increase them is proven only for $\alpha \ge 2$ [5].

For a mixed state the library uses the definitions with $|\langle \gamma_I \rangle|^2$ above. For the order 2 this is the entropy $\tilde{M}_2$ that [6] defines for mixed states (eq. 7), where the [Rényi entropy](#renyi-entropies) $S_2 = -\ln \mathrm{Tr} \, \rho^2$ is already subtracted. Eq. 5 of [5] for a mixed state is another quantity: it is the last formula, whose value is $S^{\mathrm{stab}}_\alpha - S_2$, and it can be negative.

The states without magic of [6] are $2^{-L} (1 + \sum_Q \phi_Q \, Q)$ with the sum over some of the products $Q$ of Pauli matrices, and $S^{\mathrm{stab}}_\alpha = 0$ only if all the averages $\phi_Q$ in the sum are 1 or $-1$. Other mixtures of stabilizer states have a positive $S^{\mathrm{stab}}_\alpha$, although Clifford gates and random choices can prepare them: for a mixed state it is not a measure of magic. Take one spin with $\langle \sigma^z \rangle = m$ and $\langle \sigma^x \rangle = \langle \sigma^y \rangle = 0$, which is a mixture of up and down. The strings are 1 and $\sigma^z$, with the squared averages 1 and $m^2$, and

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

A string costs $O(L^3)$, as one elimination; in [5] each probability is computed with a determinant. The matrix $\mathcal{K}$ is not symmetric, and its rows and columns are both needed. After $n$ strings the logarithms of the $|\langle \gamma_I \rangle|^2 = p_I \det (1 + M)$ give the estimates, with $\ln \det (1 + M) = \sum_q \ln (1 + \lambda_q^2)$.

### Precision of the sampling

- **Rounding errors.** The divisor $d$ is, up to the sign, the probability of the choice: it is small only for a choice that is rare. For $L = 400$ the difference between $\ln p_I$ and the value from the determinant of $M_I$ is about $10^{-12}$ at most, for ground states, a state after a quench, thermal states from $\beta = 10^{-4}$ to $10^3$ and random states, pure and mixed.
- **Order 1.** The estimate is the average of $-\ln |\langle \gamma_I \rangle|^2$, and its error is the standard deviation divided by $\sqrt{n}$. The number of strings for a given error grows at most as $L^2$ [5].
- **Order 2.** The estimate is minus the logarithm of the average of $|\langle \gamma_I \rangle|^2$, and its error is the relative error of this average. The number of strings can grow exponentially with $L$ [5], since a few rare strings dominate the average. If the sample does not contain them, the entropy is too large and the error too small.
- **Rare strings, both orders.** If almost all the strings have the same average, as close to a stabilizer state or to the maximally mixed one, the others may not be in the sample. An entropy below about $10/n$ is not resolved, and its error can be zero or much too small, without a warning. For the thermal state of 4 sites with $J = h = 1$ and $\beta = 0.01$ the entropy of order 1 is 0.0064: with 1000 strings 55 % of the samples give 0 with the error 0, and with 10000 the estimate is within two errors in 93 % of the samples.

This is the relative error of order 2 with 1000 strings, the median of 20 samples, for an Ising chain with $J = 1$ and for one random pure state of each size, `GaussianState.random(L, rng=L)`. `stabilizer_entropy` gives a warning above 0.2.

| $L$ | ground state, $h = 2$ | ground state, $h = 1$ | thermal state, $h = 1$, $\beta = 1$ | random state |
|---|---|---|---|---|
| 10 | 0.02 | 0.04 | 0.06 | 0.10 |
| 20 | 0.03 | 0.08 | 0.12 | 0.12 |
| 40 | 0.05 | 0.20 | 0.28 | 0.18 |
| 80 | 0.10 | 0.34 | 0.45 | 0.19 |

The random state shows that an error below 0.2 is not a guarantee: for the one of 60 sites the average of 20 estimates is 0.6 above the estimate with 100000 strings.

For random pure states of $L$ sites the entropy of order 1 is on average $L \ln 2 - 0.50 \ln L - 0.78$, a fit of the authors of [5]. It is for the entropy without the identity and $P$, whose difference is of the order of $L / 2^L$. The library gives $L \ln 2 - 2.285(4)$, $2.744(6)$ and $3.087(16)$ for $L = 20$, 50 and 100, with 300, 100 and 40 states. The fit gives 2.278, 2.736 and 3.083.

## References

1. I. Peschel, *Calculation of reduced density matrices from correlation functions*, [arXiv:cond-mat/0212631](https://arxiv.org/abs/cond-mat/0212631).
2. V. Eisler and I. Peschel, *Properties of the entanglement Hamiltonian for finite free-fermion chains*, [arXiv:1805.00078](https://arxiv.org/abs/1805.00078).
3. G. Giudici, T. Mendes-Santos, P. Calabrese and M. Dalmonte, *Entanglement Hamiltonians of lattice models via the Bisognano-Wichmann theorem*, [arXiv:1807.01322](https://arxiv.org/abs/1807.01322).
4. J. Cardy and E. Tonni, *Entanglement Hamiltonians in two-dimensional conformal field theory*, [arXiv:1608.01283](https://arxiv.org/abs/1608.01283).
5. M. Collura, J. De Nardis, V. Alba and G. Lami, *The non-stabilizerness of fermionic Gaussian states*, [arXiv:2412.05367](https://arxiv.org/abs/2412.05367).
6. L. Leone, S. F. E. Oliviero and A. Hamma, *Stabilizer Rényi entropy*, [arXiv:2106.12587](https://arxiv.org/abs/2106.12587).
7. H. Shapourian, K. Shiozaki and S. Ryu, *Partial time-reversal transformation and entanglement negativity in fermionic systems*, [arXiv:1607.03896](https://arxiv.org/abs/1607.03896).
