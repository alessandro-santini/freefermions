# Quantum information

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^x_i$ is a Pauli matrix of the site $i$, and $K_i = \prod_{k<i} \sigma^z_k$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in the order $a_0, b_0, a_1, b_1, \dots$, $M$ is their covariance matrix and $\Gamma = i M$: see [Covariance matrix](gaussian-states.md#covariance-matrix).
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

The Clifford gates transform the products of Pauli matrices into each other, up to a phase. The stabilizer states are the pure states that these gates prepare from a product state along $z$. The stabilizer entropy tells how far a pure state is from them, a property also called magic or nonstabilizerness [1].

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

the stabilizer Rényi entropy, defined in [2] and called $M_\alpha$ in [1] and [2]. Since $|\langle \gamma_I \rangle|^2 \le 1$ they are not negative. They are zero if and only if $|\langle \gamma_I \rangle| = 1$ for all the strings with $p_I \neq 0$, that is for a stabilizer state. That Clifford operations cannot increase them is proven only for $\alpha \ge 2$ [1].

For a mixed state the library uses the definitions with $|\langle \gamma_I \rangle|^2$ above. For the order 2 this is the entropy $\tilde{M}_2$ that [2] defines for mixed states (eq. 7), where the [Rényi entropy](#renyi-entropies) $S_2 = -\ln \mathrm{Tr} \, \rho^2$ is already subtracted. Eq. 5 of [1] for a mixed state is another quantity: it is the last formula, whose value is $S^{\mathrm{stab}}_\alpha - S_2$, and it can be negative.

The states without magic of [2] are $2^{-L} (1 + \sum_Q \phi_Q \, Q)$ with the sum over some of the products $Q$ of Pauli matrices, and $S^{\mathrm{stab}}_\alpha = 0$ only if all the averages $\phi_Q$ in the sum are 1 or $-1$. Other mixtures of stabilizer states have a positive $S^{\mathrm{stab}}_\alpha$, although Clifford gates and random choices can prepare them: for a mixed state it is not a measure of magic. Take one spin with $\langle \sigma^z \rangle = m$ and $\langle \sigma^x \rangle = \langle \sigma^y \rangle = 0$, which is a mixture of up and down. The strings are 1 and $\sigma^z$, with the squared averages 1 and $m^2$, and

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

A string costs $O(L^3)$, as one elimination; in [1] each probability is computed with a determinant. The matrix $\mathcal{K}$ is not symmetric, and its rows and columns are both needed. After $n$ strings the logarithms of the $|\langle \gamma_I \rangle|^2 = p_I \det (1 + M)$ give the estimates, with $\ln \det (1 + M) = \sum_q \ln (1 + \lambda_q^2)$.

### Precision of the sampling

- **Rounding errors.** The divisor $d$ is, up to the sign, the probability of the choice: it is small only for a choice that is rare. For $L = 400$ the difference between $\ln p_I$ and the value from the determinant of $M_I$ is about $10^{-12}$ at most, for ground states, a state after a quench, thermal states from $\beta = 10^{-4}$ to $10^3$ and random states, pure and mixed.
- **Order 1.** The estimate is the average of $-\ln |\langle \gamma_I \rangle|^2$, and its error is the standard deviation divided by $\sqrt{n}$. The number of strings for a given error grows at most as $L^2$ [1].
- **Order 2.** The estimate is minus the logarithm of the average of $|\langle \gamma_I \rangle|^2$, and its error is the relative error of this average. The number of strings can grow exponentially with $L$ [1], since a few rare strings dominate the average. If the sample does not contain them, the entropy is too large and the error too small.
- **Rare strings, both orders.** If almost all the strings have the same average, as close to a stabilizer state or to the maximally mixed one, the others may not be in the sample. An entropy below about $10/n$ is not resolved, and its error can be zero or much too small, without a warning. For the thermal state of 4 sites with $J = h = 1$ and $\beta = 0.01$ the entropy of order 1 is 0.0064: with 1000 strings 55 % of the samples give 0 with the error 0, and with 10000 the estimate is within two errors in 93 % of the samples.

This is the relative error of order 2 with 1000 strings, the median of 20 samples, for an Ising chain with $J = 1$ and for one random pure state of each size, `GaussianState.random(L, rng=L)`. `stabilizer_entropy` gives a warning above 0.2.

| $L$ | ground state, $h = 2$ | ground state, $h = 1$ | thermal state, $h = 1$, $\beta = 1$ | random state |
|---|---|---|---|---|
| 10 | 0.02 | 0.04 | 0.06 | 0.10 |
| 20 | 0.03 | 0.08 | 0.12 | 0.12 |
| 40 | 0.05 | 0.20 | 0.28 | 0.18 |
| 80 | 0.10 | 0.34 | 0.45 | 0.19 |

The random state shows that an error below 0.2 is not a guarantee: for the one of 60 sites the average of 20 estimates is 0.6 above the estimate with 100000 strings.

For random pure states of $L$ sites the entropy of order 1 is on average $L \ln 2 - 0.50 \ln L - 0.78$, a fit of the authors of [1]. It is for the entropy without the identity and $P$, whose difference is of the order of $L / 2^L$. The library gives $L \ln 2 - 2.285(4)$, $2.744(6)$ and $3.087(16)$ for $L = 20$, 50 and 100, with 300, 100 and 40 states. The fit gives 2.278, 2.736 and 3.083.

## References

1. M. Collura, J. De Nardis, V. Alba and G. Lami, *The non-stabilizerness of fermionic Gaussian states*, [arXiv:2412.05367](https://arxiv.org/abs/2412.05367).
2. L. Leone, S. F. E. Oliviero and A. Hamma, *Stabilizer Rényi entropy*, [arXiv:2106.12587](https://arxiv.org/abs/2106.12587).
