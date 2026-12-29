# Correlations and entanglement

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^x_i$, $\sigma^y_i$ and $\sigma^z_i$ are the Pauli matrices of the site $i$, and $K_i = \prod_{k<i} \sigma^z_k$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $P$ is the fermion parity: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $G$ and $F$ are the normal and anomalous correlation matrices: see [Correlation matrices](gaussian-states.md#correlation-matrices).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in the order $a_0, b_0, a_1, b_1, \dots$, $M$ is their covariance matrix and $\Gamma = i M$: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $\rho$ is a Gaussian state, defined by the matrix $W$ and normalized by $Z(W)$, and $d_q$ are its modes, with the eigenvalues $\pm z_q$ and the eigenvectors $w_q$ of $W$: see [Gaussian states](gaussian-states.md#gaussian-states).

## Wick's theorem

The formulas of this section and of those on the [spin correlations](#spin-correlations) and on the [entanglement entropy](#entanglement-entropy) hold for the Gaussian states, pure or mixed. Let $f_1, \dots, f_N$ be linear combinations of the $c_i$ and $c^\dagger_i$, or equivalently of the $\gamma_m$, with complex coefficients. Wick's theorem states that in a Gaussian state $\langle f_1 \cdots f_N \rangle = 0$ for odd $N$, and for $N = 2n$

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

### Derivation of the correlations

For $i \neq j$, $\sigma^z_i \sigma^z_j = (1 - 2 c^\dagger_i c_i)(1 - 2 c^\dagger_j c_j)$, and Wick's theorem for the four operators $c^\dagger_i, c_i, c^\dagger_j, c_j$ gives

$$
\langle c^\dagger_i c_i c^\dagger_j c_j \rangle
= \langle c^\dagger_i c_i \rangle \langle c^\dagger_j c_j \rangle
- \langle c^\dagger_i c^\dagger_j \rangle \langle c_i c_j \rangle
+ \langle c^\dagger_i c_j \rangle \langle c_i c^\dagger_j \rangle
= G_{ii} G_{jj} + |F_{ij}|^2 - |G_{ij}|^2 ,
$$

since $\langle c^\dagger_i c^\dagger_j \rangle = F^*_{ij}$, $\langle c_i c_j \rangle = -F_{ij}$, $\langle c^\dagger_i c_j \rangle = G^*_{ij}$ and $\langle c_i c^\dagger_j \rangle = -G_{ij}$. Then $\langle \sigma^z_i \sigma^z_j \rangle = 1 - 2 G_{ii} - 2 G_{jj} + 4 \langle c^\dagger_i c_i c^\dagger_j c_j \rangle$ is the formula above.

For the XX correlations, the product $a_j b_j = i (c_j + c^\dagger_j)(c^\dagger_j - c_j)$ is equal to $i (1 - 2 c^\dagger_j c_j)$, that is $\sigma^z_j = -i a_j b_j$. From the [Jordan-Wigner section](hamiltonians.md#jordan-wigner-transformation) $\sigma^x_i = a_i K_i$, hence for $i < j$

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

Here the covariance matrix is the matrix $M$ [defined with the Gaussian states](gaussian-states.md#covariance-matrix), restricted to the Majorana operators $\gamma_0, \dots, \gamma_{2\ell-1}$ of the block. We call $M_\ell$ and $\Gamma_\ell = i M_\ell$ the restrictions of $M$ and $\Gamma$. The formula holds for every Gaussian state of the chain, pure or mixed. For a pure state $S_\ell$ is the entanglement entropy between the block and the rest of the chain, and it vanishes for $\ell = L$. For a mixed state it is the entropy of the block, which is not a measure of entanglement.

### Reduced density matrix

The operators of the spins of the block are functions of the $c_i$ and $c^\dagger_i$ with $i < \ell$, and vice versa, since the string of a site of the block lies in the block. The $4^\ell$ products $\gamma_{m_1} \cdots \gamma_{m_r}$ with $m_1 < \dots < m_r < 2\ell$ are, up to phases, the $4^\ell$ products of Pauli matrices of the block, hence a basis of its operators: the reduced density matrix $\rho_\ell$ of the block is determined by the averages of these products. By Wick's theorem they are functions of $\Gamma_\ell$ only. Therefore a Gaussian state of the block with the matrix $\Gamma_\ell$ is $\rho_\ell$. We now construct it.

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

For a block of $\ell$ neighbouring sites that starts at the site $i_0 > 0$, the spin operators of the block are not functions of the fermions of the block: $\sigma^x_i = a_i K_i$ contains the string $K_{i_0}$ of the sites on the left. They are functions of the operators $\tilde{c}_i = K_{i_0} c_i$, which are the Jordan-Wigner fermions of the block alone. Since $K_{i_0}^2 = 1$ and $K_{i_0}$ commutes with the $c_i$ of the block, a product of an even number of $\tilde{c}_i$ and $\tilde{c}^\dagger_i$ is equal to the same product of the $c_i$ and $c^\dagger_i$. A product of an odd number of them is $K_{i_0}$ times the product of the $c_i$ and $c^\dagger_i$. Its average vanishes, because $K_{i_0}$ is a product of the $2 i_0$ Majorana operators of the sites on the left, and so does the average of the product without $K_{i_0}$. All the averages of the spin operators of the block are therefore those of a Gaussian state of the fermions $\tilde{c}_i$, whose covariance matrix is $M$ restricted to the Majorana operators of the block: the entropy is given by the same formula with this restriction. `entanglement_entropy` computes the case $i_0 = 0$.

The argument needs a block of neighbouring sites. For two blocks separated by other sites, the spin operators that act on both blocks, such as $\sigma^x_i \sigma^x_j$, contain the string of the sites in between, which is not a function of the fermions of the two blocks. The formula with $M$ restricted to the two blocks gives then the entropy of these fermionic modes, which differs in general from the entropy of the spins.

## Entanglement spectrum and Rényi entropies

In this section $\rho$ is any Gaussian state of $L$ sites with the covariance matrix $M$: the state of the whole chain, or the reduced state of some of its sites, for which $M$ is the restriction $M_\ell$ or $M_{\mathcal{S}}$. For sites that are not neighbours the results are those of the fermions, as above.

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

For $\lambda_q = 0$ the mode is empty or full with the same probability, and $z_q = 0$. For $\lambda_q = 1$ the mode is empty with certainty, it does not contribute to the entropy, and $z_q = \infty$. An error $\delta$ on $\lambda_q$ gives an error $2 \delta / (1 - \lambda_q^2) \approx \delta / (1 - \lambda_q)$ on $z_q$, so that large values cannot be computed precisely from $M$. The library takes a mode as pure, and returns $\infty$, for $\lambda_q > 1 - 10^{-13}$: the finite values are smaller than $\ln (2 \cdot 10^{13}) \approx 30.6$. This is the level of the rounding errors of $M$. In a computed pure state $1 - \lambda_q$ is $10^{-15}$ or less for almost all the modes, and up to $4 \cdot 10^{-14}$ for the mode of lowest energy of some random Hamiltonians, for $L$ up to 400.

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

For $\alpha < 1$ the entropy is not a smooth function of $M$ at the pure modes. If $p_q = 1$ exactly, an error $\delta$ on $\lambda_q$ gives $1 - p_q = \delta / 2$ and a contribution of about $(\delta / 2)^\alpha / (1 - \alpha)$: for $\delta = 10^{-15}$ and $\alpha = 1/2$ it is $4 \cdot 10^{-8}$, while the von Neumann entropy has the error $2 \cdot 10^{-14}$. For this reason the library takes $p_q = 1$ for $\alpha < 1$ if $\lambda_q > 1 - 10^{-13}$, the same value as for the entanglement spectrum. If such a mode is not pure the error is at most $(5 \cdot 10^{-14})^\alpha / (1 - \alpha)$, that is $4.5 \cdot 10^{-7}$ for $\alpha = 1/2$. The rounding errors of many operations are larger than this value and are not removed: a pure state of $L = 100$ sites evolved 100 times in a sequence has $1 - \lambda_q$ up to $4 \cdot 10^{-13}$, and $S_{1/2} = 2 \cdot 10^{-5}$ instead of 0.

## Mutual information

For two sets of sites $\mathcal{A}$ and $\mathcal{B}$ without sites in common, the mutual information is

$$
S_{\mathcal{A}} + S_{\mathcal{B}} - S_{\mathcal{A} \cup \mathcal{B}} ,
$$

where each term is the von Neumann entropy of a reduced state, and follows from the singular values of the restriction of $M$ to these sites. It is the relative entropy of $\rho_{\mathcal{A} \cup \mathcal{B}}$ and $\rho_{\mathcal{A}} \rho_{\mathcal{B}}$, hence it is not negative. If the state of the two sets together is pure, $S_{\mathcal{A} \cup \mathcal{B}} = 0$ and the mutual information is twice the entanglement entropy.

The three reduced states are also those of the spins if $\mathcal{A}$, $\mathcal{B}$ and $\mathcal{A} \cup \mathcal{B}$ are blocks of neighbouring sites, that is for two adjacent blocks. In the other cases the result is the mutual information of the fermions, which differs in general from that of the spins [because of the string](#other-blocks-and-the-string).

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

We take first two states with finite matrices $W_1$ and $W_2$. Let $X = \frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n$ be the exponent of a state. From $\{\gamma_m, \gamma_n\} = 2 \delta_{mn}$ we have $[\gamma_a \gamma_b, \gamma_m] = 2 \delta_{bm} \gamma_a - 2 \delta_{am} \gamma_b$, and since $W$ is antisymmetric

$$
[X, \gamma_m] = \frac{1}{2} \sum_a W_{am} \gamma_a - \frac{1}{2} \sum_b W_{mb} \gamma_b = - \sum_b W_{mb} \gamma_b ,
\qquad
e^{-X} \gamma_m \, e^{X} = \sum_n \left( e^{W} \right)_{mn} \gamma_n .
$$

The second equality is the solution of the linear differential equation that $e^{-sX} \gamma_m \, e^{sX}$ satisfies as a function of $s$, by the first one. We apply it three times to the operator $\sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1}$, which is a positive number times $e^{-X_1/2} e^{-X_2} e^{-X_1/2}$:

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

The exchange of the two states transforms $\mathcal{N}$ into its transpose and does not change the determinant: the formula is symmetric.

### Pure and orthogonal states

Both sides of the formula are continuous functions of the two states as long as $1 - M_1 M_2$ is invertible, hence it holds also for the limits in which some of the $\lambda_q$ are 1. If $\rho_1$ or $\rho_2$ is pure, $\mathcal{N} = 0$ and

$$
f = \sqrt{ \mathrm{Tr} \, \rho_1 \rho_2 } .
$$

If $1 - M_1 M_2$ is singular, the overlap vanishes. Then $\sqrt{\rho_1} \, \rho_2 \sqrt{\rho_1}$ is a positive operator with trace zero, that is zero, and $f = 0$.

### Precision

The factor $1 + \sigma_q$ needs $\sqrt{1 - \lambda'^2_q}$. If this is computed from $\lambda'_q$, a rounding error of $10^{-16}$ becomes $10^{-8}$ for every mode that is almost pure: for the thermal state of the critical open Ising chain with $L = 100$ and $\beta = 200$, the calculation from the eigenvalues of $(M_1 + M_2)(1 - M_1 M_2)^{-1}$, which are $\pm i \lambda'_q$, gives $f^2 - 1 = 6 \cdot 10^{-6}$ between the state and itself. The matrix $\mathcal{N}$ holds instead the $\sigma_q$ directly, and its two square roots reduce the error: if a mode is almost pure in both states, both factors are small. In the same example the error is smaller than $10^{-13}$.

The amplification remains if a mode is pure in one state and mixed in the other. There an error $\delta$ on $M$ changes the exact fidelity by an amount of the order of $\sqrt{\delta}$, about $10^{-8}$, and no formula can avoid it. The library removes it for the modes that are pure up to the rounding errors, $\lambda_q > 1 - 10^{-13}$ as for the Rényi entropies: it takes 1 for these $\lambda_q$ in $\sqrt{1 + M^2}$, so that $\mathcal{N} = 0$ for a pure state. If such a mode is not pure, this neglects $\sigma_j \le \sqrt{2 \cdot 10^{-13}}$, that is at most $2.3 \cdot 10^{-7}$ in $\ln f$ for each mode. Between a cold and a warm thermal state of the open Ising chain with $h = 3$ the largest relative error of $f$ is $5 \cdot 10^{-7}$ for $L = 100$ and $2 \cdot 10^{-6}$ for $L = 400$. After 100 steps of evolution, as above, the relative error of the fidelity between the pure state and a warm one is $6 \cdot 10^{-6}$. In the same way, for orthogonal states the square root of an overlap of $10^{-16}$ gives a fidelity of $10^{-8}$ and not zero, and for almost orthogonal states, where $1 - M_1 M_2$ is almost singular, the relative error of $f$ is larger.
