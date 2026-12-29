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
