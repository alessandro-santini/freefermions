# Measurements

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^z_i = 1 - 2 c^\dagger_i c_i$ is a Pauli matrix of the site $i$: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $P$ is the fermion parity: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in the order $a_0, b_0, a_1, b_1, \dots$, and $M$ is their covariance matrix: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $\gamma_I$ is the ordered product of the $\gamma_m$ with $m$ in the set $I$, and $M_I$ is the block of $M$ with these rows and columns: see [Overlap](gaussian-states.md#overlap).
- $\mathrm{Pf}$ is the Pfaffian: see [Wick's theorem](correlations.md#wicks-theorem).

A measurement of the occupation $c^\dagger_i c_i$ of the site $i$ gives 0 or 1. It is a measurement of $\sigma^z_i$ in the spin chain, whose outcome we call $o_i = \pm 1$: the occupation is $(1 - o_i)/2$, and a spin down is a fermion. The operator $c^\dagger_i c_i$ does not contain the Jordan-Wigner string, so that the state after the measurement is the same for the fermions and for the spins.

With $a = 2i$ and $b = 2i + 1$, the outcome $o_i$ has the probability $(1 + o_i M_{ab})/2$. The state after the measurement is Gaussian, and its covariance matrix $M'$ is

$$
M'_{mn} = M_{mn} + \frac{o_i}{1 + o_i M_{ab}} \left( M_{mb} M_{na} - M_{ma} M_{nb} \right) ,
\qquad m, n \notin \{a, b\} ,
$$

while the rows and the columns $a$ and $b$ of $M'$ vanish, except $M'_{ab} = -M'_{ba} = o_i$. These formulas hold for pure and mixed Gaussian states. `measure_occupation` uses them, and their cost is $O(L^2)$.

## State after a measurement

The projector on the states with $\sigma^z_i = o_i$ is $\Pi_i = (1 + o_i \sigma^z_i)/2$. The probability of the outcome is

$$
\mathrm{Tr} \, \rho \, \Pi_i = \frac{1 + o_i \langle \sigma^z_i \rangle}{2} = \frac{1 + o_i M_{ab}}{2} ,
$$

since $M_{ab} = \langle \sigma^z_i \rangle$, and the state after the measurement is

$$
\rho' = \frac{\Pi_i \, \rho \, \Pi_i}{\mathrm{Tr} \, \rho \, \Pi_i} .
$$

We compute its averages, which we denote by $\langle \cdots \rangle'$, for all the products of the Majorana operators. Let $I$ be a set of $r$ indices different from $a$ and $b$.

**Products without $\gamma_a$ and $\gamma_b$.** The operator $\gamma_I$ commutes with $\sigma^z_i = -i \gamma_a \gamma_b$, hence $\langle \gamma_I \rangle' = \langle \gamma_I \Pi_i \rangle / \mathrm{Tr} \, \rho \, \Pi_i$, that is

$$
\langle \gamma_I \rangle' = \frac{\langle \gamma_I \rangle - i \, o_i \, \langle \gamma_I \gamma_a \gamma_b \rangle}{1 + o_i M_{ab}} .
$$

For odd $r$ it vanishes. For $r = 2n$ we use [Wick's theorem](correlations.md#wicks-theorem). We put $a$ and $b$ after the indices of $I$, and define the antisymmetric matrix of size $2n + 2$

$$
X(u) = \begin{pmatrix} M_I & v \\ -v^T & u \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix} \end{pmatrix} ,
$$

where the $2n \times 2$ block $v$ has the columns $M_{ma}$ and $M_{mb}$, with $m$ in $I$. Then $\langle \gamma_I \rangle = \mathrm{Pf} (i M_I) = i^n \, \mathrm{Pf} \, M_I$ and

$$
-i \, \langle \gamma_I \gamma_a \gamma_b \rangle = -i \; i^{n+1} \, \mathrm{Pf} \, X(M_{ab}) = i^n \, \mathrm{Pf} \, X(M_{ab}) .
$$

In the sum over the pairings, the element $u$ appears only when $a$ is paired with $b$, and it multiplies all the pairings of the other indices: $\mathrm{Pf} \, X(u) = \mathrm{Pf} \, X(0) + u \, \mathrm{Pf} \, M_I$. Since $o_i^2 = 1$,

$$
\mathrm{Pf} \, M_I + o_i \, \mathrm{Pf} \, X(M_{ab})
= o_i \left[ \mathrm{Pf} \, X(M_{ab}) + o_i \, \mathrm{Pf} \, M_I \right]
= o_i \, \mathrm{Pf} \, X(u) ,
\qquad u = M_{ab} + o_i .
$$

This Pfaffian is that of a smaller matrix. For $u \neq 0$ let $T$ be the matrix with the blocks $1$ and $v \, u^{-1} \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ in the first row, and $0$ and $1$ in the second. Its determinant is 1, and $T X(u) T^T$ is the matrix without the blocks $v$ and $-v^T$ and with $M_I - u^{-1} v \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix} v^T$ in the place of $M_I$. From $\mathrm{Pf} (T X T^T) = \det T \; \mathrm{Pf} \, X$,

$$
\mathrm{Pf} \, X(u) = u \, \mathrm{Pf} \left[ M_{mn} - \frac{M_{ma} M_{nb} - M_{mb} M_{na}}{u} \right]_{m, n \in I} .
$$

We have $u = o_i (1 + o_i M_{ab})$ and $1/u = o_i / (1 + o_i M_{ab})$: the matrix in the brackets is the block $M'_I$ of the matrix $M'$ defined above, and the factor $o_i u$ cancels the denominator of $\langle \gamma_I \rangle'$. Therefore

$$
\langle \gamma_I \rangle' = i^n \, \mathrm{Pf} \, M'_I .
$$

**Products with $\gamma_a$ or $\gamma_b$.** Each of the two operators anticommutes with $\sigma^z_i$, so that $\Pi_i \gamma_a \Pi_i = \Pi_i \gamma_b \Pi_i = 0$: the average of a product with only one of them vanishes. If both are present we use $\gamma_a \gamma_b = i \sigma^z_i$ and $\sigma^z_i \Pi_i = o_i \Pi_i$, which give $\langle \gamma_I \gamma_a \gamma_b \rangle' = i \, o_i \, \langle \gamma_I \rangle'$.

In all the cases the result is the Pfaffian of the block of $i M'$, whose rows $a$ and $b$ have only the element $M'_{ab} = o_i$ and its opposite. The state $\rho'$ has the covariance matrix $M'$ and all its averages are given by Wick's theorem. Hence it is [the Gaussian state](gaussian-states.md#covariance-matrices-of-states) with this matrix, and the singular values of $M'$ are not larger than 1.

The formula with $m$ or $n$ equal to $a$ or $b$ is not valid: the elements of these rows and columns come from the second case.

The state $\rho'$ is the product of a state of the site $i$ and of a state of the other sites. If $\rho$ is pure, so is $\rho'$. The projector commutes with $P$: a state of definite parity keeps it. For a spin chain with periodic boundaries the evolution after the measurement is therefore given by the Hamiltonian of the same sector.

Bravyi [1] derives the state after the measurement with Grassmann variables. For the first mode and the outcome "empty", our $o_0 = 1$, he obtains the matrix $(1 - M K)^{-1} M$ on the other modes, where $K$ has only the elements $K_{ab} = -K_{ba} = 1$. His covariance matrix is $\langle i \gamma_m \gamma_n \rangle$, with $b_j$ of the opposite sign, which is ours with the opposite sign of the elements between two $a_j$ or two $b_j$. This change of signs leaves the formula of $M'$ as it is, and the two results coincide.

## Sampling of all the sites

The probability of the outcomes $o_0, \dots, o_{L-1}$ of a measurement of all the sites is the product of the conditional probabilities

$$
\prod_{i=0}^{L-1} \frac{1 + o_i M^{(i)}_{2i, 2i+1}}{2} ,
$$

where $M^{(i)}$ is the covariance matrix after the outcomes of the sites from 0 to $i - 1$. A random configuration is therefore obtained by measuring the sites one after the other: $o_i$ is random with its conditional probability, and the matrix is updated. The $\sigma^z_i$ commute, so that the order of the sites does not change the distribution. The outcomes of the sites $j > i$ need only the block of the matrix with the rows and the columns of these sites, and its update after the measurement of the site $i$ needs only this block and the elements between it and the site $i$. `sample_occupations` updates only this block. The number of elements updated for one configuration is $\sum_i 4 (L - i)^2 \simeq 4 L^3 / 3$, instead of $4 L^3$ for the whole matrix.

The same probability is the [overlap](gaussian-states.md#overlap) of $\rho$ with the pure state in which all the $\sigma^z_i$ have these values. The covariance matrix $M_o$ of this state has only the elements $(M_o)_{2i,2i+1} = -(M_o)_{2i+1,2i} = o_i$, hence

$$
\prod_{i=0}^{L-1} \frac{1 + o_i M^{(i)}_{2i, 2i+1}}{2} = \sqrt{ \det \frac{1 - M M_o}{2} } .
$$

For random configurations of ground states and thermal states with $L$ up to 400 the logarithms of the two sides, as computed by the library, differ by less than $4 \times 10^{-13}$. For $L = 400$ they are between $-277$ and $-168$.

## Precision

Let $p = (1 + o_i M_{ab})/2$ be the probability of the outcome. The second term of $M'_{mn}$ is not larger than 2, since the elements of $M$ and $M'$ are not larger than 1. Its numerator is therefore at most $4p$, and it is computed from elements of $M$ that have an error $\delta$: the error of $M'$ is of the order of $\delta / p$. For random states with $L = 4$ and 16, whose matrices $M$ are exact up to the last digit, and $p$ from 0.6 down to $10^{-15}$, the error of the elements of $M'$ was always smaller than $10^{-16} / p$:

| $p$ | $2 \times 10^{-3}$ | $2 \times 10^{-5}$ | $2 \times 10^{-7}$ | $2 \times 10^{-9}$ | $2 \times 10^{-11}$ | $2 \times 10^{-12}$ |
|---|---|---|---|---|---|---|
| largest error | $9 \times 10^{-15}$ | $1 \times 10^{-12}$ | $4 \times 10^{-11}$ | $6 \times 10^{-10}$ | $1 \times 10^{-7}$ | $9 \times 10^{-6}$ |

A state computed by the library has $\delta$ of about $10^{-15}$, and more after many evolutions. The singular values of $M'$ can be larger than 1 by an amount of the same order as the error.

An outcome of small probability is rare when it is random. If it is forced, the library refuses a probability below $10^{-12}$: this is the level at which an impossible outcome cannot be told from a possible one, since the computed probability of an impossible outcome is about $10^{-15}$, and $10^{-13}$ after 100 evolutions.

## References

1. S. Bravyi, *Lagrangian representation for fermionic linear optics*, [arXiv:quant-ph/0404180](https://arxiv.org/abs/quant-ph/0404180), sections II, IV and VIII.
