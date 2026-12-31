---
description: Wick's theorem, the spin correlations of a Gaussian state as Pfaffians, and the magnetization of an ordered chain.
---

# Correlations

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^x_i$, $\sigma^y_i$ and $\sigma^z_i$ are the Pauli matrices of the site $i$, and $K_i = \prod_{k<i} \sigma^z_k$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $P$ is the fermion parity: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $G$ and $F$ are the normal and anomalous correlation matrices: see [Correlation matrices](gaussian-states.md#correlation-matrices).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in the order $a_0, b_0, a_1, b_1, \dots$, $M$ is their covariance matrix and $\Gamma = i M$: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $\rho$ is a Gaussian state, defined by the matrix $W$ and normalized by $Z(W)$, and $d_q$ are its modes, with the eigenvalues $\pm z_q$ and the eigenvectors $w_q$ of $W$: see [Gaussian states](gaussian-states.md#gaussian-states).

## Wick's theorem

The formulas of this section and of those on the [spin correlations](#spin-correlations) and on the [entanglement entropy](quantum-information.md#entanglement-entropy) hold for the Gaussian states, pure or mixed. Let $f_1, \dots, f_N$ be linear combinations of the $c_i$ and $c^\dagger_i$, or equivalently of the $\gamma_m$, with complex coefficients. Wick's theorem states that in a Gaussian state $\langle f_1 \cdots f_N \rangle = 0$ for odd $N$, and for $N = 2n$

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

<details markdown="1">
<summary>Proof of Wick's theorem</summary>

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

</details>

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

<details markdown="1">
<summary>Derivation from Wick's theorem</summary>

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

which is the product above since $a_i^2 = 1$. It contains $d$ factors $-i$ and the $2d$ different Majorana operators $\gamma_{2i+1}, \dots, \gamma_{2j}$, in increasing order. By Wick's theorem its average is the Pfaffian of the block of $\Gamma = i M$ with the rows and the columns $2i+1, \dots, 2j$: this block is the matrix $\Gamma$ of the formula above.

</details>

Since the Pfaffian of $i$ times a matrix of size $2d$ is $i^d$ times its Pfaffian, the result is real:

$$
\langle \sigma^x_i \sigma^x_j \rangle = \mathrm{Pf} \, \big( M_{mn} \big)_{m, n = 2i+1, \dots, 2j} .
$$

A Pfaffian of size $2d$ costs $O(d^3)$ operations. The average of $\sigma^x_i = a_i K_i$, a product of $2i + 1$ Majorana operators, vanishes in every Gaussian state.

The YY correlations of a state $\rho$ are the XX correlations of $\rho' = e^{i \frac{\pi}{4} \sum_k \sigma^z_k} \, \rho \, e^{-i \frac{\pi}{4} \sum_k \sigma^z_k}$, where all the spins are rotated by $\pi/2$ about $z$. In the averages of $\rho'$ the operator $\sigma^x_j$ is replaced by

$$
e^{-i \frac{\pi}{4} \sum_k \sigma^z_k} \, \sigma^x_j \, e^{i \frac{\pi}{4} \sum_k \sigma^z_k} = \sigma^y_j ,
$$

and in the same way $c_j$ by $-i c_j$. Hence $\rho'$ is Gaussian, with the same $G$ and with $-F$ in place of $F$: in the covariance matrix the operators $(a_j, b_j)$ are replaced by $(b_j, -a_j)$. The rotation commutes with $P$, so that in a [sum of Gaussian operators](gaussian-states.md#sums-of-gaussian-operators) it acts in this way on each term.

### Magnetization along x and y

An ordered chain that points in one direction is not in a Gaussian state, where the averages of $\sigma^x_j$ and $\sigma^y_j$ vanish. For an open chain with the Hamiltonian $H_0$, we choose the direction with a field on the last site, `edge_hx` and `edge_hy` in `magnetization_x`: we want the averages in the ground state $|\psi\rangle$ of

$$
H_0 - h_x \sigma^x_{L-1} - h_y \sigma^y_{L-1} ,
$$

which is not quadratic in the fermions, since the field contains the string $K_{L-1}$. With one more spin at the end, the site $L$, the Hamiltonian

$$
H' = H_0 - h_x \sigma^x_{L-1} \sigma^x_L - h_y \sigma^y_{L-1} \sigma^x_L
$$

is quadratic, and in its ground state with $P = 1$, where $P$ is the parity of the $L + 1$ sites,

$$
\langle \psi | \sigma^x_j | \psi \rangle = \langle \sigma^x_j \sigma^x_L \rangle ,
\qquad
\langle \psi | \sigma^y_j | \psi \rangle = \langle \sigma^y_j \sigma^x_L \rangle .
$$

The first one is a Pfaffian as above, and so is the second after the rotation of the spins $j < L$. The same holds after an evolution with any quadratic Hamiltonian of the first $L$ sites.

<details markdown="1">
<summary>Derivation</summary>

For two neighbors $\sigma^x_{L-1} \sigma^x_L = (c^\dagger_{L-1} - c_{L-1})(c^\dagger_L + c_L)$, and $c_{L-1} \to -i c_{L-1}$ gives $\sigma^y_{L-1} \sigma^x_L = i (c^\dagger_{L-1} + c_{L-1})(c^\dagger_L + c_L)$. The new terms of $H'$ are

$$
-(h_x + i h_y) \, c^\dagger_{L-1} (c_L + c^\dagger_L) + \text{h.c.} ,
$$

that is $A_{L-1,L} = B_{L-1,L} = -(h_x + i h_y)/2$, with $A_{L,L-1} = A^*_{L-1,L}$ and $B_{L,L-1} = -B_{L-1,L}$.

The operator $\sigma^x_L$ commutes with $H'$. Where it is $\pm 1$, $H'$ is $H_0 \mp (h_x \sigma^x_{L-1} + h_y \sigma^y_{L-1})$. The parity $\prod_{k < L} \sigma^z_k$ of the first $L$ sites commutes with $H_0$ and changes the sign of the field, hence the two operators have the same energies, and $H'$ has the two lowest states $|\psi\rangle |{+}\rangle$ and $\prod_{k < L} \sigma^z_k |\psi\rangle |{-}\rangle$, with $\sigma^x_L |{\pm}\rangle = \pm |{\pm}\rangle$. $P$ exchanges them, and if $|\psi\rangle$ is unique the only lowest state with $P = 1$ is

$$
\frac{1}{\sqrt{2}} \Big( |\psi\rangle |{+}\rangle + \prod_{k < L} \sigma^z_k |\psi\rangle |{-}\rangle \Big) .
$$

The operator $\sigma^x_j \sigma^x_L$ does not change the value of $\sigma^x_L$, so that it has no matrix elements between the two terms. In the second term $\sigma^x_j$ and $\sigma^y_j$, with $j < L$, have the opposite averages, and so does $\sigma^x_L$: the two terms give the same contribution to $\langle \sigma^x_j \sigma^x_L \rangle$, half of $\langle \psi | \sigma^x_j | \psi \rangle$. A quadratic Hamiltonian of the first $L$ sites commutes with $\sigma^x_L$ and with their parity: the state keeps this form, with $|\psi\rangle$ evolved in time.

</details>

If $|\psi\rangle$ is degenerate there is no unique answer, and if it is almost degenerate the rounding errors are large. This happens within the rounding errors if the field is very small, or if it acts along a direction where the chain is not ordered. In a finite chain, moreover, the ground state is magnetized only if the field is much larger than the distance of the two lowest levels of $H_0$, which decreases exponentially with $L$ in an ordered chain.

The averages $\langle \sigma^x_j \sigma^x_L \rangle$ are the row $L$ of the matrix of the XX correlations of the $L + 1$ spins. The blocks of $M$ that give them are one inside the other, and the library finds all their Pfaffians with one elimination, at the cost $O(L^3)$.
