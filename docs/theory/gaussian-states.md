# Correlation matrices and Gaussian states

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, $H$ is a quadratic Hamiltonian and $\mathcal{H}$ its Bogoliubov-de Gennes matrix: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\Psi$ is the column vector of the $c_i$ and the $c^\dagger_i$, $\bar{w}$ is the partner of a vector $w$, $R$ is the matrix of all the eigenvectors of $\mathcal{H}$, whose blocks are $U$, $V$ and their conjugates, and $\eta_k$ are the quasiparticle operators, with the energies $\varepsilon_k$ and the vacuum $|0\rangle$: see [Bogoliubov transformation](hamiltonians.md#bogoliubov-transformation).
- $\sigma^z_i$ is a Pauli matrix of the site $i$: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).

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

Let the state be the vacuum of the quasiparticles $\eta_k$ defined by $U$ and $V$, a pure state. From $\eta_k |0\rangle = 0$ and the anticommutation relations, the only non-vanishing correlations of two quasiparticle operators are $\langle \eta_k \eta^\dagger_q \rangle = \delta_{kq}$: the matrix of the correlations of $R^\dagger \Psi$ is the identity in its first block and vanishes elsewhere. Since $\Psi = R \, (R^\dagger \Psi)$, we obtain

$$
C = R \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} R^\dagger
= \begin{pmatrix} U U^\dagger & U V^\dagger \\ V U^\dagger & V V^\dagger \end{pmatrix}.
$$

The comparison of the blocks gives $G^T = V V^\dagger$, that is $G = V^* V^T$, and $F = -U V^\dagger = V^* U^T$, where the last step is the condition $U V^\dagger + V^* U^T = 0$ of the [Bogoliubov transformation](hamiltonians.md#bogoliubov-transformation). Explicitly, from $c_i = \sum_k (U_{ik} \eta_k + V^*_{ik} \eta^\dagger_k)$,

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

The anticommutator gives $M_{mn} + M_{nm} = 0$, and $\langle \gamma_m \gamma_n \rangle^* = \langle \gamma_n \gamma_m \rangle$ gives $M^*_{mn} = -M_{nm}$: the matrix $M$ is real and antisymmetric, for any state. We also use the Hermitian matrix

$$
\Gamma = i M ,
\qquad
\Gamma_{mn} = \langle \gamma_m \gamma_n \rangle - \delta_{mn} .
$$

In terms of $G$ and $F$, for example,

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

### Gaussian states

A Gaussian state is a density matrix of the form

$$
\rho = \frac{1}{Z(W)} \exp \Big( -\frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n \Big),
$$

or a limit of such density matrices. Here $W$ is a $2L \times 2L$ matrix of numbers, and $Z(W)$ is the trace of the exponential. Since $\gamma_m \gamma_n = -\gamma_n \gamma_m$ for $m \neq n$ and $\gamma_m^2 = 1$, the symmetric part of $W$ gives only a constant, which cancels with $Z(W)$: we take $W$ antisymmetric. The exponent is then a Hermitian operator if $W$ is Hermitian. A matrix that is Hermitian and antisymmetric is imaginary, $W^* = W^T = -W$.

If $W w = -z w$, the complex conjugate of this equation is $W w^* = z w^*$: the eigenvalues of $W$ are $\pm z_q$ with $z_q \ge 0$ and $q = 1, \dots, L$. Let $w_q$ be orthonormal eigenvectors with the eigenvalues $-z_q$, orthogonal to all the $w^*_r$. This is automatic when $z_q + z_r > 0$, and for the eigenvalue zero it is the construction of the [zero modes](hamiltonians.md#zero-modes), with the map $w \to w^*$ in place of $w \to \bar{w}$. We define

$$
d_q = \frac{1}{\sqrt{2}} \sum_m w_{q,m} \, \gamma_m .
$$

From $\{\gamma_m, \gamma_n\} = 2 \delta_{mn}$,

$$
\{d_q, d^\dagger_r\} = w_r^\dagger w_q = \delta_{qr} ,
\qquad
\{d_q, d_r\} = (w^*_r)^\dagger w_q = 0 ,
$$

hence the $d_q$ are $L$ fermionic modes. The $2L$ vectors $w_q$ and $w^*_q$ are an orthonormal basis, so that

$$
\gamma_m = \sqrt{2} \sum_q \left( w^*_{q,m} \, d_q + w_{q,m} \, d^\dagger_q \right).
$$

We insert this expression in the exponent. With $\sum_n W_{mn} w_{q,n} = -z_q w_{q,m}$, its complex conjugate $\sum_n W_{mn} w^*_{q,n} = z_q w^*_{q,m}$, and the scalar products of the eigenvectors, only the terms with one $d_q$ and one $d^\dagger_q$ remain:

$$
\frac{1}{4} \sum_{mn} \gamma_m W_{mn} \gamma_n
= \frac{1}{2} \sum_q z_q \left( d^\dagger_q d_q - d_q d^\dagger_q \right)
= \sum_q z_q \left( d^\dagger_q d_q - \tfrac{1}{2} \right).
$$

The state is therefore a product over the modes, and the trace of each factor gives

$$
\rho = \prod_q \frac{e^{-z_q ( d^\dagger_q d_q - 1/2 )}}{2 \cosh (z_q / 2)} ,
\qquad
Z(W) = \prod_q 2 \cosh \frac{z_q}{2} .
$$

The modes are independent, $\langle d^\dagger_q d_r \rangle = 0$ for $q \neq r$ and $\langle d_q d_r \rangle = 0$, and

$$
\langle d_q d^\dagger_q \rangle = \frac{1 + \tanh (z_q / 2)}{2} ,
\qquad
\langle d^\dagger_q d_q \rangle = \frac{1 - \tanh (z_q / 2)}{2} .
$$

The correlations of the Majorana operators follow from their expression in terms of the modes:

$$
\begin{aligned}
\langle \gamma_m \gamma_n \rangle
&= 2 \sum_q \left( w^*_{q,m} w_{q,n} \langle d_q d^\dagger_q \rangle + w_{q,m} w^*_{q,n} \langle d^\dagger_q d_q \rangle \right) \\
&= \delta_{mn} + \sum_q \tanh \frac{z_q}{2} \left( w^*_{q,m} w_{q,n} - w_{q,m} w^*_{q,n} \right).
\end{aligned}
$$

The last sum is the element $mn$ of the matrix $\tanh(W/2)$, which has the eigenvectors $w^*_q$ and $w_q$ with the eigenvalues $\tanh(z_q/2)$ and $-\tanh(z_q/2)$. Hence

$$
\Gamma = i M = \tanh \frac{W}{2} .
$$

The minus sign in the exponent belongs to our definition of $\Gamma$. Fagotti and Calabrese [1], in their product rule, and Fagotti and Essler [2] write the exponent with the plus sign and define $\Gamma_{mn} = \langle \gamma_n \gamma_m \rangle - \delta_{mn}$, with the two operators in the other order. With these definitions $W$ and $\Gamma$ are the opposite of ours, and the relation between them is the same.

The eigenvalues of $\Gamma$ are $\pm\tanh(z_q/2)$, between $-1$ and 1. An eigenvalue $\pm 1$ is the limit $z_q \to \infty$, in which the mode $d_q$ is empty with certainty. If this holds for all the modes the state is pure: it is their vacuum, and $\Gamma^2 = 1$.

The thermal state $e^{-\beta H} / \mathrm{Tr} \, e^{-\beta H}$ of a quadratic Hamiltonian is Gaussian, because the $c_i$ and $c^\dagger_i$ are linear in the $\gamma_m$. The comparison of $\beta H = \beta \sum_k \varepsilon_k (2 \eta^\dagger_k \eta_k - 1)$ with the sum over the modes above gives $d_k = \eta_k$ and $z_k = 2 \beta \varepsilon_k$, hence $Z(W) = \prod_k 2 \cosh \beta \varepsilon_k$. The vacuum of a set of quasiparticles $\eta_k$ is the limit $z_k \to \infty$ with these modes: the states of the library, which are vacua at all times, are Gaussian.

## References

1. M. Fagotti and P. Calabrese, *Entanglement entropy of two disjoint blocks in XY chains*, [arXiv:1003.1110](https://arxiv.org/abs/1003.1110).
2. M. Fagotti and F. H. L. Essler, *Reduced density matrix after a quantum quench*, [arXiv:1302.6944](https://arxiv.org/abs/1302.6944).
