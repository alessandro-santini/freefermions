# Correlation matrices and Gaussian states

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, $H$ is a quadratic Hamiltonian and $\mathcal{H}$ its Bogoliubov-de Gennes matrix: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\Psi$ is the column vector of the $c_i$ and the $c^\dagger_i$, $\bar{w}$ is the partner of a vector $w$, $R$ is the matrix of all the eigenvectors of $\mathcal{H}$, whose blocks are $U$, $V$ and their conjugates, and $\eta_k$ are the quasiparticle operators, with the energies $\varepsilon_k$ and the vacuum $|0\rangle$: see [Bogoliubov transformation](hamiltonians.md#bogoliubov-transformation).
- $\sigma^z_i$ is a Pauli matrix of the site $i$: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $P$ is the fermion parity, and $H^{(p)}$ is the quadratic Hamiltonian of the sector $p$ of a periodic chain: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $\mathrm{Pf}$ is the Pfaffian: see [Wick's theorem](correlations.md#wicks-theorem).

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

The thermal state $e^{-\beta H} / \mathrm{Tr} \, e^{-\beta H}$ of a quadratic Hamiltonian is Gaussian, because the $c_i$ and $c^\dagger_i$ are linear in the $\gamma_m$. The comparison of $\beta H = \beta \sum_k \varepsilon_k (2 \eta^\dagger_k \eta_k - 1)$ with the sum over the modes above gives $d_k = \eta_k$ and $z_k = 2 \beta \varepsilon_k$, hence $Z(W) = \prod_k 2 \cosh \beta \varepsilon_k$. The vacuum of a set of quasiparticles $\eta_k$ is the limit $z_k \to \infty$ with these modes: the ground states and their time evolution, which are vacua at all times, are Gaussian.

## Covariance matrices of states

The matrix $M$ of any state is real and antisymmetric. As for $W$ above, the eigenvalues of $\Gamma = iM$ are $\pm\lambda_q$ with $\lambda_q \ge 0$ and $q = 1, \dots, L$. They are up to a sign the singular values of $M$, each of which appears twice. We choose the eigenvectors $w_q$ with the eigenvalues $-\lambda_q$ and define the modes $d_q$ as we did for $W$. In any state

$$
\langle d^\dagger_q d_q \rangle
= \frac{1}{2} \sum_{mn} w^*_{q,m} \langle \gamma_m \gamma_n \rangle w_{q,n}
= \frac{1}{2} \, w_q^\dagger (1 + \Gamma) \, w_q
= \frac{1 - \lambda_q}{2} \ge 0 ,
$$

hence $\lambda_q \le 1$. Conversely, let $M$ be a real antisymmetric matrix with $\lambda_q \le 1$. The matrix $W$ with the eigenvectors $w_q$ and $w^*_q$ and the eigenvalues $-z_q$ and $z_q$, where $\tanh(z_q/2) = \lambda_q$, defines a Gaussian state with the covariance matrix $M$, or a limit of Gaussian states if some $\lambda_q = 1$. By Wick's theorem, derived in the page on the [correlations](correlations.md#wicks-theorem), $M$ determines all the averages: the state is unique. The covariance matrices of the Gaussian states are therefore all the real antisymmetric matrices with singular values not larger than 1. In terms of the $\lambda_q$ the state is

$$
\rho = \prod_q \frac{1 + \lambda_q \left( d_q d^\dagger_q - d^\dagger_q d_q \right)}{2} ,
$$

since $e^{-z_q (d^\dagger_q d_q - 1/2)} / 2 \cosh(z_q/2)$ is equal to $(1 + \lambda_q)/2$ if the mode is empty, and to $(1 - \lambda_q)/2$ if it is full. The state is pure if all the $\lambda_q$ are 1, that is $M M^T = 1$.

The matrices $G$ and $F$ follow from $M$. From $c_j = (a_j + i b_j)/2$ and the definition of $M$,

$$
\begin{aligned}
G_{ij} &= \tfrac{1}{2} \delta_{ij} + \tfrac{1}{4} \left( M_{2i+1,2j} - M_{2i,2j+1} \right) - \tfrac{i}{4} \left( M_{2i,2j} + M_{2i+1,2j+1} \right), \\
F_{ij} &= \tfrac{1}{4} \left( M_{2i+1,2j} + M_{2i,2j+1} \right) - \tfrac{i}{4} \left( M_{2i,2j} - M_{2i+1,2j+1} \right),
\end{aligned}
$$

which is the inverse of the [relations above](#covariance-matrix). For example $4 F_{ij} = \langle (a_j + i b_j)(a_i + i b_i) \rangle$ is $i M_{2j,2i} - M_{2j,2i+1} - M_{2j+1,2i} - i M_{2j+1,2i+1}$, and $M$ is antisymmetric. The matrices $G$ and $F$ are those of a state if and only if $G$ is Hermitian, $F$ is antisymmetric, and the singular values of the matrix $M$ that they define are not larger than 1. The eigenvalues of $G$ are then between 0 and 1, since $\sum_{ij} v^*_i G_{ij} v_j = \langle f^\dagger f \rangle$ with $f = \sum_i v^*_i c_i$, and for a unit vector $v$ the operator $f$ is a fermionic mode. This condition alone is not enough: for $G = 0$ the state is empty, and only $F = 0$ is possible.

The average of a [quadratic Hamiltonian](hamiltonians.md#quadratic-hamiltonians), which may be any quadratic observable, needs only $G$ and $F$. With $\langle c^\dagger_i c_j \rangle = G_{ji}$, $\langle c_j c^\dagger_i \rangle = \delta_{ij} - G_{ji}$ and $\langle c^\dagger_i c^\dagger_j \rangle = F^*_{ij}$,

$$
\langle H \rangle = \sum_{ij} A_{ij} \left( 2 G_{ji} - \delta_{ij} \right) + 2 \, \mathrm{Re} \sum_{ij} B_{ij} F^*_{ij} .
$$

## Thermal states

### Occupations of the quasiparticles

We need the covariance matrix of a state in terms of its quasiparticles. The relation $c_j = (a_j + i b_j)/2$ and its adjoint are

$$
\Psi = D \gamma , \qquad
\Psi_j = \tfrac{1}{2} (\gamma_{2j} + i \gamma_{2j+1}) , \qquad
\Psi_{L+j} = \tfrac{1}{2} (\gamma_{2j} - i \gamma_{2j+1}) ,
$$

where $\gamma$ is the column vector of the Majorana operators and $D$ is a $2L \times 2L$ matrix. Its rows are orthogonal and have the square norm $1/2$, hence $D D^\dagger = D^\dagger D = 1/2$. Since the $\gamma_m$ are Hermitian,

$$
C = \langle \Psi \Psi^\dagger \rangle = D \, (1 + \Gamma) \, D^\dagger ,
\qquad
1 + \Gamma = 4 \, D^\dagger C D .
$$

Let the quasiparticles $\eta_k$ be independent, with $\langle \eta^\dagger_k \eta_q \rangle = \delta_{kq} \langle n_k \rangle$ and $\langle \eta_k \eta_q \rangle = 0$. The matrix of the correlations of $R^\dagger \Psi$ is then diagonal, with the elements $1 - \langle n_k \rangle$ in the first $L$ places and $\langle n_k \rangle$ in the last $L$. In terms of the columns $w_k$ and $\bar{w}_k$ of $R$, and with $\sum_k ( w_k w_k^\dagger + \bar{w}_k \bar{w}_k^\dagger ) = 1$,

$$
C = \sum_k \left[ (1 - \langle n_k \rangle) \, w_k w_k^\dagger + \langle n_k \rangle \, \bar{w}_k \bar{w}_k^\dagger \right]
= \frac{1}{2} + \frac{1}{2} \sum_k (1 - 2 \langle n_k \rangle) \left( w_k w_k^\dagger - \bar{w}_k \bar{w}_k^\dagger \right).
$$

We call $y_k = 2 D^\dagger w_k$ the components of the eigenvector $w_k = (U_{ik}, V_{ik})$ on the Majorana operators:

$$
y_{2i,k} = U_{ik} + V_{ik} , \qquad y_{2i+1,k} = -i \, (U_{ik} - V_{ik}) .
$$

For the partner $\bar{w}_k = (V^*_{ik}, U^*_{ik})$ the same formula gives $y^*_k$. Therefore $\Gamma = \frac{1}{2} \sum_k (1 - 2 \langle n_k \rangle) ( y_k y_k^\dagger - y^*_k y_k^T )$, that is

$$
M_{mn} = \sum_k (1 - 2 \langle n_k \rangle) \; \mathrm{Im} \left( y_{mk} \, y^*_{nk} \right).
$$

For the vacuum all the $\langle n_k \rangle$ vanish, and this is another form of $G = V^* V^T$ and $F = V^* U^T$. The library builds the ground states and the thermal states with this formula.

In the computer the vectors of the modes are orthogonal only up to rounding errors, which are larger for the modes of small energy. For a pure state $M^T M = 1$, and the library replaces $M$ by $M + \frac{1}{2} M (1 - M^T M)$, which makes the deviation quadratic, as derived for the matrix $Q$ [of the evolution](time-evolution.md#rounding-errors).

Since $\eta_k = w_k^\dagger \Psi = \tfrac{1}{2} \, y_k^\dagger \gamma$, the vector that was called $w_q$ for the modes $d_q$ of a [Gaussian state](#gaussian-states) is here $y^*_k / \sqrt{2}$.

### Thermal occupations and zero temperature

In the thermal state $e^{-\beta H} / \mathrm{Tr} \, e^{-\beta H}$ the modes are the $\eta_k$ with $z_k = 2 \beta \varepsilon_k$, as we have seen [above](#gaussian-states). Hence

$$
\langle n_k \rangle = \frac{1}{e^{2 \beta \varepsilon_k} + 1} ,
\qquad
1 - 2 \langle n_k \rangle = \tanh \beta \varepsilon_k .
$$

For $\beta = 0$ we obtain $M = 0$, the maximally mixed state.

For $\beta \to \infty$ the factor $\tanh \beta \varepsilon_k$ tends to 1 if $\varepsilon_k > 0$, and vanishes at all $\beta$ if $\varepsilon_k = 0$. Without zero modes the limit is the vacuum, the ground state. With $m$ zero modes it is the vacuum of the other modes and has $\langle n_k \rangle = 1/2$ in the zero modes: it is the equal mixture of the $2^m$ [degenerate lowest states](hamiltonians.md#zero-modes), and not one of them. Its matrix $M$ does not contain the $y_k$ of the zero modes, hence it does not depend on their choice, while the vacuum does. For example, in the open Ising chain with $h = 0$ there is one zero mode: `GaussianState.thermal(H, np.inf)` is the mixture of the even and of the odd ground state, with $\langle P \rangle = 0$, and `GaussianState.ground(H)` is a pure state.

If $\varepsilon_k$ is small but not zero, as that of the edge mode of the open Ising chain with $0 < h < J$, the state is close to the mixture as long as $\beta \varepsilon_k \ll 1$ and to the ground state for $\beta \varepsilon_k \gg 1$. In the computer an energy is known only up to the rounding error of the diagonalization, about the machine precision times the largest energy: the library takes as zero the $\varepsilon_k$ that are smaller than $2L$ times this value.

### Periodic boundaries

With periodic boundaries the thermal state of the spin chain is in general not Gaussian. On the states with $P = (-1)^p$ the spin chain coincides with the quadratic Hamiltonian $H^{(p)}$ of [this sector](models.md#periodic-boundaries-and-parity), hence its thermal state is

$$
\frac{1}{Z} \sum_{p = 0, 1} \frac{1 + (-1)^p P}{2} \; e^{-\beta H^{(p)}} ,
$$

where $Z$ is the trace of the sum, computed [in the page on the thermodynamics](thermodynamics.md#periodic-spin-chains). Each term contains the projector on the sector, and the two Hamiltonians are different: the sum is in general not the exponential of a quadratic form, and Wick's theorem does not hold for it. An exception is $\beta = 0$, where the sum of the two projectors is 1. `GaussianState.thermal(H, beta)` for the Hamiltonian of one sector is the Gaussian state $e^{-\beta H^{(p)}} / \mathrm{Tr} \, e^{-\beta H^{(p)}}$, without the projector: it contains states of both parities, and the eigenstates of $H^{(p)}$ with the parity $1 - p$ are in general not eigenstates of the spin chain.

## Parity, purity and overlap

### Parity

From $\sigma^z_j = -i a_j b_j$ the parity is the ordered product of all the Majorana operators, $P = \prod_j \sigma^z_j = (-i)^L \gamma_0 \gamma_1 \cdots \gamma_{2L-1}$. By [Wick's theorem](correlations.md#wicks-theorem) the average of the product is $\mathrm{Pf} \, \Gamma = \mathrm{Pf} (iM) = i^L \, \mathrm{Pf} \, M$, so that

$$
\langle P \rangle = \mathrm{Pf} \, M .
$$

Since $(\mathrm{Pf} \, M)^2 = \det M = \prod_q \lambda_q^2$, the absolute value of $\langle P \rangle$ is $\prod_q \lambda_q$. It is 1 for a pure state, which is therefore even or odd, and it vanishes if one of the $\lambda_q$ does.

### Overlap

For two Gaussian states $\rho_1$ and $\rho_2$ with the covariance matrices $M_1$ and $M_2$,

$$
\mathrm{Tr} \, \rho_1 \rho_2
= \sqrt{ \det \frac{1 - M_1 M_2}{2} }
= (-1)^L \, \mathrm{Pf} \left[ \frac{1}{\sqrt{2}} \begin{pmatrix} M_1 & 1 \\ -1 & -M_2 \end{pmatrix} \right].
$$

For a set $I$ of indices $m_1 < \dots < m_r$ let $\gamma_I = \gamma_{m_1} \cdots \gamma_{m_r}$, with $\gamma_I = 1$ for the empty set, and let $M_I$ be the block of $M$ with these rows and columns. The $4^L$ operators $\gamma_I$ are, up to phases, the products of Pauli matrices, hence $\mathrm{Tr} \, \gamma^\dagger_I \gamma_{I'} = 2^L \delta_{I I'}$ and

$$
\rho_2 = \frac{1}{2^L} \sum_I \mathrm{Tr}(\rho_2 \gamma^\dagger_I) \, \gamma_I ,
\qquad
\mathrm{Tr} \, \rho_1 \rho_2 = \frac{1}{2^L} \sum_I \langle \gamma_I \rangle_1 \langle \gamma_I \rangle_2^* .
$$

By Wick's theorem the average vanishes for odd $r$, and for $r = 2n$ it is $\langle \gamma_I \rangle = \mathrm{Pf} (i M_I) = i^n \, \mathrm{Pf} \, M_I$. The phases cancel in the product:

$$
\mathrm{Tr} \, \rho_1 \rho_2 = \frac{1}{2^L} \sum_I \mathrm{Pf} (M_1)_I \, \mathrm{Pf} (M_2)_I ,
$$

where the sum is over the sets with an even number of indices. We now show that this sum is a single Pfaffian. Consider the antisymmetric matrix

$$
\mathcal{M} = \begin{pmatrix} M_1 & 1 \\ -1 & -M_2 \end{pmatrix}
$$

of size $4L$, whose indices we call $m$ in the first half and $m'$ in the second, with $m = 0, \dots, 2L-1$. A Pfaffian takes the sign of the permutation when its rows and columns are permuted together. In the order $0, 0', 1, 1', \dots$ the index $m'$ has moved to the left of the $2L - 1 - m$ indices larger than $m$: the number of exchanges is $\sum_m (2L - 1 - m) = L (2L - 1)$, which has the parity of $L$, and the sign is $(-1)^L$. In a pairing that contributes to $\mathrm{Pf} \, \mathcal{M}$, an index $m$ is either paired with $m'$, with the matrix element 1, or with an index of the same half, since the other elements between the two halves vanish. Let $I$ be the set of the $m$ that are not paired with $m'$. The pairs $(m, m')$ are neighbors in the new order and can be removed without a change of sign. The indices that remain are those of $I$ in the two halves, in the order $m_1, m'_1, m_2, m'_2, \dots$. Moving the second half back to the right costs $r(r-1)/2$ exchanges, with $r = 2n$ even because the indices are paired within each half: the sign is $(-1)^{n(2n-1)} = (-1)^n$. The two halves are then separate, and the sum over their pairings is $\mathrm{Pf} (M_1)_I \, \mathrm{Pf} (-M_2)_I = (-1)^n \, \mathrm{Pf} (M_1)_I \, \mathrm{Pf} (M_2)_I$. The two factors $(-1)^n$ cancel, and

$$
\mathrm{Pf} \, \mathcal{M} = (-1)^L \sum_I \mathrm{Pf} (M_1)_I \, \mathrm{Pf} (M_2)_I .
$$

The factor $2^{-L}$ is that of the Pfaffian of $\mathcal{M} / \sqrt{2}$, a product of $2L$ matrix elements, which gives the second form of the overlap. For the first form, $(\mathrm{Pf} \, \mathcal{M})^2 = \det \mathcal{M} = \det (1 - M_1 M_2)$, since the two lower blocks of $\mathcal{M}$ commute. The square root is the positive one, because $\mathrm{Tr} \, \rho_1 \rho_2 = \mathrm{Tr} \, \rho_1^{1/2} \rho_2 \, \rho_1^{1/2}$ is the trace of a positive operator.

The library computes the determinant.

For two pure states the overlap is $|\langle \psi_1 | \psi_2 \rangle|^2$. The phase of $\langle \psi_1 | \psi_2 \rangle$ is not defined, since $M$ does not depend on the phase of the state.

### Purity

For $\rho_1 = \rho_2 = \rho$ we have $1 - M^2 = 1 + \Gamma^2$, with the eigenvalues $1 + \lambda_q^2$, each of them twice. Therefore

$$
\mathrm{Tr} \, \rho^2 = \prod_q \frac{1 + \lambda_q^2}{2} ,
$$

which is also the product over the modes of $p_q^2 + (1 - p_q)^2$ with $p_q = (1 + \lambda_q)/2$. It is between $2^{-L}$, for $M = 0$, and 1, for a pure state.

## Partial trace

Let $\mathcal{S}$ be a set of $\ell$ sites. The operators of the fermions of these sites are the functions of the $c_i$ and $c^\dagger_i$ with $i$ in $\mathcal{S}$. The reduced state $\rho_{\mathcal{S}}$ of the fermions is the density matrix of a chain of $\ell$ sites that gives the same averages as $\rho$ for all these operators, where the sites of $\mathcal{S}$ keep their order. It is unique, since the products $\gamma_I$ of the $2\ell$ Majorana operators of $\mathcal{S}$ are a basis of the operators of that chain. If $\rho$ is Gaussian, Wick's theorem gives these averages as Pfaffians of blocks of $\Gamma$, which are those of the Gaussian state with the covariance matrix

$$
M_{\mathcal{S}} = \big( M_{mn} \big)_{m, n \in \{ 2i, \, 2i+1 \, : \, i \in \mathcal{S} \}} .
$$

This state exists, since the singular values of $M_{\mathcal{S}}$ are not larger than 1: the bound on the [covariance matrices of states](#covariance-matrices-of-states) follows from $\langle d^\dagger_q d_q \rangle \ge 0$, and it holds also for the modes built only with the Majorana operators of $\mathcal{S}$. The reduced state is therefore Gaussian, and its covariance matrix is the block of $M$. Its singular values are in general smaller than 1 also if those of $M$ are 1: the reduced state of a pure state is in general mixed.

This is the partial trace of the fermions, which `ptrace` computes. If $\mathcal{S}$ is a block of neighboring sites, anywhere in the chain, $\rho_{\mathcal{S}}$ is also the reduced density matrix of the spins of the block, as derived for [the first sites](correlations.md#reduced-density-matrix) and for [the other blocks](correlations.md#other-blocks-and-the-string). For sites that are not neighbors the two differ in general. The simplest case is $\mathcal{S} = \{0, 2\}$ in a chain of three sites. For the spins the correlation of the two sites is

$$
\langle \sigma^x_0 \sigma^x_2 \rangle = - \langle b_0 a_1 b_1 a_2 \rangle
= M_{1,2} M_{3,4} - M_{1,3} M_{2,4} + M_{1,4} M_{2,3} ,
$$

while in $\rho_{\mathcal{S}}$, where the two sites are neighbors and there is no string between them, the same correlation is $-i \langle b_0 a_2 \rangle = M_{1,4}$. The two are equal if the site 1 is empty, that is $\sigma^z_1 = 1$: then $M_{2,3} = 1$ and the other elements with the indices 2 and 3 vanish. The correlations that do not contain the string, as $\langle \sigma^z_0 \sigma^z_2 \rangle$, are the same in the two states.

## References

1. M. Fagotti and P. Calabrese, *Entanglement entropy of two disjoint blocks in XY chains*, [arXiv:1003.1110](https://arxiv.org/abs/1003.1110).
2. M. Fagotti and F. H. L. Essler, *Reduced density matrix after a quantum quench*, [arXiv:1302.6944](https://arxiv.org/abs/1302.6944).
