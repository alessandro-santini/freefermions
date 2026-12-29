# Time evolution

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, $A$ and $B$ are the matrices of the quadratic Hamiltonian $H$, and $\mathcal{H}$ is its Bogoliubov-de Gennes matrix: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\Psi$ is the column vector of the $c_i$ and the $c^\dagger_i$, $\eta_k$ are the quasiparticle operators, defined by the matrices $U$ and $V$, with the energies $\varepsilon_k$, and $\bar{w}$ is the partner of a vector $w$: see [Bogoliubov transformation](hamiltonians.md#bogoliubov-transformation).
- $G$ and $F$ are the normal and anomalous correlation matrices, and $C$ is the matrix of the correlations of $\Psi$: see [Correlation matrices](gaussian-states.md#correlation-matrices).
- $\gamma_m$ are the Majorana operators, $M$ is their covariance matrix and $\Gamma = i M$: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $P$ is the fermion parity, and $\langle P \rangle = \mathrm{Pf} \, M$: see [Parity](gaussian-states.md#parity).

After a sudden quench from $H_0$ to $H_1$ the state is $|\psi(t)\rangle = e^{-i H_1 t} |\psi_0\rangle$, where $|\psi_0\rangle$ is the ground state of $H_0$ and $\hbar = 1$. The Bogoliubov matrices evolve as

$$
\begin{pmatrix} U(t) \\ V(t) \end{pmatrix}
= R e^{-2 i E t} R^\dagger \begin{pmatrix} U(0) \\ V(0) \end{pmatrix},
$$

where the columns of $R$ are the eigenvectors of the Bogoliubov-de Gennes matrix of $H_1$ and $E$ is the diagonal matrix of its eigenvalues.

For a ramp of duration $T$ the Hamiltonian is $H(t) = (1 - s) H_0 + s H_1$, where $s = t/T$ for the linear schedule and $s = [1 - \cos(\pi t / T)]/2$ for the cosine schedule. Each step of length $dt$ applies the evolution above with the Hamiltonian at the middle of the step.

## Heisenberg equations

For the [quadratic Hamiltonian](hamiltonians.md#quadratic-hamiltonians) and every site $l$,

$$
[H, c_l] = -2 \sum_j \left( A_{lj} c_j + B_{lj} c^\dagger_j \right),
$$

which follows from $[c^\dagger_i c_j - c_j c^\dagger_i, c_l] = -2 \delta_{il} c_j$, $[c^\dagger_i c^\dagger_j, c_l] = \delta_{jl} c^\dagger_i - \delta_{il} c^\dagger_j$, $[c_j c_i, c_l] = 0$ and the antisymmetry of $B$. Its adjoint is $[H, c^\dagger_l] = 2 \sum_j (A^*_{lj} c^\dagger_j + B^*_{lj} c_j)$. Together they read

$$
[H, \Psi_a] = -2 \sum_b \mathcal{H}_{ab} \Psi_b .
$$

## Evolution of the quasiparticles

Let the state $|\psi(t)\rangle$ evolve with a quadratic Hamiltonian that may depend on time, $i \, d|\psi\rangle / dt = H(t) |\psi\rangle$, and let the initial state be the vacuum of the quasiparticles $\eta_k$ with the matrices $U(0)$ and $V(0)$. We look for operators of the same form that annihilate the state at all times,

$$
\eta_k(t) = \sum_i \left[ U^*_{ik}(t) \, c_i + V^*_{ik}(t) \, c^\dagger_i \right] = w_k(t)^\dagger \Psi ,
\qquad
\eta_k(t) |\psi(t)\rangle = 0 ,
$$

where $w_k(t)$ is the column $k$ of the matrix with blocks $U(t)$ and $V(t)$. The vector $\eta_k(t) |\psi(t)\rangle$ vanishes at $t = 0$, and

$$
i \frac{d}{dt} \Big( \eta_k(t) |\psi(t)\rangle \Big)
= H(t) \, \eta_k(t) |\psi(t)\rangle
+ \Big( i \frac{d \eta_k(t)}{dt} - [H(t), \eta_k(t)] \Big) |\psi(t)\rangle .
$$

If the last bracket vanishes, this vector obeys the Schrödinger equation with a vanishing initial condition, hence it vanishes at all times. By the [Heisenberg equations](#heisenberg-equations) above,

$$
[H(t), w_k^\dagger \Psi] = -2 \, w_k^\dagger \mathcal{H}(t) \Psi = \left( -2 \, \mathcal{H}(t) \, w_k \right)^\dagger \Psi ,
$$

so that the bracket vanishes if

$$
i \frac{d}{dt} \begin{pmatrix} U(t) \\ V(t) \end{pmatrix}
= 2 \, \mathcal{H}(t) \begin{pmatrix} U(t) \\ V(t) \end{pmatrix}.
$$

We write the solution with the propagator $\mathcal{U}(t)$, the unitary $2L \times 2L$ matrix such that

$$
i \frac{d \, \mathcal{U}(t)}{dt} = 2 \, \mathcal{H}(t) \, \mathcal{U}(t) ,
\qquad
\mathcal{U}(0) = 1 ,
\qquad
\begin{pmatrix} U(t) \\ V(t) \end{pmatrix} = \mathcal{U}(t) \begin{pmatrix} U(0) \\ V(0) \end{pmatrix}.
$$

The partners evolve in the same way: from $\mathcal{H} \bar{w} = -\overline{\mathcal{H} w}$, if $w(t)$ is a solution, so is $\bar{w}(t)$. The matrix of the $w_k(t)$ and of their partners is therefore $\mathcal{U}(t)$ times its initial value and remains unitary, so that the $\eta_k(t)$ obey the anticommutation relations of quasiparticles at all times. The state at time $t$ is the vacuum of the quasiparticles defined by $U(t)$ and $V(t)$, and its correlation matrices are $G(t) = V^*(t) V^T(t)$ and $F(t) = V^*(t) U^T(t)$. The factor 2 is the same as in the energy $2 \varepsilon_k$ of one quasiparticle.

For a constant Hamiltonian $H_1$, whose Bogoliubov-de Gennes matrix we call $\mathcal{H}_1$, the propagator is $\mathcal{U}(t) = e^{-2i \mathcal{H}_1 t}$. With $\mathcal{H}_1 = R E R^\dagger$ we have $\mathcal{U}(t) = R e^{-2iEt} R^\dagger$, which is the formula above, and it does not depend on the choice of the eigenvectors in a degenerate subspace.

In a ramp each step takes the Hamiltonian constant, with its value at the middle of the step, so that each step is unitary. The exact propagator of a step differs from the exponential of $-2i \int \mathcal{H}(t) \, dt$ by terms of order $dt^3$, which contain the commutators of $\mathcal{H}$ at different times, and the value at the middle of the step gives the integral up to terms of order $dt^3$. The error at a fixed final time is therefore of order $dt^2$.

## Evolution of the correlations

The correlations of any initial state, pure or mixed, evolve with the same propagator. For a density matrix with $i \, d\rho / dt = [H(t), \rho]$, the average of an operator $X$ obeys $d \langle X \rangle / dt = i \langle [H(t), X] \rangle$. With the [Heisenberg equations](#heisenberg-equations) above and their adjoint, $[H, \Psi^\dagger_b] = 2 \sum_c \Psi^\dagger_c \mathcal{H}_{cb}$, the matrix $C_{ab} = \langle \Psi_a \Psi^\dagger_b \rangle$ obeys

$$
\frac{dC}{dt} = -2i \, [\mathcal{H}(t), C] ,
\qquad
C(t) = \mathcal{U}(t) \, C(0) \, \mathcal{U}(t)^\dagger .
$$

For a vacuum, $C$ is the product of the matrix with blocks $U$ and $V$ and its adjoint, and this is the evolution of $U$ and $V$ found [above](#evolution-of-the-quasiparticles).

## Evolution of the covariance matrix

The state stays Gaussian: with $\rho(t) = e^{-iHt} \rho \, e^{iHt}$ the operator $e^{-iHt}$ transforms the $\gamma_m$ in the exponent of $\rho$ into linear combinations of them. It is enough to know the evolution of its [covariance matrix](gaussian-states.md#covariance-matrix) $M$, or of $\Gamma = iM$. We use the matrix $D$ of the [relation between the fermions and the Majorana operators](gaussian-states.md#occupations-of-the-quasiparticles), $\Psi = D \gamma$ with $D D^\dagger = D^\dagger D = 1/2$ and $C = D (1 + \Gamma) D^\dagger$. The evolution of $C$ gives

$$
1 + \Gamma(t) = 4 \, D^\dagger \, \mathcal{U}(t) \, D \, (1 + \Gamma) \, D^\dagger \, \mathcal{U}(t)^\dagger D
= Q(t) \, (1 + \Gamma) \, Q(t)^\dagger ,
\qquad
Q(t) = 2 \, D^\dagger \, \mathcal{U}(t) \, D .
$$

The matrix $Q(t)$ is unitary, since $Q Q^\dagger = 4 D^\dagger \mathcal{U} D D^\dagger \mathcal{U}^\dagger D = 2 D^\dagger D = 1$. It is also real. For a vector $w$ and $y = 2 D^\dagger w$ we have $Q y = 2 D^\dagger \mathcal{U} w$, and the partner $\bar{w}$ has the components $2 D^\dagger \bar{w} = y^*$. We found above that the partners evolve in the same way, $\mathcal{U} \bar{w} = \overline{\mathcal{U} w}$, hence $Q y^* = (Q y)^*$ for every $y$. Therefore $Q$ is a real orthogonal matrix and

$$
M(t) = Q(t) \, M \, Q(t)^T .
$$

For a constant Hamiltonian, whose eigenvectors $w_k$ and $\bar{w}_k$ have the components $y_k$ and $y^*_k$ on the Majorana operators, $\mathcal{U}(t) = R e^{-2iEt} R^\dagger$ gives

$$
Q_{mn}(t) = \mathrm{Re} \sum_k e^{-2 i \varepsilon_k t} \, y_{mk} \, y^*_{nk} ,
$$

which is exact and does not need a time step. In the computer the phases $\varepsilon_k t$ have a relative rounding error of the order of the machine precision, about $10^{-16}$, and the computed matrix is orthogonal only up to the square of $10^{-16} \max_k \varepsilon_k t$: a pure state loses purity visibly when $\max_k \varepsilon_k t$ is larger than about $10^9$. In exact arithmetic the singular values of $M$ do not change, hence neither does the purity of the state. Since $Q(t)$ is continuous and $Q(0) = 1$, its determinant is 1, and the parity $\langle P \rangle = \mathrm{Pf} (Q M Q^T) = \det Q \; \mathrm{Pf} \, M$ is conserved.
