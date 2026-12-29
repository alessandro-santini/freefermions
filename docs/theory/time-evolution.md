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

In a ramp each step takes the Hamiltonian constant, with its value at the middle of the step, so that each step is unitary. The exact propagator of a step differs from the exponential of $-2i \int \mathcal{H}(t) \, dt$ by terms of order $dt^3$, which contain the commutators of $\mathcal{H}$ at different times, and the value at the middle of the step gives the integral up to terms of order $dt^3$: both statements follow from the first two terms of the Magnus expansion, written [below](#one-step) for $N(t)$. The error at a fixed final time is therefore of order $dt^2$.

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

## Hamiltonians that depend on time

`sesolve` evolves any Gaussian state with a Hamiltonian $H(t)$ from the time $t_0$ to $t_0 + T$. A sudden quench and a ramp are special cases: $H$ is constant for the first, and $H(t) = (1 - s) H_0 + s H_1$ for the second.

### Equation for the Majorana operators

The equation of the [propagator](#evolution-of-the-quasiparticles) and the definition $Q(t) = 2 D^\dagger \, \mathcal{U}(t) \, D$ give, with $2 D D^\dagger = 1$,

$$
\frac{dQ}{dt} = 2 D^\dagger \left( -2i \, \mathcal{H}(t) \right) \mathcal{U}(t) \, D = N(t) \, Q(t) ,
\qquad
N(t) = 2 D^\dagger \left( -2i \, \mathcal{H}(t) \right) D .
$$

The matrix $N$ is anti-Hermitian, since $\mathcal{H}$ is Hermitian. It is also real: for a constant Hamiltonian $e^{Nt} = 2 D^\dagger e^{-2i\mathcal{H}t} D$ is the real matrix $Q(t)$ [found above](#evolution-of-the-covariance-matrix), and $N$ is its derivative at $t = 0$. Hence $N(t)$ is real and antisymmetric, linear in the matrices $A$ and $B$ of $H(t)$, and the exponential of a combination of its values with real coefficients is a real orthogonal matrix. In terms of $M$ the equation is $dM/dt = [N(t), M]$.

Explicitly, $H = \Psi^\dagger \mathcal{H} \Psi = \gamma^T D^\dagger \mathcal{H} D \, \gamma$, since the $\gamma_m$ are Hermitian, and $D^\dagger \mathcal{H} D = \frac{i}{4} N$. With the elements of $D$ this is

$$
H = \frac{i}{4} \sum_{mn} \gamma_m N_{mn} \gamma_n ,
$$

$$
\begin{aligned}
N_{2i,2j} &= 2 \, \mathrm{Im} \, (A_{ij} + B_{ij}) , & N_{2i,2j+1} &= 2 \, \mathrm{Re} \, (A_{ij} - B_{ij}) , \\
N_{2i+1,2j} &= -2 \, \mathrm{Re} \, (A_{ij} + B_{ij}) , & N_{2i+1,2j+1} &= 2 \, \mathrm{Im} \, (A_{ij} - B_{ij}) ,
\end{aligned}
$$

and the thermal state $e^{-\beta H} / Z$ is the Gaussian state with $W = i \beta N$.

If $H$ does not depend on time, $Q(t) = e^{N (t - t_0)}$ is computed from the eigenvectors of $\mathcal{H}$ and there is no time step.

### One step

Otherwise $Q$ is a product of steps. For a step of length $dt$, let $N_1$ and $N_2$ be the values of $N(t)$ at the two Gauss points of the step, $t_m \mp \frac{\sqrt{3}}{6} dt$, where $t_m$ is its middle. The step is

$$
Q_{dt} = e^{\Omega_2} e^{\Omega_1} ,
\qquad
\Omega_1 = dt \, ( r_+ N_1 + r_- N_2 ) , \quad
\Omega_2 = dt \, ( r_- N_1 + r_+ N_2 ) ,
\qquad
r_\pm = \frac{1}{4} \pm \frac{\sqrt{3}}{6} .
$$

It is orthogonal for any $dt$. If $N(t)$ is constant during the step, $\Omega_1 = \Omega_2 = N dt / 2$ and the step is exact. This is the fourth-order commutator-free propagator with two exponentials of Alvermann and Fehske [1]: eq. (38) in terms of the Legendre coefficients of the generator, and eq. (61) with the two Gauss points, where $r_\pm$ is written as $(3 \pm 2\sqrt{3})/12$. We derive its order by comparing the logarithms of $Q_{dt}$ and of the exact propagator of the step.

Let $N_m$, $N'_m$ and $N''_m$ be the values of $N(t)$ and of its derivatives at $t_m$. The logarithm of the exact propagator is given by the Magnus expansion. Its first term is the integral of $N$ over the step, and the second one contains the commutators at two times:

$$
\int N(t) \, dt = dt \, N_m + \frac{dt^3}{24} N''_m + O(dt^5) ,
$$

$$
\frac{1}{2} \int_{t_1 > t_2} [N(t_1), N(t_2)] \, dt_1 dt_2
= \frac{1}{2} \, [N'_m, N_m] \int_{t_1 > t_2} (t_1 - t_2) \, dt_1 dt_2 + O(dt^5)
= \frac{dt^3}{12} [N'_m, N_m] + O(dt^5) ,
$$

because the double integral of $t_1 - t_2$ is $dt^3 / 6$. The following terms are at least of order $dt^4$. There are no even powers of $dt$: if $dt$ changes its sign, with $t_m$ fixed, the propagator from the beginning to the end of the step becomes the one from the end to the beginning, which is its inverse, so that its logarithm is odd in $dt$. Therefore

$$
\log Q_{\text{exact}} = dt \, N_m + \frac{dt^3}{24} N''_m + \frac{dt^3}{12} [N'_m, N_m] + O(dt^5) .
$$

For the step, $N_{1,2} = N_m \mp \frac{\sqrt{3}}{6} dt \, N'_m + \frac{dt^2}{24} N''_m + O(dt^3)$, and with $r_+ + r_- = \frac{1}{2}$ and $r_+ - r_- = \frac{\sqrt{3}}{3}$

$$
\Omega_1 + \Omega_2 = \frac{dt}{2} (N_1 + N_2) = dt \, N_m + \frac{dt^3}{24} N''_m + O(dt^5) ,
\qquad
\Omega_2 - \Omega_1 = \frac{\sqrt{3}}{3} dt \, (N_2 - N_1) = \frac{dt^2}{3} N'_m + O(dt^4) .
$$

The Baker-Campbell-Hausdorff formula gives

$$
\log \left( e^{\Omega_2} e^{\Omega_1} \right)
= \Omega_1 + \Omega_2 + \frac{1}{2} [\Omega_2, \Omega_1] + \frac{1}{12} [\Omega_2 - \Omega_1, [\Omega_2, \Omega_1]] + \dots ,
$$

where $[\Omega_2, \Omega_1] = \frac{1}{2} [\Omega_2 - \Omega_1, \Omega_1 + \Omega_2] = \frac{dt^3}{6} [N'_m, N_m] + O(dt^5)$. The double commutator is of order $dt^2 \cdot dt^3$, and the following ones, which contain $[\Omega_2, \Omega_1]$ and at least two other factors of order $dt$, are of order $dt^5$ too. The logarithm of the step is then the same as that of the exact propagator up to terms of order $dt^5$: this is the error of one step, and the error at a fixed final time is of order $dt^4$.

### Length of the steps

Every step is computed twice, once with the length $dt$ and once as two steps of length $dt/2$. The error of the first is proportional to $dt^5$, hence that of the second is $2 \, (1/2)^5 = 1/16$ of it. The norm of their difference divided by 15 then estimates the error of the second, which is kept.

The errors of the steps can only add up. If $Q_1$ and $Q_2$ are the exact propagators of two steps and $\tilde{Q}_1$ and $\tilde{Q}_2$ the computed ones, all of them orthogonal, then

$$
\| \tilde{Q}_2 \tilde{Q}_1 - Q_2 Q_1 \|
\le \| (\tilde{Q}_2 - Q_2) \tilde{Q}_1 \| + \| Q_2 (\tilde{Q}_1 - Q_1) \|
= \| \tilde{Q}_2 - Q_2 \| + \| \tilde{Q}_1 - Q_1 \| .
$$

A step is accepted if its estimated error is smaller than $\mathtt{atol} \cdot dt / T$. The sum of the errors is then at most `atol`, and that of $M = Q M Q^T$ at most twice as large, because the singular values of $M$ do not exceed 1. The next length is $dt$ times $0.9 \, (\text{tolerance} / \text{error})^{1/4}$, and this factor is kept between 0.2 and 5. The exponent is $1/4$ and not $1/5$ because the tolerance is itself proportional to $dt$: the ratio of the error to the tolerance scales as $dt^4$. No step is longer than the option `max_step`, by default $T/100$, or than the distance from the next point of `tlist`.

This has three consequences:

- where $H$ is constant the difference vanishes, and every step is accepted. If $H$ is constant by pieces and jumps only at points of `tlist`, the evolution is exact for any `atol`;
- if $H$ jumps at another time, the steps become shorter and shorter until the jump is inside a step of negligible length. A jump between one end of a step and the nearest of its Gauss points would not change any of the values that are used. For this reason $N(t)$ is computed also next to the two ends, and compared with the polynomial of third degree through the four Gauss points of the two halves: a difference that is not small makes the step shorter;
- a pulse that falls between two of the points where $N(t)$ is computed is skipped. In units of the step these points are 0, 0.106, 0.211, 0.394, 0.606, 0.789, 0.894 and 1, and the largest distance between two of them is 0.21. With the default `max_step` only pulses shorter than $0.0021 \, T$ can be skipped. Their beginning and their end should be points of `tlist`, or `max_step` not longer than the pulse.

### Rounding errors

The rounding errors make a product of many steps less and less orthogonal, and the singular values of $M$ would move away from 1. The state at every time is computed from the initial one, $M(t) = Q(t) M(t_0) Q(t)^T$, and after each step $Q$ is replaced by

$$
Q + \frac{1}{2} Q \, (1 - Q^T Q) .
$$

If $Q = O \, (1 + S)$, with $O$ orthogonal and $S$ symmetric and small, this matrix is $O \, (1 + S) \left( 1 - S - \frac{1}{2} S^2 \right) = O \left( 1 - \frac{3}{2} S^2 - \frac{1}{2} S^3 \right)$: the deviation becomes quadratic, below the machine precision. This costs two products of matrices, out of more than 30 for one step. A pure state then stays pure for any number of steps. The other rounding errors, which rotate $Q$ and do not change the purity, still add up.

The rounding errors limit also the estimate of the error of a step. Those of $N \, dt$, and those of the time $t$ in $N(t)$, are proportional to $dt$, as the largest error accepted in a step: over a very long time, or at a very late one, they would exceed it at any length. An estimate at the level of these errors is therefore taken as zero, and the step is accepted. The final error is then larger than `atol`: with couplings of order one, about $10^{-5}$ for $T = 10^{10}$.

## References

1. A. Alvermann and H. Fehske, *High-order commutator-free exponential time-propagation of driven quantum systems*, [arXiv:1102.5071](https://arxiv.org/abs/1102.5071).
