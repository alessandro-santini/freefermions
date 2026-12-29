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

A step is accepted if its estimated error is smaller than $\mathtt{atol} \cdot dt / T$. The sum of the errors is then at most `atol`, and that of $M = Q M Q^T$ at most twice as large, because the singular values of $M$ do not exceed 1. The next length is $dt$ times $0.9 \, (\text{tolerance} / \text{error})^{1/4}$, and this factor is kept between 0.2 and 5. No step is longer than the option `max_step`, by default $T/100$, or than the distance from the next point of `tlist`.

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

## Periodic drives

Let $H(t + T) = H(t)$, and let each period begin at $t_0$. `Floquet` computes the propagator of one period with the integrator of the [previous section](#hamiltonians-that-depend-on-time), and diagonalizes it. We call it $\mathcal{U}_T$ on the vectors $w = (u, v)$, and $Q_T = 2 D^\dagger \, \mathcal{U}_T \, D$ on the Majorana operators. All the periods have the same propagator, so that

$$
M(t_0 + n T) = Q_T^n \, M(t_0) \, (Q_T^n)^T .
$$

The periodicity is an assumption: $H(t)$ is computed only in the first period. If the period begins at another time $t_0'$, the propagator is $Q' Q_T \, Q'^T$, where $Q'$ is the propagator from $t_0$ to $t_0'$, the same as from $t_0 + T$ to $t_0' + T$: the eigenvalues do not change, and the eigenvectors are multiplied by $Q'$.

### Quasienergies

The matrix $\mathcal{U}_T$ is unitary. We write its eigenvalues as

$$
\mathcal{U}_T \, w_k = e^{-2 i \mu_k T} \, w_k = e^{-i \theta_k} \, w_k ,
\qquad
\theta_k = 2 \mu_k T .
$$

Since $\mathcal{U}_T \bar{w} = \overline{\mathcal{U}_T w}$, the partner $\bar{w}_k$ has the eigenvalue $e^{+i \theta_k}$. As for a constant Hamiltonian, the vectors $w_k$ of $L$ pairs define the quasiparticles $\eta_k = w_k^\dagger \Psi$. Let $\mathcal{V}$ be the propagator of the many-body states over one period, $|\psi(t_0 + T)\rangle = \mathcal{V} |\psi(t_0)\rangle$. If $\eta_k$ annihilates a state, $\mathcal{V} \eta_k \mathcal{V}^\dagger$ annihilates it after one period, and by the [evolution of the quasiparticles](#evolution-of-the-quasiparticles)

$$
\mathcal{V} \, \eta_k \, \mathcal{V}^\dagger = \left( \mathcal{U}_T \, w_k \right)^\dagger \Psi = e^{i \theta_k} \, \eta_k ,
\qquad
\mathcal{V} \, \eta^\dagger_k \, \mathcal{V}^\dagger = e^{-i \theta_k} \, \eta^\dagger_k .
$$

The vacuum of the $\eta_k$ is therefore left unchanged by $\mathcal{V}$, up to a phase, and each filled mode multiplies the phase by $e^{-i \theta_k} = e^{-i (2 \mu_k) T}$. The energy of one excitation is $2 \mu_k$, as $2 \varepsilon_k$ for a constant Hamiltonian. It is defined only up to multiples of $2\pi/T$, and we fold it into $(-\pi/T, \pi/T]$. The attribute `quasienergies` holds these folded excitation energies $2 \mu_k = \theta_k / T$, and not $\mu_k$. In each pair one of the two vectors has $\theta$ between 0 and $\pi$, and the other the opposite, or the same one if $\theta$ is 0 or $\pi$. We call $w_k$ the first: the $L$ quasienergies are between 0 and $\pi / T$.

The operator $H_F = \sum_k \mu_k (2 \eta^\dagger_k \eta_k - 1)$ acts on the $\eta_k$ as one period does, hence $\mathcal{V} \, e^{i H_F T}$ commutes with all the $\gamma_m$ and is a number, of modulus 1. This number is real. The traceless quadratic Hamiltonians are real combinations of the Hermitian operators $i \gamma_m \gamma_n$ with $m < n$, so that $-i H$ is a real combination of the products $\gamma_m \gamma_n$, and $\mathcal{V}$ and $e^{i H_F T}$ are real combinations of products of the $\gamma_m$, which are linearly independent. Therefore

$$
\mathcal{V} = \pm \, e^{-i H_F T} .
$$

The sign cannot be found from $Q_T$, which is quadratic in $\mathcal{V}$, and it would change if one $\mu_k$ were replaced by $\mu_k + \pi/T$, which is the same mode. The quasienergy of a many-body state is thus known only up to $\pi / T$ from $\theta_k$, while the differences between two states are sums of $\pm 2\mu_k$, known up to $2\pi/T$ as they should be. The library gives only the quantities of the single modes.

### Choice of the filled modes

The $2^L$ states $\prod_k (\eta^\dagger_k)^{n_k} |0\rangle$ are left unchanged by each period. With the vectors $y_k = 2 D^\dagger w_k$ and the [formula for independent quasiparticles](gaussian-states.md#occupations-of-the-quasiparticles), their covariance matrix is

$$
M_{mn} = \sum_k (1 - 2 n_k) \; \mathrm{Im} \left( y_{mk} \, y^*_{nk} \right),
\qquad n_k = 0, 1 .
$$

None of them is a ground state. A folded energy has no lowest value, and the vacuum above depends only on the convention that $\theta_k$ is between 0 and $\pi$. For a constant $H$ with $\pi/T < 2 \varepsilon_k < 2\pi/T$ the angle $2 \varepsilon_k T$ is larger than $\pi$: the vector with $\theta$ between 0 and $\pi$ is the partner, with the quasienergy $2\pi/T - 2\varepsilon_k$, and in the ground state of $H$ this mode is filled. For this reason `mode_state(filled)` has no default. The modes can be chosen, for example, from the average of some Hamiltonian: it is linear in $M$, hence a constant plus a sum over the filled modes.

Each filled mode changes the sign of the parity, $\langle P \rangle = \mathrm{Pf} \, M$. In a periodic chain, where $H(t)$ is the Hamiltonian of the sector $p$, only the states with $\langle P \rangle = (-1)^p$ are states of the spin chain, as for the [eigenstates of a constant Hamiltonian](models.md#parity-of-the-eigenstates).

### Modes at 0 and at $\pi/T$

If $\theta_k$ is 0 or $\pi$, $w_k$ and its partner have the same eigenvalue, and an eigenvector is not automatically orthogonal to its partner. On the Majorana operators the partner of $y$ is $y^*$, and the eigenvalues 1 and $-1$ of the real matrix $Q_T$ have real eigenvectors. Both numbers of eigenvectors are even: the other eigenvalues come in pairs $e^{\pm i \theta}$, and $\det Q_T = 1$ because $Q(t)$ is continuous and begins from 1. As for the [zero modes](hamiltonians.md#zero-modes) of a Hamiltonian, two orthonormal real eigenvectors $x_1$ and $x_2$ with the same eigenvalue give the mode $y = x_1 + i x_2$, with $y^\dagger y = 2$ and $y^T y = 0$. A state that has some of these modes filled depends on how the pairs are chosen. A mode at $\pi / T$ has the phase $-1$ at each period: a superposition of two states that differ by its occupation returns to itself after two periods and not after one, up to a phase.

The open Ising chain driven in two steps is an example that can be solved. During $t_1$ only the bonds act, $H = -J \sum_i \sigma^x_i \sigma^x_{i+1} = i J \sum_i b_i a_{i+1}$, and then during $t_2$ only the field, $H = -h \sum_i \sigma^z_i = i h \sum_i a_i b_i$. Each term involves two Majorana operators, and it rotates them by the angle $2 J t_1$ or $2 h t_2$, with the notation $\theta_h = 2 h t_2$ for the second, between 0 and $\pi$. If $2 J t_1 = \pi$, the bonds change the sign of all the Majorana operators except $a_0$ and $b_{L-1}$, which are in no bond. The field then acts on each site alone, so that $Q_T$ is made of $2 \times 2$ blocks. With $r$ the rotation by $\theta_h$:

- on the sites from 1 to $L - 2$ the block is $-r$, with the eigenvalues $-e^{\pm i \theta_h}$, that is $\theta_k = \pi - \theta_h$;
- on the site 0 it is $r$ times the diagonal matrix with the elements $1, -1$. Its determinant is $-1$ and its trace vanishes, hence its eigenvalues are 1 and $-1$ for any $\theta_h$. The same holds on the site $L - 1$.

The eigenvector with the eigenvalue 1 on the first site and that on the last one form a mode with the quasienergy 0, and the two with the eigenvalue $-1$ a mode with the quasienergy $\pi / T$. Away from $2 J t_1 = \pi$ the two modes remain, at a distance from 0 and from $\pi / T$ that decreases quickly with $L$. For $2 J t_1 = 2.8$ and $2 h t_2 = 1.4$, `Floquet` gives:

| $L$ | $\theta$ of the first mode | $\pi - \theta$ of the last mode |
|---|---|---|
| 4 | $3.0 \cdot 10^{-3}$ | $8.1 \cdot 10^{-3}$ |
| 8 | $1.3 \cdot 10^{-6}$ | $1.4 \cdot 10^{-5}$ |
| 12 | $5.9 \cdot 10^{-10}$ | $2.5 \cdot 10^{-8}$ |
| 16 | $2.6 \cdot 10^{-13}$ | $4.4 \cdot 10^{-11}$ |

while the angles of the other modes are between 1.4 and 2.1.

### Many periods

The eigenvectors give the power directly,

$$
\left( Q_T^n \right)_{mn'} = \mathrm{Re} \sum_k e^{-i n \theta_k} \, y_{mk} \, y^*_{n'k} ,
$$

at a cost that does not depend on $n$. If the $y_k$ and the $y^*_k$ are orthogonal to each other up to the machine precision, this matrix is orthogonal for any $n$, and a pure state stays pure. The error of $\theta_k$, about $10^{-15}$, is multiplied by $n$. For two constant pieces with random complex matrices and $L = 10$, the largest error of an element of $M$, against the same powers with 50 digits, is $4 \cdot 10^{-13}$ after $10^3$ periods and $5 \cdot 10^{-10}$ after $10^6$, while $M M^T$ differs from 1 by less than $10^{-14}$. If $H(t)$ is not constant by pieces, the error of $Q_T$, at most `atol`, is multiplied by $n$ too, and it is usually the larger one.

### Computing the modes

An algorithm for general matrices would not give orthogonal pairs $y_k$, $y^*_k$ when the $\theta_k$ are close to each other, to 0 or to $\pi$. We use instead the Cayley transforms

$$
X_0 = (1 + Q_T)^{-1} (1 - Q_T) ,
\qquad
X_\pi = (Q_T - 1)^{-1} (Q_T + 1) .
$$

They are real, and antisymmetric because $Q_T^T = Q_T^{-1}$. They have the eigenvectors of $Q_T$, with the eigenvalues

$$
\frac{1 - e^{-i \theta}}{1 + e^{-i \theta}} = i \tan \frac{\theta}{2} ,
\qquad
\frac{e^{-i \theta} + 1}{e^{-i \theta} - 1} = i \cot \frac{\theta}{2} .
$$

The first one diverges at $\theta = \pi$ and the second at $\theta = 0$. The space is therefore divided in two parts, with $\cos \theta$ above and below a number $c$ between $-1/2$ and $1/2$. They are found from the eigenvectors of the symmetric matrix $(Q_T + Q_T^T)/2$, whose eigenvalues are $\cos \theta_k$. The number $c$ is in the middle of the largest interval without eigenvalues, so that the two parts are well separated. With $X_0$ in the first part and $X_\pi$ in the second the eigenvalues are not larger than $\tan(\pi/3) = \sqrt{3}$ in modulus, and the errors stay at the level of the machine precision.

An antisymmetric matrix $X$ is then diagonalized through the Hermitian matrix $-iX$, whose eigenvalues are $\pm x_k$. The computed eigenvectors are orthogonal to each other, but the one of $-x_k$ is the complex conjugate of the one of $x_k$ only up to an error of the order of the machine precision times $\|X\| / x_k$. We keep the eigenvectors with $x_k > \|X\| / 10$, for which this error is small, together with their conjugates, and repeat the calculation with $X$ restricted to the real space orthogonal to them, where its norm is smaller. When nothing is left but $X = 0$, any real orthonormal vectors form the pairs. In this way modes at 0 and at $\pi$, exact or at any small distance, need no threshold.

## References

1. A. Alvermann and H. Fehske, *High-order commutator-free exponential time-propagation of driven quantum systems*, [arXiv:1102.5071](https://arxiv.org/abs/1102.5071).
