# Open systems

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, $H$ is a quadratic Hamiltonian and $\mathcal{H}$ its Bogoliubov-de Gennes matrix: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^z_i$ and $\sigma^\pm_i$ are operators of the spin on the site $i$, and $K_i$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $o_i$ is the outcome of a measurement of $\sigma^z_i$, 1 or $-1$: see [Measurements](measurements.md).
- $P$ is the fermion parity, and $H^{(p)}$ is the quadratic Hamiltonian of the sector $p$ of a periodic chain: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in one list, and $M$ is their covariance matrix: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $N(t)$ is the generator of the evolution of the $\gamma_m$, real and antisymmetric: see [Equation for the Majorana operators](time-evolution.md#equation-for-the-majorana-operators).

A chain that exchanges fermions with its environment is described by a density matrix that obeys the Lindblad equation

$$
\frac{d\rho}{dt} = -i \, [H(t), \rho]
+ \sum_k \left( L_k \, \rho \, L^\dagger_k - \frac{1}{2} \{ L^\dagger_k L_k, \rho \} \right) .
$$

We take a quadratic $H$ and jump operators $L_k$ that are linear in the fermions and do not depend on time,

$$
L_k = \sum_j \left( u_{kj} \, c_j + v_{kj} \, c^\dagger_j \right) = \sum_m l_{km} \gamma_m ,
\qquad
l_{k,2j} = \frac{u_{kj} + v_{kj}}{2} , \quad
l_{k,2j+1} = \frac{i \, (u_{kj} - v_{kj})}{2} ,
$$

where the numbers $l_{km}$ follow from $c_j = (a_j + i b_j)/2$. The rate of the process is included in $u$ and $v$: the loss of fermions from the site $j$ with the rate $g$ is $L = \sqrt{g} \, c_j$, and the gain is $L = \sqrt{g} \, c^\dagger_j$. `mesolve` computes the evolution of any Gaussian state, and `steadystate` its limit at long times. The decay of a spin and the dephasing of a site are not of this form: for them `mcsolve` computes an average over [quantum trajectories](#quantum-trajectories). The results for linear jump operators are those of Bravyi and König [1] and of Barthel and Zhang [2], derived here in our conventions.

## The state stays Gaussian

A Lindblad equation is the limit of many short collisions with modes of the environment. Let $f$ be one fermionic mode of the environment, added at the end of the chain and initially empty, and let the two evolve for a time $dt$ with the Hamiltonian $H_{\text{int}} / \sqrt{dt}$, where

$$
H_{\text{int}} = f^\dagger L_k + L^\dagger_k f .
$$

Before the collision the state of the two is $\rho \, f f^\dagger$, since $f f^\dagger$ projects on the empty mode. After it,

$$
e^{-i \sqrt{dt} \, H_{\text{int}}} \, \rho \, f f^\dagger \, e^{i \sqrt{dt} \, H_{\text{int}}}
= \rho \, f f^\dagger - i \sqrt{dt} \, [H_{\text{int}}, \rho \, f f^\dagger]
+ dt \left( H_{\text{int}} \, \rho \, f f^\dagger H_{\text{int}} - \frac{1}{2} \{ H_{\text{int}}^2, \rho \, f f^\dagger \} \right) + O(dt^{3/2}) .
$$

Then the mode $f$ is traced out. The terms with an odd power of $\sqrt{dt}$ contain an odd number of operators $f$ and $f^\dagger$, and their trace on $f$ vanishes. For the others we use that $f^2 = 0$ and that $f$ anticommutes with $L_k$:

$$
H_{\text{int}}^2 = L^\dagger_k L_k \, f f^\dagger + L_k L^\dagger_k \, f^\dagger f ,
\qquad
H_{\text{int}} \, \rho \, f f^\dagger H_{\text{int}} = f^\dagger L_k \, \rho \, L^\dagger_k f = L_k \, \rho \, L^\dagger_k \, f^\dagger f .
$$

The second formula holds because $\rho$, as every Gaussian state, is a sum of products of an even number of $\gamma_m$: so is $L_k \, \rho \, L^\dagger_k$, and both commute with $f$ and $f^\dagger$. The trace on $f$ of $f f^\dagger$ and of $f^\dagger f$ is 1, hence the collision changes the state of the chain as

$$
\rho \;\to\; \rho + dt \left( L_k \, \rho \, L^\dagger_k - \frac{1}{2} \{ L^\dagger_k L_k, \rho \} \right) + O(dt^2) .
$$

For linear jump operators $H_{\text{int}}$ is a quadratic Hamiltonian, and the state before the collision, with $f$ empty, is Gaussian if $\rho$ is. The [evolution](time-evolution.md#evolution-of-the-covariance-matrix) keeps it Gaussian, and so does the [partial trace](gaussian-states.md#partial-trace) on $f$. The Lindblad evolution is the limit $dt \to 0$ of these collisions, one for each $L_k$, alternated with short evolutions with $H$, and the limit of a sequence of Gaussian states is Gaussian. This argument is that of Lemma 1 of [1]. It is therefore enough to know the evolution of $M$, whose singular values are at most 1 at all times.

## Equation for the covariance matrix

The average of an operator $O$ obeys

$$
\frac{d \langle O \rangle}{dt} = i \, \langle [H, O] \rangle
+ \frac{1}{2} \sum_k \langle L^\dagger_k [O, L_k] + [L^\dagger_k, O] \, L_k \rangle ,
$$

since $L^\dagger O L - \frac{1}{2} \{ L^\dagger L, O \} = \frac{1}{2} L^\dagger (O L - L O) + \frac{1}{2} (L^\dagger O - O L^\dagger) L$. For $O = \gamma_m \gamma_n$ the first term gives $dM/dt = [N, M]$, as derived in [Time evolution](time-evolution.md#equation-for-the-majorana-operators). For the others we use $\{\gamma_m, L_k\} = 2 l_{km}$:

$$
[\gamma_m \gamma_n, L_k] = \gamma_m \{\gamma_n, L_k\} - \{\gamma_m, L_k\} \gamma_n
= 2 \, ( l_{kn} \gamma_m - l_{km} \gamma_n ) ,
\qquad
[L^\dagger_k, \gamma_m \gamma_n] = 2 \, ( l^*_{km} \gamma_n - l^*_{kn} \gamma_m ) .
$$

We define the matrix

$$
\mathcal{J}_{mn} = \sum_k l_{km} \, l^*_{kn} ,
$$

which is Hermitian and positive semidefinite. Since $L^\dagger_k = \sum_p l^*_{kp} \gamma_p$, the sum over the jump operators is

$$
\sum_p \langle \mathcal{J}_{np} \gamma_p \gamma_m - \mathcal{J}_{mp} \gamma_p \gamma_n
+ \mathcal{J}_{pm} \gamma_n \gamma_p - \mathcal{J}_{pn} \gamma_m \gamma_p \rangle .
$$

We insert $\langle \gamma_p \gamma_m \rangle = \delta_{pm} + i M_{pm}$. The four Kronecker deltas give $2 \, (\mathcal{J}_{nm} - \mathcal{J}_{mn}) = -4 i \, \mathrm{Im} \, \mathcal{J}_{mn}$, because $\mathcal{J}^T = \mathcal{J}^*$. The other terms are the element $mn$ of

$$
i \left[ (\mathcal{J} M)^T - \mathcal{J} M + (M \mathcal{J})^T - M \mathcal{J} \right]
= -i \left[ M (\mathcal{J}^* + \mathcal{J}) + (\mathcal{J}^* + \mathcal{J}) M \right]
= -2 i \left( M \, \mathrm{Re} \, \mathcal{J} + \mathrm{Re} \, \mathcal{J} \, M \right) ,
$$

where we used $M^T = -M$. The left-hand side is $d \langle \gamma_m \gamma_n \rangle / dt = i \, dM_{mn}/dt$. Together with the Hamiltonian,

$$
\frac{dM}{dt} = X M + M X^T - 4 \, \mathrm{Im} \, \mathcal{J} ,
\qquad
X = N - 2 \, \mathrm{Re} \, \mathcal{J} .
$$

The matrix $X$ is real, and it is in general not normal: its eigenvectors are not orthogonal, and they may not even be a basis. The symmetric matrix $X + X^T = -4 \, \mathrm{Re} \, \mathcal{J}$ has no positive eigenvalues, since $\mathrm{Re} \, \mathcal{J} = \frac{1}{2} (\mathcal{J} + \mathcal{J}^*)$ is positive semidefinite.

This is eq. (32) of [1], where the Lindblad equation has a factor 2, so that $\mathcal{J}$ is twice their matrix, and where the operators $b_j$ and the covariance matrix are defined with the opposite sign. It is also eq. (3) of [2], with the matrices of their eq. (15). There the Majorana operators are $a_j / \sqrt{2}$ and $-b_j / \sqrt{2}$, in another order: apart from the order and the signs, $\mathcal{J}$ is half of their matrix $B$, and $M$ is $-2$ times their $\Gamma$.

### Loss and gain

For $L = \sqrt{g} \, c_j$ the only elements of $\mathcal{J}$ different from zero are those of the block of the site $j$, and for the gain $L = \sqrt{g} \, c^\dagger_j$ they are the complex conjugates:

$$
\frac{g}{4} \begin{pmatrix} 1 & -i \\ i & 1 \end{pmatrix}
\quad \text{(loss)},
\qquad
\frac{g}{4} \begin{pmatrix} 1 & i \\ -i & 1 \end{pmatrix}
\quad \text{(gain)}.
$$

With both, at the rates $g_-$ and $g_+$, and without $H$, the equation for $M_{2j,2j+1} = 1 - 2 \langle n_j \rangle$, where here $n_j = c^\dagger_j c_j$, is

$$
\frac{d}{dt} M_{2j,2j+1} = -(g_- + g_+) \, M_{2j,2j+1} + g_- - g_+ ,
\qquad \text{that is} \qquad
\frac{d \langle n_j \rangle}{dt} = -g_- \langle n_j \rangle + g_+ \left( 1 - \langle n_j \rangle \right) .
$$

## Solution

For a constant $H$, let $Q(t) = e^{Xt}$. The solution of the equation with the initial value $M$ is

$$
M(t) = Q(t) \, M \, Q(t)^T + M_0(t) ,
\qquad
M_0(t) = -4 \int_0^t Q(s) \; \mathrm{Im} \, \mathcal{J} \; Q(s)^T \, ds ,
$$

because $M_0(0) = 0$ and, since $dQ/ds = X Q$,

$$
X M_0 + M_0 X^T = -4 \int_0^t \frac{d}{ds} \left[ Q(s) \; \mathrm{Im} \, \mathcal{J} \; Q(s)^T \right] ds
= \frac{dM_0}{dt} + 4 \, \mathrm{Im} \, \mathcal{J} .
$$

Without jump operators $Q(t)$ is the orthogonal matrix of the closed system. In general it is not orthogonal, but its singular values are at most 1: for any vector $y$, the square norm of $Q(t) \, y$ has the derivative $y^T Q^T (X + X^T) Q \, y \le 0$. The matrix $M_0(t)$ is itself a covariance matrix, that of the state that evolves from the maximally mixed one, $M = 0$.

### Computing the solution

The two matrices $Q$ and $M_0$ can be read from the exponential of $t$ times the $4L \times 4L$ matrix with the blocks $X$, $-4 \, \mathrm{Im} \, \mathcal{J}$, 0 and $-X^T$. This exponential also contains $e^{-X^T t}$, which grows with time while $M(t)$ is bounded: large numbers must cancel, and the digits are lost, as noted in section 6.1 of [1]. Let $\|X\|$ be the largest singular value of $X$. For random matrices with $L = 6$ and rates of order one, the error of $M_0$ is already $5 \cdot 10^{-11}$ when $\|X\| t = 34$.

The library uses instead that two evolutions in a row are again of the same form. If the pairs $(Q_1, M_1)$ and $(Q_2, M_2)$ describe the first and the second, together they give

$$
Q = Q_2 Q_1 , \qquad M_0 = Q_2 M_1 Q_2^T + M_2 .
$$

The two matrices are first computed for a time so short that $\|X\| t \le 1/4$. With $Y_1 = -4 \, \mathrm{Im} \, \mathcal{J}$, the derivatives of $M_0$ at $t = 0$ give its Taylor series

$$
M_0(t) = \sum_{n \ge 1} \frac{t^n}{n!} \, Y_n ,
\qquad
Y_{n+1} = X Y_n + Y_n X^T = X Y_n - (X Y_n)^T ,
$$

where the last form holds because the $Y_n$ are antisymmetric. The time is then doubled as many times as needed with the formula above, where the two evolutions are the same. Nothing grows, since the singular values of $Q$ and of $M_0$ are at most 1. This doubling is known for the integrals that appear in control theory [3], where the matrix in the place of $\mathrm{Im} \, \mathcal{J}$ is symmetric.

### Hamiltonians that depend on time

If $H$ depends on time, the evolution is a product of steps, the same as those of [`sesolve`](time-evolution.md#one-step). The derivation of their order uses only that the equation is linear. This is true here too: if $\mathbf{M}$ is the vector of the elements of $M$ and of the number 1, then $d\mathbf{M}/dt = \mathcal{G}(t) \, \mathbf{M}$, where $\mathcal{G}$ contains $X(t)$ and $\mathrm{Im} \, \mathcal{J}$. Let $N_1$, $N_2$, $\mathcal{G}_1$ and $\mathcal{G}_2$ be the values of $N$ and $\mathcal{G}$ at the two Gauss points, and $r_\pm = \frac{1}{4} \pm \frac{\sqrt{3}}{6}$. A step is the product of the exponentials of $dt \, (r_+ \mathcal{G}_1 + r_- \mathcal{G}_2)$ and of $dt \, (r_- \mathcal{G}_1 + r_+ \mathcal{G}_2)$. Only $N(t)$ depends on time, and $r_+ + r_- = \frac{1}{2}$: each exponential is the evolution for a time $dt/2$ with the same jump operators and with the constant generator

$$
2 \, (r_+ N_1 + r_- N_2)
\qquad \text{or} \qquad
2 \, (r_- N_1 + r_+ N_2) .
$$

Each step is therefore the evolution of an open system, it keeps the singular values of $M$ at most 1, and it is exact where $H$ is constant.

The error of a step is estimated as for `sesolve`, now for the pair $(Q, M_0)$. If $\delta Q$ and $\delta M_0$ are the errors of a step, that of $M(t)$ after the step is at most $2 \|\delta Q\| + \|\delta M_0\| \le \sqrt{5} \, ( \|\delta Q\|^2 + \|\delta M_0\|^2 )^{1/2}$ to first order, and the following steps do not make it larger, since they multiply it by matrices with singular values at most 1. If the sum of the estimates is smaller than `atol`, the error of $M$ at the last time is at most $\sqrt{5} \, \mathtt{atol}$.

## Steady state

A steady state has the covariance matrix $M_\infty$ that solves

$$
X M_\infty + M_\infty X^T = 4 \, \mathrm{Im} \, \mathcal{J} .
$$

The difference between $M(t)$ and $M_\infty$ is $Q(t) \, (M - M_\infty) \, Q(t)^T$. If all the eigenvalues of $X$ have a negative real part, then $Q(t) \to 0$: the steady state is unique, every Gaussian state relaxes to it, and

$$
M_\infty = \lim_{t \to \infty} M_0(t) .
$$

If $r$ is the smallest decay rate, that is the smallest distance of the eigenvalues of $X$ from the imaginary axis, the difference decreases as $e^{-2rt}$, or faster, up to powers of $t$ if the eigenvectors of $X$ are not a basis.

### Modes that are not damped

No eigenvalue of $X$ has a positive real part, because $Q(t)$ is bounded. Let an eigenvalue be imaginary, $X w = i \omega w$. Then $w^\dagger (X + X^T) \, w = (i\omega - i\omega) \, w^\dagger w = 0$, that is $w^\dagger \, \mathrm{Re} \, \mathcal{J} \, w = 0$, and since $\mathrm{Re} \, \mathcal{J}$ is positive semidefinite $\mathrm{Re} \, \mathcal{J} \, w = 0$. Two things follow:

- the jump operators do not act on this mode. From $w^\dagger (\mathcal{J} + \mathcal{J}^*) \, w = \sum_k ( |\sum_m l^*_{km} w_m|^2 + |\sum_m l_{km} w_m|^2 ) = 0$, the vectors $l_k$ have no component along $w$ or $w^*$. The mode evolves with $H$ alone and keeps the memory of the initial state;
- $N w = i \omega w$ and $X^T w = -i\omega w$: the mode is orthogonal to all the others, and it is an ordinary eigenvector, also when those of the damped modes are not a basis. A small error of $X$ then moves this eigenvalue by an amount of the same size and not larger.

That an imaginary eigenvalue has ordinary eigenvectors is part of Lemma 2.3 of [4].

The computed eigenvalues of $X$ have rounding errors. By the second point, those of the modes that are not damped have an error of about the machine precision, $2.2 \cdot 10^{-16}$, times $\|X\|$, and `steadystate` raises an error if the real part of one eigenvalue is above $-2L \cdot 2.2 \cdot 10^{-16} \, \|X\|$. A mode that is damped more slowly than this is refused in the same way, although its steady state is unique: the rounding errors of the state, discussed below, would be as large as the state itself. Without jump operators no mode is damped, and there is no unique steady state.

### Computing the steady state

The function computes $M_0(t)$ for $t = 1/\|X\|$ and doubles the time until $\|Q\|^2 < 10^{-16}$. The next doubling would change $M_0$ by $Q M_0 Q^T$, which is not larger than $\|Q\|^2$. In the numerical literature this is the squared Smith method [5]. It does not use the eigenvectors of $X$, so that it works also when they are not a basis.

The rounding errors of the first steps are amplified by the doublings, and one correction removes them. Let $M$ be the result. The difference $\delta M = M_\infty - M$ obeys

$$
X \, \delta M + \delta M \, X^T = - \left( X M + M X^T - 4 \, \mathrm{Im} \, \mathcal{J} \right) ,
$$

which is the equation of the steady state with the bracket in the place of $-4 \, \mathrm{Im} \, \mathcal{J}$. It is solved in the same way, and $\delta M$ is added to $M$.

The error that remains is that of the matrix $X$ itself. A small change $\delta X$ gives in the same way

$$
X \, \delta M + \delta M \, X^T = - \left( \delta X \, M_\infty + M_\infty \, \delta X^T \right) ,
\qquad
\delta M = \int_0^\infty Q(s) \left( \delta X \, M_\infty + M_\infty \, \delta X^T \right) Q(s)^T \, ds .
$$

Since $Q(s)$ decreases as $e^{-r s}$ and the singular values of $M_\infty$ are at most 1, $\delta M$ is of the order of $\|\delta X\| / r$. The rounding errors of $X$ are about $10^{-16} \, \|X\|$, so that the steady state is known with an error of about $10^{-16} \, \|X\| / r$. The function gives a warning when this is larger than $10^{-8}$.

## Loss of a fermion and decay of a spin

A spin down is a fermion, and the operator that turns it up is $\sigma^+_j = K_j \, c_j$. It is not linear in the fermions, because of the string $K_j = \prod_{k<j} \sigma^z_k$.

- On the first site $K_0 = 1$ and $\sigma^+_0 = c_0$.
- On the last site $K_{L-1} = P \, \sigma^z_{L-1}$, and $\sigma^z_{L-1} \, c_{L-1} = c_{L-1}$ because after $c_{L-1}$ the site is empty: hence $\sigma^+_{L-1} = P \, c_{L-1}$. In the Lindblad equation $\sigma^-_{L-1} \sigma^+_{L-1} = c^\dagger_{L-1} c_{L-1}$, and $\sigma^+_{L-1} \, \rho \, \sigma^-_{L-1} = P \, c_{L-1} \, \rho \, c^\dagger_{L-1} P$. A Gaussian state contains only products of an even number of $\gamma_m$ and commutes with $P$, and so does $c_{L-1} \, \rho \, c^\dagger_{L-1}$. The two factors $P$ cancel.
- On the other sites take $O = \gamma_m \gamma_n$ with $\gamma_m$ on a site before $j$ and $\gamma_n$ on a site after $j$. It anticommutes with the string and commutes with $c_j$, so that $\sigma^-_j O \, \sigma^+_j - \frac{1}{2} \{ \sigma^-_j \sigma^+_j, O \} = -2 \, c^\dagger_j c_j \, O$. For the loss $c_j$ the result would be zero. The two-point functions now depend on products of four operators, and the equation for $M$ is not closed.

In an open chain the decay of a spin on one of the two end sites is therefore the same process as the loss of a fermion, for all the observables. `mesolve` accepts `spin_decay` there, and refuses it on the other sites, where the state does not stay Gaussian and the [quantum trajectories](#quantum-trajectories) are needed. For example, take the ground state of an XY chain with $L = 4$, $J^x = 1$, $J^y = 0.4$ and $h = 0.3$. After a time 2 with one spin on a middle site that decays with the rate 1, the density matrix has elements that differ by 0.05 from those of the Gaussian state with the same $M$.

## Periodic boundaries

Every jump operator that is linear in the fermions changes the parity. The Hamiltonian of a periodic spin chain is $H^{(0)}$ on the even states and $H^{(1)}$ on the odd ones, so that after a jump the state evolves with the other Hamiltonian. The averaged state is the sum of an even and an odd part, which evolve in different ways, and in general it does not stay Gaussian.

With the Hamiltonian $H^{(p)}$ of one sector, `mesolve` and `steadystate` keep it also after the jumps. The result is exact for fermions on a ring with a fixed boundary condition, antiperiodic for $p = 0$ and periodic for $p = 1$, which is a model of its own. It is not the evolution of the periodic spin chain. For this reason `spin_decay` is refused if $H$ couples the first and the last site.

## Quantum trajectories

For the decay of a spin on any site, $L = \sqrt{g} \, \sigma^+_j = \sqrt{g} \, K_j c_j$, and for the dephasing of a site, $L = \sqrt{g} \, c^\dagger_j c_j$, the solution $\rho(t)$ of the Lindblad equation is in general not Gaussian. It is however the average of random states that are Gaussian, the quantum trajectories, which `mcsolve` computes.

A trajectory is the evolution of the state when the environment is observed. Let the state at the time $t$ be $\rho$, and

$$
\mathcal{R} = \sum_k L^\dagger_k L_k .
$$

In a short time $dt$ one of two things happens:

- with the probability $dt \, \langle L^\dagger_k L_k \rangle$ there is the jump $k$, and the state becomes $L_k \, \rho \, L^\dagger_k / \langle L^\dagger_k L_k \rangle$;
- with the probability $1 - dt \, \langle \mathcal{R} \rangle$ there is no jump, and the state becomes $\left( \rho - i \, dt \, [H, \rho] - \frac{dt}{2} \{ \mathcal{R}, \rho \} \right) / \left( 1 - dt \, \langle \mathcal{R} \rangle \right)$, whose trace is 1.

If we multiply the states by their probabilities and add them, the denominators cancel, and the average of the state after $dt$ is

$$
\rho - i \, dt \, [H, \rho] + dt \sum_k \left( L_k \, \rho \, L^\dagger_k - \frac{1}{2} \{ L^\dagger_k L_k, \rho \} \right) .
$$

This is a step of the Lindblad equation. The equation is linear in $\rho$, so that it holds also for the average over all the trajectories that have reached the time $t$: this average is the solution of the Lindblad equation at all times.

### Each trajectory is Gaussian

Take first an operator $L_k$ that is linear in the fermions, and the [collision](#the-state-stays-gaussian) of the chain with the empty mode $f$. Instead of tracing out $f$ after the collision, we measure its occupation. The measurement keeps only the terms of the state with $f f^\dagger$ on both sides, if $f$ is empty, or with $f^\dagger f$, if it is full. The terms with $\sqrt{dt}$ have only one of the two operators $f$ and $f^\dagger$, and are not among them. From the formulas of that section the terms that remain are, to first order in $dt$,

$$
\left( \rho - \frac{dt}{2} \{ L^\dagger_k L_k, \rho \} \right) f f^\dagger
\qquad \text{and} \qquad
dt \; L_k \, \rho \, L^\dagger_k \, f^\dagger f .
$$

The two outcomes are the two cases above, no jump and a jump. The collision is an evolution with a quadratic Hamiltonian, and the [measurement of an occupation](measurements.md#state-after-a-measurement) leaves a Gaussian state: if $\rho$ is Gaussian, it is Gaussian in both cases. As in that section, the evolution for a finite time is the limit $dt \to 0$ of these collisions, one for each $L_k$, alternated with short evolutions with $H$.

The other two kinds of operators follow from this one:

- **Decay of a spin.** Since $K_j^2 = 1$ and $K_j$ commutes with $c_j$, $\sigma^-_j \sigma^+_j = c^\dagger_j c_j$: without jumps the state evolves as for the loss of a fermion with the same rate. After a jump, the state is that of the loss, transformed by $K_j$. The product $\sigma^z_i \gamma_m \sigma^z_i$ is $-\gamma_m$ if $\gamma_m$ is on the site $i$, and $\gamma_m$ otherwise, hence

$$
K_j \, \gamma_m K_j = -\gamma_m \quad (m < 2j) ,
\qquad
K_j \, \gamma_m K_j = \gamma_m \quad (m \ge 2j) .
$$

The transformation changes the sign of the $\gamma_m$ on the sites before $j$, and Wick's theorem still holds.

- **Dephasing.** Since $(c^\dagger_j c_j)^2 = c^\dagger_j c_j$, the operator $\mathcal{R}$ is again that of the loss with the same rate. A jump multiplies the state on both sides by $c^\dagger_j c_j$, which is the projector on the full site: it is a measurement of the site $j$ with the outcome $o_j = -1$.

The average of Gaussian states is in general not Gaussian. By Wick's theorem the average of four operators $\gamma_m$ is a sum of products of two elements of $M$, and the average of a product over the trajectories is not the product of the averages.

### Evolution without jumps

Let $L_k = \sum_m l_{km} \gamma_m$, where for the decay of a spin and for the dephasing the $l_{km}$ are those of $\sqrt{g} \, c_j$. With the matrix $\mathcal{J}_{mn} = \sum_k l_{km} l^*_{kn}$, whose transpose is its complex conjugate,

$$
\mathcal{R} = \sum_{mn} \mathcal{J}_{nm} \, \gamma_m \gamma_n
= \sum_{mn} \left( \mathrm{Re} \, \mathcal{J}_{mn} - i \, \mathrm{Im} \, \mathcal{J}_{mn} \right) \gamma_m \gamma_n
= \mathrm{Tr} \, \mathcal{J} - i \sum_{mn} \mathrm{Im} \, \mathcal{J}_{mn} \, \gamma_m \gamma_n .
$$

In the last step we used that $\mathrm{Re} \, \mathcal{J}$ is symmetric and $\gamma_m \gamma_n + \gamma_n \gamma_m = 2 \delta_{mn}$, and that $\mathrm{Im} \, \mathcal{J}$ has a vanishing trace, as every antisymmetric matrix. The average of $\mathcal{R}$ is the total rate of the jumps. Since $\langle \gamma_m \gamma_n \rangle = \delta_{mn} + i M_{mn}$, it is

$$
\langle \mathcal{R} \rangle = \mathrm{Tr} \, \mathcal{J} + \sum_{mn} \mathrm{Im} \, \mathcal{J}_{mn} \, M_{mn}
= \mathrm{Tr} \, \mathcal{J} - \mathrm{Tr} \left( \mathrm{Im} \, \mathcal{J} \, M \right) .
$$

We expand to first order in $dt$ the state after a time $dt$ without jumps. The average of an operator $O$ obeys

$$
\frac{d \langle O \rangle}{dt} = i \, \langle [H, O] \rangle
- \frac{1}{2} \langle \mathcal{R} \, O + O \, \mathcal{R} \rangle + \langle \mathcal{R} \rangle \langle O \rangle ,
$$

where the last term comes from the denominator. We take $O = \gamma_m \gamma_n$. The first term gives $dM/dt = [N, M]$, as in a closed system. In the others the constant $\mathrm{Tr} \, \mathcal{J}$ cancels. For the rest we use [Wick's theorem](correlations.md#wicks-theorem) for four operators,

$$
\langle \gamma_p \gamma_q \gamma_m \gamma_n \rangle - \langle \gamma_p \gamma_q \rangle \langle \gamma_m \gamma_n \rangle
= - \langle \gamma_p \gamma_m \rangle \langle \gamma_q \gamma_n \rangle
+ \langle \gamma_p \gamma_n \rangle \langle \gamma_q \gamma_m \rangle .
$$

We multiply by $-i \, \mathrm{Im} \, \mathcal{J}_{pq}$ and sum over $p$ and $q$. The last two terms give the same sum, as we see by exchanging the names of $p$ and $q$ in one of them, since $\mathrm{Im} \, \mathcal{J}$ is antisymmetric. With $\langle \gamma_p \gamma_m \rangle = (1 + iM)_{pm} = (1 - iM)_{mp}$ the result is

$$
\langle \mathcal{R} \, \gamma_m \gamma_n \rangle - \langle \mathcal{R} \rangle \langle \gamma_m \gamma_n \rangle
= 2i \sum_{pq} \mathrm{Im} \, \mathcal{J}_{pq} \, \langle \gamma_p \gamma_m \rangle \langle \gamma_q \gamma_n \rangle
= 2i \left[ (1 - iM) \; \mathrm{Im} \, \mathcal{J} \; (1 + iM) \right]_{mn} .
$$

With $\mathcal{R}$ on the right of $\gamma_m \gamma_n$ we have $\langle \gamma_m \gamma_p \rangle \langle \gamma_n \gamma_q \rangle$ in the place of $\langle \gamma_p \gamma_m \rangle \langle \gamma_q \gamma_n \rangle$, that is, the same formula with $-M$ in the place of $M$. In the sum of the two the terms with one $M$ cancel, and there remains $4i \, ( \mathrm{Im} \, \mathcal{J} + M \; \mathrm{Im} \, \mathcal{J} \; M )$. The left-hand side is $i \, dM/dt$, so that

$$
\frac{dM}{dt} = N M - M N - 2 \, \mathrm{Im} \, \mathcal{J} - 2 \, M \; \mathrm{Im} \, \mathcal{J} \; M .
$$

The equation is not linear, because the state is normalized. It is eq. (22) of Pocklington and Clerk [6], written there for $1 + iM$ and with the $b_j$ of the opposite sign, and eq. (33) of Fang et al. [7], written for $-M$. In both papers it is integrated with the Runge-Kutta method. It can also be solved exactly.

### Solution without jumps

Let $\mathcal{E}(t)$ be the solution of

$$
\frac{d\mathcal{E}}{dt} = \left( N - 2i \, \mathrm{Im} \, \mathcal{J} \right) \mathcal{E} ,
\qquad \mathcal{E}(0) = 1 ,
$$

which for a constant $H$ is $\mathcal{E}(t) = e^{(N - 2i \, \mathrm{Im} \, \mathcal{J}) t}$. We call $M$ the covariance matrix at $t = 0$, and $\mathcal{C}$ and $\mathcal{D}$ the real and the imaginary part of $\mathcal{E}(t) \, (1 + iM)$:

$$
\mathcal{C}(t) = \mathrm{Re} \, \mathcal{E}(t) - \mathrm{Im} \, \mathcal{E}(t) \, M ,
\qquad
\mathcal{D}(t) = \mathrm{Re} \, \mathcal{E}(t) \, M + \mathrm{Im} \, \mathcal{E}(t) .
$$

Then

$$
M(t) = \mathcal{D}(t) \; \mathcal{C}(t)^{-1} .
$$

At $t = 0$ we have $\mathcal{C} = 1$ and $\mathcal{D} = M$. The matrix $\mathcal{C} + i \mathcal{D}$ obeys the same linear equation as $\mathcal{E}$, whose real and imaginary parts are

$$
\frac{d\mathcal{C}}{dt} = N \, \mathcal{C} + 2 \, \mathrm{Im} \, \mathcal{J} \; \mathcal{D} ,
\qquad
\frac{d\mathcal{D}}{dt} = N \, \mathcal{D} - 2 \, \mathrm{Im} \, \mathcal{J} \; \mathcal{C} .
$$

The derivative of the inverse is $d\mathcal{C}^{-1}/dt = - \mathcal{C}^{-1} (d\mathcal{C}/dt) \, \mathcal{C}^{-1}$, hence

$$
\frac{d}{dt} \left( \mathcal{D} \, \mathcal{C}^{-1} \right)
= N \, \mathcal{D} \, \mathcal{C}^{-1} - 2 \, \mathrm{Im} \, \mathcal{J}
- \mathcal{D} \, \mathcal{C}^{-1} \left( N + 2 \, \mathrm{Im} \, \mathcal{J} \; \mathcal{D} \, \mathcal{C}^{-1} \right) ,
$$

which is the equation of $M(t)$.

The same matrices give the probability $p(t)$ that there is no jump until the time $t$. It is the product of the factors $1 - dt \, \langle \mathcal{R} \rangle$ of all the short times, so that

$$
\frac{d}{dt} \ln p(t) = - \langle \mathcal{R} \rangle = - \mathrm{Tr} \, \mathcal{J} + \mathrm{Tr} \left( \mathrm{Im} \, \mathcal{J} \; M(t) \right) .
$$

On the other hand, the derivative of a determinant is $d \ln \det \mathcal{C} / dt = \mathrm{Tr} \left( (d\mathcal{C}/dt) \, \mathcal{C}^{-1} \right)$. This is $\mathrm{Tr} \, N + 2 \, \mathrm{Tr} ( \mathrm{Im} \, \mathcal{J} \; M(t) )$, and $\mathrm{Tr} \, N = 0$. Since $p(0) = 1$ and $\det \mathcal{C}(0) = 1$,

$$
p(t) = e^{- t \, \mathrm{Tr} \, \mathcal{J}} \, \sqrt{ \det \mathcal{C}(t) } .
$$

The probability of no jump in a finite time is never zero, since the rate $\langle \mathcal{R} \rangle$ is bounded. The matrix $\mathcal{C}(t)$ can therefore always be inverted.

As an example, take one site with the decay rate $g$, without $H$, and with $\langle c^\dagger c \rangle = n$ at $t = 0$. With $\epsilon = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ we have $M = (1 - 2n) \, \epsilon$, $\mathrm{Im} \, \mathcal{J} = -\frac{g}{4} \, \epsilon$ and $\mathrm{Tr} \, \mathcal{J} = \frac{g}{2}$. Since $(i \epsilon)^2 = 1$,

$$
\mathcal{E}(t) = e^{i \epsilon \, g t / 2} = \cosh \frac{g t}{2} + i \epsilon \, \sinh \frac{g t}{2} ,
\qquad
\mathcal{C}(t) = \cosh \frac{g t}{2} + (1 - 2n) \, \sinh \frac{g t}{2} ,
\qquad
p(t) = 1 - n + n \, e^{-g t} .
$$

The site is empty with the probability $1 - n$, or it is full and has not decayed yet.

If $H$ depends on time, $\mathcal{E}$ is a product of [the same steps](time-evolution.md#one-step) as in a closed system, with $N(t) - 2i \, \mathrm{Im} \, \mathcal{J}$ in the place of $N(t)$. As [for the averaged state](#hamiltonians-that-depend-on-time), each of the two exponentials of a step is the evolution without jumps for a time $dt/2$ with a constant $H$, so that $M$ remains the covariance matrix of a state.

### Steps without jumps

The matrix $\mathcal{E}(t)$ is not unitary. For a vector $y$, the square norm of $\mathcal{E} y$ has the derivative $(\mathcal{E} y)^\dagger \left( -4i \, \mathrm{Im} \, \mathcal{J} \right) \mathcal{E} y$, since $N$ cancels with its transpose, and the matrix in the brackets is Hermitian. Hence $\|\mathcal{E}(t)\| \le e^{2 \| \mathrm{Im} \mathcal{J} \| t}$, and after a long time the digits of $M$ are lost in the inverse of $\mathcal{C}$, whose elements are very large. The library divides the time in steps with $2 \, \| \mathrm{Im} \, \mathcal{J} \| \, dt \le 1$, and computes $M$ after each of them: the normalized state is the only thing that passes from one step to the next, and nothing grows. With one jump operator of rate $g$ on each site, $\| \mathrm{Im} \, \mathcal{J} \| = g/4$ and a step is not longer than $2/g$.

For a constant $H$ the matrices $\mathcal{E}$ are needed for many different times. The powers of $N - 2i \, \mathrm{Im} \, \mathcal{J}$ are computed only once, for the Taylor series at short times, and so are the matrices $\mathcal{E}(2^k dt_0)$ for longer ones, each of them the square of the one before.

### Time of the jumps

The next jump happens after the time $t$ with the probability $p(t)$. Let $\xi$ be a random number with a uniform distribution between 0 and 1. The probability that $\xi < p(t)$ is $p(t)$: the time at which the decreasing function $p(t)$ becomes equal to $\xi$ has the distribution that we need. If $p(t)$ remains above $\xi$ until the last time, there are no more jumps. This happens for example in a state on which all the $L_k$ vanish.

This is the way in which the time of the jumps is chosen for state vectors, where $p(t)$ is their square norm [8]. Here $p(t)$ is known at any time from the formula above, and for a constant $H$ there is no time step. If $H$ depends on time, a jump inside a step of the integrator is found with shorter steps, from the last time reached to the time that is tried. The equation $\ln p(t) = \ln \xi$ is solved with Newton's method, since the derivative $- \langle \mathcal{R} \rangle$ is known too. In a chain with jumps on all the sites about three iterations are enough: the time between two jumps decreases as $1/L$, and in such a short time the rate is almost constant. The iterations stop when $p(t)$ is equal to $\xi$ within a relative error of $10^{-8}$.

### State after a jump

The operator $L_k$ is chosen with the probability $\langle L^\dagger_k L_k \rangle / \langle \mathcal{R} \rangle$. If it is linear in the fermions, let

$$
y_m = \langle \gamma_m L_k \rangle = \sum_n \left( \delta_{mn} + i M_{mn} \right) l_{kn} ,
\qquad
\langle L^\dagger_k \gamma_m \rangle = y^*_m ,
\qquad
\langle L^\dagger_k L_k \rangle = \sum_m l^*_{km} \, y_m .
$$

After the jump the average of $\gamma_m \gamma_n$ is $\langle L^\dagger_k \gamma_m \gamma_n L_k \rangle / \langle L^\dagger_k L_k \rangle$. By Wick's theorem

$$
\langle L^\dagger_k \gamma_m \gamma_n L_k \rangle
= y^*_m y_n - y^*_n y_m + \langle L^\dagger_k L_k \rangle \langle \gamma_m \gamma_n \rangle ,
$$

and the first two terms are $2i \, \mathrm{Im} (y^*_m y_n)$. The covariance matrix after the jump is therefore

$$
M'_{mn} = M_{mn} + \frac{2 \, \mathrm{Im} \left( y^*_m \, y_n \right)}{\langle L^\dagger_k L_k \rangle} .
$$

This is eq. (29) of [6]. For the decay of a spin the elements of $M'$ between a site before $j$ and the site $j$ or one after it change sign, as derived above. For the dephasing $M'$ is that [after a measurement](measurements.md#state-after-a-measurement) with $o_j = -1$.

When $\langle L^\dagger_k L_k \rangle$ is small, its rounding errors are amplified. The eigenvalues of $1 + iM$ are between 0 and 2, so that $\sum_m |y_m|^2 = l_k^\dagger (1 + iM)^2 \, l_k \le 2 \, l_k^\dagger (1 + iM) \, l_k = 2 \, \langle L^\dagger_k L_k \rangle$, and for a pure state, where the eigenvalues are 0 and 2, the two sides are equal. As for a [measurement](measurements.md#precision), the library uses $\frac{1}{2} \sum_m |y_m|^2$ if the rounding errors make it the larger of the two.

### What the averages mean

Let $\overline{x}$ be the average of $x$ over the trajectories. Since $\overline{\rho}$ is the solution of the Lindblad equation, for every operator $O$

$$
\overline{ \mathrm{Tr} \, \rho \, O } = \mathrm{Tr} \, \overline{\rho} \, O .
$$

The averages of $M$, of $\langle \sigma^z_i \sigma^z_j \rangle$ and of $\langle \sigma^x_i \sigma^x_j \rangle$ over the trajectories are those of the averaged state. In each trajectory they follow from $M$ by Wick's theorem, but the averaged correlations of four or more $\gamma_m$ do not follow from the averaged $M$.

Quantities that are not linear in $\rho$ are different. The entropy of a part of the chain, averaged over the trajectories, is not larger than that of the averaged state, because the entropy is a concave function of the state. It depends on what is observed in the environment and not only on the Lindblad equation. For example, for $\sigma^z_j = 1 - 2 c^\dagger_j c_j$ we have

$$
c^\dagger_j c_j \, \rho \, c^\dagger_j c_j - \frac{1}{2} \{ c^\dagger_j c_j, \rho \}
= \frac{1}{4} \left( \sigma^z_j \, \rho \, \sigma^z_j - \rho \right) ,
$$

as we see by writing $c^\dagger_j c_j = (1 - \sigma^z_j)/2$. The jump operators $\sqrt{g} \, c^\dagger_j c_j$ and $\sqrt{g/4} \, \sigma^z_j$ give the same Lindblad equation. In the second case the jumps are unitary: without $H$ the entropy of a trajectory is constant. In the first case they are measurements, and without $H$ every trajectory tends to a state in which all the sites are empty or full. `dephasing` is the first case.

The average of $n$ trajectories has a statistical error. If $s$ is the standard deviation of the values in the trajectories, the standard error of their average is $s / \sqrt{n}$: `mcsolve` returns it with the average.

### Trajectories and periodic boundaries

The operator $c^\dagger_j c_j$ commutes with $P$. With dephasing alone a state of definite parity keeps it in every trajectory, and in a periodic chain it evolves with the Hamiltonian $H^{(p)}$ of its sector. The other jumps change the parity, and after each of them the Hamiltonian of the spin chain is that of the other sector. `mcsolve` does not change $H$: `spin_decay` is refused if $H$ couples the first and the last site, and with loss and gain the result is that of the ring of fermions described [above](#periodic-boundaries).

## References

1. S. Bravyi and R. König, *Classical simulation of dissipative fermionic linear optics*, [arXiv:1112.2184](https://arxiv.org/abs/1112.2184).
2. T. Barthel and Y. Zhang, *Solving quasi-free and quadratic Lindblad master equations for open fermionic and bosonic systems*, [arXiv:2112.08344](https://arxiv.org/abs/2112.08344).
3. T. Stillfjord and F. Tronarp, *Computing the matrix exponential and the Cholesky factor of a related finite horizon Gramian*, [arXiv:2310.13462](https://arxiv.org/abs/2310.13462).
4. T. Prosen, *Spectral theorem for the Lindblad equation for quadratic open fermionic systems*, [arXiv:1005.0763](https://arxiv.org/abs/1005.0763).
5. F. Poloni, *Iterative and doubling algorithms for Riccati-type matrix equations: a comparative introduction*, [arXiv:2005.08903](https://arxiv.org/abs/2005.08903).
6. A. Pocklington and A. A. Clerk, *Efficient simulation of non-trivial dissipative spin chains via stochastic unraveling*, [arXiv:2503.23469](https://arxiv.org/abs/2503.23469).
7. Y. Fang, H. Choi, M. Lee and M.-S. Choi, *Efficient Gaussian simulations of fermionic open quantum systems*, [arXiv:2603.21662](https://arxiv.org/abs/2603.21662).
8. M. Radaelli, G. T. Landi and F. C. Binder, *Gillespie algorithm for quantum jump trajectories*, [arXiv:2303.15405](https://arxiv.org/abs/2303.15405).
