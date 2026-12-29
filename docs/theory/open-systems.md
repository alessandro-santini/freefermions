# Open systems

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, $H$ is a quadratic Hamiltonian and $\mathcal{H}$ its Bogoliubov-de Gennes matrix: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^z_i$ and $\sigma^\pm_i$ are operators of the spin on the site $i$, and $K_i$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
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

where the numbers $l_{km}$ follow from $c_j = (a_j + i b_j)/2$. The rate of the process is included in $u$ and $v$: the loss of fermions from the site $j$ with the rate $g$ is $L = \sqrt{g} \, c_j$, and the gain is $L = \sqrt{g} \, c^\dagger_j$. `mesolve` computes the evolution of any Gaussian state, and `steadystate` its limit at long times. These results are those of Bravyi and König [1] and of Barthel and Zhang [2], derived here in our conventions.

## The state stays Gaussian

A Lindblad equation is the limit of many short collisions with modes of the environment. Let $f$ be one fermionic mode of the environment, added at the end of the chain and initially empty, and let the two evolve for a short time with the Hamiltonian $V / \sqrt{dt}$, where

$$
V = f^\dagger L_k + L^\dagger_k f .
$$

The propagator is $e^{-i \sqrt{dt} \, V}$. Then the mode $f$ is traced out. We expand the result in powers of $\sqrt{dt}$. The odd powers contain an odd number of operators $f$ and $f^\dagger$, and their trace on $f$ vanishes. In the second order there are two terms. Since $f f^\dagger = 1$ on the empty mode and $f^2 = 0$, the part of $V^2$ that is diagonal on it is $L^\dagger_k f f^\dagger L_k = L^\dagger_k L_k$, while $V \rho \, V$ leaves $f$ full and gives $L_k \, \rho \, L^\dagger_k$. Hence

$$
\rho \;\to\; \rho + dt \left( L_k \, \rho \, L^\dagger_k - \frac{1}{2} \{ L^\dagger_k L_k, \rho \} \right) + O(dt^2) .
$$

For linear jump operators $V$ is a quadratic Hamiltonian, and the state before the collision, with $f$ empty, is Gaussian if $\rho$ is. The [evolution](time-evolution.md#evolution-of-the-covariance-matrix) keeps it Gaussian, and so does the [partial trace](gaussian-states.md#partial-trace) on $f$. The Lindblad evolution is the limit $dt \to 0$ of these collisions, one for each $L_k$, alternated with short evolutions with $H$, and the limit of a sequence of Gaussian states is Gaussian. This argument is that of Lemma 1 of [1]. It is therefore enough to know the evolution of $M$, whose singular values are at most 1 at all times.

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

This is eq. (32) of [1], where the Lindblad equation has a factor 2, so that $\mathcal{J}$ is twice their matrix, and where the operators $b_j$ and the covariance matrix are defined with the opposite sign. It is also eq. (15) of [2], where the Majorana operators are $\gamma_m / \sqrt{2}$: there $\mathcal{J}$ is half of their matrix $B$, and $M$ is $-2$ times their $\Gamma$.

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

as one verifies by differentiation. Without jump operators $Q(t)$ is the orthogonal matrix of the closed system. In general it is not orthogonal, but its singular values are at most 1: for any vector $y$, the square norm of $Q(t) \, y$ has the derivative $y^T Q^T (X + X^T) Q \, y \le 0$. The matrix $M_0(t)$ is itself a covariance matrix, that of the state that evolves from the maximally mixed one, $M = 0$.

### Computing the solution

The two matrices $Q$ and $M_0$ can be read from the exponential of the $4L \times 4L$ matrix with the blocks $X$, $-4 \, \mathrm{Im} \, \mathcal{J}$, 0 and $-X^T$. This exponential also contains $e^{-X^T t}$, which grows with time while $M(t)$ is bounded: the large numbers must cancel, and the digits are lost. For random matrices with $L = 6$ and rates of order one, the error of $M_0$ is $5 \cdot 10^{-11}$ when $\|X\| t = 34$, and $3 \cdot 10^{24}$ when $\|X\| t = 340$. The same warning is in section 6.1 of [1].

The library uses instead that two evolutions in a row are again of the same form. If the pairs $(Q_1, M_1)$ and $(Q_2, M_2)$ describe the first and the second, together they give

$$
Q = Q_2 Q_1 , \qquad M_0 = Q_2 M_1 Q_2^T + M_2 .
$$

For the time $t / 2^s$, with $s$ such that $\|X\| t / 2^s \le 1/4$, $M_0$ is computed from its Taylor series: with $Y = -4 \, \mathrm{Im} \, \mathcal{J}$,

$$
M_0(t) = \sum_{n \ge 1} \frac{t^n}{n!} \, Y_n ,
\qquad
Y_1 = Y , \quad Y_{n+1} = X Y_n + Y_n X^T = X Y_n - (X Y_n)^T ,
$$

where the last form holds because the $Y_n$ are antisymmetric. The term $n$ is smaller than the first by the factor $(1/2)^{n-1} / n!$ at least, and 14 terms are enough for the machine precision. Then the time is doubled $s$ times with the formula above. Since the singular values of $Q$ and those of $M_0$ never exceed 1, no digits are lost: in the two cases above the errors are $2 \cdot 10^{-14}$ and $4 \cdot 10^{-15}$. This doubling is known for the integrals that appear in control theory [3], where the matrix in the place of $\mathrm{Im} \, \mathcal{J}$ is symmetric.

The error of the doublings grows linearly with $\|X\| t$ only in the modes that are not damped, and is about $10^{-15} \, \|X\| t$.

### Hamiltonians that depend on time

If $H$ depends on time, the evolution is a product of steps, the same as those of [`sesolve`](time-evolution.md#one-step). The derivation of their order uses only that the equation is linear, $d\mathbf{M}/dt = \mathcal{G}(t) \, \mathbf{M}$, where now $\mathbf{M}$ is the vector of the elements of $M$ and of the number 1, and $\mathcal{G}$ contains $X(t)$ and $\mathrm{Im} \, \mathcal{J}$. With $\mathcal{G}_1$ and $\mathcal{G}_2$ the values of $\mathcal{G}$ at the two Gauss points, a step is the product of the exponentials of $dt \, (r_+ \mathcal{G}_1 + r_- \mathcal{G}_2)$ and of $dt \, (r_- \mathcal{G}_1 + r_+ \mathcal{G}_2)$. Only $N(t)$ depends on time, and $r_+ + r_- = \frac{1}{2}$: each exponential is the evolution for a time $dt/2$ with the same jump operators and with the constant generator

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

That an imaginary eigenvalue has ordinary eigenvectors is part of Lemma 2.3 of [4]. The second point gives the threshold of `steadystate`. The eigenvalues are computed with an error of about the machine precision times $\|X\|$, and the function raises an error if one of them has a real part above $-2L \cdot 2.2 \cdot 10^{-16} \, \|X\|$. For a uniform chain with $L$ from 3 to 201 and losses only on the site in the middle, where half of the modes vanish, the computed real parts of the modes that are not damped are smaller than 2 in units of $2.2 \cdot 10^{-16} \, \|X\|$. Without jump operators no mode is damped, and there is no unique steady state.

### Computing the steady state

The function computes $M_0(t)$ for $t = 1/\|X\|$ and doubles the time until $\|Q\|^2 < 10^{-16}$. The next doubling would change $M_0$ by $Q M_0 Q^T$, which is smaller than $\|Q\|^2$. The number of doublings is about the logarithm in base 2 of $20 \, \|X\| / r$, at most some tens, and each of them costs three products of matrices. In the numerical literature this is the squared Smith method [5]. It does not use the eigenvectors of $X$, so it is accurate also when they are not a basis.

The rounding errors change $X$ by about $10^{-16} \, \|X\|$, and the solution by this amount divided by $r$. For example, in a uniform chain with loss and gain only at the two ends $r$ decreases as $L^{-3}$. For $J^x = J^y = 1$, $h = 0.3$, loss rate 1 and gain rate 0.5, and $L = 200$, $r$ is $1.7 \cdot 10^{-6}$ and the result differs by $1.5 \cdot 10^{-11}$ from that of the Bartels-Stewart algorithm of scipy. When this estimate is larger than $10^{-8}$ the function gives a warning.

## Loss of a fermion and decay of a spin

A spin down is a fermion, and the operator that turns it up is $\sigma^+_j = K_j \, c_j$. It is not linear in the fermions, because of the string $K_j = \prod_{k<j} \sigma^z_k$.

- On the first site $K_0 = 1$ and $\sigma^+_0 = c_0$.
- On the last site $K_{L-1} = P \, \sigma^z_{L-1}$, and $\sigma^z_{L-1} \, c_{L-1} = c_{L-1}$ because after $c_{L-1}$ the site is empty: hence $\sigma^+_{L-1} = P \, c_{L-1}$. In the Lindblad equation $\sigma^-_{L-1} \sigma^+_{L-1} = c^\dagger_{L-1} c_{L-1}$, and $\sigma^+_{L-1} \, \rho \, \sigma^-_{L-1} = P \, c_{L-1} \, \rho \, c^\dagger_{L-1} P$. A Gaussian state contains only products of an even number of $\gamma_m$ and commutes with $P$, and so does $c_{L-1} \, \rho \, c^\dagger_{L-1}$. The two factors $P$ cancel.
- On the other sites take $O = \gamma_m \gamma_n$ with $\gamma_m$ on a site before $j$ and $\gamma_n$ on a site after $j$. It anticommutes with the string and commutes with $c_j$, so that $\sigma^-_j O \, \sigma^+_j - \frac{1}{2} \{ \sigma^-_j \sigma^+_j, O \} = -2 \, c^\dagger_j c_j \, O$. For the loss $c_j$ the result would be zero. The two-point functions depend now on functions of four operators: the equation for $M$ is not closed, and the state does not stay Gaussian.

In an open chain the decay of a spin on one of the two end sites is therefore the same process as the loss of a fermion, for all the observables. `spin_decay` is accepted there, and refused on the other sites. The difference is not small: in the ground state of an XY chain with $L = 4$, $J^x = 1$, $J^y = 0.4$ and $h = 0.3$, after a time 2 with one decaying spin at the rate 1, the exact $M$ and that of the loss of a fermion on the same site agree within $10^{-14}$ on the end sites, and differ by 0.46 on the other two.

## Periodic boundaries

Every jump operator that is linear in the fermions changes the parity. The Hamiltonian of a periodic spin chain is $H^{(0)}$ on the even states and $H^{(1)}$ on the odd ones, so that after a jump the state evolves with the other Hamiltonian. The averaged state is the sum of an even and an odd part, which evolve in different ways, and in general it does not stay Gaussian.

With the Hamiltonian $H^{(p)}$ of one sector, `mesolve` and `steadystate` keep it also after the jumps. The result is exact for fermions on a ring with a fixed boundary condition, antiperiodic for $p = 0$ and periodic for $p = 1$, which is a model of its own. It is not the evolution of the periodic spin chain. For this reason `spin_decay` is refused if $H$ couples the first and the last site.

## References

1. S. Bravyi and R. König, *Classical simulation of dissipative fermionic linear optics*, [arXiv:1112.2184](https://arxiv.org/abs/1112.2184).
2. T. Barthel and Y. Zhang, *Solving quasi-free and quadratic Lindblad master equations for open fermionic and bosonic systems*, [arXiv:2112.08344](https://arxiv.org/abs/2112.08344).
3. T. Stillfjord and F. Tronarp, *Computing the matrix exponential and the Cholesky factor of a related finite horizon Gramian*, [arXiv:2310.13462](https://arxiv.org/abs/2310.13462).
4. T. Prosen, *Spectral theorem for the Lindblad equation for quadratic open fermionic systems*, [arXiv:1005.0763](https://arxiv.org/abs/1005.0763).
5. F. Poloni, *Iterative and doubling algorithms for Riccati-type matrix equations: a comparative introduction*, [arXiv:2005.08903](https://arxiv.org/abs/2005.08903).
