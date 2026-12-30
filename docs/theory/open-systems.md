---
description: "The Lindblad equation with loss and gain of fermions: why the state stays Gaussian, the solution, the steady state and the raising of a spin."
---

# Lindblad equation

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

where the numbers $l_{km}$ follow from $c_j = (a_j + i b_j)/2$. The rate of the process is included in $u$ and $v$: the loss of fermions from the site $j$ with the rate $g$ is $L = \sqrt{g} \, c_j$, and the gain is $L = \sqrt{g} \, c^\dagger_j$. `mesolve` computes the evolution of any Gaussian state, and `steadystate` its limit at long times. The raising of a spin and the dephasing of a site are not of this form: for them `mcsolve` computes an average over [quantum trajectories](quantum-trajectories.md). The results for linear jump operators are those of Bravyi and König [1] and of Barthel and Zhang [2], derived here in our conventions.

## The state stays Gaussian

A Lindblad equation is the limit of many short collisions with modes of the environment. Let $f$ be one fermionic mode of the environment, added at the end of the chain and initially empty, and let the two evolve for a time $dt$ with the Hamiltonian $H_{\text{int}} / \sqrt{dt}$, where

$$
H_{\text{int}} = f^\dagger L_k + L^\dagger_k f .
$$

<details markdown="1">
<summary>Expansion for a short time</summary>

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

The second formula holds because $\rho$, as every Gaussian state, is a sum of products of an even number of $\gamma_m$: so is $L_k \, \rho \, L^\dagger_k$, and both commute with $f$ and $f^\dagger$.

</details>

The trace on $f$ of $f f^\dagger$ and of $f^\dagger f$ is 1, hence the collision changes the state of the chain as

$$
\rho \;\to\; \rho + dt \left( L_k \, \rho \, L^\dagger_k - \frac{1}{2} \{ L^\dagger_k L_k, \rho \} \right) + O(dt^2) .
$$

For linear jump operators $H_{\text{int}}$ is a quadratic Hamiltonian, and the state before the collision, with $f$ empty, is Gaussian if $\rho$ is. The [evolution](time-evolution.md#evolution-of-the-covariance-matrix) keeps it Gaussian, and so does the [partial trace](gaussian-states.md#partial-trace) on $f$. The Lindblad evolution is the limit $dt \to 0$ of these collisions, one for each $L_k$, alternated with short evolutions with $H$, and the limit of a sequence of Gaussian states is Gaussian. This argument is that of Lemma 1 of [1]. It is therefore enough to know the evolution of $M$, whose singular values are at most 1 at all times.

## Equation for the covariance matrix

<details markdown="1">
<summary>Derivation of the commutators with the jump operators</summary>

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

</details>

We define the matrix

$$
\mathcal{J}_{mn} = \sum_k l_{km} \, l^*_{kn} ,
$$

which is Hermitian and positive semidefinite.

<details markdown="1">
<summary>Derivation of the sum over the jump operators</summary>

Since $L^\dagger_k = \sum_p l^*_{kp} \gamma_p$, the sum over the jump operators is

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

where we used $M^T = -M$. The left-hand side is $d \langle \gamma_m \gamma_n \rangle / dt = i \, dM_{mn}/dt$.

</details>

Together with the Hamiltonian,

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

The two matrices $Q$ and $M_0$ can be read from the exponential of $t$ times the $4L \times 4L$ matrix with the blocks $X$, $-4 \, \mathrm{Im} \, \mathcal{J}$, 0 and $-X^T$. This exponential also contains $e^{-X^T t}$, which grows with time while $M(t)$ is bounded: large numbers must cancel, and the digits are lost, as noted in section 6.1 of [1]. Let $\|X\|$ be the largest singular value of $X$. For $L = 6$, with $H$ and three jump operators made of random numbers of order one, the error of $M_0$ at $\|X\| t = 34$ can reach $10^{-2}$.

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

Since $Q(s)$ decreases as $e^{-r s}$ and the singular values of $M_\infty$ are at most 1, $\delta M$ is of the order of $\|\delta X\| / r$. The rounding errors of $X$ are of the order of the machine precision, $2.2 \cdot 10^{-16}$, times $\|X\|$, so that the error of the steady state is of the order of $2.2 \cdot 10^{-16} \, \|X\| / r$, or smaller. The function gives a warning when this number is larger than $10^{-8}$.

## Loss of a fermion and raising of a spin

A spin down is a fermion, and the operator that turns it up is $\sigma^+_j = K_j \, c_j$. It is not linear in the fermions, because of the string $K_j = \prod_{k<j} \sigma^z_k$. With a field $h > 0$ the spin up has the lower energy, and $\sigma^+_j$ is the decay of an excited spin.

<details markdown="1">
<summary>Proof for the first site, the last one and the others</summary>

- On the first site $K_0 = 1$ and $\sigma^+_0 = c_0$.
- On the last site $K_{L-1} = P \, \sigma^z_{L-1}$, and $\sigma^z_{L-1} \, c_{L-1} = c_{L-1}$ because after $c_{L-1}$ the site is empty: hence $\sigma^+_{L-1} = P \, c_{L-1}$. In the Lindblad equation $\sigma^-_{L-1} \sigma^+_{L-1} = c^\dagger_{L-1} c_{L-1}$, and $\sigma^+_{L-1} \, \rho \, \sigma^-_{L-1} = P \, c_{L-1} \, \rho \, c^\dagger_{L-1} P$. A Gaussian state contains only products of an even number of $\gamma_m$ and commutes with $P$, and so does $c_{L-1} \, \rho \, c^\dagger_{L-1}$. The two factors $P$ cancel.
- On the other sites take $O = \gamma_m \gamma_n$ with $\gamma_m$ on a site before $j$ and $\gamma_n$ on a site after $j$. It anticommutes with the string and commutes with $c_j$, so that $\sigma^-_j O \, \sigma^+_j - \frac{1}{2} \{ \sigma^-_j \sigma^+_j, O \} = -2 \, c^\dagger_j c_j \, O$. For the loss $c_j$ the result would be zero. The two-point functions now depend on products of four operators, and the equation for $M$ is not closed.

</details>

In an open chain the raising of a spin on one of the two end sites is therefore the same process as the loss of a fermion, for all the observables. `mesolve` accepts `spin_raising` there, and refuses it on the other sites, where the state does not stay Gaussian and the [quantum trajectories](quantum-trajectories.md) are needed. For example, take the ground state of an XY chain with $L = 4$, $J^x = 1$, $J^y = 0.4$ and $h = 0.3$. After a time 2 with $\sigma^+_j$ on one middle site, at the rate 1, the density matrix has elements that differ by 0.05 from those of the Gaussian state with the same $M$.

## Periodic boundaries

Every jump operator that is linear in the fermions changes the parity. The Hamiltonian of a periodic spin chain is $H^{(0)}$ on the even states and $H^{(1)}$ on the odd ones, so that after a jump the state evolves with the other Hamiltonian. The averaged state is the sum of an even and an odd part, which evolve in different ways, and in general it does not stay Gaussian.

`mesolve` and `steadystate` keep the same Hamiltonian after the jumps, and for this reason they refuse a `PeriodicSpinChain` and its two sectors. With the matrices $A$ and $B$ of $H^{(p)}$, given as `FermionicHamiltonian(A, B)`, the result is exact for fermions on a closed chain with a fixed boundary condition, antiperiodic for $p = 0$ and periodic for $p = 1$, which is a model of its own. It is not the evolution of the periodic spin chain: `spin_raising` is refused if $H$ couples the first and the last site.

## References

1. S. Bravyi and R. König, *Classical simulation of dissipative fermionic linear optics*, [Quantum Inf. Comput. 12, 925 (2012)](https://doi.org/10.26421/QIC12.11-12-2), [arXiv:1112.2184](https://arxiv.org/abs/1112.2184).
2. T. Barthel and Y. Zhang, *Solving quasi-free and quadratic Lindblad master equations for open fermionic and bosonic systems*, [J. Stat. Mech. 113101 (2022)](https://doi.org/10.1088/1742-5468/ac8e5c), [arXiv:2112.08344](https://arxiv.org/abs/2112.08344).
3. T. Stillfjord and F. Tronarp, *Computing the matrix exponential and the Cholesky factor of a related finite horizon Gramian*, [BIT Numer. Math. 66, 65 (2026)](https://doi.org/10.1007/s10543-026-01160-6), [arXiv:2310.13462](https://arxiv.org/abs/2310.13462).
4. T. Prosen, *Spectral theorem for the Lindblad equation for quadratic open fermionic systems*, [J. Stat. Mech. P07020 (2010)](https://doi.org/10.1088/1742-5468/2010/07/P07020), [arXiv:1005.0763](https://arxiv.org/abs/1005.0763).
5. F. Poloni, *Iterative and doubling algorithms for Riccati-type matrix equations: a comparative introduction*, [GAMM-Mitteilungen 43, e202000018 (2020)](https://doi.org/10.1002/gamm.202000018), [arXiv:2005.08903](https://arxiv.org/abs/2005.08903).
