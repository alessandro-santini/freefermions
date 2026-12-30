---
description: Quantum trajectories for the raising of a spin on any site and for dephasing, where the averaged state is not Gaussian.
---

# Quantum trajectories

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain, and $H$ is a quadratic Hamiltonian: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^z_i$ and $\sigma^\pm_i$ are operators of the spin on the site $i$, and $K_i$ is the Jordan-Wigner string: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $P$ is the fermion parity, and $H^{(p)}$ is the quadratic Hamiltonian of the sector $p$ of a periodic chain: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in one list, and $M$ is their covariance matrix: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $N(t)$ is the generator of the evolution of the $\gamma_m$, real and antisymmetric: see [Equation for the Majorana operators](time-evolution.md#equation-for-the-majorana-operators).
- $L_k$ are the jump operators of the [Lindblad equation](open-systems.md), $g$ is the rate of one of them, and $f$ is a mode of the environment: see [The state stays Gaussian](open-systems.md#the-state-stays-gaussian).
- $o_i$ is the outcome of a measurement of $\sigma^z_i$, 1 or $-1$: see [Measurements](measurements.md).

For the raising of a spin on any site, $L = \sqrt{g} \, \sigma^+_j = \sqrt{g} \, K_j c_j$, and for the dephasing of a site, $L = \sqrt{g} \, c^\dagger_j c_j$, the solution $\rho(t)$ of the Lindblad equation is in general not Gaussian. It is however the average of random states that are Gaussian, the quantum trajectories, which `mcsolve` computes.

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

## Each trajectory is Gaussian

<details markdown="1">
<summary>Proof for the operators that are linear in the fermions</summary>

Take first an operator $L_k$ that is linear in the fermions, and the [collision](open-systems.md#the-state-stays-gaussian) of the chain with the empty mode $f$. Instead of tracing out $f$ after the collision, we measure its occupation. The measurement keeps only the terms of the state with $f f^\dagger$ on both sides, if $f$ is empty, or with $f^\dagger f$, if it is full. The terms with $\sqrt{dt}$ have only one of the two operators $f$ and $f^\dagger$, and are not among them. From the formulas of that section the terms that remain are, to first order in $dt$,

$$
\left( \rho - \frac{dt}{2} \{ L^\dagger_k L_k, \rho \} \right) f f^\dagger
\qquad \text{and} \qquad
dt \; L_k \, \rho \, L^\dagger_k \, f^\dagger f .
$$

The two outcomes are the two cases above, no jump and a jump. The collision is an evolution with a quadratic Hamiltonian, and the [measurement of an occupation](measurements.md#state-after-a-measurement) leaves a Gaussian state: if $\rho$ is Gaussian, it is Gaussian in both cases. As in that section, the evolution for a finite time is the limit $dt \to 0$ of these collisions, one for each $L_k$, alternated with short evolutions with $H$.

</details>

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

## Evolution without jumps

Let $L_k = \sum_m l_{km} \gamma_m$, where for the raising of a spin and for the dephasing the $l_{km}$ are those of $\sqrt{g} \, c_j$. With the matrix $\mathcal{J}_{mn} = \sum_k l_{km} l^*_{kn}$, whose transpose is its complex conjugate,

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

We expand to first order in $dt$ the state after a time $dt$ without jumps.

<details markdown="1">
<summary markdown="span">Derivation of the equation of $M$ below</summary>

The average of an operator $O$ obeys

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

</details>

$$
\frac{dM}{dt} = N M - M N - 2 \, \mathrm{Im} \, \mathcal{J} - 2 \, M \; \mathrm{Im} \, \mathcal{J} \; M .
$$

The equation is not linear, because the state is normalized. It is eq. (22) of Pocklington and Clerk [1], written there for $1 + iM$ and with the $b_j$ of the opposite sign, and eq. (33) of Fang et al. [2], written for $-M$. In both papers it is integrated with the Runge-Kutta method. It can also be solved exactly.

## Solution without jumps

Let $\mathcal{E}(t)$ be the solution of

$$
\frac{d\mathcal{E}}{dt} = \left( N - 2i \, \mathrm{Im} \, \mathcal{J} \right) \mathcal{E} ,
\qquad \mathcal{E}(0) = 1 ,
$$

which for a constant $H$ is $\mathcal{E}(t) = e^{(N - 2i \, \mathrm{Im} \, \mathcal{J}) t}$. We call $M$ the covariance matrix at $t = 0$, and $\mathcal{Y}_1$ and $\mathcal{Y}_2$ the real and the imaginary part of the matrix $\mathcal{E}(t) \, (1 + iM)$:

$$
\mathcal{Y}_1(t) = \mathrm{Re} \, \mathcal{E}(t) - \mathrm{Im} \, \mathcal{E}(t) \, M ,
\qquad
\mathcal{Y}_2(t) = \mathrm{Re} \, \mathcal{E}(t) \, M + \mathrm{Im} \, \mathcal{E}(t) .
$$

Then

$$
M(t) = \mathcal{Y}_2(t) \; \mathcal{Y}_1(t)^{-1} .
$$

At $t = 0$ we have $\mathcal{Y}_1 = 1$ and $\mathcal{Y}_2 = M$. The matrix $\mathcal{Y}_1 + i \mathcal{Y}_2$ obeys the same linear equation as $\mathcal{E}$, whose real and imaginary parts are

$$
\frac{d\mathcal{Y}_1}{dt} = N \, \mathcal{Y}_1 + 2 \, \mathrm{Im} \, \mathcal{J} \; \mathcal{Y}_2 ,
\qquad
\frac{d\mathcal{Y}_2}{dt} = N \, \mathcal{Y}_2 - 2 \, \mathrm{Im} \, \mathcal{J} \; \mathcal{Y}_1 .
$$

<details markdown="1">
<summary markdown="span">Proof that $\mathcal{Y}_2 \, \mathcal{Y}_1^{-1}$ obeys the equation of $M(t)$</summary>

The derivative of the inverse is $d(\mathcal{Y}_1^{-1})/dt = - \mathcal{Y}_1^{-1} (d\mathcal{Y}_1/dt) \, \mathcal{Y}_1^{-1}$, hence

$$
\frac{d}{dt} \left( \mathcal{Y}_2 \, \mathcal{Y}_1^{-1} \right)
= N \, \mathcal{Y}_2 \, \mathcal{Y}_1^{-1} - 2 \, \mathrm{Im} \, \mathcal{J}
- \mathcal{Y}_2 \, \mathcal{Y}_1^{-1} \left( N + 2 \, \mathrm{Im} \, \mathcal{J} \; \mathcal{Y}_2 \, \mathcal{Y}_1^{-1} \right) ,
$$

which is the equation of $M(t)$.

</details>

The same matrices give the probability $p(t)$ that there is no jump until the time $t$. It is the product of the factors $1 - dt \, \langle \mathcal{R} \rangle$ of all the short times, so that

$$
\frac{d}{dt} \ln p(t) = - \langle \mathcal{R} \rangle = - \mathrm{Tr} \, \mathcal{J} + \mathrm{Tr} \left( \mathrm{Im} \, \mathcal{J} \; M(t) \right) .
$$

On the other hand, the derivative of a determinant is $d \ln \det \mathcal{Y}_1 / dt = \mathrm{Tr} \left( (d\mathcal{Y}_1/dt) \, \mathcal{Y}_1^{-1} \right)$. This is $\mathrm{Tr} \, N + 2 \, \mathrm{Tr} ( \mathrm{Im} \, \mathcal{J} \; M(t) )$, and $\mathrm{Tr} \, N = 0$. Since $p(0) = 1$ and $\det \mathcal{Y}_1(0) = 1$,

$$
p(t) = e^{- t \, \mathrm{Tr} \, \mathcal{J}} \, \sqrt{ \det \mathcal{Y}_1(t) } .
$$

The probability of no jump in a finite time is never zero, since the rate $\langle \mathcal{R} \rangle$ is bounded. The matrix $\mathcal{Y}_1(t)$ can therefore always be inverted.

As an example, take one site with the loss rate $g$, without $H$, and with $\langle c^\dagger c \rangle = n$ at $t = 0$. With $\epsilon = \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ we have $M = (1 - 2n) \, \epsilon$, $\mathrm{Im} \, \mathcal{J} = -\frac{g}{4} \, \epsilon$ and $\mathrm{Tr} \, \mathcal{J} = \frac{g}{2}$. Since $(i \epsilon)^2 = 1$,

$$
\mathcal{E}(t) = e^{i \epsilon \, g t / 2} = \cosh \frac{g t}{2} + i \epsilon \, \sinh \frac{g t}{2} ,
\qquad
\mathcal{Y}_1(t) = \cosh \frac{g t}{2} + (1 - 2n) \, \sinh \frac{g t}{2} ,
\qquad
p(t) = 1 - n + n \, e^{-g t} .
$$

The site is empty with the probability $1 - n$, or it is full and has not lost its fermion yet.

If $H$ depends on time, $\mathcal{E}$ is a product of [the same steps](time-evolution.md#one-step) as in a closed system, with $N(t) - 2i \, \mathrm{Im} \, \mathcal{J}$ in the place of $N(t)$. As [for the averaged state](open-systems.md#hamiltonians-that-depend-on-time), each of the two exponentials of a step is the evolution without jumps for a time $dt/2$ with a constant $H$, so that $M$ remains the covariance matrix of a state.

## Steps without jumps

The matrix $\mathcal{E}(t)$ is not unitary. For a vector $y$, the square norm of $\mathcal{E} y$ has the derivative $(\mathcal{E} y)^\dagger \left( -4i \, \mathrm{Im} \, \mathcal{J} \right) \mathcal{E} y$, since $N$ cancels with its transpose, and the matrix in the brackets is Hermitian, with eigenvalues between $\pm 4 \, \| \mathrm{Im} \, \mathcal{J} \|$: the square norm grows at most as $e^{4 \| \mathrm{Im} \mathcal{J} \| t}$. Hence $\|\mathcal{E}(t)\| \le e^{2 \| \mathrm{Im} \mathcal{J} \| t}$. After a long time the elements of $\mathcal{Y}_1$ and $\mathcal{Y}_2$ are very large, and the digits of $M$ are lost in $\mathcal{Y}_2 \, \mathcal{Y}_1^{-1}$. The library divides the time in steps with $2 \, \| \mathrm{Im} \, \mathcal{J} \| \, dt \le 1$, and computes $M$ after each of them, so that these elements remain small. With one jump operator of rate $g$ on each site, $\| \mathrm{Im} \, \mathcal{J} \| = g/4$ and a step is not longer than $2/g$.

## Time of the jumps

The next jump happens after the time $t$ with the probability $p(t)$. Let $\xi$ be a random number with a uniform distribution between 0 and 1. The probability that $\xi < p(t)$ is $p(t)$: the time at which the decreasing function $p(t)$ becomes equal to $\xi$ has the distribution that we need. If $p(t)$ remains above $\xi$ until the last time, there are no more jumps. This happens for example in a state on which all the $L_k$ vanish.

For state vectors $p(t)$ is their square norm, and the times of the jumps are chosen in the same way, as in `qutip.mcsolve`. In [3] they are drawn from a grid of times. Here $p(t)$ is known at any time from the formula above: the only time-step error is that of $\mathcal{E}(t)$ when $H$ depends on time. The equation $\ln p(t) = \ln \xi$ is solved with Newton's method, since the derivative $- \langle \mathcal{R} \rangle$ is known too. The iterations stop when $p(t)$ is equal to $\xi$ within a relative error of $10^{-8}$.

## State after a jump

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

This is eq. (29) of [1]. For the raising of a spin the elements of $M'$ between a site before $j$ and the site $j$ or one after it change sign, as derived above. For the dephasing $M'$ is that [after a measurement](measurements.md#state-after-a-measurement) with $o_j = -1$.

When $\langle L^\dagger_k L_k \rangle$ is small, its rounding errors are amplified. The eigenvalues of $1 + iM$ are between 0 and 2, so that $\sum_m |y_m|^2 = l_k^\dagger (1 + iM)^2 \, l_k \le 2 \, l_k^\dagger (1 + iM) \, l_k = 2 \, \langle L^\dagger_k L_k \rangle$, and for a pure state, where the eigenvalues are 0 and 2, the two sides are equal. As for a [measurement](measurements.md#precision), the library uses $\frac{1}{2} \sum_m |y_m|^2$ if the rounding errors make it the larger of the two.

## What the averages mean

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

as we see by writing $c^\dagger_j c_j = (1 - \sigma^z_j)/2$. The jump operators $\sqrt{g} \, c^\dagger_j c_j$ and $\sqrt{g/4} \, \sigma^z_j$ give the same Lindblad equation. In the second case the jumps are unitary: without $H$ the entropy of a trajectory is constant. In the first case they are measurements, and without $H$ every trajectory tends to a state in which all the sites are empty or full. `dephasing` is the first case. With `ssesolve` the occupations are measured in a third way, [continuously](measurements.md#the-entropy-depends-on-the-measurement).

The average over the trajectories has a statistical error. `mcsolve` returns its standard error: the standard deviation of the values in the trajectories, divided by the square root of their number.

## Trajectories and periodic boundaries

The operator $c^\dagger_j c_j$ commutes with $P$. With dephasing alone a state of definite parity keeps it in every trajectory, and in a periodic chain it evolves with the Hamiltonian $H^{(p)}$ of its sector. The other jumps change the parity, and after each of them the Hamiltonian of the spin chain is that of the other sector. `mcsolve` does not change $H$: with these jumps it refuses a `PeriodicSpinChain` and its sectors, and `spin_raising` is refused if $H$ couples the first and the last site. With loss and gain and `FermionicHamiltonian(A, B)` the result is that of the closed chain of fermions described [in the previous page](open-systems.md#periodic-boundaries).

## References

1. A. Pocklington and A. A. Clerk, *Efficient simulation of nontrivial dissipative spin chains via stochastic unraveling*, [PRX Quantum 6, 030349 (2025)](https://doi.org/10.1103/vptq-xy6h), [arXiv:2503.23469](https://arxiv.org/abs/2503.23469).
2. Y. Fang, H. Choi, M. Lee and M.-S. Choi, *Efficient Gaussian simulations of fermionic open quantum systems*, [Adv. Quantum Technol. 9, e00758 (2026)](https://doi.org/10.1002/qute.202500758), [arXiv:2603.21662](https://arxiv.org/abs/2603.21662).
3. M. Radaelli, G. T. Landi and F. C. Binder, *Gillespie algorithm for quantum jump trajectories*, [Phys. Rev. A 110, 062212 (2024)](https://doi.org/10.1103/PhysRevA.110.062212), [arXiv:2303.15405](https://arxiv.org/abs/2303.15405).
