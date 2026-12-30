---
description: The state after a projective or weak measurement of a site, continuous monitoring, the sampling of all the sites and the number of fermions.
---

# Measurements

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $G$ and $F$ are the correlation matrices: see [Correlation matrices](gaussian-states.md#correlation-matrices).
- $\sigma^z_i = 1 - 2 c^\dagger_i c_i$ is a Pauli matrix of the site $i$: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $P$ is the fermion parity: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in the order $a_0, b_0, a_1, b_1, \dots$, and $M$ is their covariance matrix: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $\gamma_I$ is the ordered product of the $\gamma_m$ with $m$ in the set $I$, and $M_I$ is the block of $M$ with these rows and columns: see [Overlap](gaussian-states.md#overlap).
- $\mathrm{Pf}$ is the Pfaffian: see [Wick's theorem](correlations.md#wicks-theorem).

A measurement of the occupation $c^\dagger_i c_i$ of the site $i$ gives 0 or 1. It is a measurement of $\sigma^z_i$ in the spin chain, whose outcome we call $o_i = \pm 1$: the occupation is $(1 - o_i)/2$, and a spin down is a fermion. The operator $c^\dagger_i c_i$ does not contain the Jordan-Wigner string, so that the state after the measurement is the same for the fermions and for the spins.

With $a = 2i$ and $b = 2i + 1$, the outcome $o_i$ has the probability $(1 + o_i M_{ab})/2$. The state after the measurement is Gaussian, and its covariance matrix $M'$ is

$$
M'_{mn} = M_{mn} + \frac{o_i}{1 + o_i M_{ab}} \left( M_{mb} M_{na} - M_{ma} M_{nb} \right) ,
\qquad m, n \notin \{a, b\} ,
$$

while the rows and the columns $a$ and $b$ of $M'$ vanish, except $M'_{ab} = -M'_{ba} = o_i$. These formulas hold for pure and mixed Gaussian states. `measure_occupation` uses them, and their cost is $O(L^2)$. With the argument `strength` it also makes [weak measurements](#weak-measurements), which change the state less.

## State after a measurement

The projector on the states with $\sigma^z_i = o_i$ is $\Pi_i = (1 + o_i \sigma^z_i)/2$. The probability of the outcome is

$$
\mathrm{Tr} \, \rho \, \Pi_i = \frac{1 + o_i \langle \sigma^z_i \rangle}{2} = \frac{1 + o_i M_{ab}}{2} ,
$$

since $M_{ab} = \langle \sigma^z_i \rangle$, and the state after the measurement is

$$
\rho' = \frac{\Pi_i \, \rho \, \Pi_i}{\mathrm{Tr} \, \rho \, \Pi_i} .
$$

<details markdown="1">
<summary>Proof that the state is Gaussian, and derivation of its covariance matrix</summary>

We compute its averages, which we denote by $\langle \cdots \rangle'$, for all the products of the Majorana operators. Let $I$ be a set of $r$ indices different from $a$ and $b$.

**Products without $\gamma_a$ and $\gamma_b$.** The operator $\gamma_I$ commutes with $\sigma^z_i = -i \gamma_a \gamma_b$, hence $\langle \gamma_I \rangle' = \langle \gamma_I \Pi_i \rangle / \mathrm{Tr} \, \rho \, \Pi_i$, that is

$$
\langle \gamma_I \rangle' = \frac{\langle \gamma_I \rangle - i \, o_i \, \langle \gamma_I \gamma_a \gamma_b \rangle}{1 + o_i M_{ab}} .
$$

For odd $r$ it vanishes. For $r = 2n$ we use [Wick's theorem](correlations.md#wicks-theorem). We put $a$ and $b$ after the indices of $I$, and define the antisymmetric matrix of size $2n + 2$

$$
X(u) = \begin{pmatrix} M_I & v \\ -v^T & u \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix} \end{pmatrix} ,
$$

where the $2n \times 2$ block $v$ has the columns $M_{ma}$ and $M_{mb}$, with $m$ in $I$. Then $\langle \gamma_I \rangle = \mathrm{Pf} (i M_I) = i^n \, \mathrm{Pf} \, M_I$ and

$$
-i \, \langle \gamma_I \gamma_a \gamma_b \rangle = -i \; i^{n+1} \, \mathrm{Pf} \, X(M_{ab}) = i^n \, \mathrm{Pf} \, X(M_{ab}) .
$$

In the sum over the pairings, the element $u$ appears only when $a$ is paired with $b$, and it multiplies all the pairings of the other indices: $\mathrm{Pf} \, X(u) = \mathrm{Pf} \, X(0) + u \, \mathrm{Pf} \, M_I$. Since $o_i^2 = 1$,

$$
\mathrm{Pf} \, M_I + o_i \, \mathrm{Pf} \, X(M_{ab})
= o_i \left[ \mathrm{Pf} \, X(M_{ab}) + o_i \, \mathrm{Pf} \, M_I \right]
= o_i \, \mathrm{Pf} \, X(u) ,
\qquad u = M_{ab} + o_i .
$$

This Pfaffian is that of a smaller matrix. For $u \neq 0$ let $T$ be the matrix with the blocks $1$ and $v \, u^{-1} \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ in the first row, and $0$ and $1$ in the second. Its determinant is 1, and $T X(u) T^T$ is the matrix without the blocks $v$ and $-v^T$ and with $M_I - u^{-1} v \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix} v^T$ in the place of $M_I$. From $\mathrm{Pf} (T X T^T) = \det T \; \mathrm{Pf} \, X$,

$$
\mathrm{Pf} \, X(u) = u \, \mathrm{Pf} \left[ M_{mn} - \frac{M_{ma} M_{nb} - M_{mb} M_{na}}{u} \right]_{m, n \in I} .
$$

We have $u = o_i (1 + o_i M_{ab})$ and $1/u = o_i / (1 + o_i M_{ab})$: the matrix in the brackets is the block $M'_I$ of the matrix $M'$ defined above, and the factor $o_i u$ cancels the denominator of $\langle \gamma_I \rangle'$. Therefore

$$
\langle \gamma_I \rangle' = i^n \, \mathrm{Pf} \, M'_I .
$$

**Products with $\gamma_a$ or $\gamma_b$.** Each of the two operators anticommutes with $\sigma^z_i$, so that $\Pi_i \gamma_a \Pi_i = \Pi_i \gamma_b \Pi_i = 0$: the average of a product with only one of them vanishes. If both are present we use $\gamma_a \gamma_b = i \sigma^z_i$ and $\sigma^z_i \Pi_i = o_i \Pi_i$, which give $\langle \gamma_I \gamma_a \gamma_b \rangle' = i \, o_i \, \langle \gamma_I \rangle'$.

In all the cases the result is the Pfaffian of the block of $i M'$, whose rows $a$ and $b$ have only the element $M'_{ab} = o_i$ and its opposite. The state $\rho'$ has the covariance matrix $M'$ and all its averages are given by Wick's theorem. Hence it is [the Gaussian state](gaussian-states.md#covariance-matrices-of-states) with this matrix, and the singular values of $M'$ are not larger than 1.

The formula with $m$ or $n$ equal to $a$ or $b$ is not valid: the elements of these rows and columns come from the second case.

</details>

The state $\rho'$ is the product of a state of the site $i$ and of a state of the other sites. If $\rho$ is pure, so is $\rho'$. The projector commutes with $P$: a state of definite parity keeps it. For a spin chain with periodic boundaries the evolution after the measurement is therefore given by the Hamiltonian of the same sector.

Bravyi [1] derives the state after the measurement with Grassmann variables. For the first mode and the outcome "empty", our $o_0 = 1$, he obtains the matrix $(1 - M K)^{-1} M$ on the other modes, where his $K$, which is not our string $K_i$, has only the elements $K_{ab} = -K_{ba} = 1$. His covariance matrix is $\langle i \gamma_m \gamma_n \rangle$, with $b_j$ of the opposite sign, which is ours with the opposite sign of the elements between two $a_j$ or two $b_j$. This change of signs leaves the formula of $M'$ as it is, and the two results coincide.

## Weak measurements

A weak measurement gives less information on the site, and changes the state less. Its strength $s$ is between 0 and 1. The outcome is again $o_i = \pm 1$, and we write $\zeta = o_i s$. In the place of the projector $\Pi_i$ there is the operator

$$
\Pi_i(\zeta) = \frac{1 + \zeta \sigma^z_i}{2} ,
$$

which is $\Pi_i$ for $s = 1$. Its eigenvalues $(1 \pm \zeta)/2$ are not negative, and $\Pi_i(s) + \Pi_i(-s) = 1$. The probability of the outcome and the state after the measurement are

$$
\mathrm{Tr} \, \rho \, \Pi_i(\zeta) = \frac{1 + \zeta M_{ab}}{2} ,
\qquad
\rho' = \frac{\sqrt{\Pi_i(\zeta)} \, \rho \, \sqrt{\Pi_i(\zeta)}}{\mathrm{Tr} \, \rho \, \Pi_i(\zeta)} .
$$

For $s < 1$ the outcome is only a record: $\Pi_i(\zeta)$ is not a projector, and the site is not left with $\sigma^z_i = o_i$. The state $\rho'$ is Gaussian also in this case, and its covariance matrix is, for $m, n \notin \{a, b\}$,

$$
\begin{aligned}
M'_{mn} &= M_{mn} + \frac{\zeta}{1 + \zeta M_{ab}} \left( M_{mb} M_{na} - M_{ma} M_{nb} \right) , \\
M'_{ma} &= \frac{\sqrt{1 - \zeta^2}}{1 + \zeta M_{ab}} \, M_{ma} ,
\qquad
M'_{mb} = \frac{\sqrt{1 - \zeta^2}}{1 + \zeta M_{ab}} \, M_{mb} , \\
M'_{ab} &= \frac{M_{ab} + \zeta}{1 + \zeta M_{ab}} .
\end{aligned}
$$

For $\zeta = \pm 1$ these are the formulas of the projective measurement: the second line vanishes, and $M'_{ab} = \zeta$. For $\zeta = 0$ the state does not change. `measure_occupation` uses these formulas for every strength.

<details markdown="1">
<summary markdown="span">Derivation, with $\sqrt{\Pi_i(\zeta)} \, \gamma_a \sqrt{\Pi_i(\zeta)} = \frac{1}{2} \sqrt{1 - \zeta^2} \, \gamma_a$</summary>

To derive them for $\zeta \neq 0$ we repeat the three steps of the section [State after a measurement](#state-after-a-measurement), with the same set $I$ of $r$ indices and the same matrix $X(u)$. We use again the two properties of its Pfaffian, $\mathrm{Pf} \, X(u) = \mathrm{Pf} \, X(0) + u \, \mathrm{Pf} \, M_I$ and

$$
\mathrm{Pf} \, X(u) = u \, \mathrm{Pf} \left[ M_{mn} - \frac{M_{ma} M_{nb} - M_{mb} M_{na}}{u} \right]_{m, n \in I} .
$$

**Products without $\gamma_a$ and $\gamma_b$.** The operator $\gamma_I$ commutes with $\sigma^z_i$, and therefore with $\sqrt{\Pi_i(\zeta)}$. As before, with $\zeta$ in the place of $o_i$,

$$
\langle \gamma_I \rangle' = \frac{\langle \gamma_I \rangle - i \, \zeta \, \langle \gamma_I \gamma_a \gamma_b \rangle}{1 + \zeta M_{ab}}
= i^n \, \frac{\mathrm{Pf} \, M_I + \zeta \, \mathrm{Pf} \, X(M_{ab})}{1 + \zeta M_{ab}}
$$

for $r = 2n$, and zero for odd $r$. The numerator is $\zeta \, \mathrm{Pf} \, X(u)$ with $u = M_{ab} + 1/\zeta$. Since $\zeta u = 1 + \zeta M_{ab}$ cancels the denominator, and $1/u = \zeta / (1 + \zeta M_{ab})$, the result is $i^n \, \mathrm{Pf} \, M'_I$. The denominator is not zero: for $s < 1$ it is at least $1 - s$, because $|M_{ab}| \le 1$, and for $s = 1$ it is twice the probability of the outcome.

**Products with $\gamma_a$ or $\gamma_b$.** We begin with $\gamma_a$. From $\sigma^z_i \gamma_a = -\gamma_a \sigma^z_i$ we have $\gamma_a \sqrt{\Pi_i(\zeta)} = \sqrt{\Pi_i(-\zeta)} \, \gamma_a$, and

$$
\sqrt{\Pi_i(\zeta)} \, \gamma_a \sqrt{\Pi_i(\zeta)} = \sqrt{\Pi_i(\zeta) \, \Pi_i(-\zeta)} \; \gamma_a = \frac{\sqrt{1 - \zeta^2}}{2} \, \gamma_a ,
$$

because $(1 + \zeta \sigma^z_i)(1 - \zeta \sigma^z_i) = 1 - \zeta^2$. Hence

$$
\langle \gamma_I \gamma_a \rangle' = \frac{\sqrt{1 - \zeta^2}}{1 + \zeta M_{ab}} \, \langle \gamma_I \gamma_a \rangle .
$$

For even $r$ it vanishes. For $r = 2n - 1$ the average on the right is $i^n$ times the Pfaffian of the matrix with the block $M_I$, the last column $M_{ma}$ and the last row $-M_{ma}$. To each row $m$ of $I$ we add the last row multiplied by $-\zeta M_{mb} / (1 + \zeta M_{ab})$, and we do the same with the columns. The Pfaffian does not change, because the matrix of this transformation has determinant 1. The last row and column do not change either, because their common element is zero, while the element $M_{mn}$ becomes

$$
M_{mn} + \frac{\zeta \, M_{mb} M_{na}}{1 + \zeta M_{ab}} - \frac{\zeta \, M_{nb} M_{ma}}{1 + \zeta M_{ab}} = M'_{mn} .
$$

Each pairing contains one element of the last column: multiplying this column and the last row by a number multiplies the Pfaffian by it. The factor in front of $\langle \gamma_I \gamma_a \rangle$ changes $M_{ma}$ into $M'_{ma}$, and $\langle \gamma_I \gamma_a \rangle'$ is $i^n$ times the Pfaffian of the block of $M'$ with the indices of $I$ and $a$.

For $\gamma_b$ the last column is $M_{mb}$, and to each row $m$ of $I$ we add the last row multiplied by $+\zeta M_{ma} / (1 + \zeta M_{ab})$, with the opposite sign. The element $M_{mn}$ becomes again

$$
M_{mn} - \frac{\zeta \, M_{ma} M_{nb}}{1 + \zeta M_{ab}} + \frac{\zeta \, M_{na} M_{mb}}{1 + \zeta M_{ab}} = M'_{mn} ,
$$

and the other steps are the same.

**Products with both.** Here $\gamma_a \gamma_b = i \sigma^z_i$ commutes with $\Pi_i(\zeta)$, and $\gamma_a \gamma_b \, (1 + \zeta \sigma^z_i) = \gamma_a \gamma_b + i \zeta$. For odd $r$ the average vanishes, and for $r = 2n$

$$
\langle \gamma_I \gamma_a \gamma_b \rangle' = \frac{\langle \gamma_I \gamma_a \gamma_b \rangle + i \, \zeta \, \langle \gamma_I \rangle}{1 + \zeta M_{ab}}
= i^{n+1} \, \frac{\mathrm{Pf} \, X(M_{ab}) + \zeta \, \mathrm{Pf} \, M_I}{1 + \zeta M_{ab}}
= i^{n+1} \, \frac{\mathrm{Pf} \, X(M_{ab} + \zeta)}{1 + \zeta M_{ab}} .
$$

We compare it with the Pfaffian of the block of $M'$ with the indices of $I$, $a$ and $b$. This block has the form of $X(u)$, with $M'_I$ in the place of $M_I$, the columns $M'_{ma}$ and $M'_{mb}$, and $u = M'_{ab}$. By the second property its Pfaffian is

$$
M'_{ab} \, \mathrm{Pf} \left[ M'_{mn} - \frac{1 - \zeta^2}{(1 + \zeta M_{ab})^2} \, \frac{M_{ma} M_{nb} - M_{mb} M_{na}}{M'_{ab}} \right]_{m, n \in I} .
$$

The combination $M_{ma} M_{nb} - M_{mb} M_{na}$ appears also in $M'_{mn}$. With $(1 + \zeta M_{ab}) M'_{ab} = M_{ab} + \zeta$ its total coefficient is

$$
- \frac{\zeta}{1 + \zeta M_{ab}} - \frac{1 - \zeta^2}{(1 + \zeta M_{ab}) (M_{ab} + \zeta)}
= - \frac{\zeta M_{ab} + \zeta^2 + 1 - \zeta^2}{(1 + \zeta M_{ab}) (M_{ab} + \zeta)}
= - \frac{1}{M_{ab} + \zeta} .
$$

The second property, now with $u = M_{ab} + \zeta$, gives for the Pfaffian of the block

$$
\frac{M'_{ab}}{M_{ab} + \zeta} \, \mathrm{Pf} \, X(M_{ab} + \zeta) = \frac{\mathrm{Pf} \, X(M_{ab} + \zeta)}{1 + \zeta M_{ab}} ,
$$

as in the average above. We have divided by $M_{ab} + \zeta$, but the two sides are continuous functions of $M_{ab}$, and they are equal also where it vanishes.

</details>

All the averages in $\rho'$ are therefore given by Wick's theorem with the matrix $M'$. As for a projective measurement, a pure state stays pure and a state of definite parity keeps it.

### Average over the outcomes

If the outcome is not recorded, the state after the measurement is the average of the two states $\rho'$ with their probabilities,

$$
\sum_{o_i = \pm 1} \sqrt{\Pi_i(o_i s)} \, \rho \, \sqrt{\Pi_i(o_i s)} .
$$

We write $\rho = \rho_+ + \rho_-$ with $\rho_\pm = (\rho \pm \sigma^z_i \, \rho \, \sigma^z_i)/2$, so that $\rho_+$ commutes with $\sigma^z_i$ and $\rho_-$ anticommutes with it. The part $\rho_+$ does not change, since $\Pi_i(s) + \Pi_i(-s) = 1$. The part $\rho_-$ behaves as $\gamma_a$ above: each of the two terms is $\frac{1}{2} \sqrt{1 - s^2} \, \rho_-$. The result is $\rho_+ + \sqrt{1 - s^2} \, \rho_-$.

The dephasing of the site with the rate $g$, whose jump operator is $\sqrt{g} \, c^\dagger_i c_i$, has the Lindblad equation $\frac{d\rho}{dt} = \frac{g}{4} (\sigma^z_i \, \rho \, \sigma^z_i - \rho)$: see [What the averages mean](quantum-trajectories.md#what-the-averages-mean). It leaves $\rho_+$ as it is, and $\frac{d\rho_-}{dt} = -\frac{g}{2} \rho_-$. After a time $t$ the state is $\rho_+ + e^{-gt/2} \rho_-$. A weak measurement without its record is therefore a dephasing with

$$
\sqrt{1 - s^2} = e^{-gt/2} .
$$

A projective measurement corresponds to $gt \to \infty$. The averaged state is in general not Gaussian.

## Continuous monitoring

Many weak measurements, one after the other in very short times, describe an instrument that observes the occupation of a site without interruption. `ssesolve` evolves a chain in which some sites are monitored in this way. The rate of the site $j$ is $g_j$, and the operator that describes its monitoring is $\sqrt{g_j} \, c^\dagger_j c_j$, the one of the [dephasing](quantum-trajectories.md#what-the-averages-mean).

### Measurement for a time dt

We consider first one site $i$ with the rate $g$, without the Hamiltonian. We measure $\sigma^z_i$ for a time $dt$. The result is a real number $y$, the record, and the state changes with the operator

$$
A(y) = \left[ \frac{e^{-y^2 / (2 dt)}}{\sqrt{2 \pi \, dt}} \right]^{1/2} e^{-g \, dt / 4} \; e^{\sqrt{g} \, y \, \sigma^z_i / 2} ,
$$

which means that $y$ has the probability density $\mathrm{Tr} \, \rho \, A(y)^2$, and that after the measurement the state is $A(y) \, \rho \, A(y)$, divided by its trace. To find the density, we apply $A(y)^2$ to a state with $\sigma^z_i = o$. The three exponents are a square,

$$
- \frac{y^2}{2 dt} - \frac{g \, dt}{2} + \sqrt{g} \, o \, y = - \frac{(y - o \sqrt{g} \, dt)^2}{2 dt} ,
$$

since $o^2 = 1$. This is a Gaussian with average $o \sqrt{g} \, dt$ and variance $dt$, whose integral is 1. The two values of $o$ have the probabilities $(1 \pm M_{ab})/2$, and the density of $y$ is the sum of the two Gaussians with these weights. We can therefore draw $y$ in two steps: first $o = \pm 1$, with the probability $(1 + o M_{ab})/2$, and then

$$
y = o \sqrt{g} \, dt + \sqrt{dt} \, \xi ,
$$

where $\xi$ is a normal random number, with average 0 and variance 1. The number $o$ is not an outcome: only $y$ is known, and for a short time the noise is much larger than the term with $o$.

The state after the measurement depends on $y$ only through

$$
x = \sqrt{g} \, y , \qquad
e^{x \sigma^z_i} = \cosh x + \sigma^z_i \sinh x = \cosh x \, (1 + \zeta \sigma^z_i) , \qquad \zeta = \tanh x .
$$

The operator $A(y)^2$ is proportional to $\Pi_i(\zeta)$: the measurement changes the state as a [weak measurement](#weak-measurements) with $\zeta = \tanh x$, and $\sqrt{1 - \zeta^2} = 1 / \cosh x$. The state stays Gaussian, and the formulas for $M'$ are those of that section.

Two properties hold for any $dt$, short or long.

**Two measurements in a row are one.** Let the records of the times $dt_1$ and $dt_2$ be $y_1$ and $y_2$. The two operators commute, and their product contains only $e^{\sqrt{g} (y_1 + y_2) \sigma^z_i / 2}$: the final state is that of one measurement with the record $y_1 + y_2$. The joint density of the two records is $\mathrm{Tr} \, \rho \, A(y_1)^2 A(y_2)^2$: for each value of $o$ the product of two Gaussians, with the same weights $(1 \pm M_{ab})/2$. For a given $o$ the sum has the average $o \sqrt{g} \, (dt_1 + dt_2)$ and the variance $dt_1 + dt_2$, as the record of one measurement for the time $dt_1 + dt_2$. Without $H$ the result does not depend on the division into steps.

**The average is the dephasing.** We write $\rho = \rho_+ + \rho_-$ as [before](#average-over-the-outcomes). The part $\rho_+$ commutes with $A(y)$, and the integral of $A(y)^2$ is 1: this part does not change. The part $\rho_-$ anticommutes with $\sigma^z_i$. When we move it to the right of the second operator, the exponential of $\sigma^z_i$ changes its sign and cancels the first one:

$$
\int A(y) \, \rho_- \, A(y) \, dy = e^{-g \, dt / 2} \rho_- .
$$

This is the dephasing of the site with the rate $g$ for the time $dt$.

### The limit of short times

For $dt \to 0$ the average of $y$ is $\sqrt{g} \, \langle \sigma^z_i \rangle \, dt$, and its variance is $dt$ up to a term of order $dt^2$:

$$
y = \sqrt{g} \, \langle \sigma^z_i \rangle \, dt + dW^z ,
$$

where $dW^z$ is the increment of a Wiener process, with $(dW^z)^2 = dt$. We expand the state vector $\psi$ after the measurement to the order $dt$, with $y^2 = dt$.

<details markdown="1">
<summary markdown="span">Derivation of the change $d\psi$ of the state below</summary>

Without the constants,

$$
e^{\sqrt{g} \, y \, \sigma^z_i / 2} \, \psi = \left( 1 + \frac{\sqrt{g}}{2} \, \sigma^z_i \, y + \frac{g}{8} \, dt \right) \psi .
$$

Its square norm is $\langle e^{\sqrt{g} \, y \, \sigma^z_i} \rangle = 1 + \sqrt{g} \, \langle \sigma^z_i \rangle \, y + \frac{g}{2} \, dt$. Since $(1 + v)^{-1/2} = 1 - \frac{v}{2} + \frac{3}{8} v^2 + \dots$, we divide by the norm with the factor

$$
1 - \frac{\sqrt{g}}{2} \, \langle \sigma^z_i \rangle \, y - \frac{g}{4} \, dt + \frac{3g}{8} \, \langle \sigma^z_i \rangle^2 dt .
$$

The change of $\psi$ is the product of the two factors, minus 1:

$$
d\psi = \left[ \frac{\sqrt{g}}{2} \left( \sigma^z_i - \langle \sigma^z_i \rangle \right) y + g \left( - \frac{1}{8} + \frac{3}{8} \langle \sigma^z_i \rangle^2 - \frac{1}{4} \sigma^z_i \langle \sigma^z_i \rangle \right) dt \right] \psi .
$$

With the expression of $y$ the first term gives also $\frac{g}{2} \left( \sigma^z_i \langle \sigma^z_i \rangle - \langle \sigma^z_i \rangle^2 \right) dt$. The sum of the terms with $dt$ is $-\frac{g}{8} \left( 1 - 2 \sigma^z_i \langle \sigma^z_i \rangle + \langle \sigma^z_i \rangle^2 \right) dt = - \frac{g}{8} \left( \sigma^z_i - \langle \sigma^z_i \rangle \right)^2 dt$, and

</details>

$$
d\psi = \left[ \frac{\sqrt{g}}{2} \left( \sigma^z_i - \langle \sigma^z_i \rangle \right) dW^z - \frac{g}{8} \left( \sigma^z_i - \langle \sigma^z_i \rangle \right)^2 dt \right] \psi .
$$

**The records of the occupations.** `ssesolve` uses, as QuTiP, the record of the operator $L = \sqrt{g} \, n_i$, with $n_i = c^\dagger_i c_i = (1 - \sigma^z_i)/2$, and returns the current $dY/dt$ averaged between two times of `tlist`. Since $L + L^\dagger = \sqrt{g} \, (1 - \sigma^z_i)$, it is

$$
dY = \sqrt{g} \, dt - y = 2 \sqrt{g} \, \langle n_i \rangle \, dt + dW ,
\qquad dW = - dW^z .
$$

The two records contain the same information, and $dW$ has the same distribution as $dW^z$. With $\sigma^z_i - \langle \sigma^z_i \rangle = -2 \left( n_i - \langle n_i \rangle \right)$, for all the monitored sites and with the Hamiltonian,

$$
d\psi = - i H \psi \, dt + \sum_j \left[ \sqrt{g_j} \left( n_j - \langle n_j \rangle \right) dW_j - \frac{g_j}{2} \left( n_j - \langle n_j \rangle \right)^2 dt \right] \psi .
$$

This is the stochastic Schrödinger equation of the continuous measurement of the $n_j$, eq. (3) of Cao, Tilloy and De Luca [2]. They compute it for pure states with a fixed number of fermions, and draw the record from a single Gaussian with the average $2 \sqrt{g_j} \, \langle n_j \rangle \, dt$. This is the same only for short times.

**The covariance matrix.** We expand in the same way the update of $M$, which holds also for mixed states.

<details markdown="1">
<summary markdown="span">Derivation of the changes of the elements of $M$</summary>

To the order $dt$ we have $\zeta = \sqrt{g} \, y$ and $\zeta^2 = g \, dt$, hence, with $M_{ab} = \langle \sigma^z_i \rangle$,

$$
\frac{1}{1 + \zeta M_{ab}} = 1 - \sqrt{g} \, M_{ab} \, y + g M_{ab}^2 \, dt = 1 - \sqrt{g} \, M_{ab} \, dW^z ,
$$

because the two terms with $dt$ cancel when we insert $y = \sqrt{g} \, M_{ab} \, dt + dW^z$. The three formulas of $M'$ become, for $m, n \notin \{a, b\}$:

- $\dfrac{\zeta}{1 + \zeta M_{ab}} = \sqrt{g} \, y - g M_{ab} \, dt = \sqrt{g} \, dW^z$, and $dM_{mn} = \sqrt{g} \left( M_{mb} M_{na} - M_{ma} M_{nb} \right) dW^z$;
- $\sqrt{1 - \zeta^2} = 1 - \frac{g}{2} \, dt$, and $dM_{ma} = -\frac{g}{2} M_{ma} \, dt - \sqrt{g} \, M_{ab} M_{ma} \, dW^z$, and the same for $M_{mb}$;
- $\dfrac{M_{ab} + \zeta}{1 + \zeta M_{ab}} = M_{ab} + \left( 1 - M_{ab}^2 \right) \dfrac{\zeta}{1 + \zeta M_{ab}}$, and $dM_{ab} = \sqrt{g} \left( 1 - M_{ab}^2 \right) dW^z$.

</details>

We write them as one equation. Let $e_m$ be the column vector with the only element 1 in the place $m$. For the site $j$, with $a = 2j$ and $b = 2j + 1$, let $P_j = e_a e_a^T + e_b e_b^T$ be the projector on its two indices, and $J_j = e_a e_b^T - e_b e_a^T$. With the generator $N$ of the evolution with $H$, for which $dM/dt = N M - M N$ (see [Equation for the Majorana operators](time-evolution.md#equation-for-the-majorana-operators)),

$$
\begin{aligned}
dM = {} & (N M - M N) \, dt - \sum_j \frac{g_j}{2} \left( P_j M + M P_j - 2 P_j M P_j \right) dt \\
& + \sum_j \sqrt{g_j} \left[ J_j + (M e_b)(M e_a)^T - (M e_a)(M e_b)^T \right] dW^z_j .
\end{aligned}
$$

<details markdown="1">
<summary markdown="span">Check of the elements of $dM$</summary>

The matrix in the second sum is $P_j M (1 - P_j) + (1 - P_j) M P_j$, the elements of $M$ between the site $j$ and the others. The square brackets have the element $M_{mb} M_{na} - M_{ma} M_{nb}$ in the row $m$ and the column $n$. For $n = a$ it is $- M_{ab} M_{ma}$, since $M_{aa} = 0$. For $m = a$ and $n = b$ it is $- M_{ab}^2$, to which $J_j$ adds 1. They are the three cases above. The noise of different sites is independent, and the terms with $dW^z_i \, dW^z_j$ vanish.

</details>

The average of the noise is zero for any state before the measurement. The average of $M$ over the trajectories therefore obeys the equation without the last sum. It is linear in $M$, and exact.

### Steps with the Hamiltonian

In a chain that evolves with $H$ the measurements and the Hamiltonian act together. `ssesolve` divides the time into steps $dt$, and in each of them

1. the state evolves with $H$ for the time $dt/2$;
2. the sites are measured for the time $dt$, one after the other: the operators of different sites commute, and the order has no effect on the distribution of the results;
3. the state evolves with $H$ for the time $dt/2$.

Each of the three parts is exact, and the error comes only from the division.

<details markdown="1">
<summary markdown="span">Proof that the error of one step is of order $dt^3$</summary>

We can estimate it for the average of any function $f(\rho)$ of the state, also one that is not linear, as the entropy of a block. Let $e^{t \mathcal{L}_H} f$ be the function whose value in $\rho$ is that of $f$ in the state that evolves from $\rho$ with $H$ for the time $t$, and $e^{t \mathcal{L}_g} f$ the average of $f$ over the results of the measurements for the time $t$. The two are linear in $f$, and both are exponentials, because two evolutions in a row are one, as we have seen for the measurements. The exact average after the time $dt$ is $e^{dt (\mathcal{L}_H + \mathcal{L}_g)} f$, and that of a step is

$$
e^{\frac{dt}{2} \mathcal{L}_H} \, e^{dt \, \mathcal{L}_g} \, e^{\frac{dt}{2} \mathcal{L}_H} f
= e^{dt (\mathcal{L}_H + \mathcal{L}_g)} f + O(dt^3) .
$$

If $H$ depends on time, the functions $f(\rho, t)$ depend on it too, and $e^{t \mathcal{L}_H}$ also moves the time forward by $t$. The formula is the same, and $e^{\frac{dt}{2} \mathcal{L}_H}$ is the exact propagator of half a step.

The product is symmetric, and for this reason the terms with $dt^2$ are equal on the two sides.

</details>

After a fixed time the number of steps is proportional to $1/dt$, and the error of the averages is of order $dt^2$.

By default $dt$ is 0.2 divided by the largest of the rates and of the energy $2 \varepsilon_k$ of the fastest excitation, at any time if $H$ depends on time. For constant Hamiltonians we have computed the error of the averages $\overline{M}$ in this case without random numbers, since the average over the records multiplies the elements of $M$ between two sites $i$ and $j$ by $e^{-(g_i + g_j) dt / 2}$ in each step. In chains of 24 sites of several kinds (XX, Ising, XY, long-range and random), all monitored with the same rate, from 0.003 to 30 times the energy of the fastest excitation, the largest error of an element is 0.002. It is not larger at long times, and it becomes four times smaller when $dt$ is halved. If $H$ oscillates in time the period must also be long in comparison with $dt$: with six steps or more in a period the error is below 0.003, and with one or two steps in a period it grows with time. For an XX chain with $J^x_i = J^y_i = \sin \omega t$, a field of 0.1 and the rate equal to the energy of the fastest excitation, at the time 8 it is 0.03 with one step in a period and 0.12 with two. The mean entropy of half of an XX chain of four sites, over 400000 trajectories, changes by less than 0.001 if $dt$ is four times shorter.

### The entropy depends on the measurement

The averaged state of `ssesolve` obeys the Lindblad equation with the operators $\sqrt{g_j} \, c^\dagger_j c_j$, as that of `mcsolve` with the same `dephasing`. The averages of quantities linear in $\rho$ are the same. The trajectories are not: with `mcsolve` the state changes suddenly at the times of the jumps, which are projective measurements that find a fermion, and with `ssesolve` it changes a little in every step. Averages that are not linear in $\rho$, as that of an entropy, are different.

This is the entropy of half of an XX chain of 32 sites ($J^x_i = J^y_i = 1$, no field), averaged over 200 trajectories (1600 for $g = 4$), at the time 10. In the initial state the sites are full and empty in turn, and all of them are monitored with the rate $g$.

| $g$ | `ssesolve` | `mcsolve` |
|---|---|---|
| 0.5 | 2.91 ± 0.03 | 3.33 ± 0.04 |
| 1 | 1.81 ± 0.03 | 2.15 ± 0.04 |
| 2 | 0.88 ± 0.03 | 1.09 ± 0.03 |
| 4 | 0.35 ± 0.01 | 0.44 ± 0.01 |

An average entropy of the trajectories is a property of the chain and of the way in which it is observed. It has a meaning only together with the protocol of the measurements.

## Sampling of all the sites

The probability of the outcomes $o_0, \dots, o_{L-1}$ of a measurement of all the sites is the product of the conditional probabilities

$$
\prod_{i=0}^{L-1} \frac{1 + o_i M^{(i)}_{2i, 2i+1}}{2} ,
$$

where $M^{(i)}$ is the covariance matrix after the outcomes of the sites from 0 to $i - 1$. A random configuration is therefore obtained by measuring the sites one after the other: $o_i$ is random with its conditional probability, and the matrix is updated. The $\sigma^z_i$ commute, so that the order of the sites does not change the distribution. The measurement of the site $i$ adds to the matrix an antisymmetric product of the two rows of this site, as we have seen [above](#state-after-a-measurement). `sample_occupations` does not update the matrix: it keeps the two rows of every site that it has measured, and computes those of the next site from them and from the rows of $M$. The cost of one configuration is $O(L^3)$.

The same probability is the [overlap](gaussian-states.md#overlap) of $\rho$ with the pure state in which all the $\sigma^z_i$ have these values. The covariance matrix $M_o$ of this state has only the elements $(M_o)_{2i,2i+1} = -(M_o)_{2i+1,2i} = o_i$, hence

$$
\prod_{i=0}^{L-1} \frac{1 + o_i M^{(i)}_{2i, 2i+1}}{2} = \sqrt{ \det \frac{1 - M M_o}{2} } .
$$

## Number of fermions on some sites

We measure $\ell$ sites of the chain, neighbors or not, and count the fermions, that is the spins down. `full_counting_statistics` returns the probabilities $p_n$ of the results $n = 0, \dots, \ell$. Let $\mathcal{S}$ be the set of the sites, $M_{\mathcal{S}}$, $G_{\mathcal{S}}$ and $F_{\mathcal{S}}$ the blocks of $M$, $G$ and $F$ with these sites, and $J$ the $2\ell \times 2\ell$ matrix with the blocks $\begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$ on the diagonal. The generating function of the $p_n$ is

$$
\sum_{n=0}^{\ell} p_n z^n = \mathrm{Pf} \left[ \frac{1 + z}{2} J + \frac{1 - z}{2} M_{\mathcal{S}} \right]
= \prod_{j=1}^{\ell} \left[ \frac{1 + \mu_j}{2} + \frac{1 - \mu_j}{2} \, z \right] ,
$$

where the $\mu_j$ are the eigenvalues of $J^{-1} M_{\mathcal{S}}$. This matrix has $2\ell$ eigenvalues, which are equal two by two, and each $\mu_j$ is one of the two. They are real, or in pairs $\mu$ and $\mu^*$, and $|\mu_j| \le 1$.

If $F_{\mathcal{S}} = 0$ then $\mu_j = 1 - 2 \nu_j$, where the $\nu_j$ are the eigenvalues of $G_{\mathcal{S}}$: the modes of the block are independent, and each is full with the probability $\nu_j$. In general the two factors of a pair $\mu$, $\mu^*$ are, together,

$$
\frac{|1 + \mu|^2}{4} + \frac{1 - |\mu|^2}{2} \, z + \frac{|1 - \mu|^2}{4} \, z^2 .
$$

No coefficient is negative. The number of fermions is therefore distributed as a sum of independent random numbers: one with the values 0 and 1 for each real $\mu_j$, and one with the values 0, 1 and 2 for each pair. The average of $n$ is $\sum_j (1 - \mu_j)/2$, and its variance is $\sum_j (1 - \mu_j^2)/4$. In a pure state, for all the sites of the chain, $J^{-1} M$ is orthogonal and $|\mu_j| = 1$: each pair gives 0 or 2 fermions, and never one.

<details markdown="1">
<summary>Proof of the two formulas</summary>

**The Pfaffian.** The operator $z^{c^\dagger_i c_i}$ is 1 on an empty site and $z$ on a full one, that is $\frac{1 + z}{2} + \frac{1 - z}{2} \sigma^z_i$. We expand the product of these operators over the sites of $\mathcal{S}$. The term where $\sigma^z_i$ appears for the $m$ sites of a subset contains the average

$$
\Big\langle \prod_i \sigma^z_i \Big\rangle = (-i)^m \langle \gamma_I \rangle = (-i)^m \, \mathrm{Pf} (i M_I) = \mathrm{Pf} \, M_I ,
$$

where $I$ is the set of the $2m$ indices of these sites, since $\sigma^z_i = -i \gamma_{2i} \gamma_{2i+1}$. Hence

$$
\sum_n p_n z^n = \sum_I \left( \frac{1 + z}{2} \right)^{\ell - m} \left( \frac{1 - z}{2} \right)^m \mathrm{Pf} \, M_I .
$$

For any two numbers $x$ and $y$ the Pfaffian of $x J + y M_{\mathcal{S}}$ is the same sum, with $x$ and $y$ in the place of the two fractions. An element of $J$ pairs the two indices of one site, which are neighbors and can be taken out without a change of sign. The other sites form the set $I$, and their pairings give $y^m \, \mathrm{Pf} \, M_I$.

**The eigenvalues.** The square of the Pfaffian is the determinant, and $\det J = 1$, so that

$$
\Big( \sum_n p_n z^n \Big)^2 = \det \left[ \frac{1 + z}{2} + \frac{1 - z}{2} J^{-1} M_{\mathcal{S}} \right] .
$$

In what follows $i$ is only the imaginary unit, and $r$ and $s$ are sites of $\mathcal{S}$. We write a real vector $f$ with $2\ell$ components as a complex one with $\ell$ components, $v_r = f_{2r} + i f_{2r+1}$. Then $J^{-1}$ is the multiplication by $i$. With the [formulas of $G$ and $F$](gaussian-states.md#covariance-matrices-of-states), the matrix $J^{-1} M_{\mathcal{S}}$ is the map

$$
v \to S v + T v^* , \qquad S = 1 - 2 G_{\mathcal{S}} , \qquad T = -2 F_{\mathcal{S}} .
$$

In the variables $\mathcal{Q} v$, with $\mathcal{Q}$ unitary, $S$ becomes $\mathcal{Q} S \mathcal{Q}^\dagger$ and $T$ becomes $\mathcal{Q} T \mathcal{Q}^T$: the first stays Hermitian and the second antisymmetric. We choose $\mathcal{Q}$ so that their sum

$$
\mathcal{D} = \mathcal{Q} S \mathcal{Q}^\dagger + \mathcal{Q} T \mathcal{Q}^T
$$

is real. This is always possible. We build $\mathcal{Q}$ as a product of unitary matrices, and call again $S$ and $T$ the two matrices after each of them:

- The first element of the first column of $S + T$ is real, because $T$ has zeros on the diagonal. A unitary matrix that acts only on the other components brings the rest of the column to a vector with only its first element, and real.
- We do the same for the second column, with a matrix that acts only on the components after the second and does not change the first column, and so on. At the end the elements of $S + T$ on the diagonal and below it are real, and vanish below the first subdiagonal.
- If $S_{rs} + T_{rs}$ is real, the imaginary parts of $S_{rs}$ and $T_{rs}$ are opposite, and $S_{sr} + T_{sr} = S^*_{rs} - T_{rs}$ is real too.

With the final $S$ and $T$, whose sum is $\mathcal{D}$, the map sends a real $v$ to the real vector $\mathcal{D} v$. It sends $v = i f$, where now $f$ is real with $\ell$ components, to $i (S - T) f$, whose imaginary part is $\mathcal{D}^T f$, because $\mathrm{Re} \, S$ is symmetric and $\mathrm{Re} \, T$ antisymmetric. On the real and on the imaginary parts of $v$ it is therefore the matrix

$$
\begin{pmatrix} \mathcal{D} & \cdots \\ 0 & \mathcal{D}^T \end{pmatrix} ,
$$

which has twice the eigenvalues $\mu_j$ of $\mathcal{D}$. The determinant above is the square of $\det [ (1 + z)/2 + (1 - z) \mathcal{D} / 2 ]$, which is the product over the $\mu_j$. Two polynomials with the same square are equal up to a sign, and both are 1 for $z = 1$.

**The size of the eigenvalues.** $J^{-1}$ is orthogonal and the singular values of $M_{\mathcal{S}}$ are not larger than 1: neither are the $|\mu_j|$. They are the eigenvalues of the real matrix $\mathcal{D}$, and those that are not real are in conjugate pairs.

</details>

Klich [3] derives the determinant for a thermal state with pairing, in his eq. (50), and takes its square root with the sign that makes the generating function positive for $z > 0$. Up to the order of the indices $J^{-1} M_{\mathcal{S}}$ is a skew-Hamiltonian matrix. That the eigenvalues of these matrices are equal two by two, and the form with $\mathcal{D}$ and $\mathcal{D}^T$, are known: see section 2.2 of [4].

### Computation and precision

`full_counting_statistics` follows the proof. It computes $\mathcal{D}$ with $\ell - 1$ reflections, one for each factor of $\mathcal{Q}$, then the eigenvalues of $\mathcal{D}$, and multiplies the factors, with the two of a conjugate pair together. The rounding errors can make an $|\mu_j|$ larger than 1, by about $10^{-12}$ after 1000 evolutions: such a $\mu_j$ is divided by its modulus, so that no coefficient is negative and the sum of the $p_n$ stays 1. The cost is $O(\ell^3)$. The products contain only sums of numbers that are not negative: nothing cancels, and no probability is negative.

For a mixed state, or for a part of the chain, $J^{-1} M_{\mathcal{S}}$ need not have a basis of eigenvectors: $\mathcal{D}$ can be any real matrix with singular values up to 1. The rounding errors of its eigenvalues can then be large, but not those of the probabilities. The computed eigenvalues are those of a real matrix close to $\mathcal{D}$, which describes a state close to the given one.

We have compared this method with two others: the $2\ell$ eigenvalues of $J^{-1} M_{\mathcal{S}}$, joined two by two, and the Pfaffian at the $\ell + 1$ points $z = e^{2 \pi i k / (\ell + 1)}$, followed by a Fourier transform. These are the largest errors of the $p_n$, for states whose distribution is known: a block of a critical XX chain, the ground state of a critical periodic Ising chain, and a state where $\mathcal{D}$ has the elements 0.2 on the diagonal and 0.7 above it, for which the $p_n$ are those of a binomial distribution. To join the eigenvalues we round their real and imaginary parts to 9 decimals, and sort them by the real part and, where it is equal, by the imaginary part. We then take the average of the first and the second, of the third and the fourth, and so on, without the rounding.

| State | $\ell$ | from $\mathcal{D}$ | eigenvalues joined | Pfaffians |
|---|---|---|---|---|
| XX, block | 100 | $2 \cdot 10^{-15}$ | $8 \cdot 10^{-15}$ | $4 \cdot 10^{-15}$ |
| XX, block | 400 | $1 \cdot 10^{-14}$ | $8 \cdot 10^{-14}$ | |
| Ising | 100 | $4 \cdot 10^{-15}$ | $1 \cdot 10^{-14}$ | $6 \cdot 10^{-16}$ |
| Ising | 400 | $7 \cdot 10^{-15}$ | $1 \cdot 10^{-13}$ | |
| 0.2 and 0.7 | 100 | $1 \cdot 10^{-16}$ | $6 \cdot 10^{-3}$ | $2 \cdot 10^{-16}$ |
| 0.2 and 0.7 | 400 | $9 \cdot 10^{-17}$ | $5 \cdot 10^{-3}$ | |

In the last state the $2\ell$ computed eigenvalues are far from 0.2, and cannot be joined. The Pfaffians are precise, but there are $\ell + 1$ of them, with a total cost $O(\ell^4)$, and the probabilities that vanish come out with both signs. The errors are absolute: a probability much smaller than $10^{-13}$ has no correct digits.

As a check on long blocks, we have computed the variance of $n$ for $\ell$ neighboring sites of the infinite XX chain without field, where $G_{ij} = \sin[\pi (i - j)/2] / [\pi (i - j)]$. From 50 to 400 sites it differs from $[\ln (2 \ell) + 1 + 0.5772] / \pi^2$, where 0.5772 is Euler's constant, by less than $0.02 / \ell^2$.

## Precision

Let $p = (1 + o_i M_{ab})/2$ be the probability of the outcome, and $\delta$ the rounding error of the elements of $M$. The elements of $M$ and $M'$ are not larger than 1, so that the second term of $M'_{mn}$ is at most 2, and its numerator, which is $2p$ times this term, at most $4p$. For small $p$ the numerator and the denominator are both of order $p$ and have an error of order $\delta$: the error of $M'$ is of the order of $\delta / p$.

When $1 + o_i M_{ab} < 1$, we can control the denominator with the other elements of the rows $a$ and $b$. The singular values of $M$ are not larger than 1, and neither are the norms of its rows: $\sum_{m \neq a, b} M_{ma}^2 \le 1 - M_{ab}^2$, and the same holds for $b$. The sum of the two inequalities, divided by $2 (1 - o_i M_{ab})$, is

$$
\frac{1}{2 (1 - o_i M_{ab})} \sum_{m \neq a, b} \left( M_{ma}^2 + M_{mb}^2 \right) \le \frac{1 - M_{ab}^2}{1 - o_i M_{ab}} = 1 + o_i M_{ab} .
$$

For a pure state the rows have norm 1, and the two sides are equal. If the rounding errors make the right-hand side smaller than the left-hand side, the library uses the left-hand side as the denominator. A denominator that is too small would give a matrix $M'$ with singular values larger than 1, which is not the covariance matrix of a state.

For a [weak measurement](#weak-measurements) the probability is $p = (1 + \zeta M_{ab})/2$. We write the denominator as

$$
1 + \zeta M_{ab} = 1 + s \, o_i M_{ab} = (1 - s) + s \, (1 + o_i M_{ab}) ,
$$

where no term is negative. The library computes $1 + o_i M_{ab}$ as for a projective measurement, with its lower bound. This gives a lower bound of the whole denominator, which is again reached by the pure states. Since $p \ge (1 - s)/2$, the errors are of the order of $\delta / p \le 2 \delta / (1 - s)$: only a measurement of strength close to 1 can amplify them.

In the [continuous monitoring](#continuous-monitoring) $\zeta = \tanh x$ is 1 up to the rounding errors when $x$ is larger than about 19, while $\sqrt{1 - \zeta^2}$ is of the order of $10^{-8}$. The library computes it as $1 / \cosh x$ and not from $\zeta$, and uses it also in $1 - s = (1 - \zeta^2) / (1 + s)$.

After many steps the singular values of the matrix $M$ of a pure state can move away from 1. If the initial state is pure, `ssesolve` replaces $M$ every 100 steps by

$$
M + \frac{1}{2} M \, (1 + M^2) .
$$

If a singular value of $M$ is $1 + v$, the corresponding eigenvalues of $M^2$ are $-(1 + v)^2$, and the new singular value is $(1 + v) \left[ 3 - (1 + v)^2 \right] / 2 = 1 - \frac{3}{2} v^2 - \frac{1}{2} v^3$: the deviation becomes quadratic.

An outcome of small probability is rare, unless it is forced. A forced outcome gives a warning if $p < 10^{-6}$. If $p < 10^{-12}$ it is refused, since after many steps of evolution the computed probability of an impossible outcome can be close to this value.

## References

1. S. Bravyi, *Lagrangian representation for fermionic linear optics*, [Quantum Inf. Comput. 5, 216 (2005)](https://doi.org/10.26421/QIC5.3-3), [arXiv:quant-ph/0404180](https://arxiv.org/abs/quant-ph/0404180), sections II, IV and VIII.
2. X. Cao, A. Tilloy and A. De Luca, *Entanglement in a fermion chain under continuous monitoring*, [SciPost Phys. 7, 024 (2019)](https://doi.org/10.21468/SciPostPhys.7.2.024), [arXiv:1804.04638](https://arxiv.org/abs/1804.04638), sections 2 and 3.
3. I. Klich, *A note on the Full Counting Statistics of paired fermions*, [J. Stat. Mech. P11006 (2014)](https://doi.org/10.1088/1742-5468/2014/11/P11006), [arXiv:1403.7824](https://arxiv.org/abs/1403.7824), section VI.
4. Z. Liu, Y. Zhang, C. Ferreira and R. Ralha, *Structure-preserving Schur methods for computing square roots of real skew-Hamiltonian matrices*, [Electron. J. Linear Algebra 23 (2012)](https://doi.org/10.13001/1081-3810.1561), [arXiv:1201.5055](https://arxiv.org/abs/1201.5055), section 2.2.
