# Measurements

Symbols defined in other pages:

- $c_i$ are the fermionic operators on the $L$ sites of the chain: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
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
<summary>Derivation for a weak measurement</summary>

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

## Sampling of all the sites

The probability of the outcomes $o_0, \dots, o_{L-1}$ of a measurement of all the sites is the product of the conditional probabilities

$$
\prod_{i=0}^{L-1} \frac{1 + o_i M^{(i)}_{2i, 2i+1}}{2} ,
$$

where $M^{(i)}$ is the covariance matrix after the outcomes of the sites from 0 to $i - 1$. A random configuration is therefore obtained by measuring the sites one after the other: $o_i$ is random with its conditional probability, and the matrix is updated. The $\sigma^z_i$ commute, so that the order of the sites does not change the distribution. The outcomes of the sites $j > i$ need only the block of the matrix with the rows and the columns of these sites, and its update after the measurement of the site $i$ needs only this block and the elements between it and the site $i$. `sample_occupations` updates only this block. The number of elements updated for one configuration is $\sum_i 4 (L - i)^2 \simeq 4 L^3 / 3$, instead of $4 L^3$ for the whole matrix.

The same probability is the [overlap](gaussian-states.md#overlap) of $\rho$ with the pure state in which all the $\sigma^z_i$ have these values. The covariance matrix $M_o$ of this state has only the elements $(M_o)_{2i,2i+1} = -(M_o)_{2i+1,2i} = o_i$, hence

$$
\prod_{i=0}^{L-1} \frac{1 + o_i M^{(i)}_{2i, 2i+1}}{2} = \sqrt{ \det \frac{1 - M M_o}{2} } .
$$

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

An outcome of small probability is rare, unless it is forced. A forced outcome gives a warning if $p < 10^{-6}$. If $p < 10^{-12}$ it is refused, since after many steps of evolution the computed probability of an impossible outcome can be close to this value.

## References

1. S. Bravyi, *Lagrangian representation for fermionic linear optics*, [arXiv:quant-ph/0404180](https://arxiv.org/abs/quant-ph/0404180), sections II, IV and VIII.
