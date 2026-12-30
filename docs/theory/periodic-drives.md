---
description: Quasienergies and modes of one period of a drive, the modes at zero and at the edge of the zone, and the evolution over many periods.
---

# Periodic drives

Symbols defined in other pages:

- $H$ is a quadratic Hamiltonian of a chain with $L$ sites: see [Quadratic Hamiltonians](hamiltonians.md#quadratic-hamiltonians).
- $\sigma^x_i$ and $\sigma^z_i$ are Pauli matrices of the site $i$: see [Jordan-Wigner transformation](hamiltonians.md#jordan-wigner-transformation).
- $\Psi$ is the column vector of the $c_i$ and the $c^\dagger_i$, $\eta_k = w_k^\dagger \Psi$ are the quasiparticle operators, with the energies $\varepsilon_k$ and the vacuum $|0\rangle$, and $\bar{w}$ is the partner of a vector $w$: see [Bogoliubov transformation](hamiltonians.md#bogoliubov-transformation).
- $\gamma_m$ are the Majorana operators $a_j$ and $b_j$ in one list, and $M$ is their covariance matrix: see [Covariance matrix](gaussian-states.md#covariance-matrix).
- $\gamma_I$ is the ordered product of the $\gamma_m$ with $m$ in the set $I$: see [Overlap](gaussian-states.md#overlap).
- $D$ is the matrix of the relation $\Psi = D \gamma$: see [Occupations of the quasiparticles](gaussian-states.md#occupations-of-the-quasiparticles).
- $P$ is the fermion parity, and $\langle P \rangle = \mathrm{Pf} \, M$: see [Parity](gaussian-states.md#parity).
- $p$ is a parity sector of a periodic chain, 0 or 1: see [Boundary bond](models.md#boundary-bond).
- $\mathcal{U}$ and $Q$ are the propagators on the vectors $w$ and on the Majorana operators: see [Evolution of the quasiparticles](time-evolution.md#evolution-of-the-quasiparticles) and [Evolution of the covariance matrix](time-evolution.md#evolution-of-the-covariance-matrix).

Let $H(t + T) = H(t)$, and let each period begin at $t_0$. `Floquet` computes the propagator of one period with the integrator of the [previous page](time-evolution.md#hamiltonians-that-depend-on-time), and diagonalizes it. We call it $\mathcal{U}_T$ on the vectors $w$, and $Q_T = 2 D^\dagger \, \mathcal{U}_T \, D$ on the Majorana operators. All the periods have the same propagator, so that

$$
M(t_0 + n T) = Q_T^n \, M(t_0) \, (Q_T^n)^T .
$$

The periodicity is an assumption: $H(t)$ is computed only in the first period. If the period begins at another time $t_0'$, let $Q'$ be the propagator from $t_0$ to $t_0'$, which is also the one from $t_0 + T$ to $t_0' + T$. To go from $t_0'$ to $t_0' + T$ we can go back to $t_0$, then to $t_0 + T$, and then to $t_0' + T$: the propagator is $Q' Q_T \, Q'^T$. The eigenvalues do not change, and the eigenvectors are multiplied by $Q'$.

## Quasienergies

The matrix $\mathcal{U}_T$ is unitary. We write its eigenvalues as

$$
\mathcal{U}_T \, w_k = e^{-2 i \mu_k T} \, w_k = e^{-i \theta_k} \, w_k ,
\qquad
\theta_k = 2 \mu_k T .
$$

Since $\mathcal{U}_T \bar{w} = \overline{\mathcal{U}_T w}$, the partner $\bar{w}_k$ has the eigenvalue $e^{+i \theta_k}$. As for a constant Hamiltonian, one vector $w_k$ from each of the $L$ pairs defines the quasiparticle $\eta_k = w_k^\dagger \Psi$.

Let $\mathcal{V}$ be the propagator of the many-body states over one period. From the [evolution of the quasiparticles](time-evolution.md#evolution-of-the-quasiparticles), with $t_0$ in the place of 0,

$$
\mathcal{V} \, \eta_k \, \mathcal{V}^\dagger = \left( \mathcal{U}_T \, w_k \right)^\dagger \Psi = e^{i \theta_k} \, \eta_k ,
\qquad
\mathcal{V} \, \eta^\dagger_k \, \mathcal{V}^\dagger = e^{-i \theta_k} \, \eta^\dagger_k .
$$

If $|0\rangle$ is the vacuum of the $\eta_k$, then $\eta_k \mathcal{V} |0\rangle = e^{-i \theta_k} \, \mathcal{V} \eta_k |0\rangle = 0$. The vacuum is unique, hence $\mathcal{V} |0\rangle$ is again $|0\rangle$, up to a phase. For a state with one filled mode, $\mathcal{V} \eta^\dagger_k |0\rangle = e^{-i \theta_k} \, \eta^\dagger_k \mathcal{V} |0\rangle$: each filled mode multiplies the phase by $e^{-i \theta_k} = e^{-i (2 \mu_k) T}$. The energy of one excitation is therefore $2 \mu_k$, as $2 \varepsilon_k$ for a constant Hamiltonian. It is defined only up to multiples of $2\pi/T$, and we fold it into $(-\pi/T, \pi/T]$.

The attribute `quasienergies` holds these folded excitation energies $2 \mu_k = \theta_k / T$, and not $\mu_k$: they compare with the `excitation_energies` of a constant Hamiltonian. The two vectors of a pair have opposite angles. We call $w_k$ the one with $\theta_k$ between 0 and $\pi$, so that the $L$ quasienergies are between 0 and $\pi / T$. If the angle is 0 or $\pi$ the two eigenvalues are the same, and the choice is arbitrary.

## Phase of the many-body states

The same modes give also the many-body propagator, up to a sign. The operator $H_F = \sum_k \mu_k (2 \eta^\dagger_k \eta_k - 1)$ has $[H_F, \eta_k] = -2 \mu_k \eta_k$, hence $e^{-i H_F T} \, \eta_k \, e^{i H_F T} = e^{i \theta_k} \eta_k$: it acts on the $\eta_k$ as one period does. Then $\mathcal{V} \, e^{i H_F T}$ commutes with all the $\eta_k$ and $\eta^\dagger_k$, that is with all the $\gamma_m$.

<details markdown="1">
<summary markdown="span">Proof that this operator is $1$ or $-1$, which gives the formula of $\mathcal{V}$ below</summary>

An operator that commutes with all the $\gamma_m$ is a number. We write it in the [basis of the products](gaussian-states.md#overlap) $\gamma_I$. Each $\gamma_I$ except 1 anticommutes with some $\gamma_m$: with any of its factors if their number is even, and with any $\gamma_m$ that is not one of its factors if their number is odd, which exists because there are $2L$ of them. The operator does not change if we multiply it by $\gamma_m$ on the left and on the right, while its component on this $\gamma_I$ changes sign: all the components except that on 1 vanish. Therefore $\mathcal{V} \, e^{i H_F T} = z$, and $|z| = 1$ because the operator is unitary.

The number $z$ is real. A traceless quadratic Hamiltonian is a combination with real coefficients of the Hermitian operators $i \gamma_m \gamma_n$ with $m < n$, so that $-i H$ is a real combination of the $\gamma_m \gamma_n$. The product of two $\gamma_I$ is another one up to a sign, so that sums and products of real combinations of the $\gamma_I$ are real combinations too. This holds for the powers of $-i H \, dt$, hence for their series $e^{-i H \, dt}$, for the products of these factors, which give $\mathcal{V}$ in the limit $dt \to 0$, and for $e^{i H_F T}$. Then $z$ times the identity is a real combination of the $\gamma_I$, which are linearly independent: $z$ is real, $z = \pm 1$, and

</details>

$$
\mathcal{V} = \pm \, e^{-i H_F T} .
$$

The sign cannot be found from $Q_T$. From the [Heisenberg equations](time-evolution.md#heisenberg-equations), $\mathcal{V}^\dagger \gamma_m \mathcal{V} = \sum_n (Q_T)_{mn} \gamma_n$, and $\mathcal{V}$ and $-\mathcal{V}$ give the same $Q_T$. The sign of $e^{-i H_F T}$ changes also if one $\mu_k$ is replaced by $\mu_k + \pi/T$, which describes the same mode. The energy of a many-body state is thus known only up to $\pi / T$, while the difference of the energies of two states, a sum of $\pm 2\mu_k$, is known up to $2\pi/T$. The library gives only the quantities of the single modes.

## Choice of the filled modes

The $2^L$ states $\prod_k (\eta^\dagger_k)^{n_k} |0\rangle$ do not change after a period, up to a phase. With the vectors $y_k = 2 D^\dagger w_k$ and the [formula for independent quasiparticles](gaussian-states.md#occupations-of-the-quasiparticles), their covariance matrix is

$$
M_{mn} = \sum_k (1 - 2 n_k) \; \mathrm{Im} \left( y_{mk} \, y^*_{nk} \right),
\qquad n_k = 0, 1 .
$$

None of them is singled out as a ground state: a folded energy has no lowest value, and the vacuum above depends on the convention that $\theta_k$ is between 0 and $\pi$. Consider a constant $H$ with $\pi/T < 2 \varepsilon_k < 2\pi/T$. The vector with the energy $2 \varepsilon_k$ has the angle $2 \varepsilon_k T - 2\pi$, which is negative, so that $w_k$ is its partner, with the quasienergy $2\pi/T - 2\varepsilon_k$. The ground state of $H$ has no excitation of energy $2 \varepsilon_k$, that is, this mode is filled. For this reason `eigenstate(modes)` has no default. The modes can be chosen, for example, from the average of some Hamiltonian: it is linear in $M$, hence it is a constant plus one term for each filled mode.

Since the $\eta^\dagger_k$ anticommute with $P$, each filled mode changes the sign of the parity $\langle P \rangle = \mathrm{Pf} \, M$. In a periodic chain, where $H(t)$ is the Hamiltonian of the sector $p$, only the states with $\langle P \rangle = (-1)^p$ are states of the spin chain, as for the [eigenstates of a constant Hamiltonian](models.md#parity-of-the-eigenstates). For the others `eigenstate` raises an error.

## Modes at 0 and at $\pi/T$

If $\theta_k$ is 0 or $\pi$, $w_k$ and its partner have the same eigenvalue, and an eigenvector is not automatically orthogonal to its partner. On the Majorana operators the partner of $y$ is $y^*$, and the eigenvalues 1 and $-1$ of the real matrix $Q_T$ have real eigenvectors.

Both eigenvalues have an even multiplicity. The other eigenvalues come in pairs $e^{\pm i \theta}$, with product 1, so that $\det Q_T = (-1)^m$, where $m$ is the multiplicity of $-1$. On the other hand $\det Q_T = 1$, because $Q(t)$ is continuous and begins from 1: $m$ is even. The multiplicity of 1 is then even too, since the size $2L$ is.

As for the [zero modes](hamiltonians.md#zero-modes) of a Hamiltonian, two orthonormal real eigenvectors $x_1$ and $x_2$ with the same eigenvalue give the mode $y = x_1 + i x_2$. It has the norm of the other $y_k$, $y^\dagger y = 2$, and it is orthogonal to its partner, since $(y^*)^\dagger y = y^T y = x_1^T x_1 - x_2^T x_2 + 2 i \, x_1^T x_2 = 0$. A state with some of these modes filled depends on how the pairs are chosen.

Filling a mode at $\pi / T$ gives the factor $-1$ at each period. A superposition of two states that differ by its occupation returns to itself, up to a phase, after two periods and not after one.

The open Ising chain driven in two steps is a solvable example. During $t_1$ only the bonds act, $H = -J \sum_i \sigma^x_i \sigma^x_{i+1} = i J \sum_i b_i a_{i+1}$, and then during $t_2$ only the field, $H = -h \sum_i \sigma^z_i = i h \sum_i a_i b_i$. In each step every Majorana operator is in one term at most. For a term $i g \, \gamma_m \gamma_n$, with $g$ real, $\gamma_m \gamma_n \gamma_m = -\gamma_n$ and $\gamma_n \gamma_m \gamma_n = -\gamma_m$ give

$$
\frac{d\gamma_m}{dt} = i [H, \gamma_m] = 2 g \, \gamma_n ,
\qquad
\frac{d\gamma_n}{dt} = i [H, \gamma_n] = -2 g \, \gamma_m ,
$$

a rotation of the two operators by the angle $2 g t$: $2 J t_1$ for each bond, and $\theta_h = 2 h t_2$ for each site, which we take between 0 and $\pi$. If $2 J t_1 = \pi$, the bonds change the sign of all the Majorana operators except $a_0$ and $b_{L-1}$, which are in no bond. The field then acts on each site alone, so that $Q_T$ is made of $2 \times 2$ blocks. With $r$ the rotation by $\theta_h$:

- on the sites from 1 to $L - 2$ the block is $-r$, with the eigenvalues $-e^{\pm i \theta_h} = e^{\mp i (\pi - \theta_h)}$, that is $\theta_k = \pi - \theta_h$;
- on the site 0 it is $r$ times the diagonal matrix with the elements $1, -1$. Its determinant is $-1$ and its trace is $\cos \theta_h - \cos \theta_h = 0$, hence its eigenvalues are 1 and $-1$ for any $\theta_h$. The same holds on the site $L - 1$, where the diagonal matrix has the elements $-1, 1$.

The eigenvector with the eigenvalue 1 on the first site and that on the last one form a mode with the quasienergy 0, and the two with the eigenvalue $-1$ a mode with the quasienergy $\pi / T$.

In a range of $2 J t_1$ around $\pi$ the two modes remain, at a distance from 0 and from $\pi / T$ that decreases exponentially with $L$. For $2 J t_1 = 2.8$ and $2 h t_2 = 1.4$, `Floquet` gives:

| $L$ | $\theta$ of the first mode | $\pi - \theta$ of the last mode |
|---|---|---|
| 4 | $3.0 \cdot 10^{-3}$ | $8.1 \cdot 10^{-3}$ |
| 8 | $1.3 \cdot 10^{-6}$ | $1.4 \cdot 10^{-5}$ |
| 12 | $5.9 \cdot 10^{-10}$ | $2.5 \cdot 10^{-8}$ |
| 16 | $2.6 \cdot 10^{-13}$ | $4.4 \cdot 10^{-11}$ |

## Many periods

The vectors $y_k / \sqrt{2}$ and $y^*_k / \sqrt{2}$ are an orthonormal basis of eigenvectors of $Q_T$, with the eigenvalues $e^{-i \theta_k}$ and $e^{i \theta_k}$. The power $n$ of $Q_T$ has the same eigenvectors and the powers of the eigenvalues, hence, as for a [constant Hamiltonian](time-evolution.md#evolution-of-the-covariance-matrix),

$$
\left( Q_T^n \right)_{ml}
= \mathrm{Re} \sum_k e^{-i n \theta_k} \, y_{mk} \, y^*_{lk} .
$$

The cost does not depend on $n$. The matrix is orthogonal for any $n$, so that a pure state stays pure. The error of $\theta_k$ is multiplied by $n$: if $H(t)$ is constant by pieces, the error of $M$ is about $10^{-15} \, n$. Otherwise the error of $Q_T$, of the order of `atol` at most, is multiplied by $n$ too, and it is usually the larger one.

## Computing the modes

An algorithm for general matrices would not give orthogonal pairs $y_k$, $y^*_k$ when the $\theta_k$ are close to each other, to 0 or to $\pi$. We use instead the Cayley transforms

$$
X_0 = (1 + Q_T)^{-1} (1 - Q_T) ,
\qquad
X_\pi = (Q_T - 1)^{-1} (Q_T + 1) .
$$

They are real. They are also antisymmetric, because $Q_T^T = Q_T^{-1}$ and all these matrices commute:

$$
X_0^T = (1 + Q_T^{-1})^{-1} (1 - Q_T^{-1}) = (Q_T + 1)^{-1} (Q_T - 1) = -X_0 ,
$$

and in the same way $X_\pi^T = (Q_T^{-1} - 1)^{-1} (Q_T^{-1} + 1) = (1 - Q_T)^{-1} (1 + Q_T) = -X_\pi$. They have the eigenvectors of $Q_T$, with the eigenvalues

$$
\frac{1 - e^{-i \theta}}{1 + e^{-i \theta}} = i \tan \frac{\theta}{2} ,
\qquad
\frac{e^{-i \theta} + 1}{e^{-i \theta} - 1} = i \cot \frac{\theta}{2} .
$$

The first one diverges at $\theta = \pi$ and the second at $\theta = 0$. We therefore divide the space in two parts, with $\cos \theta$ above and below a number $c$ between $-1/2$ and $1/2$, and use $X_0$ in the first and $X_\pi$ in the second. The two parts are found from the eigenvectors of the symmetric matrix $(Q_T + Q_T^T)/2$, whose eigenvalues are $\cos \theta_k$, and $c$ is in the middle of the largest interval without eigenvalues, so that they are well separated. In the first part $\theta$ is smaller than $2\pi/3$ and in the second it is larger than $\pi/3$, hence the eigenvalues of the two transforms are not larger than $\sqrt{3}$ in modulus.

An antisymmetric matrix $X$ is then diagonalized through the Hermitian matrix $-iX$, whose eigenvalues are $\pm x_k$. The computed eigenvectors are orthogonal to each other, but the one of $-x_k$ is the complex conjugate of the one of $x_k$ only up to an error of the order of the machine precision times $\|X\| / x_k$. We keep the eigenvectors with $x_k > \|X\| / 10$, for which this error is small, together with their conjugates, and repeat the calculation with $X$ restricted to the real space orthogonal to them, where its norm is smaller. When only $X = 0$ is left, any real orthonormal vectors form the pairs. Modes at 0 and at $\pi$, exact or at any small distance, are then treated as all the others.
