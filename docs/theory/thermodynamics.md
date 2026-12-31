---
description: Partition function, free energy, internal energy, entropy and specific heat of free fermions, also for periodic spin chains.
---

# Thermodynamics

Symbols defined in other pages:

- $H$ is a quadratic Hamiltonian, $\eta_k$ are its quasiparticle operators, with the energies $\varepsilon_k \ge 0$ and the occupations $n_k$, and $|0\rangle$ is their vacuum, with the energy $E_0 = -\sum_k \varepsilon_k$: see [Bogoliubov transformation](hamiltonians.md#bogoliubov-transformation).
- $P$ is the fermion parity, $H^{(p)}$ is the quadratic Hamiltonian of the sector $p$ of a periodic chain, with $p = 0$ for $P = 1$ and $p = 1$ for $P = -1$, and $p_0$ is the parity of its vacuum: see [Periodic boundaries and parity](models.md#periodic-boundaries-and-parity).
- $\beta$ is the inverse temperature, and the thermal state is Gaussian: see [Thermal states](gaussian-states.md#thermal-states).

The Boltzmann constant is 1, so that the temperature is $1/\beta$, and the quantities are those of the whole chain, not per site: only the function `specific_heat` divides by $L$. The functions are in `freefermions.thermodynamics`.

## Quadratic Hamiltonians

### Partition function and free energy

The eigenstates of $H = \sum_k \varepsilon_k (2 n_k - 1)$ are labeled by the occupations $n_k = 0, 1$ of the $L$ modes, which are independent. The trace over them is a product,

$$
Z = \mathrm{Tr} \, e^{-\beta H}
= \prod_k \sum_{n_k = 0, 1} e^{-\beta \varepsilon_k (2 n_k - 1)}
= \prod_k 2 \cosh \beta \varepsilon_k ,
$$

which is also the normalization $Z(W)$ of the thermal state in the form of the [Gaussian states](gaussian-states.md#gaussian-states). The hyperbolic cosine overflows at large $\beta$. We take the factor $e^{\beta \varepsilon_k}$ out of each term:

$$
\ln Z = \sum_k \ln \left( 2 \cosh \beta \varepsilon_k \right)
= \sum_k \left[ \beta \varepsilon_k + \ln \left( 1 + e^{-2 \beta \varepsilon_k} \right) \right].
$$

The free energy $\mathcal{F} = -\ln Z / \beta$ is therefore

$$
\mathcal{F} = E_0 - \frac{1}{\beta} \sum_k \ln \left( 1 + e^{-2 \beta \varepsilon_k} \right).
$$

For $\beta \to \infty$ it tends to the ground state energy $E_0$, since the sum is at most $L \ln 2$. For $\beta \to 0$ it behaves as $-L \ln 2 / \beta$ and has no finite limit: the library returns $-\infty$ for $\beta = 0$. In the same way $\ln Z$ is $L \ln 2$ for $\beta = 0$, and it diverges as $-\beta E_0$ for $\beta \to \infty$, unless $H = 0$.

### Internal energy

The average of $H$ in the thermal state is

$$
\langle H \rangle
= \frac{1}{Z} \, \mathrm{Tr} \, H e^{-\beta H}
= -\frac{\partial \ln Z}{\partial \beta}
= -\sum_k \varepsilon_k \tanh \beta \varepsilon_k .
$$

It agrees with the [occupations](gaussian-states.md#thermal-occupations-and-zero-temperature) of the thermal state, $\langle 2 n_k - 1 \rangle = -\tanh \beta \varepsilon_k$. It vanishes for $\beta = 0$, because $H$ has no trace, and it is equal to $E_0$ for $\beta \to \infty$.

### Entropy

For the density matrix $\rho = e^{-\beta H} / Z$ we have $\ln \rho = -\beta H - \ln Z$, hence

$$
S = -\mathrm{Tr} \, \rho \ln \rho
= \beta \langle H \rangle + \ln Z
= \beta \left( \langle H \rangle - \mathcal{F} \right).
$$

At low temperature the two terms are large and almost opposite. We cancel them before the calculation: from $\beta \varepsilon_k (1 - \tanh \beta \varepsilon_k) = 2 \beta \varepsilon_k / (e^{2 \beta \varepsilon_k} + 1)$,

$$
S = \sum_k \left[ \ln \left( 1 + e^{-2 \beta \varepsilon_k} \right) + \frac{2 \beta \varepsilon_k}{e^{2 \beta \varepsilon_k} + 1} \right].
$$

No term is negative. This is the entropy of independent modes with the occupations $\langle n_k \rangle = 1/(e^{2 \beta \varepsilon_k} + 1)$: since $\ln (1 - \langle n_k \rangle) = -\ln (1 + e^{-2 \beta \varepsilon_k})$ and $\ln \langle n_k \rangle = \ln (1 - \langle n_k \rangle) - 2 \beta \varepsilon_k$, the term $k$ is equal to $-\langle n_k \rangle \ln \langle n_k \rangle - (1 - \langle n_k \rangle) \ln (1 - \langle n_k \rangle)$.

A mode with $\varepsilon_k = 0$ contributes $\ln 2$ at every temperature, while the contribution of a mode with $\varepsilon_k > 0$ vanishes for $\beta \to \infty$. With $m$ zero modes the entropy at zero temperature is $m \ln 2$, that of the equal mixture of the $2^m$ [degenerate lowest states](hamiltonians.md#zero-modes). The energies that are taken as zero are the same as for [the thermal state](gaussian-states.md#thermal-occupations-and-zero-temperature).

### Specific heat

The heat capacity of the whole chain, the derivative of the internal energy with respect to the temperature at fixed couplings, is

$$
C_V = \frac{\partial \langle H \rangle}{\partial (1/\beta)}
= -\beta^2 \, \frac{\partial \langle H \rangle}{\partial \beta}
= \sum_k \left( \frac{\beta \varepsilon_k}{\cosh \beta \varepsilon_k} \right)^2 .
$$

Since $\partial^2 \ln Z / \partial \beta^2 = \langle H^2 \rangle - \langle H \rangle^2$, it is also $\beta^2$ times the variance of the energy. It vanishes for $\beta = 0$ and for $\beta \to \infty$, and the zero modes do not contribute. The function `specific_heat` returns the value per site, $C_V / L$. The other quantities of this page are those of the whole chain, also in the library.

## Periodic spin chains

With open boundaries the quantities above are those of the spin chain. With periodic boundaries the spin chain coincides with $H^{(p)}$ only on the states with $P = (-1)^p$, and the trace must be restricted to these states in each sector:

$$
Z = Z_0 + Z_1 ,
\qquad
Z_p = \mathrm{Tr} \left[ \frac{1 + (-1)^p P}{2} \, e^{-\beta H^{(p)}} \right].
$$

With a `PeriodicSpinChain`, which holds the Hamiltonians of both sectors, the functions of `thermodynamics` compute the five quantities that follow from this $Z$. The thermal state of the spin chain is in general [not Gaussian](gaussian-states.md#periodic-boundaries). Its correlations are those of a [sum of Gaussian operators](gaussian-states.md#sums-of-gaussian-operators), `GaussianSum.thermal`.

### Projection on a sector

In this section $\varepsilon_k$ and $p_0$ are the energies and the parity of the vacuum of $H^{(p)}$. The eigenstate with the occupations $n_k$ has [the parity](models.md#parity-of-the-eigenstates) $(-1)^{p_0 + \sum_k n_k}$, therefore the trace with $P$ is again a product over the modes:

$$
\mathrm{Tr} \, P e^{-\beta H^{(p)}}
= (-1)^{p_0} \prod_k \sum_{n_k = 0, 1} (-1)^{n_k} e^{-\beta \varepsilon_k (2 n_k - 1)}
= (-1)^{p_0} \prod_k 2 \sinh \beta \varepsilon_k .
$$

We obtain

$$
Z_p = \frac{1}{2} \left[ \prod_k 2 \cosh \beta \varepsilon_k + (-1)^{p + p_0} \prod_k 2 \sinh \beta \varepsilon_k \right].
$$

If a mode has zero energy the second product vanishes, and with it the dependence on $p_0$, which in this case is a matter of choice: at every energy half of the eigenstates have each parity.

If $p_0 \neq p$ the two products are subtracted, and at large $\beta$ they are almost equal, since the largest term of both is that of the vacuum, which is not in the sector. The following form has no cancellation. Let $e_k = \varepsilon_k$ if $p_0 = p$. If $p_0 \neq p$ let $e_k = \varepsilon_k$ for all the modes except the one of lowest energy, $q$, for which $e_q = -\varepsilon_q$: this is the exchange of the quasiparticle $\eta_q$ with its hole. The hyperbolic cosine is even and the hyperbolic sine is odd, hence in both cases

$$
\begin{aligned}
Z_p &= \frac{1}{2} \left[ \prod_k 2 \cosh \beta e_k + \prod_k 2 \sinh \beta e_k \right] \\
&= e^{\beta \sum_k e_k} \; \frac{1}{2} \left[ \prod_k (1 + g_k) + \prod_k (1 - g_k) \right],
\qquad g_k = e^{-2 \beta e_k} .
\end{aligned}
$$

In the expansion of the two products the terms with an odd number of factors $g_k$ cancel, and those with an even number are added. The factor in front contains the energy $-\sum_k e_k$ of the lowest state of the sector, which is $E_0$ or $E_0 + 2 \varepsilon_q$, and the other factor is the sum over the states with an even number of excitations with respect to it.

If $p_0 \neq p$ the factor of the mode $q$ is $g_q = e^{2 \beta \varepsilon_q} \ge 1$: this excitation removes the quasiparticle $\eta_q$ and lowers the energy by $2 \varepsilon_q$. It never comes alone, since the number of excitations is even, and $g_q g_k = e^{-2 \beta (\varepsilon_k - \varepsilon_q)} \le 1$ for every other mode $k$, because $q$ is the mode of lowest energy. Every term of the sum is therefore at most 1, and the state without excitations is the lowest of the sector.

### Adding the modes one at a time

We call $Z_+$ and $Z_-$ the sums of the products of an even and of an odd number of different factors $g_k$, for the modes considered so far. With no modes $Z_+ = 1$ and $Z_- = 0$. A new mode $k$ is either empty or full, and in the second case it changes the parity of the number of excitations:

$$
Z_+ \to Z_+ + g_k Z_- ,
\qquad
Z_- \to Z_- + g_k Z_+ .
$$

After the $L$ modes $Z_p = e^{\beta \sum_k e_k} Z_+$. All the terms are positive: there is no cancellation at any $\beta$ and $L$.

The library does not follow $Z_\pm$, which overflow for long chains, but the thermodynamic quantities of the two sets of states. Consider any two disjoint sets of states, $a$ and $b$, with the partition functions $Z_a$ and $Z_b$. In the thermal state restricted to the set $a$ let $u_a$ be the average of the energy, $v_a$ its variance and $S_a$ the entropy, so that $\ln Z_a = S_a - \beta u_a$. In the union of the two sets the state is in $a$ with the probability $r_a$ and in $b$ with the probability $r_b$,

$$
r_a = \frac{Z_a}{Z_a + Z_b} , \qquad
r_b = 1 - r_a , \qquad
\ln \frac{r_b}{r_a} = S_b - S_a - \beta (u_b - u_a) ,
$$

and

$$
\begin{aligned}
S_{ab} &= r_a S_a + r_b S_b - r_a \ln r_a - r_b \ln r_b , \\
u_{ab} &= r_a u_a + r_b u_b , \\
v_{ab} &= r_a v_a + r_b v_b + r_a r_b (u_a - u_b)^2 .
\end{aligned}
$$

For the first equation, let $r_a t_i$ be the probabilities of the states of $a$ in the union, with $\sum_i t_i = 1$: then $-\sum_i r_a t_i \ln (r_a t_i) = r_a S_a - r_a \ln r_a$. The last one follows from the average of the squares, $r_a (v_a + u_a^2) + r_b (v_b + u_b^2)$, minus $u_{ab}^2$, with $r_a + r_b = 1$. No term of $S_{ab}$ and $v_{ab}$ is negative.

An excitation of energy $2 e_k$ adds $2 e_k$ to the average and does not change the entropy and the variance. Each step above is therefore the union of two sets of states, one of them with a new excitation. It starts from the first mode, for which each of the two sets contains one state, with $S = v = 0$. The states of the whole chain are finally the union of the two sectors, with the energies $-\sum_k e_k$ of the states without excitations added to the averages. For $\beta = \infty$ only the set of lower energy is left, or both if the energies are equal. The quantities of the chain are

$$
\langle H \rangle = u , \qquad
\ln Z = S - \beta u , \qquad
\mathcal{F} = u - \frac{S}{\beta} , \qquad
C_V = \beta^2 v .
$$

Here too $C_V$ is that of the whole chain, and `specific_heat` returns $C_V / L$.

### Degenerate levels

The distance of two levels is known only up to the rounding error of the energies. At very large $\beta$ this error, multiplied by $\beta$, would decide which of two degenerate levels is occupied, and would give a specific heat. Two average energies that differ by less than $8L$ times the machine precision times the largest $\varepsilon_k$ are therefore taken as equal.

In the ordered phase of a long chain the lowest energies of the two sectors differ by an amount $\Delta$ that is exponentially small in $L$. The two ground states give a peak of the specific heat at $\beta \Delta$ of order 1, which is accurate only if $\Delta$ is much larger than the rounding error. For the Ising chain with $J = 1$ and $h = 0.5$ and even $L$ the vacuum of each sector belongs to it ([example](models.md#momenta-of-the-uniform-chain)), so that the two lowest energies are $-\sum_k \varepsilon(k)$ over the momenta of each sector and

$$
\Delta = \sum_{n=0}^{L-1} \left[ \varepsilon \Big( \frac{(2n+1) \pi}{L} \Big) - \varepsilon \Big( \frac{2 n \pi}{L} \Big) \right] .
$$

The error of $C_V$ at $\beta = 2 / \Delta$, where the two levels give $C_V = 1/\cosh^2 1 = 0.41997$, is

| $L$ | $\Delta$ | relative error of $C_V$ |
|---|---|---|
| 20 | $2.1 \times 10^{-7}$ | $6 \times 10^{-9}$ |
| 30 | $1.7 \times 10^{-10}$ | $3 \times 10^{-5}$ |
| 36 | $2.4 \times 10^{-12}$ | $5 \times 10^{-4}$ |
| 40 | $1.4 \times 10^{-13}$ | $2 \times 10^{-3}$ |
| 44 | $8.5 \times 10^{-15}$ | 1 |

The error is a few times larger on the sides of the peak. For $L = 44$ the two states are taken as degenerate: the specific heat is 0, and the entropy is $\ln 2$ at any larger $\beta$. The energies and the free energy are always accurate.

### Effect of the projection

The ratio of the second product to the first one in $Z_p$ is, up to the sign, $\prod_k \tanh \beta \varepsilon_k$. It is not larger than $(\tanh \beta \varepsilon_{\max})^L$, where $\varepsilon_{\max}$ is the largest energy: at fixed temperature it vanishes exponentially with $L$, but slowly at low temperature. For the Ising chain with $J = 1$ and $h = 0.5$ at $\beta = 2$, the specific heat per site is

| $L$ | periodic spin chain | $H^{(0)}$ without projection | open chain |
|---|---|---|---|
| 8 | 0.1073 | 0.2518 | 0.2137 |
| 32 | 0.2950 | 0.2515 | 0.2421 |
| 128 | 0.2521 | 0.2515 | 0.2491 |
| 256 | 0.2515 | 0.2515 | 0.2503 |

The product of the $\tanh \beta \varepsilon_k$ in the even sector is 0.58, 0.11, $1.7 \times 10^{-4}$ and $2.7 \times 10^{-8}$. The projection cannot be neglected for the shorter chains.
