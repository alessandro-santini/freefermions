---
description: Measure one site of a spin chain, draw configurations of all the sites, or get the exact distribution of the number of fermions.
---

# Measurements and counting

An instrument looks at the chain at a given time. It can look at one site, and the chain then goes on from a new state, which depends on the outcome. Or it can look at all the sites at the end of an experiment, and give one string of zeros and ones. Use `measure_occupation` in the first case, and `sample_occupations` in the second. If you need only how many fermions there are, `full_counting_statistics` gives the exact probabilities, without samples.

## The equation for the state

The occupation of the site $i$ is $n_i = c^\dagger_i c_i$, and for the spins it gives $\sigma^z_i = 1 - 2 n_i$. The outcome is $o = 1$ when the site is found empty, a spin up, and $o = -1$ when it is found full. The measurement has a strength $s$ between 0 and 1. With $\zeta = o \, s$ and the operator

$$
\Pi_i(\zeta) = \frac{1 + \zeta \, \sigma^z_i}{2} ,
$$

the probability $p$ of the outcome and the new state are

$$
p = \langle \Pi_i(\zeta) \rangle = \frac{1 + \zeta \, \langle \sigma^z_i \rangle}{2} ,
\qquad
|\psi'\rangle = \frac{1}{\sqrt{p}} \sqrt{\Pi_i(\zeta)} \, |\psi\rangle .
$$

For $s = 1$ the measurement is projective: $\Pi_i$ is a projector, the outcome "full" has the probability $\langle n_i \rangle$, and the site is left full. For $s < 1$ the measurement is weak: the outcome says less about the site, and the state changes less. The outcome is then only a record, and the site is not left with that occupation.

A measurement of all the sites is a sequence of projective ones, one for each site. The probability of a string is the product of those of its outcomes, each in the state left by the previous ones.

## The equation for the covariance matrix

The state stays Gaussian, also if it is mixed. Let $a = 2i$ and $b = 2i + 1$ be the indices of the site in the covariance matrix $M$ of the Majorana operators, with $M_{ab} = \langle \sigma^z_i \rangle$. The matrix $M'$ after the measurement is, for $m$ and $n$ different from $a$ and $b$,

$$
\begin{aligned}
M'_{mn} &= M_{mn} + \frac{\zeta}{1 + \zeta M_{ab}} \left( M_{mb} M_{na} - M_{ma} M_{nb} \right) , \\
M'_{ma} &= \frac{\sqrt{1 - \zeta^2}}{1 + \zeta M_{ab}} \, M_{ma} , \qquad
M'_{mb} = \frac{\sqrt{1 - \zeta^2}}{1 + \zeta M_{ab}} \, M_{mb} , \qquad
M'_{ab} = \frac{M_{ab} + \zeta}{1 + \zeta M_{ab}} .
\end{aligned}
$$

The first line changes also the sites far from $i$, if they are correlated with it. For $s = 1$ the second line gives $M'_{ma} = M'_{mb} = 0$: the site has no correlations with the others ([derivation](../theory/measurements.md#weak-measurements)).

## From the symbols to the arguments

| Symbol | Argument of `measure_occupation` |
|---|---|
| state before | `state`, a `GaussianState`, which is not modified |
| $i$ | `site`, from 0 |
| $(1 - o)/2$ | `outcome`: 0 or 1 to choose it, by default random with the probability $p$ |
| $s$ | `strength`, by default 1 |
| random numbers | `rng`, a generator of numpy or a seed |

It returns the outcome, 0 or 1, and then the new state.

`sample_occupations(state, shots, rng=...)` returns an array of integers with the shape `(shots, L)`, where $L$ is the number of sites. Each row is an independent measurement of the same state.

`full_counting_statistics(state, sel)` returns the probabilities of 0, 1, ... fermions on the sites `sel`, by default all of them.

## One site of a chain

Fermions hop on a chain of 100 sites, half full. We find a fermion on the site 50 of the ground state, with a projective and with a weak measurement.

```python
import numpy as np
from freefermions import GaussianState, XYChain
from freefermions.measurement import (
    full_counting_statistics,
    measure_occupation,
    sample_occupations,
)

L = 100
H = XYChain(L=L, Jx=0.5, Jy=0.5, h=0.0, pbc=False)
state = GaussianState.ground(H)
occupation = {}
for s in (1.0, 0.5):
    _, after = measure_occupation(state, 50, outcome=1, strength=s)
    occupation[s] = np.diag(after.G).real
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

d = np.arange(-8, 9)  # distance from the measured site
g = np.sinc(d / 2) / 2  # <c†_i c_j> of the infinite chain
for s, color, marker, size in ((1.0, "olive", "o", 7), (0.5, "purple", "s", 5)):
    exact = np.where(d == 0, (1 + s) / 2, 0.5 - 2 * s * g**2)
    label = "infinite chain" if s == 1 else None
    plt.plot(d, exact, color="black", linewidth=1, label=label)
    style = {"color": COLORS[color], "markersize": size, "label": f"$s = {s}$"}
    plt.plot(d, occupation[s][50 + d], marker, **style)
plt.xticks(range(-8, 9, 4))
plt.xlabel("distance from the measured site")
plt.ylabel("occupation")
plt.legend(frameon=False)
plt.show()
```

</details>

![Occupation of the sites around the one that is measured, after a projective and a weak measurement that find it full. The measured site goes up, its neighbors go down, and the sites at even distances stay at one half](../images/guide/measurements-1-light.svg#only-light)
![Occupation of the sites around the one that is measured, after a projective and a weak measurement that find it full. The measured site goes up, its neighbors go down, and the sites at even distances stay at one half](../images/guide/measurements-1-dark.svg#only-dark)

Before the measurement every occupation is 1/2. A fermion found on a site makes its neighbors emptier: they go to about 0.30 after the projective measurement, and to 0.40 after the weak one. The sites at even distances do not change, and there are still 50 fermions in all.

To go on, evolve the new state, and measure it again. Pass the same generator to all the measurements. With the same integer in `rng` they would all use the same random number:

```python
rng = np.random.default_rng(0)
later = state
for site in (50, 20, 70):
    outcome, later = measure_occupation(later.evolve(H, 1.0), site, rng=rng)
```

## Samples of all the sites

At the beginning the sites are empty and full in turn. After a time 10 we measure all the sites, 2000 times, and count the fermions in the first half of the chain.

```python
neel = GaussianState.from_correlations(np.diag(np.arange(L) % 2))
state = neel.evolve(H, 10.0)
samples = sample_occupations(state, shots=2000, rng=0)
number = samples[:, :50].sum(axis=1)  # one for each shot
exact = full_counting_statistics(state, range(50))
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
n = np.arange(17, 34)
frequency = np.bincount(number, minlength=51)[n] / len(number)
error = np.sqrt(exact[n] * (1 - exact[n]) / len(number))
plt.plot(n, exact[n], color="black", label="exact")
plt.errorbar(n, frequency, error, fmt="o", color=COLORS["olive"], label="2000 samples")
plt.xticks(range(17, 34, 4))
plt.xlabel("fermions in the first 50 sites")
plt.ylabel("probability")
plt.legend(frameon=False)
plt.show()
```

</details>

![Probability of the number of fermions in half the chain, from 2000 samples and exact. It has a maximum at 25, and the samples follow the exact line](../images/guide/measurements-2-light.svg#only-light)
![Probability of the number of fermions in half the chain, from 2000 samples and exact. It has a maximum at 25, and the samples follow the exact line](../images/guide/measurements-2-dark.svg#only-dark)

The samples follow the exact probability within their errors. The number in half the chain has the average 24.8 and the standard deviation 1.8, while the number in the whole chain is always 50.

The exact probabilities give also the variance and the third cumulant, and the distribution of the magnetization $\sum_i \sigma^z_i = 50 - 2n$ of these sites:

```python
n = np.arange(51)
average = exact @ n
# variance
exact @ (n - average) ** 2  # 3.1833
# third cumulant
exact @ (n - average) ** 3  # -0.0427
# each value has the probability exact[n]
magnetization = 50 - 2 * n
```

From the fourth on, a cumulant is not the central moment $m_k = \sum_n p_n (n - \bar{n})^k$, where $p_n$ are the probabilities and $\bar{n}$ is the average: the fourth one is $m_4 - 3 m_2^2$, here $-1.46$, while $m_4 = 28.94$.

The function works for any Gaussian state, pure or mixed, also with pairing, and the sites need not be neighbors.

An average over the samples has an error that decreases as $1 / \sqrt{\mathtt{shots}}$. For averages and correlations use the state itself, which gives them exactly. The samples are for what is not a simple average, such as the distribution of the longest row of full sites, and to compare with an experiment.

## What to use for something else

- **An outcome that cannot happen.** To choose an outcome with a probability below $10^{-12}$ is an error, because the state after it is not defined. Below $10^{-6}$ there is a warning: the rounding errors of the state are divided by the probability.
- **Other directions.** Only $\sigma^z_i$ can be measured. A measurement of $\sigma^x_i$ leaves a superposition of the two parities, which a `GaussianState` cannot describe.
- **A measurement without its outcome.** The average state is not Gaussian. Choose the two outcomes in turn, and average with their probabilities the quantities that are linear in the state, such as the occupations. For $s = 1$ the outcome 1 has the probability `state.G[i, i].real`. Skip an outcome with probability zero.
- **The number of fermions in a mixture.** For a `GaussianSum.mixture` average the probabilities of its states with their weights. The thermal state of a periodic spin chain is not in this form, and `full_counting_statistics` does not accept it.
- **A site that is observed all the time.** Use [`ssesolve`](ssesolve.md) for a continuous signal. For the other detectors see [which solver](open-systems.md).

## More

- Theory: [measurements](../theory/measurements.md), with the [sampling of all the sites](../theory/measurements.md#sampling-of-all-the-sites) and the [number of fermions](../theory/measurements.md#number-of-fermions-on-some-sites). [All the arguments](../api/open-systems.md#freefermions.measurement.measure_occupation).
- Study: a chain [measured at random times](../example/monitored_chain.md).
