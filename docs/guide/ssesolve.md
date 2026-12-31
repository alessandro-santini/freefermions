---
description: "Continuous monitoring with ssesolve: an instrument watches the occupations of a chain all the time, and its signal is noisy."
---

# Continuous monitoring: `ssesolve`

An instrument can watch the occupation of a site all the time, instead of measuring it once. Its signal is noisy: in a short time it says little about the site, and it changes the state only a little. The state that follows from one history of the signal is a quantum trajectory. Use `ssesolve` when you need these states: for the signal itself, for the fluctuations from one run to the next, or for the entanglement that survives the measurements.

## The equation for the state

The occupation $n_j = c^\dagger_j c_j$ of the site $j$ is monitored with the [rate](conventions.md) $\gamma_j$. A pure state $|\psi\rangle$ obeys the stochastic Schrödinger equation

$$
\begin{aligned}
d|\psi\rangle = \Big[ & -i H \, dt - \sum_j \frac{\gamma_j}{2} \left( n_j - \langle n_j \rangle \right)^2 dt \\
& + \sum_j \sqrt{\gamma_j} \left( n_j - \langle n_j \rangle \right) dW_j \Big] |\psi\rangle .
\end{aligned}
$$

Here $H$ is the Hamiltonian, with $\hbar = 1$, and $\langle n_j \rangle$ is the average in the state itself. The noises $dW_j$ are independent Gaussian numbers with average 0 and variance $dt$. The second term pulls the state towards a definite occupation of the site, and the third one makes the result random.

The signal of the site $j$ in the time $dt$, its record, is

$$
dY_j = 2 \sqrt{\gamma_j} \, \langle n_j \rangle \, dt + dW_j ,
$$

with the same noise as in the equation. The average over the noise is the state of a chain with dephasing: its density matrix obeys the Lindblad equation with the operators $\sqrt{\gamma_j} \, n_j$.

## The equation for the covariance matrix

The state stays Gaussian, so that the covariance matrix $M$ of the Majorana operators is enough, also for a mixed state. Let $a = 2j$ and $b = 2j + 1$ be the two indices of the site $j$, $e_a$ and $e_b$ the unit vectors of these indices, $P_j = e_a e_a^T + e_b e_b^T$, and $J_j = e_a e_b^T - e_b e_a^T$. Then

$$
\begin{aligned}
dM = \; & (N M - M N) \, dt - \sum_j \frac{\gamma_j}{2} \left( P_j M + M P_j - 2 P_j M P_j \right) dt \\
& + \sum_j \sqrt{\gamma_j} \left[ J_j + (M e_b)(M e_a)^T - (M e_a)(M e_b)^T \right] dW^z_j ,
\qquad dW^z_j = - dW_j .
\end{aligned}
$$

The matrix $N$ is real and antisymmetric, and gives the [evolution with $H$](../theory/time-evolution.md#equation-for-the-majorana-operators). The second term damps the correlations between different sites, and leaves alone those inside a site.

The [derivation](../theory/measurements.md#the-limit-of-short-times) uses the record of $\sigma^z_j = 1 - 2 n_j$, which is $y_j = \sqrt{\gamma_j} \, \langle \sigma^z_j \rangle \, dt + dW^z_j$. It holds the same information as $dY_j = \sqrt{\gamma_j} \, dt - y_j$, with the opposite noise.

`ssesolve` does not integrate this equation. In each step it evolves with $H$ for $dt/2$, applies the measurement of a time $dt$, which is known exactly, and evolves with $H$ for $dt/2$. For any $dt$ the matrix $M$ is that of a state, and a pure state stays pure. The only error comes from dividing $H$ from the measurements, and on the averages it is of order $dt^2$.

## From the symbols to the arguments

| Symbol | Argument |
|---|---|
| $H$ | `H`, constant or not, as in `sesolve` |
| initial state | `state0`, a `GaussianState`, pure or mixed |
| $j$, $\gamma_j$ | `sc_ops`, a list with `dephasing(j, rate)` for each monitored site |
| $dt$ | `options={"max_step": dt}` |
| $dW_j$ | `seeds`: the same integer gives the same trajectories |

`tlist` holds the times of the results, and `e_ops` what to compute at each of them: a function `f(t, state)`, a Hamiltonian, or a list of these. By default $dt$ is 0.2 divided by the largest of the rates and of the excitation energies, at any time if $H$ depends on time. To check it, halve it. For a drive with a period shorter than $6 \, dt$, set `max_step` to a sixth of the period.

The solver runs `ntraj` trajectories. In the result

- `expect[k]` is the average of the item `k` of `e_ops`, and `standard_error[k]` its statistical error, which decreases as $1 / \sqrt{\mathtt{ntraj}}$;
- `runs_expect[k][n]` are the values in the trajectory `n`, with the option `keep_runs_results`;
- `measurement[n][j]` is the current $dY_j / dt$ of the operator `j`, averaged between two times of `tlist`, with the option `store_measurement`. In QuTiP it has the same name, shape and noise, but $\langle n_j \rangle$ is taken at one or two times of each interval.

## One trajectory and the average

Fermions hop on a chain of 100 sites, and all the sites are monitored. At the beginning one site is empty and the next one is full.

```python
import numpy as np
from freefermions import GaussianState, XYChain
from freefermions.correlators import magnetization_z
from freefermions.dynamics import dephasing, mcsolve, sesolve, ssesolve

L, gamma, dt = 100, 0.1, 0.1
H = XYChain(L=L, Jx=0.5, Jy=0.5, h=0.0, pbc=False)
neel = GaussianState.from_correlations(np.diag(np.arange(L) % 2))
ops = [dephasing(j, gamma) for j in range(L)]
times = np.linspace(0, 5, 51)


def middle(t, state):
    return magnetization_z(state)[50]


keep = {"keep_runs_results": True}
result = ssesolve(H, neel, times, ops, e_ops=middle, ntraj=60, seeds=0, options=keep)

# Exact average: the correlations between sites are damped by exp(-gamma dt)
same_site = np.kron(np.eye(L), np.ones((2, 2)))
damping = same_site + (1 - same_site) * np.exp(-gamma * dt)
state, exact = neel, [1.0]
for t in times[1:]:
    state = state.evolve(H, dt / 2)
    state = GaussianState.from_covariance(damping * state.covariance)
    state = state.evolve(H, dt / 2)
    exact.append(middle(t, state))
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

mean, error = result.expect[0][::3], result.standard_error[0][::3]
one = result.runs_expect[0][0]
plt.plot(times, exact, color="black", label="exact average")
plt.plot(times, one, color=COLORS["purple"], label="one trajectory")
points = {"fmt": "o", "color": COLORS["olive"], "label": "60 trajectories"}
plt.errorbar(times[::3], mean, error, **points)
plt.xlabel("time, $t$")
plt.ylabel(r"$\langle \sigma^z_{50} \rangle$")
style = {"frameon": False, "loc": "lower center", "ncols": 3, "columnspacing": 1}
plt.legend(bbox_to_anchor=(0.5, 1), **style)
plt.show()
```

</details>

![Magnetization of one site of a monitored chain against time: one trajectory, the average of 60, and the exact average](../images/guide/ssesolve-1-light.svg#only-light)
![Magnetization of one site of a monitored chain against time: one trajectory, the average of 60, and the exact average](../images/guide/ssesolve-1-dark.svg#only-dark)

One trajectory follows the oscillations of the average, with random deviations that are different in each run. The points, the average over the trajectories, follow the exact line within their errors. With a larger rate the deviations grow, until the site [jumps between full and empty](open-systems.md#homodyne-detection-of-a-site).

The line is the average equation, without the noise, solved with the steps of the solver. It is exact within 0.0002.

## Entropy of the trajectories

The entropy of half the chain, averaged over the trajectories, for three rates, and for one of them also with `mcsolve`. It uses the imports above.

```python
from freefermions.quantum_info import entropy_vn

L = 40
H = XYChain(L=L, Jx=0.5, Jy=0.5, h=0.0, pbc=False)
neel = GaussianState.from_correlations(np.diag(np.arange(L) % 2))
times = np.linspace(0, 10, 21)


def half(t, state):
    return entropy_vn(state.ptrace(range(L // 2)))


def average(solver, gamma):
    ops = [dephasing(j, gamma) for j in range(L)]
    result = solver(H, neel, times, ops, e_ops=half, ntraj=50, seeds=0)
    return result.expect[0], result.standard_error[0]


free = sesolve(H, neel, times, e_ops=half).expect[0]
monitored = {gamma: average(ssesolve, gamma) for gamma in (0.5, 1.0, 2.0)}
clicks = average(mcsolve, 0.5)
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
plt.plot(times, free, color="black", label="no monitoring")
colors, markers = ("olive", "purple", "rust"), "os^"
for gamma, color, marker in zip(monitored, colors, markers, strict=True):
    label = rf"$\gamma = {gamma}$"
    plt.errorbar(times, *monitored[gamma], fmt=marker, color=COLORS[color], label=label)
label = r"$\gamma = 0.5$, mcsolve"
plt.errorbar(times, *clicks, fmt="D", color=COLORS["teal"], label=label)
plt.xlabel("time, $t$")
plt.ylabel("entropy of half the chain")
plt.ylim(0, 3)
plt.legend(bbox_to_anchor=(0.5, 1), **style)
plt.show()
```

</details>

![Entropy of half a monitored chain against time: without monitoring, for three rates with ssesolve, and for the smallest rate also with mcsolve, whose points are higher](../images/guide/ssesolve-2-light.svg#only-light)
![Entropy of half a monitored chain against time: without monitoring, for three rates with ssesolve, and for the smallest rate also with mcsolve, whose points are higher](../images/guide/ssesolve-2-dark.svg#only-dark)

Without monitoring the entropy grows with time. The measurements stop its growth, and a larger rate leaves less entropy.

This average depends on how the sites are observed, unlike that of the magnetization. `mcsolve` with the same operators describes detectors that click: the averages linear in the state are the same, and the [entropy is larger](../theory/measurements.md#the-entropy-depends-on-the-measurement). For $\gamma = 0.5$ the diamonds end at 2.28 ± 0.07, and the circles at 1.92 ± 0.07.

## What to use for something else

- **Loss, gain and `spin_raising`.** `sc_ops` accepts only `dephasing`. Use [`mcsolve`](mcsolve.md) for all the jump operators, or [`mesolve`](mesolve.md) for loss and gain, when you need only the averages.
- **One measurement at a given time.** Use [`measure_occupation`](measurements.md), projective or weak.
- **The average state.** It is not Gaussian, and the result does not contain it. Ask in `e_ops` for the quantities you need.
- **A periodic spin chain.** The measurements keep the parity, and `ssesolve` accepts a chain built with `pbc=True`. The initial state must have a definite parity, such as [a ground state](models-and-states.md#ground-state-of-a-periodic-chain).

## More

[Derivation](../theory/measurements.md#continuous-monitoring), [all the arguments](../api/open-systems.md#freefermions.dynamics.ssesolve), and a study of a chain [measured at random times](../example/monitored_chain.md).
