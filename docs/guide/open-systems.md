# Open systems: which solver

A chain is open when something outside acts on it: fermions enter or leave, spins decay, or an instrument observes the sites. This page tells you which function to use, and shows two examples: a current between two ends, and the homodyne detection of one site.

## The equation

The density matrix $\rho$ of the chain, averaged over all that happens outside, obeys the Lindblad equation

$$
\frac{d\rho}{dt} = -i \, [H, \rho] + \sum_k \left( L_k \, \rho \, L_k^\dagger - \frac{1}{2} \left\{ L_k^\dagger L_k , \rho \right\} \right) .
$$

$H$ is the Hamiltonian, with $\hbar = 1$, and each $L_k$ is a jump operator, which contains the square root of its [rate](conventions.md). For example $L = \sqrt{\gamma} \, c_j$ removes a fermion from the site $j$ with the rate $\gamma$, and $L = \sqrt{\gamma} \, n_j$, with $n_j = c_j^\dagger c_j$, is the dephasing of the site.

If every $L_k$ is a sum of operators $c_j$ and $c_j^\dagger$, a Gaussian state stays Gaussian. `mesolve` then computes $\rho(t)$, and `steadystate` its limit at long times.

With $n_j$, or with a spin that decays in the bulk of the chain, $\rho$ does not stay Gaussian. It is still the average of random states that are Gaussian, the quantum trajectories. `mcsolve` and `ssesolve` compute them, and return averages with their statistical errors.

## Which operator and which solver

| What happens | Operator | Averages | Trajectories |
|---|---|---|---|
| Fermions leave or enter | `fermion_loss`, `fermion_gain` | `mesolve` | `mcsolve` |
| A spin decays at one end of an open chain | `spin_decay` | `mesolve` | `mcsolve` |
| A spin decays at another site | `spin_decay` | `mcsolve` | `mcsolve` |
| A site loses its phase, or is observed | `dephasing` | `mcsolve`, `ssesolve` | clicks: `mcsolve`, homodyne: `ssesolve` |

For the limit at long times use `steadystate`, with the operators that `mesolve` accepts. For one measurement at a given time use `measure_occupation`.

## A current between two ends

Fermions enter at the first site of an empty chain and leave at the last one.

```python
import numpy as np
from freefermions import GaussianState, XYChain
from freefermions.dynamics import fermion_gain, fermion_loss, mesolve, steadystate


def density(t, state):
    return np.diag(state.G).real


L = 20
H = XYChain(L=L, Jx=0.5, Jy=0.5, hz=0.0, pbc=False)
empty = GaussianState.from_correlations(np.zeros((L, L)), np.zeros((L, L)))
ends = np.eye(L)[[0, -1]]
c_ops = fermion_gain(ends[0]) + fermion_loss(ends[1])  # both with rate 1

result = mesolve(H, empty, [0, 5, 40, 300], c_ops, e_ops=density)
steady = steadystate(H, c_ops)
-2 * steady.G[9, 10].imag  # 0.4000
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

plt.plot(density(0, steady), color="black", label="steady state")
for k, marker, color in ((1, "o", "olive"), (2, "s", "purple"), (3, "^", "rust")):
    label = f"$t = {result.times[k]:.0f}$"
    plt.plot(result.expect[0][k], marker, color=COLORS[color], label=label)
plt.xticks(range(0, L, 5))
plt.xlabel("site")
plt.ylabel("density")
plt.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 0.08))
plt.show()
```

</details>

![Density of a chain with gain at the first site and loss at the last one, at three times and in the steady state](../images/guide/open-systems-1-light.svg#only-light)
![Density of a chain with gain at the first site and loss at the last one, at three times and in the steady state](../images/guide/open-systems-1-dark.svg#only-dark)

The fermions travel along the chain, and then the density slowly approaches that of the steady state, 1/2 on all the sites except the two at the ends. The number is the current from site 9 to site 10. It is the same on every bond, and it does not depend on the length of the chain.

## Homodyne detection of a site

A beam of light passes by the site $j$, and a fermion there shifts its phase by a small angle $\theta$. A single photon says almost nothing, but the beam contains many of them, $\dot{N}$ per unit time. In homodyne detection the beam is mixed with a strong reference beam, and the interference turns the phase into a current. When all the light is detected, the current is [1]

$$
J(t) = \frac{dY}{dt} = 2 \sqrt{\gamma} \, \langle n_j \rangle + \xi(t) ,
\qquad \gamma = \theta^2 \dot{N} ,
$$

where $\xi$ is white noise. This is the record of `ssesolve` with the operator `dephasing(j, gamma)`.

Another detector can count the photons that an occupied site scatters. It clicks at random times, at the rate $\gamma \langle n_j \rangle$. This is `mcsolve` with the same operator.

Here a fermion hops between two sites, and the first one is observed in the two ways.

```python
from freefermions.dynamics import dephasing, mcsolve, ssesolve


def n0(t, state):
    return state.G[0, 0].real


gamma = 10.0
H = XYChain(L=2, Jx=0.5, Jy=0.5, hz=0.0, pbc=False)
left = GaussianState.from_correlations(np.diag([1.0, 0.0]), np.zeros((2, 2)))
site = dephasing(0, gamma)
times = np.linspace(0, 20, 201)
exact = 0.5 + (4 * np.exp(-times) - np.exp(-4 * times)) / 6  # for this gamma

keep = {"keep_runs_results": True}
clicks = mcsolve(H, left, times, site, e_ops=n0, ntraj=1, seeds=3, options=keep)
keep["store_measurement"] = True
homodyne = ssesolve(H, left, times, site, e_ops=n0, ntraj=1, seeds=3, options=keep)

window = 25  # steps of the solver
dY, dt = homodyne.measurement[0][0], np.diff(homodyne.measurement_times)
current = dY.reshape(-1, window).sum(axis=1) / (window * dt[0])
t_current = homodyne.measurement_times[:-1].reshape(-1, window).mean(axis=1)
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
scaled = current / (2 * np.sqrt(gamma))
fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(6.4, 5))
top.plot(t_current, scaled, ".", color=COLORS["purple"], label="current")
marks = [t for t, _ in clicks.collapse[0]]
style = {"lineoffsets": 1.2, "linelengths": 0.2, "color": COLORS["purple"]}
bottom.eventplot(marks, **style, label="clicks")
for ax, result in ((top, homodyne), (bottom, clicks)):
    occupied = result.runs_expect[0][0]
    ax.plot(times, occupied, color=COLORS["olive"], label="occupation")
    ax.plot(times, exact, color="black", label="exact average")
    ax.set_ylabel(r"$\langle n_0 \rangle$")
    ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1), ncols=3)
bottom.set_xticks(range(0, 21, 5))
bottom.set_xlabel("time, $t$")
plt.show()
```

</details>

![One trajectory of the occupation of an observed site: with homodyne detection, with its current, and with a detector that clicks](../images/guide/open-systems-2-light.svg#only-light)
![One trajectory of the occupation of an observed site: with homodyne detection, with its current, and with a detector that clicks](../images/guide/open-systems-2-dark.svg#only-dark)

In both cases the site is almost always full or empty, and the fermion comes and goes at random times. The current, divided by $2 \sqrt{\gamma}$, follows the occupation of its trajectory. The clicks come close together when the site is full, and stop when it is empty.

Each point is the average of the current over a time window of 0.5. The variance of its noise is 1 / window: with a shorter window the points scatter more, and with a longer one they miss the fast jumps.

The two detectors give the same average over many trajectories, the black line, but different trajectories. Quantities that are not linear in the state, as the entropy of a block, have [different averages](../theory/measurements.md#the-entropy-depends-on-the-measurement).

## What is not possible

- **Homodyne detection of the light emitted when a spin decays.** The current would contain $\langle \sigma^x_j \rangle$ in the place of $\langle n_j \rangle$. The state loses its definite parity, which `GaussianState` needs, and for a site in the bulk it does not stay Gaussian. The clicks of the same light are possible: `mcsolve` with `spin_decay`.
- **Heterodyne detection.** No solver has it.
- **The state seen by a detector that loses light.** With the efficiency $\eta$, the state that follows from the current is not Gaussian. The current itself is possible: give `ssesolve` two operators on the site, with the rates $\eta \gamma$ and $(1 - \eta) \gamma$, and read only the first record.
- **A periodic spin chain with loss, gain or decay.** Every jump changes the parity, and with it the Hamiltonian of the fermions: a chain built with `pbc=True` raises an error. Use an open chain. With dephasing only, `mcsolve` and `ssesolve` accept it.

## More

- [Continuous monitoring](ssesolve.md): the equations of `ssesolve` and its options.
- Theory: [Lindblad equation](../theory/open-systems.md), [quantum trajectories](../theory/quantum-trajectories.md), [measurements](../theory/measurements.md). [All the functions](../api/open-systems.md).
- Studies: [current in an open chain](../example/open_chain_current.md), [monitored chain](../example/monitored_chain.md).

[1] A. A. Clerk, M. H. Devoret, S. M. Girvin, F. Marquardt and R. J. Schoelkopf, *Introduction to quantum noise, measurement and amplification*, [arXiv:0810.4729](https://arxiv.org/abs/0810.4729), section III.B and appendix G. They treat a two-level system; the rate and the units of the current follow from their noise of the phase, $1 / (4 \dot{N})$.
