---
description: Which solver to use for an open chain, where fermions enter or leave, spins decay or an instrument observes the sites.
---

# Open systems: which solver

A chain is open when something outside acts on it: fermions enter or leave, spins decay, or an instrument observes the sites. This page tells you which function to use, and shows three examples: a current between two ends, one site observed in two ways, and a chain where every site is observed.

## The equation

The density matrix $\rho$ of the chain, averaged over all that happens outside, obeys the Lindblad equation

$$
\frac{d\rho}{dt} = -i \, [H, \rho] + \sum_k \left( L_k \, \rho \, L_k^\dagger - \frac{1}{2} \left\{ L_k^\dagger L_k , \rho \right\} \right) .
$$

$H$ is the Hamiltonian, with $\hbar = 1$, and each $L_k$ is a jump operator, which contains the square root of its [rate](conventions.md). For example $L = \sqrt{\gamma} \, c_j$ removes a fermion from the site $j$ with the rate $\gamma$, and $L = \sqrt{\gamma} \, n_j$, with $n_j = c_j^\dagger c_j$, is the dephasing of the site.

If every $L_k$ is a sum of operators $c_j$ and $c_j^\dagger$, a Gaussian state stays Gaussian. `mesolve` then computes $\rho(t)$, and `steadystate` its limit at long times.

With $n_j$, or with a spin that is raised in the bulk of the chain, $\rho$ does not stay Gaussian. It is still the average of random states that are Gaussian, the quantum trajectories. `mcsolve` and `ssesolve` compute them, and return averages with their statistical errors.

## Which operator and which solver

| What happens | Operator | Averages | Trajectories |
|---|---|---|---|
| Fermions leave or enter | `fermion_loss`, `fermion_gain` | [`mesolve`](mesolve.md) | [`mcsolve`](mcsolve.md) |
| A spin jumps from down to up at one end of an open chain | `spin_raising` | [`mesolve`](mesolve.md) | [`mcsolve`](mcsolve.md) |
| The same at another site | `spin_raising` | [`mcsolve`](mcsolve.md) | [`mcsolve`](mcsolve.md) |
| A site loses its phase, or is observed | `dephasing` | [`mcsolve`](mcsolve.md), [`ssesolve`](ssesolve.md) | clicks: [`mcsolve`](mcsolve.md), homodyne: [`ssesolve`](ssesolve.md) |

A spin down is a fermion. With a field $h > 0$ the spin up has the lower energy, so that `spin_raising` is the decay of an excited spin.

For the limit at long times use `steadystate`, with the operators that `mesolve` accepts. For one measurement at a given time use [`measure_occupation`](measurements.md).

## A current between two ends

Fermions enter at the first site of an empty chain and leave at the last one.

```python
import numpy as np
from freefermions import GaussianState, XYChain
from freefermions.dynamics import fermion_gain, fermion_loss, mesolve, steadystate


def density(t, state):
    return np.diag(state.G).real


L = 20
H = XYChain(L=L, Jx=0.5, Jy=0.5, h=0.0, pbc=False)
empty = GaussianState.from_correlations(np.zeros((L, L)))
c_ops = [fermion_gain(0, 1.0), fermion_loss(L - 1, 1.0)]  # site and rate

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

where $\xi$ is white noise. `ssesolve` with the operator `dephasing(j, gamma)` returns this current in `measurement`, averaged between two times of `tlist`.

Another detector can count the photons that an occupied site scatters. It clicks at random times, at the rate $\gamma \langle n_j \rangle$. This is `mcsolve` with the same operator.

Here a fermion hops between two sites, and the first one is observed in the two ways, in two separate runs.

```python
from freefermions.dynamics import dephasing, mcsolve, ssesolve


def n0(t, state):
    return state.G[0, 0].real


gamma = 10.0
H = XYChain(L=2, Jx=0.5, Jy=0.5, h=0.0, pbc=False)
left = GaussianState.from_correlations(np.diag([1.0, 0.0]))
site = dephasing(0, gamma)
times = np.linspace(0, 20, 501)

keep = {"keep_runs_results": True}
clicks = mcsolve(H, left, times, site, e_ops=n0, ntraj=1, seeds=3, options=keep)
store = keep | {"store_measurement": True}
homodyne = ssesolve(H, left, times, site, e_ops=n0, ntraj=1, seeds=3, options=store)
current = homodyne.measurement[0].reshape(1, -1, 5).mean(axis=2) / (2 * np.sqrt(gamma))
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
from matplotlib.colors import LinearSegmentedColormap, to_rgb


def shades(name):  # from transparent to the full color
    color = to_rgb(COLORS[name])
    return LinearSegmentedColormap.from_list(name, [(*color, 0), (*color, 1)])


ratios = [4, 1, 1, 4, 1]
fig, axes = plt.subplots(5, 1, sharex=True, figsize=(6.4, 4.4), height_ratios=ratios)
axes[2].axis("off")
for i, result, name in ((0, homodyne, "homodyne detection"), (3, clicks, "clicks")):
    ax, strip = axes[i], axes[i + 1]
    occupied = result.runs_expect[0][0]
    ax.plot(times, occupied, color=COLORS["olive"], linewidth=1.8)
    ax.fill_between(times, occupied, color=COLORS["olive"], alpha=0.25, linewidth=0)
    ax.set(ylim=(0, 1.08), yticks=[0, 1], ylabel="occupation")
    ax.set_title(name, loc="left", fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(bottom=False)
    strip.set_ylabel("detector", rotation=0, ha="right", va="center")
style = {"vmin": 0, "aspect": "auto", "interpolation": "none"}
axes[1].imshow(current, extent=(0, 20, 0, 1), cmap=shades("purple"), vmax=1.2, **style)
axes[4].vlines([t for t, _ in clicks.collapse[0]], 0, 1, color=COLORS["purple"], linewidth=1)
for strip in (axes[1], axes[4]):
    strip.set(ylim=(0, 1), yticks=[])
axes[4].set(xlim=(0, 20), xticks=range(0, 21, 5), xlabel="time, $t$")
plt.tight_layout(h_pad=0.1)
plt.show()
```

</details>

![Occupation of an observed site in two trajectories. Above, with homodyne detection, a strip with the current below the occupation has a strong color when the site is full. Below, with a detector that clicks, a strip with a line for each click has lines only when the site is full](../images/guide/open-systems-2-light.svg#only-light)
![Occupation of an observed site in two trajectories. Above, with homodyne detection, a strip with the current below the occupation has a strong color when the site is full. Below, with a detector that clicks, a strip with a line for each click has lines only when the site is full](../images/guide/open-systems-2-dark.svg#only-dark)

In both cases the site is almost always full or empty, and the fermion comes and goes at random times. The strip below each occupation is what the detector gives. The clicks come close together when the site is full, and stop when it is empty.

A point of `measurement` is the average of the current between two times of `tlist`, here $\Delta t = 0.04$, and its noise has the variance $1 / \Delta t$. This is why we average it again, over 5 points: the strip of the homodyne detection shows the current averaged over windows of 0.2, divided by $2 \sqrt{\gamma}$ so that it follows the occupation: a stronger color is a larger current, and an average below zero has no color, as zero. Its noise has the variance $1 / (4 \gamma \times 0.2) = 0.125$. A shorter window gives more noise, and a longer one hides the short visits.

Over many trajectories the two detectors give the same average occupation. Quantities that are not linear in the state, as the entropy of a block, have [different averages](../theory/measurements.md#the-entropy-depends-on-the-measurement).

## Every site observed

Now one fermion moves along a chain of 12 sites, and there is a detector on each site.

```python
L, gamma = 12, 6.0
H = XYChain(L=L, Jx=0.5, Jy=0.5, h=0.0, pbc=False)
middle = GaussianState.from_correlations(np.diag(np.eye(L)[6]))
sites = [dephasing(j, gamma) for j in range(L)]
times = np.linspace(0, 60, 151)

run = {"e_ops": density, "ntraj": 1, "seeds": 4}
clicks = mcsolve(H, middle, times, sites, **run, options=keep)
homodyne = ssesolve(H, middle, times, sites, **run, options=store)
current = homodyne.measurement[0].reshape(L, -1, 5).mean(axis=2) / (2 * np.sqrt(gamma))
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
fig, axes = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(7, 5))
style |= {"extent": (0, 60, -0.5, 11.5), "origin": "lower"}
axes[0, 0].imshow(current, cmap=shades("purple"), vmax=1.2, **style)
axes[0, 1].plot(*zip(*clicks.collapse[0], strict=True), "o", color=COLORS["purple"], markersize=3.5)
for ax, result in zip(axes[1], (homodyne, clicks), strict=True):
    ax.imshow(result.runs_expect[0][0].T, cmap=shades("olive"), vmax=1, **style)
    ax.set_xlabel("time, $t$")
axes[0, 0].set_title("homodyne detection", fontsize=12)
axes[0, 1].set_title("clicks", fontsize=12)
for row, name in zip(axes, ("detector", "occupation"), strict=True):
    row[0].set(yticks=[0, 5, 10], ylabel="site")
    row[1].text(1.03, 0.5, name, transform=row[1].transAxes, rotation=270, va="center")
plt.tight_layout()
plt.show()
```

</details>

![Path of one fermion on a chain of 12 sites against time, in two trajectories, homodyne detection on the left and clicks on the right. The detectors, above, show the same path as the occupations of the sites, below](../images/guide/open-systems-3-light.svg#only-light)
![Path of one fermion on a chain of 12 sites against time, in two trajectories, homodyne detection on the left and clicks on the right. The detectors, above, show the same path as the occupations of the sites, below](../images/guide/open-systems-3-dark.svg#only-dark)

The fermion stays on a site for a while, and then moves to a neighbor at a random time. The detectors alone, above, are enough to see its path. Each click gives one site. The currents are noisy, also on the empty sites, and must be averaged, here over windows of 2.

The two paths are different because they are two random trajectories, and not two views of the same one.

## What is not possible

- **Homodyne detection of the light that a spin emits when it jumps to the state of lower energy.** The current would contain $\langle \sigma^x_j \rangle$ in the place of $\langle n_j \rangle$. The state loses its definite parity, which `GaussianState` needs, and for a site in the bulk it does not stay Gaussian. The clicks of the same light are possible: `mcsolve` with `spin_raising`.
- **Heterodyne detection.** No solver has it.
- **The state seen by a detector that loses light.** With the efficiency $\eta$, the state that follows from the current is not Gaussian. The current itself is possible: give `ssesolve` two operators on the site, with the rates $\eta \gamma$ and $(1 - \eta) \gamma$, and read only the first current.
- **A periodic spin chain with loss, gain or `spin_raising`.** Every jump changes the parity, and with it the Hamiltonian of the fermions: a chain built with `pbc=True` raises an error. Use an open chain. With dephasing only, `mcsolve` and `ssesolve` accept it.

## More

- The equations of each solver, and its arguments: [`mesolve` and `steadystate`](mesolve.md), [`mcsolve`](mcsolve.md), [`ssesolve`](ssesolve.md).
- Theory: [Lindblad equation](../theory/open-systems.md), [quantum trajectories](../theory/quantum-trajectories.md), [measurements](../theory/measurements.md). [All the functions](../api/open-systems.md).
- Studies: [current in an open chain](../example/open_chain_current.md), [monitored chain](../example/monitored_chain.md).

[1] A. A. Clerk, M. H. Devoret, S. M. Girvin, F. Marquardt and R. J. Schoelkopf, *Introduction to quantum noise, measurement and amplification*, [Rev. Mod. Phys. 82, 1155 (2010)](https://doi.org/10.1103/RevModPhys.82.1155), [arXiv:0810.4729](https://arxiv.org/abs/0810.4729), section III.B and appendix G. They treat a two-level system; the rate and the units of the current follow from their noise of the phase, $1 / (4 \dot{N})$.
