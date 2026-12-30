---
description: "Quantum trajectories with mcsolve: a detector clicks at random times, and at each click the state of the chain jumps."
---

# Detectors that click: `mcsolve`

An excited spin decays and emits a photon, or an atom leaves the chain and hits a detector. The detector clicks at random times, and at each click the state jumps. The state that follows from one history of clicks is a quantum trajectory. Use `mcsolve` to see single runs, for jump operators that [`mesolve`](mesolve.md) does not accept, or to average quantities such as the entropy.

## The equation for the state

Each kind of click has a jump operator $L_k$, which contains the square root of its [rate](conventions.md) $g$. For example $L = \sqrt{g} \, \sigma^+_j$ raises the spin $j$ from down to up. In a short time $dt$ one of two things happens to a pure state $|\psi\rangle$:

- with the probability $dt \, \langle L_k^\dagger L_k \rangle$ the detector $k$ clicks, and the state becomes

$$
|\psi'\rangle = \frac{L_k \, |\psi\rangle}{\sqrt{\langle L_k^\dagger L_k \rangle}} ;
$$

- otherwise there is no click, and the state evolves with

$$
\frac{d}{dt} |\psi\rangle = \left( -i H - \frac{1}{2} \sum_k L_k^\dagger L_k \right) |\psi\rangle ,
$$

and is normalized.

Here $H$ is the Hamiltonian, with $\hbar = 1$, and $\langle \dots \rangle$ is the average in the state. The sum over $k$ is there because no click is also information: a spin that has not jumped is more likely to be already up.

For a mixed state a click changes the density matrix $\rho$ to $L_k \, \rho \, L_k^\dagger / \langle L_k^\dagger L_k \rangle$. The average of $\rho$ over the clicks obeys the Lindblad equation with the same $L_k$ ([proof](../theory/quantum-trajectories.md)).

## The equation for the covariance matrix

Each trajectory is Gaussian, and the [covariance matrix](conventions.md) $M$ of its Majorana operators is enough. First take the $L_k$ linear in the fermions, with the components $l_{km}$ on the Majorana operators and the matrix $\mathcal{J}_{mn} = \sum_k l_{km} \, l_{kn}^*$, [as for `mesolve`](mesolve.md#the-equation-for-the-covariance-matrix). Without clicks

$$
\frac{dM}{dt} = N M - M N - 2 \, \mathrm{Im} \, \mathcal{J} - 2 \, M \; \mathrm{Im} \, \mathcal{J} \; M ,
$$

where $N$ gives the evolution with $H$. At a click of the detector $k$

$$
\begin{aligned}
M'_{mn} &= M_{mn} + \frac{2 \, \mathrm{Im} \left( y_m^* \, y_n \right)}{\langle L_k^\dagger L_k \rangle} , \\
y_m &= \sum_n \left( \delta_{mn} + i M_{mn} \right) l_{kn} ,
\qquad
\langle L_k^\dagger L_k \rangle = \sum_m l_{km}^* \, y_m .
\end{aligned}
$$

The raising of a spin and the dephasing of a site, $L = \sqrt{g} \, n_j$ with $n_j = c_j^\dagger c_j$, are not linear, where $c_j$ removes a fermion, a spin down, from the site $j$. Without clicks they act as the loss $\sqrt{g} \, c_j$. A click of `spin_raising` is that of the loss, and then the elements of $M'$ between a site before $j$ and one from $j$ on change sign. A click of `dephasing` is a [measurement](measurements.md) that finds the site full ([derivation](../theory/quantum-trajectories.md#state-after-a-jump)).

The next click comes when the probability of no click falls to a random number between 0 and 1. If $H$ is constant there is no time step.

## From the symbols to the arguments

| Symbol | Argument |
|---|---|
| $H$ | `H`, in the forms of [`sesolve`](dynamics.md#from-the-symbols-to-the-arguments) |
| initial state | `state0`, a `GaussianState`, pure or mixed |
| $L_k$ | `c_ops`, a list of `spin_raising(j, g)`, `dephasing(j, g)`, `fermion_loss(j, g)`, `fermion_gain(j, g)` with the site $j$ and its rate $g$, or pairs `(u, v)` as for `mesolve` |
| number of runs | `ntraj`, 500 by default |
| random numbers | `seeds`: the same integer gives the same trajectories |

In the result

- `expect[k]` is the average of the item `k` of `e_ops`, and `standard_error[k]` its statistical error;
- `collapse[n]` holds the clicks of the trajectory `n`: pairs of the time and the position in `c_ops` of the operator;
- `runs_expect[k][n]` are the values in the trajectory `n`, with the option `keep_runs_results`.

## Spins that decay one by one

All the spins of a chain are down at the beginning, and each of them jumps up with the rate $g$. The Hamiltonian moves the spins that are down, and does not change their number.

```python
import numpy as np
from freefermions import GaussianState, XYChain
from freefermions.dynamics import fermion_loss, mcsolve, mesolve, spin_raising

L, g = 20, 0.5
H = XYChain(L=L, Jx=0.5, Jy=0.5, h=0.0, pbc=False)
down = GaussianState.from_correlations(np.eye(L))
c_ops = [spin_raising(j, g) for j in range(L)]


def number(t, state):  # spins down
    return np.trace(state.G).real


times = np.linspace(0, 8, 17)
result = mcsolve(H, down, times, c_ops, e_ops=number, ntraj=100, seeds=0)
first = result.collapse[0]
time, site = first[0]  # of the first click
time  # 0.329
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

t = np.linspace(0, 8, 200)
plt.plot(t, L * np.exp(-g * t), color="black", label="exact average")
clicks = [time for time, _ in first]
left = L - np.arange(len(clicks) + 1)
steps = {"baseline": None, "linewidth": 1.5, "color": COLORS["purple"]}
plt.stairs(left, [0, *clicks, 8], label="one trajectory", **steps)
points = {"fmt": "o", "color": COLORS["olive"], "label": "100 trajectories"}
plt.errorbar(times, result.expect[0], result.standard_error[0], **points)
plt.yticks(range(0, 21, 5))
plt.xlabel("time, $t$")
plt.ylabel("spins down")
plt.legend(frameon=False)
plt.show()
```

</details>

![Number of spins down against time. In one trajectory it falls from 20 by one at each click, at random times. The average of 100 trajectories follows the exact exponential](../images/guide/mcsolve-1-light.svg#only-light)
![Number of spins down against time. In one trajectory it falls from 20 by one at each click, at random times. The average of 100 trajectories follows the exact exponential](../images/guide/mcsolve-1-dark.svg#only-dark)

In one trajectory every click is a step of one spin. The average over 100 trajectories follows $L \, e^{-g t}$ within 1.3 standard errors. The error bars are smaller than the points. This line holds for every $H$ that conserves the number of spins down.

## Entropy of half the chain

Now the same chain, full of fermions, loses them with the rate 0.2. For this loss `mesolve` gives the averaged state. We compare two entropies of half the chain: that of the averaged state, and the average over the trajectories. It uses the names above.

```python
from freefermions.quantum_info import entropy_vn


def half(t, state):
    return entropy_vn(state.ptrace(range(L // 2)))


times = np.linspace(0, 20, 101)
c_ops = [fermion_loss(j, 0.2) for j in range(L)]
keep = {"keep_runs_results": True}
entropy = mcsolve(H, down, times, c_ops, e_ops=half, ntraj=100, seeds=0, options=keep)
averaged_state = mesolve(H, down, times, c_ops, e_ops=half).expect[0]
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
plt.plot(times, averaged_state, color="black", label="averaged state")
one = entropy.runs_expect[0][0]
plt.plot(times, one, color=COLORS["purple"], linewidth=1.5, label="one trajectory")
mean, error = entropy.expect[0][::5], entropy.standard_error[0][::5]
points = {"fmt": "o", "color": COLORS["olive"], "label": "100 trajectories"}
plt.errorbar(times[::5], mean, error, **points)
plt.xticks(range(0, 21, 5))
plt.xlabel("time, $t$")
plt.ylabel("entropy of half the chain")
plt.legend(frameon=False)
plt.show()
```

</details>

![Entropy of half a chain that loses its fermions, against time. That of the averaged state rises to 6.9 and falls. The average over the trajectories also rises and falls, with a maximum of 2, and one trajectory has sudden drops](../images/guide/mcsolve-2-light.svg#only-light)
![Entropy of half a chain that loses its fermions, against time. That of the averaged state rises to 6.9 and falls. The average over the trajectories also rises and falls, with a maximum of 2, and one trajectory has sudden drops](../images/guide/mcsolve-2-dark.svg#only-dark)

The entropy of the averaged state is large because this state does not say which fermions have left. In each trajectory the clicks are known and the state is pure, so that its entropy is only the entanglement of the two halves. The clicks leave empty sites, which move along the chain and entangle its halves. Some clicks make the entropy fall suddenly, and at the end few fermions are left.

For a quantity that is linear in $\rho$, such as a density or a correlation, the two are the same. The average of an entropy depends also on what the detectors see.

## What to use for something else

- **Averages with loss and gain only.** Use [`mesolve`](mesolve.md), which has no statistical error, and `steadystate`.
- **A continuous signal instead of clicks.** Use [`ssesolve`](ssesolve.md) with `dephasing`, for [homodyne detection](open-systems.md#homodyne-detection-of-a-site).
- **The averaged state.** In general it is not Gaussian, and the result does not contain it. Ask in `e_ops` for the quantities you need.
- **A periodic spin chain.** With `dephasing` alone it is accepted, if the initial state has a definite parity, such as [a ground state](models-and-states.md#ground-state-of-a-periodic-chain). The other jumps [change the Hamiltonian](mesolve.md#what-to-use-for-something-else), and raise an error.
- **A spin that jumps from up to down.** At the ends of an open chain use `fermion_gain`. The library does not have it on the other sites.

## More

- Theory: [quantum trajectories](../theory/quantum-trajectories.md). [All the arguments](../api/open-systems.md#freefermions.dynamics.mcsolve).
- Clicks and dephasing: [one site](open-systems.md#homodyne-detection-of-a-site), and [every site](open-systems.md#every-site-observed).
