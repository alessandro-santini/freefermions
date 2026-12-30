---
description: "Periodic drives with Floquet: the modes of one period, the energies of the excitations and the state after any number of periods."
---

# Periodic drives: `Floquet`

The field or the couplings of a chain can repeat after a period: a field that oscillates, or two Hamiltonians that act in turn. `Floquet` solves one period, finds its modes, and gives the state after any number of periods. Use it to look at the chain once in each period, at long times, or to find the energies of the excitations of the driven chain.

## The equation for the state

The Hamiltonian has the period $T$, $H(t + T) = H(t)$, and the periods begin at the time $t_0$. With $\hbar = 1$, let $\mathcal{V}$ be the operator that evolves a state $|\psi\rangle$ for one period:

$$
i \, \frac{d}{dt} |\psi\rangle = H(t) \, |\psi\rangle
\qquad \Rightarrow \qquad
|\psi(t_0 + n T)\rangle = \mathcal{V}^n \, |\psi(t_0)\rangle .
$$

A chain of $L$ sites has $L$ modes with fermionic operators $\eta_k$, such that

$$
\mathcal{V} \, \eta^\dagger_k \, \mathcal{V}^\dagger = e^{-i \theta_k} \, \eta^\dagger_k .
$$

In each period a filled mode multiplies the state by the phase $e^{-i \theta_k}$, as an excitation with the energy $\theta_k / T$. This is a quasienergy. A phase does not change if we add $2\pi$ to the angle, so that a quasienergy is defined up to multiples of $2\pi / T$. If we exchange the names of the filled and of the empty state of a mode, its angle changes sign. The library chooses the names that give $0 \le \theta_k \le \pi$, and `quasienergies` are between 0 and $\pi / T$.

They are energies of excitations: compare them with `H.excitation_energies`, and not with `H.energies`. For a constant $H$ they are the distances of these numbers from the nearest multiple of $2\pi / T$.

## The equation for the covariance matrix

The covariance matrix $M$ of the Majorana operators evolves in one period with a real orthogonal matrix $Q_T$ of size $2L$, which has the eigenvalues $e^{\pm i \theta_k}$. After $n$ periods

$$
M(t_0 + n T) = Q_T^n \, M(t_0) \, (Q_T^n)^T ,
\qquad
Q_T^n = \mathrm{Re} \sum_k e^{-i n \theta_k} \, y_k \, y_k^\dagger ,
$$

where the superscript $T$ is the transpose, the $y_k$ are the eigenvectors with the eigenvalues $e^{-i \theta_k}$, and $y_k^\dagger y_k = 2$ ([derivation](../theory/periodic-drives.md#many-periods)). Only the phases depend on $n$, and the cost is the same for one period and for a million.

## From the symbols to the arguments

| Symbol | Argument |
|---|---|
| $H(t)$ | `H`, in the forms of [`sesolve`](dynamics.md#from-the-symbols-to-the-arguments) |
| $T$, $t_0$ | `T`, and `t0`, which is 0 by default |
| times inside the period where $H$ jumps | `jumps`, without the two ends of the period |
| $n$ | `floquet.evolve(state, n)` |
| filled modes | `floquet.eigenstate(modes)`, a list of indices $k$, from 0, in the order of `quasienergies` |

`floquet = Floquet(H, T)` has the attributes `quasienergies`, in ascending order, and `propagator`, the matrix $Q_T$.

`eigenstate` gives an eigenstate of the evolution over one period: it comes back to itself after each period, up to a phase. The modes in the list are filled and the others are empty. There is no default, because energies that are defined up to multiples of $2\pi / T$ have no lowest state.

If $H$ is constant between the jumps, the error of $M$ is about $10^{-15} \, n$. Otherwise it can reach $2 n$ times the option `atol`, which is $10^{-6}$ by default: for many periods set a smaller one.

## Magnetization after many periods

The field of an Ising chain oscillates between 1.5 and 0, with the frequency $\omega = 2\pi / T = 9$. The chain starts in the ground state for the field 1.5.

```python
import numpy as np
from freefermions import Floquet, GaussianState, IsingChain
from freefermions.correlators import magnetization_z
from freefermions.dynamics import sesolve

L, omega = 100, 9.0
T = 2 * np.pi / omega
bonds = IsingChain(L=L, J=1.0, h=0.0, pbc=False)
field = IsingChain(L=L, J=0.0, h=1.0, pbc=False)
drive = [bonds, [field, lambda t: 0.75 + 0.75 * np.cos(omega * t)]]
state0 = GaussianState.ground(IsingChain(L=L, J=1.0, h=1.5, pbc=False))


def middle(t, state):
    return magnetization_z(state)[L // 2]


floquet = Floquet(drive, T, options={"atol": 1e-9})
periods = np.arange(16)
mz = [middle(n * T, floquet.evolve(state0, n)) for n in periods]
after_30 = middle(30 * T, floquet.evolve(state0, 30))
after_30  # 0.4570

# The same evolution, also inside the periods
times = np.linspace(0, 15 * T, 241)
inside = sesolve(drive, state0, times, e_ops=middle).expect[0]
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

plt.plot(times / T, inside, color="black", label="sesolve")
plt.axhline(after_30, color="black", linewidth=1, linestyle=":", label="after 30 periods")
plt.plot(periods, mz, "o", color=COLORS["olive"], label="Floquet")
plt.xlabel("time, $t / T$")
plt.ylabel(r"$\langle \sigma^z \rangle$ in the middle")
plt.legend(frameon=False, ncols=3)
plt.show()
```

</details>

![Magnetization in the middle of a driven Ising chain against time. The line oscillates in every period, and the points, one for each period, approach a constant](../images/guide/floquet-1-light.svg#only-light)
![Magnetization in the middle of a driven Ising chain against time. The line oscillates in every period, and the points, one for each period, approach a constant](../images/guide/floquet-1-dark.svg#only-dark)

In each period the magnetization oscillates with the field. The points, at the beginning of each period, approach 0.457, the value after 30 periods and the dotted line: the chain does not go to infinite temperature, where the magnetization is zero, and its evolution becomes periodic.

After about 45 periods the fermions that start from the two ends arrive in the middle. From then on the value of a finite chain does not settle, and goes on oscillating around the dotted line.

## Quasienergies against the coupling

Now the bonds act for a time 1, and then the field for a time 1, with $h = 0.7$. $H$ is constant in each part, and one step for each is exact: `max_step` avoids the 100 steps of the default. The example uses the imports above.

```python
def two_steps(J, h=0.7, L=20):
    bonds = IsingChain(L=L, J=J, h=0.0, pbc=False)
    field = IsingChain(L=L, J=0.0, h=h, pbc=False)
    H = [[bonds, lambda t: t < 1], [field, lambda t: t >= 1]]
    return Floquet(H, T=2, jumps=[1], options={"max_step": 1})


J = np.linspace(0, np.pi / 2, 33)
quasienergies = np.array([two_steps(x).quasienergies for x in J])
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
# Infinite chain: cos(theta) goes from cos(2J + 2h) to cos(2J - 2h), and T = 2
x = np.linspace(0, np.pi / 2, 1001)
for sign, label in ((1, "infinite chain"), (-1, None)):
    plt.plot(x, np.arccos(np.cos(2 * x + sign * 1.4)) / 2, color="black", label=label)
points = plt.plot(J, quasienergies, "o", color=COLORS["olive"], markersize=3.5)
points[0].set_label("$L = 20$")
for mode, first, label in ((0, 0.7, "at the ends"), (-1, np.pi / 2 - 0.7, None)):
    style = {"color": COLORS["purple"], "label": label}
    plt.plot(J[J > first], quasienergies[J > first, mode], "s", **style)
plt.xlabel("coupling, $J$")
plt.ylabel("quasienergy")
plt.yticks([0, np.pi / 4, np.pi / 2], ["0", r"$\pi / 2T$", r"$\pi / T$"])
style = {"frameon": False, "loc": "lower center", "ncols": 3, "columnspacing": 1}
plt.legend(bbox_to_anchor=(0.5, 1), **style)
plt.show()
```

</details>

![Quasienergies of a chain of 20 sites against the coupling. They fill a band. Separate modes appear at 0 for J larger than 0.7, and at pi/T for J larger than 0.87](../images/guide/floquet-2-light.svg#only-light)
![Quasienergies of a chain of 20 sites against the coupling. They fill a band. Separate modes appear at 0 for J larger than 0.7, and at pi/T for J larger than 0.87](../images/guide/floquet-2-dark.svg#only-dark)

The quasienergies fill the band of the infinite chain, between the two black lines. The squares are modes at the two ends of the chain. For $J > h$ there is one at 0, as in a constant ordered chain. For $J > \pi/2 - h = 0.87$ there is also one at $\pi / T$, which comes from the drive ([derivation](../theory/periodic-drives.md#modes-at-0-and-at-pit)). Close to these two values of $J$ the squares are not yet at 0 and at $\pi / T$: the distance decreases exponentially with $L$. Filling the mode at $\pi / T$ multiplies the phase of the state by $-1$ in every period, in comparison with the same state with this mode empty: a superposition of the two states comes back only after two periods. This mode is behind the [time crystal](../example/kicked_ising.md).

## What to use for something else

- **A Hamiltonian that is not periodic.** Use [`sesolve`](dynamics.md). `Floquet` computes $H(t)$ only from $t_0$ to $t_0 + T$, and does not check that it repeats.
- **A time inside a period.** Take the state from `evolve` at the beginning of that period, and give it to `sesolve` with times that start again from $t_0$. With the times $t_0 + n T$ and later, the functions in `H` must repeat by themselves: write `t % T` in the place of `t`, here `t % 2 < 1`. Otherwise the result is wrong, without a message.
- **A periodic spin chain.** `evolve` needs a state with a definite parity, such as [a ground state](models-and-states.md#ground-state-of-a-periodic-chain). The modes of the two parities are different: for `quasienergies` and `eigenstate` give `H.even` or `H.odd` in the place of each term `H`. `eigenstate` raises an error if the state with these filled modes has the other parity.
- **Loss, gain, or sites that are observed.** `Floquet` is only for closed chains: see [which solver](open-systems.md).
- **Quasienergies of the many-body states.** The library gives only those of the modes.

## More

- Theory: [periodic drives](../theory/periodic-drives.md), with the computation of the modes. [All the arguments](../api/dynamics.md#freefermions.Floquet).
- Studies: [work done by a periodic drive](../example/periodic_drive.md), [kicked chain and time crystal](../example/kicked_ising.md).
