---
description: "Fermions that leave a chain or enter it: the evolution with mesolve, and the state at long times with steadystate."
---

# Loss and gain: `mesolve` and `steadystate`

Fermions can leave a chain or enter it: atoms escape from a trap, or two reservoirs are in contact with the ends of a wire. We do not observe when this happens, and the state becomes a mixture. Use `mesolve` for its evolution, and `steadystate` for its limit at long times.

## The equation for the state

The density matrix $\rho$ of the chain obeys the Lindblad equation

$$
\frac{d\rho}{dt} = -i \, [H, \rho] + \sum_k \left( L_k \, \rho \, L_k^\dagger - \frac{1}{2} \left\{ L_k^\dagger L_k , \rho \right\} \right) ,
$$

where $H$ is the Hamiltonian, with $\hbar = 1$, and the $L_k$ are the jump operators. They must be linear in the fermions:

$$
L_k = \sum_j \left( u_{kj} \, c_j + v_{kj} \, c_j^\dagger \right) .
$$

Here $c_j$ removes a fermion from the site $j$, and the numbers $u_{kj}$ and $v_{kj}$ contain the square root of the [rate](conventions.md). The loss of fermions from the site $j$ with the rate $g$ is $L = \sqrt{g} \, c_j$, and the gain is $L = \sqrt{g} \, c_j^\dagger$. Without hopping, a site with the loss rate $g_-$ and the gain rate $g_+$ tends to the density $g_+ / (g_+ + g_-)$.

## The equation for the covariance matrix

With these jump operators a Gaussian state stays Gaussian. It is enough to know the [covariance matrix](conventions.md) $M$ of its $2L$ Majorana operators, two for each of the $L$ sites. It obeys a linear equation:

$$
\frac{dM}{dt} = X M + M X^T - 4 \, \mathrm{Im} \, \mathcal{J} ,
\qquad
X = N - 2 \, \mathrm{Re} \, \mathcal{J} ,
\qquad
\mathcal{J}_{mn} = \sum_k l_{km} \, l_{kn}^* .
$$

The matrix $N$ is real and antisymmetric, and gives the [evolution with $H$](../theory/time-evolution.md#equation-for-the-majorana-operators). The numbers $l_{km}$ are the components of $L_k$ on these operators: $l_{k,2j} = (u_{kj} + v_{kj})/2$ and $l_{k,2j+1} = i \, (u_{kj} - v_{kj})/2$ ([derivation](../theory/open-systems.md#equation-for-the-covariance-matrix)).

The real part of $\mathcal{J}$ damps the correlations, and the imaginary part drives $M$ towards the steady state $M_\infty$, which solves $X M_\infty + M_\infty X^T = 4 \, \mathrm{Im} \, \mathcal{J}$. For a constant $H$ there are no time steps. For one that depends on time the steps are those of `sesolve`.

## From the symbols to the arguments

| Symbol | Argument |
|---|---|
| $H$ | `H`, in the forms of [`sesolve`](dynamics.md#from-the-symbols-to-the-arguments), and constant for `steadystate` |
| initial state | `state0`, a `GaussianState`, pure or mixed, only for `mesolve` |
| $L_k$ | `c_ops`, a list with `fermion_loss(j, g)` or `fermion_gain(j, g)` for each site $j$, with its rate $g$ |
| $u_k$, $v_k$ | a pair `(u, v)` of vectors with $L$ numbers, as an item of the same list |

At the first and at the last site of an open chain the list can also hold `spin_raising(j, g)`, which there is the same as the loss of a fermion. To put two lists together write `loss + gain`.

`mesolve` returns the same result as `sesolve`, and `steadystate(H, c_ops)` a `GaussianState`.

A pair is needed when one jump acts on more than one site. For example, the operators that remove the excitations of $H$ cool the chain to its ground state:

```python
import numpy as np
from freefermions import GaussianState, IsingChain, XYChain, expect
from freefermions.dynamics import fermion_loss, mesolve, spin_raising, steadystate

H = IsingChain(L=20, J=1.0, h=0.5, pbc=False)
U, V = H.bogoliubov_matrices()
cooling = [(U[:, k].conj(), V[:, k].conj()) for k in range(20)]
expect(H, steadystate(H, cooling)) - H.ground_state_energy()  # 0.0000
```

## Pairs that enter and fermions that leave

The Hamiltonian of an Ising chain contains the terms $c_j^\dagger c_{j+1}^\dagger$, which create pairs of neighboring fermions. The chain is empty at the beginning, and every site loses fermions with the rate $g$.

```python
L = 100
H = IsingChain(L=L, J=1.0, h=0.5, pbc=False)
empty = GaussianState.from_correlations(np.zeros((L, L)))
times = np.linspace(0, 6, 31)


def middle(t, state):
    return state.G[50, 50].real


density, steady = {}, {}
for g in (0.5, 2.0, 8.0):
    c_ops = [fermion_loss(j, g) for j in range(L)]
    density[g] = mesolve(H, empty, times, c_ops, e_ops=middle).expect[0]
    steady[g] = middle(0, steadystate(H, c_ops))
steady[2.0]  # 0.1910
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

# Infinite chain: the averages for the momenta k and -k obey the equation of a spin that
# turns with the frequency w, and that the loss damps towards "empty" with the rate g
k = (np.arange(1000) + 0.5) * np.pi / 1000
w = 4 * np.sqrt(1 + 0.5**2 - 2 * 0.5 * np.cos(k))
largest = (4 * np.sin(k) / w) ** 2  # density of the mode after half a turn
t = np.linspace(0, 6, 601)[:, None]
for g, color, marker in zip(density, ("olive", "purple", "rust"), "os^", strict=True):
    decay = np.exp(-g * t) * (w * np.cos(w * t) + g * np.sin(w * t))
    exact = np.mean(largest * w * (w - decay) / (g**2 + w**2), axis=1) / 2
    plt.plot(times, density[g], marker, color=COLORS[color], label=f"$g = {g:g}$")
    line = plt.plot(t, exact, color="black", linewidth=1, zorder=1)[0]
    limit = plt.axhline(steady[g], color="black", linewidth=1, linestyle=":", zorder=1)
line.set_label("infinite chain")
limit.set_label("steadystate")
plt.xlabel("time, $t$")
plt.ylabel("density in the middle")
plt.legend(frameon=False, ncols=2, loc="upper right")
plt.show()
```

</details>

![Density in the middle of an Ising chain that loses fermions, against time, for three rates. It starts from zero, oscillates, and settles on a constant, sooner and lower for a larger rate](../images/guide/mesolve-1-light.svg#only-light)
![Density in the middle of an Ising chain that loses fermions, against time, for three rates. It starts from zero, oscillates, and settles on a constant, sooner and lower for a larger rate](../images/guide/mesolve-1-dark.svg#only-dark)

The pairs enter, and the density oscillates until the loss has erased the memory of the initial state, after a few times $1/g$. It then stays at the value of `steadystate`, the dotted lines. With $g = 8$ the fermions leave almost as soon as they enter.

## A transition in the steady state

Now only the two spins at the ends of an XY chain decay, with the rate 1. We compute the [mutual information](quantum-information.md#mutual-information-in-a-thermal-state) of the two halves in the steady state, against the field $h$. The example uses the imports above.

```python
from freefermions.quantum_info import entropy_mutual


def shared(L, h):
    H = XYChain(L=L, Jx=0.75, Jy=0.25, h=h, pbc=False)
    state = steadystate(H, [spin_raising(0, 1.0), spin_raising(L - 1, 1.0)])
    return entropy_mutual(state, range(L // 2), range(L // 2, L))


fields = np.linspace(0, 1.5, 31)
mutual = {L: [shared(L, h) for h in fields] for L in (20, 40, 80)}
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
plt.axvline(0.75, color="black", linewidth=1, linestyle=":")
styles = (("o", 9, "olive"), ("s", 6, "purple"), ("^", 4, "rust"))
for L, (marker, size, color) in zip(mutual, styles, strict=True):
    style = {"color": COLORS[color], "markersize": size, "label": f"$L = {L}$"}
    plt.plot(fields, mutual[L], marker, **style)
plt.xlabel("field, $h$")
plt.ylabel("mutual information of the two halves")
plt.ylim(0)
plt.legend(frameon=False)
plt.show()
```

</details>

![Mutual information of the two halves of a chain in the steady state, against the field, for three lengths. Above the field 0.75 the three lengths agree. Below it the values grow with the length](../images/guide/mesolve-2-light.svg#only-light)
![Mutual information of the two halves of a chain in the steady state, against the field, for three lengths. Above the field 0.75 the three lengths agree. Below it the values grow with the length](../images/guide/mesolve-2-dark.svg#only-dark)

Above the dotted line, $h_c = 0.75$, the three lengths give the same value: only the sites near the middle share information. Below it, for $h > 0$, the value grows with the length, because distant sites are correlated. This is the transition of Prosen and Pižorn [1], who find $h_c = 1 - (J_x - J_y)^2$ for $J_x + J_y = 1$. At each end they have jumps in both directions, $\sigma^+$ and $\sigma^-$, and their entropy is that of the density matrix taken as a vector. The ground state is critical at $h = 1$ and not at $h_c$. At $h_c$ the excitation of lowest energy changes: above $h_c$ it has the momentum $k = 0$, and below it $\cos k = h / h_c$.

## What to use for something else

- **Dephasing.** $L = \sqrt{g} \, n_j$ is quadratic in the fermions, and the state does not stay Gaussian. Use [`mcsolve`](mcsolve.md) or [`ssesolve`](ssesolve.md), which average over random Gaussian states.
- **`spin_raising` between the two ends.** The spin operator contains the signs of all the sites before it, a product that is not linear in the fermions. Use `mcsolve`. `fermion_loss` is accepted there, but it is a different process: the correlations of the spins are not the same.
- **A periodic spin chain.** Each loss or gain changes the parity, and [with it the Hamiltonian](../theory/open-systems.md#periodic-boundaries): a chain built with `pbc=True` raises an error. Use an open one. For fermions on a closed chain, which are not spins, give `FermionicHamiltonian(A, B)`.
- **A steady state that is not unique.** If a mode is not damped, the state at long times depends on the initial one, and `steadystate` raises an error. This happens with loss only at the middle site of a uniform `XYChain` with $J_x = J_y$ and an odd $L$: some modes vanish there. Use `mesolve` with your initial state.

## More

- Another example: [a current between two ends](open-systems.md#a-current-between-two-ends), and [its study](../example/open_chain_current.md).
- Theory: [Lindblad equation](../theory/open-systems.md). All the arguments: [`mesolve`](../api/open-systems.md#freefermions.dynamics.mesolve), [`steadystate`](../api/open-systems.md#freefermions.dynamics.steadystate).

[1] T. Prosen and I. Pižorn, *Quantum phase transition in a far from equilibrium steady state of XY spin chain*, [Phys. Rev. Lett. 101, 105701 (2008)](https://doi.org/10.1103/PhysRevLett.101.105701), [arXiv:0805.2878](https://arxiv.org/abs/0805.2878).
