# Closed chains: `sesolve`

A closed chain exchanges nothing with the outside, and its state changes only because of its Hamiltonian. Use `sesolve` to follow the state after a sudden change of a coupling or of the field, during a slow ramp, or under a pulse of any shape. The initial state can be pure or mixed.

## The equation for the state

A pure state $|\psi\rangle$ obeys the Schrödinger equation

$$
i \, \frac{d}{dt} |\psi\rangle = H(t) \, |\psi\rangle ,
$$

where $H(t)$ is the Hamiltonian, with $\hbar = 1$: the time is in units of the inverse of the couplings. For a mixed state with the density matrix $\rho$ the equation is $i \, d\rho / dt = [H(t), \rho]$.

## The equation for the covariance matrix

$H(t)$ is quadratic in the fermions, so that a Gaussian state stays Gaussian. It is enough to know the covariance matrix $M$ of the Majorana operators $\gamma_m$, defined by $\langle \gamma_m \gamma_n \rangle = \delta_{mn} + i M_{mn}$. It has the size $2L$, where $L$ is the number of sites, and it obeys

$$
\frac{dM}{dt} = N(t) \, M - M \, N(t) .
$$

The matrix $N(t)$ is real and antisymmetric, and holds the couplings and the field of $H(t)$ ([derivation](../theory/time-evolution.md#equation-for-the-majorana-operators)). The solution is

$$
M(t) = Q(t) \, M(t_0) \, Q(t)^T , \qquad \frac{dQ}{dt} = N(t) \, Q , \qquad Q(t_0) = 1 ,
$$

where $t_0$ is the initial time and $Q$ is an orthogonal matrix.

If $H$ is constant, `sesolve` computes $Q$ from the modes of $H$, without time steps. If $H$ depends on time, $Q$ is a product of orthogonal matrices, one for each step, and the library chooses the length of the steps. In both cases a pure state stays pure.

## From the symbols to the arguments

| Symbol | Argument |
|---|---|
| $H(t)$ | `H`, in one of the forms below |
| initial state | `state0`, a `GaussianState` |
| $t_0$ and the times of the results | `tlist`, which begins with $t_0$ |
| quantities to compute | `e_ops`: a function `f(t, state)`, a Hamiltonian, whose average is computed, or a list of these |
| largest error of $Q$ at the last time | `options={"atol": 1e-6}`, the default |

A constant $H$ is a Hamiltonian. One that depends on time is a list of terms: each term is a Hamiltonian, or a pair of a Hamiltonian and the function of time that multiplies it, for example `[bonds, [field, h]]`. `H` can also be a function that returns the Hamiltonian at the time `t`, which is slower.

In the result, `expect[k]` holds the values of the item `k` of `e_ops`, one for each time. Without `e_ops` the list `states` holds the state at each time. With `e_ops` the states are not stored: `options={"store_final_state": True}` keeps the last one, `final_state`.

For a constant $H$ and one time, `state0.evolve(H, t)` returns the state, without a solver.

## Sudden quench

The field of an Ising chain jumps from 2 to 0.2 at $t = 0$.

```python
import numpy as np
from freefermions import FermionicHamiltonian, GaussianState, IsingChain, expect
from freefermions.correlators import magnetization_z
from freefermions.dynamics import sesolve

H0 = IsingChain(L=100, J=1.0, h=2.0, pbc=False)
H1 = IsingChain(L=100, J=1.0, h=0.2, pbc=False)
state0 = GaussianState.ground(H0)


def middle(t, state):
    return magnetization_z(state)[50]


times = np.linspace(0, 15, 76)
result = sesolve(H1, state0, times, e_ops=middle)
mz = result.expect[0]
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

# Infinite chain: for each momentum k, a spin along the direction of the field 2
# turns around the direction of the field 0.2
k = (np.arange(2000) + 0.5) * np.pi / 2000
angle0, angle1 = (np.arctan2(np.sin(k), h - np.cos(k)) for h in (2.0, 0.2))
frequency = 4 * np.sqrt(1 + 0.2**2 - 0.4 * np.cos(k))
fixed = np.cos(angle0 - angle1) * np.cos(angle1)
turning = np.sin(angle0 - angle1) * np.sin(angle1)
t = np.linspace(0, 15, 751)
exact = [np.mean(fixed - turning * np.cos(frequency * s)) for s in t]

plt.plot(t, exact, color="black", label="infinite chain")
plt.axhline(fixed.mean(), color="black", linewidth=1, linestyle=":", label="limit")
plt.plot(times, mz, "o", color=COLORS["olive"], label="$L = 100$")
plt.xlabel("time, $t$")
plt.ylabel(r"$\langle \sigma^z \rangle$ in the middle")
plt.legend(frameon=False, ncols=3)
plt.show()
```

</details>

![Magnetization in the middle of an Ising chain against time, after the field jumps from 2 to 0.2. It falls quickly, and then oscillates with a decreasing amplitude around a constant](../images/guide/dynamics-1-light.svg#only-light)
![Magnetization in the middle of an Ising chain against time, after the field jumps from 2 to 0.2. It falls quickly, and then oscillates with a decreasing amplitude around a constant](../images/guide/dynamics-1-dark.svg#only-dark)

The magnetization in the middle oscillates and tends to 0.476, the dotted line. In the ground state of $H_1$ it is 0.101: the energy of the quench stays in the chain. The points are on the line of the infinite chain, because the ends are too far to have an effect.

## Anneal across the critical point

Now the field goes from 2 to 0, and crosses the critical point $h = 1$ with the slope $1/\tau$. We follow the fraction of defects, the bonds with opposite spins along $x$. The example uses the imports and `state0` of the previous one.

```python
bonds = IsingChain(L=100, J=1.0, h=0.0, pbc=False)
field = IsingChain(L=100, J=0.0, h=1.0, pbc=False)


def defects(t, state):  # fraction of the 99 bonds
    return (1 + expect(bonds, state) / 99) / 2


def anneal(tau):
    ramp = [bonds, [field, lambda t: 2 - t / tau]]
    return sesolve(ramp, state0, np.linspace(0, 2 * tau, 21), e_ops=defects).expect[0]


ramps = {tau: anneal(tau) for tau in (1, 4, 16)}
ramps[4][-1]  # 0.0543
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
x = np.linspace(0, 2, 41)  # t / tau
chains = [IsingChain(L=100, J=1.0, h=2 - s, pbc=False) for s in x]
lowest = [defects(0, GaussianState.ground(H)) for H in chains]
plt.plot(x, lowest, color="black", label="ground state")
for tau, color, marker in zip(ramps, ("olive", "purple", "rust"), "os^", strict=True):
    plt.plot(x[::2], ramps[tau], marker, color=COLORS[color], label=rf"$\tau = {tau}$")
plt.xlabel(r"time, $t / \tau$")
plt.ylabel("fraction of defects")
plt.legend(frameon=False)
plt.show()
```

</details>

![Fraction of bonds with opposite spins during the anneal, against time, for three slopes of the field and in the ground state. The slower the anneal, the closer it is to the ground state at the end](../images/guide/dynamics-2-light.svg#only-light)
![Fraction of bonds with opposite spins during the anneal, against time, for three slopes of the field and in the ground state. The slower the anneal, the closer it is to the ground state at the end](../images/guide/dynamics-2-dark.svg#only-dark)

The line is the ground state for the field at that time. The two slower anneals follow it until they are near the critical point, at $t/\tau = 1$. Then the ground state loses all its defects, while the chain keeps a part of them: 13% for $\tau = 1$, 5.4% for $\tau = 4$ and 2.4% for $\tau = 16$.

In an infinite chain the final fraction is $1 / (2 \pi \sqrt{2 \tau})$ for large $\tau$. The fractions above are lower than this formula by 3% for $\tau = 4$, and by 14% for $\tau = 16$. [This study](../example/annealing.md) shows it against $\tau$.

## Two halves at different temperatures

The left half of an Ising chain has the temperature 2 and the right half 0.5, and they are joined at $t = 0$.

```python
L = 100
h = 1.0
T = np.where(np.arange(L) < L // 2, 2.0, 0.5)  # the temperature of each site
J = 1 / T
J[L // 2 - 1] = 0  # no bond between the halves
state0 = GaussianState.thermal(IsingChain(L, J=J, h=h / T), beta=1.0)

H = IsingChain(L, J=1.0, h=h)  # with all the bonds
later = state0.evolve(H, 10.0)
```

Without the bond the Hamiltonians $H_l$ and $H_r$ of the two halves commute, and $e^{-H_l / T_l} \, e^{-H_r / T_r} = e^{-(H_l / T_l + H_r / T_r)}$. This is one thermal state with `beta=1`, where the couplings and the field are divided by the temperature.

For any other two states, such as two ground states, join the covariance matrices. The other blocks are zero, because the average of a single fermion is zero in each half:

```python
half = IsingChain(L // 2, J=1.0, h=h)
left, right = (GaussianState.thermal(half, beta) for beta in (1 / 2.0, 1 / 0.5))
zero = np.zeros((L, L))
joined = np.block([[left.covariance, zero], [zero, right.covariance]])
blocks = GaussianState.from_covariance(joined)  # the same as state0
```

## Energy current through a bond

With `H` and `state0` of the previous example, and `times` of the first one:

```python
i = L // 2 - 1  # the bond between i and i+1
A, B = np.zeros((2, L, L), dtype=complex)
A[i, i + 1], A[i + 1, i] = -1j * h, 1j * h
B[i, i + 1], B[i + 1, i] = 1j * h, -1j * h
current = FermionicHamiltonian(A, B)

result = sesolve(H, state0, times, e_ops=current)
result.expect[0][-1]  # 0.2460
```

The energy $H_>$ of the sites after $i$, without the bond itself, changes as $dH_> / dt = i \, [H, H_>] = 2 J h \, \sigma^x_i \sigma^y_{i+1}$, here with $J = 1$. This is the current to the right, and [this table](models-and-states.md#periodic-spin-chain-with-your-own-couplings) gives its matrices. The current starts from zero and settles at a constant. The ends of the chain change it only from about $t = L/2$, when the signals that they reflect arrive.

## What to use for something else

- **Jumps and pulses.** Put the times where $H$ jumps in `tlist`, and also the beginning and the end of a short pulse. Between two jumps a constant $H$ has no time-step error.
- **Many periods of a periodic drive.** Use [`Floquet`](floquet.md), whose cost does not depend on the number of periods.
- **A measurement at a given time.** Evolve up to that time, use [`measure_occupation`](measurements.md), and evolve again.
- **Loss, gain, spins that relax, or sites that are observed.** The chain is then open: see [which solver](open-systems.md).
- **Interactions between the fermions**, such as $\sigma^z_i \sigma^z_{i+1}$, or a field along $x$ on every site. $H$ is no longer quadratic, the state does not stay Gaussian, and no function of the library has them.
- **A periodic spin chain.** The state must have a definite parity, such as [a ground state](models-and-states.md#ground-state-of-a-periodic-chain).

## More

- Theory: [time evolution](../theory/time-evolution.md), with the integrator and its error. [All the arguments](../api/dynamics.md#freefermions.dynamics.sesolve).
- After a quench: the [entropy](quantum-information.md#entropy-after-a-quench) and the [correlations](correlations.md#how-correlations-spread-after-a-quench).
- Studies: [annealing](../example/annealing.md), [entropy after a quench](../example/entropy_quench.md), [correlations after a quench](../example/quench_correlations.md).
