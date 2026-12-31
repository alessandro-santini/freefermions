---
description: "Short answers that need more than one function: Hamiltonians and initial states to build by hand, and what to compute with them."
---

# Recipes

Short answers to questions that need more than one function: Hamiltonians and initial states to build by hand, and what to compute with them.

Each recipe runs on its own after these imports:

```python
import numpy as np
from freefermions import FermionicHamiltonian, GaussianState, IsingChain, PeriodicSpinChain
from freefermions.dynamics import sesolve
```

## Periodic spin chain with your own couplings

Each term of the spin chain gives these elements of A and B, to multiply by its coupling and add:

| Term of $H$ | `A[i, i+1]` | `B[i, i+1]` |
|---|---|---|
| $\sigma^x_i \sigma^x_{i+1}$ | `1/2` | `1/2` |
| $\sigma^y_i \sigma^y_{i+1}$ | `1/2` | `-1/2` |
| $\sigma^x_i \sigma^y_{i+1}$ | `-1j/2` | `1j/2` |
| $\sigma^y_i \sigma^x_{i+1}$ | `1j/2` | `1j/2` |
| $\sigma^z_i$ | `-1`, in `A[i, i]` | `0` |

The other half of a coupling is in `A[i+1, i]`, the complex conjugate, and in `B[i+1, i]`, with the opposite sign. For example, B is zero in $H = D \sum_i ( \sigma^x_i \sigma^y_{i+1} - \sigma^y_i \sigma^x_{i+1} ) - h \sum_i \sigma^z_i$:

```python
L = 10
D, h = 0.5, 0.3


def sector(sign):  # of the bond between the last site and the first
    A = np.diag(np.full(L - 1, -1j * D), k=1)
    A[-1, 0] = sign * -1j * D
    return FermionicHamiltonian(A + A.conj().T + h * np.eye(L))


H = PeriodicSpinChain(even=sector(-1), odd=sector(1))
H.ground_state_energy()  # -6.4541
```

The bond that closes the chain has the elements of the table, in `A[-1, 0]` and `B[-1, 0]`, times $-1$ for an even number of fermions and $+1$ for an odd one ([proof](../theory/models.md#boundary-bond)). If you exchange `even` and `odd` the energy is wrong, and there is no error.

## Fill chosen momenta

```python
L = 100
k = 2 * np.pi * np.array([1, 2, 3]) / L
waves = np.exp(1j * np.outer(np.arange(L), k)) / np.sqrt(L)
state = GaussianState.from_correlations(waves @ waves.conj().T)
```

These are three fermions on a closed chain, one for each momentum in `k`. Each column of `waves` is $e^{ikj} / \sqrt{L}$ on the sites $j$. In a periodic spin chain these momenta are for an odd number of fermions. For an even number take [the other ones](conventions.md), $k = (2n + 1) \pi / L$.

## Two halves at different temperatures

The left half of an Ising chain has the temperature 2 and the right half 0.5, and they are joined at $t = 0$.

```python
L = 100
J, h = 1.0, 1.0
T = np.where(np.arange(L) < L // 2, 2.0, 0.5)  # the temperature of each site
J_over_T = J / T
J_over_T[L // 2 - 1] = 0  # no bond between the halves
state0 = GaussianState.thermal(IsingChain(L, J=J_over_T, h=h / T), beta=1.0)

H = IsingChain(L, J=J, h=h)  # with all the bonds
later = state0.evolve(H, 10.0)
```

Without the bond the Hamiltonians $H_l$ and $H_r$ of the two halves commute, and $e^{-H_l / T_l} \, e^{-H_r / T_r} = e^{-(H_l / T_l + H_r / T_r)}$. This is one thermal state with `beta=1`, where the couplings and the field are divided by the temperature.

For any other two states, such as two ground states, join the covariance matrices. The other blocks are zero, because the average of a single fermion is zero in each half:

```python
half = IsingChain(L // 2, J=J, h=h)
left, right = (GaussianState.thermal(half, beta) for beta in (1 / 2.0, 1 / 0.5))
zero = np.zeros((L, L))
joined = np.block([[left.covariance, zero], [zero, right.covariance]])
blocks = GaussianState.from_covariance(joined)  # the same as state0
```

## Energy current through a bond

The current between two halves that start at the temperatures 2 and 0.5, as in the previous recipe:

```python
L = 100
J, h = 1.0, 1.0
T = np.where(np.arange(L) < L // 2, 2.0, 0.5)
J_over_T = J / T
J_over_T[L // 2 - 1] = 0
state0 = GaussianState.thermal(IsingChain(L, J=J_over_T, h=h / T), beta=1.0)

i = L // 2 - 1  # the bond between i and i+1
A, B = np.zeros((2, L, L), dtype=complex)
g = 2 * J * h  # the coupling of the term xy
A[i, i + 1], A[i + 1, i] = -1j / 2 * g, 1j / 2 * g
B[i, i + 1], B[i + 1, i] = 1j / 2 * g, -1j / 2 * g
current = FermionicHamiltonian(A, B)

H = IsingChain(L, J=J, h=h)
times = np.linspace(0, 15, 76)
result = sesolve(H, state0, times, e_ops=current)
result.expect[0][-1]  # 0.2460
```

The energy $H_>$ of the sites after $i$, without the bond itself, changes as $dH_> / dt = i \, [H, H_>] = 2 J h \, \sigma^x_i \sigma^y_{i+1}$. This is the current to the right, and [the table above](#periodic-spin-chain-with-your-own-couplings) gives its matrices. The current starts from zero, has a peak of 0.75 at $t = 0.4$, and settles at a constant. The signals reflected by the ends arrive at about $t = L/2$, because for $J = h = 1$ the largest speed is 2.
