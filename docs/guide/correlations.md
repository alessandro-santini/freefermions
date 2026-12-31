---
description: XX, YY and ZZ correlations and the magnetization of a spin chain, for any state and also during its evolution.
---

# Correlations

You can compute the correlations $\langle \sigma^x_i \sigma^x_j \rangle$, $\langle \sigma^y_i \sigma^y_j \rangle$ and $\langle \sigma^z_i \sigma^z_j \rangle$ and the magnetization of any state, also during its evolution.

## XX correlations of a ground state

`xx` returns the correlation of two sites:

```python
from freefermions import GaussianState, IsingChain
from freefermions.correlators import xx


def ground(h, L=200):
    H = IsingChain(L=L, J=1.0, h=h, pbc=True)
    return GaussianState.ground(H)


critical, ordered = ground(1.0), ground(0.5)
xx_critical = [xx(critical, 0, d) for d in range(1, 101)]
xx_ordered = [xx(ordered, 0, d) for d in range(1, 101)]
```

![XX correlations of a periodic Ising chain against the distance, at the critical field and in the ordered phase](../images/guide/correlations-light.svg#only-light)
![XX correlations of a periodic Ising chain against the distance, at the critical field and in the ordered phase](../images/guide/correlations-dark.svg#only-dark)

For $h < 1$ the correlation tends to the constant $(1 - h^2)^{1/4}$: the chain is ordered, and its spontaneous magnetization is the square root, $(1 - h^2)^{1/8}$. At the critical field it decays as $0.645 \, d^{-1/4}$. The lines are these two results for an infinite chain. The chain here is periodic, with 200 sites: at the critical field the points leave the line, by 1% at $d = 32$ and by 12% at $d = 100$.

The examples below use the function `ground` and the imports above.

## ZZ correlations and magnetization

```python
import numpy as np
from freefermions.correlators import magnetization_z, zz


def connected(state):
    m = magnetization_z(state)
    return zz(state) - np.outer(m, m)


connected(critical)[0, 1]  # 0.1351
```

`zz(state)[i, j]` is $\langle \sigma^z_i \sigma^z_j \rangle$. It contains the product of the two magnetizations, which `connected` subtracts.

## Magnetization along x and y

```python
from freefermions.correlators import magnetization_x

H0 = IsingChain(L=200, J=1.0, h=0.5)
magnetization_x(H0)[100]  # 0.0
```

The chain is ordered, and still the result is zero. An ordered chain can point in two opposite directions, and its ground state does not know which one: it has a definite parity, and the average of $\sigma^x_i$ or $\sigma^y_i$ is zero in it. A `RuntimeWarning` says that the chain looks ordered, because a small field on the last site would change this value a lot. Give this field, which chooses the direction:

```python
mx = magnetization_x(H0, edge_hx=0.1)  # ground state, with a field 0.1 along x on the last site
mx[100]  # 0.9647

H1 = IsingChain(L=200, J=1.0, h=0.8)
later = magnetization_x(H0, H=H1, tlist=[0, 2, 4], edge_hx=0.1)  # evolution with H1 alone
later[2, 100]  # 0.6999
```

In a short chain the field cannot be too small: with 16 sites a field of $10^{-5}$ gives 0.58 in the middle, and one of $10^{-2}$ gives 0.965. A field along $y$ is `edge_hy`. `magnetization_y` has the same arguments. Both need the Hamiltonian of an open chain, while `magnetization_z` needs only the state, because the average of $\sigma^z_i$ is not zero.

The value in the middle is $(1 - h^2)^{1/8}$, the spontaneous magnetization of the infinite chain. The [kicked chain](../example/kicked_ising.md) is an example with a periodic drive.

## Start from spins along x

All the spins along $x$ are the ground state of an Ising chain without field, where `edge_hx` chooses the direction:

```python
L = 100
start = IsingChain(L, J=1.0, h=0.0)
H = IsingChain(L, J=1.0, h=0.8)
times = [0, 1, 2]
mx = magnetization_x(start, H=H, tlist=times, edge_hx=1.0)
mx[0, L // 2]  # 1.0
mx[2, L // 2]  # 0.4550
```

With `edge_hx=-1.0` they point in the opposite direction. The value of the field has no effect, only its sign. For spins along $y$ use `XYChain(L, Jx=0.0, Jy=1.0, h=0.0)`, `edge_hy` and `magnetization_y`.

## How correlations spread after a quench

With the function `connected` of the previous example:

```python
from freefermions.dynamics import sesolve


def from_the_middle(t, state):
    return connected(state)[50]


H1 = IsingChain(L=100, J=1.0, h=1.0, pbc=True)
times = np.linspace(0, 10, 101)
result = sesolve(H1, ground(3.0, L=100), times, e_ops=from_the_middle)
C = result.expect[0]  # C[n, j]: sites 50 and j at times[n]
```

The field jumps from 3 to 1. The correlation of two sites at distance $d$ stays small until the time $d/4$, because pairs of excitations leave each point in opposite directions, with a speed of at most 2 for a final field $h \ge 1$. [This study](../example/quench_correlations.md) shows the light cone.

## Correlations at finite temperature

```python
H = IsingChain(L=200, J=1.0, h=1.0, pbc=False)
thermal = GaussianState.thermal(H, beta=5.0)  # beta = 1/T
xx(thermal, 80, 120)  # 0.0246
```

At any temperature above zero the XX correlation decays exponentially with the distance.

## Good to know

- `yy` gives $\langle \sigma^y_i \sigma^y_j \rangle$, with the same arguments as `xx`.
- `xx(state)` without sites returns the matrix of all the pairs. For a ground state of 200 sites it takes about 0.03 s, and the cost grows as $L^4$. `xx(state, i)` is the row of the site $i$, with a cost that grows as $L^3$.
- The average of a single $\sigma^x_i$ is zero in every state of the library, also in the ordered phase. The order appears in `xx` at large distance, and in `magnetization_x`, where a field on the last site chooses the direction.

## More

[Derivation of the formulas](../theory/correlations.md), and [all the functions](../api/correlations.md).
