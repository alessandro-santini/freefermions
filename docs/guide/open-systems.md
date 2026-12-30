# Open systems

You can follow a chain that exchanges fermions with its environment, find its steady state, average over quantum trajectories when spins decay or lose their phase, and measure the sites.

## Loss and gain on every site

`mesolve` solves the Lindblad equation, with the jump operators in `c_ops`. `e_ops` is what it computes at each time: a function `f(t, state)`, a Hamiltonian, whose average is computed, or a list of these:

```python
import numpy as np
from freefermions import GaussianState, XYHamiltonian
from freefermions.dynamics import fermion_gain, fermion_loss, mesolve


def density(t, state):
    return np.diag(state.G).real


L = 50
H = XYHamiltonian(L=L, Jx=1.0, Jy=1.0, hz=0.0, pbc=False)
full = GaussianState.from_correlations(np.eye(L), np.zeros((L, L)))
c_ops = fermion_loss([0.3] * L) + fermion_gain([0.1] * L)
result = mesolve(H, full, np.linspace(0, 15, 61), c_ops, e_ops=density)
n = result.expect[0]  # n[k, i]: site i at the time k
```

![Density of a chain with loss and gain of fermions against time](../images/guide/open-systems-light.svg#only-light)
![Density of a chain with loss and gain of fermions against time](../images/guide/open-systems-dark.svg#only-dark)

All the sites are full at $t = 0$. The density relaxes to gain / (loss + gain) = 1/4, with a rate that is the sum of the two. The line is this exponential. Rates are in the units of the couplings, and times in their inverse.

The examples below use the names above.

## Steady state and current between two ends

```python
from freefermions.dynamics import steadystate

ends = np.eye(L)[[0, -1]]
state = steadystate(H, fermion_gain(ends[0]) + fermion_loss(ends[1]))
-4 * state.G[24, 25].imag  # 0.4706
```

Fermions enter at the first site and leave at the last one, with rate 1. The number is the current from site 24 to 25: the hopping is 2, and the current is minus twice the hopping times the imaginary part of $G$. It is the same on every bond and for every length of the chain.

## Spin decay in the bulk

```python
from freefermions.dynamics import mcsolve, spin_decay

result = mcsolve(H, full, [0, 4], spin_decay(25, 1.0), e_ops=density, ntraj=200, seeds=0)
result.expect[0][-1].sum()  # 47.06
result.standard_error[0][-1, 25]  # 0.023
```

A decay takes one spin from down to up. `mesolve` accepts it only at the two ends of the chain, `mcsolve` on every site. It returns averages over `ntraj` trajectories and their statistical errors.

## Dephasing

```python
from freefermions.dynamics import dephasing, mcsolve

wall = GaussianState.from_correlations(np.diag(np.arange(L) < 25), np.zeros((L, L)))
c_ops = [dephasing(j, 1.0) for j in range(L)]
result = mcsolve(H, wall, [0, 4], c_ops, e_ops=density, ntraj=100, seeds=0)
result.expect[0][-1, 25:].sum()  # 2.82
```

The left half of the chain is full and the right half is empty. In the time 4 about three fermions cross the middle, and without dephasing five.

## Measure the sites during the evolution

```python
from freefermions.measurement import measure_occupation

rng = np.random.default_rng(0)
state = wall
for step in range(40):
    state = state.evolve(H, 0.1)
    for j in range(L):
        outcome, state = measure_occupation(state, j, rng=rng, strength=0.3)
```

With `strength=1`, the default, the site is left empty or full. A smaller strength changes the state less.

## Continuous monitoring

```python
from freefermions.dynamics import ssesolve
from freefermions.quantum_info import entropy_vn


def entropy(t, state):
    return entropy_vn(state.ptrace(range(25)))


neel = GaussianState.from_correlations(np.diag(np.arange(L) % 2), np.zeros((L, L)))
c_ops = [dephasing(j, 2.0) for j in range(L)]
monitored = ssesolve(H, neel, [0, 4], c_ops, e_ops=entropy, ntraj=100, seeds=0)
jumps = mcsolve(H, neel, [0, 4], c_ops, e_ops=entropy, ntraj=100, seeds=0)
monitored.expect[0][-1]  # 0.98
jumps.expect[0][-1]  # 1.23
```

The statistical errors are 0.04. The average density is the same. The entropy of the trajectories depends on how you observe the chain: continuously in `ssesolve`, with rare jumps in `mcsolve`.

## Good to know

- The loss of a fermion is the decay of a spin only at the two ends of an open chain.
- `mcsolve` and `ssesolve` return no average state, because it is not Gaussian. Ask in `e_ops` for all you need.
- For a chain of spins use open boundaries: with loss, gain or decay a ring changes parity at each jump.

## More

Derivations: [Lindblad equation](../theory/open-systems.md), [quantum trajectories](../theory/quantum-trajectories.md), [measurements](../theory/measurements.md). [All the functions](../api/open-systems.md).
