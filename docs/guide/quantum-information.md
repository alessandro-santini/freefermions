---
description: The entropies of any block of sites and the mutual information of two blocks, for spin chains of hundreds of sites.
---

# Entropies

You can compute the entropy of any block of sites, for chains of hundreds of sites.

## Entropy against the size of the block

`entropy_profile` returns the entropy of the first $\ell$ sites, for every $\ell$ from 1 to $L-1$:

```python
from freefermions import GaussianState, IsingChain
from freefermions.quantum_info import entropy_profile


def ground(h, L=200):
    H = IsingChain(L=L, J=1.0, h=h, pbc=False)
    return GaussianState.ground(H, parity=0)


S_critical = entropy_profile(ground(1.0))
S_gapped = entropy_profile(ground(1.5))
```

![Entropy of the first sites of an Ising chain, at the critical field and in the gapped phase](../images/guide/quantum-information-light.svg#only-light)
![Entropy of the first sites of an Ising chain, at the critical field and in the gapped phase](../images/guide/quantum-information-dark.svg#only-dark)

With a gap the entropy does not depend on the size of the block. At the critical field $h = 1$ it follows the line $\frac{c}{6} \ln \left[ \frac{2L}{\pi} \sin \frac{\pi \ell}{L} \right] + \text{const}$, with central charge $c = 1/2$.

The examples below use the function `ground` and the imports above.

## Entropy of a block in the middle

```python
from freefermions.quantum_info import entropy_vn

block = ground(1.0).ptrace(range(80, 120))
entropy_vn(block)  # 1.0803
```

`ptrace` keeps the sites you list and traces out the others, as in QuTiP. Sites are numbered from 0.

## Rényi entropies and entanglement spectrum

```python
from freefermions.quantum_info import entanglement_spectrum, entropy_renyi

entropy_renyi(block, 2)  # 0.8106
z = entanglement_spectrum(block)
z[0]  # 0.8551
z[1]  # 2.0537
```

The Rényi entropy of order 2 is minus the logarithm of the purity of the block. Order 1 is `entropy_vn`.

The state of the block is a product of independent modes. The mode with the energy $z_q$ is full with probability $1 / (1 + e^{z_q})$, so that the modes with small energies carry the entropy: here the first two give 0.96 of the 1.08. A mode with $z_q$ above 30.6 cannot be told from an empty one in double precision, and its value is `inf`.

## Two separate blocks of spins

If the sites are not neighbors, the reduced state of the fermions is not that of the spins. `entropy_renyi_spin` gives the Rényi entropy of order 2 of the spins, from the state of the whole chain:

```python
from freefermions.quantum_info import entropy_renyi_spin

A, B = [*range(80, 100)], [*range(110, 130)]
S_A, S_B, S_AB = (entropy_renyi_spin(ground(1.0), sites) for sites in (A, B, A + B))
S_A + S_B - S_AB  # 0.2615
```

This difference is zero for two independent blocks. For the fermions it is 0.0773. [The formula](../theory/quantum-information.md#renyi-entropy-of-separate-blocks-of-spins) has four determinants for two blocks. For other orders, and for the von Neumann entropy, the library has only the entropies of the fermions.

## Entropy after a quench

```python
import numpy as np
from freefermions.dynamics import sesolve


def entropy(t, state):
    return entropy_vn(state.ptrace(range(20)))


H1 = IsingChain(L=100, J=1.0, h=1.0, pbc=False)
result = sesolve(H1, ground(3.0, L=100), np.linspace(0, 20, 41), e_ops=entropy)
S = result.expect[0]  # one value for each time
```

The field jumps from 3 to 1 at $t = 0$. The entropy of the block grows linearly, and then stays close to a constant proportional to its length. [This study](../example/entropy_quench.md) shows it for three blocks.

## Mutual information in a thermal state

```python
from freefermions.quantum_info import entropy_mutual

H = IsingChain(L=200, J=1.0, h=1.0, pbc=False)
thermal = GaussianState.thermal(H, beta=5.0)  # beta = 1/T
entropy_mutual(thermal, range(100), range(100, 200))  # 0.5543
```

In a mixed state `entropy_vn` of a block also counts its thermal entropy. The mutual information $S_A + S_B - S_{AB}$ keeps only what the two blocks share.

## Good to know

- Entropies use the [natural logarithm](conventions.md). Pass `base=2` to `entropy_vn` or `entropy_mutual` for bits.
- The entropy of a block measures entanglement only if the whole chain is in a pure state.
- If the sites you keep are not neighbors, `ptrace` gives a warning: the entropy is that of the fermions, which is in general different from that of the spins. For the order 2 use [`entropy_renyi_spin`](#two-separate-blocks-of-spins).

## More

[Derivation of the formulas](../theory/quantum-information.md), and [all the functions](../api/quantum-information.md).
