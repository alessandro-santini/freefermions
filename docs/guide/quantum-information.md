# Quantum information

You can compute the entropy of any block of sites, and compare two states, for chains of hundreds of sites.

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

state = ground(1.0)
entropy_vn(state.ptrace(range(80, 120)))  # 1.0803
```

`ptrace` keeps the sites you list and traces out the others, as in QuTiP. Sites are numbered from 0.

## Entropy after a quench

```python
import numpy as np
from freefermions.dynamics import sesolve
from freefermions.quantum_info import entropy_vn


def entropy(t, state):
    return entropy_vn(state.ptrace(range(20)))


H1 = IsingChain(L=100, J=1.0, h=1.0, pbc=False)
result = sesolve(H1, ground(3.0, L=100), np.linspace(0, 20, 41), e_ops=entropy)
S = result.expect[0]  # one value for each time
```

The field jumps from 3 to 1 at $t = 0$. The entropy of the block grows linearly, and then stays close to a constant proportional to its length. [This study](../example/entropy_quench.md) shows it for three blocks.

## Distance between two states

```python
from freefermions.quantum_info import fidelity

fidelity(ground(1.0), ground(1.1))  # 0.5218
```

The fidelity is 1 for equal states and 0 for orthogonal ones. For pure states it is $|\langle \psi_1 | \psi_2 \rangle|$. It takes mixed states too, for example two temperatures.

Two ground states of opposite parity are always orthogonal. This is why `ground` asks for the same `parity` at every field.

The relative entropy also compares two states, and is not symmetric:

```python
from freefermions.quantum_info import entropy_relative

warm, cold = (
    GaussianState.thermal(IsingChain(L=200, J=1.0, h=1.0, pbc=False), beta) for beta in (1.0, 2.0)
)
entropy_relative(warm, cold)  # 16.0559
entropy_relative(cold, warm)  # 8.0030
```

It is infinite if the second state is pure and the first is another state. With a block of more than about 5 sites of a ground state as second state it can be infinite only because of double precision, where the exact value is small: a `RuntimeWarning` gives a lower bound. Use `fidelity` for such blocks.

## Mutual information in a thermal state

```python
from freefermions.quantum_info import entropy_mutual

H = IsingChain(L=200, J=1.0, h=1.0, pbc=False)
thermal = GaussianState.thermal(H, beta=5.0)  # beta = 1/T
entropy_mutual(thermal, range(100), range(100, 200))  # 0.5543
```

In a mixed state `entropy_vn` of a block also counts its thermal entropy. The mutual information $S_A + S_B - S_{AB}$ keeps only what the two blocks share.

## Entanglement Hamiltonian of half a chain

The reduced state of a block is $\rho = e^{-H_E} / Z$. `entanglement_hamiltonian` returns $H_E$, a [`FermionicHamiltonian`][freefermions.FermionicHamiltonian], so that you can look at its couplings:

```python
from freefermions.quantum_info import entanglement_hamiltonian

half = ground(1.0).ptrace(range(100))
H_E = entanglement_hamiltonian(half)  # with a warning, see below
field = H_E.A.diagonal().real[::-1]  # on each site, starting from the cut
coupling = -(H_E.A + H_E.B).diagonal(1).real[::-1]  # between two neighbors
field[0]  # 1.571
coupling[0]  # 3.141
```

![Field and coupling of the entanglement Hamiltonian of half a critical Ising chain, against the distance from the cut](../images/guide/entanglement-hamiltonian-light.svg#only-light)
![Field and coupling of the entanglement Hamiltonian of half a critical Ising chain, against the distance from the cut](../images/guide/entanglement-hamiltonian-dark.svg#only-dark)

$H_E$ is the Hamiltonian of the chain with couplings that grow linearly from the cut, as $2 \pi r / v$: this is the theorem of [Bisognano and Wichmann](../theory/quantum-information.md#a-critical-chain-cut-in-two), and $v = 2$ is the velocity of the excitations for $J = h = 1$. The distance $r$ is half-integer for the field and integer for the coupling of two sites. The points follow the line up to $r = 2$, and there double precision ends. The open points are wrong: the modes far from the cut are pure within the rounding errors, their energies are cut at a finite value, and a `RuntimeWarning` tells how many they are. The finite length of the chain changes the line by only 0.1 % at $r = 5$.

A thermal state has no pure modes at $\beta = 5$, and all its points are reliable. Near the cut they follow the same line, and far from it $H_E = \beta H$.

## Magic of a state

```python
from freefermions.quantum_info import stabilizer_entropy

S, error = stabilizer_entropy(ground(1.0), shots=1000, rng=0)
S  # 77.6
error  # 0.2
```

The stabilizer entropy is zero for the states that Clifford gates can prepare, and positive for the other pure states. The entropies of independent parts add. It is an average over random products of Pauli matrices, `shots` of them, and comes with its statistical error. Here it is largest at the critical field: it is 25.4 for $h = 0.5$ and 40.1 for $h = 1.5$.

## Good to know

- Entropies use the [natural logarithm](conventions.md). Pass `base=2` to `entropy_vn` or `entropy_mutual` for bits.
- The entropy of a block measures entanglement only if the whole chain is in a pure state.
- `stabilizer_entropy` with `alpha=2` needs many more samples than `alpha=1` for long chains, and warns if they are not enough. For a mixed state it is not a measure of magic.
- If the sites you keep are not neighbors, `ptrace` gives a warning: the entropy is that of the fermions, which is in general different from that of the spins.

## More

[Derivation of the formulas](../theory/quantum-information.md), and [all the functions](../api/quantum-information.md), with the Rényi entropies and the entanglement spectrum.
