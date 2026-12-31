---
description: Compute the entanglement Hamiltonian of a block of a spin chain from its reduced state, and look at its couplings.
---

# Entanglement Hamiltonian

The reduced state of a block is $\rho = e^{-H_E} / Z$, and you can compute $H_E$ and look at its couplings.

## Half of a critical chain

`entanglement_hamiltonian` returns $H_E$ as a [`FermionicHamiltonian`][freefermions.FermionicHamiltonian]:

```python
from freefermions import GaussianState, IsingChain
from freefermions.quantum_info import entanglement_hamiltonian

H = IsingChain(L=200, J=1.0, h=1.0, pbc=False)
half = GaussianState.ground(H).ptrace(range(100))
H_E = entanglement_hamiltonian(half)  # with a warning, see below
field = H_E.A.diagonal().real[::-1]  # on each site, starting from the cut
coupling = -(H_E.A + H_E.B).diagonal(1).real[::-1]  # between two neighbors
field[0]  # 1.571
coupling[0]  # 3.141
```

![Field and coupling of the entanglement Hamiltonian of half a critical Ising chain, against the distance from the cut. In the ground state they grow along a line up to the distance 2, and then leave it. At a finite temperature they grow more slowly](../images/guide/entanglement-hamiltonian-light.svg#only-light)
![Field and coupling of the entanglement Hamiltonian of half a critical Ising chain, against the distance from the cut. In the ground state they grow along a line up to the distance 2, and then leave it. At a finite temperature they grow more slowly](../images/guide/entanglement-hamiltonian-dark.svg#only-dark)

In the ground state $H_E$ is the Hamiltonian of the chain with couplings that grow linearly from the cut, as $2 \pi r / v$: this is the theorem of [Bisognano and Wichmann](../theory/quantum-information.md#a-critical-chain-cut-in-two), and $v = 2$ is the velocity of the excitations for $J = h = 1$. The distance $r$ is half-integer for the field and integer for the coupling of two sites. The finite length of the chain changes the line by only 0.1% at $r = 5$.

The squares are a thermal state, the next example.

## At a finite temperature

```python
thermal = GaussianState.thermal(H, beta=5.0)  # beta = 1/T
H_E = entanglement_hamiltonian(thermal.ptrace(range(100)))
H_E.A[99, 99].real  # 1.3628
H_E.A[50, 50].real  # 5.0000
```

From the cut the couplings start along the same line. Far from it $H_E = \beta H$, and the field is $\beta h = 5$. The dashed line is the result of [field theory](../theory/quantum-information.md#a-critical-chain-cut-in-two), $\beta \, (1 - e^{-\pi r / \beta})$, and the couplings of the chain are above it by up to about 6%.

## Where the couplings can be trusted

- **Ground state.** Only near the cut: here the first two sites, and the coupling to the third, are right within 1%. The open points are wrong. The modes far from the cut are pure within the rounding errors, and their energies are cut at a finite value. A `RuntimeWarning` tells how many they are.
- **Thermal state.** Everywhere at $\beta = 5$, within $10^{-7}$. At $\beta = 10$ some modes are already pure within the rounding errors, and there is the warning.
- **Any other state.** An error of $10^{-16}$ on the state becomes about $10^{-16} e^{z}$ on the couplings, where $z$ is the largest value of [`entanglement_spectrum`](quantum-information.md#renyi-entropies-and-entanglement-spectrum). It is $10^{-8}$ for $z = 20$, and $10^{-3}$ for $z = 30$.

The state itself stays right: `GaussianState.thermal(H_E, 1)` gives it back within $10^{-13}$, also where the couplings are wrong.

## More

[Derivation of the formulas](../theory/quantum-information.md#entanglement-hamiltonian), with the [errors of the couplings](../theory/quantum-information.md#precision-of-the-couplings), and [all the functions](../api/quantum-information.md).
