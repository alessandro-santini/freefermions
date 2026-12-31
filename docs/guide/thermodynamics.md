---
description: Free energy, energy, entropy and specific heat of a spin chain at any temperature, open or periodic, and its thermal state.
---

# Thermodynamics

You can compute the free energy, the energy, the entropy and the specific heat of a chain at any temperature, and use its thermal state as any other state.

## Specific heat against temperature

The functions take the Hamiltonian and `beta`, which is $1/T$:

```python
import numpy as np
from freefermions import GaussianState, IsingChain
from freefermions.thermodynamics import specific_heat

critical = IsingChain(L=200, J=1.0, h=1.0, pbc=False)
gapped = IsingChain(L=200, J=1.0, h=2.0, pbc=False)

T = np.linspace(0.02, 1.5, 38)
C_critical = [specific_heat(critical, beta) for beta in 1 / T]
C_gapped = [specific_heat(gapped, beta) for beta in 1 / T]
```

![Specific heat per site of an Ising chain against temperature, at the critical field and in the gapped phase](../images/guide/thermodynamics-light.svg#only-light)
![Specific heat per site of an Ising chain against temperature, at the critical field and in the gapped phase](../images/guide/thermodynamics-dark.svg#only-dark)

At low temperature the specific heat grows as $\pi T / 12$ at the critical field $h = 1$, the dotted line, and is exponentially small with a gap. The black lines are the infinite chain.

The examples below use `critical` and the imports above.

## Start from a thermal state

```python
from freefermions.correlators import magnetization_z

thermal = GaussianState.thermal(critical, beta=2.0)
magnetization_z(thermal)[100]  # 0.6191
```

`magnetization_z` is $\langle \sigma^z_i \rangle$, without a factor 1/2.

A thermal state is a `GaussianState`: you can pass it to the correlations, to the entropies and to the solvers. `beta=np.inf` is zero temperature.

## Free energy, energy and entropy

```python
from freefermions.thermodynamics import entropy, free_energy, internal_energy

free_energy(critical, 2.0)  # -260.9896
internal_energy(critical, 2.0) - entropy(critical, 2.0) / 2.0  # -260.9896
```

The two lines are equal, $F = E - TS$.

## When the parity of a periodic chain matters

```python
H = IsingChain(L=100, J=1.0, h=0.5, pbc=True)
specific_heat(H, 5.0)  # 0.005161
specific_heat(H.even, 5.0)  # 0.029361
```

With `pbc=True` the fermions have one Hamiltonian for the states of even parity and another for the odd ones. All the functions of this page count each state with its own Hamiltonian, and give the exact result for the spins. The second number uses one Hamiltonian for all the states.

For $h < 1$ the difference is large at low temperature, where the excitations of the periodic chain come in pairs. At `beta=2.0` it is about 1%: [this study](../example/thermal_ring.md#specific-heat) shows it against `beta`. For $h > 1$ and a long chain the two results coincide.

## Good to know

- `specific_heat` is per site. The free energy, the energy and the entropy are those of the whole chain.
- The Boltzmann constant [is 1](conventions.md): the temperature is in the units of the couplings.
- **Which thermal state.** `GaussianState.thermal(H, beta)` is exact for any `FermionicHamiltonian`: an open chain, or your own A and B, also if they connect the first and the last site. A periodic spin chain needs `GaussianSum.thermal(H, beta)`, because its fermions have a different Hamiltonian for each parity. `GaussianState.thermal(H.even, beta)` is an approximation, which uses one of the two for all the states. `GaussianSum` has the correlations and the magnetization, but the entropies and the solvers do not accept it.

## More

[Derivation of the formulas](../theory/thermodynamics.md), and [all the functions](../api/thermodynamics.md).
