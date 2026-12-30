# Models and states

You can build a spin chain that maps to free fermions, get the energies of its excitations, and take its ground state.

## Excitation energies against the field

`IsingChain` is the chain $H = -J \sum_i \sigma^x_i \sigma^x_{i+1} - h \sum_i \sigma^z_i$. `XYChain` has two couplings, $H = -\sum_i \left( J_x \, \sigma^x_i \sigma^x_{i+1} + J_y \, \sigma^y_i \sigma^y_{i+1} \right) - h \sum_i \sigma^z_i$. We take the first:

```python
import numpy as np
from freefermions import GaussianState, IsingChain


def ising(h, L=100):
    return IsingChain(L=L, J=1.0, h=h, pbc=False)


fields = np.linspace(0, 2, 41)
lowest = np.array([ising(h).excitation_energies[:2] for h in fields])
```

![The two lowest excitation energies of an open Ising chain against the field](../images/guide/models-and-states-light.svg#only-light)
![The two lowest excitation energies of an open Ising chain against the field](../images/guide/models-and-states-dark.svg#only-dark)

`excitation_energies` holds the energy of one excitation of each mode, in ascending order. The line is the gap of a long chain, $2 |1 - h|$. For $h < 1$ an open chain also has an excitation at its two ends that costs almost nothing.

The examples below use the function `ising` and the imports above.

## Ground state of a chain

```python
from freefermions import expect

H = ising(1.0)
state = GaussianState.ground(H)
expect(H, state)  # -126.9619
np.diag(state.G).real  # density of fermions on each site
```

`expect` gives the average of any quadratic Hamiltonian, here the energy.

## Ground state of a periodic chain

```python
from freefermions import XYChain

H = XYChain(L=100, Jx=1.0, Jy=1.0, h=0.3, pbc=True)
state = GaussianState.ground(H)
expect(H, state)  # -128.7771
H.ground_state_energy()  # -128.7771
E_even, E_odd = H.sector_energies()
```

With `pbc=True` the last site is connected to the first. The chain returns a `PeriodicSpinChain`, which holds the Hamiltonians of the two parities. A spin chain needs the two also [with your own couplings](#periodic-spin-chain-with-your-own-couplings). A model written with fermions that hop on a closed chain, and not with spins, has only one Hamiltonian: write its A and B and use `FermionicHamiltonian`.

`H.even` and `H.odd` are the Hamiltonians for an even and for an odd number of fermions, and `sector_energies` gives the lowest energy of each. A sector, one of these two, acts only on the states of its parity: `GaussianState.ground(H.odd)` is the lowest state with an odd number of fermions, and `state.evolve(H.odd, t)` raises an error if the number is even. You rarely need them, because `H` takes the right one by itself. The ground state is the lower of the two, here with an odd number, and `state.parity_expectation` is $-1$.

You can pass `H` also to the functions of the [thermodynamics](thermodynamics.md), to `GaussianSum.thermal(H, beta)`, to `state.evolve`, `sesolve` and `Floquet`: a state evolves with the Hamiltonian of its parity. If the Hamiltonian depends on time build all its terms with `pbc=True`, also the field: periodic chains, sectors and open chains together raise an error. With loss or gain of fermions the parity changes, and there is an error.

## Write your own Hamiltonian

This is a chain of fermions that hop in a potential $V_i$, $H = -\sum_i ( c^\dagger_i c_{i+1} + c^\dagger_{i+1} c_i ) + \sum_i V_i \, c^\dagger_i c_i$ up to a constant:

```python
from freefermions import FermionicHamiltonian

L = 100
V = 3 * np.cos(2 * np.pi * 0.618 * np.arange(L))
hopping = -np.eye(L, k=1) - np.eye(L, k=-1)
H = FermionicHamiltonian((hopping + np.diag(V)) / 2)
```

The matrix holds half of each coefficient, because the library writes $c^\dagger_i c_j - c_j c^\dagger_i$. A second matrix, which is zero if you do not give it, holds the pairing terms $c^\dagger_i c^\dagger_j$.

## Periodic spin chain with your own couplings

Each term of the spin chain gives these elements of A and B, to multiply by its coupling and add:

| Term of $H$ | `A[i, i+1]` | `B[i, i+1]` |
|---|---|---|
| $\sigma^x_i \sigma^x_{i+1}$ | `1/2` | `1/2` |
| $\sigma^y_i \sigma^y_{i+1}$ | `1/2` | `-1/2` |
| $\sigma^x_i \sigma^y_{i+1}$ | `-1j/2` | `1j/2` |
| $\sigma^y_i \sigma^x_{i+1}$ | `1j/2` | `1j/2` |
| $\sigma^z_i$ | `-1`, on the diagonal | `0` |

The other half of a coupling is in `A[i+1, i]`, the complex conjugate, and in `B[i+1, i]`, with the opposite sign. For example, B is zero in $H = D \sum_i ( \sigma^x_i \sigma^y_{i+1} - \sigma^y_i \sigma^x_{i+1} ) - h \sum_i \sigma^z_i$:

```python
from freefermions import PeriodicSpinChain

L = 10
D, h = 0.5, 0.3


def sector(sign):  # of the bond between the last site and the first
    A = np.diag(np.full(L - 1, -1j * D), k=1)
    A[-1, 0] = sign * -1j * D
    return FermionicHamiltonian(A + A.conj().T + h * np.eye(L))


H = PeriodicSpinChain(even=sector(-1), odd=sector(1))
H.ground_state_energy()  # -6.4541
```

The bond that closes the chain has the elements of the table, in `A[-1, 0]` and `B[-1, 0]`, times $-1$ for an even number of fermions and $+1$ for an odd one ([proof](../theory/models.md#boundary-bond)).

## Start from a product state

```python
occupied = np.arange(100) % 2
neel = GaussianState.from_correlations(np.diag(occupied))
```

The spins are up and down in turn along $z$. The matrix is $G_{ij} = \langle c^\dagger_j c_i \rangle$, with the occupations on its diagonal. A second one, $F_{ij} = \langle c_j c_i \rangle$, is zero if you do not give it.

## Fill chosen momenta

```python
L = 100
k = 2 * np.pi * np.array([1, 2, 3]) / L
waves = np.exp(1j * np.outer(np.arange(L), k)) / np.sqrt(L)
state = GaussianState.from_correlations(waves @ waves.conj().T)
```

These are three fermions on a closed chain, one for each momentum in `k`. Each column of `waves` is $e^{ikj} / \sqrt{L}$ on the sites $j$. In a periodic spin chain these momenta are for an odd number of fermions. For an even number take [the other ones](conventions.md), $k = (2n + 1) \pi / L$.

## Good to know

- A spin down along $z$ is a fermion: $\sigma^z_i = 1 - 2 c^\dagger_i c_i$.
- Couplings $\sigma^z_i \sigma^z_{i+1}$, as in the XXZ chain, or a field along $x$ on every site, are not quadratic in the fermions. The library does not have them.
- Sites are numbered from 0. The couplings and the field can be arrays of `L` values: `J[i]` and `Jx[i]` couple the sites `i` and `i+1`.
- The chains are open unless you pass `pbc=True`. Do not forget it in the second chain of a quench: a state of a periodic chain can also evolve with an open one, and there is no error.
- `LongRangeKitaevChain` has couplings that fall as a power of the distance. For a large exponent `alpha` it is the Ising chain, with `pbc=True` from three sites on. All its arguments after `L` are given by name.

## More

Derivations: [Hamiltonians](../theory/hamiltonians.md), [models and parity](../theory/models.md), [Gaussian states](../theory/gaussian-states.md). [All the functions](../api/models-and-states.md), with the long-range Kitaev chain. Signs and units: [conventions](conventions.md).
