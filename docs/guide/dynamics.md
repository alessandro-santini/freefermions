# Dynamics

You can follow a state after a sudden change of the Hamiltonian, during a slow ramp, or under a periodic drive.

## Sudden quench

`sesolve` evolves a state. `e_ops` is what it computes at each time: a function `f(t, state)`, a Hamiltonian, whose average is computed, or a list of these:

```python
import numpy as np
from freefermions import GaussianState, IsingChain
from freefermions.correlators import magnetization_z
from freefermions.dynamics import sesolve

H0 = IsingChain(L=100, J=1.0, h=2.0, pbc=False)
H1 = IsingChain(L=100, J=1.0, h=0.2, pbc=False)
state0 = GaussianState.ground(H0)

times = np.linspace(0, 15, 151)
result = sesolve(H1, state0, times, e_ops=lambda t, state: magnetization_z(state)[50])
mz = result.expect[0]
```

![Magnetization in the middle of an Ising chain after a quench of the field from 2 to 0.2](../images/guide/dynamics-light.svg#only-light)
![Magnetization in the middle of an Ising chain after a quench of the field from 2 to 0.2](../images/guide/dynamics-dark.svg#only-dark)

The field jumps from 2 to 0.2 at $t = 0$. The magnetization in the middle oscillates and tends to 0.476, the dotted line. In the ground state of $H_1$ it is 0.101. The black line is the infinite chain.

For a single time, `state0.evolve(H1, t)` returns the state. The energy of a state is `expect(H1, state)`, with `expect` from `freefermions`.

The examples below use the imports and `state0`.

## Anneal across the critical point

```python
bonds = IsingChain(L=100, J=1.0, h=0.0, pbc=False)
field = IsingChain(L=100, J=0.0, h=1.0, pbc=False)
tau = 5
ramp = [bonds, [field, lambda t: 2 - t / tau]]

result = sesolve(ramp, state0, [0, 2 * tau], e_ops=bonds)
defects = (1 + result.expect[0][-1] / 99) / 2  # 99 bonds
defects  # 0.0472
```

A Hamiltonian that depends on time is a list of terms. A term is a Hamiltonian, or a pair of a Hamiltonian and the function of time that multiplies it. Here the field goes from 2 to 0, and `defects` is the fraction of bonds with opposite spins along $x$.

What counts is the slope of the field at the critical point, here $1/\tau$: a smaller slope leaves fewer defects. In an infinite chain their density is $1 / (2 \pi \sqrt{2 \tau})$ for large $\tau$. With 100 sites it is lower, by 6% here and by more for slower ramps. [This study](../example/annealing.md) shows it against $\tau$.

## Periodic drive

With `bonds` and `field` of the previous example:

```python
from freefermions import Floquet

drive = [bonds, [field, lambda t: 2 + np.cos(4 * t)]]
floquet = Floquet(drive, T=np.pi / 2)
later = floquet.evolve(state0, 100)
magnetization_z(later)[50]  # 0.5205
```

`evolve` takes the number of periods, and its cost does not depend on it. `floquet.quasienergies` holds the energies of the excitations, between 0 and $\pi / T$.

## Good to know

- $\hbar = 1$, as in the [conventions](conventions.md): the time is in units of the inverse of the couplings.
- If the Hamiltonian jumps at some time, put this time in the list of times of `sesolve`, or in the argument `jumps` of `Floquet`. `jumps` holds only times inside the period, without its two ends.
- With `e_ops` the states are not stored. Pass `options={"store_final_state": True}` for `result.final_state`.

## More

After a quench: the [entropy](quantum-information.md#entropy-after-a-quench) and the [correlations](correlations.md#how-correlations-spread-after-a-quench). Derivations: [time evolution](../theory/time-evolution.md), [periodic drives](../theory/periodic-drives.md). [All the functions](../api/dynamics.md).
