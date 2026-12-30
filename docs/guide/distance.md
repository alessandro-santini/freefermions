# Distance between states

You can compare two states, pure or mixed, with their fidelity or with their relative entropy.

## Fidelity of two ground states

The fidelity is 1 for equal states and 0 for orthogonal ones. For pure states it is $|\langle \psi_1 | \psi_2 \rangle|$. Here the two states are the ground states at the fields $h - 0.025$ and $h + 0.025$:

```python
import numpy as np
from freefermions import GaussianState, IsingChain
from freefermions.quantum_info import fidelity


def ground(h, L=200):
    H = IsingChain(L=L, J=1.0, h=h, pbc=False)
    return GaussianState.ground(H, parity=0)


fields = np.linspace(0.7, 1.3, 31)
f = {
    L: [fidelity(ground(h - 0.025, L), ground(h + 0.025, L)) for h in fields]
    for L in (50, 100, 200)
}
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

plt.axvline(1, color="black", linewidth=1, linestyle="--")
for L, color, marker in ((50, "olive", "o"), (100, "purple", "s"), (200, "rust", "^")):
    plt.plot(fields, f[L], marker, color=COLORS[color], label=f"$L = {L}$")
plt.xlabel("field, $h$")
plt.ylabel("fidelity")
plt.ylim(0.4, 1.02)
plt.legend(frameon=False, loc="lower left")
plt.show()
```

</details>

![Fidelity of the ground states at two nearby fields against the field, for three lengths. It is close to 1 far from the critical field, and has a minimum near it, deeper for a longer chain](../images/guide/distance-1-light.svg#only-light)
![Fidelity of the ground states at two nearby fields against the field, for three lengths. It is close to 1 far from the critical field, and has a minimum near it, deeper for a longer chain](../images/guide/distance-1-dark.svg#only-dark)

The ground state changes most quickly near the critical field, the dashed line. The minimum is at $h = 0.96$ for 50 sites, and closer to 1 for longer chains. It also becomes deeper: the same change of the field is easier to see in a longer chain.

Two ground states of opposite parity are always orthogonal. For $h < 1$ the chain has two ground states of nearly the same energy, one for each parity. This is why `ground` asks for the same `parity` at every field.

## Two temperatures

```python
from freefermions.quantum_info import entropy_relative

H = IsingChain(L=200, J=1.0, h=1.0, pbc=False)
warm, cold = (GaussianState.thermal(H, beta) for beta in (1.0, 2.0))
fidelity(warm, cold)  # 0.0672
entropy_relative(warm, cold)  # 16.0559
entropy_relative(cold, warm)  # 8.0030
```

The relative entropy $\mathrm{Tr} \, \rho_1 (\ln \rho_1 - \ln \rho_2)$ is 0 for equal states and positive for the others. Unlike the fidelity, it is not symmetric.

## Two blocks

```python
block1, block2 = (ground(h).ptrace(range(50)) for h in (1.0, 1.1))
fidelity(block1, block2)  # 0.8551
```

For blocks of a ground state use the fidelity. The relative entropy is infinite if the second state is pure and the first is another state. With a second block of more than about 5 sites it can be infinite only because of double precision, where the exact value is small. A `RuntimeWarning` then gives a lower bound.

## Good to know

- Some authors call fidelity the square of this quantity. The convention here is that of QuTiP.
- For two pure states the square is also `state1.overlap(state2)`.

## More

Derivation of the [fidelity](../theory/quantum-information.md#fidelity) and of the [relative entropy](../theory/quantum-information.md#relative-entropy), and [all the functions](../api/quantum-information.md).
