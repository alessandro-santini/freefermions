---
description: The stabilizer entropy of a spin chain, which measures its magic, for chains of hundreds of sites.
---

# Magic

You can compute the stabilizer entropy of a state, which measures its magic, for chains of hundreds of sites.

The Clifford gates turn every product of Pauli matrices into another one, and the states that they prepare from a product state along $z$ are easy to simulate on a classical computer, also when they are entangled. Magic tells how far a pure state is from these: the stabilizer entropy is zero for them, and positive for all the others.

## Magic of a ground state against the field

`stabilizer_entropy` averages over random products of Pauli matrices, `shots` of them, and returns the entropy and its statistical error:

```python
import numpy as np
from freefermions import GaussianState, IsingChain
from freefermions.quantum_info import stabilizer_entropy


def ground(h, L=100):
    H = IsingChain(L=L, J=1.0, h=h, pbc=False)
    return GaussianState.ground(H, parity=0)


rng = np.random.default_rng(0)
fields = np.linspace(0, 2, 21)
results = [stabilizer_entropy(ground(h), shots=50, rng=rng) for h in fields]
S, error = np.array(results).T / 100  # per site
```

<details class="plot-code" markdown="1">
<summary>Code of the plot</summary>

```python
import matplotlib.pyplot as plt
from freefermions.visualization import COLORS

plt.axvline(1, color="black", linewidth=1, linestyle="--")
plt.errorbar(fields, S, error, fmt="o", color=COLORS["olive"])
plt.xlabel("field, $h$")
plt.ylabel("stabilizer entropy per site")
plt.ylim(0, 0.42)
plt.show()
```

</details>

![Stabilizer entropy per site of the ground state of an Ising chain against the field, with error bars. It is zero without a field, largest near the critical field, and decreases slowly above it](../images/guide/magic-1-light.svg#only-light)
![Stabilizer entropy per site of the ground state of an Ising chain against the field, with error bars. It is zero without a field, largest near the critical field, and decreases slowly above it](../images/guide/magic-1-dark.svg#only-dark)

The entropy is largest near the critical field, the dashed line. Without a field the ground state is one that Clifford gates can prepare, and in a strong field it becomes a product state along $z$. The entropies of independent parts add, and the entropy of a chain grows with its length: this is why the figure shows it per site.

## How many samples

```python
S, error = stabilizer_entropy(ground(1.0, 200), shots=1000, rng=0)
S  # 77.6
error  # 0.2
```

The error decreases as $1 / \sqrt{\mathtt{shots}}$. The same `rng` gives the same samples. In a scan pass one generator to all the calls, as above: with the same seed at every field the errors of the points are not independent.

`alpha=2` gives the entropy of order 2. In a long chain a few rare products dominate its average, and it needs many more samples than `alpha=1`. It warns if they are not enough.

## Good to know

- For a mixed state, such as a block of sites or a thermal state, the stabilizer entropy is not a measure of magic.
- An entropy below about `10 / shots` is not resolved, and its error can be too small.

## More

[Derivation of the formulas](../theory/quantum-information.md#stabilizer-entropy), and [all the functions](../api/quantum-information.md).
