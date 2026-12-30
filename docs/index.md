---
title: Home
---

# ![freefermions](images/logo-light.svg#only-light){ width="480" }![freefermions](images/logo-dark.svg#only-dark){ width="480" }

Ground and thermal states, correlations, entanglement, measurements, and closed and open dynamics of spin chains that map to free fermions. The states are Gaussian, or sums of a few Gaussian operators, and every quantity follows from matrices of size $L$ or $2L$, where $L$ is the number of sites.

- [Models](theory/models.md): the XY chain, the long-range Kitaev chain, and any [quadratic Hamiltonian](theory/hamiltonians.md).
- [Gaussian states](theory/gaussian-states.md), pure and mixed, and their [thermodynamics](theory/thermodynamics.md). `GaussianSum` is a [sum of a few of them](theory/gaussian-states.md#sums-of-gaussian-operators), for the thermal states of periodic chains and for mixtures.
- [Correlations and entanglement](theory/correlations.md): spin correlations, entropies, mutual information and fidelity.
- [Time evolution](theory/time-evolution.md): quenches, ramps and periodic drives.
- [Open systems](theory/open-systems.md): loss and gain of fermions, and quantum trajectories with spin decay and dephasing.
- [Measurements](theory/measurements.md) of the occupations, and sampling.

When QuTiP has the same quantity, its name and the order of its arguments are the same here: see [Coming from QuTiP](example/coming_from_qutip.md).

## Install

```bash
pip install freefermions
```

Python 3.12 or newer. The XX correlations and the entropy profiles are compiled with numba the first time they are computed, which takes a few seconds; where numba is not available, the same code runs on numpy. See [Performance](performance.md) for the timings and the number of threads.

## Example

```python
import numpy as np
from freefermions import GaussianState, XYHamiltonian, correlators, quantum_info
from freefermions.dynamics import sesolve

# Ground state of an open Ising chain, its XX correlations and entropies
H = XYHamiltonian(L=32, Jx=1.0, Jy=0.0, hz=0.5, pbc=False)
state = GaussianState.ground(H)
xx = correlators.xx(state)
entropy = quantum_info.entropy_profile(state)

# The state evolves after a quench of the field from 0.5 to 2
H1 = XYHamiltonian(L=32, Jx=1.0, Jy=0.0, hz=2.0, pbc=False)
result = sesolve(H1, state, np.linspace(0, 5, 51))
xx_final = correlators.xx(result.final_state)
```

More in the examples: a [quench](example/quench_correlations.md), a [critical ground state](example/critical_ground_state.md), and the [validation](example/validation.md) against exact results.

To report a bug or to contribute, see [CONTRIBUTING.md](https://github.com/alessandro-santini/freefermions/blob/main/CONTRIBUTING.md).
