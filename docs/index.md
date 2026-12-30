---
title: Home
---

# ![freefermions](images/logo-light.svg#only-light){ width="480" }![freefermions](images/logo-dark.svg#only-dark){ width="480" }

Ground and thermal states, correlations, entanglement, measurements, and closed and open dynamics of spin chains that map to free fermions. The states are Gaussian, or sums of a few Gaussian operators, and every quantity follows from matrices of size $L$ or $2L$, where $L$ is the number of sites.

The [guide](guide/index.md) begins with a table of what you can compute, and the function for it. The signs and the units are in the [conventions](guide/conventions.md). Then there is one page for each topic:

- [Models and states](guide/models-and-states.md): the XY chain, your own quadratic Hamiltonian, periodic boundaries, ground states.
- [Correlations](guide/correlations.md): XX, YY and ZZ correlations, magnetization.
- [Thermodynamics](guide/thermodynamics.md): thermal states, also of periodic chains, free energy, specific heat.
- Quantum information: [entropies](guide/quantum-information.md) and mutual information, the [entanglement Hamiltonian](guide/entanglement-hamiltonian.md), the [distance between states](guide/distance.md), and [magic](guide/magic.md).
- Dynamics: [quenches and ramps](guide/dynamics.md), and [periodic drives](guide/floquet.md).
- [Open systems](guide/open-systems.md): loss and gain, spins that relax, dephasing, homodyne detection, and the solver for each of them. [Loss and gain](guide/mesolve.md), [detectors that click](guide/mcsolve.md), [measurements](guide/measurements.md) and [continuous monitoring](guide/ssesolve.md) have pages of their own.
- [Recipes](guide/recipes.md): your own couplings in a periodic spin chain, chosen momenta, two halves at different temperatures, the energy current.

All the formulas are derived in the [theory](theory/index.md) pages.

When QuTiP has the same quantity, its name and the order of its arguments are the same here: see [Coming from QuTiP](example/coming_from_qutip.md).

## Install

```bash
pip install git+https://github.com/alessandro-santini/freefermions
```

The release on PyPI does not have the interface described here yet: this command installs from the repository. If you have that release, run the command, and then again with `--force-reinstall --no-deps`: the version number is the same.

Python 3.12 or newer. The XX correlations and the entropy profiles are compiled with numba the first time they are computed, which takes a few seconds; where numba is not available, the same code runs on numpy. See [Performance](performance.md) for the timings and the number of threads.

## Example

```python
import numpy as np
from freefermions import GaussianState, IsingChain, correlators, quantum_info
from freefermions.dynamics import sesolve

# Ground state of an open Ising chain, its XX correlations and entropies
H = IsingChain(L=32, J=1.0, h=0.5, pbc=False)
state = GaussianState.ground(H)
xx = correlators.xx(state)
entropy = quantum_info.entropy_profile(state)

# The state evolves after a quench of the field from 0.5 to 2
H1 = IsingChain(L=32, J=1.0, h=2.0, pbc=False)
result = sesolve(H1, state, np.linspace(0, 5, 51))
xx_final = correlators.xx(result.final_state)
```

More in the examples: [critical exponents](example/critical_ground_state.md), [correlations](example/quench_correlations.md) and [entropy](example/entropy_quench.md) after a quench, the [thermal state of a periodic spin chain](example/thermal_ring.md), [annealing](example/annealing.md), a [periodic drive](example/periodic_drive.md), a [kicked chain](example/kicked_ising.md), a [quasiperiodic chain](example/quasiperiodic_chain.md), the [current in an open chain](example/open_chain_current.md), a [monitored chain](example/monitored_chain.md), and the [validation](example/validation.md) against exact results.

To report a bug, see [CONTRIBUTING.md](https://github.com/alessandro-santini/freefermions/blob/main/CONTRIBUTING.md).

## How to cite

If you use `freefermions` in your research, please cite it, with the data of [CITATION.cff](https://github.com/alessandro-santini/freefermions/blob/main/CITATION.cff):

```bibtex
@software{santini_freefermions,
  author = {Santini, Alessandro},
  title = {freefermions},
  url = {https://github.com/alessandro-santini/freefermions},
}
```
