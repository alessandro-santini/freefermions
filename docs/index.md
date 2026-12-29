---
title: Home
---

# ![freefermions](images/logo-light.svg#only-light){ width="480" }![freefermions](images/logo-dark.svg#only-dark){ width="480" }

freefermions computes ground states, correlation functions, entanglement entropy and quench dynamics of spin chains that map to free fermions. Every quantity follows from matrices of size $L$ or $2L$, where $L$ is the number of sites.

## Install

```bash
pip install freefermions
```

Python 3.12 or newer. The XX correlations and the entropies are compiled with numba the first time they are computed, which takes a few seconds; where numba is not available, the same code runs on numpy. See [Performance](https://github.com/alessandro-santini/freefermions#performance) for the timings and the number of threads.

## Example

```python
from freefermions import CorrelationFunctions, XYHamiltonian

H = XYHamiltonian(L=32, Jx=1.0, Jy=0.0, hz=0.5, pbc=False)
corr = CorrelationFunctions(H)

energy = H.ground_state_energy()
xx = corr.xx_correlator_matrix()
entropy = corr.entanglement_entropy_profile()
```
