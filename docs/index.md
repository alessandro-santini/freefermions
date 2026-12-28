---
title: Home
---

# ![freefermions](images/logo-light.svg#only-light){ width="480" }![freefermions](images/logo-dark.svg#only-dark){ width="480" }

freefermions computes ground states, correlation functions, entanglement entropy and quench dynamics of spin chains that map to free fermions. Every quantity follows from matrices of size $L$ or $2L$, where $L$ is the number of sites.

## Install

```bash
pip install "freefermions @ git+https://github.com/alessandro-santini/freefermions"
```

The `fast` extra, `freefermions[fast]`, installs numba, which compiles the XX correlations and the entropy profile.

## Example

```python
from freefermions import CorrelationFunctions, XYHamiltonian

H = XYHamiltonian(L=32, Jx=1.0, Jy=0.0, hz=0.5, pbc=False)
corr = CorrelationFunctions(H)

energy = H.ground_state_energy()
xx = corr.xx_correlator_matrix()
entropy = corr.entanglement_entropy_profile()
```

The results are tested against exact diagonalization with QuTiP.
