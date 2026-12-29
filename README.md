<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/alessandro-santini/freefermions/main/docs/images/logo-dark.svg">
    <img src="https://raw.githubusercontent.com/alessandro-santini/freefermions/main/docs/images/logo-light.svg" alt="freefermions" width="480">
  </picture>
</h1>

[![CI](https://github.com/alessandro-santini/freefermions/actions/workflows/ci.yml/badge.svg)](https://github.com/alessandro-santini/freefermions/actions/workflows/ci.yml)

Documentation: <https://alessandrosantini.dev/freefermions/>

Ground states, correlation functions, entanglement and quench dynamics of spin
chains that map to free fermions. Everything is computed from L x L matrices,
so chains of hundreds of sites take seconds instead of the 2^L cost of exact
diagonalization.

- **Models**: the XY / transverse-field Ising chain, the long-range Kitaev
  chain, and any quadratic Hamiltonian through `FermionicHamiltonian(A, B)`.
- **States**: `GaussianState`, pure or mixed: ground and thermal states, reduced
  states, purity, overlap and time evolution.
- **Observables**: energy, magnetization, ZZ and XX correlations, entanglement
  entropy.
- **Dynamics**: sudden quenches evaluated directly at any time, and slow ramps.

## Install

Python 3.12 or newer.

```bash
uv add freefermions
# or
pip install freefermions
```

## Quick start

```python
import numpy as np
from freefermions import CorrelationFunctions, XYHamiltonian, SuddenQuench

# Transverse-field Ising chain with open boundaries
H = XYHamiltonian(L=32, Jx=1.0, Jy=0.0, hz=0.5, pbc=False)
print(H.ground_state_energy())

corr = CorrelationFunctions(H)
xx = corr.xx_correlator_matrix()  # <X_i X_j>, shape (32, 32)
zz = corr.zz_correlator_matrix()  # <Z_i Z_j>
entropy = corr.entanglement_entropy_profile()  # S(l) for l = 1 .. 31, in nats

# Quench the field from 2.0 to 0.5 and follow the state in time
quench = SuddenQuench(XYHamiltonian(32, 1.0, 0.0, 2.0, pbc=False), H)
result = quench.time_series(np.linspace(0, 5, 51), observables=["mz", "entropy", "xx"])
print(result["xx"].shape)  # (51, 32, 32)
```

## AI disclosure

`freefermions` is designed and maintained by Alessandro Santini, who wrote the original package
and defined its physics, conventions, interface and validation strategy. It was
developed further under his direction with Claude Code (Anthropic), which was used extensively to
write code, tests and documentation. The numerical results are validated against exact
diagonalization with QuTiP and against the previous version. The author reviewed the
derivations and the public interface, and takes responsibility for the content of the package.

## License

MIT, see [LICENSE](https://github.com/alessandro-santini/freefermions/blob/main/LICENSE).
