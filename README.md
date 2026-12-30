<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/alessandro-santini/freefermions/main/docs/images/logo-dark.svg">
    <img src="https://raw.githubusercontent.com/alessandro-santini/freefermions/main/docs/images/logo-light.svg" alt="freefermions" width="480">
  </picture>
</h1>

[![CI](https://github.com/alessandro-santini/freefermions/actions/workflows/ci.yml/badge.svg)](https://github.com/alessandro-santini/freefermions/actions/workflows/ci.yml)

Documentation: <https://alessandrosantini.dev/freefermions/>

Ground and thermal states, correlations, entanglement, measurements, and closed
and open dynamics of spin chains that map to free fermions. The states are
Gaussian, and everything is computed from matrices of size L or 2L: chains of
hundreds of sites are possible, while the cost of exact diagonalization grows
as 2^L.

- **Models**: the XY / transverse-field Ising chain, the long-range Kitaev
  chain, and any quadratic Hamiltonian through `FermionicHamiltonian(A, B)`.
- **States**: `GaussianState`, pure or mixed: ground, thermal and reduced
  states, with their purity, parity and overlap.
- **Thermodynamics**: free energy, internal energy, entropy and specific heat,
  also for periodic spin chains.
- **Correlations and entanglement**: XX and ZZ correlations, magnetization,
  von Neumann, Rényi, relative and stabilizer entropies, entanglement Hamiltonian,
  mutual information, fidelity and quantum Fisher information.
- **Dynamics**: quenches, ramps and periodic drives, open systems with loss and
  gain of fermions, and quantum trajectories with spin raising and dephasing.
- **Measurements**: of the occupation of a site, projective or weak, continuous
  monitoring, and sampling of all the sites.

When QuTiP has the same quantity, its name and the order of its arguments are the
same here.

## Install

Python 3.12 or newer. The release on PyPI does not have the interface described
here yet: install from the repository.

```bash
uv add git+https://github.com/alessandro-santini/freefermions
# or
pip install git+https://github.com/alessandro-santini/freefermions
```

If you have the release of PyPI, run the `pip` command, and then again with
`--force-reinstall --no-deps`: the version number is the same.

## Quick start

```python
import numpy as np
from freefermions import GaussianState, IsingChain, correlators, quantum_info
from freefermions.dynamics import sesolve

# Ground state of a transverse-field Ising chain with open boundaries
H = IsingChain(L=32, J=1.0, h=0.5, pbc=False)
state = GaussianState.ground(H)  # or GaussianState.thermal(H, beta=2.0)

xx = correlators.xx(state)  # <X_i X_j>, shape (32, 32)
zz = correlators.zz(state)  # <Z_i Z_j>
entropy = quantum_info.entropy_profile(state)  # S(l) for l = 1 .. 31, in nats


# Quench of the field from 2.0 to 0.5: the magnetization <Z_i> in time
def mz(t, state):
    return correlators.magnetization_z(state)


H0 = IsingChain(L=32, J=1.0, h=2.0, pbc=False)
result = sesolve(H, GaussianState.ground(H0), np.linspace(0, 5, 51), e_ops=mz)
print(result.expect[0].shape)  # (51, 32)
```

## AI disclosure

`freefermions` is designed and maintained by Alessandro Santini, who wrote the original package
and defined its physics, conventions, interface and validation strategy. It was
developed further under his direction with Claude Code (Anthropic), which was used to
write code, tests and documentation. The numerical results are validated against exact
diagonalization with QuTiP and against the previous version. The author reviewed the
derivations and the public interface, and takes responsibility for the content of the package.

## License

MIT, see [LICENSE](https://github.com/alessandro-santini/freefermions/blob/main/LICENSE).
