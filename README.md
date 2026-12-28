<h1>
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/logo-dark.svg">
    <img src="docs/images/logo-light.svg" alt="freefermions" width="480">
  </picture>
</h1>

[![CI](https://github.com/alessandro-santini/freefermions/actions/workflows/ci.yml/badge.svg)](https://github.com/alessandro-santini/freefermions/actions/workflows/ci.yml)

Ground states, correlation functions, entanglement and quench dynamics of spin
chains that map to free fermions. Everything is computed from L x L matrices,
so chains of hundreds of sites take seconds instead of the 2^L cost of exact
diagonalization.

- **Models**: the XY / transverse-field Ising chain, the Kitaev long-range
  chain, and any quadratic Hamiltonian through `FermionicHamiltonian(A, B)`.
- **Observables**: energy, magnetization, ZZ and XX correlations, entanglement
  entropy.
- **Dynamics**: sudden quenches evaluated directly at any time, and slow ramps.

## Install

Python 3.12 or newer.

```bash
uv add "freefermions @ git+https://github.com/alessandro-santini/freefermions"
# or
pip install "freefermions @ git+https://github.com/alessandro-santini/freefermions"
```

For large systems add the `fast` extra, which installs numba (see
[Performance](#performance)):

```bash
uv add "freefermions[fast] @ git+https://github.com/alessandro-santini/freefermions"
```

## Quick start

```python
import numpy as np
from freefermions import CorrelationFunctions, IsingHamiltonian, SuddenQuench

# Transverse-field Ising chain with open boundaries
H = IsingHamiltonian(L=32, Jx=1.0, Jy=0.0, hz=0.5, pbc=False)
print(H.ground_state_energy())

corr = CorrelationFunctions(H)
xx = corr.xx_correlator_matrix()               # <X_i X_j>, shape (32, 32)
zz = corr.zz_correlator_matrix()               # <Z_i Z_j>
entropy = corr.entanglement_entropy_profile()  # S(l) for l = 1 .. 31, in nats

# Quench the field from 2.0 to 0.5 and follow the state in time
quench = SuddenQuench(IsingHamiltonian(32, 1.0, 0.0, 2.0, pbc=False), H)
result = quench.time_series(np.linspace(0, 5, 51), observables=["mz", "entropy", "xx"])
print(result["xx"].shape)                      # (51, 32, 32)
```

## Conventions

- **Ising / XY chain**, `IsingHamiltonian(L, Jx, Jy, hz)`:
  H = - sum_i (Jx X_i X_{i+1} + Jy Y_i Y_{i+1}) - sum_i hz Z_i.
  The couplings can be numbers or arrays of length L.
- **Kitaev long-range chain**, `KitaevLongRange(L, h, alpha)`:
  H = - sum_{i<j} J_ij X_i X_j - h sum_i Z_i with J_ij = J / |i-j|^alpha,
  optionally Kac-normalized. The Jordan-Wigner strings are dropped, so this is a
  free-fermion approximation of the long-range spin chain; it is exact only for
  nearest-neighbour couplings.
- **General quadratic Hamiltonian**, `FermionicHamiltonian(A, B)`:
  H = sum_ij A_ij (c†_i c_j - c_i c†_j) + sum_ij (B_ij c†_i c†_j + B*_ij c_i c_j),
  with A Hermitian and B antisymmetric.
- **Periodic boundaries**: the fermionic Hamiltonian depends on the fermion
  parity. `ground_state_energy_both_sectors(IsingHamiltonian, L, Jx, Jy, hz, pbc=True)`
  returns the ground state energy, the lowest energy of the other sector, and
  the parity to pass as `parity=`.
- **Time evolution**: `SuddenQuench(H0, H1).evolve(t)` describes
  exp(-i H1 t) applied to the ground state of H0, with hbar = 1.
- **Entropy** is the von Neumann entropy in nats, for the first l sites.

## Performance

The XX correlation matrix needs one Pfaffian per pair of sites and dominates the
cost. With the `fast` extra the Pfaffians are compiled with numba and computed
in parallel; without it the same code runs on numpy.

| XX matrix | numpy | numba (8 cores) |
|---|---|---|
| L = 64 | 0.6 s | 0.03 s |
| L = 128 | 11.6 s | 0.8 s |

The first call with numba in a new environment compiles the kernels, which takes
a second or two.

## Examples

`examples/` contains two scripts and a notebook on correlation spreading after a
quench. They need a few extra packages:

```bash
uv sync --group examples
uv run python examples/example_ising.py
```

## Development

```bash
uv sync               # library, test and lint tools (numpy code path)
uv run pytest
uv run ruff check
uv sync --extra fast  # switch to the numba code path, then run pytest again
```

The tests compare against exact diagonalization of small chains with QuTiP.

To release: `uv version --bump minor` (or `patch`), add an entry to
`CHANGELOG.md`, commit, then `git tag vX.Y.Z && git push --tags`.

## License

MIT, see [LICENSE](LICENSE).
