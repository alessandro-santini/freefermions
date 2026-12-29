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

## Conventions

- **XY chain** (transverse-field Ising for `Jy = 0`), `XYHamiltonian(L, Jx, Jy, hz)`:
  H = - sum_i (Jx X_i X_{i+1} + Jy Y_i Y_{i+1}) - sum_i hz Z_i.
  The couplings can be numbers or arrays of length L.
- **Long-range Kitaev chain**, `LongRangeKitaevHamiltonian(L, hz, alpha)`:
  H = - sum_{i<j} J_ij X_i X_j - hz sum_i Z_i with J_ij = J / |i-j|^alpha,
  Kac-normalized by default. The Jordan-Wigner strings are dropped, so this is a
  free-fermion approximation of the long-range spin chain; it is exact only for
  nearest-neighbour couplings.
- **General quadratic Hamiltonian**, `FermionicHamiltonian(A, B)`:
  H = sum_ij A_ij (c†_i c_j - c_j c†_i) + sum_ij (B_ij c†_i c†_j + B*_ij c_j c_i),
  with A Hermitian and B antisymmetric.
- **Periodic boundaries**: the fermionic Hamiltonian depends on the fermion
  parity. `ground_state_energy_and_parity(XYHamiltonian, L, Jx, Jy, hz, pbc=True)`
  returns the ground state energy, the lowest energy of the other sector, and
  the parity of the ground state. `CorrelationFunctions(H, parity=parity)`
  gives the correlations of the lowest state of `H` with that parity; without
  `parity` it describes the Bogoliubov vacuum of `H`, which is not a state of
  the spin chain when it has the other parity.
- **Time evolution**: `SuddenQuench(H0, H1).evolve_to(t)` describes
  exp(-i H1 t) applied to the ground state of H0, with hbar = 1; `t` is the
  absolute time since the quench. `RampEvolution(H0, H1, total_time).evolve(dt, num_steps)`
  instead advances step by step under a Hamiltonian ramped from H0 to H1.
- **Correlation matrices**: `corr.G[i, j]` is the normal correlator <c†_j c_i> and
  `corr.F[i, j]` the anomalous one <c_j c_i>.
- **Entropy** is the von Neumann entropy in nats, of a block of sites at the
  left end of the chain.

## Performance

The most expensive quantities are the XX correlation matrix, which needs one
Pfaffian per pair of sites, and the entropy profile, which needs the eigenvalues
of one matrix per block. Both loops are compiled with
[numba](https://numba.pydata.org) and run in parallel. The correlation of a
single pair, the entropy of a single block and the sampling of the occupations are
compiled too. Everything else is numpy.

| XX matrix | numpy | numba (8 cores) |
|---|---|---|
| L = 64 | 0.6 s | 0.03 s |
| L = 128 | 11.6 s | 0.8 s |

- **First call**: each of these functions is compiled the first time it is
  called, which takes up to about three seconds. The compiled code is saved on
  disk, so later sessions load it in about a tenth of a second.
  Where no folder is writable, every new process compiles again:
  `NUMBA_CACHE_DIR` sets another folder.
- **Threads**: the parallel loops use all the cores. To use fewer, set the
  environment variable `NUMBA_NUM_THREADS=4` before starting Python. Within this
  limit, `numba.set_num_threads(2)` changes the number for the Python thread that
  calls it. If several Python threads call the loops, they run one at a time. Do
  not run parallel numba code of your own at the same time in another thread: on
  macOS numba stops the process.
- **Processes**: each worker of a `multiprocessing` pool started with `fork` uses
  one core. On Python 3.14 this holds also for `forkserver`, if the main module
  imports freefermions. A `fork` while another thread compiles numba code, yours
  included, can leave the new process waiting forever: start the pool before the
  threads, or use `spawn`.
- **Without numba** the same code runs on numpy, with the same results within
  rounding errors. This happens by itself when numba is missing or does not load,
  in the second case with a warning. `freefermions.correlators.HAVE_NUMBA` tells
  which version is running. Where numba cannot be installed, use
  `pip install matplotlib numpy tqdm`, then `pip install --no-deps freefermions`.

## Examples

`examples/` contains two scripts and two notebooks: correlation spreading after a
quench, and the entanglement entropy and correlations of the critical ground
state. The colors of the curves are in `freefermions.visualization`.
They need a few extra packages:

```bash
uv sync --group examples
uv run python examples/example_ising.py
```

## Development

```bash
uv sync                     # library, test and lint tools
uv run pre-commit install   # once: lint and format on every commit
uv run pytest
uv run ruff check && uv run ruff format --check
```

The tests compare against exact diagonalization of small chains with QuTiP.

These commands test the code compiled with numba. The numpy version must pass
the same tests, in an environment without numba:

```bash
uv sync --no-install-package numba --no-install-package llvmlite
uv run --no-sync pytest     # without --no-sync, uv installs numba again
uv sync                     # back to numba
```

The CI runs both versions on Python 3.12 and 3.14.

Build the documentation:

```bash
uv sync --group docs
uv run jupyter nbconvert --to markdown examples/*.ipynb --output-dir docs/example
uv run zensical build --strict   # or: uv run zensical serve
```

To release: `uv version --bump minor` (or `patch`), add an entry to
`CHANGELOG.md`, commit, then `git tag vX.Y.Z && git push --tags` and publish a
GitHub release for the tag. The Publish workflow uploads it to PyPI.

## AI disclosure

`freefermions` is designed and maintained by Alessandro Santini, who wrote the original package
and defined its physics, conventions, interface and validation strategy. Version 0.5 was
developed under his direction with Claude Code (Anthropic), which was used extensively to write
code, tests and documentation. The numerical results are validated against exact
diagonalization with QuTiP and against the previous version. The author reviewed the
derivations and the public interface, and takes responsibility for the content of the package.

## License

MIT, see [LICENSE](https://github.com/alessandro-santini/freefermions/blob/main/LICENSE).
