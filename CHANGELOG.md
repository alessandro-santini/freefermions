# Changelog

## Unreleased

### Added

- `GaussianState`: a fermionic Gaussian state, pure or mixed, described by the
  covariance matrix of its Majorana operators. It is built with `ground`,
  `thermal` (also at zero temperature, `beta=np.inf`), `from_correlations`,
  `from_covariance` or `random`, and it has the data `L`, `covariance`, `G`,
  `F`, `is_pure`, `parity_expectation`, `purity()` and `overlap(other)`. The
  methods `ptrace(sel)`, the partial trace of the fermions, and `evolve(H, t)`
  return a new state: a state cannot be modified.
- `GaussianSum`: a weighted sum of a few Gaussian operators, for states that are
  not Gaussian. `GaussianSum.thermal(H_even, H_odd, beta)` is the thermal state
  of a periodic spin chain, with both parity sectors, and
  `GaussianSum.mixture(states, probabilities)` a mixture of Gaussian states.
  `xx`, `zz`, `magnetization_z`, `expect`, `ptrace` and `evolve` accept it, the
  last one and `expect` also with the pair of Hamiltonians of the two sectors.
- `expect(oper, state)`, the expectation value of a quadratic observable, and
  `xx(state)`, `zz(state)` and `magnetization_z(state)` in
  `freefermions.correlators`. `xx` and `zz` return the matrix, or one element
  with `xx(state, i, j)`.
- `sesolve(H, state0, tlist)` in `freefermions.dynamics`, with the interface of
  QuTiP: evolution of a Gaussian state, pure or mixed, with a Hamiltonian that
  may depend on time. It returns a `Result` with the states and the values of
  `e_ops`. H is a Hamiltonian, a list such as `[H0, [H1, f1]]` or
  `[[H0, f0], [H1, f1]]` with real coefficients f(t), or a function of t. The
  integrator is of fourth order, with steps chosen from the option `atol`, and
  a pure state stays pure for any number of steps. Constant Hamiltonians, and
  those that are constant between the points of `tlist`, have no time-step
  error.
- `mesolve(H, state0, tlist, c_ops)` and `steadystate(H, c_ops)` in
  `freefermions.dynamics`, with the interface of QuTiP: open systems with jump
  operators that are linear in the fermions, given as pairs `(u, v)` or built
  with `fermion_loss(rates)` and `fermion_gain(rates)`. H may depend on time,
  as in `sesolve`. `spin_decay(site, rate)` is accepted at the ends of an open
  chain, where it is the loss of a fermion. `steadystate` raises an error if
  the steady state is not unique.
- `mcsolve(H, state0, tlist, c_ops)` in `freefermions.dynamics`, with the
  interface of QuTiP: quantum trajectories for jumps that `mesolve` does not
  accept, the decay of a spin on any site of an open chain,
  `spin_decay(site, rate)`, and `dephasing(site, rate)`. H may depend on time.
  The result has the averages of `e_ops` and their `standard_error`, the jumps
  of each trajectory and, on request, its states. The times of the jumps have
  no time-step error.
- `Floquet(H, T)`, for a periodic drive with H in the forms of `sesolve`: the
  `propagator` of one period, the `quasienergies` of the excitations,
  `evolve(state, n)`, the state after n periods at a cost that does not depend
  on n, and `mode_state(filled)`, the state with the chosen modes filled. The
  modes at 0 and at π/T, exact or almost, need no threshold.
- `freefermions.thermodynamics`, with `log_partition_function`, `free_energy`,
  `internal_energy`, `entropy` and `specific_heat` of a quadratic Hamiltonian,
  functions of `(H, beta)` for any `beta` from 0 to infinity. For periodic spin
  chains, the same five functions with the prefix `projected_`, of
  `(H_even, H_odd, beta)`, add the states of the two parity sectors.
- `freefermions.quantum_info`, functions of a `GaussianState`: `entropy_vn`,
  `entropy_renyi`, `entropy_mutual`, `entanglement_spectrum`, `fidelity` (not
  squared, as in QuTiP) and `entropy_profile`, the entropies of the first l
  sites. The entropy of a part of the chain is `entropy_vn(state.ptrace(sites))`.
- `freefermions.measurement`: `measure_occupation(state, i)` measures the
  occupation of one site, that is σ^z_i of the spin chain, and returns the
  outcome, random or forced, and the state after it. `sample_occupations(state,
  shots)` returns random configurations of all the sites, bit strings in the Z
  basis.
- Two pages of the documentation: the validation of the results against exact
  ones, and a guide for the users of QuTiP. `CONTRIBUTING.md` and `CITATION.cff`.
- `freefermions.visualization.COLORS`, a dictionary from the name of a color to
  its hex value, for the curves of a plot.

### Removed

- **Breaking:** `use_style()` and the constants `PAPER`, `INK`, `GREY` and
  `RULE` of `freefermions.visualization`. The colors for the curves are now in
  `COLORS`, and the look of the plots is left to matplotlib.

### Changed

- numba and scipy are now dependencies, so `pip install freefermions` gives the
  compiled and parallel XX correlations and entropies. The installation is
  larger, about 380 MB instead of 130 MB on macOS, and the first call of these
  functions takes up to a few seconds to compile them. The extra `fast` is empty
  and kept, so `freefermions[fast]` still installs. Without numba the same code
  runs on numpy.
- The colormap `freefermions.visualization.olive` starts from white. The
  figures of the examples have the standard look of matplotlib, with the data
  in olive, and the fits and the reference lines in black.
- The theory is divided into several pages, with a table of the symbols. It
  derives every formula that the library uses, in its conventions, and says
  which results hold for mixed states. The matrix of the eigenvectors of the
  Bogoliubov-de Gennes matrix is now called R (it was W).
- The numerical kernels (the Pfaffian, the entropy and the XX loop) are in the
  private module `freefermions._kernels`. The results do not change, and
  `pfaffian` and `HAVE_NUMBA` are still imported from
  `freefermions.correlators`.
- The energies and the modes of a Hamiltonian are computed from the singular
  values of a real L x L matrix. For real A and B, as in all the models, this is
  about ten times faster. For complex ones it takes about the same time, and it is
  slower by some tenths of a millisecond for chains of a few sites. The
  results are the same within rounding errors, but `U`, `V` and
  `bdg_eigenvectors` can have other phases. Where several modes have the same
  energy they can be other combinations of these modes, so with zero modes the
  state returned without `parity` can be another of the lowest states. Of
  matrices that are not exactly symmetric, the Hermitian part of A and the
  antisymmetric part of B are used, and no longer the lower triangle.

### Fixed

- `import freefermions` failed when numba was installed but its LLVM library did
  not load: now the numpy version runs, with a warning. This warning appears also
  when the installed numba does not support the version of numpy.
- `import freefermions` failed when no folder was writable for the compiled code,
  as in some containers. Now the code is compiled in every process.
- With numba, the process could stop on macOS when several Python threads
  computed XX matrices or entropy profiles at the same time. These calls now run
  one at a time. In a process started with `fork` they use one core, because the
  threads of numba do not always work there.
- `XYHamiltonian` and `LongRangeKitaevHamiltonian` accept any real number for
  the couplings and the field, also from numpy. An array with complex numbers
  raises a `TypeError` instead of losing its imaginary part, an array of the
  wrong length a `ValueError` instead of an `AssertionError`, and L must be a
  positive integer. `FermionicHamiltonian` refuses matrices without sites.
- When three or more energies were very small and of very different sizes, the
  smallest ones could be wrong, by up to 4e-13 of the largest energy.
- An energy was set to zero below 1e-14 in absolute value, so the result
  depended on the units of the Hamiltonian. The limit is now 2L times the machine
  precision times the largest energy, as in `GaussianState.thermal`.
- The check that A is Hermitian and B antisymmetric had an absolute tolerance, so
  with elements of about 1e-9 it accepted any matrix. The tolerance is now
  relative to the largest element of A and B, and matrices of rounding errors
  only, below 1e-14, are accepted as before. Infinite or NaN elements raise a
  `ValueError`.
- On macOS the diagonalization failed for chains of about 1500 sites or more,
  and for some smaller ones where all the energies are equal, such as
  `XYHamiltonian(640, 1.0, 0.0, 0.0)`.

## 0.4.3 - 2026-12-28

### Fixed

- States of Hamiltonians with several zero-energy modes, or with one
  almost-zero mode, could be wrong in 0.4.2 and earlier: the Bogoliubov
  matrices `U` and `V` were not always a unitary transformation. Examples are
  the XX chain `XYHamiltonian(6, 1.0, 1.0, 0.0)` and open Ising chains in the
  ordered phase. The energies were correct, and the result could depend on
  the LAPACK library in use. The modes of the zero-energy subspace are now
  rebuilt as exact particle-hole pairs.

## 0.4.2 - 2026-12-28

### Added

- The package is published on PyPI: `pip install freefermions`. A workflow
  uploads every GitHub release, with trusted publishing.

### Changed

- The README uses absolute URLs for the logo and the license, so that it
  renders on PyPI, and the package metadata has keywords and classifiers.

## 0.4.1 - 2026-12-28

### Added

- A documentation site built with Zensical and mkdocstrings, published at
  <https://alessandrosantini.dev/freefermions/>: theory and conventions,
  an example generated from the quench notebook, and the API reference.

- `freefermions.visualization`: the colours and the matplotlib style of the
  documentation figures (`PAPER`, `INK`, `GREY`, `RULE`, the `olive` colormap
  and `use_style()`). matplotlib is now a dependency of the package.

- A second example notebook, on the critical ground state: the entanglement
  entropy and the correlations compared with conformal field theory.

- `CorrelationFunctions`, `SuddenQuench` and `RampEvolution` take a `parity`
  argument and then describe the lowest state of the Hamiltonian with that
  fermion parity, which holds one quasiparticle when the Bogoliubov vacuum has
  the other parity. `FermionicHamiltonian` gains `vacuum_parity()` and
  `bogoliubov_matrices(parity)`.

### Changed

- The quench notebook shows a quench to the critical point, from h = 1.5 to
  h = 1, in the colours of <https://alessandrosantini.dev>. It draws the light
  cone of the connected ZZ correlations at twice the maximal group velocity,
  keeps two figures and no longer writes files.

- `FermionicHamiltonian(A, B, auto_diagonalize=False)` diagonalizes when one
  of `energies`, `U`, `V`, `bdg_eigenvalues` or `bdg_eigenvectors` is first
  read; these attributes are never `None`. The package passes mypy.

- Development: ruff also sorts imports, modernizes annotations and formats
  the code, and pre-commit runs it on every commit.

- The logo, the icon and the social preview use the olive accent of
  <https://alessandrosantini.dev> instead of the red.

### Fixed

- The general form of the Hamiltonian in the README and the docstrings had the
  pairing term written as `B*_ij c_i c_j`; it is `B*_ij c_j c_i`. The hopping
  term was written as `c†_i c_j - c_i c†_j`, which holds only for real `A`; it
  is `c†_i c_j - c_j c†_i`. The Jordan-Wigner form of `X_i X_{i+1}` and
  `Y_i Y_{i+1}` in the model docstrings was also wrong. The code is unchanged.

- `ground_state_energy_and_parity` compared the Bogoliubov vacua of the two
  sectors without checking their parity, and returned wrong energies when a
  vacuum had the parity of the other sector. It now returns the lowest energy
  among the states of each parity. With open boundaries it no longer returns
  the same energy twice and parity 0.

- `CorrelationFunctions.energy` was wrong for a complex `A` and raised
  `TypeError` for a complex `B`.

- `XYHamiltonian` with `L=2` and periodic boundaries kept only the boundary
  bond; it now has both bonds.

- `LongRangeKitaevHamiltonian` with periodic boundaries was wrong in both
  parity sectors. Couplings that wrap around the boundary had the pairing term
  oriented the wrong way, so hopping and pairing carried opposite boundary
  conditions, and the `parity` labels were swapped with respect to
  `XYHamiltonian`. The model is now translation invariant, agrees with
  `XYHamiltonian` for a large exponent, and `parity=0` is the even sector.
  Open boundaries were not affected.

## 0.4.0 - 2026-12-28

### Changed

Names were reviewed for clarity and consistency. These renames break existing
code; there are no aliases for the old names.

| Old | New |
|---|---|
| `IsingHamiltonian` | `XYHamiltonian` |
| `KitaevLongRange` | `LongRangeKitaevHamiltonian` |
| `KitaevLongRange(h=..., normalize=...)` | `LongRangeKitaevHamiltonian(hz=..., kac_normalize=...)` |
| `both_parity_sectors` | `parity_sector_hamiltonians` |
| `ground_state_energy_both_sectors` | `ground_state_energy_and_parity` |
| `AdiabaticEvolution(H_initial, H_final, ...)` | `RampEvolution(H0, H1, ...)` |
| `SuddenQuench.evolve(t)` | `SuddenQuench.evolve_to(t)` |
| `FermionicHamiltonian.H` | `FermionicHamiltonian.bdg_matrix` |
| `FermionicHamiltonian.eigs` | `FermionicHamiltonian.energies` |
| `FermionicHamiltonian.eigs_complete`, `.W_complete` | `.bdg_eigenvalues`, `.bdg_eigenvectors` |
| `CorrelationFunctions(hamiltonian=...)` | `CorrelationFunctions(H=...)` |
| `corr.from_UV(U, V)` (in place) | `CorrelationFunctions.from_bogoliubov(U, V)` (returns a new object) |
| `corr.from_hamiltonian(H)` (in place) | `CorrelationFunctions.from_hamiltonian(H)` (returns a new object) |

- `SuddenQuench.evolve_to` and `RampEvolution.evolve` return a new
  `CorrelationFunctions` object on every call instead of updating one in place.
- `CorrelationFunctions.magnetization_x` returns real zeros and documents why
  the value vanishes for every state the class can represent.

### Added

- A project logo in `docs/images/`, with light and dark variants, shown at the
  top of the README and of the documentation index.
- Tests for the documented index convention of `G` and `F`.

### Fixed

- Docstrings stated the wrong index convention for the normal and anomalous
  correlation matrices. They are stored as `G[i, j] = <c†_j c_i>` and
  `F[i, j] = <c_j c_i>`; the numbers are unchanged.
- The docstring of `zz_correlator` had the sign of the connected part reversed.
- `ground_state_energy_and_parity` documented its second return value as the
  first excited state energy; it is the lowest energy of the other parity sector.

### Removed

- `FermionicHamiltonian.W`, which was written and never read.

## 0.3.0 - 2026-12-28

### Changed

- The package is imported as `freefermions` (was `FreeFermions`) and lives in
  `src/freefermions/`. Update imports: `from freefermions import ...`.
- Required dependencies are now only `numpy` and `tqdm`. `pfapack` is gone: the
  Pfaffian is implemented in the package.
- `__version__` is read from the installed package metadata; the version is
  written only in `pyproject.toml`.

### Added

- Optional numba acceleration, installed with the `fast` extra. The XX
  correlation matrix and the entanglement entropy profile are compiled and run
  in parallel; without numba the same code runs on numpy.
- A test suite that checks energies, correlations, entanglement entropy and
  quench dynamics against exact diagonalization, and CI on GitHub Actions.

### Fixed

- XX correlators of time-evolved states were wrong (ground states were not
  affected). ZZ correlators and entropies were always correct.
- `CorrelationFunctions.energy` and the `energy` observable of
  `SuddenQuench.time_series` returned the energy with the opposite sign.

### Removed

- `freefermions.verification` and the `verify_*` functions; the comparisons
  with exact diagonalization are now the tests.
- The legacy alias `correlation_functions`.
