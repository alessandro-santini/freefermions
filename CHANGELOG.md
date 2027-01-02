# Changelog

## Unreleased

### Changed

- The Pfaffians compiled with numba use only half of the antisymmetric matrix. `correlators.xx`
  and `yy` are faster, up to about four times for a state after a quench, and as accurate.
- With a Hamiltonian that depends on time and short-range couplings `sesolve`, `mesolve`, `mcsolve`,
  `ssesolve` and `Floquet` are faster in long chains, from about 50 sites: for 200 sites three to four
  times, and two for `ssesolve`. The exponentials of the steps use sparse products.

### Fixed

- In an open Ising chain, or an open XY chain without field, `GaussianState.ground` could be the
  wrong state if the lowest energies were below the rounding errors. In the ordered phase, also
  without disorder, it could be the state of the other parity, which has almost the same energy. With
  strong disorder the error in the entropies was up to ln 2. These modes are now accurate, except in
  an XY chain with an odd L.
- `ssesolve` raised a `ValueError` with a Hamiltonian that depends on time if two of the `times` were
  next to each other as floats, such as 0.3 and 0.1 + 0.2.
- With a Hamiltonian that depends on time the evolution could go on forever at large times: with
  `max_step` or `atol` given as `np.float32`, or with steps shorter than the distance between two
  floats near t, such as the default ones between the times 1e6 and 1e6 + 1e-9.
- In `measure_occupation` an `outcome` given as an unsigned integer, such as `np.uint8(1)`, had a
  wrong probability: a certain outcome raised the error of an impossible one.
- `LongRangeKitaevChain` accepted `alpha=np.nan` when all the distances between the sites are 1.
  Now `alpha` must be a finite number or `np.inf`, and `J` must be finite, for every L.
- In the guide of the measurements the argument of `measure_occupation` for the site is `site`,
  and not `i`.

## 0.5.1 - 2026-12-31

### Added

- The package holds the file `py.typed`: mypy and pyright now use its annotations when they
  check your code.

### Changed

- In `mcsolve` and `ssesolve` the argument `seeds` can be any sequence with one seed for each
  trajectory: a list, a tuple, an array or a `range`. Only a list was read in this way, and
  all the others were one seed, without an error. For one seed made of several integers give
  `np.random.SeedSequence((1, 2))`.
- The oldest numpy accepted is 1.26, and the tests also run with it.

### Fixed

- After `H.A = A2` the energies and the modes were still those of the old matrix, without an
  error. Now an assignment to `L`, `A`, `B` or `bdg_matrix` of a `FermionicHamiltonian` raises
  an error: build a new Hamiltonian.
- With matrices A and B of unsigned integers, such as an adjacency matrix of type `uint8`,
  the energies were right, but half of `bdg_matrix` was not. The evolution with this H as a
  term `[H, f]` or in `mesolve`, `mcsolve` and `ssesolve`, and its quantum Fisher information,
  were wrong, without an error. A matrix of booleans raised an error of numpy, and now it is
  read as 0 and 1.
- In a `Floquet` the attributes `T`, `t0` and `L` could be changed, and with a new `T` the
  `quasienergies` were wrong. Now this raises an error.
- With numpy 2.3 or older, `args` and a function of numpy as a coefficient of H, such as
  `np.sin`, raised an error together. With every version, so did a name in `args` that is
  also an option of numpy, such as `order`.
- With numpy 2.2 or older, an array of booleans given as the sites or the modes was read as a
  list of 0 and 1. It raises an error, as with the newer versions.
- The check that A is Hermitian and B antisymmetric accepted errors of up to 1e-5 of each
  element. They must be smaller than 1e-8 of the largest element.
- When A and B have different shapes the error always gives both shapes.

## 0.5.0 - 2026-12-30

`GaussianState` describes all the states, pure and mixed. Functions with the
names of QuTiP replace the three classes of 0.4.3, with the same results within
rounding errors.

### Breaking changes

The models have new names and new arguments. The old names, and the old arguments in a
new name, raise an error. The arguments after the field, `pbc` and `kac_normalize`, are
given by name, and `parity` is removed. **The chains are open by default, `pbc=False`. A
call that you rename and that relied on the old default gives another Hamiltonian,
without an error.** The old default was the even sector of the periodic chain:

| 0.4.3 | Now |
|---|---|
| `XYHamiltonian(L, Jx, Jy, hz)` | `XYChain(L, Jx, Jy, h, pbc=True).even` |
| `XYHamiltonian(L, Jx, Jy, hz, parity=1)` | `XYChain(L, Jx, Jy, h, pbc=True).odd` |
| `XYHamiltonian(L, Jx, Jy, hz, pbc=False)` | `XYChain(L, Jx, Jy, h)` |
| `LongRangeKitaevHamiltonian(L, hz, alpha, J)` | `LongRangeKitaevChain(L, J=J, h=h, alpha=alpha, pbc=True).even` |
| the same with `pbc=False` | `LongRangeKitaevChain(L, J=J, h=h, alpha=alpha)` |

- The field is `h` in all the chains, in place of `hz`. In `LongRangeKitaevChain` all the
  arguments after `L` are given by name, and `J` has no default. `J` and `alpha` must be one
  number: an array for `J` gave wrong couplings, and it raises an error.
- With `pbc=True` a chain is always a `PeriodicSpinChain` H, with both sectors. In most cases
  you can use H itself: it takes the Hamiltonian of the parity of the state.
- `H.even` and `H.odd` act only on the states of their parity, 0 or 1, which is their
  attribute `parity`. `GaussianState.ground(H.odd)` is the lowest odd state, also without the
  argument `parity`: in 0.4.3 it could be the even vacuum. `ground_state_energy()` and
  `bogoliubov_matrices()` follow the same rule. A state of the other parity, or one without a
  definite parity, raises an error in `expect`, `evolve` and the solvers. So do jump operators
  that change the parity, and terms of different kinds in the same list. For fermions on a
  closed chain give `FermionicHamiltonian(A, B)`, which acts on all the states.
- `FermionicHamiltonian.copy()` is removed: a Hamiltonian cannot be modified. `copy.copy(H)`
  and `copy.deepcopy(H)` work.

`CorrelationFunctions`, `SuddenQuench`, `RampEvolution` and two functions for
the periodic chains are removed, and two models are renamed, without aliases.
`correlators`, `quantum_info`, `expect` and `GaussianState` are imported from
`freefermions`, and `sesolve` from `freefermions.dynamics`.

| Removed | Use instead |
|---|---|
| `XYHamiltonian`, `LongRangeKitaevHamiltonian` | `XYChain`, `LongRangeKitaevChain`, as in the table above |
| `parity_sector_hamiltonians(XYHamiltonian, L, ...)` | `H = XYChain(L, ..., pbc=True)`, then `H.even` and `H.odd` |
| `ground_state_energy_and_parity(XYHamiltonian, L, ...)` | `H.ground_state_energy()` for the ground state, and `E_even, E_odd = H.sector_energies()` for the two parities. `GaussianState.ground(H)` is the state, and its `parity_expectation` is 1 (even) or -1 (odd) |
| `corr = CorrelationFunctions(H, parity)`, or `CorrelationFunctions.from_hamiltonian(H, parity)` | `state = GaussianState.ground(H, parity)` |
| `CorrelationFunctions.from_bogoliubov(U, V)` | `GaussianState.from_correlations(V.conj() @ V.T, V.conj() @ U.T)` |
| `corr.L`, `corr.G`, `corr.F` | `state.L`, `state.G`, `state.F` |
| `corr.U`, `corr.V` | `H.bogoliubov_matrices(parity)`, only for a ground state. For a periodic chain `H.even.bogoliubov_matrices()`, or the same with `H.odd` |
| `corr.energy(H)` | `expect(H, state)` |
| `corr.xx_correlator_matrix()`, `corr.xx_correlator(i, j)` | `correlators.xx(state)`, `correlators.xx(state, i, j)` |
| `corr.zz_correlator_matrix()`, `corr.zz_correlator(i, j)` | `correlators.zz(state)`, `correlators.zz(state, i, j)` |
| `corr.magnetization_z()` | `correlators.magnetization_z(state)` |
| `corr.magnetization_x()` | none: it is zero in every state. For an ordered chain see `correlators.magnetization_x` |
| `corr.entanglement_entropy(l)` | `quantum_info.entropy_vn(state.ptrace(range(l)))` |
| `corr.entanglement_entropy_profile()` | `quantum_info.entropy_profile(state)` |
| `quench = SuddenQuench(H0, H1, parity)`, `quench.evolve_to(t)` | `state0 = GaussianState.ground(H0, parity)`, `state0.evolve(H1, t)` |
| `quench.energy()` | `expect(H1, state)` |
| `quench.set_post_quench_hamiltonian(H2)` | `state0.evolve(H2, t)` |
| `quench.time_series(times, observables)` | `sesolve(H1, state0, times, e_ops=e_ops)`, as below |
| `RampEvolution(H0, H1, T, schedule, parity)`, `ramp.evolve(dt, n)` | `sesolve([[H0, f0], [H1, f1]], state0, tlist)`, as below |

`FermionicHamiltonian` and `pfaffian` keep their names and arguments.

The five observables of `time_series`, and a ramp with the cosine schedule:

```python
e_ops = {
    "energy": H1,
    "occupation": lambda t, state: np.diag(state.G).real,
    "entropy": lambda t, state: quantum_info.entropy_profile(state),
    "mz": lambda t, state: correlators.magnetization_z(state),
    "xx": lambda t, state: correlators.xx(state),
}
result = sesolve(H1, state0, times, e_ops=e_ops)
energy = np.array(result.e_data["energy"])


def s(t):  # t / T for the linear schedule
    return (1 - np.cos(np.pi * t / T)) / 2


state = sesolve([[H0, lambda t: 1 - s(t)], [H1, s]], state0, [0, T]).final_state
```

What is different in the new functions:

- `tlist` begins with the time of the initial state, which was always 0, and its
  times must increase. `state0.evolve(H1, t)` accepts any time.
- A ramp has no `dt`: `sesolve` chooses the steps from the option `atol`, 1e-6 by
  default, which bounds the error at the last time. Its integrator is of fourth
  order instead of second. The results of a ramp change by the error of the old
  steps: with `dt = 0.05` this is typically between 1e-6 and 1e-4.
- With `e_ops` the states are not stored, as in QuTiP, and `final_state` is `None`:
  `options={"store_final_state": True}` keeps the last one. The times are in
  `result.times`.
- The progress bar is off by default: `options={"progress_bar": True}`.
- A single XX or ZZ correlation is a `float`, no longer a complex number. The
  arrays of a state are read-only.
- `entanglement_entropy(l)` was 0 for l = 0 and for l > L. Now `ptrace` raises a
  `ValueError` for a block without sites or with sites outside the chain. Negative
  sites and Hamiltonians of different sizes raise a `ValueError` too.
- `GaussianState.ground` accepts only `None`, 0 and 1 for `parity`. A different
  number, such as 2, gave the state with the parity opposite to that of the vacuum.

Other changes that can break a program:

- `U`, `V` and `bdg_eigenvectors` of a Hamiltonian can have other phases, and
  where several modes have the same energy they can be other combinations of
  these modes. With zero modes, the ground state without `parity` can then be
  another of the lowest states.
- An energy is set to zero below 2L times the machine precision times the largest
  energy, and no longer below 1e-14, which depended on the units.
- The models and `FermionicHamiltonian` check their arguments. A coupling of the
  wrong length raises a `ValueError` and not an `AssertionError`. An array of
  complex couplings, which lost its imaginary part, raises a `TypeError`.
  Infinite elements, and matrices without sites, raise a `ValueError`.
  `bogoliubov_matrices` accepts only `None`, 0 and 1, as `GaussianState.ground`.
- The arrays of a `FermionicHamiltonian` are read-only. After a change of `H.A` the
  energies and the modes were still those of the old matrix: change a copy of `A`
  or `B`, and build a new Hamiltonian.
- `use_style()` and the constants `PAPER`, `INK`, `GREY` and `RULE` of
  `freefermions.visualization` are removed. The colors of the curves are in the
  dictionary `COLORS`, and the look of the plots is that of matplotlib.

### Added

- `IsingChain(L, J, h, *, pbc=False)`, the transverse-field Ising chain.
- `FermionicHamiltonian.excitation_energies`, the energy of one excitation of each mode, twice
  the value in `energies`.
- `H.eigenenergies(eigvals=n)` and `H.eigenstates(eigvals=n)`, the lowest many-body levels
  and their states, with the names of QuTiP, for a `FermionicHamiltonian` and for a
  `PeriodicSpinChain`. `parity` keeps the states of one parity, and without `eigvals` they
  give all the levels of a short chain. `FermionicHamiltonian.excited_state(modes)` is the
  eigenstate with one excitation of each of these modes.
- `PeriodicSpinChain`, the Hamiltonian of a spin chain with periodic boundaries, which
  the models return with `pbc=True`. It holds the Hamiltonians of the two parity
  sectors, `even` and `odd`. `sector_energies()` gives their lowest energies, and
  `ground_state_energy()` the smaller one.
  `GaussianState.ground`, `GaussianSum.thermal` and the functions of `thermodynamics`
  give with it the exact results of the spins. `expect`, `evolve`, `sesolve` and
  `Floquet` use the Hamiltonian of the parity of the state, and so do `mcsolve` and
  `ssesolve` with dephasing only. Where the parity changes, as with loss and gain, it
  raises an error.
- `GaussianState`, a fermionic Gaussian state, pure or mixed, described by the
  covariance matrix of its Majorana operators. The constructors are `ground`,
  `thermal`, `from_correlations`, `from_covariance` and `random`. The state has
  its purity, parity and `overlap` with another state, the partial trace `ptrace`
  and the evolution `evolve`. It cannot be modified. `ptrace` gives a warning for
  sites that are not neighbors: the result is the state of the fermions, and not in
  general that of the spins.
- `FermionicHamiltonian(A)`, without B, is a Hamiltonian without pairing terms.
- `GaussianSum`, a weighted sum of a few Gaussian operators, for states that are
  not Gaussian. `GaussianSum.thermal(H, beta)` is the thermal state of
  a periodic spin chain, with both parity sectors, and
  `GaussianSum.mixture(states, probabilities)` a mixture of Gaussian states. `xx`,
  `yy`, `zz`, `magnetization_z` and `expect` accept it, and it has `ptrace` and
  `evolve`.
- `expect(oper, state)`, the expectation value of a quadratic observable, and the
  functions `xx`, `yy`, `zz` and `magnetization_z` in `freefermions.correlators`.
  `xx(state, i)` and `yy(state, i)` give the correlations of one site with all the others.
- `correlators.magnetization_x` and `magnetization_y`, the magnetization of an open
  chain whose direction is chosen by a field on the last site, `edge_hx` and `edge_hy`,
  in its ground state and during the evolution with any Hamiltonian that `sesolve`
  accepts. Without the field they are zero, with a warning if the chain looks ordered.
- `freefermions.quantum_info`: von Neumann and Rényi entropies, mutual
  information, entanglement spectrum, fidelity, and the entropies of the first l
  sites.
- `quantum_info.entropy_renyi_spin(state, sel, alpha=2)`, the Rényi entropy of order 2 of
  the spins of any sites, such as two separate blocks, where the entropy of the fermions
  is different.
- `quantum_info.entropy_relative(state1, state2)`, the relative entropy of two
  states, with the name and the arguments of QuTiP.
- `quantum_info.entanglement_hamiltonian(state)`, the `FermionicHamiltonian` H_E of
  a reduced state exp(-H_E) / Z.
- `quantum_info.quantum_fisher_information(state_or_H, H1, *, beta=np.inf)`, how
  quickly a state changes with θ: `(state, H1)` for exp(-i H1 θ) ρ exp(i H1 θ),
  `(H, H1)` for the ground state of H + θ H1, and `(H, H1, beta=beta)` for its
  thermal state.
- `quantum_info.stabilizer_entropy(state, alpha=1, *, shots=1000, rng=None)`, the
  stabilizer Rényi entropy of order 1 or 2, a measure of the magic of a pure state.
  It is computed by sampling, and returned with its statistical error. It accepts
  mixed states and blocks of sites too.
- `freefermions.thermodynamics`: `log_partition_function`, free energy, internal
  energy and entropy of the whole chain, and specific heat per site, at any
  temperature, also for a periodic spin chain.
- `freefermions.dynamics`, with the interface of the solvers of QuTiP and
  Hamiltonians that can depend on time:
    - `sesolve`, the evolution of a closed system;
    - `mesolve` and `steadystate`, open systems with loss and gain of fermions;
    - `mcsolve`, quantum trajectories, also with a spin on any site that jumps from
      down to up and with dephasing;
    - `ssesolve`, trajectories of a chain whose occupations are measured
      continuously, with the measured currents;
    - `fermion_loss`, `fermion_gain`, `spin_raising` and `dephasing`, the jump
      operators of one site, all with the arguments `(site, rate)`.
- `Floquet(H, T)`: propagator and quasienergies of a periodic drive, and its
  eigenstates `eigenstate(modes)`.
- `freefermions.measurement`: the measurement of the occupation of a site,
  projective or weak with the argument `strength`, random configurations of all the
  sites, and `full_counting_statistics(state, sel=None)`, the exact probabilities of the
  number of fermions, that is of spins down, on any sites.
- In the documentation, a guide with pages of examples for each topic, pages on
  the solvers with the equations they solve, the derivation of all the formulas, a
  page with the validation against exact results, and one for the users of QuTiP.
- Eight complete studies among the examples, each compared with a known result:
  annealing, critical exponents, entropy after a quench, current in an open chain,
  kicked chain, periodic drive, quasiperiodic chain and monitored chain.

### Changed

- numba and scipy are now dependencies, so `pip install freefermions` gives the
  compiled and parallel code. The installation is larger, and the first call of
  each compiled function takes up to a few seconds. The extra `fast` is empty and
  kept, so `freefermions[fast]` still installs. Without numba the same code runs
  on numpy.
- The XX matrix costs O(L^4) in place of O(L^5): for each first site, one
  elimination gives the Pfaffians of all the pairs. For L = 200 it takes 0.03 s in
  place of 9 s. Where the pivots are too small the Pfaffians are computed one by
  one, as before.
- For L = 100 and 200 the modes of the models are six or seven times faster, the
  entropy profile of a pure state seven to twelve times, and the correlation of two
  distant sites about three times.
- If A is not exactly Hermitian, or B not exactly antisymmetric, the Hermitian
  part of A and the antisymmetric part of B are used, and no longer the lower
  triangle.
- The couplings and the field of the models can be any real numbers, also from
  numpy.
- `FermionicHamiltonian(A, B)` accepts nested lists too.
- The colormap `freefermions.visualization.olive` starts from white.

### Fixed

- When three or more energies were very small and of very different sizes, the
  smallest ones could be wrong, by up to 4e-13 of the largest energy.
- On macOS the diagonalization failed for chains of about 1500 sites or more,
  and for some smaller ones where all the energies are equal, such as
  `XYChain(640, 1.0, 0.0, 0.0, pbc=True).even`.
- The check that A is Hermitian and B antisymmetric accepted any matrix with
  elements of about 1e-9. The tolerance is now relative to the largest element.
- `import freefermions` failed when numba was installed but did not load, and
  when no folder was writable for the compiled code. In the first case the numpy
  version now runs, with a warning, and in the second the code is compiled in
  every process.
- On macOS the process could stop when several Python threads computed XX
  matrices or entropy profiles at the same time. These calls now run one at a
  time, and in a process started with `fork` they use one core.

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
