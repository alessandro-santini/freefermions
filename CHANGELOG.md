# Changelog

## Unreleased

### Added

- A project logo in `docs/images/`, with light and dark variants, shown at the
  top of the README and of the documentation index.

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
