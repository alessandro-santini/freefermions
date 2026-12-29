# freefermions

Free-fermion (Gaussian) states of spin chains in Python: ground states, correlations, entanglement
and dynamics from L x L matrices. The core needs only numpy; numba is an optional accelerator.
The formulas are in `docs/theory.md`.

## Commands

```bash
uv sync                      # numpy code path (add --extra fast for the numba one)
uv run ruff check
uv run ruff format --check
uvx mypy src
uv run pytest                # run it both after `uv sync` and after `uv sync --extra fast`
```

Documentation, the same steps as `.github/workflows/docs.yml`:

```bash
uv sync --group docs
uv run jupyter nbconvert --to markdown examples/*.ipynb --output-dir docs/example
uv run zensical build --strict
```

`uv sync` without the extra goes back to the numpy path. `freefermions.correlators.HAVE_NUMBA`
tells which one is active.

## Conventions: do not change them

- H = sum_ij A_ij (c†_i c_j - c_j c†_i) + sum_ij (B_ij c†_i c†_j + B*_ij c_j c_i)
  = sum_k e_k (2 n_k - 1), with A Hermitian and B antisymmetric. One excitation costs 2 e_k, and
  `energies` holds e_k.
- h = [[A, B], [-B*, -A*]] is the BdG matrix (`bdg_matrix`).
- c_i = (prod_{k<i} Z_k) sigma^+_i, Z_i = 1 - 2 c†_i c_i, P = prod_i Z_i. A spin down is a fermion.
- G[i,j] = <c†_j c_i>, F[i,j] = <c_j c_i>.
- Majoranas a_j = c_j + c†_j, b_j = i(c†_j - c_j), interleaved (a_0, b_0, a_1, b_1, ...).
- Covariance M: <g_m g_n> = delta_mn + i M_mn, real and antisymmetric.
- Evolution: hbar = 1, C(t) = W C W† with C = <Psi Psi†>, Psi = (c, c†), W = exp(-2i h t).
- parity 0 is even (P = +1), parity 1 is odd. With periodic boundaries H depends on the parity.
- Entropies use the natural logarithm.
- When QuTiP has the same quantity, use its name and argument order. QuTiP is a dependency of the
  tests only: never import it in `src/`.

## Working rules

- Tests compare with exact diagonalization on small chains (`tests/exact.py`). Use random complex A
  and B: real uniform chains hide sign and transposition errors.
- Never loosen a tolerance or change an expected value to make a test pass.
- Public functions have numpy-style docstrings. New ones also go in `docs/api.md`, their derivation
  in `docs/theory.md`, and an entry under `## Unreleased` in `CHANGELOG.md`.
- Development happens on `qutip-alignment`: one branch and one PR per phase into it, never into
  `main`. The tracking issue on GitHub holds the state of the work and the decisions taken.
