# Contributing

Bug reports, questions and ideas are welcome in the
[issues](https://github.com/alessandro-santini/freefermions/issues). For a bug, add a short script
that shows it.

Pull requests are welcome too, one for each subject, into `main`. Before you write a new feature, open
an issue, so that we can agree on its interface.

## Setup

The project uses [uv](https://docs.astral.sh/uv/).

```bash
uv sync                     # library, test and lint tools
uv run pre-commit install   # once: lint and format on every commit
```

## Checks

```bash
uv run pytest
uv run ruff check
uv run ruff format --check
uvx --with numpy mypy src   # without numpy most types are not checked
uv run pytest --doctest-modules src/freefermions   # the examples of the docstrings
```

These commands use the code compiled with numba. Without numba the same code runs on numpy, and it
must pass the same tests:

```bash
uv sync --no-install-package numba --no-install-package llvmlite
uv run --no-sync pytest     # without --no-sync, uv installs numba again
uv sync                     # back to numba
```

The CI runs both on Python 3.12 and 3.14, and once with numpy 1.26, the oldest version accepted.

## Documentation

```bash
uv sync --group docs
uv run jupyter nbconvert --to markdown examples/*.ipynb --output-dir docs/example
uv run zensical build --strict   # or: uv run zensical serve
```

Run these commands in the root of the repository: `nbconvert` finds there the folder `markdown/`, whose
template puts the code of the plots in closed blocks. In a notebook give the tag `plot` to a cell that
only draws, and import matplotlib there. In a page of the guide the plot goes in a
`<details class="plot-code" markdown="1">`.

The pages of the notebooks in `examples/` show the outputs stored in the notebooks. After a change,
run the notebook again:

```bash
uv sync --group examples
uv run jupyter nbconvert --to notebook --execute --inplace examples/validation.ipynb
```

Each page begins with its `description`, one sentence for the search engines and for the previews of
the links. That of a notebook is in its metadata.

After the build, `uv run python scripts/llms.py` adds to `site/` the same pages in Markdown, for
language models: `llms.txt`, `llms-api.txt`, `llms-full.txt` and an `index.md` for each page.
Nothing in them is written by hand.

The pages load MathJax and the fonts from `docs/vendor/`, and not from other sites. The files are
those of the npm packages `mathjax`, `@fontsource-variable/inter` and
`@fontsource-variable/jetbrains-mono`: to update them, copy the same files from a newer version.

## Conventions

They are the same in the code, in the docstrings and in the
[theory pages](https://alessandrosantini.dev/freefermions/theory/), and they do not change.

- H = sum_ij A_ij (c†_i c_j - c_j c†_i) + sum_ij (B_ij c†_i c†_j + B*_ij c_j c_i)
  = sum_k ε_k (2 n_k - 1), with A Hermitian and B antisymmetric. One excitation costs 2 ε_k, and
  `energies` holds ε_k, and `excitation_energies` 2 ε_k.
- c_i = (prod_{k<i} Z_k) σ^+_i, with Z_i = 1 - 2 c†_i c_i: a spin down is a fermion.
- The parity is P = prod_i Z_i. `parity=0` is the even sector, P = 1, and `parity=1` the odd one,
  P = -1. With periodic boundaries the Hamiltonian depends on the parity: a sector, `H.even` or
  `H.odd`, acts only on the states of its parity, and with other states there is an error.
- G[i, j] = <c†_j c_i> and F[i, j] = <c_j c_i>.
- The Majorana operators are a_j = c_j + c†_j and b_j = i (c†_j - c_j), in the order
  (a_0, b_0, a_1, b_1, ...). The covariance matrix M is defined by <γ_m γ_n> = δ_mn + i M_mn.
- In the time evolution ħ = 1. The entropies use the natural logarithm.
- A quantity that exists in QuTiP has the same name and the same order of the arguments. QuTiP is
  used only in the tests and in the examples: the library does not import it.

## What a change needs

- **Tests** that compare with exact diagonalization on small chains; `tests/exact.py` has the
  tools. Use random complex A and B: with real uniform chains a wrong sign or a missing transpose
  can go unnoticed. If a test fails, do not change its tolerance or its expected value.
- **A docstring** for each public function, in the numpy style: the formula, the limits of validity,
  the cost in L and a short example. The function also goes in the page of its topic in `docs/api/`, and in the list in `docs/api.md`.
- **The derivation** of each new formula, in the page of its subject in `docs/theory/`, in the
  notation of the other pages.
- **An entry** in `CHANGELOG.md`, under "Unreleased", a section to add at the top if it is not there.
