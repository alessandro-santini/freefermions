"""The recipes of the guide, run as they are written on shorter chains, against exact results."""

import re

import exact
import numpy as np
import pytest
import qutip as qt
from test_guide import GUIDE
from test_states import close

import freefermions as ff
from freefermions.correlators import magnetization_x

L = 6
X, Y, Z = (exact.site_ops(op, L) for op in (qt.sigmax(), qt.sigmay(), qt.sigmaz()))


def recipe(title, page="recipes", names=None):
    """
    The names defined by a section of a page, after `names` or the first block.

    The chain has L sites, and J and h are different where the page gives both.
    """
    text = (GUIDE / f"{page}.md").read_text(encoding="utf-8")
    section = re.search(rf"^## {title}\n(.*?)(?=^## |\Z)", text, re.M | re.S).group(1)
    if names is None:
        section, names = text.split("\n## ")[0] + section, {}
    for block in re.findall(r"^```python\n(.*?)^```", section, re.M | re.S):
        block = block.replace("J, h = 1.0, 1.0", "J, h = 1.3, 0.7")
        exec(re.sub(r"^L = \d+$", f"L = {L}", block, flags=re.M), names)
    assert names["L"] == L
    return names


def exact_halves(J, h):
    """The state with the left half at the temperature 2 and the right one at 0.5."""
    half = exact.xy_hamiltonian(L // 2, J, 0, h, pbc=False)
    return qt.tensor(exact.thermal_state(half, 1 / 2), exact.thermal_state(half, 1 / 0.5))


def test_two_halves_at_different_temperatures():
    names = recipe("Two halves at different temperatures")
    rho = exact_halves(1.3, 0.7)
    H = exact.xy_hamiltonian(L, 1.3, 0, 0.7, pbc=False)
    assert close(names["state0"].covariance, exact.covariance(rho, L))
    assert close(names["blocks"].covariance, exact.covariance(rho, L))
    U = (-10j * H).expm()
    assert close(names["later"].covariance, exact.covariance(U * rho * U.dag(), L))


def test_energy_current():
    names = recipe("Energy current through a bond")
    J, h, i = 1.3, 0.7, L // 2 - 1
    H = exact.xy_hamiltonian(L, J, 0, h, pbc=False)
    right = -h * Z[L - 1] - sum(J * X[j] * X[j + 1] + h * Z[j] for j in range(i + 1, L - 1))
    current = 1j * (H * right - right * H)
    assert close(current.full(), (2 * J * h * X[i] * Y[i + 1]).full())
    rho = exact_halves(J, h)
    for t, value in list(zip(names["times"], names["result"].expect[0], strict=True))[::5]:
        U = (-1j * t * H).expm()
        assert close(value, qt.expect(current, U * rho * U.dag()))


def assert_sectors(H, H_exact):
    """The two sectors of H are the exact Hamiltonian on the states of their parity."""
    parity = qt.tensor([qt.sigmaz()] * L).diag().real
    for sector, sign in ((H.even, 1), (H.odd, -1)):
        block = np.ix_(parity == sign, parity == sign)
        assert close(
            exact.quadratic_hamiltonian(sector.A, sector.B).full()[block], H_exact.full()[block]
        )


def test_periodic_spin_chain_with_your_own_couplings():
    names = recipe("Periodic spin chain with your own couplings")
    H = 0
    for i in range(L):
        j = (i + 1) % L
        H += names["D"] * (X[i] * Y[j] - Y[i] * X[j]) - names["h"] * Z[i]
    assert_sectors(names["H"], H)


@pytest.mark.parametrize("term", ["xx", "yy", "xy", "yx", "z"])
def test_table_of_the_products_of_pauli_matrices(term):
    text = (GUIDE / "recipes.md").read_text(encoding="utf-8")
    second = rf" \sigma^{term[1]}_{{i+1}}" if len(term) == 2 else ""
    row = rf"| $\sigma^{term[0]}_i{second}$ | "
    entries = text.split(row)[1].split("\n")[0]
    a, b = (complex(eval(cell.split("`")[1])) for cell in entries.split("|")[:2])
    g = np.random.default_rng(0).normal(size=L)
    paulis = {"x": X, "y": Y, "z": Z}
    H, sectors = 0, []
    for i in range(L):
        product = paulis[term[0]][i]
        H += g[i] * (product * paulis[term[1]][(i + 1) % L] if second else product)
    for boundary in (-1, 1):
        A, B = np.zeros((2, L, L), dtype=complex)
        if second:
            for i in range(L):
                factor = g[i] * (boundary if i == L - 1 else 1)
                j = (i + 1) % L
                A[i, j], A[j, i] = factor * a, factor * np.conj(a)
                B[i, j], B[j, i] = factor * b, -factor * b
        else:
            A += np.diag(g * a)
        sectors.append(ff.FermionicHamiltonian(A, B))
    assert_sectors(ff.PeriodicSpinChain(*sectors), H)


def test_start_from_spins_along_x():
    names = {"IsingChain": ff.IsingChain, "magnetization_x": magnetization_x}
    recipe("Start from spins along x", "correlations", names)
    H = exact.xy_hamiltonian(L, 1.0, 0, names["H"].A[0, 0].real, pbc=False)
    psi = qt.tensor([(qt.basis(2, 0) + qt.basis(2, 1)).unit()] * L)
    states = [exact.evolve(H, psi, t) for t in names["times"]]
    assert close(names["mx"], np.array([qt.expect(op, states) for op in X]).T)
    assert close(names["mx"][0], 1)


def test_chosen_momenta():
    names = recipe("Fill chosen momenta")
    c = exact.fermion_ops(L)
    psi = qt.tensor([qt.basis(2, 0)] * L)  # no fermions
    for k in names["k"]:
        psi = sum(np.exp(1j * k * j) * c[j].dag() for j in range(L)) / np.sqrt(L) * psi
    assert close(psi.norm(), 1)
    G = [[qt.expect(c[j].dag() * c[i], psi) for j in range(L)] for i in range(L)]
    assert close(names["state"].G, G) and close(names["state"].F, 0)
