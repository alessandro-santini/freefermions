import exact
import numpy as np
import pytest

from freefermions import GaussianState, IsingChain, XYChain, ground_state_energy_and_parity
from freefermions.correlators import xx, yy, zz
from freefermions.quantum_info import entropy_profile, entropy_vn

L = 8

# (Jx, Jy, hz, pbc, tolerance)
CASES = {
    "tfim-pbc": (1.0, 0.0, 0.5, True, 1e-10),
    "xx-pbc": (1.0, 1.0, 0.3, True, 1e-10),
    "tfim-obc": (1.0, 0.0, 0.5, False, 1e-10),
    "tfim-critical": (1.0, 0.0, 1.0, True, 1e-8),
}


@pytest.mark.parametrize("Jx, Jy, hz, pbc, tol", CASES.values(), ids=CASES.keys())
def test_energy_and_correlators_match_exact_diagonalization(Jx, Jy, hz, pbc, tol):
    E0, _, parity = ground_state_energy_and_parity(XYChain, L, Jx, Jy, hz, pbc=pbc)
    H = XYChain(L, Jx, Jy, hz, parity=parity if pbc else None, pbc=pbc)
    state = GaussianState.ground(H, parity=parity)

    E0_exact, psi = exact.ground_state(exact.xy_hamiltonian(L, Jx, Jy, hz, pbc))
    XX_exact, ZZ_exact = exact.correlators(psi, L)

    assert abs(E0 - E0_exact) < tol * abs(E0_exact)
    assert np.abs(xx(state) - XX_exact).max() < tol
    assert np.abs(zz(state) - ZZ_exact).max() < tol


def test_yy_of_the_critical_ising_chain():
    # Infinite chain: eqs. (248) and (249) of Mbeng, Russomanno and Santoro, arXiv:2009.09208
    expected = []
    for n in range(1, 9):
        i, j = np.indices((n, n))
        expected.append(np.linalg.det(-2 / np.pi / (1 + 2 * (i - j + 1))))
    small, large = (
        yy(GaussianState.ground(IsingChain(size, 1.0, 1.0, pbc=True)))[0, 1:9]
        for size in (100, 200)
    )
    # a ring of L sites differs from the infinite chain by O(1/L^2): this removes the first term
    assert np.allclose((4 * large - small) / 3, expected, rtol=0, atol=1e-6)


@pytest.mark.parametrize("hz", [0.5, 1.5], ids=["ordered", "disordered"])
def test_entanglement_entropy_matches_exact_diagonalization(hz):
    state = GaussianState.ground(XYChain(L, 1.0, 0.0, hz, pbc=False))
    _, psi = exact.ground_state(exact.xy_hamiltonian(L, 1.0, 0.0, hz, pbc=False))
    expected = [exact.entropy(psi, ell) for ell in range(1, L)]

    assert np.allclose(entropy_profile(state), expected, atol=1e-8)
    assert np.isclose(entropy_vn(state.ptrace(range(L // 2))), expected[L // 2 - 1], atol=1e-8)
