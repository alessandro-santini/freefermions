import exact
import numpy as np
import pytest

from freefermions import GaussianState, XYHamiltonian, ground_state_energy_and_parity
from freefermions.correlators import xx, zz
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
    E0, _, parity = ground_state_energy_and_parity(XYHamiltonian, L, Jx, Jy, hz, pbc=pbc)
    H = XYHamiltonian(L, Jx, Jy, hz, parity=parity, pbc=pbc)
    state = GaussianState.ground(H, parity=parity)

    E0_exact, psi = exact.ground_state(exact.xy_hamiltonian(L, Jx, Jy, hz, pbc))
    XX_exact, ZZ_exact = exact.correlators(psi, L)

    assert abs(E0 - E0_exact) < tol * abs(E0_exact)
    assert np.abs(xx(state) - XX_exact).max() < tol
    assert np.abs(zz(state) - ZZ_exact).max() < tol


@pytest.mark.parametrize("hz", [0.5, 1.5], ids=["ordered", "disordered"])
def test_entanglement_entropy_matches_exact_diagonalization(hz):
    state = GaussianState.ground(XYHamiltonian(L, 1.0, 0.0, hz, pbc=False))
    _, psi = exact.ground_state(exact.xy_hamiltonian(L, 1.0, 0.0, hz, pbc=False))
    expected = [exact.entropy(psi, ell) for ell in range(1, L)]

    assert np.allclose(entropy_profile(state), expected, atol=1e-8)
    assert np.isclose(entropy_vn(state.ptrace(range(L // 2))), expected[L // 2 - 1], atol=1e-8)
