import numpy as np
import pytest

import exact
from freefermions import (
    CorrelationFunctions,
    XYHamiltonian,
    ground_state_energy_and_parity,
)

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
    corr = CorrelationFunctions(XYHamiltonian(L, Jx, Jy, hz, parity=parity, pbc=pbc), parity=parity)

    E0_exact, psi = exact.ground_state(exact.xy_hamiltonian(L, Jx, Jy, hz, pbc))
    XX_exact, ZZ_exact = exact.correlators(psi, L)

    assert abs(E0 - E0_exact) < tol * abs(E0_exact)
    assert np.abs(corr.xx_correlator_matrix() - XX_exact).max() < tol
    assert np.abs(corr.zz_correlator_matrix() - ZZ_exact).max() < tol


@pytest.mark.parametrize("hz", [0.5, 1.5], ids=["ordered", "disordered"])
def test_entanglement_entropy_matches_exact_diagonalization(hz):
    corr = CorrelationFunctions(XYHamiltonian(L, 1.0, 0.0, hz, pbc=False))
    _, psi = exact.ground_state(exact.xy_hamiltonian(L, 1.0, 0.0, hz, pbc=False))
    expected = [exact.entropy(psi, ell) for ell in range(1, L)]

    assert np.allclose(corr.entanglement_entropy_profile(), expected, atol=1e-8)
    assert np.isclose(corr.entanglement_entropy(L // 2), expected[L // 2 - 1], atol=1e-8)
    assert corr.entanglement_entropy(0) == 0.0
    assert corr.entanglement_entropy(L) == 0.0


def test_alternative_constructors_agree_with_the_default_one():
    H = XYHamiltonian(L, 1.0, 0.4, 0.7, pbc=False)
    reference = CorrelationFunctions(H)
    for corr in (
        CorrelationFunctions.from_hamiltonian(H),
        CorrelationFunctions.from_bogoliubov(H.U, H.V),
    ):
        assert corr is not reference
        assert np.array_equal(corr.G, reference.G) and np.array_equal(corr.F, reference.F)


def test_x_magnetization_vanishes_even_in_the_ordered_phase():
    corr = CorrelationFunctions(XYHamiltonian(L, 1.0, 0.0, 0.2, pbc=False))
    assert np.array_equal(corr.magnetization_x(), np.zeros(L))
    assert corr.xx_correlator(0, L - 1).real > 0.5  # ... while the order shows up in XX
