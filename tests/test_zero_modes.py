"""States of Hamiltonians with zero or almost-zero quasiparticle energies."""

import numpy as np
import pytest

from freefermions import CorrelationFunctions, FermionicHamiltonian, XYHamiltonian

CASES = {
    "XX ring, two zero modes": XYHamiltonian(6, 1.0, 1.0, 0.0, parity=0),
    "XX ring, odd sector": XYHamiltonian(8, 1.0, 1.0, 0.0, parity=1),
    "two open Ising chains": XYHamiltonian(
        9, np.array([1, 1, 1, 1, 0, 1, 1, 1, 1]), 0.0, 0.0, pbc=False
    ),
    "ring with one cut bond": XYHamiltonian(9, np.array([1, 1, 1, 1, 0, 1, 1, 1, 1]), 0.0, 0.0),
    "Hamiltonian in small units": XYHamiltonian(12, 1e-8, 0.0, 1.5e-8, pbc=False),
    "H = 0": FermionicHamiltonian(np.zeros((4, 4)), np.zeros((4, 4))),
    "edge mode, energy 1e-7": XYHamiltonian(20, 1.0, 0.0, 0.5, pbc=False),
    "edge mode, energy 1e-10": XYHamiltonian(32, 1.0, 0.0, 0.5, pbc=False),
    "edge mode, energy 1e-13": XYHamiltonian(44, 1.0, 0.0, 0.5, pbc=False),
}


@pytest.mark.parametrize("H", CASES.values(), ids=CASES.keys())
def test_quasiparticles_are_fermions(H):
    """The Bogoliubov transformation is unitary and diagonalizes H."""
    W = np.block([[H.U, H.V.conj()], [H.V, H.U.conj()]])
    np.testing.assert_allclose(W.conj().T @ W, np.eye(2 * H.L), atol=1e-10)

    modes = np.vstack([H.U, H.V])
    np.testing.assert_allclose(H.bdg_matrix @ modes, modes * H.energies, atol=1e-10)
    assert CorrelationFunctions(H).energy(H) == pytest.approx(H.ground_state_energy())
