import numpy as np
import pytest

from freefermions import IsingHamiltonian, KitaevLongRange, both_parity_sectors


@pytest.mark.parametrize("normalize", [True, False])
def test_kitaev_with_large_exponent_is_the_nearest_neighbour_ising_chain(normalize):
    L, h = 10, 0.7
    kitaev = KitaevLongRange(L, h, alpha=60.0, pbc=False, normalize=normalize)
    ising = IsingHamiltonian(L, 1.0, 0.0, h, pbc=False)

    assert np.allclose(kitaev.A, ising.A, atol=1e-12)
    assert np.allclose(kitaev.B, ising.B, atol=1e-12)
    assert np.isclose(kitaev.ground_state_energy(), ising.ground_state_energy())


@pytest.mark.parametrize("alpha", [0.5, 1.5, 3.0])
@pytest.mark.parametrize("pbc", [True, False])
def test_kitaev_matrices_have_the_required_symmetries(alpha, pbc):
    H = KitaevLongRange(8, 0.4, alpha, pbc=pbc)
    assert np.allclose(H.A, H.A.conj().T)
    assert np.allclose(H.B, -H.B.T)


def test_parity_sectors_differ_only_with_periodic_boundaries():
    even, odd = both_parity_sectors(IsingHamiltonian, 8, 1.0, 0.0, 0.5, pbc=True)
    assert not np.allclose(even.A, odd.A)

    even, odd = both_parity_sectors(IsingHamiltonian, 8, 1.0, 0.0, 0.5, pbc=False)
    assert np.allclose(even.A, odd.A) and np.allclose(even.B, odd.B)
