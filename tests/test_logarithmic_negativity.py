"""Fermionic logarithmic negativity against exact fermionic partial transpose on small chains."""

import exact
import numpy as np
import pytest
from test_states import close, exact_hamiltonian, random_hamiltonian, some_states

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    GaussianSum,
    PeriodicSpinChain,
    XYChain,
)
from freefermions import quantum_info as qi


def exact_fermionic_partial_transpose(rho, selA, selB, L):
    """
    Exact fermionic partial transpose R_B on the reduced fermionic state of `selA + selB`.

    In the Majorana basis of the kept sites, each Majorana operator belonging to `selB` is
    multiplied by i while keeping the order of the product.
    """
    ordered = sorted([*np.atleast_1d(selA).tolist(), *np.atleast_1d(selB).tolist()])
    in_b = [site in set(np.atleast_1d(selB).tolist()) for site in ordered]
    ell = len(ordered)
    reduced = exact.fermionic_ptrace(rho, ordered, L).full()
    g = [op.full() for op in exact.majorana_ops(ell)]
    transformed = np.zeros_like(reduced, dtype=complex)
    for bits in range(1 << (2 * ell)):
        if bits.bit_count() % 2:
            continue
        product = np.eye(1 << ell, dtype=complex)
        count_b = 0
        for m in range(2 * ell):
            if (bits >> m) & 1:
                product = product @ g[m]
                if in_b[m // 2]:
                    count_b += 1
        weight = np.trace(reduced @ product.conj().T) / (1 << ell)
        transformed += weight * (1j**count_b) * product
    return transformed


def exact_fock_partial_time_reversal(rho_ab_mat, n_a, n_b):
    """
    Shapourian, Shiozaki and Ryu (PRB 95, 165101, Eq. 8) occupation-basis definition of R_B on
    |n_A, n_B><m_A, m_B|, with the n_a modes of A ordered before the n_b modes of B.
    """
    dim_a, dim_b = 1 << n_a, 1 << n_b
    tensor = rho_ab_mat.reshape(dim_a, dim_b, dim_a, dim_b)
    count_a = [i.bit_count() for i in range(dim_a)]
    count_b = [i.bit_count() for i in range(dim_b)]
    out = np.zeros_like(tensor, dtype=complex)
    for ia in range(dim_a):
        for jb in range(dim_b):
            for ka in range(dim_a):
                for lb in range(dim_b):
                    t1, t2 = count_a[ia], count_b[jb]
                    b1, b2 = count_a[ka], count_b[lb]
                    if (t1 + t2 + b1 + b2) % 2 != 0:
                        continue
                    two_phi = (
                        t2 * (t2 + 2)
                        + b2 * (b2 + 2)
                        + 2 * (b1 * b2 + t1 * t2 + t2 * b2 + (t1 + b1) * (t2 + b2))
                    )
                    out[ia, lb, ka, jb] = tensor[ia, jb, ka, lb] * (1j ** (two_phi % 4))
    return out.reshape(1 << (n_a + n_b), 1 << (n_a + n_b))


@pytest.mark.parametrize(
    "L, selA, selB",
    [
        (2, 0, 1),
        (3, [0], [2]),
        (4, [0, 1], [2, 3]),
        (4, [0, 2], [1]),
        (4, [1], [0, 3]),
        (5, [0, 2], [1, 4]),
    ],
)
def test_logarithmic_negativity_matches_exact_fermionic_partial_transpose(L, selA, selB):
    H = random_hamiltonian(L, seed=L + 3)
    Hex = exact_hamiltonian(H)
    pairs = [
        *some_states(L),
        (GaussianState.ground(H, 0), exact.lowest_state_by_parity(Hex, L, 0).proj()),
        (GaussianState.thermal(H, 0.7), exact.thermal_state(Hex, 0.7)),
        (
            GaussianState.random(L, pure=False, rng=L),
            exact.gaussian_state(GaussianState.random(L, pure=False, rng=L).covariance),
        ),
    ]
    for state, rho in pairs:
        transformed = exact_fermionic_partial_transpose(rho, selA, selB, L)
        expected = float(np.log(np.linalg.svd(transformed, compute_uv=False).sum()))
        for base in (np.e, 2):
            value = qi.logarithmic_negativity(state, selA, selB, base)
            assert isinstance(value, float) and value >= 0.0
            assert close(value, expected / np.log(base), 1e-11)
        assert close(
            qi.logarithmic_negativity(state, selA, selB),
            qi.logarithmic_negativity(state, selB, selA),
            1e-12,
        )


def test_majorana_partial_transpose_agrees_with_fock_occupation_definition():
    state = GaussianState.random(4, pure=False, rng=11)
    rho = exact.gaussian_state(state.covariance)
    majorana_pt = exact_fermionic_partial_transpose(rho, [0, 1], [2, 3], 4)
    fock_pt = exact_fock_partial_time_reversal(rho.full(), 2, 2)
    s_maj = np.linalg.svd(majorana_pt, compute_uv=False)
    s_fock = np.linalg.svd(fock_pt, compute_uv=False)
    assert close(s_maj, s_fock, 1e-12)


@pytest.mark.parametrize(
    "L, selA",
    [
        (2, [0]),
        (5, range(2)),
        (6, [0, 2, 5]),
        (40, range(15)),
    ],
)
def test_pure_state_complementary_blocks_reduce_to_renyi_half(L, selA):
    H, H1 = random_hamiltonian(L, seed=L), random_hamiltonian(L, seed=L + 20)
    selB = [site for site in range(L) if site not in set(selA)]
    ground = GaussianState.ground(H, parity=0)
    for pure in (ground, ground.evolve(H1, 1.1)):
        expected = qi.entropy_renyi(pure.ptrace(selA), 0.5)
        assert close(qi.logarithmic_negativity(pure, selA, selB), expected, 1e-11)


def test_product_states_and_infinite_temperature_have_zero_negativity():
    H_a, H_b = random_hamiltonian(3, seed=1), random_hamiltonian(2, seed=2)
    A = np.block([[H_a.A, np.zeros((3, 2))], [np.zeros((2, 3)), H_b.A]])
    B = np.block([[H_a.B, np.zeros((3, 2))], [np.zeros((2, 3)), H_b.B]])
    H_prod = FermionicHamiltonian(A, B)
    for state in (
        GaussianState.ground(H_prod, parity=0),
        GaussianState.thermal(H_prod, 0.9),
        GaussianState.thermal(random_hamiltonian(5, seed=4), 0.0),
    ):
        assert close(qi.logarithmic_negativity(state, range(3), range(3, 5)), 0.0, 1e-12)


def test_fermionic_negativity_differs_from_spin_partial_transpose_negativity():
    H = random_hamiltonian(4, seed=9)
    state = GaussianState.thermal(H, 0.8)
    rho = exact.thermal_state(exact_hamiltonian(H), 0.8)
    fermionic = qi.logarithmic_negativity(state, [0, 1], [2, 3])
    # Standard spin partial transpose on sites [2, 3]
    mat = rho.full().reshape(4, 4, 4, 4).transpose(0, 3, 2, 1).reshape(16, 16)
    spin_neg = float(np.log(np.linalg.svd(mat, compute_uv=False).sum()))
    assert abs(fermionic - spin_neg) > 1e-3


def test_long_chain_thermal_and_ground_states():
    H = XYChain(120, 1.0, 0.3, 1.0, pbc=False)
    ground = GaussianState.ground(H)
    assert close(
        qi.logarithmic_negativity(ground, range(40), range(40, 120)),
        qi.entropy_renyi(ground.ptrace(range(40)), 0.5),
        1e-10,
    )
    values = [
        qi.logarithmic_negativity(GaussianState.thermal(H, beta), range(30, 50), range(55, 75))
        for beta in (0.1, 1.0, 5.0)
    ]
    assert values[0] <= values[1] <= values[2]


@pytest.mark.parametrize(
    "selA, selB, error, message",
    [
        ([], [1], ValueError, "selA must hold at least one"),
        ([1], range(0), ValueError, "selB must hold at least one"),
        ([0, 1], [1, 2], ValueError, "in common"),
        (1, 1, ValueError, "in common"),
        ([0, 0], [1], ValueError, "selA holds repeated"),
        ([0], [4], ValueError, "selB is not between 0 and 3"),
        ([-1], [0], ValueError, "selA is not between 0 and 3"),
        (0.5, 1, TypeError, "selA is not an integer"),
        (0, True, TypeError, "selB is not an integer"),
    ],
)
def test_invalid_site_selections_raise(selA, selB, error, message):
    state = GaussianState.random(4, rng=0)
    with pytest.raises(error, match=message):
        qi.logarithmic_negativity(state, selA, selB)


def test_invalid_state_and_base_raise():
    H = random_hamiltonian(3)
    state = GaussianState.random(3, rng=0)
    mixture = GaussianSum.thermal(PeriodicSpinChain(H, H), 0.5)
    for bad in (H, mixture):
        with pytest.raises(TypeError, match="GaussianState"):
            qi.logarithmic_negativity(bad, 0, 1)
    for base in (0, 1, 10, -2, np.nan):
        with pytest.raises(ValueError, match="base"):
            qi.logarithmic_negativity(state, 0, 1, base)
