"""
Results of version 0.4.3, stored in version_0_4_3.npz for tests/test_version_0_4_3.py.

They were computed with the classes CorrelationFunctions, SuddenQuench and RampEvolution of that
version. To compute them again, in an environment of its own:

    uv venv old
    uv pip install --python old/bin/python "freefermions[fast]==0.4.3"
    old/bin/python tests/data/version_0_4_3.py

The test builds its Hamiltonians with `hamiltonians` and `post_quench` of this file.
"""

from pathlib import Path

import numpy as np

from freefermions import FermionicHamiltonian

try:
    from freefermions import LongRangeKitaevHamiltonian, XYHamiltonian
except ImportError:  # in the test: the same Hamiltonians with the present calls
    from freefermions import LongRangeKitaevChain, XYChain

    def sector_of(chain, parity):
        return chain if parity is None else (chain.even, chain.odd)[parity]

    def XYHamiltonian(L, Jx, Jy, h, pbc, parity=None):
        return sector_of(XYChain(L, Jx, Jy, h, pbc=pbc), parity)

    def LongRangeKitaevHamiltonian(L, h, alpha, pbc, kac_normalize, parity=None):
        chain = LongRangeKitaevChain(
            L, J=1.0, h=h, alpha=alpha, pbc=pbc, kac_normalize=kac_normalize
        )
        return sector_of(chain, parity)


DATA = Path(__file__).with_suffix(".npz")
SIZES = (2, 9, 30)
TIMES = (0.7, 20.0)  # after the quench
RAMP_TIME, RAMP_STEPS = 2.0, 20


def disorder(low, high, seed, *shape):
    """Irregular numbers between low and high, the same with every version of numpy."""
    n = np.arange(np.prod(shape)).reshape(shape)
    return low + (high - low) * (1 + np.sin(1.234 * n**2 + seed)) / 2


def hamiltonians(L):
    """Names, Hamiltonians and parities. The lowest state of each parity is not degenerate."""
    J, Jy, h = disorder(0.5, 1.5, 1, L), disorder(-0.5, 0.5, 2, L), disorder(-1.0, 2.0, 3, L)
    for pbc in (False, True):
        for parity in (0, 1):
            where = f"{L} {'ring' if pbc else 'open'} {parity}"
            sector = {"parity": parity, "pbc": True} if pbc else {"pbc": False}
            yield f"ordered Ising {where}", XYHamiltonian(L, 1.0, 0.0, 0.5, **sector), parity
            yield f"critical Ising {where}", XYHamiltonian(L, 1.0, 0.0, 1.0, **sector), parity
            yield f"XX {where}", XYHamiltonian(L, J, J, h, **sector), parity
            yield f"XY {where}", XYHamiltonian(L, J, Jy, h, **sector), parity
            kitaev = LongRangeKitaevHamiltonian(L, h, 1.5, kac_normalize=True, **sector)
            yield f"Kitaev {where}", kitaev, parity
    A = disorder(-1, 1, 4, L, L) + 1j * disorder(-1, 1, 5, L, L)
    B = disorder(-1, 1, 6, L, L) + 1j * disorder(-1, 1, 7, L, L)
    for parity in (0, 1):
        yield f"complex {L} {parity}", FermionicHamiltonian(A + A.conj().T, B - B.T), parity


def post_quench(name, H, parity):
    sector = {"parity": parity, "pbc": True} if "ring" in name else {"pbc": False}
    return XYHamiltonian(H.L, 1.0, 0.2, 1.1, **sector)


def is_degenerate(H, parity):
    """Whether the two lowest levels with this parity are equal."""
    lowest, second = np.sort(H.energies)[:2]
    gap = lowest + second if H.vacuum_parity() == parity else second - lowest
    return gap < 1e-6


def rows(corr):
    """Correlations of one site with all the others, magnetization and block entropies."""
    L, i = corr.L, corr.L // 3
    xx = [np.real(corr.xx_correlator(i, j)) for j in range(L)]
    zz = [np.real(corr.zz_correlator(i, j)) for j in range(L)]
    entropies = [*corr.entanglement_entropy_profile(), 0.0]
    G, F = corr.G[i], corr.F[i]
    return np.array([G.real, G.imag, F.real, F.imag, xx, zz, corr.magnetization_z(), entropies])


def main():
    import freefermions
    from freefermions import CorrelationFunctions, RampEvolution, SuddenQuench

    assert freefermions.__version__ == "0.4.3", freefermions.__version__
    data = {}
    for L in SIZES:
        for name, H, parity in hamiltonians(L):
            assert not is_degenerate(H, parity), name
            data[f"{name} energies"] = np.sort(H.energies)
            data[f"{name} ground"] = rows(CorrelationFunctions(H, parity=parity))
            H1 = post_quench(name, H, parity)
            quench = SuddenQuench(H, H1, parity=parity)
            for t in TIMES:
                data[f"{name} quench {t}"] = rows(quench.evolve_to(t))
            data[f"{name} energy after the quench"] = np.array(quench.energy())
            ramp = RampEvolution(H, H1, RAMP_TIME, schedule="cosine", parity=parity)
            data[f"{name} ramp"] = rows(ramp.evolve(RAMP_TIME / RAMP_STEPS, RAMP_STEPS))
    np.savez_compressed(DATA, **data)


if __name__ == "__main__":
    main()
