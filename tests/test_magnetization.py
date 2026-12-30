"""The magnetizations along x and y of an open chain with a field on its last site."""

import re
import warnings

import exact
import numpy as np
import pytest
import qutip as qt
from test_sesolve import ARGS, drive, exact_propagators, pulse
from test_states import close, exact_hamiltonian, random_hamiltonian

from freefermions import (
    FermionicHamiltonian,
    GaussianState,
    IsingChain,
    LongRangeKitaevChain,
    XYChain,
)
from freefermions.correlators import magnetization_x, magnetization_y

FIELDS = [{"edge_hx": 0.4}, {"edge_hx": -0.7}, {"edge_hy": 0.6}, {"edge_hy": -0.5}]
FIELDS += [{"edge_hx": hx, "edge_hy": hy} for hx, hy in ((0.5, 0.8), (-0.3, 0.9), (-0.6, -0.4))]


def random_chain(L, seed):
    """A chain with random couplings, and its exact Hamiltonian."""
    couplings = np.random.default_rng([L, seed]).normal(size=(3, L))
    return XYChain(L, *couplings), exact.xy_hamiltonian(L, *couplings, pbc=False)


def random_open_hamiltonian(L, seed):
    """Random complex A and B without the coupling between the two ends."""
    H = random_hamiltonian(L, seed)
    A, B = H.A.copy(), H.B.copy()
    A[0, -1] = A[-1, 0] = B[0, -1] = B[-1, 0] = 0
    H = FermionicHamiltonian(A, B)
    return H, exact_hamiltonian(H)


def exact_ground_state(H0, L, edge_hx=0.0, edge_hy=0.0):
    X, Y = exact.site_ops(qt.sigmax(), L), exact.site_ops(qt.sigmay(), L)
    return exact.ground_state(H0 - edge_hx * X[-1] - edge_hy * Y[-1])[1]


def assert_magnetizations(H0, states, L, tol=1e-12, **keywords):
    """`states` is the exact state, or the list of those at each time."""
    largest = []
    for function, sigma in ((magnetization_x, qt.sigmax()), (magnetization_y, qt.sigmay())):
        value = function(H0, **keywords)
        ops = exact.site_ops(sigma, L)
        expected = np.array([qt.expect(op, states) for op in ops]).T
        assert value.dtype == float and value.shape == expected.shape
        assert close(value, expected, tol)
        largest.append(np.abs(expected).max())
    assert max(largest) > 0.1


# ---------- Against exact diagonalization ----------
@pytest.mark.parametrize("field", FIELDS, ids=str)
@pytest.mark.parametrize("L", [1, 2, 3, 4, 5, 6, 7])
def test_ground_state(L, field):
    for chain in (random_chain, random_open_hamiltonian) if L > 2 else (random_chain,):
        H0, H0_exact = chain(L, 0)
        psi = exact_ground_state(H0_exact, L, **field)
        assert_magnetizations(H0, psi, L, 1e-11, **field)


@pytest.mark.parametrize("field", FIELDS, ids=str)
@pytest.mark.parametrize("L", [3, 4, 5, 6, 7])
def test_quench(L, field):
    tlist = [0.4, 0.9, 7.0]  # the first one is the time of the ground state
    for chain in (random_chain, random_open_hamiltonian):
        (H0, H0_exact), (H, H_exact) = chain(L, 1), chain(L, 2)
        psi = exact_ground_state(H0_exact, L, **field)
        states = [exact.evolve(H_exact, psi, t - tlist[0]) for t in tlist]
        assert_magnetizations(H0, states, L, 1e-11, H=H, tlist=tlist, **field)


@pytest.mark.parametrize("L", [3, 4, 5, 6, 7])
def test_driven_hamiltonian_in_all_the_forms(L):
    tlist = [0.3, 0.5, 1.6]
    chains = [random_open_hamiltonian(L, seed) for seed in range(4)]
    H0, *H = (chain[0] for chain in chains)
    H0_exact, *H_exact = (chain[1] for chain in chains)
    propagators = exact_propagators(
        [H_exact[0], [H_exact[1], drive], [H_exact[2], pulse]], tlist, ARGS
    )

    def function(t, w, a):
        f, g = drive(t, w, a), pulse(t, w, a)
        return FermionicHamiltonian(
            H[0].A + f * H[1].A + g * H[2].A, H[0].B + f * H[1].B + g * H[2].B
        )

    forms = [[H[0], [H[1], drive], (H[2], pulse)], function]
    # every size has fields along x, along y and oblique, and all of them have both signs
    for n, field in enumerate(FIELDS if L == 3 else FIELDS[L % 2 :: 2]):
        psi = exact_ground_state(H0_exact, L, **field)
        states = [U * psi for U in propagators]
        keywords = {"H": forms[n % 2], "tlist": tlist, "args": ARGS, "options": {"atol": 1e-9}}
        assert_magnetizations(H0, states, L, 1e-8, **field, **keywords)


def test_transverse_field_only_on_the_last_site():
    L, h = 5, np.array([0.0, 0.0, 0.0, 0.0, 0.8])
    psi = exact_ground_state(exact.xy_hamiltonian(L, 1.0, 0.3, h, pbc=False), L, 0.2, 0.1)
    assert_magnetizations(XYChain(L, 1.0, 0.3, h), psi, L, edge_hx=0.2, edge_hy=0.1)


# ---------- Known results ----------
@pytest.mark.parametrize("sign", [1, -1])
def test_all_the_spins_along_x_or_y(sign):
    # they stay so under an Ising chain of the same axis without field
    L, tlist = 30, [0.0, 0.7, 50.0]
    along_x, along_y = XYChain(L, 1.0, 0.0, 0.0), XYChain(L, 0.0, 1.0, 0.0)
    assert close(magnetization_x(along_x, H=along_x, tlist=tlist, edge_hx=sign), sign)
    assert close(magnetization_y(along_x, H=along_x, tlist=tlist, edge_hx=sign), 0)
    assert close(magnetization_y(along_y, H=along_y, tlist=tlist, edge_hy=sign), sign)
    assert close(magnetization_x(along_y, H=along_y, tlist=tlist, edge_hy=sign), 0)


def test_the_opposite_field_gives_the_opposite_magnetization():
    H0, H = random_chain(12, 0)[0], random_chain(12, 1)[0]
    for function in (magnetization_x, magnetization_y):
        first = function(H0, H=H, tlist=[0.0, 2.0], edge_hx=0.3, edge_hy=0.7)
        assert close(first, -function(H0, H=H, tlist=[0.0, 2.0], edge_hx=-0.3, edge_hy=-0.7))


def test_spontaneous_magnetization():
    # (1 - h^2)^(1/8) in an infinite chain, for any small field
    for field in (1.0, 0.1, -1e-3):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            middle = magnetization_x(IsingChain(200, 1.0, 0.5), edge_hx=field)[100]
        assert close(middle, np.sign(field) * (1 - 0.5**2) ** (1 / 8))


def test_the_warning_bounds_the_rounding_errors():
    # with a field along y only, <sigma^x> is zero, and the two lowest levels are almost degenerate
    ratios = []
    for L, h in ((28, 0.5), (32, 0.5), (40, 0.5), (44, 0.5), (200, 0.87)):
        with pytest.warns(RuntimeWarning, match="two lowest levels") as record:
            mx = magnetization_x(IsingChain(L, 1.0, h), edge_hy=1.0)
        assert record[0].filename == __file__
        bound = float(str(record[0].message).split()[-1])
        assert 1e-8 <= bound < 1e-2
        ratios.append(np.abs(mx).max() / bound)
    assert 0.02 < max(ratios) < 1


# ---------- Without a field ----------
ORDERED = {  # the function, its field, and a chain ordered in that direction
    "x, 10 sites": (magnetization_x, "edge_hx", IsingChain(10, 1.0, 0.5)),
    "x, 16 sites": (magnetization_x, "edge_hx", IsingChain(16, 1.0, 0.5)),
    "x, 100 sites": (magnetization_x, "edge_hx", IsingChain(100, 1.0, 0.8)),
    "x, large units": (magnetization_x, "edge_hx", IsingChain(16, 1e9, 0.5e9)),
    "x, degenerate": (magnetization_x, "edge_hx", IsingChain(12, 1.0, 0.0)),
    "x, antiferromagnet": (magnetization_x, "edge_hx", IsingChain(31, -1.0, 0.5)),  # -0.96
    "y, 12 sites": (magnetization_y, "edge_hy", XYChain(12, 0.2, 1.0, 0.5)),
}


@pytest.mark.parametrize("case", ORDERED)
def test_without_a_field_an_ordered_chain_gives_zeros_and_a_warning(case):
    function, name, H0 = ORDERED[case]
    for evolution, shape in (
        ({}, (H0.L,)),
        ({"H": H0, "tlist": [0.0, 1.0, 2.0]}, (3, H0.L)),
        ({"H": [H0, [H0, np.cos]], "tlist": [0.0, 1.0]}, (2, H0.L)),
        ({"H": lambda t: H0, "tlist": [0.0]}, (1, H0.L)),
    ):
        with pytest.warns(RuntimeWarning, match="the chain looks ordered") as record:
            value = function(H0, **evolution)
        assert np.array_equal(value, np.zeros(shape)) and value.dtype == float
        assert len(record) == 1 and record[0].filename == __file__
    # the field and the magnetization in the message are those of a call with this field
    message = str(record[0].message)
    field, middle = re.search(
        r"field of (\S+) along .* from 0 to (-?0\.\d\d|1\.00)", message
    ).groups()
    assert f"Give {name}, for example" in message
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        m = function(H0, **{name: float(field)})[H0.L // 2]
    assert abs(m) > 0.55 and close(abs(m), float(middle), 0.006)


def test_the_warning_does_not_depend_on_the_component():
    # the state is ordered along x, and the evolution turns it towards y
    H0, field = IsingChain(8, 1.0, 0.3), IsingChain(8, 0.0, 1.0)
    evolution = {"H": field, "tlist": [0.0, 0.5]}
    for function in (magnetization_x, magnetization_y):
        with pytest.warns(RuntimeWarning, match="looks ordered.* along x .*Give edge_hx") as record:
            assert np.array_equal(function(H0, **evolution), np.zeros((2, 8)))
        assert len(record) == 1 and str(record[0].message).endswith("one of the two directions")
    assert magnetization_y(H0, **evolution, edge_hx=0.05)[1, 4] < -0.8
    # with 200 sites the field along y does not choose a direction, and only the other one does
    with pytest.warns(RuntimeWarning, match="Give edge_hx.* magnetization_x gives the one along x"):
        magnetization_y(IsingChain(200, 1.0, 0.5))
    with pytest.warns(RuntimeWarning, match="Give edge_hy.* magnetization_y gives the one along y"):
        magnetization_x(XYChain(200, 0.2, 1.0, 0.5))
    with pytest.warns(RuntimeWarning, match="to choose one of the two directions$"):
        magnetization_x(IsingChain(12, 1.0, 0.3))


@pytest.mark.parametrize(
    "angle, name", [(0.6, "edge_hx"), (np.pi / 3, "edge_hy"), (2.5, "edge_hx")]
)
def test_the_warning_for_an_order_between_x_and_y(angle, name):
    # a rotation of the spins about z takes c_j to exp(i angle) c_j, and changes the phase of B
    ising = IsingChain(12, 1.0, 0.2)
    for sign in (1, -1):
        H0 = FermionicHamiltonian(ising.A, ising.B * np.exp(2j * sign * angle))
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            mx, my = (f(H0, edge_hx=0.1)[6] for f in (magnetization_x, magnetization_y))
        assert close(np.hypot(mx, my), 0.995, 1e-3) and close(
            abs(my / mx), abs(np.tan(angle)), 1e-3
        )
        for function in (magnetization_x, magnetization_y):
            with pytest.warns(RuntimeWarning, match=rf"from 0 to 0\.99\. Give {name}"):
                assert not function(H0).any()


def test_without_a_field_there_is_no_warning_if_the_chain_is_not_ordered():
    random = np.random.default_rng(0).uniform(0.5, 1.5, size=(2, 50))
    chains = [IsingChain(L, 1.0, h) for L in (1, 10, 100, 400) for h in (1.0, 1.01, 2.0)]
    chains += [XYChain(L, 0.5, 0.5, h) for L in (10, 11, 50, 51) for h in (0.0, 0.5, 3.0)]
    chains += [IsingChain(50, random[0], 2 + random[1]), FermionicHamiltonian(np.zeros((4, 4)))]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for H0 in chains:
            for function in (magnetization_x, magnetization_y):
                assert np.array_equal(function(H0), np.zeros(H0.L))
        quench = {"H": IsingChain(10, 1.0, 0.5), "tlist": TIMES}
        assert np.array_equal(
            magnetization_x(IsingChain(10, 1.0, 2.0), **quench), np.zeros((2, 10))
        )


# ---------- Arguments ----------
def test_the_advice_for_an_open_chain_that_couples_its_ends():
    L, J, tlist = 6, 1.0, [0.0, 0.8]
    H0, H1 = (LongRangeKitaevChain(L, J=J, h=h, alpha=a) for h, a in ((0.3, 3.0), (0.9, 1.2)))
    with pytest.raises(ValueError, match="add one more site before its first one"):
        magnetization_x(H0, edge_hx=0.1)

    def with_a_site_before(H, field):
        A, B = np.pad(H.A, (1, 0)), np.pad(H.B, (1, 0))
        A[0, 0] = field
        return FermionicHamiltonian(A, B)

    start = exact_ground_state(exact_hamiltonian(H0), L, edge_hx=0.1)
    states = [(-1j * t * exact_hamiltonian(H1)).expm() * start for t in tlist]
    for function, sigma in ((magnetization_x, qt.sigmax()), (magnetization_y, qt.sigmay())):
        expected = np.array([qt.expect(op, states) for op in exact.site_ops(sigma, L)]).T
        longer, H = with_a_site_before(H0, 1.0), with_a_site_before(H1, 0.0)
        assert close(function(longer, H=H, tlist=tlist, edge_hx=0.1)[:, 1:], expected, 1e-12)
    with pytest.warns(RuntimeWarning, match="looks ordered"):
        magnetization_x(with_a_site_before(LongRangeKitaevChain(12, J=J, h=0.3, alpha=3.0), 1.0))


def test_a_ground_state_that_is_not_unique_is_refused():
    ordered = IsingChain(200, 1.0, 0.5)
    for H0, field in (
        (ordered, {"edge_hx": 1e-14}),
        (
            ordered,
            {"edge_hy": 1.0},
        ),  # a field along y does not choose between the two directions of x
        (IsingChain(3, [0.0, 1.0, 0.0], 0.0), {"edge_hx": 1.0}),  # the first spin is free
    ):
        with pytest.raises(ValueError, match="not unique"):
            magnetization_x(H0, **field)


H3, OTHER = IsingChain(3, 1.0, 0.5), IsingChain(4, 1.0, 0.5)
PERIODIC, SECTOR = IsingChain(3, 1.0, 0.5, pbc=True), IsingChain(3, 1.0, 0.5, pbc=True).odd
TIMES = [0.0, 1.0]


@pytest.mark.parametrize(
    "arguments, error, message",
    [
        ((GaussianState.ground(H3),), TypeError, "H0 must be .* got GaussianState. .*direction"),
        ((PERIODIC,), ValueError, "H0 .*open chain"),
        ((SECTOR,), ValueError, "H0 .*open chain"),
        (
            (LongRangeKitaevChain(4, J=1.0, h=0.5, alpha=2.0),),
            ValueError,
            "H0 .*first and the last",
        ),
        ((XYChain(4, 1.0, -1.0, 0.5, pbc=True).even,), ValueError, "H0 .*open chain"),
        ((H3, PERIODIC, TIMES), ValueError, "H .*open chain"),
        ((H3, [H3, SECTOR], TIMES), ValueError, "H .*open chain"),
        ((H3, [H3, [PERIODIC, np.cos]], TIMES), ValueError, "H .*open chain"),
        ((H3, lambda t: SECTOR, TIMES), ValueError, "H .*open chain"),
        ((H3, OTHER, TIMES), ValueError, "H0 and all the terms of H .* got 3 and 4"),
        ((H3, [H3, [OTHER, np.cos]], TIMES), ValueError, "got 3 and 4"),
        ((H3, lambda t: OTHER, TIMES), ValueError, "got 3 and 4"),
        ((H3, lambda t: None, TIMES), TypeError, "function H must return"),
        ((H3, lambda t, w: H3, TIMES), TypeError, r"the function H is called as f\(t"),
        ((H3, [H3, [H3, lambda t, w: t]], TIMES), TypeError, "a coefficient of H is called"),
        ((H3, H3.A, TIMES), TypeError, "H must be a FermionicHamiltonian, a list"),
        ((H3, [], TIMES), ValueError, "empty"),
        ((H3, H3), ValueError, "both H and tlist"),
        ((H3, None, TIMES), ValueError, "both H and tlist"),
        ((H3, H3, [1.0, 0.0]), ValueError, "increasing"),
    ],
)
def test_wrong_arguments(arguments, error, message):
    evolution = dict(zip(("H", "tlist"), arguments[1:], strict=False))
    for function in (magnetization_x, magnetization_y):
        with pytest.raises(error, match=message):
            function(arguments[0], **evolution, edge_hx=1.0)
        # the same without the field, unless a function of time is wrong: none is called there
        if "called" not in message and not callable(evolution.get("H")):
            with pytest.raises(error, match=message):
                function(arguments[0], **evolution)


@pytest.mark.parametrize(
    "arguments, field, error, message",
    [
        # the old forms, and the two Hamiltonians by position, which could be exchanged
        ((H3, 1.0), {}, TypeError, "takes 1 positional argument"),
        ((H3, (0.0, 1.0)), {}, TypeError, "takes 1 positional argument"),
        ((H3, 1.0, H3, TIMES), {}, TypeError, "takes 1 positional argument"),
        ((H3, H3, TIMES), {"edge_hx": 1.0}, TypeError, "takes 1 positional argument"),
        ((H3,), {"edge_field": 1.0}, TypeError, "edge_field"),
        ((H3,), {"hx": 1.0}, TypeError, "'hx'"),
        ((H3,), {"edge_hx": np.nan}, ValueError, "edge_hx and edge_hy must be finite"),
        (
            (H3,),
            {"edge_hx": 1.0, "edge_hy": np.inf},
            ValueError,
            "edge_hx and edge_hy must be finite",
        ),
        ((H3,), {"edge_hx": 1j}, TypeError, "edge_hx must be a real number"),
        ((H3,), {"edge_hy": "x"}, TypeError, "edge_hy must be a real number"),
        ((H3,), {"edge_hx": (1.0, 0.0)}, TypeError, "edge_hx must be a real number"),
    ],
)
def test_wrong_fields(arguments, field, error, message):
    for function in (magnetization_x, magnetization_y):
        with pytest.raises(error, match=message):
            function(*arguments, **field)


def test_the_options_are_those_of_sesolve():
    with pytest.raises(ValueError, match="unknown options"):
        magnetization_x(H3, H=H3, tlist=TIMES, edge_hx=1.0, options={"tol": 1e-3})
    for keywords in ({"options": {"atol": 1e-3}}, {"args": {"w": 1.0}}):
        with pytest.raises(ValueError, match="give also H and tlist"):
            magnetization_x(H3, edge_hx=1.0, **keywords)
