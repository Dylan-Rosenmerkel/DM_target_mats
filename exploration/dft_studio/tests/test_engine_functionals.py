"""The functionals of our own plane-wave engine that come from libxc, libvdwxc and dftd3. The reference numbers were computed with Quantum ESPRESSO 7.6,
its own forms of the functionals, and the same file, cutoff and momenta."""

import json
import os

import numpy as np
import pseudo_files
import pytest
from scipy.integrate import quad

from studio.planewave import distant as distant_electrons
from studio.planewave import functionals as F
from studio.planewave import library
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.dispersion import ELEMENTS, attraction
from studio.planewave.forces import forces
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced
from studio.planewave.scf import START, Energy, Momentum, even_gas, ground_state, lowest

pytestmark = pytest.mark.skipif(library.path('xc') is None, reason='needs libxc')
distant = pytest.mark.skipif(library.path('vdwxc') is None, reason='needs libvdwxc')

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, 'planewave_reference.json'), encoding='utf-8') as f:
    SHAPE = json.load(f)['without symmetry']
with open(os.path.join(HERE, 'planewave_more.json'), encoding='utf-8') as f:
    REFERENCE = json.load(f)
DIAMOND = 5.13 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
MEV = 1e-3 / HARTREE
R2SCAN, TPSS = 'MGGA_X_R2SCAN+MGGA_C_R2SCAN', 'MGGA_X_TPSS+MGGA_C_TPSS'
DF2 = 'GGA_X_RPW86+LDA_C_PW+VDW_DF2'
VV10 = 'GGA_X_RPW86+GGA_C_PBE+RVV10'


@pytest.fixture(scope='module')
def silicon():
    return Pseudo(pseudo_files.SOURCE)


@pytest.fixture(scope='module')
def cored(tmp_path_factory):
    """With a density of inner electrons."""
    return Pseudo(pseudo_files.write(tmp_path_factory.mktemp('files') / 'core.upf', core=True))


def shape(p, at=None, cutoff=12.0, **more):
    q = SHAPE
    return Crystal(q['cell'], q['at'] if at is None else at, [p] * len(q['at']), cutoff, **more)


# ---------------------------------------------------------------- the library
@pytest.mark.parametrize(
    'name, parts',
    [
        ('PBE', 'GGA_X_PBE+GGA_C_PBE'),
        ('PBEsol', 'GGA_X_PBE_SOL+GGA_C_PBE_SOL'),
        ('LDA', 'LDA_X+LDA_C_PW_MOD'),
        ('RPBE', 'GGA_X_RPBE+GGA_C_PBE'),
        ('revPBE', 'GGA_X_PBE_R+GGA_C_PBE'),
    ],
)
def test_the_library_and_our_own_formulas(name, parts):
    n, s = np.array([0.002, 0.03, 0.2, 1.5]), np.array([1e-5, 0.001, 0.1, 4.0])
    for mine, theirs in zip(F.functional(name)(n, s)[:3], F.functional(parts)(n, s)[:3]):
        assert np.allclose(mine, theirs, rtol=2e-4)


def test_sums_of_functionals():
    n, s = np.array([0.03, 0.2]), np.array([0.001, 0.1])
    x, c = (F.functional(p)(n, s) for p in ('GGA_X_PBE', 'GGA_C_PBE'))
    both = F.functional('0.25*GGA_X_PBE + -1.5e-1*GGA_C_PBE')(n, s)
    assert all(np.allclose(b, 0.25 * i - 0.15 * j) for b, i, j in zip(both[:3], x, c))


@pytest.mark.parametrize('name', [R2SCAN, TPSS, 'GGA_X_B88+GGA_C_LYP'])
def test_derivatives(name):
    f = F.functional(name)
    x = [np.array([0.03, 0.2]), np.array([0.001, 0.1]), np.array([0.02, 0.4])]
    found = f(*x)
    assert (found[3] is not None) == f.tau
    for i in range(2 + f.tau):
        up, down = ([v * (1 + (j == i) * h) for j, v in enumerate(x)] for h in (1e-5, -1e-5))
        slope = (f(*up)[0] - f(*down)[0]) / (2e-5 * x[i])
        assert np.allclose(found[i + 1], slope, rtol=1e-5)


PLACES = {
    'next to no motion': (0.03, 1e-3, 1e-7),
    'steeper than electrons can be': (0.03, 1e-2, 0.02),
    'almost empty': (2e-6, 1e-12, 3e-9),
    'almost empty and too steep': (2e-6, 1e-12, 1e-8),
    'empty': (1e-8, 1e-13, 1e-9),
}


@pytest.mark.parametrize('name', [R2SCAN, TPSS, 'GGA_X_B88+GGA_C_LYP', 'GGA_X_AM05+GGA_C_AM05'])
@pytest.mark.parametrize('place', PLACES)
def test_derivatives_where_electrons_cannot_be(name, place):
    """Rounding and the first guess ask a functional about such places. What it says there has to be the slope of its energy all the same."""
    f = F.functional(name)
    x = PLACES[place]
    found = f(*(np.array([v]) for v in x))
    for i in range(2 + f.tau):
        up, down = (
            f(*(np.array([v * (1 + (j == i) * h)]) for j, v in enumerate(x)))[0] for h in (1e-4, -1e-4)
        )
        slope = (up - down) / (2e-4 * x[i])
        # a change of the energy by less than its rounding cannot be seen
        assert np.allclose(found[i + 1], slope, rtol=1e-4, atol=1e-11 * abs(found[0]) / (1e-4 * x[i]))


@pytest.mark.parametrize('name', ['GGA_X_B88+GGA_C_LYP', 'GGA_X_AM05+GGA_C_AM05'])
def test_empty_space(silicon, name):
    """Two atoms with much space around them. There the density is a small number with an error as large as itself, and these functionals made wells
    of -85 and -51 eV of its slope, deeper than those of the atoms. Ammonia did not settle in 60 steps."""
    c = Crystal(np.diag([18, 18, 23.0]), [[0, 0, 0], [0, 0, 4.2 / 23]], [silicon] * 2, 8.0)
    rho = c.from_atoms('density')
    rho *= c.electrons / (rho[0].real * c.volume)
    empty = c.real(rho) < 1e-6
    assert empty.mean() > 0.2
    _, V, _ = Energy(c, name)(np.array([rho]))
    assert c.real(V)[empty].min() > c.real(V)[~empty].min()
    assert ground_state(c, (1, 1, 1), functional=name, tol=1e-7, width=0.02)['steps'] < 9


def test_the_first_guess_of_the_kinetic_energy(silicon):
    """Around two atoms the density also dips below zero. Dividing by next to nothing there gave electrons at any speed; now the guess is within 2 % of
    what the cycle finds, which takes 8 steps instead of 20."""
    c = Crystal(np.diag([18, 18, 23.0]), [[0, 0, 0], [0, 0, 4.2 / 23]], [silicon] * 2, 8.0)
    rho = c.from_atoms('density')
    assert c.real(rho).min() < 0
    r = ground_state(c, (1, 1, 1), functional=TPSS, tol=1e-7, width=0.02)
    assert np.isclose(c.real(even_gas(c, rho)).mean(), c.real(r['kinetic']).mean(), rtol=0.02)
    assert r['steps'] < 12


@pytest.mark.parametrize(
    'name, why',
    [
        ('HYB_GGA_XC_CAMY_B3LYP', 'does not have'),
        ('HYB_GGA_XC_LC_VV10', 'nonlocal'),
        ('GGA_XC_VV10', 'nonlocal'),
        ('GGA_X_NOBODY', 'not in this version'),
        ('GGA_X_PBE+RVV10(d=3)', 'no constant d'),
        ('GGA_X_PBE-GGA_C_PBE', 'not the name'),
    ],
)
def test_what_is_refused(name, why):
    with pytest.raises(ValueError, match=why):
        F.functional(name)


def test_a_missing_library_is_named(monkeypatch):
    monkeypatch.setattr(library, '_FOUND', {})
    monkeypatch.setattr(library, 'path', lambda name: None)
    with pytest.raises(RuntimeError, match='libxc, which was not found'):
        F.functional('GGA_X_WC+GGA_C_PBE')
    with pytest.raises(RuntimeError, match='libvdwxc, which was not found'):
        F.functional('VDW_DF1')
    assert F.functional('PBE') is not None


# ---------------------------------------------------------------- distant electrons
@pytest.mark.parametrize('a, b', [(0.05, 0.05), (0.05, 0.07), (0.05, 2.0), (2.0, 2.0)])
def test_the_kernel_of_rvv10(a, b):
    """In reciprocal space, against its integral over all distances."""
    G = np.array([0.0, 0.03, 0.7, 3.0])

    def at(g):
        def f(r):
            return (
                -6
                * np.pi
                * r
                * r
                * np.sinc(g * r / np.pi)
                / ((a * r * r + 1) * (b * r * r + 1) * ((a + b) * r * r + 2))
            )

        far = 400 / np.sqrt(a)  # behind it the integrand falls with 1/r^4
        return quad(f, 0, far, limit=4000, epsabs=1e-9, epsrel=1e-10)[0]

    q = np.unique([a, b])
    assert np.allclose(distant_electrons.kernel(G, q)[0, -1], [at(g) for g in G], rtol=1e-6, atol=1e-5)


def test_derivatives_of_rvv10():
    size, cell = (15, 16, 18), np.array([[0, 5.0, 5], [5, 0, 5], [5, 5.5, 0]])
    x, y, z = np.meshgrid(*[2 * np.pi * np.arange(n) / n for n in size], indexing='ij')
    n = 0.03 + 0.025 * np.cos(x) * np.cos(y + z) + 0.002 * np.sin(z)
    rng = np.random.default_rng(0)
    s = (0.05 * n) ** 2 * (1 + rng.random(size)) + 1e-4 * n
    f, element = distant_electrons.RVV10(b=11.95), abs(np.linalg.det(cell)) / n.size
    _, by_n, by_s = f(n, s, cell)
    way, h = rng.normal(size=size), 1e-4
    slope = (f(n * (1 + h * way), s, cell)[0] - f(n * (1 - h * way), s, cell)[0]) / (2 * h)
    assert (by_n * way * n).sum() * element == pytest.approx(slope, rel=1e-6)
    slope = (f(n, s * (1 + h * way), cell)[0] - f(n, s * (1 - h * way), cell)[0]) / (2 * h)
    assert (by_s * way * s).sum() * element == pytest.approx(slope, rel=1e-6)


def test_an_even_gas_has_no_correlation_of_distant_electrons():
    """The constant part of rVV10 is there for this: without it the uniform gas would get a second correlation energy."""
    cell = 6.0 * np.eye(3)
    for b in (6.3, 11.95):
        f = distant_electrons.RVV10(b=b)
        for n in (0.003, 0.03):
            e = f(np.full((8, 8, 8), n), np.zeros((8, 8, 8)), cell)[0] / (n * 216)
            assert abs(e) < 1e-6


# ---------------------------------------------------------------- in a crystal
@pytest.mark.parametrize(
    'name, parts, precision',
    [('TPSS', TPSS, 0.02), ('rVV10', VV10, 0.35), pytest.param('vdW-DF2', DF2, 0.2, marks=distant)],
)
def test_agrees_with_quantum_espresso(silicon, name, parts, precision):
    """precision: meV per atom. The kernel of the van der Waals term is tabulated differently in the two programs."""
    want = REFERENCE[name]
    c = shape(silicon, symmetry=False)
    r = ground_state(c, (2, 2, 2), functional=parts, tol=1e-10)
    assert r['converged'] and len(r['k']) == want['points']
    assert r['energy'] == pytest.approx(want['energy'], abs=2 * precision * MEV)
    assert np.allclose(np.sort(r['bands'].ravel())[::3], want['bands'], rtol=0, atol=0.3 * MEV)
    assert np.allclose(forces(c, r), want['forces'], rtol=0, atol=5e-5)


@pytest.mark.parametrize('parts', [R2SCAN, VV10, pytest.param(DF2, marks=distant)])
def test_forces_are_the_slope_of_the_energy(cored, parts):
    """With inner electrons, whose kinetic energy counts as well. The cutoff is higher than elsewhere, because the points of the grid must not be felt."""
    direction, h = np.array([0.3, -0.5, 0.8]), 0.004

    def at(step):
        x = np.array(SHAPE['at'])
        x[1] += step * direction @ np.linalg.inv(SHAPE['cell'])
        c = shape(cored, x, 14.0)
        return c, ground_state(c, (1, 1, 1), functional=parts, tol=1e-13)

    c, r = at(0)
    slope = (at(h)[1]['energy'] - at(-h)[1]['energy']) / (2 * h)
    assert -forces(c, r)[1] @ direction == pytest.approx(slope, abs=5e-6)


def test_symmetry_changes_nothing(silicon):
    """Diamond with all its symmetries and with none. Quantum ESPRESSO 7.6 fails this test."""
    found = [
        ground_state(
            Crystal(DIAMOND, [[0, 0, 0], [0.25] * 3], [silicon] * 2, 10.0, symmetry=s),
            (2, 2, 2),
            functional=R2SCAN,
            tol=1e-10,
        )
        for s in (True, False)
    ]
    assert len(found[0]['k']) < len(found[1]['k'])
    assert found[0]['energy'] == pytest.approx(found[1]['energy'], abs=1e-7)
    assert found[0]['bands'][0] == pytest.approx(found[1]['bands'][0], abs=1e-5)


def test_the_reduced_basis_with_a_kinetic_potential(silicon):
    c = Crystal(DIAMOND, [[0, 0, 0], [0.25] * 3], [silicon] * 2, 12.0)
    r = ground_state(c, (2, 2, 2), functional=R2SCAN, tol=1e-9)
    b = Reduced(c, r['V'], 8, r['W'])
    q = np.random.default_rng(3).random((3, 3))
    for k in q:
        p = Momentum(c, k)
        p.set(r['V'], r['W'])
        exact = lowest(p, 8, None, 1e-6)[0]
        assert np.allclose(b.solve(k[None])[0][:7], exact[:7], atol=1.0 * MEV)
    # the slopes, which the density of states uses
    k, h = b.wedge(q[:1]) * 0.98, 1e-4
    slope = b.solve(k, slopes=True, common=True, fold=False)[1][0]
    for d in range(3):
        step = np.eye(3)[d] * h @ np.linalg.inv(c.reciprocal)
        up, down = b.solve(np.array([k[0] + step, k[0] - step]), common=True, fold=False)
        assert np.allclose(slope[:4, d], (up - down)[:4] / (2 * h), atol=1e-5)


def test_start_from_a_crystal_that_was_moved(silicon):
    """The density of the kinetic energy goes with the atoms, so that a new start needs fewer steps."""
    first, moved = np.array(SHAPE['at']), np.array(SHAPE['at'])
    moved[1] += 0.004
    before = ground_state(shape(silicon, first), (1, 1, 1), functional=R2SCAN, tol=1e-9)
    near = {x: before[x] for x in START}
    fast = ground_state(shape(silicon, moved), (1, 1, 1), functional=R2SCAN, tol=1e-9, before=near)
    slow = ground_state(shape(silicon, moved), (1, 1, 1), functional=R2SCAN, tol=1e-9)
    assert fast['energy'] == pytest.approx(slow['energy'], abs=1e-8) and fast['steps'] < slow['steps']


# ---------------------------------------------------------------- van der Waals between atoms
@pytest.mark.parametrize('kind', ['d3bj', 'd3zero'])
def test_attraction_between_atoms(silicon, kind):
    pytest.importorskip('dftd3')
    want, x = REFERENCE[kind], np.array(SHAPE['at'])
    e, f = attraction(kind, 'pbe', shape(silicon), ['Si', 'Si'])
    assert e == pytest.approx(want['dispersion'], abs=1e-7)
    up, down = x.copy(), x.copy()
    up[1, 0] += 1e-4
    down[1, 0] -= 1e-4
    slope = (
        attraction(kind, 'pbe', shape(silicon, up), ['Si', 'Si'])[0]
        - attraction(kind, 'pbe', shape(silicon, down), ['Si', 'Si'])[0]
    ) / 2e-4
    assert -f[1] @ np.array(SHAPE['cell'])[0] == pytest.approx(slope, abs=1e-7)
    assert np.allclose(f.sum(axis=0), 0, atol=1e-10) and ELEMENTS.index('U') == 91


def test_attraction_is_part_of_energy_and_forces(silicon):
    pytest.importorskip('dftd3')
    c = shape(silicon)
    pull = attraction('d3bj', 'pbe', c, ['Si', 'Si'])
    with_, without = (ground_state(c, (1, 1, 1), tol=1e-10, pull=p) for p in (pull, (0.0, 0.0)))
    assert with_['energy'] - without['energy'] == pytest.approx(pull[0], abs=1e-9)
    change = forces(c, with_) - forces(c, without)
    assert np.allclose(change, pull[1] - pull[1].mean(axis=0), atol=1e-8)


def test_a_functional_that_needs_more_points(silicon):
    """The energy of SCAN from the usual grid jumps by meV when atoms move. It needs a finer one, its partner for distant electrons does not."""
    scan = 'MGGA_X_SCAN+MGGA_C_SCAN'
    assert (
        [x for x, _ in F.functional(R2SCAN).by_grid()] == [x for x, _ in F.functional('PBE').by_grid()] == [1]
    )
    pieces = F.functional(scan + '+RVV10(b=15.7)').by_grid()
    assert [(x, f.tau, len(f.parts)) for x, f in pieces] == [(1, False, 1), (2, True, 2)]
    c = shape(silicon)
    q = ground_state(c, (1, 1, 1), functional=TPSS, tol=1e-7)
    rho = np.array([q['density'], q['kinetic']])

    def energy(name, factor):
        e = Energy(c, name)
        e.pieces = [(e.functional, c.finer(factor))]
        return e(rho)[0]['xc']

    exact = energy(scan, 3)
    assert Energy(c, scan)(rho)[0]['xc'] == pytest.approx(energy(scan, 2), abs=1e-12)
    errors = [abs(energy(scan, x) - exact) for x in (1, 2)]
    assert errors[1] < errors[0] / 5
    # the parts on their own grids add up to the whole
    both = Energy(c, scan + '+RVV10(b=15.7)')(rho)
    alone = [Energy(c, x)(rho) for x in (scan, 'RVV10(b=15.7)')]
    assert both[0]['xc'] == pytest.approx(alone[0][0]['xc'] + alone[1][0]['xc'], abs=1e-10)
    fixed = Energy(c, scan)
    rest = fixed.local + fixed.coulomb * rho[0]
    assert np.allclose(both[1] + rest, alone[0][1] + alone[1][1], atol=1e-10)


@pytest.mark.parametrize('name', [TPSS, 'MGGA_X_M06_L+MGGA_C_M06_L'])
def test_points_where_all_electrons_stand_still(silicon, name):
    """With the momentum zero alone both the kinetic energy and the slope of the density vanish at some points of silicon, by symmetry. The derivatives of
    these functionals there were 1e17, and no density settled."""
    c = shape(silicon)
    r = ground_state(c, (1, 1, 1), functional=name, tol=1e-7)
    tau, n = c.real(r['kinetic']), c.real(r['density'])
    assert tau.min() < 1e-6 < n.min()  # there are such points
    _, _, W = Energy(c, name)(np.array([r['density'], r['kinetic']]))
    assert np.abs(c.real(W)).max() < 100
    f = F.functional(name)
    still = f(np.full(1, 0.1), np.full(1, 1e-9), np.full(1, 1e-9))
    even = f(np.full(1, 0.1), np.zeros(1), np.full(1, 1e-9))
    assert np.allclose(still, even, rtol=1e-12) and still[2] == still[3] == 0
