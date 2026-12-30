"""The Hubbard U of our own plane-wave engine. The reference numbers were computed with Quantum ESPRESSO 7.6 ('ortho-atomic') and the same file, cutoff
and momenta."""

import json
import os

import numpy as np
import pseudo_files
import pytest

from studio.planewave.calculation import Calculation
from studio.planewave.crystal import HARTREE, Crystal
from studio.planewave.forces import forces
from studio.planewave.pseudo import Pseudo
from studio.planewave.reduced import Reduced
from studio.planewave.scf import Momentum, ground_state, lowest
from studio.planewave.stress import strained, stress

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, 'planewave_reference.json'), encoding='utf-8') as f:
    SHAPE = json.load(f)['without symmetry']
with open(os.path.join(HERE, 'planewave_more.json'), encoding='utf-8') as f:
    REFERENCE = json.load(f)
DIAMOND = 5.13 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
MEV = 1e-3 / HARTREE
U = 5 / HARTREE


@pytest.fixture(scope='module')
def files(tmp_path_factory):
    """The file without and with spin-orbit coupling."""
    d = tmp_path_factory.mktemp('files')
    return [
        Pseudo(pseudo_files.write(d / f'{name}.upf', coupling=x, orbitals=True))
        for name, x in (('plain', None), ('coupled', -0.05))
    ]


def shape(p, shell='3P', at=None, cell=None, cutoff=12.0, **more):
    q = SHAPE
    at = q['at'] if at is None else at
    return Crystal(
        q['cell'] if cell is None else cell, at, [p] * len(at), cutoff, U={'Si': (shell, U)}, **more
    )


@pytest.mark.parametrize(
    'name, shell, coupled',
    [('U', '3p', False), ('U of a d shell', '3d', False), ('U with spin-orbit coupling', '3p', True)],
)
def test_against_quantum_espresso(files, name, shell, coupled):
    q = REFERENCE[name]
    c = shape(files[coupled], shell, spinor=coupled)
    r = ground_state(c, (2, 2, 2), tol=1e-11)
    assert r['converged']
    assert abs(r['energy'] - q['energy']) < 0.03 * MEV
    assert np.abs(np.sort(r['bands'].ravel())[::3] - q['bands']).max() < 0.1 * MEV
    assert np.abs(forces(c, r) - q['forces']).max() < 1e-5


def test_real_numbers_only_save_time(files):
    """Without an inversion centre, at a momentum where cosines and sines take the place of the plane waves."""
    found = []
    for twins in (True, False):
        c = shape(files[0], at=[*SHAPE['at'], [0.61, 0.52, 0.83]], cutoff=8.0)
        assert not c.real_matrix
        r = ground_state(c, (1, 1, 1), tol=1e-11, twins=twins, width=0.01)
        assert r['points'][0].kind.kind == ('f' if twins else 'c')
        found.append((r['energy'], r['bands'], forces(c, r), stress(c, r)))
    a, b = found
    assert a[0] == pytest.approx(b[0], abs=1e-4 * MEV)
    assert np.allclose(a[1], b[1], rtol=0, atol=1e-3 * MEV)
    assert np.allclose(a[2], b[2], rtol=0, atol=2e-6) and np.allclose(a[3], b[3], rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize('shell, coupled', [('3D', False), ('3P', True)])
def test_forces_of_the_shells(files, shell, coupled):
    """What the energy of made-up states in the orbitals of the shells does when an atom moves, against differences."""
    at, h = np.array(SHAPE['at']), 1e-4
    k = np.array([0.1, 0.2, -0.3])

    def of(places):
        c = shape(files[coupled], shell, places, spinor=coupled, symmetry=False)
        return c.shells, Momentum(c, k)

    shells, point = of(at)
    random = np.random.default_rng(3)
    n = len(point.m) * (1 + coupled)
    states = random.normal(size=(n, 5)) + 1j * random.normal(size=(n, 5))
    states /= np.tile(1 + point.kinetic, 1 + coupled)[:, None]
    f = random.random(5)
    size = len(shells.mine) * (1 + coupled)
    D = random.normal(size=(size, size)) + 1j * random.normal(size=(size, size))
    D += D.conj().T

    def energy(places):
        P = np.kron(np.eye(1 + coupled), of(places)[1].P)
        a = P.conj().T @ (states * np.sqrt(f))
        return np.vdot(a, D @ a).real

    slopes = shells.slopes(point, states, f, D)
    for atom, axis in ((0, 0), (1, 1), (len(at) - 1, 2)):
        step = np.zeros_like(at)
        step[atom] = h * np.eye(3)[axis] @ np.linalg.inv(SHAPE['cell'])
        expected = (energy(at + step) - energy(at - step)) / (2 * h)
        assert slopes[atom, axis] == pytest.approx(expected, rel=1e-6)


@pytest.mark.parametrize('coupled', [False, True])
def test_slopes_of_the_energy(files, coupled):
    """Force and stress against differences of the total energy, in a crystal without symmetry."""
    p, kind = files[coupled], {'spinor': coupled, 'symmetry': False}

    def energy(c):
        return ground_state(c, (1, 1, 1), tol=1e-12)['energy']

    c = shape(p, **kind)
    r = ground_state(c, (1, 1, 1), tol=1e-12)
    at, cell, way = np.array(SHAPE['at']), np.array(SHAPE['cell']), np.array([0.6, -0.3, 0.74])
    step = np.zeros_like(at)
    step[1] = 0.01 * way @ np.linalg.inv(cell)
    slope = (energy(shape(p, at=at + step, **kind)) - energy(shape(p, at=at - step, **kind))) / 0.02
    assert forces(c, r)[1] @ way == pytest.approx(-slope, abs=2e-5)  # the grid of points alone makes 6e-6
    e = np.array([[0.7, 0.2, -0.1], [0.2, -0.4, 0.3], [-0.1, 0.3, 0.5]])
    up, down = (energy(strained(c, x * e)) for x in (2e-3, -2e-3))
    assert np.vdot(stress(c, r), e) * c.volume == pytest.approx((up - down) / 4e-3, abs=2e-5)


@pytest.mark.parametrize('coupled', [False, True])
def test_symmetry_and_the_occupations(files, coupled):
    """With the momenta that symmetry leaves, and with all of them."""
    found = []
    for symmetry in (True, False):
        c = Crystal(
            DIAMOND,
            [[0, 0, 0], [0.25] * 3],
            [files[coupled]] * 2,
            10.0,
            U={'Si': ('3D', U)},
            spinor=coupled,
            symmetry=symmetry,
        )
        found.append(ground_state(c, (3, 3, 3), tol=1e-11))
    few, all_ = found
    assert len(few['k']) < len(all_['k'])
    assert few['energy'] == pytest.approx(all_['energy'], abs=1e-8)
    assert np.allclose(few['shells'], all_['shells'], atol=1e-5)
    assert few['shells'].max() > 0.01


def test_full_and_empty_shells_cost_nothing(files):
    shells = shape(files[0], '3P').shells
    for n in (np.eye(3), np.zeros((3, 3))):
        E, V = shells.energy(shells.joined([n] * len(shells.shells)))
        assert E == 0
        assert np.allclose(V[0], U * (np.eye(3) / 2 - n))
    # U/2 (n - n^2) = U/8 for each of three orbitals and two spins
    count = len(shells.shells)
    E, _ = shells.energy(shells.joined([np.eye(3) / 2] * count))
    assert pytest.approx(count * U * 3 / 4) == E


@pytest.mark.parametrize('coupled', [False, True])
def test_bands_at_any_momentum(files, coupled):
    c = Crystal(
        DIAMOND, [[0, 0, 0], [0.25] * 3], [files[coupled]] * 2, 12.0, U={'Si': ('3D', U)}, spinor=coupled
    )
    r = ground_state(c, (3, 3, 3), tol=1e-10)
    n = 6 * (1 + coupled)
    b = Reduced(c, r['V'], n, r['W'], r['U'])
    k = np.random.default_rng(2).uniform(-0.5, 0.5, (4, 3))
    for q, e in zip(k, b.solve(k)):
        p = Momentum(c, q)
        p.set(r['V'], r['W'], shells=r['U'])
        assert np.abs(lowest(p, n, None, 1e-7)[0] - e).max() < 2 * MEV  # at this low cutoff


def test_a_run_with_spin_orbit_coupling(tmp_path, monkeypatch):
    """The cycle without the coupling, from which the one with it starts, knows the occupations of one spin only."""
    monkeypatch.chdir(tmp_path)
    file, bohr = pseudo_files.write(tmp_path / 'Si.upf', coupling=-0.05, orbitals=True), 0.529177210903
    atoms = [('Si', 0, 0, 0), ('Si', 0.25, 0.25, 0.25)]
    run = Calculation(
        DIAMOND * bohr,
        atoms,
        {'Si': file},
        'PBE',
        200,
        (2, 2, 2),
        spin_orbit=True,
        hubbard={'Si': ('3d', 5.0)},
    )
    run.ground_state(with_forces=False)
    p = Pseudo(file)
    c = Crystal(DIAMOND, [x[1:] for x in atoms], [p] * 2, 200 / HARTREE, U={'Si': ('3D', U)}, spinor=True)
    alone = ground_state(c, (2, 2, 2), tol=1e-9)['energy'] * HARTREE
    assert run.results['energy_eV'] == pytest.approx(alone, abs=1e-5)


def test_a_crystal_without_the_element(files):
    """The crystals that a defect is compared with get the settings of the defect, and one of them can lack the element with the U."""
    p, at = files[0], [[0, 0, 0], [0.25] * 3]
    plain, other = (Crystal(DIAMOND, at, [p] * 2, 6.0, U=x) for x in (None, {'Cu': ('3D', U)}))
    assert other.shells is None
    assert ground_state(other, (1, 1, 1))['energy'] == ground_state(plain, (1, 1, 1))['energy']


def test_a_shell_that_the_file_does_not_have(files):
    with pytest.raises(ValueError, match='no orbital 4f. It has 3S, 3P, 3D'):
        shape(files[0], '4f')
    with pytest.raises(ValueError, match='It has none'):
        shape(Pseudo(pseudo_files.SOURCE))
