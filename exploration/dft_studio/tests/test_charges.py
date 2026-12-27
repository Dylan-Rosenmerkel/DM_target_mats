"""Bonds and charges against cases whose answer is known without them."""

import base64
import io
import json
import os

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.io.cube import read_cube, write_cube
from ase.units import Bohr
from job_text import with_imports
from scipy.integrate import trapezoid

from studio import charges as C
from studio import report
from studio import structures as S
from studio.engines import gpaw_charges, gpaw_inner, qe_output
from studio.planewave.calculation import Calculation
from studio.planewave.crystal import Crystal
from studio.planewave.pseudo import Pseudo
from studio.planewave.scf import Momentum, density_of, localisation

FILE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    '..',
    '..',
    '..',
    'dft',
    'Si_epw',
    'pseudo',
    'Si_ONCV_PBE-1.0.upf',
)
R = np.linspace(1e-3, 6, 3000)


def blob(electrons, width):
    """Radial density of a Gaussian atom."""
    return R, electrons * np.exp(-(R**2) / 2 / width**2) / (2 * np.pi * width**2) ** 1.5


def run_with(folder, at, n, radial, elf=None, metal=False, spin=None):
    """The folder of a finished run that left this density."""
    fields = {k: v for k, v in {'n': n, 'elf': elf, 'spin': spin}.items() if v is not None}
    for e, (r, d) in radial.items():
        fields.update({'r_' + e: r, 'n_' + e: d})
    np.savez_compressed(folder / 'density.npz', **{k: np.asarray(v, 'f4') for k, v in fields.items()})
    (folder / 'job.json').write_text(json.dumps({'structure': S.to_dict(at)}))
    (folder / 'results.json').write_text(json.dumps({'gap': {'metal': metal}}))
    return str(folder)


def grid(shape):
    return np.stack(np.meshgrid(*[np.arange(n) / n for n in shape], indexing='ij'), -1)


@pytest.mark.parametrize('shape', [(24, 30, 36), (40, 40, 40)])
def test_borders_run_through_the_valleys(shape):
    """A sum of functions of x, y and z has flat borders at the minima of f(x), and the electrons between them are an integral."""
    cell = np.diag([4.0, 5.0, 6.0])
    x, y, z = np.moveaxis(grid(shape), -1, 0)
    f = lambda t: np.cos(4 * np.pi * t) + 0.5 * np.cos(2 * np.pi * t) + 0.2 * np.sin(2 * np.pi * t)  # noqa: E731
    n = 5 + f(x) + np.cos(2 * np.pi * y) + np.cos(2 * np.pi * z)
    b = C.Basins(n, cell)
    held = b.gather(n * 120 / n.size)
    t = np.linspace(0, 1, 200001)
    left, right = (
        t[(t > a) & (t < c)][f(t[(t > a) & (t < c)]).argmin()] for a, c in ((0.1, 0.4), (0.6, 0.9))
    )
    inside = (t > left) & (t < right)
    middle = 120 * trapezoid(5 + f(t[inside]), t[inside])
    assert len(held) == 2 and held.sum() == pytest.approx(600)
    assert min(held) == pytest.approx(middle, rel=0.01)


def test_equal_atoms_share_equally_in_a_skew_lattice():
    at = bulk('Mg', a=3.2, c=5.2)
    n = C.superposition(at, (30, 30, 48), {'Mg': blob(2, 0.7)})
    b = C.Basins(n, at.cell[:])
    held = b.gather(n * at.get_volume() / n.size)
    owner, far = b.owners(at)
    assert np.bincount(owner, held) == pytest.approx([2, 2], abs=1e-6)
    assert far.max() < 0.05
    whole = sum(b.share([i]) for i in range(len(b.tops)))
    assert whole == pytest.approx(np.ones(n.shape), abs=1e-2)


def test_free_atoms_side_by_side():
    """The sum over plane waves against the sum over the atoms and their copies."""
    at = bulk('NaCl', 'rocksalt', a=5.6)
    radial = {'Na': blob(1, 0.5), 'Cl': blob(7, 0.8)}
    n = C.superposition(at, (36, 36, 36), radial)
    assert n.mean() * at.get_volume() == pytest.approx(8, abs=1e-9)
    direct = C.placed(at, n.shape, lambda e, r: np.interp(r, *radial[e]), 6.0)
    assert np.abs(n - direct).max() < 1e-4
    alone = C.superposition(at, n.shape, radial, [1])
    assert alone.mean() * at.get_volume() == pytest.approx(7, abs=1e-9)


def test_another_grid_keeps_the_function():
    f = lambda q: (  # noqa: E731
        1
        + np.cos(2 * np.pi * (2 * q[..., 0] - q[..., 1]))
        + 0.3 * np.sin(2 * np.pi * (3 * q[..., 2] + q[..., 0]))
    )
    a = f(grid((10, 12, 9)))
    for shape in ((16, 15, 20), (9, 11, 8), (10, 12, 9)):
        assert C.resample(a, shape) == pytest.approx(f(grid(shape)), abs=1e-12)
    places = np.random.default_rng(1).random((50, 3)) * 3 - 1
    assert C.value(f(grid((40, 40, 40))), places) == pytest.approx(f(places), abs=1e-3)


def test_atoms_that_did_not_bond_have_no_charge(tmp_path):
    at = bulk('NaCl', 'rocksalt', a=5.6)
    radial = {'Na': blob(1, 0.6), 'Cl': blob(7, 0.8)}
    n = C.superposition(at, (40, 40, 40), radial)
    v = C.view(run_with(tmp_path, at, n, radial))
    assert v['moved'] == pytest.approx(0, abs=2e-3)
    assert [a['hirshfeld'] for a in v['atoms']] == pytest.approx([0, 0], abs=2e-3)
    assert sum(a['bader'] for a in v['atoms']) == pytest.approx(0, abs=2e-3)
    assert [a['free'] for a in v['atoms']] == [1, 7]
    assert os.path.exists(tmp_path / 'charges.json')


def test_one_electron_handed_over(tmp_path):
    """Sodium gives its only electron to chlorine: Hirshfeld and Bader both see the direction, Bader nearly the whole electron."""
    at = bulk('NaCl', 'rocksalt', a=5.6)
    radial = {'Na': blob(1, 0.6), 'Cl': blob(7, 0.5)}
    n = C.superposition(at, (40, 40, 40), {'Na': blob(1, 0.6), 'Cl': blob(8, 0.5)}, [1])
    v = C.view(run_with(tmp_path, at, n, radial, elf=np.full((20, 20, 20), 0.05)))
    na, cl = v['atoms']
    assert na['bader'] == pytest.approx(1, abs=0.03) and cl['bader'] == pytest.approx(-na['bader'], abs=2e-3)
    assert 0.1 < na['hirshfeld'] < na['bader'] + 0.05
    assert v['moved'] == pytest.approx(1, abs=0.15)
    (b,) = v['bonds']
    assert b['names'] == ['Na', 'Cl'] and b['count'] == 6 and b['length'] == pytest.approx(2.8)
    assert b['kind'] == 'Ionic' and b['r'][b['border']] < 1.4


def test_moments_of_an_antiferromagnet(tmp_path):
    """Two atoms with opposite moments are different atoms although their charge is the same."""
    at = Atoms('Fe2', scaled_positions=[(0, 0, 0), (0.5, 0.5, 0.5)], cell=[4.0] * 3, pbc=True)
    at.set_initial_magnetic_moments([2, -2])
    shape, radial = (36, 36, 36), {'Fe': blob(8, 0.55)}
    up = C.superposition(at[[0]], shape, {'Fe': blob(2, 0.4)})
    down = C.superposition(at[[1]], shape, {'Fe': blob(2, 0.4)})
    found = C.work_out(run_with(tmp_path, at, C.superposition(at, shape, radial), radial, spin=up - down))
    assert [a['count'] for a in found['atoms']] == [1, 1] and 'spin' in found['grids']
    assert [a['moment'] for a in found['atoms']] == pytest.approx([2, -2], abs=0.01)


def test_fields_for_other_programs(tmp_path):
    at = bulk('MgO', 'rocksalt', a=4.2)
    radial = {'Mg': blob(2, 0.6), 'O': blob(6, 0.6)}
    n = C.superposition(at, (20, 20, 20), radial)
    text = C.cube(run_with(tmp_path, at, n, radial), 'density')
    back = read_cube(io.StringIO(text))
    assert back['atoms'].get_chemical_symbols() == ['Mg', 'O']
    assert back['data'].sum() * at.get_volume() / Bohr**3 / n.size == pytest.approx(8, abs=1e-3)
    with pytest.raises(ValueError, match='no such field'):
        C.cube(str(tmp_path), 'elf')


def test_equal_atoms_are_listed_once(tmp_path):
    at = bulk('Si')
    radial = {'Si': blob(4, 0.7)}
    n = C.superposition(at, (30, 30, 30), radial)
    v = C.view(run_with(tmp_path, at, n, radial, elf=np.full((20, 20, 20), 0.9)))
    assert [(a['atom'], a['count']) for a in v['atoms']] == [(0, 2)] and v['same'] == [0, 0]
    assert v['bonds'][0]['kind'] == 'Covalent' and v['bonds'][0]['count'] == 4
    assert v['bonds'][0]['r'][v['bonds'][0]['border']] == pytest.approx(v['bonds'][0]['length'] / 2, abs=0.05)


@pytest.mark.parametrize(
    'localisation, metal, handed, kind',
    [
        (0.95, False, 0.0, 'Covalent'),
        (0.5, False, 1.5, 'Polar covalent'),
        (0.05, False, 1.7, 'Ionic'),
        (0.05, False, 0.0, 'Closed shells'),
        (0.6, True, 0.0, 'Metallic'),
        (0.19, True, 0.0, 'Metallic'),
        (0.03, True, 0.0, 'Closed shells'),
        (0.5, False, 0.0, 'Weakly covalent'),
        (None, False, 0.0, None),
    ],
)
def test_names_of_bonds(localisation, metal, handed, kind):
    assert C.bond_kind(localisation, metal, handed)[0] == kind


def test_the_space_of_an_atom(tmp_path):
    """Equal atoms of a cubic lattice: each has its Wigner-Seitz cell, a cube here."""
    at = Atoms('Po', cell=[3.3] * 3, pbc=True)
    radial = {'Po': blob(6, 0.8)}
    folder = run_with(tmp_path, at, C.superposition(at, (36, 36, 36), radial), radial)
    t = C.territory(folder, 0)
    assert t['volume'] == pytest.approx(3.3**3, rel=1e-3)
    w = np.frombuffer(base64.b64decode(t['data']), '<f4').reshape(t['shape'])
    x = [t['origin'][i] + np.arange(t['shape'][i]) * t['cell'][i][i] / t['shape'][i] for i in range(3)]
    inside = np.abs(np.stack(np.meshgrid(*x, indexing='ij'), -1)).max(axis=-1)
    assert (w[inside < 1.5] > 0.5).all() and (w[inside > 1.85] < 0.5).all()
    with pytest.raises(ValueError, match='no such atom'):
        C.territory(folder, 3)


def test_table_of_whole_atoms():
    table = C.whole_atoms()
    for e, z in (('H', 1), ('O', 8), ('Fe', 26), ('Bi', 83)):
        assert trapezoid(table[e], table['r']) + table[e][0] * table['r'][0] / 2 == pytest.approx(z, rel=0.02)
        assert (np.diff(C.whole(e, np.linspace(0.02, 5, 200))) < 0).all()


def test_from_the_files_of_quantum_espresso(tmp_path):
    at = bulk('MgO', 'rocksalt', a=4.2)
    n = C.superposition(at, (20, 20, 20), {'Mg': blob(2, 0.6), 'O': blob(6, 0.6)})
    for name, field in (('n', n * Bohr**3), ('elf', np.full(n.shape, 0.25))):
        with open(tmp_path / f'{name}.cube', 'w') as f:
            write_cube(f, at, field)
        (tmp_path / f'{name}.dat').write_text('')
    (tmp_path / 'pseudo').mkdir()
    r = R / Bohr
    for e, z in (('Mg', 2), ('O', 6)):
        d = 4 * np.pi * R**2 * blob(z, 0.6)[1] * Bohr
        text = [
            f'<{t} type="real" size="{len(r)}">\n' + ' '.join(f'{v:.8e}' for v in x) + f'\n</{t}>'
            for t, x in (('PP_R', r), ('PP_RHOATOM', d))
        ]
        (tmp_path / 'pseudo' / f'{e}_test.upf').write_text('\n'.join(text))
    qe_output.keep_density(str(tmp_path), S.to_dict(at))
    with np.load(tmp_path / 'density.npz') as z:
        assert z['n'] == pytest.approx(n, abs=1e-4) and z['elf'].mean() == pytest.approx(0.25)
        assert trapezoid(4 * np.pi * z['r_O'] ** 2 * z['n_O'], z['r_O']) == pytest.approx(6, abs=1e-3)
    assert not list(tmp_path.glob('*.cube')) and not list(tmp_path.glob('*.dat'))


def test_localisation_of_an_even_electron_gas_and_of_one_pair():
    """One half when all plane waves up to the Fermi momentum are full, and 1 everywhere for a single pair of electrons."""
    silicon = Pseudo(FILE)
    c = Crystal(np.eye(3) * 10.0, [[0.1, 0.2, 0.3]], [silicon], 3.0, symmetry=False)
    size = 10
    k = np.stack(np.meshgrid(*[(np.arange(size) + 0.5) / size - 0.5] * 3, indexing='ij'), -1).reshape(-1, 3)
    points = [Momentum(c, x) for x in k]
    kf = 1.3
    states = [np.eye(len(p.m), dtype=complex) for p in points]
    full = [2.0 * (p.kinetic < kf**2 / 2) for p in points]
    w = np.full(len(k), 1 / len(k))
    n = sum(x * f.sum() for x, f in zip(w, full)) / c.volume
    assert n == pytest.approx(kf**3 / (3 * np.pi**2), rel=0.01)
    density = np.where((c.m == 0).all(axis=1), n, 0.0).astype(complex)
    gas = {
        'crystal': c,
        'points': points,
        'states': states,
        'weights': w,
        'occupations': full,
        'density': density,
    }
    assert localisation(gas) == pytest.approx(0.5, abs=0.01)

    p = Momentum(c, (0, 0, 0))
    rng = np.random.default_rng(3)
    x = (rng.normal(size=len(p.m)) + 1j * rng.normal(size=len(p.m))) * np.exp(-3 * p.kinetic)
    x[p.kinetic == 0] = (
        0.5 * np.abs(x).sum()
    )  # no change of sign: where a wave has a zero there is no density to speak of
    back = [int(np.flatnonzero((p.m == -m).all(axis=1))[0]) for m in p.m]
    x = (x + x[back].conj()) / 2  # a real function
    x /= np.linalg.norm(x)
    f = np.array([2.0])
    density = c.waves(density_of(p, x[:, None], f).astype(float))
    pair = {
        'crystal': c,
        'points': [p],
        'states': [x[:, None]],
        'weights': [1.0],
        'occupations': [f],
        'density': density,
    }
    assert c.real(density).max() > 3 * c.real(density).min() > 0
    assert localisation(pair) == pytest.approx(1, abs=1e-3)


def test_the_built_in_program_puts_the_density_on_the_atoms(tmp_path, monkeypatch):
    """Silicon has its inversion centre between two atoms, where the program puts its origin while it works."""
    monkeypatch.chdir(tmp_path)
    at = bulk('Si')
    run = Calculation(
        at.cell[:], [('Si', *x) for x in at.get_scaled_positions()], {'Si': FILE}, 'PBE', 250, (2, 2, 2)
    )
    run.density(*run.ground_state(with_forces=False))
    with np.load('density.npz') as z:
        n, elf = z['n'].astype(float), z['elf'].astype(float)
        r, d = z['r_Si'], z['n_Si']
    assert n.mean() * at.get_volume() == pytest.approx(8, abs=1e-4)
    assert trapezoid(4 * np.pi * r**2 * d, r) == pytest.approx(4, abs=0.06)  # the file ends at 3.2 Angstrom
    bond, empty = [0.125] * 3, [0.625] * 3  # the middle of a bond, and the largest hole of the crystal
    assert C.value(elf, [bond])[0] > 0.9
    assert C.value(n, [bond])[0] > 8 * C.value(n, [empty])[0]


def test_inner_shells_of_gpaw():
    f = {'gpaw': 'PBE'}
    assert gpaw_inner.chosen({'Ga', 'N'}, f) == {'Ga': 13}
    assert gpaw_inner.chosen({'Si', 'O'}, f) == {}
    for e, n in gpaw_inner.INNER.items():
        assert gpaw_inner.valence(f)[e] == n, e
    assert gpaw_inner.valence({'gpaw': 'GLLBSC'})['Ga'] == 3  # its datasets exist in one kind only


def test_tables_and_the_methods_paragraph(tmp_path):
    at = bulk('NaCl', 'rocksalt', a=5.6)
    radial = {'Na': blob(1, 0.6), 'Cl': blob(7, 0.5)}
    n = C.superposition(at, (30, 30, 30), {'Na': blob(1, 0.6), 'Cl': blob(8, 0.5)}, [1])
    folder = run_with(tmp_path, at, n, radial, elf=np.full((20, 20, 20), 0.05))
    assert report._charges(folder) == ''  # nobody has looked at them
    head, na, cl = C.TABLES['charges'](folder).split('\n')
    assert head.startswith('atom,element,x_A,y_A,z_A,valence_electrons_when_free,charge_bader_e')
    assert na.startswith('1,Na,0.0,0.0,0.0,1.0,') and float(cl.split(',')[6]) == pytest.approx(-1, abs=0.04)
    rows = C.TABLES['bonds'](folder).split('\n')
    assert len(rows) == 1 + C.LINE and rows[1].startswith('Na-Cl,2.8,6,Ionic,0.0,')
    text = report._charges(folder)
    assert all(f'[@{k}]' in text and k in report.WORKS for k in ('bader', 'hirshfeld', 'elf'))


def test_true_orbitals_inside_the_spheres_of_gpaw(tmp_path, monkeypatch):
    """Two electrons in one orbital are a perfect pair at every point, also inside the sphere of the atom. The smooth orbital alone passes this
    too; the density of the true one, its slope and its kinetic energy do so only when all three are put back correctly."""
    gpaw = pytest.importorskip('gpaw')
    monkeypatch.chdir(tmp_path)
    at = Atoms('He', cell=[4.0, 4.2, 4.4], pbc=True, scaled_positions=[(0.1, 0.5, 0.95)])
    at.calc = gpaw.GPAW(mode=gpaw.PW(500), xc='PBE', txt=None)
    at.get_potential_energy()
    space = {'np': np, 'Bohr': Bohr, 'atoms': at, 'calc': at.calc, 'world': gpaw.mpi.world, 'save': dict}
    exec(with_imports(gpaw_charges.SCRIPT, space), space)
    with np.load('density.npz') as z:
        n, elf = z['n'], z['elf']
    assert n.sum() * at.get_volume() / n.size == pytest.approx(2, abs=1e-3)
    points = np.linalg.norm(((grid(elf.shape) - (0.1, 0.5, 0.95) + 0.5) % 1 - 0.5) @ at.cell[:], axis=-1)
    near = (points > 0.15) & (
        points < 1.2
    )  # the sphere ends at 0.8; closer than this the grid is too coarse for the cusp
    assert elf[near].min() > 0.96  # 0.4 without the kinetic energy or the slope
