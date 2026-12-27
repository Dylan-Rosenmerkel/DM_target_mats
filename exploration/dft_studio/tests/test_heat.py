"""Heat and expansion: against phonopy's own quasi-harmonic code, and the whole way from the script of a job to the page, with a classical force
field in place of DFT."""

import json
import os
import runpy
import sys

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, mx2
from ase.calculators.emt import EMT

from studio import advisor, heat, library
from studio import structures as S

phonopy = pytest.importorskip('phonopy')
A = 3.59


def copper(x):
    at = bulk('Cu', a=A * x)
    at.calc = EMT()
    return at


def shaken(x, n=4):
    from phonopy.structure.atoms import PhonopyAtoms

    cell = PhonopyAtoms(symbols=['Cu'], cell=copper(x).cell[:], scaled_positions=[[0, 0, 0]])
    ph = phonopy.Phonopy(cell, np.diag([n] * 3), primitive_matrix='P', log_level=0)
    ph.generate_displacements(distance=0.01)
    F = []
    for s in ph.supercells_with_displacements:
        a = Atoms(s.symbols, cell=s.cell, scaled_positions=s.scaled_positions, pbc=True, calculator=EMT())
        F.append(a.get_forces())
    ph.forces = np.array(F)
    ph.produce_force_constants()
    ph.symmetrize_force_constants()
    return ph


@pytest.fixture(scope='module')
def expanded():
    sizes = np.array(heat.SIZES)
    energies = [copper(x).get_potential_energy() for x in sizes]
    rest = heat.Rest(sizes, energies)
    f = rest.best() * np.array(heat.SHAKEN[3])
    springs = heat.Springs([shaken(x) for x in f], f)
    T = np.arange(0, 1001, 50.0)
    at = copper(1)
    q = heat.grid(at)
    return sizes, energies, rest, springs, T, heat.expand(rest, springs, q, T, at.get_volume()), q


@pytest.mark.filterwarnings('ignore')
def test_copper_expands_as_in_phonopy(expanded):
    """Phonopy fits free energies at seven sizes, each with vibrations of its own; Studio needs vibrations at three."""
    from phonopy import PhonopyQHA

    sizes, energies, _, _, T, r, _ = expanded
    Tq = np.arange(0, 1060, 10.0)
    F, C, E = [], [], []
    order = np.argsort(sizes)
    for x in sizes[order]:
        ph = shaken(x)
        ph.run_mesh([20] * 3)
        ph.run_thermal_properties(temperatures=Tq)
        t = ph.thermal_properties
        F.append(t.free_energy)
        C.append(t.heat_capacity)
        E.append(t.entropy)
    Q = PhonopyQHA(
        volumes=copper(1).get_volume() * sizes[order] ** 3,
        electronic_energies=np.array(energies)[order],
        temperatures=Tq,
        free_energy=np.array(F).T,
        cv=np.array(C).T,
        entropy=np.array(E).T,
        eos='birch_murnaghan',
        t_max=1000,
    )
    here = [int(t / 50) for t in (100, 300, 600, 900)]
    there = [int(t / 10) for t in (100, 300, 600, 900)]
    length = (4 * np.array(Q.volume_temperature)[there]) ** (1 / 3)
    assert A * r['x'][here] == pytest.approx(length, abs=3e-4)
    assert 3 * r['alpha'][here] == pytest.approx(np.array(Q.thermal_expansion)[there], rel=0.015)
    assert r['B'][here] == pytest.approx(np.array(Q.bulk_modulus_temperature)[there], rel=0.01)
    assert r['Cp'][here] * heat.JOULE == pytest.approx(np.array(Q.heat_capacity_P_polyfit)[there], rel=0.01)
    assert r['G'][here] == pytest.approx(np.array(Q.gibbs_temperature)[there], abs=5e-4)


def test_every_vibration_pulls_its_share(expanded):
    """The mean of the Grueneisen parameters, weighed with the heat that each vibration holds, is the one of the expansion."""
    *_, springs, T, r, q = expanded
    i = list(T).index(300)
    e, g = springs.grueneisen(q, np.log(r['x'][i]))
    c = heat.capacity(e, 300.0)
    assert (c * g).sum() / c.sum() == pytest.approx(r['gamma'][i], rel=0.01)


def test_free_energy_entropy_and_heat_belong_together():
    e, d = np.array([0.004, 0.03, 0.2]), 0.05
    for T in (40.0, 300.0, 1500.0):
        low, high = heat.free_energy(e, T - d), heat.free_energy(e, T + d)
        assert heat.entropy(e, T) == pytest.approx(-(high - low) / (2 * d), rel=1e-4, abs=1e-12)
        rise = (heat.entropy(e, T + d) - heat.entropy(e, T - d)) / (2 * d)
        assert heat.capacity(e, T) == pytest.approx(T * rise, rel=1e-4, abs=1e-12)
    assert heat.free_energy(e, 0.0) == pytest.approx(e / 2)
    assert heat.capacity(np.array([1e-4]), 5000.0) == pytest.approx(heat.KB, rel=1e-4)


def test_electrons_of_a_metal():
    """Against the expansion of Sommerfeld for states n(e) = n (1 + b e), and against each other for a curve with a peak."""
    e, n, b, T = np.linspace(-2, 2, 401), 0.4, 0.3, 600.0
    one = heat.Electrons([1.0], [{'e': e, 'states': n * (1 + b * e)}])
    F, s, C = one.sums(T)[:, 0]
    t = heat.KB * T
    # the shift of the chemical potential costs nothing in first order
    assert pytest.approx(-(np.pi**2) / 6 * n * t**2, rel=0.002) == F and s == pytest.approx(
        -2 * F / T, rel=0.002
    )
    assert pytest.approx(one.linear()[0] * T, rel=0.002) == C
    assert not one.sums(0).any()
    peak = heat.Electrons([1.0], [{'e': e, 'states': 0.5 + 3 * np.exp(-(((e - 0.08) / 0.05) ** 2))}])
    for T in (100.0, 400.0, 900.0):
        low, mid, high = (peak.sums(T + d)[:, 0] for d in (-3, 0, 3))
        assert mid[1] == pytest.approx(-(high[0] - low[0]) / 6, rel=1e-3)
        assert mid[2] == pytest.approx(T * (high[1] - low[1]) / 6, rel=1e-3)


def test_electrons_change_the_size(expanded):
    """Free electrons have states in proportion to V^(2/3): two thirds is their Grueneisen parameter. In the cold only they are left to push."""
    sizes, _, rest, springs, T, _, q = expanded
    e = np.linspace(-2, 2, 101)
    metal = heat.Electrons(sizes, [{'e': e, 'states': 0.3 * x**2 + 0 * e} for x in sizes])
    r = heat.expand(rest, springs, q, np.array([0.5]), copper(1).get_volume(), electrons=metal)
    assert r['gamma'][0] == pytest.approx(2 / 3, rel=0.05)


def test_what_symmetry_leaves_free():
    """(places inside the cell, shape of the cell)."""
    assert heat.free(bulk('Cu')) == (False, False) and heat.free(bulk('MgO', 'rocksalt', a=4.2)) == (
        False,
        False,
    )
    assert heat.free(S.primitive(S.from_dict(library.get('cur-GaN-wurtzite')))) == (True, True)
    assert heat.free(S.primitive(S.from_dict(library.get('cur-TiO2-rutile')))) == (True, True)
    layer = mx2('MoS2', vacuum=8)
    layer.pbc = (True, True, False)
    assert heat.free(layer)[0]


def test_molecules_do_not_expand():
    at = Atoms('N2', [(0, 0, 0), (0, 0, 1.1)])
    at.center(5)

    def errors(at):
        p = advisor.advise(at, 'heat', 'quick')['params']
        return [x['text'] for x in advisor.validate(at, p, 'heat') if x['level'] == 'error']

    assert any('size that heat could change' in t for t in errors(at)) and not errors(bulk('Al'))


# ---------------------------------------------------------------- from the script to the page
@pytest.fixture(scope='module')
def run(tmp_path_factory):
    """The job script for GPAW, carried out with EMT."""
    real = pytest.importorskip('gpaw')
    from studio.engines import gpaw

    class Stand(EMT):
        def __init__(self, **kw):
            super().__init__(asap_cutoff=False)

        def get_ibz_k_points(self):
            return np.zeros((1, 3))

        def get_eigenvalues(self, kpt=0, spin=0):
            return np.array([-1.0, 1.0])

        def get_number_of_spins(self):
            return 1

        def get_number_of_electrons(self):
            return 2

        def get_fermi_level(self):
            return 0.0

    d = tmp_path_factory.mktemp('heat')
    at = bulk('Cu', a=3.52)  # far from the size that EMT prefers
    p = advisor.advise(at, 'heat', 'quick')['params']
    p['options'] = {**p['options'], 'supercell': [3, 3, 3]}
    job = {'id': 'x', 'name': 'x', 'goal': 'heat', 'engine': 'gpaw', 'params': p, 'structure': S.to_dict(at)}
    for name, text in gpaw.build(job)['files'].items():
        (d / name).write_text(text)
    old, kept, path = os.getcwd(), real.GPAW, list(sys.path)
    try:
        os.chdir(d)
        sys.path.insert(0, str(d))
        real.GPAW = Stand
        runpy.run_path('calc.py', run_name='__main__')
    finally:
        real.GPAW = kept
        sys.path[:] = path
        os.chdir(old)
    return job, json.loads((d / 'results.json').read_text()), str(d)


def test_the_script_finds_the_size_and_its_vibrations(run):
    _, r, _ = run
    x = r['heat']
    # EMT copper rests at 3.594 A; the sizes were extended until it lay well inside
    assert 3.52 * x['best'] == pytest.approx(3.594, abs=0.01)
    assert min(x['sizes']) < x['best'] - 0.014 and max(x['sizes']) > x['best'] + 0.029
    assert len(x['files']) == len(x['shaken']) == 3


def test_the_page_of_a_run(run, expanded):
    job, r, d = run
    extra = {}
    s = heat.sections(job, r, d, extra)
    I = {i['label']: i['value'] for i in s[0]['items']}
    assert I['Lattice constant a at 300 K'] == pytest.approx(A * expanded[5]['x'][6], abs=0.004)
    assert I['Thermal expansion at 300 K'] == pytest.approx(1e6 * expanded[5]['alpha'][6], rel=0.06)
    x = extra['heat']
    json.dumps(x, allow_nan=False)
    assert x['spectrum'] and x['path'] and len(x['curves']['F']) == len(x['curves']['T'])
    assert all(np.diff(x['G']) < 1e-9)  # the free energy falls with temperature
    assert ' ppm/K' in heat.headline(x)
    # a crystal that has no best size above 230 K
    short = {**x, 'T': x['T'][:24], 'mean_alpha': x['mean_alpha'][:24]}
    assert heat.headline(short).startswith(f'a = {x["lengths"]["a"][23]:.3f} A at 230 K, ')
    said = []
    heat.trust(job, r, extra, lambda *a: said.append(a[1]))
    assert 'Energy against size' in said
    T = {}
    heat.tables(lambda *a: ','.join(map(str, a)), T, extra)
    head, *rows = T['heat'].split('\n')
    assert head.startswith('T_K,a_A,expansion_a_per_K,bulk_modulus_GPa') and len(rows) == len(x['T'])
    assert all(row.count(',') == head.count(',') for row in rows)
