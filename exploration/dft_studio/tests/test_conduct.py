"""Heat conduction: the whole way from the script of a job to the page, with a classical model of silicon (Tersoff) in place of DFT."""

import json
import math
import os
import runpy
import shutil
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, mx2
from ase.calculators.tersoff import Tersoff, TersoffParameters

from studio import advisor, conduct, estimates, heat, importer, library, runner
from studio import structures as S
from studio.engines import gpaw_conduct, heat_flow, supercells

pytest.importorskip('phono3py')
# J. Tersoff, Phys. Rev. B 39, 5566 (1989)
SILICON = {
    ('Si', 'Si', 'Si'): TersoffParameters(
        A=1830.8,
        B=471.18,
        lambda1=2.4799,
        lambda2=1.7322,
        lambda3=0.0,
        beta=1.1e-6,
        gamma=1.0,
        m=3.0,
        n=0.78734,
        c=1.0039e5,
        d=16.217,
        h=-0.59825,
        R=2.85,
        D=0.15,
    )
}


@pytest.fixture(scope='module')
def run(tmp_path_factory):
    """Both steps of the job, with the model in place of GPAW."""
    real = pytest.importorskip('gpaw')
    from studio.engines import gpaw

    class Stand(Tersoff):
        def __init__(self, **kw):
            super().__init__(SILICON)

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

    d = tmp_path_factory.mktemp('conduct')
    at = bulk('Si', a=5.432)
    p = advisor.advise(at, 'conduct', 'quick')['params']
    p['options'] = {'supercell': [3, 3, 3], 'minutes': 0.4}
    job = {'id': 'x', 'name': 'x', 'goal': 'conduct', 'engine': 'gpaw', 'params': p}
    job['structure'] = S.to_dict(at)
    made = gpaw.build(job)
    for name, text in made['files'].items():
        (d / name).write_text(text)
    old, kept, path, arguments = os.getcwd(), real.GPAW, list(sys.path), sys.argv
    try:
        os.chdir(d)
        sys.path.insert(0, str(d))
        real.GPAW = Stand
        runpy.run_path('calc.py', run_name='__main__')
        half_way = json.loads((d / 'progress.json').read_text())
        sys.argv = [*made['steps'][1]['cmd'][1:], '1']
        heat_flow.main(*map(float, sys.argv[1:3]))
    finally:
        real.GPAW = kept
        sys.path[:], sys.argv = path, arguments
        os.chdir(old)
    r = gpaw.collect(str(d), job)
    return job, r, half_way, str(d)


@pytest.fixture(scope='module')
def seen(run):
    extra = {}
    return conduct.sections(run[0], run[1], extra), extra


def test_the_script_shakes_enough_crystals(run):
    _, r, half_way, d = run
    x = r['conduct']
    assert x['displacements'] == 1 and x['snapshots'] == 8 and x['shaken'] == [3, 3, 3]
    assert half_way == dict(half_way, done=9, total=10)  # heat_flow.py is the last tenth
    with open(os.path.join(d, 'progress.json')) as f:
        assert json.load(f)['done'] == 10
    kicks = np.load(os.path.join(d, 'shaken.npz'))['displacements']
    assert np.linalg.norm(kicks, axis=2) == pytest.approx(conduct.KICK)


def test_forces_between_three_atoms_explain_what_springs_leave(run):
    everything, springs, three = run[1]['conduct']['fit']
    assert springs < 0.1 * everything and three < 0.05 * springs


def test_collisions_leave_out_atoms_that_are_too_far_apart(run):
    """The triples beyond the reach are zeros. Summing them as well takes twice as long and changes nothing."""
    import phonopy

    d = run[3]
    ph = phonopy.load(f'{d}/phonopy.yaml', log_level=0, primitive_matrix='P', symmetrize_fc=False)
    found = heat_flow.three_atoms(ph, dict(np.load(f'{d}/shaken.npz')), 4.0)
    p = heat_flow.with_springs(ph, found)
    near = np.array(p.fc3_nonzero_indices, bool)
    apart = p.supercell.positions[:, None] - p.supercell.positions[p.primitive.p2s_map]
    turns = np.stack(np.meshgrid(*[[-1, 0, 1]] * 3, indexing='ij'), -1).reshape(-1, 3) @ p.supercell.cell
    apart = np.linalg.norm(apart[:, :, None] + turns, axis=3).min(axis=2)
    assert near.any(axis=2).T.tolist() == (apart < 4.0).tolist()
    assert not np.any(p.fc3[~near])
    p.mesh_numbers = [6, 6, 6]
    some = heat_flow.solve(p, False).kappa
    q = heat_flow.with_springs(ph, found)
    q.fc3 = found.fc3  # forgets which are zero
    assert q.fc3_nonzero_indices is None
    q.mesh_numbers = [6, 6, 6]
    assert np.array(heat_flow.solve(q, False).kappa) == pytest.approx(np.array(some), rel=1e-12)


def test_the_end_of_a_run_keeps_the_collisions(run, tmp_path):
    """heat_flow.py ends after the GPAW script that wrote results.json, here and in results that come back from a cluster."""
    d = tmp_path / 'run'
    shutil.copytree(run[3], d)
    assert 'kappa' not in json.loads((d / 'results.json').read_text())['conduct']
    kept = (d / 'conduct.json').read_text()
    (d / 'conduct.json').unlink()
    assert not importer.complete(str(d), run[0])
    (d / 'conduct.json').write_text(kept)
    assert importer.complete(str(d), run[0])
    runner.finish(str(d), run[0], {'status': 'done', 'started': 10.0, 'finished': 20.0})
    r = json.loads((d / 'results.json').read_text())
    assert r['conduct']['kappa'] == run[1]['conduct']['kappa'] and r['wall_s'] == 10


def test_the_conductivity_is_the_sum_over_all_vibrations(run):
    """Heat capacity times speed times way, for each vibration: from the lists that the page shows, without phono3py."""
    job, r, *_ = run
    x, m = r['conduct'], {k: np.array(v) for k, v in r['conduct']['modes'].items()}
    volume = S.from_dict(job['structure']).get_volume()  # A^3
    c = heat.capacity(np.maximum(m['e_meV'], 1e-3) / 1000, 300.0)  # eV/K
    live = m['time_ps'] > 0
    flow = m['weight'][live] * c[live] * m['path_nm'][live] ** 2 / m['time_ps'][live]
    # eV/K nm^2/ps/A^3 = 1.602e-19 J * 1e-18 m^2 / 1e-12 s / 1e-30 m^3
    k = flow.sum() / 3 / np.prod(x['meshes'][-1]) / volume * 1.602176634e-19 * 1e24
    simple = np.array(x['simple'][-1])[heat_flow.ROOM]
    assert k == pytest.approx(simple[:3].mean(), rel=2e-3)
    assert m['share'].sum(axis=0) == pytest.approx(1, abs=1e-6)


def test_the_model_conducts_as_other_people_found(run):
    """The coarse meshes of a test give less than a fine one, and the exact solution lies a little above the simple one."""
    x = run[1]['conduct']
    k = [np.array(a)[heat_flow.ROOM][0] for a in x['kappa']]
    assert 170 < k[0] < 215 and k[0] < k[1] < 280
    ratio = np.array(x['ratio'][0])
    assert np.all((ratio > 1.02) & (ratio < 1.2))
    a, b = np.array(x['halves'])[:, 0]
    assert a == pytest.approx(b, rel=0.15)


def test_the_page_of_a_run(run, seen):
    job, r, *_ = run
    sections, extra = seen
    x = extra['conduct']
    json.dumps(x, allow_nan=False)
    assert [w['name'] for w in x['ways']] == ['']  # a cubic crystal conducts alike in every direction
    w, room = x['ways'][0], x['T'].index(300)
    I = {i['label']: i for i in sections[0]['items']}
    assert I['Heat conduction at 300 K']['value'] == pytest.approx(w['kappa'][room])
    assert I['Heat conduction at 300 K']['error'] > 0
    # grains: none of the heat in the smallest, all of it in the largest, half of it lost where the ways are as long as the grain
    grains = np.array(w['grains'])
    assert np.all(np.diff(grains) > 0) and grains[0] < 0.05 * grains[-1]
    assert grains[-1] == pytest.approx(w['kappa'][room], rel=0.01)
    at_half = np.interp(math.log(w['half']), np.log(x['grains']), grains)
    assert 0.25 < at_half / w['kappa'][room] < 0.65
    e, share = np.array(w['spectrum']['e']), np.array(w['spectrum']['share'])
    assert share.sum() * (e[1] - e[0]) == pytest.approx(w['kappa'][room], rel=0.01)
    # three vibrations at zero momentum, alike in a cubic crystal, and they live longer in the cold
    assert len(x['zero']) == 3 and x['zero'][0]['cold'] > x['zero'][0]['warm'] > 0
    assert 'W/(m K)' in conduct.headline(x)


def test_what_the_page_says_about_trust(run, seen):
    job, r, *_ = run
    said = {}
    conduct.trust(job, r, seen[1], lambda level, title, text, fix=None: said.update({title: (level, fix)}))
    assert said['Forces between three atoms'][0] == 'ok' and 'Perfect crystal' in said
    # what a warning about the mesh leads to
    x = seen[1]['conduct']
    rough = dict(x, ways=[dict(w, missed=[0.3] * len(x['T'])) for w in x['ways']], known=None)
    conduct.trust(job, r, {'conduct': rough}, lambda *a: said.update({a[1]: a}))
    level, _, text, fix = said['Mesh of momenta']
    assert level == 'warn' and 'about 30 % at 300 K' in text and 'at every temperature' in text
    assert fix['params']['options'] == {'supercell': [3, 3, 3], 'minutes': 240}
    assert 'Metal: electrons not included' not in said
    conduct.trust(job, dict(r, metal=True), seen[1], lambda *a: said.update({a[1]: a[0]}))
    assert said['Metal: electrons not included'] == 'warn'


def test_tables_have_as_many_numbers_as_names(seen):
    T = {}
    conduct.tables(lambda *a: ','.join(map(str, a)), T, seen[1])
    assert set(T) == {'heat_conduction', 'heat_conduction_grains', 'lifetimes'}
    for text in T.values():
        head, *rows = text.split('\n')
        assert rows and all(row.count(',') == head.count(',') for row in rows)


def test_a_crystal_that_falls_out_of_its_shape(run, tmp_path, monkeypatch):
    """Springs with the wrong sign: the run ends with an answer instead of a conductivity."""
    import phonopy

    ph = phonopy.load(os.path.join(run[3], 'phonopy.yaml'), log_level=0, symmetrize_fc=False)
    ph.force_constants = -np.array(ph.force_constants)
    ph.save(tmp_path / 'phonopy.yaml', settings={'force_constants': True})
    shaken = dict(np.load(os.path.join(run[3], 'shaken.npz')))
    np.savez(tmp_path / 'shaken.npz', **shaken)
    monkeypatch.chdir(tmp_path)
    heat_flow.main(4.6, 1.0)
    found = json.loads((tmp_path / 'conduct.json').read_text())
    assert found['lost'] and found['slowest_meV'] < -10
    job, r = run[0], {'conduct': dict(run[1]['conduct'], modes=None, **found)}
    extra, said = {}, []
    assert conduct.sections(job, r, extra) == []
    conduct.trust(job, r, extra, lambda *a: said.append(a[1]))
    assert said == ['No stable vibrations'] and conduct.headline(extra['conduct']) == 'falls out of its shape'


# ---------------------------------------------------------------- parts
def test_directions_follow_the_symmetry():
    def crystal(name):
        return S.primitive(S.from_dict(library.get(name)))

    def ways(name, *voigt):
        return {n: k[0] for n, k, _ in conduct.directions(crystal(name), [voigt])}

    assert ways('cur-Si-diamond', 3, 3, 3, 0, 0, 0) == {'': pytest.approx(3)}
    assert ways('cur-GaN-wurtzite', 2, 2, 5, 0, 0, 0) == {
        'across c': pytest.approx(2),
        'along c': pytest.approx(5),
    }
    assert ways('prj-SrSn2As2', 6, 6, 1, 0, 0, 0)['along c'] == pytest.approx(1)
    assert ways('cur-TiO2-rutile', 6, 6, 9, 0, 0, 0)['along c'] == pytest.approx(9)
    # the axis need not be z
    turned = crystal('cur-GaN-wurtzite')
    turned.rotate(90, 'x', rotate_cell=True)
    out = conduct.directions(turned, [(2, 5, 2, 0, 0, 0)])
    assert {n: k[0] for n, k, _ in out}['along c'] == pytest.approx(5)
    # three unequal edges
    low = conduct.directions(crystal('cur-P-blackp'), [(1, 2, 3, 0, 0, 0)])
    assert sorted(round(k[0], 6) for _, k, _ in low) == [1, 2, 3]
    assert all(sum(w) == pytest.approx(1) for *_, w in low)


def test_the_limit_of_fine_meshes():
    """The simple solution for the model of silicon at 100, 300 and 1000 K on n x n x n momenta; 24 and more take hours in a test."""
    seen = {9: (857.95, 223.82, 67.19), 13: (986.95, 240.6, 71.57), 18: (1107.16, 257.8, 75.74)}
    meshes, kappa = [[n] * 3 for n in seen], [[[v] for v in k] for k in seen.values()]
    best, error = heat_flow.limit(meshes, kappa)
    # a straight line in 1/n through 12 to 16 leads to 1427, 303.7 and 86.6
    assert best[:, 0] == pytest.approx([1427, 303.7, 86.6], rel=0.03)
    assert np.all(np.abs(best - kappa[-1]) < 2.01 * error)
    # exact where the missing part falls with the step of the mesh
    line = [[[5 - 3 / n]] for n in (8, 12)]
    assert heat_flow.limit([[8] * 3, [12] * 3], line)[0][0, 0] == pytest.approx(5)
    alone, unknown = heat_flow.limit([[8] * 3], line[:1])
    assert alone[0, 0] == line[0][0][0] and unknown is None
    # meshes that hardly differ would only add noise
    assert heat_flow.limit([[4] * 3, [8] * 3, [9] * 3], [[[1.0]], [[2.0]], [[2.2]]])[0][
        0, 0
    ] == pytest.approx(2.2 + 1.2 / (9 / 4 - 1))


def test_the_corrected_tensor_stays_a_tensor():
    """Equal ratios scale the whole tensor, so it turns with the crystal."""
    simple = np.array([[2.0, 3.0, 4.0, 0.5, -0.4, 0.3]])
    assert heat_flow.corrected(simple, np.full((1, 3), 1.1)) == pytest.approx(1.1 * simple)
    out = heat_flow.corrected(simple, np.array([[1.0, 1.21, 1.44]]))[0]
    assert out == pytest.approx([2.0, 3.63, 5.76, 0.5 * 1.1 * 1.2, -0.4 * 1.2, 0.3 * 1.1])


def test_exact_solutions_that_cannot_be_true():
    """A flow of heat that is negative or undefined is not used: the next mesh with a sound solution lends its ratio, and without any the simple
    solution stands."""
    simple = [[[10.0, 10, 20, 0, 0, 0]] * 2, [[20.0, 20, 40, 0, 0, 0]] * 2, [[30.0, 30, 60, 0, 0, 0]] * 2]
    good, negative = [[1.1, 1.1, 1.5]] * 2, [[1.1, 1.1, 1.5], [-0.2, 1.1, 1.5]]
    undefined = [[1.1, 1.1, 1.5], [float('nan'), 1.1, 1.5]]
    usual = np.array(simple) * [1.1, 1.1, 1.5, 1, 1, 1]
    for ratios in (
        [good],
        [good, negative],
        [negative, good],
        [undefined, good],
        [good, undefined, negative],
    ):
        assert np.allclose(heat_flow.conductivity(simple, ratios), usual)
    for ratios in ([], [negative], [undefined, negative]):
        assert np.allclose(heat_flow.conductivity(simple, ratios), simple)
    own = heat_flow.conductivity(simple, [good, [[1.2, 1.2, 1.2]] * 2])[:, 0, 0]
    assert own == pytest.approx([11, 24, 36])


def test_the_page_after_exact_solutions_that_cannot_be_true(run):
    """Also for runs from before this was looked at, whose stored conductivity is negative."""
    r = json.loads(json.dumps(run[1]))
    x = r['conduct']
    x['ratio'] = (-np.array(x['ratio'])).tolist()
    x['kappa'] = (-np.array(x['kappa'])).tolist()
    found, notes = conduct.summary(run[0], r), {}
    conduct.trust(
        run[0], r, {'conduct': found}, lambda level, title, text, fix=None: notes.update({title: level})
    )
    assert notes['No exact solution'] == 'warn' and 'Every collision counts as a stop' not in notes
    for w in found['ways']:
        assert w['kappa'] == pytest.approx(w['simple']) and min(w['kappa']) > 0 and min(w['missed']) > 0


def test_atoms_that_collide():
    """Three atoms of which no two are farther apart than the reach, counted one by one in a large piece of the crystal."""
    at = bulk('Si', a=5.43)
    piece, far = at * (5, 5, 5), 4.0
    middle = 2 * (2 * 25 + 2 * 5 + 2)
    x = piece.positions
    count = 0
    for a in (middle, middle + 1):
        close = [p for p in x if np.linalg.norm(p - x[a]) < far]
        count += sum(np.linalg.norm(p - q) < far for p in close for q in close)
    assert conduct.close_triples(at, far) == count


def test_the_time_for_the_collisions():
    """Silicon with a reach of 4.6 A: 1,162 s were measured for the meshes up to 26 x 26 x 26 on three cores."""
    at = S.primitive(S.from_dict(library.get('cur-Si-diamond')))
    seconds = [estimates.collisions(at, {'reach': 4.6, 'minutes': 60}, cores) for cores in (1, 3)]
    assert 0.6 * 1162 < seconds[1] < 1.7 * 1162
    assert seconds[0] > 2 * seconds[1]
    assert estimates.collisions(at, {'reach': 4.6, 'minutes': 2}, 3) < 120 < seconds[1]


def test_plans():
    si = bulk('Si')
    assert conduct.reach(si) == pytest.approx(4.6, abs=0.02)  # the third neighbours are 4.50 A apart
    assert conduct.smallest(si, [4, 4, 4], 4.6) == [3, 3, 3] and conduct.smallest(si, [2, 2, 2], 4.6) == [
        2,
        2,
        2,
    ]
    wide = conduct.widths(si)
    assert wide * np.linalg.norm(np.cross(si.cell[1], si.cell[2])) == pytest.approx(si.get_volume())
    assert conduct.snapshots(si, [3, 3, 3], 4.6) == 8
    gan = S.primitive(S.from_dict(library.get('cur-GaN-wurtzite')))
    n = conduct.snapshots(gan, [3, 3, 2], 4.0)
    assert 3 * 72 * (n - 1) < 4 * conduct.unknowns(gan, [3, 3, 2], 4.0) <= 3 * 72 * n
    x = gpaw_conduct.plan(
        {'kpts': [6, 6, 4]}, S.to_dict(gan), {'snapshots': '5', 'reach': '3.5', 'supercell': [3, 3, 2]}
    )
    assert (x['snapshots'], x['reach'], x['inner'], x['atoms']) == (5, 3.5, True, [72, 72])
    # 2 x 2 x 2 momenta: a mesh without the one at zero would favour some directions of these cells, and not of a cube
    assert x['zero'] and x['points'] == 8
    cube = gpaw_conduct.plan({'kpts': [4, 4, 4]}, S.to_dict(bulk('Si', cubic=True)), {})
    assert not cube['zero'] and cube['points'] == 4


def test_what_is_refused():
    def errors(at):
        p = advisor.advise(at, 'conduct', 'quick')['params']
        return [x['text'] for x in advisor.validate(at, p, 'conduct') if x['level'] == 'error']

    layer = mx2('MoS2', vacuum=8)
    layer.pbc = (True, True, False)
    molecule = Atoms('N2', [(0, 0, 0), (0, 0, 1.1)])
    molecule.center(5)
    for at in (layer, molecule):
        assert any('repeat in all three directions' in t for t in errors(at))
    assert not errors(bulk('Si'))


def test_atoms_come_to_rest_first():
    """Where symmetry leaves them free, the script moves them before anything else, and the estimate of the time counts it."""
    from studio.engines import gpaw

    gan = S.primitive(S.from_dict(library.get('cur-GaN-wurtzite')))
    p = advisor.advise(gan, 'conduct', 'quick')['params']
    text, _ = gpaw.script({'name': 'x', 'goal': 'conduct', 'params': p, 'structure': S.to_dict(gan)})
    assert text.index('rested = downhill(atoms') < text.index('generate_displacements')
    assert (
        'rested = True'
        in gpaw.script(
            {
                'name': 'x',
                'goal': 'conduct',
                'params': advisor.advise(bulk('Si'), 'conduct', 'quick')['params'],
                'structure': S.to_dict(bulk('Si')),
            }
        )[0]
    )
    assert supercells.count(bulk('Si'), [3, 3, 3]) == 1


def test_a_vibration_without_a_partner_does_not_conduct_forever():
    """Two momenta, one vibration each. The second finds no collision on the mesh, and its rate is a rounding error instead of zero."""
    k = SimpleNamespace(
        gamma=[[[[0.01], [1e-47]]]],
        gamma_isotope=[[[0.001], [1e-33]]],
        mode_kappa=[[[[[8.0, 8, 8, 0, 0, 0]], [[1e33, 1e33, 1e33, 0, 0, 0]]]]],
        mesh_numbers=[2, 2, 2],
    )
    assert heat_flow.simple_solution(k, False)[0] == pytest.approx([1, 1, 1, 0, 0, 0])
    assert heat_flow.lifetimes(k, 0).ravel() == pytest.approx([1 / (4 * math.pi * 0.011), 0])


def test_a_supercell_in_which_symmetry_hides_the_collisions():
    """One atom in a cell that is repeated twice along each direction: every atom is its own mirror image. Pushes one way and the other are the same, and
    no force can depend on the square of a push. The page says so instead of stopping."""
    al = bulk('Al', 'fcc', a=4.05)
    assert conduct.silent(al, [2, 2, 2]) and not conduct.silent(al, [3, 2, 2])
    assert not conduct.silent(bulk('Si', 'diamond', a=5.43), [2, 2, 2])
    assert 0 < conduct.unknowns(al, [2, 2, 2], 4.0) < conduct.unknowns(al, [3, 3, 3], 4.0)
    p = advisor.advise(al, 'conduct', 'quick')['params']
    for size, wrong in (([2, 2, 2], True), ([3, 3, 3], False)):
        said = advisor.validate(al, {**p, 'options': {'supercell': size}}, 'conduct')
        assert any('mirror image' in x['text'] and x['level'] == 'error' for x in said) == wrong
