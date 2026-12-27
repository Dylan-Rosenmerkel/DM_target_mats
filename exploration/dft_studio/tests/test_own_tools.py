"""Calculations of a person that build on finished runs: what they are given, what they may return, and the ones that come with Studio, each
against physics that is known."""

import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.emt import EMT
from scipy.integrate import trapezoid

from studio import (
    analysis,
    cluster,
    config,
    files,
    own_calculations,
    own_tools,
    report,
    response,
    result_tables,
    run_pages,
    runner,
    server,
    workflow,
)
from studio import structures as S
from studio.files import read_json


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    monkeypatch.setattr(config, 'WORK', str(tmp_path))
    monkeypatch.setattr(config, 'JOBS', str(tmp_path / 'jobs'))
    return tmp_path


def start(name, base, **options):
    """Make the run and do its work here, as its script would. Returns what the page gets and its folder."""
    q = {'goal': own_calculations.STUDIO + name, 'params': {'options': options}, 'extra': {'base': base}}
    if not name.islower() or not os.path.exists(own_calculations.path(q['goal'])):  # a file written in a test
        q = {**q, 'goal': 'own_x', 'extra': {'base': base, 'source': name}}
    i = runner.create(*workflow.prepare(q), start=False)
    d = runner.folder(i)
    p = subprocess.run([sys.executable, 'run.py'], cwd=d, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    job = read_json(os.path.join(d, 'job.json'))
    return own_calculations.collect(d, job)['own'], d


def numbers(own):
    return {n[0]: n[1] for n in own['numbers']}


FILE = '"""A name\n\nWhat it does.\n"""\n%s\n\ndef run(earlier, options, progress):\n    %s\n'


# ---------------------------------------------------------------- the finished run
def test_a_finished_run_says_what_it_has():
    r = own_tools.Run(os.path.join(config.EXAMPLES, 'example-Si-dos'))
    assert 'dos' in r.holds() and 'phonons' not in r.holds()
    with pytest.raises(ValueError, match='has no vibrations. It has: gap, dos'):
        r.phonons()
    with pytest.raises(ValueError, match='has no file x.txt'):
        r.file('x.txt')
    silicon = own_tools.Run(os.path.join(config.EXAMPLES, 'example-Si-phonons'))
    assert silicon.phonons().masses[0] == pytest.approx(28.0855, abs=1e-3)


def test_energies_count_from_the_top_of_the_filled_bands():
    copper = own_tools.Run(os.path.join(config.EXAMPLES, 'example-Cu-dos'))
    e, states, orbitals = copper.dos()
    filled = trapezoid(states[e <= 0], e[e <= 0])
    assert copper.gap is None and filled == pytest.approx(11, abs=0.05)  # 3d10 4s1
    assert {'Cu d', 'Cu s'} <= set(orbitals)
    silicon = own_tools.Run(os.path.join(config.EXAMPLES, 'example-Si-bands'))
    x, bands, ticks = silicon.bands()
    assert bands[0, :, :4].max() == pytest.approx(0, abs=1e-6)
    assert bands[0, :, 4].min() == pytest.approx(silicon.gap, abs=1e-6)
    assert len(x) == bands.shape[1] and ticks[0][0] == 0


def test_the_loss_function_belongs_to_the_dielectric_function():
    r = own_tools.Run(os.path.join(config.EXAMPLES, 'example-Si-optics'))
    w, eps = r.epsilon()
    assert np.allclose(r.loss()[1], eps.imag / np.abs(eps) ** 2)
    assert w[r.loss()[1].argmax()] == pytest.approx(16.7, abs=0.6)  # the measured plasmon of silicon
    with pytest.raises(ValueError, match='has the directions'):
        r.loss('q')


def test_the_most_complete_kernel_stands_for_the_material(tmp_path):
    source = os.path.join(config.EXAMPLES, 'example-Si-optics')
    shutil.copy(os.path.join(source, 'job.json'), tmp_path)
    kernels = {
        'RPA': {'x': {'eps1': [12.0, 11.0, 5.0], 'eps2': [0.0, 0.1, 9.0]}},
        'ALDA': {'x': {'eps1': [12.6, 11.6, 5.2], 'eps2': [0.0, 0.1, 9.5]}},
        'BSE': {'w': [0.0, 1.0], 'x': {'eps1': [4.0, 4.1], 'eps2': [0.0, 0.3]}},
    }
    results = {'tddft': {'w': [0.0, 2.0, 4.0], 'kernels': kernels}}
    (tmp_path / 'results.json').write_text(json.dumps(results), encoding='utf-8')
    w, eps = own_tools.Run(tmp_path).epsilon()
    assert w.tolist() == [0, 2, 4] and eps[0] == 12.6
    assert sorted(response.RANK, key=response.RANK.get) == list(own_tools.KERNELS)
    del kernels['RPA'], kernels['ALDA']
    (tmp_path / 'results.json').write_text(json.dumps(results), encoding='utf-8')
    w, eps = own_tools.Run(tmp_path).epsilon()
    assert w.tolist() == [0, 1] and eps[1] == 4.1 + 0.3j


def test_what_a_run_must_have_is_checked_before_it_starts():
    q = {'goal': 'own_studio_other_isotopes', 'params': {}, 'extra': {'base': 'example-Si-dos'}}
    with pytest.raises(ValueError, match='does not have vibrations'):
        workflow.prepare(q)
    with pytest.raises(ValueError, match='Choose the finished run'):
        workflow.prepare({**q, 'extra': {}})
    assert {x['id'] for x in own_calculations.fitting(['phonons'])} >= {
        'example-Si-phonons',
        'example-Si-motion',
    }
    assert 'example-Si-dos' not in {x['id'] for x in own_calculations.fitting(['phonons'])}
    assert own_calculations.missing([os.path.basename(sys.executable), 'no-such-program']) == [
        'no-such-program'
    ]


# ---------------------------------------------------------------- results
def test_large_results_go_into_files_of_their_own(folder):
    text = FILE % (
        'import numpy as np',
        """a = earlier.atoms
    b = a.copy()
    b.positions[0] += 0.3
    x = np.arange(20) / 20
    wave = np.cos(2 * np.pi * x)[:, None, None] * np.ones((20, 12, 8))
    return {'volumes': [{'title': 'Wave', 'values': wave, 'unit': 'V'}, {'title': 'Box', 'values': wave, 'cell': np.eye(3), 'origin': [1, 2, 3]}],
            'movies': [{'title': 'Move', 'frames': [a, b], 'labels': ['one', 'two']}],
            'structures': [{'title': 'Moved', 'atoms': b}],
            'maps': [{'title': 'M', 'x': [0, 1, 2], 'y': [0, 1], 'z': [[1, 2, 3], [4, 5, np.nan]]}]}""",
    )
    own, d = start(text, 'example-Si-dos')
    assert own['volumes'][0] == {'title': 'Wave', 'unit': 'V', 'shape': [20, 12, 8], 'min': -1.0, 'max': 1.0}
    assert own['movies'][0]['frames'] == 2 and own['maps'][0]['z'][1][2] is None
    whole = own_calculations.part(d, 'volume', 1)
    assert whole['shape'] == [20, 12, 8] and 'cell' not in whole
    box = own_calculations.part(d, 'volume', 2)
    assert box['origin'] == [1, 2, 3] and box['periodic'] is False
    film = own_calculations.part(d, 'movie', 1)
    off = np.array(film['off'])
    assert off.shape[0] == 2 and np.allclose(off[0], 0) and off[1].max() == pytest.approx(0.3, abs=1e-3)
    text = own_calculations.cube(d, 1).splitlines()
    assert [int(line.split()[0]) for line in text[2:6]] == [2, 20, 12, 8]
    job = read_json(os.path.join(d, 'job.json'))
    T = result_tables.tables(job, {'own': own}, {})
    assert T['map1'].splitlines()[0] == 'x,y,z' and len(T['map1'].splitlines()) == 7
    with pytest.raises(ValueError, match='no such part'):
        own_calculations.part(d, 'volume', 3)


def test_a_large_volume_is_drawn_with_fewer_points():
    x = np.arange(60) / 60
    wave = np.cos(2 * np.pi * x)[:, None, None] * np.ones((60, 60, 60))
    small = own_tools.packed(wave, most=20**3)
    assert small['shape'] == [20, 20, 20] and small['max'] == pytest.approx(1, abs=1e-5)
    import base64

    a = np.frombuffer(base64.b64decode(small['data']), '<f4').reshape(20, 20, 20)
    assert np.allclose(a[:, 0, 0], np.cos(2 * np.pi * np.arange(20) / 20), atol=1e-5)
    cut = own_tools.packed(wave[:, :50, :], cell=np.diag([6, 5, 6]), most=20**3)
    assert np.allclose(np.diag(cut['cell']) / cut['shape'], 0.3)  # the points keep their places


@pytest.mark.parametrize(
    'out, reason',
    [
        ({'pictures': []}, 'must return a dictionary'),
        ({'numbers': [['a', 1, 'eV']], 'colour': 1}, '"colour" is not among'),
        ({'numbers': [['a']]}, 'name, value, unit'),
        ({'curves': [{'x': [1, 2], 'y': [1]}]}, '2 values of x but 1 of y'),
        ({'maps': [{'x': [1, 2, 3], 'y': [1, 2], 'z': np.zeros((3, 2))}]}, r'z\[i\]\[j\] belongs to y\[i\]'),
        ({'maps': [{'x': [2, 1], 'y': [1, 2], 'z': np.zeros((2, 2))}]}, 'must go up'),
        ({'numbers': [['a', 1j, '']]}, 'complex'),
        ({'volumes': [{'values': np.zeros((2, 2))}]}, 'three directions'),
        ({'movies': [{'frames': [Atoms('H'), Atoms('He')]}]}, 'same atoms'),
        ({'structures': [{'title': 'a'}]}, 'atoms is missing'),
    ],
)
def test_what_is_wrong_with_a_result(out, reason, tmp_path):
    with pytest.raises((TypeError, ValueError), match=reason):
        own_tools.checked(out, str(tmp_path))


# ---------------------------------------------------------------- other programs
def test_other_programs_are_started_and_read(folder, monkeypatch):
    monkeypatch.chdir(folder)
    out = own_tools.program(
        [sys.executable, '-c', 'print("Energy =  -1.5D+01 eV"); print(input())'], text='hello', output='a.out'
    )
    assert own_tools.number(out, 'Energy') == -15 and 'hello' in out
    assert (folder / 'a.out').read_text() == out
    with pytest.raises(RuntimeError, match='was not found'):
        own_tools.program('no-such-program')
    with pytest.raises(RuntimeError, match='code 3(.|\n)*too hot'):
        own_tools.program([sys.executable, '-c', 'print("too hot"); raise SystemExit(3)'])
    with pytest.raises(ValueError, match='not in the output'):
        own_tools.number(out, 'Pressure')


def test_the_earlier_results_travel_to_a_cluster(folder):
    import io
    import tarfile

    _, d = start('other_isotopes', 'example-Si-phonons')
    with open(os.path.join(d, 'results.json'), 'w') as f:
        f.write('{}')
    with tarfile.open(fileobj=io.BytesIO(cluster._pack(d))) as t:
        names = set(t.getnames())
    assert {
        'earlier/results.json',
        'earlier/job.json',
        'earlier/phonopy.yaml',
    } <= names and 'results.json' not in names


# ---------------------------------------------------------------- the calculations that come with Studio
def test_every_file_of_the_gallery_can_be_used():
    L = {g['id'][len(own_calculations.STUDIO) :]: g for g in own_calculations.gallery()}
    assert len(L) >= 9
    for g in L.values():
        assert g['what'] and g['gives'] and all(o['name'] for o in g['options'].values())
        if g['earlier']:
            assert own_calculations.fitting(g['needs']), f'no example for {g["name"]}'


def test_heavier_atoms_swing_more_slowly():
    own, _ = start('other_isotopes', 'example-Si-phonons', masses='Si 30')
    n = numbers(own)
    ratio = np.sqrt(28.0855 / 30)
    assert n['Highest vibration'] / n['It was'] == pytest.approx(ratio, rel=1e-4)
    assert n['Energy at rest'] / n['It was before'] == pytest.approx(ratio, rel=1e-4)
    assert 38 < n['Heat capacity at 300 K'] < 41  # two atoms; measured 39.6 J/(mol K)
    c = own['curves'][0]
    area = np.sum(np.array(c['y']['New masses'])) * (c['x'][1] - c['x'][0])
    assert area == pytest.approx(6, abs=0.1)  # three vibrations for each of two atoms


def test_the_film_has_the_size_that_phonopy_gives():
    import phonopy

    own, d = start(
        'crystal_at_temperature', 'example-Si-motion', temperature=300, picoseconds=40, pictures=400
    )
    with np.load(os.path.join(d, 'own_movie1.npz')) as z:
        x = z['x'].astype(float)
    ph = phonopy.load(
        os.path.join(d, 'earlier', 'phonopy.yaml'), log_level=0, primitive_matrix='P', symmetrize_fc=False
    )
    ph.run_mesh(
        [3, 3, 3], with_eigenvectors=True, is_mesh_symmetry=False, is_gamma_center=True
    )  # the waves that fit into its cell
    ph.run_thermal_displacements(temperatures=[300], freq_min=0.05)
    expected = ph.thermal_displacements.thermal_displacements[0].mean()
    assert np.mean((x - ph.supercell.positions) ** 2) == pytest.approx(expected, rel=0.03)
    assert own['numbers'][0][1] > np.sqrt(expected)  # long waves add to it


def test_the_electrons_of_copper_take_up_the_measured_heat():
    own, _ = start('heat_of_electrons', 'example-Cu-dos')
    n = numbers(own)
    assert n['Heat capacity per kelvin at low temperature'] == pytest.approx(
        0.70, abs=0.03
    )  # measured 0.69 mJ/(mol K^2)
    y = own['curves'][0]['y']
    assert y['All of the bands'][2] == pytest.approx(y['Straight line from low temperature'][2], rel=0.02)
    q = {'goal': 'own_studio_heat_of_electrons', 'params': {}, 'extra': {'base': 'example-Si-dos'}}
    d = runner.folder(runner.create(*workflow.prepare(q), start=False))
    p = subprocess.run([sys.executable, 'run.py'], cwd=d, capture_output=True, text=True)
    assert p.returncode and 'Si has a gap' in p.stderr.splitlines()[-1]


def test_a_fast_electron_loses_energy_as_bethe_says(monkeypatch):
    """All losses at one energy: the integral over it is known, and so are both results."""
    monkeypatch.syspath_prepend(own_calculations.GALLERY)
    import range_of_electrons as R

    E, plasmon = 5000 / R.HARTREE, 16.6 / R.HARTREE
    w = np.linspace(0.9 * plasmon, 1.1 * plasmon, 2001)
    loss = np.exp(-(((w - plasmon) / (0.01 * plasmon)) ** 2))
    loss *= (
        np.pi / 2 * plasmon / (loss.sum() * (w[1] - w[0]))
    )  # strength of a gas of electrons with this plasmon
    inverse, stopping = R.ways(np.array([E]), w, loss)
    v2 = 2 * E
    assert stopping[0] == pytest.approx(plasmon**2 / v2 * np.log(v2 / plasmon), rel=2e-3)
    assert inverse[0] == pytest.approx(
        plasmon / v2 * np.log(v2 / plasmon / np.sqrt(v2 / 2 / plasmon)), rel=0.01
    )
    own, _ = start('range_of_electrons', 'example-Si-optics')
    n = numbers(own)
    assert 20 < n['Mean free path at 1000 eV'] < 30 and 6.5 < n['Electrons per cell that take part'] < 8.2


def test_the_valence_band_of_mos2_is_made_of_molybdenum_at_the_corner():
    own, _ = start('orbital_in_zone', 'example-MoS2-berry', orbitals='Mo d', points=61)
    n = numbers(own)
    assert n['Share at the edge of the band'] > 0.75 > n['Smallest share']
    z = np.array(own['maps'][0]['z'])
    assert np.allclose(z, z[::-1, ::-1], atol=1e-6)  # the same at k and -k
    sulfur, _ = start('orbital_in_zone', 'example-MoS2-berry', orbitals='S', points=61)
    assert np.allclose(z + np.array(sulfur['maps'][0]['z']), 1, atol=0.35)
    assert numbers(sulfur)['Share at the edge of the band'] < 0.25


def test_the_map_of_an_orbital_in_a_crystal(monkeypatch, tmp_path):
    """A d is one orbital, not a letter in Cd; and the plane lies at one height, also where the third reciprocal vector leans over."""
    monkeypatch.syspath_prepend(own_calculations.GALLERY)
    from orbital_in_zone import run

    from studio.hamiltonian import Hamiltonian

    a = 6.48
    cell = [[0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]]
    h = Hamiltonian(cell, [('Cd1 s', (0, 0, 0)), ('Cd1 dz2', (0, 0, 0)), ('Te2 pz', (0.25,) * 3)], filled=2)
    h.onsite(3, 'Cd1 s').onsite(-9, 'd').onsite(0, 'Te2 pz')
    h.pairs(lambda d, p, q: -0.5 if p == q == 'Cd1 s' else 0, a)

    class Earlier:
        hamiltonian = staticmethod(lambda: h)

    ask = lambda **o: run(Earlier, {'orbitals': 'd', 'band': 1, 'kz': 0.5, 'points': 9, **o}, lambda *_: None)  # noqa: E731
    assert ask()['tables'][0]['rows'] == [['Cd1 dz2']]
    with pytest.raises(ValueError, match='no orbital "f"'):
        ask(orbitals='f')
    m = ask()['maps'][1]
    x = np.array(m['x']) * a / 2
    X, Y, z = *np.meshgrid(x, x), 2 * np.pi / a / 2 * a / 2  # half of the height of the third vector
    s = -2 * (np.cos(X) * np.cos(Y) + np.cos(Y) * np.cos(z) + np.cos(z) * np.cos(X)) + 3
    second = -(np.cos(2 * X) + np.cos(2 * Y) + np.cos(2 * z))
    assert np.array(m['z']) == pytest.approx(s + second, abs=1e-9)


def test_layers_are_told_apart(monkeypatch):
    monkeypatch.syspath_prepend(own_calculations.GALLERY)
    from sliding_layers import layers

    two = Atoms(
        'BNBN',
        scaled_positions=[[0, 0, 0], [1 / 3, 2 / 3, 0], [0, 0, 0.5], [2 / 3, 1 / 3, 0.5]],
        cell=[2.5, 2.5, 6.7, 90, 90, 120],
        pbc=True,
    )
    crystal, slides = layers(two)
    assert len(crystal) == 4 and slides.tolist() == [False, False, True, True]
    one = Atoms(
        'C2',
        scaled_positions=[[0, 0, 0.1], [1 / 3, 2 / 3, 0.1]],
        cell=[2.46, 2.46, 3.4, 90, 90, 120],
        pbc=True,
    )
    crystal, slides = layers(one)
    assert len(crystal) == 4 and slides.sum() == 2
    with pytest.raises(ValueError, match='nothing can slide'):
        layers(bulk('Si'))


def test_the_map_of_sliding_is_drawn_in_real_space(monkeypatch):
    """Six steps along each direction of a hexagonal layer fix these waves, so the map must be exact between the steps too."""
    monkeypatch.syspath_prepend(own_calculations.GALLERY)
    from sliding_layers import landscape

    cell = Atoms(cell=[2.5, 2.5, 6.6, 90, 90, 120]).cell
    G = 2 * np.pi * np.linalg.inv(cell[:2, :2]).T

    def f(r):
        return 3 - sum(np.cos(r @ g + 0.4) for g in (G[0], G[1], -G[0] - G[1])) + 0.2 * np.cos(2 * r @ G[1])

    s = np.arange(6) / 6
    steps = np.array([[f(a * cell[0, :2] + b * cell[1, :2]) for a in s] for b in s])
    x, z = landscape(steps, cell)
    assert x[0] == pytest.approx(-2.5) and x[-1] == pytest.approx(2.5)
    assert np.allclose(z, [[f(np.array([u, v])) for u in x] for v in x])


def test_the_push_along_a_vibration_carries_half_its_energy(monkeypatch):
    """At one swing of absolute zero the bonds hold a quarter of h f: half of the energy at rest, h f / 2."""
    monkeypatch.syspath_prepend(own_calculations.GALLERY)
    from gap_and_vibration import push_of

    ph = own_tools.Run(os.path.join(config.EXAMPLES, 'example-Si-phonons')).phonons()
    energy, push = push_of(ph, 0)
    top = analysis.phonons(os.path.join(config.EXAMPLES, 'example-Si-phonons'))['max_meV']
    assert energy == pytest.approx(top, abs=0.01) and np.allclose(push.sum(0), 0, atol=1e-8)
    ph.run_qpoints([[0, 0, 0]], with_dynamical_matrices=True)
    D = ph.qpoints.dynamical_matrices[0].real  # eV/(A^2 u)
    x = (push * np.sqrt(ph.masses)[:, None]).ravel()
    assert 1000 * x @ D @ x / 2 == pytest.approx(energy / 4, rel=1e-3)
    with pytest.raises(ValueError, match='shift of the whole crystal'):
        push_of(ph, 4)


@pytest.mark.parametrize(('largest', 'points'), [(2.0, 5), (0.03, 14), (0.5, 1)])
def test_the_gap_shifts_with_the_square_of_the_push(monkeypatch, largest, points):
    """With a stand-in for GPAW: levels that move with the square of the push. For some steps np.linspace has no zero in the middle."""
    monkeypatch.syspath_prepend(own_calculations.GALLERY)
    from gap_and_vibration import push_of, run

    earlier = own_tools.Run(os.path.join(config.EXAMPLES, 'example-Si-phonons'))
    push = push_of(earlier.phonons(), 0)[1]
    at = earlier.atoms

    class Stand(EMT):
        def get_ibz_k_points(self):
            return np.zeros((1, 3))

        def get_number_of_spins(self):
            return 1

        def get_eigenvalues(self, kpt=0, spin=0):
            s = ((self.moved - at.positions) * push).sum() / (push**2).sum()
            return np.array([-1.0, 0.0 + 0.02 * s**2, 1.0 - 0.03 * s**2, 2.0])

        def get_homo_lumo(self):
            return self.get_eigenvalues()[1:3]

    def attach(moved, **_):
        moved.calc = Stand()
        moved.calc.moved = moved.positions.copy()
        moved.get_potential_energy = lambda: 0.0
        return moved.calc

    out = run(at, attach, {'mode': 0, 'largest': largest, 'points': points}, lambda *_: None, earlier)
    n, x = numbers(out), out['curves'][0]['x']
    assert n['Move of the gap by this vibration at absolute zero'] == pytest.approx(-50, abs=1e-6)
    assert n['Gap with the atoms in place'] == pytest.approx(1.0) and 0 in x
    assert x[-1] == largest and len(x) == max(3, points // 2 * 2 + 1)


def test_dft_can_start_from_a_finished_run():
    """The atoms are those of the finished run, whatever the page sent, and the file gets both."""
    base = 'example-Si-phonons'
    st = read_json(os.path.join(config.EXAMPLES, base, 'job.json'))['structure']
    p = {
        'engine': 'gpaw',
        'functional': 'PBE',
        'ecut': 300,
        'kpts': [2, 2, 2],
        'smearing': 0.02,
        'conv': 1e-6,
        'fmax': 0.05,
        'options': {'points': 3},
    }
    q = {
        'goal': 'own_studio_gap_and_vibration',
        'params': p,
        'extra': {'base': base},
        'structure': S.to_dict(bulk('Cu')),
        'cores': 1,
    }
    job, b = workflow.prepare(q)
    assert job['structure']['atoms'][0][0] == 'Si' and np.allclose(job['structure']['cell'], st['cell'])
    assert 'str(text)), earlier())' in b['files']['calc.py'] and 'hamiltonian.py' in b['files']
    assert b['meta']['copies']['earlier/phonopy.yaml'].endswith('example-Si-phonons/phonopy.yaml')
    compile(b['files']['calc.py'], 'calc.py', 'exec')


# ---------------------------------------------------------------- its page
def test_its_page_repeats_the_warnings_of_the_run_it_reads():
    _, d = start('other_isotopes', 'example-Si-phonons')
    job = read_json(os.path.join(d, 'job.json'))
    assert job['name'] == 'Si: vibrations with other isotopes' and job['cores'] == 1
    L = own_calculations.trust(job)
    assert L[-1]['title'] == 'Builds on an earlier run' and all('fix' not in x for x in L)
    old = run_pages.results('example-Si-phonons')
    assert len(L) - 1 == len([x for x in old['trust'] if x['level'] in ('warn', 'bad')])
    text = report.methods(job, {}, {}, d)
    assert (
        'phonopy' in text.lower()
        and '"Vibrations with other isotopes" is a program of our own that works on these results' in text
    )


def test_a_run_without_its_copy_of_the_earlier_one_still_opens():
    """Someone may hand on a run without the folder earlier/, and the earlier run may be gone altogether."""
    own, d = start('other_isotopes', 'example-Si-phonons')
    job = read_json(os.path.join(d, 'job.json'))
    os.rename(os.path.join(d, 'earlier'), os.path.join(d, 'away'))
    assert own_calculations.parent(job)[0]['name'] == 'Silicon: phonons'
    assert 'PBEsol' in report.collect([job['id']])['runs'][0]['methods']
    job['extra']['base'] = '0101-000000-gone'
    files.write_json(os.path.join(d, 'job.json'), job)
    assert own_calculations.trust(job)[0]['title'] == 'The earlier run is missing'
    assert 'results of an earlier run' in report.collect([job['id']])['runs'][0]['methods']


def test_what_it_returns_is_json_for_browsers(folder):
    out = own_tools.checked({'numbers': [['a', np.float64('nan'), '']], 'notes': ('b',)}, str(folder))
    assert json.dumps(out, allow_nan=False) == '{"numbers": [["a", null, ""]], "notes": ["b"]}'


def guide_examples():
    with open(
        os.path.join(os.path.dirname(config.__file__), 'static', 'js', 'guide.js'), encoding='utf-8'
    ) as f:
        article = f.read().split("id: 'own'")[1].split("id: 'hamiltonian'")[0]
    return re.findall(r'\\`\\`\\`\n(""".*?)\\`\\`\\`', article, re.S)


def test_the_examples_in_the_guide_work():
    on_a_run, with_dft = guide_examples()
    n = numbers(start(on_a_run, 'example-Si-phonons')[0])
    assert n['Highest vibration'] == pytest.approx(63.3, abs=1)  # 15.3 THz, at the centre of the zone
    assert n['As a temperature'] == pytest.approx(734, abs=12)

    def attach(atoms):
        atoms.calc = EMT()

    copper = bulk('Cu', a=3.6)
    code = {}
    exec(with_dft, code)  # our own guide
    out = own_tools.checked(code['run'](copper.copy(), attach, {'strain': 1.0}, own_tools.progress), None)
    stretched = copper.copy()
    stretched.set_cell(copper.cell * 1.01, scale_atoms=True)
    energies = []
    for at in (copper, stretched):
        attach(at)
        energies.append(at.get_potential_energy())
    assert out['numbers'][0][1] == pytest.approx(energies[1] - energies[0], abs=1e-9)
    assert own_calculations.read(with_dft)['dft'] and not own_calculations.read(on_a_run)['dft']


def test_the_time_is_known_before_a_program_is_chosen():
    """The page asks for the time at every accuracy; the program is settled later."""
    r = read_json(os.path.join(config.EXAMPLES, 'example-Si-phonons', 'job.json'))
    q = {'structure': r['structure'], 'goal': 'own_studio_gap_and_vibration', 'cores': 2}
    q['extra'] = {'base': 'example-Si-phonons'}
    t = server.times(q)['times']
    assert 0 < t['quick'] < t['standard'] < t['tight']


def test_every_ready_calculation_has_a_picture_or_a_reason_not_to():
    drawn = {g['id'].removeprefix(own_calculations.STUDIO): g['picture'] for g in own_calculations.gallery()}
    films_and_numbers = {'crystal_at_temperature', 'input_for_pw'}
    assert {i for i, p in drawn.items() if not p} == films_and_numbers
    for p in filter(None, drawn.values()):
        values = np.concatenate([np.ravel(q) for q in p.get('line') or p['map']])
        assert values.min() >= 0 and values.max() <= 1000 and np.ptp(values) > 50
