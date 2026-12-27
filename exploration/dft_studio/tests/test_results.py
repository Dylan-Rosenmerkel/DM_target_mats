"""The finished runs that come with Studio must open, and must still give the numbers they are known for."""

import copy
import glob
import json
import os
import re
import shutil
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
from ase import units
from ase.build import bulk

from studio import (
    HERE,
    REPO,
    advisor,
    analysis,
    config,
    edges,
    headlines,
    heat,
    items,
    library,
    response,
    result_sections,
    result_tables,
    result_trust,
    run_list,
    run_pages,
    runner,
    server,
    states,
)
from studio import structures as S
from studio.engines import qe_output
from studio.files import fingerprint, read_json, stored, write_json
from studio.units import BOHR, RYDBERG

EXAMPLES = [j['id'] for j in run_list.listing(examples=True)]


def item(r, label):
    return next(i['value'] for s in r['sections'] for i in s['items'] if i['label'] == label)


@pytest.mark.parametrize('jid', EXAMPLES)
def test_example_opens(jid):
    r = run_pages.results(jid)
    assert not r.get('analysis_error')
    assert r['sections'] or r['results'].get('converge')
    assert r['trust']
    assert not [t for t in r['trust'] if t['level'] == 'bad']
    for name in r['tables']:
        text, kind, file = server.csv({'id': jid, 'table': name})
        assert text.count(b'\n') > 0 and kind.startswith('text/csv') and file == f'{jid}-{name}.csv'


def test_silicon_numbers():
    gap = run_pages.results('example-Si-bands')
    assert item(gap, 'Band gap') == pytest.approx(0.58, abs=0.05)  # PBE; measured 1.17
    stiff = run_pages.results('example-Si-elastic')
    assert item(stiff, 'Bulk modulus') == pytest.approx(94, abs=4)  # measured 98
    top = run_pages.results('example-Si-phonons')
    assert item(top, 'Highest frequency') == pytest.approx(63.5, abs=1.5)  # measured 64.4


WITH_DOS = [n for n in sorted(os.listdir(config.EXAMPLES)) if n.endswith(('-dos', '-dos-soc'))]


@pytest.mark.parametrize('name', WITH_DOS)
def test_density_of_states_holds_every_electron(name):
    r = run_pages.results(name)['results']
    check_dos(r, r['nelectrons'])


def test_counting_states():
    """A simple cubic crystal with one orbital per atom, e = -2 t (cos x + cos y + cos z), and a second one whose band is flat."""
    n, t, width = 12, 0.7, 0.05
    x = 2 * np.pi * np.arange(n) / n
    band = -2 * t * (np.cos(x)[:, None, None] + np.cos(x)[:, None] + np.cos(x))
    flat = 9 + 1e-5 * band
    e = np.stack([band, flat], -1)
    own = np.stack([np.full_like(band, 0.25), np.ones_like(band)], -1)
    E, total, parts = states.density(e, {'a': own, 'b': 1 - own}, -6, 10, width)
    low = E < 7
    assert np.trapezoid(total[low], E[low]) == pytest.approx(1, abs=1e-6)
    assert np.trapezoid(total[~low], E[~low]) == pytest.approx(1, abs=1e-6)  # however flat
    assert total[~low].max() == pytest.approx(1 / (width * (2 * np.pi) ** 0.5), rel=0.02)
    assert np.allclose(parts['a'] + parts['b'], total)
    assert np.trapezoid(parts['a'][low], E[low]) == pytest.approx(0.25, abs=1e-6)
    # second and fourth moments of the band are 6 t^2 and 90 t^4, those of the Gaussian w^2 and 3 w^4
    for power, exact in ((2, 6 * t**2 + width**2), (4, 90 * t**4 + 36 * t**2 * width**2 + 3 * width**4)):
        assert np.trapezoid(total[low] * E[low] ** power, E[low]) == pytest.approx(exact, rel=5e-3)
    # a curve that ends inside the band does not fall there
    E2, cut, _ = states.density(e, {}, -6, 1.0, width)
    assert np.allclose(cut, np.interp(E2, E, total), atol=1e-3)


def test_unstable_crystal_has_a_headline(tmp_path):
    """C11 < C12: there is no bulk modulus to show, but something to say."""
    stress = {'0+': [0.2, 0.3, 0.3, 0, 0, 0], '0-': [-0.2, -0.3, -0.3, 0, 0, 0], '3+': [0, 0, 0, 0.1, 0, 0]}
    stress['3-'] = [-x for x in stress['3+']]
    raw = {'patterns': [0, 3], 'delta': 0.006, 'cubic': True, 'stress': stress}
    at = bulk('CuCl', 'zincblende', a=5.41)
    params = {'functional': 'PBE', 'engine': 'gpaw', 'ecut': 350, 'kpts': [4, 4, 4], 'options': {}}
    job = {'goal': 'elastic', 'engine': 'gpaw', 'params': params, 'structure': S.to_dict(at)}
    write_json(tmp_path / 'results.json', {'elastic_raw': raw, 'finished': True})
    assert headlines.headline(str(tmp_path), job).startswith('not stable')


def check_dos(r, electrons):
    x, gap = r['dos'], r['gap']['gap'] or 0
    e, total, parts = np.array(x['e']), np.sum(x['total'], axis=0), sum(map(np.array, x['parts'].values()))
    filled = e < gap / 2
    assert np.trapezoid(total[filled], e[filled]) == pytest.approx(electrons, rel=5e-3)
    if gap:
        assert np.interp(gap / 2, e, total) < 0.05 * total.max()  # zero is the top of the filled bands
    assert (parts <= total + 1e-3).all()  # a share, never more than the whole
    assert np.trapezoid(parts[filled], e[filled]) > 0.3 * electrons


def test_polar_crystal_obeys_lyddane_sachs_teller():
    """eps(0) / eps(infinity) = (LO / TO)^2, two numbers that the analysis obtains in different ways."""
    r = run_pages.results('example-BN-dfpt')
    ratio = item(r, 'Static dielectric constant') / item(r, 'Electronic dielectric constant')
    split = item(r, 'Highest longitudinal mode') / item(r, 'Strongest infrared line')
    assert ratio == pytest.approx(split**2, rel=2e-3)


def test_property_sheet():
    s = run_pages.sheet('example-silicon')
    assert len(s['jobs']) == 8 and len(s['sections']) >= 10


def test_the_parts_of_a_result_are_described():
    """docs/results_format.md names everything that a run may write: what the examples hold, and what the job scripts save."""
    with open(os.path.join(HERE, '..', 'docs', 'results_format.md'), encoding='utf-8') as f:
        rows = re.findall(r'^\| (`.*?) \|', f.read().split('## results.json')[1], re.M)
    described = {
        word for row in rows for name in re.findall(r'`([^`]+)`', row) for word in re.findall(r'\w+', name)
    }
    written = {}
    for jid in EXAMPLES:
        for key in read_json(os.path.join(config.EXAMPLES, jid, 'results.json')):
            written.setdefault(key, jid)
    for path in glob.glob(os.path.join(HERE, 'engines', '*.py')):
        with open(path, encoding='utf-8') as f:
            for key in re.findall(r'\bsave\((\w+)=', f.read()):
                written.setdefault(key, os.path.basename(path))
    assert len(written) > 50
    assert {k: where for k, where in written.items() if k not in described} == {}


def test_no_machine_paths_in_examples():
    for root, _, files in os.walk(config.EXAMPLES):
        for f in files:
            if f.endswith(('.json', '.txt', '.py', '.sh', '.in', '.out')):
                with open(os.path.join(root, f), errors='replace') as h:
                    text = h.read()
                assert '/root/' not in text and '/home/' not in text, os.path.join(root, f)


def test_missing_job():
    with pytest.raises(ValueError):
        run_pages.results('example-nothing')
    assert read_json('/nonexistent.json') is None


def test_progress_of_a_running_response_calculation(tmp_path):
    """Cut the finished output at several places: the reported fraction must rise from 0 to 1."""
    import json

    from studio import track

    d = runner.folder('example-BN-dfpt')
    job = read_json(os.path.join(d, 'job.json'))
    step = next(i for i, s in enumerate(job['steps'], 1) if s['cmd'][0].endswith('ph.x'))
    with open(os.path.join(d, 'ph.out')) as f:
        text = f.read()
    seen = []
    for share in (0.05, 0.3, 0.6, 1.0):
        (tmp_path / 'ph.out').write_text(text[: int(share * len(text))])
        st = {'status': 'running', 'step': step, 'started': 0, 'step_started': 0, 'step_name': 'x'}
        p = track.progress(str(tmp_path), job, st)
        assert p['label'].startswith('Vibrations: momentum')
        seen.append(p['fraction'])
    assert seen == sorted(seen) and seen[0] < 0.5 and seen[-1] > 0.35
    json.dumps(seen)


def test_progress_of_a_relaxation(tmp_path):
    """The steps written so far can be read while the program is still running."""
    import re

    from studio.engines import ENGINES
    from studio.files import read_text

    job = {'params': {'fmax': 0.02, 'relax_cell': True}}
    out = os.path.join(REPO, 'dft', 'SrSn2As2', 'relax', 'relax.out')
    text = read_text(out)
    n = int(re.search(r'number of atoms/cell\s+=\s+(\d+)', text)[1])
    names = re.findall(r'^\s+\d+\s+(\w+)\s+tau\(', text, re.M)[:n]
    job['structure'] = {'cell': np.eye(3).tolist(), 'atoms': [[s, 0, 0, 0] for s in names]}
    read = ENGINES['qe'].relaxation
    steps = [
        len(q['frames']) if (q := read(job, text[: int(x * len(text))])) else 0 for x in (0, 0.2, 0.6, 1)
    ]
    assert steps[0] == 0 and steps == sorted(steps) and steps[1] < steps[2] < steps[3] == 14


def test_gw_warns_when_the_gap_is_small_enough_for_inverted_bands():
    r = run_pages.results('example-Si-gw')

    def warned(gap):
        results = {**r['results'], 'gap_dft': {**r['results']['gap_dft'], 'gap': gap}}
        checks = result_trust.trust(r['job'], results, {'status': 'done'}, r['extra'])
        return any(t['title'] == 'Small gap: compare two grids' for t in checks)

    assert warned(0.1) and not warned(0.6)
    assert not any(t['title'].startswith('Small gap') for t in r['trust'])


def test_equation_of_state_gives_the_lattice_constant_of_the_usual_cell():
    r = run_pages.results('example-GaAs-eos')
    assert item(r, 'Lattice constant a') == pytest.approx(
        5.69, abs=0.01
    )  # the cell that was computed has 4.02
    assert not [i for s in r['sections'] for i in s['items'] if i['label'] == 'Lattice constant b']
    e, fit = r['results']['eos'], r['extra']['eos']
    lowest = np.argmin(fit['E'])
    assert fit['V'][lowest] == pytest.approx(e['V0'], abs=0.1)
    assert np.interp(e['V'], fit['V'], fit['E']) == pytest.approx(e['E'], abs=2e-3)
    assert 3 < fit['B1'] < 6 and fit['miss'] < 1


def test_stored_answers_are_renewed_when_their_source_changes(tmp_path):
    """phonons.json is trusted by the content of what it was made from, not by dates, which copying and version control change."""
    source = runner.folder('example-Si-phonons')
    with open(os.path.join(source, 'phonopy.yaml')) as f:
        (tmp_path / 'phonopy.yaml').write_text(f.read())
    kept = tmp_path / 'phonons.json'
    P = analysis.phonons(str(tmp_path))
    kept.write_text(json.dumps(dict(P, max_meV=1.0)))
    os.utime(kept, (1, 1))  # looks older than its source
    assert analysis.phonons(str(tmp_path))['max_meV'] == 1.0
    kept.write_text(json.dumps(dict(P, max_meV=1.0, version=None)))
    assert analysis.phonons(str(tmp_path))['max_meV'] == P['max_meV'] > 50
    with open(tmp_path / 'phonopy.yaml', 'a') as f:
        f.write('\n')
    kept.write_text(json.dumps(dict(P, max_meV=1.0)))
    assert analysis.phonons(str(tmp_path))['max_meV'] == P['max_meV']


def test_vibrations_of_a_crystal_with_no_stable_one():
    """All forces of silicon turned round: every frequency is imaginary. phonopy stopped with a panic, and the page of the run with it."""
    path = runner.folder('example-Si-phonons')
    with analysis.vibrations(path) as stable:
        ph = copy.deepcopy(stable)
    ph.force_constants = -ph.force_constants
    P = analysis._phonons(ph, 20)
    assert P['min_meV'] < -50 and np.max(P['freq_meV']) < 1e-3
    e, dos = (np.array(P['dos'][x]) for x in ('e_meV', 'dos'))
    assert np.trapezoid(dos, e) == pytest.approx(6, rel=0.02)  # all modes of two atoms
    assert e.max() <= 0


def test_the_program_does_not_change_itself(tmp_path, monkeypatch):
    """What an example does not bring along goes to the work folder: an app on a Mac that changes its own files does not start again."""
    monkeypatch.setattr(config, 'EXAMPLES', str(tmp_path / 'program'))
    monkeypatch.setattr(config, 'WORK', str(tmp_path / 'work'))
    calls = []

    def make():
        calls.append(1)
        return {'x': len(calls)}

    for place, kept in (
        (tmp_path / 'program' / 'example-A', tmp_path / 'work' / 'examples' / 'example-A'),
        (tmp_path / 'jobs' / 'B', tmp_path / 'jobs' / 'B'),
    ):
        place.mkdir(parents=True)
        first = stored(str(place), 'x.json', 1, make)
        assert stored(str(place), 'x.json', 1, make) == first == read_json(kept / 'x.json')
        assert stored(str(place), 'x.json', 2, make)['x'] == first['x'] + 1
        assert place == kept or not list(place.iterdir())


def test_examples_come_with_their_answers():
    """No example is worked out again, or changed, when somebody looks at it."""
    for d in sorted(os.listdir(config.EXAMPLES)):
        folder = os.path.join(config.EXAMPLES, d)
        if os.path.exists(os.path.join(folder, 'phonopy.yaml')):
            P = read_json(os.path.join(folder, 'phonons.json'))
            assert P['version'] == [analysis.PHONONS, fingerprint(os.path.join(folder, 'phonopy.yaml'))], d
        files = (read_json(os.path.join(folder, 'results.json')).get('heat') or {}).get('files')
        if files:
            version = [heat.VERSION, len(files), *(fingerprint(os.path.join(folder, f)) for f in files)]
            assert read_json(os.path.join(folder, 'heat.json'))['version'] == version, d
        if os.path.exists(os.path.join(folder, 'wannier_hr.dat')) and any(
            f.startswith('edge_') for f in os.listdir(folder)
        ):
            version = [edges.VERSION, fingerprint(os.path.join(folder, 'wannier_hr.dat'))]
            assert all(
                read_json(os.path.join(folder, f))['version'] == version
                for f in os.listdir(folder)
                if f.startswith('edge_')
            ), d


def test_a_sheet_looks_at_its_own_runs_only(monkeypatch):
    seen, real = [], run_pages.results
    monkeypatch.setattr(run_pages, 'results', lambda i, *a, **k: seen.append(i) or real(i, *a, **k))
    x = run_pages.sheet('example-silicon')
    assert len(x['jobs']) > 5 and set(seen) <= {j['id'] for j in x['jobs']}


def test_what_quantum_espresso_says_at_the_end_of_a_relaxation():
    start, done = '     BFGS Geometry Optimization\n', '   JOB DONE.\n'
    assert (
        qe_output.rested(start + '     bfgs converged in   7 scf cycles and   6 bfgs steps\n' + done) is True
    )
    assert qe_output.rested(start + '     The maximum number of steps has been reached.\n' + done) is False
    assert qe_output.rested(start) is None  # still running
    assert (
        qe_output.rested('!    total energy              =     -15.8 Ry\n' + done) is None
    )  # nothing was meant to move


def test_the_energy_of_a_hybrid_is_that_of_its_last_round():
    text = """
     site n.     atom                  positions (cryst. coord.)
         1           Si  tau(   1) = (  0.0000000  0.0000000  0.0000000  )

!    total energy              =     -15.80000000 Ry
!    total energy              =     -15.70000000 Ry
!!   total energy              =     -15.71000000 Ry
     Forces acting on atoms (cartesian axes, Ry/au):
     atom    1 type  1   force =     0.00000000    0.00000000    0.00100000
"""
    frame = qe_output.relax_frames(text, np.eye(3), ['Si'])[0][-1]
    assert frame['e'] == pytest.approx(-15.71 * RYDBERG) and frame['fmax'] == pytest.approx(
        0.001 * RYDBERG / BOHR
    )


def test_stiffness_of_a_layer_does_not_depend_on_the_empty_space(tmp_path):
    """Graphene with C11 = 350 and C12 = 60 N/m, once in a cell of 10 A and once of 20 A."""
    from ase.build import graphene

    seen = []
    for height in (10.0, 20.0):
        at = graphene(a=2.46, vacuum=height / 2)
        at.pbc = True
        a, b, d = 350 * 10 / height, 60 * 10 / height, 0.006
        C = {0: [a, b, 0.3, 0, 0, 0], 1: [b, a, 0.3, 0, 0, 0], 5: [0, 0, 0, 0, 0, (a - b) / 2]}
        stress = {f'{j}{s}': [k * d * x for x in C[j]] for j in C for s, k in (('+', 1), ('-', -1))}
        x = analysis.elastic({'stress': stress, 'delta': d, 'patterns': [0, 1, 5]}, at)
        assert x['layer'] and x['stable'] and np.shape(x['C']) == (3, 3)
        assert x['area'] == pytest.approx(205) and x['shear'] == pytest.approx(145)
        assert x['young'] == pytest.approx([350 - 60**2 / 350] * 2)
        assert x['nu'] == pytest.approx([60 / 350] * 2)
        density = at.get_masses().sum() * 1.66053906660e-27 / (2.46**2 * 3**0.5 / 2 * 1e-20)  # kg / m^2
        for v in x['directions'].values():  # the same in every direction
            assert v == pytest.approx([(145 / density) ** 0.5, (350 / density) ** 0.5])
        seen.append({k: x[k] for k in ('C', 'directions')})
    assert np.allclose(seen[0]['C'], seen[1]['C'])


def test_the_two_ways_to_stretch_a_layer_agree(tmp_path):
    """The area modulus from a scan of sizes is that of the energies, A E'' of the area, whatever the height of the cell."""
    from ase.build import graphene
    from ase.eos import EquationOfState

    for height in (10.0, 20.0):
        at = graphene(a=2.46, vacuum=height / 2)
        at.pbc = True
        k = 205 / 16.02176634  # eV / A^2
        area = at.get_volume() / height
        s = np.linspace(0.97, 1.03, 7)
        E = [k * area * (np.log(x**2)) ** 2 / 2 for x in s]
        V = [at.get_volume() * x**3 for x in s]
        V0, E0, B = EquationOfState(V, E, eos='birchmurnaghan').fit()
        eos = {
            'V': V,
            'E': E,
            'V0': V0,
            'E0': E0,
            'B_GPa': B * 160.2176634,
            'scale': (V0 / at.get_volume()) ** (1 / 3),
            'natoms': 2,
            'inside': True,
        }
        job = {
            'id': 'x',
            'goal': 'eos',
            'engine': 'gpaw',
            'params': {'functional': 'PBE', 'ecut': 450, 'kpts': [9, 9, 1], 'smearing': 0.1, 'options': {}},
            'structure': S.to_dict(at),
        }
        write_json(tmp_path / 'results.json', {'eos': eos, 'finished': True})
        r = result_sections.sections(job, read_json(tmp_path / 'results.json'), str(tmp_path))
        items = {i['label']: i['value'] for s_ in r['sections'] for i in s_['items']}
        assert 'Bulk modulus' not in items and 'Lattice constant c' not in items
        assert items['Area modulus'] == pytest.approx(205, rel=0.01)


def test_the_shown_vibrations_are_waves_that_the_forces_carry():
    """Every atom of a large cell is moved as the page moves it: exp(2 pi i q.x) with its whole position. The forces must then be -M w^2 u."""
    from phonopy.harmonic.force_constants import compact_fc_to_full_fc

    folder = os.path.join(config.EXAMPLES, 'example-Si-phonons')
    with analysis.vibrations(folder) as ph:
        fc = np.array(ph.force_constants)
    if fc.shape[0] != fc.shape[1]:
        fc = np.array(compact_fc_to_full_fc(ph.primitive, fc))
    x = ph.supercell.positions @ np.linalg.inv(ph.primitive.cell)
    kind = [list(ph.primitive.p2s_map).index(n) for n in ph.primitive.s2p_map]
    for q in ([0, 0, 0], [0.5, 0, 0.5], [0.5, 0.5, 0.5], [0.25, 0, 0.25]):
        for band in range(6):
            m = analysis.mode(folder, q, band)
            v = np.array(m['re']) + 1j * np.array(m['im'])
            u = (v[kind] * np.exp(2j * np.pi * x @ q)[:, None]).real
            force = -np.einsum('ijab,jb->ia', fc, u)
            omega = m['freq_meV'] * 1e-3 * units._e / units._hbar  # 1/s
            spring = 28.085 * units._amu * omega**2 / units._e * 1e-20  # eV/A^2; 27 for the hardest vibration
            assert np.abs(force + spring * u).max() < 1e-3, (q, band)


def test_two_requests_do_not_read_the_vibrations_of_each_other():
    """The infrared response switches off the long-range field for a moment. Whoever asks at that moment must still get it."""
    folder = os.path.join(config.EXAMPLES, 'example-BN-dfpt')
    d = read_json(os.path.join(folder, 'results.json'))['dfpt']
    momenta = [[0.02 * n, 0, 0] for n in range(1, 9)]
    alone = [analysis.mode(folder, q, 5)['freq_meV'] for q in momenta]
    light = response.infrared(folder, d)['LO_meV']
    with analysis.vibrations(folder) as ph:
        field, ph.nac_params = ph.nac_params, None
        ph.run_qpoints([momenta[0]])
        without = float(np.array(ph.qpoints.frequencies)[0, 5]) * 4.135667696
        ph.nac_params = field
    assert abs(alone[0] - without) > 5  # meV: the field matters here

    with ThreadPoolExecutor(6) as pool:
        lights = [pool.submit(response.infrared, folder, d) for _ in range(60)]
        together = [pool.submit(analysis.mode, folder, q, 5) for _ in range(20) for q in momenta]
        assert all(x.result()['LO_meV'] == light for x in lights)
        assert [x.result()['freq_meV'] for x in together] == pytest.approx(alone * 20, abs=1e-6)


@pytest.mark.parametrize('part', ['trust', 'tables'])
def test_an_error_in_the_checks_or_the_tables_leaves_the_results(monkeypatch, part):
    whole = run_pages.results('example-Si-phonons')
    assert whole['sections'] and whole['trust'] and whole['tables']

    def broken(*_):
        raise ZeroDivisionError('no reason')

    module = {'trust': result_trust, 'tables': result_tables}[part]
    broken.__module__ = module.__name__
    monkeypatch.setattr(items, 'STRICT', False)
    monkeypatch.setattr(module, part, broken)
    r = run_pages.results('example-Si-phonons')
    assert r['sections'] == whole['sections'] and 'analysis_error' not in r
    assert f'result_{part}: ZeroDivisionError: no reason' in ' '.join(x['text'] for x in r['trust'])
    assert r['tables'] == ([] if part == 'tables' else whole['tables'])


def test_a_run_that_could_not_be_read_says_so(tmp_path, monkeypatch):
    """In the list and on its page, instead of an empty page that looks finished."""
    monkeypatch.setattr(config, 'JOBS', str(tmp_path))
    d = tmp_path / '1224-000000-Si-scf'
    shutil.copytree(runner.folder('example-Si-phonons'), d)
    (d / 'results.json').unlink()
    job = dict(read_json(str(d / 'job.json')), id=d.name)
    write_json(str(d / 'job.json'), job)
    write_json(str(d / 'state.json'), {'status': 'done', 'finished': 1.0, 'collect_error': 'KeyError: 1'})
    row = next(x for x in run_list.listing() if x['id'] == d.name)
    assert row['error'] == 'The results could not be read'
    assert run_pages.results(d.name)['state']['collect_error'] == 'KeyError: 1'


def test_evaluations_take_turns():
    """Never two at once, but behind a very long one nobody waits for good."""
    inside, most, seen = [0], [0], []

    def work(seconds, patience):
        with run_pages.turn(patience):
            inside[0] += 1
            most[0] = max(most[0], inside[0])
            seen.append(time.time())
            time.sleep(seconds)
            inside[0] -= 1

    several = [threading.Thread(target=work, args=(0.05, 5)) for _ in range(5)]
    for x in several:
        x.start()
    for x in several:
        x.join()
    assert most == [1] and len(seen) == 5
    long = threading.Thread(target=work, args=(1.0, 5))
    long.start()
    time.sleep(0.1)
    start = time.time()
    work(0, 0.1)
    assert 0.05 < seen[-1] - start < 0.6 and long.is_alive()
    long.join()
    work(0, 5)  # the place is free again
    assert not run_pages._TURN.locked()


def test_a_gap_where_the_crystal_has_none():
    """Graphite on a grid that misses the corner K shows a gap. The page says so, and offers a grid that holds K."""
    graphite = S.from_dict(library.get('cur-C-graphite'))
    assert result_trust.through_corner(graphite, [13, 13, 4]) == [15, 15, 4]
    assert result_trust.through_corner(graphite, [12, 12, 4]) is None
    assert result_trust.through_corner(S.from_dict(library.get('cur-Si-diamond')), [13, 13, 13]) is None
    p = {**advisor.advise(graphite, 'scf', 'quick', 0.0)['params'], 'kpts': [13, 13, 4]}
    job = {'goal': 'scf', 'engine': 'gpaw', 'params': p, 'structure': S.to_dict(graphite), 'gap_exp': 0.0}

    def said(gap, **more):
        r = {'gap': {'gap': gap, 'metal': gap == 0}}
        return [
            x
            for x in result_trust.trust({**job, **more}, r, {'status': 'done'}, {})
            if x['title'] == 'Measured: no gap'
        ]

    (x,) = said(0.78)
    assert x['level'] == 'warn' and '0.78 eV' in x['text'] and x['fix']['params'] == {'kpts': [15, 15, 4]}
    assert not said(0.0) and not said(0.78, gap_exp=None) and not said(0.78, gap_exp=0.8)
