"""The table of a material: which runs count, which value stands first, and that every label it looks for exists."""

import json
import os

import numpy as np
import pytest

from studio import config, library, run_pages
from studio import datasheet as D
from studio import structures as S

SILICON = 'cur-Si-diamond'


@pytest.fixture
def no_runs(tmp_path, monkeypatch):
    """Only the examples: runs of whoever starts the tests do not count."""
    monkeypatch.setattr(config, 'JOBS', str(tmp_path / 'jobs'))
    os.makedirs(config.JOBS)
    return config.JOBS


def rows(sheet):
    return {r['name']: r for g in sheet['groups'] for r in g['rows']}


def copy_of(example, jobs, name, **changes):
    """An example as an own run, with other entries in its job file."""
    d = os.path.join(jobs, name)
    os.makedirs(d)
    for f in ('results.json', 'state.json'):
        with open(os.path.join(config.EXAMPLES, example, f), encoding='utf-8') as h:
            text = h.read()
        with open(os.path.join(d, f), 'w', encoding='utf-8') as h:
            h.write(text)
    with open(os.path.join(config.EXAMPLES, example, 'job.json'), encoding='utf-8') as h:
        job = json.load(h)
    job.update(id=name, created=job['created'] + 1000, **changes)
    with open(os.path.join(d, 'job.json'), 'w', encoding='utf-8') as h:
        json.dump(job, h)
    return job


def test_silicon(no_runs):
    x = D.sheet(SILICON)
    r = rows(x)
    gap = r['Band gap']
    assert gap['measured']['value'] == 1.17 and gap['measured']['note'] == 'indirect'
    first = x['runs'][gap['values'][0]['run']]
    assert first['goal'] == 'gw'  # the most elaborate method first
    assert abs(gap['values'][0]['value'] - 1.102) < 1e-3
    names = [x['runs'][v['run']]['params']['functional'] for v in gap['values'][1:]]
    assert names[0] == 'TB09' and {'PBE', 'PBEsol'} == set(names[1:])
    assert r['Lattice constant a']['measured']['value'] == pytest.approx(5.431)
    assert r['Lattice constant a']['values'][0]['value'] == pytest.approx(5.4417, abs=1e-3)
    assert r['Bulk modulus']['values'][0]['unit'] == 'GPa'
    assert not x['others']
    assert 'Bands' in x['runs']['example-Si-bands']['has']


def test_the_numbers_are_those_of_the_runs(no_runs):
    """Every value of the table is one that the page of its run shows."""
    for material in (SILICON, 'cur-Al-fcc', 'cur-Pb-fcc', 'cur-MnF2-rutile', 'prj-SrSn2As2'):
        x = D.sheet(material)
        assert x['runs'], material
        for g in x['groups']:
            for r in g['rows']:
                for v in r['values']:
                    page = run_pages.results(v['run'])
                    shown = [(i['value'], i['unit']) for s in page['sections'] for i in s['items']]
                    assert (v['value'], v['unit']) in shown, (material, r['name'])


def test_another_crystal_made_from_the_material_does_not_count(no_runs):
    """A single layer is no bulk crystal, and neither is a strained cell; a supercell is, and so is another volume, which is marked."""
    x = D.sheet('cur-MoS2-2H')
    assert not x['runs'] and [o['id'] for o in x['others']] == ['example-MoS2-berry']

    at = S.from_dict(library.get(SILICON))
    pulled = at.copy()
    pulled.set_cell(at.cell * np.array([1, 1, 1.02]), scale_atoms=True)
    wide = at.copy()
    wide.set_cell(at.cell * 1.01, scale_atoms=True)
    for name, crystal in (('pulled', pulled), ('double', S.primitive(at).repeat((2, 1, 1))), ('wide', wide)):
        copy_of('example-Si-dos', no_runs, name, structure=S.to_dict(crystal))
    x = D.sheet(SILICON)
    assert [o['id'] for o in x['others']] == ['pulled']
    assert x['runs']['double']['volume'] is None
    assert x['runs']['wide']['volume'] == pytest.approx(100 * (1.01**3 - 1), abs=1e-6)


def test_one_line_for_every_method(no_runs):
    """Two runs with the same functional share a line: the finer settings win, then the newer run."""
    before = rows(D.sheet(SILICON))['Band gap']['values']
    with open(os.path.join(config.EXAMPLES, 'example-Si-dos', 'job.json'), encoding='utf-8') as h:
        p = json.load(h)['params']
    copy_of('example-Si-bands', no_runs, 'fine', params=dict(p, quality='tight'))
    copy_of('example-Si-bands', no_runs, 'heavy', params=dict(p, soc=True))
    copy_of('example-Si-bands', no_runs, 'magnet', params=dict(p, spin=True))
    copy_of('example-Si-bands', no_runs, 'other', params=p, material_id=None)
    after = rows(D.sheet(SILICON))['Band gap']['values']
    assert len(after) == len(before) + 2  # those with moments or spin-orbit coupling are methods of their own
    of = [v['run'] for v in after]
    assert of.index('magnet') < of.index('heavy') < of.index('fine')
    assert [v['more'] for v in after if v['run'] == 'fine'] == [2]
    assert {'heavy', 'fine'} <= {v['run'] for v in after} and 'other' not in {v['run'] for v in after}


def test_a_run_that_is_not_done_does_not_count(no_runs):
    copy_of('example-Si-dos', no_runs, 'stopped')
    with open(os.path.join(no_runs, 'stopped', 'state.json'), 'w', encoding='utf-8') as h:
        json.dump({'status': 'stopped'}, h)
    assert 'stopped' not in D.sheet(SILICON)['runs']


def test_every_label_exists():
    """The table finds numbers by the names that the sections give them; a name that changed there must change here."""
    source = ''
    here = os.path.dirname(D.__file__)
    for f in sorted(os.listdir(here)):
        if f.endswith('.py') and f != 'datasheet.py':
            with open(os.path.join(here, f), encoding='utf-8') as h:
                source += h.read()
    seen = set()
    for i in os.listdir(config.EXAMPLES):
        seen |= {
            (s['id'].split('-')[0], x['label']) for s in run_pages.results(i)['sections'] for x in s['items']
        }
    missing = []
    for _, group in D.ROWS:
        for name, places in group:
            for place in places:
                kind, label = (*place, name)[:2]
                if (kind, label) not in seen:
                    missing.append((kind, label))
    # what no example shows is made by these lines
    written = [(k, x) for k, x in missing if f"'{x}'" in source or x.startswith('Lattice constant ')]
    assert missing == written, sorted(set(missing) - set(written))


def test_materials_without_runs_or_measurements(no_runs):
    x = D.sheet('cur-ZnO-wurtzite')
    assert not x['runs'] and rows(x)['Band gap']['values'] == []
    assert {'Lattice constant a', 'Lattice constant c'} <= set(rows(x))
    assert D.sheet('prj-SrCd2As2')['groups'] == []  # a computed structure is no measurement
