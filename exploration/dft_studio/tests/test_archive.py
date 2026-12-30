"""A person's work survives: the backup, the way back, another computer, and the list of earlier results of the Rate Lab."""

import json
import os
import urllib.request
import zipfile

import pytest

from studio import archive, config, library, rate_book, server, server_uploads
from studio import structures as S
from studio.files import read_json, write_json


def setup(mass):
    return {'model': 'dark_photon', 'sources': [{'id': 'job:x'}], 'mass': mass}


def fill(work, si):
    """A work folder with one of everything."""
    for name, status in (('1223-000001-Si-scf', 'done'), ('1223-000002-Si-bands', 'running')):
        d = work / 'jobs' / name
        (d / 'tmp').mkdir(parents=True)
        (d / 'tmp' / 'wave.dat').write_text('large')
        (d / 'bands.gpw').write_text('wave functions')
        (d / 'out.txt').write_text(f'text of {name}\n' * 50)
        write_json(d / 'job.json', {'goal': 'scf', 'name': name, 'structure': S.to_dict(si)})
        write_json(d / 'state.json', {'status': status, 'pid': 1, 'heartbeat': 5.0, 'created': 1.0})
        write_json(d / 'notes.json', {'star': True})
    library.add('My silicon', si)
    (work / 'own' / 'models').mkdir(parents=True)
    write_json(work / 'own' / 'models' / 'own-force.json', {'name': 'Force'})
    (work / 'own' / 'calculations').mkdir()
    (work / 'own' / 'calculations' / 'own_strain.py').write_text('NAME = "Strain"\n')
    rate_book.keep('Dark photon, Si, 10 MeV', '1.5 events per kg and year', setup(1e7))
    config.store({'clusters': [{'name': 'Rack', 'host': 'me@login.example.edu', 'scheduler': 'slurm'}]})


def elsewhere(monkeypatch, folder):
    """The work folder of another computer."""
    folder.mkdir()
    for name, inside in (
        ('WORK', ''),
        ('JOBS', 'jobs'),
        ('USER', 'user_materials'),
        ('CONFIG', 'config.json'),
    ):
        monkeypatch.setattr(config, name, str(folder / inside))


@pytest.fixture
def si():
    from ase.build import bulk

    return bulk('Si')


def test_a_functional_and_a_model_with_the_same_name(work, tmp_path, monkeypatch, si):
    for kind in ('functionals', 'models'):
        (work / 'own' / kind).mkdir(parents=True)
        write_json(work / 'own' / kind / 'own-mine.json', {'name': kind})
    assert archive.contents()['own'] == 2
    with open(tmp_path / 'all.zip', 'wb') as f:
        archive.write(f)
    elsewhere(monkeypatch, tmp_path / 'elsewhere')
    assert archive.restore(tmp_path / 'all.zip')['own'] == 2
    for kind in ('functionals', 'models'):
        assert read_json(tmp_path / 'elsewhere' / 'own' / kind / 'own-mine.json') == {'name': kind}


def test_everything_reaches_another_computer(work, tmp_path, monkeypatch, si):
    fill(work, si)
    have = archive.contents()
    assert {k: have[k] for k in ('runs', 'materials', 'own', 'rates')} == {
        'runs': 2,
        'materials': 1,
        'own': 2,
        'rates': 1,
    }
    with open(tmp_path / 'b.zip', 'wb') as f:
        archive.write(f)
    text = (work / 'jobs' / '1223-000001-Si-scf' / 'out.txt').read_text()
    material = library.users()[0]
    elsewhere(monkeypatch, tmp_path / 'there')
    added = archive.restore(tmp_path / 'b.zip')
    assert added == {'runs': 2, 'materials': 1, 'own': 2, 'kept': 0, 'rates': 1, 'clusters': 1}
    there = tmp_path / 'there'
    d = there / 'jobs' / '1223-000001-Si-scf'
    assert (d / 'out.txt').read_text() == text and read_json(d / 'notes.json') == {'star': True}
    # Working files and wave functions are no results
    assert not (d / 'tmp').exists() and not (d / 'bands.gpw').exists()
    assert library.users()[0] == material
    assert (there / 'own' / 'calculations' / 'own_strain.py').read_text() == 'NAME = "Strain"\n'
    assert [e['title'] for e in rate_book.entries()] == ['Dark photon, Si, 10 MeV']
    assert config.load()['clusters'][0]['name'] == 'Rack'
    # nothing here can still be calculating
    s = read_json(there / 'jobs' / '1223-000002-Si-bands' / 'state.json')
    assert s['status'] == 'stopped' and 'pid' not in s
    assert read_json(d / 'state.json')['status'] == 'done'
    # nothing is left of the way there, and a second time changes nothing
    assert not [f for f in os.listdir(there) if f.startswith('restore-')]
    again = archive.restore(tmp_path / 'b.zip')
    assert again == {'runs': 0, 'materials': 0, 'own': 0, 'kept': 5, 'rates': 0, 'clusters': 0}


def test_a_backup_never_replaces_anything(work, tmp_path, si):
    fill(work, si)
    with open(tmp_path / 'b.zip', 'wb') as f:
        archive.write(f)
    note = work / 'jobs' / '1223-000001-Si-scf' / 'notes.json'
    write_json(note, {'star': False, 'note': 'written later'})
    assert archive.restore(tmp_path / 'b.zip')['runs'] == 0
    assert read_json(note)['note'] == 'written later'


def test_files_that_do_not_belong_in_a_backup(work, tmp_path):
    """A file made by somebody else cannot write outside the folders of the work, nor bring settings that name programs to start."""
    bad = [
        '../outside.txt',
        'jobs/../../outside.txt',
        '/etc/outside.txt',
        'jobs/..\\outside/a.txt',
        'config.json',
        'own/calculations/plain.py',
        'jobs/example-Si/job.json',
        'user_materials/../own/x.json',
    ]
    assert [archive.kind_of(b) for b in bad] == [None] * len(bad)
    with zipfile.ZipFile(tmp_path / 'b.zip', 'w') as z:
        z.writestr(
            'backup.json', json.dumps({'kind': archive.KIND, 'rates': [{'id': 'x'}, 3], 'clusters': [3]})
        )
        for b in bad:
            z.writestr(b, '{}')
        z.writestr('jobs/no-run-at-all/readme.txt', 'text')
    before = sorted(p for p in work.rglob('*') if p.name != 'b.zip')
    assert not any(archive.restore(tmp_path / 'b.zip').values())
    after = sorted(p for p in work.rglob('*') if p.name not in ('b.zip', 'rates.json'))
    assert after == before


def test_other_files_are_refused(work, tmp_path):
    (tmp_path / 'a.zip').write_text('no zip')
    with zipfile.ZipFile(tmp_path / 'b.zip', 'w') as z:
        z.writestr('vasprun.xml', '')
    for name in ('a.zip', 'b.zip'):
        with pytest.raises(ValueError, match='not a backup'):
            archive.restore(tmp_path / name)


def test_rates_are_kept_newest_first(work):
    for m in (1e6, 1e7, 1e6):
        rate_book.keep(f'at {m:g}', '1 event', setup(m))
    assert [e['title'] for e in rate_book.entries()] == ['at 1e+06', 'at 1e+07']  # the same settings once
    rate_book.forget(rate_book.entries()[0]['id'])
    assert [e['title'] for e in rate_book.entries()] == ['at 1e+07']
    with pytest.raises(ValueError):
        rate_book.keep('x', 'y', {'mass': 1})
    write_json(os.path.join(config.WORK, 'rates.json'), {'not': 'a list'})
    assert rate_book.entries() == []


def test_backup_through_the_page(base, tmp_path):
    """The download, whose length is not known when it begins, is a whole file; and the way back takes it."""
    with urllib.request.urlopen(base + '/api/backup', timeout=60) as r:
        assert (
            'DFT-Studio-backup-' in r.headers['Content-Disposition'] and r.headers['Content-Length'] is None
        )
        body = r.read()
    (tmp_path / 'b.zip').write_bytes(body)
    with zipfile.ZipFile(tmp_path / 'b.zip') as z:
        assert z.testzip() is None and 'backup.json' in z.namelist()

    def post(path, data):
        q = urllib.request.Request(base + path, data=data, headers={'X-Studio': server.TOKEN})
        with urllib.request.urlopen(q, timeout=60) as r:
            return json.load(r)

    session = post('/api/upload?name=b.zip', body)['session']
    added = post('/api/bring_back', json.dumps({'session': session}).encode())
    assert added['runs'] == 0
    assert not os.path.isdir(server_uploads.folder(session))
