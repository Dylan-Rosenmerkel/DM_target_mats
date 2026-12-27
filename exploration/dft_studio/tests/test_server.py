"""The web server and the connection to the online databases (the latter against a small stand-in on this computer)."""

import glob
import io
import json
import os
import re
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import ase.io
import pytest

import studio
from studio import advisor, app, builders, config, providers, runner, server, workflow
from studio import structures as S
from studio.files import read_json, write_json


def call(base, path, data=None, headers=None):
    q = urllib.request.Request(base + path, headers=headers or {})
    if data is not None:
        q.data = json.dumps(data).encode()
        q.add_header('Content-Type', 'application/json')
        q.add_header('X-Studio', server.TOKEN)
    try:
        with urllib.request.urlopen(q, timeout=60) as r:
            return r.status, r.read()
    except urllib.error.HTTPError as e:
        return e.code, e.read()


def test_pages(base):
    for p in ('/', '/app.css', '/js/core.js'):
        code, body = call(base, p)
        assert code == 200 and body
    assert call(base, '/nope')[0] == 404
    assert call(base, '/../server.py')[0] in (400, 403, 404)


def test_boot_describes_everything(base):
    b = json.loads(call(base, '/api/boot')[1])
    assert len(b['materials']) > 300 and len(b['functionals']) >= 40
    assert {g['group'] for g in b['goals']} == {'start', 'electrons', 'atoms', 'orbitals', 'order', 'built'}
    assert b['examples']


def test_crystal_pictures(base):
    code, text = call(base, '/api/pictures', {'ids': ['cur-GaAs-zincblende', 'nothing']})
    d = json.loads(text)
    assert (
        code == 200
        and list(d) == ['cur-GaAs-zincblende']
        and sorted(d['cur-GaAs-zincblende']['e']) == ['As', 'Ga']
    )


def test_only_the_page_may_give_orders(base, si):
    q = {'structure': S.to_dict(si), 'ops': []}
    assert call(base, '/api/structure', q)[0] == 200
    r = urllib.request.Request(base + '/api/structure', data=json.dumps(q).encode())
    with pytest.raises(urllib.error.HTTPError):  # another web page does not know the token
        urllib.request.urlopen(r, timeout=20)
    assert call(base, '/api/boot', headers={'Host': 'evil.example'})[0] in (400, 403)


def test_files_stay_inside_the_run(base):
    name = urllib.parse.quote('../../studio/server.py')
    assert call(base, f'/api/file?id=example-Si-gap&name={name}')[0] in (400, 403, 404)
    assert call(base, '/api/file?id=example-Si-gap&name=calc.py')[0] == 200


def test_downloads_of_any_size(base, si):
    """A file and a bundle are sent piece by piece: what arrives is the same."""
    job = {
        'name': 'x',
        'goal': 'scf',
        'engine': 'gpaw',
        'formula': 'Si',
        'params': {},
        'structure': S.to_dict(si),
    }
    jid = runner.create(job, {'files': {'a.txt': ''}, 'steps': []}, start=False)
    content = os.urandom(3_500_000)
    path = os.path.join(runner.folder(jid), 'a.txt')
    with open(path, 'wb') as f:
        f.write(content)
    assert call(base, f'/api/file?id={jid}&name=a.txt&download=1') == (200, content)
    assert call(base, f'/api/file?id={jid}&name=a.txt&tail=100') == (200, content[-100:])
    assert call(base, f'/api/file?id={jid}&name=a.txt')[1] == content[: server.MAXVIEW]
    code, body = call(base, f'/api/bundle?id={jid}')
    assert code == 200
    with zipfile.ZipFile(io.BytesIO(body)) as z:
        assert z.read(f'{jid}/a.txt') == content
    os.truncate(path, 0)
    assert call(base, f'/api/file?id={jid}&name=a.txt&download=1') == (200, b'')


def test_everything_can_be_taken_away(base):
    """All tables in one file, equal to the single ones; the crystal as other programs read it."""
    run = 'example-Si-dos'
    names = json.loads(call(base, f'/api/job?id={run}')[1])['tables']
    z = zipfile.ZipFile(io.BytesIO(call(base, f'/api/tables?id={run}')[1]))
    assert names and sorted(z.namelist()) == [f'{run}-tables/{n}.csv' for n in names]
    for n in names:
        assert z.read(f'{run}-tables/{n}.csv') == call(base, f'/api/csv?id={run}&table={n}')[1], n
    relaxed = S.from_dict(builders.last_structure(runner.folder('example-Si-relax')))
    for form, reader in (('cif', 'cif'), ('vasp', 'vasp'), ('xyz', 'extxyz')):
        code, text = call(base, f'/api/crystal?id=example-Si-relax&format={form}')
        at = ase.io.read(io.StringIO(text.decode()), format=reader)
        assert code == 200 and set(at.symbols) == {'Si'}
        assert at.get_volume() / len(at) == pytest.approx(relaxed.get_volume() / len(relaxed), rel=1e-4)


def test_the_folder_of_a_run_opens(base, si, monkeypatch):
    """The program of the system gets the folder and nothing else; without one the answer names the folder."""
    job = {'structure': S.to_dict(si), 'goal': 'scf', 'params': advisor.advise(si, 'scf')['params']}
    run = runner.create(*workflow.prepare(job), start=False)
    shown = []
    monkeypatch.setattr(app, 'opener', lambda: 'files')
    monkeypatch.setattr(app.subprocess, 'Popen', lambda cmd, **k: shown.append(cmd))
    for what, folder in (({'id': run}, runner.folder(run)), ({}, config.WORK)):
        assert call(base, '/api/show_folder', what)[0] == 200
        assert shown.pop() == ['files', folder] and os.path.isdir(folder)
    assert call(base, '/api/show_folder', {'id': '../..'})[0] == 400 and not shown
    monkeypatch.setattr(app, 'opener', lambda: None)
    code, answer = call(base, '/api/show_folder', {'id': run})
    assert code == 400 and json.loads(answer)['error'].endswith(runner.folder(run))


def test_a_star_and_a_note_at_once(base, si):
    job = {
        'name': 'x',
        'goal': 'scf',
        'engine': 'gpaw',
        'formula': 'Si',
        'params': {},
        'structure': S.to_dict(si),
    }
    jid = runner.create(job, {'files': {}, 'steps': []}, start=False)
    for n in range(12):
        jobs = [('note', f'note {n}'), ('star', n % 2 == 0), ('rename', f'name {n}')]
        both = [
            threading.Thread(target=call, args=(base, '/api/job', {'id': jid, 'action': a, 'text': t}))
            for a, t in jobs
        ]
        for t in both:
            t.start()
        for t in both:
            t.join()
        with open(os.path.join(runner.folder(jid), 'job.json')) as f:
            j = json.load(f)
        assert (j['note'], j['star'], j['name']) == (f'note {n}', n % 2 == 0, f'name {n}')


def test_settings_say_what_is_wrong(base):
    code, body = call(base, '/api/settings', {'cores': 'four'})
    assert code == 400 and 'whole numbers' in json.loads(body)['error']
    assert config.load()['cores'] == 0


def test_no_reason_is_swallowed(monkeypatch, si):
    """A warning about the settings must not hide why the input files could not be written."""
    p = advisor.advise(si, 'scf')['params']
    q = {'structure': S.to_dict(si), 'goal': 'scf', 'params': dict(p, ecut=60)}
    monkeypatch.setattr(advisor, 'validate', lambda *a: [{'level': 'warn', 'text': 'low cutoff'}])

    def fail(*a, **k):
        raise ValueError('this cannot be written')

    monkeypatch.setattr(server.workflow, 'prepare', fail)
    said = [x['text'] for x in server.preview(q)['problems']]
    assert said == ['low cutoff', 'this cannot be written']


def test_reports_and_fermi_surfaces(base):
    code, body = call(base, '/api/report?id=example-Si-bands,example-MnF2-magnetic')
    d = json.loads(body)
    assert code == 200 and len(d['runs']) == 2 and d['references'] and '@article' in d['bibtex']
    code, body = call(base, '/api/fermi?id=example-MgB2-tc')
    d = json.loads(body)
    assert code == 200 and len(d['sheets']) == 3 and len(d['zone']['faces']) == 8
    assert len(body) < 4e6  # small enough for a page
    assert call(base, '/api/bxsf?id=example-MgB2-tc')[1].startswith(b' BEGIN_INFO')
    assert call(base, '/api/fermi?id=example-Si-bands')[1] == b'null'  # an insulator


def test_examples_are_read_only(base):
    code, body = call(base, '/api/job', {'action': 'delete', 'id': 'example-Si-gap'})
    assert code == 400 and b'cannot be changed' in body


def test_results_are_read_again_on_request(base, si, monkeypatch):
    p = advisor.advise(si, 'scf', 'quick', 1.0)['params']
    q = {'structure': S.to_dict(si), 'goal': 'scf', 'params': p, 'cores': 1, 'start': False}
    jid = json.loads(call(base, '/api/launch', q)[1])['id']
    d = runner.folder(jid)
    job = read_json(os.path.join(d, 'job.json'))
    write_json(os.path.join(d, 'job.json'), dict(job, engine='qe'))  # GPAW writes its results itself
    s = {'status': 'done', 'started': 1.0, 'finished': 2.0, 'collect_error': 'KeyError: 1'}
    write_json(os.path.join(d, 'state.json'), s)
    monkeypatch.setattr(runner, 'collected', lambda *_: {'energy_eV': -10.0})
    code, body = call(base, '/api/job', {'action': 'read', 'id': jid})
    assert code == 200 and 'collect_error' not in json.loads(body)
    r = json.loads(call(base, f'/api/job?id={jid}')[1])
    assert r['results']['energy_eV'] == -10.0 and 'collect_error' not in r['state']


def test_a_run_is_renamed_starred_deleted_and_brought_back(base, si):
    def act(action, text=None):
        code, body = call(base, '/api/job', {'action': action, 'id': jid, 'text': text})
        return code, json.loads(body)

    def listed():
        return {j['id']: j for j in json.loads(call(base, '/api/jobs')[1])['jobs']}

    p = advisor.advise(si, 'scf', 'quick', 1.0)['params']
    q = {'structure': S.to_dict(si), 'goal': 'scf', 'params': p, 'cores': 1, 'start': False}
    code, body = call(base, '/api/launch', q)
    assert code == 200, body
    jid = json.loads(body)['id']
    assert listed()[jid]['status'] == 'draft'
    assert act('rename', 'Silicon, my own')[0] == act('note', 'a = 5.431 A')[0] == 200
    assert act('star', True)[1] == {'star': True}
    j = listed()[jid]
    assert j['name'] == 'Silicon, my own' and j['star']
    assert act('star', False)[1] == {'star': False} and not listed()[jid]['star']

    assert act('delete')[1] == {'deleted': jid} and jid not in listed()
    assert act('star', True)[0] == 400  # nothing there to change
    assert act('restore')[0] == 200 and listed()[jid]['name'] == 'Silicon, my own'
    assert act('restore')[0] == 400  # it is already back


def test_the_bin_is_emptied_after_a_month(base, si):
    old, new = (os.path.join(config.TRASH, i) for i in ('1111-000000-Si-gap', '1222-000000-Si-gap'))
    os.makedirs(old), os.makedirs(new)
    long_ago = time.time() - 31 * 86400
    os.utime(old, (long_ago, long_ago))
    server.empty_trash()
    assert os.listdir(config.TRASH) == [os.path.basename(new)]


class Optimade(BaseHTTPRequestHandler):
    """Answers like an OPTIMADE server; the entry is GaAs."""

    def do_GET(self):
        q = urllib.parse.parse_qs(urllib.parse.urlparse(self.path).query)
        assert 'filter' in q
        d = {
            'data': [
                {
                    'id': 'x-1',
                    'attributes': {
                        'chemical_formula_reduced': 'AsGa',
                        'nsites': 2,
                        'nelements': 2,
                        'lattice_vectors': [[0, 2.83, 2.83], [2.83, 0, 2.83], [2.83, 2.83, 0]],
                        'cartesian_site_positions': [[0, 0, 0], [1.415, 1.415, 1.415]],
                        'species_at_sites': ['Ga', 'As'],
                        'species': [
                            {'name': 'Ga', 'chemical_symbols': ['Ga'], 'concentration': [1.0]},
                            {'name': 'As', 'chemical_symbols': ['As'], 'concentration': [1.0]},
                        ],
                    },
                }
            ],
            'meta': {'data_returned': 1},
        }
        self.send_response(200)
        self.send_header('Content-Type', 'application/json')
        self.end_headers()
        self.wfile.write(json.dumps(d).encode())

    def log_message(self, *a):
        pass


def test_database_search(monkeypatch):
    s = ThreadingHTTPServer(('127.0.0.1', 0), Optimade)
    threading.Thread(target=s.serve_forever, daemon=True).start()
    db = dict(providers.DATABASES[0], url=f'http://127.0.0.1:{s.server_address[1]}')
    r = providers.one(db, providers.query('GaAs'))
    s.shutdown()
    assert r['total'] == 1 and not r.get('error')
    x = r['items'][0]
    at = S.from_dict({'cell': x['cell'], 'atoms': x['atoms']})
    assert at.get_chemical_formula() == 'AsGa' and at.get_volume() == pytest.approx(2 * 2.83**3)


def test_database_out_of_reach():
    db = dict(providers.DATABASES[0], url='http://127.0.0.1:9')
    assert 'No connection' in providers.one(db, 'x')['error']


def test_queries():
    assert 'Sr' in providers.query('SrSn2As2')
    assert 'HAS ALL' in providers.query('Sr Sn As')


@pytest.mark.parametrize('chosen', [None, '3'])
def test_pages_do_not_fight_for_the_cores(chosen):
    """One thread, unless the user has chosen another number. With several, a page took over a minute while a calculation was running."""
    env = {k: v for k, v in os.environ.items() if not k.endswith('_NUM_THREADS')}
    if chosen:
        env['OMP_NUM_THREADS'] = chosen
    text = 'import sys, studio, os; assert "numpy" not in sys.modules; print(os.environ["OMP_NUM_THREADS"])'
    r = subprocess.run(
        [sys.executable, '-c', text], cwd=studio.ROOT, env=env, capture_output=True, text=True, check=True
    )
    assert r.stdout.strip() == (chosen or '1')


def test_every_name_of_the_page_is_declared_once():
    """All scripts share one global scope: a name declared in two files stops the second one from loading."""
    where = {}
    for path in sorted(glob.glob(os.path.join(server.STATIC, 'js', '*.js'))):
        with open(path, encoding='utf-8') as f:
            for name in re.findall(
                r'^(?:const|let|var|class|(?:async )?function\*?) +([\w$]+)', f.read(), re.M
            ):
                where.setdefault(name, []).append(os.path.basename(path))
    assert len(where) > 300
    assert {n: files for n, files in where.items() if len(files) > 1} == {}


def calls(text, name):
    """Every call name(...) of a script, from the name to its closing bracket."""
    for m in re.finditer(rf'(?<!function )\b{name}\(', text):
        depth, quote, i = 1, None, m.end()
        while depth:
            c = text[i]
            if quote:
                i += c == '\\'
                quote = None if c == quote else quote
            elif c in '\'"`':
                quote = c
            else:
                depth += (c in '([{') - (c in ')]}')
            i += 1
        yield text[m.start() : i]


def test_every_chart_says_how_to_read_it():
    found, silent = 0, []
    for path in sorted(glob.glob(os.path.join(server.STATIC, 'js', '*.js'))):
        with open(path, encoding='utf-8') as f:
            text = f.read()
        for name in ('chart', 'heat'):
            for call in calls(text, name):
                found += 1
                if not re.search(r'\bread\b', call):
                    silent.append((os.path.basename(path), call[:80]))
    assert found > 60 and silent == []
