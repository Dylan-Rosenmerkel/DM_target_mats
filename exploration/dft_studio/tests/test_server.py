"""The web server and the connection to the online databases (the latter against a small stand-in on this computer)."""

import json
import threading
import urllib.error
import urllib.parse
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

from studio import providers, server
from studio import structures as S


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
    assert {g['group'] for g in b['goals']} == {'start', 'property', 'advanced', 'built'}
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
