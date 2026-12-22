"""The local web server behind the interface. Standard library only.

    python -m studio            starts it on http://127.0.0.1:8765 and opens the browser

It listens on this computer only. Every request must name localhost (stops other web sites from reaching it through DNS tricks) and every
request that changes something must carry the token that the page received at start."""
import argparse
import json
import mimetypes
import os
import secrets
import shutil
import sys
import tempfile
import threading
import time
import traceback
import urllib.parse
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np

from . import HERE, advisor, analysis, config, dm, library, providers, runner, workflow
from . import methods as M
from . import structures as S
from . import tools as T

STATIC, TOKEN, MAXBODY = os.path.join(HERE, 'static'), secrets.token_urlsafe(24), 20_000_000
LOCAL = ('localhost', '127.0.0.1', '::1')


class Bad(ValueError):
    """An error whose text is meant for the user."""


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


# ---------------------------------------------------------------- answers
def describe(at, full=True):
    """What the interface shows for a structure."""
    o = {'structure': S.to_dict(at), 'info': S.analyse(at), 'view': S.view(at)}
    if full:
        k, g = advisor.character(at); o['character'] = k; o['sites'] = T.sites(at) if len(at) < 400 else []
        try:
            m = T.molecules(at) if len(at) < 500 else []; seen = {}
            for x in m:
                q = seen.setdefault((x['formula'], x['dim']), {'formula': x['formula'], 'dim': x['dim'], 'natoms': x['natoms'], 'count': 0}); q['count'] += 1
            o['units'] = list(seen.values())
        except Exception:                                      # noqa: BLE001
            o['units'] = []
    return o


def structure(q):
    """{id} or {structure} or {text, format} plus optional {ops: [{op, ...}]} -> describe()."""
    if q.get('id'):
        r = library.get(q['id']); at = S.from_dict(r)
    elif q.get('text'):
        at = S.parse(q['text'], q.get('format', 'auto')); r = {}
    elif q.get('job'):
        j = runner._read(os.path.join(runner.folder(q['job']), 'job.json')); x = runner._read(os.path.join(runner.folder(q['job']), 'results.json'), {}); r = {}; at = S.from_dict(workflow.relaxed(j, x) if (x.get('relax') or {}).get('frames') else j['structure'])
    else:
        at = S.from_dict(q['structure']); r = {}
    for o in q.get('ops') or []:
        at = T.edit(at, o['op'], o)
    out = describe(at)
    if r:
        out['record'] = {k: v for k, v in r.items() if k not in ('atoms', 'cell', 'sites', 'cellpar')}
    return out


def tool(name, q):
    at = S.from_dict(q['structure']) if q.get('structure') else None
    if name == 'xrd':
        return {'peaks': T.xrd(at, float(q.get('wavelength', 1.5406)), float(q.get('tmax', 90)))}
    if name == 'bz':
        return T.bz(S.primitive(at))
    if name == 'pores':
        return T.pores(at)
    if name == 'voids':
        return {'sites': T.voids(at)}
    if name == 'epm':
        m, (k, x, X) = T.epm(q['material']); return {'x': x, 'e': m.bands(k), 'ticks': [[a, b] for a, b in zip(X, ('L', 'G', 'X', 'W', 'K', 'G'))], 'points': m.critical_points(), 'a': m.a}
    if name == 'carriers':
        return T.carriers(*[float(q[k]) for k in ('gap', 'me', 'mh', 'eps')], Nd=float(q.get('Nd') or 0), Na=float(q.get('Na') or 0), Ed=float(q['Ed']) if q.get('Ed') not in (None, '') else None, Ea=float(q['Ea']) if q.get('Ea') not in (None, '') else None, T=np.geomspace(float(q.get('Tmin') or 4), float(q.get('Tmax') or 1000), 70))
    if name == 'junction':
        f = lambda s: {k: float(s[k]) for k in ('gap', 'chi', 'me', 'mh', 'eps', 'doping')}                                       # noqa: E731
        return T.junction(f(q['A']), f(q['B']), float(q.get('T', 300)))
    if name == 'solar':
        g = np.linspace(0.4, 3.0, 105); return {'gap': g, 'efficiency': [T.shockley_queisser(x)['efficiency'] for x in g], 'here': T.shockley_queisser(float(q['gap'])) if q.get('gap') else None}
    if name == 'slab':
        s, x, k = workflow.surface(at, q['hkl'], float(q.get('thickness', 12)), float(q.get('vacuum', 14)), bool(q.get('passivate'))); return dict(describe(s), extra=x, kpts=k)
    if name == 'interface':
        B = S.from_dict(q['structureB']); kw = {k: float(q[k]) for k in ('tA', 'tB', 'max_area', 'max_strain') if q.get(k) not in (None, '')}
        if q.get('gap') not in (None, ''):
            kw['gap'] = float(q['gap'])
        if q.get('shift'):
            kw['shift'] = [float(x) for x in q['shift']]
        s, x, k, C = workflow.junction(S.conventional(at), S.conventional(B), q['hklA'], q['hklB'], q.get('nameA', 'A'), q.get('nameB', 'B'), index=int(q.get('index', 0)), **kw); return dict(describe(s), extra=x, kpts=k, matches=C)
    if name == 'defect':
        s, x, k = workflow.defect(at, q['kind'], q, float(q.get('length', 10))); return dict(describe(s), extra=x, kpts=k)
    if name == 'export':
        return {'text': S.write(at, q.get('format', 'cif'))}
    if name == 'mode':
        return analysis.mode(runner.folder(q['job']), q['q'], int(q['band']))
    raise Bad(f'unknown tool {name}')


def boot():
    fn = [dict(r) for r in M.FUNCTIONALS]; tst = os.path.join(os.path.dirname(HERE), 'data', 'functional_tests.json')
    return {'token': TOKEN, 'live': True, 'materials': library.brief(), 'functionals': fn, 'custom': M.CUSTOM, 'engines': M.ENGINES, 'status': config.engines(), 'goals': M.GOALS, 'recipes': workflow.RECIPES, 'accuracy': M.accuracy_table(), 'tests': runner._read(tst, {}), 'quality': {k: {'name': v['name'], 'note': v['note']} for k, v in advisor.QUALITY.items()},
            'databases': [{k: d[k] for k in ('id', 'name', 'kind', 'note')} for d in providers.DATABASES], 'models': dm.MODELS, 'excluded': dm.EXCLUDED, 'packages': dm.packages(), 'rate_check': dm.reference_error(), 'hubbard': {'U': M.HUBBARD_U, 'L': M.HUBBARD_L}, 'work': config.WORK, 'settings': config.load(), 'cores': config.cores(), 'epm': sorted(__import__('dmtargets.epm', fromlist=['x']).FORM_FACTORS)}


def settings(q):
    allowed = {k: q[k] for k in config.DEFAULTS if k in q}
    for k in ('cores', 'max_parallel_jobs'):
        if k in allowed:
            allowed[k] = max(0 if k == 'cores' else 1, int(allowed[k] or 0))
    if isinstance(allowed.get('pseudo_dirs'), str):
        allowed['pseudo_dirs'] = [x.strip() for x in allowed['pseudo_dirs'].splitlines() if x.strip()]
    config.store(allowed); return {'settings': config.load(), 'status': config.engines(refresh=True), 'cores': config.cores()}


def job_action(q):
    a, d = q['action'], runner.folder(q['id'])
    if not os.path.exists(os.path.join(d, 'job.json')):
        raise Bad('no such run')
    if a == 'stop':
        return runner.stop(q['id'])
    if a == 'start':
        s = runner.state(d)
        if s['status'] in ('failed', 'stopped', 'draft'):
            s = {'status': 'queued', 'created': s.get('created'), 'nsteps': s.get('nsteps', 0), 'step': 0}; runner._write(os.path.join(d, 'state.json'), s); runner.tick()
        return runner.state(d)
    if a == 'delete':
        if runner.state(d)['status'] == 'running':
            raise Bad('Stop the run first.')
        shutil.rmtree(d); return {'deleted': q['id']}
    if a in ('rename', 'note'):
        j = runner._read(os.path.join(d, 'job.json')); j['name' if a == 'rename' else 'note'] = str(q['text'])[:100 if a == 'rename' else 4000]; runner._write(os.path.join(d, 'job.json'), j); return {'ok': True}
    raise Bad('unknown action')


POST = {
 'structure': structure,
 'advise': lambda q: advisor.advise(S.from_dict(q['structure']), q['goal'], q.get('quality', 'standard'), q.get('gap'), q['goal'] == 'slab', bool(q.get('computed'))),
 'preview': lambda q: preview(q),
 'launch': lambda q: {'id': workflow.launch(q, q.get('start', True), q.get('files'))},
 'recipe': lambda q: {'steps': workflow.recipe(q['recipe'], q)},
 'launch_recipe': lambda q: dict(zip(('group', 'ids'), workflow.launch_recipe(q['recipe'], q))),
 'job': job_action,
 'save_material': lambda q: {k: v for k, v in library.add(q['name'], S.from_dict(q['structure']), q.get('note', ''), extra={k: q[k] for k in ('gap_exp', 'link') if q.get(k) is not None}).items() if k not in ('atoms', 'cell')},
 'delete_material': lambda q: (library.remove(q['id']), {'ok': True})[1],
 'search': lambda q: providers.search(q['text'], q.get('databases'), int(q.get('limit', 12)), int(q.get('max_atoms', 60))),
 'rates': lambda q: dm.run(q),
 'settings': settings,
}


def preview(q):
    at = S.from_dict(q['structure']); prob = advisor.validate(at, q['params'], q['goal'])
    try:
        job, b = workflow.prepare(dict(q, expert=True)); e = workflow.estimate(job)
        try:
            ram = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 1e9
        except (ValueError, OSError):
            ram = None
        if ram and e['memory_GB'] > 0.8 * ram:
            prob.append({'level': 'warn', 'text': f"This may need about {e['memory_GB']:.0f} GB of memory; this computer has {ram:.0f} GB."})
        if b.get('missing'):
            prob.append({'level': 'error', 'text': 'No pseudopotential file for ' + ', '.join(b['missing']) + '. Add a folder with UPF files in Settings, or use GPAW.'})
        return {'files': b['files'], 'problems': prob, 'estimate': e, 'steps': [s['label'] for s in b['steps']], 'script': runner.shell(dict(job, steps=b['steps']))}
    except (ValueError, KeyError, S.StructureError) as e:
        return {'files': {}, 'problems': prob or [{'level': 'error', 'text': str(e)}], 'estimate': None, 'steps': []}


# ---------------------------------------------------------------- HTTP
class Handler(BaseHTTPRequestHandler):
    server_version, protocol_version = 'DFTStudio', 'HTTP/1.1'

    def log_message(self, *a):
        pass

    def _send(self, code, body, kind='application/json', extra=None):
        self.send_response(code); self.send_header('Content-Type', kind); self.send_header('Content-Length', str(len(body))); self.send_header('X-Content-Type-Options', 'nosniff'); self.send_header('Cache-Control', 'no-store'); self.send_header('Referrer-Policy', 'no-referrer')
        self.send_header('Content-Security-Policy', "default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; frame-ancestors 'none'")
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != 'HEAD':
            self.wfile.write(body)

    def _json(self, o, code=200):
        self._send(code, json.dumps(clean(o), ensure_ascii=False, separators=(',', ':')).encode())

    def _local(self):
        h = (self.headers.get('Host') or '').rsplit(':', 1)[0].strip('[]')
        if h in LOCAL:
            return True
        self._json({'error': 'only reachable as localhost'}, 403); return False

    def _run(self, f):
        try:
            f()
        except (Bad, ValueError, S.StructureError) as e:
            self._json({'error': str(e) or type(e).__name__}, 400)
        except KeyError as e:
            self._json({'error': f'missing or unknown: {e}'}, 400)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:                                 # noqa: BLE001
            traceback.print_exc(); self._json({'error': f'{type(e).__name__}: {e}'}, 500)

    def do_GET(self):
        if self._local():
            self._run(self._get)

    do_HEAD = do_GET

    def do_POST(self):
        if not self._local():
            return
        n = int(self.headers.get('Content-Length') or 0)
        if n > MAXBODY:
            self.close_connection = True; return self._json({'error': 'too large'}, 413)
        body = self.rfile.read(n)
        if not secrets.compare_digest(self.headers.get('X-Studio') or '', TOKEN):
            return self._json({'error': 'This page is from an earlier start of Studio. Reload it.'}, 403)

        def go():
            p = urllib.parse.urlparse(self.path).path; q = json.loads(body or b'{}')
            if p.startswith('/api/tools/'):
                return self._json(tool(p[11:], q))
            f = POST.get(p[5:]) if p.startswith('/api/') else None
            if not f:
                return self._json({'error': 'not found'}, 404)
            self._json(f(q))
        self._run(go)

    def _get(self):
        u = urllib.parse.urlparse(self.path); q = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}; p = u.path
        if not p.startswith('/api/'):
            f = os.path.normpath(os.path.join(STATIC, p.lstrip('/') or 'index.html'))
            if not f.startswith(STATIC + os.sep) or not os.path.isfile(f):
                return self._json({'error': 'not found'}, 404)
            with open(f, 'rb') as h:
                k = mimetypes.guess_type(f)[0] or 'application/octet-stream'; return self._send(200, h.read(), k + ('; charset=utf-8' if k.startswith('text/') or 'javascript' in k else ''))
        p = p[5:]
        if p == 'boot':
            return self._json(boot())
        if p == 'jobs':
            return self._json({'jobs': workflow.listing(), 'time': time.time()})
        if p == 'job':
            return self._json(workflow.results(q['id']))
        if p == 'sheet':
            return self._json(workflow.sheet(q['group']))
        if p == 'libxc':
            return self._json({'items': M.libxc()})
        if p == 'grids':
            with open(os.path.join(runner.folder(q['id']), 'grids.json'), 'rb') as h:
                return self._send(200, h.read())
        if p == 'csv':
            d = runner.folder(q['id']); j, r = runner._read(os.path.join(d, 'job.json')), runner._read(os.path.join(d, 'results.json'), {}); t = analysis.tables(j, r, analysis.sections(j, r, d)['extra'])[q['table']]; return self._send(200, t.encode(), 'text/csv; charset=utf-8', {'Content-Disposition': f'attachment; filename="{q["id"]}-{q["table"]}.csv"'})
        if p == 'file':
            d = runner.folder(q['id']); f = os.path.realpath(os.path.join(d, q['name']))
            if not f.startswith(os.path.realpath(d) + os.sep) or not os.path.isfile(f):
                raise Bad('no such file')
            n = int(q.get('tail') or 0)
            with open(f, 'rb') as h:
                if n:
                    h.seek(max(0, os.path.getsize(f) - n))
                b = h.read(None if q.get('download') else 3_000_000)
            return self._send(200, b, 'text/plain; charset=utf-8', {'Content-Disposition': f'attachment; filename="{os.path.basename(f)}"'} if q.get('download') else None)
        if p == 'bundle':
            with tempfile.TemporaryDirectory() as t:
                f = os.path.join(t, 'x.zip'); runner.bundle(q['id'], f)
                with open(f, 'rb') as h:
                    return self._send(200, h.read(), 'application/zip', {'Content-Disposition': f'attachment; filename="{q["id"]}.zip"'})
        self._json({'error': 'not found'}, 404)


def ticker(stop):
    while not stop.wait(2.0):
        try:
            runner.tick()
        except Exception:                                      # noqa: BLE001
            traceback.print_exc()


def main(argv=None):
    a = argparse.ArgumentParser(prog='python -m studio', description='DFT Studio'); a.add_argument('--port', type=int, default=8765); a.add_argument('--no-browser', action='store_true'); a = a.parse_args(argv); os.makedirs(config.JOBS, exist_ok=True); s = None
    for p in range(a.port, a.port + 20):
        try:
            s = ThreadingHTTPServer(('127.0.0.1', p), Handler); break
        except OSError:
            continue
    if s is None:
        sys.exit(f'no free port between {a.port} and {a.port + 19}')
    s.daemon_threads = True; url = f'http://127.0.0.1:{s.server_address[1]}/'; stop = threading.Event(); threading.Thread(target=ticker, args=(stop,), daemon=True).start(); e = config.engines(); print(f'DFT Studio is running at {url}\nRuns are kept in {config.WORK}\nEngines: ' + ', '.join(f"{k} {'ready' if v.get('ok') else 'not found'}" for k, v in e.items()) + '\nPress Ctrl+C to stop the interface. Calculations keep running.', flush=True)
    if not a.no_browser:
        threading.Timer(0.6, webbrowser.open, (url,)).start()
    try:
        s.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        stop.set(); s.server_close()
