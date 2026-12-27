"""The local web server behind the interface. Standard library only.

    python -m studio            starts it on http://127.0.0.1:8765 and opens the browser

It listens on this computer only. Every request must name localhost (stops other web sites from reaching it through DNS tricks) and every
request that changes something must carry the token that the page received at start."""

import argparse
import contextlib
import io
import json
import math
import mimetypes
import os
import re
import secrets
import shutil
import sys
import tempfile
import threading
import time
import traceback
import urllib.parse
import webbrowser
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np

from dmtargets.epm import FORM_FACTORS

from . import (
    HERE,
    ROOT,
    adsorption,
    advisor,
    analysis,
    app,
    archive,
    barrier,
    berry,
    builders,
    charges,
    cluster,
    config,
    datasheet,
    dm,
    dots,
    dynamics,
    edges,
    estimates,
    excitons,
    facets,
    fermi_surface,
    importer,
    interactions,
    library,
    neutrons,
    own,
    own_calculations,
    own_hamiltonians,
    own_tools,
    pictures,
    plasmons,
    propose,
    providers,
    pseudofiles,
    rate_book,
    recipes,
    report,
    result_sections,
    result_tables,
    ribbons,
    run_list,
    run_pages,
    runner,
    stiffness,
    stm,
    superconductivity,
    synthesis,
    transport,
    valleys,
    workflow,
)
from . import methods as M
from . import structures as S
from . import tools as T
from .files import read_json, write_json

STATIC = os.path.join(HERE, 'static')
TOKEN = secrets.token_urlsafe(24)
MAXBODY = 20_000_000  # bytes accepted in one request
MAXUPLOAD = 50 << 30  # bytes accepted for one file; it goes to the disk
MAXVIEW = 3_000_000  # bytes of a run file shown in the page
PATIENCE = 0.7  # seconds a list waits for headlines that are still being worked out
LOCAL = ('localhost', '127.0.0.1', '::1')
EDIT = threading.Lock()  # a star and a note on the same run may arrive together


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
        k, g = advisor.character(at)
        o['character'] = k
        # a layer or slab with empty space above it: a microscope can look at it as it is
        o['info']['flat'] = k != 'molecule' and S.vacuum_axis(at) == 2 and stm.upright(at.cell[:])
        o['sites'] = T.sites(at) if len(at) < 700 else []
        try:
            m = T.molecules(at) if len(at) < 500 else []
            seen = {}
            for x in m:
                q = seen.setdefault(
                    (x['formula'], x['dim']),
                    {'formula': x['formula'], 'dim': x['dim'], 'natoms': x['natoms'], 'count': 0},
                )
                q['count'] += 1
            o['units'] = list(seen.values())
            if m and all(x['finite'] for x in m) and max(x['natoms'] for x in m) > 1:
                o['view'] = S.view_molecules(at, m, repeat=k != 'molecule')
        except Exception:  # noqa: BLE001
            o['units'] = []
    return o


def structure(q):
    """{id} or {structure} or {text, format} plus optional {ops: [{op, ...}]} -> describe()."""
    if q.get('id'):
        r = library.get(q['id'])
        at = S.from_dict(r)
        if r.get('source') == 'porous' and not q.get('ops') and len(at) < 300:
            # Frameworks are stored in their smallest cell, but known by the usual one
            at = S.conventional(at)
    elif q.get('text'):
        at = S.laid_flat(S.parse(q['text'], q.get('format', 'auto')))
        r = {}
    elif q.get('job'):
        r = {}
        at = S.from_dict(builders.last_structure(runner.folder(q['job'])))
    else:
        at = S.from_dict(q['structure'])
        r = {}
    for o in q.get('ops') or []:
        at = T.edit(at, o['op'], o)
    out = describe(at)
    if r:
        out['record'] = {k: v for k, v in r.items() if k not in ('atoms', 'cell', 'sites', 'cellpar')}
    return out


def tool(name, q):
    at = S.from_dict(q['structure']) if q.get('structure') else None
    if name == 'xrd':
        how = float(q.get('wavelength', 1.5406)), float(q.get('tmax', 90))
        if q.get('probe') == 'neutrons':
            return {
                'peaks': [{**p, 'I': p['nuclear']} for p in neutrons.pattern(at, *how) if p['nuclear'] > 0.1]
            }
        return {'peaks': T.xrd(at, *how)}
    if name == 'bz':
        return T.bz(S.primitive(at))
    if name == 'pores':
        return T.pores(at)
    if name == 'voids':
        return {'sites': T.voids(at)}
    if name == 'epm':
        m, (k, x, X) = T.epm(q['material'])
        return {
            'x': x,
            'e': m.bands(k),
            'ticks': [[a, b] for a, b in zip(X, ('L', 'G', 'X', 'W', 'K', 'G'))],
            'points': m.critical_points(),
            'a': m.a,
        }
    if name == 'carriers':
        return T.carriers(
            *[float(q[k]) for k in ('gap', 'me', 'mh', 'eps')],
            Nd=float(q.get('Nd') or 0),
            Na=float(q.get('Na') or 0),
            Ed=float(q['Ed']) if q.get('Ed') not in (None, '') else None,
            Ea=float(q['Ea']) if q.get('Ea') not in (None, '') else None,
            valleys=float(q.get('valleys') or 1),
            T=np.geomspace(float(q.get('Tmin') or 4), float(q.get('Tmax') or 1000), 70),
        )
    if name == 'junction':

        def f(s):
            return {k: float(s[k]) for k in ('gap', 'chi', 'me', 'mh', 'eps', 'doping')}

        return T.junction(f(q['A']), f(q['B']), float(q.get('T', 300)))
    if name == 'pair':
        return excitons.estimate(
            **{k: float(q[k]) for k in ('me', 'mh', 'eps', 'plane', 'thick', 'around')},
            layer=bool(q.get('layer')),
        )
    if name == 'solar':
        g = np.linspace(0.4, 3.0, 105)
        return {
            'gap': g,
            'efficiency': [T.shockley_queisser(x)['efficiency'] for x in g],
            'here': T.shockley_queisser(float(q['gap'])) if q.get('gap') else None,
        }
    if name == 'slab':
        s, x, k = builders.surface(
            at,
            q['hkl'],
            float(q.get('thickness', 12)),
            float(q.get('vacuum', 14)),
            q.get('passivate', 'auto'),
            cut=int(q.get('cut') or 0),
            tip=bool(q.get('tip')),
        )
        return dict(describe(s), extra=x, kpts=k)
    if name == 'face':
        return {'hkl': builders.first_face(at)}
    if name == 'poses':
        return {'poses': adsorption.poses(adsorption.guest(q['guest'])[0])}
    if name == 'adsorb':
        s, x, places = adsorption.landing(at, q)
        return dict(describe(s), view=adsorption.piece(s, x['adsorb']['bare']), extra=x, places=places)
    if name == 'ribbon':
        layer = at if S.vacuum_axis(at) is not None else T.monolayer(at)
        s, x, k = ribbons.ribbon(
            layer,
            [int(v) for v in q['plane']]
            if q.get('plane')
            else edges.usual(layer, S.vacuum_axis(layer))[0][0],
            int(q.get('rows', 8)),
            int(q.get('where') or 0),
            float(q.get('vacuum', 10)),
            bool(q.get('cap', True)),
        )
        usual = [
            {'plane': p, 'name': n, 'step': ribbons.row_width(layer, p)}
            for p, n in edges.usual(layer, S.vacuum_axis(layer))
        ]
        # one period of a ribbon is a thin slice: the picture shows a piece that is longer than wide
        n = min(12, math.ceil(1.6 * x['info']['width'] / x['info']['period']))
        view = dict(S.view(s.repeat((n, 1, 1))), cell=s.cell[:].tolist())
        return dict(describe(s), view=view, extra=x, kpts=k, usual=usual)
    if name == 'dots':
        keep = (
            'shape',
            'width',
            'centre',
            'closing',
            'cover',
            'film',
            'space',
            'up',
            'turn',
            'cells',
            'vacuum',
        )
        if q.get('layer'):
            at = T.monolayer(at)
        s, x, k = dots.dot(at, **{n: q[n] for n in keep if q.get(n) not in (None, '')})
        if q.get('gap_exp'):
            x['info']['gap_exp'] = float(q['gap_exp'])  # the measured gap of the crystal
        crystal = dots.body_of(at)
        out = dict(describe(s), extra=x, kpts=k, shapes=dots.shapes(crystal))
        out['centres'] = [c['name'] for c in dots.centres(crystal)]
        if x['info']['film'] != 'single':  # some of the dots side by side
            n = 3 if len(s) < 120 else 2
            out['view'] = dict(S.view(s.repeat((n, n, 1))), cell=s.cell[:].tolist())
        out['view']['nocell'] = True  # the empty space around them would only make them small
        return out
    if name == 'interface':
        B = S.from_dict(q['structureB'])
        kw = {k: float(q[k]) for k in ('tA', 'tB', 'max_area', 'max_strain') if q.get(k) not in (None, '')}
        if q.get('gap') not in (None, ''):
            kw['gap'] = float(q['gap'])
        if q.get('shift'):
            kw['shift'] = [float(x) for x in q['shift']]
        s, x, k, C = builders.junction(
            S.conventional(at),
            S.conventional(B),
            q['hklA'],
            q['hklB'],
            q.get('nameA', 'A'),
            q.get('nameB', 'B'),
            index=int(q.get('index', 0)),
            **kw,
        )
        return dict(describe(s), extra=x, kpts=k, matches=C)
    if name == 'defect':
        s, x, k = builders.defect(at, q['kind'], q, float(q.get('length', 10)))
        return dict(describe(s), extra=x, kpts=k)
    if name == 'hop':
        return hop(at, q)
    if name == 'export':
        return {'text': S.write(at, q.get('format', 'cif'))}
    if name == 'transport':
        x = (read_json(os.path.join(runner.folder(q['id']), 'results.json'), {}) or {}).get('transport')
        if not x:
            raise ValueError('this run has no transport data yet')
        return transport.view(x, q)
    if name == 'plasmon':
        d = runner.folder(q['id'])
        return plasmons.view(
            read_json(os.path.join(d, 'job.json')), read_json(os.path.join(d, 'results.json'), {}), q
        )
    if name == 'edges':
        d = runner.folder(q['id'])
        return edges.view(
            read_json(os.path.join(d, 'job.json')), read_json(os.path.join(d, 'results.json'), {}), d, q
        )
    if name == 'doped':
        return plasmons.doped(**{k: float(v) for k, v in q.items() if v not in (None, '')})
    if name == 'neighbour':
        return superconductivity.neighbour(q)
    if name == 'mode':
        return analysis.mode(runner.folder(q['job']), q['q'], int(q['band']))
    raise Bad(f'unknown tool {name}')


def hop(at, q):
    """One hop of an atom: the cell at the start, the straight way to look at, and every kind of hop from this place."""
    if q['kind'] == 'mirror':
        s, x, k, L = barrier.inside_out(at)
    elif q['kind'] == 'ends':
        s, x, k, L = barrier.ends(at, S.from_dict(q['end']))
    else:
        s, x, k, L = barrier.hop(at, q)
    film = barrier.film(s, barrier.frames(s, x['moves']), [int(i) for i in x['moves']], x.get('molecule'))
    return dict(describe(s), extra=x, kpts=k, moves=L, film=film)


def boot():
    menus = own.menus()
    tst = os.path.join(os.path.dirname(HERE), 'data', 'functional_tests.json')
    return {
        'token': TOKEN,
        **menus,
        'live': True,
        'materials': library.brief(),
        'custom': M.CUSTOM,
        'libxc_usable': sum(r['usable'] for r in M.libxc().values()),
        'unknown': M.UNKNOWN,
        'engines': M.ENGINES,
        'others': {
            'goals': M.OTHERS,
            'engines': [
                {'id': i, 'name': 'DFT Studio', 'runs': True, 'goals': []}
                for i in (own_hamiltonians.GOAL, own_calculations.ENGINE)
            ],
        },
        'status': app.explain(config.engines()),
        'recipes': recipes.RECIPES,
        'examples': run_list.listing(True, PATIENCE),
        'accuracy': M.accuracy_table(),
        'tests': read_json(tst, {}),
        'quality': {k: {'name': v['name'], 'note': v['note']} for k, v in advisor.QUALITY.items()},
        'databases': [{k: d[k] for k in ('id', 'name', 'kind', 'note')} for d in providers.DATABASES],
        'excluded': dm.EXCLUDED,
        'calculations': own_calculations.gallery(),
        'own': {
            'holds': own_tools.HOLDS,
            'shape': own_tools.SHAPE,
            'folder': app.visible(os.path.join(config.WORK, 'own')),
            'units': list(interactions.UNITS),
            'constants': {k: v[2] for k, v in interactions.CONSTANTS.items()},
            'variables': interactions.VARIABLES,
            'acts': interactions.ACTS,
            'refused': interactions.REFUSED,
        },
        'packages': dm.packages(),
        'rate_check': dm.reference_error(),
        'hubbard': {'U': M.HUBBARD_START, 'L': M.HUBBARD_L, 'known': list(M.HUBBARD_U)},
        'work': app.visible(config.WORK),
        'app': bool(app.FOLDER),
        'shows_folders': app.opener() is not None,
        'pseudo_set': pseudo_set(),
        'settings': config.load(),
        'cores': config.cores(),
        'cores_found': config.cores_found(),
        'epm': sorted(FORM_FACTORS),
        'guests': adsorption.FIRST,
        'spin_orbit': M.SPIN_ORBIT,
    }


def settings(q):
    allowed = {k: q[k] for k in config.DEFAULTS if k in q}
    for k in ('cores', 'max_parallel_jobs'):
        if k in allowed:
            if not re.fullmatch(r'\s*\d*\s*', str(allowed[k] or 0)):
                raise Bad('The number of cores and of runs at the same time must be whole numbers.')
            allowed[k] = max(0 if k == 'cores' else 1, int(allowed[k] or 0))
    if isinstance(allowed.get('pseudo_dirs'), str):
        allowed['pseudo_dirs'] = [x.strip() for x in allowed['pseudo_dirs'].splitlines() if x.strip()]
    if 'clusters' in allowed:
        allowed['clusters'] = cluster.save(allowed['clusters'])
    config.store(allowed)
    return {
        'settings': config.load(),
        'status': app.explain(config.engines(refresh=True)),
        'cores': config.cores(),
        'pseudo_set': pseudo_set(),
    }


def pseudo_set():
    return {'files': pseudofiles.have(), 'complete': pseudofiles.complete(), 'MB': pseudofiles.MB}


# ---------------------------------------------------------------- results computed elsewhere
def uploads(session=''):
    if session and not re.fullmatch(r'[0-9a-f]{16}', session):
        raise Bad('bad upload id')
    return os.path.join(config.WORK, 'uploads', session)


def sweep():
    """Throw away uploads that were never opened."""
    base = uploads()
    for s in os.listdir(base) if os.path.isdir(base) else []:
        if time.time() - os.path.getmtime(os.path.join(base, s)) > 86400:
            shutil.rmtree(os.path.join(base, s), ignore_errors=True)


def upload(q, stream, size):
    """Store one file of an import. Files dropped together share a session and keep their folders."""
    parts = [re.sub(r'[^\w.+=-]', '_', p) for p in re.split(r'[\\/]', q['name']) if p not in ('', '.', '..')]
    if not parts:
        raise Bad('a file needs a name')
    session = q.get('session') or secrets.token_hex(8)
    d = uploads(session)
    path = os.path.join(d, *parts)
    n = 1
    while os.path.exists(path):  # two files of the same name from different places
        n += 1
        path = os.path.join(d, str(n), *parts)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'wb') as h:
        while size > 0:
            chunk = stream.read(min(size, 1 << 20))
            if not chunk:
                raise Bad('the upload broke off')
            h.write(chunk)
            size -= len(chunk)
    return {'session': session}


def open_results(q):
    """Turn uploaded files, or a file or folder on this computer, into runs."""
    into = q.get('into') or None
    name = str(q.get('name') or '')[:80]
    if not q.get('session'):
        if not str(q.get('path') or '').strip():
            raise Bad('Choose files, or give a folder on this computer.')
        return importer.add([str(q['path']).strip()], into, name)
    d = uploads(q['session'])
    if not os.path.isdir(d):
        raise Bad('These files are gone; choose them again.')
    try:
        found = [os.path.join(r, f) for r, _, fs in os.walk(d) for f in fs]
        return importer.add(sorted(found), into, name)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def show_folder(q):
    """Opens the folder of a run, of the user's own entries, or of everything, on the user's computer."""
    own_entries = os.path.join(config.WORK, 'own')
    app.show(runner.folder(q['id']) if q.get('id') else own_entries if q.get('own') else config.WORK)
    return {'ok': True}


def bring_back(q):
    """Add the contents of an uploaded backup."""
    d = uploads(q['session'])
    try:
        found = [os.path.join(r, f) for r, _, fs in os.walk(d) for f in fs]
        if len(found) != 1:
            raise Bad('Choose one backup file.')
        return archive.restore(found[0])
    finally:
        shutil.rmtree(d, ignore_errors=True)


def job_action(q):
    a, d = q['action'], runner.folder(q['id'])
    if a == 'restore':
        gone = os.path.join(config.TRASH, q['id'])
        if os.path.exists(d) or not os.path.isdir(gone):
            raise Bad('This run cannot be brought back.')
        os.rename(gone, d)
        return {'ok': True}
    if not os.path.exists(os.path.join(d, 'job.json')):
        raise Bad('no such run')
    if runner.is_example(q['id']):
        raise Bad(
            'This run came with Studio and cannot be changed. "Repeat with changes" makes your own copy.'
        )
    if a == 'stop':
        return runner.stop(q['id'])
    if a == 'start':
        s = runner.state(d)
        if (read_json(os.path.join(d, 'job.json'), {}) or {}).get('imported'):
            raise Bad(
                'These results were computed elsewhere. "Repeat with changes" runs the calculation here.'
            )
        if s['status'] in ('failed', 'stopped', 'draft'):
            s = {'status': 'queued', 'created': s.get('created'), 'nsteps': s.get('nsteps', 0), 'step': 0}
            write_json(os.path.join(d, 'state.json'), s)
            runner.tick()
        return runner.state(d)
    if a == 'read':
        return runner.read_again(d)
    if a == 'delete':
        s = runner.state(d)
        if s['status'] == 'running' or s['status'] == 'queued' and s.get('remote'):
            raise Bad('Stop the run first.')
        os.makedirs(config.TRASH, exist_ok=True)
        gone = os.path.join(config.TRASH, q['id'])
        shutil.rmtree(gone, ignore_errors=True)
        os.rename(d, gone)
        os.utime(gone)  # kept from today on
        return {'deleted': q['id']}
    if a in ('star', 'rename', 'note'):
        with EDIT:
            j = read_json(os.path.join(d, 'job.json'))
            if a == 'star':
                j['star'] = bool(q.get('text'))
            else:
                j['name' if a == 'rename' else 'note'] = str(q['text'])[: 100 if a == 'rename' else 4000]
            write_json(os.path.join(d, 'job.json'), j)
        return {'star': j['star']} if a == 'star' else {'ok': True}
    raise Bad('unknown action')


def empty_trash(days=30):
    """Removes for good what the user deleted more than `days` ago."""
    if not os.path.isdir(config.TRASH):
        return
    for i in os.listdir(config.TRASH):
        d = os.path.join(config.TRASH, i)
        if time.time() - os.path.getmtime(d) > days * 86400:
            shutil.rmtree(d, ignore_errors=True)


def proposals(q):
    """Structures for a formula, each with a picture and the time its relaxation takes."""
    want = propose.parse(q['formula'])
    formula = S.write_formula([e for e, n in want.items() for _ in range(n)])
    found = propose.propose(q['formula'], int(q.get('most', 8)))
    have = [
        {k: r.get(k) for k in ('id', 'name', 'proto_name', 'source')}
        for r in library.brief()
        if r.get('source') != 'prototype' and _composition(r.get('formula')) == want
    ]
    if found:
        plan = recipes.screen(propose.request({'formula': formula, 'candidates': found}))
        for c, s in zip(found, plan):
            usual = S.conventional(S.from_dict(c['structure']))
            c.update(seconds=s['seconds'], skip=s['skip'], picture=pictures.crystal(usual))
    return {'formula': formula, 'known': have, 'candidates': found}


def _composition(formula):
    try:
        return propose.parse(formula)
    except ValueError:
        return None


def _finished(i):
    """(job, results, folder) of a finished run."""
    d = runner.folder(i)
    return read_json(os.path.join(d, 'job.json')) or {}, read_json(os.path.join(d, 'results.json')) or {}, d


POST = {
    'neutrons': lambda q: neutrons.ask(*_finished(q['id']), q),
    'synthesis': lambda q: synthesis.report(*_finished(q['id'])[:2], q),
    'synthesis_path': lambda q: synthesis.path(*_finished(q['id'])[:2], q),
    'structure': structure,
    'pictures': lambda q: pictures.many([str(i) for i in q['ids']]),
    'advise': lambda q: advise(q, S.from_dict(q['structure']), q.get('quality', 'standard')),
    'times': lambda q: times(q),
    'preview': lambda q: preview(q),
    'launch': lambda q: {'id': workflow.launch(q, q.get('start', True), q.get('files'))},
    'recipe': lambda q: {'steps': recipes.recipe(q['recipe'], q)},
    'launch_recipe': lambda q: dict(zip(('group', 'ids'), recipes.launch_recipe(q['recipe'], q))),
    'screen': lambda q: {
        'plan': [{k: v for k, v in s.items() if k != 'structure'} for s in recipes.screen(q)]
    },
    'launch_screen': lambda q: dict(zip(('group', 'ids'), recipes.launch_screen(q))),
    'propose': proposals,
    'get_pseudos': lambda q: {'files': pseudofiles.fetch()},
    'launch_proposals': lambda q: dict(zip(('group', 'ids'), recipes.launch_screen(propose.request(q)))),
    'job': job_action,
    'open': open_results,
    'save_material': lambda q: {
        k: v
        for k, v in library.add(
            q['name'],
            S.laid_flat(S.from_dict(q['structure'])),
            q.get('note', ''),
            extra={k: q[k] for k in ('gap_exp', 'link') if q.get(k) is not None},
        ).items()
        if k not in ('atoms', 'cell')
    },
    'delete_material': lambda q: (library.remove(q['id']), {'ok': True})[1],
    'search': lambda q: providers.search(
        q['text'], q.get('databases'), int(q.get('limit', 12)), int(q.get('max_atoms', 60))
    ),
    'rates': lambda q: dm.run(q),
    'keep_rate': lambda q: {'id': rate_book.keep(q['title'], q['result'], q['setup'])['id']},
    'forget_rate': lambda q: (rate_book.forget(q['id']), {'ok': True})[1],
    'bring_back': bring_back,
    'show_folder': show_folder,
    'settings': settings,
    'cluster_test': cluster.test,
    'own_check': own.preview,
    'own_save': own.save,
    'own_delete': own.delete,
    'hamiltonian': own_hamiltonians.look,
}


def advise(q, at, quality):
    return advisor.advise(
        at,
        q['goal'],
        quality,
        q.get('gap'),
        slab=q['goal'] in M.SLABS,
        computed=bool(q.get('computed')),
        unpaired=q.get('unpaired'),
    )


def times(q):
    """About how long the calculation takes at each accuracy (s). fixed: parameters that no suggestion may change."""
    at, fixed, out = S.from_dict(q['structure']), q.get('fixed') or {}, {}
    for name in advisor.QUALITY:
        a = advise(q, at, name)
        p = advisor.suited(a, {**a['params'], **fixed}, fixed)
        job = {
            'goal': q['goal'],
            'structure': q['structure'],
            'params': {**p, 'options': q.get('options') or {}},
            'extra': q.get('extra') or {},
        }
        out[name] = float(estimates.estimate(job, q.get('cores') or config.cores())['seconds'])
    return {'times': out}


def preview(q):
    at = S.from_dict(q['structure'])
    prob = advisor.validate(at, q['params'], q['goal'])
    try:
        job, b = workflow.prepare(dict(q, expert=True))
        e = estimates.estimate(job)
        try:
            ram = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 1e9
        except (ValueError, OSError):
            ram = None
        if ram and e['memory_GB'] > 0.8 * ram:
            prob.append(
                {
                    'level': 'warn',
                    'text': f'This may need about {e["memory_GB"]:.0f} GB of memory; this computer has {ram:.0f} GB.',
                }
            )
        if b.get('missing'):
            prob.append(
                {
                    'level': 'error',
                    'text': 'No pseudopotential file for '
                    + ', '.join(b['missing'])
                    + '. Get the PseudoDojo set, add a folder with UPF files in Settings, or use GPAW.',
                    'fix': None if pseudofiles.complete() else 'pseudos',
                }
            )
        return {
            'files': b['files'],
            'problems': prob,
            'estimate': e,
            'steps': [s['label'] for s in b['steps']],
            'orders': workflow.orders(job),
            'script': runner.shell(dict(job, steps=b['steps'])),
        }
    except (ValueError, KeyError, S.StructureError) as e:
        if not any(p['level'] == 'error' for p in prob):
            prob.append({'level': 'error', 'text': f'missing: {e}' if isinstance(e, KeyError) else str(e)})
        return {
            'files': {},
            'problems': prob,
            'estimate': None,
            'steps': [],
        }


def speed():
    """Constants of the cost law and the measurements of exploration/speed (whatever is there)."""
    d = {'cost': {'gpaw': {**estimates.STEP, 'runs': 0, **estimates.COST.get('gpaw', {})}}}
    folder = os.path.join(os.path.dirname(ROOT), 'speed', 'results')
    for name in (
        'qe_scf_large',
        'qe_scf_heavy',
        'composite',
        'relaxation',
        'mixed_precision',
        'shifted_symmetry',
    ):
        r = read_json(os.path.join(folder, name + '.json'))
        if r:
            d[name] = r
    return d


GET = {
    'boot': lambda q: boot(),
    'jobs': lambda q: {'jobs': run_list.listing(seconds=PATIENCE), 'time': time.time()},
    'examples': lambda q: {'examples': run_list.listing(True, PATIENCE)},
    'job': lambda q: {**run_pages.results(q['id']), 'folder': app.visible(runner.folder(q['id']))},
    'sheet': lambda q: run_pages.sheet(q['group']),
    'datasheet': lambda q: datasheet.sheet(q['material']),
    'fermi': lambda q: fermi_surface.view(runner.folder(q['id'])),
    'landscape': lambda q: valleys.landscape(runner.folder(q['id']), q.get('axis'), float(q.get('at') or 0)),
    'curved': lambda q: berry.landscape(runner.folder(q['id']), q.get('axis'), float(q.get('at') or 0)),
    'pockets': lambda q: valleys.pockets(runner.folder(q['id']), float(q.get('x') or 0.1)),
    'stiffness': lambda q: stiffness.view(runner.folder(q['id'])),
    'face': lambda q: facets.face(runner.folder(q['id']), int(q['n'])),
    'stm': lambda q: stm.view(runner.folder(q['id']), q.get('side') or 0),
    'landed': lambda q: adsorption.view(runner.folder(q['id']), int(q['n'])),
    'charges': lambda q: charges.view(runner.folder(q['id'])),
    'territory': lambda q: charges.territory(runner.folder(q['id']), q['atom']),
    'motion': lambda q: dynamics.film(runner.folder(q['id']), q.get('whole') == '1'),
    'report': lambda q: report.collect(q['id'].split(',')[:40]),
    'libxc': lambda q: {'items': M.libxc()},
    'kept_rates': lambda q: {'entries': rate_book.entries()},
    'contents': lambda q: archive.contents(),
    'speed': lambda q: speed(),
    'awake': lambda q: {},  # a page or the window of the app is still there
    'own_source': own.source,
    'own_template': own.template,
    'fitting': lambda q: {
        'runs': own_calculations.fitting(q['needs'].split(',')),
        'missing': own_calculations.missing([x for x in q.get('programs', '').split(',') if x]),
    },
    'own_part': lambda q: own_calculations.part(runner.folder(q['id']), q['kind'], q['n']),
    'neutrons': lambda q: neutrons.offer(*_finished(q['id'])),
    'neutron_runs': lambda q: {'runs': neutrons.runs()},
    'synthesis_runs': lambda q: {'runs': synthesis.runs()},
    'synthesis_plates': lambda q: {
        'plates': synthesis.plates(S.from_dict(_finished(q['id'])[0]['structure']))
    },
    'hamiltonians': lambda q: {'gallery': own_hamiltonians.gallery(), 'bases': own_hamiltonians.bases()},
}


# ---------------------------------------------------------------- downloads: (bytes or open file, content type, file name or None)
def grids(q):
    """Density and orbital grids of a run, as written by the engine."""
    with open(os.path.join(runner.folder(q['id']), 'grids.json'), 'rb') as h:
        return h.read(), 'application/json', None


def tables(d):
    """{name: csv text} of a run, without those of its charges, which take longer and are made when they are asked for."""
    job = read_json(os.path.join(d, 'job.json'))
    r = read_json(os.path.join(d, 'results.json'), {})
    with run_pages.turn():
        return result_tables.tables(job, r, result_sections.sections(job, r, d)['extra'])


def csv(q):
    """One table of a run."""
    d, name = runner.folder(q['id']), q['table']
    text = charges.TABLES[name](d) if name in charges.TABLES else tables(d)[name]
    return text.encode(), 'text/csv; charset=utf-8', f'{q["id"]}-{name}.csv'


def all_tables(q):
    """Every table of a run, one file each, in a .zip."""
    d, out = runner.folder(q['id']), io.BytesIO()
    found = tables(d)
    if os.path.exists(os.path.join(d, 'density.npz')):
        found.update({name: f(d) for name, f in charges.TABLES.items()})
    if not found:
        raise ValueError('This run has no tables.')
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED) as z:
        for name, text in sorted(found.items()):
            z.writestr(f'{q["id"]}-tables/{name}.csv', text)
    return out.getvalue(), 'application/zip', f'{q["id"]}-tables.zip'


def cube(q):
    """One of the fields under Bonds and charges, or a volume of an own calculation (own1, own2 ...), for other programs that draw densities."""
    d, own_volume = runner.folder(q['id']), re.fullmatch(r'own(\d+)', q['field'])
    text = own_calculations.cube(d, own_volume[1]) if own_volume else charges.cube(d, q['field'])
    return text.encode(), 'text/plain; charset=utf-8', f'{q["id"]}-{q["field"]}.cube'


def bxsf(q):
    """The bands around the Fermi level for programs that draw Fermi surfaces."""
    d = runner.folder(q['id'])
    text = fermi_surface.bxsf(*(read_json(os.path.join(d, f)) for f in ('job.json', 'results.json')))
    return text.encode(), 'text/plain; charset=utf-8', f'{q["id"]}.bxsf'


def run_file(q):
    """One file of a run: its last `tail` bytes, or the whole file as a download."""
    d = os.path.realpath(runner.folder(q['id']))
    f = os.path.realpath(os.path.join(d, q['name']))
    if not f.startswith(d + os.sep) or not os.path.isfile(f):
        raise Bad('no such file')
    tail = int(q.get('tail') or 0)
    if q.get('download'):
        return open(f, 'rb'), 'application/octet-stream', os.path.basename(f)
    with open(f, 'rb') as h:
        if tail:
            h.seek(max(0, os.path.getsize(f) - tail))
        return h.read(MAXVIEW), 'text/plain; charset=utf-8', None


def bundle(q):
    """All input files of a run with a shell script, to run it elsewhere."""
    f = tempfile.TemporaryFile()  # noqa: SIM115 (closed once it has been sent)
    runner.bundle(q['id'], f)
    f.seek(0)
    return f, 'application/zip', f'{q["id"]}.zip'


def structure(q):
    """The crystal of a run as it is at its end, as a file for other programs."""
    text = S.write(S.from_dict(builders.last_structure(runner.folder(q['id']))), q['format'])
    ending = {'vasp': 'vasp', 'espresso': 'in'}.get(q['format'], q['format'])
    return text.encode(), 'text/plain; charset=utf-8', f'{q["id"]}.{ending}'


DOWNLOAD = {
    'grids': grids,
    'csv': csv,
    'tables': all_tables,
    'crystal': structure,
    'bxsf': bxsf,
    'cube': cube,
    'file': run_file,
    'bundle': bundle,
}


# ---------------------------------------------------------------- HTTP
class Chunks(io.RawIOBase):
    """A stream whose length is not known before its end, as the body of an answer."""

    def __init__(self, out):
        self.out = out

    def writable(self):
        return True

    def write(self, b):
        if len(b):
            self.out.write(b'%x\r\n%b\r\n' % (len(b), b))
        return len(b)


class Handler(BaseHTTPRequestHandler):
    server_version, protocol_version = 'DFTStudio', 'HTTP/1.1'

    def log_message(self, *a):
        pass

    def _send(self, code, body, kind='application/json', extra=None):
        """body: bytes, or an open file, which is sent piece by piece: it may be larger than the memory."""
        size = len(body) if isinstance(body, bytes) else os.fstat(body.fileno()).st_size
        self.send_response(code)
        self.send_header('Content-Type', kind)
        self.send_header('Content-Length', str(size))
        self.send_header('X-Content-Type-Options', 'nosniff')
        self.send_header('Cache-Control', 'no-store')
        self.send_header('Referrer-Policy', 'no-referrer')
        self.send_header(
            'Content-Security-Policy',
            "default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; frame-ancestors 'none'",
        )
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command == 'HEAD':
            return
        if isinstance(body, bytes):
            self.wfile.write(body)
            return
        while size > 0:  # the file of a run that is going on may have grown since
            piece = body.read(min(size, 1 << 20))
            if not piece:  # or have been started anew: the browser reports a download that broke off
                self.close_connection = True
                return
            self.wfile.write(piece)
            size -= len(piece)

    def _json(self, o, code=200):
        self._send(code, json.dumps(clean(o), ensure_ascii=False, separators=(',', ':')).encode())

    def _local(self):
        app.seen()
        h = (self.headers.get('Host') or '').rsplit(':', 1)[0].strip('[]')
        if h in LOCAL:
            return True
        self._json({'error': 'only reachable as localhost'}, 403)
        return False

    def _run(self, f):
        try:
            f()
        except (Bad, ValueError, S.StructureError) as e:
            self._json({'error': str(e) or type(e).__name__}, 400)
        except KeyError as e:
            self._json({'error': f'missing or unknown: {e}'}, 400)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            self._json({'error': f'{type(e).__name__}: {e}'}, 500)

    def do_GET(self):
        if self._local():
            self._run(self._get)

    do_HEAD = do_GET

    def do_POST(self):
        if not self._local():
            return None
        n = int(self.headers.get('Content-Length') or 0)
        u = urllib.parse.urlparse(self.path)
        if u.path == '/api/upload':
            return self._upload(u, n)
        if n > MAXBODY:
            self.close_connection = True
            return self._json({'error': 'too large'}, 413)
        body = self.rfile.read(n)
        if not secrets.compare_digest(self.headers.get('X-Studio') or '', TOKEN):
            return self._json({'error': 'This page is from an earlier start of Studio. Reload it.'}, 403)

        return self._run(lambda: self._post(body))

    def _upload(self, u, n):
        """One file as the raw body of the request, so that large outputs go to disk without being held in memory."""
        self.close_connection = True  # after a refusal the rest of the body is not worth reading
        if not secrets.compare_digest(self.headers.get('X-Studio') or '', TOKEN):
            return self._json({'error': 'This page is from an earlier start of Studio. Reload it.'}, 403)
        if n > MAXUPLOAD:
            return self._json(
                {'error': 'Files larger than 50 GB: give the folder on this computer instead.'}, 413
            )
        q = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}
        return self._run(lambda: self._json(upload(q, self.rfile, n)))

    def _post(self, body):
        p = urllib.parse.urlparse(self.path).path
        q = json.loads(body or b'{}')
        if p.startswith('/api/tools/'):
            return self._json(tool(p[11:], q))
        f = POST.get(p[5:]) if p.startswith('/api/') else None
        return self._json(f(q)) if f else self._json({'error': 'not found'}, 404)

    def _get(self):
        u = urllib.parse.urlparse(self.path)
        q = {k: v[0] for k, v in urllib.parse.parse_qs(u.query).items()}
        if not u.path.startswith('/api/'):
            return self._static(u.path)
        name = u.path[5:]
        if name in GET:
            return self._json(GET[name](q))
        if name == 'backup':
            return self._backup()
        if name in DOWNLOAD:
            body, kind, filename = DOWNLOAD[name](q)
            header = {'Content-Disposition': f'attachment; filename="{filename}"'} if filename else None
            with contextlib.nullcontext() if isinstance(body, bytes) else body:
                return self._send(200, body, kind, header)
        return self._json({'error': 'not found'}, 404)

    def _backup(self):
        """A backup can be larger than the memory: it is sent while it is made."""
        self.send_response(200)
        self.send_header('Content-Type', 'application/zip')
        self.send_header('Transfer-Encoding', 'chunked')
        self.send_header('Cache-Control', 'no-store')
        name = time.strftime('DFT-Studio-backup-%Y-%m-%d.zip')
        self.send_header('Content-Disposition', f'attachment; filename="{name}"')
        self.end_headers()
        if self.command == 'HEAD':
            return
        try:
            with io.BufferedWriter(Chunks(self.wfile), 1 << 18) as out:
                archive.write(out)
            self.wfile.write(b'0\r\n\r\n')
        except Exception:  # noqa: BLE001
            self.close_connection = True  # without its last piece the browser reports the download as failed
            traceback.print_exc()

    def _static(self, path):
        f = os.path.normpath(os.path.join(STATIC, path.lstrip('/') or 'index.html'))
        if not f.startswith(STATIC + os.sep) or not os.path.isfile(f):
            return self._json({'error': 'not found'}, 404)
        # on some Windows computers the list of the system calls a script plain text, and a browser refuses such a module
        kind = (
            'text/javascript'
            if f.endswith('.js')
            else mimetypes.guess_type(f)[0] or 'application/octet-stream'
        )
        if kind.startswith('text/') or 'javascript' in kind:
            kind += '; charset=utf-8'
        with open(f, 'rb') as h:
            return self._send(200, h.read(), kind)


class Server(ThreadingHTTPServer):
    daemon_threads = True

    def handle_error(self, request, client_address):
        """A browser that closes a page drops its connections; that is no reason for a traceback in the terminal."""
        if not isinstance(sys.exc_info()[1], ConnectionError):
            super().handle_error(request, client_address)


def ticker(stop):
    while not stop.wait(2.0):
        try:
            runner.tick()
        except Exception:  # noqa: BLE001
            traceback.print_exc()


def follower(stop):
    """Runs on clusters, apart from ticker(): a login can take a while."""
    while not stop.wait(3.0):
        try:
            cluster.follow()
        except Exception:  # noqa: BLE001
            traceback.print_exc()


def warm():
    """Reads the tables and the runs once, so that the first page opens at once."""
    boot()
    run_list.listing(examples=True)
    run_list.listing()


def main(argv=None):
    a = argparse.ArgumentParser(prog='python -m studio', description='DFT Studio')
    a.add_argument('--port', type=int, default=8765)
    a.add_argument('--no-browser', action='store_true')
    a.add_argument('--app', metavar='FOLDER', help='started by the app, whose files are in this folder')
    a.add_argument('--version-of-app', default='', help=argparse.SUPPRESS)
    a.add_argument(
        '--patience',
        type=float,
        default=7200,
        help='with --app: stop this many seconds after the last page was closed',
    )
    a = a.parse_args(argv)
    app.FOLDER = os.path.abspath(a.app) if a.app else ''
    os.makedirs(config.JOBS, exist_ok=True)
    sweep()
    empty_trash()
    s = None
    for p in range(a.port, a.port + 20):
        try:
            s = Server(('127.0.0.1', p), Handler)
            break
        except OSError:
            continue
    if s is None:
        sys.exit(f'no free port between {a.port} and {a.port + 19}')
    url = f'http://127.0.0.1:{s.server_address[1]}/'
    stop = threading.Event()
    threading.Thread(target=ticker, args=(stop,), daemon=True).start()
    threading.Thread(target=follower, args=(stop,), daemon=True).start()
    threading.Thread(target=warm, daemon=True).start()
    if app.FOLDER:
        app.follow(s, url, a.version_of_app, a.patience)
    e = config.engines()
    print(
        f'DFT Studio is running at {url}\nRuns are kept in {config.WORK}\nEngines: '
        + ', '.join(f'{k} {"ready" if v.get("ok") else "not found"}' for k, v in e.items() if k[0] != '_')
        + '\nPress Ctrl+C to stop the interface. Calculations keep running.',
        flush=True,
    )
    if not a.no_browser:
        threading.Timer(0.6, webbrowser.open, (url,)).start()
    try:
        s.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        stop.set()
        s.server_close()
