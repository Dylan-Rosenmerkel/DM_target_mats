"""The answers to the page: POST and GET say which function answers /api/NAME. A function gets the request q and returns what the page receives."""

import os
import re
import shutil
import threading
import time

from dmtargets.epm import FORM_FACTORS

from . import (
    HERE,
    ROOT,
    adsorption,
    advisor,
    app,
    archive,
    berry,
    charges,
    cluster,
    config,
    datasheet,
    dm,
    dynamics,
    estimates,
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
    propose,
    providers,
    pseudofiles,
    rate_book,
    recipes,
    report,
    run_list,
    run_pages,
    runner,
    server_tools,
    server_uploads,
    stiffness,
    stm,
    synthesis,
    valleys,
    workflow,
)
from . import methods as M
from . import structures as S
from .files import read_json, write_json

PATIENCE = 0.7  # seconds a list waits for headlines that are still being worked out
EDIT = threading.Lock()  # a star and a note on the same run may arrive together


def boot():
    menus = own.menus()
    tst = os.path.join(os.path.dirname(HERE), 'data', 'functional_tests.json')
    return {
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
                raise ValueError('The number of cores and of runs at the same time must be whole numbers.')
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


def open_results(q):
    """Turn uploaded files, or a file or folder on this computer, into runs."""
    into = q.get('into') or None
    name = str(q.get('name') or '')[:80]
    if not q.get('session'):
        if not str(q.get('path') or '').strip():
            raise ValueError('Choose files, or give a folder on this computer.')
        return importer.add([str(q['path']).strip()], into, name)
    d = server_uploads.folder(q['session'])
    if not os.path.isdir(d):
        raise ValueError('These files are gone; choose them again.')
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
    d = server_uploads.folder(q['session'])
    try:
        found = [os.path.join(r, f) for r, _, fs in os.walk(d) for f in fs]
        if len(found) != 1:
            raise ValueError('Choose one backup file.')
        return archive.restore(found[0])
    finally:
        shutil.rmtree(d, ignore_errors=True)


# ---------------------------------------------------------------- what can be done with a run
def _start(d, q):
    if (read_json(os.path.join(d, 'job.json')) or {}).get('imported'):
        raise ValueError(
            'These results were computed elsewhere. "Repeat with changes" runs the calculation here.'
        )
    s = runner.state(d)
    if s['status'] in ('failed', 'stopped', 'draft'):
        s = {'status': 'queued', 'created': s.get('created'), 'nsteps': s.get('nsteps', 0), 'step': 0}
        write_json(os.path.join(d, 'state.json'), s)
        runner.tick()
    return runner.state(d)


def _delete(d, q):
    s = runner.state(d)
    if s['status'] == 'running' or s['status'] == 'queued' and s.get('remote'):
        raise ValueError('Stop the run first.')
    os.makedirs(config.TRASH, exist_ok=True)
    gone = os.path.join(config.TRASH, q['id'])
    shutil.rmtree(gone, ignore_errors=True)
    os.rename(d, gone)
    os.utime(gone)  # kept from today on
    return {'deleted': q['id']}


def _restore(d, q):
    gone = os.path.join(config.TRASH, q['id'])
    if os.path.exists(d) or not os.path.isdir(gone):
        raise ValueError('This run cannot be brought back.')
    os.rename(gone, d)
    return {'ok': True}


def _edit(key, value):
    """An action that stores value(q) in the description of the run."""

    def edit(d, q):
        path = os.path.join(d, 'job.json')
        with EDIT:
            job = read_json(path)
            job[key] = value(q)
            write_json(path, job)
        return {key: job[key]}

    return edit


ACTIONS = {
    'start': _start,
    'stop': lambda d, q: runner.stop(q['id']),
    'read': lambda d, q: runner.read_again(d),
    'delete': _delete,
    'star': _edit('star', lambda q: bool(q.get('text'))),
    'rename': _edit('name', lambda q: str(q['text'])[:100]),
    'note': _edit('note', lambda q: str(q['text'])[:4000]),
}


def job_action(q):
    action, d = q['action'], runner.folder(q['id'])
    if action == 'restore':
        return _restore(d, q)
    if not os.path.exists(os.path.join(d, 'job.json')):
        raise ValueError('no such run')
    if runner.is_example(q['id']):
        raise ValueError(
            'This run came with Studio and cannot be changed. "Repeat with changes" makes your own copy.'
        )
    if action not in ACTIONS:
        raise ValueError('unknown action')
    return ACTIONS[action](d, q)


def empty_trash(days=30):
    """Removes for good what the user deleted more than `days` ago."""
    if not os.path.isdir(config.TRASH):
        return
    for i in os.listdir(config.TRASH):
        d = os.path.join(config.TRASH, i)
        if time.time() - os.path.getmtime(d) > days * 86400:
            shutil.rmtree(d, ignore_errors=True)


# ---------------------------------------------------------------- new calculations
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
    'structure': server_tools.crystal,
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
