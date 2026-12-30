"""Everything that the page of a run shows, and the property sheet of a group of runs."""

import contextlib
import os
import threading

from . import (
    berry,
    charges,
    config,
    dot_levels,
    estimates,
    items,
    own_calculations,
    propose,
    result_sections,
    result_tables,
    result_trust,
    run_list,
    runner,
    track,
    transport,
)
from . import methods as M
from . import structures as S
from .engines import ENGINES, gpaw_dots
from .files import read_json, read_text, write_json

_TURN = threading.Lock()


@contextlib.contextmanager
def turn(patience=1.0):
    """One evaluation after the other. An evaluation is a chain of many short numpy operations, and each of them hands Python's lock to a waiting
    thread: three at once took 7 s where one takes 0.4 s. Behind a very long one nobody waits longer than `patience` seconds."""
    mine = _TURN.acquire(timeout=patience)
    try:
        yield
    finally:
        if mine:
            _TURN.release()


def results(jid):
    """Everything the results page needs: job, state, progress, numbers, sections, checks."""
    with turn():
        return _results(jid)


def _results(jid):
    folder = runner.folder(jid)
    job = read_json(os.path.join(folder, 'job.json'))
    if job is None:
        raise ValueError(f'no job {jid}')
    state = runner.state(folder)
    r = read_json(os.path.join(folder, 'results.json'), {}) or {}
    out = {'job': job, 'state': state, 'progress': track.progress(folder, job, state), 'results': r}
    # A running job may have written half of its results: its page then shows the progress alone
    try:
        if state['status'] in runner.LIVE:
            e = estimates.estimate(job)
            out['progress']['expected'] = [float(e['low']), float(e['high'])]
            r.update(_steps_so_far(folder, job, r))
        elif berry.outdated(r):
            r['berry'] = berry.first(job, r, folder)
            if not runner.is_example(jid):  # the program must not change itself
                write_json(os.path.join(folder, 'results.json'), r)
        out.update(_evaluated(folder, job, state, r))
    except Exception as e:  # noqa: BLE001
        out.update(sections=[], extra={}, analysis_error=f'{type(e).__name__}: {e}')
    out['files'] = files(folder)
    out['holds'] = own_calculations.held(folder) if state['status'] == 'done' else []
    out['has_grids'] = os.path.exists(os.path.join(folder, 'grids.json'))
    out['has_charges'] = os.path.exists(os.path.join(folder, 'density.npz'))
    if out['has_charges']:
        out['tables'] = sorted([*out.get('tables', []), *charges.TABLES])
    return out


def _steps_so_far(folder, job, r):
    """The steps of a relaxation that still runs, from the output of its program. GPAW writes them to results.json itself."""
    read = getattr(ENGINES[job['engine']], 'relaxation', None)
    if not read or job['goal'] != 'relax' or r:
        return {}
    steps = read(job, read_text(os.path.join(folder, job['steps'][0]['out'])))
    return {'relax': steps} if steps else {}


def _evaluated(folder, job, state, r):
    """What the numbers of a run say: {sections, extra, tables, trust}. An error in the checks or in a table leaves the rest on the page."""
    if not r:
        return {'sections': [], 'extra': {}}
    out = result_sections.sections(job, r, folder)
    extra = out['extra']
    if extra.get('transport'):
        extra['transport']['known'] = constants(job)
    if (extra.get('dots') or {}).get('wider'):
        extra['dots']['wider']['others'] = other_dots(job)
    out['tables'] = sorted(items.part(extra, result_tables.tables, job, r, extra))
    before = len(extra.get('failed', []))
    out['trust'] = items.part(extra, result_trust.trust, job, r, state, extra)
    if broken := extra.get('failed', [])[before:]:
        title = 'The checks of this run failed'
        out['trust'] = [{'level': 'warn', 'title': title, 'text': broken[0]}]
    return out


def _alike(a, b):
    """Whether the gaps of two dots differ by their size and shape alone: both single, cut from one crystal, computed with the same functional and kind of waves."""

    def way(job):
        p, info = job['params'], job['extra']['info']
        crystal = S.from_dict(job['extra']['crystal'])
        return (
            crystal.get_chemical_formula(),
            info['film'] == 'single',
            gpaw_dots.plan(job)['levels'],
            p['functional'],
            p.get('xc') or [],
            p.get('U') or {},
            bool(p.get('soc')),
        ), crystal.get_volume()

    (one, volume), (two, other) = way(a), way(b)
    return one == two and one[1] and abs(volume - other) < 0.03 * volume


def other_dots(job):
    """Other finished runs that say how the gap of this dot changes with its size: [{id, name, width (A), gap (eV)}], the narrowest first."""
    out = []
    for base in (config.EXAMPLES, config.JOBS):
        for i in os.listdir(base) if os.path.isdir(base) else ():
            d = os.path.join(base, i)
            j = read_json(os.path.join(d, 'job.json')) or {}
            if j.get('goal') != 'dots' or i == job['id'] or runner.state(d)['status'] != 'done':
                continue
            r = read_json(os.path.join(d, 'results.json'), {})
            if _alike(job, j) and (found := dot_levels.point(j, r)):
                out.append({'id': i, 'name': j['name'], 'width': found[0], 'gap': found[1]})
    return sorted(out, key=lambda x: (x['width'], x['id']))


def constants(job):
    """Constants of the same material from other finished runs: {name: {value, run}}; the newest run wins."""

    out, found = {}, []
    for base in (config.EXAMPLES, config.JOBS):
        for i in sorted(os.listdir(base)) if os.path.isdir(base) and job.get('material_id') else ():
            d = os.path.join(base, i)
            j = read_json(os.path.join(d, 'job.json')) or {}
            if j.get('material_id') == job['material_id'] and j.get('goal') in ('dfpt', 'elastic', 'optics'):
                found.append((j['goal'] == 'dfpt', j.get('created', 0), i, d, j))
    for _, _, i, d, j in sorted(found, key=lambda x: x[:3]):
        try:
            extra = result_sections.sections(j, read_json(os.path.join(d, 'results.json'), {}) or {}, d)[
                'extra'
            ]
        except Exception:  # noqa: BLE001  (an unfinished run)
            continue
        for k, v in transport.constants(extra).items():
            out[k] = {'value': float(f'{v:.4g}'), 'run': i}
    return out


def files(d):
    out = []
    for r, ds, fs in os.walk(d):
        ds[:] = [x for x in ds if x not in ('tmp', '__pycache__')]
        out += [
            {'name': os.path.relpath(os.path.join(r, f), d), 'size': os.path.getsize(os.path.join(r, f))}
            for f in fs
            if not f.endswith('.tmp')
        ]
    return sorted(out, key=lambda x: x['name'])[:400]


def settings(p):
    """The main settings of a run in a few words; results from elsewhere may not name them all."""
    named = p['functional'] not in ('unknown', 'libxc') and not p.get('own')
    out = [p['functional'] if named else M.functional_of(p)['name']]
    if p.get('ecut'):
        out.append(f'{p["ecut"]:g} eV')
    if p.get('kpts'):
        out.append('x'.join(map(str, p['kpts'])) + ' k')
    return ', '.join(out)


def sheet(group):
    """One property sheet for all finished jobs of a recipe: sections in reading order, each tagged with its run and settings."""
    J = run_list.listing(group=group) + run_list.listing(examples=True, group=group)
    out = {
        'group': group,
        'name': J[0].get('group_name', group) if J else group,
        'jobs': J,
        'sections': [],
        'warnings': [],
    }
    found = []
    for j in sorted(J, key=lambda x: x['created']):
        r = results(j['id'])
        if j['status'] == 'done':
            found.append((r['job'], r['results']))
        for s in r.get('sections') or []:
            out['sections'].append(
                dict(s, job=j['id'], by=settings(r['job']['params']), step=j.get('step_label') or j['goal'])
            )
        out['warnings'] += [
            dict(t, job=j['id'], step=j.get('step_label') or j['goal'])
            for t in r.get('trust') or []
            if t['level'] in ('warn', 'bad')
        ]
    out['ranking'] = propose.ranking(found)
    return out
