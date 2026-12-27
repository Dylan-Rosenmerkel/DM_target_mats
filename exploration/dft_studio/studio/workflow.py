"""A request of the interface becomes a run: the settings are checked, the input files written, the steps listed."""

import os

from . import (
    adsorption,
    advisor,
    builders,
    cluster,
    config,
    estimates,
    facets,
    own_calculations,
    own_functionals,
    own_hamiltonians,
    runner,
    stability,
)
from . import methods as M
from . import structures as S
from .engines import ENGINES
from .files import one_line, read_json, sentence, write_json


def prepare(q):
    """Request {name, goal, structure, params, extra, cores, ...} -> (job, build). Raises ValueError with a readable text on errors."""
    if q['goal'] == own_hamiltonians.GOAL:
        return own_hamiltonians.prepare(q)
    if q['goal'].startswith('own_') and not own_calculations.with_dft(q):
        return own_calculations.prepare(q)
    p = dict(q['params'])
    g = q['goal']
    extra = dict(q.get('extra') or {})
    title = None
    if g == 'topology':
        p['soc'] = True  # it decides the class
    if g.startswith('own_'):  # the run keeps the file it was started with
        extra['source'] = own_calculations.current(g) or extra.get('source') or ''
        about = own_calculations.read(extra['source'])
        extra['options'], title = own_calculations.chosen(about['options'], p.get('options')), about['name']
        if about['earlier']:  # the same atoms as in that run
            q = {**q, 'structure': builders.last_structure(runner.folder(own_calculations.basis(extra)))}
    at = S.from_dict(q['structure'])
    eng = p.get('engine', 'gpaw')
    if eng not in ENGINES:
        raise ValueError(f'unknown engine {eng}')
    keep_definition(p)
    prob = advisor.validate(at, p, g) if not q.get('expert') else []
    if any(x['level'] == 'error' for x in prob):
        raise ValueError(' '.join(x['text'] for x in prob if x['level'] == 'error'))
    if g == 'elastic':
        p['_cubic'] = bool(S.is_cubic(at) and S.cubic_axes(at))
    molecule = advisor.character(at)[0] == 'molecule'
    f = S.formula(at)
    at = builders.placed(at, g, eng)
    job = {
        'name': (q.get('name') or f'{f}: {sentence(title or M.goal(g)["name"])}')[:100],
        'goal': g,
        'engine': eng,
        'params': p,
        'structure': S.to_dict(at),
        'extra': extra,
        'formula': f,
        'cores': int(q.get('cores') or config.cores()),
        'nk_ibz': estimates.momenta(at, p),
        'molecule': molecule,
    }
    if title:
        job['title'] = title
    if q.get('cluster'):
        c = cluster.find(q['cluster'])
        job.update(cluster=c['name'], cores=c['cores'])
    for k in ('group', 'group_name', 'after', 'inherit', 'material_id', 'gap_exp', 'step_label'):
        if q.get(k) is not None:
            job[k] = q[k]
    return job, build(job)


def build(job):
    """The input files and steps of a run, as its program writes them. Names that a person typed stand in these files inside quotes."""
    if job['goal'] == 'adsorb' and adsorption.check(job):
        raise ValueError(adsorption.check(job))
    names = {k: one_line(v) for k, v in job['extra'].items() if k in ('nameA', 'nameB')}
    return ENGINES[job['engine']].build(
        {**job, 'name': one_line(job['name']), 'extra': {**job['extra'], **names}}
    )


def keep_definition(p):
    """A run with a functional that the user made keeps the definition: it can then be repeated after the functional was changed or deleted,
    and on another computer."""
    i, own = p['functional'], p.pop('own', None)
    if i.startswith('own-'):
        same = own and own.get('id') == i
        p['own'] = dict(own_functionals.define(own if same else M.functional(i)['definition']), id=i)


def ready(q, files=None):
    """(job, build) of a request, checked so far that nothing but writing its folder is left."""
    job, b = prepare(q)
    if b.get('missing'):
        raise ValueError(
            'No pseudopotential file for '
            + ', '.join(b['missing'])
            + '. Add a folder with UPF files in Settings, or use GPAW.'
        )
    if files:  # the user edited the input files
        for k, v in files.items():
            if k not in b['files']:
                raise ValueError(f'unknown file {k}')
            if v != b['files'][k]:
                b['files'][k] = v
                job['edited'] = sorted(set(job.get('edited', [])) | {k})
    return job, b


def launch(q, start=True, files=None):
    return runner.create(*ready(q, files), start)


def inherit(jid, dep):
    """Take the relaxed structure of job `dep` for job `jid` and rewrite its input files. Called just before a recipe step starts."""
    d, src = runner.folder(jid), runner.folder(dep)
    j, r, a = (
        read_json(os.path.join(d, 'job.json')),
        read_json(os.path.join(src, 'results.json'), {}),
        read_json(os.path.join(src, 'job.json')),
    )
    F = (r.get('relax') or {}).get('frames') or []
    if not F:
        raise ValueError('the previous step has no relaxed structure')
    s = S.to_dict(builders.placed(S.from_dict(builders.relaxed(a, r)), j['goal'], j['engine']))
    j['structure'] = s
    j['inherit'] = False
    j['structure_from'] = dep
    b = build(j)
    for f, t in b['files'].items():
        with open(os.path.join(d, f), 'w', encoding='utf-8', newline='\n') as h:
            h.write(t)
    j.update(steps=b['steps'], meta=b.get('meta', {}))
    with open(os.path.join(d, 'structure.cif'), 'w', encoding='utf-8') as h:
        h.write(S.write(S.from_dict(s), 'cif'))
    write_json(os.path.join(d, 'job.json'), j)


def orders(job):
    """What a run compares, for display: arrangements of moments, or crystals. None for goals that compute one thing."""
    from .engines import gpaw_magnetic

    if job['goal'] == 'stability':
        L, _ = stability.phases(job['structure'], job['params'], job.get('material_id'))
        return [
            {
                'name': x['name'],
                'note': {'element': 'Standard form of the element.', 'competitor': 'Competes.'}.get(
                    x['role'], ''
                ),
                'atoms': len(x['structure']['atoms']),
                'kpts': x['kpts'],
            }
            for x in L
        ]
    if job['goal'] == 'facets':
        return [
            {
                'name': x['name'],
                'note': 'Slab with two different sides.' if not x['even'] else '',
                'atoms': len(x['slab']['atoms']),
                'kpts': x['kslab'],
            }
            for x in facets.plan(job['structure'], job['params'])
        ]
    if job['goal'] == 'adsorb':
        return adsorption.orders(job)
    if job['goal'] != 'magnetic' or job['params']['engine'] != 'gpaw':
        return None
    groups = gpaw_magnetic.cases(job['structure'], job['params'])
    return [
        {'name': x['name'], 'note': x['note'], 'atoms': len(at), 'kpts': k}
        for i, (at, k, L) in enumerate(groups)
        for x in (L[1:] if i else L)
    ]
