"""The answers to /api/structure and /api/tools/NAME: what the page shows for a crystal, and the small calculations that take no run."""

import math
import os

import numpy as np

from . import (
    adsorption,
    advisor,
    analysis,
    barrier,
    builders,
    dots,
    edges,
    excitons,
    library,
    neutrons,
    plasmons,
    ribbons,
    runner,
    stm,
    superconductivity,
    transport,
)
from . import structures as S
from . import tools as T
from .files import read_json


# ---------------------------------------------------------------- crystals
def describe(at, full=True):
    """What the interface shows for a structure."""
    o = {'structure': S.to_dict(at), 'info': S.analyse(at), 'view': S.view(at)}
    if full:
        k, _ = advisor.character(at)
        o['character'] = k
        # a layer or slab with empty space above it: a microscope can look at it as it is
        o['info']['flat'] = k != 'molecule' and S.vacuum_axis(at) == 2 and stm.upright(at.cell[:])
        o['sites'] = T.sites(at) if len(at) < 700 else []
        try:
            o.update(_molecules(at, repeat=k != 'molecule'))
        except Exception:  # noqa: BLE001
            o['units'] = []
    return o


def _molecules(at, repeat):
    """{units: the molecules or frameworks, equal ones counted, and a view of whole molecules where there are nothing but these}."""
    found = T.molecules(at) if len(at) < 500 else []
    kinds = {}
    for x in found:
        kind = {k: x[k] for k in ('formula', 'dim', 'natoms')}
        kinds.setdefault((x['formula'], x['dim']), {**kind, 'count': 0})['count'] += 1
    out = {'units': list(kinds.values())}
    if found and all(x['finite'] for x in found) and max(x['natoms'] for x in found) > 1:
        out['view'] = S.view_molecules(at, found, repeat=repeat)
    return out


def crystal(q):
    """{id} or {structure} or {text, format} or {job}, plus optional {ops: [{op, ...}]} -> describe()."""
    record = {}
    if q.get('id'):
        record = library.get(q['id'])
        at = S.from_dict(record)
        if record.get('source') == 'porous' and not q.get('ops') and len(at) < 300:
            # Frameworks are stored in their smallest cell, but known by the usual one
            at = S.conventional(at)
    elif q.get('text'):
        at = S.laid_flat(S.parse(q['text'], q.get('format', 'auto')))
    elif q.get('job'):
        at = S.from_dict(builders.last_structure(runner.folder(q['job'])))
    else:
        at = S.from_dict(q['structure'])
    for o in q.get('ops') or []:
        at = T.edit(at, o['op'], o)
    out = describe(at)
    if record:
        out['record'] = {k: v for k, v in record.items() if k not in ('atoms', 'cell', 'sites', 'cellpar')}
    return out


# ---------------------------------------------------------------- tools: f(crystal or None, request)
def _number(q, key, usual=None):
    """The number under this key, or the usual value where nothing was given."""
    return usual if q.get(key) in (None, '') else float(q[key])


def _results(q):
    """(job, results) of the run q['id']."""
    d = runner.folder(q['id'])
    return read_json(os.path.join(d, 'job.json')), read_json(os.path.join(d, 'results.json'), {})


def _xrd(at, q):
    how = float(q.get('wavelength', 1.5406)), float(q.get('tmax', 90))
    if q.get('probe') == 'neutrons':
        peaks = neutrons.pattern(at, *how)
        return {'peaks': [{**p, 'I': p['nuclear']} for p in peaks if p['nuclear'] > 0.1]}
    return {'peaks': T.xrd(at, *how)}


def _epm(at, q):
    m, (k, x, corners) = T.epm(q['material'])
    return {
        'x': x,
        'e': m.bands(k),
        'ticks': [[a, b] for a, b in zip(corners, ('L', 'G', 'X', 'W', 'K', 'G'))],
        'points': m.critical_points(),
        'a': m.a,
    }


def _carriers(at, q):
    return T.carriers(
        *[float(q[k]) for k in ('gap', 'me', 'mh', 'eps')],
        Nd=float(q.get('Nd') or 0),
        Na=float(q.get('Na') or 0),
        Ed=_number(q, 'Ed'),
        Ea=_number(q, 'Ea'),
        valleys=float(q.get('valleys') or 1),
        T=np.geomspace(float(q.get('Tmin') or 4), float(q.get('Tmax') or 1000), 70),
    )


def _junction(at, q):
    a, b = ({k: float(q[side][k]) for k in ('gap', 'chi', 'me', 'mh', 'eps', 'doping')} for side in 'AB')
    return T.junction(a, b, float(q.get('T', 300)))


def _pair(at, q):
    numbers = {k: float(q[k]) for k in ('me', 'mh', 'eps', 'plane', 'thick', 'around')}
    return excitons.estimate(**numbers, layer=bool(q.get('layer')))


def _solar(at, q):
    g = np.linspace(0.4, 3.0, 105)
    return {
        'gap': g,
        'efficiency': [T.shockley_queisser(x)['efficiency'] for x in g],
        'here': T.shockley_queisser(float(q['gap'])) if q.get('gap') else None,
    }


def _slab(at, q):
    s, extra, k = builders.surface(
        at,
        q['hkl'],
        float(q.get('thickness', 12)),
        float(q.get('vacuum', 14)),
        q.get('passivate', 'auto'),
        cut=int(q.get('cut') or 0),
        tip=bool(q.get('tip')),
    )
    return {**describe(s), 'extra': extra, 'kpts': k}


def _adsorb(at, q):
    s, extra, places = adsorption.landing(at, q)
    view = adsorption.piece(s, extra['adsorb']['bare'])
    return {**describe(s), 'view': view, 'extra': extra, 'places': places}


def _ribbon(at, q):
    layer = at if S.vacuum_axis(at) is not None else T.monolayer(at)
    usual = edges.usual(layer, S.vacuum_axis(layer))
    s, extra, k = ribbons.ribbon(
        layer,
        [int(v) for v in q['plane']] if q.get('plane') else usual[0][0],
        int(q.get('rows', 8)),
        int(q.get('where') or 0),
        float(q.get('vacuum', 10)),
        bool(q.get('cap', True)),
    )
    # one period of a ribbon is a thin slice: the picture shows a piece that is longer than wide
    n = min(12, math.ceil(1.6 * extra['info']['width'] / extra['info']['period']))
    return {
        **describe(s),
        'view': {**S.view(s.repeat((n, 1, 1))), 'cell': s.cell[:].tolist()},
        'extra': extra,
        'kpts': k,
        'usual': [{'plane': p, 'name': name, 'step': ribbons.row_width(layer, p)} for p, name in usual],
    }


DOT = 'shape width centre closing cover film space up turn cells vacuum'.split()


def _dot(at, q):
    if q.get('layer'):
        at = T.monolayer(at)
    s, extra, k = dots.dot(at, **{n: q[n] for n in DOT if q.get(n) not in (None, '')})
    if q.get('gap_exp'):
        extra['info']['gap_exp'] = float(q['gap_exp'])  # the measured gap of the crystal
    body = dots.body_of(at)
    out = {
        **describe(s),
        'extra': extra,
        'kpts': k,
        'shapes': dots.shapes(body),
        'centres': [c['name'] for c in dots.centres(body)],
    }
    if extra['info']['film'] != 'single':  # some of the dots side by side
        n = 3 if len(s) < 120 else 2
        out['view'] = {**S.view(s.repeat((n, n, 1))), 'cell': s.cell[:].tolist()}
    out['view']['nocell'] = True  # the empty space around them would only make them small
    return out


def _interface(at, q):
    how = {k: _number(q, k) for k in ('tA', 'tB', 'max_area', 'max_strain', 'gap')}
    if q.get('shift'):
        how['shift'] = [float(x) for x in q['shift']]
    s, extra, k, matches = builders.junction(
        S.conventional(at),
        S.conventional(S.from_dict(q['structureB'])),
        q['hklA'],
        q['hklB'],
        q.get('nameA', 'A'),
        q.get('nameB', 'B'),
        index=int(q.get('index', 0)),
        **{name: v for name, v in how.items() if v is not None},
    )
    return {**describe(s), 'extra': extra, 'kpts': k, 'matches': matches}


def _defect(at, q):
    s, extra, k = builders.defect(at, q['kind'], q, float(q.get('length', 10)))
    return {**describe(s), 'extra': extra, 'kpts': k}


def _hop(at, q):
    """One hop of an atom: the cell at the start, the straight way to look at, and every kind of hop from this place."""
    if q['kind'] == 'mirror':
        s, extra, k, kinds = barrier.inside_out(at)
    elif q['kind'] == 'ends':
        s, extra, k, kinds = barrier.ends(at, S.from_dict(q['end']))
    else:
        s, extra, k, kinds = barrier.hop(at, q)
    moves = extra['moves']
    film = barrier.film(s, barrier.frames(s, moves), [int(i) for i in moves], extra.get('molecule'))
    return {**describe(s), 'extra': extra, 'kpts': k, 'moves': kinds, 'film': film}


def _transport(at, q):
    x = _results(q)[1].get('transport')
    if not x:
        raise ValueError('this run has no transport data yet')
    return transport.view(x, q)


def _doped(at, q):
    return plasmons.doped(**{k: float(v) for k, v in q.items() if v not in (None, '')})


TOOLS = {
    # one crystal
    'xrd': _xrd,
    'bz': lambda at, q: T.bz(S.primitive(at)),
    'pores': lambda at, q: T.pores(at),
    'voids': lambda at, q: {'sites': T.voids(at)},
    'export': lambda at, q: {'text': S.write(at, q.get('format', 'cif'))},
    # built from it
    'slab': _slab,
    'face': lambda at, q: {'hkl': builders.first_face(at)},
    'poses': lambda at, q: {'poses': adsorption.poses(adsorption.guest(q['guest'])[0])},
    'adsorb': _adsorb,
    'ribbon': _ribbon,
    'dots': _dot,
    'interface': _interface,
    'defect': _defect,
    'hop': _hop,
    # formulas
    'epm': _epm,
    'carriers': _carriers,
    'junction': _junction,
    'pair': _pair,
    'solar': _solar,
    'doped': _doped,
    'neighbour': lambda at, q: superconductivity.neighbour(q),
    # a finished run with other choices
    'transport': _transport,
    'plasmon': lambda at, q: plasmons.view(*_results(q), q),
    'edges': lambda at, q: edges.view(*_results(q), runner.folder(q['id']), q),
    'mode': lambda at, q: analysis.mode(runner.folder(q['job']), q['q'], int(q['band'])),
}


def tool(name, q):
    """The answer of a tool to the request q; q['structure'] is the crystal it is about."""
    if name not in TOOLS:
        raise ValueError(f'unknown tool {name}')
    return TOOLS[name](S.from_dict(q['structure']) if q.get('structure') else None, q)
