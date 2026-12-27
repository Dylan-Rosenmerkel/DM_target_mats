"""Builds jobs from what the interface asks for: single goals, surfaces, junctions, defects, recipes of several steps, and property sheets."""

import contextlib
import json
import math
import os
import re
import sys
import threading
import time

import numpy as np

from . import (
    ROOT,
    adsorption,
    advisor,
    analysis,
    barrier,
    berry,
    charges,
    cluster,
    conduct,
    config,
    dot_levels,
    dynamics,
    edges,
    facets,
    heat,
    items,
    library,
    magnetic_order,
    migdal,
    own_calculations,
    own_functionals,
    own_hamiltonians,
    pictures,
    plasmons,
    propose,
    result_sections,
    result_tables,
    result_trust,
    ribbons,
    runner,
    stability,
    stm,
    summaries,
    superconductivity,
    track,
    transport,
)
from . import methods as M
from . import structures as S
from . import tools as T
from .engines import ENGINES, gpaw_dots, qe, supercells, wannier
from .files import data, one_line, read_json, read_text, write_json
from .planewave.team import together


# ---------------------------------------------------------------- builders that need more than one structure
def endings(cuts):
    """The results of structures.cuts() in words."""
    out = []
    for c in cuts:
        low, high = c['ends']
        if c['even']:
            t = f'{low} on both sides'
        else:
            t = f'{low} on top, {high} below' if low != high else f'{low} on two different sides'
        n = sum(x.startswith(t) for x in out)
        out.append(t if not n else f'{t} ({n + 1})')
    return out


def directed(at):
    """Do the atoms hold on to each other by single bonds, as in silicon or gallium arsenide? Then hydrogen can end the ones that a cut leaves open."""
    i = S.neighbours(at)[0]
    return len(i) > 0 and np.bincount(i, minlength=len(at)).max() <= 4 and set(at.symbols) <= set(GROUP)


def surplus(at, ends):
    """Electrons too many on the (upper, lower) side of a slab when every open bond gets a whole hydrogen atom, per surface cell. ends: the elements at the
    open bonds of both sides. An atom with four neighbours puts a quarter of its outer electrons into each bond: As 5/4, Ga 3/4, Si 1, and hydrogen adds
    1 where 2 are needed."""
    i = S.neighbours(at)[0]
    count = np.bincount(i, minlength=len(at))
    each = {e: GROUP.get(e, 4) / 4 - 1 if n == 4 else 0.0 for e, n in zip(at.symbols, count)}
    return [float(sum(each[e] for e in side)) for side in ends]


def first_face(at):
    """The Miller indices of the face to start with: of the planes that lie farthest apart the one that breaks the fewest bonds for its area (the wider planes win when it is close), without
    those that a cut leaves charged."""
    best = None
    for x in facets.planes(at, 4)[:6]:
        s = S.slab(at, x['hkl'], 1, 12.0, False)
        if directed(at) and max(map(abs, surplus(at, s.info['open']))) > 0.01:
            continue
        cost = s.info['broken'] / np.linalg.norm(np.cross(*s.cell[:2]))
        if best is None or cost < 0.95 * best[0]:
            best = cost, x['hkl']
    return best[1] if best else facets.planes(at, 1)[0]['hkl']


def surface(at, hkl, thickness=12.0, vacuum=14.0, passivate=False, dk=0.25, cut=0, tip=False):
    """-> slab, extra, k-points. passivate: hydrogen on the cut bonds, True, False, 'below', or 'auto': where it helps. cut: which of
    structures.cuts(). tip: a microscope will look at the upper side, which therefore stays bare."""
    charge = (
        surplus(at, S.slab(at, hkl, thickness, vacuum, False, cut).info['open'])
        if directed(at)
        else [0.0, 0.0]
    )
    if passivate == 'auto':
        single = len(set(at.symbols)) == 1
        passivate = directed(at) and max(map(abs, charge)) < 0.01 and ((single and 'below') if tip else True)
    s = S.slab(at, hkl, thickness, vacuum, passivate, cut)
    u = S.oriented(at, hkl, tilted=True)
    k = advisor.kgrid(u.cell[:], dk)
    g = {k_: v for k_, v in s.info.items() if isinstance(v, (int, float))}
    g['even'] = (
        bool(s.info['even']) and passivate != 'below'
    )  # hydrogen on one side alone makes the sides differ
    return (
        s,
        {
            'bulk_reference': S.to_dict(u),
            'period': float(s.info['period']),
            'hkl': [int(x) for x in hkl],
            'cuts': endings(S.cuts(u)),
            'capped': {True: 'both', False: 'no'}.get(passivate, passivate),
            'surplus': charge,
            'info': g,
        },
        [k[0], k[1], 1],
    )


def junction(A, B, hklA, hklB, nameA, nameB, dk=0.25, index=0, **kw):
    """-> supercell, extra, k-points, list of possible matches."""
    ua, ub = S.oriented(A, hklA), S.oriented(B, hklB)
    C = S.match(ua, ub, kw.get('max_area', 150.0), kw.get('max_strain', 0.06))
    if not C:
        raise S.StructureError(
            'No common cell was found within these limits. Allow more strain or a larger area, or try other surfaces.'
        )
    s, ra, rb, info = S.interface(A, B, hklA, hklB, m=C[min(index, len(C) - 1)], **kw)
    k = advisor.kgrid(s.cell[:], dk)
    info = json.loads(json.dumps(info, default=lambda x: x.tolist() if hasattr(x, 'tolist') else float(x)))
    return (
        s,
        {
            'info': info,
            'refA': S.to_dict(ra),
            'refB': S.to_dict(rb),
            'nameA': nameA,
            'nameB': nameB,
            'hklA': list(hklA),
            'hklB': list(hklB),
        },
        [k[0], k[1], max(1, k[2])],
        json.loads(json.dumps(C, default=lambda x: x.tolist() if hasattr(x, 'tolist') else float(x))),
    )


GROUP = {
    **dict.fromkeys(['Li', 'Na', 'K', 'Rb', 'Cs', 'Cu', 'Ag', 'Au', 'H'], 1),
    **dict.fromkeys(['Be', 'Mg', 'Ca', 'Sr', 'Ba', 'Zn', 'Cd', 'Hg'], 2),
    **dict.fromkeys(['B', 'Al', 'Ga', 'In', 'Tl', 'Sc', 'Y', 'La'], 3),
    **dict.fromkeys(['C', 'Si', 'Ge', 'Sn', 'Pb', 'Ti', 'Zr', 'Hf'], 4),
    **dict.fromkeys(['N', 'P', 'As', 'Sb', 'Bi', 'V', 'Nb', 'Ta'], 5),
    **dict.fromkeys(['O', 'S', 'Se', 'Te'], 6),
    **dict.fromkeys(['F', 'Cl', 'Br', 'I'], 7),
}


def cube_like(at, length):
    """Repeat counts that make all three edges at least about `length` A, and keep the copies of an atom as far apart in a skewed cell."""
    n = [max(1, int(round(length / x + 0.2))) for x in at.cell.lengths()]
    flat = S.empty_axes(at)
    if S.apart(at.cell[:] * np.array(n)[:, None], flat) < 0.75 * length:
        n = S.repeats(at.cell[:], len(at), flat, length)
    return n


def defect(at, kind, a, length=10.0, dk=0.35):
    """kind: substitute {index, element} | vacancy {index} | interstitial {pos, element}, all in the cell given. -> defect cell, extra, k-points."""
    at = S.conventional(at) if a.get('conventional', True) else at
    n = a.get('n') or cube_like(at, length)
    h = S.supercell(at, n)
    base = np.array(a['pos'], float) if kind == 'interstitial' else at.get_scaled_positions()[int(a['index'])]
    site = base / np.array(n)
    new = S._symbols([a['element']])[0] if a.get('element') else None
    ref = {}
    f = h.get_scaled_positions()
    d = f - site
    d -= np.round(d)
    i = int(np.argmin(np.linalg.norm(d @ h.cell[:], axis=1)))
    if kind == 'interstitial':
        s = T.edit(h, 'add', {'element': new, 'pos': site})
        old = None
        q = {1: [1, 0], 2: [2, 1, 0]}.get(GROUP.get(new), [1, 0, -1])
    elif kind == 'vacancy':
        old = h.symbols[i]
        s = T.edit(h, 'vacancy', {'indices': [i]})
        q = [2, 1, 0, -1, -2]
    elif kind == 'substitute':
        old = h.symbols[i]
        if old == new:
            raise S.StructureError(f'the site already holds {new}')
        s = T.edit(h, 'substitute', {'indices': [i], 'element': new})
        dz = (GROUP.get(new) or 0) - (GROUP.get(old) or 0) if GROUP.get(new) and GROUP.get(old) else None
        q = (
            [1, 0, -1]
            if not dz or abs(dz) > 3
            else list(range(dz, -1, -1))
            if dz > 0
            else list(range(0, dz - 1, -1))
        )
    else:
        raise S.StructureError(f'unknown defect {kind}')
    if len(s) > 300:
        raise S.StructureError(f'{len(s)} atoms: choose a smaller supercell')
    for e, sign in ((new, -1), (old, 1)):
        r = library.elemental(e) if e else None
        if r:
            u = S.primitive(S.from_dict(r))
            ref[e] = {
                'structure': S.to_dict(u),
                'kpts': advisor.kgrid(u, 0.2),
                'metal': r.get('gap_exp') in (0, 0.0) or (GROUP.get(e, 9) < 4 and e not in ('B', 'H')),
                'name': r['name'],
                'change': sign,
            }
    conc = 1e24 / h.get_volume()
    return (
        s,
        {
            'host': S.to_dict(h),
            'site': [float(x) for x in site],
            'charges': a.get('charges') or q,
            'references': ref,
            'kind': kind,
            'element': new,
            'removed': old,
            'n': [int(x) for x in n],
            'concentration_cm3': conc,
            'fraction': 1 / len(h),
            'title': (
                f'{new} on a {old} site'
                if kind == 'substitute'
                else f'{old} vacancy'
                if kind == 'vacancy'
                else f'extra {new} atom'
            ),
        },
        advisor.kgrid(h.cell[:], dk),
    )


# ---------------------------------------------------------------- one job
def placed(at, goal):
    """The crystal with its atoms where the calculation needs them in the cell."""
    return wannier.around_origin(at) if goal in M.WANNIER else at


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
    if g.startswith('own_'):  # the run keeps the file it was started with
        extra['source'] = own_calculations.current(g) or extra.get('source') or ''
        about = own_calculations.read(extra['source'])
        extra['options'], title = own_calculations.chosen(about['options'], p.get('options')), about['name']
        if about['earlier']:  # the same atoms as in that run
            q = {**q, 'structure': last_structure(runner.folder(own_calculations.basis(extra)))}
    at = S.from_dict(q['structure'])
    eng = p.get('engine', 'gpaw')
    if eng not in ENGINES:
        raise ValueError(f'unknown engine {eng}')
    keep_definition(p)
    prob = advisor.validate(at, p, g) if not q.get('expert') else []
    if any(x['level'] == 'error' for x in prob):
        raise ValueError(' '.join(x['text'] for x in prob if x['level'] == 'error'))
    if g == 'elastic':
        p['_cubic'] = bool(at_cubic(at))
    molecule = advisor.character(at)[0] == 'molecule'
    f = S.formula(at)
    at = placed(at, g)
    job = {
        'name': (q.get('name') or f'{f}: {sentence(title or M.goal(g)["name"])}')[:100],
        'goal': g,
        'engine': eng,
        'params': p,
        'structure': S.to_dict(at),
        'extra': extra,
        'formula': f,
        'cores': int(q.get('cores') or config.cores()),
        'nk_ibz': momenta(at, p),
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


def at_cubic(at):
    from .engines import gpaw

    try:
        return gpaw._cubic(S.to_dict(at)) and gpaw._axes_cubic(at)
    except Exception:  # noqa: BLE001
        return False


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
    s = S.to_dict(placed(S.from_dict(relaxed(a, r)), j['goal']))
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


def relaxed(job, r):
    """Last geometry of a relaxation as a structure record."""
    f = r['relax']['frames'][-1]
    sy = [a[0] for a in job['structure']['atoms']]
    out = {'cell': f['cell'], 'atoms': [[e, *map(float, x)] for e, x in zip(sy, f['pos'])]}
    moments = job['structure'].get('moments')
    return {**out, 'moments': moments} if moments else out


def last_structure(folder):
    """The crystal of a finished run as a record: relaxed, or in the magnetic order that was found, where the run did that."""
    j = read_json(os.path.join(folder, 'job.json'))
    x = read_json(os.path.join(folder, 'results.json'), {})
    out = relaxed(j, x) if (x.get('relax') or {}).get('frames') else j['structure']
    order = magnetic_order.found(x['magnetic']) if x.get('magnetic') else None
    return S.to_dict(order) if order else out


# ---------------------------------------------------------------- recipes
# A step is a goal, or a dictionary when it needs more: id, goal, functional, options, label.
# `for` lists the kinds of material a recipe makes sense for; without it: every crystal.
MOLECULE = ('molecule',)
GAP = {'id': 'gap', 'goal': 'scf', 'functional': 'TB09'}
RECIPES = [
    {
        'id': 'all',
        'name': 'Characterise everything',
        'what': 'Relaxes the crystal, then computes bands and masses, a better gap, density of states, light absorption, vibrations and stiffness. One property sheet at the end.',
        'steps': ['relax', 'bands', GAP, 'dos', 'optics', 'phonons', 'elastic'],
    },
    {
        'id': 'electronic',
        'name': 'Electronic structure',
        'what': 'Bands with effective masses, the density of states, and the gap with a functional made for gaps.',
        'steps': ['bands', GAP, 'dos'],
    },
    {
        'id': 'target',
        'name': 'Dark-matter target',
        'what': 'What an event-rate estimate needs: gap, bands, loss function and phonons. Feeds the Rate Lab.',
        'steps': ['bands', GAP, 'optics', 'phonons'],
    },
    {
        'id': 'target_full',
        'name': 'Dark-matter target, rigorous',
        'what': 'The loss function at every momentum and direction, so that no momentum model is needed, plus the polar vibrations that couple to dark photons. Slow.',
        'steps': [
            'relax',
            GAP,
            {
                'id': 'tddft',
                'goal': 'tddft',
                'label': 'Loss function at every momentum',
                'options': {'kernels': ['RPA', 'ALDA'], 'momenta': True, 'eta': 0.05},
            },
            'dfpt',
        ],
    },
    {
        'id': 'mechanical',
        'name': 'Structure and stiffness',
        'what': 'Relaxed cell, equation of state, elastic constants and vibrations.',
        'steps': ['relax', 'eos', 'elastic', 'phonons'],
    },
    {
        'id': 'gaps',
        'name': 'Gap ladder',
        'what': 'The same crystal with functionals of rising cost, to see how certain the gap is.',
        'steps': [
            {'id': f'scf:{f}', 'goal': 'scf', 'functional': f}
            for f in ('PBE', 'r2SCAN', 'TB09', 'GLLB-SC', 'HSE06')
        ],
    },
    {
        'id': 'molecule',
        'name': 'Molecule: levels and spectrum',
        'what': 'Relaxes the molecule, computes its levels with two functionals, then the excited states and the absorption spectrum with TDDFT.',
        'for': MOLECULE,
        'steps': [
            'relax',
            {'id': 'scf:PBE', 'goal': 'scf', 'functional': 'PBE'},
            {'id': 'scf:HSE06', 'goal': 'scf', 'functional': 'HSE06'},
            {'id': 'tddft', 'goal': 'tddft', 'options': {'kernels': ['RPA', 'ALDA'], 'states': 12}},
        ],
    },
    {
        'id': 'scintillator',
        'name': 'Organic scintillator',
        'what': 'Molecules such as benzene, anthracene or stilbene as targets: excited states, and the loss function at every momentum and direction for the rate and its daily change.',
        'for': MOLECULE,
        'steps': [
            'relax',
            {
                'id': 'tddft',
                'goal': 'tddft',
                'options': {'kernels': ['RPA', 'ALDA'], 'states': 12, 'momenta': True, 'eta': 0.05},
            },
        ],
    },
]


def recipe(rid, q):
    """Plan of a recipe: [{id, label, goal, params, reasons, skip, seconds}] for the structure and quality in `q`."""
    R = next(r for r in RECIPES if r['id'] == rid)
    at = S.from_dict(q['structure'])
    kind = advisor.character(at)[0]
    gap = q.get('gap')
    out = []
    for step in R['steps']:
        s = step if isinstance(step, dict) else {'id': step, 'goal': step}
        g, f = s['goal'], s.get('functional')
        a = advisor.advise(
            at, g, q.get('quality', 'standard'), gap, computed=True, unpaired=q.get('unpaired')
        )
        p = a['params']
        if f:
            p.update(functional=f, U={})
        fit = a['functionals'].get(p['functional'], {})
        skip = None
        if kind == 'molecule' and g not in ('relax', 'scf', 'tddft'):
            skip = 'Not meaningful for a single molecule.'
        elif fit.get('fit') == 'no':
            skip = fit['why']
        elif gap is not None and gap < 1e-3 and f and f != 'PBE' and f != 'r2SCAN':
            skip = 'For a metal this step adds little.'
        if s.get('options'):
            p['options'] = {**(p.get('options') or {}), **s['options']}
            if g == 'tddft' and gap and kind != 'molecule':
                p['options']['gap_target'] = gap
        name = M.goal(g)['name']
        job = {'goal': g, 'structure': q['structure'], 'params': p}
        out.append(
            {
                'id': s['id'],
                'label': s.get('label') or (f'{name} ({f})' if f else name),
                'goal': g,
                'params': p,
                'reasons': a['reasons'],
                'skip': skip,
                'seconds': float(estimate(job, q.get('cores') or config.cores())['seconds']),
            }
        )
    return out


def sentence(name):
    """A title inside a sentence: 'Band structure' -> 'band structure', but 'TDDFT ...' and names of people stay."""
    keep = not name[1:2].islower() or name.startswith('Migdal')
    return name if keep else name[:1].lower() + name[1:]


def launch_recipe(rid, q):
    """Create all jobs of a recipe. When it starts with a relaxation the others wait for it and use its structure."""
    P = [s for s in recipe(rid, q) if not s['skip'] and (not q.get('steps') or s['id'] in q['steps'])]
    if not P:
        raise ValueError('nothing to run')
    grp = time.strftime('%m%d%H%M%S') + '-' + re.sub(r'[^A-Za-z0-9]+', '', q.get('name') or '')[:20]
    R = next(r for r in RECIPES if r['id'] == rid)
    plan = []
    for s in P:
        r = {
            'name': f'{q.get("name", "")}: {sentence(s["label"])}'.strip(' :'),
            'goal': s['goal'],
            'structure': q['structure'],
            'params': dict(s['params'], **(q.get('override') or {})),
            'group': grp,
            'group_name': f'{q.get("name", "")}: {R["name"]}',
            'cores': q.get('cores'),
            'cluster': q.get('cluster'),
            'material_id': q.get('material_id'),
            'gap_exp': q.get('gap_exp'),
            'step_label': s['label'],
            'expert': True,
        }
        plan.append(
            (s['id'], *ready(r))
        )  # all of them before the first one starts: a recipe runs whole or not at all
    ids, first = [], None
    for step, job, b in plan:
        if first:
            job.update(after=first, inherit=True)
        ids.append(runner.create(job, b))
        if step == 'relax':
            first = ids[-1]
    return grp, ids


def screen(q):
    """Plan of one calculation for several materials: [{id, name, structure, params, skip, seconds}].

    materials: [{id} for a library entry or {name, structure, gap}]; goal, quality; fixed: the parameters chosen by hand, with the
    functional and the program. Those are the same for all, so that the results can be compared. The k-point grid belongs to
    the cell, and spin and smearing to the electrons: they are suggested for each material on its own.
    """
    goal, quality = q['goal'], q.get('quality', 'standard')
    fixed = {k: v for k, v in (q.get('fixed') or {}).items() if k not in ('kpts', 'U')}
    out = []
    for m in q['materials']:
        r = library.get(m['id']) if 'structure' not in m else m
        at = S.primitive(S.from_dict(r)) if 'structure' not in m else S.from_dict(m['structure'])
        gap = r.get('gap', r.get('gap_exp'))
        odd = r.get('unpaired')
        a = advisor.advise(
            at, goal, quality, gap, computed=bool(q.get('relax') or q.get('computed')), unpaired=odd
        )
        p = advisor.suited(a, {**a['params'], **fixed}, fixed)
        p['options'] = {**(a['params'].get('options') or {}), **(fixed.get('options') or {})}
        f = M.functional_of(p)
        p['U'] = M.default_U(at.symbols) if f.get('needs_U') else {}
        kind = advisor.character(at)[0]
        wrong = [x['text'] for x in advisor.validate(at, p, goal) if x['level'] == 'error']
        if kind == 'molecule' and goal not in ('relax', 'scf', 'tddft'):
            wrong.insert(0, 'Not meaningful for a single molecule.')
        structure = S.to_dict(at)
        jobs = [{'goal': goal, 'structure': structure, 'params': p}]
        if q.get('relax'):
            r_ = advisor.advise(at, 'relax', quality, gap, computed=True, unpaired=odd)['params']
            jobs.insert(0, {'goal': 'relax', 'structure': structure, 'params': r_})
        cores = q.get('cores') or config.cores()
        out.append(
            {
                'id': m.get('id'),
                'name': r.get('name') or S.formula(at),
                'structure': structure,
                'gap': gap,
                'params': p,
                'relax': jobs[0]['params'] if q.get('relax') else None,
                'skip': wrong[0] if wrong else None,
                'seconds': float(sum(estimate(j, cores)['seconds'] for j in jobs)),
            }
        )
    return out


def launch_screen(q):
    """Start the plan of `screen` as one group; with relax, every crystal is relaxed first."""
    P = [s for s in screen(q) if not s['skip']]
    if not P:
        raise ValueError('None of these materials allows this calculation.')
    title = M.goal(q['goal'])['name']
    grp = time.strftime('%m%d%H%M%S') + '-screen'
    common = {
        'group': grp,
        'group_name': q.get('title') or f'{title} of {len(P)} materials',
        'cores': q.get('cores'),
        'cluster': q.get('cluster'),
        'expert': True,
    }
    plan = []  # everything is checked before the first run starts
    for s in P:
        one = {'structure': s['structure'], 'material_id': s['id'], 'gap_exp': s['gap'], **common}
        before = None
        if s['relax']:
            r = {'name': f'{s["name"]}: relaxation', 'goal': 'relax', 'params': s['relax']}
            before = ready({**one, **r, 'step_label': f'{s["name"]}, relaxation'})
        r = {'name': f'{s["name"]}: {sentence(title)}', 'goal': q['goal'], 'params': s['params']}
        plan.append((before, ready({**one, **r, 'step_label': s['name']})))
    ids = []
    for before, (job, b) in plan:
        if before:
            ids.append(runner.create(*before))
            job.update(after=ids[-1], inherit=True)
        ids.append(runner.create(job, b))
    return grp, ids


# ---------------------------------------------------------------- reading finished work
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
    d = runner.folder(jid)
    j = read_json(os.path.join(d, 'job.json'))
    if j is None:
        raise ValueError(f'no job {jid}')
    st = runner.state(d)
    r = read_json(os.path.join(d, 'results.json'), {}) or {}
    out = {'job': j, 'state': st, 'progress': track.progress(d, j, st), 'results': r}
    try:
        if st['status'] in runner.LIVE:
            e = estimate(j)
            out['progress']['expected'] = [float(e['low']), float(e['high'])]
            read = getattr(
                ENGINES[j['engine']], 'relaxation', None
            )  # GPAW writes its steps to results.json itself
            if read and j['goal'] == 'relax' and not r:
                q = read(j, read_text(os.path.join(d, j['steps'][0]['out'])))
                r.update({'relax': q} if q else {})
        a = result_sections.sections(j, r, d) if r else {'sections': [], 'extra': {}}
        out.update(a)
        if a['extra'].get('transport'):
            a['extra']['transport']['known'] = constants(j)
        if (a['extra'].get('dots') or {}).get('wider'):
            a['extra']['dots']['wider']['others'] = other_dots(j)
        if r:  # an error in the checks or in a table leaves the results on the page
            extra = a['extra']
            out['tables'] = sorted(items.part(extra, result_tables.tables, j, r, extra))
            before = len(extra.get('failed', []))
            out['trust'] = items.part(extra, result_trust.trust, j, r, st, extra)
            if broken := extra.get('failed', [])[before:]:
                out['trust'] = [
                    {'level': 'warn', 'title': 'The checks of this run failed', 'text': broken[0]}
                ]
    except Exception as e:  # noqa: BLE001  (partial results of a running job may be incomplete)
        out.update(sections=[], extra={}, analysis_error=f'{type(e).__name__}: {e}')
    out['files'] = files(d)
    out['holds'] = own_calculations.held(d) if st['status'] == 'done' else []
    out['has_grids'] = os.path.exists(os.path.join(d, 'grids.json'))
    out['has_charges'] = os.path.exists(os.path.join(d, 'density.npz'))
    if out['has_charges']:
        out['tables'] = sorted([*out.get('tables', []), *charges.TABLES])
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
    J = listing(group=group) + listing(examples=True, group=group)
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
                dict(
                    s,
                    job=j['id'],
                    by=settings(r['job']['params']),
                    step=j.get('step_label') or j['goal'],
                )
            )
        out['warnings'] += [
            dict(t, job=j['id'], step=j.get('step_label') or j['goal'])
            for t in r.get('trust') or []
            if t['level'] in ('warn', 'bad')
        ]
    out['ranking'] = propose.ranking(found)
    return out


def listing(examples=False, seconds=None, group=None):
    """Short record of every job, newest first; with `examples`, of the finished runs that come with Studio.

    seconds: how long to wait for headlines and pictures. Runs without them are marked `pending`; they are worked out in the background.
    group: only the runs of this sheet."""

    until = None if seconds is None else time.monotonic() + seconds
    base = config.EXAMPLES if examples else config.JOBS
    out = []
    if not os.path.isdir(base):
        return out
    for i in os.listdir(base):
        d = os.path.join(base, i)
        j = read_json(os.path.join(d, 'job.json'))
        if not j or group and j.get('group') != group:
            continue
        s = runner.state(d)
        o = {
            k: j.get(k)
            for k in (
                'id',
                'name',
                'goal',
                'engine',
                'formula',
                'created',
                'group',
                'group_name',
                'step_label',
                'after',
                'material_id',
                'star',
                'note',
            )
        }
        o.update(
            status=s['status'],
            error=(s.get('error') or {}).get('title')
            or ('The results could not be read' if s.get('collect_error') else None),
            started=s.get('started'),
            finished=s.get('finished'),
            functional=j['params']['functional'],
            xc=j['params'].get('xc'),
            cores=j.get('cores'),
            momenta=bool((j['params'].get('options') or {}).get('momenta')),
        )
        if j.get('imported'):
            o['imported'] = {'program': j['imported'].get('program')}
        if s['status'] == 'running':
            q = track.progress(d, j, s)
            o.update(
                fraction=q['fraction'],
                eta_s=q['eta_s'],
                label=q['label'],
                elapsed_s=q['elapsed_s'],
                warnings=len(q['warnings']),
            )
        elif s['status'] in ('done', 'failed'):
            o.update(summary(d, j, until))
        out.append(o)
    summaries.save()
    return sorted(out, key=lambda x: -(x['created'] or 0))


def headline(d, j):
    """One number that sums the run up."""
    return summary(d, j)['headline']


def summary(d, j, until=None):
    """What a list shows of a finished run: one number (`headline`) and its main curve (`picture`, see pictures.run)."""
    p = os.path.join(d, 'results.json')
    s = summaries.get(p, lambda: _summary(d, j, read_json(p, {})), until)
    empty = {'headline': None, 'picture': None}
    return {**empty, 'pending': True} if s is summaries.PENDING else s or empty


def _summary(d, j, r):
    g = j['goal']
    t = picture = s = None
    gp = analysis.best_gap(r)
    try:
        if r and g not in ('scf', 'bands', 'dos', 'gw', 'eos', 'relax', 'edges', 'berry'):
            s = result_sections.sections(j, r, d)
        if g in ('scf', 'bands', 'dos', 'gw') and gp:
            t = f'gap {gp["gap"]:.3f} eV'
            if gp.get('metal'):
                alone = advisor.character(S.from_dict(j['structure']))[0] == 'molecule'
                t = 'highest level partly filled' if alone else 'metal'
        elif g == 'eos' and r.get('eos', {}).get('B_GPa'):
            at = S.from_dict(j['structure'])  # quote the lattice constant of the usual (conventional) cell
            a = S.conventional(at).cell.lengths()[0] * (r['eos']['V0'] / at.get_volume()) ** (1 / 3)
            t = f'a {a:.4f} A'
            if not S.empty_axes(at):
                t += f', B {r["eos"]["B_GPa"]:.0f} GPa'
        elif g == 'relax' and r.get('relax', {}).get('frames'):
            x = analysis.relaxation(r['relax'])
            if x['usual']:
                t = ', '.join(f'{n} {v:.3f}' for n, v in x['usual']) + f' A, {x["size"]} {x["volume"]:+.1f} %'
            elif x['moved'] is not None:
                t = f'atoms moved by {x["moved"]:.3f} A' if x['moved'] > 5e-4 else 'already at rest'
            else:
                t = f'{len(r["relax"]["frames"])} steps'
            if r.get('converged') is False:
                t += ', not finished'
        elif g == 'barrier' and r.get('barrier'):
            t = barrier.headline(r)
        elif g == 'dynamics' and r.get('md'):
            t = dynamics.headline(r)
        elif g == own_hamiltonians.GOAL:
            t = own_hamiltonians.headline(r)
        elif r.get('own'):
            t = own_calculations.headline(r)
        elif g == 'topology' and r.get('topology'):
            x = s['extra'].get('topology')
            t = x and f'{x["name"].lower()}, Z2 {x["nu"]}'
        elif g == 'migdal' and r.get('migdal'):
            x = s['extra'].get('migdal')
            t = x and migdal.headline(x)
        elif g == 'transport' and r.get('transport'):
            x = s['extra'].get('transport')
            t = x and transport.headline(x)
        elif g == 'stability' and r.get('stability'):
            t = s['extra'].get('stability') and stability.headline(s['extra']['stability'])
        elif g == 'facets' and r.get('faces'):
            t = s['extra'].get('facets') and facets.headline(s['extra']['facets'])
        elif g == 'heat' and r.get('heat'):
            t = s['extra'].get('heat') and heat.headline(s['extra']['heat'])
        elif g == 'conduct' and r.get('conduct'):
            t = s['extra'].get('conduct') and conduct.headline(s['extra']['conduct'])
        elif g == 'stm' and r.get('pictures'):
            t = s['extra'].get('stm') and stm.headline(s['extra']['stm'])
        elif g == 'adsorb' and r.get('adsorb'):
            t = s['extra'].get('adsorb') and adsorption.headline(s['extra']['adsorb'])
        elif g == 'magnetic' and r.get('magnetic'):
            x = s['extra'].get('magnetic')
            t = x and magnetic_order.headline(x)
        elif g == 'tc' and r.get('coupling'):
            x = s['extra']['coupling']
            t = f'coupling {x["lam"]:.2f}, Tc {superconductivity.kelvin(x["best"])} K'
        elif g == 'plasmon' and r:
            x = s['extra'].get('plasmon')
            t = x and plasmons.headline(x)
        elif g == 'edges' and r:
            t = edges.headline(r)
        elif g == 'berry' and r:
            t = berry.headline(r)
        elif g == 'ribbon' and r.get('ribbon'):
            x = s['extra'].get('ribbon')
            t = x and ribbons.headline(x)
        elif g == 'dots' and r.get('dots'):
            x = s['extra'].get('dots')
            t = x and dot_levels.headline(x)
        elif g == 'tddft' and r:
            x = s['extra']
            pair = next(iter(x.get('excitons') or []), None)
            if pair and pair['binding'] > 0:
                t = f'lowest exciton {pair["E"]:.2f} eV, bound by {pair["binding"]:.2f} eV'
            elif x.get('molecule', {}).get('kernels'):
                q = x['molecule']['kernels'][x['molecule']['main']]
                e = next((v['E'] for v in q['peaks'] if v['f'] > 0.01), None)
                t = f'first bright line {e:.2f} eV' if e else None
            elif x.get('optics'):
                q = next(iter(x['optics']['dirs'].values()))
                t = f'loss peak {q["plasmon_eV"]:.1f} eV'
                if not (r.get('gap') or {}).get('metal'):
                    t = f'dielectric constant {q["eps_inf"]:.3g}, ' + t
            elif r.get('loss_line'):
                q = r['loss_line'][0]
                t = f'loss peak {q["w"][int(np.argmax(q["elf"]))]:.1f} eV at {q["q_invA"]:g} 1/A'
        elif (
            g
            in (
                'interface',
                'slab',
                'elastic',
                'phonons',
                'defect',
                'optics',
                'converge',
                'dfpt',
                'wannier',
            )
            and r
        ):
            want = {
                'interface': 'Valence band offset',
                'slab': 'Ionisation potential',
                'elastic': 'Bulk modulus',
                'phonons': 'Highest frequency',
                'optics': 'Highest loss peak'
                if (r.get('gap') or {}).get('metal')
                else 'Dielectric constant (electronic)',
                'dfpt': 'Static dielectric constant',
                'wannier': 'Average spread',
            }.get(g)
            for q in s['sections']:
                for i in q['items']:
                    if (
                        (
                            i['label'] in (want, g == 'elastic' and 'Area modulus')
                            or (g == 'defect' and i['label'].startswith('Level'))
                            or (g == 'slab' and i['label'] == 'Work function')
                        )
                        and t is None
                        and isinstance(i['value'], (int, float))
                    ):
                        t = f'{i["label"].lower()} {i["value"]:.3g} {i["unit"]}'.rstrip()
            if t is None and not (s['extra'].get('elastic') or {'stable': True})['stable']:
                t = 'not stable: a strain lowers the energy'
            if g == 'converge' and s['extra'].get('recommend', {}).get('ecut'):
                v = s['extra']['recommend']['ecut']
                t = f'cutoff {v["value"]:g} eV' + ('' if v['converged'] else ' or more')
    except Exception as e:  # noqa: BLE001
        t = None
        print(f'{j["id"]}: no headline, {e!r}', file=sys.stderr)
    try:
        picture = pictures.run(j, r, s['extra'] if s else {})
    except Exception as e:  # noqa: BLE001
        picture = None
        print(f'{j["id"]}: no picture, {e!r}', file=sys.stderr)
    return {'headline': t, 'picture': picture}


# ---------------------------------------------------------------- time and memory estimate
VALENCE = data('valence')  # electrons per atom in the GPAW datasets
VALENCE_PSEUDO = data('valence_pseudo')  # the same in the files of PseudoDojo, for the other programs
COST = read_json(os.path.join(ROOT, 'data', 'cost.json'), {})
# Time per k-point and step: a * bands * waves * log2(waves) + b * bands^2 * waves (both ns) + c (s); see speed/calibrate.py.
STEP = {'a': 80.0, 'b': 15.0, 'c': 0.015, 'steps': 10}
START = {'gpaw': 4.0, 'qe': 1.5, 'abinit': 1.5, 'builtin': 1.0}  # loading the program and the datasets, s
KERNEL = 0.055  # see kernel_response(): silicon with four van der Waals functionals


def electrons(at, engine='gpaw'):
    """Electrons per cell that a program computes."""
    table = VALENCE if engine == 'gpaw' else VALENCE_PSEUDO
    return sum(table.get(e, VALENCE.get(e, 10)) for e in at.get_chemical_symbols())


def momenta(at, p):
    """How many k-points a run treats. Quantum ESPRESSO uses no symmetry with functionals of the kinetic energy (engines/qe.py)."""
    if len(at) >= 500 or (p.get('engine') == 'qe' and M.kinetic(p)):
        return max(1, math.ceil(np.prod(p['kpts']) / 2))
    return T.ibz(at, p['kpts'])


def size(at, p):
    """Plane waves per k-point, bands, irreducible k-points of a plane-wave run."""
    npw = at.get_volume() * (float(p['ecut']) / 3.80998212) ** 1.5 / (6 * math.pi**2)
    ne = electrons(at, p.get('engine', 'gpaw'))
    return (
        npw,
        max(4, int(ne / 2 * 1.2) + 4),
        momenta(at, p),
        ne,
    )


def step_time(engine, npw, nb):
    """Seconds one k-point takes in one step of the electron cycle on one core."""
    c = {**STEP, **COST.get(engine if engine in COST else 'gpaw', {})}
    return (c['a'] * nb * npw * math.log2(max(npw, 2)) + c['b'] * nb * nb * npw) * 1e-9 + c['c']


def response_time(npw, nv, nb, nk, ecut, response_ecut, nw, nq=1):
    """Seconds for the density response chi_0(q, w): sum over pairs of bands, then the transform to real frequencies."""
    ng = npw * (response_ecut / ecut) ** 1.5
    pairs = nk * nv * max(1, nb - nv)
    return (
        nq * (pairs * (100 * npw * math.log2(max(npw, 2)) + 2.0 * ng * ng) + 1.2 * nw * nw * ng * ng) * 1e-9
    )


def gw_size(at, p):
    """Plane waves in the screened interaction of a GW run; it uses as many bands."""
    from .engines import gpaw_gw

    cut = gpaw_gw.plan(p, at.get_volume())[0]
    return at.get_volume() * (cut / 3.80998212) ** 1.5 / (6 * math.pi**2)


def migdal_time(at, p, npw, nv, nk):
    """Seconds for the Migdal effect after the ground state: the bands on the full grid, every pair of k-points, the screening at every energy."""
    from .engines import gpaw_migdal

    bands, n, bins = gpaw_migdal.sizes(p, at.get_volume(), 2 * nv, len(at))
    K = int(np.prod(p['kpts']))
    pairs = nk * K * nv * max(1, bands - nv)
    wave = npw * math.log2(max(npw, 2))
    t = 2100 * K * bands * wave
    t += pairs * (35 * wave + 8 * n**2) + nk * bins * (3 * n**3 + 2.5 * n**2 * bins)
    return t * 1e-9


def kernel_response(p, npw):
    """Seconds in which ph.x follows the van der Waals kernel for one displacement. It does not depend on k-points or bands."""
    return KERNEL * npw if str(M.functional_of(p).get('qe') or '').startswith('vdw') else 0


def gw_time(at, p, npw, nv, nk):
    """Seconds for GW after the ground state: all bands, the screened interaction at every momentum, and the self-energy of the chosen
    states, which sums over all k-points and bands. The constants (ns) come from runs on Si and GaAs."""
    o, ng, K = p.get('options') or {}, gw_size(at, p), int(np.prod(p['kpts']))
    pair = 35 * npw * math.log2(max(npw, 2))
    states = int(o.get('nv') or 4) + int(o.get('nc') or 4)
    points = min(nk, 3) if o.get('points') == 'edges' else nk
    cutoffs = 2 if o.get('extrapolate', True) else 1
    t = 3 * nk * npw**3  # diagonalisation
    t += nk * K / 4 * nv * ng * (pair + 2 * ng**2)  # response, with symmetry
    t += points * K * states * ng * (pair + 10 * cutoffs * ng**2)  # self-energy
    return t * 1e-9 * (10 if o.get('frequencies') == 'full' else 1)


def strained(at):
    """The crystal in every strain that its elastic constants need, one direction each."""
    from .engines import gpaw

    out = []
    for way in gpaw.patterns(at, gpaw._cubic(S.to_dict(at)) and gpaw._axes_cubic(at)):
        a, b = S.VOIGT[way]
        e = np.eye(3)
        e[a, b] += 0.01
        x = at.copy()
        x.set_cell(at.cell[:] @ (e + e.T) / 2, scale_atoms=True)
        out.append(x)
    return out


def builtin_time(at, p, goal, npw, nk, ne, extra=None):
    """Seconds of the built-in engine on one core. The constants of the ground state come from 21 crystals and molecules with 1 to 128 atoms, two of
    them with spin-orbit coupling; those of the bands from Si, GaAs, NaCl, MgO, Al, Cu, GaN and PbTe. extra: of the job."""
    o, soc = p.get('options') or {}, bool(p.get('soc'))
    if soc and goal == 'bands':  # one run gives the bands without the coupling as well
        plain = builtin_time(at, {**p, 'soc': False, 'options': {**o, 'film': None}}, goal, npw, nk, ne)
    real = S.inversion_centre(at) is not None and not soc  # real states: half the arithmetic
    filled, spare = (ne, 16) if soc else (math.ceil(ne / 2), 8)
    if soc:  # states of two components
        npw = 2 * npw
    hybrid = bool(M.functional_of(p).get('hybrid'))

    def wave(size, filled, centre=False, zero=True):
        """Seconds for one plane wave of one state in one step. Without an inversion centre the states are real as well where 2k is a whole number."""
        alone = zero and max(size) <= 2 and not soc and not hybrid
        return 1.0e-6 + 3.5e-9 * filled if centre or alone else 1.5e-6 + 8e-9 * filled

    metal = ne % 2 or float(p.get('smearing') or 0) > 0.05

    def bands(filled):  # that a cycle computes
        return max(filled + 2, 1.2 * filled) if metal else filled + 2

    steps = 6 if soc else 8
    density = 1.5e-5 * npw  # seconds of a step for the potential and the mixing
    scf = steps * (nk * bands(filled) * npw * wave(p['kpts'], filled, real) + density)
    if M.kinetic(p):
        scf *= 2  # the product with the potential of the kinetic energy takes six more transforms
    if hybrid:
        points = 19 * npw / (2 if soc else 1)  # of the grid for the products of two states
        product = (90e-9 if soc else 55e-9) * points  # one product of two states, there and back
        sums = math.prod(p['kpts']) * filled
        # A cycle has five rounds with new exchange and a cycle of the electrons in each. Then some empty states meet all filled ones
        scf = 5 * scf + 5 * product * T.ibz_pairs(at, p['kpts']) * filled**2 + 4 * product * sums
    # part of the time for a cycle that starts from the one before, and for one that several before it have prepared
    near, prepared = 0.7, 0.5
    if goal == 'relax':
        return scf * (1 + prepared * min(40, 5 + 0.5 * len(at)))
    if goal == 'elastic':  # every strain up and down, and some steps of the atoms in each; from Si and MgO
        moves = 0.7 * (1 + 2 * prepared) if len(at) > 1 else 0.7
        return sum(2 * moves * scf / nk * T.ibz(x, p['kpts']) for x in strained(at))

    def without_symmetry(cell, count=1, zero=True):
        """A larger crystal, repeated so often, in which atoms have moved: `count` such arrangements. No symmetry is left but that of k and -k, and the
        states grow with the cell. zero: whether the momenta include zero."""
        size = [math.ceil(a / b - 1e-9) for a, b in zip(p['kpts'], cell)]
        n, k, points = math.prod(cell), math.prod(size), S.distinct(size, zero)
        one = steps * (
            points * (bands(n * filled) - 2) * (n * npw) * wave(size, n * filled, zero=zero) + n * density
        )
        one *= 2 if M.kinetic(p) else 1
        if hybrid:
            one = 5 * one + 5 * n * product * (k**2 + 3) / 4 * (n * filled) ** 2
        return one * (1 + near * (count - 1))

    if goal == 'phonons':
        cell = [int(v) for v in o.get('supercell') or [2, 2, 2]]
        return without_symmetry(cell, displaced(at, cell))
    if goal == 'heat':
        from .engines import gpaw_heat

        x = gpaw_heat.plan(p, S.to_dict(at), o)
        rest = 1 + prepared * (8 if x['shape'] else 4 if x['inner'] else 0)
        pushed = without_symmetry(x['supercell'], displaced(at, x['supercell']))
        return near * rest * scf * (len(heat.SIZES) + len(x['shaken'])) + len(x['shaken']) * pushed
    if goal == 'conduct':
        from .engines import gpaw_conduct

        x = gpaw_conduct.plan(p, S.to_dict(at), o)
        rest = scf * (1 + prepared * 6) if x['inner'] else 0
        pushed = without_symmetry(x['supercell'], displaced(at, x['supercell']))
        return rest + pushed + without_symmetry(x['shaken'], x['snapshots'], x['zero'])
    if goal == 'barrier':
        from .engines import gpaw_barrier

        job = {'params': p, 'structure': S.to_dict(at), 'extra': extra}
        between, aside, swing, learn = gpaw_barrier.defaults(job)
        alone = (
            S.distinct(p['kpts'], True) / nk
        )  # momenta without symmetry; on the way there may be a mirror plane or an axis
        # on the way and with a pushed atom there is no inversion centre
        slower = wave(p['kpts'], filled) / wave(p['kpts'], filled, real)
        grid, last = gpaw_barrier.dense_grid(job), 0
        if o.get('dense') != 'never' and grid != list(p['kpts']) and p.get('smearing', 0) >= 0.05:  # a metal
            last = scf / nk * (T.ibz(at, grid) + slower * math.prod(grid) / (2 if aside else 6))
        # the ends, the way between them, and the pushes that show how the atom swings
        ends, way, pushes = (2 * 3, 12, 1.6 * 2) if learn else (2 * 9, 25 * between, 14)
        way *= alone if aside else alone**0.5
        return scf * (2 + prepared * (ends + slower * (way + (pushes * alone if swing else 0)))) + last
    if goal == 'dynamics':
        from .engines import gpaw_dynamics

        x = gpaw_dynamics.settings(p, S.to_dict(at))
        many = 1000 * (x['picoseconds'] + x['settle']) / x['step']
        zero = S.zero_needed(at, x['repeat'], gpaw_dynamics.grid(p, x['repeat']))
        one = without_symmetry(x['repeat'], zero=zero)
        model = 0.0004 * len(at) * math.prod(x['repeat']) * many if x['learn'] else 0
        # the forces are learned after 20 to 60 calls
        return one * (1 + prepared * (40 if x['learn'] else many)) + model
    if goal in ('eos', 'converge'):
        return scf * (0.8 * int(o.get('npoints') or 7) if goal == 'eos' else 11)
    if goal == 'optics':  # every empty band up to the highest energy
        volume, top = at.get_volume(), float(o.get('omegamax') or 60)
        spare = ((12 + top) / 3.80998212) ** 1.5 - (12 / 3.80998212) ** 1.5
        spare = max(4, (2 if soc else 1) * volume * spare / (6 * math.pi**2))
        if o.get('nbands'):
            spare = max(4, (2 if soc else 1) * int(o['nbands']) - filled)
    # the states that make the reduced basis
    exact = 0.5 + npw * (filled + spare) * (7.5e-5 if real else 20e-5 if soc else 12e-5)
    if hybrid:  # the exchange in that basis: first the products of all states from a few points, then the sums over the filled ones
        exact += 3 + points * (3e-5 * (filled + spare) + 2.5e-6 * sums) * (1.5 if soc else 1)
    if goal == 'optics':  # from Si, GaAs with and without the coupling, GaN, MgO, BN, MoS2, Al and Cu
        each = 0.009 + (6e-10 if real else 1.35e-9) * (6.7 * (filled + spare)) ** 3

        def mesh(spacing):
            return (
                np.ceil(np.linalg.norm(at.cell.reciprocal(), axis=1) * 2 * np.pi / spacing)
                .astype(int)
                .tolist()
            )

        t = scf + 20 + 1.4 * exact + (2 if metal else 1) * each * T.ibz(at, mesh(0.05 if metal else 0.07))
        if o.get('momenta'):  # from every momentum to every other; from Si, AlAs, GaAs, BN, Al and Cu
            pairs = 2 * T.ibz_pairs(at, mesh(float(o.get('between') or (0.18 if metal else 0.26))))
            waves = volume * float(o.get('reach') or 8) ** 3 / (6 * math.pi**2)
            each = 9.2e-11 * (filled + 1.5 * metal) * (spare + metal) * npw * waves
            t += (2.8e-3 + each) * pairs
        return t
    # one momentum in this basis, which has about nine functions for each band, or eleven
    small = 0.001 + 1e-9 * ((11.5 if soc else 9.3) * (filled + spare)) ** 3 * (2 if hybrid and not soc else 1)
    mesh = np.ceil(2 * np.pi * np.linalg.norm(np.linalg.inv(at.cell[:]).T, axis=1) / 0.06).astype(int)
    t = scf + exact + small * (T.ibz(at, mesh.tolist()) + 250)
    if goal == 'bands' and o.get('film'):
        t += 6 * (0.8 * scf + exact) + 41 * 80 * 2 * small
    return t + (plain if soc and goal == 'bands' else 0)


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


def functional_cost(p):
    """How much longer one step of the electron cycle takes than with PBE."""
    f = M.functional_of(p)
    slower = (
        4 if f['id'] == 'TB09' and p['engine'] == 'gpaw' else 1
    )  # the older code inside GPAW, and more steps
    if (
        f.get('hybrid') and p['engine'] == 'qe'
    ):  # every k-point with every momentum of the exchange; the table is for 4 x 4 x 4
        slower = max(0.05, np.prod((p.get('options') or {}).get('nq') or p['kpts']) / 64)
    return float(f.get('cost') or 1) * slower


def displaced(at, supercell):
    """How many crystals with one displaced atom give all vibrations; symmetry spares the others. Up to six for each atom."""
    try:
        import phonopy
        from phonopy.structure.atoms import PhonopyAtoms
    except ImportError:
        return min(6 * len(at), 2 * len(at) + 4)
    cell = PhonopyAtoms(symbols=list(at.symbols), cell=at.cell[:], scaled_positions=at.get_scaled_positions())
    ph = phonopy.Phonopy(cell, np.diag(supercell), primitive_matrix='P', log_level=0)
    ph.generate_displacements(distance=0.01)
    return len(ph.displacements)


def workload(job, at, npw, nb, nk, ne):
    """Seconds on one core, split into what the goal needs. The unit is one self-consistent run of the cell."""
    p, g, o = job['params'], job['goal'], job['params'].get('options') or {}
    en, na = p['engine'], len(at)
    if en == 'builtin':
        return builtin_time(at, p, g, npw, nk, ne, job.get('extra'))
    steps = {**STEP, **COST.get(en if en in COST else 'gpaw', {})}['steps']
    spin, cost = 2 if p.get('spin') else 1, functional_cost(p)

    def solve(k, n=npw, b=nb, m=steps):
        return cost * spin * k * m * step_time(en, n, b)

    def states(k, n=npw, b=nb, m=steps):
        """States in a potential that no longer changes. Only hybrids still pay for their functional."""
        return solve(k, n, b, m) / (1 if M.functional_of(p).get('hybrid') else cost)

    scf = solve(nk)
    nv = max(1, ne // 2)
    if g == 'relax':
        from .engines import gpaw

        first = 0
        if (
            p.get('relax_cell') and en == 'gpaw'
        ):  # the stress at this cutoff and at a much higher one, see gpaw.CELL
            first = scf + solve(nk, npw * 3.3)
        if en == 'gpaw' and gpaw.learns(job):
            return first + scf * (1 + min(12, 3 + na * 0.1) * 0.6)
        steps = min(20, 6 + 0.1 * na) if en in ('gpaw', 'builtin') else min(30, 5 + 0.5 * na)
        return first + scf * (1 + 0.6 * steps)
    if g == 'bands':
        return scf + states(int(o.get('npoints') or 120), b=nb + 8) + 5 * states(nk)
    if g == 'dos':
        full = states(nk, b=nb + M.empty_bands(job['structure'], float(o.get('emax') or 10)))
        return (scf if en == 'gpaw' else 0.3 * scf) + full
    if g == 'converge':
        return scf * 9
    if g == 'eos':
        return scf * 7
    if g == 'elastic':
        return scf * (2 * 6 if at.cell.angles().round(1).tolist().count(90.0) < 3 and na > 2 else 8)
    if g == 'phonons':
        moved = displaced(at, o.get('supercell') or [2, 2, 2])
        cell = [int(v) for v in o.get('supercell') or [2, 2, 2]]
        k = math.prod(math.ceil(a / b) for a, b in zip(p['kpts'], cell))
        n = math.prod(cell)
        return moved * solve(max(1, k // 4), n * npw, n * nb)
    if g == 'heat':
        from .engines import gpaw_heat

        x = gpaw_heat.plan(p, job['structure'], o)
        n = math.prod(x['supercell'])
        k = math.prod(math.ceil(a / b) for a, b in zip(p['kpts'], x['supercell']))
        moves = 1 + 0.6 * (8 if x['shape'] else 4 if x['inner'] else 0)
        each = displaced(at, x['supercell']) * solve(max(1, k // 4), n * npw, n * nb)
        return scf * moves * (len(heat.SIZES) + len(x['shaken'])) + len(x['shaken']) * each
    if g == 'conduct':
        from .engines import gpaw_conduct

        x = gpaw_conduct.plan(p, job['structure'], o)
        rest = scf * (1 + 0.6 * 6) if x['inner'] else 0
        n, m = math.prod(x['supercell']), math.prod(x['shaken'])
        k = math.prod(math.ceil(a / b) for a, b in zip(p['kpts'], x['supercell']))
        pushed = displaced(at, x['supercell']) * solve(max(1, k // 4), n * npw, n * nb)
        return rest + pushed + x['snapshots'] * solve(x['points'], m * npw, m * nb)
    if g == 'slab':
        return scf * 2
    if g == 'interface':
        return scf * 1.4
    if g == 'stm':
        x = stm.plan(job['structure'], p)
        moves = 1 + 0.6 * 10 if o.get('relax', True) else 1
        m, b, q, _ = size(S.from_dict(x['slab']), dict(p, kpts=x['dense']))
        return moves * scf + states(q, m, b + x['empty'])
    if g == 'adsorb':
        # the guest pulls the first layers along, which takes more steps than a clean surface needs
        places, moves = len(job['extra']['adsorb']['places']), 0.6 if o.get('relax', True) else 0
        return scf * (places * (1 + 15 * moves) + 1 + 6 * moves)
    if g == 'ribbon':
        three = bool(o.get('edge_moments')) and not p.get('spin')
        one = scf * (2 if three else 1)  # both spins
        moves = 12 * 0.6 if o.get('relax', True) else 0  # each step starts from the density of the last one
        line = states(int(o.get('npoints') or 61), b=nb + 10, m=8) * (2 if three else 1)
        return 1.2 * scf + moves * one + (2 * one + scf if three else one) + line
    if g == 'dots':
        ends = 2 if M.functional_of(p).get('hybrid') else 60  # momenta to find the ends of the bands
        from .engines import gpaw_dots

        way, info = gpaw_dots.plan(job), job['extra']['info']
        crystal = S.from_dict(job['extra']['crystal'])
        kc = gpaw_dots.crystal_grid(crystal, p)
        n, b, k, _ = size(crystal, dict(p, kpts=kc))
        # atomic orbitals: the grid of the density, then the matrices of all orbitals, 13 for an atom with p electrons and 5 for hydrogen
        orbitals = sum(5 if z == 1 else 13 for z in at.numbers)
        cheap = cost * spin * nk * (0.016 * at.get_volume() + 2.5e-8 * orbitals**3)
        moves = 0.6 * min(12, 3 + 0.1 * na) if way['relax'] else 0
        levels = cheap if way['levels'] == 'orbitals' else 1.2 * scf
        line = int(o.get('npoints') or 30) if info['film'] != 'single' else 0
        if way['levels'] == 'orbitals':
            line *= 5e-8 * orbitals**3 * spin
        else:
            line = states(line, b=nb + way['empty'], m=8)
        move = cheap if way['relax'] == 'orbitals' else scf
        turns = len(S.rotations(crystal))
        around = 14 * min(
            26 / min(2, turns), 4 + 50 / turns
        )  # directions that differ, on seven spheres around both edges
        steps = 0
        if way[
            'far'
        ]:  # at 468 momenta: the waves on a grid for 11/Angstrom, every filled level times every empty one
            points = at.get_volume() * (11 / math.pi) ** 3
            low, high = min(ne / 2, 2 * na), way['far']
            # with spin-orbit coupling every level is a mixture of all of them
            pairs = (low + high) ** 2 if p.get('soc') else spin * low * high
            steps = 468 * 8 * points * pairs / 3e10
        return (
            solve(k, n, b) + states(ends + around, n, b + 4, m=8) + (1 + moves) * move + levels + line + steps
        )
    if g == 'defect':
        states = len((job.get('extra') or {}).get('charges') or [0, 1])
        return scf * 1.8 * (1 + states * (4 if o.get('relax') else 1))
    if g == 'optics':
        many = 6 * na + 20
        k = int(np.prod(p['kpts']))
        return scf + states(nk, b=many, m=8) + response_time(npw, nv, many, k / 4, p['ecut'], 10, 450)
    if g in ('tddft', 'plasmon') and en == 'gpaw':
        mol = advisor.character(at)[0] == 'molecule'
        top = float(o.get('empty_energy') or (25 if mol else 60))
        many = nv + at.get_volume() * (top / 3.80998212) ** 1.5 / (6 * math.pi**2)
        k = int(np.prod(p['kpts']))
        nq = nk if o.get('momenta') else 1
        if g == 'plasmon':
            from .engines import gpaw_plasmon

            nq = 1 + sum(n // 2 for _, _, n in gpaw_plasmon.plan(p, job['structure'], o))
        cut = float(o.get('ecut_resp') or 60)
        t = scf + states(nk, b=many, m=6 if many < 0.2 * npw else 3)
        t += response_time(npw, nv, many, k / 3, p['ecut'], cut, 400, nq)
        if 'BSE' in (o.get('kernels') or []):
            v, c = int(o.get('bse_valence') or 4), int(o.get('bse_conduction') or 4)
            # every k-point attracts every other one (measured on LiF and GaN), then the matrix is diagonalised
            t += 3.7e-5 * k**2 * (v**2 + c**2) * at.get_volume() + 3e-9 * (k * v * c) ** 3
        return t
    if g == 'tddft':
        runs = len(o.get('q_list') or [1, 2, 3]) * len(o.get('kernels') or ['ALDA'])
        return scf + runs * solve(8 * nk, m=int(o.get('lanczos') or 600) / 30)
    if g == 'dfpt':
        nq = T.ibz(at, o.get('qgrid') or [2, 2, 2])
        return scf + nq * min(3 * na, 6) * (solve(3 * nk, m=8) + kernel_response(p, npw))
    if g == 'tc':
        from .engines import qe_coupling

        fine, q = qe_coupling.plan(p)[1:]
        return (
            scf
            + solve(T.ibz(at, fine))
            + T.ibz(at, q) * min(3 * na, 9) * (solve(4 * nk, m=8) + kernel_response(p, npw))
        )
    if g in M.WANNIER:
        return scf + states(int(np.prod(p['kpts'])), b=2 * nb, m=8) * 1.5
    if g == 'gw':
        return scf + gw_time(at, p, npw, nv, nk) + states(int(o.get('npoints') or 120), b=nb + 8)
    if g == 'migdal':
        return scf + migdal_time(at, p, npw, nv, nk)
    if g == 'transport':
        from .engines import gpaw_transport

        return scf + gpaw_transport.seconds(at, p, npw, nk)
    if g == 'barrier':
        from .engines import gpaw_barrier

        between, aside, swing, learn = gpaw_barrier.defaults(job)
        again = 0.6 * scf  # each step starts from the density of the last one
        points = int(np.prod(p['kpts']))
        alone = max(1, points // 2) / nk  # k-points without symmetry
        grid, last = gpaw_barrier.dense_grid(job), 0
        if o.get('dense') != 'never' and grid != list(p['kpts']) and p.get('smearing', 0) >= 0.05:
            # a metal: bands on a denser grid at the start (all symmetries) and on the pass (few), which take a third of the steps of a whole run
            last = 2 * scf + states(T.ibz(at, grid) + int(np.prod(grid)) // (2 if aside else 6), m=steps / 3)
        if learn:  # some three questions at each end, a dozen along the way, one for each swing
            path = (1 + 11 * 0.6) * scf * (alone if aside else 1)
            return 2 * scf + 2 * 2 * again + path + (2 * 1.6 * scf * alone if swing else 0) + last
        return (
            2 * scf
            + 2 * 8 * again
            + between * 25 * again * (alone if aside else 1)
            + (14 * again * alone if swing else 0)
            + last
        )
    if g == 'dynamics':
        from .engines import gpaw_dynamics

        x = gpaw_dynamics.settings(p, job['structure'])
        n = int(np.prod(x['repeat']))
        steps_ = 1000 * (x['picoseconds'] + x['settle']) / x['step']
        k = gpaw_dynamics.grid(p, x['repeat'])
        one = solve(S.distinct(k, S.zero_needed(at, x['repeat'], k)), n * npw, n * nb)
        # the forces are learned after 20 to 60 calls; each starts from the density of the last one
        return one * (1 + 0.6 * (40 if x['learn'] else steps_)) + (
            0.0004 * n * na * steps_ if x['learn'] else 0
        )
    if g == 'magnetic':
        from .engines import gpaw_magnetic

        t = 0
        for crystal, k, L in gpaw_magnetic.cases(job['structure'], p):
            for x in L:
                # moments up and down count as different atoms: that is the symmetry that is left
                two = crystal.copy()
                two.numbers[np.array(x['spins']) < 0] += 1
                m, b, q, _ = size(two, dict(p, kpts=k))
                t += 1.5 * solve(q, m, b)
        return t
    if g == 'stability':
        t = 0
        for x in stability.phases(job['structure'], p, job.get('material_id'))[0]:
            ways = 2 if x.get('moments') else 1
            again = 6 if o.get('relax') else 2.5 if x['gas'] else 1  # while atoms move
            m, b, q, _ = size(S.from_dict(x['structure']), dict(p, kpts=x['kpts'], spin=ways == 2))
            t += 1 + again * ways / spin * solve(q, m, b)
        return t
    if g == 'facets':
        t = 0
        for x in facets.plan(job['structure'], p):
            for part, k in (('bulk', x['kbulk']), ('slab', x['kslab'])):
                m, b, q, _ = size(S.from_dict(x[part]), dict(p, kpts=k))
                moves = 1 + 0.6 * 8 if part == 'slab' and o.get('relax', True) else 1
                t += moves * solve(q, m, b)
        return t
    if g == 'topology':
        t = 1.5 * scf
        if S.inversion_centre(at) is None or o.get('route') in ('flow', 'both'):
            b = 2 * np.pi * np.linalg.norm(np.linalg.inv(at.cell[:]), axis=0)
            line = max(8, b.min() / float(o.get('spacing') or 0.15))
            t += (1 if S.vacuum_axis(at) is not None else 4) * 10 * states(line, b=nb + 20, m=1.2 * steps)
        return t
    if g.startswith('own_'):
        return scf * M.goal(g).get('runs', 1)
    return scf


def largest_cell(job, at):
    """(how often the crystal is repeated in the largest cell of a run, the number of momenta there)."""
    p, g, o = job['params'], job['goal'], job['params'].get('options') or {}
    by = [1, 1, 1]
    if g == 'phonons' and p['engine'] in ('gpaw', 'builtin'):  # Quantum ESPRESSO needs no larger cell
        by = o.get('supercell') or [2, 2, 2]
    elif g == 'heat':
        from .engines import gpaw_heat

        by = gpaw_heat.plan(p, job['structure'], o)['supercell']
    elif g == 'conduct':
        from .engines import gpaw_conduct

        x = gpaw_conduct.plan(p, job['structure'], o)
        by = max(x['supercell'], x['shaken'], key=math.prod)
    elif g == 'dynamics':
        from .engines import gpaw_dynamics

        by = gpaw_dynamics.settings(p, job['structure'])['repeat']
    by = [int(x) for x in by]
    if by == [1, 1, 1]:
        return by, momenta(at, p)
    grid = [max(1, math.ceil(k / x - 1e-9)) for k, x in zip(p['kpts'], by)]
    if g == 'phonons' and math.prod(by) * len(at) < 500:
        try:
            cell, moves = supercells.displaced(job['structure'], by, 0.02)
        except ImportError:
            pass
        else:
            return by, max(T.ibz(S.from_dict(supercells.moved(cell, x)), grid) for x in moves)
    # atoms that move freely leave no symmetry but that of k and -k
    return by, (math.prod(grid) + math.prod(1 if v % 2 else 2 for v in grid)) // 2


def memory(job, at, npw, nb, ne, cores):
    """Largest memory of a run (GB). npw, nb, ne: of the crystal, see size(). Where atoms move in a larger cell, that one counts."""
    p = job['params']
    by, nk = largest_cell(job, at)
    n = math.prod(by)
    npw, nb, ne = n * npw, n * nb, n * ne
    if p['engine'] != 'builtin':
        hybrid = M.functional_of(p).get('hybrid')
        return (nk * (2 if p.get('spin') else 1) * nb * npw * 16 * 2.5 / 1e9 + 0.35 * cores) * (
            3 if hybrid else 1
        )
    parts, filled = (2, ne) if p.get('soc') else (1, ne / 2)
    cycles = 1 if job['goal'] in ('scf', 'bands', 'dos', 'optics') else 8
    if job['goal'] == 'phonons':
        cycles = min(cycles, displaced(at, by))

    def need(nk, grid, centre):
        """The projectors of all momenta while there is room (see planewave.scf.kept), 8 for an atom and 18 where there are d electrons; the states of
        the last arrangement and, in single precision, those of up to eight arrangements; the vectors of every search that runs, or the matrix of a
        small crystal; the density and all that belongs to it. In GB. Real numbers take half: in a crystal with an inversion centre, and where all
        momenta are zero or at a face, there for all but the states."""
        single = 8e-9 * npw * nk
        projectors = single * n * sum(18 if z > 20 else 8 for z in at.numbers)
        projectors *= 3 if 3 * projectors < 1 else 1 if projectors < 1 else 0
        states = single * parts * 1.25 * filled
        states = 2 * states + min(1.5, cycles * states)
        processes = 0 if together(nk, cores, parts * npw * filled) else min(nk, cores)
        work = (
            max(1, processes)
            * parts
            * npw
            * (24 * parts * npw if parts * npw < 1500 else 100 * parts * filled)
            * 1e-9
        )
        if parts == 1 and centre:
            projectors, states, work = projectors / 2, states / 2, work / 2
        elif parts == 1 and all(a <= 2 for a in grid):
            projectors, work = projectors / 2, work / 2
        # the factor is from runs of Si, MgO, GaAs, Al, Al2O3 and benzene, with up to 128 atoms
        return 0.3 + 0.08 * processes + 1.5 * (projectors + states + work + 4e-6 * npw)

    if (
        job['goal'] == 'barrier'
    ):  # nothing is left of the symmetry when an atom is pushed on the way, and little on the denser grid
        from .engines import gpaw_barrier

        most, dense = need(S.distinct(p['kpts'], True), p['kpts'], False), gpaw_barrier.dense_grid(job)
        if (p.get('options') or {}).get('dense') == 'never' or p.get('smearing', 0) < 0.05:
            return most
        return max(most, need(math.prod(dense) / 6, dense, False))
    return need(nk, [a / b for a, b in zip(p['kpts'], by)], n == 1 and S.inversion_centre(at) is not None)


def estimate(job, cores=None):
    """Rough wall time (s) and memory (GB): good to a factor of about 3, see speed/calibrate.py."""
    if job['goal'] == own_hamiltonians.GOAL:
        return own_hamiltonians.estimate(job)
    if job.get('engine') == own_calculations.ENGINE:
        return own_calculations.estimate(job)
    at, p = S.from_dict(job['structure']), job['params']
    npw, nb, nk, ne = size(at, p)
    if p['engine'] == 'qe' and qe.real_waves(job):
        npw /= 2
    c = max(1, int(cores or job.get('cores') or 1))
    t = workload(job, at, npw, nb, nk, ne)
    if p.get('soc'):
        # Quantum ESPRESSO solves for states of two components, GPAW adds the coupling afterwards; builtin_time() knows about it
        t *= {'qe': COST.get('qe', {}).get('spinor', [8])[0], 'builtin': 1.0}.get(p['engine'], 1.3)
    if p.get('careful') and p['engine'] != 'builtin':
        t *= 1.5  # 1.1 to 2.3 times as many steps for Si, Al and Fe
    eff, lost = min(c, max(nk, 2)) if p['engine'] == 'gpaw' else c, 0.08
    if p['engine'] == 'builtin':
        by, momenta = largest_cell(job, at)
        # threads that share the work on one momentum after the other, or processes for all of them
        lost = 0.3 if together(momenta, c, math.prod(by) ** 2 * npw * ne / 2) else 0.14
    sec = START.get(p['engine'], 4.0) + t / (eff / (1 + lost * (eff - 1)))
    mem = memory(job, at, npw, nb, ne, c)
    if job['goal'] == 'relax' and p.get('relax_cell') and p['engine'] == 'gpaw':
        mem *= 3.3  # one calculation with a much higher cutoff
    if job['goal'] == 'gw':
        ng = gw_size(at, p)
        full = (p.get('options') or {}).get('frequencies') == 'full'
        mem += (nk * ng * npw * 16 + (150 if full else 6) * ng**2 * 16 * c) / 1e9
    return {
        'seconds': sec,
        'memory_GB': mem,
        'plane_waves': int(npw),
        'bands': int(nb),
        'k_points': int(nk),
        'electrons': int(ne),
        'low': sec / 3,
        'high': sec * 3,
    }
