"""Several runs at once: recipes, which ask one crystal a series of questions, and screens, which ask many crystals the same one."""

import re
import time

from . import advisor, config, estimates, library, runner, workflow
from . import methods as M
from . import structures as S
from .files import sentence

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
                'seconds': float(estimates.estimate(job, q.get('cores') or config.cores())['seconds']),
            }
        )
    return out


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
        # All of them before the first one starts: a recipe runs whole or not at all
        plan.append((s['id'], *workflow.ready(r)))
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
                'seconds': float(sum(estimates.estimate(j, cores)['seconds'] for j in jobs)),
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
            before = workflow.ready({**one, **r, 'step_label': f'{s["name"]}, relaxation'})
        r = {'name': f'{s["name"]}: {sentence(title)}', 'goal': q['goal'], 'params': s['params']}
        plan.append((before, workflow.ready({**one, **r, 'step_label': s['name']})))
    ids = []
    for before, (job, b) in plan:
        if before:
            ids.append(runner.create(*before))
            job.update(after=ids[-1], inherit=True)
        ids.append(runner.create(job, b))
    return grp, ids
