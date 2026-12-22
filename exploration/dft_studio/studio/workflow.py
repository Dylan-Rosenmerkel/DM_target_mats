"""Builds jobs from what the interface asks for: single goals, surfaces, junctions, defects, recipes of several steps, and property sheets."""

import json
import math
import os
import re
import time

import numpy as np

from . import ROOT, advisor, config, library, runner
from . import methods as M
from . import structures as S
from . import tools as T
from .engines import ENGINES
from .files import data, read_json, write_json

HEADLINE = {}


# ---------------------------------------------------------------- builders that need more than one structure
def surface(at, hkl, thickness=12.0, vacuum=14.0, passivate=False, dk=0.25):
    s = S.slab(at, hkl, thickness, vacuum, passivate)
    u = S.oriented(at, hkl, tilted=True)
    k = advisor.kgrid(u.cell[:], dk)
    g = {k_: v for k_, v in s.info.items() if isinstance(v, (int, float))}
    return (
        s,
        {
            'bulk_reference': S.to_dict(u),
            'period': float(s.info['period']),
            'kpts_bulk': k,
            'hkl': [int(x) for x in hkl],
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
    kb = advisor.kgrid(ra.cell[:], dk)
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
            'kpts_bulk': [k[0], k[1], max(kb[2], 1)],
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
    """Repeat counts that make all three edges at least about `length` A."""
    return [max(1, int(round(length / x + 0.2))) for x in at.cell.lengths()]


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
                'kpts': advisor.kgrid(u.cell[:], 0.2),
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
def prepare(q):
    """Request {name, goal, structure, params, extra, cores, ...} -> (job, build). Raises ValueError with a readable text on errors."""
    at = S.from_dict(q['structure'])
    p = dict(q['params'])
    g = q['goal']
    eng = p.get('engine', 'gpaw')
    if eng not in ENGINES:
        raise ValueError(f'unknown engine {eng}')
    prob = advisor.validate(at, p, g) if not q.get('expert') else []
    if any(x['level'] == 'error' for x in prob):
        raise ValueError(' '.join(x['text'] for x in prob if x['level'] == 'error'))
    if g == 'elastic':
        p['_cubic'] = bool(at_cubic(at))
    f = at.get_chemical_formula('metal', empirical=True)
    job = {
        'name': (q.get('name') or f'{f} {g}')[:100],
        'goal': g,
        'engine': eng,
        'params': p,
        'structure': S.to_dict(at),
        'extra': q.get('extra') or {},
        'formula': f,
        'cores': int(q.get('cores') or config.cores()),
        'nk_ibz': T.ibz(at, p['kpts']) if len(at) < 500 else 1,
        'molecule': advisor.character(at)[0] == 'molecule',
    }
    for k in ('group', 'group_name', 'after', 'inherit', 'material_id', 'gap_exp', 'step_label'):
        if q.get(k) is not None:
            job[k] = q[k]
    return job, ENGINES[eng].build(job)


def at_cubic(at):
    from .engines import gpaw

    try:
        return gpaw._cubic(S.to_dict(at)) and gpaw._axes_cubic(at)
    except Exception:  # noqa: BLE001
        return False


def launch(q, start=True, files=None):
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
    return runner.create(job, b, start)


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
    s = relaxed(a, r)
    j['structure'] = s
    j['inherit'] = False
    j['structure_from'] = dep
    b = ENGINES[j['engine']].build(j)
    for f, t in b['files'].items():
        with open(os.path.join(d, f), 'w') as h:
            h.write(t)
    j.update(steps=b['steps'], meta=b.get('meta', {}))
    with open(os.path.join(d, 'structure.cif'), 'w') as h:
        h.write(S.write(S.from_dict(s), 'cif'))
    write_json(os.path.join(d, 'job.json'), j)


def relaxed(job, r):
    """Last geometry of a relaxation as a structure record (symmetry restored to 0.01 A so that later runs stay cheap)."""
    f = r['relax']['frames'][-1]
    sy = [a[0] for a in job['structure']['atoms']]
    return {'cell': f['cell'], 'atoms': [[e, *map(float, x)] for e, x in zip(sy, f['pos'])]}


# ---------------------------------------------------------------- recipes
RECIPES = [
    {
        'id': 'all',
        'name': 'Characterise everything',
        'what': 'Relaxes the crystal, then computes bands and masses, a better gap, density of states, light absorption, vibrations and stiffness. One property sheet at the end.',
        'steps': ['relax', 'bands', 'gap', 'dos', 'optics', 'phonons', 'elastic'],
    },
    {
        'id': 'electronic',
        'name': 'Electronic structure',
        'what': 'Bands with effective masses, the density of states, and the gap with a functional made for gaps.',
        'steps': ['bands', 'gap', 'dos'],
    },
    {
        'id': 'target',
        'name': 'Dark-matter target',
        'what': 'What an event-rate estimate needs: gap, bands, loss function and phonons. Feeds the Rate Lab.',
        'steps': ['bands', 'gap', 'optics', 'phonons'],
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
        'steps': ['scf:PBE', 'scf:r2SCAN', 'scf:TB09', 'scf:GLLB-SC', 'scf:HSE06'],
    },
]


def recipe(rid, q):
    """Plan of a recipe: [{label, goal, params, reasons}] for structure q['structure'] with quality q['quality'] and options."""
    R = next(r for r in RECIPES if r['id'] == rid)
    at = S.from_dict(q['structure'])
    out = []
    kind = advisor.character(at)[0]
    ql = q.get('quality', 'standard')
    gap = q.get('gap')
    for s in R['steps']:
        g, f = (s.split(':') + [None])[:2]
        f = 'TB09' if g == 'gap' else f
        g = 'scf' if g == 'gap' else g
        skip = None
        if kind == 'molecule' and g in ('phonons', 'elastic', 'eos', 'dos', 'bands'):
            skip = 'Not meaningful for a single molecule.'
        a = advisor.advise(at, g, ql, gap, computed=True)
        p = a['params']
        if f:
            p['functional'] = f
            p['U'] = {}
            if f == 'TB09' and kind == 'molecule':
                p['functional'] = 'PBE'  # TB09 has no meaning with empty space around the molecule
        if a['functionals'].get(p['functional'], {}).get('fit') == 'no':
            skip = a['functionals'][p['functional']]['why']
        if gap is not None and gap < 1e-3 and s in ('gap', 'optics', 'scf:TB09', 'scf:GLLB-SC', 'scf:HSE06'):
            skip = 'For a metal this step adds little.' if s != 'optics' else None
        out.append(
            {
                'id': s,
                'label': M.get(M.GOALS, g)['name']
                + (f' ({p["functional"]})' if s == 'gap' or ':' in s else ''),
                'goal': g,
                'params': p,
                'reasons': a['reasons'],
                'skip': skip,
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
    ids, first = [], None
    for s in P:
        r = {
            'name': f'{q.get("name", "")} {s["label"].lower()}'.strip(),
            'goal': s['goal'],
            'structure': q['structure'],
            'params': dict(s['params'], **(q.get('override') or {})),
            'group': grp,
            'group_name': f'{q.get("name", "")}: {R["name"]}',
            'cores': q.get('cores'),
            'material_id': q.get('material_id'),
            'gap_exp': q.get('gap_exp'),
            'step_label': s['label'],
            'expert': True,
        }
        if first:
            r.update(after=first, inherit=True)
        ids.append(launch(r))
        if s['id'] == 'relax':
            first = ids[-1]
    return grp, ids


# ---------------------------------------------------------------- reading finished work
def results(jid):
    """Everything the results page needs: job, state, progress, numbers, sections, checks."""
    from . import analysis, track

    d = runner.folder(jid)
    j = read_json(os.path.join(d, 'job.json'))
    if j is None:
        raise ValueError(f'no job {jid}')
    st = runner.state(d)
    r = read_json(os.path.join(d, 'results.json'), {}) or {}
    out = {'job': j, 'state': st, 'progress': track.progress(d, j, st), 'results': r}
    try:
        a = analysis.sections(j, r, d) if r else {'sections': [], 'extra': {}}
        out.update(a)
        if r:
            out['trust'] = analysis.trust(j, r, st, a['extra'])
            out['tables'] = sorted(analysis.tables(j, r, a['extra']))
    except Exception as e:  # noqa: BLE001  (partial results of a running job may be incomplete)
        out.update(sections=[], extra={}, analysis_error=f'{type(e).__name__}: {e}')
    out['files'] = files(d)
    out['has_grids'] = os.path.exists(os.path.join(d, 'grids.json'))
    return out


def files(d):
    out = []
    for r, ds, fs in os.walk(d):
        ds[:] = [x for x in ds if x not in ('tmp',)]
        out += [
            {'name': os.path.relpath(os.path.join(r, f), d), 'size': os.path.getsize(os.path.join(r, f))}
            for f in fs
            if not f.endswith('.tmp')
        ]
    return sorted(out, key=lambda x: x['name'])[:400]


def sheet(group):
    """One property sheet for all finished jobs of a recipe: sections in reading order, each tagged with its run and settings."""
    J = [j for j in listing() if j.get('group') == group]
    out = {
        'group': group,
        'name': J[0].get('group_name', group) if J else group,
        'jobs': J,
        'sections': [],
        'warnings': [],
    }
    for j in sorted(J, key=lambda x: x['created']):
        r = results(j['id'])
        for s in r.get('sections') or []:
            out['sections'].append(
                dict(
                    s,
                    job=j['id'],
                    by=f'{r["job"]["params"]["functional"]}, {r["job"]["params"]["ecut"]:g} eV, {"x".join(map(str, r["job"]["params"]["kpts"]))} k',
                    step=j.get('step_label') or j['goal'],
                )
            )
        out['warnings'] += [
            dict(t, job=j['id'], step=j.get('step_label') or j['goal'])
            for t in r.get('trust') or []
            if t['level'] in ('warn', 'bad')
        ]
    return out


def listing():
    """Short record of every job, newest first."""
    from . import track

    out = []
    if not os.path.isdir(config.JOBS):
        return out
    for i in os.listdir(config.JOBS):
        d = os.path.join(config.JOBS, i)
        j = read_json(os.path.join(d, 'job.json'))
        if not j:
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
            )
        }
        o.update(
            status=s['status'],
            error=(s.get('error') or {}).get('title'),
            started=s.get('started'),
            finished=s.get('finished'),
            functional=j['params']['functional'],
            cores=j.get('cores'),
        )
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
            o['headline'] = headline(d, j)
        out.append(o)
    return sorted(out, key=lambda x: -(x['created'] or 0))


def headline(d, j):
    """One number that sums the run up."""
    p = os.path.join(d, 'results.json')
    try:
        k = (p, os.path.getmtime(p))
    except OSError:
        return None
    if k not in HEADLINE:
        from . import analysis

        r = read_json(p, {})
        g = j['goal']
        t = None
        gp = r.get('gap_path') or r.get('gap')
        try:
            if g in ('scf', 'bands', 'dos') and gp:
                t = 'metal' if gp.get('metal') else f'gap {gp["gap"]:.3f} eV'
            elif g == 'eos' and r.get('eos', {}).get('B_GPa'):
                at = S.from_dict(
                    j['structure']
                )  # quote the lattice constant of the usual (conventional) cell
                a = S.conventional(at).cell.lengths()[0] * (r['eos']['V0'] / at.get_volume()) ** (1 / 3)
                t = f'a {a:.4f} A, B {r["eos"]["B_GPa"]:.0f} GPa'
            elif g == 'relax' and r.get('relax', {}).get('frames'):
                t = f'{len(r["relax"]["frames"])} steps, force {r["relax"]["frames"][-1].get("fmax", 0):.3f} eV/A'
            elif g == 'tddft' and r:
                x = analysis.sections(j, r, d)['extra']
                if x.get('molecule', {}).get('kernels'):
                    q = x['molecule']['kernels'][x['molecule']['main']]
                    e = next((v['E'] for v in q['peaks'] if v['f'] > 0.01), None)
                    t = f'first bright line {e:.2f} eV' if e else None
                elif x.get('optics'):
                    q = next(iter(x['optics']['dirs'].values()))
                    t = f'dielectric constant {q["eps_inf"]:.3g}, loss peak {q["plasmon_eV"]:.1f} eV'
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
                s = analysis.sections(j, r, d)
                want = {
                    'interface': 'Valence band offset',
                    'slab': 'Ionisation potential',
                    'elastic': 'Bulk modulus',
                    'phonons': 'Highest frequency',
                    'optics': 'Dielectric constant (electronic)',
                    'dfpt': 'Static dielectric constant',
                    'wannier': 'Average spread',
                }.get(g)
                for q in s['sections']:
                    for i in q['items']:
                        if (
                            (
                                i['label'] == want
                                or (g == 'defect' and i['label'].startswith('Level'))
                                or (g == 'slab' and i['label'] == 'Work function')
                            )
                            and t is None
                            and isinstance(i['value'], (int, float))
                        ):
                            t = f'{i["label"].lower()} {i["value"]:.3g} {i["unit"]}'
                if g == 'converge' and s['extra'].get('recommend', {}).get('ecut'):
                    v = s['extra']['recommend']['ecut']
                    t = f'cutoff {v["value"]:g} eV' + ('' if v['converged'] else ' or more')
        except Exception:  # noqa: BLE001
            t = None
        HEADLINE[k] = t
    return HEADLINE[k]


# ---------------------------------------------------------------- time and memory estimate
VALENCE = data('valence')  # electrons per atom in the GPAW datasets
COST = read_json(os.path.join(ROOT, 'data', 'cost.json'), {'a': 1.0, 'b': 1.0, 'overhead': 4.0})


def electrons(at):
    """Valence electrons per cell."""
    return sum(VALENCE.get(e, 10) for e in at.get_chemical_symbols())


def size(at, p):
    """Plane waves per k-point, bands, irreducible k-points of a plane-wave run."""
    npw = at.get_volume() * (float(p['ecut']) / 3.80998212) ** 1.5 / (6 * math.pi**2)
    ne = electrons(at)
    return (
        npw,
        max(4, int(ne / 2 * 1.2) + 4),
        T.ibz(at, p['kpts']) if len(at) < 500 else max(1, int(np.prod(p['kpts'])) // 2),
        ne,
    )


def estimate(job, cores=None):
    """Rough wall time (s) and memory (GB). Calibrated on this repository's test runs (speed/calibration.json); good to a factor of about 3."""
    at, p, g = S.from_dict(job['structure']), job['params'], job['goal']
    F = M.functional(p['functional'])
    npw, nb, nk, ne = size(at, p)
    c = max(1, int(cores or job.get('cores') or 1))
    o = p.get('options') or {}

    def it(n, b, k):
        return k * (COST['a'] * b * n * math.log2(max(n, 2)) + COST['b'] * b * b * n) * 1e-9

    spin = 2 if p.get('spin') else 1
    one = 15 * spin * it(npw, nb, nk) * float(F.get('cost') or 1)
    na = len(at)

    def k1(n):
        return it(npw, nb + 12, n) * spin * 10

    t = {
        'scf': one * (1.5 if p.get('soc') else 1),
        'relax': one * min(40, 6 + na * 0.5) * 0.6,
        'bands': one + k1(int(o.get('npoints', 120))) * (3 if p.get('soc') else 1) + k1(26) * 2,
        'dos': one * 1.1,
        'converge': one * 9,
        'eos': one * 7,
        'elastic': one * (14 if not p.get('_cubic') else 5) * 2,
        'optics': one + it(npw, 6 * na + 20, 8 * nk) * 60,
        'phonons': one * 8 * 1.6 * min(6, max(2, na)) * 4,
        'slab': one * 1.3,
        'interface': one * 1.4,
        'defect': one * 1.5 * (1 + len((job.get('extra') or {}).get('charges') or [0, 1])),
    }.get(g, one)
    eff = c / (1 + 0.08 * (c - 1))
    mem = (nk * spin * nb * npw * 16 * 2.5 / 1e9 + 0.35 * c) * (3 if F.get('hybrid') else 1)
    return {
        'seconds': COST['overhead'] + t / eff,
        'memory_GB': mem,
        'plane_waves': int(npw),
        'bands': int(nb),
        'k_points': int(nk),
        'electrons': int(ne),
        'low': (COST['overhead'] + t / eff) / 3,
        'high': (COST['overhead'] + t / eff) * 3,
    }
