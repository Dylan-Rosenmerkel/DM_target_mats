"""Crystals for special questions: surfaces, junctions, defects, and the crystal at the end of a finished run."""

import json
import os

import numpy as np

from . import advisor, facets, grids, library, magnetic_order
from . import methods as M
from . import structures as S
from . import tools as T
from .engines import wannier
from .files import read_json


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
    # Hydrogen on one side alone makes the sides differ
    g['even'] = bool(s.info['even']) and passivate != 'below'
    return (
        s,
        {
            'bulk_reference': S.to_dict(grids.behind_surface(u, k, dk)[0]),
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
            'refA': S.to_dict(grids.behind_surface(ra, k, dk)[0]),
            'refB': S.to_dict(grids.behind_surface(rb, k, dk)[0]),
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
                'kpts': advisor.kgrid(u, grids.ELEMENT),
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


def placed(at, goal, engine):
    """The crystal with its atoms where the calculation needs them in the cell."""
    return wannier.around_origin(at) if goal in M.WANNIER and engine != 'builtin' else at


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
