"""Results of the GW and topology runs: what the numbers mean, the checks a referee would make, and the tables to download.

analysis.py calls sections(), trust() and tables(). Energies in eV; k-points in fractions of the reciprocal vectors."""

import numpy as np

from . import structures as S
from .analysis import best_gap
from .items import item

# ---------------------------------------------------------------- topological class
NAMES = {
    'strong': (
        'Strong topological insulator',
        'Every surface carries conducting states that no clean surface treatment can remove.',
    ),
    'weak': (
        'Weak topological insulator',
        'Behaves like a stack of two-dimensional topological insulators: most side faces conduct, the faces parallel to the layers do not.',
    ),
    'order': (
        'Topological through its symmetry (Z4 = 2)',
        'The Z2 invariants vanish but the parities are still not those of separate atoms. Expect conducting hinges, or surface states protected by a mirror or a screw axis.',
    ),
    'odd': (
        'Not an insulator between these bands',
        'Z4 is odd while the strong index is even: filled and empty bands must cross somewhere.',
    ),
    'qsh': (
        'Topological insulator (2D)',
        'Every edge of the layer carries one pair of conducting channels with opposite spin (quantum spin Hall effect).',
    ),
    'none': (
        'Ordinary insulator',
        'The filled bands can be deformed into separate atoms. No protected surface states of this kind.',
    ),
}


def kind_of(nu, z4, layer):
    """Key of NAMES for a set of invariants. z4 is None without a centre of inversion."""
    if layer:
        return 'qsh' if nu[0] else 'none'
    if nu[0]:
        return 'strong'
    if any(nu[1:]):
        return 'weak'
    return {2: 'order', 1: 'odd', 3: 'odd'}.get(z4, 'none')


def write_nu(nu, layer):
    return str(nu[0]) if layer else f'{nu[0]};({"".join(map(str, nu[1:]))})'


def equivalent(at):
    """A test for two momenta (fractions of the reciprocal cell): does a symmetry of the crystal turn one into the other?"""
    ops = S.rotations(at)
    return lambda a, b: any(np.allclose((a @ R - b + 0.5) % 1, 0.5, atol=1e-4) for R in ops)


def _group(structure, points):
    """Momenta that a symmetry of the crystal turns into each other get the same number `kind`, and all get the usual letter (Gamma, X ...).

    The run itself does not use symmetries that contain a shift, so it lists some equal momenta apart (the four L points of diamond)."""
    at = S.from_dict(structure)
    special = at.cell.bandpath(npoints=0).special_points
    same = equivalent(at)
    out, first = [], []
    for p in points:
        k = np.array(p['k'], float)
        kind = next((i for i, q in enumerate(first) if same(q, k)), len(first))
        if kind == len(first):
            first.append(k)
        out.append(dict(p, kind=kind))
    letter = [next((n for n, q in special.items() if same(np.array(q, float), k)), '') for k in first]
    return out, [{'G': 'Γ'}.get(letter[p['kind']], letter[p['kind']]) for p in out]


def margin(t):
    """How far the crystal is from another class: the smallest energy by which a filled and an empty level of opposite parity would have to
    move towards each other, at a momentum (with its symmetry copies) where the exchange changes an invariant. {'eV', 'k', 'to'} or None.

    In diamond a level can be even at one copy and odd at another, because the symmetry between them moves the centre of inversion."""
    P, layer = t['points'], t['layer'] is not None
    best = None
    for kind in {p['kind'] for p in P}:
        same = [p for p in P if p['kind'] == kind]
        if same[0]['flip'] is None:
            continue
        sign = [(-1 if p['kind'] == kind else 1) * p['sign'] for p in P]
        nu = [int(np.prod(sign) < 0)]
        if not layer:
            nu += [
                int(np.prod([s for s, p in zip(sign, P) if abs(p['k'][i] - 0.5) < 1e-6]) < 0)
                for i in range(3)
            ]
        parity = [[x for _, x in p['levels']] for p in same]
        z4 = None if layer else (t['z4'] + sum(1 if x == parity[0] else -1 for x in parity)) % 4
        if nu == t['nu'] and (layer or z4 == t['z4']):
            continue
        if best is None or same[0]['flip'] < best['eV']:
            best = {'eV': same[0]['flip'], 'k': same[0]['k'], 'kind': kind, 'to': kind_of(nu, z4, layer)}
    return best


def topology(t, structure):
    """The class with its reasons, from the raw numbers of a topology run. None while the run has not got that far."""
    if 'nu' not in t:
        return None
    layer = t['layer'] is not None
    z4 = None if layer else t.get('z4')
    kind = kind_of(t['nu'], z4, layer)
    out = {
        'kind': kind,
        'name': NAMES[kind][0],
        'text': NAMES[kind][1],
        'nu': write_nu(t['nu'], layer),
        'layer': layer,
        'touching': t['direct_gap'] < 1e-3,
        'inversion': bool(t.get('points')),
    }
    if t.get('points'):
        P, out['names'] = _group(structure, t['points'])
        out['kinds'] = [p['kind'] for p in P]
        m = out['margin'] = margin({**t, 'points': P})
        if m:
            m['name'] = next(n for n, p in zip(out['names'], P) if p['kind'] == m['kind'])
            m['to'] = NAMES[m['to']][0]
        s = list(zip(t['strength'], t['nu_strength']))
        now = dict(s)[1]
        below = [x for x, n in s if x < 1 and n != now]
        above = [x for x, n in s if x > 1 and n != now]
        out['coupling'] = [max(below) if below else None, min(above) if above else None]
    return out


def _topology_sections(t, x):
    layer = x['layer']
    I = [
        item('Class', x['name'], '', x['text'], 'class'),
        item(
            'Z2 invariant' if layer else 'Z2 invariants',
            x['nu'],
            '',
            '1 is topological, 0 is not' if layer else 'Strong index first, then the three weak ones',
        ),
    ]
    if t.get('z4') is not None and not layer:
        I.append(
            item(
                'Z4 index',
                str(t['z4']),
                '',
                'Odd for a strong topological insulator; 2 for one that only symmetry protects',
            )
        )
    m = x.get('margin')
    if m:
        I.append(
            item(
                'Distance to another class',
                m['eV'],
                'eV',
                f'A filled and an empty level at {m["name"] or "k = " + _k(m["k"])} would have to move this much towards each other. Then: {m["to"][0].lower()}{m["to"][1:]}',
                'margin',
            )
        )
    I.append(
        item(
            'Smallest gap at one momentum',
            t['direct_gap'],
            'eV',
            f'At k = {_k(t["k_direct_gap"])}, on the grid, with spin-orbit coupling'
            + ('. Overall the bands overlap: a semimetal' if t['gap'] < -1e-3 and not x['touching'] else ''),
        )
    )
    if x.get('coupling'):
        lo, hi = x['coupling']
        if lo is not None:
            role = f'decisive: another class at {100 * lo:.0f} % of its strength'
        elif x['kind'] in ('strong', 'qsh'):
            role = 'opens the gap: without it, bands with these parities must cross'
        elif hi is not None:
            role = f'close: another class at {100 * hi:.0f} % of its strength'
        else:
            role = 'none: the same class from 0 to 150 % of its strength'
        I.append(
            item(
                'Role of spin-orbit coupling',
                role,
                '',
                'The strong index, recomputed with the coupling scaled',
            )
        )
    s = {'id': 'topology', 'title': 'Topological class', 'items': I}
    if t.get('points'):
        rows = []
        for kind in dict.fromkeys(x['kinds']):
            same = [p for p, k in zip(t['points'], x['kinds']) if k == kind]
            name, p = x['names'][x['kinds'].index(kind)], same[0]
            rows.append(
                [
                    f'{name} ({_k(p["k"])})' if name else _k(p['k']),
                    len(same),
                    ' or '.join(str(n) for n in sorted({q['odd'] // 2 for q in same})),
                    '+' if p['sign'] > 0 else '−',
                    round(p['gap'], 3),
                    None if p['flip'] is None else round(p['flip'], 3),
                ]
            )
        s['table'] = {
            'cols': [
                'Momentum',
                'Copies',
                'Filled pairs of odd parity',
                'Sign',
                'Gap here (eV)',
                'To exchange parities (eV)',
            ],
            'rows': rows,
        }
        s['note'] = 'The strong index is 1 when the product of all signs, copies included, is negative.'
    return s


def _k(k):
    from fractions import Fraction

    return ', '.join(str(Fraction(float(x)).limit_denominator(12)) for x in k)


def _topology_trust(t, x, p, add):
    if x['touching']:
        add(
            'warn',
            'Filled and empty states touch',
            f'At k = {_k(t["k_direct_gap"])}. The class given is the one the crystal takes when strain or a field opens this gap without changing the order of the other levels.',
        )
    if t.get('points'):
        q = min(a['pure'] for a in t['points'])
        add(
            'ok' if q > 0.98 else 'bad',
            'Parities are clean',
            f'Every filled state has parity +1 or -1 to {max(100 * (1 - q), 0.01):.1g} % or better.'
            if q > 0.98
            else f'One state has parity {q:.2f} in size instead of 1. The bands are not converged, or the centre of inversion is only approximate: relax the structure or tighten the settings.',
        )
        m = x.get('margin')
        if m:
            close = m['eV'] < 0.3
            add(
                'warn' if close else 'ok',
                'Does the class depend on the functional?',
                f'The nearest other class is {m["eV"]:.2f} eV away.'
                + (
                    ' Functionals differ by that much, so repeat with one made for band gaps before you believe it.'
                    if close
                    else ' That is more than functionals usually disagree about the order of levels.'
                ),
                {'label': 'Repeat with HSE06', 'params': {'functional': 'HSE06'}}
                if close and p['functional'] != 'HSE06'
                else None,
            )
    if t.get('planes'):
        room, near = min(a['room'] for a in t['planes']), min(a['overlap'] for a in t['planes'])
        add(
            'ok' if room > 0.12 else 'warn',
            'The Wannier centres are followed closely enough',
            f'The centre nearest to the reference line keeps {100 * room:.0f} % of the widest space away from it (50 % is the most possible).'
            + (
                ''
                if room > 0.12
                else ' That is too close to be sure of the count. Use a smaller step along the lines.'
            ),
        )
        far = max(a.get('move', 0) for a in t['planes'])
        if far > 0.5:
            add(
                'warn',
                'The Wannier centres jump',
                f'From one line of momenta to the next a centre moves by {100 * far:.0f} % of the widest space, so it is not certain which one it became. Use a smaller step along the lines.',
            )
        if near < 0.5 and not x['touching']:
            add(
                'warn',
                'States change fast along the lines',
                f'Neighbouring points overlap by only {near:.2f}. A small region where the bands are inverted can be missed. Use a smaller step along the lines.',
            )
        least = min(a['gap'] for a in t['planes'])
        if least < 5e-3 and not x['touching']:
            add(
                'warn',
                'The gap nearly closes on a plane',
                f'{1000 * least:.0f} meV. The invariant of a plane needs an open gap everywhere on it.',
            )
    if t.get('points') and t.get('nu_flow'):
        same = t['nu'] == t['nu_flow']
        add(
            'ok' if same else 'bad',
            'Two independent routes',
            'Parities and Wannier centres give the same invariants.'
            if same
            else f'Parities give {write_nu(t["nu"], x["layer"])}, Wannier centres {write_nu(t["nu_flow"], x["layer"])}. Do not trust either: use a smaller step along the lines and more k-points.',
        )
    add(
        'info',
        'What this test cannot see',
        'Surface states protected by a mirror alone (as in SnTe), magnetic classes, and crossings between bands away from the planes that were checked (Weyl points).'
        if not x['inversion']
        else 'States protected by a mirror alone (as in SnTe), and magnetic classes.'
        if x['layer']
        else 'Which symmetry protects the states when Z4 = 2, states protected by a mirror alone (as in SnTe), and magnetic classes.',
    )


# ---------------------------------------------------------------- GW
def gw(g):
    """GW energies next to their starting point: {'start', 'gap', 'points': [[E, shift, Z, filled, trusted]], 'levels': rows of the table}."""
    n, first = g['nocc'], g['bands'][0]
    m = n - first
    bad = {tuple(x) for x in g['bad']}
    P = g['points']
    top = [max(p[k][m - 1] for p in P) for k in ('dft', 'gw')]
    dots, rows = [], []
    for p in P:
        gamma = np.allclose(p['k'], 0, atol=1e-6)
        name = p['name'] or ('Γ' if gamma else '')
        for i, (a, b, z) in enumerate(zip(p['dft'], p['gw'], p['Z'])):
            trusted = (p['index'], first + i) not in bad
            dots.append([a - top[0], b - a, z, i < m, trusted])
            if name and m - 2 <= i < m + 2:
                rows.append(
                    [
                        f'{name} ({_k(p["k"])})',
                        f'{"filled" if i < m else "empty"} {m - i if i < m else i - m + 1}',
                        round(a - top[0], 3),
                        round(b - top[1], 3),
                        round(b - a, 3),
                        round(z, 2),
                    ]
                )
    return {
        'points': dots,
        'levels': rows,
        'edge_Z': [float(np.min([p['Z'][m - 1] for p in P])), float(np.min([p['Z'][m] for p in P]))],
    }


def _gw_sections(job, r, g, x):
    now, was = best_gap(r), r.get('gap_path_dft') or r['gap_dft']
    I = [
        item('Gap before', was['gap'], 'eV', f'{job["params"]["functional"]}, the starting point'),
        item(
            'Added by GW',
            now['gap'] - was['gap'],
            'eV',
            'Screened exchange and correlation instead of the averaged potential',
        ),
        item('Shift of the filled band edge', _edge(g, 0), 'eV', 'GW mostly pushes filled states down'),
        item('Shift of the empty band edge', _edge(g, 1), 'eV'),
        item(
            'Quasiparticle weight at the edges',
            ' / '.join(f'{z:.2f}' for z in x['edge_Z']),
            '',
            'Filled / empty. The share of a bare electron in the state: 0.7 to 0.9 in ordinary semiconductors',
        ),
    ]
    return {
        'id': 'gw',
        'title': 'What GW changed',
        'items': I,
        'table': {
            'cols': ['Momentum', 'State', 'Before (eV)', 'GW (eV)', 'Shift (eV)', 'Z'],
            'rows': x['levels'],
        },
        'note': 'Energies in the table count from the highest filled state, before and after. The shifts are absolute.',
    }


def _edge(g, side):
    """Shift of the highest filled (0) or lowest empty (1) state among the k-points that were computed."""
    m = g['nocc'] - g['bands'][0]
    pick = (
        max(g['points'], key=lambda p: p['gw'][m - 1])
        if side == 0
        else min(g['points'], key=lambda p: p['gw'][m])
    )
    return pick['gw'][m - 1 + side] - pick['dft'][m - 1 + side]


SMALL_GAP = 0.3  # eV; SrSn2As2, where this was studied (exploration/physics, section 5), has 0.1 eV


def _gw_trust(job, r, g, x, add):
    p = job['params']
    z = x['edge_Z']
    add(
        'ok' if min(z) > 0.55 else 'warn',
        'Quasiparticles are well defined',
        f'Weight at the band edges {z[0]:.2f} and {z[1]:.2f}.'
        + (
            ''
            if min(z) > 0.55
            else ' Below about 0.55 the one-shot correction, which expands around the starting energy, becomes unreliable.'
        ),
    )
    if g['bad']:
        add(
            'info',
            'Deep states left out',
            f'{len(g["bad"])} states, mostly far below the gap, have a self-energy with a pole nearby (a plasmon can be excited). They do not affect the gap.',
        )
    if g['extrapolated']:
        d = g['gap_change_extrapolation']
        add(
            'ok' if abs(d) < 0.1 else 'warn',
            'Cutoff of the screened interaction',
            f'{g["ecut"]:g} eV, extrapolated to infinity from three cutoffs; that moved the gap by {1000 * d:+.0f} meV.'
            + ('' if abs(d) < 0.1 else ' A large step: repeat with a higher cutoff.'),
            None
            if abs(d) < 0.1
            else {
                'label': f'Repeat with {1.5 * g["ecut"]:.0f} eV',
                'params': {'options': {**(p.get('options') or {}), 'ecut_gw': round(1.5 * g['ecut'])}},
            },
        )
    else:
        add(
            'warn',
            'Cutoff of the screened interaction',
            f'{g["ecut"]:g} eV, not extrapolated. The gap can still move by 0.1 eV or more.',
            {'label': 'Repeat at the standard level', 'params': {'quality': 'standard'}},
        )
    small = (r.get('gap_dft') or {}).get('gap')
    if small is not None and small < SMALL_GAP:
        add(
            'warn',
            'Small gap: compare two grids',
            f'The gap before the correction is only {small:.2f} eV. If the band edges are inverted, they change their character so close to their '
            'maximum that the k-points of a GW run jump over it. The result then drifts with the grid, and extrapolating the drift gives a wrong '
            'answer. Repeat with a denser grid before trusting the order of the bands.',
        )
    if not g['every_k']:
        add(
            'info',
            'Bands between the corrected points',
            'Only the band edges were corrected; the rest of the band structure uses one straight line in energy. Good to about 0.1 eV.',
        )
    a, b = r.get('gap_scalar') or {}, r.get('gap_path_scalar') or {}
    if a.get('gap') is not None and b.get('gap') is not None and a['gap'] < b['gap'] - 0.01:
        add(
            'warn',
            'The path misses the band edges',
            f'Without spin-orbit coupling the gap is {b["gap"]:.3f} eV along the path but {a["gap"]:.3f} eV on the grid.',
        )
    add(
        'info',
        'What one-shot GW leaves out',
        f'The orbitals and the screening stay those of {p["functional"]}, which tends to leave gaps a little too small. The attraction between electron and hole (optical gap) and the motion of the atoms (tens of meV) are not included.',
    )


# ---------------------------------------------------------------- called by analysis.py
def sections(job, r, extra):
    out = []
    g = r.get('gw')
    if g:
        extra['gw'] = gw(g)
        out.append(_gw_sections(job, r, g, extra['gw']))
    t = r.get('topology')
    x = t and topology(t, job['structure'])
    if x:
        extra['topology'] = x
        out.append(_topology_sections(t, x))
    return out


def trust(job, r, extra, add):
    if extra.get('gw'):
        _gw_trust(job, r, r['gw'], extra['gw'], add)
    if extra.get('topology'):
        _topology_trust(r['topology'], extra['topology'], job['params'], add)


def tables(r, row, T):
    g = r.get('gw')
    if g:
        T['quasiparticles'] = '\n'.join(
            ['k1,k2,k3,band,dft_eV,gw_eV,Z,exchange_eV,correlation_eV,vxc_eV']
            + [
                row(
                    *p['k'],
                    g['bands'][0] + i + 1,
                    *(p[k][i] for k in ('dft', 'gw', 'Z', 'exx', 'sigma', 'vxc')),
                )
                for p in g['points']
                for i in range(len(p['dft']))
            ]
        )
    t = r.get('topology') or {}
    if t.get('points'):
        T['parities'] = '\n'.join(
            ['k1,k2,k3,energy_from_highest_filled_eV,parity']
            + [row(*p['k'], *v) for p in t['points'] for v in p['levels']]
        )
    if t.get('planes'):
        T['wannier_centres'] = '\n'.join(
            ['plane_axis,plane_value,k_across,centre']
            + [
                row(a['axis'] + 1, a['value'], k, c)
                for a in t['planes']
                for k, x in zip(a['k'], a['centres'])
                for c in x
            ]
        )
