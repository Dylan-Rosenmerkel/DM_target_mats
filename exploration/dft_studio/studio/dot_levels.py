"""Quantum dots, reading a run: how far the size opened the gap, which states sit on the surface, what light does, and how much neighbours share.
dots.py builds them, engines/gpaw_dots.py is the script. Lengths in A, energies in eV."""

import numpy as np
from ase.units import _c, _e, _eps0, _hbar, _hplanck, _me

from . import structures as S

WAVES = 130  # atoms up to which the levels are calculated with plane waves
SAME = 0.02  # eV: levels nearer to each other than this count as one
WIDTH = 0.05  # eV: broadening of the spectrum
# oscillator strength of a transition: this x energy (eV) x |dipole / e|^2 (A^2), averaged over all directions
STRENGTH = 2 * _me * _e * 1e-20 / (3 * _hbar**2)
# integral of the absorption cross-section over the energy for an oscillator strength of 1, in A^2 eV
SECTION = _hplanck * _e / (4 * _me * _c * _eps0) * 1e20


def usual(atoms):
    """Plane waves where they take minutes, atomic orbitals for larger dots."""
    return 'waves' if atoms <= WAVES else 'orbitals'


def view(job, r):
    """Everything the page of a dot shows, or None before its levels are known. Energies of levels are measured from the highest filled one."""
    x, info = r.get('dots') or {}, (job.get('extra') or {}).get('info') or {}
    if not x.get('levels') or not info:
        return None
    keep = (
        'shape',
        'width',
        'core',
        'diameter',
        'closing',
        'left',
        'how',
        'unpaired',
        'film',
        'period',
        'cells',
        'space',
        'inner',
        'extent',
    )
    out = {k: info.get(k) for k in keep}
    # in a film the edges of the bands may lie between the momenta of the grid
    plain = min(
        (g for g in (r['gap'], r.get('gap_path')) if g), key=lambda g: 0.0 if g['metal'] else g['gap']
    )
    spins, gap = x['levels'], r.get('gap_soc') or plain
    crystal = x['crystal'].get('gap_soc') or x['crystal']['gap']
    out.update(
        metal=gap['metal'],
        gap=0.0 if gap['metal'] else gap['gap'],
        soc='gap_soc' in r,
        plain_gap=None if plain['metal'] else plain['gap'],
        crystal={'metal': crystal['metal'], 'gap': 0.0 if crystal['metal'] else crystal['gap']},
    )
    out['opening'] = out['gap'] - out['crystal']['gap']
    tops = [s['e'][s['filled'] - s['first'] - 1] for s in spins if s['filled'] > s['first']]
    if not tops:
        return None
    top = max(tops)
    out['levels'] = [_levels(s, top) for s in spins]
    if x.get('levels_soc'):
        s = x['levels_soc']
        e = np.array(s['e'])
        out['split'] = {
            'e': np.round(e - e[s['filled'] - s['first'] - 1], 4).tolist(),
            'filled': s['filled'] - s['first'],
        }
    out['traps'] = _traps(out['levels'], info)
    out['shift'] = _shift(x, crystal, gap)
    if r.get('positions'):
        out['bond'] = _bonds(job, r, info)
    if x.get('dipoles'):
        out['light'] = _light(spins, x['dipoles'])
    if x.get('bands'):
        out['bands'] = _bands(x['bands'], info)
    return out


def _levels(s, top):
    e = np.array(s['e']) - top
    return {'e': np.round(e, 4).tolist(), 'filled': s['filled'] - s['first'], 'zones': s['zones']}


def _traps(levels, info):
    """The states next to the gap that live on the surface: {filled, empty: share of the outer atoms}, and what an evenly spread state would have.

    Outer: atoms with cut bonds and those that close them."""
    zones = np.bincount(info['zones'], minlength=3) / len(info['zones'])
    out = {'even': float(1 - zones[0])}
    for name, step in (('filled', -1), ('empty', 0)):
        s = [x for x in levels if 0 <= x['filled'] + step < len(x['e'])]
        if s:
            best = (max if name == 'filled' else min)(s, key=lambda x: x['e'][x['filled'] + step])
            out[name] = float(1 - best['zones'][best['filled'] + step][0])
    return out


def _shift(x, crystal, gap):
    """How far the edges of the bands of the crystal moved in the dot: {filled: down (eV), empty: up}. The two calculations are lined up through the
    electrostatic potential at the atoms well inside. None for metals and where the two have no element in common."""
    there, own = x['crystal']['potential'], x.get('potential') or {}
    same = sorted(set(own) & set(there))
    if not same or crystal['metal'] or gap['metal']:
        return None
    move = float(np.mean([own[e] - there[e] for e in same]))
    return {'filled': crystal['vbm'] + move - gap['vbm'], 'empty': gap['cbm'] - crystal['cbm'] - move}


def _bonds(job, r, info):
    """Mean length of the bonds between atoms of the dot against the same bonds in the crystal, as a fraction (0.01: one per cent longer)."""
    now = S.from_dict(job['structure'])
    i, j, D = S.neighbours(now)
    inner = (i < info['inner']) & (j < info['inner'])
    if not inner.any():
        return None
    i, j, D = i[inner], j[inner], D[inner]
    move = np.array(r['positions']) - now.positions
    before, after = np.linalg.norm(D, axis=1), np.linalg.norm(D + move[j] - move[i], axis=1)
    return float(after.mean() / before.mean() - 1)


def _light(spins, dipoles):
    """Absorption by independent electrons, averaged over the directions of the light: cross-section of one dot (A^2) against energy, the first step that
    is possible at all and the first that light drives."""
    steps = []
    for s, d in zip(spins, dipoles):
        n, e = s['filled'] - s['first'], np.array(s['e'])
        jump = e[n:][None, :] - e[:n][:, None]
        f = STRENGTH * jump * np.array(d['square']).reshape(jump.shape) * (2 if len(spins) == 1 else 1)
        steps.append(np.c_[jump.ravel(), f.ravel()])
    steps = np.concatenate(steps)
    steps = steps[np.argsort(steps[:, 0])]
    # beyond the energy that a deeper level or a higher empty one would add to, the spectrum is incomplete
    reach = min(
        min(s['e'][-1] - s['e'][s['filled'] - s['first'] - 1], s['e'][s['filled'] - s['first']] - s['e'][0])
        for s in spins
    )
    first = float(steps[0, 0])
    w = np.linspace(max(0.0, first - 0.4), max(reach, first + 0.2), 500)
    shape = np.exp(-(((w[:, None] - steps[:, 0]) / WIDTH) ** 2) / 2) / (WIDTH * np.sqrt(2 * np.pi))
    group = [float(steps[abs(steps[:, 0] - x) < SAME, 1].sum()) for x in steps[:, 0]]
    # a line counts from a twentieth of the strongest one in the picture on
    least = max(0.01, 0.05 * max((g for x, g in zip(steps[:, 0], group) if x <= reach), default=0.0))
    strong = [x for x, g in zip(steps[:, 0], group) if g > least]
    return {
        'w': np.round(w, 4).tolist(),
        'section': np.round(SECTION * shape @ steps[:, 1], 6).tolist(),
        'first': first,
        'first_strength': group[0],
        'bright': float(strong[0]) if strong else None,
        'reach': float(reach),
    }


def _bands(b, info):
    """Bands of a film from the highest filled state on. width: how far the highest filled and the lowest empty band spread (eV). coupling: the energy t with
    which an electron hops to a neighbour, if one level of each dot made the band: the width is 8 t in a square film, 9 t in a hexagonal one and 12 t in a
    simple cubic solid."""
    e = np.array(b['e'])
    n = [f - b['first'] for f in b['filled']]
    filled = [e[s, :, m - 1] for s, m in enumerate(n) if m > 0]
    empty = [e[s, :, m] for s, m in enumerate(n) if m < e.shape[2]]
    top = max(float(v.max()) for v in filled)
    sides = {'hexagonal': 9, 'solid': 12}.get(info['film'], 8)
    best = {'filled': max(filled, key=np.max), 'empty': min(empty, key=np.min)}
    width = {k: float(np.ptp(v)) for k, v in best.items()}
    return {
        'x': b['x'],
        'ticks': b['ticks'],
        'e': np.round(e - top, 5).tolist(),
        'filled': n,
        'width': width,
        'coupling': {k: v / sides for k, v in width.items()},
    }


# ---------------------------------------------------------------- what the page says
NAMES = {
    'sphere': 'round',
    'cube': 'cube-shaped',
    'octahedron': 'octahedral',
    'truncated': 'truncated octahedral',
    'dodecahedron': 'dodecahedral',
    'tetrahedron': 'tetrahedral',
    'tetrahedron2': 'tetrahedral',
    'block': 'block-shaped',
    'hexagon': 'hexagonal',
    'hexagon2': 'hexagonal',
    'triangle': 'triangular',
    'triangle2': 'triangular',
    'faces': 'faceted',
}


def title(x):
    """'Quantum dot' or 'Square film of dots'."""
    films = {'square': 'Square film', 'hexagonal': 'Hexagonal film', 'solid': 'Cubic solid'}
    return f'{films[x["film"]]} of dots' if x['film'] in films else 'Quantum dot'


def sections(job, r, extra):
    from .analysis import item

    if job['goal'] != 'dots':
        return []
    x = extra['dots'] = view(job, r)
    if not x:
        extra.pop('dots')
        return []
    c, film = x['crystal'], x['film'] != 'single'
    if x['metal']:
        I = [item('Gap', 'none', '', 'Filled and empty levels touch')]
    else:
        said = (
            'The crystal has none with the same settings'
            if c['metal']
            else f'The crystal has {c["gap"]:.2f} eV with the same settings'
        )
        I = [item('Gap', x['gap'], 'eV', said + (', both with spin-orbit coupling' if x['soc'] else ''))]
        if x['soc'] and x['plain_gap'] is not None:
            I.append(item('Without spin-orbit coupling', x['plain_gap'], 'eV', ''))
        if not c['metal']:
            I.append(item('Opened by the size', x['opening'], 'eV', ''))
    if x['shift']:
        I.append(
            item(
                'Empty levels pushed up',
                x['shift']['empty'],
                'eV',
                f'The filled ones down by {x["shift"]["filled"]:.2f} eV. Lined up with the crystal through the potential at the atoms inside, good to about 0.1 eV',
            )
        )
    if not x['metal'] and x.get('light'):
        q = x['light']
        dark = q['bright'] is None or q['bright'] > q['first'] + SAME
        I.append(
            item(
                'Light is absorbed from',
                q['bright'],
                'eV',
                f'The step across the gap itself, {q["first"]:.2f} eV, takes up almost no light'
                if dark
                else 'Already the step across the gap takes up light',
            )
            if q['bright'] is not None
            else item('Light', 'dark', '', f'No step up to {q["reach"]:.1f} eV takes up light')
        )
    if film and x.get('bands'):
        b = x['bands']
        I.append(
            item(
                'Width of the lowest empty band',
                1000 * b['width']['empty'],
                'meV',
                f'Highest filled band: {1000 * b["width"]["filled"]:.3g} meV. Dots that do not feel each other have flat bands',
            )
        )
        I.append(
            item(
                'Coupling to a neighbour',
                1000 * b['coupling']['empty'],
                'meV',
                f'For an electron; {1000 * b["coupling"]["filled"]:.3g} meV for a hole. From the width of the band, as if a single level of each dot made it',
            )
        )
    size = [
        item(
            'Width of the dot',
            round(x['diameter'] or x['width'], 1),
            'A',
            f'{x["core"]} without the atoms that close its surface',
        )
    ]
    if x['period']:
        size.append(item('Distance between dots', x['period'], 'A', 'From centre to centre'))
    if x.get('bond') is not None:
        size.append(
            item(
                'Bonds inside',
                round(100 * x['bond'], 1),
                '%',
                'Longer (+) or shorter than in the crystal it was cut from, on average',
            )
        )
    return [
        {'id': 'dots', 'title': title(x), 'items': I},
        {'id': 'dot_size', 'title': 'Size and shape', 'items': size, 'folded': True},
    ]


def headline(x):
    """The answer in a few words, for lists."""
    if x['metal']:
        return 'no gap'
    out = f'gap {x["gap"]:.2f} eV'
    if not x['crystal']['metal']:
        out += f', {x["opening"]:+.2f} eV against the crystal'
    if x.get('bands'):
        out += f', bands {1000 * max(x["bands"]["width"].values()):.2g} meV wide'
    return out


def trust(job, r, extra, add):
    x = extra.get('dots')
    if not x:
        return
    o = (job.get('params') or {}).get('options') or {}
    from .engines import gpaw_dots

    way = gpaw_dots.plan(job)
    if x['left']:
        add(
            'warn',
            'The electrons do not add up',
            f'The atoms at the surface leave {abs(x["left"])} electron{"s" if abs(x["left"]) > 1 else ""} too {"many" if x["left"] > 0 else "few"} for closed shells. Expect levels in the gap that the size has nothing to do with.',
        )
    if x['how'] == 'open':
        add(
            'info', 'Open surface', 'Nothing closes the cut bonds. Their states lie in the gap or next to it.'
        )
    if (n := (job['extra']['info']).get('unpaired')) and not (job.get('params') or {}).get('spin'):
        add(
            'warn',
            'Electrons without a partner',
            f'{n} of them cannot pair up in each dot, but the run treats both spin directions alike. Repeat it with "Magnetic (spin-polarised)" switched on.',
        )
    for name, text in (('filled', 'highest filled'), ('empty', 'lowest empty')) if not x['metal'] else ():
        share = x['traps'].get(name)
        if share is not None and share > max(0.8, 1.15 * x['traps']['even']):
            add(
                'info',
                f'The {text} level sits on the surface',
                f'{100 * share:.0f} % of it lies on the outer atoms, where an even spread would have {100 * x["traps"]["even"]:.0f} %. Such a trap follows the way the surface is closed more than the size.',
            )
    if way['levels'] == 'orbitals':
        add(
            'info',
            'Levels from atomic orbitals',
            'In silicon dots of about 30 atoms they put the gap 0.2 eV too high, in smaller ones more. Choose plane waves for final numbers.',
        )
    if o.get('relax', True) is False:
        add(
            'warn',
            'Atoms at their old places',
            'The dot was not relaxed. The bonds at its surface have the length of a guess.',
        )
    elif way['relax'] == 'orbitals' and way['levels'] == 'waves' and r.get('forces'):
        left = float(np.linalg.norm(r['forces'], axis=1).max())
        if left > 0.05:
            add(
                'info',
                'Relaxed with atomic orbitals',
                f'With the plane waves of the levels, forces up to {left:.2f} eV/Å remain. In Si₁₀H₁₆, with 0.17 eV/Å left, the gap was 0.02 eV off. Relax with plane waves where the bonds themselves matter.',
            )
    if not x['metal']:
        add(
            'info',
            'What light sees is lower',
            'An electron and the hole it leaves attract each other, strongly so in a dot. The first line of absorption lies below the gap by that energy, which this run does not contain.',
        )


def tables(row, T, extra):
    x = extra.get('dots')
    if not x:
        return
    for s, v in enumerate(x['levels']):
        T['dot_levels' + (('_up', '_down')[s] if len(x['levels']) == 2 else '')] = '\n'.join(
            ['energy_eV,filled,inside,surface,closing']
            + [row(e, int(n < v['filled']), *z) for n, (e, z) in enumerate(zip(v['e'], v['zones']))]
        )
    if x.get('light'):
        T['dot_absorption'] = '\n'.join(
            ['energy_eV,cross_section_A2']
            + [row(a, b) for a, b in zip(x['light']['w'], x['light']['section'])]
        )
    if x.get('bands'):
        b = x['bands']
        for s, e in enumerate(b['e']):
            T['film_bands' + (('_up', '_down')[s] if len(b['e']) == 2 else '')] = '\n'.join(
                [row('k_per_A', *(f'band{n + 1}' for n in range(len(e[0]))))]
                + [row(k, *v) for k, v in zip(b['x'], e)]
            )
