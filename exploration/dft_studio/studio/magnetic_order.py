"""Results of the runs for magnetic order: which arrangement wins, what follows from the energies, and how far to trust it.

magnetism.py holds the physics; analysis.py calls sections(), trust() and tables() here. Energies in eV unless a name says otherwise."""

import numpy as np
from ase import Atoms

from . import magnetism as M
from . import structures as S
from .methods import functional_of

SMALL = 0.3  # Bohr magnetons: below this an atom counts as non-magnetic
SPIN_WAVE_POINTS = 300


def _atoms(run):
    return Atoms(
        [a[0] for a in run['atoms']],
        cell=run['cell'],
        scaled_positions=[a[1:4] for a in run['atoms']],
        pbc=True,
    )


def found(m):
    """The arrangement that came out lowest, in its smallest cell, as Atoms that carry its moments, or None."""
    x = summary(m)
    if not x or x['kind'] == 'none':
        return None
    run = m['runs'][x['runs'][x['lowest']]]
    at, moments = M.smallest(_atoms(run), run['start'])
    at.set_initial_magnetic_moments(moments)
    return at


def _state(run):
    """'kept', 'lost' (no moments left), 'changed' (some moments vanished or turned round) or 'failed'."""
    if 'energy' not in run:
        return 'failed'
    start, end = (np.array(run[k]) for k in ('start', 'moments'))
    on = start != 0
    if np.abs(end[on]).max() < SMALL:
        return 'lost'
    good = (np.sign(start[on]) == np.sign(end[on])) & (np.abs(end[on]) > SMALL)
    return 'kept' if good.all() else 'changed'


def _picture(at, spins):
    """The arrangement in the usual cell, doubled where it needs to be, for the 3D view: S.view() with `spins` for every atom shown."""
    usual = S.conventional(at).cell[:]
    best = None
    for n in np.ndindex(2, 2, 2):
        cell = usual * (np.array(n)[:, None] + 1)
        P = cell @ np.linalg.inv(at.cell[:])
        times = np.prod(np.array(n) + 1)
        if np.abs(P - np.round(P)).max() < 1e-3 and (best is None or times < best[0]):
            best = (times, np.round(P).astype(int))
    big = at.copy()
    big.set_array('spin', np.array(spins, float))
    if best and abs(np.linalg.det(best[1])) * len(at) <= 200:
        from ase.build import make_supercell

        big = make_supercell(big, best[1])
        big.wrap(eps=1e-4)
    v = S.view(big)
    X = np.array([a[1:4] for a in v['atoms']]) @ np.linalg.inv(big.cell[:])
    f = big.get_scaled_positions()
    v['spins'] = []
    for x in X:
        d = x - f
        v['spins'].append(float(big.arrays['spin'][np.abs(d - np.round(d)).sum(axis=1).argmin()]))
    return v


# eV. Below it spin-orbit coupling can close the gap, and the axis found from the bands of the run without coupling means little
SMALL_GAP = 0.2


def _axis(m, run, moments):
    """What the axis of the moments costs, in micro-eV per magnetic atom above the best one: from spin-orbit coupling, from the dipoles,
    and together. Second-order terms only, which is all there is except in cubic crystals, where they cancel. `error`: how much directions
    differ that ought to be equal, None when there is no such pair."""
    n = sum(1 for s in run['start'] if s)
    at, ways = _atoms(run), np.array([a[1] for a in m['axis']])
    soc = 1e6 / n * np.array([a[2] for a in m['axis']])
    groups = M.equal_ways(at, run['start'], ways)
    names, ways = [m['axis'][g[0]][0] for g in groups], ways[[g[0] for g in groups]]
    scatter = [np.ptp(soc[g]) for g in groups if len(g) > 1]
    soc = np.array([soc[g].mean() for g in groups])
    D = 1e6 / n * M.dipole_tensor(at, moments)
    dip = np.einsum('na,ab,nb->n', ways, D, ways)
    A = [x - x.min() for x in (soc, dip, soc + dip)]
    T = M.tensor(at, run['start'], ways, soc)
    cost, v = np.linalg.eigh(T + D)
    a, b = cost[1] - cost[0], cost[2] - cost[0]
    usual = S.conventional(at).cell[:]
    out = {
        'rows': [[name, *(float(x[i]) for x in A)] for i, name in enumerate(names)],
        'most': float(A[2].max()),
        'error': float(max(scatter)) if scatter else None,
        'pull_ueV': [float(a), float(b)],
    }
    if b < 1 or A[2].max() > 3 * b:  # the second-order terms vanish or do not decide
        best = int(np.argmin(A[2]))
        return {
            **out,
            'frame': np.linalg.svd(ways[best][None])[2].tolist(),
            'pull_ueV': [0.0, 0.0],
            'shape': 'cubic',
            'easy': names[best],
            'vector': ways[best].tolist(),
        }
    out['frame'] = v.T.tolist()
    if a < max(1.0, 0.03 * b):
        return {**out, 'shape': 'plane', 'easy': M.name_axis(v[:, 2], usual), 'vector': v[:, 0].tolist()}
    return {**out, 'shape': 'axis', 'easy': M.name_axis(v[:, 0], usual), 'vector': v[:, 0].tolist()}


def _spin_waves(H, crystal):
    """Magnon energies (meV) along the usual path through the Brillouin zone of the crystal without magnetism."""
    path = crystal.cell.bandpath(**S.path_options(crystal), npoints=SPIN_WAVE_POINTS)
    x, X, labels = path.get_linear_kpoint_axis()
    E, grow = H.magnons(2 * np.pi * path.cartesian_kpts())
    return {
        'x': np.round(x, 5).tolist(),
        'ticks': [[float(v), n] for v, n in zip(X, labels)],
        'E': np.round(1e3 * E, 4).tolist(),
        'top': float(1e3 * E.max()),
        'gap': float(1e3 * E.min()),
        'grow': 1e3 * grow,
    }


def _against(runs, state):
    """The energy of every run above the ferromagnet in the same cell (eV per magnetic atom), None without one, and how much the
    ferromagnet differs between the cells: the error that this comparison avoids."""
    n = [sum(1 for s in r['start'] if s) for r in runs]
    ferro = {}
    for i, r in enumerate(runs):
        if min(r['start']) >= 0 and state[i] != 'failed':
            ferro[str(r['cell'])] = r['energy'] / n[i]
    e = [
        r['energy'] / n[i] - ferro[str(r['cell'])]
        if state[i] != 'failed' and str(r['cell']) in ferro
        else None
        for i, r in enumerate(runs)
    ]
    return e, (max(ferro.values()) - min(ferro.values()) if len(ferro) > 1 else None)


def _spins(x, run):
    """Moments of an arrangement for the model of spins, in Bohr magnetons. In an insulator every atom has a whole number of them."""
    size = x['moment']
    if x['quantum']:
        size = {k: max(1.0, float(round(v))) for k, v in size.items()}
    return [float(np.sign(s)) * size.get(a[0], 0) for a, s in zip(run['atoms'], run['start'])]


def _model(x, run):
    pull = 1e-6 * np.array(x.get('axis', {}).get('pull_ueV', [0.0, 0.0]))
    return M.Heisenberg(*M.smallest(_atoms(run), _spins(x, run)), x['exchange']['J'], pull)


def arrangement(m):
    """What a neutron meets in the arrangement that came out lowest, or None if nothing is magnetic: {atoms, moments (Bohr magnetons, signed)}
    in its smallest cell, model (magnetism.Heisenberg, None without couplings or if they do not make this arrangement the best one), frame
    (rows: the axis of the moments and the two directions across it, None if it is not known) and T, the ordering temperatures."""
    x = summary(m)
    if not x or x['kind'] == 'none':
        return None
    run = m['runs'][x['runs'][x['lowest']]]
    at, moments = M.smallest(_atoms(run), _spins(x, run))
    axis = x.get('axis') or {}
    return {
        'atoms': at,
        'moments': [float(v) for v in moments],
        'model': _model(x, run) if 'magnons' in x else None,
        'frame': axis['frame'] if axis.get('settled') else None,
        'T': x.get('T'),
    }


def arrangements(m):
    """[(name, atoms, moments)] of all arrangements that kept their moments, each in its smallest cell."""
    x = summary(m)
    if not x or x['kind'] == 'none':
        return []
    out = []
    for i, state, name in zip(x['runs'], x['state'], x['names']):
        if state == 'kept':
            at, moments = M.smallest(_atoms(m['runs'][i]), _spins(x, m['runs'][i]))
            out.append((name, at, [float(v) for v in moments]))
    return out


def summary(m):
    """Everything that follows from the raw numbers of a run, or None before the first two arrangements are done.
    Lists such as `meV` and `state` have one entry for each arrangement; `runs` says where it is among the raw results."""
    states = [_state(r) for r in m['runs']]
    energies, between = _against(m['runs'], states)
    first = next((i for i, r in enumerate(m['runs']) if min(r['start']) >= 0 and states[i] != 'failed'), None)
    keep = [i for i, r in enumerate(m['runs']) if i == first or min(r['start']) < 0]
    runs, state, e = ([x[i] for i in keep] for x in (m['runs'], states, energies))
    done = [i for i, x in enumerate(e) if x is not None]
    if len(done) < 2:
        return None
    low = min(done, key=lambda i: e[i])
    out = {
        'runs': keep,
        'names': [r['name'] for r in runs],
        'state': state,
        'meV': [None if x is None else 1e3 * (x - e[low]) for x in e],
        'lowest': low,
        'size': [None if s == 'failed' else float(np.mean(np.abs(np.array(r['moments'])[np.array(r['start']) != 0]))) for s, r in zip(state, runs)],
        'views': [_picture(_atoms(r), r['moments'] if s in ('kept', 'changed') else r['start']) for s, r in zip(state, runs)],
        'between_cells_meV': None if between is None else 1e3 * between,
    }  # fmt: skip
    g = runs[low]
    if state[low] == 'lost':
        out['kind'] = 'none'
        return out
    up = np.array(g['moments'])
    ferro = min(g['start']) >= 0
    out['kind'] = (
        'ferromagnet'
        if ferro
        else 'antiferromagnet'
        if abs(g['total']) < 0.05 * np.abs(up).sum()
        else 'ferrimagnet'
    )
    out['metal'] = bool(g['gap']['metal'])
    good = [i for i in done if state[i] == 'kept']
    kinds = sorted({a[0] for a, s in zip(g['atoms'], g['start']) if s})
    # the moment that belongs to one atom: from the whole cell of the ferromagnet if possible, since spheres around atoms miss a part
    fm = next((r for r, s in zip(runs, state) if s == 'kept' and min(r['start']) >= 0), None)
    size = {
        k: float(np.mean([abs(x) for a, x, s in zip(g['atoms'], up, g['start']) if s and a[0] == k]))
        for k in kinds
    }
    if (
        len(kinds) == 1
        and fm
        and abs(fm['total'] / sum(1 for s in fm['start'] if s) - size[kinds[0]]) < 0.2 * size[kinds[0]] + 0.3
    ):
        size[kinds[0]] = abs(fm['total']) / sum(1 for s in fm['start'] if s)
    out['moment'] = size
    out['quantum'] = not out['metal']
    moments = _spins(out, g)
    if m.get('axis'):
        a = out['axis'] = _axis(m, g, moments)
        a['settled'] = (
            a['most'] > 1
            and (a['error'] or 0) < 0.3 * a['most']
            and (out['metal'] or g['gap']['gap'] > SMALL_GAP)
        )
        if not a['settled']:
            a['pull_ueV'] = [0.0, 0.0]
    if len(good) < 2 or low not in good:
        return out
    L = [
        {
            'atoms': _atoms(runs[i]),
            'spins': runs[i]['start'],
            'energy': e[i] * sum(1 for s in runs[i]['start'] if s),
        }
        for i in good
    ]
    x = M.exchange(L, min(3, len(good) - 2 if len(good) > 3 else len(good) - 1), kinds)
    if not x:
        return out
    out['exchange'] = x
    spread = max(e[i] for i in good) - min(e[i] for i in good)
    out['misfit'] = x['misfit'] / spread if x['misfit'] is not None and spread > 0 else None
    H = _model(out, g)
    out['soft_meV'] = 1e3 * H.soft()
    out['dimensions'] = H.dimensions()
    out['T'] = H.temperatures(quantum=out['quantum'])
    if out['soft_meV'] > -0.05 * 1e3 * spread:
        out['magnons'] = _spin_waves(H, M.smallest(_atoms(g), np.zeros(len(moments)))[0])
    return out


def kelvin(t):
    return f'{t:.0f}' if t < 100 else f'{10 * round(t / 10):.0f}'


def temperature(x):
    """'90-190 K', 'below 190 K' or None: the range between the two estimates."""
    T = x.get('T')
    if not T or T['mean_field'] <= 0:
        return None
    if T['spherical'] < 0.1 * T['mean_field']:
        return f'below {kelvin(T["mean_field"])} K'
    return f'{kelvin(T["spherical"])} to {kelvin(T["mean_field"])} K'


def headline(x):
    if x['kind'] == 'none':
        return 'no magnetic moments'
    t = temperature(x)
    return x['kind'] + (f', orders at {t}' if t and 'to' in t else f', order {t}' if t else '')


KIND = {
    'none': ('Not magnetic', 'Every arrangement lost its moments on the way to self-consistency.'),
    'ferromagnet': ('Ferromagnet', 'All moments point the same way: a permanent magnetisation.'),
    'antiferromagnet': (
        'Antiferromagnet',
        'Moments up and down cancel: no magnetisation outside, but order inside.',
    ),
    'ferrimagnet': ('Ferrimagnet', 'Moments up and down do not quite cancel.'),
}


def _wide(v):
    return f'{v:.0f}' if v >= 100 else f'{v:.2g}'


def sections(job, r, extra):
    from .analysis import item

    m = r.get('magnetic')
    x = m and summary(m)
    if not x:
        return []
    extra['magnetic'] = x
    known = measured(job)
    runs, low = [m['runs'][i] for i in x['runs']], x['lowest']
    pattern = x['names'][low].partition(' ')[2]
    I = [item('Order', f'{KIND[x["kind"]][0]} {pattern}'.strip(), '', KIND[x['kind']][1], 'order')]
    t = temperature(x)
    if t:
        note = 'From the model of coupled moments: '
        note += (
            'the lower value lets neighbours fluctuate together and is usually the closer one; the upper one, mean field, does not'
            if 'to' in t
            else 'the couplings compete or join the moments only within layers, so they alone give no order at a finite temperature'
        )
        I.append(item('Ordering temperature', t, '', note + '.', 'temperature'))
    if x['kind'] != 'none':
        for k, v in x['moment'].items():
            I.append(item(f'Moment of {k}', v, 'muB', 'One unpaired electron carries 1 muB', 'moment'))
    above = sorted(v for v in x['meV'] if v)
    if above:
        I.append(item('Next arrangement above it', above[0], 'meV', 'Per magnetic atom', 'above'))
    if known:
        I.append(item('Measured', known, '', 'Literature value', 'measured'))
    if x.get('axis'):
        a = x['axis']
        where = {
            'axis': f'along {a["easy"]}',
            'plane': f'in the plane perpendicular to {a["easy"]}',
            'cubic': f'along {a["easy"]}',
        }[a['shape']]
        I.append(
            item(
                'The moments lie',
                where if a['settled'] else 'along an axis this run cannot tell',
                '',
                (
                    f'Turning them costs up to {_wide(a["most"])} micro-eV per magnetic atom'
                    + (f', uncertain by {_wide(a["error"])}' if a['error'] and a['error'] > 0.5 else '')
                    if a['settled']
                    else 'The differences are smaller than the error, or the gap is too small for a reliable answer'
                ),
                'axis',
            )
        )
    w = x.get('magnons')
    if w:
        I.append(
            item(
                'Highest spin-wave energy',
                w['top'],
                'meV',
                'Magnons: ripples in the order of the moments',
                'magnon_top',
            )
        )
        if w['gap'] > 0.005:
            I.append(item('Smallest spin-wave energy', w['gap'], 'meV', 'The preferred axis opens this gap'))
    rows = []
    for i, run in enumerate(runs):
        rows.append(
            [
                run['name'],
                None if x['meV'][i] is None else round(x['meV'][i], 2),
                None if x['size'][i] is None else round(x['size'][i], 2),
                None if 'gap' not in run else 'metal' if run['gap']['metal'] else f'{run["gap"]["gap"]:.2f}',
                {'kept': 'yes', 'lost': 'moments vanished', 'changed': 'became another one', 'failed': 'did not converge'}[
                    x['state'][i]
                ],
            ]
        )  # fmt: skip
    out = [
        {
            'id': 'magnetic',
            'title': 'Magnetic order',
            'items': I,
            'table': {
                'cols': [
                    'Arrangement',
                    'Energy (meV per magnetic atom)',
                    'Moment (muB)',
                    'Gap (eV)',
                    'Kept its order',
                ],
                'rows': rows,
            },
            'folded': 'Moments, gaps and energies',
            'note': 'The arrows give the planes that alternate and their sequence. Moments are those inside a sphere around the atom.',
        }
    ]
    if x.get('exchange'):
        J = x['exchange']['J']
        out.append(
            {
                'id': 'exchange',
                'title': 'Couplings between the moments',
                'items': [
                    item(
                        f'J{i + 1}',
                        1e3 * j['value'],
                        'meV',
                        f'{"-".join(j["pair"])}, {j["d"]:.2f} A apart, {j["n"]:g} neighbours: prefers '
                        + ('parallel' if j['value'] > 0 else 'antiparallel'),
                    )
                    for i, j in enumerate(J)
                ],
                'note': 'Energy of a pair: -J for parallel, +J for antiparallel moments. Papers that write the energy with spins, -2 J S1.S2, quote this value divided by 2 S^2.',
            }  # fmt: skip
        )
    if x.get('axis'):
        out.append(
            {
                'id': 'axis',
                'title': 'Preferred axis',
                'items': [],
                'table': {
                    'cols': ['Moments along', 'Spin-orbit (micro-eV)', 'Dipoles (micro-eV)', 'Together'],
                    'rows': [[a[0], *(round(v, 1) for v in a[1:])] for a in x['axis']['rows']],
                },
                'note': 'Per magnetic atom, above the best axis. Two effects choose it: spin-orbit coupling, and the magnetic field of the moments themselves.',
            }
        )
    return out


def measured(job):
    """The measured order of the material, as text, if the library has it."""
    from . import library

    try:
        k = library.get(job.get('material_id') or '').get('magnet')
    except (KeyError, ValueError, AttributeError):
        return None
    return describe(k) if k else None


def describe(k):
    """{order, T, moment} from the library as text: 'antiferromagnet below 118 K, 4.58 muB'."""
    t = k['order']
    if k.get('T'):
        t += f' below {k["T"]:g} K'
    return t + (f', {k["moment"]:g} muB' if k.get('moment') else '')


def _gap(r, x):
    """The gap (eV) of the lowest arrangement, or None for a metal."""
    g = r['magnetic']['runs'][x['runs'][x['lowest']]].get('gap') or {}
    return None if g.get('metal', True) else g['gap']


def trust(job, r, extra, add):
    x = extra.get('magnetic')
    if not x:
        return
    p = job['params']
    lost = [name for name, s in zip(x['names'], x['state']) if s != 'kept']
    if x['kind'] == 'none':
        add(
            'info',
            'No moments survive',
            'With this functional the electrons pair up. If experiment finds moments, their electrons are probably more localised than the functional allows: try PBE+U.',
        )
        return
    add(
        'warn' if lost else 'ok',
        'Arrangements kept',
        f'{", ".join(lost)}: did not keep {"its" if len(lost) == 1 else "their"} moments, so {"it is" if len(lost) == 1 else "they are"} left out of the couplings.'
        if lost
        else 'Every arrangement kept its order through the self-consistency loop.',
    )
    above = sorted(v for v in x['meV'] if v is not None)
    if x.get('between_cells_meV') is not None:
        add(
            'ok',
            'Compared within the same cell',
            f'The ferromagnet was calculated in the cell of every arrangement. Its energy differs by {x["between_cells_meV"]:.2g} meV per magnetic atom from cell to cell; that error is not in the numbers above.',
        )
    if len(above) > 1 and above[1] < 1:
        add(
            'warn',
            'Two arrangements nearly tie',
            f'Only {above[1]:.2g} meV per magnetic atom separate the lowest two. Other settings or another functional may reverse them.',
        )
    size = [s for s, k in zip(x['size'], x['state']) if k == 'kept']
    if len(size) > 1:
        d = (max(size) - min(size)) / max(size)
        add(
            'ok' if d < 0.1 else 'warn',
            'Size of the moments',
            f'They change by {100 * d:.0f} % between the arrangements.'
            + (
                ' Fixed moments that only turn, as the model assumes, are a good picture.'
                if d < 0.1
                else ' The model of fixed moments that only turn is then rough, and so are the couplings, the temperature and the spin waves.'
            ),
        )
    if x.get('misfit') is not None:
        add(
            'ok' if x['misfit'] < 0.1 else 'warn',
            'The model fits the energies',
            f'Couplings of {len(x["exchange"]["J"])} shell{"s" if len(x["exchange"]["J"]) > 1 else ""} reproduce all energies to {100 * x["misfit"]:.1g} % of their spread.'
            if x['misfit'] < 0.1
            else f'The largest error is {100 * x["misfit"]:.0f} % of the spread of the energies: couplings to more distant neighbours, or among more than two moments, matter.',
        )
    elif x.get('exchange'):
        add(
            'info',
            'The model is not tested',
            'There are as many couplings as energy differences. One more arrangement would show whether the model fits.',
        )
    a = x.get('axis') or {}
    if a.get('error') and a['error'] > 0.3 * a['most'] > 0.3:
        add(
            'warn',
            'The preferred axis is not resolved',
            f'Directions that the symmetry of the crystal makes equal differ by {a["error"]:.2g} micro-eV, the best and the worst direction by {a["most"]:.2g}. A denser k-point grid helps.',
        )
    elif a and x['metal']:
        add(
            'info',
            'The axis of a metal',
            'It hangs on a few states at the Fermi level. Differences of some micro-eV need a k-point grid several times denser than the energies above: take the axis as a first guess.',
        )
    gap = _gap(r, x)
    if gap is not None and gap < SMALL_GAP:
        add(
            'warn',
            'Almost a metal',
            f'The gap of the lowest arrangement is only {gap:.2f} eV. The couplings grow as the gap shrinks, and spin-orbit coupling can close it, which spoils the preferred axis. If the real gap is larger, raise U until the computed one comes close, or use a hybrid functional.',
        )
    if x.get('soft_meV') is not None and 'magnons' not in x:
        add(
            'warn',
            'Another order may be lower still',
            'According to the couplings, some arrangement that was not calculated, perhaps a spiral, has a lower energy. Or a coupling to farther neighbours is hidden in the ones above, because these arrangements cannot tell the two apart. Compare more arrangements, or allow a larger cell.',
        )
    if p.get('U') and functional_of(p).get('needs_U'):
        u = ', '.join(f'{k} {float(v):g} eV' for k, v in p['U'].items())
        add(
            'info',
            'The couplings depend on U',
            f'With U = {u}. A larger U makes antiferromagnetic couplings weaker, roughly as 1/U. Quote a range, not one value.',
            {
                'label': 'Repeat with a larger U',
                'params': {'U': {k: float(v) + 1 for k, v in p['U'].items()}},
            },
        )
    add(
        'info',
        'Only moments along one line were tried',
        'Spirals, triangular orders and canted moments are left out. They occur when antiparallel couplings compete, as on triangular lattices.',
    )


def tables(r, row, T, extra):
    m, x = r.get('magnetic'), extra.get('magnetic')
    if not x:
        return
    T['magnetic_orders'] = '\n'.join(
        ['arrangement,energy_meV_per_magnetic_atom,moment_muB,total_moment_muB_per_cell,atoms_in_cell']
        + [
            row(x['names'][i], x['meV'][i], x['size'][i], run.get('total'), len(run['atoms']))
            for i, run in enumerate(m['runs'][k] for k in x['runs'])
        ]
    )
    if x.get('exchange'):
        T['exchange'] = '\n'.join(
            ['element_1,element_2,distance_A,neighbours,J_meV']
            + [row(*j['pair'], j['d'], j['n'], 1e3 * j['value']) for j in x['exchange']['J']]
        )
    if x.get('axis'):
        T['magnetic_axis'] = '\n'.join(
            ['axis,spin_orbit_ueV,dipoles_ueV,total_ueV'] + [row(*a) for a in x['axis']['rows']]
        )
    if x.get('magnons'):
        w = x['magnons']
        T['spin_waves'] = '\n'.join(
            ['path,' + ','.join(f'branch_{i + 1}_meV' for i in range(len(w['E'][0])))]
            + [row(q, *e) for q, e in zip(w['x'], w['E'])]
        )
