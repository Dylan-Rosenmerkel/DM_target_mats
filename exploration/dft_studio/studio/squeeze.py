"""The bands of a crystal that is squeezed and stretched: what the film of the built-in engine says in numbers."""

import numpy as np

EV_A3 = 160.21766  # eV/Angstrom^3 in GPa
CLOSED = 1e-3  # eV
WAYS = {
    'volume': 'equally in all directions',
    'c': 'along z, with x and y held',
    'plane': 'along x and y, with z held',
    'shape': 'along z, with x and y giving way so that the volume stays',
}


def crossing(x, y):
    """The first place on either side of 0 where y changes its sign, as [x, ...] in the order of the distance from 0. What comes after the
    first one is left out: there the change goes the other way."""
    out = []
    for i in np.flatnonzero(np.sign(y[1:]) != np.sign(y[:-1])):
        if y[i] != y[i + 1]:
            out.append(float(x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])))
    first = [min((v for v in out if side * v > 0), key=abs, default=None) for side in (1, -1)]
    return sorted((v for v in first if v is not None), key=abs)


def pressure(film, volume):
    """GPa at every picture, from the energies of the full calculations. Only for a change that is the same in all directions."""
    P = np.array(film['pattern'])
    if not np.allclose(P, np.eye(3)):
        return None
    s, E = np.array(film['energies']).T
    slope = np.polyder(np.polyfit(s, E, len(s) - 1))
    x = np.array(film['s'])
    return -np.polyval(slope, x) / (3 * volume * (1 + x) ** 2) * EV_A3


def sections(job, r, extra):
    from .analysis import item

    f = r.get('film')
    if not f:
        return []
    s, gap, direct = np.array(f['s']), np.array(f['gap']), np.array(f['direct'])
    volume = abs(np.linalg.det(np.array(job['structure']['cell'])))
    P = pressure(f, volume)
    near = np.abs(s) < 0.012
    slope = np.polyfit(s[near], gap[near], 2)[1]
    kind = (job['params'].get('options') or {}).get('film')
    x = extra['film'] = {'way': WAYS.get(kind, ''), 'pressure': None if P is None else P.round(3).tolist()}
    now = int(np.abs(s).argmin())
    I = [item('Gap without strain', gap[now], 'eV', 'On the path and the grid of momenta', 'gap')]
    if gap[now] > CLOSED:
        I.append(item('Gap for each percent of stretching', 10 * slope, 'meV', x['way'].capitalize()))
        if P is not None:
            I.append(
                item(
                    'Gap against ln(volume)',
                    slope / 3,
                    'eV',
                    'Known as the volume deformation potential of the gap',
                )
            )
            per = np.polyfit(P[near], gap[near], 2)[1]
            I.append(item('Gap for each GPa of pressure', 1000 * per, 'meV/GPa', 'At zero strain'))
    x['events'] = []

    def event(at, text):
        x['events'].append({'s': at, 'text': text})
        note = '' if P is None else f'At about {np.interp(at, s, P):.1f} GPa'
        I.append(item(text, 100 * at, '%', note))

    for at in crossing(s, gap - CLOSED):
        event(at, 'The gap closes' if gap[now] > CLOSED else 'A gap opens')
    same = np.where(gap > CLOSED, direct - gap - 2e-3, np.nan)
    if np.isfinite(same).all():
        for at in crossing(s, same):
            event(at, 'The gap becomes ' + ('indirect' if direct[now] - gap[now] < 2e-3 else 'direct'))
    t = f.get('test')
    if t:
        I.append(
            item(
                'Error of the pictures',
                float(f'{max(t["error_meV"], 0.01):.2g}'),
                'meV',
                f'Largest difference to a full calculation at {100 * t["strain"]:+.1f} %, between two of the strains that were computed',
            )
        )
    return [
        {
            'id': 'film',
            'title': 'Squeezed and stretched',
            'items': I,
            'note': f'The cell changes {x["way"]}. The atoms keep their places in it (as fractions of the cell).',
        }
    ]
