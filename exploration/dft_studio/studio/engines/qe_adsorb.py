"""Quantum ESPRESSO steps for the goal "Something lands on it": the free guest, the clean surface, and the guest at every place. adsorption.py builds
the structures and turns the energies into an answer."""

import os

import numpy as np

from .. import adsorption as A
from ..stm import dipole
from ..structures import from_dict

RY = 13.605693122990


def build(D, job, bands, cloud):
    """Adds the steps to a Deck and returns what collect() needs. bands(extra, crystal): number of bands; cloud: input of pp.x."""
    p, x = job['params'], job['extra']['adsorb']
    relax, spin = bool((p.get('options') or {}).get('relax', True)), bool(p.get('spin')) and not D.soc
    q, n = A.parts(job), x['bare']

    def start(s, guest):
        """Starting moments go to the elements of the guest, and to those of a magnetic surface."""
        els = [e for e in D.els if any(a[0] == e for a in s['atoms'])]
        moments = A.starts(job, guest)
        out = {}
        for i, e in enumerate(els, 1):
            valence = D.pp[e]['z_valence'] if e in D.pp else 1.0
            out[f'starting_magnetization({i})'] = round(min(0.9, moments.get(e, 0.0) / valence), 3)
        return out

    for name in ('free', 'pair'):
        y = q[name]
        if not y:
            continue
        s = y['structure']
        system = {'nbnd': bands(4, s), 'smearing': 'gauss', 'degauss': round(0.01 / RY, 8)}
        if y['unpaired'] and not D.soc:  # a free guest keeps its number of unpaired electrons
            system.update(start(s, True), tot_magnetization=float(y['unpaired']))
            system['nbnd'] = (
                int(sum(D.pp[a[0]]['z_valence'] if a[0] in D.pp else 1 for a in s['atoms']) + y['unpaired'])
                // 2
                + 4
            )
        D.pw(
            name,
            'The free guest' if name == 'free' else 'Two of its atoms as a gas',
            'relax' if relax and len(s['atoms']) > 1 else 'scf',
            s=s,
            kpts=[1, 1, 1],
            prefix=name,
            system=system,
            spin=bool(y['unpaired']) and not D.soc,
        )
    room = A.BELOW + A.ABOVE
    all_ = [('clean', 'The clean surface', q['clean'], False)]
    for i, y in enumerate(x['places'], 1):
        s = dict(job['structure'])
        there = np.array(y['positions']) @ np.linalg.inv(np.array(s['cell']))
        s['atoms'] = s['atoms'][:n] + [[a[0], *map(float, f)] for a, f in zip(s['atoms'][n:], there)]
        all_.append((f'place_{i}', y['name'].replace('\u2013', '-'), s, True))
    for name, label, s, guest in all_:
        control, system = dipole({'slab': s, 'room': room})
        if spin:
            system.update(start(s, guest))
        D.pw(
            name,
            label,
            'relax' if relax else 'scf',
            s=dict(s, held=x['held']),
            kpts=p['kpts'],
            prefix=name,
            system={'nbnd': bands(8, s), **system},
            control=control,
            spin=spin and (guest or x['magnetic']),
        )
        D.tool('pp.x', f'{name}_v', f'{label}: average potential', cloud(name, 11, name))
    return {'relax': relax}


def collect(folder, job):
    from .qe import _xml, cube_profile, edges

    x = job['extra']['adsorb']
    out = {'relaxed': bool(job.get('meta', {}).get('relax')), 'places': []}
    for name in ('free', 'pair'):
        r = _xml(folder, name)
        if r is not None:
            out[name] = {'energy': r['energy']}

    def read(name):
        r = _xml(folder, name)
        if r is None:
            return None
        gap = edges(r)
        y = {'energy': r['energy'], 'gap': gap, 'symbols': r['symbols'], 'positions': r['positions'].tolist()}
        if 'forces' in r:
            free = [i for i in range(len(r['symbols'])) if i not in x['held']]
            y['fmax'] = float(np.linalg.norm(r['forces'][free], axis=1).max())
        if r['e'].shape[0] == 2 and r.get('moment') is not None:
            y['moment'] = r['moment']
        path = os.path.join(folder, name + '.cube')
        if os.path.exists(path):
            _, v = cube_profile(path)
            height, high = r['cell'][2, 2], r['positions'][:, 2].max()
            level = gap['fermi'] if gap.get('metal') else gap['vbm']
            y['takes'] = float(v[int((high + 0.8 * (height - high)) / height * len(v))] - level)
        return y

    out['clean'] = read('clean')
    if not out['clean']:
        return {}
    for i in range(1, len(x['places']) + 1):
        y = read(f'place_{i}')
        if y:
            out['places'].append(y)
    done = [y for y in out['places'] if 'energy' in y]
    if not done or 'free' not in out:
        return {'adsorb': out}
    best = min(done, key=lambda y: y['energy'])
    return {
        'adsorb': out,
        'energy_eV': best['energy'],
        'gap': best['gap'],
        'symbols': best['symbols'],
        'positions': best['positions'],
        'cell': from_dict(job['structure']).cell[:].tolist(),
    }
