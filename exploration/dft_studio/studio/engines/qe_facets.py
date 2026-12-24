"""Quantum ESPRESSO steps for the goal "Which faces does it grow?": for every face a bulk cell cut that way and a slab. facets.py chooses the faces
and turns the energies into a shape."""

import os
import re

import numpy as np

from .. import facets as F

RY = 13.605693122990


def build(D, job, bands, cloud):
    """Adds the steps to a Deck and returns what collect() needs. bands(extra, crystal): number of bands; cloud: input of pp.x."""
    o, faces = job['params'].get('options') or {}, F.plan(job['structure'], job['params'])
    relax = bool(o.get('relax', True))
    for i, x in enumerate(faces, 1):
        D.pw(
            f'bulk_{i}',
            f'{x["name"]}: the crystal',
            s=x['bulk'],
            kpts=x['kbulk'],
            prefix=f'bulk_{i}',
            system={'nbnd': bands(4, x['bulk'])},
        )
        more = {'system': {'nbnd': bands(8, x['slab'])}, 'control': {}}
        if not x['even']:
            # two different sides: a dipole layer in the empty space keeps them from feeling each other through the edge of the cell
            height = x['slab']['cell'][2][2]
            wide = round(min(0.1, 0.15 * (height - x['thickness']) / height), 4)
            more['control'].update(tefield=True, dipfield=True)
            more['system'].update(edir=3, emaxpos=round(1 - wide / 2, 4), eopreg=wide, eamp=0.0)
        D.pw(
            f'slab_{i}',
            f'{x["name"]}: slab of {len(x["slab"]["atoms"])} atoms',
            'relax' if relax else 'scf',
            s=x['slab'],
            kpts=x['kslab'],
            prefix=f'slab_{i}',
            **more,
        )
        D.tool('pp.x', f'slab_{i}_v', f'{x["name"]}: average potential', cloud(f'slab_{i}', 11, f'slab_{i}'))
    return {'relax': relax, 'faces': [dict({k: x[k] for k in F.FACTS}, name=x['name']) for x in faces]}


def collect(folder, job):
    from .qe import _xml, cube_profile, edges

    found, m = [], job.get('meta', {})
    for i, facts in enumerate(m.get('faces') or [], 1):
        bulk, slab = _xml(folder, f'bulk_{i}'), _xml(folder, f'slab_{i}')
        if bulk is None or slab is None:
            break
        gap = edges(slab)
        x = dict(
            facts,
            bulk_energy=bulk['energy'],
            energy=slab['energy'],
            gap=gap,
            symbols=slab['symbols'],
            positions=slab['positions'].tolist(),
            cell=slab['cell'].tolist(),
        )
        if 'forces' in slab:
            x['fmax'] = float(np.linalg.norm(slab['forces'], axis=1).max())
        if m.get('relax'):
            with open(os.path.join(folder, f'slab_{i}.out'), encoding='utf-8', errors='replace') as f:
                first = re.search(r'^!\s+total energy\s+=\s+(\S+) Ry', f.read(), re.M)
            if first:
                x['unrelaxed'] = float(first.group(1)) * RY
        path = os.path.join(folder, f'slab_{i}.cube')
        if os.path.exists(path):
            _, v = cube_profile(path)
            height, z = slab['cell'][2, 2], slab['positions'][:, 2]
            level = gap['fermi'] if gap.get('metal') else gap['vbm']
            at = [0.2 * z.min(), z.max() + 0.8 * (height - z.max())]
            x['sides'] = [float(v[int(a / height * len(v)) % len(v)] - level) for a in at]
            x['takes'] = min(x['sides'])
        found.append(x)
    return {'faces': found} if found else {}
