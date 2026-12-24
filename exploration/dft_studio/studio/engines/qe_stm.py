"""Quantum ESPRESSO steps for the goal "What does a tunnelling microscope see?": the slab at rest, its states on a dense grid, and what they add up to
above the surface (tunnel.py). stm.py turns that into pictures."""

import os
import re

import numpy as np

from .. import stm
from ..files import read_json, read_text

RY, BOHR = 13.605693122990, 0.529177210903

SCRIPT = '''"""{title}: adds up the states near the Fermi energy at the place of a microscope's tip. Written by DFT Studio.

Run after the nscf step:   python3 tip.py   (needs numpy, scipy and h5py)"""
import json

import numpy as np

from qe_waves import States, profile
from tunnel import Microscope, average, spreads

{settings}

x = States()
levels = x.levels()
top = x.e[..., -1].min()                                      # above this some k-points have no more bands
z = x.positions[:, 2]
potential = average(profile('v.cube') * {ry}, profile('n.cube') / {bohr}**3)
wide = [spreads(x.k, x.e[:, spin], DENSE, WAYS, x.cell) for spin in range(x.spins)]
grid = None
for k in range(len(x.k)):
    for spin in range(x.spins):
        miller, c = x.waves(k, spin)
        if grid is None:                                      # enough points for the squares of the waves, for every k-point
            grid = [2 * (2 * int(n) + 3) for n in np.abs(miller[:, :2]).max(axis=0)]
            scope = Microscope(x.cell, z.min(), z.max(), levels, VOLTAGES, HEIGHTS, TIP, WAYS, grid, potential)
            scale = grid[0] * grid[1] / abs(np.linalg.det(x.cell)) ** 0.5
        up = np.exp(2j * np.pi * np.outer(np.arange(miller[:, 2].min(), miller[:, 2].max() + 1), scope.z / x.cell[2, 2]))
        for n, e in enumerate(x.e[k, spin]):
            if not scope.wanted(e, wide[spin][k, n]):
                continue
            for part in c[n]:                                 # two when spins turn
                box = np.zeros((*grid, len(up)), complex)
                box[miller[:, 0], miller[:, 1], miller[:, 2] - miller[:, 2].min()] = part
                scope.add(e, x.weight[k], x.k[k], np.fft.ifft2(box @ up, axes=(0, 1)) * scale, wide[spin][k, n])
    print(f'k-point {{k + 1}} of {{len(x.k)}}', flush=True)
scope.save()
with open('tip.json', 'w') as f:
    json.dump({{'levels': levels, 'reach': float(top), 'states': scope.states}}, f)
'''


def build(D, job, bands, cloud):
    """Adds the steps to a Deck. bands(extra): number of bands for the cell; cloud: input of pp.x."""
    from .qe_response import _script

    x, o = stm.plan(job['structure'], job['params']), job['params'].get('options') or {}
    control, system = stm.dipole(x) if not x['even'] else ({}, {})
    relax = bool(o.get('relax', True))
    D.pw(
        'scf',
        f'Slab of {len(x["slab"]["atoms"])} atoms',
        'relax' if relax else 'scf',
        s=x['slab'],
        kpts=job['params']['kpts'],
        system={'nbnd': bands(8), **system},
        control=control,
    )
    D.pw(
        'nscf',
        'States on a dense grid',
        'nscf',
        s=x['slab'],
        kpts=x['dense'],
        system={'nbnd': bands(x['empty']), **system},
        control=control,
        electrons={'diago_full_acc': True},
    )
    D.tool('pp.x', 'v', 'Potential', cloud('v', 11))
    D.tool('pp.x', 'n', 'Density', cloud('n', 0))
    D.files['tip.py'] = SCRIPT.format(title=job['name'], settings=stm.settings(x), ry=RY, bohr=BOHR)
    for name in ('tunnel', 'qe_waves'):
        with open(os.path.join(os.path.dirname(__file__), name + '.py')) as f:
            D.files[name + '.py'] = f.read()
    D.steps.append(_script('tip', 'The states at the tip'))
    return {'relax': relax}


def collect(folder, job):
    from .qe import _xml, edges

    x, tip = _xml(folder, 'studio'), read_json(os.path.join(folder, 'tip.json'), None)
    if x is None or not tip:
        return {}
    out = {
        'gap': edges(x),
        'stm': tip,
        'symbols': x['symbols'],
        'positions': x['positions'].tolist(),
        'cell': x['cell'].tolist(),
        'relaxed': bool(job.get('meta', {}).get('relax')),
    }
    # the states on the dense grid came last and left no energy and no forces, so those are read from the text of the first step
    text = read_text(os.path.join(folder, 'scf.out'))
    energy = re.findall(r'^!\s+total energy\s+=\s+(\S+) Ry', text, re.M)
    force = re.findall(r'^\s+atom\s+\d+ type\s+\d+\s+force =' + 3 * r'\s+(\S+)', text, re.M)
    if energy:
        out['energy_eV'] = float(energy[-1]) * RY
    if force:
        out['fmax'] = float(
            np.linalg.norm(np.array(force[-len(x['symbols']) :], float), axis=1).max() * RY / BOHR
        )
    out['pictures'] = stm.summary(out, folder)
    return out
