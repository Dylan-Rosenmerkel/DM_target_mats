"""Quantum ESPRESSO steps for the goal "What does a tunnelling microscope see?": the slab at rest, its states on a dense grid, and what they add up to
above the surface (tunnel.py). stm.py turns that into pictures."""

import os

import numpy as np

from .. import stm
from ..files import read_json, read_text
from ..units import BOHR
from ..units import RYDBERG as RY
from .qe_input import script_step
from .qe_output import band_edges, last_energy, last_forces, stored

SCRIPT = '''"""{title}: adds up the states near the Fermi energy at the place of a microscope's tip. Written by DFT Studio.

Run after the nscf step:   python3 tip.py   (needs numpy, scipy and h5py)"""
import json

import numpy as np

from qe_waves import States, profile
from tunnel import average, scan

{settings}

x = States()
levels = x.levels()
top = x.e[..., -1].min()                                      # above this some k-points have no more bands
potential = average(profile('v.cube') * {ry}, profile('n.cube') / {bohr}**3)
scope = scan(x, potential, levels, DENSE, voltages=VOLTAGES, heights=HEIGHTS, tip=TIP, ways=WAYS)
scope.save()
with open('tip.json', 'w') as f:
    json.dump({{'levels': levels, 'reach': float(top), 'states': scope.states}}, f)
'''


def build(D, job):
    """Adds the steps to a Deck."""
    x, o = stm.plan(job['structure'], job['params']), job['params'].get('options') or {}
    control, system = stm.dipole(x) if not x['even'] else ({}, {})
    relax = bool(o.get('relax', True))
    D.pw(
        'scf',
        f'Slab of {len(x["slab"]["atoms"])} atoms',
        'relax' if relax else 'scf',
        s=x['slab'],
        kpts=job['params']['kpts'],
        system={'nbnd': D.bands(8), **system},
        control=control,
    )
    D.pw(
        'nscf',
        'States on a dense grid',
        'nscf',
        s=x['slab'],
        kpts=x['dense'],
        system={'nbnd': D.bands(x['empty']), **system},
        control=control,
        electrons={'diago_full_acc': True},
    )
    D.picture('v', 11, 'Potential')
    D.picture('n', 0, 'Density')
    D.files['tip.py'] = SCRIPT.format(title=job['name'], settings=stm.settings(x), ry=RY, bohr=BOHR)
    for name in ('tunnel', 'qe_waves'):
        with open(os.path.join(os.path.dirname(__file__), name + '.py'), encoding='utf-8') as f:
            D.files[name + '.py'] = f.read()
    D.steps.append(script_step('tip', 'The states at the tip'))
    return {'relax': relax}


def collect(folder, job):
    x, tip = stored(folder, 'studio'), read_json(os.path.join(folder, 'tip.json'), None)
    if x is None or not tip:
        return {}
    out = {
        'gap': band_edges(x),
        'stm': tip,
        'symbols': x['symbols'],
        'positions': x['positions'].tolist(),
        'cell': x['cell'].tolist(),
        'relaxed': bool(job.get('meta', {}).get('relax')),
    }
    # the states on the dense grid came last and left no energy and no forces, so those are read from the text of the first step
    text = read_text(os.path.join(folder, 'scf.out'))
    energy, force = last_energy(text), last_forces(text, len(x['symbols']))
    if energy is not None:
        out['energy_eV'] = energy
    if force is not None:
        out['fmax'] = float(np.linalg.norm(force, axis=1).max())
    out['pictures'] = stm.summary(out, folder)
    return out
