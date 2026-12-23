"""The built-in engine: the plane-wave program in studio/planewave, which needs nothing but Python with numpy, scipy and spglib.

A run folder gets a copy of the program, so that it can be repeated later or on another computer exactly as it was."""

import math
import os

import numpy as np

from .. import fermi_surface
from .. import methods as M
from ..files import read_json
from .gpaw import _lit
from .qe import bandpath, choose_pseudos, edges

GOALS = ('scf', 'relax', 'bands', 'dos', 'eos', 'converge')
WIDTH = 0.05  # eV: Gaussian that smooths the density of states
FILM = {  # how the cell changes its shape: the change of its x, y and z axes
    'volume': ((1, 1, 1), 0.04),
    'c': ((0, 0, 1), 0.04),
    'plane': ((1, 1, 0), 0.04),
    'shape': ((-0.5, -0.5, 1), 0.04),
}


def refusal(p):
    """Why the program cannot do a calculation with these parameters, or ''."""
    if p.get('spin'):
        return 'The built-in engine has no spin polarisation. Use GPAW or Quantum ESPRESSO.'
    if p.get('soc'):
        return 'The built-in engine has no spin-orbit coupling. Use GPAW or Quantum ESPRESSO.'
    if p.get('relax_cell'):
        return 'The built-in engine moves atoms only. Fit the volume with the goal "Equation of state", or relax the cell with another program.'
    return ''


def build(job):
    p, s, g = job['params'], job['structure'], job['goal']
    o = p.get('options') or {}
    if g not in GOALS:
        raise ValueError(f'The built-in engine does not support the goal {g}')
    if refusal(p):
        raise ValueError(refusal(p))
    els = list(dict.fromkeys(a[0] for a in s['atoms']))
    pp, missing = choose_pseudos(els, False, p.get('pseudos'))
    for e, q in pp.items():
        if q['type'] not in ('NC', 'SL') or q['so']:
            kind = 'made for spin-orbit coupling' if q['so'] else 'not norm-conserving'
            raise ValueError(
                f'The built-in engine needs scalar-relativistic norm-conserving files; {q["file"]} for {e} is {kind}'
            )
    K, x, ticks = bandpath(s, o.get('npoints', 120) if g == 'bands' else 120, o.get('path'))
    meta = {
        'packages': ['planewave'],
        'x': x.tolist(),
        'ticks': ticks,
        'kpts': np.asarray(K).tolist(),
        'nel': sum(pp[a[0]]['z_valence'] for a in s['atoms'] if a[0] in pp),
        'missing': missing,
        'pseudos': {e: q['path'] for e, q in pp.items()},
        'pseudo_info': {
            e: {k: q[k] for k in ('file', 'z_valence', 'rel', 'type', 'xc', 'so')} for e, q in pp.items()
        },
    }
    files = ',\n        '.join(f"'{e}': 'pseudo/{pp[e]['file'] if e in pp else e + '.upf'}'" for e in els)
    atoms = ',\n        '.join(
        f"('{a[0]}', " + ', '.join(f'{float(v) + 0.0:.12g}' for v in a[1:4]) + ')' for a in s['atoms']
    )
    return {
        'files': {
            'calc.py': f'''"""{_plain(job['name'])}. Written by DFT Studio.

python calc.py [cores]
The program is in the folder planewave next to this file. It needs Python with numpy, scipy and spglib. Numbers go to planewave.json."""

import os
import sys

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'  # the program shares out its work itself; must stand before the next line
from planewave.calculation import Calculation

run = Calculation(
    cell={_lit(s['cell'], ' ' * 10)},  # Angstrom
    atoms=[
        {atoms},
    ],
    pseudos={{
        {files},
    }},
    functional='{M.functional_of(p)['builtin']}',
    cutoff={float(p['ecut']):g},  # plane waves, eV
    kpts=({', '.join(str(int(k)) for k in p['kpts'])}),
    smearing={float(p['smearing']):g},  # eV; used only when there is no gap
    accuracy={float(p['conv']) * 0.1:g},  # electrostatic energy of the last change of the density, eV
    cores=int(sys.argv[1]) if len(sys.argv) > 1 else 1,
)
{_task(g, p, o, K, meta)}
'''
        },
        'steps': [
            {
                'name': 'run',
                'label': 'Built-in engine',
                'cmd': ['@builtin', 'calc.py'],
                'out': 'calc.out',
                'threads': True,
            }
        ],
        'meta': meta,
        'missing': missing,
    }


def _plain(name):
    return str(name).replace('\\', '/').replace('"', "'")


def _task(g, p, o, K, meta):
    """The last lines of the script: what to compute."""
    if g == 'relax':
        return f'run.relax(largest_force={float(p["fmax"]):g}, steps={int(o.get("max_steps", 60))})  # eV/Angstrom'
    if g == 'eos':
        r = float(o.get('range', 0.04))
        meta['scales'] = np.linspace(1 - r, 1 + r, int(o.get('npoints', 7))).tolist()
        return f'run.equation_of_state([{", ".join(f"{v:.6g}" for v in meta["scales"])}])  # factors on the lattice constants'
    if g == 'converge':
        ec = o.get('ecuts') or [round(p['ecut'] * r / 25) * 25 for r in (0.6, 0.8, 1.0, 1.2, 1.4)]
        ks = o.get('kgrids') or sorted(
            {
                tuple(max(1, round(int(v) * r)) if int(v) > 1 else 1 for v in p['kpts'])
                for r in (0.5, 0.75, 1.0, 1.25, 1.5)
            }
        )
        return (
            f'run.converge(cutoffs={[float(v) for v in ec]}, grids={[tuple(int(v) for v in k) for k in ks]})'
        )
    path = ',\n    '.join('(' + ', '.join(f'{v:.9g}' for v in k) + ')' for k in K)
    filled = math.ceil(meta['nel'] / 2)
    empty = int(o.get('empty') or max(8, round(0.6 * filled)))
    out = f'path = [\n    {path},\n]\nrun.bands(path, empty={empty}, masses={o.get("masses") is not False})'
    if g == 'bands' and o.get('film') in FILM:
        way, reach = FILM[o['film']]
        reach = float(o.get('film_reach') or 100 * reach) / 100
        rows = ', '.join(str(tuple(float(w) if i == j else 0.0 for j in range(3))) for i, w in enumerate(way))
        ends = [int(np.abs(np.array(meta['x']) - x).argmin()) for x, _ in meta['ticks']]
        some = meta['film_points'] = sorted({*range(0, len(K), max(1, len(K) // 60)), *ends, len(K) - 1})
        out += (
            f'\n\nsome = {some}  # numbers of points of the path\n'
            f'run.film(pattern=[{rows}], reach={reach:g}, path=[path[i] for i in some], empty={max(6, round(0.3 * filled))})'
        )
    return out


def smooth(y, step, width):
    """A curve on an even grid, convolved with a Gaussian of standard deviation `width`."""
    n = int(np.ceil(5 * width / step))
    g = np.exp(-0.5 * (np.arange(-n, n + 1) * step / width) ** 2)
    return np.convolve(y, g / g.sum(), mode='same')


def collect(folder, job):
    q, m = read_json(os.path.join(folder, 'planewave.json'), {}), job.get('meta', {})
    g, o, R = job['goal'], job['params'].get('options') or {}, {}
    if not q:
        return R
    for a, b in (
        ('energy_eV', 'energy_eV'),
        ('electrons', 'nelectrons'),
        ('forces', 'forces'),
        ('converge', 'converge'),
    ):
        if q.get(a) is not None:
            R[b] = q[a]
    if q.get('kpts'):
        R['nk_ibz'] = len(q['kpts'])
    dos, e = q.get('dos'), q.get('edges')
    fermi = (dos or {}).get('fermi', q.get('fermi'))
    if q.get('metal') and g in ('scf', 'bands', 'dos'):
        R['gap'] = {'metal': True, 'gap': 0.0, 'fermi': fermi}
    elif e:
        R['gap'] = {
            **{k: e[k] for k in ('vbm', 'cbm', 'direct_gap', 'k_vbm', 'k_cbm')},
            'gap': e['cbm'] - e['vbm'],
            'direct': e['cbm'] - e['vbm'] > e['direct_gap'] - 1e-3,
            'metal': e['cbm'] - e['vbm'] < 1e-3,
            'fermi': e['vbm'],
            'whole_zone': True,
        }
    if q.get('path') and fermi is not None:
        R['bands'] = {
            'x': m['x'],
            'ticks': m['ticks'],
            'e': [q['path']],
            'kpts': m['kpts'],
            'electrons_per_band': 2,
        }
    if q.get('basis'):
        R['reduced_basis'] = {
            **q['basis'],
            'mesh': (dos or {}).get('mesh'),
            'mesh_momenta': (dos or {}).get('momenta'),
        }
    if q.get('mass_stencil'):
        R['mass_stencil'] = q['mass_stencil']
    if dos and (q.get('metal') or e):
        ref, x = fermi if q.get('metal') else e['vbm'], np.array(dos['e'])
        y = smooth(np.array(dos['total']), x[1] - x[0], float(o.get('width') or WIDTH))
        R['dos'] = {
            'e': np.round(x - ref, 4)[::2].tolist(),
            'total': [np.round(y, 4)[::2].tolist()],
            'parts': {},
            'how': 'none',
            'ref': ref,
        }
    if q.get('mesh'):
        R['fermi'] = fermi_surface.keep(
            q['mesh']['k'], [q['mesh']['e']], fermi, q['mesh']['grid'], 2, q['electrons']
        )
    if q.get('film'):
        R['film'] = {**q['film'], 'x': [m['x'][i] for i in m['film_points']], 'ticks': m['ticks']}
    if g == 'relax' and q.get('frames'):
        R['relax'] = {
            'symbols': [a[0] for a in job['structure']['atoms']],
            'frames': q['frames'],
            'target': job['params']['fmax'],
            'cell': False,
        }
        R['converged'] = bool(q.get('relaxed'))
    if g == 'eos' and q.get('volumes'):
        from ase.eos import EquationOfState
        from ase.geometry import cell_to_cellpar

        V, E = q['volumes'], q['energies']
        R['eos'] = {'V': V, 'E': E}
        if len(V) == len(m['scales']):
            cell = np.array(job['structure']['cell'])
            v0, e0, b0 = EquationOfState(V, E, eos='birchmurnaghan').fit()
            r = (v0 / abs(np.linalg.det(cell))) ** (1 / 3)
            R['eos'].update(
                V0=float(v0),
                E0=float(e0),
                B_GPa=float(b0 * 160.21766),
                scale=float(r),
                cellpar=(cell_to_cellpar(cell) * [r, r, r, 1, 1, 1]).tolist(),
                inside=bool(min(V) < v0 < max(V)),
                natoms=len(job['structure']['atoms']),
            )
            R['energy_eV'] = float(e0)
    return R


__all__ = ['GOALS', 'build', 'collect', 'edges', 'refusal']
