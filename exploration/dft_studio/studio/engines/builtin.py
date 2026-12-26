"""The built-in engine: the plane-wave program in studio/planewave, which needs nothing but Python with numpy, scipy and spglib. Functionals beyond
those written out in it come from the library libxc.

A run folder gets a copy of the program, so that it can be repeated later or on another computer exactly as it was."""

import math
import os

import numpy as np

from .. import config, fermi_surface, valleys
from .. import methods as M
from .. import structures as S
from ..files import read_json
from ..planewave import functionals, library
from . import builtin_moves, gpaw, supercells
from .gpaw import _axes_cubic, _cubic, _lit, patterns
from .qe import WIDTH, bandpath, choose_pseudos, edges, hubbard, smooth

REACH = 8.0  # 1/Angstrom: largest momentum of the loss function, unless told otherwise
GOALS = (
    'scf',
    'relax',
    'bands',
    'dos',
    'eos',
    'converge',
    'elastic',
    'phonons',
    'optics',
    *builtin_moves.GOALS,
)
STEP = {
    'name': 'run',
    'label': 'Built-in engine',
    'cmd': ['@builtin', 'calc.py'],
    'out': 'calc.out',
    'threads': True,
}
FILM = {  # how the cell changes its shape: the change of its x, y and z axes
    'volume': ((1, 1, 1), 0.04),
    'c': ((0, 0, 1), 0.04),
    'plane': ((1, 1, 0), 0.04),
    'shape': ((-0.5, -0.5, 1), 0.04),
}


def libraries():
    """{variable: file} of the libraries with functionals that come with GPAW, if the program would not find them itself."""
    out, near = {}, os.path.join(os.path.dirname(os.path.dirname(config.python_gpaw())), 'lib')
    for name in ('xc', 'vdwxc'):
        if library.path(name) is None:
            where = [os.path.join(near, f'lib{name}{end}') for end in ('.so', '.dylib')]
            out.update({f'LIB{name.upper()}': x for x in where if os.path.exists(x)})
    return out


def functional_name(p):
    """What the program calls the functional: a name of its own, or parts of libxc."""
    name = M.functional_of(p)['builtin']
    return '+'.join(M.custom_check(p.get('xc'))) if name == 'libxc' else name


def dispersion(p):
    """(kind, functional) of the van der Waals term, or None."""
    f = M.functional_of(p)
    return (f['disp'], 'pbesol' if f['builtin'] == 'PBEsol' else 'pbe') if f.get('disp') else None


def refusal(p):
    """Why the program cannot do a calculation with these parameters, or ''."""
    if p.get('spin'):
        return 'The built-in engine has no spin polarisation. Use GPAW or Quantum ESPRESSO.'
    if p.get('functional'):
        if not M.functional_of(p)['builtin']:
            return f'The built-in engine does not have {M.functional_of(p)["name"]}.'
        try:
            os.environ.update(libraries())
            functionals.functional(functional_name(p))
        except (ValueError, RuntimeError) as e:
            return f'{str(e).rstrip(".")}.'
    return ''


def build(job):
    p, s, g = job['params'], job['structure'], job['goal']
    o = p.get('options') or {}
    if g not in GOALS:
        raise ValueError(f'The built-in engine does not support the goal {g}')
    if why := refusal(p):
        raise ValueError(why)
    els, soc = list(dict.fromkeys(a[0] for a in s['atoms'])), bool(p.get('soc'))
    pp, missing = choose_pseudos(els, soc, p.get('pseudos'))
    for e, q in pp.items():
        if q['type'] not in ('NC', 'SL'):
            raise ValueError(
                f'The built-in engine needs norm-conserving files, and {q["file"]} for {e} is not one'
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
    kpts = [int(k) for k in p['kpts']]
    if g == 'phonons':  # the program sees the supercell only
        n, by = [int(v) for v in (o.get('supercell') or [2, 2, 2])], float(o.get('displacement', 0.02))
        s, moves = supercells.displaced(s, n, by)
        kpts = [max(1, math.ceil(k / v)) for k, v in zip(kpts, n)]
        meta.update(supercell=n, displacement=by, moves=moves)
    files = ',\n        '.join(f"'{e}': 'pseudo/{pp[e]['file'] if e in pp else e + '.upf'}'" for e in els)
    atoms = ',\n        '.join(
        f"('{a[0]}', " + ', '.join(f'{float(v) + 0.0:.12g}' for v in a[1:4]) + ')' for a in s['atoms']
    )
    more = [('spin_orbit', True, '')] if soc else []
    if dispersion(p):
        note = '  # the attraction between distant atoms, and the functional that it corrects'
        more.append(('dispersion', dispersion(p), note))
    if held := hubbard(p, els, pp):
        more.append(('hubbard', held, '  # the shell of an element, and its Hubbard U in eV'))
    if g in builtin_moves.GOALS:
        lines = [
            f"    'pseudos': {{\n        {files},\n    }},",
            f"    'functional': '{functional_name(p)}',",
        ]
        lines += [f"    '{name}': {value},{note}" for name, value, note in more]
        f = M.functional_of(p)
        text = builtin_moves.script(
            job, M.goal(g)['name'], f['name'], '\n'.join(lines), bool(f.get('hybrid'))
        )
        further, steps = builtin_moves.second(job)
        files = {'calc.py': text, **gpaw.modules(text), **further}
        return {'files': files, 'steps': [STEP, *steps], 'meta': meta, 'missing': missing}
    more = ''.join(f'\n    {name}={value},{note}' for name, value, note in more)
    return {
        'files': {
            'calc.py': f'''"""{job['name']}. Written by DFT Studio.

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
    functional='{functional_name(p)}',
    cutoff={float(p['ecut']):g},  # plane waves, eV
    kpts=({', '.join(map(str, kpts))}),
    smearing={float(p['smearing']):g},  # eV; used only when there is no gap
    accuracy={float(p['conv']) * 0.1:g},  # electrostatic energy of the last change of the density, eV
    cores=int(sys.argv[1]) if len(sys.argv) > 1 else 1,{more}
)
{_task(g, p, o, K, meta, s)}
'''
        },
        'steps': [STEP],
        'meta': meta,
        'missing': missing,
    }


def _task(g, p, o, K, meta, s):
    """The last lines of the script: what to compute."""
    if g == 'relax':
        more = ', cell=True' if p.get('relax_cell') else ''
        if more and (empty := S.empty_axes(S.from_dict(s))):
            more += f', empty={empty}'  # these rows of the cell stay as they are
        return f'run.relax(largest_force={float(p["fmax"]):g}, steps={int(o.get("max_steps", 60))}{more})  # eV/Angstrom'
    if g == 'elastic':
        at = S.from_dict(s)
        meta['cubic'] = bool(_cubic(s) and _axes_cubic(at))
        meta['patterns'], meta['delta'] = patterns(at, meta['cubic']), float(o.get('strain', 0.006))
        return (
            f'run.elastic(strains={meta["patterns"]}, amplitude={meta["delta"]:g}, largest_force={min(0.001, float(p["fmax"])):g})'
            '  # numbers of xx yy zz yz xz xy'
        )
    if g == 'phonons':
        rows = ',\n    '.join(f'({int(a)}, ({x:.9g}, {y:.9g}, {z:.9g}))' for a, x, y, z in meta['moves'])
        return f'# one atom at a time: its number and where it goes, Angstrom\nrun.displacements([\n    {rows},\n])'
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
    if g == 'optics':
        return _optics(p, o, meta, s)
    path = ',\n    '.join('(' + ', '.join(f'{v:.9g}' for v in k) + ')' for k in K)
    soc = bool(p.get('soc'))
    filled = math.ceil(meta['nel'] / (1 if soc else 2))  # with spin-orbit coupling a state holds one electron
    empty = int(o['empty']) * (1 + soc) if o.get('empty') else max(8 * (1 + soc), round(0.6 * filled))
    more = ', density=True' if g == 'scf' and o.get('density', True) else ''
    more += ', compare=True' if g == 'bands' and soc else ''
    out = f'path = [\n    {path},\n]\nrun.bands(path, empty={empty}, masses={o.get("masses") is not False}{more})'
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


def _optics(p, o, meta, s):
    """The line for the answer to light. What is left out there is chosen by the program."""
    more = [f"directions='{'x' if _cubic(s) else 'xyz'}'"]  # in a cubic crystal all directions are equal
    more += [f'highest={float(o.get("omegamax") or 60):g}', f'broadening={float(o.get("eta") or 0.1):g}']
    if o.get('nbands'):  # counted like in the other programs, with two electrons in a band
        holds = 1 if p.get('soc') else 2
        more.append(f'empty={max(4, (2 * int(o["nbands"]) - math.ceil(meta["nel"])) // holds)}')
    if o.get('scissor') not in (None, ''):
        more.append(f'shift={float(o["scissor"]):g}')
    elif o.get('gap_target'):
        more.append(f'gap={float(o["gap_target"]):g}')
    if o.get('momenta'):
        more.append(f'reach={float(o.get("reach") or REACH):g}')
        if o.get('between'):
            more.append(f'between={float(o["between"]):g}')
    return f'run.optics({", ".join(more)})  # energies in eV'


def collect(folder, job):
    if job['goal'] in builtin_moves.GOALS:
        return gpaw.collect(folder, job)
    q, m = read_json(os.path.join(folder, 'planewave.json'), {}), job.get('meta', {})
    g, o, R = job['goal'], job['params'].get('options') or {}, {}
    holds = 1 if job['params'].get('soc') else 2  # electrons in a state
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
    if q.get('metal') and g in ('scf', 'bands', 'dos', 'optics'):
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
    if x := q.get('edges_without'):
        R['gap_scalar'] = {**{k: x[k] for k in ('vbm', 'cbm', 'direct_gap')}, 'gap': x['cbm'] - x['vbm']}
    for name, e_, n in (
        ('bands', q.get('path_without' if holds == 1 else 'path'), 2),
        ('bands_soc', q.get('path') if holds == 1 else None, 1),
    ):
        if e_ and fermi is not None:
            R[name] = {
                'x': m['x'],
                'ticks': m['ticks'],
                'e': [e_],
                'kpts': m['kpts'],
                'electrons_per_band': n,
            }
    if q.get('basis'):
        fine = dos or q.get('optics') or {}
        R['reduced_basis'] = {
            **q['basis'],
            'mesh': fine.get('mesh'),
            'mesh_momenta': fine.get('momenta'),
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
        k, bands, grid = q['mesh']['k'], [q['mesh']['e']], q['mesh']['grid']
        if q.get('metal'):
            R['fermi'] = fermi_surface.keep(k, bands, fermi, grid, holds, q['electrons'])
        if not R.get('fermi'):
            R['zone'] = valleys.keep(k, bands, valleys.count(bands, q['electrons'], 0, holds), grid, holds)
    if q.get('optics'):
        R['optics'] = q['optics']
    if q.get('film'):
        R['film'] = {**q['film'], 'x': [m['x'][i] for i in m['film_points']], 'ticks': m['ticks']}
    if g == 'relax' and q.get('frames'):
        R['relax'] = {
            'symbols': [a[0] for a in job['structure']['atoms']],
            'frames': q['frames'],
            'target': job['params']['fmax'],
            'cell': bool(job['params'].get('relax_cell')),
        }
        R['converged'] = bool(q.get('relaxed'))
        if q.get('basis_stress_GPa'):  # in the order xx, yy, zz, yz, xz, xy
            R['basis_stress_GPa'] = [q['basis_stress_GPa'][i][j] for i, j in S.VOIGT]
    if g == 'elastic' and q.get('elastic'):
        R['elastic_raw'] = {**{k: m[k] for k in ('patterns', 'delta', 'cubic')}, 'stress': q['elastic']}
        if len(job['structure']['atoms']) > 1:
            R['relaxed'] = bool(q['relaxed'])
    if g == 'phonons' and q.get('phonon_forces'):
        F = np.array(q['phonon_forces'])
        R['phonon_forces'] = {'done': len(F), 'total': len(m['moves'])}
        if len(F) == len(m['moves']):
            supercells.force_constants(folder, job['structure'], m['supercell'], m['displacement'], F)
            R.update(phonons_ready=True, supercell=m['supercell'])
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
