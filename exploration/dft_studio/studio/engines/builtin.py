"""The built-in engine: the plane-wave program in studio/planewave, which needs nothing but Python with numpy, scipy and spglib. Functionals beyond
those written out in it come from the library libxc.

A run folder gets a copy of the program, so that it can be repeated later or on another computer exactly as it was."""

import math
import os

import numpy as np
from ase.eos import EquationOfState
from ase.geometry import cell_to_cellpar

from .. import config, fermi_surface, valleys
from .. import methods as M
from .. import structures as S
from ..files import read_json
from ..planewave import functionals, library
from . import builtin_moves, gpaw, supercells
from .gpaw_pieces import rows_text
from .gpaw_transport import SPACING, WINDOW
from .qe_input import bandpath
from .qe_output import WIDTH, smooth
from .upf import choose_pseudos, hubbard

REACH = 8.0  # 1/Angstrom: largest momentum of the loss function, unless told otherwise
BERRY = {'reach': (0.1, 0.08), 'spacing': (0.01, 0.005)}  # 1/bohr, for a crystal and for a single layer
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
    'transport',
    'topology',
    'berry',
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
    if p.get('spin') and p.get('soc'):
        return 'The built-in engine has spin-orbit coupling or magnetic moments, not both together.'
    if p.get('functional'):
        if not M.functional_of(p)['builtin']:
            return f'The built-in engine does not have {M.functional_of(p)["name"]}.'
        try:
            os.environ.update(libraries())
            functionals.functional(functional_name(p), bool(p.get('spin')))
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
    els, soc = builtin_moves.elements(job), bool(p.get('soc'))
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
        s, moves = supercells.displaced({**s, 'moments': M.initial_moments(s, p)}, n, by)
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
    if (start := M.initial_moments(s, p)) is not None and g not in builtin_moves.GOALS:
        more.append(('moments', [float(x) for x in start], '  # what the atoms start with, Bohr magnetons'))
    if p.get('spin') and p.get('unpaired'):
        note = '  # so many more electrons with spin up than with spin down'
        if g in builtin_moves.GOALS:
            more.append(('unpaired', True, '  # the sum of the starting moments stays as it is'))
        else:  # in a supercell those of every copy
            more.append(('unpaired', int(p['unpaired']) * math.prod(meta.get('supercell', [1])), note))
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
    cell={rows_text(s['cell'], ' ' * 10)},  # Angstrom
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
        meta['patterns'], meta['delta'] = S.strains(at), float(o.get('strain', 0.006))
        meta['cubic'] = len(meta['patterns']) == 2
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
    if g == 'transport':
        window, spacing = float(o.get('window') or WINDOW), float(o.get('spacing') or SPACING)
        flat = S.vacuum_axis(S.from_dict(s))
        across = '' if flat is None else f', flat={flat}'
        return f'run.transport(window={window:g}, spacing={spacing:g}{across})  # eV, 1/bohr'
    if g == 'topology':
        flat = S.vacuum_axis(S.from_dict(s))
        more = '' if flat is None else f', layer={flat}'
        more += ', wind=True' if o.get('route') == 'both' else ''
        return f'run.topology(spacing={float(o.get("spacing") or 0.15):g}{more})  # 1/Angstrom'
    path = ',\n    '.join('(' + ', '.join(f'{v:.9g}' for v in k) + ')' for k in K)
    if g == 'berry':
        flat = S.vacuum_axis(S.from_dict(s))
        more = '' if flat is None else f', layer={flat}'
        reach, spacing = (float(o.get(name) or usual[flat is not None]) for name, usual in BERRY.items())
        return (
            f'path = [\n    {path},\n]\nrun.berry(path, reach={reach:g}, spacing={spacing:g}{more})  # 1/bohr'
        )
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
    # In a cubic crystal all directions are equal
    more = [f"directions='{'x' if S.is_cubic(S.from_dict(s)) else 'xyz'}'"]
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


class _Finished:
    """A run of the engine: what it wrote (`q`), what was asked (`job`), and `m`, what was laid down when its files were written.

    Each method returns one group of entries of results.json, empty where the run has nothing of the kind."""

    def __init__(self, folder, job):
        self.folder, self.job = folder, job
        self.q, self.m = read_json(os.path.join(folder, 'planewave.json'), {}), job.get('meta', {})
        self.goal, self.params, self.atoms = job['goal'], job['params'], job['structure']['atoms']
        self.spins = 2 if self.params.get('spin') else 1
        self.holds = 1 if self.params.get('soc') or self.spins == 2 else 2  # electrons in a state
        self.metal, self.edges, self.dos = (self.q.get(k) for k in ('metal', 'edges', 'dos'))
        self.fermi = (self.dos or {}).get('fermi', self.q.get('fermi'))

    def numbers(self):
        """What is taken over as it is."""
        names = {
            'energy_eV': 'energy_eV',
            'electrons': 'nelectrons',
            'forces': 'forces',
            'converge': 'converge',
            'total_moment': 'total_moment',
            'moments': 'magnetic_moments',
        }
        out = {name: self.q[k] for k, name in names.items() if self.q.get(k) is not None}
        if self.q.get('kpts'):
            out['nk_ibz'] = len(self.q['kpts'])
        out.update(
            {
                k: self.q[k]
                for k in ('mass_stencil', 'optics', 'transport', 'topology', 'patches')
                if self.q.get(k)
            }
        )
        return out

    def gap(self):
        out, e, x = {}, self.edges, self.q.get('edges_without')
        if self.metal and self.goal in ('scf', 'bands', 'dos', 'optics', 'transport', 'topology', 'berry'):
            out['gap'] = {'metal': True, 'gap': 0.0, 'fermi': self.fermi}
        elif e:
            gap = e['cbm'] - e['vbm']
            out['gap'] = {
                **{k: e[k] for k in ('vbm', 'cbm', 'direct_gap', 'k_vbm', 'k_cbm')},
                'gap': gap,
                'direct': gap > e['direct_gap'] - 1e-3,
                'metal': gap < 1e-3,
                'fermi': e['vbm'],
                'whole_zone': True,
            }
        if x:  # without spin-orbit coupling
            out['gap_scalar'] = {
                **{k: x[k] for k in ('vbm', 'cbm', 'direct_gap')},
                'gap': x['cbm'] - x['vbm'],
            }
        return out

    def bands(self):
        """Along the lines of the band structure, with and without spin-orbit coupling, and of a film as a function of the momentum in it."""
        found = {'bands': (self.q.get('path'), self.holds)}
        if self.params.get('soc'):
            found = {'bands': (self.q.get('path_without'), 2), 'bands_soc': (self.q.get('path'), 1)}
        out = {
            name: {
                **{k: self.m[k] for k in ('x', 'ticks', 'kpts')},
                'e': e if self.spins == 2 else [e],
                'electrons_per_band': n,
            }
            for name, (e, n) in found.items()
            if e and self.fermi is not None
        }
        if self.q.get('film'):
            x = [self.m['x'][i] for i in self.m['film_points']]
            out['film'] = {**self.q['film'], 'x': x, 'ticks': self.m['ticks']}
        return out

    def basis(self):
        if not self.q.get('basis'):
            return {}
        fine = self.dos or self.q.get('optics') or {}
        return {
            'reduced_basis': {
                **self.q['basis'],
                'mesh': fine.get('mesh'),
                'mesh_momenta': fine.get('momenta'),
            }
        }

    def density_of_states(self):
        if not self.dos or not (self.metal or self.edges):
            return {}
        zero, x = self.fermi if self.metal else self.edges['vbm'], np.array(self.dos['e'])
        width = float((self.params.get('options') or {}).get('width') or WIDTH)
        curves = [
            smooth(np.array(y), x[1] - x[0], width) for y in self.dos.get('spins') or [self.dos['total']]
        ]
        e, total = np.round(x - zero, 4)[::2].tolist(), [np.round(y, 4)[::2].tolist() for y in curves]
        return {'dos': {'e': e, 'total': total, 'parts': {}, 'how': 'none', 'ref': zero}}

    def zone(self):
        """The bands on a grid over the whole zone: the Fermi surface of a metal, else the valleys."""
        if not self.q.get('mesh'):
            return {}
        k, e, grid = (self.q['mesh'][name] for name in ('k', 'e', 'grid'))
        bands = e if self.spins == 2 else [e]
        n, holds, out = self.q['electrons'], self.holds, {}
        if self.metal:
            out['fermi'] = fermi_surface.keep(k, bands, self.fermi, grid, holds, n)
        if not out.get('fermi'):
            middle = (self.edges['vbm'] + self.edges['cbm']) / 2 if self.edges else 0
            out['zone'] = valleys.keep(k, bands, valleys.count(bands, n, middle, holds), grid, holds)
        return out

    def relaxation(self):
        if self.goal != 'relax' or not self.q.get('frames'):
            return {}
        out = {
            'relax': {
                'symbols': [a[0] for a in self.atoms],
                'frames': self.q['frames'],
                'target': self.params['fmax'],
                'cell': bool(self.params.get('relax_cell')),
            },
            'converged': bool(self.q.get('relaxed')),
        }
        stress = self.q.get('basis_stress_GPa')
        if stress:  # in the order xx, yy, zz, yz, xz, xy
            out['basis_stress_GPa'] = [stress[i][j] for i, j in S.VOIGT]
        return out

    def elastic(self):
        if self.goal != 'elastic' or not self.q.get('elastic'):
            return {}
        kept = {k: self.m[k] for k in ('patterns', 'delta', 'cubic')}
        out = {'elastic_raw': {**kept, 'stress': self.q['elastic']}}
        if len(self.atoms) > 1:
            out['relaxed'] = bool(self.q['relaxed'])
        return out

    def phonons(self):
        if self.goal != 'phonons' or not self.q.get('phonon_forces'):
            return {}
        F, m = np.array(self.q['phonon_forces']), self.m
        out = {'phonon_forces': {'done': len(F), 'total': len(m['moves'])}}
        if len(F) == len(m['moves']):
            s = {**self.job['structure'], 'moments': M.initial_moments(self.job['structure'], self.params)}
            supercells.force_constants(self.folder, s, m['supercell'], m['displacement'], F)
            out.update(phonons_ready=True, supercell=m['supercell'])
        return out

    def equation_of_state(self):
        if self.goal != 'eos' or not self.q.get('volumes'):
            return {}
        V, E = self.q['volumes'], self.q['energies']
        out = {'eos': {'V': V, 'E': E}}
        if self.q.get('volume_moments'):
            out['eos']['moments'] = self.q['volume_moments']
        if len(V) == len(self.m['scales']):
            cell = np.array(self.job['structure']['cell'])
            v0, e0, b0 = EquationOfState(V, E, eos='birchmurnaghan').fit()
            r = (v0 / abs(np.linalg.det(cell))) ** (1 / 3)
            out['eos'].update(
                V0=float(v0),
                E0=float(e0),
                B_GPa=float(b0 * 160.21766),
                scale=float(r),
                cellpar=(cell_to_cellpar(cell) * [r, r, r, 1, 1, 1]).tolist(),
                inside=bool(min(V) < v0 < max(V)),
                natoms=len(self.atoms),
            )
            out['energy_eV'] = float(e0)
        return out


def collect(folder, job):
    if job['goal'] in builtin_moves.GOALS:
        return gpaw.collect(folder, job)
    f, out = _Finished(folder, job), {}
    parts = (
        f.numbers,
        f.gap,
        f.bands,
        f.basis,
        f.density_of_states,
        f.zone,
        f.relaxation,
        f.elastic,
        f.phonons,
        f.equation_of_state,
    )
    for part in parts if f.q else ():
        out.update(part())
    return out
