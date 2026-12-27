"""The simple questions with Quantum ESPRESSO. For each of them a function that adds the steps to a Deck and returns what the reader must know, and
below it the reader: the results so far, in the common format of docs/results_format.md."""

import math
import os
import re

import numpy as np
from ase.eos import EquationOfState
from ase.geometry import cell_to_cellpar

from .. import fermi_surface, phase_space, states, stm, valleys
from .. import methods as M
from .. import structures as S
from ..files import read_text
from ..grids import reference_grid
from . import qe_cell, supercells
from .qe_input import RY, bandpath, kp_list, namelist
from .qe_output import (
    WIDTH,
    band_edges,
    cube_profile,
    curves,
    keep_density,
    last_energy,
    last_forces,
    last_moments,
    projections,
    relaxation,
    rested,
    smooth,
    stored,
    written_curves,
)

GPA = 160.21766  # eV/A^3


class Output:
    """The files that a run has written so far."""

    def __init__(self, folder, job):
        self.folder, self.job, self.meta = folder, job, job.get('meta') or {}
        self.s, self.p, self.o = job['structure'], job['params'], job['params'].get('options') or {}

    def path(self, name):
        return os.path.join(self.folder, name)

    def text(self, name):
        return read_text(self.path(name))

    def done(self, name):
        return 'JOB DONE' in self.text(name)

    def xml(self, prefix='studio'):
        """What pw.x stored under this name, in the cell of the job; None before that."""
        return stored(self.folder, prefix, self.meta.get('turn'))


# ---------------------------------------------------------------- one crystal: ground state, bands, density of states


def scf(D):
    D.pw('scf', 'Self-consistent ground state', system={'nbnd': D.bands(8)})
    if D.o.get('density', True):
        D.picture('n', 0, 'Electron density')
        if not D.soc:
            D.picture('elf', 8, 'Electron localisation')
            if D.p.get('spin'):
                D.picture('spin', 6, 'Spin density')
    return {}


def _ground_state(run, x):
    """Energy, forces and moment. x: what pw.x stored."""
    out, text = {}, run.text('scf.out')
    energy, force = last_energy(text), last_forces(text, len(run.s['atoms']))
    if energy is not None:
        out['energy_eV'] = energy
    if force is not None:
        out['forces'] = force.tolist()
    if x:
        out['nelectrons'] = x['nel']
        if x.get('moment') is not None:
            out['total_moment'] = x['moment']
    return out


def _surface_or_valleys(run, x):
    """The Fermi surface of a metal, or the valleys of a crystal with a gap: the bands on the whole grid."""
    if x['fermi'] is None or x['noncolin'] and x.get('moment'):
        return {}
    grid, per = run.p['kpts'], 1 if x['noncolin'] or x['lsda'] else 2
    level = x['fermi'] if x['fermi_by_spin'] is None else x['fermi_by_spin']
    if band_edges(x).get('metal'):
        surface = fermi_surface.keep(x['kfrac'], x['e'], level, grid, per, x['nel'], x['turns'])
        if surface:
            return {'fermi': surface}
    filled = valleys.count(x['e'], x['nel'], level, per)
    return {'zone': valleys.keep(x['kfrac'], x['e'], filled, grid, per, x['turns'])}


def read_scf(run):
    x = run.xml()
    out = _ground_state(run, x)
    if x:
        keep_density(run.folder, run.s, run.meta.get('turn'))
        out.update(gap=band_edges(x), nk_ibz=len(x['kfrac']), **_surface_or_valleys(run, x))
    return out


def bands(D):
    points, x, ticks = bandpath(D.s, D.o.get('npoints', 120), D.o.get('path'))
    D.pw('scf', 'Self-consistent ground state', system={'nbnd': D.bands(4)})
    D.pw(
        'bands',
        'Bands along the path',
        'bands',
        kcard=kp_list(points if D.turn is None else qe_cell.momenta(points, D.turn)),
        system={'nbnd': D.bands(int(D.o.get('empty', 12)))},
    )
    if D.o.get('projections'):
        lists = {'prefix': 'studio', 'outdir': './tmp', 'lsym': False, 'filproj': 'studio'}
        label = 'Which atoms each band sits on'
        D.tool('projwfc.x', 'proj', label, namelist('PROJWFC', lists), mpi=True)
    return {'x': x.tolist(), 'ticks': ticks, 'kpts': np.asarray(points).tolist()}


def read_bands(run):
    x, m = run.xml(), run.meta
    out = _ground_state(run, x)
    if x and len(x['kfrac']) == len(m['x']):  # before that, the file still holds the ground state
        out['gap_path'] = band_edges(x)
        out['bands_soc' if m['soc'] else 'bands'] = {
            'x': m['x'],
            'ticks': m['ticks'],
            'e': x['e'].tolist(),
            'kpts': m['kpts'],
            'electrons_per_band': 1 if x['noncolin'] or x['lsda'] else 2,
        }
    return out


def dos(D):
    coarse = [max(1, int(math.ceil(k * 0.6))) for k in D.p['kpts']]
    D.pw('scf', 'Self-consistent ground state', kpts=coarse)
    system = {
        'nbnd': D.bands(M.empty_bands(D.s, float(D.o.get('emax') or 10))),
        'occupations': 'tetrahedra_opt',
        'smearing': None,
        'degauss': None,
    }
    D.pw('nscf', 'Dense k-points', 'nscf', system=system)
    lists, step = {'prefix': 'studio', 'outdir': './tmp'}, {'DeltaE': 0.02}
    projected = all(q['nwfc'] > 0 for q in D.pp.values())
    if projected:
        text = namelist('PROJWFC', {**lists, 'filpdos': 'studio', 'filproj': 'studio', **step})
        D.tool('projwfc.x', 'proj', 'Projecting the states onto atoms', text, mpi=True)
    else:  # some files carry no atomic orbitals: total density of states only
        D.tool(
            'dos.x', 'dos', 'Counting the states', namelist('DOS', {**lists, 'fildos': 'studio.dos', **step})
        )
    return {'projected': projected}


def read_dos(run):
    x = run.xml()
    out = _ground_state(run, x)
    if not x:
        return out
    gap = band_edges(x)
    out.update(_surface_or_valleys(run, x), gap=gap)
    # Zero: top of the filled bands, or the Fermi level of a metal
    zero = gap['vbm'] if not gap.get('metal') and gap.get('vbm') is not None else x['fermi']
    found = counted(run, x, zero) or sampled(run, x, zero)
    if found:  # projwfc.x: orthonormal atomic orbitals
        out['dos'] = {**found, 'how': 'orbitals', 'ref': float(zero)}
    return out


def counted(run, x, zero):
    """The density of states from the energies and orbitals of all bands, by counting. None if the k-points do not fill the grid."""
    s = run.s
    owned = projections(run.folder, x, [a[0] for a in s['atoms']]) if run.meta.get('projected') else {}
    if owned is None:
        return None

    def whole(y):
        return phase_space.unfold(s['cell'], s['atoms'], x['kfrac'], y, run.p['kpts'], turns=x['turns'])

    spins = [whole(e) for e in x['e']]
    if any(e is None for e in spins):
        return None
    each = 1 if x['noncolin'] or x['lsda'] else 2  # electrons in one state
    # Above the lowest point of the last band, some states would be missing
    high = min(zero + float(run.o.get('emax') or 10), x['e'][..., -1].min())
    width = float(run.o.get('width') or WIDTH)
    found = [
        states.density(e, {k: whole(v[i]) for k, v in owned.items()}, x['e'].min() - 1, high, width)
        for i, e in enumerate(spins)
    ]
    parts = {k: each * sum(f[2][k] for f in found) for k in owned}
    return curves(found[0][0], zero, [each * f[1] for f in found], parts)


def sampled(run, x, zero):
    """The density of states as projwfc.x or dos.x wrote it, for runs without the projections of every state. The programs evaluate it at
    single energies, so that levels narrower than the step come out too high or too low."""
    found = written_curves(run.folder, len(x['e']), run.meta.get('projected'))
    if found is None:
        return None
    energy, total, parts = found
    step, width = float(np.diff(energy).mean()), float(run.o.get('width') or WIDTH)
    here = energy <= min(zero + float(run.o.get('emax') or 10), x['e'][..., -1].min())

    def seen(y):
        return smooth(y, step, width)[here]

    return curves(energy[here], zero, [seen(y) for y in total], {k: seen(y) for k, y in parts.items()})


# ---------------------------------------------------------------- the crystal at rest, larger and smaller, and strained


def relax(D):
    if not D.p.get('relax_cell'):
        D.pw('relax', 'Relaxation', 'relax')
        return {}
    # Empty space has no size of its own; checks.validate() lets only flat layers through
    flat = S.layer_height(S.from_dict(D.s))
    D.pw('relax', 'Relaxation', 'vc-relax', cell={'cell_dofree': '2Dxy' if flat else None})
    # pw.x itself repeats the ground state with the plane waves of the final cell at the end
    return {'fresh': True}


def read_relax(run):
    out, text = {}, run.text('relax.out')
    if not text:
        return out
    steps = relaxation(run.job, text)
    if steps:
        out.update(relax=steps, energy_eV=steps['frames'][-1]['e'])
    if 'bfgs converged' in text or 'End of BFGS' in text:
        out['converged'] = 'bfgs converged' in text
    x = run.xml()
    if x and 'JOB DONE' in text:
        out['gap'] = band_edges(x)
    return out


def converge(D):
    grid = [int(v) for v in D.p['kpts']]
    cutoffs = D.o.get('ecuts') or [round(D.p['ecut'] * r / 25) * 25 for r in (0.6, 0.8, 1.0, 1.2, 1.4)]
    grids = D.o.get('kgrids') or sorted(
        {tuple(max(1, round(v * r)) if v > 1 else 1 for v in grid) for r in (0.5, 0.75, 1.0, 1.25, 1.5)}
    )
    system, usual = {'nbnd': D.bands(4)}, D.ecut
    for i, v in enumerate(cutoffs):
        D.ecut = v / RY
        D.pw(f'ecut{i}', f'Cutoff {v:g} eV', prefix=f'e{i}', system=system)
    D.ecut = usual
    for i, v in enumerate(grids):
        label = 'k-points ' + ' x '.join(map(str, v))
        D.pw(f'kpts{i}', label, kpts=v, prefix=f'k{i}', system=system)
    return {'ecuts': [float(v) for v in cutoffs], 'kgrids': [list(map(int, v)) for v in grids]}


def read_converge(run):
    def row(name, value):
        x = run.xml(name[0] + name[4:]) if run.done(name + '.out') else None
        return x and [value, x['energy'] / len(run.s['atoms']), band_edges(x)['gap'], len(x['kfrac'])]

    def rows(name, values):
        return [x for i, v in enumerate(values) if (x := row(f'{name}{i}', v))]

    return {'converge': {'ecut': rows('ecut', run.meta['ecuts']), 'kpts': rows('kpts', run.meta['kgrids'])}}


def eos(D):
    r = float(D.o.get('range', 0.04))
    scales = np.linspace(1 - r, 1 + r, int(D.o.get('npoints', 7)))
    for i, x in enumerate(scales):
        larger = {'cell': (np.array(D.s['cell']) * x).tolist(), 'atoms': D.s['atoms']}
        D.pw(f'vol{i}', f'Lattice scaled by {x:.3f}', s=larger, prefix=f'v{i}')
    return {'scales': scales.tolist()}


def read_eos(run):
    cell, scales = np.array(run.s['cell']), run.meta['scales']
    volume, V, E, moments = abs(np.linalg.det(cell)), [], [], []
    for i, x in enumerate(scales):
        text = run.text(f'vol{i}.out')
        energy = last_energy(text)
        if energy is not None:
            E.append(energy)
            V.append(volume * x**3)
            moments.append(last_moments(text))
    out = {'eos': {'V': V, 'E': E}}
    if moments and None not in moments:
        out['eos']['moments'] = moments
    if len(V) < len(scales):
        return out
    v0, e0, bulk = EquationOfState(V, E, eos='birchmurnaghan').fit()
    r = (v0 / volume) ** (1 / 3)
    out['eos'].update(
        V0=float(v0),
        E0=float(e0),
        B_GPa=float(bulk * GPA),
        scale=float(r),
        cellpar=(cell_to_cellpar(cell) * [r, r, r, 1, 1, 1]).tolist(),
        inside=bool(min(V) < v0 < max(V)),
        natoms=len(run.s['atoms']),
    )
    out['energy_eV'] = float(e0)
    return out


def elastic(D):
    ways, size = S.strains(S.from_dict(D.s)), float(D.o.get('strain', 0.006))
    inner = len(D.s['atoms']) > 1  # atoms that can move against each other
    control = {'tstress': True, **({'forc_conv_thr': 1e-4} if inner else {})}
    for way in ways:
        for sign, tag in ((1, 'p'), (-1, 'm')):
            e = np.zeros((3, 3))
            a, b = S.VOIGT[way]
            e[a, b] += sign * size / 2
            e[b, a] += sign * size / 2
            strained = {'cell': (np.array(D.s['cell']) @ (np.eye(3) + e)).tolist(), 'atoms': D.s['atoms']}
            D.pw(
                f'strain{way}{tag}',
                f'Strain {["xx", "yy", "zz", "yz", "xz", "xy"][way]} {sign * size:+.3f}',
                'relax' if inner else 'scf',
                s=strained,
                prefix=f's{way}{tag}',
                control=control,
            )
    return {'patterns': ways, 'delta': size, 'cubic': len(ways) == 2}


def _last_stress(text):
    """The last stress in an output of pw.x: xx, yy, zz, yz, xz, xy in GPa, tension positive. The
    program prints minus that, in kbar."""
    found = re.findall(r'total\s+stress.*?P=.*?\n((?:\s*-?[\d.]+.*\n){3})', text)
    if not found or 'JOB DONE' not in text:
        return None
    a = -np.array([line.split()[3:6] for line in found[-1].strip().splitlines()], float) / 10
    return [a[i] for i in ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))]


def read_elastic(run):
    m = run.meta
    texts = {(way, tag): run.text(f'strain{way}{tag}.out') for way in m['patterns'] for tag in 'pm'}
    stress = {f'{way}{"+" if tag == "p" else "-"}': _last_stress(t) for (way, tag), t in texts.items()}
    out = {'elastic_raw': {k: m[k] for k in ('patterns', 'delta', 'cubic')}}
    out['elastic_raw']['stress'] = {k: v for k, v in stress.items() if v}
    ends = [rested(t) for t in texts.values()]
    if None not in ends and len(run.s['atoms']) > 1:
        out['relaxed'] = all(ends)
    return out


def phonons(D):
    n, by = [int(v) for v in (D.o.get('supercell') or [2, 2, 2])], float(D.o.get('displacement', 0.02))
    cell, moves = supercells.displaced(D.s, n, by)
    for i, move in enumerate(moves):
        D.pw(
            f'disp{i}',
            f'Displacement {i + 1} of {len(moves)} ({len(cell["atoms"])} atoms)',
            s=supercells.moved(cell, move),
            kpts=[max(1, math.ceil(k / v)) for k, v in zip(D.p['kpts'], n)],
            prefix=f'd{i}',
            electrons={'conv_thr': 1e-10 * len(cell['atoms'])},
        )
    return {'supercell': n, 'ndisp': len(moves), 'displacement': by}


def read_phonons(run):
    m, F = run.meta, []
    for i in range(m['ndisp']):
        x = run.xml(f'd{i}')
        if x is None or 'forces' not in x or not run.done(f'disp{i}.out'):
            break
        F.append(x['forces'] - x['forces'].mean(0))
    out = {'phonon_forces': {'done': len(F), 'total': m['ndisp']}}
    if len(F) == m['ndisp']:
        supercells.force_constants(run.folder, run.s, m['supercell'], m['displacement'], F)
        out.update(phonons_ready=True, supercell=m['supercell'])
    return out


# ---------------------------------------------------------------- slabs and interfaces, next to the crystals they are made of


def _with_crystals(D, crystals, label, **more):
    """crystals: {name: (crystal, label)}. The average potential of each of them, and of the large cell, puts their levels on one scale."""
    for name, (crystal, text) in crystals.items():
        grid, system = reference_grid(D.job, crystal['cell']), {'nbnd': D.bands(4, crystal)}
        D.pw(name, text, s=crystal, kpts=grid, prefix=name, system=system)
        D.picture(name + '_v', 11, f'Average potential of {text}', name, name)
    kind = 'relax' if D.o.get('relax') else 'scf'
    more['system'] = {'nbnd': D.bands(8), **more.get('system', {})}
    D.pw('cell', label, kind, prefix='cell', **more)
    D.picture('cell_v', 11, 'Average potential', 'cell', 'cell')
    extra = D.job.get('extra') or {}
    return {k: extra[k] for k in ('info', 'period', 'nameA', 'nameB') if k in extra}


def slab(D):
    extra, more = D.job['extra'], {}
    info = extra.get('info') or {}
    if not info.get('even', True):
        room = D.s['cell'][2][2] - info['thickness']
        more['control'], more['system'] = stm.dipole({'slab': D.s, 'room': room})
    return _with_crystals(D, {'bulk': (extra['bulk_reference'], 'Bulk reference')}, 'Slab', **more)


def interface(D):
    x = D.job['extra']
    crystals = {
        'bulk_a': (x['refA'], f'Bulk {x["nameA"]}'),
        'bulk_b': (x['refB'], f'Bulk {x["nameB"]} (strained to match)'),
    }
    return _with_crystals(D, crystals, 'Interface cell')


def _levels(run, name):
    """The band edges of a reference crystal against its own average potential, or None before it is done."""
    x, file = run.xml(name), run.path(name + '.cube')
    if x is None or not os.path.exists(file):
        return None
    e, mean = band_edges(x), float(cube_profile(file)[1].mean())
    top, bottom = (e[k] if e.get(k) is not None else e['fermi'] for k in ('vbm', 'cbm'))
    return {**e, 'energy': x['energy'], 'v_mean': mean, 'vbm_rel': top - mean, 'cbm_rel': bottom - mean}


def _large_cell(run, about):
    """Energy, gap, atoms and average potential of the slab or the interface. about: what the picture must know of it."""
    x, file = run.xml('cell'), run.path('cell.cube')
    if x is None or not os.path.exists(file):
        return {}
    z, v = cube_profile(file)
    heights = x['positions'][:, 2] % x['cell'][2, 2]
    out = {
        'energy_eV': x['energy'],
        'gap': band_edges(x),
        'symbols': x['symbols'],
        'positions': x['positions'].tolist(),
        'profile': {'z': z.tolist(), 'v': v.tolist(), 'atoms_z': heights.tolist(), **about},
    }
    if 'forces' in x:
        out['forces'] = x['forces'].tolist()
    rest = rested(run.text('cell.out'))
    return out if rest is None else {**out, 'relaxed': rest}


def _crystals(run, *names):
    return {n: found for n in names if (found := _levels(run, n))}


def read_slab(run):
    even = (run.meta.get('info') or {}).get('even', True)
    return {**_crystals(run, 'bulk'), **_large_cell(run, {'period': run.meta['period'], 'even': even})}


def read_interface(run):
    about = {k: run.meta['info'][k] for k in ('periodA', 'periodB', 'zA', 'zB')}
    return {**_crystals(run, 'bulk_a', 'bulk_b'), **_large_cell(run, about)}
