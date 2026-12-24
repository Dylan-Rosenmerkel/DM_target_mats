"""Quantum ESPRESSO jobs that need several programs in a row: Wannier functions (pw2wannier90 + wannier90), vibrations and dielectric response from
perturbation theory (ph.x + q2r.x), and the loss function at finite momentum from time-dependent perturbation theory (turbo_eels.x).

The build functions add steps to a qe.Deck and return the metadata that the matching collect function needs."""

import glob
import json
import math
import os
import re

import numpy as np

from ..files import read_text
from ..structures import for_phonopy
from . import wannier as W

RY, BOHR = 13.605693123, 0.529177210903


def _namelist(name, d):
    from .qe import _nl

    return _nl(name, d)


# ---------------------------------------------------------------- Wannier functions
PREPARE = '''"""{title}: chooses the energy windows from the band energies and writes the inputs of wannier90 and pw2wannier90. Written by DFT Studio.

Run after the nscf step:   python3 prepare.py   (needs numpy)"""
import json
import xml.etree.ElementTree as ET

import numpy as np

NUM_WANN, NUM_BANDS = {num_wann}, {num_bands}
FIRST, NOCC = {first}, {nocc}                      # lowest bands left out, filled bands
FROZ_MAX = {froz_max}                      # eV above the valence band top; None: chosen from the bands
ORBITALS, SPINORS = {orbitals}, {spinors}
GRID = {grid}
PROJECTIONS = {projections!r}            # starting orbitals in the notation of wannier90; empty: found automatically
ATOMS, LEAVE = {atoms}, {leave!r}            # start from the atomic orbitals of the pseudopotentials, without these; False: from the states themselves (SCDM)
KEEP = {keep}                      # leave the orbitals on their atoms instead of making them as small as possible
CELL = {cell}
SYMBOLS = {symbols}
POSITIONS = {positions}
{windows}

points = [[i / GRID[0], j / GRID[1], k / GRID[2]] for i in range(GRID[0]) for j in range(GRID[1]) for k in range(GRID[2])]
root = ET.parse('tmp/studio.xml').getroot()
E = np.array([np.array(e.text.split(), float) for e in root.iterfind('output/band_structure/ks_energies/eigenvalues')]) * 27.211386246
window = windows(E, NOCC, NUM_WANN, NUM_BANDS, FIRST, FROZ_MAX)
write_win('wannier.win', CELL, SYMBOLS, POSITIONS, GRID, points, NUM_WANN, NUM_BANDS, window, ORBITALS, SPINORS, PROJECTIONS, KEEP)
extra = [f'exclude_bands = 1-{{FIRST}}'] if FIRST else []
total = E.shape[1]
if total > FIRST + NUM_BANDS:
    extra = [f"exclude_bands = {{f'1-{{FIRST}},' if FIRST else ''}}{{FIRST + NUM_BANDS + 1}}-{{total}}"]
if not PROJECTIONS:
    extra.append('auto_projections = .true.')
with open('wannier.win', 'a') as f:
    f.write('\\n'.join(extra) + '\\n')
with open('window.json', 'w') as f:
    json.dump(window, f)
atoms = "  atom_proj = .true.\\n" + (f"  atom_proj_exclude = {{LEAVE}}\\n" if LEAVE else '')
start = '' if PROJECTIONS else atoms if ATOMS else "  scdm_proj = .true.\\n  scdm_entanglement = 'isolated'\\n" if window['isolated'] else (
    f"  scdm_proj = .true.\\n  scdm_entanglement = 'erfc'\\n  scdm_mu = {{window['scdm_mu']:.6f}}\\n  scdm_sigma = {{window['scdm_sigma']:.6f}}\\n")
# the drawings of the orbitals need a point every 0.3 A at most: the full grid of the calculation would only make them slow
n = root.find('output/basis_set/fft_smooth').attrib
n = np.array([int(n[x]) for x in ('nr1', 'nr2', 'nr3')])
step = max(f for f in (1, 2, 3, 4) if f == 1 or not (n % f).any() and (np.linalg.norm(CELL, axis=1) / n * f).max() < 0.3)
thin = f"  reduce_unk = .true.\\n  reduce_unk_factor = {{step}}\\n" if ORBITALS and step > 1 else ''
with open('overlaps.in', 'w') as f:
    f.write("&INPUTPP\\n  prefix = 'studio'\\n  outdir = './tmp'\\n  seedname = 'wannier'\\n  write_amn = .true.\\n  write_mmn = .true.\\n"
            f"{{'  write_spn = .true.' + chr(10) + '  spn_formatted = .true.' + chr(10) if SPINORS else ''}}"
            f"  write_unk = .{{str(ORBITALS).lower()}}.\\n{{thin}}{{start}}/\\n")
print('window', window)
'''


WINDOW = '''"""{title}: settles which states take part, by how much of the atomic orbitals they hold. Written by DFT Studio.

Run after pw2wannier90.x:   python3 window.py   (needs numpy)"""
import glob
import json
import os

import numpy as np

{settle}

with open('window.json') as f:
    window = settle(json.load(f), fixed={fixed})
with open('window.json', 'w') as f:
    json.dump(window, f)
print('window', window)
'''


def _script(name, label):
    return {
        'name': name,
        'label': label,
        'cmd': ['@studio', name + '.py'],
        'out': name + '.out',
        'kind': 'script',
    }


def build_wannier(D, job, nel, bands):
    """`bands` is qe.bandpath(...): k-points, distances and labels of the comparison path."""
    electrons = {e: q['z_valence'] for e, q in D.pp.items()}
    s = job['structure']
    n = W.plan(job, nel, electrons, spinors=D.soc)
    total = max(n['first'] + n['num_bands'], n['nocc'] + 4)
    leave = None
    if n['start'] == 'atoms' and not n['projections']:
        from .qe import atomic_shells

        shells = [q for a in s['atoms'] for q in atomic_shells(D.pp[a[0]]['path'], D.soc)]
        chosen = W.choose(shells, n['num_wann'])
        if chosen is not None:
            ends = np.cumsum([q[1] for q in shells])
            leave = [
                j + 1 for i, q in enumerate(shells) if i not in chosen for j in range(ends[i] - q[1], ends[i])
            ]
    points = W.grid_points(n['grid'])
    card = f'K_POINTS crystal\n{len(points)}\n' + ''.join(
        '  ' + ' '.join(f'{v:12.8f}' for v in k) + f' {1 / len(points):.10f}\n' for k in points
    )
    fixed = {'occupations': 'fixed', 'smearing': None, 'degauss': None}
    D.pw('scf', 'Self-consistent ground state', system={'nbnd': total})
    D.pw(
        'nscf',
        'Bloch states on the full grid',
        'nscf',
        kcard=card,
        system=dict(fixed, nbnd=total, nosym=True, noinv=True),
    )
    keep = ('first', 'nocc', 'num_wann', 'num_bands', 'orbitals', 'froz_max', 'keep')
    D.files['prepare.py'] = PREPARE.format(
        title=job['name'],
        grid=tuple(n['grid']),
        spinors=D.soc,
        projections=n['projections'],
        atoms=leave is not None,
        leave=', '.join(map(str, leave or [])),
        cell=np.round(s['cell'], 10).tolist(),
        symbols=[a[0] for a in s['atoms']],
        positions=[[round(float(v), 10) for v in a[1:4]] for a in s['atoms']],
        windows=W.WINDOWS.strip('\n'),
        **{k: n[k] for k in keep},
    )
    D.steps.append(_script('prepare', 'Choosing the energy window'))
    D.steps.append(W.step('neighbours', 'Neighbours of every k-point', ['-pp']))
    D.steps.append(
        {
            'name': 'overlaps',
            'label': 'Overlaps between k-points',
            'cmd': ['@qe/pw2wannier90.x', '-in', 'overlaps.in'],
            'out': 'overlaps.out',
            'mpi': True,
            'kind': 'tool',
        }
    )
    if leave is not None:
        D.files['window.py'] = WINDOW.format(
            title=job['name'], settle=W.SETTLE.strip('\n'), fixed=n['froz_max'] is not None
        )
        D.steps.append(_script('window', 'Choosing the states that take part'))
    D.steps.append(W.step('wannier', 'Localising the orbitals'))
    if n['keep']:
        D.files['symmetry.py'], again = W.symmetry(job, n['grid'])
        D.steps.append(again)
    if D.soc:
        D.files['spin.py'] = W.SPIN.replace('{title}', job['name'])
        D.steps.append(_script('spin', 'Spin of the orbitals'))
    K, x, ticks = bands
    from .qe import kp_list

    D.pw(
        'bands',
        'Bands along the path, for comparison',
        'bands',
        kcard=kp_list(K),
        system={'nbnd': total},
    )
    return {'plan': n, 'x': x.tolist(), 'ticks': ticks, 'kpts': np.asarray(K).tolist()}


def collect_wannier(folder, job):
    from .qe import _xml, edges

    m, R = job['meta'], {}
    window = None
    with_window = read_text(os.path.join(folder, 'window.json'))
    if with_window:
        window = json.loads(with_window)
    x, dft = _xml(folder, 'studio'), None
    if x and len(x['kfrac']) == len(m['x']) and 'JOB DONE' in read_text(os.path.join(folder, 'bands.out')):
        e = re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', read_text(os.path.join(folder, 'scf.out')))
        if e:
            R['energy_eV'] = float(e[-1]) * RY
        R['gap_path'] = edges(x)
        dft = {'x': m['x'], 'ticks': m['ticks'], 'kpts': m['kpts'], 'e': x['e'][0].tolist()}
        R['bands_soc' if m['soc'] else 'bands'] = dict(
            dft, e=x['e'].tolist(), electrons_per_band=1 if x['noncolin'] else 2
        )
    w = W.collect(folder, job['structure'], dft, window, m['plan']['first'])
    if w:
        R['wannier'] = w
    return R


# ---------------------------------------------------------------- vibrations and dielectric response
STRIP = '''"""Takes the dielectric constant and the Born charges out of the dynamical matrix at Gamma, so that q2r.x writes plain force constants.
The long-range electric part is put back by phonopy when the vibrations are interpolated. Written by DFT Studio."""
import glob

for name in glob.glob('studio.dyn*'):
    with open(name) as f:
        text = f.read()
    a = text.find('Dielectric Tensor:')
    b = text.find('Diagonalizing the dynamical matrix')
    if 0 < a < b:
        text = text[:text.rfind('\\n', 0, a) + 1] + text[text.rfind('\\n', 0, b) + 1:]
    with open(name.replace('studio.dyn', 'plain.dyn'), 'w') as f:
        f.write(text)
print('done')
'''


def build_dfpt(D, job, nel):
    o = job['params'].get('options') or {}
    q = [max(1, int(v)) for v in o.get('qgrid') or [2, 2, 2]]
    fields = bool(o.get('fields', True))
    if fields and abs(nel / 2 - round(nel / 2)) > 1e-3:
        raise ValueError(
            'An odd number of electrons cannot be an insulator, so there is no response to a static field.'
        )
    system = {'occupations': 'fixed', 'smearing': None, 'degauss': None} if fields else {}
    D.pw('scf', 'Self-consistent ground state', system=system, electrons={'conv_thr': 1e-11})
    k_points = D.steps[-1]['pools']
    D.dispersion_hessian()
    ph = {
        'prefix': 'studio',
        'outdir': './tmp',
        'fildyn': 'studio.dyn',
        'ldisp': True,
        'nq1': q[0],
        'nq2': q[1],
        'nq3': q[2],
        'tr2_ph': float(o.get('tr2_ph') or 1e-14),
        'alpha_mix(1)': float(o.get('mixing') or 0.7),
    }
    if fields:
        ph['epsil'] = True
    D.files['ph.in'] = f'{job["name"]}\n' + _namelist('INPUTPH', ph)
    D.steps.append(
        {
            'name': 'ph',
            'label': 'Response to atomic displacements' + (' and electric fields' if fields else ''),
            'cmd': ['@qe/ph.x', '-in', 'ph.in'],
            'out': 'ph.out',
            'mpi': True,
            'pools': k_points,
            'kind': 'tool',
        }
    )
    D.files['strip.py'] = STRIP
    D.steps.append(_script('strip', 'Separating the electric part'))
    D.tool(
        'q2r.x',
        'q2r',
        'Force constants between atoms',
        _namelist('INPUT', {'fildyn': 'plain.dyn', 'zasr': 'no', 'flfrc': 'studio.fc'}),
    )
    return {'qgrid': q, 'fields': fields}


def _tensor(lines):
    return [[float(v) for v in l.split()[:3]] for l in lines]


def read_dyn(text, natoms):
    """(eps_inf 3x3, Born charges [atom][field direction][displacement direction]) from a dynamical-matrix file, or (None, None)."""
    i = text.find('Dielectric Tensor:')
    j = text.find('Effective Charges E-U:')
    if i < 0 or j < 0:
        return None, None
    eps = _tensor([l for l in text[i:j].splitlines()[1:] if l.strip()][:3])
    end = text.find('Effective Charges U-E', j)
    rows = [
        l for l in text[j : end if end > 0 else None].splitlines()[1:] if len(l.split()) == 3 and '#' not in l
    ]
    return eps, [_tensor(rows[3 * k : 3 * k + 3]) for k in range(natoms)]


def ph_progress(text):
    """(finished, total) atomic displacement patterns of a running ph.x, over all momenta."""
    total = re.search(r'\(\s*(\d+)\s*q-points\)', text) or re.search(
        r'Dynamical matrices for .*?\n\n\s*\(\s*(\d+)', text, re.S
    )
    nq = int(total[1]) if total else 1
    parts = re.split(r'Calculation of q =', text)[1:]
    done = 0.0
    for k, part in enumerate(parts):
        n = len(re.findall(r'Representation\s+\d+\s+\d+ modes', part)) or 1
        got = len(re.findall(r'Convergence has been achieved', part))
        done += 1.0 if k < len(parts) - 1 else min(1.0, got / (n + ('Electric Fields' in part)))
    return done, nq


def collect_dfpt(folder, job):
    m, s = job['meta'], job['structure']
    sy = [a[0] for a in s['atoms']]
    R = {'dfpt': {'qgrid': m['qgrid'], 'fields': m['fields']}}
    t = read_text(os.path.join(folder, 'scf.out'))
    e = re.findall(r'!\s+total energy\s+=\s+(-?[\d.]+)', t)
    if e:
        R['energy_eV'] = float(e[-1]) * RY
    p = re.findall(r'P=\s*(-?[\d.]+)', t)
    if p:
        R['dfpt']['pressure_GPa'] = float(p[-1]) / 10
    eps, born = read_dyn(read_text(os.path.join(folder, 'studio.dyn1')), len(sy))
    if eps:
        z = np.array(born)
        total = z.sum(
            0
        )  # the charges must add up to zero; what is left measures the k-point and cutoff error
        R['dfpt'].update(
            eps_inf=eps, born=(z - total / len(sy)).tolist(), born_sum=float(np.abs(total).max())
        )
    fc = os.path.join(folder, 'studio.fc')
    y = os.path.join(folder, 'phonopy.yaml')
    if os.path.exists(fc) and 'JOB DONE' in read_text(os.path.join(folder, 'q2r.out')):
        if not os.path.exists(y):
            _write_phonopy(fc, y, s, R['dfpt'])
        R.update(phonons_ready=True, supercell=m['qgrid'])
    return R


def _write_phonopy(fc, target, s, d):
    """Force constants of q2r.x -> phonopy.yaml in eV/A^2, with dielectric constant and Born charges when they were computed."""
    import phonopy
    from phonopy.interface.qe import PH_Q2R

    cell = for_phonopy(s)
    q = PH_Q2R(fc)
    q.run(cell, is_full_fc=True)
    ph = phonopy.Phonopy(cell, np.diag(q.dimension), primitive_matrix='P')
    if np.abs(ph.supercell.positions - q.supercell.positions).max() > 1e-3:
        raise ValueError('phonopy and q2r.x order the atoms of the supercell differently')
    ph.force_constants = np.array(q.fc) * RY / BOHR**2
    ph.symmetrize_force_constants()
    if d.get('eps_inf'):
        ph.nac_params = {
            'born': np.array(d['born']),
            'dielectric': np.array(d['eps_inf']),
            'factor': 14.3996448,
        }
    ph.save(target, settings={'force_constants': True})


# ---------------------------------------------------------------- loss function at finite momentum
KEEP = '''"""Keeps the spectrum of one momentum before the next one overwrites it:   python3 keep.py 3"""
import shutil
import sys

shutil.move('studio.plot_eps.dat', f'eps_q{sys.argv[1]}.dat')
print('done')
'''


def build_tddft(D, job, nel):
    """One turbo_eels.x run per momentum (units 2 pi / a, along a direction) and theory level. No empty bands are needed: the Lanczos chain sums them."""
    o = job['params'].get('options') or {}
    q = [float(v) for v in o.get('q_list') or [0.1, 0.3, 0.6]]
    d = np.array(o.get('q_dir') or [1, 0, 0], float)
    d /= np.linalg.norm(d)
    names = {'RPA': 'RPA_with_CLFE', 'ALDA': 'TDDFT', 'IPA': 'IPA'}
    kernels = [k for k in o.get('kernels') or ['ALDA'] if k in names] or ['ALDA']
    steps = int(o.get('lanczos') or 600)
    a = float(
        np.linalg.norm(np.array(job['structure']['cell'])[0])
    )  # QE measures momenta in 2 pi / alat, alat = |a1|
    D.pw('scf', 'Self-consistent ground state', electrons={'conv_thr': 1e-10})
    D.files['keep.py'] = KEEP
    runs = []
    for k in kernels:
        for v in q:
            i = len(runs)
            size = v * a / (2 * math.pi)  # q given in 1/A
            tag = f'{k}, momentum {v:g} per A'
            D.tool(
                'turbo_eels.x',
                f'eels{i}',
                tag,
                _namelist('LR_INPUT', {'prefix': 'studio', 'outdir': './tmp', 'restart': False})
                + _namelist(
                    'LR_CONTROL',
                    {
                        'itermax': steps,
                        **{f'q{j + 1}': float(size * d[j]) for j in range(3)},
                        'approximation': names[k],
                    },
                ),
                mpi=True,
            )
            D.tool(
                'turbo_spectrum.x',
                f'spectrum{i}',
                f'Spectrum: {tag}',
                _namelist(
                    'LR_INPUT',
                    {
                        'prefix': 'studio',
                        'outdir': './tmp',
                        'eels': True,
                        'itermax0': steps,
                        'itermax': 10000,
                        'extrapolation': 'osc',
                        'epsil': float(o.get('eta') or 0.3) / RY,
                        'units': 1,
                        'start': 0.0,
                        'end': float(o.get('omegamax') or 60),
                        'increment': 0.1,
                    },
                ),
            )
            keep = _script('keep', 'Storing it')
            keep['cmd'] = [*keep['cmd'], str(i)]
            keep['out'] = f'keep{i}.out'
            D.steps.append(keep)
            runs.append({'kernel': k, 'q_invA': v})
    return {'runs': runs, 'direction': d.tolist()}


def collect_tddft(folder, job):
    m, line = job['meta'], []
    for i, run in enumerate(m['runs']):
        p = os.path.join(folder, f'eps_q{i}.dat')
        if not os.path.exists(p):
            continue
        with open(p, encoding='utf-8') as f:
            rows = [
                [float(re.sub(r'(\d)([+-]\d{3})$', r'\1E\2', v.replace('D', 'E'))) for v in l.split()]
                for l in f
                if l[0] != '#' and l.strip()
            ]
        d = np.array(rows)
        line.append(
            dict(run, w=d[:, 0].tolist(), elf=d[:, 2].tolist(), eps1=d[:, 3].tolist(), eps2=d[:, 4].tolist())
        )
    return {'loss_line': line, 'direction': m['direction']} if line else {}


def scratch(folder):
    """Files of these jobs that can be deleted afterwards."""
    return [f for p in ('plain.dyn*', '*.beta_gamma_z.dat') for f in glob.glob(os.path.join(folder, p))]
