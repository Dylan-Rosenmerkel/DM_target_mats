"""ABINIT: ground state, relaxation and band structure with norm-conserving pseudopotentials (UPF 2 or psp8)."""

import glob
import os
import re

import numpy as np
from ase.data import atomic_numbers

from .. import methods as M
from .. import structures as S
from ..files import read_text
from ..units import BOHR
from ..units import HARTREE as HA
from .qe_input import bandpath
from .qe_output import band_edges
from .upf import choose_pseudos

GPA = 29421.02648438959  # of one hartree / bohr^3


def screening(s, p):
    """How strongly the electrons screen a disturbance over long distances, as a guess: self-consistency takes fewer steps. ABINIT expects a metal."""
    if S.empty_axes(S.from_dict(s)):
        L = ['diemac 2.0']
    else:
        L = ['diemac 12.0'] if p['smearing'] < 0.05 else []
    return [*L, 'diemix 0.3'] if p.get('careful') else L


def build(job):
    p, s, g = job['params'], job['structure'], job['goal']
    f = M.functional_of(p)
    els = list(dict.fromkeys(a[0] for a in s['atoms']))
    pp, missing = choose_pseudos(els, False, p.get('pseudos'))
    o = p.get('options') or {}
    if g not in ('scf', 'relax', 'bands'):
        raise ValueError(f'ABINIT does not support the goal {g} in Studio')
    bad = [e for e, q in pp.items() if q['type'] not in ('NC', 'SL')]
    if bad:
        raise ValueError(
            f'ABINIT needs norm-conserving files; {", ".join(bad)}: only {pp[bad[0]]["type"]} files were found'
        )
    nel = sum(pp[a[0]]['z_valence'] for a in s['atoms'] if a[0] in pp)
    nocc = int(np.ceil(nel / 2))
    nocc += M.spare_bands(s, p)
    nb = nocc + 4
    spin = bool(p.get('spin'))
    K = None
    meta = {}
    L = (
        [
            f'# {job["name"]}. Written by DFT Studio.',
            '# ---- structure',
            f'ntypat {len(els)}',
            'znucl ' + ' '.join(str(atomic_numbers[e]) for e in els),
            'pp_dirpath "./pseudo"',
            'pseudos "' + ', '.join(pp[e]['file'] if e in pp else e + '.upf' for e in els) + '"',
            f'natom {len(s["atoms"])}',
            'typat ' + ' '.join(str(els.index(a[0]) + 1) for a in s['atoms']),
            'acell 3*1.0 angstrom',
            'rprim',
        ]
        + ['  ' + ' '.join(f'{v:.10f}' for v in r) for r in s['cell']]
        + ['xred']
        + ['  ' + ' '.join(f'{float(v):.10f}' for v in a[1:4]) for a in s['atoms']]
    )
    L += [
        '# ---- accuracy',
        f'ixc {f["abinit"]}',
        f'ecut {p["ecut"] / HA:.4f}   # hartree',
        'ngkpt ' + ' '.join(str(int(k)) for k in p['kpts']),
        'nshiftk 1',
        'shiftk 0 0 0',
        f'nband {nb}',
        'occopt 3',
        f'tsmear {p["smearing"] / HA:.8f}',
        f'nstep {300 if p.get("careful") else 100}',
        # mix the density: the potential of a functional with gradients is noise where nothing is, and never settles above a layer
        'iscf 17',
        *screening(s, p),
        f'nsppol {2 if spin else 1}',
    ]
    if spin:
        L += ['spinat'] + [f'  0 0 {m:g}' for m in M.initial_moments(s, p)]
        if p.get('unpaired'):
            L.append(f'spinmagntarget {int(p["unpaired"])}')
    tol = f'{min(1e-8, float(p["conv"]) ** 1.5):.1e}'
    if g == 'relax':
        L += [
            '# ---- relaxation',
            'ionmov 2',
            # 9: the third edge stays, it only spans the empty space above a layer
            f'optcell {(9 if S.layer_height(S.from_dict(s)) else 2) if p.get("relax_cell") else 0}',
            f'ntime {int(o.get("max_steps", 60))}',
            f'tolmxf {p["fmax"] / HA * BOHR:.3e}',
            # not toldff: where symmetry makes all forces zero it would stop after three steps, with a wrong pressure
            'tolvrs 1.0d-10',
        ]
        if p.get('relax_cell'):
            # the pressure counts as gone below 0.05 GPa: by itself ABINIT is content with 100 times the number for the forces, 0.3 GPa
            L += ['ecutsm 0.5', 'dilatmx 1.08', f'strfact {p["fmax"] / HA * BOHR / (0.05 / GPA):.0f}']
    elif g == 'bands':
        K, x, ticks = bandpath(s, o.get('npoints', 120), o.get('path'))
        ne = nocc + int(o.get('empty', 8))
        meta.update(x=x.tolist(), ticks=ticks, kpts=np.asarray(K).tolist())
        L += [
            '# ---- 1: density; 2: bands on the path with that density',
            'ndtset 2',
            f'toldfe1 {tol}',
            'prtden1 1',
            'iscf2 -2',
            'getden2 1',
            'kptopt2 0',
            f'nkpt2 {len(K)}',
            f'nband2 {ne + 2}',
            'nbdbuf2 2',
            'tolwfr2 1.0d-10',
            'kpt2',
        ] + ['  ' + ' '.join(f'{v:.9f}' for v in k) for k in K]
    else:
        L += [f'toldfe {tol}']
    meta.update(
        nel=nel,
        soc=False,
        spin=spin,
        missing=missing,
        pseudos={e: q['path'] for e, q in pp.items()},
        pseudo_info={
            e: {k: q[k] for k in ('file', 'z_valence', 'rel', 'type', 'xc', 'so')} for e, q in pp.items()
        },
    )
    return {
        'files': {'run.abi': '\n'.join(L) + '\n'},
        'steps': [
            {'name': 'run', 'label': 'ABINIT', 'cmd': ['@abinit', 'run.abi'], 'out': 'log', 'mpi': True}
        ],
        'meta': meta,
        'missing': missing,
    }


def _eig(path, nspin):
    with open(path, encoding='utf-8') as f:
        t = f.read()
    u = HA if 'hartree' in t.lower().split('\n')[0] else 1.0
    K, E = [], []
    for m in re.finditer(
        r'kpt#\s*\d+, nband=\s*(\d+), wtk=\s*[\d.]+, kpt=\s*(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)[^\n]*\n(.*?)(?=\n\s*kpt#|\n\s*Eigen|\Z)',
        t,
        re.S,
    ):
        K.append([float(m[i]) for i in (2, 3, 4)])
        E.append([float(v) for v in re.findall(r'-?\d+\.\d+', m[5])][: int(m[1])])
    E = np.array(E) * u
    K = np.array(K)
    return (np.stack(np.split(E, nspin)), K[: len(K) // nspin]) if nspin == 2 else (E[None], K)


def relaxation(job, text):
    """The relaxation part of results.json from an output that may still be growing; None before the first step is complete."""
    s, p = job['structure'], job['params']
    F = []
    for b in re.split(r'(?=--- Iteration: \()', text)[1:]:
        x = re.search(r'Reduced coordinates \(xred\)\n((?:\s+-?\d.*\n)+)', b)
        e = re.search(r'Total energy \(etotal\) \[Ha\]=\s*(-?\d\.\d+E[+-]\d+)', b)
        f = re.search(r'Cartesian forces \(fcart\)[^\n]*max,rms=\s*(-?\d\.\d+E[+-]\d+)', b)
        c = re.search(r'Real space primitive translations \(rprimd\) \[bohr\]\n((?:\s+-?\d.*\n){3})', b)
        if x and e:
            F.append(
                {
                    'cell': (np.array(c[1].split(), float).reshape(3, 3) * BOHR).tolist() if c else s['cell'],
                    'pos': np.array(x[1].split(), float).reshape(-1, 3)[: len(s['atoms'])].tolist(),
                    'e': float(e[1]) * HA,
                    'fmax': float(f[1]) * HA / BOHR if f else None,
                }
            )
    if not F:
        return None
    return {
        'symbols': [a[0] for a in s['atoms']],
        'frames': F,
        'target': p['fmax'],
        'cell': bool(p.get('relax_cell')),
    }


def collect(folder, job):
    R, g, m = {}, job['goal'], job.get('meta', {})

    def rd(n):
        return read_text(os.path.join(folder, n))

    t = rd('log')
    e = re.findall(
        r'(?:Total energy\s*\(etotal\)\s*\[Ha\]\s*=|etotal\d*\s+)\s*(-?\d\.\d+E[+-]\d+)', rd('run.abo') or t
    )
    if e:
        R['energy_eV'] = float(e[0 if g == 'bands' else -1]) * HA
    ef = re.findall(r'Fermi \(or HOMO\) energy \(hartree\)\s*=\s*(-?[\d.]+)', rd('run.abo'))
    ns = 2 if m.get('spin') else 1
    per = 3 - ns
    for tag in ['_EIG'] if g != 'bands' else ['_DS1_EIG', '_DS2_EIG']:
        q = next(
            iter(glob.glob(os.path.join(folder, 'run*' + tag))), None
        )  # run_o_EIG or runo_EIG, depending on the version
        if q:
            E, K = _eig(q, ns)
            x = {
                'e': E,
                'kfrac': K,
                'noncolin': False,
                'lsda': ns == 2,
                'nel': m['nel'],
                'fermi': float(ef[0]) * HA if ef else 0.0,
            }
            gp = band_edges(x)
            if tag.endswith('DS2_EIG'):
                R['gap_path'] = gp
                R['bands'] = {
                    'x': m['x'],
                    'ticks': m['ticks'],
                    'e': E.tolist(),
                    'kpts': m['kpts'],
                    'electrons_per_band': per,
                }
            else:
                R['gap'] = gp
                R['nk_ibz'] = len(K)
    if g == 'relax' and t:
        q = relaxation(job, rd('run.abo') or t)
        R.update({'relax': q} if q else {})
        R['converged'] = 'gradients are converged' in rd('run.abo') or 'gradients are converged' in t
    return R
