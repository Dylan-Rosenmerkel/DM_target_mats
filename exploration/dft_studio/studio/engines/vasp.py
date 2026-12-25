"""VASP input files (INCAR, KPOINTS, POSCAR). Export only: VASP is licensed software, so these inputs were not run here."""

import re

import numpy as np

from .. import methods as M
from .. import structures as S

# How to get the bands. Exact exchange and the kinetic-energy density are not in CHGCAR, so with such functionals (True) VASP refuses ICHARG = 11.
HOW = {
    False: 'Step 1: run with KPOINTS. Step 2 (bands): copy CHGCAR, set ICHARG = 11, rename KPOINTS_path to KPOINTS and run again.\n',
    True: 'One run gives the bands too: VASP 6.3 and later read the path from KPOINTS_OPT once the density has settled. Do not set ICHARG = 11 with this functional. '
    'Older versions need the points of the path in KPOINTS, after the regular grid and with weight zero.\n',
}


def _v(v):
    return (
        '.TRUE.' if v is True else '.FALSE.' if v is False else f'{v:g}' if isinstance(v, float) else str(v)
    )


def build(job):
    p, g, s = job['params'], job['goal'], job['structure']
    f = M.functional_of(p)
    at = S.from_dict(s)
    at.set_initial_magnetic_moments(M.initial_moments(s, p))
    at = at[np.argsort(at.numbers, kind='stable')]
    els = list(dict.fromkeys(at.get_chemical_symbols()))
    o = p.get('options') or {}
    I = dict(
        SYSTEM=job['name'],
        ENCUT=float(p['ecut']),
        EDIFF=max(1e-8, float(p['conv'])),
        PREC='Accurate',
        LASPH=True,
        ISMEAR=0,
        SIGMA=float(p['smearing']),
        NELM=120,
        LREAL=len(at) > 30 and 'Auto',
        **f['vasp'],
    )
    if p.get('soc'):
        # three components for every atom; without them VASP would start each atom with a moment of 1 along x, y and z
        moments = at.get_initial_magnetic_moments() if p.get('spin') else [0.0] * len(at)
        I.update(
            LSORBIT=True,
            GGA_COMPAT=False,
            MAGMOM='  '.join(f'0 0 {m:g}' for m in moments) if any(moments) else f'{3 * len(at)}*0',
        )
    elif p.get('spin'):
        I.update(ISPIN=2, MAGMOM=' '.join(f'{m:g}' for m in at.get_initial_magnetic_moments()))
        if p.get('unpaired'):
            I['NUPDOWN'] = int(p['unpaired'])
    if p.get('U') and f.get('needs_U'):
        L = {'d': 2, 'f': 3}
        I.update(
            LDAUTYPE=2,
            LDAUL=' '.join(str(L[M.HUBBARD_L[e]]) if e in p['U'] else '-1' for e in els),
            LDAUU=' '.join(f'{float(p["U"].get(e, 0)):g}' for e in els),
            LDAUJ=' '.join('0' for _ in els),
            LMAXMIX=6 if any(M.HUBBARD_L.get(e) == 'f' for e in p['U']) else 4,
        )
    if p.get('charge'):
        I['# NELECT'] = f'set to (electrons of the neutral cell) - ({p["charge"]:g})'
    if g == 'relax':
        I.update(
            IBRION=2,
            NSW=int(o.get('max_steps', 60)),
            ISIF=3 if p.get('relax_cell') else 2,
            EDIFFG=-float(p['fmax']),
        )
        if p.get('relax_cell') and S.layer_height(
            at
        ):  # VASP 6.4.3 or newer: the empty space above a layer keeps its height
            I['LATTICE_CONSTRAINTS'] = '.TRUE. .TRUE. .FALSE.'
    if g == 'dos':
        I.update(ISMEAR=-5, LORBIT=11, NEDOS=2001)
        I.pop('SIGMA')
    if g in ('slab', 'interface'):
        I.update(LVHAR=True)
    if g == 'slab':
        I.update(IDIPOL=3, LDIPOL=True)
    whole = 'METAGGA' in f['vasp'] or bool(f.get('hybrid'))
    k = 'Regular grid\n0\nGamma\n{} {} {}\n0 0 0\n'.format(*[int(x) for x in p['kpts']])
    F = {
        'INCAR': ''.join(f'{a} = {_v(b)}\n' for a, b in I.items()),
        'KPOINTS': k,
        'POSCAR': S.write(at, 'vasp'),
        'README.txt': f"Written by DFT Studio; not run by us, so check them against your group's settings.\nAdd the POTCAR yourself, in this order of elements: {' '.join(els)}\n"
        + (HOW[whole] if g == 'bands' else '')
        + ('GGA = LIBXC needs VASP 6.3 or newer, compiled with the library Libxc.\n' if 'LIBXC1' in I else '')
        + (
            'LATTICE_CONSTRAINTS keeps the height of the empty space above the layer. It needs VASP 6.4.3 or newer.\n'
            if 'LATTICE_CONSTRAINTS' in I
            else ''
        ),
    }
    if g == 'bands':
        b = at.cell.bandpath(**S.path_options(at, o.get('path')))
        L = ['Path between high-symmetry points', '40', 'Line-mode', 'reciprocal']
        for seg in b.path.split(','):
            q = re.findall(r'[A-Z]\d*', seg)
            for a, c in zip(q, q[1:]):
                L += [
                    '{:.6f} {:.6f} {:.6f} {}'.format(*b.special_points[a], a),
                    '{:.6f} {:.6f} {:.6f} {}'.format(*b.special_points[c], c),
                    '',
                ]
        F['KPOINTS_OPT' if whole else 'KPOINTS_path'] = '\n'.join(L)
    return {'files': F, 'steps': [], 'export': True}


def collect(folder, job):
    """Results come back through `importer`, which reads vasprun.xml; there is nothing to do while a run is exported."""
    return {}
