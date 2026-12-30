"""Symmetries that contain a shift (screw axes, glide planes): what they save in GPAW, and where they must stay off.

GPAW ignores them unless told `symmetry={'symmorphic': False}`. Two things follow for such crystals: more k-points than needed, and a real-space
grid that the symmetry does not map onto itself, which puts an error into the forces.

    python speed/shifted_symmetry.py run quartz off            one calculation -> results/shifted/quartz_off.json
    python speed/shifted_symmetry.py run quartz on 48,48,54    the same with a given grid
    python speed/shifted_symmetry.py hybrid on                 selenium with HSE06, one of the two cases that must agree
    python speed/shifted_symmetry.py count                     how many library materials gain k-points
    python speed/shifted_symmetry.py report                    results/shifted_symmetry.json and a table
"""

import glob
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'results', 'shifted')
KPTS = {'quartz': (4, 4, 4), 'wurtzite': (6, 6, 4), 'rutile': (4, 4, 6), 'hcp': (12, 12, 8)}


def crystal_of(name):
    from ase.build import bulk
    from ase.spacegroup import crystal

    if name == 'quartz':
        return crystal(
            ['Si', 'O'],
            [(0.4697, 0, 0), (0.4135, 0.2669, 0.1191)],
            spacegroup=152,
            cellpar=[4.916, 4.916, 5.405, 90, 90, 120],
        )
    if name == 'wurtzite':
        return bulk('ZnO', 'wurtzite', a=3.25, c=5.207, u=0.385)
    if name == 'rutile':
        cell = [4.594, 4.594, 2.959, 90, 90, 90]
        return crystal(['Ti', 'O'], [(0, 0, 0), (0.31, 0.31, 0)], spacegroup=136, cellpar=cell)
    if name == 'hcp':
        return bulk('Mg', 'hcp', a=3.21, c=5.21)
    return crystal(['Se'], [(0.225, 0, 0)], spacegroup=152, cellpar=[4.366, 4.366, 4.954, 90, 90, 120])


def store(name, **numbers):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name + '.json'), 'w') as f:
        json.dump(numbers, f)
    print(name, {k: v for k, v in numbers.items() if k != 'forces'})


def run(name, on, grid=None):
    from gpaw import GPAW, PW, FermiDirac

    at = crystal_of(name)
    kw = {'symmetry': {'symmorphic': False}} if on else {}
    if grid:
        kw['gpts'] = grid
    t = time.time()
    at.calc = GPAW(
        mode=PW(400),
        xc='PBE',
        kpts={'size': KPTS[name], 'gamma': True},
        occupations=FermiDirac(0.05 if name == 'hcp' else 0.01),
        convergence={'density': 1e-6, 'forces': 1e-3},
        txt=None,
        **kw,
    )
    e, f = at.get_potential_energy(), at.get_forces()
    tag = f'{name}_{"on" if on else "off"}' + ('_' + 'x'.join(map(str, grid)) if grid else '')
    store(tag, energy=e, forces=f.tolist(), seconds=time.time() - t, k=len(at.calc.get_ibz_k_points()))


def hybrid(on):
    from gpaw import GPAW, PW, FermiDirac

    at = crystal_of('selenium')
    at.calc = GPAW(
        mode=PW(100),
        xc='HSE06',
        kpts={'size': (2, 2, 1), 'gamma': True},
        gpts=(12, 12, 15),
        occupations=FermiDirac(0.01),
        convergence={'density': 1e-5},
        txt=None,
        symmetry={'symmorphic': not on},
    )
    e = at.get_potential_energy()
    store(f'HSE06_{"on" if on else "off"}', energy=e, k=len(at.calc.get_ibz_k_points()))


def count():
    """k-points with all symmetries and with those GPAW uses by default, for grids of 0.22 per Angstrom."""
    import spglib

    sys.path.insert(0, os.path.join(HERE, '..', 'dft_studio'))
    from studio import library
    from studio import structures as S

    gains = []
    for m in library.everything():
        if m.get('source') == 'porous':
            continue
        at = S.primitive(S.from_dict(m))
        if len(at) > 60:
            continue
        d = spglib.get_symmetry((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=1e-5)
        shift = d['translations'] - np.rint(d['translations'])
        plain = d['rotations'][np.abs(shift).max(axis=1) < 1e-5]
        k = np.ceil(np.linalg.norm(at.cell.reciprocal()[:], axis=1) * 2 * np.pi / 0.22).astype(int)

        def distinct(r, k=k):
            return len(np.unique(spglib.get_stabilized_reciprocal_mesh(k, r, is_time_reversal=True)[0]))

        gains.append(distinct(plain) / distinct(np.unique(d['rotations'], axis=0)))
    g = np.array(gains)
    some = g[g > 1.01]
    store(
        'count',
        materials=len(g),
        fewer=len(some),
        half=int((g > 1.5).sum()),
        median=float(np.median(some)),
        most=float(g.max()),
    )


def report():
    R = {}
    for p in sorted(glob.glob(os.path.join(OUT, '*.json'))):
        with open(p) as f:
            R[os.path.basename(p)[:-5]] = json.load(f)
    out = {
        'count': R.get('count'),
        'hybrid': {k[6:]: R[k] for k in R if k.startswith('HSE06')},
        'crystals': {},
    }
    for name in KPTS:
        L = {k[len(name) + 1 :]: v for k, v in R.items() if k.startswith(name)}
        if not {'on', 'off'} <= set(L):
            continue
        fine = next((k for k in L if k.startswith('on_')), None)
        same = next((k for k in L if k.startswith('off_')), None)

        def off(a, b, L=L):
            return 1000 * float(np.abs(np.subtract(L[a]['forces'], L[b]['forces'])).max())

        out['crystals'][name] = {
            'k': [L['off']['k'], L['on']['k']],
            'seconds': [L['off']['seconds'], L['on']['seconds']],
            'force_error_meV_A': [off('off', fine), off('on', fine)] if fine else None,
            'same_grid_meV_A': off(same, 'on') if same else None,
        }
    with open(os.path.join(HERE, 'results', 'shifted_symmetry.json'), 'w') as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    what, args = (sys.argv + ['report'])[1], sys.argv[2:]
    if what == 'run':
        run(args[0], args[1] == 'on', tuple(int(x) for x in args[2].split(',')) if len(args) > 2 else None)
    elif what == 'hybrid':
        hybrid(args[0] == 'on')
    else:
        {'count': count, 'report': report}[what]()
