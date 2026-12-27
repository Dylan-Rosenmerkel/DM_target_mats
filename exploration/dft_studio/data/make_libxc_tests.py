"""Run every functional that the "any libxc" option offers once, on silicon: data/libxc_tests.json. In GPAW, and those with exact exchange in
Studio's own engine, because GPAW does not take them from the library.

Exchange parts are combined with PBE correlation, correlation parts with PBE exchange (LDA parts with LDA), combined functionals run alone. This shows that a
functional runs and converges, not that it is accurate. Each gets its own process, because libxc ends the program when something is missing.
Takes about half an hour on four cores. The own engine needs a pseudopotential of silicon (ESPRESSO_PSEUDO).

    python data/make_libxc_tests.py [cores] [ID ... | hybrids]
"""

import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'libxc_tests.json')
LIMIT = 300  # seconds for one functional

SCRIPT = """
import json
import sys

import numpy as np
from ase.build import bulk
from gpaw import GPAW, PW, FermiDirac

{datasets}
atoms = bulk('Si', 'diamond', 5.431)
calc = GPAW(mode=PW(350), xc='{xc}', kpts={{'size': (4, 4, 4), 'gamma': True}}, occupations=FermiDirac(0.01), txt=None)
atoms.calc = calc
energy = float(atoms.get_potential_energy())
e = np.array([calc.get_eigenvalues(kpt=k) for k in range(len(calc.get_ibz_k_points()))])
gap = float(e[:, 4].min() - e[:, 3].max())
assert np.isfinite([energy, gap]).all(), 'the energy is not a number'
print('RESULT', json.dumps({{'gap': round(max(gap, 0.0), 3), 'energy': round(energy, 4)}}))
"""


OWN = """
import json
import os
import sys

os.chdir(sys.argv[1])
from ase.build import bulk
from studio.planewave.calculation import Calculation

atoms = bulk('Si', 'diamond', 5.431)
run = Calculation(atoms.cell[:], [('Si', *x) for x in atoms.get_scaled_positions()], {{'Si': '{pseudo}'}}, '{xc}', 350, (4, 4, 4), smearing=0.01)
r = run.solve(run.crystal())
gap = 0.0 if run.metal else run._gap(r) * 27.211386
print('RESULT', json.dumps({{'gap': round(max(gap, 0.0), 3), 'energy': round(r['energy'] * 27.211386, 4)}}))
"""


def partner(row):
    lda = row['family'].endswith('LDA')
    return {
        'X': [row['id'], 'LDA_C_PW' if lda else 'GGA_C_PBE'],
        'C': ['LDA_X' if lda else 'GGA_X_PBE', row['id']],
        'XC': [row['id']],
    }[row['kind']]


def plain(error):
    """The reason in words, for the messages that need some."""
    if error in ('AssertionError', 'gpaw.KohnShamConvergenceError'):
        return 'the electron cycle does not settle'  # the first: energies so far off that no Fermi level is found
    if 'VV10' in error:
        return 'GPAW has no VV10 correlation'
    if 'NeedsLaplacian' in error:
        return 'GPAW does not provide the Laplacian of the density'
    if 'implementation of Exc' in error:
        return 'it is a potential without an energy'
    return error


def run(row):
    from studio.engines import gpaw as engine
    from studio.engines.upf import choose_pseudos

    xc = '+'.join(sorted(partner(row), key=lambda x: '_C_' in x))
    if row['only']:
        code = OWN.format(xc=xc, pseudo=choose_pseudos(['Si'], False)[0]['Si']['path'])
    else:
        own = engine.datasets(xc, {'Si'})  # as in every script that Studio writes
        code = SCRIPT.format(xc=xc, datasets=engine.DATASETS.format(name=own) if own else '')
    t = time.time()
    try:
        with tempfile.TemporaryDirectory() as folder:
            p = subprocess.run(
                [sys.executable, '-c', code, folder], capture_output=True, text=True, timeout=LIMIT
            )
        found = [x for x in p.stdout.splitlines() if x.startswith('RESULT')]
        if found:
            r = {'ok': True, **json.loads(found[0][7:])}
        else:
            said = [x for x in (p.stdout + p.stderr).splitlines() if x.strip()]
            r = {'ok': False, 'error': plain(said[-1])[:160] if said else f'ended with code {p.returncode}'}
    except subprocess.TimeoutExpired:
        r = {'ok': False, 'error': f'not converged after {LIMIT} s'}
    return row['id'], dict(r, seconds=round(time.time() - t, 1))


def main(cores, only):
    from studio import methods as M

    def offered(r):
        return r['usable'] or r['why'].startswith('a functional that did not run')

    rows = [r for r in M.libxc().values() if offered(r)]
    if only == ['hybrids']:
        rows = [r for r in rows if r['only']]
    elif only:
        rows = [r for r in rows if r['id'] in only]
    out = {}
    if only and os.path.exists(OUT):
        with open(OUT) as f:
            out = json.load(f)
    with ThreadPoolExecutor(cores) as pool:
        for i, (name, r) in enumerate(pool.map(run, rows)):
            out[name] = r
            print(i + 1, len(rows), name, r, flush=True)
            with open(OUT + '.tmp', 'w') as f:
                json.dump(dict(sorted(out.items())), f, indent=0)
    os.replace(OUT + '.tmp', OUT)


if __name__ == '__main__':
    sys.path.insert(0, os.path.dirname(HERE))
    a = sys.argv[1:]
    main(int(a[0]) if a else 4, a[1:])
