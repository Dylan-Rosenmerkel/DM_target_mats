"""How fast can one Quantum ESPRESSO SCF be made on this machine, at an unchanged answer?

Test system: SrSn2As2 (5 atoms, measured structure, PBE + spin-orbit, fully relativistic norm-conserving pseudopotentials): the
project's own workhorse. Every variant changes ONE thing with respect to the baseline and must reproduce its total energy.
    python qe_scf_bench.py [--bin DIR] [--work DIR] [--ecut 50] [--k 4]        -> results/qe_scf_bench.json
Wall times are for this container (4 cores); the ratios are what carries over, and only roughly.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, '..', '..'))
ap = argparse.ArgumentParser()
ap.add_argument('--bin', default=os.environ.get('QE_BIN', ''))
ap.add_argument('--work', default='/tmp/qe_bench')
ap.add_argument('--ecut', type=float, default=50)
ap.add_argument('--k', type=int, default=4)
ap.add_argument('--only', default='')
ap.add_argument('--repeat', type=int, default=2)
a = ap.parse_args()
os.makedirs(a.work, exist_ok=True)


def structure():
    import spglib
    from ase import Atoms
    from ase.io import read

    at = read(os.path.join(REPO, 'dft/SrSn2As2/COD_1008468.cif'))
    z = json.load(open(os.path.join(REPO, 'dft/SrSn2As2/expt_z.json')))
    c, p, n = spglib.standardize_cell(
        (at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=True, symprec=1e-2
    )
    return Atoms(numbers=n, scaled_positions=p, cell=c, pbc=True), z


def inp(at, k, ecut, electrons='', startpot='atomic', prefix='b', outdir='tmp'):
    m = {'Sr': (87.62, 'Sr-sp_r.upf'), 'Sn': (118.71, 'Sn-d_r.upf'), 'As': (74.922, 'As-d_r.upf')}
    s = (
        f"&control\n calculation='scf', prefix='{prefix}', outdir='./{outdir}', pseudo_dir='{REPO}/dft/SrSn2As2/pseudo', disk_io='low'\n/\n"
        f"&system\n ibrav=0, nat={len(at)}, ntyp=3, ecutwfc={ecut}, noncolin=.true., lspinorb=.true.,\n occupations='smearing', smearing='mv', degauss=0.005\n/\n"
        f"&electrons\n conv_thr=1d-9, electron_maxstep=100, startingpot='{startpot}' {electrons}\n/\nATOMIC_SPECIES\n"
    )
    s += ''.join(f' {e} {w} {f}\n' for e, (w, f) in m.items())
    s += 'CELL_PARAMETERS angstrom\n' + ''.join(
        ' {:.10f} {:.10f} {:.10f}\n'.format(*tuple(v)) for v in at.cell
    )
    s += 'ATOMIC_POSITIONS crystal\n' + ''.join(
        ' {} {:.10f} {:.10f} {:.10f}\n'.format(e, *p)
        for e, p in zip(at.get_chemical_symbols(), at.get_scaled_positions())
    )
    return s + f'K_POINTS automatic\n {k} {k} {k} 0 0 0\n'


def run(tag, text, np_=4, nk=1, omp=1, extra=''):
    open(f'{a.work}/{tag}.in', 'w').write(text)
    env = {**os.environ, 'OMP_NUM_THREADS': str(omp), 'OPENBLAS_NUM_THREADS': str(omp)}
    cmd = f'mpirun --allow-run-as-root --bind-to none -np {np_} {a.bin}/pw.x -nk {nk} {extra} -in {tag}.in > {tag}.out 2>&1'
    t = time.time()
    rc = subprocess.run(cmd, shell=True, cwd=a.work, env=env).returncode
    t = time.time() - t
    o = open(f'{a.work}/{tag}.out').read()
    e = re.findall(r'^!.*=\s*(\S+) Ry', o, re.M)
    it = re.findall(r'convergence has been achieved in\s+(\d+)', o)
    mem = re.findall(r'Estimated total dynamical RAM >\s*(\S+ \S+)', o)
    return {
        'wall_s': round(t, 1),
        'rc': rc,
        'energy_Ry': float(e[-1]) if e else None,
        'iterations': int(it[-1]) if it else None,
        'ram': mem[-1] if mem else None,
    }


at, z = structure()
print(len(at), 'atoms', at.cell.cellpar().round(3), flush=True)
B = {'np_': 4, 'nk': 1}
V = {
    'baseline: 4 MPI, one pool, Davidson': ({}, {}),
    '2 k-point pools': ({'nk': 2}, {}),
    '4 k-point pools': ({'nk': 4}, {}),
    '2 MPI x 2 threads': ({'np_': 2, 'omp': 2}, {}),
    '1 process, 4 threads': ({'np_': 1, 'omp': 4}, {}),
    '4 pools, mixing_beta 0.3': ({'nk': 4}, {'electrons': ', mixing_beta=0.3'}),
    '4 pools, local-TF mixing': ({'nk': 4}, {'electrons': ", mixing_mode='local-TF'"}),
    '4 pools, conjugate gradient': ({'nk': 4}, {'electrons': ", diagonalization='cg'"}),
    '4 pools, PPCG': ({'nk': 4}, {'electrons': ", diagonalization='ppcg'"}),
    '4 pools, ParO': ({'nk': 4}, {'electrons': ", diagonalization='paro'"}),
    '4 pools, RMM-DIIS': ({'nk': 4}, {'electrons': ", diagonalization='rmm-davidson'"}),
    '4 pools, david_ndim 4': ({'nk': 4}, {'electrons': ', diago_david_ndim=4'}),
}
out = {'system': 'SrSn2As2 PBE+SOC', 'ecut_Ry': a.ecut, 'k': a.k, 'cores': 4, 'runs': {}}
R = out['runs']
res = os.path.join(HERE, 'results', 'qe_scf_bench.json')
for i, (name, (par, el)) in enumerate(V.items()):
    if a.only and a.only not in name:
        continue
    best = None
    for r in range(a.repeat):
        shutil.rmtree(f'{a.work}/tmp', ignore_errors=True)
        d = run(f'v{i}', inp(at, a.k, a.ecut, **el), **{**B, **par})
        if d['rc'] or best is None or d['wall_s'] < best['wall_s']:
            best = d if best is None or not d['rc'] else best
        if d['rc']:
            break
    R[name] = best
    print(name, best, flush=True)
    json.dump(out, open(res, 'w'), indent=1)
# density ladder: converge the charge density on a coarse k-grid first, then start the target grid from it
if not a.only or 'ladder' in a.only:
    best = None
    for r in range(a.repeat):
        shutil.rmtree(f'{a.work}/tmp', ignore_errors=True)
        c = run(
            'l0', inp(at, max(2, a.k // 2), a.ecut).replace('conv_thr=1d-9', 'conv_thr=1d-7'), np_=4, nk=4
        )
        d = run('l1', inp(at, a.k, a.ecut, startpot='file'), np_=4, nk=4)
        d['wall_s'] = round(c['wall_s'] + d['wall_s'], 1)
        d['coarse'] = c
        best = d if best is None or d['wall_s'] < best['wall_s'] else best
    R['4 pools, density ladder (coarse k first)'] = best
    print('ladder', best, flush=True)
json.dump(out, open(res, 'w'), indent=1)
