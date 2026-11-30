"""HSE06+SOC for SrSn2As2 with Quantum ESPRESSO (ACE, noncollinear, PseudoDojo FR potentials): the decisive inverted-vs-trivial test.

Semilocal r2SCAN (GPAW) gives an inverted ~40 meV gap, TB09 (= mBJ) a trivial ~26 meV gap, and GPAW and QE disagree for r2SCAN.
A hybrid with SOC is independent of both. Self-consistent HSE06+SOC on a Gamma-centred KxKxK grid (EXX q-grid NQ^3, ecutfock 120 Ry,
see T6 for the settings checks), experimental structure (expt_z.json). Output: grid gap, eigenvalues at Gamma, and the Sn-s / As-p
orbital character of the band edges at Gamma (projwfc.x) -> ordering, with the same rule as everywhere else.
Usage: python hse_srsn2as2.py [K] [NQ]      (cwd: work dir; NP env = MPI ranks; default K=6, NQ=2)   -> hse_srsn2as2_k{K}_nq{NQ}.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, sys, json, re, subprocess, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', 'benchmark')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from qe_hybrid_gap import eigs
from dftkit.gpaw_gap import signed_gap_from_char

K = int(sys.argv[1]) if len(sys.argv) > 1 else 6
NQ = int(sys.argv[2]) if len(sys.argv) > 2 else 2
NP = int(os.environ.get('NP', 4)); QE = dmt_expand('~/opt/qe/bin'); PDIR = os.path.join(HERE, 'pseudo')
PSP = {'Sr': 'Sr-sp_r.upf', 'Sn': 'Sn-d_r.upf', 'As': 'As-d_r.upf'}
z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at = qeio.structure(z['zSn'], z['zAs'])
nel = 10 + 2 * 14 + 2 * 15                                  # Sr-sp 10, Sn-d 14, As-d 15 -> 68 (spinor bands occupied)
tag = f'hse_k{K}_nq{NQ}'
species = ['Sr', 'Sn', 'As']
s = [f"&control\n  calculation='scf', prefix='{tag}', outdir='./tmp', pseudo_dir='{PDIR}', verbosity='high'\n/",
     f"&system\n  ibrav=0, nat=5, ntyp=3, ecutwfc=80, noncolin=.true., lspinorb=.true., nbnd={nel + 12},\n"
     f"  occupations='smearing', smearing='gauss', degauss=0.002, input_dft='hse', nqx1={NQ}, nqx2={NQ}, nqx3={NQ}, ecutfock=120\n/",
     "&electrons\n  conv_thr=1d-8, mixing_beta=0.4\n/", 'ATOMIC_SPECIES'] + [f'{el} 1.0 {PSP[el]}' for el in species]
s += ['CELL_PARAMETERS angstrom'] + [' '.join(f'{x:.10f}' for x in v) for v in at.cell[:]]
s += ['ATOMIC_POSITIONS crystal'] + [f'{a.symbol} ' + ' '.join(f'{x:.10f}' for x in p) for a, p in zip(at, at.get_scaled_positions())]
s = '\n'.join(s) + f'\nK_POINTS automatic\n{K} {K} {K} 0 0 0\n'
if not (os.path.exists(f'{tag}.out') and 'JOB DONE' in open(f'{tag}.out').read()):
    open(f'{tag}.in', 'w').write(s)
    subprocess.run(f'{DMT_MPIRUN} -np {NP} {QE}/pw.x -nk {NP} -in {tag}.in > {tag}.out 2>&1', shell=True, check=True)
E = eigs(f'{tag}.out')
gap_grid = float(E[:, nel].min() - E[:, nel - 1].max())
open('proj.in', 'w').write(f"&projwfc\n  prefix='{tag}', outdir='./tmp', filpdos='p', lsym=.false.\n/\n")
subprocess.run(f'{DMT_MPIRUN} -np 1 {QE}/projwfc.x -in proj.in > proj.out 2>&1', shell=True, check=True)
txt = open('proj.out').read()
states = {int(m.group(1)): (m.group(3), int(m.group(4))) for m in re.finditer(r'state #\s*(\d+): atom\s+(\d+) \((\w+)\s*\).*?\(l=(\d)', txt)}
first = re.split(r'\n\s*k =\s', txt)[1]                     # Gamma is the first k of a Gamma-centred grid
res = dict(K=K, NQ=NQ, nel=nel, gap_grid=gap_grid, gamma_E=(E[0, nel - 6:nel + 6] - E[0, nel - 1]).tolist())
for lab, (sym, l) in (('As_p', ('As', 1)), ('Sn_s', ('Sn', 0))):
    En, W = [], []
    for b in re.split(r'==== e\(\s*\d+\) =\s*', first)[1:]:
        En.append(float(b.split()[0])); psi = b.split('|psi|^2')[0]
        W.append(sum(float(c) for c, i in re.findall(r'([\d.]+)\*\[#\s*(\d+)\]', psi) if states[int(i)] == (sym, l)))
    En, W = np.array(En), np.array(W); lo = nel - 4
    ci = dict(nocc=nel, lo=lo, weights=W[lo:lo + 8].tolist(), energies=(En[lo:lo + 8] - En[nel - 1]).tolist())
    res[lab] = ci
c = res['As_p']; n = c['nocc'] - c['lo']
res['inverted_As_p_in_CB'] = bool(c['weights'][n] > c['weights'][n - 1])    # normal ordering: As-p valence band at Gamma
res['gap_Gamma'] = float(res['gamma_E'][6] - res['gamma_E'][5])
json.dump(res, open(f'hse_srsn2as2_k{K}_nq{NQ}.json', 'w'), indent=1)
print(f'SrSn2As2 HSE06+SOC (k={K}, nq={NQ}): grid gap {1e3 * gap_grid:.1f} meV, gap at Gamma {1e3 * res["gap_Gamma"]:.1f} meV, '
      f'As-p VB/CB at Gamma {c["weights"][n - 1]:.2f}/{c["weights"][n]:.2f} -> {"INVERTED" if res["inverted_As_p_in_CB"] else "trivial"}', flush=True)
