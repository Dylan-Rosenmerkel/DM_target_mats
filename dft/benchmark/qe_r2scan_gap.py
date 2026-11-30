"""Scalar-relativistic r2SCAN gaps with Quantum ESPRESSO, to cross-check GPAW's r2SCAN (which disagrees with QE and JHU by
~200 meV at L in SrSn2As2 while the two codes' PBE bands agree to ~10 meV).

Same structures and edge k-sets as gap_benchmark.py; PseudoDojo FR potentials used without SOC (QE j-averages them), 80 Ry,
8^3 SCF, bands at the edge k-set. Also runs PBE with the same settings so the code comparison is like for like.
Usage: python qe_r2scan_gap.py MATERIAL       (cwd: work dir; NP env = MPI ranks)   -> qe_r2scan_<MATERIAL>.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from gap_benchmark import MATERIALS
from qe_soc_bench import PSEUDO, zval
from qe_hybrid_gap import eigs, PSEUDO_DIR
import subprocess

QE = dmt_expand(os.environ.get('QE_BIN', '~/opt/qe_xc/bin'))   # r2SCAN needs the libxc build (~/opt/qe: 'libxc needed')
NP = int(os.environ.get('NP', 4))


def inp(at, calc, xc, kblock, nbnd, prefix):
    species = sorted(set(at.get_chemical_symbols()))
    dft = "input_dft='r2scan', " if xc == 'r2scan' else ''
    s = [f"&control\n  calculation='{calc}', prefix='{prefix}', outdir='./tmp', pseudo_dir='{PSEUDO_DIR}', verbosity='high'\n/",
         f"&system\n  ibrav=0, nat={len(at)}, ntyp={len(species)}, ecutwfc=80, nbnd={nbnd}, {dft}\n  occupations='smearing', smearing='gauss', degauss=0.002\n/",
         "&electrons\n  conv_thr=1d-9" + (", diago_full_acc=.true." if calc == 'bands' else '') + "\n/",
         'ATOMIC_SPECIES'] + [f'{el} 1.0 {PSEUDO[el]}.upf' for el in species]
    s += ['CELL_PARAMETERS angstrom'] + [' '.join(f'{x:.10f}' for x in v) for v in at.cell[:]]
    s += ['ATOMIC_POSITIONS crystal'] + [f'{a.symbol} ' + ' '.join(f'{x:.10f}' for x in p) for a, p in zip(at, at.get_scaled_positions())]
    return '\n'.join(s) + '\n' + kblock


def run(name):
    subprocess.run(f'{DMT_MPIRUN} -np {NP} {QE}/pw.x -nk {NP} -in {name}.in > {name}.out 2>&1', shell=True, check=True)


name = sys.argv[1]
build, eg, note, pts, kg, char, char_lab, compare = MATERIALS[name]
at = build(); nel = int(round(sum(zval(el) for el in at.get_chemical_symbols()))); nv = nel // 2; nbnd = nv + 8
d = f'r2_{name}'; os.makedirs(d, exist_ok=True); os.chdir(d)
ks = np.array(list(pts.values()), float); labels = list(pts.keys())
res = dict(material=name, eg_expt=eg, labels=labels)
for xc in ('pbe', 'r2scan'):
    open(f'scf_{xc}.in', 'w').write(inp(at, 'scf', xc, f'K_POINTS automatic\n{kg[0]} {kg[1]} {kg[2]} 0 0 0\n', nbnd, xc)); run(f'scf_{xc}')
    open(f'bands_{xc}.in', 'w').write(inp(at, 'bands', xc, f'K_POINTS crystal\n{len(ks)}\n' + ''.join(f'{k[0]} {k[1]} {k[2]} 1\n' for k in ks),
                                         nbnd, xc)); run(f'bands_{xc}')
    E = eigs(f'bands_{xc}.out')
    vb, cb = E[:, nv - 1], E[:, nv]
    res[xc] = dict(gap=float(cb.min() - vb.max()), vbm_at=labels[int(np.argmax(vb))], cbm_at=labels[int(np.argmin(cb))],
                   vb=(vb - vb.max()).tolist(), cb=(cb - vb.max()).tolist())
    print(f'{name} QE {xc} (no SOC): gap {1e3 * res[xc]["gap"]:.0f} meV  (VBM {res[xc]["vbm_at"]}, CBM {res[xc]["cbm_at"]})', flush=True)
os.chdir('..')
json.dump(res, open(f'qe_r2scan_{name}.json', 'w'), indent=1)
