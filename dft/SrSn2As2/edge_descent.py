"""Locate a band extremum with direct DFT (pw.x 'bands' calls on 7-point stars), starting from a Wannier guess.

Pattern search: evaluate the band at k0 and k0 +- dk e_i (crystal coordinates); move to the best point; if the centre is
best, halve dk. Stops at dk < dk_min. ~7 k-points per step, ~25 s per k-point with SOC on 4 cores.

Usage: python edge_descent.py cb|vb k1 k2 k3 [dk0] [tag]      (run from the work dir that holds tmp/soc.save)
Output: descent_<tag>.json (history of points and energies, final extremum).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, sys, json, shutil, subprocess, numpy as np
import qeio
REPO = os.environ.get('REPO', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')))
sys.path.insert(0, os.path.join(REPO, 'src'))
from dmtargets import qe_tools as Q

QE = os.environ.get('QE_BIN', dmt_expand('~/opt/qe/bin'))
NP = int(os.environ.get('NP', 4)); NOCC = 68; ECUT = 80
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')


def band_at(kpts, name, pre):
    z = json.load(open('relaxed.json')); at = qeio.structure(z['zSn'], z['zAs'])
    open(name + '.in', 'w').write(qeio.pw_input('bands', atoms=at, ecut=ECUT, soc=True, prefix=pre, nbnd=76,
                                                kpts_list=kpts, conv='1d-10'))
    subprocess.run(f"{DMT_MPIRUN} -np {NP} {QE}/pw.x -nk {min(NP, len(kpts))} -in {name}.in > {name}.out 2>&1",
                   shell=True, check=True, env=ENV)
    return np.asarray(Q.read_pw_bands(name + '.out')[1])


def main():
    which = sys.argv[1]; k0 = np.array([float(x) for x in sys.argv[2:5]])
    dk = float(sys.argv[5]) if len(sys.argv) > 5 else 0.02
    tag = sys.argv[6] if len(sys.argv) > 6 else which
    band = NOCC if which == 'cb' else NOCC - 1; sgn = 1.0 if which == 'cb' else -1.0
    pre = f'desc_{tag}'
    if not os.path.isdir(f'tmp/{pre}.save'):
        shutil.copytree('tmp/soc.save', f'tmp/{pre}.save')
    hist = []; best_e = None; step = 0
    while dk >= 0.0025 and step < 25:
        pts = [k0] + [k0 + s * dk * np.eye(3)[i] for i in range(3) for s in (-1, 1)]
        e = band_at(np.array(pts), f'{pre}_{step}', pre)
        eb = e[:, band]; vb = e[:, NOCC - 1]; cb = e[:, NOCC]
        hist += [dict(k=p.tolist(), e=float(x), vb=float(v), cb=float(c), dk=dk) for p, x, v, c in zip(pts, eb, vb, cb)]
        i = int(np.argmin(sgn * eb))
        if i == 0:
            dk /= 2
        else:
            k0 = pts[i]
        best_e = float(eb[i]); step += 1
        print(f'step {step}: best {best_e:.4f} eV at {np.round(k0, 4)}, dk -> {dk}', flush=True)
        json.dump(dict(which=which, k_best=k0.tolist(), e_best=best_e, history=hist), open(f'descent_{tag}.json', 'w'), indent=1)
    shutil.rmtree(f'tmp/{pre}.save', ignore_errors=True)


if __name__ == '__main__':
    main()
