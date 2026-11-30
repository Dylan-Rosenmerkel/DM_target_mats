"""Functional correction without SOC: Delta_n(k) = E_n^{r2SCAN}(k) - E_n^{PBE}(k) at the key k-points, both scalar-relativistic.

Why: QE 7.3 cannot run meta-GGAs (r2SCAN, mBJ) with noncollinear spins/SOC. The standard workaround is additive:
E^{r2SCAN+SOC}(k) ~ E^{PBE+SOC}(k) + Delta(k), with energies referenced to the VBM of each functional. This is fine for
states far from the SOC-driven inversion (the off-L CB pocket, L, T, F); near Gamma, where SOC reorders bands, it is only
indicative.

Usage (in a dir with scf_r2scan / scf_pbe done, prefixes r2scan / pbe): python delta_functional.py nscf_r2scan|nscf_pbe|analyse
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, sys, json, subprocess, numpy as np
import qeio, kpaths
REPO = os.environ.get('REPO', os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')))
sys.path.insert(0, os.path.join(REPO, 'src'))
from dmtargets import qe_tools as Q

NP = int(os.environ.get('NP', 2)); NOCC = 34          # scalar-relativistic: 68 electrons / 2
BIN = {'r2scan': dmt_expand('~/opt/qe_xc/bin'), 'pbe': dmt_expand('~/opt/qe/bin')}
DFT = {'r2scan': "input_dft='r2scan',", 'pbe': ''}
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')


def atoms():
    z = json.load(open('relaxed.json')); return qeio.structure(z['zSn'], z['zAs'])


def kpoints(at):
    lab, pts = [], []
    for kx in (0.0, 0.03, 0.045, 0.055, 0.065, 0.08):                  # in-plane line through Gamma (ring region)
        lab.append(f'kx={kx}'); pts.append(kpaths.cart_to_crystal([kx, 0, 0], at))
    for name, k in [('VBM_spot', (0.999, 0.039, 0.037)), ('pocket', (0.141, 0.559, 0.142)), ('L', (0.5, 0, 0)),
                    ('T', (0.5, 0.5, 0.5)), ('F', (0.5, 0.5, 0))]:
        lab.append(name); pts.append(np.array(k, float))
    return lab, np.array([np.ravel(p) for p in pts])


def nscf(f):
    at = atoms(); lab, k = kpoints(at)
    txt = qeio.pw_input('bands', atoms=at, ecut=80, soc=False, prefix=f, nbnd=44, kpts_list=k, conv='1d-10', extra_sys=DFT[f])
    open(f'bands_{f}.in', 'w').write(txt)
    subprocess.run(f"{DMT_MPIRUN} -np {NP} {BIN[f]}/pw.x -nk {NP} -in bands_{f}.in > bands_{f}.out 2>&1",
                   shell=True, check=True, env=ENV)


def analyse():
    at = atoms(); lab, _ = kpoints(at); out = {}
    E = {f: np.asarray(Q.read_pw_bands(f'bands_{f}.out')[1]) for f in ('pbe', 'r2scan')}
    for f in E:     # reference: highest occupied level among these k-points
        E[f] = E[f] - E[f][:, NOCC - 1].max()
    for i, l in enumerate(lab):
        out[l] = {f'band{n + 1}': dict(pbe=float(E['pbe'][i, n]), r2scan=float(E['r2scan'][i, n]),
                                       delta=float(E['r2scan'][i, n] - E['pbe'][i, n])) for n in range(NOCC - 2, NOCC + 2)}
    gaps = {f: float(E[f][:, NOCC].min() - E[f][:, NOCC - 1].max()) for f in E}
    out['_summary'] = dict(gap_on_these_k=gaps, note='energies relative to the max VB among these k; no SOC')
    json.dump(out, open('delta_functional.json', 'w'), indent=1)
    for l in lab:
        print(f"{l:10s} VB pbe {out[l][f'band{NOCC}']['pbe']:+.3f} r2 {out[l][f'band{NOCC}']['r2scan']:+.3f} | "
              f"CB pbe {out[l][f'band{NOCC + 1}']['pbe']:+.3f} r2 {out[l][f'band{NOCC + 1}']['r2scan']:+.3f}")
    print(out['_summary'])


if __name__ == '__main__':
    st = sys.argv[1]
    if st.startswith('nscf_'):
        nscf(st.split('_')[1])
    else:
        analyse()
