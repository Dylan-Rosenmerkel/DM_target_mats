"""Dielectric-tensor calculations for SrSn2As2 (PBE+SOC).

Stages:
  scf_fixed  : SCF with fixed occupations (insulating) on a k-grid, needed by ph.x epsil
  ph_eps     : ph.x DFPT epsilon_inf (ion-clamped) + Born charges (q=0)
  nscf_full  : nscf on full uniform grid (nosym, noinv) with many empty bands for epsilon.x
  ipa_eps    : epsilon.x independent-particle eps2(w), eps1(w)
Usage: python dielectric.py K stage [stage ...]     (K = k-grid size, e.g. 8)
"""
try:                                   # machine settings: $DMT_MPIRUN etc. (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, sys, subprocess, json
import qeio
from pipeline import run, relaxed_atoms, ECUT, QE, NP, ENV

K = int(sys.argv[1]); stages = sys.argv[2:]
pre = f'fx{K}'
for st in stages:
    if st == 'scf_fixed':
        run(f'scf_fixed_k{K}', qeio.pw_input('scf', atoms=relaxed_atoms(), ecut=ECUT, k=(K, K, K), soc=True, prefix=pre,
                                             conv='1d-12', occupations='fixed', nbnd=68))
    elif st == 'ph_eps':
        txt = f"""ph eps
&inputph
  prefix='{pre}', outdir='./tmp', fildyn='eps_k{K}.dyn', epsil=.true., trans=.false., tr2_ph=1.0d-16
/
0.0 0.0 0.0
"""
        open(f'ph_eps_k{K}.in', 'w').write(txt)
        subprocess.run(f"{DMT_MPIRUN} -np {NP} {QE}/ph.x -nk {NP} -in ph_eps_k{K}.in > ph_eps_k{K}.out 2>&1",
                       shell=True, check=True, env=ENV)
    elif st == 'nscf_full':
        run(f'nscf_full_k{K}', qeio.pw_input('nscf', atoms=relaxed_atoms(), ecut=ECUT, k=(K, K, K), soc=True, prefix=pre,
                                             nbnd=140, conv='1d-10', occupations='fixed', extra_sys='nosym=.true., noinv=.true.'))
    elif st == 'ipa_eps':
        txt = f"""&inputpp
  outdir='./tmp', prefix='{pre}', calculation='eps'
/
&energy_grid
  smeartype='gauss', intersmear=0.01, wmin=0.0, wmax=12.0, nw=2400
/
"""
        open(f'ipa_eps_k{K}.in', 'w').write(txt)
        subprocess.run(f"{DMT_MPIRUN} -np {NP} {QE}/epsilon.x -nk {NP} -in ipa_eps_k{K}.in > ipa_eps_k{K}.out 2>&1",
                       shell=True, check=True, env=ENV)
        for f in ['epsr', 'epsi']:
            if os.path.exists(f + '_' + pre + '.dat'):
                os.rename(f + '_' + pre + '.dat', f'{f}_k{K}.dat')
print('dielectric done', stages, flush=True)
