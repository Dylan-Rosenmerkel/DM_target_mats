"""SrSn2As2 production pipeline: relax (PBE) -> SCF (PBE+SOC) -> bands (SOC, noSOC) -> fine lines for v_F.
Usage: python pipeline.py [stage ...]   stages: relax scf_soc bands_soc scf_nosoc bands_nosoc fine_soc
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, re, sys, json, subprocess, numpy as np
import qeio, kpaths
QE = os.environ.get('QE_BIN', dmt_expand('~/opt/qe/bin'))
NP = int(os.environ.get('NP', 4)); ECUT = 80; KGRID = (8, 8, 8)
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')


def run(name, text, nk=4, prog='pw.x'):
    open(name + '.in', 'w').write(text)
    cmd = f"{DMT_MPIRUN} -np {NP} {QE}/{prog} -nk {min(nk, NP)} -in {name}.in > {name}.out 2>&1"
    print('running', name, flush=True); subprocess.run(cmd, shell=True, check=True, env=ENV)


def relaxed_atoms():
    if os.path.exists('relaxed.json'):
        z = json.load(open('relaxed.json')); return qeio.structure(z['zSn'], z['zAs'])
    return qeio.structure()


def parse_relax(out='relax.out'):
    txt = open(out).read()
    blk = txt.split('Begin final coordinates')[1].split('End final coordinates')[0]
    pos = re.findall(r'(Sn|As)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)', blk)
    zSn = float([p for p in pos if p[0] == 'Sn'][0][1]); zAs = float([p for p in pos if p[0] == 'As'][0][1])
    json.dump({'zSn': zSn, 'zAs': zAs}, open('relaxed.json', 'w'), indent=1); return zSn, zAs


def nbnd_soc():
    return 68 + 32   # 68 valence electrons (spinor bands) + 32 empty


if __name__ == '__main__':      # guard: sensitivity.py / dielectric.py import run() from here
    stages = sys.argv[1:] or ['relax', 'scf_soc', 'bands_soc', 'fine_soc', 'scf_nosoc', 'bands_nosoc']
    for st in stages:
        if st == 'relax':
            run('relax', qeio.pw_input('relax', ecut=ECUT, k=KGRID, soc=False, prefix='rlx', conv='1d-10', relax_block=True,
                                      extra_ctrl=", forc_conv_thr=1.0d-4, etot_conv_thr=1.0d-6"))
            print('relaxed z:', parse_relax())
        elif st == 'scf_soc':
            run('scf_soc', qeio.pw_input('scf', atoms=relaxed_atoms(), ecut=ECUT, k=KGRID, soc=True, prefix='soc', conv='1d-10'), nk=4)
        elif st == 'scf_nosoc':
            run('scf_nosoc', qeio.pw_input('scf', atoms=relaxed_atoms(), ecut=ECUT, k=KGRID, soc=False, prefix='nosoc', conv='1d-10'), nk=4)
        elif st in ('bands_soc', 'bands_nosoc'):
            soc = st.endswith('_soc') and not st.endswith('nosoc')
            k, x, lab = kpaths.path(npts_per_invA=40, atoms=relaxed_atoms())
            np.save(f'{st}_kx.npy', x); json.dump(lab, open(f'{st}_labels.json', 'w'))
            run(st, qeio.pw_input('bands', atoms=relaxed_atoms(), ecut=ECUT, soc=soc, prefix='soc' if soc else 'nosoc',
                                  nbnd=nbnd_soc() if soc else 50, kpts_list=k, conv='1d-10'), nk=4)
        elif st == 'fine_soc':
            lines = kpaths.fine_lines((0, 0, 0), kmax=0.12, n=49, atoms=relaxed_atoms())
            allk = np.vstack([lines[d][1] for d in 'xyz'])
            np.save('fine_soc_t.npy', lines['x'][0])
            run('fine_soc', qeio.pw_input('bands', atoms=relaxed_atoms(), ecut=ECUT, soc=True, prefix='soc', nbnd=80,
                                         kpts_list=allk, conv='1d-10'), nk=4)
    print('pipeline done', flush=True)
