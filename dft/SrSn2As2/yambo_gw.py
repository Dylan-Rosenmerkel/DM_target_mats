"""G0W0@PBE for the SrSn2As2 Gamma ordering with Quantum ESPRESSO + Yambo: an independent check of the GPAW numbers (2026-11-29).

Why a second code: in GPAW the deciding quantity, the GW correction of the PBE conduction band relative to the valence band at Gamma
(band 24 vs 23), moved by -0.13 eV between K=4 and K=6, and its bare-exchange part alone was still moving 0.4 eV per grid step at K=8
(Coulomb 1/q^2 singularity on a finite k-grid). Yambo treats that singularity with the random-integration method (RIM): the Coulomb
potential is averaged over each small Brillouin-zone cell around q=0 by Monte Carlo instead of being sampled at one point, which is
the standard cure for slow k-convergence of the exchange.

Same physics as gw_run.py: scalar-relativistic PBE (QE averages the fully relativistic pseudopotentials when lspinorb is off), one-shot
G0W0 with the Godby-Needs plasmon pole, quasiparticle corrections at Gamma for 8 bands around the gap; SOC is added afterwards by
yambo_soc.py (same SOC step as GPAW, fed with the Yambo corrections). Different pseudopotentials (norm-conserving with semicore: 68
valence electrons, so the PBE VB/CB at Gamma are bands 34/35 here and 24/25 in GPAW) and different numerics, so agreement is a real test.

Parameters (environment): K (Gamma-centred K^3 grid, default 4), ECUTWFC (Ry, default 60), NBND (bands in nscf/GW, default 300; the
Bruneval-Gonze terminator corrects the band sum), XCUT (response cutoff, Ry; default 8 Ry = 109 eV, matching GPAW's 100 eV), NP (MPI
ranks, default 2). Work directory ~/work/yambo/k{K}; result yambo_k{K}.json there and in dft/SrSn2As2/runs/yambo/. Each step skips
when its output exists, so a killed run resumes at the step it was in.
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN
import os, sys, json, glob, re, subprocess, shutil, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qeio                                                    # noqa: E402

K = int(os.environ.get('K', 4))
ECUT = float(os.environ.get('ECUTWFC', 60))
NBND = int(os.environ.get('NBND', 200))   # 2026-11-29: 300 bands needed 8.7 GB per rank at K6 (wave functions replicated); 200 + band-distributed
XCUT = float(os.environ.get('XCUT', 8))
NP = int(os.environ.get('NP', 2))
FFTG = os.environ.get('FFTG')      # optional FFT cutoff for wave-function products (Ry); default: all density G-vectors (57815 RL)
EXXG = os.environ.get('EXXG')      # optional exchange cutoff EXXRLvcs (Ry). 2026-11-30: the default (all 57815 density G-vectors) sets
                                   # a ~5 MB/state FFT box in the Fock step; K8 needs 65 k x 38 bands of them (> 14 GB) -> OOM at the
                                   # Sigma start. A capped run reuses the screening of the uncapped job (same X parameters).
VXCG = os.environ.get('VXCG')      # optional local-XC cutoff VXCRLvcs (Ry): the Vxc matrix elements share the same FFT box
if K >= 8 and not FFTG:
    sys.exit('K>=8 needs FFTG (default FFT box: K8 with 200 bands needs ~18 GB on 4 ranks; validate FFTG at K4 first)')
QE = os.environ.get('QE_BIN', dmt_expand('~/opt/qe/bin'))
YB = os.environ.get('YAMBO_BIN', dmt_expand('~/opt/yambo_src/yambo-5.2.4-sio/bin'))   # serial-I/O build (system NetCDF is not parallel)
WD = dmt_expand(f'~/work/yambo/k{K}')
MIRROR = os.path.join(HERE, 'runs', 'yambo')
os.makedirs(WD, exist_ok=True); os.makedirs(MIRROR, exist_ok=True)
os.chdir(WD)
if not os.path.exists('pseudo'):
    os.symlink(os.path.join(HERE, 'pseudo'), 'pseudo')


def log(*a):
    print(time.strftime('%F %T'), *a, flush=True)


def run(cmd, out):
    log('run:', cmd)
    with open(out, 'a') as f:
        subprocess.run(cmd, shell=True, check=True, stdout=f, stderr=subprocess.STDOUT)


z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at = qeio.structure(z['zSn'], z['zAs'])
mpi = f'{DMT_MPIRUN} -n {NP}'
nocc = 34                                                      # 68 valence electrons (Sr 10, Sn 14, As 15)

# ---- 1. QE scf + nscf (scalar-relativistic, Gamma-centred K^3 grid, insulator-like small smearing as in the GPAW runs)
if not os.path.exists('scf.done'):
    open('scf.in', 'w').write(qeio.pw_input('scf', at, ecut=ECUT, k=(K, K, K), soc=False, prefix='ssa', conv='1.0d-10', degauss=0.0007))
    run(f'{mpi} {QE}/pw.x -nk {NP} -in scf.in', 'scf.out'); open('scf.done', 'w').close()
if not os.path.exists('nscf.done'):
    open('nscf.in', 'w').write(qeio.pw_input('nscf', at, ecut=ECUT, k=(K, K, K), soc=False, prefix='ssa', nbnd=NBND, conv='1.0d-10',
                                             degauss=0.0007))
    # diago_full_acc: converge the empty states as tightly as the occupied ones (they enter the GW band sums)
    s = open('nscf.in').read().replace('mixing_beta=0.4', "mixing_beta=0.4, diago_full_acc=.true.")
    open('nscf.in', 'w').write(s)
    run(f'{mpi} {QE}/pw.x -nk {NP} -in nscf.in', 'nscf.out'); open('nscf.done', 'w').close()

# ---- 2. p2y + yambo setup (SAVE database)
if not os.path.exists('SAVE/ns.db1'):
    run(f'cd tmp/ssa.save && {YB}/p2y && rm -rf ../../SAVE && mv SAVE ../../', 'p2y.out')
if not os.path.exists('r_setup'):
    # Yambo defaults to a 300 K electronic temperature, which half-fills bands 34/35 across the ~0.1 eV gap: force T = 0
    run(f'{YB}/yambo -i -V gen -Q -F setup.in', 'setup.out')
    s = open('setup.in').read()
    s = re.sub(r'^\s*ElecTemp\s*=.*$', 'ElecTemp= 0.0 eV', s, flags=re.M) if re.search(r'^\s*ElecTemp', s, re.M) else s + 'ElecTemp= 0.0 eV\n'
    s = re.sub(r'^\s*BoseTemp\s*=.*$', 'BoseTemp= 0.0 eV', s, flags=re.M) if re.search(r'^\s*BoseTemp', s, re.M) else s + 'BoseTemp= 0.0 eV\n'
    open('setup.in', 'w').write(s)
    run(f'{YB}/yambo -F setup.in', 'setup.out')

# ---- 3. G0W0 input: plasmon pole (-p p), Newton QP solver (-g n), RIM Coulomb integration (-r)
BASEJOB = f'gw_nb{NBND}' + (f'_fft{FFTG}' if FFTG else '')
JOB = BASEJOB + (f'_exx{EXXG}' if EXXG else '') + (f'_vxc{VXCG}' if VXCG else '')
GWIN = f'{JOB}.in'
if (EXXG or VXCG) and not os.path.isdir(JOB) and os.path.isdir(BASEJOB):
    # screening (ndb.pp*), dipoles and RIM do not depend on EXXRLvcs: start from the uncapped job's databases
    os.makedirs(JOB)
    for f in glob.glob(os.path.join(BASEJOB, 'ndb.*')):     # NOT ndb.HF_and_locXC / ndb.QP: those must be recomputed with the cut
        if os.path.basename(f).split('_fragment')[0] in ('ndb.pp', 'ndb.dipoles', 'ndb.RIM'):
            shutil.copy(f, JOB)
    log(f'copied {len(os.listdir(JOB))} databases from {BASEJOB} (screening reused)')
if (EXXG or VXCG) and not os.path.exists(GWIN) and os.path.exists(f'{BASEJOB}.in'):
    s0 = open(f'{BASEJOB}.in').read()
    if EXXG:
        s0 = re.sub(r'^\s*EXXRLvcs\s*=.*$', f'EXXRLvcs= {EXXG} Ry', s0, flags=re.M)
    if VXCG:
        s0 = re.sub(r'^\s*VXCRLvcs\s*=.*$', f'VXCRLvcs= {VXCG} Ry', s0, flags=re.M)
    if NP > 1:   # the base input may have been written for another rank count
        for key, val in (('X_and_IO_CPU', f'"1 1 1 {NP} 1"'), ('DIP_CPU', f'"1 {NP} 1"'), ('SE_CPU', f'"1 1 {NP}"')):
            s0 = re.sub(rf'^\s*{key}\s*=.*$', f'{key}= {val}', s0, flags=re.M)
    open(GWIN, 'w').write(s0)
if not os.path.exists(GWIN):
    run(f'{YB}/yambo -F {GWIN} -p p -g n -r -V qp -V par -Q', 'gen.out')
    s = open(GWIN).read()

    def setv(s, key, val):
        new, n = re.subn(rf'^(\s*{key}\s*=).*$', rf'\g<1> {val}', s, flags=re.M)
        assert n, key
        return new
    s = setv(s, 'RandQpts', '1000000')
    s = setv(s, 'RandGvec', '1   RL')
    s = setv(s, 'NGsBlkXp', f'{XCUT}  Ry')
    s = setv(s, 'PPAPntXp', '27.21138 eV')
    s = setv(s, 'GTermKind', '"BG"')
    s = setv(s, 'DysSolver', '"n"')
    s = s + 'ElecTemp= 0.0 eV\nBoseTemp= 0.0 eV\n'
    if FFTG:
        s = s + f'FFTGvecs= {FFTG} Ry\n'
    if NP > 1:   # distribute bands (each rank loads only its share of the wave functions) instead of G-vectors (replicates them)
        s = setv(s, 'X_and_IO_ROLEs', '"q g k c v"'); s = setv(s, 'X_and_IO_CPU', f'"1 1 1 {NP} 1"')
        s = setv(s, 'DIP_ROLEs', '"k c v"'); s = setv(s, 'DIP_CPU', f'"1 {NP} 1"')
        s = setv(s, 'SE_ROLEs', '"q qp b"'); s = setv(s, 'SE_CPU', f'"1 1 {NP}"')
    s = re.sub(r'(%\s*BndsRnXp\s*\n)\s*\d+\s*\|\s*\d+\s*\|', rf'\g<1>  1 | {NBND} |', s)
    s = re.sub(r'(%\s*GbndRnge\s*\n)\s*\d+\s*\|\s*\d+\s*\|', rf'\g<1>  1 | {NBND} |', s)
    s = re.sub(r'(%\s*LongDrXp\s*\n).*\n', r'\g<1> 1.000000 | 1.000000 | 1.000000 |\n', s)
    s = re.sub(r'(%\s*QPkrange.*\n).*\n', rf'\g<1>  1|  1| {nocc - 3}| {nocc + 4}|\n', s)
    open(GWIN, 'w').write(s)

if not os.path.exists(f'o-{JOB}.qp'):
    run(f'{mpi} {YB}/yambo -F {GWIN} -J {JOB}', f'{JOB}.out')

# ---- 4. parse o-gw.qp: K-point, band, Eo, E-Eo, Sc(Eo)
qp = [l.split() for l in open(f'o-{JOB}.qp') if l.strip() and not l.lstrip().startswith('#')]
qp = np.array([[float(x) for x in r[:5]] for r in qp])
qp = qp[qp[:, 0] == 1]                                          # Gamma
bands = qp[:, 1].astype(int); e0 = qp[:, 2]; de = qp[:, 3]
iv, ic = list(bands).index(nocc), list(bands).index(nocc + 1)
res = dict(code='QE 7.3.1 + Yambo 5.2.4', K=K, FFTG_Ry=FFTG, EXXRLvcs_Ry=EXXG, VXCRLvcs_Ry=VXCG, ECUTWFC_Ry=ECUT, NBND=NBND, XCUT_Ry=XCUT, ppa=True, rim=True, terminator='BG',
           nocc=nocc, bands=bands.tolist(), eps_pbe_rel=e0.tolist(), dqp=de.tolist(),
           d_cb_vb=float(de[ic] - de[iv]), gap_pbe_scalar=float(e0[ic] - e0[iv]), gap_qp_scalar=float(e0[ic] + de[ic] - e0[iv] - de[iv]))
out = f'yambo_k{K}_{JOB[3:]}.json'
json.dump(res, open(out, 'w'), indent=1)
shutil.copy(out, MIRROR)
for f in ('scf.in', 'nscf.in', GWIN):
    shutil.copy(f, os.path.join(MIRROR, f'k{K}_{f}'))
log(f'K={K}: scalar PBE gap {res["gap_pbe_scalar"]:.3f} eV, dqp(CB)-dqp(VB) {res["d_cb_vb"]:+.3f} eV, scalar QP gap {res["gap_qp_scalar"]:+.3f} eV')
