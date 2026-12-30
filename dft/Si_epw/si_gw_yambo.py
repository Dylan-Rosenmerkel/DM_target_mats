"""G0W0@PBE quasiparticle corrections for silicon on the EPW coarse grid (2026-12-04), for GW-corrected hole bands in EPW.

Why: converged PBE(+SOC) EPW calculations overestimate the Si hole mobility; the PBE valence bands are slightly too light. Replacing
the PBE eigenvalues on the coarse grid by GW ones (EPW eig_read; phonons and PBE couplings unchanged) is the standard correction
(Ponce, Margine, Giustino, PRB 97, 121201 (2018)). The corrections are computed scalar-relativistically and then added to the SOC PBE
energies by run_si_epw_soc_gw.sh (si_gw_eig.py): SOC changes the valence top by ~44 meV, the GW correction varies smoothly with energy.

Steps (each skips when its output exists):
  1. QE scf + nscf (force_symmorphic: Yambo's p2y rejects the diamond glide/screw operations), scalar-relativistic (the FR ONCV pseudopotential of the SOC run, j-averaged by QE), ecutwfc 40 Ry, Gamma-centred
     K^3 grid (irreducible k), NBND bands, diago_full_acc
  2. p2y + yambo setup (T = 0)
  3. G0W0: Godby-Needs plasmon pole, Newton solver, RIM Coulomb integration, Bruneval-Gonze terminator; corrections at every
     irreducible k for bands 1..NQPB (all bands of the SOC EPW nscf: 32 spinor bands = 16 scalar bands)
  4. qp.json: irreducible k (cartesian, 2pi/a), PBE energies, corrections; gaps
Parameters (env): K (8, the EPW coarse grid), ECUTWFC (40), NBND (150), XCUT (response cutoff, Ry; 6), NQPB (16), NP (MPI ranks, 8),
  STOP_BEFORE_GW=1 (only steps 1-2 and the GW input: quick validation)
Work dir $DMT_WORK/yambo_si/k{K}.
    K=8 NP=8 python dft/Si_epw/si_gw_yambo.py
"""
import json, os, re, subprocess, sys, time
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../src'))
from dmtargets.paths import expand as dmt_expand, MPIRUN as DMT_MPIRUN   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
K = int(os.environ.get('K', 8)); ECUT = float(os.environ.get('ECUTWFC', 40)); NBND = int(os.environ.get('NBND', 150))
XCUT = float(os.environ.get('XCUT', 6)); NQPB = int(os.environ.get('NQPB', 16)); NP = int(os.environ.get('NP', 8))
QE = os.environ.get('QE_BIN', dmt_expand('~/opt/qe/bin'))
YB = os.environ.get('YAMBO_BIN', dmt_expand('~/opt/yambo_src/yambo-5.2.4-sio/bin'))
WD = dmt_expand(f'~/work/yambo_si/k{K}')
os.makedirs(WD, exist_ok=True); os.chdir(WD)
mpi = f'{DMT_MPIRUN} -n {NP}'
NOCC = 4


def log(*a):
    print(time.strftime('%F %T'), *a, flush=True)


def run(cmd, out):
    log('run:', cmd)
    with open(out, 'a') as f:
        subprocess.run(cmd, shell=True, check=True, stdout=f, stderr=subprocess.STDOUT)


def pw(calc, extra_sys='', extra_el=''):
    return f"""&control calculation='{calc}', prefix='si', pseudo_dir='{HERE}/pseudo', outdir='./tmp' /
&system ibrav=2, celldm(1)=10.2631, nat=2, ntyp=1, ecutwfc={ECUT}, force_symmorphic=.true.{extra_sys} /
&electrons conv_thr=1d-12{extra_el} /
ATOMIC_SPECIES
  Si 28.0855 Si_ONCV_PBE_FR-1.1.upf
ATOMIC_POSITIONS alat
  Si 0.00 0.00 0.00
  Si 0.25 0.25 0.25
K_POINTS automatic
{K} {K} {K} 0 0 0
"""


# ---- 1. QE
if not os.path.exists('scf.done'):
    open('scf.in', 'w').write(pw('scf'))
    run(f'{mpi} {QE}/pw.x -nk {NP} -in scf.in', 'scf.out'); open('scf.done', 'w').close()
if not os.path.exists('nscf.done'):
    open('nscf.in', 'w').write(pw('nscf', f', nbnd={NBND}', ', diago_full_acc=.true.'))
    run(f'{mpi} {QE}/pw.x -nk {NP} -in nscf.in', 'nscf.out'); open('nscf.done', 'w').close()
nout = open('nscf.out').read()
nk = int(re.search(r'number of k points=\s*(\d+)', nout).group(1))
kc = np.array([[float(x) for x in m] for m in re.findall(r'k\(\s*\d+\) = \(\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\), wk', nout)[:nk]])

# ---- 2. Yambo database
if not os.path.exists('SAVE/ns.db1'):
    run(f'cd tmp/si.save && {YB}/p2y && rm -rf ../../SAVE && mv SAVE ../../', 'p2y.out')
if not os.path.exists('r_setup'):
    run(f'{YB}/yambo -i -V gen -Q -F setup.in', 'setup.out')
    s = open('setup.in').read()
    for key in ('ElecTemp', 'BoseTemp'):
        s = re.sub(rf'^\s*{key}\s*=.*$', f'{key}= 0.0 eV', s, flags=re.M) if re.search(rf'^\s*{key}', s, re.M) else s + f'{key}= 0.0 eV\n'
    open('setup.in', 'w').write(s)
    run(f'{YB}/yambo -F setup.in', 'setup.out')

# ---- 3. G0W0 input
JOB = f'gw_nb{NBND}_x{XCUT:g}'
GWIN = f'{JOB}.in'
if not os.path.exists(GWIN):
    run(f'{YB}/yambo -F {GWIN} -p p -g n -r -V qp -V par -Q', 'gen.out')
    s = open(GWIN).read()

    def setv(s, key, val):
        new, n = re.subn(rf'^(\s*{key}\s*=).*$', rf'\g<1> {val}', s, flags=re.M)
        assert n, key
        return new
    s = setv(s, 'RandQpts', '1000000'); s = setv(s, 'RandGvec', '1   RL')
    s = setv(s, 'NGsBlkXp', f'{XCUT}  Ry'); s = setv(s, 'PPAPntXp', '27.21138 eV')
    s = setv(s, 'GTermKind', '"BG"'); s = setv(s, 'DysSolver', '"n"')
    s += 'ElecTemp= 0.0 eV\nBoseTemp= 0.0 eV\n'
    if NP > 1:
        s = setv(s, 'X_and_IO_ROLEs', '"q g k c v"'); s = setv(s, 'X_and_IO_CPU', f'"1 1 1 {NP} 1"')
        s = setv(s, 'DIP_ROLEs', '"k c v"'); s = setv(s, 'DIP_CPU', f'"1 {NP} 1"')
        s = setv(s, 'SE_ROLEs', '"q qp b"'); s = setv(s, 'SE_CPU', f'"1 1 {NP}"')
    s = re.sub(r'(%\s*BndsRnXp\s*\n)\s*\d+\s*\|\s*\d+\s*\|', rf'\g<1>  1 | {NBND} |', s)
    s = re.sub(r'(%\s*GbndRnge\s*\n)\s*\d+\s*\|\s*\d+\s*\|', rf'\g<1>  1 | {NBND} |', s)
    s = re.sub(r'(%\s*LongDrXp\s*\n).*\n', r'\g<1> 1.000000 | 1.000000 | 1.000000 |\n', s)
    s = re.sub(r'(%\s*QPkrange.*\n).*\n', rf'\g<1>  1| {nk}| 1| {NQPB}|\n', s)
    open(GWIN, 'w').write(s)
    log(f'GW input {GWIN}: {nk} irreducible k, bands 1-{NQPB}, {NBND} bands in the sums, response cutoff {XCUT} Ry')
s = open(GWIN).read()                                          # the input may have been written for another rank count (prep job)
for key, val in (('X_and_IO_CPU', f'"1 1 1 {NP} 1"'), ('DIP_CPU', f'"1 {NP} 1"'), ('SE_CPU', f'"1 1 {NP}"')):
    s = re.sub(rf'^(\s*{key}\s*=).*$', rf'\g<1> {val}', s, flags=re.M)
open(GWIN, 'w').write(s)
if os.environ.get('STOP_BEFORE_GW') == '1':
    log('STOP_BEFORE_GW: setup and input ready'); sys.exit(0)
if not os.path.exists(f'o-{JOB}.qp'):
    run(f'{mpi} {YB}/yambo -F {GWIN} -J {JOB}', f'{JOB}.out')

# ---- 4. parse
qp = np.array([[float(x) for x in l.split()[:4]] for l in open(f'o-{JOB}.qp') if l.strip() and not l.lstrip().startswith('#')])
ik, ib, e0, de = qp[:, 0].astype(int), qp[:, 1].astype(int), qp[:, 2], qp[:, 3]
E0 = np.full((nk, NQPB), np.nan); DQ = np.full((nk, NQPB), np.nan)
E0[ik - 1, ib - 1] = e0; DQ[ik - 1, ib - 1] = de
assert np.isfinite(DQ).all(), 'missing QP corrections'
# Yambo's k order must be QE's (the k coordinates above come from nscf.out): compare the PBE energies (both relative to the VBM)
import xml.etree.ElementTree as ET
Eqe = np.array([[float(x) for x in k.find('eigenvalues').text.split()] for k in
                ET.parse('tmp/si.save/data-file-schema.xml').getroot().findall('.//band_structure/ks_energies')]) * 27.211386245988
Eqe = Eqe[:, :NQPB] - Eqe[:, NOCC - 1].max()
dmax = float(np.abs((E0 - E0[:, NOCC - 1].max()) - Eqe).max())
log(f'Yambo vs QE PBE energies (k order check): max diff {dmax * 1e3:.2f} meV')
assert dmax < 5e-3, 'Yambo k order or energies differ from QE'
ev, ec = E0[:, NOCC - 1] + DQ[:, NOCC - 1], E0[:, NOCC] + DQ[:, NOCC]
res = dict(code='QE 7.3.1 + Yambo 5.2.4, G0W0@PBE (scalar), PPA, RIM, BG terminator', K=K, ECUTWFC=ECUT, NBND=NBND, XCUT_Ry=XCUT,
           nk_irr=nk, k_cart_2pi_a=kc.tolist(), e_pbe_eV=E0.tolist(), dqp_eV=DQ.tolist(),
           gap_pbe_grid=float(E0[:, NOCC].min() - E0[:, NOCC - 1].max()), gap_qp_grid=float(ec.min() - ev.max()),
           vb_width_pbe=float(E0[:, NOCC - 1].max() - E0[:, 0].min()), vb_width_qp=float(ev.max() - (E0[:, 0] + DQ[:, 0]).min()))
json.dump(res, open('qp.json', 'w'), indent=1)
log(f'grid gaps: PBE {res["gap_pbe_grid"]:.3f} eV -> G0W0 {res["gap_qp_grid"]:.3f} eV; valence width PBE {res["vb_width_pbe"]:.2f} -> '
    f'{res["vb_width_qp"]:.2f} eV (expt ~12.5)')
