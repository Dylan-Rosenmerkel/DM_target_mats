"""Zero-point renormalisation of the SrSn2As2 gap at Gamma by the special displacement method (src/dftkit/zpr.py).

1. Force constants: GPAW PBE (no SOC), PW 500 eV, 2x2x2 supercell (40 atoms) of the primitive cell at the experimental structure,
   phonopy finite displacements (0.02 A); the forces of the undisplaced supercell are subtracted (the experimental structure is not a
   PBE equilibrium, so residual forces would otherwise bias the force constants).
2. ZG supercells (same 2x2x2, commensurate q = the 8 q-points of the 2x2x2 grid), two sign seeds (+/-) to estimate the residual
   cross-term error.
3. Gap: r2SCAN SCF (Gamma-centred 2^3 grid = 4^3-equivalent of the primitive cell) + non-self-consistent SOC on that grid; the gap at
   supercell Gamma (primitive Gamma and the zone-boundary points fold onto it) and the As-p character of the edges, for the pristine
   and the displaced supercells.  ZPR = E_g(ZG) - E_g(pristine), averaged over the two seeds.
Usage: mpiexec -n 4 gpaw python zpr_run.py   (cwd = work dir; resumable: phonopy_fc.yaml, zpr_SrSn2As2.json)
Env: SC (2), KSC (2), XC (r2scan), ECUT_FC (500), ECUT (600), SMOKE=1 for a tiny plumbing test.
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from ase.build import make_supercell
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from dftkit.gpaw_gap import robust_scf, soc_gap, gpaw_parallel
from dftkit.zpr import force_constants, zg_displacements

SMOKE = os.environ.get('SMOKE') == '1'
SC = int(os.environ.get('SC', 1 if SMOKE else 2)); KSC = int(os.environ.get('KSC', 1 if SMOKE else 2))
XC = os.environ.get('XC', 'r2scan')
KFC = int(os.environ.get('KFC', 1 if SMOKE else 3)); WFC = float(os.environ.get('WFC', 0.1))
ECUT_FC = int(os.environ.get('ECUT_FC', 250 if SMOKE else 500)); ECUT = int(os.environ.get('ECUT', 250 if SMOKE else 600))
OUT = 'zpr_SrSn2As2.json'
res = json.load(open(OUT)) if os.path.exists(OUT) else {}


def log(*a):
    if world.rank == 0:
        print(*a, flush=True)


def save():
    if world.rank == 0:
        json.dump(res, open(OUT, 'w'), indent=1)


z = json.load(open(os.path.join(HERE, 'expt_z.json')))
prim = qeio.structure(z['zSn'], z['zAs'])
P = np.eye(3, dtype=int) * SC


def forces_from_txt(txt, n):
    """Forces of a finished GPAW run, parsed from its text log (resume after a container restart); None if not finished."""
    if not os.path.exists(txt):
        return None
    t = open(txt).read()
    if 'Forces  # eV/Ang' not in t:
        return None
    rows = t.split('Forces  # eV/Ang')[-1].splitlines()
    f = [[float(x) for x in r.split('|')[1:4]] for r in rows if r.count('|') >= 4 and '#' in r and not r.strip().startswith('|--')
         and not 'x |' in r]
    return np.array(f[:n]) if len(f) >= n else None


def pbe_forces(a, txt):
    f = forces_from_txt(txt, len(a))
    if f is not None:
        log('resumed forces from', txt); return f
    a = a.copy()
    # KFC/WFC: PBE SrSn2As2 is a semimetal; with KSC=2 and 0.05 eV smearing the +/-u restoring forces differed by 3x (Sn: k_eff 8.1
    # vs 2.45 eV/A^2) and the phonons had -8.7 THz modes at the zone boundary (2026-10-18). 3^3 grid, 0.1 eV, plus-minus pairs.
    a.calc = GPAW(mode=PW(ECUT_FC), xc='PBE', kpts={'size': (KFC,) * 3, 'gamma': True}, occupations=FermiDirac(WFC),
                  convergence={'density': 1e-6, 'forces': 1e-4}, txt=txt, **gpaw_parallel())
    return a.get_forces()


# ---- 1. force constants
import phonopy
FCY = f'phonopy_fc_k{KFC}.yaml'
if os.path.exists(FCY):
    ph = phonopy.load(FCY, produce_fc=True, log_level=0)
else:
    f0 = pbe_forces(make_supercell(prim, P), f'fc_k{KFC}_ref.txt')
    log('residual PBE force on the pristine supercell (eV/A): max', float(np.abs(f0).max()))
    counter = iter(range(1000))
    ph = force_constants(prim, P, lambda a: pbe_forces(a, f'fc_k{KFC}_disp{next(counter)}.txt') - f0, distance=0.02, plusminus=True)
    if world.rank == 0:
        ph.save(FCY, settings={'force_constants': True})
    res['residual_force_max'] = float(np.abs(f0).max()); res['n_displacements'] = len(ph.displacements); res['fc_settings'] = dict(KFC=KFC, WFC=WFC); save()
ph.run_mesh([8, 8, 8]); ph.run_thermal_properties(temperatures=[0])
fr = ph.get_mesh_dict()['frequencies']
res['freq_min_THz'] = float(fr.min()); res['freq_max_THz'] = float(fr.max()); save()
log('phonons on 8^3 mesh: min %.3f max %.3f THz' % (fr.min(), fr.max()))


# ---- 2/3. gaps
def gap(atoms, tag):
    if tag in res.get('gaps', {}):
        return
    calc = robust_scf(atoms, XC, f'zpr_{tag}.gpw', kpts=(KSC,) * 3, ecut=ECUT)
    kb = calc.get_bz_k_points(); ig = int(np.argmin(np.linalg.norm(kb, axis=1)))
    r = soc_gap(calc, kb, [str(i) for i in range(len(kb))], char=({'As'}, 1), char_k=ig, on_grid=True, window=8)
    c = r['char']; n = c['nocc'] - c['lo']; E = np.array(c['energies'])
    res.setdefault('gaps', {})[tag] = dict(gap_Gamma=float(E[n] - E[n - 1]), band_gap_grid=r['indirect'], weights=c['weights'],
                                           energies=c['energies'], nocc=c['nocc'], inverted_As_p=bool(c['weights'][n] > c['weights'][n - 1]))
    save(); log(tag, 'gap(Gamma) %.1f meV, As-p VB/CB %.2f/%.2f' % (1e3 * (E[n] - E[n - 1]), c['weights'][n - 1], c['weights'][n]))
    if os.path.exists(f'zpr_{tag}.gpw') and world.rank == 0:
        os.remove(f'zpr_{tag}.gpw')


gap(make_supercell(prim, P), 'pristine')
for s in (1, -1):
    a, d, _ = zg_displacements(ph, T=0.0, seed_sign=s)
    res.setdefault('msd_A2', {})[str(s)] = float((d ** 2).sum(1).mean()); save()
    gap(a, f'zg{"p" if s > 0 else "m"}')
g = res['gaps']
if 'zgp' in g and 'zgm' in g:
    zp = [g[t]['gap_Gamma'] - g['pristine']['gap_Gamma'] for t in ('zgp', 'zgm')]
    res['ZPR_Gamma_meV'] = 1e3 * float(np.mean(zp)); res['ZPR_seed_spread_meV'] = 1e3 * float(abs(zp[0] - zp[1]))
    res['settings'] = dict(SC=SC, KSC=KSC, XC=XC, ECUT_FC=ECUT_FC, ECUT=ECUT, smoke=SMOKE)
    save(); log('ZPR(Gamma) = %.1f meV (seeds %s)' % (res['ZPR_Gamma_meV'], [round(1e3 * x, 1) for x in zp]))
