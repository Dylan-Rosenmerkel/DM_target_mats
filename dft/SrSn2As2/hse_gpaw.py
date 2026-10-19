"""HSE06 (+SOC) for SrSn2As2 with GPAW: the hybrid-functional test of inverted vs trivial band ordering.

QE's HSE06+SOC does not fit in 15 GB for this cell (EXX buffers on the 64^3 exchange grid), so: GPAW self-consistent HSE06
(scalar-relativistic, PW, Gamma-centred KxKxK grid; setups with exact-exchange integrals: GPAW_SETUP_PATH=~/opt/gpaw-setups-exx),
then non-self-consistent SOC on the SCF grid (same treatment validated for r2SCAN). If GPAW's SOC step does not accept the hybrid
calculator, fall back to the standard route: PBE ground state on the same grid, SOC applied with the HSE06 scalar eigenvalues
(soc_eigenstates(..., eigenvalues=...)). Ordering from the As-p / Sn-s weights of the band edges at Gamma (same rule as tb09_soc.py).
Usage: mpiexec -n 4 gpaw python hse_gpaw.py [K] [ECUT]       -> hse_gpaw_k{K}.json (cwd)
Resumable: the SCF writes hse_gpaw_k{K}_ckpt.gpw every 2 iterations and restarts from it; the converged hse_gpaw_k{K}.gpw skips the SCF.
"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
import qeio
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world
from gpaw.spinorbit import soc_eigenstates
from dftkit.gpaw_gap import soc_gap, _char_indices

K = int(sys.argv[1]) if len(sys.argv) > 1 else 4
ECUT = float(sys.argv[2]) if len(sys.argv) > 2 else 400.0
z = json.load(open(os.path.join(HERE, 'expt_z.json')))
at = qeio.structure(z['zSn'], z['zAs'])
gpw = f'hse_gpaw_k{K}.gpw'
out = dict(K=K, ecut=ECUT, structure='experimental')


def log(*a):
    if world.rank == 0:
        print(*a, flush=True)


ckpt = f'hse_gpaw_k{K}_ckpt.gpw'
if not os.path.exists(gpw):                                 # resumable SCF: checkpoint (wavefunctions) every NCK iterations
    NCK = 2
    if os.path.exists(ckpt):
        c_ = GPAW(ckpt, txt=f'hse_gpaw_k{K}_resume{int(os.path.getmtime(ckpt))}.txt'); at = c_.atoms; at.calc = c_
        log('resuming SCF from', ckpt)
    else:
        at.calc = GPAW(mode=PW(ECUT), xc='HSE06', kpts={'size': (K, K, K), 'gamma': True}, occupations=FermiDirac(0.05),
                       convergence={'density': 1e-6, 'eigenstates': 1e-8}, txt=f'hse_gpaw_k{K}.txt')
    for ctx in at.calc.iconverge(at):
        if ctx.niter % NCK == 0:                            # write to a temp file, then rename (a kill mid-write keeps the old one)
            at.calc.write(ckpt + '.tmp', mode='all'); world.barrier()
            if world.rank == 0:
                os.replace(ckpt + '.tmp', ckpt)
            world.barrier()
    at.get_potential_energy()
    at.calc.write(gpw + '.tmp', mode='all'); world.barrier()
    if world.rank == 0:
        os.replace(gpw + '.tmp', gpw)
    world.barrier()
calc = GPAW(gpw, txt=None)
nel = int(round(calc.get_number_of_electrons())); nv = nel // 2
ibz = calc.get_ibz_k_points(); ig = int(np.argmin(np.linalg.norm(ibz, axis=1)))
e0 = np.array([calc.get_eigenvalues(kpt=i) for i in range(len(ibz))])
out['scalar'] = dict(gap_grid=float(e0[:, nv].min() - e0[:, nv - 1].max()), gamma=(e0[ig, nv - 4:nv + 4] - e0[ig, nv - 1]).tolist(),
                     efermi=float(calc.get_fermi_level()))
log(f'HSE06 scalar: grid gap {1e3 * out["scalar"]["gap_grid"]:.1f} meV, Gamma window {np.round(1e3 * np.array(out["scalar"]["gamma"]), 1)} meV')
kb = calc.get_bz_k_points(); igb = int(np.argmin(np.linalg.norm(kb, axis=1)))
try:
    for lab, ch in (('Sn_s', ({'Sn'}, 0)), ('As_p', ({'As'}, 1))):
        r = soc_gap(calc, kb, [str(i) for i in range(len(kb))], char=ch, char_k=igb, on_grid=True)
        out[f'soc_{lab}'] = r['char']; out['soc_gap_grid'] = r['indirect']; out['soc_route'] = 'direct (HSE06 calculator)'
except Exception as err:                                   # fallback: PBE wavefunctions/SOC matrix elements + HSE06 scalar eigenvalues
    log('direct SOC on the hybrid calculator failed:', type(err).__name__, err, '-> PBE + HSE06-eigenvalue route')
    pgpw = f'pbe_for_soc_k{K}.gpw'
    if not os.path.exists(pgpw):
        a2 = at.copy()
        a2.calc = GPAW(mode=PW(ECUT), xc='PBE', kpts={'size': (K, K, K), 'gamma': True}, occupations=FermiDirac(0.05),
                       nbands=e0.shape[1], convergence={'density': 1e-6, 'eigenstates': 1e-8, 'bands': e0.shape[1]},
                       txt=f'pbe_for_soc_k{K}.txt')
        a2.get_potential_energy(); a2.calc.write(pgpw, mode='all')
    pc = GPAW(pgpw, txt=None)
    bz = soc_eigenstates(pc, eigenvalues=e0[None, :, :])
    e = bz.eigenvalues(); vb, cb = e[:, nel - 1], e[:, nel]
    out['soc_gap_grid'] = float(cb.min() - vb.max()); out['soc_route'] = 'PBE wavefunctions + HSE06 scalar eigenvalues'
    for lab, (syms, l) in (('Sn_s', ({'Sn'}, 0)), ('As_p', ({'As'}, 1))):
        w = 0
        for a_, sym in enumerate(pc.atoms.get_chemical_symbols()):
            if sym in syms:
                w = w + bz.pdos_weights(a_, _char_indices(pc.wfs.setups[a_], l)).sum(-1)
        w = np.asarray(w); lo = nel - 4
        out[f'soc_{lab}'] = dict(nocc=nel, lo=lo, weights=w[igb, lo:lo + 8].tolist(), energies=(e[igb, lo:lo + 8] - vb.max()).tolist())
c = out['soc_As_p']; n = c['nocc'] - c['lo']
out['inverted_As_p_in_CB'] = bool(c['weights'][n] > c['weights'][n - 1])
out['soc_gap_Gamma'] = float(c['energies'][n] - c['energies'][n - 1])
log(f'HSE06+SOC ({out["soc_route"]}): grid gap {1e3 * out["soc_gap_grid"]:.1f} meV, Gamma gap {1e3 * out["soc_gap_Gamma"]:.1f} meV, '
    f'As-p VB/CB at Gamma {c["weights"][n - 1]:.2f}/{c["weights"][n]:.2f} -> {"INVERTED" if out["inverted_As_p_in_CB"] else "trivial"}')
if world.rank == 0:
    json.dump(out, open(f'hse_gpaw_k{K}.json', 'w'), indent=1)
