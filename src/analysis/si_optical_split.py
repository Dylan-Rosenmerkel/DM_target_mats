"""First-pair energy split of a photo-excited pair in Si from dipole matrix elements (direct, vertical transitions), replacing the
flat-weight vertical split of dmtargets.first_pair.QSplit: P(E_e, E_h | hw) ~ sum_k w_k |e.p_cv(k)|^2 delta(E_c - E_v - hw).
Momentum matrix elements are GPAW's PAW-correct ones (gpaw.nlopt.make_nlodata, point-group symmetry off, time reversal kept),
cubic average |p|^2 = (|p_x|^2 + |p_y|^2 + |p_z|^2) / 3. Check: eps_2(w) ~ sum w_k |p|^2 delta(dE - w) / w^2 (independent particles,
scissor to the gap) against the measured E1 / E2 peaks (3.4 / 4.25-4.3 eV; Aspnes & Studna PRB 27, 985 (1983); Lautenschlager et al.
PRB 36, 4821 (1987)); the excitonic E1 enhancement is not in this (RPA) level.

Stage 1 (MPI):  $DMT_MPIRUN -n 8 gpaw python src/analysis/si_optical_split.py calc [--nk 24]
                -> $DMT_WORK/optical/si_nlo_N{nk}.npz
Stage 2:        python src/analysis/si_optical_split.py table [--nk 24]
                -> $DMT_WORK/optical/Si_optical_transitions_N{nk}.npz (used by dmtargets.first_pair.OpticalSplit)
                   and data/benchmarks/si_optical_split.json (eps_2 check, mean split vs hw)
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

WD = '~/work/optical'
NV, NC_TOP = 4, 16                                         # valence bands 0-3, conduction 4-15


def stage_calc(a):
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from gpaw.nlopt.matrixel import make_nlodata
    wd = dmt_expand(WD); os.makedirs(wd, exist_ok=True); os.chdir(wd)
    t0 = time.time()
    if not os.path.exists('gs8.gpw'):
        at = bulk('Si', 'diamond', a=5.431)
        at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.001), txt='gs8.txt')
        at.get_potential_energy(); at.calc.write('gs8.gpw')
    gpw = f'nscf_N{a.nk}.gpw'
    if not os.path.exists(gpw):
        c = GPAW('gs8.gpw', txt=None).fixed_density(kpts={'size': (a.nk,) * 3, 'gamma': True}, symmetry={'point_group': False},
                                                     nbands=NC_TOP + 6, convergence={'bands': NC_TOP + 2}, txt=f'nscf_N{a.nk}.txt')
        c.write(gpw, mode='all')
    if world.rank == 0:
        print(f'nscf done ({time.time() - t0:.0f} s)', flush=True)
    d = make_nlodata(gpw, ni=0, nf=NC_TOP)
    d.write(f'si_nlo_N{a.nk}.npz')
    if world.rank == 0:
        print(f'saved momentum matrix elements ({time.time() - t0:.0f} s)', flush=True)


def stage_table(a):
    import yield_si_temperature as Y
    wd = dmt_expand(WD)
    z = np.load(os.path.join(wd, f'si_nlo_N{a.nk}.npz'))
    w_k = z['w_sk'][0]; E = z['E_skn'][0] * 27.211386245988; p = z['p_skvnn'][0]   # (k,), (k, n) Hartree -> eV, (k, 3, n, n) a.u.
    vbm, cbm = E[:, :NV].max(), E[:, NV:NC_TOP].min()
    import abinitio_switch as AB
    if AB.QPBANDS:                                          # G0W0 band energies (dmtargets.qp_bands); p_cv kept (PBE orbitals)
        from dmtargets.qp_bands import levels
        E = levels(E, NV, vbm, cbm)
    P2 = (np.abs(p[:, :, NV:NC_TOP, :NV]) ** 2).sum(1) / 3.0                      # (k, c, v) cubic average
    Ee = (E[:, NV:NC_TOP] - cbm)[:, :, None] + 0 * P2                             # electron kinetic energy
    Eh = (vbm - E[:, :NV])[:, None, :] + 0 * P2
    wk = (w_k / w_k.sum())[:, None, None] + 0 * P2
    eg0 = cbm - vbm
    Ee, Eh, P2, wk = (x.ravel() for x in (Ee, Eh, P2, wk))
    keep = (Ee + Eh) < 12.0
    out = dict(Ee=Ee[keep], Eh=Eh[keep], w_opt=(wk * P2)[keep], w_flat=wk[keep], eg_pbe=eg0)
    np.savez_compressed(os.path.join(wd, f'Si_optical_transitions_N{a.nk}' + ('_qp' if AB.QPBANDS else '') + '.npz'), **out)
    Eg = Y.eg_varshni(163.0); sig = 0.08
    hw = np.arange(2.0, 8.01, 0.02); dE = Ee[keep] + Eh[keep] + Eg
    eps2 = np.array([np.sum(out['w_opt'] * np.exp(-0.5 * ((dE - x) / sig) ** 2)) / x ** 2 for x in hw])
    jdos = np.array([np.sum(out['w_flat'] * np.exp(-0.5 * ((dE - x) / sig) ** 2)) for x in hw])
    pk = [float(hw[i]) for i in range(1, len(hw) - 1) if eps2[i] > eps2[i - 1] and eps2[i] >= eps2[i + 1] and eps2[i] > 0.2 * eps2.max()]
    rows = []
    for x in (3.3, 3.6, 4.15, 4.4, 4.78, 5.2, 5.65, 6.3, 6.9, 7.76):
        g = np.exp(-0.5 * ((dE - x) / sig) ** 2)
        for name, wt in (('optical', out['w_opt']), ('flat', out['w_flat'])):
            W = wt * g
            if W.sum() > 0:
                fe = (Ee[keep] / np.maximum(Ee[keep] + Eh[keep], 1e-9))
                rows.append(dict(hw=x, weight=name, mean_frac_e=float(np.sum(W * fe) / W.sum()),
                                 mean_max_carrier=float(np.sum(W * np.maximum(Ee[keep], Eh[keep])) / W.sum())))
    summ = dict(note=__doc__.split('\n')[0], nk=a.nk, eg_pbe=float(eg0), Eg_used=float(Eg), eps2_peaks_eV=pk,
                measured_peaks_eV=dict(E1=3.4, E2=4.27), hw=hw.tolist(), eps2=(eps2 / eps2.max()).tolist(), jdos=(jdos / jdos.max()).tolist(),
                split=rows)
    json.dump(summ, open(os.path.join(ROOT, 'data', 'benchmarks', 'si_optical_split' + ('_qp' if AB.QPBANDS else '') + '.json'), 'w'), indent=1)
    print('eps2 peaks (eV):', pk, ' measured E1 3.4, E2 4.27')
    for r in rows:
        print(f"hw {r['hw']:.2f} {r['weight']:7s}: <E_e/(E_e+E_h)> {r['mean_frac_e']:.3f}  <max carrier E> {r['mean_max_carrier']:.2f} eV")


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=['calc', 'table']); ap.add_argument('--nk', type=int, default=24)
    a = ap.parse_args()
    stage_calc(a) if a.stage == 'calc' else stage_table(a)
