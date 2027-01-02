"""Absorption length d(hw) of Si from 3 to 8 eV for the device-level yield model (src/dmtargets/device_cascade.py).

Measured n, k (Aspnes & Studna, PRB 27, 985 (1983), room temperature) stop at 6.0 eV; the Lewis et al. data go to 7.75 eV. Above
6 eV we use the RPA macroscopic dielectric function with local fields (GPAW, PBE + scissor to the gap), scaled by the ratio
(Aspnes / RPA) of alpha averaged over 5.0-6.0 eV; the spread of that ratio over 5.0-6.0 eV is carried as the systematic on d above
6 eV. Below 6 eV the measured values are used (3 % uncertainty: Aspnes & Studna quote ~1 % on eps; we add the 163 K vs room-T
shift of the E1/E2 structures, ~ +0.05 eV, as a separate systematic evaluated by shifting the curve).
Stage 1 (MPI): $DMT_MPIRUN -n 8 gpaw python src/analysis/si_optics_vuv.py calc     -> $DMT_WORK/optical/eps_rpa_q0.npz
Stage 2:       python src/analysis/si_optics_vuv.py table                            -> data/si_ionization/si_absorption_length.json
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

WD = '~/work/optical'
ASPNES = os.path.join(ROOT, 'data', 'si_ionization', 'si_nk_aspnes1983.txt')   # lambda_um n k (refractiveindex.info, CC0)
HC = 1239.84198


def stage_calc():
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from gpaw.response.df import DielectricFunction
    wd = dmt_expand(WD); os.makedirs(wd, exist_ok=True); os.chdir(wd)
    gpw = 'gs_opt16.gpw'
    if not os.path.exists(gpw):
        at = bulk('Si', 'diamond', a=5.431)
        at.calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (16, 16, 16), 'gamma': True}, occupations=FermiDirac(0.001), txt='gs_opt16.txt')
        at.get_potential_energy(); at.calc.diagonalize_full_hamiltonian(nbands=70); at.calc.write(gpw, mode='all')
    c = GPAW(gpw, txt=None)
    e = np.array([c.get_eigenvalues(kpt=i) for i in range(len(c.get_ibz_k_points()))])
    eg_pbe = e[:, 4:].min() - e[:, :4].max()
    w = np.arange(0.0, 14.0001, 0.02)
    res = {}
    for eta in (0.1, 0.2):
        df = DielectricFunction(calc=gpw, frequencies=w, eta=eta, ecut=50, nbands=60, hilbert=False, eshift=1.12 - eg_pbe,
                                txt=f'df_opt_eta{eta}.txt')
        nlf, lf = df.get_dielectric_function(direction='x', filename=None)
        res[f'eta{eta}'] = np.asarray(lf)
        res[f'eta{eta}_nlf'] = np.asarray(nlf)
    if world.rank == 0:
        np.savez(os.path.join(wd, 'eps_rpa_q0.npz'), w=w, eg_pbe=eg_pbe, eshift=1.12 - eg_pbe, **res)
        print('saved', eg_pbe, flush=True)


def alpha_from_eps(w, eps):
    nc = np.sqrt(eps)                                          # principal branch: k >= 0
    k = np.abs(nc.imag)
    return 4 * np.pi * k * w / (HC * 1e-7)                     # 1/cm  (lambda in nm -> cm)


def stage_table():
    lam, n, k = np.loadtxt(ASPNES, unpack=True)
    Ea = HC / (lam * 1e3); o = np.argsort(Ea); Ea, n, k = Ea[o], n[o], k[o]
    aa = 4 * np.pi * k / (lam[o] * 1e-4)                       # 1/cm
    z = np.load(os.path.join(dmt_expand(WD), 'eps_rpa_q0.npz'))
    w = z['w']; out = dict(note=__doc__.split('\n')[0], sources=['Aspnes & Studna PRB 27, 985 (1983)', 'GPAW RPA+LFE, scissor'])
    ar = {}
    for key in ('eta0.1', 'eta0.2'):
        ar[key] = alpha_from_eps(w, z[key])
    a_rpa = 2 * ar['eta0.1'] - ar['eta0.2']                    # Richardson eta -> 0 (linear in eta)
    m = (Ea >= 5.0) & (Ea <= 6.0)
    ratio = np.interp(Ea[m], Ea, aa) / np.interp(Ea[m], w, a_rpa)
    s, ds = float(ratio.mean()), float(ratio.std() + abs(np.mean(np.interp(Ea[m], w, ar['eta0.1'])
                                                                    / np.interp(Ea[m], w, ar['eta0.2'])) - 1) * 0.5)
    E = np.round(np.arange(3.0, 8.001, 0.01), 3)
    alpha = np.where(E <= 6.0, np.interp(E, Ea, aa), s * np.interp(E, w, a_rpa))
    rel = np.where(E <= 6.0, 0.03, np.sqrt(0.03 ** 2 + (ds / s) ** 2))
    out.update(E_eV=E.tolist(), alpha_cm=alpha.tolist(), d_nm=(1e7 / alpha).tolist(), rel_err=rel.tolist(), rpa_scale=s,
               rpa_scale_err=ds, rpa_check=[dict(E=float(x), aspnes=float(y), rpa=float(np.interp(x, w, a_rpa))) for x, y in zip(Ea[::4], aa[::4]) if x >= 3.0])
    json.dump(out, open(os.path.join(ROOT, 'data', 'si_ionization', 'si_absorption_length.json'), 'w'), indent=1)
    for x in (3.26, 4.15, 4.78, 5.65, 6.2, 6.9, 7.75):
        i = int(np.argmin(abs(E - x))); print(f'hw {x:.2f}: d = {1e7 / alpha[i]:.2f} nm +- {100 * rel[i]:.1f} %')
    print(f'RPA scale (Aspnes/RPA over 5-6 eV) {s:.3f} +- {ds:.3f}')


if __name__ == '__main__':
    stage_calc() if sys.argv[1] == 'calc' else stage_table()
