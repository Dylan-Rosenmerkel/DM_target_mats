"""G0W0 quasiparticle corrections of the Si bands used by the impact-ionization model (replaces PBE + rigid scissor; plan doc sec. 10).
GPAW: PBE PW(400) ground state on an 8^3 Gamma-centred grid, full diagonalisation (200 bands), G0W0 (plasmon-pole, ecut 150 eV with
ecut extrapolation) for bands 0-17 on the IBZ. PAW setup with exact-exchange data from $DMT_WORK/gw_si/setups (GPAW_SETUP_PATH;
the shared setup lacks it). The corrections Delta = e_QP - e_PBE are fitted per band group (valence / conduction) as smooth functions
of the PBE energy measured from the band edge, which is how they are applied to the Wannier bands (gap + band-dependent stretch).
Output: data/benchmarks/ii_g0w0.json
Run: GPAW_SETUP_PATH=$DMT_WORK/gw_si/setups $DMT_MPIRUN -n 8 gpaw python src/analysis/ii_g0w0.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402


def main():
    from ase.build import bulk
    from gpaw import GPAW, PW, FermiDirac
    from gpaw.mpi import world
    from gpaw.response.g0w0 import G0W0
    wd = dmt_expand('~/work/gw_si'); os.makedirs(wd, exist_ok=True); os.chdir(wd)
    gpw = 'si_gs_8.gpw'
    if not os.path.exists(gpw):
        at = bulk('Si', 'diamond', a=5.431)
        calc = GPAW(mode=PW(400), xc='PBE', kpts={'size': (8, 8, 8), 'gamma': True}, occupations=FermiDirac(0.001), txt='gs.txt')
        at.calc = calc; at.get_potential_energy()
        calc.diagonalize_full_hamiltonian(nbands=200)
        calc.write(gpw, mode='all')
    gw = G0W0(calc=gpw, bands=(0, 18), ecut=150, ecut_extrapolation=True, ppa=True, filename='si_g0w0')
    r = gw.calculate()
    if world.rank != 0:
        return
    eps, qp = np.asarray(r['eps'])[0], np.asarray(r['qp'])[0]                # (k_IBZ, band) eV
    nv = 4
    ok = np.abs((qp - eps) - np.median(qp - eps, 0)) <= 1.5                   # drop plasmon-pole failures (seen in bands 15-17)
    vbm_p, vbm_q = eps[:, :nv].max(), qp[:, :nv].max()
    cbm_p, cbm_q = eps[:, nv:][ok[:, nv:]].min(), qp[:, nv:][ok[:, nv:]].min()
    out = dict(note=__doc__.split('\n')[0], eps=eps.tolist(), qp=qp.tolist(), gap_pbe=float(cbm_p - vbm_p), gap_qp=float(cbm_q - vbm_q),
               fits={})
    for name, sl, edge_p, edge_q, sign in (('valence', slice(0, nv), vbm_p, vbm_q, -1), ('conduction', slice(nv, 18), cbm_p, cbm_q, 1)):
        x = sign * (eps[:, sl] - edge_p)[ok[:, sl]]; y = sign * (qp[:, sl] - edge_q)[ok[:, sl]]   # kinetic energies from the own edge
        c = np.polyfit(x, y, 2)
        out['fits'][name] = dict(poly_kin_qp_of_kin_pbe=c.tolist(), x_range=[float(x.min()), float(x.max())],
                                 rms_residual=float(np.sqrt(np.mean((np.polyval(c, x) - y) ** 2))))
        print(name, 'kin_QP = poly(kin_PBE):', np.round(c, 4), 'rms', out['fits'][name]['rms_residual'], flush=True)
    print('gap PBE', out['gap_pbe'], 'QP', out['gap_qp'], flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_g0w0.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
