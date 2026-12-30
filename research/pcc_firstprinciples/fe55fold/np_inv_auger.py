"""Dec 18 (opt-in investigation): the e-h Coulomb (Sommerfeld) factor of eeh Auger with the screening of the NON-parabolic
conduction band. auger/coulomb_lindhard.py computes g_eh with the static finite-T Lindhard screening of 6 parabolic valleys;
here the per-valley Lindhard function at Fermi wavevector k_F is multiplied by P'(E_np(k_F)) = g_np / g_par at the same k_F
(the DOS of the DFT valley, bgn_nonpar table dispersion), i.e. the q -> 0 (Thomas-Fermi) limit is exact and the q-shape
F(q/2k_F) is kept (approximation). The electron k-distribution (and so the pair kinematics) is kept. The default Auger law is
C = g3 x C_calc with g3 = g_eh(FD) x R3 (PIMC ratio); R3 is taken unchanged, so C_np / C = g_eh_np / g_eh_par.
-> results/np_inv_auger_g.json (n grid at 135 K: g_par, g_np)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [HERE, os.path.join(TOP, 'auger')]
import np_inv_lib as L  # noqa: E402
import coulomb_lindhard as CL  # noqa: E402

B, NP = L._bgn_modules()
disp = NP.Dispersion.from_fit('dft', 'table')
T = 135.0
_chi0 = CL.chi_valley_T0


def chi_np(q, nv):
    kF = (3 * np.pi ** 2 * nv) ** (1 / 3)
    return _chi0(q, nv) * float(disp.dP(disp.E_of_k(np.array([kF])))[0])


ns = [1e18, 3e18, 1e19, 3e19, 6e19, 1e20, 1.5e20, 2e20]
out = dict(doc=__doc__, T=T, n=ns, g_par=[], g_np=[])
for n in ns:
    CL.chi_valley_T0 = _chi0; gp = CL.g_pair(n, T, 'eh')
    CL.chi_valley_T0 = chi_np; gn = CL.g_pair(n, T, 'eh')
    CL.chi_valley_T0 = _chi0
    out['g_par'].append(gp); out['g_np'].append(gn)
    print(f'n {n:.1e}: g_eh par {gp:.4f}  np {gn:.4f}  ratio {gn / gp:.4f}', flush=True)
json.dump(out, open(os.path.join(L.RES, 'np_inv_auger_g.json'), 'w'), indent=1)
