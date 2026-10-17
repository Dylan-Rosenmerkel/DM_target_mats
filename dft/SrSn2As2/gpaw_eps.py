"""Background dielectric constant kappa of SrSn2As2 from GPAW linear response (RPA, with and without local fields).

Why GPAW and r2SCAN: PBE+SOC is (wrongly) semimetallic, so a PBE DFPT epsilon_inf mixes in an ill-sampled, too-large
low-energy (Dirac) part. For the DM rate we model the inverted-band (Dirac) part analytically and need only the
BACKGROUND kappa from all other interband transitions:
    kappa_bg(w_c) = 1 + (2/pi) * Integral_{w_c}^{inf} eps2(w)/w dw        (Kramers-Kronig; checked for a plateau in w_c)
eps2 is computed in the optical limit q->0 for E || x (in-plane) and E || z (along c), scalar-relativistic (SOC changes
mainly the states within ~0.2 eV of the gap, which are excluded by w_c).

Usage: [MODE=tetra] [STRUCT=expt] python gpaw_eps.py K  [stage]   stages: gs (fixed-density r2SCAN on a K^3 grid with many bands), eps (response)
Needs gpaw_r2scan.gpw (from gpaw_soc.py r2scan scf). Outputs: eps_r2scan_k{K}_{x,z}.csv, kappa_r2scan_k{K}.json
"""
import sys, json, numpy as np
from gpaw import GPAW
from gpaw.mpi import world

import os
K = int(sys.argv[1]); stages = sys.argv[2:] or ['gs', 'eps']
STRUCT = os.environ.get('STRUCT', 'relaxed'); SFX = '' if STRUCT == 'relaxed' else '_' + STRUCT
MODE = os.environ.get('MODE', 'point')                # 'point' (Lorentzian eta) or 'tetra' (linear tetrahedron: converges in fewer k)
tag = f'r2scan{SFX}_k{K}' + ('' if MODE == 'point' else '_tetra')
gstag = f'r2scan{SFX}_k{K}'


def gs():
    calc = GPAW(f'gpaw_r2scan{SFX}.gpw').fixed_density(kpts={'size': (K, K, K), 'gamma': True}, nbands=140,
                                                 convergence={'bands': 120}, txt=f'gs_{gstag}.txt')
    calc.write(f'gs_{gstag}.gpw', mode='all')


def kappa_bg(w, eps2, wcs=(0.2, 0.3, 0.4, 0.5, 0.7, 1.0)):
    out = {}
    for wc in wcs:
        m = w >= wc
        out[f'{wc:.1f}'] = float(1 + 2 / np.pi * np.trapezoid(eps2[m] / w[m], w[m]))
    return out


def eps():
    from gpaw.response.df import DielectricFunction
    kw = dict(integrationmode='tetrahedron integration', eta=0.01) if MODE == 'tetra' else dict(eta=0.05)
    df = DielectricFunction(calc=f'gs_{gstag}.gpw', frequencies={'type': 'nonlinear', 'domega0': 0.02, 'omegamax': 20.0},
                            ecut=50, nbands=120, intraband=False, txt=f'df_{tag}.txt', **kw)
    res = {}
    for d in ('x', 'z'):
        e_nlf, e_lf = df.get_dielectric_function(direction=d, filename=f'eps_{tag}_{d}.csv')
        world.barrier()                                                 # rank 0 writes the csv
        w = np.loadtxt(f'eps_{tag}_{d}.csv', delimiter=',')[:, 0]      # columns: omega [eV], NLF re, im, LF re, im
        res[d] = dict(eps1_w0_nlf=float(e_nlf[0].real), eps1_w0_lf=float(e_lf[0].real),
                      kappa_bg_nlf=kappa_bg(w, e_nlf.imag), kappa_bg_lf=kappa_bg(w, e_lf.imag))
    if world.rank == 0:
        json.dump(res, open(f'kappa_{tag}.json', 'w'), indent=1)
        print(json.dumps(res, indent=1))


if __name__ == '__main__':
    if 'gs' in stages:
        gs()
    if 'eps' in stages:
        eps()
