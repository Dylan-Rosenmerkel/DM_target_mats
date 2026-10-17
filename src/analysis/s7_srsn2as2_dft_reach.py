"""DM reach of SrSn2As2 with first-principles parameters (r2SCAN+SOC bands, r2SCAN RPA background kappa).

Model: anisotropic gapped 3D Dirac (dielectric.dirac_eps_aniso) with
  v = (v_par, v_par, v_z) from BHZ/Dirac fits to GPAW r2SCAN+SOC bands at the experimental structure,
  2 Delta = minimum direct gap, kappa3 = background kappa (8^3 RPA with local fields, w_c = 0.3 eV),
  g = 2 (one Kramers-degenerate cone at Gamma), Lambda = 0.1 1/A (Dirac description valid for E < 2 Lambda v ~ 0.2 eV).
Compared with the earlier literature-based model (Inzani v, v_z = 2e-6 c, kappa = 25 assumed).
Output: data/calculations/srsn2as2_dft_reach.json
"""
import os, sys, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from dmtargets import constants as C, rates as R, dielectric as D
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.environ.get('DMT_OUT', os.path.join(ROOT, 'data', 'calculations'))
D._xg, D._wg = np.polynomial.legendre.leggauss(64); D._xg = 0.5 * (D._xg + 1); D._wg = 0.5 * D._wg
A = 1973.27                    # 1/Angstrom in eV
RHO = 5.78                     # g/cc, experimental structure (COD 1008468)

kap = json.load(open(os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs', 'kappa', 'kappa_r2scan_expt_k8.json')))
kx, kz = kap['x']['kappa_bg_lf']['0.3'], kap['z']['kappa_bg_lf']['0.3']
VPAR, VZ = 0.90 / A, 1.03 / A  # eV*A -> c (BHZ A parameters, r2SCAN+SOC, expt structure)

# name: (vF3 [c], 2Delta [eV], kappa3, g, Lambda [eV], note)
cands = {
    'DFT best (r2SCAN+SOC, 45 meV direct)': ([VPAR, VPAR, VZ], 0.045, [kx, kx, kz], 2, 0.1 * A, 'this work'),
    'DFT, gap 30 meV (JHU r2SCAN)': ([VPAR, VPAR, VZ], 0.030, [kx, kx, kz], 2, 0.1 * A, 'gap from JHU'),
    'DFT, gap 83 meV (PBE+SOC direct)': ([VPAR, VPAR, VZ], 0.083, [kx, kx, kz], 2, 0.1 * A, 'PBE+SOC expt structure'),
    'DFT best, Lambda 0.15/A': ([VPAR, VPAR, VZ], 0.045, [kx, kx, kz], 2, 0.15 * A, 'cutoff sensitivity'),
    'old model (Inzani v, vz=2e-6, k=25, 25 meV)': ([3.1e-4, 3.1e-4, 2.0e-6], 0.025, [25, 25, 25], 2, 0.1 * A, 'docs/theory/03'),
}
masses = np.array([3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6])
absm = np.geomspace(3e-3, 1.0, 40)
vmax = C.vE + C.vesc
out = {}; t0 = time.time()
for name, (v3, gap, k3, g, Lam, note) in cands.items():
    elf = lambda Q, W: D.dirac_elf_angle_avg(Q, W, v3, gap / 2, k3, g, Lam, ndir=26)
    rs = {}
    for med in ['light', 'heavy']:
        r = []
        for m in masses:
            wmax = 0.5 * m * vmax ** 2
            if wmax <= gap:
                r.append(np.inf); continue
            wg = np.geomspace(gap * 1.0001, min(wmax, 2 * Lam * min(v3) * 1.2), 120)
            qg = np.geomspace(gap / vmax * 0.5, 2 * m * vmax, 160)
            r.append(float(R.reach_sigma(R.scatter_rate_per_sigma(elf, m, RHO, med, E_th=gap, q_grid=qg, w_grid=wg))))
        rs[med] = r
    kp = R.reach_kappa(R.absorption_rate_per_kappa2(D.dirac_absorption_elf(absm, v3, gap / 2, k3, g, Lam), RHO))
    out[name] = dict(light=rs['light'], heavy=rs['heavy'], kappa=[float(x) for x in kp], gap=gap, v3=list(map(float, v3)),
                     kappa3=list(map(float, k3)), note=note)
    print(f"{name:46s} light:", ' '.join('%.1e' % x for x in rs['light']), '| heavy@1MeV %.1e' % rs['heavy'][5],
          '| kappa@1.5gap %.1e' % np.interp(1.5 * gap, absm, kp), f'({time.time() - t0:.0f}s)', flush=True)
json.dump(dict(masses=masses.tolist(), absm=absm.tolist(), res=out, kappa_bg=dict(x=kx, z=kz), rho=RHO),
          open(os.path.join(OUT, 'srsn2as2_dft_reach.json'), 'w'), indent=1)
