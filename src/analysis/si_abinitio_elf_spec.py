"""Write specs/Si_abinitio.yaml: the Si loss-function package with no empirical input, for the bulk (DM) yield prediction.

Differences from specs/Si.yaml (the DarkELF validation recipe):
  * xc PBE instead of TB09 (the Tran-Blaha mBJ potential has parameters fitted to measured gaps, PRL 102, 226401 (2009));
  * the scissor goes to the ab initio gap E_g(T_DM) of data/si_ionization/si_gap_abinitio.json (G0W0@PBE + AHC e-ph)
    instead of the DarkELF/measured 1.11 eV;
  * lattice constant a* = mean of the LDA- and PBE-relaxed values (si_gap_abinitio.py) instead of the measured 5.431 A.
The large-q tail stays atomic Hartree-Fock (ab initio). Usage: python3 si_abinitio_elf_spec.py [--T 135]
"""
import argparse
import json
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--T', type=float, default=135.0, help='operating temperature of the DM detector [K]')
    ap.add_argument('--nsigma', type=int, default=0, choices=[-1, 0, 1], help='scissor to E_g^ab + nsigma x sigma (gap-error chain)')
    ap.add_argument('--nk', type=int, default=8, help='k mesh of the response (convergence study: 12, 16 -> tag suffix _k<nk>)')
    a = ap.parse_args()
    g = json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')))
    import numpy as np
    sg = float(np.interp(a.T, g['T'], g['sigma_Eg'])); eg = float(np.interp(a.T, g['T'], g['Eg'])) + a.nsigma * sg
    suf = {0: '', 1: '_p1', -1: '_m1'}[a.nsigma] + ('' if a.nk == 8 else f'_k{a.nk}')
    astar = g['lattice']['mid']
    rho = 8 * 28.0855 * 1.66053907e-24 / (astar * 1e-8) ** 3          # 8 atoms per conventional cell, natural-abundance mass
    txt = f"""# Si loss-function package with no empirical input (src/analysis/si_abinitio_elf_spec.py; written from si_gap_abinitio.json).
# Scissor to the ab initio gap E_g({a.T:.0f} K) = {eg:.4f} +- {sg:.4f} eV (G0W0@PBE + AHC); a* = {astar:.4f} A (LDA/PBE mean).
name: Si
structure:
  bulk: {{name: Si, crystalstructure: diamond, a: {astar:.5f}}}
material:
  e_eh_eV: 3.6               # not used by the cascade (CascadeELF computes the pair energy); kept for the package format only
  density_g_cm3: {rho:.4f}       # from a*
response:
  method: gpaw_rpa
  xc: PBE
  kpts: [{a.nk}, {a.nk}, {a.nk}]
  ecut: 500
  nbands: 70
  ecut_resp: 100
  eta: 0.05
  broadening: extrapolate
  omegamax: 60.0
  gap_target_eV: {eg:.4f}
large_q: {{enabled: true, levels: table}}
run:
  tag: abinitio_pbe{suf}
  cores: 8
"""
    p = os.path.join(ROOT, 'specs', f'Si_abinitio{suf}.yaml')
    open(p, 'w').write(txt)
    print(f'wrote {p}: Eg({a.T:.0f} K) = {eg:.4f} +- {sg:.4f} eV, a* = {astar:.4f} A')
