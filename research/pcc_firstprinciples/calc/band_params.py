"""Band parameters the collection model needs, CALCULATED from a Wannier model of Si, against their measured benchmarks.

Replaces measured constants of cce_models / hole_mobility by numbers from our own bands:
  Nc(T)          effective conduction-band DOS: Boltzmann sum over the 6 valleys of the Wannier bands (nonparabolicity
                 included; no mass parameter), vs the measured/empirical 2.8e19 (T/300)^1.5 used by cce_models and
                 Green (1990) / Couderc et al. (2014);
  m_l, m_t       valley curvature masses, vs cyclotron resonance 0.9163 / 0.1905 (Hensel, Hasegawa & Nakayama 1965);
  gamma1,2,3     Luttinger parameters from the [100] and [111] heavy/light-hole curvatures at Gamma, vs Hensel & Feher
                 4.285 / 0.339 / 1.446 (hole_mobility.py uses PBE 4.525 / 0.378 / 1.506);
  Delta_so       spin-orbit splitting at Gamma, vs 44.1 meV (hole_mobility.py uses 47.8 meV, PBE);
  m_R            hole Richardson mass (thermionic velocity of the contact) from the Boltzmann hole DOS, vs 0.66 (Sze).
Model: a 16-function SOC sp3 Wannier Hamiltonian (EPW wannierize) of the diffusion work, by default the GW one
($DMT_WORK/epw/Si_soc_gws: G0W0 eigenvalues read in with eig_read). Spin is explicit: each band index is one state.

Run: python calc/band_params.py [--model DIR] [--tag _x] -> results/band_params[_x].json
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'auger'))
from si_bands import A_EXP, WannierBands  # noqa: E402

KB = 8.617333e-5
HB2M0 = 3.80998          # hbar^2/(2 m0), eV A^2
X = 2 * np.pi / A_EXP    # Gamma-X, 1/A
BENCH = dict(ml=0.9163, mt=0.1905, gamma1=4.285, gamma2=0.339, gamma3=1.446, dso_meV=44.1, Eg0_eV=1.170,
             Nc300_cce=2.8e19, Nc300_green=2.86e19, m_R_sze=0.66)


def curv_mass(Wb, band, k0, d, hs=(0.004, 0.008, 0.012)):
    """Curvature mass m/m0 of band at k0 along unit d, from E(k0 + h d) - E(k0) = HB2M0 h^2 / m, extrapolated h -> 0."""
    e0 = Wb.eig(k0)[0, band]
    ms = []
    for h in hs:
        ep = Wb.eig(k0 + h * d)[0, band]; em = Wb.eig(k0 - h * d)[0, band]
        ms.append(2 * HB2M0 * h * h / (ep + em - 2 * e0))
    c = np.polyfit(np.array(hs) ** 2, ms, 1)
    return float(c[1]), [float(m) for m in ms]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', default=os.path.join(os.path.expandvars(os.environ.get('DMT_WORK', '~/work')), '..', 'epw',
                                                    'Si_soc_gws'))
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    mdir = os.path.abspath(os.path.expanduser(a.model))
    Wb = WannierBands(os.path.join(mdir, 'si_hr.dat'), os.path.join(mdir, 'si_wsvec.dat'))
    G = np.zeros((1, 3))
    eg = Wb.eig(G)[0]
    soc = Wb.nw == 16                                        # 16 WFs: SOC, spin explicit; 8 WFs: scalar, x2 for spin
    nv = 8 if soc else 4
    spin = 1 if soc else 2
    vbm = eg[nv - 1]
    # conduction minimum along Gamma-X
    ks = np.linspace(0.6, 1.0, 801) * X
    ec = Wb.eig(np.c_[ks, 0 * ks, 0 * ks])[:, nv]
    i = np.argmin(ec)
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda k: Wb.eig(np.array([[k, 0, 0]]))[0, nv], bracket=(ks[max(i - 2, 0)], ks[i], ks[min(i + 2, 800)]))
    k0 = np.array([[r.x, 0, 0]]); cbm = float(r.fun)
    ml, ml_h = curv_mass(Wb, nv, k0, np.array([1., 0, 0]))
    mt, mt_h = curv_mass(Wb, nv, k0, np.array([0, 1., 0]))
    e_X = float(Wb.eig(np.array([[X, 0, 0]]))[0, nv]) - cbm
    # Luttinger parameters from Gamma curvatures (h small enough that E << Delta_so). bands nv-1 / nv-2 = HH pair, nv-3/-4 LH
    d100, d111 = np.array([1., 0, 0]), np.ones(3) / np.sqrt(3)
    if not soc:                                              # no Delta_so: Gamma curvatures are not the Luttinger set
        hh100 = lh100 = hh111 = lh111 = -1.0
    if soc:
      hh100, _ = curv_mass(Wb, nv - 1, G, d100, hs=(0.002, 0.004, 0.006)); lh100, _ = curv_mass(Wb, nv - 3, G, d100, hs=(0.002, 0.004, 0.006))
    if soc:
      hh111, _ = curv_mass(Wb, nv - 1, G, d111, hs=(0.002, 0.004, 0.006)); lh111, _ = curv_mass(Wb, nv - 3, G, d111, hs=(0.002, 0.004, 0.006))
    # hole masses are negative curvatures: 1/m = -(...)
    i_hh100, i_lh100, i_hh111, i_lh111 = -1 / hh100, -1 / lh100, -1 / hh111, -1 / lh111
    g1 = 0.25 * (i_hh100 + i_lh100 + i_hh111 + i_lh111)
    g2 = 0.25 * (i_lh100 - i_hh100)
    g3 = 0.25 * (i_lh111 - i_hh111)
    dso = 1e3 * float(eg[nv - 1] - eg[nv - 5]) if soc else 0.0
    # Nc(T), Nv(T): Boltzmann sums on k boxes (states per band index = 1 state, spin explicit)
    out_T = {}
    for T in (135.0, 185.0, 300.0):
        kT = KB * T
        # conduction: +x valley box restricted to kx <= X (the -x valley covers the rest), x 6 valleys
        nl, nt = 72, 64
        kl = np.linspace(r.x - 0.30, X, nl); kt = np.linspace(-0.16, 0.16, nt)
        dkl, dkt = kl[1] - kl[0], kt[1] - kt[0]
        KX, KY, KZ = np.meshgrid(kl, kt, kt, indexing='ij')
        K = np.c_[KX.ravel(), KY.ravel(), KZ.ravel()]
        E = Wb.eig(K)[:, nv:nv + 4 // spin] - cbm
        wl = np.ones(nl); wl[-1] = 0.5                      # half weight on the zone face
        w = np.exp(-np.maximum(E, -1) / kT).sum(1).reshape(nl, nt, nt) * wl[:, None, None]
        nc = spin * 6 * w.sum() * dkl * dkt * dkt / (2 * np.pi) ** 3 * 1e24           # cm^-3
        # valence: cube around Gamma
        kv = np.linspace(-0.22, 0.22, 61); dkv = kv[1] - kv[0]
        KX, KY, KZ = np.meshgrid(kv, kv, kv, indexing='ij')
        K = np.c_[KX.ravel(), KY.ravel(), KZ.ravel()]
        Ev = vbm - Wb.eig(K)[:, nv - 6 // spin:nv]                  # HH, LH, SO pairs (hole energies, >= 0)
        wv = np.exp(-Ev / kT)
        nvT = spin * wv.sum() * dkv ** 3 / (2 * np.pi) ** 3 * 1e24
        # parabolic-equivalent DOS masses: N = 2 (m kT / 2 pi hbar^2)^(3/2) per valley/band set
        unit = 2 * (kT / (4 * np.pi * HB2M0)) ** 1.5 * 1e24   # 2 (m0 kT/(2 pi hbar^2))^1.5 in cm^-3
        md_c = (nc / 6 / unit) ** (2 / 3)
        md_v = (nvT / unit) ** (2 / 3)
        # Richardson (thermionic) hole velocity: flux of a Boltzmann hole gas through a plane / density = sqrt(kT/(2 pi m_R))
        out_T[f'{T:.0f}'] = dict(Nc=float(nc), Nc_cce=float(BENCH['Nc300_cce'] * (T / 300) ** 1.5),
                                 Nc_green=float(BENCH['Nc300_green'] * (T / 300) ** 1.5), mdos_c_per_valley=float(md_c),
                                 mdos_c_6valley=float(6 ** (2 / 3) * md_c), Nv=float(nvT), mdos_v=float(md_v))
        print(f"T {T:.0f} K: Nc {nc:.3e} (cce {out_T[f'{T:.0f}']['Nc_cce']:.3e}), m_dos,c/valley {md_c:.4f}, "
              f"Nv {nvT:.3e}, m_dos,v {md_v:.3f}")
    res = dict(model=mdir, soc=bool(soc), valence_valid=bool(soc), a_A=A_EXP, Eg_Gamma_X_eV=cbm - float(vbm), k_cbm_over_X=float(r.x / X), E_X_minus_CBM_meV=1e3 * e_X,
               ml=ml, mt=mt, ml_h=ml_h, mt_h=mt_h, mdos_valley_curv=float((ml * mt * mt) ** (1 / 3)),
               gamma1=float(g1), gamma2=float(g2), gamma3=float(g3), dso_meV=dso,
               hole_masses=dict(hh100=float(-hh100), lh100=float(-lh100), hh111=float(-hh111), lh111=float(-lh111)),
               T=out_T, benchmarks=BENCH)
    print(json.dumps({k: v for k, v in res.items() if k not in ('T', 'benchmarks', 'ml_h', 'mt_h')}, indent=1))
    os.makedirs(os.path.join(HERE, '..', 'results'), exist_ok=True)
    json.dump(res, open(os.path.join(HERE, '..', 'results', f'band_params{a.tag}.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
