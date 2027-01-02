"""Higgs-portal DM: a Dirac fermion chi coupled through a scalar phi that mixes with the Higgs (angle theta).

Physics (report Sec. 3, App. B):
    L = -g_chi phi chi-bar chi - sin(theta) phi sum_f (m_f / v) f-bar f
The nucleon coupling g_n = sin(theta) f_N m_n / v (f_N = 0.308) is ~2000 times the electron coupling, so in Si the signal is nuclear.
The limit is on the spin-independent DM--nucleon cross section sigma_n (contact interaction, A^2 coherence), the quantity of the
standard nuclear-recoil and Migdal searches:
  * phonon-aware Migdal effect: lattice structure factor S(q, E_N) (incoherent approximation, Si phonon DOS) times the electronic loss
    function (Berghaus, Essig, Hochberg, Shoji, Sholapurkar 2210.06490); no low-mass cut-off;
  * nuclear recoils, converted to electron-equivalent energy with a quenching model (default: IMPACT 2023 power law, Lindhard above
    10 keV; 'impact_cut' = zero yield below the lowest measured 0.1 keVnr; 'lindhard');
  * the electron channel (sigma_e / sigma_n ~ 1e-7 to 1e-12), included for completeness.
A light mediator enters through m_phi_eV (F = (m_phi^2 + q0^2)/(m_phi^2 + q^2) normalisation as in the report).

CCDarkSens: model.type = "migdal" (coupling axis sigma_n_cm2; mediator tag e.g. "higgs_portal"), rate files from
utils/ldm_generate_grid.py with backend "higgs_portal". Rates are linear in sigma_n.

Public:
    compute_dRdE(material, mchi_eV, sigma_n_cm2, halo=None, m_phi_eV=inf, quenching="impact", migdal="phonon", binsize_eV=0.05,
                 Emax_eV=50, epsilon_h5=None) -> dict(E_eV, dRdE_kg_year_eV, meta)
CLI:
    PYTHONPATH=python python3 -m ccdarkphys.higgs_portal.entry --mchi_MeV 300 --sigma_n_cm2 1e-38 --out_csv out.csv
Needs $CCDARK_SENS_QCDARK2_EPSILON (Si_comp.h5) and, for the phonon Migdal term, $CCDARK_SENS_DARKELF_DIR (reads data/Si/Si_pDoS.dat).
"""
from __future__ import annotations

import argparse
from functools import lru_cache

import numpy as np

from ccdarkphys.ldm_common import core, higgs_portal as H, migdal_phonon as MP, contract as K


@lru_cache(maxsize=2)
def _lattice(T_K=0.0):
    return MP.LatticeSF(T_K=T_K)


def _quench(kind):
    if kind == "lindhard":
        return H.lindhard_quenching
    return lambda e: H.measured_quenching(e, kind)


def compute_dRdE(material: str = "Si", mchi_eV: float = 1e8, sigma_n_cm2: float = 1.0, halo: dict | None = None,
                 m_phi_eV: float = np.inf, quenching: str = "impact", migdal: str = "phonon",
                 channels=("migdal", "nuclear", "electron"), binsize_eV: float = 0.05, Emax_eV: float = 50.0,
                 epsilon_h5: str | None = None, T_K: float = 0.0, **_ignored):
    resp = K.response(epsilon_h5)
    hk = K.halo_kms(halo)
    m, dE = float(mchi_eV), float(binsize_eV)
    E = np.arange(resp['E_gap_eV'], Emax_eV + 0.5 * dE, dE)
    R = np.zeros_like(E)
    if "migdal" in channels:
        if migdal == "phonon":
            Em, Rm = MP.spectrum(resp, m, 1.0, m_phi_eV, dE=dE, Emax=Emax_eV, sf=_lattice(T_K), halo=hk)
        else:
            Em, Rm = H.migdal_spectrum(resp, m, 1.0, m_phi_eV, dE=dE, Emax=Emax_eV, halo=hk)
        if len(Em):
            R += np.interp(E, Em, Rm, left=0.0, right=0.0)
    if "nuclear" in channels:
        En, Rn = H.nuclear_ee_spectrum(m, 1.0, m_phi_eV, Emax_ee=Emax_eV, dE=dE, halo=hk, quench=_quench(quenching))
        R += np.interp(E, En, Rn, left=0.0, right=0.0)
    if "electron" in channels:
        mphi = m_phi_eV if np.isfinite(m_phi_eV) else 1e12
        Ee, Re = core.spectrum(resp, m, dE=dE, Emax=Emax_eV, sigma_e_cm2=H.sigma_e_over_sigma_n(m, mphi), m_med_eV=m_phi_eV, halo=hk)
        if len(Ee):
            R += np.interp(E, Ee, Re, left=0.0, right=0.0)
    if np.any(R > 0):
        i1 = np.where(R > 0)[0][-1] + 1
        E, R = E[:i1], R[:i1]
    meta = dict(model="higgs_portal", material=material, mchi_eV=m, sigma_n_cm2=sigma_n_cm2, m_phi_eV=m_phi_eV, quenching=quenching,
                migdal=migdal, channels="+".join(channels), halo_kms=hk, response="QCDark2 Si")
    return K.pack(E, R * float(sigma_n_cm2), resp['E_gap_eV'], meta)


def _cli():
    ap = argparse.ArgumentParser(description="Higgs-portal DM dR/dE in Si (Migdal + nuclear recoils + electrons)")
    ap.add_argument("--mchi_MeV", type=float, required=True); ap.add_argument("--sigma_n_cm2", type=float, default=1e-38)
    ap.add_argument("--m_phi_eV", type=float, default=np.inf)
    ap.add_argument("--quenching", default="impact", choices=["impact", "impact_cut", "lindhard"])
    ap.add_argument("--migdal", default="phonon", choices=["phonon", "impulse"]); ap.add_argument("--binsize_eV", type=float, default=0.05)
    K.add_common_cli(ap)
    a = ap.parse_args()
    res = compute_dRdE("Si", a.mchi_MeV * 1e6, a.sigma_n_cm2, K.halo_from_cli(a), a.m_phi_eV, a.quenching, a.migdal,
                       binsize_eV=a.binsize_eV, Emax_eV=a.Emax_eV, epsilon_h5=a.epsilon_h5)
    K.write(a.out_csv, res, "higgs_portal"); print(f"wrote {a.out_csv}")


if __name__ == "__main__":
    _cli()
