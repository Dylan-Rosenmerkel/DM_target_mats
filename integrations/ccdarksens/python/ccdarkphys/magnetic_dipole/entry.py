"""Magnetic-dipole DM: a Dirac fermion with L = (g/Lambda) chi-bar sigma^{mu nu} chi F_{mu nu} (magnetic moment mu_chi = 2 g/Lambda).

Physics (ldm_common/eft.py; Catena et al. arXiv:1912.08204 Eq. 47 for the operator coefficients): photon exchange gives the
non-relativistic operators O1, O4 = S_chi.S_e (contact), O5, O6 (1/q^2). For Si (spin-independent electron states) the spin average is
exact on the density response Im[-1/eps(q, omega)]:
    |M|^2 = e^2 (g/Lambda)^2 [1/m_chi^2 + 2/m_e^2 + 4 v_perp^2/q^2]
Electron-spin terms (O4, O6) use the unscreened response Im[eps] (an unpolarised crystal does not screen a spin coupling); the
charge terms (O1, DM-velocity part of O5) use the loss function. The spin-spin term 2/m_e^2 dominates (heavy-mediator-like spectrum); the v_perp^2/q^2 term uses the DM velocity
(<v_perp^2> = v^2 - v_min^2 over the halo). Electron-velocity (current) terms are not in the loss function; by default (vperp_mode=None -> 'qedark') they are added as a
correction factor K(m, omega) = full / W1-only rate from the QEdark-EFT Si responses (via DEDD, Catena & Urdshals arXiv:2403.07053):
x1.1-1.3 in 2-4 e-, x2.2 in 1 e-. Above q = 93 keV the response is continued with the impulse approximation (q_tail='ia').

The coupling axis is sigma_e-bar = mu^2 |M_NR(q0, v_perp = 0)|^2 / pi [cm^2] (rate linear in it at fixed mass);
coupling_from_sigma(limit, m_eV) gives g/Lambda [GeV^-1] and mu_over_muB(limit, m_eV) the moment in Bohr magnetons.

CCDarkSens: model.type = "dm_electron" (coupling axis sigma_e_cm2; mediator tag e.g. "mdm"), rate files from
utils/ldm_generate_grid.py with backend "magnetic_dipole".

Public:
    compute_dRdE(material, mchi_eV, sigma_e_cm2, halo=None, binsize_eV=0.01, Emax_eV=50, epsilon_h5=None, vperp_mode=None)
CLI:
    PYTHONPATH=python python3 -m ccdarkphys.magnetic_dipole.entry --mchi_MeV 10 --sigma_e_cm2 1e-40 --out_csv out.csv
"""
from __future__ import annotations

import argparse

from ccdarkphys.ldm_common import eft, contract as K

MODEL = "magnetic_dipole"


def coupling_from_sigma(sig_cm2, m_eV):
    """g/Lambda [GeV^-1] for a limit on sigma_e-bar."""
    return eft.coupling_from_sigma(MODEL, sig_cm2, m_eV) * 1e9


def mu_over_muB(sig_cm2, m_eV):
    """Magnetic moment mu_chi = 2 g/Lambda in Bohr magnetons for a limit on sigma_e-bar."""
    return eft.coupling_to_physical(MODEL, eft.coupling_from_sigma(MODEL, sig_cm2, m_eV))


def compute_dRdE(material: str = "Si", mchi_eV: float = 1e7, sigma_e_cm2: float = 1.0, halo: dict | None = None,
                 binsize_eV: float = 0.01, Emax_eV: float = 50.0, epsilon_h5: str | None = None, vperp_mode: str | None = None, **_ignored):
    resp = eft.attach_unscreened(K.response(epsilon_h5), epsilon_h5)   # electron-spin terms use Im[eps] (unscreened)
    hk = K.halo_kms(halo)
    E, R = eft.spectrum_sigma(resp, float(mchi_eV), MODEL, float(sigma_e_cm2), dE=binsize_eV, Emax=Emax_eV, halo=hk,
                              vperp_mode=vperp_mode)
    meta = dict(model=MODEL, material=material, mchi_eV=float(mchi_eV), operators="O1,O4,O5,O6 (Catena 1912.08204)",
                coupling="sigma_e_bar [cm^2]", sigma_e_cm2=sigma_e_cm2, vperp_mode=vperp_mode, halo_kms=hk, response="QCDark2 Si")
    return K.pack(E, R, resp['E_gap_eV'], meta)


def _cli():
    ap = argparse.ArgumentParser(description="Magnetic-dipole DM-electron dR/dE in Si")
    ap.add_argument("--mchi_MeV", type=float, required=True); ap.add_argument("--sigma_e_cm2", type=float, default=1e-40)
    ap.add_argument("--binsize_eV", type=float, default=0.01); ap.add_argument("--vperp_mode", default=None, choices=("qedark", "qedark_lo", "qedark_hi", "dm", "none", "continuity"))
    K.add_common_cli(ap)
    a = ap.parse_args()
    res = compute_dRdE("Si", a.mchi_MeV * 1e6, a.sigma_e_cm2, K.halo_from_cli(a), a.binsize_eV, a.Emax_eV, a.epsilon_h5, a.vperp_mode)
    K.write(a.out_csv, res, MODEL); print(f"wrote {a.out_csv}")


if __name__ == "__main__":
    _cli()
