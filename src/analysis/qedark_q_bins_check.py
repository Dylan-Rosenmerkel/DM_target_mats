"""Our rates.py on DarkELF's GPAW tables vs QEdark dR/dQ for m_chi = 100 MeV, light mediator, sigma_e = 1e-38 cm^2.

QEdark numbers (events/kg/yr per Q bin, Q = 1..10) are copied from DarkELF's examples/darkelf_electron.ipynb
(cell "computed with QEdark http://ddldm.physics.sunysb.edu/ddlDM/", Essig et al. 1509.01598). QEdark has NO screening
and no local fields, so the like-for-like comparison is the *unscreened, no-LFE* GPAW rate (W -> Im eps, i.e. |eps|^2 -> 1),
as in Knapen-Kozaczuk-Lin 2101.08275 Fig. 5. The halo used for those QEdark numbers is not stated in the notebook; we use
QEdark's documented defaults (1509.01598 App. B: v0 230, vE 240, vesc 600 km/s, rho 0.4 GeV/cm^3) and, for reference,
our SHM. Q binning: Q = 1 + floor((omega - E_gap)/e0) with QEdark's Si values E_gap 1.2 eV, e0 3.8 eV (1509.01598) and
DarkELF's 1.11/3.6; Ge 0.67/2.9 in both.
    python src/analysis/qedark_q_bins_check.py   -> data/benchmarks/qedark_q_bins_check.json
"""
import os, sys, json
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
from dmtargets import constants as C, rates as R, halo          # noqa: E402
from dmtargets.reference_elf import ReferenceELF                # noqa: E402

QEDARK = {"Si": [434.133, 337.91, 56.3205, 11.0463, 1.94603, 0.291105, 0.0750761, 0.0174775, 0.00439488, 0.00124262],
          "Ge": [127.129, 151.916, 42.3375, 9.77755, 2.49133, 0.463937, 0.0793367, 0.0180638, 0.016177, 0.0247695]}
BINNING = {"Si": {"qedark": (1.2, 3.8), "darkelf": (1.11, 3.6)}, "Ge": {"qedark": (0.67, 2.9), "darkelf": (0.67, 2.9)}}
HALOS = {"qedark": (230.0, 240.0, 600.0, 0.4), "ours": (220.0, 232.0, 544.0, 0.3)}


def q_bins(elf, rhoT, Eg, e0, h, m=1e8, sigma=1e-38, nQ=10):
    v0, vE, vesc, rho = h
    vmax = C.kms(vE + vesc)
    eta_fn = lambda v: halo.eta(v, v0=C.kms(v0), vE=C.kms(vE), vesc=C.kms(vesc))
    out = []
    for Q in range(1, nQ + 1):
        lo, hi = Eg + (Q - 1) * e0, Eg + Q * e0
        wg = np.linspace(lo, hi, 200)
        qg = np.geomspace(lo / vmax, 2 * m * vmax, 3000)
        r = R.scatter_rate_per_sigma(elf, m, rhoT, "light", q_grid=qg, w_grid=wg, eta_fn=eta_fn)
        out.append(float(r * sigma * rho / 0.3 * (0.3 * C.GeV / C.cm**3) / C.rho_chi))
    return out


def main():
    res = {"note": __doc__, "qedark": QEDARK, "targets": {}}
    for T in ["Si", "Ge"]:
        noLFE = ReferenceELF.from_darkelf(T, f"{T}_gpaw_noLFE.dat")
        LFE = ReferenceELF.from_darkelf(T)
        unscr = lambda Q, W, r=noLFE: r.eps(Q, W)[1]          # Im eps (no 1/|eps|^2)
        rhoT = LFE.meta["rhoT"]
        d = {}
        for bk, (Eg, e0) in BINNING[T].items():
            for hk, h in HALOS.items():
                key = f"bins_{bk}__halo_{hk}"
                u = q_bins(unscr, rhoT, Eg, e0, h)
                s = q_bins(LFE, rhoT, Eg, e0, h)
                d[key] = {"unscreened_noLFE": u, "screened_LFE": s,
                          "ratio_unscreened_over_qedark": [a / b for a, b in zip(u, QEDARK[T])],
                          "ratio_screened_over_qedark": [a / b for a, b in zip(s, QEDARK[T])]}
                print(T, key, "unscr/QEdark Q1-5:", np.round(d[key]["ratio_unscreened_over_qedark"][:5], 2),
                      "scr/QEdark:", np.round(d[key]["ratio_screened_over_qedark"][:5], 2), flush=True)
        res["targets"][T] = d
    with open(os.path.join(ROOT, "data", "benchmarks", "qedark_q_bins_check.json"), "w") as f:
        json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
