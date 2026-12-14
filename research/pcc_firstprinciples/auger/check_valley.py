"""Check the Wannier conduction-band valley against direct DFT (QE nscf) energies.

Why: finite-difference curvature at the Wannier CB minimum gives m_l = 1.06-1.08 m0, while the DFT Gamma-X line gives
0.93-0.95 m0. A curvature at one point can be dominated by a small interpolation ripple, so this script compares the
energies themselves over the whole occupied valley, fits a smooth correction E_DFT - E_Wannier (degree-4 polynomial in
the longitudinal offset x and the transverse t = ky^2 + kz^2, checked by leave-one-out), and reports what the correction
does to the quantities the Auger code uses: the Fermi level, dn/dmu (screening) and the Boltzmann density-of-states mass.

Inputs: $DMT_WORK/pcc_fp/auger/valley_dft.npz (163 k points in the +x valley, made with validate_bands.dft_bands) and a
Wannier model (default wan16sp3). Output: results/valley_check_<model>.json.
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import direct_eeh as de                      # noqa: E402
from si_bands import WannierBands            # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
X = de.XPT[0]
X0 = 0.843                                   # expansion point (DFT minimum 0.8428 X)
XR = (-0.143, 0.157)                         # fitted range of x = kx/X - X0
TMAX = 0.047                                 # fitted range of t = (ky^2 + kz^2)/X^2


def basis(k, deg=4):
    x = np.clip(k[:, 0] / X - X0, *XR)
    t = np.minimum((k[:, 1] ** 2 + k[:, 2] ** 2) / X ** 2, TMAX)
    return np.column_stack([x ** i * t ** j for i in range(deg + 1) for j in range(3) if i + 2 * j <= deg])


def main():
    ap = argparse.ArgumentParser()
    work = os.path.join(os.environ.get('DMT_WORK', os.path.expanduser('~/work')), 'pcc_fp', 'auger')
    ap.add_argument('--model', default='wan16sp3')
    ap.add_argument('--data', default=os.path.join(work, 'valley_dft.npz'))
    a = ap.parse_args()
    d = np.load(a.data)
    k, Ed = d['k'], d['E']
    wb = WannierBands(os.path.join(work, a.model, 'si_hr.dat'), os.path.join(work, a.model, 'si_wsvec.dat'))
    Ew = wb.eig(k)
    line = slice(0, 31)                      # the longitudinal line 0.70X..X comes first in the file
    e_d = Ed[:, 4] - Ed[line, 4].min()
    e_w = Ew[:, 4] - Ew[line, 4].min()
    sel = e_d < 0.3
    out = dict(model=a.model, n_points=int(sel.sum()),
               raw_rms_meV=1e3 * float(np.sqrt(np.mean((e_w - e_d)[sel] ** 2))),
               raw_max_meV=1e3 * float(np.abs(e_w - e_d)[sel].max()),
               line=[dict(kx_X=float(k[i, 0] / X), E_dft_meV=1e3 * float(e_d[i]), E_wan_meV=1e3 * float(e_w[i]))
                     for i in range(0, 31, 3)])
    A, y = basis(k)[sel], (Ed[:, 4] - Ew[:, 4])[sel]
    cf, *_ = np.linalg.lstsq(A, y, rcond=None)
    H = A @ np.linalg.pinv(A)
    res = y - H @ y
    loo = res / (1 - np.diag(H))
    out.update(corr_fit_rms_meV=1e3 * float(np.std(res)), corr_loo_rms_meV=1e3 * float(np.sqrt(np.mean(loo ** 2))),
               corr_loo_max_meV=1e3 * float(np.abs(loo).max()), corr_coeffs=cf.tolist())
    B = de.Bands(wb, 1.068)
    m = B.masses()
    kl = np.linspace(0.80, 0.88, 801)[:, None] * de.XPT
    El = B.E(kl)[:, 4] + basis(kl) @ cf
    i = int(np.argmin(El))
    dmin = El[i] - B.E(B.kmin[None])[0, 4]
    hb2m, h = 7.619964, 0.01
    def curv(d):
        kk = np.array([kl[i] - h * d, kl[i], kl[i] + h * d])
        e = B.E(kk)[:, 4] + basis(kk) @ cf
        return hb2m / ((e[0] - 2 * e[1] + e[2]) / h ** 2)
    out.update(kmin_raw_X=float(B.kmin[0] / X), kmin_corr_X=float(kl[i, 0] / X),
               ml_raw=float(m['ml']), mt_raw=float(m['mt']),
               ml_corr=float(curv(np.array([1., 0, 0]))), mt_corr=float(curv(np.array([0, 1., 0]))))
    rng = np.random.default_rng(1)
    kp, Ep, vol = de.electron_pool(B, 200000, 0.30, 0.16, rng)
    Ec = Ep.copy()
    Ec[:, 0] += basis(kp) @ cf - dmin
    rows = []
    for T, n in [(135, 1e19), (135, 3e19), (135, 1e20), (300, 1e18)]:
        r = []
        for E in (Ep, Ec):
            ef, _ = de.solve_ef(E, vol, n, T)
            r.append((ef - 1.068, de.dn_dmu(E, vol, ef, T)))
        rows.append(dict(T=T, n=n, EF_CBM_raw_meV=1e3 * r[0][0], EF_CBM_corr_meV=1e3 * r[1][0],
                         dndmu_corr_over_raw=float(r[1][1] / r[0][1])))
    out['fermi'] = rows
    for T in (135, 300):
        z = [np.exp(-(E[:, 0] - 1.068) / (de.KB * T)).mean() for E in (Ep, Ec)]
        out[f'mdos_corr_over_raw_{T}K'] = float((z[1] / z[0]) ** (2 / 3))
    path = os.path.join(HERE, '..', 'results', f'valley_check_{a.model}.json')
    json.dump(out, open(path, 'w'), indent=1)
    print(json.dumps({kk: v for kk, v in out.items() if kk not in ('line', 'corr_coeffs')}, indent=1))


if __name__ == '__main__':
    main()
