"""Off-grid check of a Wannier band model against DFT, where the Auger sampling of direct_eeh.py actually lives (2026-12-14).

Why: a Wannier Hamiltonian reproduces DFT exactly on its own k grid, so an on-grid test proves nothing about the interpolation.
The 18-function s/p/d model on a 12^3 grid passed on the grid (0.06 meV) but between grid points near Gamma its top valence band
rose up to 0.12 eV ABOVE the true valence-band maximum, which would have put the holes of the Auger sampling into a spurious bump
(at 135 K, exp(0.12/kT) ~ 3e4 times too much weight). This script compares the model with a QE nscf (same SCF, SG15, 40 Ry) at
random k in:
  holes      the hole box around Gamma (|k| <= 0.15 1/A, where 135-300 K holes live), top three valence bands, relative to the VBM;
  electrons  the +x valley box of direct_eeh.py (k_x = 0.85 X +- the box), lowest conduction band, relative to each model's CBM;
  final      conduction states 0.95-1.40 eV above the CBM at k4 = k1 + k2 - k3 (k1 in the +x valley, k2 in the +x, -x or +y
             valley, k3 near Gamma): state 4 of the process lies a (scissored) gap above the CBM, matched both ways;
and checks, on 200000 random k in the hole box, that no model valence state lies above the VBM.
Pass (errors well below kT = 11.6 meV at 135 K and below the 3-12 meV energy-conservation widths):
  holes and electrons: rms <= 4 meV and max <= 10 meV; final: rms <= 10 meV and max <= 25 meV; no state above the VBM (> 1 meV).
On a pass it writes $DMT_WORK/pcc_fp/auger/bands_validated.ok (the model directory), which queue 77 waits for.

Run: python research/pcc_firstprinciples/auger/validate_bands.py --model $DMT_WORK/pcc_fp/auger/wan12sp3
Output: research/pcc_firstprinciples/results/bands_validation_<model dir name>.json
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'src'))
from si_bands import WannierBands, A_EXP   # noqa: E402
from direct_eeh import qe_nscf             # noqa: E402
from dmtargets.paths import REPO, WORK     # noqa: E402

G = 2 * np.pi / A_EXP                      # Gamma-X distance (1/A)


def dft_bands(k, wd, scf, nbnd=12):
    """DFT eigenvalues (eV) at Cartesian k (1/A), read from the XML (pw.x stops printing them above 100 k-points)."""
    import xml.etree.ElementTree as ET
    save = qe_nscf(k, wd, nbnd, scf)
    root = ET.parse(os.path.join(save, 'data-file-schema.xml')).getroot()
    ks = root.findall('.//band_structure/ks_energies')
    E = np.array([[float(x) for x in e.find('eigenvalues').text.split()] for e in ks]) * 27.211386245988
    assert E.shape == (len(k), nbnd), E.shape
    shutil.rmtree(os.path.join(wd, 'tmp'), ignore_errors=True)             # wavefunctions are not needed here
    return E


def stats(d):
    d = np.abs(np.asarray(d)) * 1000.0
    return dict(n=int(len(d)), rms_meV=float(np.sqrt(np.mean(d ** 2))), max_meV=float(d.max()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--model', required=True, help='directory with si_hr.dat and si_wsvec.dat')
    ap.add_argument('--scf', default=os.path.join(WORK, 'pcc_fp', 'auger', 'si'))
    ap.add_argument('--nh', type=int, default=40)
    ap.add_argument('--ne', type=int, default=40)
    ap.add_argument('--nf', type=int, default=60)
    ap.add_argument('--seed', type=int, default=11)
    a = ap.parse_args()
    model = os.path.abspath(os.path.expanduser(a.model)); name = os.path.basename(model.rstrip('/'))
    wb = WannierBands(os.path.join(model, 'si_hr.dat'), os.path.join(model, 'si_wsvec.dat'))
    rng = np.random.default_rng(a.seed)
    # holes: random directions, |k| uniform in (0.01, 0.15) 1/A
    u = rng.normal(size=(a.nh, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    kh = u * rng.uniform(0.01, 0.15, a.nh)[:, None]
    # electrons: the +x valley box of direct_eeh.py (bl 0.30 Gamma-side, 0.20 X-side, bt 0.14)
    ke = np.c_[0.85 * G + rng.uniform(-0.30, 0.20, a.ne), rng.uniform(-0.14, 0.14, a.ne), rng.uniform(-0.14, 0.14, a.ne)]
    # the valley minimum along Gamma-X, for the CBM of each model
    tl = np.linspace(0.78, 0.92, 29)
    kl = np.c_[tl * G, np.zeros_like(tl), np.zeros_like(tl)]
    # final states: k4 = k1 + k2 - k3 for electron 1 in the +x valley, electron 2 in the same (+x), opposite (-x) or a perpendicular
    # (+y) valley, the hole within 0.1 1/A of Gamma: the k the Auger sum actually visits
    def valley_box(axis, sign, n):
        k = np.c_[sign * (0.85 * G + rng.uniform(-0.30, 0.20, n)), rng.uniform(-0.14, 0.14, n), rng.uniform(-0.14, 0.14, n)]
        return k[:, [0, 1, 2]] if axis == 0 else k[:, [1, 0, 2]]
    nf = a.nf
    k1 = valley_box(0, 1, nf)
    k2 = np.concatenate([valley_box(*v, nf) for v in ((0, 1), (0, -1), (1, 1))])[rng.permutation(3 * nf)[:nf]]
    u3 = rng.normal(size=(nf, 3)); u3 /= np.linalg.norm(u3, axis=1)[:, None]
    k4 = k1 + k2 - u3 * rng.uniform(0.0, 0.10, nf)[:, None]
    wd = os.path.join(WORK, 'pcc_fp', 'auger', f'validate_{name}')
    kall = np.r_[kh, ke, kl, k4]
    E = dft_bands(kall, wd, os.path.expanduser(a.scf))
    Ew = wb.eig(kall)[:, :12]
    nh, ne, nl = a.nh, a.ne, len(kl)
    Eh, Ehw = E[:nh], Ew[:nh]
    Ee, Eew = E[nh:nh + ne], Ew[nh:nh + ne]
    El, Elw = E[nh + ne:nh + ne + nl], Ew[nh + ne:nh + ne + nl]
    Ef, Efw = E[nh + ne + nl:], Ew[nh + ne + nl:]
    np.savez(os.path.join(wd, 'bands.npz'), k=kall, dft=E, model=Ew, nh=nh, ne=ne, nl=nl)
    gam = dft_bands(np.zeros((1, 3)), wd + '_gamma', os.path.expanduser(a.scf))
    vbm_d = gam[0, 3]; vbm_w = wb.eig(np.zeros((1, 3)))[0, 3]

    def cbm(e):                                  # parabola through the three lowest points of the Gamma-X line
        i = int(np.clip(np.argmin(e), 1, len(e) - 2)); c = np.polyfit(tl[i - 1:i + 2], e[i - 1:i + 2], 2)
        return float(np.polyval(c, -c[1] / (2 * c[0]))), float(-c[1] / (2 * c[0]))
    cbm_d, t_d = cbm(El[:, 4]); cbm_w, t_w = cbm(Elw[:, 4])
    # holes: top three VB within 0.15 eV of the VBM (DFT), relative to the VBM
    dh = [(Ehw[i, j] - vbm_w) - (Eh[i, j] - vbm_d) for i in range(nh) for j in (1, 2, 3) if Eh[i, j] > vbm_d - 0.15]
    # electrons: lowest CB within 0.15 eV of the CBM, relative to the CBM
    de = [(Eew[i, 4] - cbm_w) - (Ee[i, 4] - cbm_d) for i in range(ne) if Ee[i, 4] < cbm_d + 0.15]
    # final states: conduction states 0.95-1.40 eV above the CBM at k4 (E4 - CBM = scissored gap 1.03-1.12 eV + the carriers'
    # kinetic energies), matched both ways: every DFT state there to the nearest model band and every model state to the nearest DFT
    lo, hi = 0.95, 1.40
    df = []
    for i in range(nf):
        d, m = Ef[i, 4:] - cbm_d, Efw[i, 4:] - cbm_w
        df += [np.min(np.abs(m - x)) for x in d if lo < x < hi]
        df += [np.min(np.abs(d - x)) for x in m if lo < x < hi]
    # bump test: no model valence state above the VBM in the hole box
    kr = rng.uniform(-0.3, 0.3, (200000, 3)); kr = kr[np.linalg.norm(kr, axis=1) > 1e-3]
    bump = float(np.max(wb.eig(kr)[:, 3]) - vbm_w)
    res = dict(model=model, holes=stats(dh), electrons=stats(de), final=stats(df), vb_above_vbm_meV=1000 * bump,
               cbm_position_X=dict(dft=t_d, model=t_w), cbm_minus_vbm_eV=dict(dft=cbm_d - vbm_d, model=cbm_w - vbm_w))
    ok = (res['holes']['rms_meV'] <= 4 and res['holes']['max_meV'] <= 10 and res['electrons']['rms_meV'] <= 4
          and res['electrons']['max_meV'] <= 10 and res['final']['rms_meV'] <= 10 and res['final']['max_meV'] <= 25 and bump < 1e-3)
    res['passed'] = bool(ok)
    os.makedirs(os.path.join(REPO, 'research', 'pcc_firstprinciples', 'results'), exist_ok=True)
    json.dump(res, open(os.path.join(REPO, 'research', 'pcc_firstprinciples', 'results', f'bands_validation_{name}.json'), 'w'),
              indent=1)
    print(json.dumps(res, indent=1))
    if ok:
        open(os.path.join(WORK, 'pcc_fp', 'auger', 'bands_validated.ok'), 'w').write(model + '\n')
        print('PASSED: wrote bands_validated.ok')
    else:
        print('FAILED: queue 77 stays gated')


if __name__ == '__main__':
    main()
