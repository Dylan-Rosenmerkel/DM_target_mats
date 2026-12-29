"""Dark-photon reach of a CuFeS2 film on Si(100) with its calculated dielectric function (cufes2.py --stage optics), on the scale of effective_qe.py.

A thick film uses its own response, M = V Im(-1/eps). A film much thinner than lambda / (2 pi |n|), ~40 nm here, sees the in-plane field of the silicon around it:
M = V [2/3 Im eps / eps_Si^2 + 1/3 Im(-1/eps)], several times more per volume. In between the field in a layer with silicon on both sides is solved exactly (mean_square).
Second material: CuFeS2 with half selenium (cufesse.py --stage optics), gap 0.50 eV, fits the silicon lattice.
The collected share comes from film_budget.py (50 K, 1 ns). The calculated edge is moved to the measured gap, 0.55 eV.
Scattering on electrons: loss function at zero wave vector used up to 2.5 keV (rough), 3 events in one CCD-year, no background.
InAs for comparison: absorption 7e3 sqrt((E - 0.415) / 0.085) per cm, index 3.5 (effective_qe.py).
python scripts/cufes2_reach.py    -> results/cufes2_reach.md"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import effective_qe as Q  # noqa: E402
import film_budget as B  # noqa: E402
from dmtargets import rates  # noqa: E402
from dmtargets.reference_elf import ReferenceELF  # noqa: E402

GAP = 0.55


def eps(w, mix=False):
    """Dielectric function with the edge at the measured gap (mix: at the calculated one)."""
    o = json.load(open(os.path.join(HERE, '..', 'results', 'dft_cufesse.json' if mix else 'dft_cufes2.json')))['optics']; g = o['gap'] if mix else GAP; x = w - (g - o['gap'])
    return np.interp(x, o['E'], o['e1']) + 1j * np.where(w > g, np.interp(x, o['E'], o['e2']), 0)


def mean_square(w, e, d_um):
    """Mean |E|^2 along a layer (eps e, thickness d_um) in silicon, per |kappa E0|^2: the driven field 1/eps of each side plus the waves that match them at the faces."""
    kf, ks = (w * np.sqrt(np.asarray(x, complex)) / Q.C.hbarc_eVcm * 1e-4 for x in (e, Q.M.EPS_SI)); x = kf * d_um / 2      # per um
    B = (1 / Q.M.EPS_SI - 1 / e) / (np.cos(x) - 1j * kf / ks * np.sin(x)); z = np.linspace(0, d_um / 2, 400)[:, None]
    return (abs(1 / e + B * np.cos(kf * z)) ** 2).mean(0)


def strength(w, e, d_um, layer=None):
    """M in cm3 for d_um micrometres of film per chip area, in layers of thickness `layer` (um); None: one thick film."""
    own = np.imag(-1 / e); return Q.A * d_um * 1e-4 * (own if layer is None else 2 / 3 * e.imag * mean_square(w, e, layer) + own / 3)


def loss_inas(w):
    return np.where(w > .415, 3.5 * 7e3 * np.sqrt(np.clip(w - .415, 0, None) / .085) * Q.C.hbarc_eVcm / w / 3.5 ** 4, 0)


def sigma3(loss, m, med, Eth, rho, d_um, qmax=2500.):
    """Cross section (cm2) for 3 events in one year on one device; m in MeV; loss(w) or loss(q, w)."""
    v = Q.C.vE + Q.C.vesc; wm = .5 * m * 1e6 * v ** 2
    if wm <= 1.001 * Eth:
        return np.inf
    wg = np.geomspace(Eth, wm, 110); qg = np.geomspace(wg[0] / v, min(2 * m * 1e6 * v, qmax), 150); W = loss if qmax > 1e4 else lambda q, w: np.broadcast_to(loss(np.asarray(w)), np.broadcast(q, w).shape)
    r = rates.scatter_rate_per_sigma(W, m * 1e6, rho, mediator=med, q_grid=qg, w_grid=wg, E_th=Eth); return 3 / (r * rho * Q.A * d_um * 1e-7) if r > 0 else np.inf


def gain(m):
    g = np.where(m > 0, Q.best / Q.kap(m), 0); i = int(np.nanargmax(g)); ok = Q.w[g > 1]; return g, float(g[i]), float(Q.w[i]), (float(ok.min()), float(ok.max())) if len(ok) else None


def cases():
    """name, um of film per chip area, collected share (None: InAs, all), layer thickness in um, mix"""
    c = lambda d, mu, tau: float(B.collected(d * 1e-4, 50, tau, mu)); G = B.MU_GOOD
    return [('CuFeS2, flat 1 um, good crystal, 1 ns', 1., c(1, G, 1e-9), 1., False), ('half selenium, flat 1 um, good crystal, 1 ns', 1., c(1, G, 1e-9), 1., True), ('half selenium, flat 5 um, good crystal, 10 ns', 5., c(5, G, 1e-8), 5., True),
            ('half selenium, 0.2 um on trench walls (50 um deep, every 2 um), good crystal, 1 ns', 10., c(.2, G, 1e-9), .2, True), ('half selenium, 0.05 um on the same walls, good crystal', 2.5, c(.05, G, 1e-9), .05, True),
            ('half selenium, 0.05 um on the same walls, poor film', 2.5, c(.05, B.MU, 1e-9), .05, True), ('half selenium, 0.05 um on the walls of trenches 20 um deep, every 0.5 um, good crystal', 4., c(.05, G, 1e-9), .05, True),
            ('InAs, flat 5 um, every hole collected', 5., None, 5., False), ('InAs, 0.2 um on trench walls (50 um deep, every 2 um), every hole collected', 10., None, .2, False)]


if __name__ == '__main__':
    L = ['# Dark-photon reach of CuFeS2 films (scripts/cufes2_reach.py)', '', 'gain = existing limit / projected limit in kappa, one CCD-year, target on half the time, SENSEI background (as effective_qe.md)', '',
                       '| film | collected | gain at 0.6 / 0.7 / 0.8 / 1.0 eV | best gain (at eV) | beats all limits (eV) |', '|---|---|---|---|---|']
    for n, d, c, layer, mix in cases():
        out = [gain(Q.A * d * 1e-4 * loss_inas(Q.w) if c is None else c * strength(Q.w, eps(Q.w, mix), d, layer))]
        L.append(f'| {n} | {100 if c is None else 100 * c:.0f} % | ' + ' to '.join(' / '.join('x%.2f' % np.interp(x, Q.w, o[0]) for x in (.6, .7, .8, 1.)) for o in out) + ' | ' + ' to '.join('x%.1f (%.2f)' % o[1:3] for o in out) + ' | ' +
                 ' to '.join('%.2f - %.2f' % o[3] if o[3] else 'none' for o in out) + ' |')
    si = ReferenceELF.from_darkelf('Si'); f = lambda x: '%.1e' % x if np.isfinite(x) else '-'
    L += ['', 'Scattering, light mediator / heavy mediator, cm2:', '', '| mass (MeV) | CuFeS2 1 um | InAs 5 um | silicon wafer |', '|---|---|---|---|']
    for m in (.2, .3, .5, 1.):
        L.append(f'| {m} | ' + ' | '.join(' / '.join(f(sigma3(W, m, x, Eth, rho, d, qm)) for x in ('light', 'heavy')) for W, Eth, rho, d, qm in (
            (lambda w: np.imag(-1 / eps(w)), GAP, 4.2, 1., 2500.), (loss_inas, .415, 5.67, 5., 2500.), (si, Q.M.EG_SI, 2.33, Q.M.T_UM, 4e4))) + ' |')
    L += ['', 'Absorption per volume of half-selenium film against a thick film: ' + ', '.join('%g um x%.1f / x%.1f / x%.1f' % (d, *(float(np.interp(x, Q.w, strength(Q.w, eps(Q.w, True), 1., d) / np.maximum(strength(Q.w, eps(Q.w, True), 1.), 1e-30))) for x in (.6, .8, 1.)))
          for d in (.01, .02, .05, .1, .2, 1.)) + ' (at 0.6 / 0.8 / 1.0 eV)']
    t = '\n'.join(L) + '\n'; open(os.path.join(HERE, '..', 'results', 'cufes2_reach.md'), 'w').write(t); print(t)
