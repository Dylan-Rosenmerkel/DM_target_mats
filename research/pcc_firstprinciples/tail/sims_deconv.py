"""SIMS depth resolution at the poly/Si interface: deconvolve our back-side SIMS and see what it does to the collection curve.

Why: in the ToF-SIMS plot (docs/ccd_discovery_summary/figures/tofsims_back.png, left panel) the interfacial oxide (SiO2Cs2+),
physically ~1-2 nm thick, appears as a bump with FWHM ~0.16 um peaking at ~1.38-1.40 um (pixel read-off, Dec 18; depth axis
calibrated on the two P dips of the right panel: 130 px/um, zero at the frame). Its width is the depth resolution after sputtering
through 1.45 um of poly (crater roughening): sigma_r ~ 0.07 um, uncertain (+-0.03; the label text overlaps the bump). The P
signal of the first ~0.2 um of silicon is then mixed with the poly's ~3e20. Not a fit to Fe-55: a measurement-physics check.

Method: true profile = constant poly level Np above the interface z_i, exp(PCHIP in log N) below it (knots at 0 ... 1.2 um into
Si); measured = Gaussian(sigma_r) * true (linear in concentration). Least squares in log N over 0.9-2.42 um (outer depth) with a
small curvature penalty on the knots. sigma_r = 0 reproduces the data (reference). Past the SIMS end (0.97 um into Si) the
default in-diffusion tail is joined as in default_profile.default_table. The Si part is NOT smoothed further (deconvolved).
Variants: sigma_r in (0, 0.04, 0.07, 0.10) um x interface z_i in (1.39, 1.45) um.
    python tail/sims_deconv.py  -> fe55fold/curves_simsdeconv.npz, results/sims_deconv.json, figures/sims_deconv.png
"""
import json
import os
import sys

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, HERE, os.path.join(TOP, 'fe55fold')]
import default_profile as dp  # noqa: E402

cm = dp._cm()
d = json.load(open(dp.SIMS)); ZD, ND = np.array(d['depth_um']), np.array(d['P_cm3'])
W = (ZD >= 0.9) & (ZD <= cm.SIMS_END_UM)
KN = np.array([0.0, 0.03, 0.06, 0.1, 0.15, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.2])
ZF = np.arange(0.3, 3.2, 0.002)
LAM = 0.3                                          # curvature penalty weight (log units)


def true_profile(p, zi):
    lnp, ln = p[0], p[1:]
    u = ZF - zi
    f = PchipInterpolator(KN, ln, extrapolate=True)
    out = np.where(u < 0, lnp, f(np.clip(u, 0, KN[-1])) + np.where(u > KN[-1], (u - KN[-1]) * (ln[-1] - ln[-2]) / (KN[-1] - KN[-2]), 0))
    return np.exp(out)


def blur(N, s):
    if s <= 0:
        return N
    dz = ZF[1] - ZF[0]; k = np.arange(-int(5 * s / dz), int(5 * s / dz) + 1) * dz
    g = np.exp(-0.5 * (k / s) ** 2); g /= g.sum()
    Np = np.pad(N, len(k) // 2, mode='edge')
    return np.convolve(Np, g, mode='valid')


def fit(s, zi):
    u0 = KN + zi
    p0 = np.r_[np.log(3.2e20), np.interp(u0, ZD, np.log(ND))]
    def res(p):
        m = blur(true_profile(p, zi), s)
        r = np.interp(ZD[W], ZF, np.log(m)) - np.log(ND[W])
        return np.r_[r, np.sqrt(LAM) * np.diff(p[1:], 2)]
    r = least_squares(res, p0)
    m = blur(true_profile(r.x, zi), s)
    rms = float(np.sqrt(np.mean((np.interp(ZD[W], ZF, np.log(m)) - np.log(ND[W])) ** 2)))
    return r.x, rms


def table(p, zi, zg):
    """(z below the interface, N - N_BULK) on the default tail beyond the SIMS end, joined continuously."""
    zs_end = cm.SIMS_END_UM - zi
    zs = np.linspace(0, zs_end, 200)
    f = PchipInterpolator(KN, p[1:]); Ns = np.exp(f(zs))
    zt, Nt = dp.tail_profile(dp.T_C)
    k = Ns[-1] / np.interp(zs_end, zt, Nt); m = zt > zs_end
    z = np.r_[zs, zt[m]]; N = np.r_[Ns, Nt[m] * k]
    if zg[-1] > z[-1]:
        z = np.r_[z, zg[-1]]; N = np.r_[N, N[-1]]
    return z, np.maximum(N - cm.N_BULK, 1.0)


if __name__ == '__main__':
    import compare_paula_recomputed as r
    r.pc.set_bgn(r.pc.BGN_DEFAULT); C = r.auger_C()
    out, cur, profs = {}, {}, {}
    cur['default (SIMS smoothed 0.06, interface 1.45)'] = r.run('H4', dp.default_table(r.ZG), 'fp', C)
    for zi in (1.45, 1.39):
        for s in (0.0, 0.04, 0.07, 0.10):
            p, rms = fit(s, zi)
            nm = f'interface {zi:.2f}, SIMS resolution {s:.2f} um'
            tab = table(p, zi, r.ZG); profs[nm] = tab
            cur[nm] = r.run('H4', tab, 'fp', C)
            out[nm] = dict(zi=zi, sigma_r=s, rms_log=rms, poly_level=float(np.exp(p[0])),
                           N_at=dict((f'{u:.2f}', float(np.exp(PchipInterpolator(KN, p[1:])(u)))) for u in (0.0, 0.05, 0.1, 0.2, 0.3, 0.5)))
            print(f'{nm:46s} fit rms {rms:.3f} (log)  N(0/0.05/0.1/0.2) = ' +
                  '/'.join(f"{out[nm]['N_at'][k]:.2e}" for k in ('0.00', '0.05', '0.10', '0.20')), flush=True)
    phi = np.array([np.maximum.accumulate(np.clip(v, 0, 1)) for v in cur.values()])
    np.savez(os.path.join(TOP, 'fe55fold', 'curves_simsdeconv.npz'), z_um=r.ZG, names=np.array(list(cur)), phi=phi)
    for k, v in zip(cur, phi):
        dep = [float(np.interp(q, v, r.ZG)) for q in (0.1, 0.5, 0.9)]
        out.setdefault(k, {})['z10_50_90'] = dep
        print(f'{k:46s}', '/'.join(f'{x:.3f}' for x in dep))
    json.dump(dict(doc=__doc__, rows=out), open(os.path.join(TOP, 'results', 'sims_deconv.json'), 'w'), indent=1)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.6))
    a.semilogy(ZD - 1.45, ND, 'k.', ms=3, label='SIMS (measured)')
    for (k, (z, N)), c in zip(profs.items(), plt.cm.viridis(np.linspace(0, 0.9, len(profs)))):
        zi = out[k]['zi']; a.semilogy(z + zi - 1.45, N, color=c, lw=1.2, label=k)
    a.set(xlim=(-0.3, 1.2), ylim=(1e19, 5e20), xlabel='depth below 1.45 um (um)', ylabel='P (cm^-3)'); a.legend(fontsize=6)
    for (k, v), c in zip(cur.items(), ['k'] + list(plt.cm.viridis(np.linspace(0, 0.9, len(profs))))):
        b.plot(r.ZG, v, color=c, lw=1.2)
    b.set(xlim=(0, 2.5), xlabel='depth below the interface (um)', ylabel='collection')
    fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'sims_deconv.png'), dpi=140)
