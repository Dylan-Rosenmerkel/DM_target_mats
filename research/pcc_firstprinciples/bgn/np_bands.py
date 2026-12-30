"""Non-parabolicity of one Si conduction valley from first-principles bands, for the opt-in non-parabolic BGN (bgn_nonpar.py).

What is extracted. The number of states per spin and volume of ONE valley below the energy E (from the valley minimum),
N_v(E), and from it the DOS-equivalent radius in Herring-Vogt (HV) scaled coordinates,
    k~_eq(E) = (6 pi^2 N_v(E))^(1/3),        s(E) = c_own k~_eq(E)^2 / E,       c_own = hbar^2 / (2 m_d,own),
with m_d,own = (m_l m_t^2)^(1/3) the band-bottom masses of the SAME band source (fitted within ~5 meV of the minimum). s = 1 for
a parabolic valley; s(E) - 1 is the non-parabolicity of the density of states, relative to the band bottom, of that source.
bgn_nonpar.py transfers this relative shape to the BGN's own band-bottom masses (bgn_rpa.ML, MT), so that the only change
with respect to the parabolic model is the non-parabolicity itself.

How N_v(E) is computed: rays from the valley minimum in HV coordinates (scaled with the source's own masses; Gauss-Legendre
in cos(theta) over the full (0, pi) range, since the valley is NOT symmetric along its axis -- X lies 0.16 2pi/a beyond the
minimum, Gamma on the other side -- and azimuth (0, pi/4) by the C4v symmetry of the valley), and along each ray the volume
where E(k) < E is COUNTED (r^2 dr on a fine radial grid; HV scaling preserves volume), so no star-shape assumption is made.
Unfolding through X: the lowest two conduction bands are degenerate at X and on the X-W lines but split elsewhere on the
square face (by up to ~0.1 eV at |k_t| ~ 0.1 2pi/a), i.e. near the face band 1 is the lower branch of the anticrossing of the
+x valley with its mirror. The +x valley is therefore taken as E_1(k) for k_x <= X plus E_2(2X - k_x, k_y, k_z) beyond: this
counts exactly the states of both bands in the +x half box (as calc/nc_dft.py does); E is then not monotonic along every ray
near the face, which the volume counting handles.

Sources:
  'dft'      : direct PBE eigenvalues on the valley box of calc/nc_dft.py ($DMT_WORK/pcc_fp/nc_dft, 0.0125 2pi/a grid,
               k_x in [0.5, 1], |k_y|, |k_z| <= 0.2 2pi/a; mirrored to negative k_y, k_z and unfolded through X), tricubic
               spline. No Wannier interpolation; band-bottom masses = those of results/nc_dft.json.
  'wannier18': the 18-function EPW/Wannier model ($DMT_WORK/pcc_fp/epw_si_hot_link; m_l ~ 1.0), exact Wannier
               interpolation at every ray point (read only).
  'wannier8' : the 8-function model ($DMT_WORK/pcc_fp/epw_si12; m_l 0.64), cross-check only.
Validation: N_c(T) = 12 int dN_v/dE exp(-E/kT) dE from the 'dft' rays against the brute-force box integral of nc_dft.py
(results/nc_dft.json).

Fits (results 'fits'; bgn_nonpar.py uses the relative shape s/s0, the band-bottom mass staying that of bgn_rpa):
  'table'       : the computed s(E) at knots 0, 40, ..., 400 meV, normalized by s0 = intercept of a straight line through s
                  on 20-60 meV (below ~20 meV the 0.0145 1/A box grid cannot resolve the curvature to better than ~1 %);
                  bgn_nonpar.py interpolates P(E) = E s/s0 piecewise-cubically (monotone);
  'kane'        : s = s0 (1 + alpha E) on 20-150 meV (the classic E (1 + alpha E) = hbar^2 k~^2 / 2 m_d);
  'kane_s0fixed': s0 = 1, 0-150 meV;   'poly': s0 (1 + a1 E + a2 E^2 + a3 E^3) on 20-400 meV (not used: misfits the X step).
Also per-direction Kane alphas along the valley axis toward X (l_plus), toward Gamma (l_minus) and across it along <010>
(t) and <011> (t_diag), from (hbar^2/2 m_dir) k^2 = E (1 + alpha_dir E) on 0-150 meV.

Run: python bgn/np_bands.py [--src dft,wannier18,wannier8] -> results/bgn_np_bands.json. Units eV, Angstrom.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TOP = os.path.dirname(HERE)
RES = os.path.join(TOP, 'results')
OUT = os.path.join(RES, 'bgn_np_bands.json')
HB2M0 = 7.619964                      # hbar^2/m0, eV A^2
KB = 8.617333262e-5
HA_EV = 27.211386245988
ALAT_BOHR = 10.2631
TPA = 2 * np.pi / (ALAT_BOHR * 0.529177210903)       # 2pi/a, 1/A (the nc_dft.py lattice)
WORK = os.path.expandvars(os.environ['DMT_WORK'])          # source scripts/env.sh
SRC_DIRS = {'dft': os.path.join(WORK, 'pcc_fp', 'nc_dft'),
            'wannier18': os.path.join(WORK, 'pcc_fp', 'epw_si_hot_link'),
            'wannier8': os.path.join(WORK, 'pcc_fp', 'epw_si12')}
EMAX = 0.40                           # top of the tabulated energy range, eV
EGRID = np.linspace(0.0, EMAX, 401)[1:]
EKANE, EPOLY, EFLOOR, EC = 0.15, 0.40, 0.02, 0.40
KNOTS = (0.0, 0.04, 0.08, 0.12, 0.16, 0.20, 0.25, 0.30, 0.40)


# ---------------------------------------------------------------------------------------------------------- band sources
class DFTBox:
    """Unfolded lowest conduction band of the +x valley from the nc_dft.py eigenvalues; k in 1/A, E in eV from the CBM."""

    def __init__(self, wd=SRC_DIRS['dft']):
        from scipy.interpolate import RegularGridInterpolator
        root = ET.parse(os.path.join(wd, 'si.save', 'data-file-schema.xml')).getroot()
        ks, es = [], []
        for kse in root.iter('ks_energies'):
            ks.append([float(x) for x in kse.find('k_point').text.split()])
            es.append([float(x) * HA_EV for x in kse.find('eigenvalues').text.split()])
        ks, es = np.array(ks), np.array(es)
        dk = 0.0125
        KX = np.round(np.arange(0.50, 1.0 + 1e-9, dk), 6)
        KT = np.round(np.arange(0.0, 0.20 + 1e-9, dk), 6)
        idx = {tuple(np.round(k, 5)): i for i, k in enumerate(ks)}
        E = np.empty((2, len(KX), len(KT), len(KT)))
        for ix, x in enumerate(KX):
            for iy, y in enumerate(KT):
                for iz, z in enumerate(KT):
                    E[:, ix, iy, iz] = es[idx[(round(x, 5), round(min(y, z), 5), round(max(y, z), 5))], 4:6]
        # mirror to negative k_y, k_z (so the spline sees an even function) and unfold through X (k_x = 1)
        Et = np.concatenate([E[:, :, :0:-1], E], axis=2)
        Et = np.concatenate([Et[:, :, :, :0:-1], Et], axis=3)
        KTf = np.concatenate([-KT[:0:-1], KT])
        Eu = np.concatenate([Et[0], Et[1][-2::-1]], axis=0)                 # k_x in [0.5, 1] then [1 + dk, 1.5]
        KXu = np.concatenate([KX, 2.0 - KX[-2::-1]])
        self.gap_at_X_meV = float(1e3 * np.max(np.abs(E[0, -1] - E[1, -1])))   # sticking on the X face (should be ~0)
        self.f = RegularGridInterpolator((KXu * TPA, KTf * TPA, KTf * TPA), Eu, method='cubic', bounds_error=False,
                                         fill_value=None)
        # minimum on the Delta line
        x = np.linspace(0.80, 0.90, 2001) * TPA
        e = self.f(np.stack([x, 0 * x, 0 * x], -1))
        self.kmin = np.array([x[np.argmin(e)], 0.0, 0.0])
        self.ecbm = float(e.min())
        self.kmax_ok = dict(l_plus=(1.5 * TPA - self.kmin[0]), l_minus=(self.kmin[0] - 0.5 * TPA), t=0.2 * TPA)

    def E(self, k):
        """Energy from the CBM; +inf outside the computed box (those states are never counted)."""
        k = np.atleast_2d(k)
        kc = k / TPA
        inside = (kc[:, 0] >= 0.5) & (kc[:, 0] <= 1.5) & (np.abs(kc[:, 1]) <= 0.2) & (np.abs(kc[:, 2]) <= 0.2)
        out = np.full(len(k), np.inf)
        out[inside] = self.f(k[inside]) - self.ecbm
        return out


class WannierValley:
    """Unfolded lowest conduction band of the +x valley from an EPW/Wannier model (AugerModel, read only)."""

    def __init__(self, wd):
        sys.path.insert(0, os.path.join(TOP, 'auger'))
        from phonon_auger import AugerModel, NV
        self.NV = NV
        self.AM = AugerModel(wd, 1.17, build=False)
        self.X = self.AM.tpa
        self.kmin = np.array([self.AM.kmin[0], 0.0, 0.0])
        x = self.kmin[0] + np.linspace(-0.02, 0.02, 401)
        e = self.AM.E(np.stack([x, 0 * x, 0 * x], -1))[:, NV]
        self.kmin[0] = x[np.argmin(e)]
        self.ecbm = float(self.AM.E(self.kmin[None])[0, NV])
        self.kmax_ok = dict(l_plus=self.X, l_minus=self.kmin[0], t=self.X)

    def E(self, k):
        k = np.atleast_2d(k).copy()
        out = np.empty(len(k))
        beyond = k[:, 0] > self.X
        if (~beyond).any():
            out[~beyond] = self.AM.E(k[~beyond])[:, self.NV]
        if beyond.any():
            km = k[beyond]; km[:, 0] = 2 * self.X - km[:, 0]
            out[beyond] = self.AM.E(km)[:, self.NV + 1]
        return out - self.ecbm


def load_source(name):
    if name == 'dft':
        return DFTBox()
    return WannierValley(SRC_DIRS[name])


# ---------------------------------------------------------------------------------------------------------- masses, rays
def band_masses(src, h=(0.004, 0.008, 0.012, 0.016)):
    """Band-bottom masses from E = c_l dk_l^2 (symmetric average of +-) and E = c_t dk_t^2, a + b dk^2 fit (offset free) at
    small dk (1/A). Returns (ml, mt, offsets_meV)."""
    h = np.asarray(h)
    def fit(ax):
        e = 0.5 * (src.E(src.kmin[None] + h[:, None] * ax) + src.E(src.kmin[None] - h[:, None] * ax))
        b, a = np.polyfit(h ** 2, e, 1)
        return HB2M0 / (2 * b), 1e3 * a
    ml, al = fit(np.array([1.0, 0, 0])); mt, at = fit(np.array([0, 1.0, 0]))
    return ml, mt, (al, at)


def ray_table(src, ml, mt, nth=64, nph=8, nr=2000, rfac=2.4):
    """N_v(E) per spin (1/A^3) on EGRID by counting, ray by ray, the volume where E(k) < E: rays from the minimum in HV
    coordinates (own masses), Gauss-Legendre in cos(theta) on (-1, 1) and azimuth on (0, pi/4), r~ from 0 to rfac x the
    parabolic radius at EMAX (midpoint rule, nr points). Exact for any band shape (no star-shape assumption): near the X face
    the lowest band is the lower branch of the anticrossing with the mirror valley (a gap opens off the X-W lines), so E is not
    monotonic along every ray there. Returns (Nv, info)."""
    md = (ml * mt * mt) ** (1 / 3)
    c = HB2M0 / (2 * md)
    ct, wt = np.polynomial.legendre.leggauss(nth)                         # cos(theta), theta from +x (toward X)
    p, wp = np.polynomial.legendre.leggauss(nph); ph = np.pi / 8 * (p + 1); wp = np.pi / 8 * wp
    C, P = np.meshgrid(ct, ph, indexing='ij'); W = np.outer(wt, wp).ravel(); W = W / W.sum()
    S = np.sqrt(1 - C ** 2)
    om = np.stack([C, S * np.cos(P), S * np.sin(P)], -1).reshape(-1, 3)   # scaled-frame directions (l, t1, t2)
    rmax = rfac * np.sqrt(EMAX / c)
    dr = rmax / nr
    r = (np.arange(nr) + 0.5) * dr
    scale = np.sqrt(np.array([ml, mt, mt]) / md)                          # real k = k~ * sqrt(m_i/m_d)
    kk = src.kmin[None, None, :] + r[None, :, None] * om[:, None, :] * scale[None, None, :]
    E = src.E(kk.reshape(-1, 3)).reshape(len(om), nr)
    wgt = (4 * np.pi * W[:, None] * r[None, :] ** 2 * dr) / (2 * np.pi) ** 3
    order = np.argsort(E.ravel())
    cum = np.cumsum(wgt.ravel()[order])
    Nv = np.interp(EGRID, E.ravel()[order], cum)
    nonmono = int(np.sum([np.any((np.diff(e) < 0) & (e[1:] < EMAX)) for e in E]))
    last = np.array([e[np.isfinite(e)][-1] for e in E])                  # last computed point of each ray
    info = dict(n_dir=len(om), nr=nr, rmax_invA=float(rmax), min_E_at_ray_end=float(last.min()),
                rays_nonmonotonic_below_EMAX=nonmono, covers_EMAX=bool(last.min() > EMAX))
    return Nv, info


def shape(src_name):
    t0 = time.time()
    src = load_source(src_name)
    ml, mt, off = band_masses(src)
    md = (ml * mt * mt) ** (1 / 3); c = HB2M0 / (2 * md)
    Nv, info = ray_table(src, ml, mt)                                      # per spin, 1/A^3
    keq = (6 * np.pi ** 2 * Nv) ** (1 / 3)
    s = c * keq ** 2 / EGRID
    # directional Kane alphas (0-150 meV): l+ (toward X), l- (toward Gamma), t
    dirs = {}
    for lab, u in (('l_plus', np.array([1.0, 0, 0])), ('l_minus', np.array([-1.0, 0, 0])), ('t', np.array([0, 1.0, 0])),
                   ('t_diag', np.array([0, 1.0, 1.0]) / np.sqrt(2))):
        m_dir = ml if lab.startswith('l') else mt
        rr = np.linspace(0, 0.5, 3000)
        e = src.E(src.kmin[None] + rr[:, None] * u[None])
        fin = np.isfinite(e); rr, e = rr[fin], e[fin]
        top = len(e) if np.all(np.diff(e) > 0) else int(np.argmax(np.diff(e) <= 0)) + 1
        Eg = EGRID[EGRID <= EKANE]
        kd = np.interp(Eg, e[:top], rr[:top])
        sd = (HB2M0 / (2 * m_dir)) * kd ** 2 / Eg
        a = float(np.sum((sd - 1) * Eg) / np.sum(Eg ** 2))
        dirs[lab] = dict(alpha_kane=a, s_at=dict(zip(['%.0f' % (1e3 * x) for x in (0.025, 0.05, 0.1, 0.15)],
                                                     [float(np.interp(x, Eg, sd)) for x in (0.025, 0.05, 0.1, 0.15)])),
                         max_rel_err_kane_in_s=float(np.max(np.abs(1 + a * Eg - sd) / sd)))
    fits = fit_shape(EGRID, s)
    out = dict(source=src_name, path=SRC_DIRS[src_name], ml=ml, mt=mt, md=md, fit_offsets_meV=off, kmin_invA=src.kmin.tolist(),
               kmin_over_X=float(src.kmin[0] / TPA), E=EGRID.tolist(), s=s.tolist(), Nv_per_spin_invA3=Nv.tolist(),
               rays=info, directional=dirs, fits=fits, runtime_s=time.time() - t0)
    if src_name == 'dft':
        out['gap_at_X_face_meV'] = src.gap_at_X_meV
        out['E_X_minus_CBM_meV'] = float(1e3 * src.E(np.array([[TPA, 0, 0]]))[0])
        out['Nc_check'] = nc_check(EGRID, Nv)
    else:
        out['E_X_minus_CBM_meV'] = float(1e3 * src.E(np.array([[src.X, 0, 0]]))[0])
    return out


def fit_shape(E, s):
    """Fits of s(E) = s0 (1 + a1 E + a2 E^2 + a3 E^3) by least squares in s on EFLOOR <= E <= Efit. s0 is free: below ~20
    meV the spline of the band box (grid 0.0145 1/A) cannot resolve the curvature to better than ~1-2 %, so the band-bottom
    mass is taken from bgn_rpa (ML, MT) and only the RELATIVE shape s/s0 is used. 'kane': a2 = a3 = 0 on 20-150 meV
    (alpha = a1); 'kane_s0fixed': s0 = 1, 0-150 meV (the textbook way); 'poly': cubic in E on 20-400 meV (P = E s/s0 is then
    a quartic, continued linearly -- i.e. parabolic with the local mass -- above EC = 0.40 eV). Errors are in the number of
    states N ~ (E s)^(3/2), relative to the shape s/s0."""
    out = {}
    def lsq(emin, emax, deg, s0_free=True):
        m = (E >= emin) & (E <= emax)
        cols = [E[m] ** j for j in range(0 if s0_free else 1, deg + 1)]
        c = np.linalg.lstsq(np.stack(cols, -1), s[m] - (0 if s0_free else 1), rcond=None)[0]
        if not s0_free:
            c = np.concatenate([[1.0], c])
        return float(c[0]), (c[1:] / c[0]).tolist()
    for name, (emin, emax, deg, fr) in dict(kane=(EFLOOR, EKANE, 1, True), kane_s0fixed=(0.0, EKANE, 1, False),
                                            poly=(EFLOOR, EPOLY, 3, True)).items():
        s0, a = lsq(emin, emax, deg, fr)
        a = (a + [0.0, 0.0, 0.0])[:3]
        sm = 1 + a[0] * E + a[1] * E ** 2 + a[2] * E ** 3
        rel = 1.5 * (sm - s / s0) / (s / s0)
        sel = lambda x: np.abs(rel[(E >= EFLOOR) & (E <= x)])
        out[name] = dict(s0=s0, a=a, alpha=a[0], Efit=[emin, emax],
                         max_rel_err_N={f'{int(round(1e3 * x))}meV': float(np.max(sel(x))) for x in (0.05, 0.1, 0.15, 0.2, 0.3, 0.4)})
        Ed = np.linspace(0, EC, 2001)
        dP = 1 + 2 * a[0] * Ed + 3 * a[1] * Ed ** 2 + 4 * a[2] * Ed ** 3
        out[name]['P_monotonic_convex_to_EC'] = bool(np.all(dP > 0) and np.all(np.diff(dP) >= -1e-12))
    # 'table': the computed shape itself at knots, normalized by s_ref = intercept of a straight line through s on 20-60
    # meV (the lowest energies the band box resolves); s_rel(0) = 1. bgn_nonpar.py builds a monotone piecewise-cubic P(E).
    m = (E >= EFLOOR) & (E <= 0.06)
    sl, sref = np.polyfit(E[m], s[m], 1)
    sk = [1.0] + [float(np.interp(x, E, s) / sref) for x in KNOTS[1:]]
    Pk = np.array(KNOTS) * np.array(sk)
    out['table'] = dict(s0=float(sref), slope_20_60meV=float(sl / sref), knots=list(KNOTS), s_rel=sk, Ec=KNOTS[-1],
                        P_monotonic=bool(np.all(np.diff(Pk) > 0)))
    return out


def nc_check(E, Nv):
    """N_c(T) (cm^-3) from the ray DOS vs results/nc_dft.json (brute-force box integral)."""
    ref = json.load(open(os.path.join(RES, 'nc_dft.json')))
    acm3 = 1e-24
    out = {}
    Ef = np.concatenate([[0.0], E]); Nf = np.concatenate([[0.0], Nv])
    for T, r in ref['T'].items():
        kT = KB * float(T)
        # 12 int N(E) e^{-E/kT}/kT dE (integration by parts), plus the tail beyond EMAX (negligible)
        val = 12 * np.trapezoid(Nf * np.exp(-Ef / kT), Ef) / kT / acm3
        out[T] = dict(Nc_rays=float(val), Nc_box=r['Nc'], rel=float(val / r['Nc'] - 1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--src', default='dft,wannier18,wannier8')
    a = ap.parse_args()
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    res['doc'] = __doc__
    for name in a.src.split(','):
        r = shape(name)
        res[name] = r
        print(name, 'ml %.4f mt %.4f  fits %s  dirs %s  %.0fs' % (
            r['ml'], r['mt'], {k: (round(v['s0'], 4), np.round(v.get('a', v.get('s_rel')), 3).tolist()) for k, v in r['fits'].items()},
            {k: round(v['alpha_kane'], 3) for k, v in r['directional'].items()}, r['runtime_s']), flush=True)
        json.dump(res, open(OUT, 'w'), indent=1)
    print(json.dumps({k: v.get('fits') for k, v in res.items() if isinstance(v, dict)}, indent=1, default=float))


if __name__ == '__main__':
    main()
