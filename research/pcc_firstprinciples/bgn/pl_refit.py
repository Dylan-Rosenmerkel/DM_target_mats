"""Can Wagner's photoluminescence (PL) analysis protocol flatten the apparent band-gap narrowing (BGN) slope of n+ Si at 300 K?

Wagner, Phys. Rev. B 32, 1323 (1985) fits the PL line of degenerate n-Si with a NON-interacting parabolic conduction band
(m_de = 1.062 m0), Boltzmann holes, phonon replicas and a Gaussian broadening exp(-((hv' - hv)/E_S)^2):
  20 K : E_G2, E_F, E_S and the scale are free;
  300 K: E_F is FIXED from the donor density N by parabolic Fermi-Dirac statistics (N_c = 3.1e19 cm^-3); E_G2, E_S, scale free;
         for N < 3e19 the fit failed and E_G2 was read from the 10 %-of-peak point of the low-energy side.
Our RPA calculation (results/bgn_rpa_20K.json) gives nearly the same BGN slope at 20 and 300 K; Wagner's PL gives 60 vs 36
meV/decade. Hypothesis: exchange widens the occupied conduction band (band bottom pushed down more than the Fermi surface,
D = SX(k_F) - SX(0) > 0). With E_F free (20 K) the fit follows the true band bottom; with E_F pinned to the free-electron value
(300 K) the fit has to move E_G2 up to put the Fermi edge in the right place, biasing E_G2 upward by up to D, which grows with N.

This script builds the test end to end, with no parameter tuned to the PL data:
 1. Electron quasiparticle band of the degenerate 6-valley gas in static COHSEX. The Coulomb hole is k-independent; the
    screened exchange SX(k) = -int d^3q/(2pi)^3 f(k+q) W(q) gives the dispersion. Herring-Vogt scaled coordinates (one valley,
    isotropic DOS mass m_d = (ml mt^2)^(1/3)), intra-valley exchange, both spins, Fermi-Dirac at T. The interaction is
    W(q) = 4 pi e^2/(eps_b q^2 eps_e(q)), eps_b = 11.7, eps_e = 1 - v chi_e with chi_e the static finite-T Lindhard function
    of all six valleys at the real wavevector q (each valley at its own scaled q~). In the scaled frame of one valley, W is
    averaged over the direction of q~ (the 'isotropic-average' approximation, as in bgn_rpa.exchange_total), so SX depends on
    |k~| only:  SX(k) = -(e^2 g/(pi k)) int dk' k' f(k') [G(k + k') - G(|k - k'|)],  G(q) = int_0^q R(q')/q' dq',
    R(q~) = <(q~^2/q^2)/eps_e(q)>_dir / g,  g = <q~^2/q^2>_dir (= bgn_rpa.g_aniso; R = 1 without screening).
    D(n, T) = mu_QP(n) - mu_free(n): the chemical potential measured from the quasiparticle band bottom minus that of the free
    band at the same density. At T = 0 this is exactly SX(k_F) - SX(0); at T > 0 it is the 'thermal Fermi wavevector' value
    (to first order the -df/dE-weighted average of SX(k) - SX(0) over the Fermi surface). SX(k_mu) - SX(0), k_mu = sqrt(mu_free
    / c), is also listed.
 2. 'True' spectra. Electrons fill eps(k) = c k^2 + SX(k) - SX(0) above the true band bottom with mu_QP fixed by n;
    holes Boltzmann at the lattice temperature (DOS sqrt(E); the 0.577 m0 mass cancels in the shape); constant matrix elements:
    P(x) = int dE A_e(E) A_h(x - E), x = hv - Egap_true + Omega. Replicas NP, TA (18.7), TO (58.0), TO+O_Gamma (58.0+64.5
    meV) with low-T strengths 0.3 : 0.1 : 1 : 0.1; each emission carries (n_B + 1), each absorption n_B (anti-Stokes TA, TO and
    the mixed/absorbing TO+O_Gamma combinations), n_B at the lattice T. Gaussian broadening exp(-(dE/E_S)^2) of the total.
    Egap_true = Eg0 - dEg_edge, dEg_edge = dEg + D (dEg from bgn_rpa = narrowing at the chemical potential).
    E_S(20 K) = 15 % of the electron Fermi energy (mu_QP); E_S(300 K) = 10, 20, 30 meV (systematic).
 3. Each true spectrum is refitted with Wagner's protocol and model (parabolic band, same replicas, same broadening form);
    dEg_app = Eg0 - E_G2. Fit window: points with I > 1 % of the peak (5 % as a variant), 1 meV spacing, equal weights.
    10 % method (300 K, N < 3e19): first point below the peak, scanning down in energy, where the TOTAL spectrum falls to 10 %
    of its maximum; E_G2 = hv_10 + 58.0 meV (the TO phonon, since the TO replica dominates). A TO-replica-only variant and the
    full fit at those densities are also reported.
 4. Slopes: straight line in log10 N (calc/bgn_vs_pl.py definition) over Wagner's 300 K densities in [1e19, 1.6e20]
    (1.51e19 [10 % method], 5.0e19, 8.0e19, 1.52e20), and over a dense grid.
Eg0 cancels: 1.17 eV (20 K) and 1.11 eV (300 K), Wagner's references. Wagner's 1.11 eV at 300 K is ~14 meV below the modern
1.124 eV: a uniform shift of his 300 K narrowing values, slopes unchanged.

Checks (results 'checks'): unscreened HF at T -> 0 against -e^2 g k_F/pi and the full HF F(k/k_F) curve; Thomas-Fermi limit
of eps_e; refit closure (true model = fit model, D = 0) at 20 and 300 K within 1 meV.

Units: eV, Angstrom. -> results/pl_refit.json, figures/pl_refit.png. Research only.
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares, brentq
from scipy.signal import fftconvolve
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import bgn_rpa as B  # noqa: E402

KB, E2, CE, MD, ML, MT, NV = B.KB, B.E2, B.CE, B.MD, B.ML, B.MT, B.NV
AA, BB = ML / MD, MT / MD                       # q^2 = AA q~_l^2 + BB q~_t^2
H = 2e-4                                        # energy grid step (eV)
XG = np.arange(-0.32, 0.80, H)                  # x = hv - (band-edge gap) grid for spectra
PH = dict(TA=0.0187, TO=0.0580, OG=0.0645)
EG0 = {20: 1.17, 300: 1.11}
WAGNER_NC = 3.1e19                              # cm^-3 at 300 K (Wagner's number); m_de = 1.062 m0
LO, HI = 1e19, 1.6e20


# ================================================================================================ 1. quasiparticle band
def dirs(nt=16, nph=16):
    om, w = B.direction_grid(nt, nph)
    ux, uy, uz = om.T
    s2 = BB * (ux ** 2 + uy ** 2) + AA * uz ** 2                       # q^2 / q~^2 in the valley-z frame
    sx = np.sqrt((BB / AA) * ux ** 2 + uy ** 2 + (AA / BB) * uz ** 2)  # q~(valley x)/q~
    sy = np.sqrt(ux ** 2 + (BB / AA) * uy ** 2 + (AA / BB) * uz ** 2)
    return w, s2, sx, sy


class QPBand:
    """Quasiparticle conduction band of one valley (scaled coordinates) at density n (cm^-3, all valleys) and T."""

    def __init__(self, n_cm3, T, screened=True, nk=4000, nks=700, eta=None):
        self.n, self.T, self.kT = n_cm3, T, KB * T
        self.nv = n_cm3 * 1e-24 / NV
        self.eta = B.eta_of_density(self.nv, T) if eta is None else eta
        self.mu_free = self.eta * self.kT
        val = B.Valley(self.eta, T, nk=nk)
        self.val = val
        k, f = val.k, val.f
        K = k[-1]
        w, s2, sx, sy = dirs()
        self.g = float(np.sum(w / s2))
        qg = np.exp(np.linspace(np.log(1e-6), np.log(3.0 * K), 1500))
        if screened:
            qt = np.exp(np.linspace(np.log(1e-7), np.log(3.0 * K * 2.4), 700))
            chit = val.chi_static(qt)                                    # per valley, both spins (<0), 1/(eV A^3)
            lch = lambda q: np.interp(np.log(q), np.log(qt), chit)
            Q = qg[:, None]
            chi_tot = 2 * (lch(Q * np.ones_like(sx)) + lch(Q * sx) + lch(Q * sy))     # (nq, ndir), all 6 valleys
            R = np.sum(w * Q ** 2 / (Q ** 2 * s2 - 4 * np.pi * E2 * chi_tot), axis=1) / self.g
            self.chi0 = float(6 * chit[0])
        else:
            R = np.ones_like(qg)
            self.chi0 = 0.0
        self.qg, self.R = qg, R
        Gc = np.concatenate([[0.0], np.cumsum(0.5 * (R[1:] + R[:-1]) * np.diff(np.log(qg)))])
        Gf = lambda q: np.interp(q, qg, Gc, left=0.0)
        # SX(k) on (mid)points that avoid k' nodes; k = 0 analytic
        ks = (np.arange(nks) + 0.5) * (K / nks)
        kp, fp = k[None, :], f[None, :]
        Kk = ks[:, None]
        integ = kp * fp * (Gf(Kk + kp) - Gf(np.abs(Kk - kp)))
        sx_k = -(E2 * self.g / (np.pi * ks)) * np.trapezoid(integ, k, axis=1)
        sx0 = -(2 * E2 * self.g / np.pi) * np.trapezoid(f * np.interp(k, qg, R, left=R[0]), k)
        self.k = np.concatenate([[0.0], ks])
        self.sx = np.concatenate([[sx0], sx_k])
        self.sx0 = float(sx0)
        self.dsx = self.sx - self.sx0                                  # SX(k) - SX(0) >= 0
        self.eps = CE * self.k ** 2 + self.dsx                          # QP dispersion from the true band bottom
        # chemical potential in the QP band at the same density
        kf = np.linspace(0, K, 6000)
        ef = np.interp(kf, self.k, self.eps)
        dens = lambda mu: np.trapezoid(kf ** 2 * expit((mu - ef) / self.kT), kf) / np.pi ** 2
        # density of the free band on the same grid (removes grid error from the comparison)
        nfree = np.trapezoid(kf ** 2 * expit((self.mu_free - CE * kf ** 2) / self.kT), kf) / np.pi ** 2
        self.mu_qp = brentq(lambda m: dens(m) - nfree, self.mu_free - 0.2, self.mu_free + 0.3, xtol=1e-9)
        self.D = self.mu_qp - self.mu_free
        kmu = np.sqrt(max(self.mu_free, 0) / CE)
        self.k_mu = kmu
        self.D_kmu = float(np.interp(kmu, self.k, self.dsx)) if self.mu_free > 0 else float('nan')

    def Ae(self, E, zero_sx=False):
        """Occupied electron DOS f(E) dN/dE on the uniform grid E (from the band bottom), arbitrary normalisation."""
        if zero_sx:
            k3 = np.sqrt(np.maximum(E, 0) / CE) ** 3; mu = self.mu_free
        else:
            k3 = np.interp(E, self.eps, self.k) ** 3; mu = self.mu_qp
        dos = np.gradient(k3 / 3, E)
        return np.maximum(dos, 0) * expit((mu - E) / self.kT)


# ================================================================================================ 2. line shape
def bose(e, T):
    return 1 / np.expm1(e / (KB * T))


def replicas(T, r=(0.3, 0.1, 1.0, 0.1)):
    """[(Omega_net, weight)]: hv = Egap + E_e + E_h - Omega_net."""
    wNP, wTA, wTO, wTOG = r
    nTA, nTO, nOG = bose(PH['TA'], T), bose(PH['TO'], T), bose(PH['OG'], T)
    out = [(0.0, wNP), (PH['TA'], wTA * (nTA + 1)), (PH['TO'], wTO * (nTO + 1)),
           (PH['TO'] + PH['OG'], wTOG * (nTO + 1) * (nOG + 1))]
    if T > 50:
        out += [(-PH['TA'], wTA * nTA), (-PH['TO'], wTO * nTO), (-PH['TO'] - PH['OG'], wTOG * nTO * nOG),
                (PH['TO'] - PH['OG'], wTOG * (nTO + 1) * nOG), (PH['OG'] - PH['TO'], wTOG * nTO * (nOG + 1))]
    return [(o, w) for o, w in out if w > 0]


_GK = {}


def gauss_kernel(ES):
    key = round(ES / H * 20)
    if key not in _GK:
        y = np.arange(-int(4 * ES / H) - 1, int(4 * ES / H) + 2) * H
        g = np.exp(-(y / ES) ** 2); _GK.clear() if len(_GK) > 400 else None
        _GK[key] = g / g.sum()
    return _GK[key]


def spectrum(Ae, T, reps, ES):
    """Total broadened spectrum on XG (x = hv - band-edge gap). Ae on the grid E = arange(len(Ae)) * H."""
    kT = KB * T
    Eh = np.arange(0, 40 * kT + 2 * H, H)
    Ah = np.sqrt(Eh) * np.exp(-Eh / kT)
    P = fftconvolve(Ae, Ah) * H
    xP = np.arange(len(P)) * H
    I = np.zeros_like(XG)
    for om, w in reps:
        I += w * np.interp(XG + om, xP, P, left=0.0, right=0.0)
    if ES > 0:
        g = gauss_kernel(ES)
        I = fftconvolve(I, g, mode='same')
    return I


def egrid(mu, T, extra=0.0):
    return np.arange(0, max(mu, 0) + 40 * KB * T + extra + 2 * H, H)


def parabolic_Ae(EF, T, E):
    return np.sqrt(E) * expit((EF - E) / (KB * T))


# ================================================================================================ 3. Wagner refit
def F12(eta):
    x = np.linspace(0, max(eta, 0) + 60, 6000)
    return 2 / np.sqrt(np.pi) * np.trapezoid(np.sqrt(x) * expit(eta - x), x)


def eta_wagner(N, T=300.0, Nc=WAGNER_NC):
    return brentq(lambda e: Nc * F12(e) - N, -30, 200)


def fit_wagner(xd, yd, T, reps, EF_fixed=None, start=None):
    """Least-squares fit of Wagner's parabolic model to (xd, yd). Returns dict(dG, EF, ES, rms). The scale is solved
    linearly at every step; multi-start in (dG, E_S)."""
    s0 = start or {}

    def model(p):
        if EF_fixed is None:
            dG, EF, ES = p
        else:
            dG, ES = p; EF = EF_fixed
        E = egrid(EF, T)
        I = spectrum(parabolic_Ae(EF, T, E), T, reps, ES)
        return np.interp(xd - dG, XG, I, left=0.0, right=0.0)

    def res(p):
        m = model(p)
        s = np.dot(m, yd) / max(np.dot(m, m), 1e-300)
        return s * m - yd

    best = None
    EF0 = s0.get('EF', 0.05); ES0 = s0.get('ES', 0.01)
    for dg in (-0.015, 0.0, 0.015):
        for es in (0.5 * ES0, ES0, 2 * ES0):
            if EF_fixed is None:
                p0, lb, ub = [dg, EF0, es], [-0.2, 1e-3, 3e-4], [0.2, 0.4, 0.09]
            else:
                p0, lb, ub = [dg, es], [-0.2, 3e-4], [0.2, 0.09]
            p0 = np.clip(p0, np.array(lb) + 1e-6, np.array(ub) - 1e-6)
            r = least_squares(res, p0, bounds=(lb, ub), x_scale=[0.005] * len(p0), diff_step=1e-3, xtol=1e-10, ftol=1e-12)
            if best is None or r.cost < best.cost:
                best = r
    p = best.x
    out = dict(dG=float(p[0]), ES=float(p[-1]), EF=float(p[1] if EF_fixed is None else EF_fixed),
               rms=float(np.sqrt(np.mean(best.fun ** 2))))
    return out


def ten_percent(I, frac=0.1):
    """x of the first crossing of frac*max below the peak (scanning down in energy)."""
    i = int(np.argmax(I)); lev = frac * I[i]
    j = i
    while j > 0 and I[j] > lev:
        j -= 1
    return float(XG[j] + (lev - I[j]) / (I[j + 1] - I[j]) * H)


def data_window(I, thr):
    sel = np.arange(0, len(XG), int(round(1e-3 / H)))
    sel = sel[I[sel] >= thr * I.max()]
    return XG[sel], I[sel] / I.max()


# ================================================================================================ inputs
def load_ours():
    d = json.load(open(os.path.join(TOP, 'results', 'bgn_rpa_20K.json')))
    ours = {}
    for T, recs in d['T'].items():
        recs = sorted({r['N']: r for r in recs}.values(), key=lambda r: r['N'])
        recs = [r for i, r in enumerate(recs) if i == 0 or r['n_cm3'] > 1.001 * recs[i - 1]['n_cm3']]
        ours[int(T)] = (np.array([r['N'] for r in recs]), 1e3 * np.array([r['dEg'] for r in recs]),
                        np.array([r['n_cm3'] for r in recs]))
    return ours


OURS = load_ours()


def ours_dEg(T, N):
    Ns, y, _ = OURS[T]; return np.interp(np.log10(N), np.log10(Ns), y)


def ours_n(T, N):
    Ns, _, n = OURS[T]; return 10 ** np.interp(np.log10(N), np.log10(Ns), np.log10(n))


def slope(N, y):
    return float(np.polyfit(np.log10(N) - 19.5, y, 1)[0])


# ================================================================================================ one density
def analyse(N, T, ES_list, rep_list, thr_list=(0.01, 0.05), es_frac_list=(0.15,), qb=None):
    """True spectra + Wagner refits at donor density N and lattice T. Returns a record (energies in meV)."""
    n = ours_n(T, N)
    qb = qb or QPBand(n, T)
    dEg = float(ours_dEg(T, N)); D = 1e3 * qb.D
    rec = dict(N=N, n_cm3=float(n), T=T, eta_free=qb.eta, mu_free=1e3 * qb.mu_free, mu_qp=1e3 * qb.mu_qp, D=D,
               D_kmu=1e3 * qb.D_kmu, SX0=1e3 * qb.sx0, dEg=dEg, dEg_edge=dEg + D, fits=[])
    E = egrid(qb.mu_qp, T)
    Ae_true = qb.Ae(E)
    Ae_nosx = qb.Ae(E, zero_sx=True)
    EFw = eta_wagner(N) * KB * T if T == 300 else None
    rec['EF_wagner'] = 1e3 * EFw if EFw is not None else None
    if T == 20:
        ES_list = [f * qb.mu_qp for f in es_frac_list]
    for ri, r in enumerate(rep_list):
        reps = replicas(T, r)
        for ES in ES_list:
            for zero in (False, True):
                if zero and (ri > 0 or ES != ES_list[len(ES_list) // 2]):
                    continue
                I = spectrum(Ae_nosx if zero else Ae_true, T, reps, ES)
                mu_t = qb.mu_free if zero else qb.mu_qp
                for thr in thr_list:
                    if thr != thr_list[0] and (ri > 0 or zero):
                        continue
                    xd, yd = data_window(I, thr)
                    base = dict(rep=list(r), ES_true=1e3 * ES, D_zeroed=zero, thr=thr)
                    if T == 20:
                        ft = fit_wagner(xd, yd, T, reps, start=dict(EF=mu_t, ES=ES))
                        prot = 'fit_EF_free'
                    else:
                        ft = fit_wagner(xd, yd, T, reps, EF_fixed=EFw, start=dict(ES=ES))
                        prot = 'fit_EF_fixed'
                        if zero:     # D = 0 and E_F fixed to the TRUE free-electron mu: isolates the pipeline (closure)
                            fc = fit_wagner(xd, yd, T, reps, EF_fixed=qb.mu_free, start=dict(ES=ES))
                            rec['fits'].append(dict(base, protocol='fit_EF_fixed_true_mu', dG=1e3 * fc['dG'],
                                                    EF=1e3 * fc['EF'], ES=1e3 * fc['ES'], rms=fc['rms'],
                                                    dEg_app=(dEg if zero else dEg + D) - 1e3 * fc['dG']))
                    edge = dEg if zero else dEg + D          # true narrowing of the band edge used to place the spectrum
                    rec['fits'].append(dict(base, protocol=prot, dG=1e3 * ft['dG'], EF=1e3 * ft['EF'], ES=1e3 * ft['ES'],
                                            rms=ft['rms'], dEg_app=edge - 1e3 * ft['dG']))
                    if T == 300 and thr == thr_list[0]:
                        x10 = ten_percent(I)
                        Ito = spectrum(Ae_nosx if zero else Ae_true, T, [(o, w) for o, w in reps if abs(o - PH['TO']) < 1e-9], ES)
                        x10to = ten_percent(Ito)
                        for nm, xx in (('ten_pct_total', x10), ('ten_pct_TO_only', x10to)):
                            dG = 1e3 * (xx + PH['TO'])
                            rec['fits'].append(dict(base, protocol=nm, dG=dG, dEg_app=edge - dG))
    return rec


# ================================================================================================ checks
def checks():
    out = {}
    # (a) unscreened HF at T -> 0: SX(0) - SX(kF) = -e^2 g kF/pi; full F(x) = 1/2 + (1 - x^2)/(4x) ln|(1+x)/(1-x)|
    n = 5e19
    qb = QPBand(n, 2.0, screened=False)
    kF = (3 * np.pi ** 2 * qb.nv) ** (1 / 3)
    num = float(np.interp(kF, qb.k, qb.sx) - qb.sx0)
    ana = E2 * qb.g * kF / np.pi
    x = np.array([0.1, 0.25, 0.5, 0.75, 0.9, 0.97, 1.03, 1.06])                # grid ends at ~1.09 kF
    Fx = 0.5 + (1 - x ** 2) / (4 * x) * np.log(np.abs((1 + x) / (1 - x)))
    sx_ana = -2 * E2 * qb.g * kF / np.pi * Fx
    sx_num = np.interp(x * kF, qb.k, qb.sx)
    out['HF_T0'] = dict(n_cm3=n, T=2.0, kF_invA=float(kF), g=qb.g, g_bgn_rpa=B.g_aniso(),
                        SXkF_minus_SX0_num_meV=1e3 * num, e2_g_kF_over_pi_meV=1e3 * ana, rel_err=num / ana - 1,
                        SX0_num_meV=1e3 * qb.sx0, SX0_ana_meV=-2e3 * E2 * qb.g * kF / np.pi,
                        F_curve_max_abs_err_meV=float(1e3 * np.max(np.abs(sx_num - sx_ana))),
                        D_eff_meV=1e3 * qb.D, note='D_eff = mu_QP - mu_free should equal SX(kF) - SX(0) at T -> 0')
    # (b) Thomas-Fermi limit of the static Lindhard: chi_tot(q -> 0) = -dn/dmu
    qb2 = QPBand(n, 300.0)
    d = 1e-3
    dndmu = NV * (B.Valley(qb2.eta + d, 300.0, nk=4000).n - B.Valley(qb2.eta - d, 300.0, nk=4000).n) / (2 * d * KB * 300.0)
    out['TF_limit'] = dict(chi_tot_q0=qb2.chi0, minus_dn_dmu=-float(dndmu), rel_err=float(qb2.chi0 / -dndmu - 1),
                           R_small_q=float(qb2.R[200]), q_small=float(qb2.qg[200]),
                           R_large_q=float(np.interp(1.0, qb2.qg, qb2.R)))
    # (c) refit closure: spectrum from Wagner's own model, refitted (must return the gap within ~1 meV)
    cl = []
    for T, EF, ES in ((20, 0.060, 0.009), (20, 0.110, 0.016), (300, 0.030, 0.020), (300, 0.070, 0.030)):
        reps = replicas(T)
        I = spectrum(parabolic_Ae(EF, T, egrid(EF, T)), T, reps, ES)
        xd, yd = data_window(I, 0.01)
        xd2 = xd + 0.0123                                        # place the band edge at +12.3 meV
        ft = fit_wagner(xd2, yd, T, reps, EF_fixed=None if T == 20 else EF, start=dict(EF=EF * 1.2, ES=ES * 0.7))
        cl.append(dict(T=T, EF_meV=1e3 * EF, ES_meV=1e3 * ES, dG_in_meV=12.3, dG_fit_meV=1e3 * ft['dG'],
                       EF_fit_meV=1e3 * ft['EF'], ES_fit_meV=1e3 * ft['ES']))
    out['closure_wagner_model'] = cl
    return out


# ================================================================================================ main
def main():
    t0 = time.time()
    P = json.load(open(os.path.join(TOP, 'results', 'bgn_vs_pl.json')))
    plN = {T: np.array([p['N'] for p in P['T'][str(T)]['points']]) for T in (20, 300)}
    plY = {T: np.array([p['pl'] for p in P['T'][str(T)]['points']]) for T in (20, 300)}
    inr = lambda N: N[(N >= 0.99 * LO) & (N <= HI)]
    N300, N20 = inr(plN[300]), inr(plN[20])
    dense = np.logspace(19, np.log10(2e20), 9)
    REP0 = (0.3, 0.1, 1.0, 0.1)
    REPS = [REP0, (0.1, 0.1, 1.0, 0.1), (0.6, 0.1, 1.0, 0.1), (0.3, 0.0, 1.0, 0.0), (0.3, 0.2, 1.0, 0.2)]
    ES300 = [0.010, 0.020, 0.030]
    chk = checks()
    print('checks', json.dumps(chk, indent=1), flush=True)
    recs = {20: [], 300: []}
    # D(n, T) on a wide grid for the curves
    Dgrid = {}
    for T in (20, 300):
        Ng = np.logspace(np.log10(5e18), np.log10(2.5e20), 14)
        Dgrid[T] = []
        for N in Ng:
            qb = QPBand(ours_n(T, N), T)
            Dgrid[T].append(dict(N=float(N), n_cm3=float(ours_n(T, N)), D=1e3 * qb.D, D_kmu=1e3 * qb.D_kmu,
                                 mu_free=1e3 * qb.mu_free, mu_qp=1e3 * qb.mu_qp, SX0=1e3 * qb.sx0,
                                 SX_k=dict(k_over_kmu=list(np.round(qb.k[::20] / max(qb.k_mu, 1e-9), 4)),
                                           SX_meV=list(np.round(1e3 * qb.sx[::20], 3))) if N in Ng[[2, 7, 12]] else None))
            print(T, 'D grid %.2e D=%.2f mu=%.1f' % (N, 1e3 * qb.D, 1e3 * qb.mu_free), flush=True)
    for T in (20, 300):
        Ns = sorted(set(np.round(np.concatenate([N300, N20, dense]), -15).tolist()))
        for N in Ns:
            r = analyse(N, T, ES300, REPS, es_frac_list=(0.10, 0.15, 0.25))
            recs[T].append(r)
            f0 = [f for f in r['fits'] if f['rep'] == list(REP0) and not f['D_zeroed'] and f['thr'] == 0.01]
            print(T, '%.2e D=%.1f dEg=%.1f edge=%.1f ' % (N, r['D'], r['dEg'], r['dEg_edge']) +
                  ' '.join('%s/%.0f:%.1f' % (f['protocol'][:9], f['ES_true'], f['dEg_app']) for f in f0),
                  '%.0fs' % (time.time() - t0), flush=True)
    # bracket: unscreened Hartree-Fock exchange dispersion (upper bound of the mechanism), default replicas, E_S 20 meV/15 %
    recs_hf = {20: [], 300: []}
    for T in (20, 300):
        for N in N300:
            qh = QPBand(ours_n(T, N), T, screened=False)
            r = analyse(N, T, [0.02], [REP0], thr_list=(0.01,), es_frac_list=(0.15,), qb=qh)
            recs_hf[T].append(r)
            print('HF', T, '%.2e D=%.1f' % (N, r['D']), ' '.join('%s:%.1f' % (f['protocol'][:9], f['dEg_app'])
                                                              for f in r['fits'] if not f['D_zeroed']), flush=True)

    # ------------------------------------------------------------------ slopes
    def app(T, N, protocol, rep=REP0, ES=None, zero=False, thr=0.01, esf=0.15, src=None):
        r = [x for x in (src or recs)[T] if abs(x['N'] / N - 1) < 1e-3][0]
        for f in r['fits']:
            if f['protocol'] != protocol or f['rep'] != list(rep) or f['D_zeroed'] != zero or f['thr'] != thr:
                continue
            if T == 300 and abs(f['ES_true'] - 1e3 * ES) > 1e-6:
                continue
            if T == 20 and abs(f['ES_true'] - esf * r['mu_qp']) > 1e-6:
                continue
            return f['dEg_app']
        return float('nan')

    def wagner300(N, rep=REP0, ES=0.02, zero=False, ten='ten_pct_total', thr=0.01, src=None):
        return np.array([app(300, x, ten, rep, ES, zero, 0.01, src=src) if x < 3e19 else
                         app(300, x, 'fit_EF_fixed', rep, ES, zero, thr, src=src) for x in N])

    def Dof(T, N):
        g = Dgrid[T]; return np.interp(np.log10(N), np.log10([x['N'] for x in g]), [x['D'] for x in g])

    S = {}
    NN = np.logspace(np.log10(LO), np.log10(HI), 50)
    for T in (20, 300):
        S[f'ours_fermi_{T}K_dense'] = slope(NN, ours_dEg(T, NN))
        S[f'ours_edge_{T}K_dense'] = slope(NN, ours_dEg(T, NN) + Dof(T, NN))
        S[f'D_{T}K_dense'] = slope(NN, Dof(T, NN))
        S[f'ours_fermi_{T}K_at_W300N'] = slope(N300, ours_dEg(T, N300))
        S[f'ours_edge_{T}K_at_W300N'] = slope(N300, ours_dEg(T, N300) + Dof(T, N300))
    S['wagner_pl_20K'] = P['T']['20']['slope_pl']; S['wagner_pl_20K_err'] = P['T']['20']['slope_pl_err']
    S['wagner_pl_300K'] = P['T']['300']['slope_pl']; S['wagner_pl_300K_err'] = P['T']['300']['slope_pl_err']
    # 20 K protocol
    for esf in (0.10, 0.15, 0.25):
        S[f'app20_EF_free_at_W300N_ESfrac{esf}'] = slope(N300, [app(20, x, 'fit_EF_free', esf=esf) for x in N300])
        S[f'app20_EF_free_at_W20N_ESfrac{esf}'] = slope(N20, [app(20, x, 'fit_EF_free', esf=esf) for x in N20])
    S['app20_EF_free_dense'] = slope(dense, [app(20, x, 'fit_EF_free') for x in dense])
    S['app20_D0_at_W300N'] = slope(N300, [app(20, x, 'fit_EF_free', zero=True) for x in N300])
    S['app20_thr5pct_at_W300N'] = slope(N300, [app(20, x, 'fit_EF_free', thr=0.05) for x in N300])
    # 300 K protocol (Wagner: 10 % point below 3e19, fixed-E_F fit above)
    for ES in ES300:
        S[f'app300_wagner_at_W300N_ES{1e3 * ES:.0f}'] = slope(N300, wagner300(N300, ES=ES))
        S[f'app300_wagner_TOonly10_at_W300N_ES{1e3 * ES:.0f}'] = slope(N300, wagner300(N300, ES=ES, ten='ten_pct_TO_only'))
        S[f'app300_allfit_at_W300N_ES{1e3 * ES:.0f}'] = slope(N300, [app(300, x, 'fit_EF_fixed', ES=ES) for x in N300])
        S[f'app300_allfit_dense_ES{1e3 * ES:.0f}'] = slope(dense, [app(300, x, 'fit_EF_fixed', ES=ES) for x in dense])
        N3 = N300[N300 >= 3e19]
        S[f'app300_fit_only_N>=3e19_ES{1e3 * ES:.0f}'] = slope(N3, [app(300, x, 'fit_EF_fixed', ES=ES) for x in N3])
        S[f'ours_fermi_300K_N>=3e19'] = slope(N3, ours_dEg(300, N3))
    S['app300_wagner_D0_at_W300N_ES20'] = slope(N300, wagner300(N300, zero=True))
    S['app300_allfit_D0_at_W300N_ES20'] = slope(N300, [app(300, x, 'fit_EF_fixed', ES=0.02, zero=True) for x in N300])
    S['app300_allfit_D0_trueMu_at_W300N_ES20'] = slope(N300, [app(300, x, 'fit_EF_fixed_true_mu', ES=0.02, zero=True)
                                                              for x in N300])
    S['app300_wagner_thr5pct_at_W300N_ES20'] = slope(N300, wagner300(N300, thr=0.05))
    reps_sens = {}
    for r in REPS:
        key = ':'.join('%g' % v for v in r)
        a20 = slope(N300, [app(20, x, 'fit_EF_free', rep=r) for x in N300])
        a300 = slope(N300, wagner300(N300, rep=r))
        a300f = slope(N300, [app(300, x, 'fit_EF_fixed', rep=r, ES=0.02) for x in N300])
        reps_sens[key] = dict(app20=a20, app300_wagner=a300, app300_allfit=a300f, diff_20_minus_300=a20 - a300)
    S['replica_sensitivity_NP:TA:TO:TOOG'] = reps_sens
    diffs = {f'ES{1e3 * ES:.0f}': S['app20_EF_free_at_W300N_ESfrac0.15'] - S[f'app300_wagner_at_W300N_ES{1e3 * ES:.0f}']
             for ES in ES300}
    S['flattening_20K_minus_300K_protocol'] = diffs
    S['flattening_20K_minus_300K_allfit'] = {f'ES{1e3 * ES:.0f}': S['app20_EF_free_at_W300N_ESfrac0.15'] -
                                            S[f'app300_allfit_at_W300N_ES{1e3 * ES:.0f}'] for ES in ES300}
    S['wagner_observed_difference'] = S['wagner_pl_20K'] - S['wagner_pl_300K']
    hf = dict(D_300K=[r['D'] for r in recs_hf[300]], D_20K=[r['D'] for r in recs_hf[20]], N=N300.tolist())
    hf['app20'] = [app(20, x, 'fit_EF_free', src=recs_hf) for x in N300]
    hf['app300_wagner'] = wagner300(N300, src=recs_hf).tolist()
    hf['app300_allfit'] = [app(300, x, 'fit_EF_fixed', ES=0.02, src=recs_hf) for x in N300]
    hf['edge_20K'] = [r['dEg_edge'] for r in recs_hf[20]]; hf['edge_300K'] = [r['dEg_edge'] for r in recs_hf[300]]
    hf['slope_app20'] = slope(N300, hf['app20']); hf['slope_app300_wagner'] = slope(N300, hf['app300_wagner'])
    hf['slope_app300_allfit'] = slope(N300, hf['app300_allfit'])
    hf['slope_edge_20K'] = slope(N300, hf['edge_20K']); hf['slope_edge_300K'] = slope(N300, hf['edge_300K'])
    hf['flattening_20K_minus_300K_protocol'] = hf['slope_app20'] - hf['slope_app300_wagner']
    hf['note'] = ('upper bound of the mechanism: UNSCREENED intra-valley exchange dispersion (D = e^2 g k_F/pi at T = 0), '
                  'not a physical estimate; default replicas, E_S 20 meV (300 K) / 0.15 mu (20 K)')
    S['bracket_unscreened_HF'] = hf
    Nx = dense[np.argmin(np.abs(np.log(dense / 3e19)))]
    S['ten_pct_minus_fit_jump_at_%.2e' % Nx] = {f'ES{1e3 * ES:.0f}': dict(
        total=app(300, Nx, 'ten_pct_total', ES=ES) - app(300, Nx, 'fit_EF_fixed', ES=ES),
        TO_only=app(300, Nx, 'ten_pct_TO_only', ES=ES) - app(300, Nx, 'fit_EF_fixed', ES=ES)) for ES in ES300}
    S['ten_pct_minus_fit_jump_note'] = ('dEg_app(10 % rule) - dEg_app(fixed-E_F fit) for the same simulated spectrum near '
                                        'the 3e19 switch: a step that Wagner would see where the two methods meet')
    # offsets (apparent - ours Fermi-level dEg), mean over Wagner 300 K densities in range
    off = {}
    off['20K_EF_free'] = float(np.mean([app(20, x, 'fit_EF_free') - ours_dEg(20, x) for x in N300]))
    for ES in ES300:
        off[f'300K_wagner_ES{1e3 * ES:.0f}'] = float(np.mean(wagner300(N300, ES=ES) - ours_dEg(300, N300)))
        off[f'300K_allfit_ES{1e3 * ES:.0f}'] = float(np.mean([app(300, x, 'fit_EF_fixed', ES=ES) - ours_dEg(300, x)
                                                              for x in N300]))
    pat = dict(N=N300.tolist(), wagner_pl_minus_ours=[float(y - ours_dEg(300, x)) for x, y in zip(plN[300], plY[300])
                                                      if 0.99 * LO <= x <= HI])
    pat['wagner_pl_modern_Eg0_minus_ours'] = [v + 14.0 for v in pat['wagner_pl_minus_ours']]
    for ES in ES300:
        pat[f'sim_wagner_protocol_ES{1e3 * ES:.0f}_minus_ours'] = (wagner300(N300, ES=ES) - ours_dEg(300, N300)).tolist()
        pat[f'sim_wagner_TOonly10_ES{1e3 * ES:.0f}_minus_ours'] = (wagner300(N300, ES=ES, ten='ten_pct_TO_only')
                                                                   - ours_dEg(300, N300)).tolist()
    pat['note'] = ('per-density residual pattern at 300 K (meV). modern_Eg0: Wagner + 14 meV (1.124 instead of 1.11 eV), a '
                   'uniform shift shown only to compare the SHAPE of the pattern')
    off['pattern_300K'] = pat
    off['wagner_pl_20K_minus_ours'] = P['T']['20']['offset_mean']
    off['wagner_pl_300K_minus_ours'] = P['T']['300']['offset_mean']
    off['note'] = ('apparent minus our Fermi-level dEg (meV), mean over the 300 K PL densities in range; Wagner 300 K values '
                   'use Eg0 = 1.11 eV, ~14 meV below the modern 1.124 eV: with the modern reference his 300 K narrowing '
                   'would be ~14 meV larger (uniform; slopes unchanged)')
    out = dict(doc=__doc__, inputs=dict(ML=ML, MT=MT, MD=MD, g_aniso=B.g_aniso(), eps_b=B.EPS, phonons_eV=PH, Eg0=EG0,
                                        wagner_Nc_300K=WAGNER_NC, wagner_mde=1.062, replicas_default=list(REP0),
                                        replica_variants=[list(r) for r in REPS], ES300_eV=ES300,
                                        ES20_fraction_of_muQP=[0.10, 0.15, 0.25], fit_window_thr=[0.01, 0.05],
                                        W300_densities_in_range=N300.tolist(), W20_densities_in_range=N20.tolist(),
                                        dense=dense.tolist(), ten_pct_rule='E_G2 = hv(10% of peak, low side, total) + 58.0 meV'),
               checks=chk, D_grid=Dgrid, slopes_meV_per_decade=S, offsets_meV=off, records=recs, records_unscreened_HF=recs_hf,
               runtime_s=time.time() - t0)
    json.dump(out, open(os.path.join(TOP, 'results', 'pl_refit.json'), 'w'), indent=1, default=float)
    print(json.dumps(S, indent=1)); print(json.dumps(off, indent=1))
    plot(recs, Dgrid, plN, plY, N300, wagner300, app, REP0)
    print('done %.0f s' % (time.time() - t0))


def plot(recs, Dgrid, plN, plY, N300, wagner300, app, REP0):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.4))
    # (a) 300 K, 1e20: true vs fit, screened COHSEX (bottom) and the unscreened-HF bound (top, offset by 1.15)
    N = 1e20; T = 300; ES = 0.02
    reps = replicas(T, REP0)
    EFw = eta_wagner(N) * KB * T
    dEg = float(ours_dEg(T, N))
    for off, scr, lab0 in ((0.0, True, 'COHSEX (RPA-screened SX)'), (1.15, False, 'unscreened HF bound')):
        qb = QPBand(ours_n(T, N), T, screened=scr)
        I = spectrum(qb.Ae(egrid(qb.mu_qp, T)), T, reps, ES)
        xd, yd = data_window(I, 0.01)
        ft = fit_wagner(xd, yd, T, reps, EF_fixed=EFw, start=dict(ES=ES))
        ft2 = fit_wagner(xd, yd, T, reps, EF_fixed=None, start=dict(EF=qb.mu_qp, ES=ES))
        Egap = EG0[T] - 1e-3 * (dEg + 1e3 * qb.D)
        hv = Egap + XG
        In = I / I.max()
        a.plot(hv, off + In, 'k', lw=2, label='true, %s: D = %.1f meV' % (lab0, 1e3 * qb.D))
        for f, c, lab in ((ft, 'C3', 'E$_F$ fixed (Wagner, %.0f meV)' % (1e3 * EFw)), (ft2, 'C0', 'E$_F$ free (%.0f meV)' % (1e3 * ft2['EF']))):
            m = spectrum(parabolic_Ae(f['EF'], T, egrid(f['EF'], T)), T, reps, f['ES'])
            mi = np.interp(XG - f['dG'], XG, m); sc = np.dot(mi[::5], In[::5]) / np.dot(mi[::5], mi[::5])
            a.plot(hv, off + sc * mi, '--', color=c, lw=1.3, label='  fit, ' + lab + ': E$_{G2}$ %+.1f meV' % (1e3 * f['dG']))
        a.plot([Egap, Egap], [off, off + 1.0], color='0.5', lw=0.8, ls=':')
    a.text(0.02, 0.02, 'dotted: true band edge', transform=a.transAxes, fontsize=7.5, color='0.4')
    a.set(xlim=(Egap - 0.22, Egap + 0.3), ylim=(0, 3.25), xlabel='photon energy (eV)', ylabel='PL intensity (norm., offset)',
          title='(a) 300 K, N = 1e20 cm$^{-3}$, E$_S$ = 20 meV')
    a.legend(frameon=False, fontsize=6.6, loc='upper right')
    # (b) dEg vs N
    for T, c in ((20, 'C0'), (300, 'C3')):
        Ns, y, _ = OURS[T]; k = (Ns > 4e18) & (Ns < 2.6e20)
        b.semilogx(Ns[k], y[k], '-', color=c, lw=1.6, label=f'ours, Fermi level ({T} K)')
        g = Dgrid[T]; Ng = np.array([x['N'] for x in g])
        b.semilogx(Ng, ours_dEg(T, Ng) + np.array([x['D'] for x in g]), ':', color=c, lw=1.6, label=f'ours, band edge ({T} K)')
        b.errorbar(plN[T], plY[T], yerr=10, fmt='o', mfc='none', color=c, ms=5, capsize=2, lw=0.8, label=f'Wagner PL ({T} K)')
    Nd = sorted(r['N'] for r in recs[20])
    b.semilogx(Nd, [app(20, x, 'fit_EF_free') for x in Nd], 's-', color='C0', ms=4, lw=0.8, alpha=0.8,
               label='apparent, 20 K protocol (E$_F$ free)')
    Nd3 = sorted(r['N'] for r in recs[300])
    b.semilogx(Nd3, [app(300, x, 'fit_EF_fixed', ES=0.02) for x in Nd3], 'D-', color='C3', ms=4, lw=0.8, alpha=0.8,
               label='apparent, 300 K fit (E$_F$ fixed), E$_S$ 20 meV')
    for ES, ms, al in ((0.01, 6, 0.45), (0.02, 10, 1.0), (0.03, 6, 0.45)):
        b.semilogx(N300, wagner300(N300, ES=ES), '*', color='k', ms=ms, alpha=al,
                   label='apparent, Wagner 300 K protocol (10 % pt < 3e19), E$_S$ = 10/20/30 meV' if ES == 0.02 else None)
    b.axvspan(LO, HI, color='0.93', zorder=0)
    b.set(xlabel='donor density (cm$^{-3}$)', ylabel='band-gap narrowing (meV)', xlim=(3e18, 3e20), ylim=(20, 200),
          title='(b) narrowing: ours vs apparent (Wagner protocol)')
    b.legend(frameon=False, fontsize=7, loc='upper left', ncol=1)
    fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'pl_refit.png'), dpi=140)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'checks':
        print(json.dumps(checks(), indent=1))
    else:
        main()
