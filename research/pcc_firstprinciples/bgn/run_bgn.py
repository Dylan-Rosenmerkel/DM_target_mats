"""Band-gap narrowing of n-Si at 135 K and 300 K from bgn_rpa.py; writes results/bgn_rpa.json and figures/bgn_rpa.png.

Default model ('rpa', key dEg): finite-T RPA electron gas (exchange + ring correlation, 6 anisotropic DFT valleys), electron-donor
in second order, minority hole as a test particle (ring term, HH/LH with k.p DOS masses and spherical-Luttinger overlaps),
hole-donor to all orders (Beth-Uhlenbeck phase shifts, repulsive, no bound states), with the two DFT corrections to effective-
mass theory that are of the same order in q and opposite in sign: the valence screening eps_M(q) (eps_si_gpaw.py) and the
Bloch form factors of the conduction valley and the valence band (bloch_overlap.py). Parts mu_x ... h_ion are those of it.
Variants written alongside:
  'rpa_ema'   (dEg_ema)    : plain effective-mass theory: constant eps = 11.7, form factors 1 (a Schenk-type finite-T RPA);
  'rpa_eps'   (dEg_dft_eps): DFT eps_M(q) without the form factors (the one-sided correction);
  'rpa_resta' (dEg_resta)  : effective-mass theory with Resta's model eps_b(q) (one-sided, for comparison);
  'rpa_2nd'   (dEg_2nd)    : default with the hole-donor term in second order (the pure linear-response result);
  'rpa_e_nl'  (dEg_e_nl)   : default with the electron-donor term beyond second order (Fumi/Friedel phase shifts, isotropic
                             valley mass, ratio from effective-mass theory). Defined only where the screened donor binds no
                             electron (free electrons >= 1e19 cm^-3 at 135 K); held at its 1e19 ratio below, so it is an UPPER
                             bound on that correction below the Mott transition;
  'jellium'                : the many-body jellium model built into cce_models (bgn_manybody), for comparison.
Free-electron (= ionized-donor) density from the CCE model's own statistics (Fermi-Dirac, Altermatt incomplete ionization).
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'src'))
import bgn_rpa as B  # noqa: E402
import hole_mobility as hm  # noqa: E402
from dmtargets import cce_models as cm  # noqa: E402

RES = os.path.join(HERE, '..', 'results')
FIG = os.path.join(HERE, '..', 'figures')
NS = np.logspace(16, 20.7, 22)
E_NL_MIN = 1e19                       # free-electron density above which the electron-donor phase shifts have no bound state


def terms(n, T, bg, ff):
    B.BG_MODEL, B.FORM_FACTORS = bg, ff
    try:
        return {k: float(v) for k, v in B.bgn_terms(n, T).items()}
    finally:
        B.BG_MODEL, B.FORM_FACTORS = 'const', False


def scan(T, t0):
    n, eta, ks = hm.electron_gas(NS, T)
    jel = cm.bgn_manybody(NS, T)
    rows = []
    om, W = B.direction_grid()
    for i, N in enumerate(NS):
        e = terms(float(n[i]), T, 'const', False)
        d = terms(float(n[i]), T, 'dft', False)
        r = terms(float(n[i]), T, 'dft', True)
        r.update(N=float(N), jellium=float(jel[i]), eta_cce=float(eta[i]), dEg_ema=e['dEg'], dEg_dft_eps=d['dEg'],
                 ema_parts={k: e[k] for k in ('mu_x', 'mu_c', 'mu_ei', 'h_ring', 'h_ion', 'h_ion_2nd')})
        rows.append(r)
        print(f"T {T:.0f} N {N:.2e} n {n[i]:.2e} dEg {1e3 * r['dEg']:7.2f}  ema {1e3 * e['dEg']:7.2f}  eps only "
              f"{1e3 * d['dEg']:7.2f}  jellium {1e3 * jel[i]:7.2f}  R_h {r['R_hole_ion']:.3f}  t {time.time() - t0:.0f}s",
              flush=True)
    # electron-donor beyond second order (variant), where no bound state; ratio from effective-mass theory
    for r in rows:
        if r['n_cm3'] >= E_NL_MIN:
            eg = B.ElectronGas(r['n_cm3'] * 1e-24, T, np.array([0.0]), B.Q_GRID, om)
            f = {s: B.electron_ion_fumi(eg, W, T, r['n_cm3'] * 1e-24, scale=s) for s in (0.03, 0.06, 1.0)}
            a2 = 2 * f[0.03]['fumi'] / 0.03 ** 2 - f[0.06]['fumi'] / 0.06 ** 2
            r['R_e_ion'] = f[1.0]['fumi'] / a2
            r['e_bound_flag'] = f[1.0]['bound_state_flag']
    valid = [r for r in rows if 'R_e_ion' in r and not r['e_bound_flag']]
    lowest = min(valid, key=lambda r: r['n_cm3'])
    for r in rows:
        if 'R_e_ion' not in r or r['e_bound_flag']:
            r['R_e_ion'] = lowest['R_e_ion'] if r['n_cm3'] < lowest['n_cm3'] else r.get('R_e_ion', lowest['R_e_ion'])
        r['dEg_2nd'] = r['dEg'] + r['h_ion'] - r['h_ion_2nd']
        r['dEg_e_nl'] = r['dEg'] - (r['R_e_ion'] - 1) * r['mu_ei']
    return rows


def background(T, t0, idx, model):
    """Effective-mass dEg with the q-dependent valence screening `model` at the density indices idx."""
    n, _, _ = hm.electron_gas(NS, T)
    out = {}
    for i in idx:
        out[i] = terms(float(n[i]), T, model, False)['dEg']
        print(f"  {model} T {T:.0f} N {NS[i]:.2e} dEg {1e3 * out[i]:.2f}  t {time.time() - t0:.0f}s", flush=True)
    return out


def main():
    t0 = time.time()
    res = dict(N=NS.tolist(), model=__doc__.strip().split('\n')[0], T={},
               eps_fit=dict(file=os.path.basename(B.DFT_EPS_FILE), eps1_scale=B.dft_eps_fit()[1],
                            average='l<=8, 4 directions' if '211' in B.dft_eps_fit()[0] else 'Lebedev-26',
                            nodes={k: dict(q=v[0].tolist(), g=v[1].tolist()) for k, v in B.dft_eps_fit()[0].items()}),
               form_factors=dict(zip(('a_l', 'a_t', 'vb'), B.form_factor_coeffs())))
    for T in tuple(float(x) for x in os.environ.get('BGN_TS', '135,300').split(',')):   # BGN_TS: optional temperature list
        rows = scan(T, t0)
        idx = list(range(0, len(NS), 3)) + [len(NS) - 1]
        rs = background(T, t0, idx, 'resta')
        lg = np.log10(NS[idx]); ratio = np.array([rs[i] / rows[i]['dEg_ema'] for i in idx])
        for i, r in enumerate(rows):
            r['dEg_resta'] = r['dEg_ema'] * float(np.interp(np.log10(NS[i]), lg, ratio))
        res['T'][f'{T:.0f}'] = rows
        json.dump(res, open(os.path.join(RES, os.environ.get('BGN_OUT', 'bgn_rpa.json')), 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o))
    plot(res)


def table(T, variant='dEg'):
    """(log10 N, dEg in eV) of a variant at T, from results/bgn_rpa.json."""
    d = json.load(open(os.path.join(RES, 'bgn_rpa.json')))['T'][f'{T:.0f}']
    return np.log10([r['N'] for r in d]), np.array([r[variant] for r in d])


def plot(res):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
    N = np.array(res['N'])
    for ax, T in zip(axs[:2], ('135', '300')):
        d = res['T'][T]
        g = lambda k: 1e3 * np.array([r[k] for r in d])
        ax.plot(N, g('dEg'), color='#1f5fa8', lw=2.4, label='RPA + DFT eps(q) + Bloch form factors (default)')
        ax.plot(N, g('dEg_ema'), color='#c07a1f', lw=1.6, label='RPA, effective-mass theory (eps = 11.7, no form factors)')
        ax.plot(N, g('dEg_dft_eps'), color='#c07a1f', lw=1.2, ls='-.', label='RPA + DFT eps(q) only')
        ax.plot(N, g('dEg_2nd'), color='#1f5fa8', lw=1.2, ls='--', label='default, hole-donor in 2nd order')
        ax.plot(N, g('dEg_e_nl'), color='#1f5fa8', lw=1.2, ls=':', label='default, electron-donor beyond 2nd order (upper)')
        ax.plot(N, g('jellium'), color='#888888', lw=1.6, label='jellium model in cce_models')
        ax.set_xscale('log'); ax.set_xlim(1e16, 5e20); ax.set_ylim(0, None); ax.grid(alpha=0.3)
        ax.set_xlabel(r'donor density N (cm$^{-3}$)'); ax.set_ylabel('band-gap narrowing (meV)')
        ax.set_title(f'{T} K'); ax.legend(fontsize=8, loc='upper left')
    d = res['T']['135']
    ax = axs[2]
    for k, lab, col in (('mu_x', 'electron exchange', '#1f5fa8'), ('mu_c', 'electron correlation', '#5b8fd1'),
                        ('mu_ei', 'electron-donor', '#9dbbe6'), ('h_ring', 'hole in electron gas', '#c0504d'),
                        ('h_ion', 'hole-donor (all orders)', '#e39b98')):
        ax.plot(N, -1e3 * np.array([r[k] for r in d]), color=col, lw=1.8, label=lab)
    ax.set_xscale('log'); ax.set_xlim(1e16, 5e20); ax.set_ylim(0, None); ax.grid(alpha=0.3)
    ax.set_xlabel(r'donor density N (cm$^{-3}$)'); ax.set_ylabel('contribution to the narrowing (meV)')
    ax.set_title('135 K, the parts of the default model'); ax.legend(fontsize=8, loc='upper left')
    fig.suptitle('Band-gap narrowing of n-Si from finite-temperature RPA thermodynamics with DFT screening and Bloch overlaps (no fitted parameter)')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, 'bgn_rpa.png'), dpi=150)


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == '--plot':
        plot(json.load(open(os.path.join(RES, 'bgn_rpa.json'))))
    else:
        main()
