"""Interface absorbers ranked by the one number that is measured for all of them: infrared quantum efficiency.

A dark photon of mass m drives a uniform field E = kappa E0/eps inside the silicon. A film thinner than its skin depth sees the
IN-PLANE part of the field unchanged (E_parallel is continuous), i.e. the field of the silicon around it, not kappa E0/eps_film.
So a thin film that converts a fraction eta(w) of infrared photons (travelling in Si, normal incidence) into collected holes gives
    M(w) = V Im(-1/eps) x collection  ->  A (2/3) eta(w) n_Si (hbar c/w) / eps_Si^2      [cm3]
and a doped wafer the same expression with eta = alpha t x collection and no 2/3. Events = kappa^2 rho_DM M(m)/hbar per second.
(A film thicker than its skin depth uses its own Im(-1/eps): that is the usual bulk formula.) Correction to research/deep_acceptors
reach.py section 4: there metal films were given the bulk Im(-1/eps), which screens the in-plane field by |eps_metal|^2; the PtSi
row was 200-2000x too low. Scattering is not affected (large q: the film's own screening applies).

Writes results/effective_qe.{md,json}, figures/effective_qe.png. ~20 s."""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DA = os.path.join(HERE, '..', '..', 'deep_acceptors')
sys.path[:0] = [HERE, DA]
import boundstate as BS                                      # noqa: E402
import device as D                                           # noqa: E402
import model as M                                            # noqa: E402
import ge_absorption_window as G                             # noqa: E402
from dmtargets import constants as C                         # noqa: E402

A, N_SI = M.AREA_CM2, np.sqrt(M.EPS_SI)
DAY, GOAL = 86400.0, M.DARK_1E
M_eta = lambda eta, w, par=2 / 3: A * par * eta * N_SI * C.hbarc_eVcm / (w * M.EPS_SI**2)      # noqa: E731
fowler = lambda w, phi, C1: np.where(w > phi, C1 * np.clip(w - phi, 0, None) ** 2 / w, 0.0)     # noqa: E731


def T_thermionic(phi, layers=1):
    """Temperature at which thermionic emission of the stack equals the SENSEI rate (holes/pixel/day); only the CCD-side layer feeds
    the CCD directly, but every layer is counted (upper bound)."""
    return M.brentq(lambda T: np.log(layers * D.leakage_pix_s(phi, T) * DAY / GOAL), 2.0, 300.0)


C_HIP = 0.10        # 1/eV: C1 = 0.1, phi = 0.07 eV reproduces JPL's 5 % at 2 um and 0.1 % at 12 um (SiGe:B on Si(100), Lin et al.)
C_PTSI = 0.003 * 0.31 / 0.09**2                              # 0.3 % at 4 um, barrier 0.22 eV (SPIE 1814, 1992)
w = np.geomspace(0.0455, 1.15, 500)
ACC = {}
for k, N, T in (('B', 1e16, 5.0), ('Ga', 2e16, 8.5), ('In', 1.1e17, 23.0)):
    E = M.ACCEPTORS[k]['E']
    if k == 'In':
        s = M.sigma_photo(w, E, f=M.f_osc('In')[1])
    else:
        S = BS.QuantumDefect(E); q0 = 0.5 * S.q[0]
        s = (1.0 if k == 'B' else 5e-16 / 8.3e-16) * w * 4 * np.pi**2 * C.alpha / q0**2 * S(q0, w) / N_SI * C.hbarc_eVcm**2 * (w > E)
    ACC[k] = N * s * M.T_UM * 1e-4 * M.collection(1e13, T, E_Vcm=1000.0)
def n_eff(n, pc):
    """Layers that count in a stack of n: a freed hole must cross the layers between it and the CCD, and each keeps it with
    probability pc (a well recaptures what it once released). Saturates at 1/pc. In infrared detectors a recaptured carrier is
    replaced from the contact and the current is what counts; here every hole is counted once, so recapture is a loss."""
    return (1 - (1 - pc) ** n) / pc


rows = [('Si:B wafer, 1e16 cm-3', 0.045, 5.0, M_eta(ACC['B'], w, 1), 'cold expose, warm read; new n layer needed'),
        ('Si:Ga wafer, 2e16 cm-3', 0.072, 8.5, M_eta(ACC['Ga'], w, 1), 'same'),
        ('Si:In wafer, 1.1e17 cm-3', 0.156, 23.0, M_eta(ACC['In'], w, 1), 'same'),
        ('PtSi / Si(100), one film', 0.22, T_thermionic(0.22), M_eta(fowler(w, 0.22, C_PTSI), w), 'measured detector')]
for phi, n, pc in ((0.07, 1, 0), (0.07, 50, 0.1), (0.07, 50, 0.02), (0.15, 50, 0.02), (0.30, 50, 0.02), (0.45, 50, 0.02)):
    m = n_eff(n, pc) if n > 1 else 1.0
    rows.append(('SiGe:B / Si(100), %d layer%s, barrier %.2f eV%s' % (n, 's' * (n > 1), phi, ', recapture %.0f %%' % (100 * pc) if n > 1 else ''), phi,
                 T_thermionic(phi, m), M_eta(np.minimum(m * fowler(w, phi, C_HIP), 1.0), w), 'measured detector' if n == 1 else 'measured yield x %.0f layers' % m))
eg = 0.415                                                   # InAs, cold; alpha ~ sqrt above the gap, 7e3 /cm at 0.5 eV
al = np.where(w > eg, 7e3 * np.sqrt(np.clip(w - eg, 0, None) / 0.085), 0); n_in = 3.5
rows.append(('InAs film 5 um on Si(100), if every hole crosses', eg, T_thermionic(0.27), A * 5e-4 * n_in * al * C.hbarc_eVcm / w / n_in**4, 'thickness and hole crossing assumed; valence step to Si still +-0.1 eV uncertain'))

need, B1y = D.signal_needed_onoff(365.25), D.background(365.25, 365.25 / 7)
dp = os.path.join(G.AXL, 'limit_data', 'DarkPhoton')
stellar, search, jwst = (G.limit(os.path.join(dp, f), w) for f in ('DP_Combined_Stellar.txt', 'DP_Combined_DarkMatterSearches.txt', 'JWST.txt'))
best = np.fmin(stellar, np.fmin(search, jwst))
SEC = 0.3e9 / 6.582119569e-16                                # rho/hbar: events per s per cm3 of M (kappa = 1)
kap = lambda Mw: np.sqrt(need / np.maximum(Mw * SEC * 0.5 * 3.15576e7, 1e-99)) * np.sqrt(0.3 / 0.45)      # noqa: E731


def main():
    E3 = (0.06, 0.10, 0.20, 0.30, 0.50, 0.80)
    L = ['# Interface absorbers and doped wafers on one scale: effective quantum efficiency', '', 'Generated by `scripts/effective_qe.py`. M = absorbing strength for a dark photon (cm3) of one 9.2 cm2 device; '
         'gain = existing limit / projected limit in kappa, one year, target on half the time, SENSEI background.', '',
         'T = temperature at which the thermal hole rate equals %.2e holes/pixel/day.' % GOAL, '',
         '| absorber | threshold (eV) | T (K) | ' + ' | '.join('M(%.2f)' % e for e in E3) + ' | best gain (at eV) | beats all limits (eV) | basis |', '|' + '---|' * (6 + len(E3))]
    out = {}
    for name, th, T, m, basis in rows:
        g = best / kap(m); i = int(np.nanargmax(g)); ok = w[g > 1]
        out[name] = dict(threshold=th, T=float(T), M={str(e): float(np.interp(e, w, m)) for e in E3}, gain=float(g[i]), at=float(w[i]), range=[float(ok.min()), float(ok.max())] if len(ok) else None)
        L.append('| %s | %.3f | %.0f | ' % (name, th, T) + ' | '.join('%.1e' % v if v > 0 else '0' for v in (np.interp(e, w, m) for e in E3)) +
                 ' | x%.1f (%.2f) | %s | %s |' % (g[i], w[i], '%.2f - %.2f' % tuple(out[name]['range']) if len(ok) else 'none', basis))
    phis = np.array([0.07, 0.10, 0.15, 0.20, 0.30, 0.40, 0.45, 0.55])
    L += ['', 'SiGe:B stack, 50 layers, 2 % recapture: temperature needed for a barrier phi: ' + ', '.join('%.2f eV %.0f K' % (p, T_thermionic(p, n_eff(50, 0.02))) for p in phis) + '.']
    for p in phis:
        m = M_eta(np.minimum(n_eff(50, 0.02) * fowler(w, p, C_HIP), 1.0), w); g = best / kap(m); i = int(np.nanargmax(g))
        out.setdefault('scan', []).append([float(p), float(T_thermionic(p, n_eff(50, 0.02))), float(g[i]), float(w[i])])
    L += ['Best gain of the 50-layer stack against the barrier: ' + ', '.join('%.2f eV x%.1f (at %.2f eV)' % (p, g, e) for p, _, g, e in out['scan']) + '.']
    open(os.path.join(HERE, '..', 'results', 'effective_qe.md'), 'w').write('\n'.join(L) + '\n')
    json.dump(out, open(os.path.join(HERE, '..', 'results', 'effective_qe.json'), 'w'), indent=1)
    print('\n'.join(L))
    import matplotlib                                             # noqa: E402
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt                               # noqa: E402
    fig, ax = plt.subplots(figsize=(6.6, 5.4))
    ax.fill_between(w, best, 1, color='0.82', lw=0)
    R = {r[0]: r for r in rows}
    for name, c, ls in ((rows[0][0], 'C3', '--'), (rows[1][0], 'C1', '--'), (rows[6][0], 'C0', '-'), (rows[5][0], 'C0', ':'), (rows[-1][0], 'C2', '-'), (rows[3][0], '0.3', ':')):
        ax.plot(w, np.where(R[name][3] > 0, kap(R[name][3]), np.nan), c, ls=ls, lw=1.7, label='%s, %.0f K' % (name.replace(' cm-3', '').replace(' on Si(100), if every hole crosses', ' on Si(100), ideal'), R[name][2]))
    ax.text(0.105, 5.5e-11, 'excluded today', color='0.3', fontsize=9)
    ax.set(xscale='log', yscale='log', xlim=(0.045, 1.15), ylim=(3e-13, 1e-10), xlabel='dark photon mass (eV)', ylabel=r'kinetic mixing $\kappa$')
    ax.set_xticks([0.05, 0.1, 0.2, 0.5, 1.0]); ax.set_xticklabels(['0.05', '0.1', '0.2', '0.5', '1']); ax.minorticks_off()
    ax.set_title('Projection: one CCD-year, on/off, SENSEI background', fontsize=10); ax.legend(fontsize=7.5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=1)
    fig.tight_layout(); os.makedirs(os.path.join(HERE, '..', 'figures'), exist_ok=True); fig.savefig(os.path.join(HERE, '..', 'figures', 'effective_qe.png'), dpi=200)


if __name__ == '__main__':
    main()
