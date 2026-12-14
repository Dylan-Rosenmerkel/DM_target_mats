"""Why there is a partial-charge-collection (PCC) layer at the back of the CCD: the no-fit model taken apart.

The question: a hole made by an X-ray in the back few microns of the Si is collected only part of the time. Which physics
decides that, and in what proportion? This script uses the no-fit setup of auger/predict_cce.py (SIMS doping + its own tail,
first-principles Auger at 135 K with dynamic screening, first-principles minority-hole mobility, ohmic poly, model H4 with
our finite-temperature RPA band-gap narrowing, bgn/run_bgn.py) and:

1. prints and plots, vs depth, what a hole meets: donor and free-electron density, its lifetime against Auger and SRH, its
   diffusion constant and diffusion length, and its potential energy U(z) = -kT ln p0(z) (holes drift toward low U), split
   into the part from the electron Fermi level (doping gradient; pushes holes AWAY from the back) and the part from
   band-gap narrowing (pulls holes TOWARD the back);
2. switches each piece off in turn and reports the Fe-55 crossings (10/50/90 %).

Writes results/why_pcc.json and figures/why_pcc.png. Research only: cce_models is patched at run time, never edited.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src'))
sys.path.insert(0, os.path.join(HERE, 'auger'))
from dmtargets import cce_models as cm  # noqa: E402
import predict_cce as pc  # noqa: E402

T = 135.0
KB = cm.KB
RES = os.path.join(HERE, 'results')
FIG = os.path.join(HERE, 'figures')


def auger_C():
    direct, _ = pc.load_direct()
    v300 = direct[(300.0, 1e18)]['C']
    pa135, pa300 = pc.bk_pa_T(135.0), pc.bk_pa_T(300.0)
    return lambda n: pc.C_EXP_300 * (2 * pc.c_dir_135(direct, np.asarray(n, float)) + pa135) / \
        (2 * v300 * pc.bk_dir_n(np.asarray(n, float)) + pa300)


def lam_tail():
    dat = json.load(open(os.path.join(ROOT, 'data', 'pcc', 'sims_back_P_digitized.json')))
    zs, Ns = np.array(dat['depth_um']), np.array(dat['P_cm3'])
    m = (zs > cm.SIMS_END_UM - 0.8) & (zs <= cm.SIMS_END_UM)
    return float(-1 / np.polyfit(zs[m], np.log(Ns[m]), 1)[0])


def fates(z, tab, C, S, mob='fp', srh='fossum'):
    """Where a hole born at z ends up: collected at the depletion edge, killed by Auger, by SRH, or lost into the poly.
    Same finite-volume operator as cm.cce (adjoint equation, weight p0 D); each fate is a solve with that fate's sink as the
    source term. The four probabilities add to 1 (checked)."""
    from scipy.linalg import solve_banded
    pc.set_transport(mob, srh)
    N = cm.doping(z, table=tab)
    z_end = z[np.argmax(N < 1e15)] if np.any(N < 1e15) else z[-1]
    m = z <= z_end
    zz, Nm = z[m], N[m]
    h = np.diff(zz)
    n = np.maximum(cm.free_electrons_fd(Nm, T), 1.0)
    D = cm.mobility_p(Nm, T) * KB * T * 1e8
    rA = C(n) * n ** 2
    rS = (1 + Nm / 5e16) / 1e-5 if srh == 'fossum' else np.zeros_like(Nm)
    pc.set_transport()
    lp = cm.log_p0('H4', zz, T, table=tab)
    lp = lp - lp.max()
    p0 = np.exp(lp)
    wf = 0.5 * (p0[1:] * D[1:] + p0[:-1] * D[:-1]) / h
    M = len(zz)
    vol = np.empty(M); vol[1:-1] = 0.5 * (h[1:] + h[:-1]); vol[0] = 0.5 * h[0]; vol[-1] = 0.5 * h[-1]
    A = np.zeros((3, M))
    diag = p0 * (rA + rS) * vol
    diag[:-1] += wf; diag[1:] += wf
    diag[0] += p0[0] * S * 1e4
    A[1] = diag; A[0, 1:] = -wf; A[2, :-1] = -wf
    A[1, -1] = 1.0; A[2, -2] = 0.0
    out = {}
    for name, b in (('collected', np.r_[np.zeros(M - 1), 1.0]),
                    ('Auger', np.r_[(p0 * rA * vol)[:-1], 0.0]),
                    ('SRH', np.r_[(p0 * rS * vol)[:-1], 0.0]),
                    ('poly contact', np.r_[p0[0] * S * 1e4, np.zeros(M - 1)])):
        f = np.ones_like(z) * (1.0 if name == 'collected' else 0.0)
        f[m] = solve_banded((1, 1), A, b)
        out[name] = f
    tot = sum(out.values())
    assert np.allclose(tot, 1.0, atol=1e-8), float(np.abs(tot - 1).max())
    return out


def main():
    z = np.linspace(0, 8, 1601)
    tab = cm.sims_doping_table(lam_tail(), z_grid=z)
    C = auger_C()
    S = cm.s_ohmic(T)
    tgt = np.array(cm.FE55_OUTER_UM)
    pc.set_bgn(pc.BGN_DEFAULT)                             # finite-T RPA band-gap narrowing (bgn/run_bgn.py)
    orig = dict(bgn_table=cm.bgn_table, log_p0=cm.log_p0)

    def run(label, mob='fp', srh='fossum', auger=True, bgn=True, field=True, S_=S):
        pc.set_transport(mob, srh)
        if srh == 'off' and not auger:                     # nothing but the contact kills holes
            cm.lifetime_p = lambda n, N, C_auger=0: np.full_like(np.asarray(n, float), 1e30)
        cm.bgn_table = (orig['bgn_table'] if bgn is True else pc._BGN0 if bgn == 'jellium'
                        else (lambda N, T=T: np.zeros_like(np.asarray(N, float))))
        cm.log_p0 = orig['log_p0'] if field else (lambda model, zz, T=T, **d: np.zeros_like(np.asarray(zz, float)))
        phi = cm.cce('H4', z, S_cm_s=S_, T=T, C_auger=(C if auger else 0.0), table=tab)
        c = np.array(cm.crossings(z, phi)) + cm.D_STACK_UM
        pc.set_transport()
        cm.bgn_table, cm.log_p0 = orig['bgn_table'], orig['log_p0']
        ok = np.all(np.isfinite(c))
        return dict(label=label, crossings_outer=c.tolist(),
                    rms_um=float(np.sqrt(np.mean((c - tgt) ** 2))) if ok else None,
                    phi_at_interface=float(phi[0]), phi_1um=float(np.interp(1.0, z, phi)), phi=phi)

    cases = [
        run('no-fit model (first-principles Auger + mobility, empirical SRH)'),
        run('Auger off', auger=False),
        run('SRH off (intrinsic)', srh='off'),
        run('Auger and SRH off (only the contact kills holes)', srh='off', auger=False),
        run('band-gap narrowing off', bgn=False),
        run('all built-in fields off (pure diffusion)', field=False),
        run('contact reflecting (S = 0)', S_=0.0),
        run('contact perfect sink (S = 1e12 cm/s)', S_=1e12),
        run('majority (Arora) mobility instead', mob='arora'),
        run('jellium band-gap narrowing instead (cce_models)', bgn='jellium'),
    ]

    # depth profiles of what a hole meets
    N = cm.doping(z, table=tab)
    eta, Nc = cm.fermi_eta(N, T)
    n = Nc * cm.fermi_eta.__F12__(eta)
    pc.set_transport('fp', 'fossum')
    mu = cm.mobility_p(N, T)
    pc.set_transport()
    D = mu * KB * T                                          # cm^2/s
    tau_A = 1 / (C(np.maximum(n, 1.0)) * np.maximum(n, 1.0) ** 2)
    tau_S = 1e-5 / (1 + N / 5e16)
    tau = 1 / (1 / tau_A + 1 / tau_S)
    L = np.sqrt(D * tau) * 1e4                               # um
    bgn = cm.bgn_table(N, T)
    U_fermi = KB * T * (eta + np.log(Nc))                    # E_F - E_v contribution (up to a constant): high n -> holes pushed away
    U_bgn = -bgn                                             # gap narrowing raises E_v: pulls holes in
    U = U_fermi + U_bgn
    ref = np.argmin(np.abs(z - 3.0))
    U_fermi, U_bgn, U = U_fermi - U_fermi[ref], U_bgn - U_bgn[ref], U - U[ref]
    zo = z + cm.D_STACK_UM

    fate = fates(z, tab, C, S)
    fate_rows = []
    for zo_ in (cm.D_STACK_UM, 1.70, 2.0, 2.5, 3.10, 3.5, 4.00):
        i = np.argmin(np.abs(z + cm.D_STACK_UM - zo_))
        fate_rows.append(dict(z_outer_um=float(z[i] + cm.D_STACK_UM), **{k: float(v[i]) for k, v in fate.items()}))

    rows = []
    for zz in (0.0, 0.25, 0.5, 1.0, 1.65, 2.0, 2.55, 3.0):
        i = np.argmin(np.abs(z - zz))
        rows.append(dict(z_si_um=float(z[i]), z_outer_um=float(zo[i]), N=float(N[i]), n=float(n[i]),
                         tau_auger_s=float(tau_A[i]), tau_srh_s=float(tau_S[i]), mu=float(mu[i]), L_um=float(L[i]),
                         U_meV=1e3 * float(U[i]), U_fermi_meV=1e3 * float(U_fermi[i]), U_bgn_meV=1e3 * float(U_bgn[i]),
                         phi=float(cases[0]['phi'][i])))
    out = dict(note=__doc__.split('\n')[0], T=T, S_ohmic=S, fe55_outer_um=list(cm.FE55_OUTER_UM),
               profile=rows, fates=fate_rows, cases=[{k: v for k, v in c.items() if k != 'phi'} for c in cases])
    os.makedirs(RES, exist_ok=True)
    json.dump(out, open(os.path.join(RES, 'why_pcc.json'), 'w'), indent=1)
    print('depth in Si | N | n | tau_Auger | tau_SRH | mu | L | U (fermi, bgn) | phi')
    for r in rows:
        print(f"{r['z_si_um']:4.2f} um ({r['z_outer_um']:4.2f} outer)  N {r['N']:.1e}  n {r['n']:.1e}  "
              f"tA {r['tau_auger_s']:.1e}  tS {r['tau_srh_s']:.1e}  mu {r['mu']:5.0f}  L {r['L_um']:5.2f} um  "
              f"U {r['U_meV']:6.1f} ({r['U_fermi_meV']:6.1f}, {r['U_bgn_meV']:6.1f}) meV  phi {r['phi']:.3f}")
    for c in cases:
        x = c['crossings_outer']
        print(f"{c['label']:62s} {'/'.join(f'{v:.2f}' for v in x)} um   rms {c['rms_um'] if c['rms_um'] is None else round(c['rms_um'], 3)}"
              f"   phi(0) {c['phi_at_interface']:.1e}  phi(1 um) {c['phi_1um']:.2f}")

    print('fate of a hole born at depth (outer): collected / Auger / SRH / poly contact')
    for r in fate_rows:
        print(f"  {r['z_outer_um']:.2f} um: {r['collected']:.3f} / {r['Auger']:.3f} / {r['SRH']:.3f} / {r['poly contact']:.4f}")

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 3, figsize=(16, 7.6))
    ax = axs[:, :2]
    lim = (cm.D_STACK_UM - 0.05, 6.0)
    for a in list(axs.ravel())[:5]:              # the sixth panel holds text
        a.axvline(cm.D_STACK_UM, color='0.7', lw=0.8)
        a.set_xlim(*lim)
        a.set_xlabel('depth from the outer back surface (um)')
    a = ax[0, 0]
    a.semilogy(zo, N, color='#1f5fa8', lw=2, label='phosphorus N (SIMS, then its own tail)')
    a.semilogy(zo, n, '--', color='#1f5fa8', lw=1.2, label='free electrons n (Fermi-Dirac, Mott)')
    a.set_ylabel('cm$^{-3}$'); a.set_ylim(1e14, 1e21); a.legend(fontsize=8)
    a.text(cm.D_STACK_UM + 0.05, 2e14, 'poly / Si interface', fontsize=8, color='0.4')
    a.set_title('1. The n$^+$ layer: phosphorus from the poly, too dense to deplete', fontsize=9)
    a = ax[0, 1]
    a.plot(zo, 1e3 * U, color='0.15', lw=2, label='hole potential energy U = -kT ln p$_0$')
    a.plot(zo, 1e3 * U_fermi, color='#1f5fa8', lw=1.2, label='from the doping gradient (pushes holes away from the back)')
    a.plot(zo, 1e3 * U_bgn, color='#b2452c', lw=1.2, label='from band-gap narrowing (pulls holes toward the back)')
    a.set_ylabel('meV (0 at 3 um into the Si)'); a.legend(fontsize=7.5, loc='lower right')
    a.set_title('2. Built-in force on holes: they slide toward low U', fontsize=9)
    a = ax[1, 0]
    a.semilogy(zo, tau_A, color='#1f5fa8', lw=2, label='Auger lifetime 1/(C n$^2$) (first principles)')
    a.semilogy(zo, tau_S, color='0.5', lw=1.2, label='SRH lifetime (empirical)')
    a.set_ylabel('hole lifetime (s)'); a.set_ylim(1e-12, 1e-4)
    for zz in (0.0, 1.0, 1.65, 2.55):
        i = np.argmin(np.abs(z - zz))
        a.plot(zo[i], tau[i], 'o', color='0.15', ms=4)
        a.annotate(f'L = {L[i]:.2g} um', (zo[i], tau[i]), xytext=(6, -12), textcoords='offset points', fontsize=7.5)
    a.legend(fontsize=7.5, loc='upper left')
    a.set_title('3. Hole lifetime; dots: total, with diffusion length L = sqrt(D tau)', fontsize=9)
    a = ax[1, 1]
    sty = {0: ('#1f5fa8', '-', 2.2), 1: ('#b2452c', '--', 1.2), 4: ('#7a4fb0', '-.', 1.2), 5: ('0.45', ':', 1.4),
           6: ('#2a8a5a', '--', 1.0)}
    for i, (col, ls, lw) in sty.items():
        a.plot(zo, cases[i]['phi'], ls, color=col, lw=lw, label=cases[i]['label'])
    a.plot(cm.FE55_OUTER_UM, (0.1, 0.5, 0.9), 'ko', ms=6, label='Fe-55 10/50/90 %')
    a.set_ylabel('collection probability'); a.set_ylim(-0.02, 1.02); a.legend(fontsize=7, loc='lower right')
    a.set_title('4. Collection probability, and what each piece does', fontsize=9)
    a = axs[0, 2]
    cols = {'collected': '#2a8a5a', 'Auger': '#1f5fa8', 'SRH': '0.6', 'poly contact': '#b2452c'}
    a.stackplot(zo, *[fate[k] for k in cols], colors=list(cols.values()), labels=list(cols), alpha=0.85,
                edgecolor='white', linewidth=0.4)
    a.plot(cm.FE55_OUTER_UM, (0.1, 0.5, 0.9), 'ko', ms=5, label='Fe-55 10/50/90 %')
    a.set_ylim(0, 1); a.set_ylabel('probability'); a.legend(fontsize=7.5, loc='lower right')
    a.set_title('5. Fate of a hole born at each depth (no-fit model)', fontsize=9)
    axs[1, 2].axis('off')
    txt = ['Ranking: move of the 50 % point when a piece is removed', '']
    base = cases[0]['crossings_outer'][1]
    for c in sorted(cases[1:], key=lambda c: -abs(c['crossings_outer'][1] - base)):
        txt.append(f"{c['crossings_outer'][1] - base:+.2f} um   {c['label']}")
    axs[1, 2].text(0.0, 1.0, '\n'.join(txt), va='top', fontsize=8, family='monospace', transform=axs[1, 2].transAxes)
    fig.suptitle('Why there is a partial-collection layer: holes made in the n$^+$ back layer must diffuse out before Auger kills them',
                 fontsize=10)
    fig.tight_layout()
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, 'why_pcc.png'), dpi=150)
    pc.set_bgn()


if __name__ == '__main__':
    main()
