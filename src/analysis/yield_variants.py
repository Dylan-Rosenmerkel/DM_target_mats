"""Near-threshold yield: every model improvement against the measured Si data, and the narrow-gap physics on SrSn2As2
(items a-f of docs/theory/yield_model_next.md; run by queue 26). All at the round-6 calibration D = 7.65e8 eV/cm (refits: yield_fit_v7).

Si models (photon comparison with Lewis 2025, data/benchmarks/si_yield_data.json):
  base            random-k ionization rate, JDOS first pair (round 6, the current default)
  kc              + momentum-conserving threshold (constant |M|^2)                                          [step 2]
  kc_vert         + vertical first pair (photons create it by a k-conserving transition)                     [a]
  kcC_vert        momentum-conserving threshold with the screened-Coulomb |M|^2 (q0 = 0.5 1/A) + vertical    [c]
  kcC_vert_loss   + momentum-conserving energy loss per ionization near threshold                            [d]
  kcC_vert_loss_T + discrete phonon quanta with absorption at 163 K (the Lewis temperature)                  [e]
  kcC_dm_light / kcC_dm_heavy: first pair from dark-matter momentum transfers (light / heavy mediator)       [b]
SrSn2As2 (E_g 47 meV, hw 30 meV): continuous phonon loss vs discrete quanta at 4 K and 140 K [e]; + q-resolved first pair if its
full-grid bands exist (~/work/ii/SrSn2As2_newmat_bands_N16.npz) [b].
Output: data/benchmarks/yield_variants.json, latex/figures/yield_variants.png
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.material_response import MaterialResponse       # noqa: E402
from dmtargets.ionization import CascadeELF                    # noqa: E402
from dmtargets.ii_kspace import phase_space, suppression, rate_factor, loss_table, load_factor   # noqa: E402
from dmtargets.first_pair import QSplit                        # noqa: E402
from yield_fit_v2 import load                                  # noqa: E402

N_EV = int(os.environ.get('N_EVENTS', 6000))
D = 7.65e8
OUT = os.path.join(ROOT, 'data', 'benchmarks', 'yield_variants.json')
II = dmt_expand('~/work/ii')


def stats(n):
    n = np.asarray(n)
    return dict(p1=float((n == 1).mean()), p2=float((n == 2).mean()), p3=float((n >= 3).mean()), eta=float(n.mean()),
                fano=float(n.var() / max(n.mean(), 1e-12)))


def si_inputs():
    from ase.build import bulk
    d = np.load(os.path.join(II, 'Si_bands_N24.npz'))
    E, nv = d['E'], int(d['nval'])
    recip = 2 * np.pi * bulk('Si', 'diamond', a=5.431).cell.reciprocal()
    Eg = 1.16
    vbm, cbm = E[..., :nv].max(), E[..., nv:].min()
    Ec, Eh = E[..., nv:] - cbm, vbm - E[..., :nv]
    cache = os.path.join(II, 'Si_coulomb_q0.5.npz')
    if not os.path.exists(cache):
        t = time.time()
        ps = phase_space(Ec, Eh, de=0.025, emax=4.0, recip=recip, q0=0.5)
        s = suppression(ps, Eg=Eg, Emax=Eg + 4.0, smooth=0.06)
        f = rate_factor(s)
        E1, wg, cdf = loss_table(ps, Eg, e1_max=2.5)
        np.savez(cache, E=s['E'], f_e=f[0][1], f_h=f[1][1], r_e=s['r_e'], r_h=s['r_h'], E1=E1, wg=wg, cdf_e=cdf[0], cdf_h=cdf[1])
        print(f'Si Coulomb phase space + loss table: {time.time() - t:.0f} s', flush=True)
    c = np.load(cache)
    fC = {0: (c['E'], c['f_e']), 1: (c['E'], c['f_h'])}
    lt = (c['E1'], c['wg'], {0: c['cdf_e'], 1: c['cdf_h']})
    f0 = load_factor(json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'ii_si.json'))))
    return E, nv, recip, Eg, f0, fC, lt


def si_builders():
    """{variant: builder(D) -> CascadeELF} for Si (shared with yield_fit_si.py)."""
    PKG = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
    m, d = MaterialResponse.load(PKG), load('Si')
    E, nv, recip, Eg, f0, fC, lt = si_inputs()
    vert = QSplit(E, nv, Eg, mode='vertical', seed=11)
    light = QSplit(E, nv, Eg, recip=recip, mode='light', seed=12)
    heavy = QSplit(E, nv, Eg, mode='heavy', seed=13)

    def mk(Dv, **kw):
        return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, Dv, d['V'], 2.329, seed=7, effective_mass=True, **kw)
    return {'base': lambda Dv: mk(Dv), 'kc': lambda Dv: mk(Dv, ii_factor=f0), 'kc_vert': lambda Dv: mk(Dv, ii_factor=f0, first_pair=vert),
            'kcC_vert': lambda Dv: mk(Dv, ii_factor=fC, first_pair=vert),
            'kcC_vert_loss': lambda Dv: mk(Dv, ii_factor=fC, first_pair=vert, loss_table=lt),
            'kcC_vert_loss_T': lambda Dv: mk(Dv, ii_factor=fC, first_pair=vert, loss_table=lt, discrete_phonons=True, T_K=163.0),
            'kcC_dm_light': lambda Dv: mk(Dv, ii_factor=fC, first_pair=light, loss_table=lt),
            'kcC_dm_heavy': lambda Dv: mk(Dv, ii_factor=fC, first_pair=heavy, loss_table=lt)}


def run_si(res):
    models = {k: b(D) for k, b in si_builders().items()}
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
    lew = data['lewis2025_pn']
    LE = sorted({r['E_eV'] for rows in lew.values() for r in rows if r['E_eV'] > 4.5})
    P2 = {E_: np.mean([r['p2'] for rows in lew.values() for r in rows if r['E_eV'] == E_]) for E_ in LE}
    ETA = {E_: np.mean([r['eta'] for rows in lew.values() for r in rows if r['E_eV'] == E_]) for E_ in LE}
    grid = np.round(np.arange(1.5, 10.01, 0.25), 3)
    res['si'] = dict(lewis_E=LE, lewis_p2=[float(P2[e]) for e in LE], lewis_eta=[float(ETA[e]) for e in LE], grid=grid.tolist(), models={})
    for name, mc in models.items():
        t = time.time()
        at = {f'{e:g}': stats(mc.pairs(e, N_EV)) for e in LE}
        cur = [stats(mc.pairs(e, N_EV // 3)) for e in grid]
        hi = stats(mc.pairs(150.0, N_EV // 3))
        rms_p2 = float(np.sqrt(np.mean([(at[f'{e:g}']['p2'] - P2[e]) ** 2 for e in LE])))
        rms_eta = float(np.sqrt(np.mean([(at[f'{e:g}']['eta'] - ETA[e]) ** 2 for e in LE])))
        res['si']['models'][name] = dict(at_lewis=at, curve_p2=[c['p2'] for c in cur], curve_eta=[c['eta'] for c in cur],
                                         eps_150=150.0 / hi['eta'], fano_150=hi['fano'], rms_p2_vs_lewis=rms_p2, rms_eta_vs_lewis=rms_eta)
        print(f'Si {name:18s} rms p2 {rms_p2:.3f}  rms eta {rms_eta:.3f}  eps150 {150.0 / hi["eta"]:.3f}  fano {hi["fano"]:.3f}  ({time.time() - t:.0f} s)',
              flush=True)
        json.dump(res, open(OUT, 'w'), indent=1)


def run_narrow(res, ws='~/work/dmchain/SrSn2As2/newmat', tag='SrSn2As2_newmat'):
    ws = dmt_expand(ws)
    io = json.load(open(os.path.join(ws, 'ionization.json')))
    Eg, hw = float(io['E_gap_eV']), float(io['hw_ph_eV'])
    rho = json.load(open(os.path.join(ws, 'structure_relaxed.json')))['density_g_cm3']
    from dmtargets.ionization import extend_dos
    dd = dict(np.load(os.path.join(ws, 'dos_target_x.npz')))
    Ec, gc = extend_dos(dd['Ec'], dd['gc'], float(dd['e_complete_c']), emax=60.0)
    gv = np.interp(Ec, dd['Ev'], dd['gv'], right=0.0)
    pk = [f for f in os.listdir(ws) if f.endswith('_lq.mrp.h5')][0]
    m = MaterialResponse.load(os.path.join(ws, pk))
    kw = {}
    fb = os.path.join(II, f'{tag}_bands_N16.npz')
    if os.path.exists(fb):
        b = np.load(fb)
        kw['light'] = QSplit(b['E'], int(b['nval']), Eg, recip=b['recip'], mode='light', seed=21)
        kw['heavy'] = QSplit(b['E'], int(b['nval']), Eg, mode='heavy', seed=22)
        fj = os.path.join(ROOT, 'data', 'benchmarks', f'ii_{tag}.json')
        kw['kc'] = load_factor(json.load(open(fj))) if os.path.exists(fj) else None

    def mk(**k):
        return CascadeELF(m, Ec, gv, Ec, gc, Eg, hw, D, float(dd['volume_A3']), rho, seed=9, effective_mass=True, **k)
    models = {'continuous': mk(), 'discrete_4K': mk(discrete_phonons=True, T_K=4.0), 'discrete_140K': mk(discrete_phonons=True, T_K=140.0)}
    if 'light' in kw:
        models['discrete_4K_kc_dm_light'] = mk(discrete_phonons=True, T_K=4.0, ii_factor=kw['kc'], first_pair=kw['light'])
        models['discrete_4K_kc_dm_heavy'] = mk(discrete_phonons=True, T_K=4.0, ii_factor=kw['kc'], first_pair=kw['heavy'])
    Es = np.round(Eg * np.array([1.5, 2, 3, 4, 6, 8, 12, 20]), 4)
    res['narrow'] = dict(material=tag, Eg_eV=Eg, hw_eV=hw, E_eV=Es.tolist(), models={})
    for name, mc in models.items():
        t = time.time()
        cur = [stats(mc.pairs(e, N_EV // 3)) for e in Es]
        hi = stats(mc.pairs(2.0, N_EV // 3))
        res['narrow']['models'][name] = dict(p_ge2=[c['p2'] + c['p3'] for c in cur], eta=[c['eta'] for c in cur], eps_2eV=2.0 / hi['eta'],
                                             fano_2eV=hi['fano'])
        print(f'{tag} {name:26s} eps(2 eV) {2.0 / hi["eta"]:.4f}  fano {hi["fano"]:.3f}  P(n>=2) at 2/4/8 Eg: '
              f'{[round(cur[i]["p2"] + cur[i]["p3"], 3) for i in (1, 3, 5)]}  ({time.time() - t:.0f} s)', flush=True)
        json.dump(res, open(OUT, 'w'), indent=1)


def plot(res):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.2))
    si = res.get('si')
    cols = dict(base='#6b6b6b', kc='#2a78d6', kc_vert='#1baf7a', kcC_vert='#eb6834', kcC_vert_loss='#8e44ad', kcC_vert_loss_T='#222222',
                kcC_dm_light='#d4a017', kcC_dm_heavy='#a0522d')
    if si:
        for k, v in si['models'].items():
            a1.plot(si['grid'], v['curve_p2'], color=cols.get(k, 'k'), lw=1.2, ls='--' if 'dm' in k else '-', label=k)
        a1.plot(si['lewis_E'], si['lewis_p2'], 'o', color='#2a78d6', mfc='white', label='Lewis 2025 (mean 163-233 K)')
        a1.set_xlim(3, 8.2); a1.set_ylim(0, 1); a1.set_xlabel('E (eV)'); a1.set_ylabel('$p_2$'); a1.set_title('(a) Si: second pair', fontsize=8, loc='left')
    nr = res.get('narrow')
    if nr:
        x = np.array(nr['E_eV']) / nr['Eg_eV']
        for k, v in nr['models'].items():
            a2.plot(x, v['p_ge2'], marker='.', lw=1.2, label=k)
        a2.set_xscale('log'); a2.set_xlabel('E / E$_g$'); a2.set_ylabel('P(n $\\geq$ 2)'); a2.set_title(f"(b) {nr['material']}: phonon quanta", fontsize=8, loc='left')
    for ax in (a1, a2):
        ax.grid(color='#e4e4e0', lw=0.5); ax.tick_params(labelsize=7); ax.legend(fontsize=5, frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'yield_variants.png'), dpi=160)


if __name__ == '__main__':
    res = json.load(open(OUT)) if os.path.exists(OUT) and os.environ.get('RESUME') else {}
    which = sys.argv[1:] or ['narrow', 'si']
    if 'narrow' in which:
        run_narrow(res)
    if 'si' in which:
        run_si(res)
    plot(res)
