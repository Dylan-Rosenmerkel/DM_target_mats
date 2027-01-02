"""Ionization yield of Si vs doping (plan doc sec. 15; physics in dmtargets.doping): neutral n- and p-type Si at 1e11-1e20 /cm^3,
135 K, fully ab initio inputs (Wannier/PBE DOS and masses, ab initio loss package and gap). The depleted CCD bulk has no free
carriers and is the intrinsic case (elastic dopant scattering only), i.e. N-independent: it is the baseline row.

Per doping: Fermi level / ionized fraction (effective-mass binding screened to 0 at the Mott density), free-carrier response
(finite-T Lindhard in the ab initio background, plasmon pole), BGN (RPA), Burstein-Moss blocking, and in the cascade:
  * energy loss of hot carriers to the free-carrier gas (transfers w <= WCAP = heat; larger transfers make a new hot carrier and
    are left out of the loss) added to the phonon walk as an energy-loss-rate-equivalent emission rate;
  * screening change of the ionizing interaction, factor <|eps_val / (eps_val + d eps_fc)|^2> over the band-table (w, |q|)
    distribution of the collisions at each carrier energy (eps_val from the loss function by Kramers-Kronig on 1/eps);
  * effective gap E_g - BGN + Burstein-Moss shift (Setup.build Eg_shift: tables stay at the intrinsic gap -> the gap part is also
    given linearised with the consistent gap-chain slope d eps150 / d E_g from pn_135K_abinitio.json).
Systematic variants: hot-carrier mass (free 1.0 vs band DOS mass), free-carrier mass (DOS vs conductivity), WCAP 0.5/1.0/1.5 eV,
dopant binding (effective-mass vs measured 45 meV), BGN +-30 %.
Output: data/si_ionization/doping/doping_yield.json. Usage: DMT_ABINITIO=1 python doping_yield.py [jobs=8 events=1500]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402
import dmtargets.doping as D                               # noqa: E402

T = 135.0
NS = (1e11, 1e13, 1e15, 1e16, 1e17, 1e18, 1e19, 3e19, 1e20)
E_PROBE = (5.0, 8.0, 12.0, 20.0)
CTX = {}


def inputs():
    import dmtargets.ii_band as B
    from dmtargets.material_response import MaterialResponse
    import abinitio_switch as AB
    model = B.wannier_model(dmt_expand(os.environ.get('EPW_HOT', '~/work/epw/Si_hot')))
    dos = D.band_edges_dos(model, N=56)
    # conduction valley masses at the Delta minimum; hole bands: per-band DOS masses of the top three valence bands (no SOC)
    from dmtargets.ii_band import tb_bands, grid_frac
    recip = model['recip']; Ainv = np.linalg.inv(recip); X = np.linalg.norm(recip, axis=1)[0] / np.sqrt(3)
    zs = np.linspace(0.7, 0.95, 251) * X
    e = tb_bands(model, np.array([[0, 0, z] for z in zs]) @ Ainv)[0][:, 4]; z0 = zs[np.argmin(e)]; h = 0.01
    c = tb_bands(model, np.array([[0, 0, z0 - h], [0, 0, z0], [0, 0, z0 + h], [h, 0, z0], [-h, 0, z0]]) @ Ainv)[0][:, 4]
    ml = 1 / ((c[0] - 2 * c[1] + c[2]) / h ** 2 / D.HA); mt = 1 / ((c[3] - 2 * c[1] + c[4]) / h ** 2 / D.HA)
    kf = grid_frac(48); Ev = np.concatenate([tb_bands(model, kf[s:s + 20000])[0][:, :4] for s in range(0, len(kf), 20000)])
    vbm = Ev.max(); mh = []
    for b in (3, 2, 1):
        ee = vbm - Ev[:, b]; n = (ee <= 0.03).sum() * 2 / (len(kf) * abs(np.linalg.det(model['A'])))   # bohr^-3
        mh.append((3 * np.pi ** 2 * n) ** (2 / 3) / (2 * 0.03 / D.HA))
    m = MaterialResponse.load(dmt_expand(AB.PKG))
    qa, ea = D.eps_static_from_elf(m.q_invA, m.omega_eV, m.elf)
    return dict(dos=dos, ml=ml, mt=mt, md=(ml * mt * mt) ** (1 / 3), mc=3 / (1 / ml + 2 / mt), mh=mh, qa=qa, ea=ea, m=m,
                Eg=AB.eg(T))


def eps_val_complex(m, qq_invA, ww_eV):
    """eps(q, w) of the valence (ab initio package) from its loss function L: Re(1/eps) = 1 - (2/pi) P int w' L / (w'^2 - w^2),
    Im(1/eps) = -L (Kramers-Kronig on 1/eps, exact)."""
    q = np.asarray(m.q_invA); w = np.asarray(m.omega_eV); L = np.asarray(m.elf)
    out = np.zeros((len(qq_invA), len(ww_eV)), complex)
    dwp = np.gradient(w)
    for i, qq in enumerate(qq_invA):
        Lq = np.array([np.interp(qq, q, L[:, j]) for j in range(len(w))])
        for j, x in enumerate(ww_eV):
            den = w ** 2 - x ** 2
            ok = np.abs(w - x) > 0.6 * dwp
            re_inv = 1 - (2 / np.pi) * np.sum(np.where(ok, w * Lq / np.where(ok, den, 1.0), 0.0) * dwp)
            out[i, j] = 1.0 / (re_inv - 1j * np.interp(x, w, Lq))
    return out


def screening_factor(fc_bands, bt, variant, kind, I, Egrid):
    """F(E) = <|eps_val / (eps_val + d eps_fc)|^2> over the band-table loss histogram (w, |q|) at carrier energy E."""
    qc = 0.5 * (bt.q_edges[1:] + bt.q_edges[:-1]); wc = 0.5 * (bt.w_edges[1:] + bt.w_edges[:-1])
    qc = np.maximum(qc, 0.02); wsel = (wc >= 1.0) & (wc <= 10.0)
    ev = eps_val_complex(I['m'], qc, wc[wsel])
    fac = np.ones((len(qc), len(wc)))
    for iq, q in enumerate(qc):
        de = 0.0
        for (n_cm3, mm, gv, fr) in fc_bands:
            ch, _ = D.chi_free(q * D.BOHR, wc[wsel] / D.HA, fr * n_cm3 * D.CM3_TO_AU, mm, T, gv)
            de = de - (4 * np.pi / (q * D.BOHR) ** 2) * ch
        fac[iq, wsel] = np.abs(ev[iq]) ** 2 / np.abs(ev[iq] + de) ** 2
    H = bt.d[f'loss_{variant}_{kind}']                                     # (E_shell, w_bin, q_bin)
    F = np.array([(H[i] * fac.T).sum() / max(H[i].sum(), 1e-300) for i in range(len(bt.E_sh))])
    F = np.where([H[i].sum() > 0 for i in range(len(bt.E_sh))], F, 1.0)
    return np.interp(Egrid, bt.E_sh, F, left=F[0], right=F[-1])


def physics(N, kind, I, wcap=1.0, m_fc='dos', m_hot='free', Eb_mode='ema', bgn_scale=1.0):
    eps_inf = I['ea'][0]
    m_el = I['md'] if m_fc == 'dos' else I['mc']
    Eb, Rs, NM = D.binding_energy(N, eps_inf, I['mc'])
    if Eb_mode == 'measured':
        Eb = 0.045 * max(0.0, 1 - (N / 3.7e18) ** (1 / 3)); NM = 3.7e18
    st = D.neutral_fermi_level(N, kind, I['dos'], T, I['Eg'], Eb)
    if kind == 'n':
        nfree = st['n']; bands = [(m_el, 6, 1.0)]; m_min = sum(m ** 1.5 for m in I['mh']) ** (2 / 3)
    else:
        nfree = st['p']; w3 = np.array(I['mh']) ** 1.5; bands = [(mm, 1, f) for mm, f in zip(I['mh'], w3 / w3.sum())]
        m_min = m_el                                     # minority electron: one valley (recoil q^2 / 2 m_d)
    out = dict(N=N, kind=kind, mu_c=st['mu_c'], mu_v=st['mu_v'], n=st['n'], p=st['p'], ionized=st['ionized'], Eb=Eb, N_mott=NM)
    if nfree < 1e12:                                                       # no measurable free-carrier physics
        out.update(plasmon=0.0, ks=0.0, bgn=0.0, bm=0.0, Pfc={0: None, 1: None}, F={0: None, 1: None}); return out
    fc = D.FreeCarriers(nfree, kind, bands, T, (I['qa'], I['ea']), nw=2500, wmax_eV=3.0, nq=60)
    mu_maj = fc.mu[0]
    b = D.bgn(fc, N * st['ionized'], eps_inf, bands[0], m_min, T, NM)
    bm = max(0.0, st['mu_c']) if kind == 'n' else max(0.0, st['mu_v'])     # degenerate: carriers must be created above E_F
    Eg_grid = np.linspace(0.05, 16.0, 160)
    P = {}
    for k_hot in (0, 1):
        mh_ = 1.0 if m_hot == 'free' else None
        P[k_hot] = np.array([fc.loss_rate(E, mh_ if mh_ else I['mass_hot'][k_hot](E), wcap)[1] for E in Eg_grid])
    out.update(plasmon=fc.plasmon_eV(), ks=float(np.sqrt(max(fc.ks2, 0)) / D.BOHR), bgn=b['total'] * bgn_scale, bgn_parts=b, bm=bm,
               Pfc_E=Eg_grid.tolist(), Pfc={k: v.tolist() for k, v in P.items()},
               fc_bands=[(nfree, mm, gv, fr) for (mm, gv, fr) in bands])
    return out


def cascade(ph, events, seed=5):
    from si_cascade_setup import Setup
    S = CTX['S']; I = CTX['I']
    shift = -ph['bgn'] + ph['bm'] if ph.get('Pfc_E') else 0.0
    mc = S.build(T, variant='all_XW', first='heavy', seed=seed, Eg_shift=shift)
    if ph.get('Pfc_E'):
        g = mc._grid
        for k in (0, 1):
            hw = mc._hw_walk[k] if k in mc._hw_walk else np.full(len(g), mc.hw)
            Pk = np.interp(g, ph['Pfc_E'], ph['Pfc'][k])                   # eV/s
            mc._rate_em[k] = mc._rate_em[k] + Pk / np.maximum(hw, 1e-3)     # same energy-loss rate in phonon-size quanta
            F = screening_factor(ph['fc_bands'], S.bt, mc.band_variant, k, I, g)
            mc._rate_ee[k] = mc._rate_ee[k] * F
            ph.setdefault('F_at', {})[str(k)] = {str(E): float(np.interp(E, g, F)) for E in (2.5, 3.0, 4.0, 6.0)}
    n150 = np.asarray(mc.pairs(150.0, events))
    res = dict(eps150=150.0 / n150.mean(), eps150_err=150.0 * n150.std() / np.sqrt(events) / n150.mean() ** 2, Eg_shift=shift)
    for E in E_PROBE:
        n = np.asarray(mc.pairs(E, 2 * events)); res[f'n{E:g}'] = float(n.mean())
        res[f'p{E:g}'] = np.bincount(n, minlength=8)[:8].astype(float) / len(n)
        res[f'p{E:g}'] = res[f'p{E:g}'].tolist()
    return res


def _task(args):
    N, kind, var = args
    kw = dict(var[1])
    ph = physics(N, kind, CTX['I'], **kw)
    r = cascade(ph, CTX['events'])
    ph.pop('fc_bands', None)
    return (N, kind, var[0]), dict(physics=ph, yield_=r)


def main():
    Dd = dict(jobs=8, events=1500)
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); Dd[k] = type(Dd[k])(v)
    import abinitio_switch as AB
    assert AB.ON, 'set DMT_ABINITIO=1'
    t0 = time.time()
    I = inputs()
    from si_cascade_setup import Setup
    S = Setup(first='heavy')
    mc0 = S.build(T, variant='all_XW', first='heavy', seed=5)
    I['mass_hot'] = {k: (lambda E, k=k: float(np.interp(E, mc0._grid, mc0.mass[k]))) for k in (0, 1)}
    CTX.update(I=I, S=S, events=Dd['events'])
    print(f"inputs ({time.time() - t0:.0f} s): ml {I['ml']:.3f} mt {I['mt']:.3f} m_d {I['md']:.3f} m_c {I['mc']:.3f} holes {np.round(I['mh'], 3)} "
          f"eps_inf {I['ea'][0]:.2f} Eg {I['Eg']:.4f}", flush=True)
    variants = [('central', {})]
    sysv = [('wcap0.5', dict(wcap=0.5)), ('wcap1.5', dict(wcap=1.5)), ('mhot_band', dict(m_hot='band')), ('mfc_cond', dict(m_fc='cond')),
            ('Eb_meas', dict(Eb_mode='measured')), ('bgn+30', dict(bgn_scale=1.3)), ('bgn-30', dict(bgn_scale=0.7))]
    tasks = [(N, kind, v) for N in NS for kind in ('n', 'p') for v in variants]
    tasks += [(N, kind, v) for N in (1e18, 1e19, 1e20) for kind in ('n', 'p') for v in sysv]
    base = cascade(dict(), Dd['events'])
    print(f"intrinsic / depleted: eps150 {base['eps150']:.3f} +- {base['eps150_err']:.3f}  " +
          ' '.join(f"<n>({E:g}) {base[f'n{E:g}']:.3f}" for E in E_PROBE), flush=True)
    R = {'intrinsic_depleted': base}
    # forked workers must not share one lazily-read zip handle (BadZipFile 'overlapped entries'): materialise the tables
    if hasattr(S.bt.d, 'files'):
        S.bt.d = {k: S.bt.d[k] for k in S.bt.d.files}
    from multiprocessing import get_context
    with get_context('fork').Pool(Dd['jobs']) as pool:
        for key, r in pool.imap_unordered(_task, tasks):
            ph, y = r['physics'], r['yield_']
            R['|'.join(f'{x:g}' if isinstance(x, float) else str(x) for x in key)] = r
            print(f"{key[1]} {key[0]:.0e} {key[2]:9s}: ion {ph['ionized']:.3f} EF {1e3 * (ph['mu_c'] if key[1] == 'n' else ph['mu_v']):6.0f} meV "
                  f"plasmon {1e3 * ph['plasmon']:5.0f} meV BGN {1e3 * ph['bgn']:4.0f} BM {1e3 * ph['bm']:3.0f} | eps150 {y['eps150']:.3f} "
                  + ' '.join(f"<n>({E:g}) {y[f'n{E:g}']:.3f}" for E in E_PROBE) + f"  ({time.time() - t0:.0f} s)", flush=True)
    od = os.path.join(ROOT, 'data', 'si_ionization', 'doping'); os.makedirs(od, exist_ok=True)
    import abinitio_switch as AB
    xs = AB.XSUF + __import__('opt_suffix').opt_suffix()   # '' for the central chain: name unchanged
    pf = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', f'pn_135K_abinitio{AB.XSUF}.json')
    pn = json.load(open(pf if os.path.exists(pf) else os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', 'pn_135K_abinitio.json')))
    e = pn['modes']['heavy']['eps150']; Eg = pn['modes']['heavy']['Eg']
    slope = (e['gap+1s'] - e['gap-1s']) / (Eg['gap+1s'] - Eg['gap-1s'])
    R['note'] = __doc__.split('\n')[0]; R['deps150_dEg_gapchain'] = slope
    json.dump(R, open(os.path.join(od, f'doping_yield{xs}.json'), 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    print(f'consistent gap-chain slope d eps150/dEg = {slope:.3f}; done ({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
