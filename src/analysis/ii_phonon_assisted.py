"""Phonon-assisted impact ionization of Si in second-order perturbation theory, against the collision broadening of the chain.

Physics (2026-12-19). A hot carrier s (energy e_s) emits or absorbs a phonon (branch nu, quantum hw) into a virtual state m and the
virtual state ionizes. Energy is conserved overall, so the energy available to the ionization is E' = e_s -+ hw, while e_m is off
shell by Delta = E' - e_m. With incoherent intermediate states (no cross terms between different m),

    Gamma2(s) = sum_{nu,+-} sum_m |g_ms|^2 (N + 1/2 +- 1/2) / Delta_m^2  x  Gamma_ii(m; E'),

where Gamma_ii(m; E') is the exact impact-ionization rate of the Bloch state m (its own plane-wave pair densities, umklapp sum,
loss function of the chain) with energy conservation at E' instead of e_m. With the factorised coupling |g_ms|^2 = a_s a_m already
used for the full-band walk landing rule (paper Eq. G1) and a_m uniform within the carrier kind, the on-shell normalisation
(2 pi / hbar) sum_m |g_ms|^2 delta(E' - e_m) = Gamma_ph(s) gives

    Gamma2(s) = sum_{+-} Gamma_ph^{+-}(e_s) hbar / (2 pi D(E')) sum_m Gamma_ii(m; E') / (E' - e_m)^2,   |E' - e_m| > gamma_c,

the sum over m running over all states of the carrier kind (D = states per eV, same grid). |Delta| < gamma_c is the resonant part,
i.e. real phonon emission followed by ionization, which the cascade already follows as two events. The chain instead convolves the
loss function with a Lorentzian of HWHM gamma (truncated at 5 gamma): Gamma_brd(s) = int L(x) Gamma_ii(s; e_s + x) dx, i.e. the
virtual state keeps the momentum of s and the bath may supply energy. The wings of that Lorentzian have the same form as Gamma2 with
m = s (control 'qp'), so  zeta(E) = [Gamma_on + Gamma2_off] / Gamma_brd  isolates (i) momentum relaxation by the phonon and
(ii) exact energy conservation. zeta multiplies the chain's ionization rate in the cascade (stage 'cascade').

Neglected and carried as brackets: interference between intermediate states and between the two time orderings; the ordering in
which one of the three final carriers emits the phonon (bounded by the ratio of band-edge to hot-carrier phonon rates); the phonon
quantum in the final-state energy (<= 65 meV); exchange, PAW and full-W factors are common to numerator and denominator.

Stages
  offshell : GPAW 20^3 states (as ii_band_exact.py), per state the exact rate on an offset grid x in [-XMAX, XMAX] (Gamma_ii(s; e_s+x))
             -> data/benchmarks/ii_offshell_N{N}{TAG}.npz            (8 cores, ~2 h)
  cascade  : zeta tables from the npz + the cascade's EPW phonon rates and the chain's gamma, then eps and F at 150 eV and 1 keV for
             each variant with common random numbers -> data/si_ionization/abinitio/ii_pa_135K{tag}.json   (~15 min)
Usage: python src/analysis/ii_phonon_assisted.py offshell [--nk 20] [--per-shell 10] [--jobs 8]
       python src/analysis/ii_phonon_assisted.py cascade [T=135] [events=40000] [jobs=7]
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]

XMAX = 2.0           # eV, offset window of the off-shell rates
SHELL = 0.125        # eV, sampling shells of carrier energy
EMAX_S = 9.0         # eV, highest sampled carrier energy (virtual states up to E' + XMAX for E' <= 7)
HBAR_EVS = 6.582119569e-16
P = {}               # shared with forked workers


# ------------------------------------------------------------------------------------------------------------- stage offshell
def offshell_rate(args):
    import ii_band_exact as X
    g = X.G; kind, i0, b0 = args
    nv = g['nv']; bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
    Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
    n0 = bands[b0]; e0 = Ek[i0, b0]; c0 = g['C'][i0][n0].astype(np.complex128); m0 = g['M'][i0]; off = g['off']
    L = g['loss']; nq = len(L.q); dw = L.dw; S = int(round(XMAX / dw)); nwh = int(round((L.w[-1] + XMAX) / dw)) + 2
    H = np.zeros((nq, nwh))
    wmin = L.w[np.argmax(L.W.max(0) > 0)]
    for j in range(len(g['kf'])):
        w = e0 - Ek[j]
        sel = w + XMAX >= wmin
        if not sel.any():
            continue
        qf = g['kf'][i0] - g['kf'][j]
        imgs = qf[None, :] + g['G0s']; Qn = np.linalg.norm(imgs @ g['recip'], axis=1)
        rho2 = np.zeros((len(imgs), len(bands)))
        Cj = g['C'][j][bands]
        for t, sh in enumerate(g['G0s']):
            mm = m0 - sh
            ok = np.all(np.abs(mm) < off, axis=1)
            col = g['lut'][j, mm[ok, 0] + off, mm[ok, 1] + off, mm[ok, 2] + off]
            good = col >= 0
            rho2[t] = np.abs(np.conj(Cj[:, col[good]]) @ c0[ok][good]) ** 2
        kern = np.where(Qn > 1e-9, 4 * np.pi / np.maximum(Qn, 1e-12) ** 2 * g['dV'], 16 * np.pi ** 2 * g['qc']) / (2 * np.pi) ** 3
        qq = np.where(Qn > 1e-9, Qn, 0.5 * g['qc'])
        c = (kern[:, None] * rho2)[:, sel].ravel()
        q = np.repeat(qq[:, None], sel.sum(), 1).ravel(); ww = np.repeat(w[sel][None, :], len(imgs), 0).ravel()
        # bilinear deposit in (log q, w) exactly as Loss.__call__ interpolates, on the w grid shifted by -XMAX
        xq = np.clip(np.log(np.maximum(q, L.q[0])), L.lq[0], L.lq[-1])
        iq = np.clip(np.searchsorted(L.lq, xq) - 1, 0, nq - 2); tq = (xq - L.lq[iq]) / (L.lq[iq + 1] - L.lq[iq])
        y = (ww + XMAX) / dw; keep = (y >= 0) & (y < nwh - 1)
        iw = y.astype(int); tw = y - iw
        for a_, wq in ((0, 1 - tq), (1, tq)):
            for b_, wwt in ((0, 1 - tw), (1, tw)):
                np.add.at(H, (iq[keep] + a_, iw[keep] + b_), (c * wq * wwt)[keep])
    # R(x_s) = sum H[iq, i] W[iq, i + s - 2S], s = 0..2S: w_h = -XMAX + i dw and x = -XMAX + s dw, so W index = (w_h + x) / dw
    W = L.W; nw = W.shape[1]
    # Rc: the same with the pair energy w_h + x <= e0 (the scattered carrier ends at or above its band edge, i.e. no energy from the
    # bath); used when the scattered carrier is the virtual state (its real final energy is e_f - x >= 0 <=> w_h <= e0 - x)
    R = np.zeros(2 * S + 1); Rc = np.zeros(2 * S + 1)
    for s in range(2 * S + 1):
        lo = max(0, 2 * S - s); hi = min(nwh, nw + 2 * S - s)
        if hi > lo:
            prod = np.sum(H[:, lo:hi] * W[:, lo + s - 2 * S:hi + s - 2 * S], axis=0)
            R[s] = prod.sum()
            xs = -XMAX + s * dw; ic = int(np.floor((e0 - xs + XMAX) / dw + 1e-9)) + 1      # last allowed w_h index + 1
            Rc[s] = prod[:max(0, min(hi, ic) - lo)].sum()
    return kind, int(b0), float(e0), 2 * R / X.AU_T, 2 * Rc / X.AU_T


def stage_offshell(a):
    import ii_band_exact as X
    import yield_si_temperature as Y
    import abinitio_switch as AB
    t0 = time.time()
    X.setup(a.nk, a.gmax, AB.eg(163.0, Y.eg_varshni))                  # identical to ii_band_exact.py (same chain, same bands)
    g = X.G; nv = g['nv']
    print(f'GPAW N={a.nk}: {len(g["kf"])} k ({time.time() - t0:.0f} s)', flush=True)
    rng = np.random.default_rng(19)
    centres = np.arange(SHELL / 2, EMAX_S, SHELL)
    tasks, dos = [], {}
    hedges = np.arange(0.0, EMAX_S + XMAX + 1e-9, 0.01)
    for kind in (0, 1):
        bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
        Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
        dos[kind] = np.histogram(Ek.ravel(), hedges)[0]
        for Es in centres:
            cand = np.argwhere(np.abs(Ek - Es) < SHELL / 2)
            if len(cand):
                for i0, b0 in cand[rng.choice(len(cand), min(a.per_shell, len(cand)), replace=False)]:
                    tasks.append((kind, int(i0), int(b0), int(len(cand))))
    print(f'{len(tasks)} states', flush=True)
    from multiprocessing import get_context
    res = []
    with get_context('fork').Pool(a.jobs) as pool:
        for i, r in enumerate(pool.imap(offshell_rate, [t[:3] for t in tasks], chunksize=2)):
            res.append(r)
            if i % 40 == 0:
                print(f'{i}/{len(tasks)} ({time.time() - t0:.0f} s)', flush=True)
    x = np.arange(-XMAX, XMAX + 1e-9, g['loss'].dw)
    out = os.path.join(ROOT, 'data', 'benchmarks', f'ii_offshell_N{a.nk}{AB.TAG if AB.ON else ""}.npz')
    np.savez_compressed(out, x=x, kind=np.array([r[0] for r in res]), band=np.array([r[1] for r in res]),
                        E=np.array([r[2] for r in res]), R=np.array([r[3] for r in res]), Rc=np.array([r[4] for r in res]),
                        n_shell=np.array([t[3] for t in tasks]), shell=SHELL, dos_edges=hedges, dos_0=dos[0], dos_1=dos[1],
                        nk=len(g['kf']), Eg=float(g['cbm'] - g['vbm'] + g['scissor']))
    print('wrote', out, f'({time.time() - t0:.0f} s)', flush=True)


# -------------------------------------------------------------------------------------------------------------- zeta tables
def zeta_tables(npz, ph, gam, Egrid, gc_scale=1.0, coupling='uniform', xcut=XMAX, Eg=1.149, f1='uniform'):
    """Per kind: shell means on Egrid of Gamma_on, Gamma_brd (chain Lorentzian), Gamma2_off (second order, momentum-relaxed),
    Gamma_qp_off (same formula with m = s); zeta = (on + 2_off) / brd and zeta_qp = (on + qp_off) / brd.
    ph[kind] = (E, Gamma_em, Gamma_ab, hw) of the cascade at T; gam[kind] = chain HWHM (eV)."""
    x = npz['x']; dx = x[1] - x[0]; out = {}
    for kind in (0, 1):
        sel = npz['kind'] == kind
        E = npz['E'][sel]; R = npz['R'][sel]; Rc = npz['Rc'][sel]; nsh = npz['n_shell'][sel]
        centres = np.round(E / SHELL - 0.5).astype(int)
        cnt = np.bincount(centres, minlength=int(EMAX_S / SHELL) + 2)
        wst = nsh / cnt[centres]                                         # each sampled state stands for n_shell / n_sampled states
        de = npz['dos_edges']; cum = np.concatenate([[0], np.cumsum(npz[f'dos_{kind}'])])
        # states per eV, averaged over one sampling shell (the 0.01-eV histogram is mostly empty on coarse grids)
        DW = 2 * SHELL
        D = lambda e: (np.interp(np.asarray(e) + DW / 2, de, cum) - np.interp(np.asarray(e) - DW / 2, de, cum)) / DW
        Ep, em, ab, hw = ph[kind]
        g = gam[kind]; gc = gc_scale * g
        # chain Lorentzian on the x grid (HWHM g, truncated at 5 g, normalised)
        Lz = np.where(np.abs(x) <= 5 * g, 1 / (x ** 2 + g ** 2), 0.0); Lz /= Lz.sum()
        i0 = int(np.argmin(np.abs(x)))
        on_s = R[:, i0]; brd_s = R @ Lz
        wing = np.where((np.abs(x) > gc) & (np.abs(x) <= xcut), 1 / np.maximum(np.abs(x), 1e-12) ** 2, 0.0) * dx   # 1/x^2 dx outside the core
        if coupling == 'phonon':          # |g_ms|^2 = a_s a_m with a_m ~ Gamma_ph(e_m) / D(e_m) (rate-weighted, Eq. G1 form)
            a_m = np.interp(E, Ep, em + ab) / np.maximum(D(E), 1e-9)
        else:
            a_m = np.ones_like(E)
        rows = dict(E=[], on=[], brd=[], pa=[], qp=[], n=[])
        for Ec in Egrid:
            m = np.abs(E - Ec) < SHELL / 2
            if m.sum() < 1:
                continue
            Gem = np.interp(Ec, Ep, em); Gab = np.interp(Ec, Ep, ab); hq = np.interp(Ec, Ep, hw)
            pa = 0.0
            for Gph, Epr in ((Gem, Ec - hq), (Gab, Ec + hq)):
                Delta = Epr - E                                          # all sampled virtual states m
                ok = (np.abs(Delta) > gc) & (np.abs(Delta) <= xcut)
                # Gamma_ii(m; E') = R_m(x = E' - e_m): interpolate each state's off-shell curve at its own Delta
                fi = np.clip((Delta[ok] - x[0]) / dx, 0, len(x) - 1.001); ii = fi.astype(int); tt = fi - ii
                Rm = R[ok, ii] * (1 - tt) + R[ok, ii + 1] * tt
                aE = (np.interp(Epr, Ep, em + ab) / max(D(Epr), 1e-9)) if coupling == 'phonon' else 1.0
                ssum = np.sum(wst[ok] * a_m[ok] * Rm / Delta[ok] ** 2) / aE
                pa += Gph * HBAR_EVS / (2 * np.pi) * ssum / max(D(Epr), 1e-9)
            # second ordering: the scattered primary (final energy e_f1 in [0, Ec - Eg]) emits/absorbs the phonon while off shell;
            # its matrix elements are those of s with the final-state energy shifted, i.e. the wing of R_s, weighted by Gamma_ph(e_f1)
            ef = np.linspace(0.02, max(Ec - Eg, 0.03), 24) if f1 == 'uniform' else np.array([max(Ec - Eg, 0.03)])
            Gf1 = float(np.mean(np.interp(ef, Ep, em + ab)))
            own = HBAR_EVS / (2 * np.pi) * np.mean(Rc[m] @ wing)      # energy-conserving wing (no energy from the bath)
            pa += Gf1 * own
            qp = (Gem + Gab) * own + Gf1 * own
            rows['E'].append(float(Ec)); rows['on'].append(float(on_s[m].mean())); rows['brd'].append(float(brd_s[m].mean()))
            rows['pa'].append(float(pa)); rows['qp'].append(float(qp)); rows['n'].append(int(m.sum()))
        r = {k: np.array(v) for k, v in rows.items()}
        r['zeta'] = (r['on'] + r['pa']) / np.maximum(r['brd'], 1e-30)
        r['zeta_qp'] = (r['on'] + r['qp']) / np.maximum(r['brd'], 1e-30)
        r['zeta_nobrd'] = r['on'] / np.maximum(r['brd'], 1e-30)
        out[kind] = r
    return out


def boot_zeta(npz, ph, gam, Egrid, nboot=50, seed=3, Eg=1.149):
    """Bootstrap over sampled states (within each shell) of the central zeta."""
    rng = np.random.default_rng(seed); Z = {0: [], 1: []}
    n = len(npz['E'])
    for _ in range(nboot):
        idx = []
        for kind in (0, 1):
            for c in np.unique(np.round(npz['E'][npz['kind'] == kind] / SHELL - 0.5).astype(int)):
                sel = np.where((npz['kind'] == kind) & (np.round(npz['E'] / SHELL - 0.5).astype(int) == c))[0]
                idx += list(rng.choice(sel, len(sel), replace=True))
        idx = np.array(idx)
        sub = dict(npz); sub.update({k: npz[k][idx] for k in ('kind', 'band', 'E', 'R', 'Rc', 'n_shell')})
        t = zeta_tables(sub, ph, gam, Egrid, Eg=Eg)
        for kind in (0, 1):
            if len(t[kind]['E']):
                Z[kind].append(np.interp(Egrid, t[kind]['E'], t[kind]['zeta']))
    return {k: (np.std(np.array(v), axis=0) if v else np.full(len(Egrid), np.nan)) for k, v in Z.items()}


# ------------------------------------------------------------------------------------------------------------- stage cascade
D = dict(T=135.0, events=40000, events_hi=10000, jobs=7, seed=7, first='vertical', nk=20, test=0)
ZT = {}


def apply_zeta(mc, z, hi=6.9, taper_to=8.0):
    g = mc._grid
    for kind in (0, 1):
        E, Z = z[kind]
        f = np.interp(g, E, Z)                                            # held flat below the first shell
        t = np.clip((g - hi) / (taper_to - hi), 0, 1); f = np.where(g > hi, np.interp(hi, E, Z) * (1 - t) + t, f)
        mc._rate_ee[kind] = mc._rate_ee[kind] * np.clip(f, 0.02, 50.0)


def casc_task(args):
    name, E, ne = args
    from si_cascade_setup import Setup
    mc = Setup().build(D['T'], variant='all_XW', first=D['first'], seed=D['seed'])
    if name != 'central':
        apply_zeta(mc, ZT[name])
    N = np.asarray(mc.pairs(E, ne), float)
    mN = N.mean(); F = N.var(ddof=1) / mN
    rng = np.random.default_rng(1); bs = [N[i].var(ddof=1) / N[i].mean() for i in (rng.integers(0, ne, ne) for _ in range(100))]
    return dict(variant=name, E=E, events=ne, eps=float(E / mN), eps_err=float(E * N.std(ddof=1) / np.sqrt(ne) / mN ** 2),
                fano=float(F), fano_err=float(np.std(bs, ddof=1)), N=N.astype(np.int16).tolist() if ne <= 0 else None)


def stage_cascade(kv):
    for k, v in kv.items():
        D[k] = type(D[k])(v) if k in D else v
    import abinitio_switch as AB
    from si_cascade_setup import Setup, CASC_EXT
    assert CASC_EXT, 'set DMT_CASC_EXT as in the final chain'
    t0 = time.time()
    f = os.path.join(ROOT, 'data', 'benchmarks', f'ii_offshell_N{D["nk"]}{AB.TAG if AB.ON else ""}.npz')
    npz = dict(np.load(f))
    mc = Setup().build(D['T'], variant='all_XW', first=D['first'], seed=D['seed'])
    ph = {k: (mc._grid, np.asarray(mc._rate_em[k]), np.asarray(mc._rate_ab[k]), np.asarray(mc._hw_walk[k])) for k in (0, 1)}
    bt = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', f'ii_band_tables{AB.TAG}.json')))
    gam = {k: float(bt['gamma'][f'{int(D["T"])}K_{k}']) for k in (0, 1)}
    print('chain gamma (eV):', gam, flush=True)
    Egrid = np.arange(1.3125, 6.95, SHELL); Eg = float(mc.Eg)
    zt = lambda **kw: zeta_tables(npz, ph, gam, Egrid, Eg=Eg, **kw)
    tabs = dict(pa=zt(), pa_gc_half=zt(gc_scale=0.5), pa_gc_double=zt(gc_scale=2.0), pa_coupling=zt(coupling='phonon'),
                pa_xcut1=zt(xcut=1.0), pa_f1hi=zt(f1='top'))
    err = boot_zeta(npz, ph, gam, Egrid, Eg=Eg)
    c = tabs['pa']
    for k in (0, 1):
        print(f'kind {k}:  E  on  brd  pa_off  qp_off  zeta(+-boot)  zeta_qp  zeta_nobrd', flush=True)
        for i, e in enumerate(c[k]['E']):
            if i % 4 == 0:
                print(f"  {e:5.2f} {c[k]['on'][i]:.2e} {c[k]['brd'][i]:.2e} {c[k]['pa'][i]:.2e} {c[k]['qp'][i]:.2e}  "
                      f"{c[k]['zeta'][i]:.3f}+-{np.interp(e, Egrid, err[k]):.3f}  {c[k]['zeta_qp'][i]:.3f}  {c[k]['zeta_nobrd'][i]:.3f}", flush=True)
    # orderings in which one of the two created carriers (near the band edges) takes the phonon: bounded by their phonon rate
    # (0.1-0.5 eV) relative to that of the hot carrier
    bound = {k: float(np.mean(np.interp([0.1, 0.3, 0.5], ph[k][0], ph[k][1] + ph[k][2])) /
                      np.mean(np.interp([2.0, 3.0, 4.0], ph[k][0], ph[k][1] + ph[k][2]))) for k in (0, 1)}
    print('final-state ordering bound (band-edge / hot phonon rate):', bound, flush=True)
    ZT.update({n: {k: (t[k]['E'], t[k]['zeta']) for k in (0, 1)} for n, t in tabs.items()})
    ZT['qp_control'] = {k: (c[k]['E'], c[k]['zeta_qp']) for k in (0, 1)}
    ZT['no_broadening'] = {k: (c[k]['E'], c[k]['zeta_nobrd']) for k in (0, 1)}
    names = ['central', 'pa', 'pa_gc_half', 'pa_gc_double', 'pa_coupling', 'pa_xcut1', 'pa_f1hi', 'qp_control', 'no_broadening']
    tasks = [(n, 150.0, D['events']) for n in names] + [(n, 1000.0, D['events_hi']) for n in ('central', 'pa')]
    from multiprocessing import get_context
    with get_context('fork').Pool(D['jobs']) as pool:
        rows = pool.map(casc_task, tasks, chunksize=1)
    for E in (150.0, 1000.0):
        cr = next(r for r in rows if r['variant'] == 'central' and r['E'] == E)
        for r in rows:
            if r['E'] == E:
                print(f"E={E:6.0f} {r['variant']:14s} eps {r['eps']:.4f}+-{r['eps_err']:.4f}  F {r['fano']:.4f}+-{r['fano_err']:.4f}"
                      f"  deps {r['eps'] - cr['eps']:+.4f}  dF {r['fano'] - cr['fano']:+.4f}", flush=True)
    tag = AB.XSUF + __import__('opt_suffix').opt_suffix() + (('_x' + '-'.join(CASC_EXT)) if CASC_EXT else '')
    js = lambda t: {str(k): {kk: (vv.tolist() if hasattr(vv, 'tolist') else vv) for kk, vv in t[k].items()} for k in (0, 1)}
    out = dict(note=__doc__.split('\n')[0], T=D['T'], gamma=gam, shell=SHELL, xmax=XMAX, final_state_bound=bound,
               zeta_boot_err={str(k): err[k].tolist() for k in (0, 1)}, Egrid=Egrid.tolist(),
               tables={n: js(t) for n, t in tabs.items()}, rows=[{k: v for k, v in r.items() if k != 'N'} for r in rows])
    f = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio', f"ii_pa_{int(D['T'])}K{tag}{'_test' if D['test'] else ''}.json")
    json.dump(out, open(f, 'w'), indent=1); print('wrote', f, f'({time.time() - t0:.0f} s)')


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'cascade':
        stage_cascade(dict(a.split('=', 1) for a in sys.argv[2:]))
        return
    ap = argparse.ArgumentParser()
    ap.add_argument('stage', choices=['offshell'])
    ap.add_argument('--nk', type=int, default=20); ap.add_argument('--per-shell', type=int, default=10)
    ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--gmax', type=float, default=3.5)
    ap.add_argument('--check', action='store_true', help='small grid: compare R(x=0) with ii_band_exact.rate on a few states')
    a = ap.parse_args()
    if a.check:
        import ii_band_exact as X
        import yield_si_temperature as Y
        import abinitio_switch as AB
        X.setup(a.nk, a.gmax, AB.eg(163.0, Y.eg_varshni)); g = X.G; nv = g['nv']
        for kind in (0, 1):
            bands = list(range(nv, 18)) if kind == 0 else list(range(0, nv))
            Ek = (g['E'][:, bands] - g['cbm']) if kind == 0 else (g['vbm'] - g['E'][:, bands])
            for Es in (2.0, 3.5, 5.0):
                i0, b0 = np.argwhere(np.abs(Ek - Es) < 0.3)[0]
                t = time.time(); k_, b_, e0, R, Rc = offshell_rate((kind, int(i0), int(b0))); t1 = time.time() - t
                ref = X.rate((kind, int(i0), int(b0)))[2]; x = np.arange(-XMAX, XMAX + 1e-9, g['loss'].dw)
                print(f'kind {kind} E {e0:.3f}: R(0) {R[np.argmin(abs(x))]:.4e} exact {ref:.4e} ratio {R[np.argmin(abs(x))] / max(ref, 1e-30):.5f}'
                      f'  R(-0.5) {np.interp(-0.5, x, R):.3e} R(+0.5) {np.interp(0.5, x, R):.3e}  ({t1:.1f} s)', flush=True)
        return
    stage_offshell(a)


if __name__ == '__main__':
    main()
