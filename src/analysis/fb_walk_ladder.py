"""Full-band walk vs the energy-only cascade: the validation ladder of dmtargets.fullband_walk (registry item 15).

Steps (each switches on one physics effect; same central chain, 135 K, all_XW, common random numbers per step):
  0  ii=cascade ph=shell landing=uniform final=cascade   walk mechanics only: must equal CascadeELF
  1  ii=shell                                           exact N20 shell-mean ii rate below E_fb
  2  + final=exact                                       exact ii final states (primary state, pair Q and w, S(Q,w,f) split)
  3  + ph=state                                          per-state, mode-resolved EPW phonon rates (uniform landing)
  4  + landing=micro                                     microreversible landing
  5  + ii=state                                          per-state exact ii rates  = the full-band model
  5u  step 5 with uniform landing                        (the usual full-band MC choice; violates detailed balance)
  6   step 5 + k-resolved photon first pair              (vertical transitions with |p_vc|^2; explicit k memory, no boost)
Observables: eps and F at 150 eV (heavy-mediator DM first pair; photon table ends at 12 eV), <n> and P(n>=2) for photons at 3.5-10 eV, <n> for heavy-mediator DM at
5-20 eV; plus the cascade itself (reference).
Inputs: $DMT_WORK/fullband/fb_ii_N20{TAG}.npz (fb_ii_states.py), EPW run Si_hot/run_hot_fbN20 (eph_fb_N20).
Output: data/si_ionization/fb_walk_ladder.json
Usage: DMT_ABINITIO=1 python src/analysis/fb_walk_ladder.py [N=20 jobs=8 n150=1500 nlow=20000 steps=0,1,2,3,4,5,5u,6]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

STEPS = {'0': dict(ii='cascade', ph='shell', landing='uniform', final='cascade'),
         '1': dict(ii='shell', ph='shell', landing='uniform', final='cascade'),
         '2': dict(ii='shell', ph='shell', landing='uniform', final='exact'),
         '3': dict(ii='shell', ph='state', landing='uniform', final='exact'),
         '4': dict(ii='shell', ph='state', landing='micro', final='exact'),
         '5': dict(ii='state', ph='state', landing='micro', final='exact'),
         '5u': dict(ii='state', ph='state', landing='uniform', final='exact'),
         '6': dict(ii='state', ph='state', landing='micro', final='exact', first_k=True)}
E_PH = [3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 7.76, 8.5, 10.0]
E_DM = [5.0, 7.0, 10.0, 14.0, 20.0]
G = {}


def hw_modes():
    f = dmt_expand('$DMT_WORK/epw/Si_hot/matdyn/si.freq.gp')
    return np.clip(np.loadtxt(f)[:, 1:], 0, None).mean(0) * 1.23984e-4


def build(step, first, seed):
    import si_yield_model as M
    import si_cascade_setup as SC
    from dmtargets.fullband_walk import FullBandWalk
    S = M._setup('optical' if first == 'optical' else 'heavy')
    mc = S.build(135.0, variant='all_XW', first=first, seed=seed)
    if step == 'cascade':
        return mc, None
    run = dmt_expand(f'$DMT_WORK/epw/Si_hot/run_hot_fbN{G["N"]}')
    import abinitio_switch as AB
    qpm = None
    if AB.QPBANDS:                                            # G0W0 bands: fb_ii file is QP (ii_band_exact.setup); scale EPW rates
        from dmtargets.qp_bands import qp_maps
        qpm = qp_maps()
    fb = FullBandWalk(mc, G['fb_npz'], os.path.join(run, 'linewidth.elself.1.000K'), os.path.join(run, 'linewidth.elself.135.000K'),
                      hw_modes(), SC.DM_SPLIT_TABLE, T=135.0, epw_klist=dmt_expand(f'$DMT_WORK/fullband/fb_klist_N{G["N"]}.txt'),
                      seed=seed + 1, qp_maps=qpm, **STEPS[step])
    return mc, fb


def task(step):
    t0 = time.time(); out = dict(step=step, cfg=STEPS.get(step, 'CascadeELF'))
    mc, fb = build(step, 'optical', 7)
    gen = mc if fb is None else fb
    out['photon'] = {}
    for E in E_PH:
        x = np.asarray(gen.pairs(E, G['nlow']))
        out['photon'][str(E)] = dict(mean=float(x.mean()), err=float(x.std() / np.sqrt(len(x))), p2plus=float((x >= 2).mean()),
                                     p3plus=float((x >= 3).mean()))
    mc2, fb2 = build(step, 'heavy', 9)
    gen2 = mc2 if fb2 is None else fb2
    # eps and F at 150 eV with the heavy-mediator DM first pair, as si_eps_vs_E (production eps_inf). The photon table
    # (si_optical_split, transitions up to E_e + E_h = 12 eV) does not reach a 150 eV photon: OpticalSplit would rescale its single
    # top entry (2026-12-18 finding; ladders before this date used that unphysical split, e.g. a 133 eV 'hole').
    n = np.asarray(gen2.pairs(150.0, G['n150'])); m = n.mean()
    out['eps150'] = float(150.0 / m); out['eps150_err'] = float(150.0 / m ** 2 * n.std() / np.sqrt(len(n)))
    out['F150'] = float(n.var() / m); out['first150'] = 'heavy'
    out['dm_heavy'] = {}
    for E in E_DM:
        x = np.asarray(gen2.pairs(E, G['nlow'] // 2))
        out['dm_heavy'][str(E)] = dict(mean=float(x.mean()), err=float(x.std() / np.sqrt(len(x))))
    if fb is not None:
        out['stats'] = fb.stats; out['split_fallback'] = fb.n_split_fallback / max(fb.n_split, 1); out['epw_check'] = fb.epw_check
    out['time_s'] = time.time() - t0
    return step, out


def table_task(t):
    """p_n table on the shipped DM energy grid (yield_si_dm_abinitio.E_TABLE) for one (mediator, generator): 'cascade' (CascadeELF /
    CascadeExt of this chain) or '5' (the full-band model). Same seed convention as yield_si_dm_abinitio (4000 + T)."""
    mode, step = t
    from yield_si_dm_abinitio import E_TABLE, NMAX
    t0 = time.time()
    mc, fb = build(step, mode, 4000 + 135)
    gen = mc if fb is None else fb
    P = np.zeros((len(E_TABLE), NMAX))
    for i, e in enumerate(E_TABLE):
        if e < mc.Eg:
            continue
        n = np.clip(np.asarray(gen.pairs(float(e), G['events'])), 1, NMAX)
        P[i] = np.bincount(n - 1, minlength=NMAX)[:NMAX] / len(n)
    hi = np.asarray(gen.pairs(150.0, G['n150']), float)
    r = dict(P=P.tolist(), Eg=float(mc.Eg), eps150=float(150.0 / hi.mean()), fano150=float(hi.var() / hi.mean()), time_s=time.time() - t0)
    if fb is not None:
        r['stats'] = fb.stats; r['epw_check'] = fb.epw_check
    return f'{mode}|{"walk" if step != "cascade" else "cascade"}', r


def main():
    D = dict(N=20, jobs=8, n150=1500, nlow=20000, steps='0,1,2,3,4,5,5u,6', table=0, events=6000)
    for tok in sys.argv[1:]:
        k, v = tok.split('=', 1); D[k] = type(D[k])(v)
    import abinitio_switch as AB
    G.update(N=D['N'], n150=D['n150'], nlow=D['nlow'], fb_npz=dmt_expand(f'$DMT_WORK/fullband/fb_ii_N{D["N"]}{AB.TAG}.npz'))
    if D['table']:
        # 2026-12-18: full p_n tables, walk (step 5) and cascade, heavy and light mediator: the full-band model enters the p_n
        # budget as the central below E_fb (pn_error_budget.py); output rawwalk_{T}K{chain suffixes}_N{N}.json
        import opt_suffix as OS
        G['events'] = D['events']
        from multiprocessing import get_context
        res = {}
        with get_context('fork').Pool(min(D['jobs'], 4)) as pool:
            for key, r in pool.imap_unordered(table_task, [(m, s) for m in ('heavy', 'light') for s in ('cascade', '5')]):
                res[key] = r; print(f"{key:14s} eps150 {r['eps150']:.3f} F {r['fano150']:.3f} ({r['time_s']:.0f} s)", flush=True)
        od = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio')
        op = os.path.join(od, f'rawwalk_135K{AB.GSUF}{AB.XSUF}{OS.opt_suffix()}{OS.ext_suffix()}_N{D["N"]}.json')
        json.dump(dict(note='p_n tables: full-band walk (step 5) vs cascade, fb_walk_ladder.py table=1', N=D['N'], tag=AB.TAG,
                       events=D['events'], fb_npz=G['fb_npz'], **res), open(op, 'w'), default=float)
        print('wrote', op)
        return
    tasks = ['cascade'] + D['steps'].split(',')
    from multiprocessing import get_context
    res = {}
    with get_context('fork').Pool(min(D['jobs'], len(tasks))) as pool:
        for step, r in pool.imap_unordered(task, tasks):
            res[step] = r
            print(f"{step:8s} eps150 {r['eps150']:.3f}+-{r['eps150_err']:.3f} F {r['F150']:.3f} | <n> 4.5 {r['photon']['4.5']['mean']:.3f} "
                  f"7.76 {r['photon']['7.76']['mean']:.3f} | DM 10 {r['dm_heavy']['10.0']['mean']:.3f} ({r['time_s']:.0f} s)", flush=True)
    import opt_suffix as OS                                   # PAW / cascade-ext runs get their own file (2026-12-18)
    op = os.path.join(ROOT, 'data', 'si_ionization', f'fb_walk_ladder_N{D["N"]}{AB.TAG}{OS.opt_suffix()}{OS.ext_suffix()}.json')
    json.dump(dict(note=__doc__.split('\n')[0], N=D['N'], tag=AB.TAG, results=res), open(op, 'w'), indent=1, default=float)
    print('wrote', op)


if __name__ == '__main__':
    main()
