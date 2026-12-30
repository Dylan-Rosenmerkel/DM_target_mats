"""Fully ab initio bulk pair-number tables p_n(E) for dark-matter energy deposits in Si (the general prediction; no device).

DMT_ABINITIO=1 chain (abinitio_switch.py; plan doc sec. 14): PBE loss package scissored to E_g^ab, E_g^ab(T) (G0W0 + AHC), band
tables and exact-overlap rates rebuilt with that package, EPW phonons at T, full-W screening ratio (all_XW, central model).
First pair: the computed DM first pair (dmtargets.dm_first_pair.DMSplit via si_cascade_setup: (Q, w) from the SHM DM kernel
with this chain's screened loss function, e/h sharing from the momentum-resolved pair spectrum dm_pair_split_N*.npz), heavy and
light mediator at reference m_chi = DMT_DM_MCHI (100 MeV); DMT_DM_FIRST=qsplit gives the legacy model split. Error budget per (E, n): MC binomial, model variant (|all_X - all_XW|), gap
(E_g^ab +- 1 sigma, mean of |shifts|). Validation: the same bulk model inside the device model reproduces Lewis et al. 2025
up to 6.9 eV and overshoots the mean yield by 0.09-0.14 at 7.76 eV (analyze_yield_si_device.py _abinitio).
Outputs: data/si_ionization/abinitio/p{T}K_{mode}.csv (E, p1..p20 central; Ramanathan-Kurinsky layout) and
         data/si_ionization/abinitio/pn_{T}K_abinitio.json (central, errors, eps/Fano at 150 eV, per mode and variant).
Usage: DMT_ABINITIO=1 [DMT_EG_NSIGMA=+-1] python yield_si_dm_abinitio.py [--T 135] [--events 4000]; then --combine
"""
import argparse, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
E_TABLE = np.round(np.concatenate([np.arange(1.1, 12.0, 0.1), np.arange(12.0, 50.01, 1.0)]), 3)
NMAX = 20
G = {}


def _init(T, n):
    from si_cascade_setup import Setup
    G['S'] = Setup(first='heavy'); G['T'] = T; G['n'] = n


def _task(t):
    mode, var = t
    S = G['S']
    mc = S.build(G['T'], variant=var, first=mode, seed=4000 + int(G['T']))        # common random numbers across variants
    Eg = mc.Eg
    P = np.zeros((len(E_TABLE), NMAX))
    for i, e in enumerate(E_TABLE):
        if e < Eg:
            continue
        n = np.clip(mc.pairs(float(e), G['n']), 1, NMAX)
        P[i] = np.bincount(n - 1, minlength=NMAX)[:NMAX] / len(n)
    hi = np.asarray(mc.pairs(150.0, G['n']))
    import si_cascade_setup as SC
    fp = dict(kind=type(mc.first_pair).__name__, table=os.path.basename(SC.DM_SPLIT_TABLE), mchi_MeV=SC.DM_MCHI)
    return t, dict(Eg=Eg, P=P.tolist(), eps150=float(150.0 / hi.mean()), fano150=float(hi.var() / hi.mean()), first_pair=fp)


def combine(T, events):
    od = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio'); Ti = int(round(T))
    import abinitio_switch as AB
    xs = AB.XSUF + __import__('opt_suffix').opt_suffix() + __import__('opt_suffix').ext_suffix()   # '' = central chain
    raw = {s: json.load(open(os.path.join(od, f'raw_{Ti}K{s}{xs}.json'))) for s in ('', '_p1', '_m1')}
    out = dict(note=__doc__.split('\n')[0], T=T, events=events, E=E_TABLE.tolist(), modes={},
               gap_chain='E_g +- 1 sigma with the loss-package scissor and band tables rebuilt at that gap (abinitio_switch NS)')
    for mode in ('heavy', 'light'):
        c = np.array(raw[''][f'{mode}|all_XW']['P']); x = np.array(raw[''][f'{mode}|all_X']['P'])
        gp = np.array(raw['_p1'][f'{mode}|all_XW']['P']); gm = np.array(raw['_m1'][f'{mode}|all_XW']['P'])
        e_stat = np.sqrt(c * (1 - c) / events); e_mod = np.abs(x - c); e_gap = 0.5 * (np.abs(gp - c) + np.abs(gm - c))
        e_tot = np.sqrt(e_stat ** 2 + e_mod ** 2 + e_gap ** 2)
        hdr = 'E_eV,p1..p20 (fully ab initio bulk; errors in pn_%dK_abinitio.json)' % Ti
        np.savetxt(os.path.join(od, f'p{Ti}K_{mode}{xs}.csv'), np.column_stack([E_TABLE, c]), delimiter=',', fmt='%.5g', header=hdr)
        np.savetxt(os.path.join(od, f'p{Ti}K_{mode}{xs}_err.csv'), np.column_stack([E_TABLE, e_tot]), delimiter=',', fmt='%.4g',
                   header='E_eV,total 1-sigma error on p1..p20 (stat + model variant + ab initio gap chain)')
        key = {'central': raw[''][f'{mode}|all_XW'], 'all_X': raw[''][f'{mode}|all_X'], 'gap+1s': raw['_p1'][f'{mode}|all_XW'],
               'gap-1s': raw['_m1'][f'{mode}|all_XW']}
        out['modes'][mode] = dict(p=c.tolist(), err_stat=e_stat.tolist(), err_model=e_mod.tolist(), err_gap=e_gap.tolist(),
                                  err_total=e_tot.tolist(), eps150={k: v['eps150'] for k, v in key.items()},
                                  fano150={k: v['fano150'] for k, v in key.items()}, Eg={k: v['Eg'] for k, v in key.items()})
        print(mode, 'eps150', {k: round(v['eps150'], 3) for k, v in key.items()}, 'Eg', {k: round(v['Eg'], 4) for k, v in key.items()})
    json.dump(out, open(os.path.join(od, f'pn_{Ti}K_abinitio{xs}.json'), 'w'), indent=1)


if __name__ == '__main__':
    import abinitio_switch as AB
    if not AB.ON:
        raise SystemExit('set DMT_ABINITIO=1 (this script is the no-empirical-input prediction)')
    ap = argparse.ArgumentParser(); ap.add_argument('--T', type=float, default=135.0)
    ap.add_argument('--events', type=int, default=4000); ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--combine', action='store_true', help='merge the central and +-1 sigma gap-chain runs')
    a = ap.parse_args()
    if a.combine:
        combine(a.T, a.events); raise SystemExit
    vars_ = ('all_XW', 'all_X') if AB.NS == 0 else ('all_XW',)
    tasks = [(mode, v) for mode in ('heavy', 'light') for v in vars_]
    t0 = time.time(); R = {}
    from multiprocessing import get_context
    with get_context('fork').Pool(min(a.jobs, len(tasks)), initializer=_init, initargs=(a.T, a.events)) as pool:
        for t, r in pool.imap_unordered(_task, tasks):
            R['|'.join(t)] = r; print(f'{t} {(AB.GSUF + AB.XSUF) or "central"}: Eg {r["Eg"]:.4f} eps150 {r["eps150"]:.3f} F {r["fano150"]:.3f} ({time.time() - t0:.0f} s)', flush=True)
    od = os.path.join(ROOT, 'data', 'si_ionization', 'abinitio'); os.makedirs(od, exist_ok=True)
    PSUF = __import__('opt_suffix').opt_suffix() + __import__('opt_suffix').ext_suffix()   # opt-in PAW / QP factors, cascade ext
    json.dump(R, open(os.path.join(od, f'raw_{int(round(a.T))}K{AB.GSUF}{AB.XSUF}{PSUF}.json'), 'w'))
    print(f'done ({time.time() - t0:.0f} s)')
