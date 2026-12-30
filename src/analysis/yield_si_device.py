"""Device-level prediction of the Lewis et al. (EPJC 2025, arXiv:2410.13033) SiPM photo-yield data (Hamamatsu VUV4, p-on-n, SiO2
passivation, 163/213/233 K) from the first-principles bulk cascade plus the surface physics of dmtargets.device_cascade, with an
explicit error budget. Nothing is fitted inside this script: every device parameter has a central value and a range from the
literature (PRIORS, with sources); the systematic on each prediction is the quadrature sum over parameters of the larger one-sided
shift across its range (common random numbers, so MC noise largely cancels in the shifts), plus the model-variant spread (rate
corrections, first-pair split) and MC statistics. The surface doping N_s of the p+ layer is NOT public for the VUV4: it is scanned
(NS_SCAN) and every result is reported per N_s; what N_s the data prefer is a separate, explicit statement.

Observables: Lewis p1, p2, p3 (p_n = distribution of electrons reaching the avalanche region given >= 1); data errors from their
Fig. 3 (si_yield_data.py); p3 data < 1.5e-6 (their 3-parameter fit). Also the bulk prediction (no surface, no doping, no bandpass)
at the same energies: the number for deposits inside the bulk.
Output: data/benchmarks/yield_si_device.json.   Usage: python src/analysis/yield_si_device.py [--photons 20000] [--jobs 8]
"""
import argparse, json, os, pickle, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402

PRIORS = {   # name: (central, alternative values, applies-to, source)
    'Phi_e': (3.15, (3.05, 3.25), 'all', 'Si/SiO2 electron barrier 3.1-3.25 eV incl. image-force lowering (Williams, PR 140, A569 (1965))'),
    'Phi_h': (4.6, (4.4, 4.8), 'all', 'Si/SiO2 valence-band offset 4.4-4.7 eV (Keister et al., JVST B 17, 1831 (1999))'),
    'kpar': ('free', ('conserved',), 'all', 'emission criterion: amorphous oxide E mu^2 > Phi (Ning et al. JAP 48, 286 (1977)) vs parallel momentum conserved'),
    'm_ox_e': (0.5, (0.3, 0.8), 'all', 'SiO2 conduction-band mass 0.3-0.8 m0 (step transmission)'),
    'm_ox_h': (1.0, (0.5, 5.0), 'all', 'SiO2 valence-band mass, poorly known'),
    'f_bs': (0.2, (0.0, 0.5), 'all', 'fraction of emitted carriers backscattered into Si by oxide phonons'),
    'f_ret': (0.8, (0.5, 1.0), 'all', 'emitted electrons thermalised in the oxide that fall back into Si (no barrier downwards)'),
    'reflect': ('specular', ('diffuse',), 'all', 'interface reflection of non-emitted carriers'),
    'D_x_nm': (0.5, (0.0, 1.0), 'all', 'Lewis et al. Table 1: D_x < 1 nm (VUV4)'),
    'd_scale': (1.0, (0.97, 1.03), 'le6', 'absorption length, Aspnes & Studna 1983 (<= 6 eV): 3 %'),
    'd_scale_vuv': (1.0, (0.885, 1.115), 'gt6', 'absorption length above 6 eV: RPA scaled to Aspnes, 11.5 % (si_absorption_length.json)'),
    'v_scale': (1.0, (0.95, 1.05), 'all', 'band velocities: PBE vs G0W0 kinetic-energy stretch ~5 % (ii_g0w0.json)'),
    'fc_scale': (1.0, (0.9, 1.1), 'all', 'free-carrier loss: plasmon damping hbar/tau 5-20 meV'),
    'L_nm': (100.0, (30.0, 300.0), 'all', 'decay length of the p+ doping profile'),
    'bandpass_nm': (9.0, (7.0, 11.0), 'all', 'monochromator FWHM 9 nm (Lewis et al.)'),
    'bgn': (False, (True,), 'all', 'band-gap narrowing in the p+ layer, Slotboom & de Graaff SSE 19, 857 (1976) (upper bound: apparent BGN)'),
}


def bgn_eV(N):
    """Slotboom-de Graaff band-gap narrowing (eV) at doping N (cm^-3)."""
    if N <= 1.3e17:
        return 0.0
    x = np.log(N / 1.3e17)
    return 0.009 * (x + np.sqrt(x * x + 0.5))
NS_SCAN = tuple(float(x) for x in os.environ['DEV_NS'].split(',')) if os.environ.get('DEV_NS') else (0.0, 1e18, 3e18, 1e19, 2e19, 3e19, 5e19, 1e20)
MODEL_VARIANTS = (('all_XW', 'optical'), ('all_X', 'optical'), ('all_XW', 'vertical'))
TEMPS = (163.0, 213.0, 233.0)
G = {}


def _init(photons):
    from si_cascade_setup import Setup
    from dmtargets.device_cascade import load_tables
    G['S'] = Setup(first='optical'); G['vt'], G['dt'] = load_tables(ROOT)
    # DEV_FCL: free-carrier tables; '~/work/device/fcl_abinitio_p_<T>K_w1.pkl' = the SHARED ab initio doping physics (build_fcl_abinitio.py)
    G['fcl'] = pickle.load(open(dmt_expand(os.environ.get('DEV_FCL', '~/work/device/fcl.pkl')), 'rb')); G['n'] = photons


def _task(t):
    """t = (label, dc_kw, variant, first) -> {T: [Lewis p (3), stat err (3), q0, eta, mean pairs created] per data energy}."""
    from dmtargets.device_cascade import DeviceCascade, lewis_pn
    label, kw, variant, first = t
    kw = dict(kw); soff = kw.pop('_seed', 0)                                     # '_seed': independent-noise repeat
    S = G['S']; out = {}
    for T in TEMPS:
        Tk = f'{int(T)}K'
        hws = [x['E_eV'] for x in S.data['lewis2025_pn'][Tk]]
        mc = S.build(T, variant=variant, first=first, seed=1000 + int(T) + soff,
                     Eg_shift=-(G['fcl'].bgn_at(kw.get('N_s', 0.0)) if (os.environ.get('DEV_BGN') == 'abinitio' and hasattr(G['fcl'], 'bgn_at'))
                                else bgn_eV(kw.get('N_s', 0.0))) if kw.get('bgn') else 0.0)        # common random numbers across tasks
        dc = DeviceCascade(mc, G['vt'], G['dt'], fcl=G['fcl'], seed=2000 + int(T) + soff, **kw)
        rows = []
        for hw in hws:
            ne, dg = dc.photons(hw, G['n'], return_diag=True)
            r = lewis_pn(ne); nd = max(r['n_det'], 1)
            rows.append(dict(p=r['p'], err=[float(np.sqrt(max(p * (1 - p), 1.0 / nd) / nd)) for p in r['p']], q0=r['q0'],
                             pairs_mean=float(dg['pairs'].mean()), esc_e=dg['esc_e'] / G['n'], esc_h=dg['esc_h'] / G['n']))
        out[Tk] = rows
    return label, out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--photons', type=int, default=20000); ap.add_argument('--jobs', type=int, default=8)
    a = ap.parse_args()
    central = {k: v[0] for k, v in PRIORS.items() if k != 'd_scale_vuv'}
    tasks = [('bulk', dict(central, surface=False, N_s=0.0, bandpass_nm=0.0), 'all_XW', 'optical'),
             ('bulk_bp', dict(central, surface=False, N_s=0.0), 'all_XW', 'optical')]
    for var, fp in MODEL_VARIANTS[1:]:
        tasks.append((f'bulk|{var}/{fp}', dict(central, surface=False, N_s=0.0, bandpass_nm=0.0), var, fp))
    for Ns in NS_SCAN:
        tasks.append((f'c|{Ns:g}', dict(central, N_s=Ns), 'all_XW', 'optical'))
        tasks.append((f'n|{Ns:g}', dict(central, N_s=Ns, _seed=777), 'all_XW', 'optical'))   # MC-noise reference (independent seeds)
        for k, (c, alts, _, _) in PRIORS.items():
            for v in alts:
                kk = 'd_scale' if k == 'd_scale_vuv' else k
                tasks.append((f's|{Ns:g}|{k}|{v}', dict(central, N_s=Ns, **{kk: v}), 'all_XW', 'optical'))
        for var, fp in MODEL_VARIANTS[1:]:
            tasks.append((f'm|{Ns:g}|{var}/{fp}', dict(central, N_s=Ns), var, fp))
    print(f'{len(tasks)} tasks x {len(TEMPS)} T, {a.photons} photons per point', flush=True)
    t0 = time.time(); R = {}
    from multiprocessing import get_context
    with get_context('fork').Pool(a.jobs, initializer=_init, initargs=(a.photons,)) as pool:
        for i, (lab, out) in enumerate(pool.imap_unordered(_task, tasks)):
            R[lab] = out
            if i % 10 == 0:
                print(f'{i + 1}/{len(tasks)} ({time.time() - t0:.0f} s)', flush=True)
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
    res = dict(note=__doc__.split('\n')[0], priors={k: [v[0], list(v[1]), v[2], v[3]] for k, v in PRIORS.items()}, photons=a.photons,
               raw=R, ns={})
    for Ns in NS_SCAN:
        key = f'{Ns:g}'; c = R[f'c|{key}']; chi2 = 0.0; chi2_stat = 0.0; npt = 0; rows = {}
        for T in TEMPS:
            Tk = f'{int(T)}K'; lst = []
            for i, x in enumerate(data[Tk]):
                p0 = np.array(c[Tk][i]['p']); hi6 = x['E_eV'] > 6.0
                budget = {}
                for k, (_, alts, applies, _) in PRIORS.items():
                    if (applies == 'le6' and hi6) or (applies == 'gt6' and not hi6):
                        continue
                    budget[k] = np.max([np.abs(np.array(R[f's|{key}|{k}|{v}'][Tk][i]['p']) - p0) for v in alts], axis=0)
                model = np.max([np.abs(np.array(R[f'm|{key}|{var}/{fp}'][Tk][i]['p']) - p0) for var, fp in MODEL_VARIANTS[1:]], axis=0)
                dev = np.sqrt(np.sum([b ** 2 for b in budget.values()], axis=0))
                stat = np.array(c[Tk][i]['err'])
                derr = x.get('p2_err', 0.0122)
                tot = np.sqrt(derr ** 2 + stat[1] ** 2 + dev[1] ** 2 + model[1] ** 2)
                chi2 += ((p0[1] - x['p2']) / tot) ** 2; chi2_stat += (p0[1] - x['p2']) ** 2 / (derr ** 2 + stat[1] ** 2); npt += 1
                noise = np.abs(np.array(R[f'n|{key}'][Tk][i]['p']) - p0)              # |independent repeat - central|: MC noise scale
                lst.append(dict(E=x['E_eV'], data_p2=x['p2'], mc_noise_ref=noise.tolist(), data_p2_err=derr, p=p0.tolist(), stat=stat.tolist(), dev_sys=dev.tolist(),
                                model_sys=model.tolist(), budget_p2={k: float(b[1]) for k, b in budget.items()},
                                bulk_p=R['bulk'][Tk][i]['p'], bulk_bp_p=R['bulk_bp'][Tk][i]['p'], q0=c[Tk][i]['q0'],
                                esc_e=c[Tk][i]['esc_e'], pull=float((p0[1] - x['p2']) / tot)))
            rows[Tk] = lst
        res['ns'][key] = dict(rows=rows, chi2_p2=chi2, chi2_p2_stat_only=chi2_stat, npts=npt,
                              p3_at_7p76=[r['p'][2] for T in rows for r in rows[T] if abs(r['E'] - 7.76) < 0.02])
        print(f'N_s {Ns:8.0e}: chi2(p2, full errors) {chi2:7.1f} / {npt}  (data+MC only {chi2_stat:7.1f});  p3(7.76) '
              + ' '.join(f'{v:.3f}' for v in res['ns'][key]['p3_at_7p76']), flush=True)
    bulk = {}
    for T in TEMPS:
        Tk = f'{int(T)}K'
        bulk[Tk] = []
        for i, x in enumerate(data[Tk]):
            p0 = np.array(R['bulk'][Tk][i]['p'])
            model = np.max([np.abs(np.array(R[f'bulk|{var}/{fp}'][Tk][i]['p']) - p0) for var, fp in MODEL_VARIANTS[1:]], axis=0)
            bulk[Tk].append(dict(E=x['E_eV'], p=p0.tolist(), stat=R['bulk'][Tk][i]['err'], model_sys=model.tolist(),
                                 pairs_mean=R['bulk'][Tk][i]['pairs_mean']))
    res['bulk'] = bulk
    json.dump(res, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_device' + os.environ.get('DEV_TAG', '') + '.json'), 'w'), indent=1)
    print(f'done ({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
