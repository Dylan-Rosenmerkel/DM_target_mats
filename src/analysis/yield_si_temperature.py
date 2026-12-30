"""Temperature-dependent near-threshold ionization yield of Si with first-principles electron-phonon rates and nothing fitted
(docs/theory/ionization_fp_plan_2026-12-15.md, step 2).

For each temperature T written by dft/Si_epw/run_si_epw_hot.sh (linewidth.elself.<T>K):
  * phonon emission/absorption tables for electrons and holes from EPW (dmtargets.eph.epw_energy_tables)
  * band gap E_g(T) from the Varshni fit of Alex et al. 1996 used by Ramanathan & Kurinsky: Eg0 1.1692 eV, a 4.9e-4 eV/K, b 655 K
  * CascadeELF with the loss-function impact ionization, the screened-Coulomb momentum-conserving factor and loss table, discrete
    phonons with absorption at T, and the first pair split by excitation: vertical (photons), light and heavy mediator (dark matter)
Outputs
  data/benchmarks/yield_si_temperature.json   p2/eta at the Lewis 2025 energies and temperatures (163/213/233 K), eta vs Canfield
                                              (300 K), eps and Fano at 150 eV, per T and first-pair mode
  data/si_ionization/p{T}K_fp_{mode}.csv      p_n(E) tables, E = 1.1-50 eV, n = 1..20 (Ramanathan-Kurinsky layout, rows sum to 1)
Usage: python src/analysis/yield_si_temperature.py [--temps 100,163,300] [--events 4000] [--table-events 1500] [--jobs 4]
Needs: $DMT_WORK/yield_univ/Si_dosx.npz (yield_dos_ext.py), $DMT_WORK/ii/Si_bands_N24.npz (ii_si.py bands), the Si loss package
($DMT_WORK/dmchain/Si/darkelf_recipe), $DMT_WORK/epw/Si_hot (EPW_HOT overrides).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import argparse, glob, json, os, re, sys, time
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_temperature.json')
TABDIR = os.path.join(ROOT, 'data', 'si_ionization')
E_TABLE = np.round(np.concatenate([np.arange(1.1, 12.0, 0.05), np.arange(12.0, 50.01, 0.25)]), 3)


def eg_varshni(T):
    return 1.1692 - 4.9e-4 * T ** 2 / (T + 655.0)


def epw_inputs():
    from dmtargets.eph import epw_energy_tables
    WE = dmt_expand(os.environ.get('EPW_HOT', '~/work/epw/Si_hot'))
    files = {float(re.search(r'elself\.([0-9]+(?:\.[0-9]*)?)K', f).group(1)): f for f in glob.glob(os.path.join(WE, 'linewidth.elself.*K'))}
    if not files:
        raise SystemExit(f'no linewidth.elself.*K in {WE}: run dft/Si_epw/run_si_epw_hot.sh first')
    ef = float(re.search(r'fermi_energy=([-0-9.]+)', open(os.path.join(WE, 'epw2.in')).read()).group(1))
    vbm, cbm = (float(x) for x in re.findall(r'highest occupied, lowest unoccupied level \(ev\):\s+([-0-9.]+)\s+([-0-9.]+)',
                                               open(os.path.join(WE, 'nscf.out')).read())[-1])
    hw = np.clip(np.loadtxt(os.path.join(WE, 'matdyn', 'si.freq.gp'))[:, 1:], 0, None).mean(0) * 1.23984e-4
    cold = files[min(files)]

    def tables(T):
        Tf = min(files, key=lambda t: abs(t - T))
        return Tf, epw_energy_tables(cold, files[Tf], hw, Tf, vbm - ef, cbm - ef, de=0.05, emax=8.0)
    return sorted(t for t in files if t > 1.5), tables


def stats(n):
    n = np.asarray(n)
    return dict(p1=float((n == 1).mean()), p2=float((n == 2).mean()), p3=float((n >= 3).mean()), eta=float(n.mean()),
                fano=float(n.var() / max(n.mean(), 1e-12)))


def run_T(args):
    T, n_ev, n_tab = args
    from yield_variants import si_inputs
    from yield_fit_v2 import load
    from dmtargets.ionization import CascadeELF
    from dmtargets.material_response import MaterialResponse
    from dmtargets.first_pair import QSplit
    temps, tables = epw_inputs()
    Tf, tab = tables(T)
    Eg = eg_varshni(Tf)
    E, nv, recip, _, f0, fC, lt = si_inputs()
    m = MaterialResponse.load(dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'))
    d = load('Si')
    modes = {'vertical': QSplit(E, nv, Eg, mode='vertical', seed=11), 'light': QSplit(E, nv, Eg, recip=recip, mode='light', seed=12),
             'heavy': QSplit(E, nv, Eg, mode='heavy', seed=13)}
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
    res = dict(T_K=Tf, Eg_eV=Eg, modes={})
    for mode, fp in modes.items():
        t0 = time.time()
        mc = CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, 7.65e8, d['V'], 2.329, seed=int(Tf) + 7,
                        effective_mass=True, ii_factor=fC, first_pair=fp, loss_table=lt, discrete_phonons=True, T_K=Tf,
                        phonon_rates={k: tab[k] for k in (0, 1)})
        r = dict()
        if mode == 'vertical':                                        # photon data: compare at this T
            lew = data['lewis2025_pn'].get(f'{int(round(Tf))}K')
            if lew:
                r['lewis'] = [dict(E=x['E_eV'], data_p2=x['p2'], data_eta=x['eta'], **stats(mc.pairs(x['E_eV'], n_ev))) for x in lew]
                sel = [x for x in r['lewis'] if x['E'] >= 4.5]
                r['lewis_p2_rms'] = float(np.sqrt(np.mean([(x['p2'] - x['data_p2']) ** 2 for x in sel])))
            if abs(Tf - 300) < 1:
                r['canfield'] = [dict(E=e, data_eta=eta, **stats(mc.pairs(e, n_ev // 2))) for e, eta in data['eta_vs_E']['Canfield1998_300K']]
        hi = stats(mc.pairs(150.0, n_ev // 2))
        r['eps_150'], r['fano_150'] = 150.0 / hi['eta'], hi['fano']
        P = np.zeros((len(E_TABLE), 20))
        for i, e in enumerate(E_TABLE):
            if e < Eg:
                continue
            n = np.clip(mc.pairs(float(e), n_tab), 1, 20)
            P[i] = np.bincount(n - 1, minlength=20)[:20] / len(n)
        np.savetxt(os.path.join(TABDIR, f'p{int(round(Tf))}K_fp_{mode}.csv'), np.column_stack([E_TABLE, P]), delimiter=',', fmt='%.5g')
        r['seconds'] = time.time() - t0
        res['modes'][mode] = r
        print(f'T={Tf:g} K {mode}: eps150 {r["eps_150"]:.3f} fano {r["fano_150"]:.3f} '
              f'lewis p2 rms {r.get("lewis_p2_rms", float("nan")):.3f} ({r["seconds"]:.0f} s)', flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--temps', default=''); ap.add_argument('--events', type=int, default=4000)
    ap.add_argument('--table-events', type=int, default=1500); ap.add_argument('--jobs', type=int, default=4)
    a = ap.parse_args()
    temps, _ = epw_inputs()
    if a.temps:
        temps = [float(x) for x in a.temps.split(',')]
    os.makedirs(TABDIR, exist_ok=True)
    from multiprocessing import Pool
    with Pool(min(a.jobs, len(temps))) as pool:
        res = pool.map(run_T, [(T, a.events, a.table_events) for T in temps])
    out = dict(note=__doc__.split('\n')[0], eg_model='Varshni (Alex 1996)', results={f'{r["T_K"]:g}': r for r in res})
    json.dump(out, open(OUT, 'w'), indent=1)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
