"""Baseline for the low-energy ionization work (2026-12-15): how far the Ramanathan & Kurinsky (PRD 102, 063026, 2020) Si table
p100K is from the measured near-threshold yield, and where. This is the error the first-principles model has to remove.

Compares the p100K table (CCDarkSens / pysimdamicm, 100 K) and, when present, the current CascadeELF table with
  * Lewis et al. 2025 (arXiv:2410.13033, SiPMs, 163-233 K): p1, p2 at 3.3-7.75 eV
  * mean quantum yield eta(E): Canfield 1998 (300 K), Korde 1987 (300 K), Lewis 2025 (163 K)
  * skipper-CCD pair energies: Rodrigues 2020 (5.9 keV, 123 K), Botti 2022 (99-150 eV, 130 K)
Usage: python src/analysis/yield_rk_baseline.py [--table path.csv|.dat ...]
Output: data/benchmarks/yield_rk_baseline.json, latex/figures/Y_rk_baseline.png
"""
import argparse, json, os
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DATA = os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')
RK = os.path.join(ROOT, 'data', 'si_ionization', 'p100K_lewis2025.csv')   # see load_table: the RK columns are kept as rk_*


def load_table(path):
    """p_n(E) table: first column E (eV), then p_1..p_20 (rows normalised). Accepts the tab-delimited RK .dat or csv."""
    a = np.loadtxt(path, delimiter=',' if path.endswith('.csv') else None)
    E, p = a[:, 0], a[:, 1:]
    s = p.sum(1, keepdims=True)
    return E, np.where(s > 0, p / np.maximum(s, 1e-300), 0.0)


def moments(E, p, e):
    n = np.arange(1, p.shape[1] + 1)
    pe = np.array([np.interp(e, E, p[:, j]) for j in range(p.shape[1])])
    pe = pe / max(pe.sum(), 1e-300)
    mean = float((n * pe).sum())
    return dict(p1=float(pe[0]), p2=float(pe[1]), p3=float(pe[2]), eta=mean, var=float((n ** 2 * pe).sum() - mean ** 2))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--table', nargs='*', default=[])
    a = ap.parse_args()
    d = json.load(open(DATA))
    tables = {}
    rk_dat = os.environ.get('RK_P100K', '')
    for cand in [rk_dat, '/pool/software/damicm/src/pysimdamicm/pysimdamicm/data/p100K.dat',
                 os.path.join(os.environ.get('CCD', ''), 'src', 'data', 'p100K.dat')]:
        if cand and os.path.exists(cand):
            tables['RK p100K'] = load_table(cand); break
    for t in a.table:
        tables[os.path.basename(t)] = load_table(t)
    if not tables:
        raise SystemExit('no p100K table found: set RK_P100K=<path to p100K.dat>')

    out = dict(note=__doc__.split('\n')[0], tables=list(tables), lewis=[], eta=[], skipper=[])
    for T, rows in d['lewis2025_pn'].items():
        for r in rows:
            row = dict(T=T, E=r['E_eV'], data_p2=r['p2'], data_eta=r['eta'])
            for lab, (E, p) in tables.items():
                m = moments(E, p, r['E_eV'])
                row[f'{lab}:p2'] = m['p2']; row[f'{lab}:eta'] = m['eta']
            out['lewis'].append(row)
    for src, pts in d['eta_vs_E'].items():
        for e, eta in pts:
            row = dict(src=src, E=e, data_eta=eta)
            for lab, (E, p) in tables.items():
                row[f'{lab}:eta'] = moments(E, p, e)['eta'] if e <= E.max() else None
            out['eta'].append(row)
    for s in d['skipper']:
        row = dict(ref=s['ref'], E=s['E_eV'], data_eps=s['eps_eV'])
        for lab, (E, p) in tables.items():
            e = float(np.mean(s['E_eV'])) if isinstance(s['E_eV'], list) else s['E_eV']
            row[f'{lab}:eps'] = (e / moments(E, p, e)['eta']) if e <= E.max() else 'table ends at %.0f eV' % E.max()
        out['skipper'].append(row)

    # summary: near-threshold p2 residuals per table (Lewis, E >= 4.5 eV where p2 is measurable)
    out['summary'] = {}
    for lab in tables:
        r = [(x[f'{lab}:p2'] - x['data_p2']) for x in out['lewis'] if x['E'] >= 4.5]
        q = [(x[f'{lab}:p2'] / max(x['data_p2'], 1e-3)) for x in out['lewis'] if x['E'] >= 4.5]
        out['summary'][lab] = dict(p2_rms_vs_lewis=float(np.sqrt(np.mean(np.square(r)))), p2_mean_resid=float(np.mean(r)),
                                   p2_ratio_median=float(np.median(q)), p2_ratio_range=[float(min(q)), float(max(q))])
    os.makedirs(os.path.join(ROOT, 'data', 'benchmarks'), exist_ok=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_rk_baseline.json'), 'w'), indent=1)
    print(json.dumps(out['summary'], indent=1))
    for r in out['skipper']:
        print(r)

    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 12, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    cols = {'163K': '#2a6fdb', '213K': '#7a4fd0', '233K': '#d9622b'}
    for T, rows in d['lewis2025_pn'].items():
        ax[0].plot([r['E_eV'] for r in rows], [r['p2'] for r in rows], 'o', color=cols.get(T, 'k'), ms=7, label=f'Lewis 2025, {T}')
    Eg = np.linspace(3, 8, 200); ls = ['-', '--', ':', '-.']
    for i, (lab, (E, p)) in enumerate(tables.items()):
        ax[0].plot(Eg, [moments(E, p, e)['p2'] for e in Eg], 'k', ls=ls[i % 4], lw=2, label=lab)
        ax[1].plot(Eg, [moments(E, p, e)['eta'] for e in Eg], 'k', ls=ls[i % 4], lw=2, label=lab)
    mk = dict(zip(d['eta_vs_E'], 'sD^v<>'))
    for src, pts in d['eta_vs_E'].items():
        ax[1].plot(*np.array(pts).T, mk[src], ms=5, mfc='none', label=src.replace('_', ' '))
    ax[0].set_xlabel('photon energy (eV)'); ax[0].set_ylabel('$p_2$ (probability of exactly 2 pairs)')
    ax[1].set_xlabel('photon energy (eV)'); ax[1].set_ylabel(r'mean pairs per photon $\eta$')
    ax[0].legend(frameon=False, fontsize=9); ax[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    os.makedirs(os.path.join(ROOT, 'latex', 'figures'), exist_ok=True)
    fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'Y_rk_baseline.png'), dpi=160)


if __name__ == '__main__':
    main()
