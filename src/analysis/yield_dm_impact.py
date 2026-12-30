"""What the ionization-yield model does to dark-matter-electron scattering rates in the 1-4 e- bins of a Si skipper-CCD
(docs/theory/ionization_fp_plan_2026-12-15.md, deliverable 6).

dR/domega from the Si loss function (the chain's DarkELF-recipe package, dmtargets.rates formula, SHM halo), folded with p_n(omega):
    R_n = int domega dR/domega p_n(omega),   n = 1..4,
for the Ramanathan-Kurinsky p100K table and for any other p_n table given (e.g. data/si_ionization/p163K_fp_light.csv, the
first-principles tables of yield_si_temperature.py, whose first pair is resolved by mediator). Deposits above the table's last energy
(50 eV) are reported as a fraction but not binned (they give n >~ 13).
Usage: python src/analysis/yield_dm_impact.py [--table LABEL=path ...] [--mediators heavy,light]
Output: data/benchmarks/yield_dm_impact.json, latex/figures/Y_dm_impact.png
"""
try:
    from dmtargets.paths import expand as dmt_expand
except ImportError:
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import argparse, json, os, sys
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
PKG = os.environ.get('SI_PKG', '~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
MASSES_MEV = np.geomspace(0.5, 100.0, 24)


def dR_domega(elf, mchi, rhoT_gcc, mediator, w_grid):
    """dR/domega [events / (kg yr eV)] for sigma_e = 1 cm^2 (same normalisation as dmtargets.rates.scatter_rate_per_sigma)."""
    from dmtargets import constants as C
    from dmtargets.halo import eta as eta_shm
    from dmtargets.rates import F_DM
    mu = mchi * C.m_e / (mchi + C.m_e); vmax = C.vE + C.vesc
    out = np.zeros_like(w_grid)
    ok = w_grid < 0.5 * mchi * vmax ** 2
    if not ok.any():
        return out
    q = np.geomspace(max(w_grid[ok][0] / vmax, 1e-3), 2 * mchi * vmax, 500)
    Q, W = np.meshgrid(q, w_grid[ok], indexing='ij')
    vm = W / Q + Q / (2 * mchi)
    integrand = Q ** 3 * F_DM(Q, mediator) ** 2 * elf(Q, W) * eta_shm(vm.ravel()).reshape(vm.shape)
    inner = np.trapezoid(integrand, q, axis=0)                     # per omega
    rhoT = rhoT_gcc * C.gram / C.cm ** 3
    out[ok] = C.rho_chi * C.cm ** 2 / (mchi * rhoT * mu ** 2 * 8 * np.pi ** 2 * C.alpha) * inner * C.kg * C.year
    return out


def load_table(path):
    a = np.loadtxt(path, delimiter=',' if path.endswith('.csv') else None)
    p = a[:, 1:]; s = p.sum(1, keepdims=True)
    return a[:, 0], np.where(s > 0, p / np.maximum(s, 1e-300), 0.0)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--table', nargs='*', default=[]); ap.add_argument('--mediators', default='heavy,light')
    a = ap.parse_args()
    from dmtargets.material_response import MaterialResponse
    m = MaterialResponse.load(dmt_expand(PKG)); elf = m.elf_fn()
    tables = {}
    for cand in [os.environ.get('RK_P100K', ''), '/pool/software/damicm/src/pysimdamicm/pysimdamicm/data/p100K.dat']:
        if cand and os.path.exists(cand):
            tables['RK p100K'] = load_table(cand); break
    for t in a.table:
        lab, path = t.split('=', 1) if '=' in t else (os.path.basename(t), t)
        tables[lab] = load_table(path)
    w = np.linspace(1.0, 50.0, 981)
    out = dict(note=__doc__.split('\n')[0], package=PKG, masses_MeV=MASSES_MEV.tolist(), tables=list(tables), rates={})
    for med in a.mediators.split(','):
        out['rates'][med] = {}
        for lab, (E, p) in tables.items():
            pw = np.array([np.interp(w, E, p[:, j], left=0.0, right=0.0) for j in range(4)])     # [n, omega]
            rows = []
            for mc in MASSES_MEV:
                dr = dR_domega(elf, mc * 1e6, 2.329, med, w)
                tot = float(np.trapezoid(dr, w))
                rows.append(dict(m_MeV=float(mc), R_n=[float(np.trapezoid(dr * pw[j], w)) for j in range(4)], R_1_50eV=tot))
            out['rates'][med][lab] = rows
            print(med, lab, 'R1..R4 at 1, 5, 20 MeV:',
                  [[f'{r["R_n"][j]:.2e}' for j in range(4)] for r in rows if any(abs(r['m_MeV'] - x) / x < 0.15 for x in (1, 5, 20))], flush=True)
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_dm_impact.json'), 'w'), indent=1)

    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 12, 'axes.spines.top': False, 'axes.spines.right': False})
    meds = list(out['rates'])
    fig, axs = plt.subplots(1, len(meds), figsize=(6 * len(meds), 4.6), squeeze=False)
    cols = ['#2a6fdb', '#d9622b', '#3a9b5c', '#8a8f98']
    for ax, med in zip(axs[0], meds):
        ref = out['rates'][med]['RK p100K']
        for lab, rows in out['rates'][med].items():
            if lab == 'RK p100K':
                continue
            for j in range(3):
                r = [x['R_n'][j] / y['R_n'][j] if y['R_n'][j] > 1e-3 * y['R_1_50eV'] else np.nan   # skip bins with a negligible
                     for x, y in zip(rows, ref)]                                                    # share (ratios of tails)
                ax.plot(MASSES_MEV, r, color=cols[j], lw=2, ls='-' if lab == list(out['rates'][med])[1] else '--', label=f'{j + 1} e$^-$, {lab}')
        ax.axhline(1, color='k', lw=0.8); ax.set_xscale('log'); ax.set_xlabel('DM mass (MeV)'); ax.set_ylabel('rate / RK p100K')
        ax.set_title(f'{med} mediator', fontsize=12); ax.legend(frameon=False, fontsize=8)
    fig.tight_layout(); fig.savefig(os.path.join(ROOT, 'latex', 'figures', 'Y_dm_impact.png'), dpi=160)


if __name__ == '__main__':
    main()
