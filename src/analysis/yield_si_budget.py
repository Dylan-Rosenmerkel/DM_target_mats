"""Energy budget of the Si cascade (why eps = E/<n> is ~10% above the measured 3.71-3.75 eV) and the sensitivity of the near-threshold
p2 to the first-pair split (vertical vs joint-DOS, the latter standing in for phonon-assisted, non-vertical absorption).

For a deposit E every eV ends as: pair creation (N x E_g), phonons emitted while a carrier is still above the ionization threshold
(net of absorption), or residual kinetic energy of carriers that drop below threshold (later thermalised), plus a small bath term
from collision broadening. eps = E_g + (phonon + residual) / N; the residual is split per carrier kind and the ionization energies
and pair splits are histogrammed so the terms can be compared with the textbook decomposition (Klein 1968; Alig & Bloom 1980).
Output: data/benchmarks/yield_si_budget.json.   Usage: python src/analysis/yield_si_budget.py [--events 2000]
"""
import argparse, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.paths import expand as dmt_expand          # noqa: E402


def instrument(mc):
    """Wrap _phonon_walk and _band_collision to accumulate the energy terms (per carrier kind)."""
    acc = dict(phonon=np.zeros(2), residual=np.zeros(2), ion_E=[[], []], ion_w=[[], []], split=[], bath=0.0)
    walk, coll = mc._phonon_walk, mc._band_collision

    def w2(en, kd, boost=None):
        new, ion = walk(en, kd, boost=boost)
        for k in (0, 1):
            s = kd == k
            acc['phonon'][k] += (en[s] - new[s]).sum()
            acc['residual'][k] += new[s & ~ion].sum()
            acc['ion_E'][k] += new[s & ion].tolist()
        return new, ion

    def c2(en, kd):
        w, Ee, Eh = coll(en, kd)
        for k in (0, 1):
            acc['ion_w'][k] += w[kd == k].tolist()
        acc['bath'] += np.maximum(mc.Eg - w, 0).sum()
        acc['split'] += list(zip((w).tolist(), Ee.tolist(), Eh.tolist()))
        return w, Ee, Eh
    mc._phonon_walk, mc._band_collision = w2, c2
    return acc


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--events', type=int, default=2000); a = ap.parse_args()
    import yield_si_temperature as Y
    import yield_si_band_physics as P
    from yield_variants import si_inputs
    from yield_fit_v2 import load
    from dmtargets.material_response import MaterialResponse
    from dmtargets.ionization import CascadeELF
    from dmtargets.first_pair import QSplit
    from dmtargets.ii_band import BandTables
    bt = BandTables(dmt_expand('~/work/ii_band/Si_band_tables.npz'))
    temps, tables = Y.epw_inputs()
    E, nv, recip, _, f0, fC, lt = si_inputs(); d = load('Si')
    m = MaterialResponse.load(dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5'))
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))
    X = P.exact_correction()
    V = {'band_hw63': dict(phonon_hw_fixed=True), 'band': {},
         'all_X_hw63': dict(band_variant='dirbrd163', band_secondary=True, band_first=True, ii_scale=X, phonon_hw_fixed=True),
         'all_X': dict(band_variant='dirbrd163', band_secondary=True, band_first=True, ii_scale=X)}

    def build(kw, fp='vertical', seed=7, T=163.0):
        Tf, tab = tables(T); Eg = Y.eg_varshni(Tf)
        kw = dict(kw)
        if 'band_variant' in kw:
            kw['band_variant'] = kw['band_variant'].replace('163', str(int(round(Tf)))) if kw['band_variant'].replace('163', str(int(round(Tf)))) in bt.variants else kw['band_variant']
        first = QSplit(E, nv, Eg, mode=fp, seed=11) if fp in ('vertical', 'heavy') else None
        return CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, 7.65e8, d['V'], 2.329, seed=seed, effective_mass=True,
                          ii_factor=fC, loss_table=lt, discrete_phonons=True, T_K=Tf, first_pair=first,
                          phonon_rates={k: tab[k] for k in (0, 1)}, band_tables=bt, **kw)
    out = dict(note=__doc__.split('\n')[0], budget={}, split_sensitivity={})
    n = a.events
    for name, kw in V.items():
        res = {}
        for Edep in (50.0, 150.0):
            mc = build(kw); acc = instrument(mc)
            N = mc.pairs(Edep, n).sum()
            ph, rs = acc['phonon'], acc['residual']
            rs_all = Edep * n - N * mc.Eg - ph.sum() + acc['bath']      # all residual kinetic energy (energy conservation); rs = the
            rs = rs * rs_all / max(rs.sum(), 1e-12)                        # part seen in the walk; carriers born below threshold add the rest
            tot = N * mc.Eg + ph.sum() + rs.sum() - acc['bath']
            iw = [np.array(x) for x in acc['ion_w']]; ie = [np.array(x) for x in acc['ion_E']]
            sp = np.array(acc['split']) if acc['split'] else np.zeros((0, 3))
            res[f'{Edep:.0f}'] = dict(
                eps=float(Edep * n / N), Eg=float(mc.Eg), phonon_per_pair=(ph / N).tolist(), residual_per_pair=(rs / N).tolist(),
                bath_per_pair=float(acc['bath'] / N), closure=float(tot / (Edep * n)),
                ion_energy_mean=[float(x.mean()) if len(x) else None for x in ie],
                ion_energy_p10_p50_p90=[np.percentile(x, [10, 50, 90]).tolist() if len(x) else None for x in ie],
                loss_w_mean=[float(x.mean()) if len(x) else None for x in iw],
                frac_ion_by_kind=[float(len(ie[0]) / max(len(ie[0]) + len(ie[1]), 1)), float(len(ie[1]) / max(len(ie[0]) + len(ie[1]), 1))],
                secondary_excess_share_e=float(np.mean(sp[:, 1] / np.maximum(sp[:, 1] + sp[:, 2], 1e-9))) if len(sp) else None)
            r = res[f'{Edep:.0f}']
            print(f"{name:6s} E {Edep:5.0f}: eps {r['eps']:.3f} = Eg {r['Eg']:.3f} + phonon e/h {r['phonon_per_pair'][0]:.3f}/{r['phonon_per_pair'][1]:.3f}"
                  f" + residual e/h {r['residual_per_pair'][0]:.3f}/{r['residual_per_pair'][1]:.3f} - bath {r['bath_per_pair']:.3f}"
                  f"  (closure {r['closure']:.4f}); ionizing at e/h median {r['ion_energy_p10_p50_p90'][0][1] if r['ion_energy_p10_p50_p90'][0] else 0:.2f}/"
                  f"{r['ion_energy_p10_p50_p90'][1][1] if r['ion_energy_p10_p50_p90'][1] else 0:.2f} eV; ion by holes {r['frac_ion_by_kind'][1]:.2f}", flush=True)
        out['budget'][name] = res
    for name in ('band', 'all_X'):
        rows = []
        for x in data['lewis2025_pn']['163K']:
            p = {fp: float((build(V[name], fp=fp, seed=3).pairs(x['E_eV'], n) == 2).mean()) for fp in ('vertical', 'heavy')}
            rows.append(dict(E=x['E_eV'], data=x['p2'], vertical=p['vertical'], jdos=p['heavy']))
            print(f"{name:6s} split  E {x['E_eV']:.2f}: p2 vertical {p['vertical']:.3f}  JDOS {p['heavy']:.3f}  data {x['p2']:.3f}", flush=True)
        out['split_sensitivity'][name] = rows
    json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_si_budget.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
