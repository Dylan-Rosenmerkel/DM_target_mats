"""Si-only fit with a SOFT impact-ionization threshold (Keldysh form), after yield_fit_si.py showed that one constant D cannot fit both
the Lewis 2025 second-pair probabilities (model too high at 5.5-8 eV) and the pair energy (model 3.91 vs 3.73 eV): ionization must
switch on more slowly just above threshold while staying efficient at high energy. Model: the best variant (kcC_vert_loss: momentum-
conserving threshold with screened Coulomb, vertical first pair, momentum-conserving loss) with its ionization rate multiplied by
    s(E) = min(1, ((E - E_g) / E0)^a)     (E kinetic; s = 1 above E_g + E0)
fitted on a grid of (a, E0, D) to the same chi2 as yield_fit_si.py. Output: data/benchmarks/yield_fit_si_soft.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
import yield_variants as yv                                   # noqa: E402
from yield_fit_si import evaluate                            # noqa: E402
from dmtargets.ionization import CascadeELF                  # noqa: E402
from dmtargets.first_pair import QSplit                      # noqa: E402

if __name__ == '__main__':
    PKG = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
    m, d = yv.MaterialResponse.load(PKG), yv.load('Si')
    E, nv, recip, Eg, f0, fC, lt = yv.si_inputs()
    vert = QSplit(E, nv, Eg, mode='vertical', seed=11)

    def soft(a, E0):
        out = {}
        for k, (Ef, ff) in fC.items():
            out[k] = (Ef, ff * np.clip(((Ef - Eg) / E0) ** a, 0, 1))
        return out
    res = {}
    best = None
    for a in (1.0, 2.0, 3.0):
        for E0 in (0.5, 1.0, 2.0, 3.0):
            f = soft(a, E0)
            g = np.geomspace(2e8, 3e9, 9)
            ev = [evaluate(CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], Eg, 0.063, Dv, d['V'], 2.329, seed=7, effective_mass=True,
                                      ii_factor=f, first_pair=vert, loss_table=lt)) for Dv in g]
            i = int(np.argmin([e['chi2'] for e in ev]))
            r = dict(a=a, E0=E0, D=float(g[i]), **ev[i])
            res[f'a{a:g}_E0{E0:g}'] = r
            print(f'a {a:g} E0 {E0:g}: D {g[i]:.3g} chi2 {r["chi2"]:.1f} (p2 {r["terms"]["p2"]:.1f}, eps {r["terms"]["eps"]:.1f}, fano '
                  f'{r["terms"]["fano"]:.1f}) eps {r["eps"]:.3f} fano {r["fano"]:.3f} p2 {[round(v, 3) for v in r["p2"].values()]}', flush=True)
            if best is None or r['chi2'] < best[1]['chi2']:
                best = (f'a{a:g}_E0{E0:g}', r)
            json.dump(dict(results=res, best=best[0]), open(os.path.join(ROOT, 'data', 'benchmarks', 'yield_fit_si_soft.json'), 'w'), indent=1)
    print('BEST', best[0], best[1]['chi2'])
