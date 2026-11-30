"""Pair-creation energy eps(T) and Fano factor of Si from the DFT energy-loss cascade (first-principles item 8 of
docs/theory/first_principles_directions_2026-11-26.md). 2026-11-26.

Model: the best Si cascade of yield_variants.py (CascadeELF: ionization rates from our GPAW RPA+LFE loss function, momentum-conserving
threshold with the screened-Coulomb |M|^2, momentum-conserving loss near threshold, DOS effective masses), with DISCRETE optical-phonon
quanta (hw = 63 meV) so that the temperature enters in the physically right places:
  * band gap Eg(T) from the Varshni fit for Si (Eg0 1.170 eV, alpha 4.73e-4 eV/K, beta 636 K): every pair costs Eg(T);
  * phonon emission rate x (n + 1), absorption = n x (emission rate at E + hw), n = 1/(exp(hw/kT) - 1);
  * the deformation potential D = 7.65e8 eV/cm (the round-6 calibration, fitted once to the Si data) is held fixed.
No parameter is retuned per temperature, so the temperature DEPENDENCE is a prediction; the absolute scale inherits the calibration.
Output: data/benchmarks/pair_energy_T.json (eps and Fano at 150 eV and 1 keV for T = 100-300 K).
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
from dmtargets.material_response import MaterialResponse       # noqa: E402
from dmtargets.ionization import CascadeELF                    # noqa: E402
from yield_fit_v2 import load                                  # noqa: E402
from yield_variants import si_inputs                           # noqa: E402

N_EV = int(os.environ.get('N_EVENTS', 3000))
TS = [float(t) for t in os.environ.get('TEMPS', '100,135,163,185,230,300').split(',')]
D, HW, KB = 7.65e8, 0.063, 8.617333e-5
MODE = os.environ.get('MODE', 'full')            # full | eg_only (phonons at 1 K) | ph_only (Eg held at its 163 K value)
#   | shift: full, and the momentum-conserving threshold factor + loss table (computed at Eg 1.16 eV) moved with Eg(T)
OUT = os.path.join(ROOT, 'data', 'benchmarks', 'pair_energy_T.json' if MODE == 'full' else f'pair_energy_T_{MODE}.json')


def eg_varshni(T):
    return 1.170 - 4.73e-4 * T * T / (T + 636.0)


def build(T, m, d, fC, lt):
    eg = eg_varshni(163.0 if MODE == 'ph_only' else T)
    if MODE == 'shift':
        de = eg - 1.16
        fC = {k: (E + de, f) for k, (E, f) in fC.items()}
        lt = (lt[0] + de, lt[1] + de, lt[2])
    c = CascadeELF(m, d['Ev'], d['gv'], d['Ec'], d['gc'], eg, HW, D, d['V'], 2.329, seed=7, effective_mass=True,
                   ii_factor=fC, loss_table=lt, discrete_phonons=True, T_K=1.0 if MODE == 'eg_only' else T)
    n = c.n_ph
    for k in (0, 1):                                   # stimulated emission (n + 1) and absorption n * G_em(E + hw)
        em0 = c._rate_em[k].copy()
        c._rate_ab[k] = n * np.interp(c._grid + HW, c._grid, em0, right=em0[-1])
        c._rate_em[k] = em0 * (n + 1.0)
    return c, eg, n


def main():
    m, d = MaterialResponse.load(dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')), load('Si')
    _, _, _, _, _, fC, lt = si_inputs()
    out = json.load(open(OUT)) if os.path.exists(OUT) else dict(model=__doc__.split('Output')[0].strip(), rows={})
    for T in TS:
        key = f'{T:g}'
        if key in out['rows']:
            continue
        t0 = time.time()
        c, eg, n = build(T, m, d, fC, lt)
        row = dict(T_K=T, Eg_eV=eg, n_phonon=n)
        for E in (150.0, 1000.0):
            k = c.pairs(E, N_EV if E < 500 else max(N_EV // 4, 300))
            k = np.asarray(k, float)
            row[f'eps_{E:g}eV'] = float(E / k.mean()); row[f'fano_{E:g}eV'] = float(k.var() / k.mean())
            row[f'eps_{E:g}eV_err'] = float(E / k.mean() * k.std() / k.mean() / np.sqrt(len(k)))
        row['eps_over_Eg_1keV'] = row['eps_1000eV'] / eg
        out['rows'][key] = row
        json.dump(out, open(OUT, 'w'), indent=1)
        print(f"T {T:5.0f} K: Eg {eg:.4f}, n {n:.4f}: eps(150 eV) {row['eps_150eV']:.3f} +- {row['eps_150eV_err']:.3f}, "
              f"eps(1 keV) {row['eps_1000eV']:.3f} +- {row['eps_1000eV_err']:.3f}, Fano {row['fano_1000eV']:.3f}  ({time.time() - t0:.0f} s)",
              flush=True)


if __name__ == '__main__':
    main()
