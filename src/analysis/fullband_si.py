"""Item g, part 2: full-band Monte Carlo (dmtargets.fullband_mc) for Si vs the energy-only cascade with the momentum-conserving factor,
against the Lewis 2025 p2 (vertical first pair: photons). If both agree with each other, the full-band machinery is not needed for
the yield; if the full-band MC is closer to the data, it is. Phonon rates: first-principles tables if data/benchmarks/eph_si.json
exists, else the D model. Output: data/benchmarks/fullband_si.json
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
from dmtargets.fullband_mc import FullBandMC                       # noqa: E402
from dmtargets.ionization import CascadeELF                        # noqa: E402
from dmtargets.material_response import MaterialResponse           # noqa: E402
from dmtargets.eph import deformation_potential_tables             # noqa: E402
from yield_fit_v2 import load                                      # noqa: E402
NEV = int(os.environ.get('N_EVENTS', 400))

if __name__ == '__main__':
    from ase.build import bulk
    b = np.load(dmt_expand('~/work/ii/Si_bands_N24.npz'))
    d = load('Si')
    pk = dmt_expand('~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
    ref = CascadeELF(MaterialResponse.load(pk), d['Ev'], d['gv'], d['Ec'], d['gc'], 1.16, 0.063, 7.65e8, d['V'], 2.329, effective_mass=True)
    gee = {k: (ref._grid, ref.gamma_ee[k]) for k in (0, 1)}
    ej = os.path.join(ROOT, 'data', 'benchmarks', 'eph_si.json')
    if os.path.exists(ej):
        t = json.load(open(ej))['tables']
        ph = {int(k): tuple(np.array(v[x]) for x in ('E', 'em', 'ab', 'hw')) for k, v in t.items()}; src = 'first-principles (eph_si.json)'
    else:
        ph = deformation_potential_tables(d['Ec'], d['gc'], np.interp(d['Ec'], d['Ev'], d['gv'], right=0.0), 7.65e8, 0.063, d['V'], 2.329, 163.0)
        src = 'deformation potential D = 7.65e8 eV/cm'
    t0 = time.time()
    mc = FullBandMC(b['E'], int(b['nval']), 1.16, gee, ph, recip=2 * np.pi * bulk('Si', 'diamond', a=5.431).cell.reciprocal(), q0=0.5,
                    de=0.025, emax=4.0, first='vertical', seed=5)
    print(f'setup {time.time() - t0:.0f} s', flush=True)
    data = json.load(open(os.path.join(ROOT, 'data', 'benchmarks', 'si_yield_data.json')))['lewis2025_pn']
    LE = sorted({x['E_eV'] for rows in data.values() for x in rows if x['E_eV'] > 4.5})
    out = dict(phonons=src, n_events=NEV, p2={})
    for e in LE:
        t0 = time.time(); n = mc.pairs(e, NEV)
        out['p2'][f'{e:g}'] = [float((n == 2).mean()), float(np.mean([x['p2'] for rows in data.values() for x in rows if x['E_eV'] == e])),
                               float(n.mean())]
        print(e, out['p2'][f'{e:g}'], f'{time.time() - t0:.0f} s', flush=True)
        json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'fullband_si.json'), 'w'), indent=1)
