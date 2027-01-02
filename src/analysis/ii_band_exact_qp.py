"""Exact plane-wave impact-ionization rates on G0W0 quasiparticle bands (completeness item M2, doc sec. 8k/8l).

ii_band_exact.py uses PBE band energies; only the gap enters through the scissored loss package, so the carrier kinetic energies
(measured from the band edges) are PBE. Here the same calculation is run with the kinetic energies mapped onto G0W0
(dmtargets.qp_bands: binned G0W0 ratio map data/benchmarks/ii_g0w0_kinmap.json, m(0) = 0). 2026-12-18: the first version used the
anchored quadratics of ii_g0w0.json, which overstated the near-edge stretch; its outputs were renamed *_qp_quadmap*.json.
This is the RATE-LEVEL diagnostic (QP bands in the ii rate only, everything else PBE); the full QP chain is DMT_EXC=bse_qp.
Wave functions (pair densities) stay PBE: G0W0 changes energies, not orbitals, at
this level. The loss package is unchanged (the ratio QP/PBE isolates the band-structure change).
Output: data/benchmarks/ii_band_exact_N{N}{TAG}_qp[_E{emax}].json ; same arguments as ii_band_exact.py.
The rate ratio qp/PBE per shell enters yield_si_band_physics.split() as an opt-in factor (DMT_IIQP=1).
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path[:0] = [os.path.join(ROOT, 'src'), HERE]
import ii_band_exact as X          # noqa: E402
import abinitio_switch as AB       # noqa: E402


def setup_qp(N, gmax, Eg_target):
    """ii_band_exact.setup on PBE, then the G0W0 kinetic-energy remap of dmtargets.qp_bands (the map every QP consumer shares)."""
    from dmtargets.qp_bands import levels, qp_maps
    _setup(N, gmax, Eg_target)
    G = X.G; nv = G['nv']
    G['E'] = levels(G['E'], nv, G['vbm'], G['cbm'])
    mp = qp_maps()
    for x in (1.0, 3.0, 5.0, 8.0):
        print(f'[qp] PBE kinetic {x:4.1f} eV -> QP  e {float(mp["c"][0](x)):.3f}  h {float(mp["v"][0](x)):.3f}', flush=True)


_setup = X.setup
assert not AB.QPBANDS, 'ii_band_exact_qp.py is the rate-level diagnostic on PBE chains; a *_qp chain runs ii_band_exact.py itself'
_ej = AB.exact_json
X.setup = setup_qp
AB.exact_json = lambda n: _ej(n).replace('.json', '_qp.json')

if __name__ == '__main__':
    X.main()
