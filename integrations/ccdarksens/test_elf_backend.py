"""Regression test of the CCDarkSens 'elf' backend against dmtargets.rates (which reproduces DarkELF to <= 2.6% on Si).

Both codes get the same loss function (DarkELF's Si GPAW+LFE table, packaged as a dmtargets material response file) and the same halo
(v0 = 220, vE = 232, vesc = 544 km/s, rho = 0.3 GeV/cm^3). The backend's dR/dE integrated over E must equal the total rate of
dmtargets.rates.scatter_rate_per_sigma to within the quadrature tolerance (1%).
Usage: DARKELF_DATA=<DarkELF>/data python3 test_elf_backend.py
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '../../src'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'python')); sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from ccdarkphys.elf.entry import compute_dRdE
from dmtargets.material_response import from_reference_darkelf
from dmtargets import rates, constants as C

os.environ.setdefault('DARKELF_DATA', dmt_expand('~/work/ref/DarkELF/data'))
mrp = from_reference_darkelf('Si')
path = mrp.save(os.path.join(tempfile.mkdtemp(), 'Si_darkelf_mrp.h5'))
halo = dict(v0_kms=220.0, vE_kms=232.0, vesc_kms=544.0)
fn = mrp.elf_fn()
worst = 0.0
for med in ('heavy', 'light'):
    for m_MeV in (1.0, 3.0, 10.0, 100.0, 1000.0):
        res = compute_dRdE('Si', med, m_MeV * 1e6, 1.0, halo, binsize_eV=0.02, elf_h5=path)
        E, R = res['E_eV'], res['dRdE_kg_year_eV']
        tot_backend = np.trapezoid(R[2:], E[2:])
        w = np.geomspace(mrp.E_gap_eV, min(mrp.omega_eV[-1], 0.5 * m_MeV * 1e6 * (C.vE + C.vesc) ** 2), 1500)
        tot_ref = rates.scatter_rate_per_sigma(fn, m_MeV * 1e6, mrp.density_g_cm3, med, E_th=mrp.E_gap_eV, w_grid=w,
                                               q_grid=np.geomspace(1e-3, 2 * m_MeV * 1e6 * (C.vE + C.vesc), 3000))
        r = tot_backend / tot_ref
        worst = max(worst, abs(r - 1))
        print(f'{med:5s} m = {m_MeV:7.1f} MeV: backend {tot_backend:.4e}, dmtargets {tot_ref:.4e} events/kg/yr (sigma = 1 cm^2), ratio {r:.4f}')
print(f'worst deviation {100 * worst:.2f}%')
assert worst < 0.01, 'elf backend and dmtargets.rates disagree by more than 1%'
print('PASS')
