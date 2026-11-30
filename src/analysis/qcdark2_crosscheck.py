"""Code-to-code check with QCDark2 (github.com/meganhott/QCDark2; PySCF/Gaussian-basis RPA eps(q, omega)), plan item G1.

(1) Rate codes on identical eps: QCDark2's get_dR_dE (RPA screening) vs the CCDarkSens 'elf' backend fed with the same QCDark2 Si table.
(2) Physics: Si DM rates (same rate code, dmtargets.rates, E > 1.11 eV) from QCDark2's Si table, our GPAW TB09 table (8^3, eta -> 0) and
    DarkELF's GPAW table.
(3) Screening convention: QCDark2 Lindhard vs RPA screening (CCDarkSens' qcdark2 backend uses Lindhard).
Needs: pip install pyscf; pip install <QCDark2 clone>; QCDARK2_DIR (default $DMT_WORK/ext/qcdark2).
Output: data/benchmarks/qcdark2_crosscheck.json
"""
try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
import os, sys, json, warnings, tempfile
import numpy as np
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'src')); sys.path.insert(0, os.path.join(ROOT, 'integrations', 'ccdarksens', 'python'))
os.environ.setdefault('DARKELF_DATA', dmt_expand('~/work/ref/DarkELF/data'))
from dmtargets.material_response import from_qcdark2, from_reference_darkelf, from_elf_repro_npz, richardson_eta0
from dmtargets import rates, constants as C
import qcdark2.dark_matter_rates as dm
from ccdarkphys.elf.entry import compute_dRdE

QD = os.path.join(dmt_expand(os.environ.get('QCDARK2_DIR', '~/work/ext/qcdark2')), 'dielectric_functions', 'composite')
out = {'rate_codes': {}, 'physics_vs_darkelf': {}, 'lindhard_over_rpa': {}}
astro = dict(dm.default_astro); astro.update(v0=238.0, vEarth=253.7, vEscape=544.0, rhoX=0.3e9, sigma_e=1.0)
halo = dict(v0_kms=238.0, vE_kms=253.7, vesc_kms=544.0)
eps = dm.load_epsilon(os.path.join(QD, 'Si_comp.h5'))
p_qc = from_qcdark2(os.path.join(QD, 'Si_comp.h5'), 'Si').save(os.path.join(tempfile.mkdtemp(), 'si_qc.mrp.h5'))
for med in ('heavy', 'light'):
    for m in (1e6, 10e6, 100e6):
        R1, E1 = dm.get_dR_dE(eps, m, med, astro, screening='RPA')
        a = compute_dRdE('Si', med, m, 1.0, halo, binsize_eV=0.05, elf_h5=p_qc, band_gap_eV=0.0)
        out['rate_codes'][f'{med}|{m/1e6:g}'] = float(np.trapezoid(a['dRdE_kg_year_eV'], a['E_eV']) / np.trapezoid(R1, E1))
        RL, EL = dm.get_dR_dE(eps, m, med, astro, screening='Lindhard')
        out['lindhard_over_rpa'][f'{med}|{m/1e6:g}'] = float(np.trapezoid(RL, EL) / np.trapezoid(R1, E1))
qc = from_qcdark2(os.path.join(QD, 'Si_comp.h5'), 'Si', E_gap_eV=1.11); de = from_reference_darkelf('Si')
W = dmt_expand('~/work/elfrep/')
ours = richardson_eta0(from_elf_repro_npz(W + 'elfrep_Si_k8_eta0.05.npz', 'Si', density_g_cm3=2.33),
                       from_elf_repro_npz(W + 'elfrep_Si_k8.npz', 'Si', density_g_cm3=2.33))


def R(fn, m, med):
    w = np.geomspace(1.11, min(49, 0.5 * m * (C.vE + C.vesc) ** 2), 900)
    return rates.scatter_rate_per_sigma(fn, m, 2.33, med, E_th=1.11, w_grid=w, q_grid=np.geomspace(1e-3, 2 * m * (C.vE + C.vesc), 1500))


for med in ('heavy', 'light'):
    for m in (1e6, 3e6, 10e6, 100e6, 1000e6):
        r0 = R(de.elf_fn(), m, med)
        out['physics_vs_darkelf'][f'{med}|{m/1e6:g}'] = dict(qcdark2=R(qc.elf_fn(), m, med) / r0, ours_gpaw_eta0=R(ours.elf_fn(), m, med) / r0)
out['q_max_invA'] = dict(qcdark2=float(qc.q_invA[-1]), darkelf=float(de.q_invA[-1]), ours=float(ours.q_invA[-1]))
json.dump(out, open(os.path.join(ROOT, 'data', 'benchmarks', 'qcdark2_crosscheck.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
