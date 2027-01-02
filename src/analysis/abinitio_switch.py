"""One switch for the no-empirical-input bulk chain (plan doc sec. 14): DMT_ABINITIO=1 selects, everywhere at once,
  * the PBE loss package scissored to the ab initio gap (specs/Si_abinitio.yaml) instead of the TB09 / 1.11 eV DarkELF package,
  * the ab initio E_g(T) (si_gap_abinitio.json) instead of the Varshni fit,
  * the band tables and exact-rate files built from those ('_ab' suffix).
Unset (default): the legacy chain, unchanged. Used by ii_band_build.py, ii_band_exact.py, yield_si_band_physics.py,
si_cascade_setup.py."""
import json
import os

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
ON = os.environ.get('DMT_ABINITIO', '0') not in ('', '0')
# DMT_EG_NSIGMA = +-1: the whole gap-dependent chain (loss-package scissor, band tables, E_g) at E_g^ab +- 1 sigma, so the gap
# error is propagated consistently (shifting E_g alone leaves the rate tables at the central gap and underestimates it)
NS = float(os.environ.get('DMT_EG_NSIGMA', '0') or 0)
GSUF = '' if NS == 0 else ('_p1' if NS > 0 else '_m1')
# DMT_EXC = bse[...]: the loss package times the ab initio BSE/RPA ratio (created-pair e-h interaction, si_bse_package.py); the
# package and band tables get the suffix '_<DMT_EXC>'. The exact/Wannier ratio stays from the central '_ab' build (a ratio on one
# package, as for the gap chains).
EXC = os.environ.get('DMT_EXC', '').strip()
XSUF = f'_{EXC}' if (ON and EXC) else ''
TAG = ('_ab' + GSUF + XSUF) if ON else ''
PKG = (f'~/work/dmchain/Si/abinitio_pbe{GSUF}/Si_abinitio_pbe{GSUF}_lq{XSUF}.mrp.h5' if ON
       else '~/work/dmchain/Si/darkelf_recipe/Si_darkelf_recipe_lq.mrp.h5')
BAND_TABLES = f'~/work/ii_band/Si_band_tables{TAG}.npz'
BAND_TABLES_CENTRAL = f'~/work/ii_band/Si_band_tables{"_ab" if ON else ""}.npz'   # denominator of the exact/Wannier ratio


def exact_json(n):
    # exact/Wannier is a ratio of rates on the same bands and package: kept from the central-gap build for the +-1 sigma chains
    return os.path.join(ROOT, 'data', 'benchmarks', f'ii_band_exact_N{n}{"_ab" if ON else ""}.json')


def gap_json():
    return json.load(open(os.path.join(ROOT, 'data', 'si_ionization', 'si_gap_abinitio.json')))


def eg(T, varshni=None, nsigma=None):
    """E_g(T): ab initio (+ nsigma x its theory error) when ON, else varshni(T)."""
    if ON:
        g = gap_json(); ns = NS if nsigma is None else nsigma
        return float(np.interp(T, g['T'], g['Eg']) + ns * np.interp(T, g['T'], g['sigma_Eg']))
    return varshni(T)


def density():
    if ON:
        return 8 * 28.0855 * 1.66053907e-24 / (gap_json()['lattice']['mid'] * 1e-8) ** 3
    return 2.329


# DMT_ELFK = 12 | 16: the loss package from a denser k mesh (registry: ELF k convergence; specs/Si_abinitio_k{n}.yaml), propagated
# through the WHOLE chain like the gap chains: package -> band tables ('_ab_k{n}') -> yields (raw_*_k{n}.json). The exact/Wannier
# ratio stays from the central build (a ratio on one package). Central gap and no BSE only (one nuisance at a time).
ELFK = os.environ.get('DMT_ELFK', '').strip()
if ON and ELFK:
    assert NS == 0 and not EXC, 'DMT_ELFK: one nuisance at a time'
    XSUF = f'_k{ELFK}'
    TAG = '_ab' + XSUF
    PKG = f'~/work/dmchain/Si/abinitio_pbe_k{ELFK}/Si_abinitio_pbe_k{ELFK}_lq.mrp.h5'
    BAND_TABLES = f'~/work/ii_band/Si_band_tables{TAG}.npz'


# 2026-12-17 (split ii correction): exact plane-wave rates PER CHAIN. The split correction forms X_band = exact / Wannier and
# X_elf = exact / loss-function rate inside each chain; with exact rates from the central package, X_elf would cancel the chain's
# own shift (gap, k mesh, BSE) in the loss-function regime. Every chain therefore needs exact rates from its own package and gap.
def exact_json(n):
    return os.path.join(ROOT, 'data', 'benchmarks', f'ii_band_exact_N{n}{TAG if ON else ""}.json')


# 2026-12-18 (completeness M2, doc sec. 8n): G0W0 quasiparticle BANDS for the whole chain. A chain whose DMT_EXC ends in '_qp'
# (e.g. bse_qp: the loss package from BSE on QP energies, si_bse_package.py form=align_qp) also puts every band energy on the
# quasiparticle scale (dmtargets.qp_bands): exact rates and full-band grid (ii_band_exact.setup), band tables (ii_band_build),
# pair spectra (dm_pair_split), optical table, DOS and EPW phonon tables (si_cascade_setup). Tying the bands to the package name
# makes a QP package on PBE bands (or the reverse) impossible to run by accident.
QPBANDS = bool(ON and EXC.endswith('_qp'))
OPTICAL_TABLE = '~/work/optical/Si_optical_transitions_N24' + ('_qp' if QPBANDS else '') + '.npz'
DM_SPLIT_SUFFIX = '_qp' if QPBANDS else ''
