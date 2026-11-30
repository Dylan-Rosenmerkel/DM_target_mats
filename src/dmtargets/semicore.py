"""Semicore levels of a material from its own DFT (plan item G4b, automated): input for the large-q tail (dmtargets.large_q).

Method (calibrated in src/analysis/semicore_levels.py, data/benchmarks/semicore_levels.json):
  1. TB09 ground state of the material (GPAW, LDA setups; the semicore-d setups in ~/opt/gpaw-setups-lda-sc are used first, so that
     Ga/Ge/As/Se/Te d shells are in the valence);
  2. for each semicore shell of each element (atomic shells 5-60 eV below the outermost level in the X2C-ROHF atom of large_q), the
     strongest peak of that element's l-projected DOS 4-50 eV below the VBM;
  3. plus a per-shell offset: TB09 places semicore levels too shallow, by 3.7-4.8 eV for 3d (Ge, Ga, As against XPS), 1.4-1.9 eV for
     Cd 4d and 3.2 eV for Te 4d (CdTe); shells without a calibration get a generic offset with a 1.5 eV uncertainty.
Result: {'El nl': {'level_eV': ..., 'tb09_peak_eV': ..., 'offset_eV': ..., 'uncertainty_eV': ..., 'source': ...}}, eV below the VBM.
"""
from __future__ import annotations

from .paths import expand as dmt_expand  # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
import json
import os

import numpy as np

# TB09 -> measured offsets (eV) per shell type, with uncertainty; from Ge 3d, GaAs Ga/As 3d, CdTe Cd/Te 4d (T8, semicore_levels.json)
OFFSETS = {'3d': (4.1, 0.5), '4d': (2.4, 0.8), '5d': (2.4, 1.5), '4p': (1.5, 1.5), '5p': (1.5, 1.5), '4f': (2.0, 1.5),
           '3p': (2.0, 1.5), '4s': (2.0, 1.5), '5s': (2.0, 1.5)}
GENERIC = (2.0, 1.5)
SC_SETUPS = dmt_expand('~/opt/gpaw-setups-lda-sc')


def max_n(symbol, basis='ano-rcc'):
    """Principal quantum number of the atom's outermost occupied shell."""
    from dmtargets.large_q import atomic_orbitals
    return int(np.max(atomic_orbitals(symbol, basis)['n']))


def semicore_shells(symbol, basis='ano-rcc', window=(5.0, 60.0)):
    """(label, l) of the atomic shells window[0]-window[1] eV below the atom's outermost occupied level."""
    from dmtargets.large_q import atomic_orbitals, orbital_label, HA_EV
    orb = atomic_orbitals(symbol, basis)
    top = orb['eps_Ha'].max()
    out = {}
    for i in range(len(orb['occ'])):
        de = (top - orb['eps_Ha'][i]) * HA_EV
        if window[0] <= de <= window[1]:
            out[orbital_label(orb, i)] = int(orb['l'][i])
    return out


def levels_from_dft(atoms, workdir, kspacing=0.25, width=0.15):
    """Run (or reuse) the TB09 calculation in workdir and return the calibrated semicore levels (see module docstring)."""
    os.makedirs(workdir, exist_ok=True)
    f = os.path.join(workdir, 'semicore_levels.json')
    if os.path.exists(f):
        return {k: v for k, v in json.load(open(f)).items() if not k.startswith('_')}
    from gpaw import GPAW, PW, FermiDirac, setup_paths
    from gpaw.dos import DOSCalculator
    from gpaw.mixer import Mixer
    if os.path.isdir(SC_SETUPS) and SC_SETUPS not in setup_paths:
        setup_paths.insert(0, SC_SETUPS)
    rec = atoms.cell.reciprocal() * 2 * np.pi
    kpts = tuple(max(2, int(np.ceil(np.linalg.norm(b) / kspacing))) for b in rec)
    a = atoms.copy()
    a.calc = GPAW(mode=PW(500), xc='TB09', kpts={'size': kpts, 'gamma': True}, occupations=FermiDirac(0.05), nbands='120%',
                  mixer=Mixer(0.05, 5, 50), maxiter=400, txt=os.path.join(workdir, 'tb09.txt'))
    a.get_potential_energy()
    calc = a.calc
    nv = int(round(calc.get_number_of_electrons())) // 2
    e = np.array([calc.get_eigenvalues(kpt=k) for k in range(len(calc.get_ibz_k_points()))])
    vbm = e[:, :nv].max()
    dc = DOSCalculator.from_calculator(calc, shift_fermi_level=False)
    En = np.linspace(vbm - 50.0, vbm - 4.0, 2300)
    out = {}
    syms = a.get_chemical_symbols()
    for el in sorted(set(syms)):
        idx = [i for i, s in enumerate(syms) if s == el]
        for lab, l in semicore_shells(el).items():
            try:
                pd = sum(dc.raw_pdos(En, i, l, width=width) for i in idx)
            except Exception:                                    # l not in this setup's projectors (shell frozen in the core)
                continue
            if pd.max() <= 0.05 * len(idx):                     # no l-weight there: the shell is frozen in the setup's core
                continue
            peak = float(vbm - En[int(np.argmax(pd))])
            off, unc = OFFSETS.get(lab[-2:], GENERIC)
            if l == 0 and int(lab[:-1]) == max_n(el):            # valence s band (e.g. Ga/As 4s): TB09 widths are fine, no offset
                off, unc = 0.0, 1.0
            out[f'{el} {lab}'] = dict(level_eV=round(peak + off, 2), tb09_peak_eV=round(peak, 2), offset_eV=off, uncertainty_eV=unc,
                                      source=(f'own TB09 l-projected DOS peak (valence s, no offset, +-{unc} eV)' if off == 0.0 else f'own TB09 l-projected DOS peak + {off} eV ({lab[-2:]} calibration, +-{unc} eV)'))
    json.dump(dict(out, _kpts=list(kpts)), open(f, 'w'), indent=1)
    return out
