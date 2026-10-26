"""Material spec (YAML) loading, defaults and structure building for dmchain."""
from __future__ import annotations

import copy
import hashlib
import importlib
import json
import os
import sys

import yaml

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))

DEFAULTS = {
    'run': {'workdir': '~/work/dmchain', 'tag': 'default', 'cores': 4, 'repo_copy': True, 'setup_path': None},
    'structure': {},                                   # builder: 'module.path:function' (repo-relative import) | cif: path | bulk: {...}
    # optional relaxation of the input structure (mode z: internal coordinates at fixed cell; cell: cell + internal), symmetry kept
    # relax.mode: 'z' | 'cell' (single functional xc, fixed ecut/kpts) or 'auto' (dftkit.autorelax; options in relax.auto, e.g.
    # {functionals: [pbesol, r2scan], mode: both, rattle: {enabled: true}}; reference_cellpar: measured [a, b, c, alpha, beta, gamma])
    'relax': {'enabled': False, 'xc': 'r2scan', 'mode': 'z', 'fmax': 0.005, 'kpts': [8, 8, 8], 'ecut': 600, 'smearing': 0.05,
              'auto': None, 'reference_cellpar': None, 'reference_structure': None},
    # optional multi-method validation: SOC band gaps per functional vs experiment (pbe, r2scan: high-symmetry points + cubes;
    # tb09, hse06: SCF grid; hse06 corrected for off-grid edges with the r2scan/pbe dispersion when available)
    'validate': {'enabled': False, 'functionals': ['pbe', 'r2scan', 'tb09'], 'kpts': [8, 8, 8], 'ecut': 600, 'hse_kpts': [4, 4, 4],
                 'hse_ecut': 400, 'expt_gap_eV': None,
                 'setup_paths': {'tb09': '/usr/local/lib/python3.13/dist-packages/gpaw_data/setups', 'hse06': '~/opt/gpaw-setups-exx'}},
    'material': {'e_eh_eV': None, 'density_g_cm3': None},
    'response': {'method': 'gpaw_rpa', 'xc': 'tb09', 'kpts': [8, 8, 8], 'ecut': 500, 'nbands': 70, 'ecut_resp': 100,
                 'eta': 0.1, 'omegamax': 60.0, 'gap_target_eV': None,
                 # broadening: lorentzian (one run at eta) | extrapolate (runs at eta and 2 eta -> eta -> 0, Richardson; default) |
                 # tetrahedron (GPAW tetrahedron integration, no Lorentzian tails; GPAW refuses it together with a scissor)
                 'broadening': 'extrapolate'},
    # optional ionization yield P(n_e|E) from the material's own DOS (impact-ionization cascade MC, dmtargets.ionization); if disabled,
    # the ccdarksens stage remaps CCDarkSens' Si p100K table with (E_gap, e_eh) instead
    # calibration: (r, E_th/E_g) fitted to CCDarkSens' Si p100K <n>(E) (eps 3.74 eV, Fano 0.10 vs 3.8 / ~0.12; T8): transferred unless
    # r / Eth_over_Eg are given here, or target_eps_eV (a measured pair energy) is set (then r is refitted at fixed Eth_over_Eg)
    'ionization': {'enabled': False, 'xc_dos': 'pbe', 'kpts': [12, 12, 12], 'ecut': 400, 'hw_ph_eV': 0.03,
                   'r': None, 'Eth_over_Eg': None, 'target_eps_eV': None,
                   'calibration': {'material': 'Si', 'r': 3.15, 'Eth_over_Eg': 2.25, 'source': 'fit to CCDarkSens p100K <n>(E), 3.5-50 eV'},
                   'E_max_eV': 50.0, 'dE_eV': 0.05, 'n_events': 1000, 'nmax': 20},
    'package': {'k_edges_invA': {'start': 0.0, 'stop': 5.01, 'step': 0.05}, 'convention': 'elf'},
    'ccdarksens': {'mediators': ['heavy', 'light'], 'masses_MeV': {'logspace': [0.5, 1000.0, 40]}, 'sigma_ref_cm2': 1e-37,
                   'halo': {'v0_kms': 238.0, 'vE_kms': 253.7, 'vesc_kms': 544.0}, 'binsize_eV': 0.1,
                   'ccdarksens_dir': None},
}


def _merge(a, b):
    out = copy.deepcopy(a)
    for k, v in (b or {}).items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def load(path):
    with open(path) as f:
        raw = yaml.safe_load(f)
    spec = _merge(DEFAULTS, raw)
    spec['name'] = raw['name']
    spec['_path'] = os.path.abspath(path)
    return spec


def section_hash(spec, *sections):
    """Hash of the spec sections a stage depends on (plus the stage chain upstream); used to invalidate cached stages."""
    optional_off = {s for s in ('relax', 'validate', 'ionization') if not (spec.get(s) or {}).get('enabled')}
    payload = json.dumps({s: spec.get(s) for s in sections if s not in optional_off}, sort_keys=True, default=str)
    return hashlib.sha1(payload.encode()).hexdigest()[:12]


def workspace(spec):
    d = os.path.join(os.path.expanduser(spec['run']['workdir']), spec['name'], spec['run']['tag'])
    os.makedirs(d, exist_ok=True)
    return d


def build_structure(spec):
    """ASE Atoms from the spec: builder 'pkg.module:function' (+ optional kwargs), a CIF file, or ase.build.bulk arguments."""
    st = spec['structure']
    if 'builder' in st:
        mod, fn = st['builder'].split(':')
        for p in st.get('sys_path', []):
            sys.path.insert(0, os.path.join(REPO, p))
        sys.path.insert(0, os.path.join(REPO, 'src'))
        return getattr(importlib.import_module(mod), fn)(**st.get('kwargs', {}))
    if 'cif' in st:
        from ase.io import read
        return read(os.path.join(REPO, st['cif']) if not os.path.isabs(st['cif']) else st['cif'])
    if 'bulk' in st:
        from ase.build import bulk
        return bulk(**st['bulk'])
    raise ValueError('structure: give builder, cif or bulk')
