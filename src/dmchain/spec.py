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
    # calibration (round 6, 2026-10-29, default model 'elf' with effective-mass carriers, yield_fit_v6.py; round 4 without them,
    # yield_fit_v4.py: D 5.98e8, LOO 6.4%).
    # Earlier, model 'rk', round 3 (yield_fit_v3.py: + Si p100K near-threshold yield; LOO 13.8%, Si eps 3.72 eV). Round 2 (yield_fit_v2.py): model 'rk' (golden-rule rates from the DOS,
    # CascadeRK; 'r' holds its matrix-element ratio A) with E_th = 1.8 E_g, fitted jointly to the measured pair energies of Si, Ge,
    # GaAs, diamond and CdTe on DOS complete to ~60 eV: rms 6.9%, leave-one-out 11.6%, Fano 0.08-0.105 (measured ~0.08-0.12).
    # The constant-probability model (CascadeMC, round 1: r = 19.6, E_th = 1.6 E_g) gives rms 13%, LOO 19%, Fano up to 0.19.
    # The leave-one-out parameter sets give the uncertainty variants (tables 'cascade_mc_low'/'cascade_mc_high').
    # model: 'rk', 'const' or 'elf' (first-principles ee rates from the material's own loss function, CascadeELF; 'r' = phonon
    # deformation potential D in eV/cm, from yield_fit_v4.py); E_dos_eV: DOS complete to this energy above the CBM, free-electron tail above
    'ionization': {'enabled': True, 'model': 'elf', 'xc_dos': 'pbe', 'kpts': [12, 12, 12], 'ecut': 400, 'hw_ph_eV': 0.03, 'E_dos_eV': 35.0,
                   'r': None, 'Eth_over_Eg': None, 'target_eps_eV': None,
                   'calibration': {'material': 'Si,Ge,GaAs,C,CdTe', 'r': 7.65e+08, 'Eth_over_Eg': 1.0,
                                   'source': 'first-principles ee rates from the loss function with DOS effective-mass carriers (CascadeELF, effective_mass), optical deformation potential D = 7.65e+08 eV/cm fitted to the measured pair energies of Si, Ge, GaAs, diamond, CdTe: rms 3.8%, leave-one-out 4.3%, Fano and Si near-threshold yield predicted (yield_fit_v6.json)',
                                   'loo': [[734000000.0, 1.0], [748000000.0, 1.0], [764000000.0, 1.0], [772000000.0, 1.0], [819000000.0, 1.0]]},
                   'effective_mass': True,      # DOS effective-mass carriers (round 6); False = free-electron carriers (round 4, D 5.98e8)
                   'frohlich': None,            # opt-in polar phonons {eps_inf: x|'auto', eps0, hw_LO_eV} (yield_fit_v5: <=1% on eps)
                   'uncertainty_variants': True, 'alt_models': ['rk', 'const'],   # alt: extra tables from the other cascade model
                   'E_max_eV': 50.0, 'dE_eV': 0.05, 'n_events': 1000, 'nmax': 20},
    # SOC correction of the (scalar-relativistic) response: f(omega) = SOC/scalar joint-DOS ratio, both scissored to the response gap
    # (dftkit.soc_jdos; constant matrix elements). Off by default: an estimate, best run as a variant tag. kpts: default ionization.kpts
    'soc': {'enabled': False, 'xc': 'TB09', 'kpts': None, 'nbands_extra': 40},
    # large-q tail (impulse approximation, dmtargets.large_q) appended above the DFT table's last q. levels: 'table' (SEMICORE_EB +
    # binding_eV overrides; other shells: aligned atomic HF) or 'auto' (semicore levels from this material's own TB09 DOS + per-shell
    # offsets calibrated on compounds with measured levels, dmtargets.semicore). binding_eV: {'Cd 4d': 11.0, ...} eV below the VBM, wins.
    'large_q': {'enabled': True, 'q_max_invA': 50.0, 'n_extra': 200, 'basis': 'ano-rcc', 'levels': 'table', 'binding_eV': {}},
    # CCDarkSens C++ limits (integrations/ccdarksens/run_cpp_trial.run) from the material card of the ccdarksens stage; skipped with a
    # note when the CCDarkSens build or the ROOT python is missing. analyses: names in stages.ANALYSES. variants: ionization variants
    # to scan (default: the card's default only; 'all' = every variant, for the yield uncertainty band). reference: earlier result
    # JSONs (data/benchmarks/integration/cpp_scan_<label>.json) drawn for comparison, by analysis/mediator.
    'limits': {'enabled': True, 'analyses': ['pattern_lowdc', 'ne20_dc1e3'], 'mediators': None, 'variants': None,
               'ccd_dir': '~/work/ccd_build/src', 'rootpy': '~/opt/mamba/root/envs/ccd/bin/python',
               'masses_MeV': {'logspace': [0.1, 1000.0, 41]}, 'sigma_exp': [-46, -20, 105], 'reference': 'Si'},
    'package': {'k_edges_invA': {'start': 0.0, 'stop': 5.01, 'step': 0.05}, 'convention': 'elf'},
    'ccdarksens': {'mediators': ['heavy', 'light'], 'masses_MeV': {'logspace': [0.1, 1000.0, 41]}, 'sigma_ref_cm2': 1e-37,
                   'halo': {'v0_kms': 238.0, 'vE_kms': 253.7, 'vesc_kms': 544.0}, 'binsize_eV': 0.1,
                   'ccdarksens_dir': None},
}


def _merge(a, b):
    out = copy.deepcopy(a)
    for k, v in (b or {}).items():
        out[k] = _merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


# profile 'new_material': for a material without earlier work (e.g. only a CIF). Relaxation (autorelax: PBEsol, r2SCAN, r2SCAN-D4,
# full cell + positions, rattle test, the r2SCAN-D4 cell is used downstream; for a measured lattice set relax.auto.mode: both), multi-functional SOC gaps, the response scissored to the measured gap or else to the HSE06+SOC
# gap. Anything the spec sets explicitly wins.
PROFILES = {
    'new_material': {
        'relax': {'enabled': True, 'mode': 'auto',
                  'auto': {'functionals': ['pbesol', 'r2scan', 'r2scan-d4'], 'prefer': ['r2scan-d4', 'r2scan', 'pbesol'], 'mode': 'cell',
                           'rattle': {'enabled': True}}},
        'validate': {'enabled': True, 'functionals': ['pbe', 'r2scan', 'tb09', 'hse06']},
        'response': {'gap_target_eV': 'auto'},
    },
}


def load(path):
    with open(path) as f:
        raw = yaml.safe_load(f)
    base = DEFAULTS
    if raw.get('profile'):
        base = _merge(DEFAULTS, PROFILES[raw['profile']])
    spec = _merge(base, raw)
    spec['name'] = raw['name']
    spec['_path'] = os.path.abspath(path)
    return spec


def section_hash(spec, *sections):
    """Hash of the spec sections a stage depends on (plus the stage chain upstream); used to invalidate cached stages."""
    optional_off = {s for s in ('relax', 'validate', 'soc', 'ionization') if not (spec.get(s) or {}).get('enabled')}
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
