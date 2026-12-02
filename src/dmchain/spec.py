"""Material spec (YAML) loading, defaults and structure building for dmchain."""
from __future__ import annotations

try:                                   # ~/work, ~/opt -> $DMT_WORK, $DMT_OPT (INSTALL.md)
    from dmtargets.paths import expand as dmt_expand
except ImportError:                    # src/ not on the path and the repo not pip-installed
    import sys as _sys, os as _os
    _sys.path.insert(0, _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))
    from dmtargets.paths import expand as dmt_expand
from dmtargets import paths as _paths  # noqa: E402  (machine locations: DMT_WORK, DMT_OPT, CCD, ROOTPY)
import copy
import hashlib
import importlib
import json
import os
import sys

import yaml

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))

DEFAULTS = {
    'run': {'workdir': os.path.join(_paths.WORK, 'dmchain'), 'tag': 'default', 'cores': 4, 'repo_copy': True, 'setup_path': None},
    # structure source (one of): builder: 'module.path:function' (repo-relative import) | cif: path | bulk: {...} |
    #   manual: {cellpar: [a, b, c, alpha, beta, gamma] or lattice: 3x3 (A), spacegroup: number/symbol (optional; then sites are the
    #            asymmetric unit, e.g. the Wyckoff representatives listed on a Materials Project / ICSD / paper page; without it, list
    #            every site), sites: [[El, x, y, z], ...] fractional (cartesian: true for A), source: free text (where the numbers came from)}
    #   materials_project: {id: mp-605, api_key_env: MP_API_KEY, cell: conventional | primitive, cache: path (default
    #            dft/<name>/<id>.cif; fetched once, later runs read the cached file offline)}. MP structures are DFT-relaxed (not measured).
    # structure.calculate: compute the structure instead of trusting the input: true (= full cell + positions relaxation with the
    #   autorelax workflow, r2SCAN-D4 preferred) or a dict of relax.auto overrides, e.g. {mode: z} for positions only at a measured cell.
    'structure': {},
    # optional relaxation of the input structure (mode z: internal coordinates at fixed cell; cell: cell + internal), symmetry kept
    # relax.mode: 'z' | 'cell' (single functional xc, fixed ecut/kpts) or 'auto' (dftkit.autorelax; options in relax.auto, e.g.
    # {functionals: [pbesol, r2scan], mode: both, rattle: {enabled: true}}; reference_cellpar: measured [a, b, c, alpha, beta, gamma])
    'relax': {'enabled': False, 'xc': 'r2scan', 'mode': 'z', 'fmax': 0.005, 'kpts': [8, 8, 8], 'ecut': 600, 'smearing': 0.05,
              'auto': None, 'reference_cellpar': None, 'reference_structure': None},
    # optional multi-method validation: SOC band gaps per functional vs experiment (pbe, r2scan: high-symmetry points + cubes;
    # tb09, hse06: SCF grid; hse06 corrected for off-grid edges with the r2scan/pbe dispersion when available)
    'validate': {'enabled': False, 'functionals': ['pbe', 'r2scan', 'tb09'], 'kpts': [8, 8, 8], 'ecut': 600, 'hse_kpts': [4, 4, 4],
                 'hse_ecut': 400, 'expt_gap_eV': None,
                 'setup_paths': {'tb09': 'gpaw_data', 'hse06': os.path.join(_paths.OPT, 'gpaw-setups-exx')}},
    # assess (dmchain.assess): after validate, decide how far the computed gap can be trusted and whether to escalate to GW
    # (rules calibrated on the gap benchmark: narrow gap, functional spread, sign disagreement, band-edge character swaps). Writes
    # assess.json (decision, gap, uncertainty, reasons); response.gap_target_eV 'auto' then uses its gap. Off unless enabled (the
    # new_material profile enables it).
    'assess': {'enabled': False},
    # gw: G0W0@PBE (GPAW, plasmon pole by default) at the band-edge k-points + SOC on the corrected bands, run when assess asks
    # (enabled: 'auto'), always (true) or never (false). kpts: Gamma-centred grid, default from kspacing_invA (2pi/a units, 1/A).
    # gap = PBE+SOC edge gap (validate) + [GW - PBE] SOC gap at the nearest grid k-points. Resumable (ground state .gpw kept).
    # setup_path: GW needs PAW setups with exact-exchange data (X_p); the generated $GPAW_SETUP_PATH setups lack it, the stock
    # gpaw-data setups have it (as for TB09).
    'gw': {'enabled': False, 'kpts': None, 'kspacing_invA': 0.25, 'ecut_gs': 400, 'ecut_gw': 100, 'ppa': True, 'nb_mult': 1.25,
           'nwin': 4, 'setup_path': 'gpaw_data'},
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
                   # opt-in (not a default key, so finished workspaces keep their hash): momentum_conserving: {enabled: true, nk: 16,
                   # n_cond: 16} = momentum- and energy-conserving impact-ionization threshold from this material's own bands
                   # (dmtargets.ii_kspace; full nk^3 grid; model 'elf' only): suppresses the ionization rate near threshold (random-k
                   # counts final states by DOS only). To become the default after the round-7 refit (src/analysis/yield_fit_v7.py).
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
               'ccd_dir': _paths.CCD, 'rootpy': _paths.ROOTPY,
               'masses_MeV': {'logspace': [0.1, 1000.0, 41]}, 'sigma_exp': [-46, -20, 105], 'reference': 'Si'},
    'package': {'k_edges_invA': {'start': 0.0, 'stop': 5.01, 'step': 0.05}, 'convention': 'elf'},
    # optional transport card (dmtargets.transport; CCDarkSens patch 0003): a CCD-like sensor made of this material. Every material
    # parameter is a number (entered by hand; add '<key>_source' with where it came from), or 'calculate' where the chain can compute
    # it: eps_r (q->0, w=0 dielectric constant of the response stage: electronic only, a lower bound on the static value), Eg_eV (the
    # response gap target), m_dos_e / m_dos_h (parabolic fit to the ionization-stage DOS within 0.1 eV of the band edges).
    # N_net_cm3, mu_cm2Vs, tau_s, tau_gen_s are sample properties: give numbers (from measurements or the target growth spec).
    # apply_to_limits: pass the collection length to the limits stage (charge loss applied to P(n_e|E)).
    'transport': {'enabled': False, 'eps_r': 'calculate', 'Eg_eV': 'calculate', 'm_dos_e': 'calculate', 'm_dos_h': 'calculate',
                  'T_K': 140.0, 'N_net_cm3': 1e11, 'V_bias': 40.0, 'thickness_um': 670.0, 'mu_cm2Vs': 450.0, 'tau_s': 1e-3,
                  'tau_gen_s': 1e-3, 'pixel_um': 15.0, 'dc_target_per_pix_day': 1e-3, 'apply_to_limits': False},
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
        'assess': {'enabled': True},
        'gw': {'enabled': 'auto'},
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
    calc = (raw.get('structure') or {}).get('calculate')
    if calc:                                            # structure.calculate: relax the input structure (cell + positions by default)
        auto = {'functionals': ['r2scan-d4'], 'prefer': ['r2scan-d4'], 'mode': 'both', 'rattle': {'enabled': False}}
        if isinstance(calc, dict):
            auto.update(calc)
        spec['relax'] = _merge(spec['relax'], {'enabled': True, 'mode': 'auto', 'auto': _merge(spec['relax'].get('auto') or {}, auto)})
    spec['_path'] = os.path.abspath(path)
    return spec


def section_hash(spec, *sections):
    """Hash of the spec sections a stage depends on (plus the stage chain upstream); used to invalidate cached stages."""
    optional_off = {s for s in ('relax', 'validate', 'assess', 'gw', 'soc', 'ionization', 'transport') if not (spec.get(s) or {}).get('enabled')}
    payload = json.dumps({s: spec.get(s) for s in sections if s not in optional_off}, sort_keys=True, default=str)
    return hashlib.sha1(payload.encode()).hexdigest()[:12]


def workspace(spec):
    d = os.path.join(dmt_expand(spec['run']['workdir']), spec['name'], spec['run']['tag'])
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
    if 'manual' in st:
        return manual_structure(st['manual'])
    if 'materials_project' in st:
        return mp_structure(st['materials_project'], spec['name'])
    raise ValueError('structure: give builder, cif, bulk, manual or materials_project')


def manual_structure(m):
    """Atoms from numbers typed into the spec (structure.manual): lattice (cellpar or 3x3 lattice) + sites, optionally a space group
    (then the sites are the asymmetric unit and are expanded by symmetry)."""
    import numpy as np
    from ase import Atoms
    sites = m['sites']
    els = [x[0] for x in sites]
    xyz = np.array([[float(v) for v in x[1:4]] for x in sites])
    if m.get('spacegroup') is not None:
        from ase.spacegroup import crystal
        if 'cellpar' not in m:
            raise ValueError('structure.manual with a spacegroup needs cellpar [a, b, c, alpha, beta, gamma]')
        if m.get('cartesian'):
            raise ValueError('structure.manual: give fractional sites with a spacegroup')
        return crystal(els, basis=xyz.tolist(), spacegroup=m['spacegroup'], cellpar=[float(v) for v in m['cellpar']])
    if 'lattice' in m:
        cell = np.array(m['lattice'], float)
    else:
        from ase.geometry import cellpar_to_cell
        cell = cellpar_to_cell([float(v) for v in m['cellpar']])
    if m.get('cartesian'):
        return Atoms(els, positions=xyz, cell=cell, pbc=True)
    return Atoms(els, scaled_positions=xyz, cell=cell, pbc=True)


def mp_structure(m, name):
    """Atoms from the Materials Project (structure.materials_project): read the cached CIF if present, else fetch once with the API
    key from the environment variable api_key_env (default MP_API_KEY) and cache it (commit the CIF to make the spec offline)."""
    from ase.io import read
    mid = m['id']
    cache = m.get('cache') or os.path.join('dft', name, f'{mid}.cif')
    path = cache if os.path.isabs(cache) else os.path.join(REPO, cache)
    if not os.path.exists(path):
        import urllib.request
        key = os.environ.get(m.get('api_key_env', 'MP_API_KEY'), '')
        if not key:
            raise RuntimeError(f"structure.materials_project: no cached {cache} and no API key in ${m.get('api_key_env', 'MP_API_KEY')}; "
                               "set the key, or copy the lattice and sites from the Materials Project page into structure.manual")
        url = f'https://api.materialsproject.org/materials/summary/{mid}/?_fields=structure'
        req = urllib.request.Request(url, headers={'X-API-KEY': key, 'accept': 'application/json'})
        data = json.load(urllib.request.urlopen(req, timeout=60))['data'][0]['structure']
        from ase import Atoms
        lat = data['lattice']['matrix']
        els = [sp['species'][0]['element'] for sp in data['sites']]
        frac = [sp['abc'] for sp in data['sites']]
        at = Atoms(els, scaled_positions=frac, cell=lat, pbc=True)
        if m.get('cell', 'conventional') == 'conventional':
            try:
                import spglib
                lat2, pos2, num2 = spglib.standardize_cell((at.cell[:], at.get_scaled_positions(), at.numbers), to_primitive=False,
                                                           symprec=1e-3)
                at = Atoms(numbers=num2, scaled_positions=pos2, cell=lat2, pbc=True)
            except Exception:
                pass
        os.makedirs(os.path.dirname(path), exist_ok=True)
        from ase.io import write
        write(path, at, format='cif')
        with open(path) as f:
            body = f.read()
        with open(path, 'w') as f:
            f.write(f'# Materials Project {mid} (DFT-relaxed structure, fetched by dmchain.spec.mp_structure)\n' + body)
    return read(path)
