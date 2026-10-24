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
    'run': {'workdir': '~/work/dmchain', 'tag': 'default', 'cores': 4, 'repo_copy': True},
    'structure': {},                                   # builder: 'module.path:function' (repo-relative import) | cif: path | bulk: {...}
    'material': {'e_eh_eV': None, 'density_g_cm3': None},
    'response': {'method': 'gpaw_rpa', 'xc': 'tb09', 'kpts': [8, 8, 8], 'ecut': 500, 'nbands': 70, 'ecut_resp': 100,
                 'eta': 0.1, 'omegamax': 60.0, 'integrationmode': 'point integration', 'gap_target_eV': None},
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
    payload = json.dumps({s: spec.get(s) for s in sections}, sort_keys=True, default=str)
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
