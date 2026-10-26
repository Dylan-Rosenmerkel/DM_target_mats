"""Fill a CCDarkSens JSON config from a material card, so that no material number is typed by hand (prototype of plan step P1).

A config opts in with a top-level key
    "material_card": "path/to/<Material>.json"        (relative to the config file)
and optionally
    "ionization_variant": "<name>"                       (default: the card's ionization.default)
    "material_card_overrides": ["detector.density_g_cm3", ...]   (keys the config may set to a different value)

The resolver writes, for the config kind it detects:
  generate config (has "grid" and "rates_dir", no "model"):
      material, detector.band_gap_eV, detector.eh_pair_eV, elf_h5 (backend 'elf'), density_g_cm3 (dark-photon configs that carry it)
  scan config (has "model"):
      model.material, detector.target_element, detector.density_g_cm3,
      response.charge_ionization.{table_csv, band_gap_eV, eh_pair_eV}, response.cluster_fit_mc.eh_pair_eV (if that block exists)
A key already present with a different value is an error unless it is listed in material_card_overrides. A config without
"material_card" is returned unchanged (existing CCDarkSens configs are untouched). The output records the card and variant used under
"_resolved_from". CCDarkSens itself is not modified: its C++ and Python read the resolved file as an ordinary config.

Usage: python resolve_config.py CONFIG.json [-o RESOLVED.json] [--ccdarksens-root DIR]
"""
from __future__ import annotations

import argparse
import copy
import json
import os
import sys


def _num(v):
    return v['value'] if isinstance(v, dict) else v


def _path(p, card_dir, root):
    if p is None:
        return None
    if p.startswith('@ccdarksens/'):
        return os.path.join(root, p[len('@ccdarksens/'):]) if root else p[len('@ccdarksens/'):]
    return os.path.normpath(os.path.join(card_dir, p))


def load_card(path, variant=None, root=None):
    card = json.load(open(path))
    if card.get('schema') != 'ccdarksens-material-card':
        raise ValueError(f'{path}: not a material card')
    d = os.path.dirname(os.path.abspath(path))
    ion = card.get('ionization', {})
    name = variant or ion.get('default')
    v = ion.get('variants', {}).get(name)
    if v is None:
        raise KeyError(f'{path}: ionization variant {name!r} not in {list(ion.get("variants", {}))}')
    resp = card.get('response', {})
    return dict(material=card['material'], density=_num(card['density_g_cm3']), gap=_num(card['band_gap_eV']),
                eh=float(v['pair_energy_eV']), table=_path(v['table_csv'], d, root), variant=name,
                elf_h5=_path(resp.get('elf_h5'), d, root), qcdark2_h5=_path(resp.get('qcdark2_h5'), d, root), card=os.path.abspath(path))


def _set(cfg, dotted, value, overrides, log):
    keys = dotted.split('.')
    node = cfg
    for k in keys[:-1]:
        node = node.setdefault(k, {})
    old = node.get(keys[-1])
    if old is not None and old != value and dotted not in overrides:
        same_num = isinstance(old, (int, float)) and isinstance(value, (int, float)) and abs(old - value) <= 1e-9 * max(1, abs(value))
        if not same_num:
            raise ValueError(f'{dotted}: config has {old!r}, material card says {value!r} '
                             f'(list it in material_card_overrides to keep the config value)')
    if old is not None and dotted in overrides:
        log.append(f'{dotted}: kept override {old!r} (card: {value!r})')
        return
    node[keys[-1]] = value
    log.append(f'{dotted} = {value!r}')


def resolve(cfg, cfg_dir='.', root=None):
    if 'material_card' not in cfg:
        return cfg, []
    out = copy.deepcopy(cfg)
    c = load_card(os.path.join(cfg_dir, out.pop('material_card')), out.pop('ionization_variant', None), root)
    ov = set(out.pop('material_card_overrides', []))
    log = []
    if 'model' in out:                                                   # scan config (C++ ConfigManager)
        _set(out, 'model.material', c['material'], ov, log)
        _set(out, 'detector.target_element', c['material'], ov, log)
        _set(out, 'detector.density_g_cm3', c['density'], ov, log)
        _set(out, 'response.charge_ionization.table_csv', c['table'], ov, log)
        _set(out, 'response.charge_ionization.band_gap_eV', c['gap'], ov, log)
        _set(out, 'response.charge_ionization.eh_pair_eV', c['eh'], ov, log)
        if 'cluster_fit_mc' in out.get('response', {}):
            _set(out, 'response.cluster_fit_mc.eh_pair_eV', c['eh'], ov, log)
    else:                                                                # generate config (Python grid generators)
        _set(out, 'material', c['material'], ov, log)
        _set(out, 'detector.band_gap_eV', c['gap'], ov, log)
        _set(out, 'detector.eh_pair_eV', c['eh'], ov, log)
        b = str(out.get('backend', '')).lower()
        if b == 'elf':
            _set(out, 'elf_h5', c['elf_h5'], ov, log)
        elif b == 'qcdark2' and c['qcdark2_h5']:
            _set(out, 'epsilon_h5', c['qcdark2_h5'], ov, log)
        if 'density_g_cm3' in out or 'eps_csv' in out:
            _set(out, 'density_g_cm3', c['density'], ov, log)
    out['_resolved_from'] = dict(material_card=c['card'], ionization_variant=c['variant'])
    return out, log


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('config')
    ap.add_argument('-o', '--out')
    ap.add_argument('--ccdarksens-root', default=os.environ.get('CCDARKSENS_ROOT'))
    a = ap.parse_args(argv)
    cfg = json.load(open(a.config))
    out, log = resolve(cfg, os.path.dirname(os.path.abspath(a.config)), a.ccdarksens_root)
    for line in log:
        print('[resolve]', line, file=sys.stderr)
    s = json.dumps(out, indent=2)
    if a.out:
        open(a.out, 'w').write(s + '\n')
    else:
        print(s)


if __name__ == '__main__':
    main()
