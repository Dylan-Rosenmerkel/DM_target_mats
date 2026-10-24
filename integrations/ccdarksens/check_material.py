"""Consistency checks between a material card and the files it points to (prototype of plan step P2).

  C1 card vs response package: material name, band gap (|dE| <= 1 meV), density (<= 0.5%).
  C2 ionization table: CCDarkSens layout (E, P1..Pk); sum_n P = 0 below the gap and ~1 above it (while P(n_max) is negligible);
     pair energy from the slope d<n>/dE (10-30 eV, past the onset) within 5% of the card value; WARN if <n_e> saturates before the
     table ends (e.g. a remapped Si table whose source energies run out).
  C3 rate tables (optional, --rates DIR): every CSV is zero below the gap and non-zero above it.
  C4 a config (optional, --config, e.g. a hand-written scan config or fragment): every material key it sets agrees with the card.
Exit status 1 if any FAIL-level check fails (WARN-level checks are reported only).

Usage: python check_material.py CARD.json [--rates DIR] [--config CFG.json] [--variant NAME] [--json OUT]
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', '..', 'src'))
from resolve_config import load_card  # noqa: E402


def table_stats(path, gap):
    a = np.loadtxt(path, delimiter=',', comments='#')
    E, P = a[:, 0], a[:, 1:]
    s = P.sum(axis=1)
    n = (P * np.arange(1, P.shape[1] + 1)).sum(axis=1) / np.where(s > 0, s, 1)
    ok_tail = P[:, -1] < 1e-3
    above = (E >= gap + 0.05) & ok_tail
    hi = above & (E >= 10.0) & (E <= 30.0)              # linear regime of <n>(E), below any n_max overflow
    eps = 1.0 / np.polyfit(E[hi], n[hi], 1)[0]
    # saturation: <n> stops growing (slope < 10% of the fitted one over 2 eV) while P(n_max) is still negligible
    sat = None
    for i in np.where(above & (E > 10.0))[0]:
        j = np.searchsorted(E, E[i] + 2.0)
        if j < len(E) and ok_tail[j] and (n[j] - n[i]) < 0.1 * 2.0 / eps:
            sat = float(E[i])
            break
    return dict(below_gap_max_sum=float(s[E < gap - 1e-9].max(initial=0.0)), above_gap_sum_min=float(s[above].min()),
                above_gap_sum_max=float(s[above].max()), eps_slope_eV=float(eps), E_range_eV=[float(E[hi].min()), float(E[hi].max())],
                saturates_at_eV=sat, E_max_eV=float(E[-1]))


def run(card_path, rates=None, config=None, variant=None, root=None):
    c = load_card(card_path, variant, root)
    res = []

    def add(name, ok, detail, level='FAIL'):
        res.append(dict(check=name, ok=bool(ok), detail=detail, level=level))

    if c['elf_h5'] and os.path.isfile(c['elf_h5']):
        from dmtargets.material_response import MaterialResponse
        m = MaterialResponse.load(c['elf_h5'])
        add('C1 material name', m.material == c['material'], f'package {m.material!r}, card {c["material"]!r}')
        add('C1 band gap', abs(m.E_gap_eV - c['gap']) <= 1e-3, f'package {m.E_gap_eV:.3f} eV, card {c["gap"]:.3f} eV')
        add('C1 density', abs(m.density_g_cm3 / c['density'] - 1) <= 5e-3, f'package {m.density_g_cm3:.4f}, card {c["density"]:.4f} g/cm3')
        if m.e_eh_eV is not None and abs(m.e_eh_eV - c['eh']) > 0.05:
            add('C1 pair energy (info)', True, f'package carries {m.e_eh_eV:.3f} eV, card variant {c["variant"]!r} uses {c["eh"]:.3f} eV; '
                'the card is authoritative')
    t = table_stats(c['table'], c['gap'])
    add('C2 zero below gap', t['below_gap_max_sum'] < 1e-9, f'max sum P below gap = {t["below_gap_max_sum"]:.2e}')
    add('C2 normalised above gap', t['above_gap_sum_min'] > 0.98 and t['above_gap_sum_max'] < 1.02,
        f'sum P in [{t["above_gap_sum_min"]:.4f}, {t["above_gap_sum_max"]:.4f}]')
    add('C2 pair energy', abs(t['eps_slope_eV'] / c['eh'] - 1) <= 0.05,
        f'table slope {t["eps_slope_eV"]:.3f} eV ({t["E_range_eV"][0]:.1f}-{t["E_range_eV"][1]:.1f} eV), card {c["eh"]:.3f} eV')
    add('C2 no saturation', t['saturates_at_eV'] is None, 'n_e keeps growing up to the table end' if t['saturates_at_eV'] is None else
        f'<n_e> stops growing above {t["saturates_at_eV"]:.1f} eV (table ends at {t["E_max_eV"]:.0f} eV): deposits above it get too few '
        'electrons', level='WARN')
    if rates:
        bad, nfile = [], 0
        for f in sorted(glob.glob(os.path.join(rates, '**', '*.csv'), recursive=True)):
            a = np.genfromtxt(f, delimiter=',', comments='#')
            a = a[~np.isnan(a).any(axis=1)]                              # drop a header row such as 'E,dRdE'
            E, R = a[:, 0], a[:, 1]
            nfile += 1
            if R[E < c['gap'] - 1e-6].any() or not R[E >= c['gap']].any() or c['material'] not in os.path.basename(f):
                bad.append(os.path.basename(f))
        add('C3 rate tables', not bad and nfile > 0, f'{nfile} files, {len(bad)} inconsistent' + (f': {bad[:3]}' if bad else ''))
    if config:
        cfg = json.load(open(config))
        want = {('model', 'material'): c['material'], ('detector', 'density_g_cm3'): c['density'],
                ('detector', 'band_gap_eV'): c['gap'], ('detector', 'eh_pair_eV'): c['eh'],
                ('response', 'charge_ionization', 'band_gap_eV'): c['gap'], ('response', 'charge_ionization', 'eh_pair_eV'): c['eh']}
        for keys, v in want.items():
            node = cfg
            for k in keys:
                node = node.get(k) if isinstance(node, dict) else None
            if node is None:
                continue
            ok = node == v if isinstance(v, str) else abs(float(node) / v - 1) <= 5e-3
            add('C4 config ' + '.'.join(keys), ok, f'config {node!r}, card {v!r}')
    return c, res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('card')
    ap.add_argument('--rates')
    ap.add_argument('--config')
    ap.add_argument('--variant')
    ap.add_argument('--ccdarksens-root', default=os.environ.get('CCDARKSENS_ROOT'))
    ap.add_argument('--json')
    a = ap.parse_args(argv)
    c, res = run(a.card, a.rates, a.config, a.variant, a.ccdarksens_root)
    for r in res:
        print(f'[{"PASS" if r["ok"] else r["level"]}] {r["check"]}: {r["detail"]}')
    if a.json:
        json.dump(dict(card=a.card, variant=c['variant'], checks=res), open(a.json, 'w'), indent=1)
    sys.exit(0 if all(r['ok'] or r['level'] == 'WARN' for r in res) else 1)


if __name__ == '__main__':
    main()
