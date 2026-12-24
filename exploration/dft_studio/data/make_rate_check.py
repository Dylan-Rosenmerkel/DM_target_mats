"""How good are the quick rate estimates?

Compares, for the materials with a full loss-function table in this repository,

  penn      the optical (q -> 0) loss function of the same table, extended to finite momentum with the Penn
            algorithm: what the Rate Lab does with the result of an optics run. Light lifts electrons straight up,
            so this response starts at the smallest direct gap, taken here from where the loss sets in
  estimate  the one-oscillator model from gap, density and structure only: no DFT at all

with the full table. Writes data/rate_estimate_check.json: {material: {method: {mediator: [ratio to the full
table, one per mass]}}}. Takes 1 to 2 minutes. Material names as arguments restrict the run to those.
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from studio import dm
from studio import structures as S
from studio.files import data, read_json, write_json

TARGET = os.path.join(HERE, 'rate_estimate_check.json')
MASSES = [3e6, 1e7, 3e7, 1e8, 1e9]  # eV
MEDIATORS = {'light': dm.form('millicharge', {}), 'heavy': dm.form('dark_photon', {'m_med': dm.INF})}
TABLES = ('yieldcal', 'darkelf_recipe', 'darkelf_recipe_k8', 'tb09_k886_r2z_ecut100', 'densek_kp', 'newmat')


def structures():
    """{formula or project name: library record}"""
    out = {}
    for r in data('library'):
        out.setdefault(r['formula'], r)
    out.update({r['name'].split()[0]: r for r in data('library') if r['id'].startswith('prj-')})
    return out


def onset(full):
    """Where the optical loss function reaches 0.1 % of its maximum (eV), or the gap if that is larger."""
    loss = full['elf0']
    return max(full['gap'], float(full['w0'][np.argmax(loss > 1e-3 * loss.max())]))


def compare(package, record):
    full = dm.load(package['id'])
    methods = {
        'penn': dict(dm.penn(full['w0'], full['elf0'], onset(full)), density=full['density']),
    }
    if record:
        methods['estimate'] = dm.from_structure(S.from_dict(record), full['gap'])
    return {
        name: {
            med: [round(dm.rate(response, m, F) / dm.rate(full, m, F), 3) for m in MASSES]
            for med, F in MEDIATORS.items()
        }
        for name, response in methods.items()
    }


def main(only):
    library, chosen = structures(), {}
    for p in dm.packages():
        table = p['id'].split('/')[-2]
        if table in TABLES and p['material'] not in chosen and (not only or p['material'] in only):
            chosen[p['material']] = p
    out = read_json(TARGET, {'materials': {}})
    out['masses_eV'] = MASSES
    for name, package in chosen.items():
        out['materials'][name] = compare(package, library.get(name))
        print(name, out['materials'][name], flush=True)
    write_json(TARGET, out)


if __name__ == '__main__':
    main(sys.argv[1:])
