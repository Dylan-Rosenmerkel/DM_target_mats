"""Valence electrons per element, for estimates of time and memory and for the number of bands:

- data/valence.json: in the PAW datasets of a GPAW run, those that come with GPAW and the ones that Studio has made with more electrons
  (engines/gpaw_inner.py). Needs GPAW with its datasets installed.
- data/valence_pseudo.json: in the PseudoDojo files, which the other programs read. Needs that set (Settings, or ESPRESSO_PSEUDO).
"""

import json
import os
import sys

from ase.data import chemical_symbols
from gpaw.setup_data import SetupData

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from studio.engines.gpaw_inner import INNER  # noqa: E402
from studio.engines.upf import pseudos  # noqa: E402


def valence(element):
    """Number of valence electrons, or None when GPAW has no PBE dataset for the element."""
    try:
        d = SetupData(element, 'PBE')
    except (FileNotFoundError, RuntimeError):
        return None
    return int(round(sum(f for n, f in zip(d.n_j, d.f_j) if n > 0)))


def write(name, table):
    with open(os.path.join(HERE, name), 'w', encoding='utf-8') as f:
        json.dump(table, f)
    print(name, len(table), 'elements')


if __name__ == '__main__':
    table = {e: valence(e) for e in chemical_symbols[1:104]}
    table = {e: INNER.get(e, n) for e, n in table.items() if n is not None}
    write('valence.json', table)
    dojo = {p['element']: round(p['z_valence']) for p in pseudos() if '_dojo_' in p['file']}
    write('valence_pseudo.json', dict(sorted(dojo.items())))
