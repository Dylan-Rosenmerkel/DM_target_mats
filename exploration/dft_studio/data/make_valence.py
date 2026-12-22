"""Valence electrons per element in the GPAW PBE datasets -> data/valence.json (for time and memory estimates).

Needs GPAW with its datasets installed.
"""

import json
import os

from ase.data import chemical_symbols
from gpaw.setup_data import SetupData

HERE = os.path.dirname(os.path.abspath(__file__))


def valence(element):
    """Number of valence electrons, or None when GPAW has no PBE dataset for the element."""
    try:
        d = SetupData(element, 'PBE')
    except (FileNotFoundError, RuntimeError):
        return None
    return int(round(sum(f for n, f in zip(d.n_j, d.f_j) if n > 0)))


if __name__ == '__main__':
    table = {e: valence(e) for e in chemical_symbols[1:104]}
    table = {e: n for e, n in table.items() if n is not None}
    with open(os.path.join(HERE, 'valence.json'), 'w') as f:
        json.dump(table, f)
    print(len(table), 'elements')
