"""Electronegativity (Pauling) and Mendeleev number of every element -> data/elements.json, for proposing structures from a formula.

Source: the periodic table that ships with pymatgen (MIT licence). The Mendeleev number orders the elements so that neighbours replace each
other in crystals (Pettifor 1984; Villars et al. 2004).   Usage: python make_elements.py path/to/periodic_table.json.gz"""

import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == '__main__':
    with gzip.open(sys.argv[1]) as f:
        table = json.load(f)
    out = {
        e: [r['X'] if isinstance(r.get('X'), (int, float)) else None, int(r['Mendeleev no'])]
        for e, r in table.items()
        if isinstance(r, dict) and isinstance(r.get('Mendeleev no'), (int, float))
    }
    with open(os.path.join(HERE, 'elements.json'), 'w') as f:
        json.dump(out, f)
    print(len(out), 'elements')
