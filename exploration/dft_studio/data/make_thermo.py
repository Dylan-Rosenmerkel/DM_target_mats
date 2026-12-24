"""Writes thermo.json: free energies of the elements and of common gases at 300 to 2000 K, for synthesis.py.

    python data/make_thermo.py        (needs pymatgen, whose files hold these tables; MIT licence)

elements: G(T) - H(298 K) of every element in its standard state, eV per atom: solid, liquid or gas, whatever it is at that temperature and 1 bar.
gases: free energy of formation of compounds that are gases, eV per molecule, from the NIST-JANAF tables."""

import json
import os
import re

from pymatgen.entries.computed_entries import G_ELEMS, G_GASES

HERE = os.path.dirname(os.path.abspath(__file__))
T = sorted(int(t) for t in G_ELEMS)
AS_WRITTEN = {'HC': None, 'H4C': 'CH4', 'H3CF': 'CH3F', 'C(ClF)2': 'CCl2F2', 'H3N': 'NH3', 'H2S': 'H2S'}  # HC stands for more than one gas


def main():
    names = sorted(e for e in G_ELEMS[str(T[0])] if all(e in G_ELEMS[str(t)] for t in T))
    gases = {}
    for k, v in G_GASES.items():
        name = AS_WRITTEN.get(k, k)
        if name and re.fullmatch(r'([A-Z][a-z]?\d*)+', name):
            gases[name] = [round(v[str(t)], 5) for t in T]
    out = {
        'source': 'pymatgen (MIT licence); gases: NIST-JANAF tables',
        'T': T,
        'elements': {e: [round(G_ELEMS[str(t)][e], 5) for t in T] for e in names},
        'gases': gases,
    }
    with open(os.path.join(HERE, 'thermo.json'), 'w') as f:
        json.dump(out, f, separators=(',', ':'))
        f.write('\n')
    print(len(names), 'elements,', len(gases), 'gases')


if __name__ == '__main__':
    main()
