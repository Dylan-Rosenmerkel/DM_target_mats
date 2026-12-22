"""Valence electrons per element in the GPAW PBE datasets -> data/valence.json (used for time and memory estimates). Needs gpaw."""
import json, os
from ase.data import chemical_symbols
from gpaw.setup_data import SetupData
out = {}
for e in chemical_symbols[1:104]:
    try:
        d = SetupData(e, 'PBE'); out[e] = int(round(sum(f for n, f in zip(d.n_j, d.f_j) if n > 0)))
    except Exception:
        pass
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'valence.json'), 'w')); print(len(out), out)
