"""Smoke test of the CCDarkSens chain on one inelastic configuration (exothermic, delta = -10 eV)."""
import sys, os, time, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from ldm import core, inelastic as I, ccdarksens as C
r = core.si_response()
masses = [0.01, 0.1, 1.0, 10.0, 100.0]
gs = np.geomspace(1e-46, 1e-32, 15 * 6 + 1)
W = core.dmt_expand('~/work/ldm/smoke')
t = time.time()
info = C.write_rate_grid(lambda m: I.spectrum(r, m * 1e6, -10.0), 'Si', 'iDMexo10', masses, gs, os.path.join(W, 'rates'))
print('rates', time.time() - t, flush=True)
out = C.scan(C.SI_CARD, 'smoke_exo10', 'iDMexo10', masses, gs, os.path.join(W, 'rates'), os.path.join(W, 'scan'), variant='cascade_mc')
print(json.dumps(out), time.time() - t)
