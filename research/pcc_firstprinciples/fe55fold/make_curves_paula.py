"""Paula's own curves, unshifted, for the Fe-55 fold: her slide H2/H3 (digitized, outer-surface axis incl. her 3.2 um dead layer;
monotone PCHIP through the points) and her H2/H3 rebuilt on the current-CCD SIMS (fe55fold/curves.npz, no shift).
A region with zero collection gives no signal, so her dead layer does not matter: only the curve's shape does. -> curves_paula.npz"""
import os, sys
import numpy as np
from scipy.interpolate import PchipInterpolator
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE); sys.path.insert(0, TOP)
import compare_paula as cp  # noqa: E402
z = np.linspace(0, 12, 2401)
C = np.load(os.path.join(HERE, 'curves.npz'))
out = {}
for k, lab in (('H2 Slotboom BGN', 'Paula slide H2'), ('H3 del Alamo BGN', 'Paula slide H3')):
    v = np.array(cp.PAULA[k]); out[lab] = np.clip(PchipInterpolator(v[:, 0], v[:, 1])(np.clip(z, v[0, 0], v[-1, 0])), 0, 1)
    out[lab][z < v[0, 0]] = 0
for k in ('H2 as Paula', 'H3 as Paula'):
    out[k + ' (current CCD)'] = np.interp(z, C['z_um'], C['phi'][list(C['names']).index(k)], right=1.0)
np.savez(os.path.join(HERE, 'curves_paula.npz'), z_um=z, names=np.array(list(out)), phi=np.array([np.maximum.accumulate(v) for v in out.values()]))
