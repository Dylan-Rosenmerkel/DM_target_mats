"""Check of the Si optical table (data/Si_eps_optical_130K.dat, CCDarkSens build_si_optical_limit.py) against the f-sum rule
int_0^inf w Im[-1/eps(w)] dw = (pi/2) w_p^2 (Pines & Nozieres; w_p of the 4 valence electrons = 16.6 eV -> 433 eV^2, the 2p core
edge is at 99.8 eV) and against the DarkELF GPAW RPA+LFE loss function at its smallest momentum. Writes audit/sum_rule_optical.json."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
from ldm import absorption as AB, migdal_phonon as MP   # noqa: E402

n = 4 * 2.33 / 28.0855 * 6.02214e23 * 1e6
wp = 1.0545718e-34 * np.sqrt(n * 1.602177e-19 ** 2 / (8.8541878e-12 * 9.1093837e-31)) / 1.602177e-19
w, e1, e2 = AB.load_optical()
elf = e2 / (e1 ** 2 + e2 ** 2)
out = dict(hbar_wp_eV=wp, target_eV2=np.pi / 2 * wp ** 2,
           optical=dict(int_to_60=float(np.trapezoid((w * elf)[w <= 60], w[w <= 60])), int_to_99=float(np.trapezoid((w * elf)[w <= 99], w[w <= 99])),
                        peak=float(elf.max()), peak_at=float(w[np.argmax(elf)])))
p = os.path.join(MP.EXT, 'Si_gpaw_withLFE.dat')
if os.path.exists(p):
    d = np.loadtxt(p, skiprows=1)
    om, kk = np.unique(d[:, 0]), np.unique(d[:, 1])
    d = d[np.lexsort((d[:, 1], d[:, 0]))]
    E1, E2 = d[:, 2].reshape(len(om), len(kk)), d[:, 3].reshape(len(om), len(kk))
    g = np.nan_to_num(E2 / (E1 ** 2 + E2 ** 2))[:, 1]
    out['gpaw_k_min'] = dict(k_eV=float(kk[1]), int_to_end=float(np.trapezoid(om * g, om)), end_eV=float(om[-1]), peak=float(g.max()),
                             peak_at=float(om[np.argmax(g)]))
json.dump(out, open(os.path.join(HERE, 'sum_rule_optical.json'), 'w'), indent=1)
print(json.dumps(out, indent=1))
