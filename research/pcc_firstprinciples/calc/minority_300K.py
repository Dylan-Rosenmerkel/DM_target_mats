"""Our minority-hole parameters in n+ Si at 300 K (and 135 K for reference), for comparison with measured n+ data:
Auger coefficient C(T, n) of the default law (calculated x three-body Coulomb factor), the Auger lifetime 1/(C n^2), the model's
total lifetime (Auger + the empirical SRH term of cce_models.lifetime_p), and our minority-hole mobility (hole_mobility_fp_mott_Tscan).
-> results/minority_300K.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path[:0] = [TOP, os.path.join(TOP, 'auger')]
import auger_default as ad  # noqa: E402
from compare_paula import cm  # noqa: E402
mob = json.load(open(os.path.join(TOP, 'results', 'hole_mobility_fp_mott_Tscan.json')))
Ns = np.logspace(18, np.log10(3e20), 14)
out = dict(doc=__doc__, rows={})
for T in (300.0, 135.0):
    C = ad.law(T=T); n = cm.free_electrons_fd(Ns, T)
    tb = mob['T'][f'{T:.0f}']['table']
    mu = np.interp(np.log10(Ns), np.log10([r['N'] for r in tb]), [r['mu'] for r in tb])
    rows = []
    for N_, n_, mu_ in zip(Ns, n, mu):
        c = float(C(n_)); tA = 1 / (c * n_ ** 2); t = float(cm.lifetime_p(n_, N_, C))
        rows.append(dict(N=float(N_), n=float(n_), C=c, tau_auger_s=tA, tau_total_s=t, mu_p=float(mu_)))
        print(f'T {T:.0f} N {N_:.2e} n {n_:.2e}  C {c:.2e}  tau_A {tA:.2e} s  tau {t:.2e} s  mu_p {mu_:.0f}')
    out['rows'][f'{T:.0f}'] = rows
json.dump(out, open(os.path.join(TOP, 'results', 'minority_300K.json'), 'w'), indent=1)
