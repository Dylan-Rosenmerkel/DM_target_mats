"""Our 300 K minority-hole lifetime and mobility (results/minority_300K.json) against measured n+ Si data
(data/literature/minority_hole_nSi_300K.csv). -> results/compare_minority_300K.json, figures/minority_300K.png"""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
ours = json.load(open(os.path.join(TOP, 'results', 'minority_300K.json')))['rows']['300']
lN = np.log10([r['N'] for r in ours]); f = lambda k: (lambda N: np.interp(np.log10(N), lN, [r[k] for r in ours]))
rows = [l.split(',') for l in open(os.path.join(TOP, 'data', 'literature', 'minority_hole_nSi_300K.csv')) if l.startswith('Swirhun')]
N = np.array([float(r[1]) for r in rows]); tau = np.array([float(r[3]) for r in rows]) * 1e-9; mu = np.array([float(r[4]) for r in rows])
fit_tau = lambda N: 1 / (7.8e-13 * N + 1.8e-31 * N ** 2); fit_mu = lambda N: 130 + 370 / (1 + (N / 8e17) ** 1.25)
out = dict(points=[], fits=[])
for n_, t_, m_ in zip(N, tau, mu):
    d = dict(N=n_, tau_meas_ns=t_ * 1e9, tau_ours_ns=f('tau_total_s')(n_) * 1e9, mu_meas=m_, mu_ours=float(f('mu_p')(n_)),
             Ceff_meas=1 / (t_ * n_ ** 2), C_ours=float(f('C')(n_)))
    out['points'].append(d); print({k: (f'{v:.3g}') for k, v in d.items()})
for n_ in (1e19, 3e19, 1e20):
    d = dict(N=n_, tau_fit_ns=fit_tau(n_) * 1e9, tau_ours_ns=float(f('tau_total_s')(n_)) * 1e9, mu_fit=fit_mu(n_), mu_ours=float(f('mu_p')(n_)))
    out['fits'].append(d); print('fit', {k: (f'{v:.3g}') for k, v in d.items()})
r_mu = np.array([p['mu_ours'] / p['mu_meas'] for p in out['points']]); r_t = np.array([p['tau_ours_ns'] / p['tau_meas_ns'] for p in out['points']])
out['summary'] = dict(mu_ratio_mean=float(r_mu.mean()), mu_ratio_sd=float(r_mu.std(ddof=1)), tau_ratio_mean=float(r_t.mean()), tau_ratio_sd=float(r_t.std(ddof=1)))
print(out['summary'])
json.dump(out, open(os.path.join(TOP, 'results', 'compare_minority_300K.json'), 'w'), indent=1)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2)); NN = np.logspace(18.5, 20.3, 80)
a.loglog(NN, f('tau_total_s')(NN) * 1e9, 'k', label='this work (300 K)'); a.loglog(NN, fit_tau(NN) * 1e9, 'C0--', label='del Alamo et al. fit')
a.errorbar(N, tau * 1e9, yerr=0.06 * tau * 1e9, fmt='o', color='C0', label='Swirhun et al. 1986'); a.set(xlabel='N_D (cm$^{-3}$)', ylabel='hole lifetime (ns)'); a.legend(frameon=False)
b.semilogx(NN, f('mu_p')(NN), 'k', label='this work (300 K)'); b.semilogx(NN, fit_mu(NN), 'C0--', label='del Alamo et al. fit')
b.errorbar(N, mu, yerr=0.25 * mu, fmt='o', color='C0', label='Swirhun et al. 1986'); b.set(xlabel='N_D (cm$^{-3}$)', ylabel='minority-hole mobility (cm$^2$/Vs)', ylim=(0, 400)); b.legend(frameon=False)
fig.tight_layout(); fig.savefig(os.path.join(TOP, 'figures', 'minority_300K.png'), dpi=140)
