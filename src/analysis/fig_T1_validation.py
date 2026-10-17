"""T1 validation suite: runs every check of the validation table and makes the figure T1_validation.

Output: latex/figures/T1_validation.{pdf,png} and latex/figures/T1_validation.json (all numbers quoted in T1).
Run: OMP_NUM_THREADS=1 nice python src/analysis/fig_T1_validation.py   (~3 min)
"""
import json, subprocess, os
import numpy as np
import matplotlib.pyplot as plt
from fig_T1_common import (C, R, halo, D, VMAX, speed_dist, norm_numeric, eta_numeric, elf_free, IDEAL,
                           rate_dirac)
from figstyle import use, save, SERIES, FIGDIR, ROOT

use()
out = {}
kms = C.c_kms

# ------------------------------------------------------------------ V1-V4: halo
out['norm_f'] = norm_numeric()
vgrid = np.linspace(0, 775, 32) / kms
en = np.array([eta_numeric(x) for x in vgrid]); ec = halo.eta(vgrid)
out['eta_maxdev'] = float(np.max(np.abs(ec / en - 1)))
vfine = np.linspace(1, 770, 120) / kms
eta_res = np.abs(halo.eta(vfine) / np.array([eta_numeric(x) for x in vfine]) - 1)
out['eta0_closed'] = float(halo.eta(np.array([0.0]))[0] / kms)        # s/km
rng = np.random.default_rng(1)
u = rng.normal(scale=C.v0 / np.sqrt(2), size=(2_100_000, 3)); u = u[np.linalg.norm(u, axis=1) < C.vesc][:2_000_000]
vlab = np.linalg.norm(u - np.array([0, 0, C.vE]), axis=1)
inv = 1 / (vlab * kms)
out['eta0_MC'] = float(inv.mean()); out['eta0_MC_err'] = float(inv.std() / np.sqrt(inv.size))
vb = (C.vesc - C.vE)
out['eta_jump_at_vesc_minus_vE'] = float(abs(halo.eta(np.array([vb * (1 - 1e-12)]))[0] / halo.eta(np.array([vb * (1 + 1e-12)]))[0] - 1))
out['eta_above_vmax'] = float(np.max(np.abs(halo.eta(np.array([VMAX, 1.01 * VMAX, 2 * VMAX])))))
vv = np.linspace(0, VMAX, 200001)
out['mean_v_kms'] = float(np.trapezoid(vv * speed_dist(vv), vv) * kms)
out['mean_v_MC_kms'] = float(vlab.mean() * kms)
# eta = int dv F(v)/v  (closed-form eta vs analytic speed distribution)
out['eta_vs_F_maxdev'] = float(max(abs(np.trapezoid((speed_dist(vv) / np.where(vv > 0, vv, 1))[vv >= x], vv[vv >= x])
                                       / halo.eta(np.array([x]))[0] - 1) for x in np.array([0.0, 100, 300, 500]) / kms))
print('halo:', {k: out[k] for k in out})


# ------------------------------------------------------------------ V6-V8: free electrons at rest, three mediators
def analytic_free(m, n, rhoT, med, qmin):
    """R per sigma=1 cm^2 for free electrons at rest, q in [qmin, 2 mu v]  (events/kg/yr)."""
    mu = m * C.m_e / (m + C.m_e); q0 = C.q0_ref
    v = np.linspace(qmin / (2 * mu), VMAX, 40001); F = speed_dist(v)
    if med == 'heavy':
        g = (4 * mu**2 * v**2 - qmin**2) / (4 * mu**2 * v)
    elif med == 'light':
        g = q0**4 / (4 * mu**2 * v) * (1 / qmin**2 - 1 / (4 * mu**2 * v**2))
    else:
        g = q0**2 / (2 * mu**2 * v) * np.log(2 * mu * v / qmin)
    avg = np.trapezoid(F * g, v)
    rhoT_n = rhoT * C.gram / C.cm**3
    return C.rho_chi / m * n * C.cm**2 * avg / rhoT_n * C.kg * C.year


n_e, rhoT = 1e23 / C.cm**3, 2.0
free = {}
for m in [1e6, 1e7, 1e8]:
    mu = m * C.m_e / (m + C.m_e)
    qmin = 0.05 * 2 * mu * VMAX
    qg = np.geomspace(qmin, 2 * mu * VMAX * 1.02, 1500)
    wg = np.geomspace(0.8 * qmin**2 / (2 * C.m_e), 2 * mu**2 * VMAX**2 / C.m_e * 1.1, 5000)
    for med in ['heavy', 'light', 'edm']:
        num = R.scatter_rate_per_sigma(elf_free(n_e, 0.01), m, rhoT, med, q_grid=qg, w_grid=wg)
        an = analytic_free(m, n_e, rhoT, med, qmin)
        free[f'{m:.0e}_{med}'] = dict(m=m, med=med, num=num, an=an, ratio=num / an)
        print(f'free e: m={m:.0e} {med:5s} num={num:.5e} an={an:.5e} ratio-1={num/an-1:+.2e}', flush=True)
out['free'] = free

# ------------------------------------------------------------------ V9-V11: units / dimensional checks in CGS
# heavy mediator, free electrons, no q cut: R = (rho_chi/m) n_e sigma <v> / rho_T  (pure CGS, no natural units)
GeV_per_g = 5.60958860e23; kms_cms = 1e5; yr_s = 3.15576e7; hbar = 6.582119569e-16
m = 1e7
r_cgs = (0.3 / (m / 1e9)) * 1e23 * 1.0 * (out['mean_v_kms'] * kms_cms) / (rhoT * 1e-3) * yr_s   # per kg per yr
r_lib = analytic_free(m, n_e, rhoT, 'heavy', 1e-12)     # natural-unit route (dmtargets.constants conversions)
out['cgs_heavy'] = dict(cgs=r_cgs, natural=r_lib, ratio=r_lib / r_cgs)
# absorption: R/kappa^2 = W rho_chi/rho_T, with rho_chi in eV/cm^3 and rho_T in g/cm^3 -> divide by hbar [eV s]
r_abs_cgs = 0.3e9 / (1.0 * hbar) * 1e3 * yr_s       # W = 1, rho_T = 1 g/cc, per kg per yr
r_abs_lib = float(R.absorption_rate_per_kappa2(1.0, 1.0))
out['cgs_abs'] = dict(cgs=r_abs_cgs, lib=r_abs_lib, ratio=r_abs_lib / r_abs_cgs)
ma = 0.05
r_alp = float(R.alp_rate_per_gaee2(1.0, ma, 1.0))
out['alp_ratio'] = dict(lib=r_alp / r_abs_lib, hochberg_C5=3 * ma**2 / (4 * C.m_e**2 * 4 * np.pi * C.alpha))
print('units:', out['cgs_heavy'], out['cgs_abs'], out['alp_ratio'])

# ------------------------------------------------------------------ V12: mediator q^-4 / q^-2 scaling on a narrow-q ELF
qs = 300.0
narrow = lambda Q, W: np.exp(-0.5 * (np.log(Q / qs) / 0.002) ** 2) * (W > 0.01) * (W < 0.02)
qg = qs * np.exp(np.linspace(-0.02, 0.02, 801)); wg = np.linspace(0.01, 0.02, 201)
rl = R.scatter_rate_per_sigma(narrow, 1e6, 1, 'light', q_grid=qg, w_grid=wg)
rh = R.scatter_rate_per_sigma(narrow, 1e6, 1, 'heavy', q_grid=qg, w_grid=wg)
re_ = R.scatter_rate_per_sigma(narrow, 1e6, 1, 'edm', q_grid=qg, w_grid=wg)
out['scaling'] = dict(light_over_heavy=rl / rh, expect_light=(C.q0_ref / qs) ** 4, edm_over_heavy=re_ / rh,
                      expect_edm=(C.q0_ref / qs) ** 2)
print('scaling:', out['scaling'])

# ------------------------------------------------------------------ V13: kinematic threshold (rate = 0 below m_min = 2 E_th / v_max^2)
Eth = 2 * IDEAL['Delta']; mmin = 2 * Eth / VMAX**2
flat = lambda Q, W: np.ones_like(Q * W) * 1e-3
out['threshold'] = dict(m_min=mmin, below=R.scatter_rate_per_sigma(flat, 0.999 * mmin, 3, 'heavy', E_th=Eth),
                        above=R.scatter_rate_per_sigma(flat, 1.2 * mmin, 3, 'heavy', E_th=Eth))
print('threshold:', out['threshold'])

# ------------------------------------------------------------------ V14: regression vs published table (03_calculations.md)
pub = {'light_3e4': 1.1e-42, 'light_1e5': 5.9e-42, 'light_1e6': 3.1e-40, 'heavy_1e6': 4e-35}
cj = json.load(open(os.path.join(ROOT, 'data', 'calculations', 'candidates.json')))
ms = cj['masses']; idl = cj['res']['ideal Dirac (Hochberg)']
reg = {}
for k, v in pub.items():
    med, mm = k.split('_'); mm = float(mm)
    ours = float(R.reach_sigma(rate_dirac(mm, med)))
    js = idl[med][ms.index(mm)]
    reg[k] = dict(published=v, json=js, ours_iso=ours, rel_json=ours / js - 1)
    print('regression', k, reg[k])
Wabs = D.dirac_absorption_elf(np.array([2 * Eth]), [IDEAL['vF']] * 3, IDEAL['Delta'], [IDEAL['kappa']] * 3, 2, IDEAL['Lam'])
reg['kappa_at_2gap'] = dict(published=6e-16, ours=float(R.reach_kappa(R.absorption_rate_per_kappa2(Wabs, IDEAL['rho']))[0]))
print('kappa', reg['kappa_at_2gap'])
out['regression'] = reg

# ------------------------------------------------------------------ V15: unit tests
p = subprocess.run(['python', '-m', 'pytest', '-q', os.path.join(ROOT, 'src', 'tests')], capture_output=True, text=True,
                   env=dict(os.environ, OMP_NUM_THREADS='1'))
out['pytest'] = p.stdout.strip().splitlines()[-1]
print('pytest:', out['pytest'])

json.dump(out, open(f'{FIGDIR}/T1_validation.json', 'w'), indent=1, default=float)

# ------------------------------------------------------------------ figure
fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.6))
ax = axs[0]
ax.semilogy(vfine * kms, np.where(eta_res > 0, eta_res, 1e-17), 'o', color=SERIES[0], ms=2.5, mfc='white', mew=0.7)
ax.axhline(2.2e-16, color='0.4', lw=0.7, ls=':'); ax.text(10, 3e-16, 'double-precision eps', fontsize=6.5, color='0.3')
ax.set_xlabel(r'$v_{\min}$ [km/s]'); ax.set_ylabel(r'$|\eta_{\rm closed}/\eta_{\rm quad}-1|$')
ax.set_title(r'(a) $\eta$: closed form vs quadrature', loc='left'); ax.set_ylim(1e-17, 1e-8)
ax = axs[1]
mk = {'heavy': ('o', '-'), 'light': ('s', '--'), 'edm': ('^', ':')}
for i, med in enumerate(['heavy', 'light', 'edm']):
    mm = [free[f'{m:.0e}_{med}']['m'] for m in [1e6, 1e7, 1e8]]
    rr = [free[f'{m:.0e}_{med}']['ratio'] - 1 for m in [1e6, 1e7, 1e8]]
    ax.loglog(np.array(mm) / 1e6, np.abs(rr), ls=mk[med][1], marker=mk[med][0], color=SERIES[i], lw=1.0,
              mfc='white' if i else SERIES[i],
              label={'heavy': r'heavy ($F=1$)', 'light': r'light ($F=q_0^2/q^2$)', 'edm': r'EDM ($F=q_0/q$)'}[med])
ax.axhline(1e-2, color='0.4', lw=0.7, ls=':'); ax.text(1.05, 1.2e-2, '1%', fontsize=7, color='0.3')
ax.set_ylim(1e-7, 3)
ax.set_xlabel(r'$m_\chi$ [MeV]'); ax.set_ylabel(r'$|R_{\rm num}/R_{\rm analytic}-1|$')
ax.set_title('(b) free electrons at rest', loc='left')
ax.legend(fontsize=6.8, loc='upper right', ncol=1)
fig.tight_layout()
save(fig, 'T1_validation')
