"""SrSn2As2 DM reach from the inverted-band (3D BHZ) k.p model fitted to r2SCAN+SOC bands (GPAW, experimental structure).

Pipeline: GPAW key-k bands (kx and kz lines through Gamma) -> qe_tools.fit_bhz per direction -> kp_response.BHZ3D
-> ELF(q, w) on a dense k-grid (ring included) + DFT background kappa (same w_c = 0.3 eV) -> rates.
Compared with the massive-Dirac model of s7 (same gap at Gamma, velocities and kappa).
Output: data/calculations/srsn2as2_kp_reach.json
"""
import os, sys, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from dmtargets import constants as C, rates as R, dielectric as D, kp_response as K
from dmtargets.qe_tools import fit_bhz
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.environ.get('DMT_OUT', os.path.join(ROOT, 'data', 'calculations'))
RUNS = os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs')
RHO, WC = 5.78, 0.3
NK = int(os.environ.get('NK', 110))


def line(r, pre):
    lab = r['labels']; idx = [0] + [i for i, l in enumerate(lab) if l.startswith(pre) and float(l[3:]) > 0]
    t = np.array([0.0] + [float(lab[i][3:]) for i in idx[1:]])
    v, c = np.array(r['vb'])[idx], np.array(r['cb'])[idx]
    return np.r_[-t[::-1], t[1:]], np.r_[v[::-1], v[1:]], np.r_[c[::-1], c[1:]]


BANDS = os.environ.get('BANDS', 'r2scan')       # 'tb09': shifted-grid TB09+SOC points (dft/SrSn2As2/tb09_lines.py)
SFX = '' if BANDS == 'r2scan' else '_' + BANDS


def tb09_line(r, ax):
    pts = sorted((float(k[6:]), v) for k, v in r.items() if k.startswith(f'tb09:{ax}'))
    t = np.array([0.0] + [p[0] for p in pts]); v = np.array([r['tb09:G']['Ev']] + [p[1]['Ev'] for p in pts])
    c = np.array([r['tb09:G']['Ec']] + [p[1]['Ec'] for p in pts])
    return np.r_[-t[::-1], t[1:]], np.r_[v[::-1], v[1:]], np.r_[c[::-1], c[1:]]


if BANDS == 'tb09':
    r = json.load(open(os.path.join(RUNS, 'tb09', 'tb09_lines.json')))
    # band energies cannot fix the ordering (A^2 - 2MB invariant): take it from the As-p character at Gamma
    # (normal ordering = As-p valence band; the r2SCAN inversion puts As-p in the conduction band)
    c = r['tb09:G']['char']['As_p']; n = c['nocc'] - c['lo']
    TOP = os.environ.get('TOPOLOGY') or ('inverted' if c['weights'][n] > c['weights'][n - 1] else 'trivial')
    print('TB09 As-p weight VB/CB at Gamma', c['weights'][n - 1], c['weights'][n], '->', TOP, flush=True)
    SFX += '' if TOP == 'trivial' else '_' + TOP
    fx = fit_bhz(*tb09_line(r, 'x'), kfit=0.08, topology=TOP); fz = fit_bhz(*tb09_line(r, 'z'), kfit=0.08, topology=TOP)
else:
    r = json.load(open(os.path.join(RUNS, 'gpaw', 'gpaw_r2scan_expt_soc.json')))
    fx = fit_bhz(*line(r, 'kx='), kfit=0.08); fz = fit_bhz(*line(r, 'kz='), kfit=0.08)
print('fits x/z:', {k: round(v, 4) for k, v in fx.items() if isinstance(v, float)}, {k: round(v, 4) for k, v in fz.items() if isinstance(v, float)}, flush=True)
model = K.BHZ3D(C0=0.0, M=0.5 * (fx['M'] + fz['M']), A_par=abs(fx['A_eVA']), A_z=abs(fz['A_eVA']),
                B_par=fx['B'], B_z=fz['B'], D_par=fx['D'], D_z=fz['D'])
kap = json.load(open(os.path.join(RUNS, 'kappa', 'kappa_r2scan_expt_k8.json')))
k3 = [kap['x']['kappa_bg_lf']['0.3']] * 2 + [kap['z']['kappa_bg_lf']['0.3']]
print('BHZ params', {k: round(v, 4) for k, v in model.p.items()}, '| fit rms (meV)', round(1e3 * fx['rms'], 1),
      round(1e3 * fz['rms'], 1), '| kappa', np.round(k3, 2), flush=True)
kk = np.array([[x, 0, 0] for x in np.linspace(0, 0.1, 401)])
E = model.bands(kk)[0]; gd = E[:, 2] - E[:, 1]
print(f"model: gap(Gamma) {1e3 * gd[0]:.1f} meV, min direct {1e3 * gd.min():.1f} meV at {kk[np.argmin(gd), 0]:.3f} 1/A")

t0 = time.time()
w = np.linspace(0.0005, WC, 300)
qmags = np.geomspace(1e-3, 0.6, 28)
tab = K.elf_table(model, k3, qmags, w, ndir=6, kcut=0.2, n=NK, sigma=0.003)
print(f'ELF table {time.time() - t0:.0f}s', flush=True)
absm = np.linspace(0.02, WC, 120)
abs_elf = K.absorption_elf(model, k3, absm, kcut=0.2, n=NK, sigma=0.003)
elf_kp = K.elf_interpolator(qmags, w, tab)

gapmin = float(gd.min()); vmax = C.vE + C.vesc
vF3 = [model.p['A_par'] / K.HBARC] * 2 + [model.p['A_z'] / K.HBARC]
masses = np.array([3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6])
res = {}
# w-grid top: the k.p table ends at WC; the Dirac model's band response ends at the pair cutoff 2*Lambda*min(v) (q -> 0), so its
# grid stops there (a grid running past it biases the trapezoid integral; same fix as s4/s7, 2026-10-17)
WTOP_DIRAC = min(WC, 2 * 0.1 * K.HBARC * min(vF3))
for name, fn, eth, wtop in [('kp (BHZ, ring)', elf_kp, gapmin, WC),
                            ('massive Dirac, same M, v, kappa', lambda Q, W: D.dirac_elf_angle_avg(Q, W, vF3, abs(model.p['M']), k3, 2,
                                                                                                   0.1 * K.HBARC, ndir=26), 2 * abs(model.p['M']), WTOP_DIRAC)]:
    rs = {}
    for med in ('light', 'heavy'):
        out = []
        for m in masses:
            wmax = 0.5 * m * vmax ** 2
            if wmax <= eth:
                out.append(np.inf); continue
            wg = np.geomspace(eth * 1.0001, min(wmax, wtop), 160); qg = np.geomspace(eth / vmax * 0.5, 2 * m * vmax, 200)
            out.append(float(R.reach_sigma(R.scatter_rate_per_sigma(fn, m, RHO, med, E_th=eth, q_grid=qg, w_grid=wg))))
        rs[med] = out
    res[name] = rs
    print(f"{name:34s} light:", ' '.join('%.1e' % x for x in rs['light']), '| heavy@1MeV %.1e' % rs['heavy'][5], flush=True)
kp_abs = R.reach_kappa(R.absorption_rate_per_kappa2(abs_elf, RHO))
di_abs = R.reach_kappa(R.absorption_rate_per_kappa2(D.dirac_absorption_elf(absm, vF3, abs(model.p['M']), k3, 2, 0.1 * K.HBARC), RHO))
print('absorption kappa at 1.5x gap: kp %.1e  Dirac %.1e' % (np.interp(1.5 * gapmin, absm, kp_abs), np.interp(1.5 * gapmin, absm, di_abs)))
json.dump(dict(bands=BANDS, fit_x=fx, fit_z=fz, params=model.p, fit_rms_meV=[1e3 * fx['rms'], 1e3 * fz['rms']], kappa3=k3, gap_min=gapmin, masses=masses.tolist(),
               res=res, absm=absm.tolist(), kappa_abs_kp=[float(x) for x in kp_abs], kappa_abs_dirac=[float(x) for x in di_abs],
               qmags=qmags.tolist(), w=w.tolist(), elf_table=tab.tolist()),
          open(os.path.join(OUT, f'srsn2as2_kp_reach{SFX}.json'), 'w'))
