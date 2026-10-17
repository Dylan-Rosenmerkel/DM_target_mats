"""T2 validation table: runs every numerical check quoted in latex/parts/T2_dielectric_models.tex (Table 'T2 validation').

Usage (repo root):  OMP_NUM_THREADS=1 nice python src/analysis/fig_T2_validation.py   (~2 min)
Prints one line per check: name | expected | obtained | PASS/FAIL, and writes T2_validation.json to $T2_OUT (default /tmp).
"""
from fig_T2_common import *
import json, subprocess
from scipy.special import dawsn

rows = []


def row(name, expected, obtained, ok):
    rows.append(dict(check=name, expected=expected, obtained=obtained, passed=bool(ok)))
    print(f"{'PASS' if ok else 'FAIL'} | {name} | {expected} | {obtained}", flush=True)


# ---------------- electron gas ----------------
n = 1.8e23 / C.cm**3
kF = (3 * np.pi**2 * n) ** (1 / 3); vF = kF / C.m_e; wp = D.plasma_frequency(n); kTF2 = 3 * wp**2 / vF**2
r = ((D.lindhard(0.01 * kF, 0.0, n).real - 1) * (0.01 * kF) ** 2 / kTF2)
row('Lindhard static limit (eps-1) q^2/k_TF^2 at q = 0.01 k_F', '1 (Thomas-Fermi)', f'{float(r):.5f}', abs(r - 1) < 1e-3)
r2 = (D.lindhard(2 * kF, 0.0, n).real - 1) * (2 * kF) ** 2 / kTF2
row('Lindhard static f(z=1) at q = 2 k_F', '0.5', f'{float(r2):.5f}', abs(r2 - 0.5) < 1e-3)
# plasmon: largest zero of Re eps at small q vs RPA dispersion
for qq in [0.02, 0.1]:
    w = np.linspace(0.8 * wp, 1.5 * wp, 200001)
    re = D.lindhard(qq * kF, w, n, eta=0.0).real
    s = np.where(np.diff(np.sign(re)) > 0)[0][-1]
    wpl = w[s]
    pred = np.sqrt(wp**2 + 0.6 * vF**2 * (qq * kF) ** 2)
    row(f'RPA plasmon at q = {qq} k_F vs sqrt(wp^2 + 3/5 vF^2 q^2)', f'{pred:.4f} eV (wp = {wp:.3f})', f'{wpl:.4f} eV',
        abs(wpl / pred - 1) < 2e-3)
# f-sum rules
w = np.linspace(1e-3, 80, 400001)
q = 0.3 * kF
fs_im = np.trapezoid(w * D.lindhard(q, w, n).imag, w) / (np.pi * wp**2 / 2)
row('f-sum int w Im eps_Lindhard dw / (pi wp^2/2), q = 0.3 k_F', '1', f'{fs_im:.5f}', abs(fs_im - 1) < 2e-3)
w = np.linspace(0.01, 60, 60000)
fs_m = np.trapezoid(w * D.elf(D.mermin(2000.0, w, n, 0.5)), w) / (np.pi * wp**2 / 2)
row('f-sum int w ELF_Mermin dw / (pi wp^2/2), gamma = 0.5 eV, q = 2 keV', '1 (window to 60 eV)', f'{fs_m:.4f}', abs(fs_m - 1) < 0.02)
wq = np.linspace(0.5, 40, 2000)
eL = D.lindhard(0.3 * kF, wq, n, eta=1e-4)
dm = np.max(np.abs(D.mermin(0.3 * kF, wq, n, 1e-4) - eL)) / np.max(np.abs(eL))
row('Mermin -> Lindhard for gamma -> 0 (1e-4 eV), q = 0.3 k_F', 'max|diff| / max|eps| < 1e-3', f'{dm:.1e}', dm < 1e-3)

wll = np.linspace(1e-3, 120, 600001); lam = 5.0
ll = np.trapezoid(wll * D.levine_louie_im(0.3 * kF, wll, n, lam), wll) / (np.pi * wp**2 / 2)
row('Levine-Louie (gap 5 eV) keeps the f-sum: int w Im eps dw / (pi wp^2/2), q = 0.3 k_F', '1', f'{ll:.5f}', abs(ll - 1) < 2e-3)
Dl, dl = 0.01, 9 * C.Angstrom
st_l = 4 * np.pi * C.alpha / dl * 2 / (16 * np.pi) * D._layered_G(np.array([-1e-12]), 2 * Dl, 1e4).real[0]
row('layered Dirac static limit delta eps_par vs alpha g/(3 d Delta) (Delta = 10 meV, d = 9 A, g = 2)',
    f'{C.alpha * 2 / (3 * dl * Dl):.4f}', f'{st_l:.4f}', abs(st_l / (C.alpha * 2 / (3 * dl * Dl)) - 1) < 1e-3)

# ---------------- gapped Dirac ----------------
M, A = SRSN['M'], SRSN['A_par']; v = A / HBARC
s = np.linspace(4 * M**2 * 1.0001, 0.3**2, 3000)
Iq = D._dirac_I(s, M, 1.0).imag
Ic = np.pi / 6 * np.sqrt(1 - 4 * M**2 / s) * (1 + 2 * M**2 / s)
rel = np.abs(Iq - Ic) / Ic
e_q, e_q2 = np.max(rel[s > 1.1 * 4 * M**2]), np.max(rel[s > 2 * 4 * M**2])
row('Im I(s): 200-pt Gauss-Legendre (_dirac_I) vs closed form (pi/6) beta (1+2D^2/s)', '< 1% for s > 1.1 x 4 Delta^2',
    f'{100 * e_q:.1f}% (s > 1.1x); {100 * e_q2:.2f}% (s > 2x)', e_q < 1e-2)
qv = np.array([[0.02 * HBARC, 0.0, 0.0]]); ww = np.linspace(0.01, 0.3, 300)
e_iso = D.dirac_eps(0.02 * HBARC, ww, v, M, 15.0, 2, 1e4, cut_im=False)
e_an = D.dirac_eps_aniso(qv, ww, [v] * 3, M, [15.0] * 3, 2, 1e4).ravel()
row('dirac_eps vs dirac_eps_aniso (equal v, kappa)', 'identical', f'max |diff| = {np.max(np.abs(e_iso - e_an)):.1e}',
    np.max(np.abs(e_iso - e_an)) < 1e-10)
geil = 5 / 18 * 2 * C.alpha / (np.pi * v)
row('Re eps renormalisation: code (mu = 2 v Lambda, Hochberg 2018) vs Geilhufe 2020 (mu = 2 e^{-5/6} Lambda~)',
    'convention note', f'Re eps(code) - Re eps(GKW) = (5/18) g alpha/(pi v) = {geil:.2f}', True)

# ---------------- BHZ k.p response ----------------
st = json.load(open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_dirac_vs_bhz.json')))
row('BHZ (B=D=0) vs analytic Dirac Im eps, q = 0.02/A, 80-200 meV (n=90, sigma=2 meV)', 'mean < 0.5%',
    f"mean {100 * st['mean_abs_dev']:.2f}%, max {100 * st['max_abs_dev']:.2f}%", st['mean_abs_dev'] < 5e-3)
mk = model(SRSN); k, dV = K.kgrid_ball(0.2, 90)
w = np.linspace(0.0005, W_C, 600)
kk = np.zeros((4001, 3)); kk[:, 0] = np.linspace(0, 0.1, 4001); E = mk.bands(kk)[0]
Eind = E[:, 2].min() - E[:, 1].max()
for qq in [0.0, 0.02, 0.028]:
    im = K.im_eps(mk, np.array([max(qq, 1e-3), 0, 0]), w, k, dV, 0.003)
    lo = w < Eind - 5 * 0.003
    row(f'no absorption below E_g,ind - 5 sigma ({1e3 * (Eind - 0.015):.1f} meV), SrSn2As2, q = {max(qq, 1e-3)}/A',
        'max Im eps(below)/max Im eps < 1e-5', f'{im[lo].max() / im.max():.1e}', im[lo].max() / im.max() < 1e-5)
# matrix-element identity  sum_{c,v} |<c,k+q|v,k>|^2 = 1 - hhat(k+q).hhat(k)   (projector trace)
kr = k[::97]; qv0 = np.array([0.03, 0.01, -0.02])
_, U1 = mk.bands(kr); _, U2 = mk.bands(kr + qv0)
sm = (np.abs(np.einsum('nia,nib->nab', U2.conj(), U1)) ** 2)[:, 2:, :2].sum(axis=(1, 2))
def hhat(kk_, p=SRSN):
    kp2 = kk_[:, 0]**2 + kk_[:, 1]**2
    h = np.stack([p['M'] - p['B_par'] * kp2 - p['B_z'] * kk_[:, 2]**2, p['A_par'] * kk_[:, 0], p['A_par'] * kk_[:, 1], p['A_z'] * kk_[:, 2]], -1)
    return h / np.linalg.norm(h, axis=1)[:, None]
dme = np.max(np.abs(sm - (1 - np.sum(hhat(kr + qv0) * hhat(kr), 1))))
row('sum over Kramers pairs |<c,k+q|v,k>|^2 = 1 - hhat(k+q).hhat(k)', '< 1e-10', f'{dme:.1e}', dme < 1e-10)
# first-moment (partial f-sum) normalisation: int w Im eps dw  vs  direct sum over transitions
qv = np.array([0.02, 0, 0]); wl = np.linspace(0.0005, 3.0, 6000)
im = K.im_eps(mk, qv, wl, k, dV, 0.003)
E1, U1 = mk.bands(k); E2, U2 = mk.bands(k + qv)
ov = (np.abs(np.einsum('nia,nib->nab', U2.conj(), U1)) ** 2)[:, 2:, :2]; dE = E2[:, 2:, None] - E1[:, None, :2]
sel = dE < 2.9
direct = 4 * np.pi**2 * C.alpha / (0.02 * HBARC) ** 2 * np.sum((ov * dE)[sel]) * dV / (2 * np.pi) ** 3 * HBARC**3
m1 = np.trapezoid(wl * im, wl)
row('first moment int w Im eps dw vs direct k-sum (4 pi^2 alpha/q^2) sum |M|^2 dE', 'ratio 1 (+-1e-3)',
    f'{m1 / direct:.5f}', abs(m1 / direct - 1) < 1e-3)
# JDOS Dirac limit
wj = np.linspace(0, W_C, 601)
J = jdos(model(dirac_limit(SRSN)), wj, n=90)
we = np.linspace(0, W_C + 0.03, 661)
Ja = gauss_smooth(we, dirac_jdos_analytic(we, M, SRSN['A_par'] ** 2 * SRSN['A_z']), 0.003)[:601]
selj = (wj > 0.1) & (wj < 0.28)
dj = np.mean(np.abs(J[selj] / Ja[selj] - 1))
row('q=0 JDOS, Dirac limit: histogram vs analytic w sqrt(w^2/4-M^2)/(2 pi^2 A_x A_y A_z)', 'mean < 1%', f'{100 * dj:.2f}%', dj < 0.01)
# optical (absorption) limit q0 = 1e-3/A, Dirac limit vs analytic q = 0
md = model(dirac_limit(SRSN)); k2, dV2 = K.kgrid_ball(0.15, 90)
wo = np.linspace(0.0005, 0.25, 500)
imo = K.im_eps(md, np.array([1e-3, 0, 0]), wo, k2, dV2, 0.002)
ana = D.dirac_eps_aniso(np.array([[1e-3 * HBARC, 0, 0]]), wo, np.array([A, A, SRSN['A_z']]) / HBARC, M, [1] * 3, 2, 1e5).imag.ravel()
we2 = np.linspace(wo[0], wo[-1] + 0.02, 540)
ana_s = gauss_smooth(we2, D.dirac_eps_aniso(np.array([[1e-3 * HBARC, 0, 0]]), we2, np.array([A, A, SRSN['A_z']]) / HBARC, M, [1] * 3, 2,
                                            1e5).imag.ravel(), 0.002)[:len(wo)]
so = (wo > 0.08) & (wo < 0.2)
do = np.mean(np.abs(imo[so] / ana_s[so] - 1))
row('absorption limit q0 = 1e-3/A (B=D=0) vs analytic optical Im eps_xx', 'mean < 1%', f'{100 * do:.2f}%', do < 0.01)
# ring formulas
for p, lab in [(RING, 'ring demo'), (SRSN, 'SrSn2As2 (in-plane)')]:
    mm = model(p); kx = np.zeros((20001, 3)); kx[:, 0] = np.linspace(0, 0.1, 20001); E = mm.bands(kx)[0]; g = E[:, 2] - E[:, 1]
    k0 = np.sqrt((2 * p['M'] * p['B_par'] - p['A_par'] ** 2) / (2 * p['B_par'] ** 2))
    gmin = p['A_par'] / p['B_par'] * np.sqrt(4 * p['M'] * p['B_par'] - p['A_par'] ** 2)
    row(f'ring radius k0 = sqrt((2MB-A^2)/2B^2), {lab}', f'{k0:.5f} 1/A', f'{kx[g.argmin(), 0]:.5f} 1/A', abs(kx[g.argmin(), 0] - k0) < 2e-5)
    row(f'min direct gap (A/B) sqrt(4MB-A^2), {lab}', f'{1e3 * gmin:.3f} meV', f'{1e3 * g.min():.3f} meV', abs(g.min() - gmin) < 1e-5)
# VB 'Mexican hat' maximum (D-driven) for SrSn2As2: solve 2 D R = 2B(Bt - M) + A^2 (t = k^2)
p = SRSN; Dp, Bp, Ap, Mp = p['D_par'], p['B_par'], p['A_par'], p['M']
a2 = 4 * Dp**2 * Bp**2 - 4 * Bp**4; a1 = 4 * Dp**2 * (Ap**2 - 2 * Mp * Bp) - 2 * (2 * Bp**2) * (Ap**2 - 2 * Bp * Mp)
a0 = 4 * Dp**2 * Mp**2 - (Ap**2 - 2 * Bp * Mp) ** 2
roots = [t for t in np.roots([a2, a1, a0]) if np.isreal(t) and t.real > 0]
kx = np.zeros((20001, 3)); kx[:, 0] = np.linspace(0, 0.1, 20001); E = model(SRSN).bands(kx)[0]
kvb = kx[E[:, 1].argmax(), 0]
row('VB maximum ring (D-driven) k_VB from quadratic in k^2, SrSn2As2', ', '.join(f'{np.sqrt(t.real):.4f}' for t in roots) + ' 1/A',
    f'{kvb:.4f} 1/A', any(abs(np.sqrt(t.real) - kvb) < 2e-4 for t in roots))
row('indirect gap of the SrSn2As2 BHZ model (VB ring -> CB Gamma)', '39 meV (r2SCAN+SOC DFT, HANDOFF)', f'{1e3 * Eind:.1f} meV', abs(Eind - 0.039) < 0.005)

# ---------------- Kramers-Kronig ----------------
kj = json.load(open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_kk.json')))
row('KK (kk_real), Gaussian line s = 3 meV, static value Re(0)', 'exact (Dawson)', f"rel err {kj['gauss_static_rel_err_kp']:.1e}",
    kj['gauss_static_rel_err_kp'] < 1e-3)
row('KK (kk_real) pointwise, production grid dw = 1 meV = sigma/3', 'max rel err < 5%', f"{100 * kj['gauss_max_rel_err_kp']:.1f}%",
    kj['gauss_max_rel_err_kp'] < 0.05)
row('KK (kk_real) pointwise, 4x finer grid dw = 0.25 meV', 'max rel err < 5%', f"{100 * kj['gauss_max_rel_err_kp_fine']:.1f}%",
    kj['gauss_max_rel_err_kp_fine'] < 0.05)
row('KK subtracted, gapped Dirac q=0: Re(w)-Re(0) vs closed form (w <= 0.3 eV)', 'abs err << 5.6 (scale)',
    f"max {kj['dirac_max_abs_err']:.3f} (at the 2M cusp)", kj['dirac_max_abs_err'] < 0.05 * kj['dirac_scale'])
# effect of the KK grid on the BHZ ELF (300 vs 1200 energies)
qh = np.array([1.0, 0, 0]); k3, dV3 = K.kgrid_ball(0.2, 80)
w3 = np.linspace(0.001, W_C, 300); w12 = np.linspace(0.001, W_C, 1200)
i3 = K.im_eps(mk, 0.02 * qh, w3, k3, dV3, 0.003); i12 = K.im_eps(mk, 0.02 * qh, w12, k3, dV3, 0.003)
e3 = i3 / ((KAPPA_BG[0] + K.kk_real(w3, i3)) ** 2 + i3**2)
e12 = i12 / ((KAPPA_BG[0] + K.kk_real(w12, i12)) ** 2 + i12**2)
e12i = np.interp(w3, w12, e12); sel3 = w3 < 0.25
de = np.max(np.abs(e3 - e12i)[sel3]) / e12.max(); di = abs(np.trapezoid(e3, w3) / np.trapezoid(e12, w12) - 1)
row('BHZ ELF, q = 0.02/A x: 300 vs 1200 energy points (KK grid)', 'pointwise < 5% of peak; integral < 1%',
    f'{100 * de:.1f}% ; {100 * di:.2f}%', de < 0.05 and di < 0.01)
# dielectric.kk_real_from_imag singular-point bug
w6 = np.linspace(0, 3.0, 6000)
eps6 = 3.0 + 5.0 * 0.1**2 / (0.1**2 - w6**2 - 1j * 0.01 * w6)
r6 = D.kk_real_from_imag(w6, eps6.imag) + 2.0
nbad = int(np.sum(np.abs(r6 - eps6.real) > 100))
row('dielectric.kk_real_from_imag on linspace(0,3,6000) (Lorentz oscillator)', 'no spikes', f'{nbad} grid points with |error| > 1e2 '
    f'(max {np.max(np.abs(r6 - eps6.real)):.1e})', nbad == 0)

# ---------------- unit tests ----------------
pt = subprocess.run(['python', '-m', 'pytest', '-q', 'src/tests'], cwd=ROOT_DIR if (ROOT_DIR := fs.ROOT) else None,
                    capture_output=True, text=True)
last = [l for l in pt.stdout.strip().splitlines() if l.strip()][-1]
row('python -m pytest -q src/tests', 'all pass', last, pt.returncode == 0)
json.dump(rows, open(os.path.join(os.environ.get('T2_OUT', '/tmp'), 'T2_validation.json'), 'w'), indent=1)
print(f"{sum(r['passed'] for r in rows)}/{len(rows)} passed")
