"""Technical report T5: sensitivity scans of the SrSn2As2 dark-matter reach with first-principles inputs.

What it does (all with the library, nothing re-implemented except bookkeeping):
  1. Builds Im eps_kp(q, w) tables of the 3D BHZ model (dmtargets.kp_response.im_eps on kgrid_ball) for the baseline
     r2SCAN+SOC parameters and for variants: M (gap) scan, A (velocity) scan, k-ball cutoff, B=D=0 (pure massive Dirac),
     ndir and broadening checks. Tables are cached (npz) so kappa / w_c / free-carrier variants reuse them.
  2. ELF = <Im eps / |kappa_bg(qhat) + Re eps_kp + i Im eps_kp (+ eps_free - 1)|^2>_qhat, Re eps_kp by KK on [0, w_c]
     (same construction as kp_response.elf_table; checked against it below).
  3. Reach sigma_e (light/heavy mediator; rates.scatter_rate_per_sigma, 1 kg yr, 3 events) and dark-photon kappa.
  4. Reference models on a dense mass grid: massive Dirac with the same parameters (s8 settings), old layered
     literature-parameter model (s6), ZrTe5 and the ideal Dirac benchmark (s4).
  5. Free carriers: Mermin term (dielectric.mermin) for p = 1e17..1e21 cm^-3, m* = 0.2 m_e, gamma = 10 meV.
Run:  OMP_NUM_THREADS=1 nice python src/analysis/t5_scans.py      (~30 min on a shared 4-core box; tables cached in T5_CACHE)\n      ... --extra   only (re)adds the KK-consistent Dirac reference (B=D=0 validation) to the existing JSON
Output: data/calculations/srsn2as2_T5_scans.json
"""
import os, sys, json, time, hashlib
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
from dmtargets import constants as C, rates as R, dielectric as D, kp_response as K

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
OUT = os.environ.get('DMT_OUT', os.path.join(ROOT, 'data', 'calculations'))
CACHE = os.environ.get('T5_CACHE', '/tmp/claude-0/-home-user-DM-target-mats/24d061b1-e67b-55c6-9aed-831e226b02ed/scratchpad/t5cache')
os.makedirs(CACHE, exist_ok=True)
NPROC = int(os.environ.get('T5_NPROC', 3))
RHO, VMAX, HB = 5.78, C.vE + C.vesc, K.HBARC

kpj = json.load(open(os.path.join(OUT, 'srsn2as2_kp_reach.json')))
P0 = {k: float(v) for k, v in kpj['params'].items()}
kapj = json.load(open(os.path.join(ROOT, 'dft', 'SrSn2As2', 'runs', 'kappa', 'kappa_r2scan_expt_k8.json')))
KAP = {wc: [kapj['x']['kappa_bg_lf'][wc]] * 2 + [kapj['z']['kappa_bg_lf'][wc]] for wc in ('0.2', '0.3', '0.4')}
QM = np.geomspace(1e-3, 0.6, 28)               # |q| grid, 1/A (same as s8)
W = np.arange(0.0005, 0.40001, 0.001)          # w grid, eV (starts near 0 for KK; s8: linspace(0.0005,0.3,300))
WC0 = 0.3
MASSES = np.array([3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6])
DENSE = np.geomspace(1.0e4, 1.0e7, 25)
ABSM_REF = np.geomspace(3e-3, 1.0, 60)


# ----------------------------------------------------------------------------------------------- band-structure helpers
def gaps(p):
    """min direct gap, indirect gap (min CB - max VB) on a (k_par, k_z) grid, ring radius of the VB maximum."""
    kp, kz = np.meshgrid(np.linspace(0, 0.15, 301), np.linspace(0, 0.15, 151), indexing='ij')
    k = np.stack([kp.ravel(), 0 * kp.ravel(), kz.ravel()], -1)
    E = K.BHZ3D(**p).bands(k)[0]
    i = np.argmax(E[:, 1])
    return float((E[:, 2] - E[:, 1]).min()), float(E[:, 2].min() - E[:, 1].max()), float(np.hypot(k[i, 0], k[i, 2]))


# ----------------------------------------------------------------------------------------------- Im eps tables (cached)
def _key(d):
    return hashlib.md5(json.dumps(d, sort_keys=True).encode()).hexdigest()[:12]


def im_job(spec):
    """spec: dict(p=params, ndir, kcut, n, sigma). Returns cache path of npz with im (nq, ndir, nw) and im_abs (2, nw)."""
    path = os.path.join(CACHE, 'im_' + _key(spec) + '.npz')
    if os.path.exists(path):
        return path
    t0 = time.time(); model = K.BHZ3D(**spec['p'])
    k, dV = K.kgrid_ball(spec['kcut'], spec['n'])
    nd = spec['ndir']; th = (np.arange(nd) + 0.5) / nd * np.pi / 2
    im = np.zeros((len(QM), nd, len(W)))
    for i, qm in enumerate(QM):
        for j, t in enumerate(th):
            im[i, j] = K.im_eps(model, qm * np.array([np.sin(t), 0, np.cos(t)]), W, k, dV, spec['sigma'])
    im_abs = np.array([K.im_eps(model, 1e-3 * np.array(e, float), W, k, dV, spec['sigma']) for e in ([1, 0, 0], [0, 0, 1])])
    np.savez(path, im=im, im_abs=im_abs, th=th)
    print(f"  table {spec.get('tag', '')} done in {time.time() - t0:.0f}s", flush=True)
    return path


def elf_from_im(path, k3, wc=WC0, extra=None):
    """Direction-averaged ELF on (QM, W[w<=wc]); extra(q_eV, w) -> complex (eps_free - 1) added to eps (isotropic)."""
    z = np.load(path); im, th = z['im'], z['th']
    sel = W <= wc + 1e-9; w = W[sel]; wt = np.sin(th) / np.sin(th).sum(); kap = np.asarray(k3, float)
    out = np.zeros((len(QM), sel.sum()))
    for i, qm in enumerate(QM):
        ex = 0 if extra is None else extra(qm * HB, w)
        for j, t in enumerate(th):
            qh = np.array([np.sin(t), 0, np.cos(t)]); ii = im[i, j, sel]
            eps = kap @ qh ** 2 + K.kk_real(w, ii) + 1j * ii + ex
            out[i] += wt[j] * np.imag(-1 / eps)
    return w, out


def abs_from_im(path, k3, wc=WC0, extra=None):
    z = np.load(path); sel = W <= wc + 1e-9; w = W[sel]; out = 0
    for ax, (wgt, kk) in enumerate([(2 / 3, k3[0]), (1 / 3, k3[2])]):
        ii = z['im_abs'][ax, sel]
        eps = kk + K.kk_real(w, ii) + 1j * ii + (0 if extra is None else extra(1e-3 * HB, w))
        out = out + wgt * np.imag(-1 / eps)
    return w, out


# ----------------------------------------------------------------------------------------------- rates
def reach(fn, eth, masses, wtop):
    res = {}
    for med in ('light', 'heavy'):
        r = []
        for m in masses:
            wmax = 0.5 * m * VMAX ** 2
            if wmax <= eth:
                r.append(np.inf); continue
            wg = np.geomspace(eth * 1.0001, min(wmax, wtop), 160); qg = np.geomspace(eth / VMAX * 0.5, 2 * m * VMAX, 200)
            r.append(float(R.reach_sigma(R.scatter_rate_per_sigma(fn, m, RHO, med, E_th=eth, q_grid=qg, w_grid=wg))))
        res[med] = r
    return res


def dR_dlnw(fn, eth, m, med, wtop, nw=160, nq=200):
    """Differential rate dR/dln(w) [events/(kg yr) per cm^2 of sigma_e], same integrand/prefactor as rates.py."""
    wmax = 0.5 * m * VMAX ** 2
    wg = np.geomspace(eth * 1.0001, min(wmax, wtop), nw); qg = np.geomspace(eth / VMAX * 0.5, 2 * m * VMAX, nq)
    Q, Wm = np.meshgrid(qg, wg, indexing='ij'); vm = Wm / Q + Q / (2 * m)
    ig = Q ** 3 * R.F_DM(Q, med) ** 2 * fn(Q, Wm) * R.eta_shm(vm.ravel()).reshape(vm.shape)
    inner = np.trapezoid(ig, qg, axis=0)
    mu = m * C.m_e / (m + C.m_e); rhoT = RHO * C.gram / C.cm ** 3
    pref = C.rho_chi * C.cm ** 2 / (m * rhoT * mu ** 2 * 8 * np.pi ** 2 * C.alpha) * C.kg * C.year
    tot = R.scatter_rate_per_sigma(fn, m, RHO, med, E_th=eth, q_grid=qg, w_grid=wg)
    return wg, pref * inner * wg, float(pref * np.trapezoid(inner, wg)), float(tot)


# ----------------------------------------------------------------------------------------------- reference models
def ref_job(args):
    name, kind, par, med, masses, nquad = args
    D._xg, D._wg = np.polynomial.legendre.leggauss(nquad); D._xg = 0.5 * (D._xg + 1); D._wg = 0.5 * D._wg
    vmax = VMAX; out = []
    if kind == 'dirac':
        v3, gap, k3, g, Lam, rho, ndir = par
        fn = lambda Q, Wx: D.dirac_elf_angle_avg(Q, Wx, v3, gap / 2, k3, g, Lam, ndir=ndir)
        wtop = 2 * Lam * min(v3) * 1.2
    else:
        v, gap, k3, d, g, Ec, rho = par
        fn = lambda Q, Wx: D.layered_elf_angle_avg(Q, Wx, v, gap / 2, k3, d, g, Ec, ndir=26)
        wtop = Ec
    for m in masses:
        wmax = 0.5 * m * vmax ** 2
        if wmax <= gap:
            out.append(np.inf); continue
        wg = np.geomspace(gap * 1.0001, min(wmax, wtop), 120 if kind == 'dirac' else 140)   # s4: 120, s6: 140
        qg = np.geomspace(gap / vmax * 0.5, 2 * m * vmax, 160)
        out.append(float(R.reach_sigma(R.scatter_rate_per_sigma(fn, m, rho, med, E_th=gap, q_grid=qg, w_grid=wg))))
    return name, med, out


def s8_dirac_job(args):
    """Massive Dirac with the k.p parameters exactly as in s8 (Lambda 0.1/A, 200-node quadrature, grids 160 x 200, w <= w_c)."""
    name, v3, Delta, k3, Lam, med, masses, wtop = args
    D._xg, D._wg = np.polynomial.legendre.leggauss(200); D._xg = 0.5 * (D._xg + 1); D._wg = 0.5 * D._wg
    fn = lambda Q, Wx: D.dirac_elf_angle_avg(Q, Wx, v3, Delta, k3, 2, Lam, ndir=26)
    out = []
    for m in masses:
        wmax = 0.5 * m * VMAX ** 2; eth = 2 * Delta
        if wmax <= eth:
            out.append(np.inf); continue
        wg = np.geomspace(eth * 1.0001, min(wmax, wtop), 160); qg = np.geomspace(eth / VMAX * 0.5, 2 * m * VMAX, 200)
        out.append(float(R.reach_sigma(R.scatter_rate_per_sigma(fn, m, RHO, med, E_th=eth, q_grid=qg, w_grid=wg))))
    return name, med, out


def main():
    t0 = time.time()
    base = dict(p=P0, ndir=6, kcut=0.2, n=50, sigma=0.003)
    variants = {'base': base}
    for M in (0.0115, 0.0153, 0.0303, 0.035, 0.045):
        variants[f'M={M}'] = dict(base, p=dict(P0, M=M))
    for s in (0.8, 0.9, 1.1, 1.2):
        variants[f'A x{s}'] = dict(base, p=dict(P0, A_par=P0['A_par'] * s, A_z=P0['A_z'] * s))
    variants['kcut=0.15'] = dict(base, kcut=0.15, n=38)
    variants['kcut=0.25'] = dict(base, kcut=0.25, n=62)
    variants['B=D=0'] = dict(base, p=dict(P0, B_par=0.0, B_z=0.0, D_par=0.0, D_z=0.0))
    variants['ndir=10'] = dict(base, ndir=10)
    variants['sigma=2meV'] = dict(base, sigma=0.002, n=60)
    variants['NK=35'] = dict(base, n=35)
    specs = [dict(v, tag=k) for k, v in variants.items()]

    # reference-model jobs (dense masses), run in the same pool
    A = 1973.27
    v3 = [P0['A_par'] / HB] * 2 + [P0['A_z'] / HB]
    refs = {
        'ZrTe5': ('dirac', ([1.3e-3, 6.5e-4, 1.6e-3], 0.0235, [187.5, 9.8, 90.9], 4, 0.14e3, 6.1, 26), 64),
        'ideal Dirac': ('dirac', ([4e-4, 4e-4, 4e-4], 0.005, [40, 40, 40], 2, 200., 3.33, 26), 64),
        'layered (old)': ('layered', (3.1e-4, 0.025, [25, 25, 25], 9.0 * C.Angstrom, 2, 0.3, 5.8), 64),
        's7 DFT best': ('dirac', ([0.90 / A, 0.90 / A, 1.03 / A], 0.045, KAP['0.3'], 2, 0.1 * A, RHO, 26), 64),
    }
    rjobs = [(n, kd, par, med, DENSE, nq) for n, (kd, par, nq) in refs.items() for med in ('light', 'heavy')]
    rjobs += [(n + '@7', kd, par, med, MASSES, nq) for n, (kd, par, nq) in refs.items() for med in ('light', 'heavy')]
    lam_c = WC0 / (2 * min(v3))                                   # Lambda [eV] with E_c = 2 Lambda v_min = w_c
    djobs = [('Dirac same (s8)', v3, P0['M'], KAP['0.3'], 0.1 * HB, med, DENSE, WC0) for med in ('light', 'heavy')]
    djobs += [('Dirac same (s8)@7', v3, P0['M'], KAP['0.3'], 0.1 * HB, med, MASSES, WC0) for med in ('light', 'heavy')]
    djobs += [('Dirac Ec=wc@7', v3, P0['M'], KAP['0.3'], lam_c, med, MASSES, WC0) for med in ('light', 'heavy')]

    with Pool(NPROC) as pool:
        a1 = pool.map_async(im_job, specs)
        a2 = pool.map_async(ref_job, rjobs)
        a3 = pool.map_async(s8_dirac_job, djobs)
        paths = dict(zip(variants, a1.get()))
        print(f'tables done {time.time() - t0:.0f}s', flush=True)
        refres = {}
        for n, med, out in a2.get() + a3.get():
            refres.setdefault(n, {})[med] = out
    print(f'references done {time.time() - t0:.0f}s', flush=True)

    res = dict(meta=dict(params=P0, kappa=KAP, qmags=QM.tolist(), rho=RHO, masses=MASSES.tolist(), dense=DENSE.tolist(),
                         lam_c_invA=lam_c / HB, note='reach in cm^2 (1 kg yr, 3 events, background free); kappa dimensionless'))
    sc = {}

    def run(tag, path, p, k3=KAP['0.3'], wc=WC0, extra=None, eth=None, dense=False):
        gd, gi, kr = gaps(p)
        w, tab = elf_from_im(path, k3, wc, extra)
        fn = K.elf_interpolator(QM, w, tab)
        e = gd if eth is None else eth
        r = reach(fn, e, DENSE if dense else MASSES, wc)
        wa, wabs = abs_from_im(path, k3, wc, extra)
        kab = R.reach_kappa(R.absorption_rate_per_kappa2(wabs, RHO))
        d = dict(gap_dir=gd, gap_ind=gi, k_ring=kr, E_th=e, kappa3=list(map(float, k3)), wc=wc, light=r['light'], heavy=r['heavy'],
                 kappa_abs_at_1p5gap=float(np.interp(1.5 * gd, wa, kab)), p=p)
        sc[tag] = d
        print(f"{tag:22s} gap {1e3 * gd:5.1f}/{1e3 * gi:5.1f} meV  light", ' '.join('%.2e' % x for x in r['light'][2:6]),
              '| heavy@1MeV %.2e' % r['heavy'][5], '| kabs %.2e' % d['kappa_abs_at_1p5gap'], flush=True)
        return fn, w, tab, wa, kab

    fn0, w0, tab0, wa0, kab0 = run('base', paths['base'], P0)
    for tag in variants:
        if tag != 'base':
            run(tag, paths[tag], variants[tag]['p'])
    for s in (0.5, 0.75, 0.8, 0.9, 1.1, 1.2, 1.25, 1.5, 2.0):
        run(f'kappa x{s}', paths['base'], P0, k3=[s * x for x in KAP['0.3']])
    for wc in ('0.2', '0.4'):
        run(f'wc={wc}', paths['base'], P0, k3=KAP[wc], wc=float(wc))
    gd0, gi0, _ = gaps(P0)
    run('E_th=indirect', paths['base'], P0, eth=gi0)

    # consistency with kp_response.elf_table (library) on a subset of q
    k, dV = K.kgrid_ball(0.2, 50); idx = [0, 9, 18]
    lib = K.elf_table(K.BHZ3D(**P0), KAP['0.3'], QM[idx], w0, ndir=6, kcut=0.2, n=50, sigma=0.003)
    lib_dev = float(np.max(np.abs(lib - tab0[idx])) / np.max(np.abs(tab0[idx])))

    # dense baseline + spectra
    base_dense = reach(fn0, gd0, DENSE, WC0)
    spectra = {}
    for m, med in [(3e4, 'light'), (1e5, 'light'), (1e6, 'light'), (1e6, 'heavy')]:
        wg, dr, tot_mine, tot_lib = dR_dlnw(fn0, gd0, m, med, WC0)
        spectra[f'{med}|{m:.0f}'] = dict(w=wg.tolist(), dR_dlnw=dr.tolist(), total=tot_mine, total_lib=tot_lib)
    # threshold behaviour
    mth = 2 * gd0 / VMAX ** 2
    thr = {f: float(R.scatter_rate_per_sigma(fn0, f * mth, RHO, 'light', E_th=gd0,
                                             q_grid=np.geomspace(gd0 / VMAX * 0.5, 2 * f * mth * VMAX, 200),
                                             w_grid=np.geomspace(gd0 * 1.0001, min(WC0, 0.5 * f * mth * VMAX ** 2) if f > 1 else WC0, 200))) for f in (0.9, 0.99, 1.01, 1.05, 1.2, 1.5)}

    # B=D=0 limit: Im eps vs analytic Dirac at small q along x and z
    zb = np.load(paths['B=D=0']); thb = zb['th']
    D._xg, D._wg = np.polynomial.legendre.leggauss(400); D._xg = 0.5 * (D._xg + 1); D._wg = 0.5 * D._wg
    imcmp = {}
    for iq in (4, 10, 14):
        for jd in (0, len(thb) - 1):
            qv = QM[iq] * np.array([np.sin(thb[jd]), 0, np.cos(thb[jd])]) * HB
            an = np.imag(D.dirac_eps_aniso(qv[None, :] * np.ones((len(W), 1)), W, v3, P0['M'], [0, 0, 0], 2, lam_c))
            imcmp[f'q={QM[iq]:.4f},th={thb[jd]:.3f}'] = dict(kp=zb['im'][iq, jd].tolist(), dirac=an.tolist())

    # free carriers (Mermin), holes, m* = 0.2 m_e, gamma = 10 meV, background kappa as the polarisable medium
    mst, gam = 0.2 * C.m_e, 0.010
    free = {}
    for ncm in (1e16, 1e17, 1e18, 1e19, 1e20, 1e21):
        n_eV = ncm * C.hbarc_eVcm ** 3
        ex = lambda q, w, n_eV=n_eV: D.mermin(q, w, n_eV, gam, mst) - 1
        w, tab = elf_from_im(paths['base'], KAP['0.3'], WC0, ex)
        fn = K.elf_interpolator(QM, w, tab)
        r = reach(fn, gd0, MASSES, WC0)
        wa, wabs = abs_from_im(paths['base'], KAP['0.3'], WC0, ex)
        kab = R.reach_kappa(R.absorption_rate_per_kappa2(wabs, RHO))
        kF = (3 * np.pi ** 2 * n_eV) ** (1 / 3)
        free[f'{ncm:.0e}'] = dict(n_cm3=ncm, wp_bare=float(D.plasma_frequency(n_eV, mst)),
                                  wp_screened=float(D.plasma_frequency(n_eV, mst, np.mean(KAP['0.3']))),
                                  EF=float(kF ** 2 / (2 * mst)), kF_invA=float(kF / HB), light=r['light'], heavy=r['heavy'],
                                  kappa_abs=kab.tolist(), elf_q=[tab[i].tolist() for i in (4, 10, 14)])
        print(f"free n={ncm:.0e}: wp,scr {free[f'{ncm:.0e}']['wp_screened']:.3f} eV  light", ' '.join('%.2e' % x for x in r['light'][2:6]), flush=True)

    res.update(scans=sc, base_dense=base_dense, refs=refres, spectra=spectra, threshold=dict(m_th=mth, rate=thr),
               lib_elf_table_maxdev=lib_dev, imcmp=imcmp, w=W.tolist(), elf_base=tab0.tolist(), w_elf=w0.tolist(),
               abs_base=dict(w=wa0.tolist(), kappa=kab0.tolist()), free=free, free_meta=dict(mstar=0.2, gamma_eV=gam),
               free_qidx=[4, 10, 14], absm_ref=ABSM_REF.tolist())
    # absorption of reference models
    D._xg, D._wg = np.polynomial.legendre.leggauss(64); D._xg = 0.5 * (D._xg + 1); D._wg = 0.5 * D._wg
    ab = {}
    for n, (kd, par, nq) in refs.items():
        if kd == 'dirac':
            v3r, gap, k3, g, Lam, rho, _ = par; Wa = D.dirac_absorption_elf(ABSM_REF, v3r, gap / 2, k3, g, Lam)
        else:
            v, gap, k3, d, g, Ec, rho = par; Wa = D.layered_absorption_elf(ABSM_REF, v, gap / 2, k3, d, g, Ec)
        ab[n] = [float(x) for x in R.reach_kappa(R.absorption_rate_per_kappa2(Wa, rho))]
    D._xg, D._wg = np.polynomial.legendre.leggauss(200); D._xg = 0.5 * (D._xg + 1); D._wg = 0.5 * D._wg
    ab['Dirac same (s8)'] = [float(x) for x in R.reach_kappa(R.absorption_rate_per_kappa2(
        D.dirac_absorption_elf(ABSM_REF, v3, P0['M'], KAP['0.3'], 2, 0.1 * HB), RHO))]
    res['abs_refs'] = ab
    json.dump(res, open(os.path.join(OUT, 'srsn2as2_T5_scans.json'), 'w'))
    print(f'done {time.time() - t0:.0f}s; lib ELF dev {lib_dev:.2e}', flush=True)


def extra_dirac_kk():
    """Add to the JSON a 'KK-consistent' massive Dirac reference: analytic Im eps_D (Eq. T5imdirac) on the same (q, theta, w)
    grid, Re part by the same KK on [0, w_c] + kappa_bg(w_c), same rates. This is the exact B = D = 0 limit of the k.p
    pipeline (the analytic Re eps_D with a log cutoff E_c contains extra virtual transitions above w_c)."""
    path = os.path.join(OUT, 'srsn2as2_T5_scans.json'); res = json.load(open(path))
    D._xg, D._wg = np.polynomial.legendre.leggauss(400); D._xg = 0.5 * (D._xg + 1); D._wg = 0.5 * D._wg
    v3 = [P0['A_par'] / HB] * 2 + [P0['A_z'] / HB]; lam_c = WC0 / (2 * min(v3)); k3 = np.asarray(KAP['0.3'])
    sel = W <= WC0 + 1e-9; w = W[sel]; nd = 6; th = (np.arange(nd) + 0.5) / nd * np.pi / 2; wt = np.sin(th) / np.sin(th).sum()
    tab = np.zeros((len(QM), sel.sum())); recmp = {}
    for i, qm in enumerate(QM):
        for j, t in enumerate(th):
            qh = np.array([np.sin(t), 0, np.cos(t)]); qv = qm * qh * HB
            an = D.dirac_eps_aniso(qv[None, :] * np.ones((len(w), 1)), w, v3, P0['M'], [0, 0, 0], 2, lam_c)
            re_kk = K.kk_real(w, an.imag)
            tab[i] += wt[j] * np.imag(-1 / (k3 @ qh ** 2 + re_kk + 1j * an.imag))
            if i in (4, 10) and j == 0:
                recmp[f'{qm:.4f}'] = dict(w=w[::10].tolist(), re_kk=re_kk[::10].tolist(), re_analytic=an.real[::10].tolist())
    fn = K.elf_interpolator(QM, w, tab)
    r = reach(fn, 2 * P0['M'], MASSES, WC0)
    # optical: same construction
    out = 0
    for ax, wgt in ((0, 2 / 3), (2, 1 / 3)):
        im = np.imag(D.dirac_absorption_elf.__globals__['_dirac_I'](w ** 2, P0['M'], WC0)) * 2 * C.alpha / (np.pi * np.prod(v3)) * v3[ax] ** 2
        out = out + wgt * np.imag(-1 / (k3[ax] + K.kk_real(w, im) + 1j * im))
    kab = R.reach_kappa(R.absorption_rate_per_kappa2(out, RHO))
    res['dirac_kk'] = dict(light=r['light'], heavy=r['heavy'], kappa_abs_at_1p5gap=float(np.interp(1.5 * 2 * P0['M'], w, kab)), recmp=recmp)
    json.dump(res, open(path, 'w'))
    print('Dirac KK-consistent light', ' '.join('%.3e' % x for x in r['light']), '| heavy', ' '.join('%.3e' % x for x in r['heavy']),
          '| kabs %.3e' % res['dirac_kk']['kappa_abs_at_1p5gap'], flush=True)


if __name__ == '__main__':
    if '--extra' in sys.argv:
        extra_dirac_kk()
    else:
        main()
        extra_dirac_kk()
