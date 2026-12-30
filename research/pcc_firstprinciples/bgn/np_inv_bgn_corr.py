"""Dec 18 (opt-in investigation, question 4): band-gap narrowing with CORRELATED donor positions.

bgn_rpa.py (and bgn_nonpar.py) place the ionized donors at random (Poisson): the impurity terms mu_ei (electron-donor, d F_ei/dn)
and dmu_h_ion (hole-donor) are N_I x integrals over the screened donor potential with the structure factor S(q) = 1. The donors
of the back contact are not placed at random: they were mobile during the phosphorus anneal and froze in at some temperature T_f
with the Coulomb correlations of the hot, electron-screened donor plasma. In Debye-Hueckel linear response (one-component plasma
of donor ions screened by the carriers at T_f)
    S(q) = 1 / (1 + k_i^2 / (q^2 + k_c^2)),   k_i^2 = 4 pi (e^2/eps) N / kT_f,   k_c^2 = 4 pi (e^2/eps) (dn/dmu + p/kT_f) at T_f,
electrons at T_f with Fermi-Dirac (parabolic N_c(T) = 2.8e19 (T/300)^1.5), holes from n p = n_i(T_f)^2 (Misiakos-Tsamakis n_i).
S < 1 for q < k_i: the donor potential has less long-wavelength disorder, so both impurity terms shrink (less narrowing). The
coupling at T_f is moderate (Gamma = e^2/(eps a kT_f) = 0.8 at 1e20, 1050 C), so linear response is an estimate (stated).
T_f brackets (physical, not fitted): 1050 C (the default equivalent anneal of tail/default_profile.py: weakest correlation) and
800 C (where P stops moving over a donor spacing during a cool-down; stronger correlation). eps(T_f) = 11.7 (the rise to ~12.5
at 1300 K would weaken S slightly).

Everything else exactly as bgn_rpa.bgn_terms / bgn_nonpar.bgn_terms_np with the default model (DFT eps_M(q), Bloch form
factors, hole-donor all-orders ratio R applied to the S-weighted second order). S = 1 reproduces results/bgn_rpa_nonpar.json.
Usage: python np_inv_bgn_corr.py --idx 0,4,8 --out np_inv_bgn_corr_part0.json   (135 K; par and np; T_f in TFS)
       python np_inv_bgn_corr.py --merge   -> results/np_inv_bgn_corr.json"""
import argparse, glob, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
sys.path[:0] = [HERE, os.path.join(ROOT, 'src')]
import bgn_rpa as B  # noqa: E402
import bgn_nonpar as NP  # noqa: E402

RES = os.path.join(HERE, '..', 'results')
TFS = (1323.15, 1073.15)                 # 1050 C, 800 C
NS = np.logspace(16, 20.7, 22)           # = run_bgn.NS


def F12(e):
    a = e ** 4 + 33.6 * e * (1 - 0.68 * np.exp(-0.17 * (e + 1) ** 2)) + 50
    return 1.0 / (np.exp(-e) + 3 * np.sqrt(np.pi) / 4 * a ** (-3 / 8))


def ni_mt(T):
    return 5.29e19 * (T / 300.0) ** 2.54 * np.exp(-6726.0 / T)


def S_of_q(q, N_cm3, Tf):
    """Debye-Hueckel donor-donor structure factor at freeze-in temperature Tf; q in 1/A."""
    kT = B.KB * Tf; Nc = 2.8e19 * (Tf / 300.0) ** 1.5; ni2 = ni_mt(Tf) ** 2
    n = 0.5 * (N_cm3 + np.sqrt(N_cm3 ** 2 + 4 * ni2)); p = ni2 / n
    lo, hi = -40.0, 40.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if Nc * F12(m) < n else (lo, m)
    eta = 0.5 * (lo + hi); de = 1e-3
    dndmu = Nc * (F12(eta + de) - F12(eta - de)) / (2 * de) / kT            # cm^-3 / eV
    kc2 = 4 * np.pi * B.E2 * (dndmu + p / kT) * 1e-24
    ki2 = 4 * np.pi * B.E2 * N_cm3 * 1e-24 / kT
    return 1.0 / (1.0 + ki2 / (q ** 2 + kc2)), dict(eta_f=float(eta), kc=float(np.sqrt(kc2)), ki=float(np.sqrt(ki2)), p_f=float(p))


def terms(n_cm3, T, model, Ss, disp=None, n1=40, dirs=(8, 8), h=0.02, nk=3000):
    """Parts (eV) for each structure factor in Ss (list of arrays on Q_GRID, None = 1)."""
    n = n_cm3 * 1e-24; q = B.Q_GRID
    om, W = B.direction_grid(*dirs); nus, wn = B.matsubara(T, n1); kT = B.KB * T
    egs = {}
    for s_ in (-1, 0, 1):
        if model == 'par':
            eg = B.ElectronGas(n * (1 + s_ * h), T, nus, q, om, nk=nk)
            x = B.exchange_total(eg.val)
        else:
            eg = NP.NPElectronGas(n * (1 + s_ * h), T, nus, q, om, nk=nk, disp=disp)
            x = NP.exchange_total_np(eg.val)
        egs[s_] = (eg, x, B.ring_free_energy(eg, wn, W))
    dn = 2 * h * n
    eg = egs[0][0]
    chih = B.chih_table(T, nus, 'kp', True)
    if B.FORM_FACTORS:
        chih = chih * B.vb_form(q)[:, None]
    inv = np.tensordot(1 / eg.eps, W, axes=([1], [0]))
    inv2 = np.tensordot(1 / eg.eps[:, :, 0] ** 2, W, axes=([1], [0]))
    ring_h = 0.5 * kT * B.radial(q, (eg.v[:, None] * chih * (1 - inv)) @ wn)
    R = B.hole_ion_ratio(n_cm3, T)
    mu_x = (egs[1][1] - egs[-1][1]) / dn; mu_c = (egs[1][2] - egs[-1][2]) / dn
    out = []
    for S in Ss:
        Sq = np.ones_like(q) if S is None else S
        fei = {}
        for s_ in (-1, 1):
            e = egs[s_][0]
            iv = np.tensordot(1 / e.eps[:, :, 0], W, axes=([1], [0]))
            fei[s_] = 0.5 * n * B.radial(q, e.v * (iv - 1) * Sq)
        mu_ei = (fei[1] - fei[-1]) / dn
        ion_h = 0.5 * n * B.radial(q, eg.v ** 2 * chih[:, 0] * inv2 * Sq)
        parts = dict(mu_x=float(mu_x), mu_c=float(mu_c), mu_ei=float(mu_ei), h_ring=float(ring_h), h_ion=float(ion_h * R))
        out.append(dict(parts, dEg=-sum(parts.values()), eta=float(eg.eta)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--idx', default=None); ap.add_argument('--out', default='np_inv_bgn_corr_part.json')
    ap.add_argument('--merge', action='store_true'); ap.add_argument('--T', type=float, default=135.0)
    a = ap.parse_args()
    if a.merge:
        rows = []
        for f in sorted(glob.glob(os.path.join(RES, 'np_inv_bgn_corr_part*.json'))):
            rows += json.load(open(f))['rows']
        rows.sort(key=lambda r: r['N'])
        json.dump(dict(doc=__doc__, T=a.T, TFS=TFS, rows=rows), open(os.path.join(RES, 'np_inv_bgn_corr.json'), 'w'), indent=1)
        for r in rows:
            print(f"N {r['N']:.2e}  par dEg {1e3 * r['par']['S1']['dEg']:.2f} -> " + ' '.join(f"{1e3 * r['par'][k]['dEg']:.2f}" for k in r['par'] if k.startswith('Tf'))
                  + f"   np {1e3 * r['np']['S1']['dEg']:.2f} -> " + ' '.join(f"{1e3 * r['np'][k]['dEg']:.2f}" for k in r['np'] if k.startswith('Tf')))
        return
    B.BG_MODEL, B.FORM_FACTORS = 'dft', True                  # run_bgn_nonpar 'dft_ff' = the default model
    disp = NP.Dispersion.from_fit('dft', 'table')
    ref = {round(np.log10(r['N']), 4): r for r in json.load(open(os.path.join(RES, 'bgn_rpa_nonpar.json')))['T'][f'{a.T:.0f}']}
    idx = [int(x) for x in a.idx.split(',')]
    rows = []
    for i in idx:
        N = NS[i]; rr = ref[round(np.log10(N), 4)]; n = rr['n_cm3']
        Ss, info = [None], {}
        for Tf in TFS:
            S, inf = S_of_q(B.Q_GRID, n, Tf); Ss.append(S); info[f'{Tf - 273.15:.0f}C'] = dict(inf, S_at_ks=float(np.interp(rr['par']['ks'], B.Q_GRID, S)))
        t0 = time.time()
        row = dict(N=float(N), n_cm3=float(n), Tf_info=info)
        for model in ('par', 'np'):
            res = terms(n, a.T, model, Ss, disp=disp if model == 'np' else None)
            row[model] = {'S1': res[0], **{f'Tf{Tf - 273.15:.0f}C': r for Tf, r in zip(TFS, res[1:])}}
            row[model]['check_vs_file_meV'] = 1e3 * (res[0]['dEg'] - rr[model]['dEg'])
        rows.append(row)
        print(f"N {N:.2e} n {n:.2e} t {time.time() - t0:.0f}s  par {1e3 * row['par']['S1']['dEg']:.2f} (check {row['par']['check_vs_file_meV']:+.3f}) "
              + ' '.join(f"{k} {1e3 * v['dEg']:.2f}" for k, v in row['par'].items() if k.startswith('Tf'))
              + f"  np {1e3 * row['np']['S1']['dEg']:.2f} (check {row['np']['check_vs_file_meV']:+.3f}) "
              + ' '.join(f"{k} {1e3 * v['dEg']:.2f}" for k, v in row['np'].items() if k.startswith('Tf')), info, flush=True)
        json.dump(dict(rows=rows), open(os.path.join(RES, a.out), 'w'), indent=1)


if __name__ == '__main__':
    main()
