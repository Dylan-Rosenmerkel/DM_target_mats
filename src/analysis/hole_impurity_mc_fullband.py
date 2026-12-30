"""Minority-hole diffusion coefficient in phosphorus-doped silicon from the full-band hole Monte Carlo (2026-12-04).

Purpose: DFT-based cross-check of the empirical minority-hole mobility models used in the back-side charge-collection (PCC)
model (diffusion_pcc/pcc_physics/backside_collection.py). Same machinery as hole_field_mc_fullband.py (Wannier valence bands from
the EPW run, band- and energy-resolved EPW phonon rates, detailed balance), plus elastic scattering on ionized donors:

  impurity  Brooks-Herring momentum-relaxation rate (Lundstrom, Fundamentals of Carrier Transport, Eq. 2.89)
                1/tau_m(E) = N_I e^4 / (16 sqrt(2) pi eps^2 sqrt(m_d)) E^-3/2 [ln(1 + g) - g / (1 + g)],  g = 8 m_d E / (hbar q_s)^2
            used as an ISOTROPIC elastic process (final state uniform over all bands at the same energy, weighted by the true
            density of states): the standard way to give the right relaxation-time mobility with a forward-peaked process.
            m_d = 0.55 m_e (hole density-of-states mass near the band edge); rate capped below E_CAP = 2 meV (E^-3/2 divergence;
            states below 2 meV hold ~2% of the Boltzmann weight at 135 K).
  screening electrons (majority, n = N_D, full ionization), Fermi-Dirac: q_s^2 = e^2 (dn/dmu) / eps, Nc = 2.86e19 (T/300)^1.5
  not included  electron-hole (majority-minority) scattering, which lowers the minority mobility at N > ~1e18 (Klaassen 1992):
            the MC is an upper bound there; impurity clustering / band tails at the Mott transition.
  output    D(F=0) and mu = e D / kT per (N_D, T)  -> data/benchmarks/hole_impurity_mc_fullband<TAG>.json
    python src/analysis/hole_impurity_mc_fullband.py EPW_DIR [--jobs 8]      env: NDOP (comma list, cm^-3), RATE_SCALE, TAG, NHOLES
"""
import argparse, json, os, sys, time
from multiprocessing import Pool
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hole_field_mc_fullband as FB                              # noqa: E402

QE, KB, HBAR, ME = FB.QE, FB.KB, FB.HBAR, FB.ME
EPS = 11.7 * 8.8541878128e-12
M_D = 0.55 * ME
E_CAP = 2e-3 * QE
NDOP = [float(x) for x in os.environ.get('NDOP', '0,1e15,1e16,1e17,1e18,3e18,1e19,3e19,1e20,3e20').split(',')]
TAG = os.environ.get('TAG', '')
G = FB.G


def fd(j, eta):
    """normalised Fermi-Dirac integral F_j(eta) = 1/Gamma(j+1) int x^j / (1 + exp(x - eta))"""
    from scipy.special import gamma
    f = lambda x: x ** j / (1 + np.exp(np.clip(x - eta, -700, 700)))
    return quad(f, 0, max(eta, 0) + 60, limit=200)[0] / gamma(j + 1)


def screening_q2(n_cm3, T):
    """Thomas-Fermi / Debye q_s^2 [1/m^2] of the electron gas n (cm^-3) at T, Fermi-Dirac"""
    if n_cm3 <= 0:
        return 0.0
    Nc = 2.86e19 * (T / 300.0) ** 1.5
    eta = brentq(lambda e: fd(0.5, e) - n_cm3 / Nc, -60, 200)
    dndmu = Nc * 1e6 * fd(-0.5, eta) / (KB * T)                  # 1/(J m^3)
    return QE ** 2 * dndmu / EPS


def bh_rate(e, N_cm3, T):
    """Brooks-Herring momentum relaxation rate [1/s] at hole energy e [J] (array)"""
    if N_cm3 <= 0:
        return np.zeros_like(e)
    NI = N_cm3 * 1e6; q2 = screening_q2(N_cm3, T)
    ee = np.maximum(e, E_CAP)
    g = 8 * M_D * ee / (HBAR ** 2 * q2)
    return NI * QE ** 4 / (16 * np.sqrt(2) * np.pi * EPS ** 2 * np.sqrt(M_D)) * ee ** -1.5 * (np.log1p(g) - g / (1 + g))


def mc0(args):
    """F = 0 Monte Carlo with phonons + ionized impurities; returns D_perp"""
    N, T, seed = args
    B, M = G['B'], G[T]
    NB, DE, NBAND = FB.NB, FB.DE, FB.NBAND
    ec = (np.arange(NB) + 0.5) * DE
    gimp = bh_rate(ec, N, T) * (M['Ctot'] > 0)
    gtot = M['gtot'] + gimp[None, :]
    Gmax = 1.05 * gtot[:, :int(0.25 * QE / DE)].max()
    TEND = float(np.clip(3.0e4 / Gmax, 0.1e-9, FB.TEND))         # ~3e4 flights: D converges after >> 1e3 collisions
    rng = np.random.default_rng(seed); n = FB.NHOLES
    p = (M['cnt'] * np.exp(-ec / (KB * T))[None, :]).ravel(); p /= p.sum()
    sel = rng.choice(p.size, n, p=p); band, ibin = sel // NB, sel % NB
    k = FB.pick_state(rng, M, B, band, ibin)
    r = np.zeros((n, 3)); t = 0.0; samples = []; dt_rec = TEND / 400; t_next = 0.2 * TEND; nev = 0; nimp = 0
    wts_ac = [M['a'][j] * M['cnt'][j] for j in range(NBAND)]; wts_dos = [M['cnt'][j] for j in range(NBAND)]
    while t < TEND:
        dt = rng.exponential(1 / Gmax)
        r += FB.interp(B, B['vel'], band, k) * dt
        t += dt
        e = FB.interp(B, B['eps'], band, k)
        ib = np.clip((e / DE).astype(int), 0, NB - 1)
        u = rng.uniform(0, Gmax, n)
        real = u < gtot[band, ib]
        if real.any():
            idx = np.nonzero(real)[0]; bj, bi, uu = band[idx], ib[idx], u[idx]
            gac = M['g_ac'][bj, bi]; gab = M['g_ab'][bi]; gem = M['g_em'][bi]
            ac = uu < gac; ab = (~ac) & (uu < gac + gab); em = (~ac) & (~ab) & (uu < gac + gab + gem); im = ~(ac | ab | em)
            nev += idx.size; nimp += int(im.sum())
            newbin = bi.copy()
            if ac.any():
                rr = rng.uniform(0, 1, ac.sum())
                newbin[ac] = (rr[:, None] > M['P_ac'][bi[ac]]).sum(1).clip(0, NB - 1)
            newbin[ab] = np.clip(bi[ab] + M['sh'], 0, NB - 1); newbin[em] = np.clip(bi[em] - M['sh'], 0, NB - 1)
            nb = np.where(ac, FB.final_band(rng, wts_ac, newbin), FB.final_band(rng, wts_dos, newbin))   # impurity: elastic, DOS
            ok = M['cnt'][nb, newbin] > 0
            if (~ok).any():
                nb[~ok] = FB.final_band(rng, wts_dos, newbin[~ok]); ok = M['cnt'][nb, newbin] > 0
            band[idx[ok]] = nb[ok]; k[idx[ok]] = FB.pick_state(rng, M, B, nb[ok], newbin[ok])
        if t >= t_next:
            samples.append((t, np.var(r[:, 0]) + np.var(r[:, 1]))); t_next += dt_rec
    ts = np.array([s[0] for s in samples]); xy2 = np.array([s[1] for s in samples])
    D = np.polyfit(ts, xy2, 1)[0] / 4
    # statistical error: split the holes into 8 groups is not possible after the fact -> use the 1/sqrt(n) estimate of var
    return N, T, D, float(Gmax), TEND, nev, nimp


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('epw_dir'); ap.add_argument('--jobs', type=int, default=8)
    a = ap.parse_args(); t0 = time.time()
    B = FB.build_bands(FB.read_hr(os.path.join(a.epw_dir, 'si_hr.dat'))); G['B'] = B
    lw = os.path.join(a.epw_dir, 'run_epw_hlw_gamma')
    out = dict(method='full-band hole MC (Wannier bands, EPW phonon rates) + Brooks-Herring ionized-impurity scattering (isotropic, '
                      'momentum-relaxation rate), F = 0 diffusion', epw_dir=a.epw_dir, rate_scale=FB.RATE_SCALE, m_d=0.55,
               e_cap_meV=2.0, nholes=FB.NHOLES, temps={})
    for T in (135, 185):
        G[T] = FB.build_model(B, T, lw)
        out['temps'][str(T)] = dict(points={})
        ec = (np.arange(FB.NB) + 0.5) * FB.DE
        for N in NDOP:
            if N > 0:
                print(f'T {T} N {N:.0e}: BH rate at kT {bh_rate(np.array([KB * T]), N, T)[0]:.2e}/s, phonon max {G[T]["gtot"].max():.2e}/s, '
                      f'screening length {1e9 / np.sqrt(screening_q2(N, T)):.2f} nm', flush=True)
    tasks = [(N, T, 2000 + i * 7 + (T == 185)) for i, N in enumerate(NDOP) for T in (135, 185)]
    with Pool(a.jobs) as p:
        for N, T, D, Gmax, TEND, nev, nimp in p.imap_unordered(mc0, tasks):
            mu = QE * D / (KB * T)
            out['temps'][str(T)]['points'][f'{N:.3e}'] = dict(N_cm3=N, D_cm2_s=D * 1e4, mu_cm2_Vs=mu * 1e4, Gmax=Gmax, t_end_ns=TEND * 1e9,
                                                             events=nev, impurity_events=nimp)
            print(f'  T {T} N {N:8.1e}: D {D * 1e4:7.2f} cm^2/s  mu {mu * 1e4:7.0f} cm^2/Vs  (Gmax {Gmax:.1e}/s, t {TEND * 1e9:.2f} ns, '
                  f'impurity fraction {nimp / max(nev, 1):.2f})  [{time.time() - t0:.0f} s]', flush=True)
    fn = os.path.join(FB.R, 'data', 'benchmarks', f'hole_impurity_mc_fullband{TAG}.json')
    json.dump(out, open(fn, 'w'), indent=1)
    print('wrote', fn, f'({(time.time() - t0) / 60:.1f} min)')


if __name__ == '__main__':
    main()
