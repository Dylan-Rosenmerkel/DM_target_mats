"""Band-gap narrowing beyond rigid bands: the minority hole in the RANDOM field of many screened donors at once.

Why: our BGN ('rpa', bgn_rpa.py) treats the hole-donor interaction to all orders in the potential but to FIRST order in the
donor density (Beth-Uhlenbeck: one hole meets one donor at a time). A hole's thermal wave packet (HH: lambda ~ 3 nm at 135 K)
is as large as the donor spacing (4.6 nm at 1e19), so it feels several donors together. The holes then gather in the
donor-poor pockets (the valence-band tail), which raises their density at fixed Fermi level = extra narrowing.

Method (exact for non-degenerate holes and Poisson-random donors; no fitting):
  p is the disorder-averaged diagonal density matrix of one hole, a Feynman path average over closed Brownian bridges x(tau)
  of length beta = 1/kT. For ONE fixed path, the donor average is Campbell's theorem for a Poisson field:
      < exp(-sum_i S(R_i)) >_donors = exp(-N int d3R [1 - exp(-S(R))]),   S(R) = int_0^beta V(x(tau) - R) dtau.
  The neutralising electrons remove the mean-field part (N int S d3R), as in bgn_rpa.py, so per path
      W[x] = N int d3R [exp(-S(R)) - 1 + S(R)]     (>= 0)
      p / p_free = < exp(W) >_paths,      dmu_h = -kT ln sum_b x_b < exp(W) >_b     (b = HH, LH, Boltzmann populations x_b)
  First order in N:  dmu_1 = -kT sum_b x_b <W>_b  must equal the Beth-Uhlenbeck result in $DMT_WORK/pcc_fp/bgn_bu_<T>K.json
  (validation: same potential, same masses, independent method). The new physics is the rest:
      delta = kT [ ln sum_b x_b <exp W>_b - sum_b x_b <W>_b ]  >= 0  (Jensen)  -> added to dEg.
  In the classical limit (point path) W does not fluctuate and delta = 0: the multi-donor effect is purely quantum (the hole
  samples many donors at once).
Potential: the same direction-averaged static RPA screened donor potential as bgn_rpa (screened_potential), regularised per
time slice by the Kelbg form (exact to first order for one slice; converged in the number of slices M, checked).
Not included (stated): nonlinear electron screening around a donor; donor-donor correlations (diffused P is random);
the electron-side multi-donor term (electrons are degenerate majority carriers; their term enters via mu_ei, unchanged).
The integral over R for each path is Monte Carlo with a mixture proposal around the path slices (unbiased); its noise
inflates ln<exp W> by ~var_noise/2, which is estimated per path and removed (reported).

    python bgn_multidonor.py [quick]  -> results/bgn_multidonor.json
"""
import json, os, sys, time
import numpy as np
from scipy.special import erfc
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import bgn_rpa as B  # noqa: E402

RES = os.path.join(TOP, 'results')
WORK = os.path.expandvars(os.environ.get('DMT_WORK', os.path.join(os.path.expanduser('~'), 'work')))
DENS = (1e17, 3e17, 1e18, 3e18, 1e19, 3e19, 1e20, 3e20)
TEMPS = (135.0, 185.0, 300.0)


def kelbg_shape(r, lam2):
    """Kelbg factor K(r)/ (1/r) : 1 - exp(-x^2) + sqrt(pi) x erfc(x), x = r/lam; K(r)/r is finite at r = 0."""
    lam = np.sqrt(lam2); x = r / lam
    return 1 - np.exp(-x ** 2) + np.sqrt(np.pi) * x * erfc(x)


class Donor:
    """screened donor potential seen by the hole, eV, tabulated in r (A): V(r) = E2 s(r) / r."""
    def __init__(self, n_cm3, T):
        om, Wd = B.direction_grid()
        eg = B.ElectronGas(n_cm3 * 1e-24, T, np.array([0.0]), B.Q_GRID, om)
        _, Vr = B.screened_potential(eg, Wd)
        self.ks = float(eg.ks)
        self.rmax = 40.0 / self.ks
        self.rg = np.concatenate([np.geomspace(1e-3, 1.0, 200)[:-1], np.linspace(1.0, self.rmax, 6000)])
        self.s = Vr(self.rg) * self.rg / B.E2                      # screening factor, -> 1 at r -> 0
        self.Vr = Vr

    def V_slice(self, r, lam2):
        """per-slice (Kelbg-regularised) potential, eV"""
        rr = np.maximum(r, 1e-6)
        return B.E2 * kelbg_shape(rr, lam2) / rr * np.interp(rr, self.rg, self.s, right=0.0)


def bridges(N, M, D, beta, rng):
    """N closed Brownian bridges (3D) from 0 to 0 over imaginary time beta, M slices; H = -D lap (D = hbar^2/2m, eV A^2)."""
    dt = beta / M
    Wp = np.concatenate([np.zeros((N, 1, 3)), np.cumsum(rng.normal(0, np.sqrt(2 * D * dt), (N, M, 3)), 1)], 1)
    return Wp - (np.arange(M + 1) / M)[None, :, None] * Wp[:, -1:, :]


def W_of_paths(don, n_cm3, T, m, M, Np, K, seed):
    """per-path W estimate and its MC variance. Returns arrays (W, var_noise)."""
    kT = B.KB * T; beta = 1 / kT; D = B.HB2M0 / (2 * m); dt = beta / M
    NI = n_cm3 * 1e-24                                            # 1/A^3
    lam2 = D * dt
    w = np.full(M + 1, dt); w[[0, -1]] = dt / 2
    rng = np.random.default_rng(seed)
    lB = B.E2 / kT
    # proposal: mixture over slices j = 0..M-1 of isotropic exponentials with two scales (core and screening tail)
    a1 = min(0.5 / don.ks, 0.5 * lB); a2 = 1.5 / don.ks
    Wout = np.empty(Np); Vout = np.empty(Np)
    for p in range(Np):
        x = bridges(1, M, D, beta, rng)[0]                        # (M+1, 3)
        j = rng.integers(0, M, K)
        a = np.where(rng.random(K) < 0.5, a1, a2)
        r = rng.gamma(3.0, a)                                     # radial pdf r^2 exp(-r/a) / (2 a^3)
        u = rng.normal(size=(K, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        R = x[j] + r[:, None] * u
        d = np.linalg.norm(R[:, None, :] - x[None, :, :], axis=2)  # (K, M+1)
        S = (don.V_slice(d, lam2) * w[None, :]).sum(1)
        g = 0.5 * (np.exp(-d[:, :M] / a1) / (8 * np.pi * a1 ** 3) + np.exp(-d[:, :M] / a2) / (8 * np.pi * a2 ** 3))
        q = g.mean(1)
        f = np.where(S > 1e-3, np.expm1(-np.minimum(S, 700)) + S, 0.5 * S ** 2 - S ** 3 / 6)
        y = NI * f / q
        Wout[p] = y.mean(); Vout[p] = y.var() / K
    return Wout, Vout


def one(args):
    n_cm3, T, lab, m, M, Np, K, seed = args
    t0 = time.time()
    don = Donor(n_cm3, T)
    W, vn = W_of_paths(don, n_cm3, T, m, M, Np, K, seed)
    return dict(n_cm3=n_cm3, T=T, band=lab, m=m, M=M, Np=Np, K=K, ks=don.ks, W=W.tolist(), var_noise=vn.tolist(),
                sec=time.time() - t0)


def combine(recs, T, bu):
    """dmu_1, delta (eV) with bootstrap errors over paths; noise correction per band."""
    kT = B.KB * T
    st = B.hm.band_stats(T); xs = dict(HH=st['HH']['frac'], LH=st['LH']['frac'])
    xs = {b: v / sum(xs.values()) for b, v in xs.items()}    # split-off left out: renormalise (else ln sum x < 0 biases delta)
    out = []
    for n in sorted({r['n_cm3'] for r in recs}):
        rb = {r['band']: r for r in recs if r['n_cm3'] == n}
        rng = np.random.default_rng(1)

        def est(idx=None):
            m1 = 0.0; lse = 0.0
            for b, r in rb.items():
                W = np.array(r['W']); vn = np.array(r['var_noise'])
                if idx is not None:
                    W, vn = W[idx[b]], vn[idx[b]]
                m1 += xs[b] * W.mean()
                lse += xs[b] * np.mean(np.exp(W - 0.5 * vn))            # E exp(W + eps) = E exp(W) exp(var/2)
            return m1, np.log(lse) - m1
        m1, dl = est()
        boots = [est({b: rng.integers(0, len(r['W']), len(r['W'])) for b, r in rb.items()}) for _ in range(300)]
        bm = np.array(boots)
        noise = sum(xs[b] * 0.5 * np.mean(r['var_noise']) for b, r in rb.items())
        rec = dict(n_cm3=n, dmu1_pimc=-kT * m1, dmu1_err=kT * bm[:, 0].std(), delta=kT * dl, delta_err=kT * bm[:, 1].std(),
                   noise_corr=kT * noise, W_mean={b: float(np.mean(r['W'])) for b, r in rb.items()},
                   W_sd={b: float(np.std(r['W'])) for b, r in rb.items()}, M=rb['HH']['M'])
        if bu is not None:
            bb = [x for x in bu if abs(x['n_cm3'] / n - 1) < 1e-6]
            if bb:
                rec['dmu1_bu'] = sum(xs[b] * bb[0][b]['bu'] for b in ('HH', 'LH'))
                rec['dmu1_bu_band'] = {b: bb[0][b]['bu'] for b in ('HH', 'LH')}
            rec['dmu1_pimc_band'] = {b: -kT * float(np.mean(r['W'])) for b, r in rb.items()}
        out.append(rec)
    return out


def load_bu(T):
    p = os.path.join(WORK, 'pcc_fp', f'bgn_bu_{T:.0f}K.json')
    return json.load(open(p)) if os.path.exists(p) else None


def main():
    quick = 'quick' in sys.argv
    nproc = int(os.environ.get('NPROC', '8'))
    Np = int(os.environ.get('NPATH', '400' if quick else '3000'))
    K = int(os.environ.get('KR', '600' if quick else '1500'))
    Ms = [int(x) for x in os.environ.get('MSLICE', '32').split(',')]
    temps = (135.0,) if quick else TEMPS
    dens = (1e18, 1e19, 1e20) if quick else DENS
    if os.environ.get('TEMPS'):
        temps = tuple(float(x) for x in os.environ['TEMPS'].split(','))
    if os.environ.get('DENS'):
        dens = tuple(float(x) for x in os.environ['DENS'].split(','))
    tasks = []
    for T in temps:
        for (m, lab) in B.hole_bands(T):
            for n in dens:
                for M in Ms:
                    tasks.append((n, T, lab, m, M, Np, K, int(1e3 * np.log10(n)) + int(T) * 7 + M + (lab == 'LH')))
    with Pool(nproc) as P:
        recs = P.map(one, tasks, chunksize=1)
    res = dict(method=__doc__.split('\n')[0], Np=Np, K=K, M=Ms, T={})
    for T in temps:
        res['T'][f'{T:.0f}'] = {}
        for M in Ms:
            sub = [r for r in recs if r['T'] == T and r['M'] == M]
            res['T'][f'{T:.0f}'][str(M)] = combine(sub, T, load_bu(T))
    fn = os.path.join(RES, 'bgn_multidonor_quick.json' if quick else os.environ.get('OUT', 'bgn_multidonor.json'))
    json.dump(res, open(fn, 'w'), indent=1)
    for T, d in res['T'].items():
        for M, rr in d.items():
            for r in rr:
                print(f"T {T} M {M} n {r['n_cm3']:.0e}: dmu1 PIMC {1e3 * r['dmu1_pimc']:7.2f}+-{1e3 * r['dmu1_err']:.2f} meV"
                      f"  BU {1e3 * r.get('dmu1_bu', np.nan):7.2f}   delta {1e3 * r['delta']:6.2f}+-{1e3 * r['delta_err']:.2f} meV"
                      f"  (noise corr {1e3 * r['noise_corr']:.2f})  W HH {r['W_mean']['HH']:.3f} sd {r['W_sd']['HH']:.3f}")
    print('->', fn)


if __name__ == '__main__':
    main()
