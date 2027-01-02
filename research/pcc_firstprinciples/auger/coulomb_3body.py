"""Three-body Coulomb enhancement of eeh Auger: one hole + two electrons, all correlated (path-integral Monte Carlo).

Why: the eeh Auger matrix element needs the recombining electron, the hole AND the second electron within ~1/q ~ 3 A of each other
(q = momentum given to the Auger electron), far inside the screened Coulomb range (a* = 41 A). The rate is therefore enhanced by the
three-body coalescence density  g3 = rho(e1 = e2 = h) / rho_free.  Earlier estimates used pair factors only:
    g_eh            (e-h attraction for the recombining pair; second electron uncorrelated)
    g_eh * g_ee     (plus e-e repulsion)
    g_eh^2 * g_ee   (Jastrow / Kirkwood product of all three pairs)
Here g3 is computed directly: the diagonal thermal density matrix at coalescence = average over free Brownian bridges (each particle
leaves the common point and returns after imaginary time beta = Ry*/kT) of exp(-action), action = integral of all pair potentials.
Pair potentials: screened Coulomb V = -/+ 2 s(r)/r Ry* (s(r) Lindhard, coulomb_lindhard.py), regularised per slice by the Kelbg
form (exact to first order in the coupling for one slice; converges as the number of slices M grows). Hole-hole repulsion does
not enter: there is one hole (minority carriers p << n; ehh Auger ~ n p^2 is negligible).
Electrons are degenerate (FD) but a path integral needs one temperature: we compute the RATIO R3 = g3 / g_eh(PIMC) at an effective
temperature, and check that R3 hardly depends on it; the final enhancement is g_eh(FD, exact, coulomb_lindhard.py) * R3.
Electrons are treated as distinguishable (opposite spin or different valley: 11 of 12 pairs); same-flavour exchange is already in
the bare |M_d - M_x|^2.
Checks: (1) two-body PIMC vs the exact Boltzmann-averaged Sommerfeld factor from the same s(r); (2) convergence in M and in paths.
-> results/coulomb_3body.json
"""
import json, os, sys, time
import numpy as np
from scipy.special import erfc
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import coulomb_enh as CE
import coulomb_lindhard as CL

D_E, D_H = CE.MU / CE.ME, CE.MU / CE.MH          # H = -sum D_i lap_i + V  (Ry*, a*)


def kelbg(r, lam2, Z):
    """Kelbg potential Z/r [1 - exp(-r^2/lam^2) + sqrt(pi) r/lam erfc(r/lam)]; finite at r = 0 (Z sqrt(pi)/lam)."""
    lam = np.sqrt(lam2); x = r / lam
    with np.errstate(divide='ignore', invalid='ignore'):
        v = Z / np.maximum(r, 1e-12) * (1 - np.exp(-x ** 2) + np.sqrt(np.pi) * x * erfc(x))
    return np.where(r < 1e-9 * lam, Z * np.sqrt(np.pi) / lam, v)


def bridges(N, M, D, beta, rng):
    """N Brownian bridges in 3D from 0 back to 0 over [0, beta], M slices, diffusion constant D -> (N, M+1, 3)."""
    dt = beta / M
    W = np.concatenate([np.zeros((N, 1, 3)), np.cumsum(rng.normal(0, np.sqrt(2 * D * dt), (N, M, 3)), 1)], 1)
    return W - (np.arange(M + 1) / M)[None, :, None] * W[:, -1:, :]


class Pot:
    def __init__(self, n, T, tf=False):
        self.rg = np.linspace(0, 80, 8001); self.sg = CL.s_of_r(n, T, self.rg, tf)

    def V(self, r, lam2, Z):
        return kelbg(r, lam2, Z) * np.interp(r, self.rg, self.sg)


def g_pimc(pot, beta, M, N, three=True, seed=0, batch=4000):
    """coalescence enhancement by PIMC; three=False: e-h only. Returns (mean, standard error)."""
    rng = np.random.default_rng(seed); dt = beta / M; w = np.full(M + 1, dt); w[[0, -1]] = dt / 2
    out = []
    for b0 in range(0, N, batch):
        nb = min(batch, N - b0)
        h = bridges(nb, M, D_H, beta, rng); e1 = bridges(nb, M, D_E, beta, rng)
        S = (pot.V(np.linalg.norm(e1 - h, axis=2), (D_E + D_H) * dt, -2.0) * w).sum(1)
        if three:
            e2 = bridges(nb, M, D_E, beta, rng)
            S += (pot.V(np.linalg.norm(e2 - h, axis=2), (D_E + D_H) * dt, -2.0) * w).sum(1)
            S += (pot.V(np.linalg.norm(e2 - e1, axis=2), 2 * D_E * dt, +2.0) * w).sum(1)
        out.append(np.exp(-S))
    x = np.concatenate(out)
    return float(x.mean()), float(x.std() / np.sqrt(len(x)))


def g_pair_boltz(pot, T, kind='eh'):
    """exact: Boltzmann average at T of the energy-resolved Sommerfeld factor with the same s(r) (relative coordinate)."""
    kT = CE.KB * T / CE.RY
    mr, sgn = (1.0, 1.0) if kind == 'eh' else ((CE.ME / 2) / CE.MU, -1.0)
    E = np.geomspace(1e-3 * kT, 15 * kT, 40); wE = np.sqrt(E) * np.exp(-E / kT)
    g = np.array([CL.g_E_tab(x, pot.rg, pot.sg, mr, sgn) for x in E])
    return float(np.trapezoid(g * wE, E) / np.trapezoid(wE, E))


def T_eff(n, T):
    """temperature whose Boltzmann mean kinetic energy equals the FD electrons' (2/3 <E>/k)."""
    eta = CE.eta_of(n, T); E = np.linspace(1e-6, max(eta, 0) + 40, 4000)
    f = np.sqrt(E) / (1 + np.exp(E - eta))
    return float(T * (2 / 3) * np.trapezoid(E * f, E) / np.trapezoid(f, E))


if __name__ == '__main__':
    quick = os.environ.get('QUICK') == '1'
    res = dict(model=__doc__.split('->')[0].strip(), checks={}, rows=[])
    # check 1+2: two-body PIMC vs exact, and convergence, at 135 K / 1e19
    pot = Pot(1e19, 135.0); beta = CE.RY / (CE.KB * 135.0)
    ex = g_pair_boltz(pot, 135.0); res['checks']['eh_exact_boltz_135_1e19'] = ex
    ee = g_pair_boltz(pot, 135.0, 'ee'); res['checks']['ee_exact_boltz_135_1e19'] = ee
    print(f'exact Boltzmann g_eh (135 K, 1e19, Lindhard s): {ex:.3f}   g_ee {ee:.3f}   pair-model R3: x g_ee {ee:.3f}, Jastrow {ex * ee:.3f}', flush=True)
    for M in ((32, 128) if quick else (64, 128, 256, 512)):
        t0 = time.time(); g2 = g_pimc(pot, beta, M, 20000 if quick else 100000, three=False, seed=M)
        g3 = g_pimc(pot, beta, M, 20000 if quick else 100000, three=True, seed=M + 1)
        res['checks'][f'M{M}'] = dict(g_eh=g2, g3=g3)
        print(f'M={M:4d}: PIMC g_eh {g2[0]:.3f}+-{g2[1]:.3f}   g3 {g3[0]:.3f}+-{g3[1]:.3f}   R3 {g3[0] / g2[0]:.3f}  ({time.time() - t0:.0f} s)', flush=True)
        json.dump(res, open(os.path.join(HERE, '..', 'results', os.environ.get('OUT3', 'coulomb_3body.json')), 'w'), indent=1)
    if quick:
        sys.exit()
    # production: R3 over (T, n), at T_eff and at T (sensitivity), then g = g_eh(FD exact, coulomb_lindhard) * R3
    G = {(r['T'], round(np.log10(r['n']), 3)): r for r in json.load(open(os.path.join(HERE, '..', 'results', 'coulomb_enh_lindhard.json')))['rows']}
    M = int(os.environ.get('M3', 128)); N = int(os.environ.get('N3', 100000))
    for T in (100, 135, 185, 250, 300):
        for n in np.logspace(17, np.log10(3e20), 15)[::int(os.environ.get('NSTEP', 2))]:
            pot = Pot(n, T); row = dict(T=T, n=float(n))
            for lab, Tp in (('Teff', T_eff(n, T)), ('R3_at_T', float(T))):
                b = CE.RY / (CE.KB * Tp)
                g2 = g_pimc(pot, b, M, N, three=False, seed=1); g3 = g_pimc(pot, b, M, N, three=True, seed=2)
                row[lab] = dict(T_used=Tp, g_eh=g2, g3=g3, R3=g3[0] / g2[0],
                                R3_err=g3[0] / g2[0] * np.hypot(g3[1] / g3[0], g2[1] / g2[0]))
            k = min(G, key=lambda kk: abs(kk[0] - T) + abs(kk[1] - np.log10(n)))
            row['g_eh_fd'] = G[k]['g']; row['g_ee_pair'] = G[k]['g_ee']
            row['g3'] = row['g_eh_fd'] * row['Teff']['R3']
            res['rows'].append(row)
            print(f"T={T} n={n:.2e}: R3(Teff {row['Teff']['T_used']:.0f} K) {row['Teff']['R3']:.3f}+-{row['Teff']['R3_err']:.3f}  "
                  f"R3(T) {row['R3_at_T']['R3']:.3f}   g_eh(FD) {row['g_eh_fd']:.2f} -> g3 {row['g3']:.2f}   "
                  f"[pair models: g_eh*g_ee {row['g_eh_fd'] * row['g_ee_pair']:.2f}, Jastrow {row['g_eh_fd'] ** 2 * row['g_ee_pair']:.2f}]", flush=True)
            json.dump(res, open(os.path.join(HERE, '..', 'results', os.environ.get('OUT3', 'coulomb_3body.json')), 'w'), indent=1)
