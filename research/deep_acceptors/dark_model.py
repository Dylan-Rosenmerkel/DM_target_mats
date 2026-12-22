"""Where the dark holes of a frozen doped target come from, and how each source is beaten.

1. Weakly bound holes ("one-shot" tail). A neutral acceptor close to an ionised donor (compensation, density N_D) has its level
   raised by the donor's potential, V(r) = e^2/(4 pi eps r) = 0.123 eV nm / r, and emits exp(V/kT) faster. Such holes are few, but
   the enhancement is huge (10 meV at 6 K: 1e8). Two facts limit the damage:
   - while the target is still warm enough to equilibrate, the holes leave exactly these sites (the donor's electron sits there), so
     the number left over is a Boltzmann tail fixed at the temperature T_f where equilibrium is lost: slow cooling helps;
   - at low doping there is no hopping, so a weak site cannot be refilled: it emits ONCE. The current is a transient ~1/t.
   At high doping (infrared arrays, 5e17) hopping refills the weak sites and the current never stops.
2. Field-assisted tunnelling from the acceptor (WKB).
3. Light: thermal photons and Cherenkov photons of ionising tracks, both with the target's own absorption spectrum.

`tail(...)` samples the neighbourhood of one donor (the 8 nearest acceptors), with grand-canonical weights for 0, 1 or 2 ionised
acceptors and the chemical potential fixed by neutrality (one ionised acceptor per donor on average).
"""
import numpy as np

import device as D
import model as M

VC = 1.43996e-7 / M.EPS_SI                                        # e^2/(4 pi eps0 eps) in eV cm
G4 = 4.0                                                          # degeneracy of the neutral acceptor


def neighbourhoods(N_A, n=200000, K=8, seed=0):
    rng = np.random.default_rng(seed)
    r = (3 * np.cumsum(rng.exponential(1 / N_A, (n, K)), axis=1) / (4 * np.pi)) ** (1 / 3)
    u = rng.normal(size=(n, K, 3)); u /= np.linalg.norm(u, axis=2, keepdims=True)
    return r, r[..., None] * u


def tail(N_A, T_f, n=200000, K=8, seed=0):
    """Shifts (eV) and weights (neutral acceptors per donor) of the acceptors around a donor after freezing at T_f; and mu (eV)."""
    r, x = neighbourhoods(N_A, n, K, seed)
    kT = M.KB * T_f
    V = VC / r
    d = np.linalg.norm(x[:, :, None] - x[:, None], axis=3) + np.eye(K) * 1e9
    U = VC / d
    iu, ju = np.triu_indices(K, 1)
    e1, e2 = V, V[:, iu] + V[:, ju] - U[:, iu, ju]

    def weights(mu):
        a = np.concatenate([np.zeros((n, 1)), (e1 - mu) / kT - np.log(G4), (e2 - 2 * mu) / kT - 2 * np.log(G4)], axis=1)
        a -= a.max(axis=1, keepdims=True)
        w = np.exp(a)
        return w / w.sum(axis=1, keepdims=True)
    lo, hi = -0.02, 0.05
    for _ in range(40):
        mu = 0.5 * (lo + hi)
        w = weights(mu)
        ion = (w[:, 1:K + 1].sum() + 2 * w[:, K + 1:].sum()) / n
        lo, hi = (mu, hi) if ion > 1 else (lo, mu)
    sh, wt = [V], [np.repeat(w[:, :1], K, 1)]                      # nobody ionised
    for i in range(K):                                             # i ionised
        s = V - U[:, i]; q = np.repeat(w[:, 1 + i:2 + i], K, 1); q[:, i] = 0
        sh.append(s); wt.append(q)
    for m, (i, j) in enumerate(zip(iu, ju)):
        s = V - U[:, i] - U[:, j]; q = np.repeat(w[:, K + 1 + m:K + 2 + m], K, 1); q[:, [i, j]] = 0
        sh.append(s); wt.append(q)
    sh, wt = np.concatenate([a.ravel() for a in sh]), np.concatenate([a.ravel() for a in wt]) / n
    k = wt > 0
    return sh[k], wt[k], mu


def binned(sh, wt, step=2.5e-4):
    e = np.arange(-0.06, 0.12, step)
    h, _ = np.histogram(sh, e, weights=wt)
    return 0.5 * (e[1:] + e[:-1]), h


def frozen_tail(E_A, N_A, cool_seconds, n=40000, seed=0):
    """Histogram (shift, neutral acceptors per donor) after cooling. A site with shift s empties itself by emission until
    T_s = T_eq (1 - s/E_A), so its occupation is the equilibrium one at T_s; cool_seconds = time spent per ~10 % of temperature."""
    T0 = equilibrium_T(E_A, cool_seconds)
    Ts = T0 * np.array([1.0, 0.85, 0.7, 0.55, 0.42])
    H = []
    for T in Ts:
        sh, wt, mu = tail(N_A, T, n=n, seed=seed)
        e, h = binned(sh, wt); H.append(h)
    lh = np.log(np.array(H) + 1e-300)
    want = np.clip(T0 * (1 - np.clip(e, 0, None) / E_A), Ts[-1], T0)
    out = np.array([np.exp(np.interp(want[i], Ts[::-1], lh[::-1, i])) for i in range(len(e))])
    out[out < 1e-200] = 0
    return e, out, T0


def tail_dark(E_A, N_D, T, days, sh, wt, F=1000.0, t_um=M.T_UM):
    """Dark holes per pixel and day at `days` after the field was applied, from the shifted acceptors (each emits once)."""
    e = M.emission_rate(E_A, T, F) * 86400.0 * np.exp(np.clip(sh, 0, None) / (M.KB * T))
    n = N_D * D.PIX * t_um * 1e-4
    return np.array([n * np.sum(wt * e * np.exp(-e * t)) for t in np.atleast_1d(days)])


def tail_dark_mean(E_A, N_D, T, t0, t1, sh, wt, F=1000.0, t_um=M.T_UM):
    """Mean dark rate (holes/pixel/day) between t0 and t1 days after the field was applied."""
    e = M.emission_rate(E_A, T, F) * 86400.0 * np.exp(np.clip(sh, 0, None) / (M.KB * T))
    return N_D * D.PIX * t_um * 1e-4 * float(np.sum(wt * (np.exp(-e * t0) - np.exp(-e * t1)))) / (t1 - t0)


def equilibrium_T(E_A, seconds):
    """Temperature at which an unshifted acceptor still emits once in `seconds` (zero field); below it the occupations freeze."""
    return M.brentq(lambda T: np.log(M.emission_rate(E_A, T, 1.0) * seconds), E_A / (M.KB * 400), 300.0)


def tunnel_rate(E_A, F_Vcm, m=0.16, nu=1e13):
    """WKB field ionisation of a bound hole (1/s), light-hole mass, triangular barrier; no Coulomb correction."""
    hF = F_Vcm * D.C_HBARC
    return nu * np.exp(-4 * np.sqrt(2 * m * M.C.m_e) * E_A**1.5 / (3 * hF))


# ------------------------------------------------------------------ light
def blackbody_pix_day(alpha, T_wall, E, t_um=M.T_UM):
    """Holes per pixel and day from walls at T_wall that surround the CCD (alpha(E) in 1/cm)."""
    hc = 1.239841984e-4
    a = 1 - np.exp(-alpha * t_um * 1e-4)
    f = 2 * np.pi * 2.99792458e10 * E**2 / hc**3 / np.expm1(np.minimum(E / (M.KB * T_wall), 700)) * a
    return np.trapezoid(f, E) * D.PIX * 86400.0


def cherenkov_pix_day(alpha, E, dru, path_cm_per_MeV=0.15, E_max_keV=1000.0, escape_cm=1.0):
    """Holes per pixel and day from sub-gap Cherenkov light. dru: events/kg/day/keV, flat to E_max. escape_cm: distance a photon
    travels in Si (total internal reflection, black walls) before it is lost."""
    energy_MeV = dru * M.mass_kg() * 0.5 * E_max_keV**2 / 1e3
    dN = 370.0 * (1 - 1 / M.EPS_SI)                                # photons/cm/eV, beta ~ 1
    a = 1 - np.exp(-alpha * escape_cm)
    return energy_MeV * path_cm_per_MeV * np.trapezoid(dN * a, E) / M.N_PIX
