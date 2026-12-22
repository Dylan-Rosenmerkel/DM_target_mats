"""Infrared light made by particle tracks inside a doped-silicon target: how much is absorbed by the dopants, and where.

A fast electron in Si (refractive index 3.42) emits Cherenkov light above 23 keV. The part below the 1.1 eV gap crosses undoped
silicon freely but frees holes from boron or gallium. The light is born on a visible track, so what matters is how far from the
track the holes appear. Monte Carlo steps:

1. Electron: start uniformly in the wafer, isotropic; Bethe (Berger-Seltzer) slowing down, Gaussian multiple scattering.
2. Light: dN/dx dE = 370/(cm eV) (1 - 1/(beta n)^2), emitted on the Cherenkov cone of each step.
3. Photon: free flight with the dopants' absorption; at each face it is reflected with the probability R(E, angle) of the real layer
   stack (transfer matrix, Drude metal for heavily doped silicon) or is lost there. Light absorbed by electrons of an n+ layer cannot
   make a hole that reaches the CCD.
4. A hole counts if it lies further than R_mask (in the image plane) from every point of the track.

Units: cm, eV unless the name says otherwise.
"""
import numpy as np

import model as M

ME = 0.51099895                                                     # MeV
N_SI = np.sqrt(M.EPS_SI)
T_CM = M.T_UM * 1e-4
E0, E1 = 0.0451, 1.1                                                # eV, light considered


def beta(T_MeV):
    return np.sqrt(1 - (ME / (T_MeV + ME))**2)


def threshold_MeV():
    return ME * (1 / np.sqrt(1 - 1 / M.EPS_SI) - 1)


def stopping(T_MeV):
    """Collision stopping power of Si for electrons, MeV/cm (Berger-Seltzer, I = 173 eV, no density correction)."""
    t = T_MeV / ME; b2 = beta(T_MeV)**2
    F = 1 - b2 + (t**2 / 8 - (2 * t + 1) * np.log(2)) / (t + 1)**2
    return 0.153536 * 0.49848 * M.RHO_SI / b2 * (np.log(t**2 * (t + 2) / (2 * (173e-6 / ME)**2)) + F)


def photons_per_cm(T_MeV):
    return np.clip(370.0 * (1 - 1 / (M.EPS_SI * beta(T_MeV)**2)), 0, None) * (E1 - E0)


# ------------------------------------------------------------------ faces of the wafer
def drude(E, n, mu, m=0.27):
    """Dielectric function of heavily doped n-type Si: n (cm-3), mu (cm2/Vs)."""
    wp2 = 1.37884e-21 * n / m                                        # (hbar w_p)^2 in eV^2
    g = 1.15768 / (m * mu)                                          # hbar/tau = hbar e/(m mu) in eV
    return M.EPS_SI - wp2 / (E * (E + 1j * g))


def oxide(E):
    """SiO2: two infrared vibrations on a 2.1 background (textbook strengths, enough for this purpose)."""
    e = 2.1 + 0j
    for w, s, g in ((0.0567, 0.9, 0.004), (0.133, 0.66, 0.008)):
        e = e + s * w**2 / (w**2 - E**2 - 1j * g * E)
    return e


def reflect(E, c, layers):
    """Reflectivity (mean of both polarisations) seen from inside Si at cos(angle) c; layers = [(eps(E), cm), ...] then vacuum."""
    k0 = E / 1.973269804e-5
    kp2 = M.EPS_SI * k0**2 * (1 - c**2)
    eps = [M.EPS_SI + 0j] + [f(E) for f, _ in layers] + [1.0 + 0j]
    kz = [np.sqrt(e * k0**2 - kp2 + 0j) for e in eps]
    kz = [np.where(k.imag < 0, -k, k) for k in kz]
    R = 0
    for pol in 'sp':
        r = 0
        for j in range(len(eps) - 1, 0, -1):
            a, b = kz[j - 1], kz[j]
            f = (a - b) / (a + b) if pol == 's' else (eps[j] * a - eps[j - 1] * b) / (eps[j] * a + eps[j - 1] * b)
            ph = np.exp(2j * b * layers[j - 1][1]) if j <= len(layers) else 0
            r = (f + r * ph) / (1 + f * r * ph)
        R = R + 0.5 * np.abs(r)**2
    return np.clip(R, 0, 1)


def table(layers, nE=120, nc=200):
    E = np.linspace(E0, E1, nE); c = (np.arange(nc) + 0.5) / nc
    return reflect(E[:, None], c[None], layers)


def look(tab, E, c):
    nE, nc = tab.shape
    i = np.clip(np.rint((E - E0) / (E1 - E0) * (nE - 1)).astype(int), 0, nE - 1)
    return tab[i, np.clip((c * nc).astype(int), 0, nc - 1)]


# ------------------------------------------------------------------ tracks and light
def rotate(d, cth, phi):
    """Turn unit vectors d by the polar angle acos(cth) and azimuth phi."""
    a = np.where(np.abs(d[:, 2:3]) < 0.9, [[0, 0, 1.0]], [[1.0, 0, 0]])
    u = np.cross(d, a); u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(d, u); s = np.sqrt(np.clip(1 - cth**2, 0, 1))
    return cth[:, None] * d + (s * np.cos(phi))[:, None] * u + (s * np.sin(phi))[:, None] * v


def tracks(n, E_max_MeV, rng, frac=0.04, nmax=140):
    """n electrons, start energy flat in (0, E_max). Returns step midpoints (n, nmax, 3), directions, lengths and energies (0 = no step)."""
    T = E_max_MeV * (np.arange(n) + 0.5) / n
    x = np.zeros((n, 3)); x[:, 2] = T_CM * rng.random(n)
    d = rng.normal(size=(n, 3)); d /= np.linalg.norm(d, axis=1, keepdims=True)
    X, Dn, L, K = (np.full((n, nmax, 3), np.nan), np.zeros((n, nmax, 3)), np.zeros((n, nmax)), np.zeros((n, nmax)))
    on = T > threshold_MeV()
    for j in range(nmax):
        i = np.where(on)[0]
        if not len(i): break
        s = np.minimum(frac * T[i] / stopping(T[i]), 0.01)
        wall = np.where(d[i, 2] > 0, (T_CM - x[i, 2]) / np.maximum(d[i, 2], 1e-9), x[i, 2] / np.maximum(-d[i, 2], 1e-9))
        s = np.minimum(s, wall)
        X[i, j] = x[i] + 0.5 * s[:, None] * d[i]; Dn[i, j] = d[i]; L[i, j] = s; K[i, j] = T[i]
        x[i] += s[:, None] * d[i]
        pb = T[i] * (T[i] + 2 * ME) / (T[i] + ME)                   # p beta c, MeV
        th = 15.0 / pb * np.sqrt(s / 9.37) * np.sqrt(-2 * np.log(rng.random(len(i))))
        d[i] = rotate(d[i], np.cos(np.minimum(th, np.pi)), 2 * np.pi * rng.random(len(i)))
        T[i] -= s * stopping(T[i])
        on[i] = (T[i] > threshold_MeV()) & (s < wall)
    return X[:, :j + 1], Dn[:, :j + 1], L[:, :j + 1], K[:, :j + 1]


def light(tr, alpha, front, back, rng, n_ph=400000, path_max=10.0):
    """Follow n_ph photon packets. alpha(E): dopant absorption (1/cm). Returns, for photons that freed a hole: event index, lateral distance to
    the nearest point of the track (cm), and the packet weight (holes per event sample); and the fate fractions."""
    X, Dn, L, K = tr
    Y = np.where(L > 0, photons_per_cm(np.maximum(K, 1e-3)) * L, 0)
    tot = Y.sum(); w = tot / n_ph
    k = rng.choice(Y.size, n_ph, p=(Y / tot).ravel()); ev, st = np.unravel_index(k, Y.shape)
    p = X[ev, st] + (rng.random(n_ph) - 0.5)[:, None] * (L[ev, st][:, None] * Dn[ev, st])
    d = rotate(Dn[ev, st], 1 / (N_SI * beta(K[ev, st])), 2 * np.pi * rng.random(n_ph))
    E = E0 + (E1 - E0) * rng.random(n_ph); a = np.maximum(alpha(E), 1e-9)
    path, hit = np.zeros(n_ph), np.zeros(n_ph, bool)
    i = np.arange(n_ph)
    while len(i):
        up = d[i, 2] > 0; cz = np.maximum(np.abs(d[i, 2]), 1e-6)
        wall = np.where(up, T_CM - p[i, 2], p[i, 2]) / cz
        s = -np.log(rng.random(len(i))) / a[i]
        ab = s < wall
        p[i] += np.where(ab, s, wall)[:, None] * d[i]; path[i] += np.minimum(s, wall)
        hit[i[ab]] = path[i[ab]] < path_max
        R = np.where(up, look(front, E[i], cz), look(back, E[i], cz))
        go = ~ab & (rng.random(len(i)) < R) & (path[i] < path_max)
        d[i, 2] *= -1
        i = i[go]
    h = np.where(hit)[0]; r = np.empty(len(h))
    for c in range(0, len(h), 20000):
        q = h[c:c + 20000]
        r[c:c + 20000] = np.sqrt(np.nanmin(((X[ev[q]][:, :, :2] - p[q][:, None, :2])**2).sum(2), axis=1))
    return ev[h], r, w, len(h) / n_ph


def holes_pix_day(w, n_hit, n_events, dru, E_max_MeV):
    """Mean holes/pixel/day: dru events/kg/day/keV, flat to E_max."""
    return n_hit * w / n_events * dru * E_max_MeV * 1e3 * M.mass_kg() / M.N_PIX


def mask_area(tr, R):
    """Mean masked area per event (cm2) for a mask of radius R around the track (capsule of the track's lateral extent)."""
    X = tr[0][:, :, :2]
    ok = np.isfinite(X[:, 0, 0])
    ext = np.nanmax(X[ok], axis=1) - np.nanmin(X[ok], axis=1)
    return ok.mean() * float(np.mean(np.pi * R**2 + 2 * R * np.hypot(ext[:, 0], ext[:, 1])))
