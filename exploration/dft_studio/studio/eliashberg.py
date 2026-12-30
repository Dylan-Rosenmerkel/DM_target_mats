"""Superconductivity from an electron-phonon spectrum alpha2F(w): coupling, characteristic energies, critical temperature, and what a polarisable
neighbour does to them.

Energies in meV, temperatures in K. Isotropic pairing in a wide band. Two routes to Tc: the fitted formula of Allen and Dynes (Phys. Rev. B 12,
905 (1975)), and the linearised Eliashberg equations on the imaginary axis, which need no fit."""

import numpy as np

KB = 0.08617333262  # meV/K


def clean(w, a2f):
    """Positive frequencies and a spectrum without the small negative values that Fourier interpolation leaves behind."""
    w, a = np.asarray(w, float), np.asarray(a2f, float)
    keep = w > 1e-6
    return w[keep], np.clip(a[keep], 0, None)


def moments(w, a2f):
    """{lam, w_log, w_2 (meV)}: coupling strength, logarithmic and quadratic mean of the phonon energies."""
    w, a = clean(w, a2f)
    lam = float(2 * np.trapezoid(a / w, w))
    if lam <= 0:
        return {'lam': 0.0, 'w_log': 0.0, 'w_2': 0.0}
    log = float(np.exp(2 / lam * np.trapezoid(a / w * np.log(w), w)))
    two = float(np.sqrt(2 / lam * np.trapezoid(a * w, w)))
    return {'lam': lam, 'w_log': log, 'w_2': two}


def cumulative(w, a2f):
    """lambda(w): the coupling from all phonons up to each energy, on the frequencies of clean()."""
    w, a = clean(w, a2f)
    y = 2 * a / w
    return np.r_[0, np.cumsum((y[1:] + y[:-1]) / 2 * np.diff(w))]


def allen_dynes(lam, w_log, w_2, mu=0.10):
    """Critical temperature in K, with the strong-coupling and shape corrections f1 and f2."""
    if lam <= 0 or lam - mu * (1 + 0.62 * lam) <= 0:
        return 0.0
    L1 = 2.46 * (1 + 3.8 * mu)
    L2 = 1.82 * (1 + 6.3 * mu) * w_2 / w_log
    f1 = (1 + (lam / L1) ** 1.5) ** (1 / 3)
    f2 = 1 + (w_2 / w_log - 1) * lam**2 / (lam**2 + L2**2)
    return float(f1 * f2 * w_log / KB / 1.2 * np.exp(-1.04 * (1 + lam) / (lam - mu * (1 + 0.62 * lam))))


def tc_of(w, a2f, mu=0.10):
    """Allen-Dynes temperature of a spectrum, in K."""
    m = moments(w, a2f)
    return allen_dynes(m['lam'], m['w_log'], m['w_2'], mu)


# ---------------------------------------------------------------- Eliashberg equations
def attraction(w, a2f):
    """lambda(i nu) as a function of the imaginary frequency nu (meV): the phonon-mediated attraction in Matsubara's formulation."""
    w, a = clean(w, a2f)

    def f(nu):
        return 2 * np.trapezoid(a * w / (w**2 + np.asarray(nu, float)[..., None] ** 2), w)

    return f


LARGEST = 900  # Matsubara frequencies


def _eigenvalue(T, pull, mu, top, reach):
    """Largest eigenvalue of the linearised gap equation at temperature T; superconducting when it is positive."""
    step = 2 * np.pi * KB * T
    n = int(np.clip(np.ceil(10 * reach / step), 12, LARGEST))
    lam = pull(step * np.arange(2 * n + 1))
    # mu* belongs to the highest phonon energy; a sum that goes further needs the larger value that belongs to its own end
    less = 1 - mu * np.log(max(1.0, step * n / top))
    if less < 0.05:
        raise ValueError('The Coulomb pseudopotential is too large for modes this far above the phonons.')
    here = mu / less
    i, j = np.meshgrid(np.arange(n), np.arange(n), indexing='ij')
    K = lam[abs(i - j)] + lam[i + j + 1] - 2 * here
    K[np.diag_indices(n)] -= 2 * np.arange(n) + 1 + lam[0] + 2 * np.r_[0, np.cumsum(lam[1:n])]
    return float(np.linalg.eigvalsh(K)[-1])


def coldest(reach):
    """The lowest temperature (K) at which the equations fit into LARGEST frequencies."""
    return 10 * reach / (2 * np.pi * KB * LARGEST)


def critical_temperature(pull, top, mu=0.10, reach=None):
    """Tc in K, by bisection; 0 when it lies below coldest(reach).

    pull: lambda(i nu) from attraction(); top: highest phonon energy (meV), to which mu belongs; mu below 0.3; reach: highest energy of any
    mode that takes part, if there are others above the phonons."""
    reach = max(top, reach or 0)
    lo = coldest(reach)
    if _eigenvalue(lo, pull, mu, top, reach) < 0:
        return 0.0
    hi = 2 * lo
    while _eigenvalue(hi, pull, mu, top, reach) > 0:
        lo, hi = hi, 2 * hi
    while hi - lo > 1e-3 * hi:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if _eigenvalue(mid, pull, mu, top, reach) > 0 else (lo, mid)
    return float((lo + hi) / 2)


def top_of(w, a2f):
    """The highest energy with a noticeable spectrum."""
    w, a = clean(w, a2f)
    return float(w[np.nonzero(a > 1e-3 * a.max())[0][-1]])


def tc(w, a2f, mu=0.10):
    """{allen_dynes, eliashberg} in K; the second is None when Tc is too low for the direct solution."""
    m = moments(w, a2f)
    if not m['lam']:
        return {'allen_dynes': 0.0, 'eliashberg': 0.0}
    return {
        'allen_dynes': allen_dynes(m['lam'], m['w_log'], m['w_2'], mu),
        'eliashberg': critical_temperature(attraction(w, a2f), top_of(w, a2f), mu) or None,
    }


def gap(t, w_log):
    """(gap at zero temperature in meV, 2 gap / kTc, jump of the specific heat / gamma Tc): Mitrovic, Zarate and Carbotte (1984), Carbotte (1990)."""
    if t <= 0:
        return 0.0, 3.53, 1.43
    x = KB * t / w_log
    ratio = 3.53 * (1 + 12.5 * x**2 * np.log(1 / (2 * x)))
    jump = 1.43 * (1 + 53 * x**2 * np.log(1 / (3 * x)))
    return float(ratio * KB * t / 2), float(ratio), float(jump)


# ---------------------------------------------------------------- a polarisable neighbour
class Neighbour:
    """Dielectric function of the surroundings with one resonance: high + strength w0^2 / (w0^2 - w^2 - i damping w).

    `strength` is the part of the static dielectric constant that the resonance contributes. All energies in meV."""

    def __init__(self, energy, strength, damping, high=1.0):
        self.energy, self.strength, self.damping, self.high = map(float, (energy, strength, damping, high))
        if min(self.energy, self.damping, self.high) <= 0 or self.strength < 0:
            raise ValueError(
                'The resonance needs a positive energy, damping and background, and no negative strength.'
            )

    def real(self, w):
        """At a real energy w: complex."""
        w = np.asarray(w, float)
        return self.high + self.strength * self.energy**2 / (self.energy**2 - w**2 - 1j * self.damping * w)

    def imaginary(self, nu):
        """At the imaginary frequency i nu: real, falling from the static value to the background."""
        nu = np.asarray(nu, float)
        return self.high + self.strength * self.energy**2 / (self.energy**2 + nu**2 + self.damping * nu)

    @property
    def static(self):
        return self.high + self.strength

    @property
    def zero(self):
        """Energy at which the real part vanishes (no damping): the longitudinal mode."""
        return self.energy * np.sqrt(1 + self.strength / self.high)


def by_modulus(w, a2f, near):
    """alpha2F / |eps(w)|^2, the resonant antishielding formula of Kempa and Naughton (arXiv 2408.03288)."""
    w, a = clean(w, a2f)
    return w, a / abs(near.real(w)) ** 2


def by_response(w, a2f, near, coulomb=0.0):
    """lambda(i nu) when the neighbour screens both ends of the phonon-mediated interaction as a causal response: lambda(i nu) / eps(i nu)^2.

    A causal function is fixed on the imaginary axis, where eps is real and at least 1: the resonance cannot raise the attraction there.
    coulomb: electron-electron coupling through the neighbour (density of states x Coulomb interaction / background); its polarisation then
    adds an attraction of its own, coulomb (1 - background / eps(i nu))."""
    bare = attraction(w, a2f)

    def f(nu):
        e = near.imaginary(nu)
        return bare(nu) / e**2 + coulomb * (1 - near.high / e)

    return f


def spectrum_by_response(w, a2f, near, coulomb=0.0, blur=0.2):
    """The spectrum that belongs to by_response at real energies: Im[D(w) / eps(w)^2] / pi, with D the retarded phonon interaction. It can be
    negative where the resonance turns the attraction around. blur (meV) replaces the infinitesimal shift off the real axis."""
    x, a = clean(w, a2f)
    z = x + 1j * blur
    # a few energies at a time: the whole table of a long spectrum takes gigabytes
    D = np.concatenate(
        [
            2 * np.trapezoid(a * x / (x**2 - part[:, None] ** 2), x, axis=1)
            for part in np.split(z, range(200, len(z), 200))
        ]
    )
    e = near.real(x)
    return x, (D / e**2 - coulomb * near.high / e).imag / np.pi
