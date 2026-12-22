"""S(q, w) of a dopant hole bound by the screened Coulomb field plus a central-cell (short-range) potential.

The Coulomb tail -e^2/(eps r) is common to all acceptors; what makes In deeper than B is the potential inside the central cell,
which only s waves feel. So (quantum-defect theory; Bebb & Chapman 1967 for optics):
  - bound state: the decaying solution of the Coulomb radial equation at energy -E_A (a Whittaker function), nu = sqrt(R*/E_A);
  - final p, d, ... waves: regular Coulomb waves; final s waves: same logarithmic derivative as the bound state at the cell
    radius r_c, which makes them exactly orthogonal to it.
Limits: E_A = R* is hydrogenic (Du et al. 2212.04504, shallow donors); no Coulomb tail is Lucovsky's zero-range model (model.py).
Units: lengths a* = eps a0/m*, energies R* = 13.606 m*/eps^2. S = sum_l (2l+1) |int u_El j_l(qr) u_0 dr|^2.
m* = 0.447 makes R* = 44.4 meV, the measured ionisation energy of boron, the acceptor without a central-cell shift.
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.special import spherical_jn

RY, A0, EPS = 13.605693, 0.529177, 11.7
M_STAR = 0.0444 * EPS**2 / RY
HBARC_A = 1973.269804                                  # eV Angstrom


def _numerov(g, h, u0, u1):
    """u'' = g u on a uniform grid; g(i) returns the row at grid point i. Vectorised over channels."""
    n = g.shape[0]
    u = np.empty(g.shape)
    u[0], u[1] = u0, u1
    f = 1 - h * h / 12 * g
    for i in range(1, n - 1):
        u[i + 1] = ((12 - 10 * f[i]) * u[i] - f[i - 1] * u[i - 1]) / f[i + 1]
    return u


class QuantumDefect:
    def __init__(self, E_A, m=M_STAR, eps=EPS, coulomb=True, lmax=24, r_c=0.01, h=0.01, w_max=4.0):
        self.E_A, self.R, self.a = E_A, RY * m / eps**2, eps * A0 / m     # eV, eV, Angstrom
        Z = 2.0 if coulomb else 0.0
        nu = np.sqrt(self.R / E_A)
        kap = 1 / nu
        h = min(h, 0.02 * nu)
        r = r_c + h * np.arange(int(max(18 * nu, 6) / h))
        # bound state, integrated inwards
        g = (kap**2 - Z / r)[::-1, None]
        ub = _numerov(g, h, np.array([1e-30]), np.array([1e-30 * np.exp(h * np.sqrt(kap**2 - Z / r[-1]))]))[::-1, 0]
        ub /= np.sqrt(np.trapezoid(ub**2, r))
        self.r, self.ub = r, ub
        du0 = (-25 * ub[0] + 48 * ub[1] - 36 * ub[2] + 16 * ub[3] - 3 * ub[4]) / (12 * h)
        # continuum, l = 0..lmax, on an energy grid
        eps_k = np.geomspace(1e-2, w_max / self.R, 50)                                  # kinetic energy / R*
        ls = np.arange(lmax + 1)
        self.w = E_A + eps_k * self.R
        q = np.geomspace(0.01, 12, 90) * max(kap, 1.0)                                          # 1/a*
        jl = np.array([spherical_jn(l, np.outer(q, r)) for l in ls])                            # l, q, r
        S = np.zeros((len(q), len(eps_k)))
        for ie, e in enumerate(eps_k):
            k = np.sqrt(e)
            rmax = max(r[-1], (lmax + 25) / k if k > 0.3 else 60 / k)
            rr = r_c + h * np.arange(max(int(rmax / h), len(r)) + 3)
            V = ls * (ls + 1) / rr[:, None] ** 2 - Z / rr[:, None] - e
            s0 = rr[0] ** (ls + 1.0) * (1 - (Z / 2) * rr[0] / (ls + 1))
            s1 = rr[1] ** (ls + 1.0) * (1 - (Z / 2) * rr[1] / (ls + 1))
            u2 = V[0, 0] * ub[0]                                                                 # s wave: Taylor step from r_c
            u3 = Z / rr[0] ** 2 * ub[0] + V[0, 0] * du0
            s0[0], s1[0] = ub[0], ub[0] + h * du0 + h**2 / 2 * u2 + h**3 / 6 * u3
            u = _numerov(V, h, s0, s1)
            n = len(rr) - 2
            kl = np.sqrt(np.maximum(-V[n], 1e-12))
            du = (u[n + 1] - u[n - 1]) / (2 * h)
            A = np.sqrt((u[n] ** 2 + (du / kl) ** 2) * kl / k)
            u = u[:len(r)] / A / np.sqrt(np.pi * k)                                              # energy-normalised (per R*)
            I = np.array([jl[l] @ (u[:, l] * ub) for l in ls]) * h
            S[:, ie] = np.einsum('l,lq->q', 2 * ls + 1, I**2)
        self.q = q * HBARC_A / self.a                                                           # eV
        self.S = S / self.R                                                                     # 1/eV
        self._f = RegularGridInterpolator((np.log(self.q), np.log(eps_k)), np.log(np.maximum(self.S, 1e-60)),
                                          bounds_error=False, fill_value=None)

    def __call__(self, q, w):
        q, w = np.broadcast_arrays(np.asarray(q, float), np.asarray(w, float))
        e = np.clip((w - self.E_A) / self.R, 1e-12, None)
        x = np.stack([np.log(np.clip(q, self.q[0], None)), np.log(np.maximum(e, 1e-2))], -1)
        s = np.exp(self._f(x)) * np.where(q < self.q[0], (q / self.q[0]) ** 2, 1.0)             # dipole limit below the grid
        return np.where((w > self.E_A) & (q < self.q[-1]), s, 0.0)


def hydrogenic_S(q, eps_k):
    """Closed form for 1s -> continuum (Bethe 1930; Inokuti 1971), units a* = R* = 1, per R*."""
    k = np.sqrt(eps_k)
    E = 1 + eps_k
    at = np.arctan2(2 * k, q**2 - k**2 + 1)
    df = 2**7 * E * (q**2 + E / 3) * np.exp(-2 / k * at) / (((q + k) ** 2 + 1) ** 3 * ((q - k) ** 2 + 1) ** 3 * (1 - np.exp(-2 * np.pi / k)))
    return q**2 / E * df
