"""Excited-state fraction f = n2/(n1+n2) of thermal pseudo-Dirac (inelastic) DM today, from a Boltzmann equation.

Model: Dirac fermion split into Majorana states chi1, chi2 (m2 - m1 = delta), off-diagonal dark-photon coupling g_D, A' kinetically
mixed with the photon (epsilon), heavy A' (m_A' > 2 m_chi). Total abundance fixed to the observed DM density (chemical freeze-out of
chi1 chi2 -> f fbar happens at T ~ m_chi/20, before the ratio evolves); epsilon from the thermal target
y = eps^2 alpha_D (m_chi/m_A')^4 = Y_THERMAL (m_chi / 100 MeV)^2 (Baryakhtar et al. 2006.13918, Eq. 3.1).

Equations (natural units, eV; t from s = -ln T with dt/ds = 1/H; n ~ a^-3 drops out of f):
  df/dt = - sv_22(T_chi) n [f^2 - (1-f)^2 e^{-2 delta/T_chi}]          chi2 chi2 <-> chi1 chi1 (independent of epsilon)
          - Gamma_e(T)   [f   - (1-f)   e^{-delta/T}]                  chi2 e <-> chi1 e (e+- and baryonic electrons)
  dT_chi/dt = -2 H T_chi + 2 gamma(T) (T - T_chi) + (2/3)(2 delta) sv_22 n [f^2 - (1-f)^2 e^{-2delta/T_chi}]   (kinetic coupling + net heating)
with (2512.14828 Eqs. 3.9-3.12; Baryakhtar et al. Eqs. 3.2-3.3)
  sv_22 = 2^{5/2} pi alpha_D^2 m_chi^{3/2} / m_A'^4 * max(T_chi, 2 delta/pi)^{1/2}
  Gamma_e = 360 zeta(5)/pi * eps^2 alpha alpha_D T^5 / m_A'^4 * n_e(T)/n_e^rel(T)         (relativistic e+-, T >~ m_e)
          = n_e(T) * 16 pi alpha alpha_D eps^2 mu_e^2/m_A'^4 * sqrt(8T/(pi m_e))        (non-relativistic electrons)
            joined smoothly (the larger of the two below m_e is not taken: we interpolate in log T between m_e/3 and m_e)
  gamma = Gamma_e * E_e / m_chi, E_e = sqrt(m_e^2 + 9 T^2)     (momentum-relaxation rate; approximate)
Approximations (documented in the family document): g_* is the photon + 3 nu + e+- value with a smooth e+- entropy fraction; the
photon reheating by e+- annihilation is neglected in T(a); the factor-2 conventions of identical-particle cross sections are
absorbed in sv_22 as written by Baryakhtar et al. These move f by O(1), the same size as the "few" in their Eq. 3.5.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.special import kn, zeta

ALPHA = 1 / 137.035999
ME = 0.51099895e6                      # eV
MPL = 1.22091e28                       # eV
ETA_B = 6.1e-10
T0 = 2.7255 * 8.617333e-5              # eV
RHO_DM0 = 0.12 * 1.0537e4 * (1.97327e-5) ** 3   # Omega_c h^2 * rho_crit/h^2 [eV/cm^3] -> eV^4
Y_THERMAL = 1e-10


def _fe_entropy(z):
    """e+- entropy relative to massless, as a function of z = m_e/T."""
    if z < 1e-3:
        return 1.0
    f = lambda x: x ** 2 * (np.sqrt(x ** 2 + z ** 2) + x ** 2 / (3 * np.sqrt(x ** 2 + z ** 2))) / (np.exp(min(np.sqrt(x ** 2 + z ** 2), 700.0)) + 1)
    g = lambda x: x ** 2 * (x + x / 3) / (np.exp(x) + 1)
    return quad(f, 0, 60 + z)[0] / quad(g, 0, 60)[0]


_ZG = np.geomspace(1e-3, 1e3, 200)
_FE = np.array([_fe_entropy(z) for z in _ZG])


def gstar(T):
    return 3.36 + 7.39 * np.interp(np.log(ME / T), np.log(_ZG), _FE, left=1.0, right=0.0)


def hubble(T):
    return 1.66 * np.sqrt(gstar(T)) * T ** 2 / MPL


def entropy(T):
    return 2 * np.pi ** 2 / 45 * gstar(T) * T ** 3


def n_e(T):
    """e- + e+ number density plus the baryonic electrons."""
    z = ME / T
    pairs = 4 * ME ** 2 * T / (2 * np.pi ** 2) * kn(2, z) if z < 600 else 0.0
    return pairs + ETA_B * 2 * zeta(3) / np.pi ** 2 * T ** 3


def n_e_rel(T):
    return 4 * 3 * zeta(3) / (4 * np.pi ** 2) * T ** 3


class IDM:
    def __init__(self, m_chi, delta, alpha_D=0.5, ratio=3.0, y=None):
        self.m, self.d, self.aD = m_chi, delta, alpha_D
        self.mA = ratio * m_chi
        self.y = Y_THERMAL * (m_chi / 100e6) ** 2 if y is None else y
        self.eps2 = self.y / alpha_D * ratio ** 4
        self.n0 = RHO_DM0 / m_chi / entropy(T0)       # n/s today

    def n(self, T):
        return self.n0 * entropy(T)

    def sv22(self, Tchi):
        return 2 ** 2.5 * np.pi * self.aD ** 2 * self.m ** 1.5 / self.mA ** 4 * np.sqrt(max(Tchi, 2 * self.d / np.pi))

    def gamma_e(self, T):
        rel = 360 * zeta(5) / np.pi * self.eps2 * ALPHA * self.aD * T ** 5 / self.mA ** 4 * n_e(T) / n_e_rel(T)
        mu = ME * self.m / (ME + self.m)
        nr = n_e(T) * 16 * np.pi * ALPHA * self.aD * self.eps2 * mu ** 2 / self.mA ** 4 * np.sqrt(8 * T / (np.pi * ME))
        if T >= ME:
            return rel
        if T <= ME / 3:
            return nr
        w = np.log(T / (ME / 3)) / np.log(3.0)
        return np.exp((1 - w) * np.log(max(nr, 1e-300)) + w * np.log(max(rel, 1e-300)))

    def rhs(self, s, u):
        T = np.exp(-s)
        f, Tchi = u[0], np.exp(u[1])
        H = hubble(T)
        n = self.n(T)
        sv = self.sv22(Tchi)
        Ge = self.gamma_e(T)
        up2 = np.exp(-2 * self.d / Tchi) if self.d / Tchi < 300 else 0.0
        up1 = np.exp(-self.d / T) if self.d / T < 300 else 0.0
        net = sv * n * (f * f - (1 - f) ** 2 * up2)           # net chi2 chi2 -> chi1 chi1 conversions per DM particle (x 1/n)
        dfdt = -net - Ge * (f - (1 - f) * up1)
        g = Ge * np.sqrt(ME ** 2 + 9 * T ** 2) / self.m
        dTdt = -2 * H * Tchi + 2 * g * (T - Tchi) + (4 / 3) * self.d * net
        return [dfdt / H, dTdt / (Tchi * H)]

    def solve(self, T_end=None):
        T_start = self.m / 20
        T_end = T_end or min(1e-3 * self.d, 1.0)
        x = self.d / T_start
        f0 = 1 / (1 + np.exp(x)) if x < 700 else 0.0
        sol = solve_ivp(self.rhs, (-np.log(T_start), -np.log(T_end)), [f0, np.log(T_start)], method='LSODA',
                        rtol=1e-8, atol=[1e-30, 1e-10], dense_output=True)
        if sol.status != 0:                 # LSODA fails at m < ~7 MeV (stiff start, f0 ~ 0.5); Radau converges and agrees
            sol = solve_ivp(self.rhs, (-np.log(T_start), -np.log(T_end)), [f0, np.log(T_start)], method='Radau',
                            rtol=1e-7, atol=[1e-30, 1e-10], dense_output=True)   # where both converge (7 MeV: 1.1244e-5 both)
        return sol

    def f_today(self):
        sol = self.solve()
        return float(max(sol.y[0, -1], 0.0)), sol

    def f_estimate(self, prefactor=3e-4):
        """Baryakhtar et al. Eq. 3.5 (with the (T_chem/delta)^-1/2 factor set to 1), as used in the report."""
        return min(0.5, prefactor * (self.m / 100e6) ** 3.5 * (self.aD / 0.5) ** -2 * (self.d / 1e3) ** -1
                   * (self.mA / self.m / 3) ** 4)
