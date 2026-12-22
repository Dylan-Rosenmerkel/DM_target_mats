"""Expose cold, read warm: a barrier-switched target layer under a standard p-channel Skipper CCD.

The problem: an acceptor with threshold E_A must be kept at T ~ E_A/6.5 meV (Si:In 23 K, Si:B 6 K), but a buried-channel CCD cannot
move charge below ~70 K. The way out used here: exposure and readout do not have to happen at the same temperature, provided the
holes of the target cannot reach the CCD while it is warm. A thin n-type epitaxial layer between CCD and target does that:

    gates | oxide | p buried channel | n epi (W, N_D) | p-type Si:X target (L) | back contact V_b

The fully depleted n layer is a potential barrier for holes. With V_p = e N_D W^2 / 2 eps and D = V(target side) - V(channel side):
    barrier seen from the target  phi = (V_p - D)^2 / 4 V_p   (D < V_p),   0 for D >= V_p (punch-through).
  OPEN  (cold): D > V_p. The target is an insulator (holes frozen on the acceptors), the field crosses it, freed holes drift to the
        channel and wait there, frozen or not.
  CLOSED (warm): the target is an ordinary conducting p-type wafer; the back bias sets D, phi is >= 0.6 eV, its holes stay out.
  CLOSED (cold): target switched OFF at the same temperature: holes freed in it are recaptured. Same CCD, same clocks, same front
        layer, no target: an in-situ background measurement.

The catch: in the closed state the field of the n layer ends on a sheet of ionised acceptors at the target's edge. When the target
freezes (T_freeze) this sheet is frozen in, and it keeps the barrier up: after freezing, the field in the target must exceed
    F0 = (V_p - D)/W = 2 sqrt(phi_freeze e N_D / 2 eps)
before any hole gets through. F0 depends only on N_D and on the barrier present at T_freeze, so (1) the epi layer must be lightly doped
and (2) the back bias is ramped during cool-down to keep only the barrier needed at each temperature (~65 kT).

Units: V, cm, s, K, eV.
"""
import numpy as np

import model as M

Q, EPS0 = 1.602176634e-19, 8.8541878128e-14                     # C, F/cm
EPS = M.EPS_SI * EPS0
C_HBARC = 1.973269804e-5                                         # eV cm
A_STAR = 32.0                                                    # A/cm2/K2, holes in Si (textbook value)
PIX = (M.PIX_UM * 1e-4) ** 2


def v_punch(N_D, W_um):
    return Q * N_D * (W_um * 1e-4) ** 2 / (2 * EPS)


def barrier(D, N_D, W_um):
    """Barrier for holes going from the target to the channel (eV)."""
    Vp = v_punch(N_D, W_um)
    return np.where(D < Vp, (Vp - np.clip(D, -Vp, None)) ** 2 / (4 * Vp), 0.0)


def barrier_back(D, N_D, W_um):
    """Barrier for stored holes going from the channel back to the target (eV): phi + D."""
    return barrier(D, N_D, W_um) + D


def D_for_barrier(phi, N_D, W_um):
    Vp = v_punch(N_D, W_um)
    return Vp - 2 * np.sqrt(phi * Vp)


def frozen_field(phi_freeze, N_D):
    """F0 (V/cm): field of the frozen acceptor sheet left by a barrier phi_freeze; the open state needs F_target > F0."""
    return 2 * np.sqrt(phi_freeze * Q * N_D / (2 * EPS))


def target_field(V, F0, N_D, W_um, t_um=M.T_UM):
    """Field (V/cm) in the frozen target at V = V_back - V_channel: V = (F - F0) W + V_p + F t."""
    return (V - v_punch(N_D, W_um) + F0 * W_um * 1e-4) / ((t_um + W_um) * 1e-4)


def back_bias(F, F0, N_D, W_um, t_um=M.T_UM):
    return (F - F0) * W_um * 1e-4 + v_punch(N_D, W_um) + F * t_um * 1e-4


def T_freeze(E_A, N_A, phi_of_T, N_D, seconds=3600.0, t_um=M.T_UM):
    """Lowest temperature at which emission from the whole target can still adjust the sheet charge eps F0/e within `seconds`."""
    def f(T):
        need = EPS * frozen_field(phi_of_T(T), N_D) / Q
        return np.log(N_A * t_um * 1e-4 * M.emission_rate(E_A, T, 1.0) * seconds / need)
    return M.brentq(f, max(1.0, E_A / (M.KB * 400)), 300.0)


def hopping_relaxation_days(E_A, N_A, N_comp, T, m=M.M_H, nu0=1e12):
    """Dielectric relaxation time of the frozen target by hopping between acceptors (order of magnitude; exponentially sensitive to
    the wave-function radius). If short, the acceptor sheet and the field in the target do not stay where they were put."""
    a = C_HBARC / M.kappa_eV(E_A, m)                                   # cm
    r = 0.865 * N_A ** (-1 / 3)
    act = 1.43996e-7 / (M.EPS_SI * (4 * np.pi * N_A / 3) ** (-1 / 3))
    nu = nu0 * np.exp(-2 * r / a - act / (M.KB * T))
    sig = Q * N_comp * r**2 * nu / (6 * M.KB * T)
    return EPS / sig / 86400.0


def leakage_pix_s(phi, T):
    """Thermionic holes per pixel and second over the barrier; upper bound (Fermi level at the target's valence band)."""
    return A_STAR * T**2 * np.exp(-phi / (M.KB * T)) * PIX / Q


def barrier_needed(T, holes_per_pix, seconds):
    return M.KB * T * np.log(A_STAR * T**2 * PIX / Q * seconds / holes_per_pix)


def hole_density(E_A, N_A, N_D, T):
    """Free holes in the neutral target (compensated acceptor, degeneracy 4)."""
    K = M.n_v(T) / 4 * np.exp(-E_A / (M.KB * T))
    b = N_D + K
    return 2 * K * (N_A - N_D) / (b + np.sqrt(b * b + 4 * K * (N_A - N_D)))


# ------------------------------------------------------------------ dark current that is not thermal: calibration on real Si:As arrays
# JWST/MIRI blocked-impurity-band arrays (arXiv:1508.02362, Table 1), 25 um pixels, 6.7 K: 0.07 e/s at 5e17 cm-3 (30 um) and 0.2 e/s at
# 7e17 cm-3 (35 um). Thermal emission over 54 meV is 13 orders of magnitude smaller, so something else limits them. Dopant overlap,
# exp(-2 r_c/a) with r_c = 0.865 N^(-1/3), is the natural candidate because the rate rises faster than N. Two readings are carried:
#   'fit'   a(As) = 41 A from the two arrays (slow fall with dilution: pessimistic),
#   'phys'  a(As) = 19 A = hbar/sqrt(2 m_t E), the slowest decay direction of the arsenic wave function.
# Two arrays cannot settle which holds, or whether the current comes from the dopants at all; a dark measurement on Si:B/Si:Ga would.
MIRI = (dict(N=5e17, t=30.0, dark=0.07), dict(N=7e17, t=35.0, dark=0.2))


def overlap_radius_as(kind='fit'):
    if kind == 'phys':
        return C_HBARC / np.sqrt(2 * 0.19 * M.C.m_e * 0.0537)
    lo, hi = MIRI
    return 2 * 0.865 * (lo['N'] ** (-1 / 3) - hi['N'] ** (-1 / 3)) / np.log(hi['dark'] / hi['t'] / hi['N'] / (lo['dark'] / lo['t'] / lo['N']))


def hopping_dark_pix_day(E_A, N, kind='fit', t_um=M.T_UM):
    """Dark holes/pixel/day if the MIRI dark current is limited by dopant overlap and the radius scales as E_A^(-1/2). No credit is
    taken for the 30 um blocking layer (a few um in MIRI)."""
    a0, r = overlap_radius_as(kind), MIRI[0]
    a = a0 * np.sqrt(0.0537 / E_A)
    x = lambda n, rad: 2 * 0.865 * n ** (-1 / 3) / rad                                  # noqa: E731
    per_dopant = r['dark'] / (r['N'] * (25e-4) ** 2 * r['t'] * 1e-4)
    return per_dopant * np.exp(x(r['N'], a0) - x(N, a)) * N * PIX * t_um * 1e-4 * 86400.0


def N_safe(E_A, N_max, kind='fit', target=M.DARK_1E):
    """Highest dopant concentration that keeps the overlap dark current below `target`, capped at N_max (solubility)."""
    f = lambda ln: np.log(hopping_dark_pix_day(E_A, np.exp(ln), kind) / target)        # noqa: E731
    return min(N_max, float(np.exp(M.brentq(f, np.log(1e13), np.log(1e19)))))


# ------------------------------------------------------------------ 1D Poisson, as a check of the depletion picture
def poisson(T, V_ch, V_back, N_D, W_um, E_A, N_A, N_comp, L_um=12.0, insulating=False, n=1600):
    """Potential (V) from the channel (x = 0, V_ch) through the n layer into the target. Warm target: Boltzmann holes and
    Fermi-occupied acceptors (body neutral at V_back). insulating = True: cold target, neutral apart from nothing (A- = N_comp
    balances the donors), so only the fixed boundary V_back at depth L_um matters."""
    W, L = W_um * 1e-4, L_um * 1e-4
    x = np.concatenate([np.linspace(0, W, n // 2, endpoint=False), W + L * np.linspace(0, 1, n // 2) ** (1.0 if insulating else 2.0)])
    n_x, inn = len(x), x >= W
    h = np.diff(x)
    kT = M.KB * T
    p0 = hole_density(E_A, N_A, N_comp, T)
    K = M.n_v(T) / 4 * np.exp(-E_A / kT)
    V = np.interp(x, [0, W, W + L], [V_ch, V_back, V_back])
    for it in range(400):
        rho, drho = np.where(inn, 0.0, N_D), np.zeros(n_x)
        if not insulating:
            p = p0 * np.exp(np.clip(-(V - V_back) / kT, -300, 60))
            Am = (N_A) / (1 + p / K)
            rho = np.where(inn, p + N_comp - Am, rho)
            drho = np.where(inn, -p / kT - Am**2 / N_A * p / K / kT, 0.0)
        a = np.zeros(n_x); b = np.ones(n_x); c = np.zeros(n_x); r = np.zeros(n_x)
        hm, hp = h[:-1], h[1:]
        a[1:-1], c[1:-1] = 2 / (hm * (hm + hp)), 2 / (hp * (hm + hp))
        b[1:-1] = -a[1:-1] - c[1:-1] + Q / EPS * drho[1:-1]
        r[1:-1] = -(a[1:-1] * V[:-2] - (a[1:-1] + c[1:-1]) * V[1:-1] + c[1:-1] * V[2:] + Q / EPS * rho[1:-1])
        r[0], r[-1] = V_ch - V[0], V_back - V[-1]
        for i in range(1, n_x):                                  # Thomas solve
            m = a[i] / b[i - 1]
            b[i] -= m * c[i - 1]; r[i] -= m * r[i - 1]
        d = np.zeros(n_x); d[-1] = r[-1] / b[-1]
        for i in range(n_x - 2, -1, -1):
            d[i] = (r[i] - c[i] * d[i + 1]) / b[i]
        V = V + np.clip(d, -0.5, 0.5) if not insulating else V + d
        if abs(d).max() < 1e-9:
            break
    return x * 1e4, V


# ------------------------------------------------------------------ counting
SPURIOUS = 2.9e-5                 # e/pix/image, SENSEI standard readout (arXiv:2605.30281); 4e-6 with tri-level clocks


def background(days_on, n_images, dark=M.DARK_1E, spurious=SPURIOUS):
    return M.N_PIX * (dark * days_on + spurious * n_images)


def signal_needed_onoff(days_live, frac_on=0.5, days_per_image=7.0, z=1.64, **kw):
    """Signal events (in the ON data) excluded at 90 % CL when the background is measured by the OFF exposures of the same CCD."""
    on, off = days_live * frac_on, days_live * (1 - frac_on)
    r = on / off
    Bon, Boff = background(on, on / days_per_image, **kw), background(off, off / days_per_image, **kw)
    return z * np.sqrt(Bon + r**2 * Boff)


# ------------------------------------------------------------------ thermal cycle
def debye_enthalpy(T, theta=645.0, M_g=28.0855):
    """Heat content of Si per gram between 0 and T (J/g), Debye model."""
    x = np.linspace(1e-6, theta / T, 4000)
    return 9 * 8.314462618 * T * (T / theta) ** 3 * np.trapezoid(x**3 / np.expm1(x), x) / M_g
