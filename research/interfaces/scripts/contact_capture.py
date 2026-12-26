"""Chance that a hole crossing a III-V|Si(001) contact is caught by the hole level bound at the contact.

One hole band along z (mass MZ). Hole potential: film V = vf (vf = Ev(Si) - Ev(film) > 0: the hole gains vf on entering Si), silicon V = 0,
and a square well of width w on the contact planes whose depth is fitted to the bound level eb (eV above Ev(Si), i.e. below the Si hole edge).
Golden rule, one optical phonon (deformation potential DK), final states = in-plane band of the bound level (density-of-states mass MD):
    s  = DK^2 MD / (2 rho w_ph hbar^2) (N+1)          a velocity
    g  = integral |psi_b|^2 |f|^2 dz                  f = scattering state with unit incoming amplitude
    p1 = s g / v_in                                    first crossing, film -> Si
    p2 = s g / (s g + v_d)                             a slow hole in Si that comes back to the contact before the field removes it
Only the share `back` of the holes comes back: back = exp(-x0 F / kT_h), x0 = distance at which the hole has cooled, F the field.
Not included: polar phonons, Auger/multi-phonon capture, lateral patches. python scripts/contact_capture.py
"""
import os, sys
import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from qwell import H2M

MZ, MD = 0.28, 0.5                       # along z; in-plane density-of-states mass of the bound bands together (heavy + light)
HW, RHO = 0.063, 2329.0


def bound(eb, vf, w):
    """Depth (eV) of the well that binds a level eb below the silicon edge; also returns the normalised |psi|^2 as (z, rho)."""
    kl, kr = np.sqrt((vf + eb) * MZ / H2M), np.sqrt(eb * MZ / H2M)
    q = lambda u: np.sqrt((u - eb) * MZ / H2M)
    F = lambda u: q(u) * w - np.arctan(kl / q(u)) - np.arctan(kr / q(u))   # ground level
    u = brentq(F, eb + 1e-6, 200.0); k = q(u); z = np.arange(-150, 300, 0.05)
    a = np.arctan(kl / k)                                                  # psi = cos(k z - a) on 0 < z < w
    p = np.where(z < 0, np.cos(a) * np.exp(kl * np.minimum(z, 0)),
                 np.where(z > w, np.cos(k * w - a) * np.exp(-kr * np.maximum(z - w, 0)), np.cos(k * z - a)))
    return u, z, p**2 / (np.sum(p**2) * 0.05)


def scatter(e, u, vf, w, z, side):
    """|f|^2 on z for a hole with kinetic energy e on its own side; incoming amplitude 1. Returns |f|^2, transmission."""
    E = e + (vf if side == 'film' else 0.0)
    kf, ks, kw = (np.sqrt(complex(x) * MZ / H2M) for x in (E - vf, E, E + u))
    kin, kout = (kf, ks) if side == 'film' else (ks, kf)
    x = z if side == 'film' else w - z                                     # travel along +x, well on 0..w
    t = 1.0; c, d = t * np.exp(1j * kout * w), 1j * kout * t * np.exp(1j * kout * w)
    A = np.array([[np.exp(1j * kw * w), np.exp(-1j * kw * w)], [1j * kw * np.exp(1j * kw * w), -1j * kw * np.exp(-1j * kw * w)]])
    a, b = np.linalg.solve(A, [c, d])
    f0, d0 = a + b, 1j * kw * (a - b); inc = 0.5 * (f0 + d0 / (1j * kin)); r = f0 - inc
    xi, xo = np.minimum(x, 0), np.maximum(x, w)
    f = np.where(x < 0, inc * np.exp(1j * kin * xi) + r * np.exp(-1j * kin * xi),
                 np.where(x > w, t * np.exp(1j * kout * xo), a * np.exp(1j * kw * x) + b * np.exp(-1j * kw * x)))
    return np.abs(f / inc)**2, float((kout.real / kin.real) * abs(t / inc)**2)


def speed(DK, T=40.0):
    """s in cm/s."""
    D, m, w = DK * 100 * 1.602e-19, MD * 9.109e-31, HW * 1.602e-19 / 1.0546e-34
    return D**2 * m / (2 * RHO * w * 1.0546e-34**2) * (1 + 1 / np.expm1(HW / (8.617e-5 * T))) * 100


def velocity(e):
    return np.sqrt(2 * e * 1.602e-19 / (MZ * 9.109e-31)) * 100             # cm/s


def capture(eb, vf, w=4.0, DK=6.6e8, e_film=0.02, e_si=0.01, vd=4e6, F=3e3, x0=4e-6, Th=100.0):
    u, z, rho = bound(eb, vf, w); s = speed(DK); out = {}
    f2, T = scatter(e_film, u, vf, w, z, 'film'); out['g1'] = np.sum(rho * f2) * 0.05; out['T'] = T
    out['p1'] = s * out['g1'] / velocity(e_film) if e_film + vf + eb > HW else 0.0
    f2, _ = scatter(e_si, u, vf, w, z, 'si'); g = np.sum(rho * f2) * 0.05; out['g2'] = g
    out['p2'] = s * g / (s * g + vd) if e_si + eb > HW else 0.0
    out['back'] = np.exp(-x0 * F / (8.617e-5 * Th))
    p1 = out['p1'] / T if T > 0 else 1.0                                   # reflected holes try again (the field pushes them back)
    out['p1x'] = p1 / (1 + p1); out['total'] = out['p1x'] + (1 - out['p1x']) * out['back'] * out['p2']
    out['escape_s'] = 1e-13 * np.exp(eb / (8.617e-5 * 40.0))
    return out


def dark_steps(et, eint, T, P=0.12, field=5e3, area=2.25e-6, md=MD):
    """Dark holes per pixel and day that climb Ev(Si) -> contact level -> Ec(film) in two steps (upper value of each step).

    et, eint: level and Ec(film) above Ev(Si), eV; 0 < et < eint, whether the level is normally filled or empty. Emission per crossing = kT/h exp(-E/kT) times
    the capture probability P (detailed balance). Electron step level -> Ec(film): barrier eint - et. Hole step level -> Ev(Si): barrier et; the holes
    waiting on the level cannot exceed the charge that cancels the applied field, eps F / q. Steady state: the slower step sets the rate."""
    kT = 8.617e-5 * T; n = 4.18e14 * md * kT; nu = 2.084e10 * T; c = P * nu * area * 86400
    return min(n * c * np.exp(-(eint - et) / kT), min(n, 11.7 * 8.854e-14 * field / 1.602e-19) * c * np.exp(-et / kT))


def t_max(et, eint, goal=1.39e-5, **kw):
    """Highest temperature (K) at which both paths meet the goal: over the full step eint, and through the level (None: no level in the gap)."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ifx')); import lowT
    direct = brentq(lambda t: lowT.phi_min(t, goal) - eint, 3, 300)
    if et is None or not 0 < et < eint:
        return direct
    return min(direct, brentq(lambda t: np.log(dark_steps(et, eint, t, **kw) / goal), 8, 300))



def t_defects(eint, P=1.0, **kw):
    """Highest temperature (K) for the dark goal with interface defects of the worst kind: a level at the worst height for that temperature, and every carrier that
    reaches the interface is caught (P = 1). Misfit rows of a relaxed film cannot be worse than this, whatever their density or energy. Returns (T, worst level)."""
    return min((t_max(e, eint, P=P, **kw), e) for e in np.linspace(0.02, eint - 0.02, 57))


def gap_gainsb(x):
    """Gap of Ga(x)In(1-x)Sb in eV at low temperature, relaxed (Vurgaftman et al. 2001). Its valence band moves by only 0.03 eV from InSb to GaSb."""
    return 0.235 * (1 - x) + 0.812 * x - 0.415 * x * (1 - x)


if __name__ == '__main__':
    print('s = %.1e (DK 6.6e8 eV/cm) ... %.1e cm/s (13e8)' % (speed(6.6e8), speed(13e8)))
    print('| level (eV) | vf (eV) | T | first crossing | with repeats | slow return | share back | lost, DK 6.6e8 | lost, DK 13e8 | escape at 40 K (s) |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for vf in (0.05, 0.19, 0.62):
        for eb in (0.09, 0.20, 0.31, 0.37):
            a, b = capture(eb, vf), capture(eb, vf, DK=13e8)
            print('| %.2f | %.2f | %.2f | %.3f | %.3f | %.3f | %.2f | %.2f | %.2f | %.1e |' % (eb, vf, a['T'], a['p1'], a['p1x'], a['p2'], a['back'], a['total'], b['total'], a['escape_s']))
    print('\nspread at level 0.37, vf 0.19: ' + ', '.join('%s: %.2f-%.2f' % (n, *[capture(0.37, 0.19, **{**k, 'DK': d})['total'] for d in (6.6e8, 13e8)]) for n, k in
          {'w 2 A': dict(w=2.0), 'w 8 A': dict(w=8.0), 'hole at 5 meV': dict(e_film=0.005), 'hole at 50 meV': dict(e_film=0.05), 'F 1 kV/cm': dict(F=1e3), 'F 7 kV/cm': dict(F=7e3), 'cools within 10 nm': dict(x0=1e-6)}.items()))
    print('\nhighest temperature (K) for the dark goal, contact level as a stepping stone\n| Ec(film) - Ev(Si) (eV) | no level | ' + ' | '.join('level %.2f' % e for e in (.05, .10, .12, .15, .17, .20)) + ' |\n|---|---|---|---|---|---|---|---|')
    for ei in (0.16, 0.20, 0.24, 0.30):
        print('| %.2f | %.0f | ' % (ei, t_max(None, ei)) + ' | '.join('%.0f' % t_max(e, ei) for e in (.05, .10, .12, .15, .17, .20)) + ' |')
    print('\ninterface defects, worst case (any density, any energy): highest temperature (K), P = 1 / P = 0.01\n| Ec(film) - Ev(Si) (eV) | no level | defects | worst level (eV) |\n|---|---|---|---|')
    for ei in (0.20, 0.31, 0.40):
        a, b = t_defects(ei), t_defects(ei, 0.01); print('| %.2f | %.0f | %.0f / %.0f | %.2f |' % (ei, t_max(None, ei), a[0], b[0], a[1]))
    print('\nGa(x)In(1-x)Sb on buried boron: highest temperature (K) for contact levels at +0.02 / +0.07 / +0.12 eV\n| x | gap (eV) | Ev(film) = 0 | -0.08 | -0.15 |\n|---|---|---|---|---|')
    for x in (0, 0.2, 0.4, 0.5, 0.6, 1):
        print('| %.1f | %.2f | ' % (x, gap_gainsb(x)) + ' | '.join(' / '.join('%.0f' % t_max(e, gap_gainsb(x) + ev) for e in (.02, .07, .12)) for ev in (0, -.08, -.15)) + ' |')
