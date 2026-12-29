"""Germanium with 12.5 % tin as absorber: dark current from inside the film, holes collected, dark-photon reach, and how much n-type doping it stands.

Assumed (no calculation of ours): gap 0.50 eV, direct, at low temperature; absorption of a direct edge with germanium's strength, 1.9e4 sqrt(E - gap) / E per cm; refractive index 4.2; masses 0.04 (electron, at Gamma)
and 0.30 (hole); hole mobility 500 cm2/Vs at 50 K; lifetime 0.1 to 10 ns (relaxed films on silicon: below 1 ns so far). Dark-current formulas: film_budget.py. Reach: cufes2_reach.py.
As grown the films are p-type (vacancies, 1e16 to 1e17 per cm3): with its valence top level with silicon's such a film pours holes into the silicon, so it must be doped n-type.
Filling: n electrons fill the light band up to (3 pi^2 n)^(2/3) hbar^2 / 2m (1 + m / m_h) above the edge and block absorption there.
python scripts/gesn_film.py    -> results/gesn_film.md"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import contact_capture as K  # noqa: E402
import cufes2_reach as R  # noqa: E402
import film_budget as B  # noqa: E402

GAP, N0, ME, MH, MU = .50, 4.2, .04, .30, 500.
Q = R.Q


def filling(n):
    """Shift of the absorption edge (eV) with n electrons per cm3 in the light band."""
    return 3.81e-16 * (3 * np.pi ** 2 * n) ** (2 / 3) / ME * (1 + ME / MH)


def eps(w, gap=GAP, n=0.):
    a = np.where(w > gap + filling(n), 1.9e4 * np.sqrt(np.maximum(w - gap, 0)) / w, 0.); return N0 ** 2 + 1j * a * N0 * Q.C.hbarc_eVcm / w


def ni(T, gap=GAP):
    return 2.51e19 * (ME * MH) ** .75 * (T / 300) ** 1.5 * np.exp(-gap / (2 * B.KB * T))


def with_gesn(f, *a, **k):
    """A film_budget function with the numbers of this film."""
    old = B.ni; B.ni = ni
    try:
        return f(*a, **k)
    finally:
        B.ni = old


def table():
    e = eps(Q.w, n=1e17); L = [f'Doping 1e17 / 1e18 per cm3 moves the absorption edge up by {1e3 * filling(1e17):.0f} / {1e3 * filling(1e18):.0f} meV: keep it near 1e17.', '',
        '| film | lifetime | film alone meets the dark goal below (depleted / n-type 1e17) | holes collected at 50 K | gain at 0.6 / 0.8 / 1.0 eV | best gain (at eV) |', '|---|---|---|---|---|---|']
    for name, d, layer in (('flat 1 um', 1., 1.), ('flat 3 um', 3., 3.), ('0.2 um on trench walls (50 um deep, every 2 um)', 10., .2)):
        for tau in (1e-10, 1e-9, 1e-8):
            c = float(B.collected(layer * 1e-4, 50, tau, MU)); G = R.gain(c * R.strength(Q.w, e, d, layer))[0]; i = int(np.nanargmax(G)); t = d * 1e-4
            a, b = with_gesn(B.t_max, B.depleted, t, tau, GAP), with_gesn(B.t_max, B.ntype, t, tau, 1e17, GAP, MU)
            L.append(f'| {name} | {tau * 1e9:g} ns | {a:.0f} / {b:.0f} K | {100 * c:.0f} % | ' + ' / '.join(f'x{np.interp(x, Q.w, G):.1f}' for x in (.6, .8, 1.)) + f' | x{G[i]:.1f} ({Q.w[i]:.2f}) |')
    L += ['', f'Contact (level +0.08 to +0.12 eV, conduction band at 0.47 eV): {K.t_max(.12, .47):.0f} to {K.t_max(.08, .47):.0f} K; with the worst possible interface defects {K.t_defects(.47)[0]:.0f} K.']
    return '\n'.join(L) + '\n'


if __name__ == '__main__':
    t = '# Germanium-tin film as absorber (scripts/gesn_film.py)\n\ngain = existing limit / projected limit in kappa, one CCD-year, as in cufes2_reach.md\n\n' + table(); open(os.path.join(HERE, '..', 'results', 'gesn_film.md'), 'w').write(t); print(t)
