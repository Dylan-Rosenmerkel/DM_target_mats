"""How close do the project's materials come to the best rate that any material could have?

    python sum_rule_bound.py        -> results/sum_rule_bound.json, figures/sum_rule_bound.png, .pdf

The electron-recoil rate contains the material only through the loss function W(q, w) = Im[-1/eps(q, w)] >= 0:

    R = K / rho_T  int dq q^3 |F(q)|^2  int dw W(q, w) eta(v_min(q, w))

At every momentum q two exact sum rules limit W:

    int dw W / w  =  (pi/2) (1 - 1/eps(q, 0))  <=  pi/2          causality (Kramers-Kronig), for eps(q, 0) >= 1
    int dw W w    =  (pi/2) w_p^2                                 electron number (f-sum rule), w_p^2 = 4 pi alpha n / m_e

The largest int W eta allowed by both is a linear program with two constraints. Its dual has a single free number:

    B(q) = min over a >= 0 of  a (pi/2) w_p^2 + b(a) (pi/2),   b(a) = max over w >= gap of  w (eta(w) - a w)

so the bound is exact, not an estimate, for the given halo. "Efficiency" is the computed rate divided by it. The idea goes back to
Lasenby and Prabhu, PRD 105, 095009 (2022), arXiv:2110.01587; a first-principles version is arXiv:2608.05282.

What is assumed: the mediator couples to the electron density (dark photon, or a scalar treated the same way), one electron leaves the
ground state at zero temperature, and eps(q, 0) >= 1. The number of electrons is that of the valence and shallow core shells, which is
all that dark matter below about 100 MeV can move.
"""

import json
import math
import pathlib
import sys

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / 'src'), str(REPO / 'exploration' / 'dft_studio')]
from dmtargets import constants as C  # noqa: E402
from dmtargets.dielectric import mermin  # noqa: E402
from dmtargets.halo import eta  # noqa: E402
from studio import dm  # noqa: E402

VMAX = C.vE + C.vesc
MASSES = np.geomspace(1e4, 1e8, 33)
MEDIATORS = {'heavy': lambda q: np.ones_like(q), 'light': lambda q: (dm.Q0 / q) ** 2}
# response package, electrons per formula unit that count, mass of the formula unit (u)
MATERIALS = {
    'Si': ('Si/darkelf_recipe/', 4, 28.085),
    'Ge': ('Ge/darkelf_recipe_k8/', 14, 72.63),
    'SrSn2As2': ('SrSn2As2/densek_wan/', 48, 474.88),
    'SrCd2Sb2': ('SrCd2Sb2/tb09_k886_r2z_ecut100/', 44, 555.96),
}
# Silicon doped until the donors overlap: a gas of n electrons per cm^3 in six valleys (density-of-states mass 0.32 m_e) in a
# medium with eps = 11.7. Damping hbar/tau from the measured mobility at that doping, about 100 cm^2/Vs.
DOPED = {'n-type Si, 1e20 per cm3': (1e20, 0.045)}


def plasma_energy(electrons, volume):
    """hbar w_p in eV for a number of electrons in a volume (A^3)."""
    return math.sqrt(4 * math.pi * C.alpha * electrons / volume * dm.HBARC_A**3 / C.m_e)


def doped_silicon(n, damping):
    """Response of the carrier gas in degenerate n-type silicon, in the format of studio.dm.load."""
    density = n / C.cm**3

    def W(q, w):
        eps = 11.7 + 6 * (mermin(q, w, density / 6, damping, m=0.32 * C.m_e) - 1)
        return np.maximum((-1 / eps).imag, 0)

    return {'W': W, 'gap': 1e-3, 'density': 2.329, 'w0': np.array([0.0, 1.1]), 'name': 'n-type Si'}


def reachable(r, m, F):
    """Share of the causality limit that lies where the dark matter can go: int dw W/w over v_min < v_max, in units of
    pi/2, averaged over momentum with the weight q^4 |F|^2 (per logarithm of q) of the rate."""
    q = momentum_grid(m, max(r['gap'], 1e-3))
    if q is None:
        return 0.0
    top = np.minimum(q * VMAX - q * q / (2 * m), r['w0'][-1])
    share = np.zeros(len(q))
    for i, (k, hi) in enumerate(zip(q, top)):
        if hi > r['gap']:
            w = np.geomspace(max(r['gap'], 1e-3), hi, 400)
            share[i] = np.trapezoid(r['W'](np.full(len(w), k), w), np.log(w)) / (math.pi / 2)
    weight = q**4 * F(q) ** 2 * best_response(m, q, 0.0, 1e3)
    return float(np.trapezoid(share * weight, np.log(q)) / np.trapezoid(weight, np.log(q)))


def momentum_grid(m, floor, n=220):
    """Momenta that can deposit at least `floor` eV, log-spaced; None when there are none."""
    s = (m * VMAX) ** 2 - 2 * m * floor
    if s <= 0:
        return None
    hi, lo = m * VMAX + math.sqrt(s), m * VMAX - math.sqrt(s)
    return np.geomspace(max(lo, hi * 1e-5), hi, n)


def best_response(m, q, gap, wp, nw=500, na=160):
    """B(q): the largest possible int dw W eta at each momentum, in eV times the unit of eta."""
    top = np.maximum(q * VMAX - q * q / (2 * m), gap * (1 + 1e-9))  # highest energy the kinematics allows
    x = np.linspace(0, 1, nw)
    w = (
        max(gap, 1e-6) * (top[:, None] / max(gap, 1e-6)) ** x
        if gap > 0
        else top[:, None] * np.maximum(x, 1e-4)
    )
    e = eta((w / q[:, None] + q[:, None] / (2 * m)).ravel()).reshape(w.shape)
    # the multiplier of the electron-number rule: from 0 (rule not binding) to where nothing is gained any more
    a_max = (e / w).max(axis=1)
    best = np.full(len(q), np.inf)
    for t in np.concatenate([[0], np.geomspace(1e-6, 1, na)]):
        a = t * a_max
        b = np.maximum((w * (e - a[:, None] * w)).max(axis=1), 0)
        best = np.minimum(best, a * wp**2 + b)
    return 0.5 * math.pi * best


def prefactor(m, density):
    """Events per kg and year for sigma = 1 cm^2, in front of the momentum integral."""
    rho = density * C.gram / C.cm**3
    return C.rho_chi * dm.CM2 / (m * rho * dm.mu(m) ** 2 * 8 * math.pi**2 * C.alpha) * C.kg * C.year


def bound(m, F, density, wp, gap=0.0):
    """Largest rate any material with this mass density, electron density and gap can have, per cm^2 of cross section."""
    q = momentum_grid(m, max(gap, 1e-3))
    if q is None:
        return 0.0
    return prefactor(m, density) * float(
        np.trapezoid(q**4 * F(q) ** 2 * best_response(m, q, gap, wp), np.log(q))
    )


def sum_rules(r, wp):
    """The two integrals of a tabulated loss function, relative to their limits, at a few momenta."""
    w = np.linspace(1e-3, r['w0'][-1], 6000)
    out = []
    for q in (1e3, 3e3, 6e3, 1.2e4):
        W = r['W'](np.full(len(w), q), w)
        out.append(
            {
                'q_keV': q / 1e3,
                'causality': float(np.trapezoid(W / w, w) / (math.pi / 2)),
                'electrons': float(np.trapezoid(W * w, w) / (math.pi / 2 * wp**2)),
            }
        )
    return out


def analyse(r, wp):
    """Rates, bounds and the causality share of one response for all masses and both mediators."""
    d = {'gap_eV': r['gap'], 'density_g_cm3': r['density'], 'plasma_eV': wp}
    for med, F in MEDIATORS.items():
        d[med] = {
            'rate': [dm.rate(r, m, F) for m in MASSES],
            'bound': [bound(m, F, r['density'], wp) for m in MASSES],
            'bound_with_gap': [bound(m, F, r['density'], wp, r['gap']) for m in MASSES],
            'reachable_share': [reachable(r, m, F) for m in MASSES],
        }
    return d


def draw(out):
    plt.rcParams.update(
        {'font.family': 'sans-serif', 'font.size': 9, 'axes.edgecolor': '#c3c2b7', 'text.color': '#0b0b0b'}
    )
    colors = ['#2a78d6', '#1baf7a', '#eda100', '#008300', '#4a3aa7']
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.6), sharey=True, layout='constrained')
    m = np.array(out['masses_eV'])
    for ax, med in zip(axes, ('light', 'heavy')):
        for (name, d), c in zip(out['materials'].items(), colors):
            y = np.array(d[med]['rate']) / np.array(d[med]['bound'])
            ok = y > 1e-7
            ax.loglog(m[ok] / 1e6, y[ok], color=c, lw=2, label=name)
        ax.axhline(1, color='#52514e', lw=1)
        ax.set(
            xlabel='Dark matter mass (MeV)',
            ylim=(1e-5, 2),
            xlim=(0.01, 100),
            title=f'{med.capitalize()} mediator',
        )
        ax.title.set_fontsize(10)
        ax.grid(color='#e1e0d9', lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(which='both', length=0, colors='#52514e')
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
    axes[0].set_ylabel('Rate / largest rate the sum rules allow')
    axes[0].text(0.012, 1.08, 'Sum-rule limit', va='bottom', fontsize=8, color='#52514e')
    fig.legend(
        *axes[0].get_legend_handles_labels(), loc='outside lower center', ncols=5, frameon=False, fontsize=8
    )
    for ext in ('png', 'pdf'):
        fig.savefig(HERE / f'figures/sum_rule_bound.{ext}', dpi=220)


def main():
    packages = {p['id']: p for p in dm.packages()}
    out = {'masses_eV': MASSES.tolist(), 'materials': {}}
    for name, (key, electrons, mass) in MATERIALS.items():
        r = dm.load(next(i for i in packages if key in i))
        wp = plasma_energy(electrons, mass * 1.66053907 / r['density'])
        out['materials'][name] = {**analyse(r, wp), 'sum_rules': sum_rules(r, wp)}
    for name, (n, damping) in DOPED.items():
        out['materials'][name] = analyse(
            doped_silicon(n, damping), plasma_energy(4, 28.085 * 1.66053907 / 2.329)
        )
    for name, d in out['materials'].items():
        print(f'{name}: gap {d["gap_eV"]:.3f} eV, plasma energy {d["plasma_eV"]:.1f} eV')
        for s in d.get('sum_rules', []):
            print(
                '   q = {q_keV:4.0f} keV: causality {causality:.3f}, electrons {electrons:.3f} of the limit'.format(
                    **s
                )
            )
        for med in MEDIATORS:
            for k in [int(np.argmin(abs(np.log(MASSES / m)))) for m in (3e4, 1e5, 1e6, 1e7)]:
                x = d[med]
                if x['rate'][k]:
                    print(
                        f'   {med} {MASSES[k]:.0e} eV: efficiency {x["rate"][k] / x["bound"][k]:.1e}, '
                        f'with its gap {x["rate"][k] / x["bound_with_gap"][k]:.1e}, '
                        f'reachable causality share {x["reachable_share"][k]:.1e}'
                    )
    (HERE / 'results/sum_rule_bound.json').write_text(json.dumps(out, indent=1) + '\n')
    draw(out)


if __name__ == '__main__':
    main()
