"""Can a neighbour whose dielectric function passes through zero raise the critical temperature of a phonon superconductor?

    python antishielding.py        -> results/antishielding.json, figures/antishielding.png, .pdf     (about two minutes)

Kempa and Naughton (arXiv 2408.03288) propose "resonant antishielding": the Eliashberg function of a superconductor is divided by
|eps(w)|^2, where eps is the dielectric function of its surroundings, for example a metal-organic framework. Near a zero of eps the
result is large. This script asks what the same surroundings do if they respond as a causal system.

The electrons see W(w) = v / (eps(w) + phi(w)): eps for the surroundings, phi for the lattice of the superconductor. To first order in phi
the lattice contributes -v phi / eps^2. This is a product of response functions, analytic in the upper half plane, so it is fixed by its values
at the imaginary frequencies i nu that enter the Eliashberg equations, and there

    eps(i nu) = 1 + (2/pi) Int dw  w Im eps(w) / (w^2 + nu^2)  >=  1        for every passive medium.

The attraction lambda(i nu) becomes lambda(i nu) / eps(i nu)^2: smaller at every frequency, resonance or not. |eps|^2 in place of eps^2 keeps
the enhanced part and drops the part of opposite sign that belongs to it.

Part 1 checks the statement on a model that can be solved exactly, without the expansion in phi. Part 2 applies both forms to computed
spectra of aluminium and MgB2. Part 3 adds what the argument leaves open: the surroundings can pair the electrons by their own vibration.
That attraction is C (1 - 1/eps(i nu)), C being the screened Coulomb coupling (density of states per spin x interaction). In a metal with
Thomas-Fermi screening C cannot exceed 1/2.
"""

import json
import pathlib
import sys

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
STUDIO = HERE.parent / 'dft_studio'
sys.path.insert(0, str(STUDIO))
from studio import eliashberg as E  # noqa: E402

MU = 0.10


def spectrum(name):
    """Computed alpha2F from one of the runs that come with DFT Studio: (energies in meV, alpha2F)."""
    from studio import superconductivity

    r = json.loads((STUDIO / 'examples' / name / 'results.json').read_text())
    c = superconductivity.summary(r['coupling'])['curve']
    return np.array(c['w']), np.array(c['a2f'])


# ---------------------------------------------------------------- part 1: two oscillators, solved exactly
def two_oscillators(phonon=30.0, share=0.05, width=0.3, near=None, wmax=400.0, n=80001):
    """Attraction by the lattice, from the exact W = 1 / (eps + phi) with a narrow lattice mode phi, in units of the bare interaction.

    Returns, at zero frequency: exact (with the surroundings), alone (without), causal (phi / eps^2 at w = 0) and formula: the integral
    (2/pi) Int dw Im[phi] / |eps|^2 / w."""
    near = near or E.Neighbour(phonon * 0.85, 1.0, 3.0)
    w = np.linspace(wmax / n, wmax, n)

    def phi(z):
        return share * phonon**2 / (phonon**2 - z**2 - 1j * width * z)

    eps = near.real(w)
    exact = 1 / eps - 1 / (eps + phi(w))  # what the lattice adds, sign turned so that attraction is positive
    out = {
        'alone': share / (1 + share),
        'exact': 1 / near.static - 1 / (near.static + share),
        'causal': share / near.static**2,
        'formula': float(2 / np.pi * np.trapezoid(phi(w).imag / abs(eps) ** 2 / w, w)),
        # the exact static value once more, from the spectrum at real energies: this is the Kramers-Kronig relation
        'exact_from_spectrum': float(2 / np.pi * np.trapezoid(exact.imag / w, w)),
    }
    nu = np.linspace(0, 10 * phonon, 400)
    e, p = near.imaginary(nu), share * phonon**2 / (phonon**2 + nu**2 + width * nu)
    out['largest_ratio_at_imaginary_frequency'] = float(((1 / e - 1 / (e + p)) / (p / (1 + p))).max())
    return out


# ---------------------------------------------------------------- part 2: computed spectra with a resonant neighbour
def scan(w, a, energies, strength=1.0, damping=(1.0, 3.0, 10.0)):
    """Critical temperatures (K) by the formula against the energy of the resonance, and the largest one of the causal form."""
    top = E.top_of(w, a)
    out = {'energy_meV': list(energies), 'strength': strength, 'formula': {}}
    for g in damping:
        out['formula'][f'{g:g}'] = [
            E.tc_of(*E.by_modulus(w, a, E.Neighbour(x, strength, g)), MU) for x in energies
        ]
    some = [E.Neighbour(x, strength, damping[0]) for x in list(energies)[::8]]
    out['causal_highest'] = max(E.critical_temperature(E.by_response(w, a, n), top, MU) for n in some)
    out['coldest'] = E.coldest(top)
    out['alone'] = E.critical_temperature(E.attraction(w, a), top, MU)
    return out


def slope(w, a, tc, n=24):
    """Change of the pairing eigenvalue at Tc with lambda(i nu_k), k = 0, 1, ...: positive means more attraction raises Tc."""
    top, pull = E.top_of(w, a), E.attraction(w, a)
    base = E._eigenvalue(tc, pull, MU, top, top)
    step, small = 2 * np.pi * E.KB * tc, 1e-4
    out = []
    for k in range(n):

        def more(nu, k=k):
            return pull(nu) + small * (abs(np.asarray(nu) / step - k) < 0.5)

        out.append((E._eigenvalue(tc, more, MU, top, top) - base) / small)
    return out


# ---------------------------------------------------------------- part 3: the neighbour as a second glue
def second_glue(w, a, energies, couplings, strength=0.05):
    """Relative change of Tc per unit of strength, for a weak resonance. Rows: Coulomb coupling; columns: energy of the resonance.
    None where Tc is too low for the direct solution (see eliashberg.coldest)."""
    top = E.top_of(w, a)
    out = []
    for c in couplings:
        row = []
        for x in energies:
            reach = max(top, 1.2 * x)
            alone = E.critical_temperature(E.attraction(w, a), top, MU, reach)
            pull = E.by_response(w, a, E.Neighbour(x, strength, 0.1 * x), c)
            t = E.critical_temperature(pull, top, MU, reach)
            row.append((t / alone - 1) / strength if t and alone else None)
        out.append(row)
    return out


def figure(spectra, S, energies, couplings, G):
    plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.6), constrained_layout=True)
    blue, orange, green, grey, ink = '#2a78d6', '#eb6834', '#1baf7a', '#6b6a65', '#52514e'
    w, a = spectra['MgB2']
    near = E.Neighbour(55.0, 1.0, 5.0)
    x = np.linspace(w[0], 110, 900)
    y = np.interp(x, w, a, right=0)
    ax[0].plot(x, y, color=grey, lw=1.8, label='alone')
    ax[0].plot(
        x, y / abs(near.real(x)) ** 2, color=orange, lw=1.8, label=r'formula: $\alpha^2F/|\epsilon|^2$'
    )
    ax[0].plot(
        x,
        E.spectrum_by_response(x, y, near, blur=0.5)[1],
        color=blue,
        lw=1.8,
        label=r'causal: Im$[D/\epsilon^2]/\pi$',
    )
    ax[0].axhline(0, color='#c9c8c2', lw=0.8, zorder=0)
    ax[0].set(xlabel='Energy (meV)', ylabel=r'$\alpha^2F$', title='MgB$_2$ next to a resonance at 55 meV')
    ax[0].legend(frameon=False, fontsize=8, loc='upper left')
    s = S['MgB2']
    for (g, row), col in zip(s['formula'].items(), (blue, orange, green)):
        ax[1].plot(s['energy_meV'], row, color=col, lw=1.8, label=f'formula, damping {g} meV')
    ax[1].axhline(s['alone'], color=grey, lw=1.8, ls='--')
    ax[1].text(s['energy_meV'][-1], s['alone'] * 1.12, 'alone', ha='right', color=ink, fontsize=8)
    low = max(s['causal_highest'], s['coldest'])
    ax[1].axhline(low, color=ink, lw=1.2, ls=':')
    ax[1].text(
        s['energy_meV'][-1],
        low * 1.12,
        f'causal: below {low:.2g} K at every energy',
        ha='right',
        color=ink,
        fontsize=8,
    )
    ax[1].set(
        xlabel='Energy of the resonance (meV)', ylabel='Critical temperature (K)', yscale='log', ylim=(1, 2e4)
    )
    ax[1].set_yticks([1, 10, 100, 1000], ['1', '10', '100', '1000'])
    ax[1].minorticks_off()
    ax[1].set_title('MgB$_2$, resonance of strength 1')
    ax[1].legend(frameon=False, fontsize=8, loc='upper right')
    for row, c, col in zip(G, couplings, (grey, green, orange, blue)):
        ax[2].plot(energies, row, color=col, lw=1.8, label=f'C = {c:g}')
    ax[2].axhline(0, color='#c9c8c2', lw=0.8, zorder=0)
    ax[2].set(
        xscale='log',
        ylim=(-6, 0.4),
        xlabel='Energy of the resonance (meV)',
        ylabel='Relative change of T$_c$ per unit of strength',
    )
    ax[2].set_title('MgB$_2$, pairing by the neighbour included')
    ax[2].legend(frameon=False, fontsize=8, loc='lower left', ncols=2)
    for kind in ('png', 'pdf'):
        fig.savefig(HERE / 'figures' / f'antishielding.{kind}', dpi=200)


def main():
    spectra = {'Al': spectrum('example-Al-tc'), 'MgB2': spectrum('example-MgB2-tc')}
    out = {'mu': MU}
    out['two_oscillators'] = {
        f'{g:g} meV': two_oscillators(near=E.Neighbour(25.5, 1.0, g)) for g in (3.0, 1.0, 0.3, 0.1)
    }
    out['alone'] = {k: {**E.moments(w, a), **E.tc(w, a, MU)} for k, (w, a) in spectra.items()}
    S = {
        'Al': scan(*spectra['Al'], np.arange(5.0, 60.1, 1.0).tolist()),
        'MgB2': scan(*spectra['MgB2'], np.arange(10.0, 150.1, 2.0).tolist()),
    }
    out['scan'] = S
    out['slope_of_Tc'] = {k: slope(w, a, S[k]['alone']) for k, (w, a) in spectra.items()}
    energies = np.geomspace(
        10, 500, 18
    ).tolist()  # higher ones need more frequencies than eliashberg.LARGEST at this Tc
    couplings = [0.0, 0.15, 0.3, 0.5]
    G = second_glue(*spectra['MgB2'], energies, couplings)
    out['second_glue'] = {
        'material': 'MgB2',
        'energy_meV': energies,
        'coulomb': couplings,
        'change_per_strength': G,
    }
    (HERE / 'results' / 'antishielding.json').write_text(json.dumps(out, indent=1))
    figure(spectra, S, energies, couplings, G)
    print(json.dumps({k: v for k, v in out.items() if k != 'scan'}, indent=1)[:6000])


if __name__ == '__main__':
    main()
