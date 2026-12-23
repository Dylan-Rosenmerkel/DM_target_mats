"""Results of the electron-phonon runs: coupling, Eliashberg function and critical temperature, with the checks that tell how far to trust them.

analysis.py calls sections(), trust() and tables(); the page calls neighbour() while its sliders move."""

import numpy as np

from . import eliashberg as E

MU = (0.10, 0.13)  # the usual range of the Coulomb pseudopotential


def choose(c):
    """Index of the width (of the Gaussian that replaces the Fermi surface) where the coupling changes least from one width to the next.

    Too narrow a width sees single k-points, too wide a one washes out the Fermi surface; between them lies a plateau."""
    lam = np.array([d['lam'] for d in c['direct']])
    turn = [np.ptp(lam[i - 1 : i + 2]) / max(lam[i], 1e-9) for i in range(1, len(lam) - 1)]
    return 1 + int(np.argmin(turn))


def spread(c, i):
    """Largest change of the coupling between 0.6 and 1.6 times the chosen width."""
    w = np.array(c['width_eV'])
    lam = np.array([d['lam'] for d in c['direct']])
    near = (w > 0.55 * w[i]) & (w < 1.65 * w[i])
    return float(np.abs(lam[near] - lam[i]).max())


def summary(c, i=None):
    """Everything that follows from the spectrum of one width."""
    i = choose(c) if i is None else int(i)
    w, a = c['spectra'][i]['w'], c['spectra'][i]['a2f']
    m = E.moments(w, a)
    x, y = E.clean(w, a)
    out = {'index': i, 'width_eV': c['width_eV'][i], 'dos': c['dos'][i], 'spread': spread(c, i), **m}
    out['direct'] = c['direct'][i]['lam']
    out['tc'] = {f'{mu:.2f}': E.tc(w, a, mu) for mu in MU}
    t = out['tc']['0.10']
    out['best'] = t['eliashberg'] or t['allen_dynes']
    out['gap'], out['ratio'], out['jump'] = E.gap(out['best'], m['w_log'] or 1.0)
    out['curve'] = {
        'w': x.round(4).tolist(),
        'a2f': y.round(5).tolist(),
        'lam': E.cumulative(w, a).round(5).tolist(),
    }
    mus = np.arange(0.06, 0.2401, 0.01)
    out['by_mu'] = [[round(float(v), 2), E.allen_dynes(m['lam'], m['w_log'], m['w_2'], v)] for v in mus]
    lowest = min(min(q['w']) for q in c['modes'])
    out['lowest_meV'] = float(lowest)
    out['widths'] = [
        [
            round(v, 3),
            round(d['lam'], 3),
            round(d['w_log'], 1),
            round(2 * n, 3),
            round(E.tc_of(*E.clean(q['w'], q['a2f']), 0.10), 2),
        ]
        for v, d, n, q in zip(c['width_eV'], c['direct'], c['dos'], c['spectra'])
    ]
    return out


def neighbour(q):
    """What a polarisable layer next to the superconductor does, by the published formula and as a causal response.

    q: w, a2f (meV); energy, strength, damping, high of the layer; mu; coulomb."""
    w, a = q['w'], q['a2f']
    mu = min(0.3, max(0.0, float(q.get('mu', 0.10))))
    near = E.Neighbour(q['energy'], q['strength'], q['damping'], q.get('high') or 1.0)
    coulomb = max(0.0, float(q.get('coulomb') or 0))
    x, y = E.clean(w, a)
    top = E.top_of(w, a)
    reach = max(top, near.zero if coulomb else 0)
    pull = E.by_response(w, a, near, coulomb)
    m = E.moments(*E.by_modulus(w, a, near))
    wide = np.linspace(x[0], max(1.1 * x[-1], 1.6 * near.zero), 600)
    full = np.interp(wide, x, y, right=0.0)
    causal = E.spectrum_by_response(wide, full, near, coulomb, blur=max(0.2, 0.004 * wide[-1]))[1]
    e = near.real(wide)
    return {
        'w': wide,
        'eps': [e.real, e.imag],
        'zero': near.zero,
        'static': near.static,
        'before': {**E.moments(w, a), **E.tc(w, a, mu), 'a2f': full},
        'formula': {
            **m,
            'allen_dynes': E.allen_dynes(m['lam'], m['w_log'], m['w_2'], mu),
            'a2f': full / abs(e) ** 2,
        },
        'causal': {
            'lam': float(pull(np.array([0.0]))[0]),
            'eliashberg': E.critical_temperature(pull, top, mu, reach) or None,
            'a2f': causal,
        },
        'coldest': E.coldest(reach),
    }


# ---------------------------------------------------------------- the page
def digits(x):
    """Two digits, three above 10: the theory is not better than that."""
    return float(f'{x:.2g}' if x < 10 else f'{x:.3g}')


def kelvin(t):
    """A temperature with sensible digits; very small ones are only bounds."""
    return '0' if not t else 'below 0.01' if t < 0.01 else f'{t:.2g}' if t < 1 else f'{t:.3g}'


def sections(job, r, extra):
    c = r.get('coupling')
    if not c:
        return []
    from .analysis import item

    s = extra['coupling'] = summary(c)
    lo, hi = (s['tc'][f'{mu:.2f}'] for mu in reversed(MU))
    best = [x['eliashberg'] or x['allen_dynes'] for x in (lo, hi)]
    I = [
        item(
            'Critical temperature',
            digits(best[1]),
            'K',
            f'Phonon-mediated, for a Coulomb pseudopotential of 0.10. With 0.13: {kelvin(best[0])} K',
            'tc',
        ),
        item(
            'Electron-phonon coupling',
            round(s['lam'], 2),
            '',
            f'Uncertain by about {s["spread"]:.2f} from the width of the Fermi surface. Below 0.4 weak, above 1 strong',
            'lam',
        ),
        item(
            'Typical phonon energy',
            s['w_log'],
            'meV',
            f'Logarithmic mean, {s["w_log"] / E.KB:.0f} K',
            'w_log',
        ),
        item(
            'States at the Fermi level',
            2 * s['dos'],
            'per eV and cell',
            'Both spins. Measured from the specific heat, it is larger by 1 + coupling',
        ),
    ]
    if s['best']:
        I += [
            item(
                'Superconducting gap',
                s['gap'],
                'meV',
                f'At zero temperature; 2 gap / kTc = {s["ratio"]:.2f} (weak coupling 3.53)',
            ),
            item('Jump of the specific heat', s['jump'], 'gamma Tc', 'Weak coupling 1.43'),
        ]
    return [
        {
            'id': 'coupling',
            'title': 'Superconductivity',
            'items': I,
            'note': 'Only pairing by phonons is included. Magnetic or purely electronic mechanisms, as in cuprates, are outside this theory.',
        }
    ]


def trust(job, r, extra, add):
    c, s = r.get('coupling'), extra.get('coupling')
    if not c or not s:
        return
    q = s['spread'] / max(s['lam'], 1e-9)
    add(
        'ok' if q < 0.05 else 'warn' if q < 0.2 else 'bad',
        'Fermi surface resolved',
        f'The coupling changes by {100 * q:.0f} % when the width of the Fermi surface is halved or raised by half.'
        + ('' if q < 0.05 else ' Use more k-points for the Fermi surface.'),
    )
    q = abs(s['direct'] / max(s['lam'], 1e-9) - 1)
    add(
        'ok' if q < 0.06 else 'warn' if q < 0.2 else 'bad',
        'Enough momenta',
        f'The sum over the computed momenta gives {s["direct"]:.3f}, the interpolated spectrum {s["lam"]:.3f}.'
        + ('' if q < 0.06 else ' Use a denser momentum grid.'),
    )
    if s['lowest_meV'] < -0.5:
        add(
            'bad',
            'The crystal is unstable',
            f'A vibration has the imaginary energy {-s["lowest_meV"]:.1f} meV i. Relax the crystal, or look for the distorted structure (a charge density wave). Unstable vibrations are left out of the coupling, so the critical temperature means nothing yet.',
        )
    if s['lam'] > 2:
        add(
            'warn',
            'Very strong coupling',
            'Above about 2 the crystal often distorts instead of superconducting, and the theory behind Tc becomes uncertain.',
        )
    if c.get('pressure_GPa') is not None:
        p = c['pressure_GPa']
        add(
            'ok' if abs(p) < 3 else 'warn',
            'Pressure in the cell',
            f'{p:.1f} GPa.'
            + (
                ''
                if abs(p) < 3
                else ' Relax the cell with this functional first, unless the pressure is intended.'
            ),
        )
    add(
        'info',
        'The Coulomb pseudopotential is not computed',
        'Values from 0.10 to 0.13 fit most simple metals. In a weak superconductor this choice alone can change Tc by a factor of two.',
    )


def tables(r, extra, row, T):
    c = r.get('coupling')
    if not c:
        return
    T['eliashberg_function'] = '\n'.join(
        [row('energy_meV', *[f'width_{w:.3f}_eV' for w in c['width_eV']])]
        + [row(*v) for v in zip(c['spectra'][0]['w'], *[s['a2f'] for s in c['spectra']])]
    )
    T['coupling_by_mode'] = '\n'.join(
        [
            row(
                'q1_cartesian',
                'q2',
                'q3',
                'weight',
                'mode',
                'energy_meV',
                *[f'lambda_width_{w:.3f}_eV' for w in c['width_eV']],
            )
        ]
        + [
            row(*m['q'], m['weight'], k + 1, e, *[x[k] for x in m['lam']])
            for m in c['modes']
            for k, e in enumerate(m['w'])
        ]
    )
