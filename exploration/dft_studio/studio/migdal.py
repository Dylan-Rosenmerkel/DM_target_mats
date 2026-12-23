"""Migdal effect: a nucleus that is struck shakes electrons loose, long before its own recoil could be seen.

A dark-matter particle gives the momentum q to a nucleus of mass M. The nucleus and its core electrons jump, and the outer electrons of the crystal
feel their field change. Second-order perturbation theory in the two interactions gives, for electronic energies w far above those of the lattice,

    amplitude = (1 / M w^2) q . <f| grad V |i> e^{iq.R}

with the screened field V of the ion. The step that needs the ion, [[e^{ik.R}, H], e^{iq.R}] = (k.q/M) e^{i(k+q).R}, holds for any potential that
binds it: the motion in the crystal enters only through the last factor, the ordinary scattering law of the nucleus, whose total strength is one.
So the rate needs neither a smallest recoil energy nor a phonon calculation. Per nucleus, with the mean over directions,

    dR/dw = n_x (s_n A^2 / 2 mu_n^2) (K(w) / M^2) int dq q^3 |F(q)|^2 eta(w/q + q/2 mu_xN),    K(w) = S(w) / (3 pi w^4)

and K v^2 is the chance dP/dw that a nucleus set moving with the speed v gives the energy w to the electrons. The job script
(engines/gpaw_migdal.py) computes S(w) from the matrix elements above. The formula in use since Knapen, Kozaczuk, Lin, PRL 127, 081805 (2021) adds
up |<f| e^{ikr} |i>|^2 over the momenta k instead; the job computes it too, for comparison.
Compounds: every kind of nucleus with its own mass and its own S(w), added up."""

import math

import numpy as np

from dmtargets import constants as C
from dmtargets.halo import eta

HARTREE = 27.211386245988
AMU = 931.49410242e6
NUCLEON = 938.918e6
RECOIL = 100.0  # eV: the nuclear recoil that pages and tables quote
SMOOTH = 0.4  # eV: the energies come from a finite set of k-points, so single bins mean nothing
FORMULA = 'Knapen, Kozaczuk and Lin (2021)'


def mass_number(element):
    from ase.data import atomic_masses, atomic_numbers

    return float(atomic_masses[atomic_numbers[element]])


def smooth(w, y, gap, width=SMOOTH):
    """y(w) spread over neighbouring energies, with nothing below the gap."""
    w = np.asarray(w, float)
    g = np.exp(-0.5 * ((w[:, None] - w[None]) / width) ** 2)
    full = g.sum(axis=1)
    full[: len(w) // 2] = (
        full.max()
    )  # below the first energy there is nothing; above the last one it is only unknown
    return np.where(w >= gap, g @ np.asarray(y, float) / full, 0.0)


def shake(x, gap, key='S', width=SMOOTH):
    """{element: K(w)} in 1/eV on the energies x['w'] of a job: chance per energy, divided by the squared speed (in units of c)."""
    w = np.array(x['w'])
    front = 1 / (3 * math.pi * (w / HARTREE) ** 4 * HARTREE * C.alpha**2)
    return {e: front * smooth(w, S, gap, width) for e, S in x[key].items()}


def speed2(element, recoil=RECOIL):
    """Squared speed of a nucleus with this kinetic energy (eV)."""
    return 2 * recoil / (mass_number(element) * AMU)


def source(job, r, width=SMOOTH):
    """What the Rate Lab needs from a finished run. width: of the smoothing, eV."""
    from . import structures as S

    x = r['migdal']
    at = S.from_dict(job['structure'])
    gap = (r['gap']['gap'] if r['gap']['gap'] > 0 else 0.0) + x['scissor']
    symbols = at.get_chemical_symbols()
    return {
        'migdal': True,
        'gap': gap,
        'w': np.array(x['w']),
        'K': shake(x, gap, width=width),
        'usual': shake(x, gap, 'usual', width),
        'atoms': {e: symbols.count(e) for e in dict.fromkeys(symbols)},
        'density': at.get_masses().sum() * 1.66053907 / at.get_volume(),
        'name': job['name'],
        'quality': 'Shake-off computed from the wave functions of this run, with the whole field of the ion.',
        'full': True,
    }


def falloff(q, q0, m_med):
    """|F(q)|^2 with F(q0) = 1. m_med: mass of the carrier of the force (eV), or the potential V(q) itself as a function."""
    if callable(m_med):
        return (m_med(q) / m_med(q0)) ** 2
    return np.ones_like(q) if m_med == math.inf else ((q0**2 + m_med**2) / (q**2 + m_med**2)) ** 2


def recoil_integral(m, M, w, m_med=math.inf, nq=240):
    """int dq q^3 |F(q)|^2 eta(v_min) for every electronic energy w; F(q0) = 1 at q0 = m v0. m_med: see falloff()."""
    u = m * M / (m + M)
    vm = C.vE + C.vesc
    w = np.asarray(w, float)
    out = np.zeros(len(w))
    inside = 1 - 2 * w / (u * vm**2)
    ok = inside > 0
    if not ok.any():
        return out
    root = np.sqrt(inside[ok])
    hi = u * vm * (1 + root)
    lo = 2 * u * w[ok] / hi  # the other root, without the loss of digits of 1 - root
    x = np.log(lo)[:, None] + np.linspace(0, 1, nq)[None] * np.log(hi / lo)[:, None]
    q = np.exp(x)
    F2 = falloff(q, m * C.v0, m_med)
    v = w[ok][:, None] / q + q / (2 * u)
    out[ok] = np.trapezoid(q**4 * F2 * eta(v.ravel()).reshape(q.shape), x, axis=1)
    return out


def spectrum(r, m, m_med=math.inf, sigma_n=1.0, key='K'):
    """(w, dR/dw in events/(kg year eV)) for the cross section per nucleon sigma_n (cm^2) at q0 = m v0. r: source()."""
    w, atoms = r['w'], r['atoms']
    cell = sum(n * mass_number(e) for e, n in atoms.items()) * AMU
    un = m * NUCLEON / (m + NUCLEON)
    y = sum(n * r[key][e] * recoil_integral(m, mass_number(e) * AMU, w, m_med) for e, n in atoms.items())
    return w, y / AMU**2 * C.rho_chi / (m * cell) * sigma_n * C.cm**2 / (2 * un**2) * C.kg * C.year


def rate(r, m, m_med=math.inf, sigma_n=1.0, emin=None, key='K'):
    """Events per kg and year above the electronic energy emin (eV)."""
    w, y = spectrum(r, m, m_med, sigma_n, key)
    return float(np.sum(y[w >= (emin or 0)]) * (w[1] - w[0]))


# ---------------------------------------------------------------- the page of a run
def chance(r, element, emin=None, key='K'):
    """Chance that a nucleus with the recoil energy RECOIL gives at least emin (eV) to the electrons."""
    w = r['w']
    return float(np.sum(r[key][element][w >= (emin or 0)]) * (w[1] - w[0]) * speed2(element))


def two_pairs(gap):
    """Energy (eV) from which on two electron-hole pairs are the usual outcome. Single electrons drown in the dark current of a detector."""
    from . import dm

    w = np.linspace(gap, 6 * gap + 5, 4000)
    return float(w[np.argmax(dm.pairs(w, gap) >= 2)])


def sections(job, r, extra):
    from .analysis import item

    if not r.get('migdal'):
        return []
    s = source(job, r)
    sharp, soft = (source(job, r, f * SMOOTH) for f in (0.5, 1.5))
    first = two_pairs(s['gap'])
    w = s['w']
    seen = (w >= s['gap']) & (w > 1)
    alone = len(s['atoms']) == 1
    out = {'recoil': RECOIL, 'gap': s['gap'], 'two': first, 'w': w[seen].tolist()}
    out.update({k: {} for k in ('curves', 'usual', 'factor', 'chance', 'loose')})
    I = []
    for e in s['atoms']:
        v2 = speed2(e)
        out['curves'][e] = (s['K'][e] * v2)[seen].tolist()
        out['usual'][e] = (s['usual'][e] * v2)[seen].tolist()
        p, p2 = chance(s, e), chance(s, e, first)
        out['chance'][e] = p
        out['factor'][e] = chance(s, e, first, 'usual') / p2
        out['loose'][e] = abs(chance(soft, e) - chance(sharp, e)) / p  # what the finite grid leaves open
        rare = f'1 time in {_thin(1 / p2)}'
        I.append(
            item(
                'A nucleus shakes electrons loose' if alone else f'{e} nucleus',
                f'1 time in {_thin(1 / p)}',
                '',
                f'when it recoils with {RECOIL:g} eV. Twice the recoil, twice the chance'
                if alone
                else f'shakes electrons loose at a recoil of {RECOIL:g} eV; {rare} with two or more electrons',
                'migdal',
            )
        )
        if alone:
            I.append(item('With two or more electrons', rare, '', f'at least {first:.1f} eV', 'migdal'))
    extra['migdal'] = out
    times = [f'{f:.1f} times as much' + ('' if alone else f' for {e}') for e, f in out['factor'].items()]
    return [
        {
            'id': 'migdal',
            'title': 'Migdal effect',
            'items': I,
            'note': f'For two or more electrons the published formula gives {" and ".join(times)}.',
        }
    ]


def _thin(x):
    """Two digits are all that these numbers deserve: 2190 -> '2 200'."""
    d = 10 ** max(0, math.floor(math.log10(x)) - 1)
    return f'{int(round(x / d) * d):,}'.replace(',', '\u202f')


def headline(x):
    """The answer in a few words, for lists."""
    parts = [_thin(1 / p) for p in x['chance'].values()]
    names = list(x['chance'])
    tail = f' at a recoil of {RECOIL:g} eV'
    if len(names) == 1:
        return f'electron shaken loose 1 time in {parts[0]}' + tail
    return 'electron shaken loose 1 time in ' + ', '.join(f'{n} ({e})' for e, n in zip(names, parts)) + tail


def trust(job, r, extra, add):
    x = extra.get('migdal')
    if not x:
        return
    m, p = r['migdal'], job['params']
    loose = max(x['loose'].values())
    add(
        'warn' if loose > 0.15 else 'ok',
        'Single electrons',
        f'Just above the gap a finite grid catches few transitions, and there the chance is largest: its total is uncertain by about {100 * loose:.0f} %. '
        'From two electrons up the grid matters little.',
        {
            'label': f'Repeat with {" × ".join(str(2 * (k // 2 + 1)) for k in p["kpts"])}',
            'params': {'kpts': [2 * (k // 2 + 1) for k in p['kpts']]},
        }
        if loose > 0.15
        else None,
    )
    add(
        'info',
        'Why the published formula gives something else',
        f'The formula of {FORMULA} adds up the momenta of the field one by one. Close to the nucleus their contributions largely cancel, '
        'and a sum of squares cannot show that. This run takes the field as a whole. An independent program agrees with it for silicon and diamond; the result has not been through peer review.',
    )
    top = max(m['w'])
    if m['top'] < top:
        add(
            'warn',
            'Highest energies',
            f'The bands reach {m["top"]:.0f} eV above the highest filled state, but the curve goes on to {top:.0f} eV. Its end is too low.',
        )
    if m['scissor'] > 0:
        add(
            'info',
            'Corrected gap',
            f'Every empty band was moved up by {m["scissor"]:.2f} eV to the true gap. The orbitals stay those of {p["functional"]}.',
        )
    if len(m['w']) and x['gap'] < 0.5:
        add(
            'warn',
            'Small gap',
            'The chance falls with the fourth power of the energy, so the lowest energies decide. There a coarse grid and the vibrations of the crystal (tens of meV) both matter: trust the numbers from about 1 eV upwards.',
        )
    add(
        'info',
        'What is left out',
        'Electrons knocked out of the frozen core, exchange and correlation in the screening, and the attraction between electron and hole. The nucleus may be bound in the crystal: that changes nothing at these energies.',
    )


def tables(row, T, extra):
    x = extra.get('migdal')
    if x:
        E = list(x['curves'])
        T['migdal'] = '\n'.join(
            [
                ','.join(
                    ['energy_eV'] + [f'{e}_per_eV' for e in E] + [f'{e}_published_formula_per_eV' for e in E]
                )
            ]
            + [row(w, *(x[k][e][i] for k in ('curves', 'usual') for e in E)) for i, w in enumerate(x['w'])]
        )
