"""Interactions of dark matter that a person writes down: a formula for the strength of the force, and the parameters in it.

A slow particle that hands over the momentum q feels a target through a potential V(q). For two particles and a force carrier of mass M it is
g1 g2 / (q^2 + M^2) in natural units (1/eV^2), and every model of the Rate Lab that acts on a density is of this kind. The formula gives V(q),
and everything else follows:

    electrons   s_e = mu^2 |V(q0)|^2 / pi  at q0 = alpha m_e,      F(q) = V(q) / V(q0)
    nuclei      s_n = mu_n^2 |V(q0)|^2 / pi  at q0 = m v0, for one proton or neutron, both alike
    absorption  the formula is the strength k(w) relative to light: R = (rho / rho_T) k^2 W(w), or k^2 Im eps(w) without screening

What acts on spins or currents is refused: no response that Studio computes contains them."""

import math
import re

import numpy as np

from dmtargets import constants as C

from . import own
from .formula import Formula, FormulaError

CHARGE = math.sqrt(4 * math.pi * C.alpha)  # of the electron, natural units
UNITS = {  # what a parameter can be given in: (power of eV, value in natural units)
    '': (0, 1.0),
    'eV': (1, 1.0),
    'keV': (1, 1e3),
    'MeV': (1, 1e6),
    'GeV': (1, 1e9),
    '1/eV': (-1, 1.0),
    '1/GeV': (-1, 1e-9),
    '1/GeV^2': (-2, 1e-18),
    'e cm': (-1, CHARGE * C.cm),
}
CONSTANTS = {  # name: (value, power of eV, what it is)
    'alpha': (C.alpha, 0, 'fine-structure constant, 1/137'),
    'e': (CHARGE, 0, 'charge of the electron, 0.303 in natural units'),
    'm_e': (C.m_e, 1, 'mass of the electron, 511 keV'),
    'm_n': (938.918e6, 1, 'mass of a nucleon, 939 MeV'),
    'pi': (math.pi, 0, '3.1416'),
}
CHANNELS = {  # variable of the formula, power of eV that the formula must have
    'electron': ('q', -2),
    'migdal': ('q', -2),
    'phonon': ('q', -2),
    'absorption': ('w', 0),
}
VARIABLES = {
    'q': 'momentum handed over (eV)',
    'w': 'energy handed over, equal to the mass (eV)',
    'm': 'mass of the dark matter (eV)',
}
ACTS = {
    'density': 'The density or the charge of the electrons or nuclei',
    'spin': 'Spins or currents',
}
GREEK = dict(
    zip(
        'alpha beta gamma delta epsilon eps kappa lambda mu nu rho sigma tau phi chi psi omega Gamma Delta Lambda Sigma Phi Omega'.split(),
        'α β γ δ ε ε κ λ μ ν ρ σ τ φ χ ψ ω Γ Δ Λ Σ Φ Ω'.split(),
    )
)
REFUSED = (
    'Forces on spins and currents (axial, pseudoscalar, magnetic dipole, anapole) need a response that no calculation in Studio gives: the '
    'loss function describes how the density answers. A rate from it would look fine and be wrong.'
)


def models():
    return [present(r) for r in own.records('model')]


def pretty(formula):
    """A formula as it is written on paper: 'g_chi*g_e/q**2' -> 'g_χ g_e/q^2'."""

    def greek(m):
        return GREEK.get(m[0], m[0])

    return re.sub(r'[A-Za-z]+', greek, formula.replace('**', '^').replace('*', ' '))


def present(r):
    """A stored record in the form of the built-in models (dm.MODELS)."""

    def unit(x):
        return f' ({x["unit"]})' if x.get('unit') else ''

    return dict(
        r,
        tex=r.get('tex') or ('k(w) = ' if r['channel'] == 'absorption' else 'V(q) = ') + pretty(r['formula']),
        params=[dict(x, name=(x.get('label') or x['id']) + unit(x)) for x in r['params']],
        sigma={
            'electron': 'σ̄_e = μ² V(q₀)² / π,   F(q) = V(q) / V(q₀),   q₀ = α m_e',
            'absorption': 'R = (ρ_χ/ρ_T) k² ' + ('Im ε(ω = m)' if r.get('bare') else 'W(q→0, ω = m)'),
        }.get(r['channel'], 'σ̄_n = μ_n² V(q₀)² / π at q₀ = m v₀, the same for protons and neutrons'),
        screened='The electrons rearrange around the disturbance and screen it; the loss function contains that.'
        if not r.get('bare')
        else 'Taken as not screened: the rate uses Im ε in place of the loss function.',
    )


def names(channel):
    """What a formula may contain without being asked for: {name: explanation}."""
    return {
        **{x: VARIABLES[x] for x in (CHANNELS[channel][0], 'm')},
        **{k: v[2] for k, v in CONSTANTS.items()},
    }


def read(formula, channel):
    """The parameters in a formula: [{id, unit, default}] with a guess for the unit from the name."""
    f = Formula(formula)
    known = names(channel)

    def guess(n):
        return 'eV' if n[:1] in 'mMΛ' or n.lower().startswith('lambda') else ''

    return [
        {'id': n, 'unit': guess(n), 'default': 1e6 if guess(n) else 1e-3} for n in f.names if n not in known
    ]


def model(q):
    """Check what a person filled in and return the record to store. Raises ValueError with the reason."""
    channel = q.get('channel')
    if channel not in CHANNELS:
        raise ValueError('Choose what the dark matter does.')
    if q.get('acts', 'density') != 'density':
        raise ValueError(REFUSED)
    name = ' '.join(str(q.get('name') or '').split())[:60]
    if not name:
        raise ValueError('Give it a name.')
    given = {x['id']: x for x in q.get('params') or []}
    params = []
    for x in read(q.get('formula'), channel):
        y = given.get(x['id'], x)
        unit = y.get('unit') or ''
        if unit not in UNITS:
            raise ValueError(f'{unit} is not a unit that can be used here.')
        try:
            value = float(y.get('default'))
        except (TypeError, ValueError):
            raise ValueError(f'{x["id"]} needs a value to start with.') from None
        if not math.isfinite(value):
            raise ValueError(f'{x["id"]} needs a value to start with.')
        params.append(
            {
                'id': x['id'],
                'label': ' '.join(str(y.get('label') or '').split())[:60] or x['id'],
                'unit': unit,
                'default': value,
                'log': value > 0 and not 0.05 < value < 50,
            }
        )
    r = {
        'name': name,
        'channel': channel,
        'plain': ' '.join(str(q.get('plain') or '').split())[:400] or 'Your own interaction.',
        'tex': ' '.join(str(q.get('tex') or '').split())[:300],
        'formula': Formula(q['formula']).text,
        'params': params,
        'bare': channel == 'absorption' and bool(q.get('bare')),
    }
    check(r)
    return r


def check(r):
    """Units and size of the formula with the default values."""
    variable, wanted = CHANNELS[r['channel']]
    units = {variable: 1, 'm': 1}
    units.update({k: v[1] for k, v in CONSTANTS.items()})
    units.update({x['id']: UNITS[x['unit']][0] for x in r['params']})
    power = Formula(r['formula']).power(units)
    if power != wanted:
        have = 'no unit' if power == 0 else f'the unit eV^{power}'
        raise FormulaError(
            f'The formula has {have}, '
            + (
                'but the strength k(w) is a pure number.'
                if wanted == 0
                else 'but V(q) needs eV^-2, like g1*g2/(q^2 + M^2).'
            )
            + ' Look at the units of the parameters.'
        )
    p = {x['id']: x['default'] for x in r['params']}
    y = strength(r, p)(np.geomspace(1.0, 1e6, 60), 1e7)
    if not np.all(np.isfinite(y)):
        raise FormulaError(
            'With these values the formula is not a finite number everywhere between 1 eV and 1 MeV.'
        )
    if not np.any(y):
        raise FormulaError('With these values the formula is zero.')
    if r['channel'] == 'electron':
        q0 = C.alpha * C.m_e
        around = np.abs(strength(r, p)(q0 * np.array([0.9, 1.0, 1.1]), 1e7))
        if around[1] < 1e-6 * around.max():
            raise FormulaError(
                'The formula is zero at q = 3.7 keV. The cross section is counted from the strength there, so it would be zero for every rate.'
            )


def strength(r, p):
    """The formula as a function (q or w, mass) in natural units. p: the parameters in the units that the person chose."""
    f, variable = Formula(r['formula']), CHANNELS[r['channel']][0]
    fixed = {k: v[0] for k, v in CONSTANTS.items()}
    fixed.update({x['id']: float(p.get(x['id'], x['default'])) * UNITS[x['unit']][1] for x in r['params']})

    def value(x, m):
        x = np.asarray(x, float)
        return np.broadcast_to(f(**{**fixed, 'm': m, variable: x}), np.broadcast_shapes(x.shape, np.shape(m)))

    return value


def character(r, p=None):
    """What the formula does, in words: how the force changes with momentum."""
    if r['channel'] == 'absorption':
        return ''
    V = strength(r, p or {x['id']: x['default'] for x in r['params']})
    q0 = C.alpha * C.m_e
    a, b = V(np.array([q0 * 0.9, q0 * 1.1]), 1e7)
    if a * b < 0:
        return 'Around q = 3.7 keV the strength changes its sign.'
    a, b = abs(a), abs(b)
    slope = float(np.log(b / a) / np.log(1.1 / 0.9)) if a > 0 and b > 0 else 0.0
    if abs(slope) < 0.1:
        return 'Around q = 3.7 keV the strength does not depend on the momentum: a force of short range, from a heavy carrier.'
    way = 'falls' if slope < 0 else 'grows'
    long = ' A force of long range, from a light carrier.' if abs(slope + 2) < 0.15 else ''
    return f'Around q = 3.7 keV the strength {way} as q^{{{round(slope, 1):g}}}.{long}'


def check_for_page(q):
    """The parameters found in a formula, what the force looks like, and what is still wrong: {params, error, text}. For the form, while typing."""
    if q.get('acts', 'density') != 'density':
        return {'params': [], 'error': REFUSED}
    found = read(q.get('formula'), q.get('channel'))
    given = {x['id']: x for x in q.get('params') or []}
    params = [
        {**x, **{k: v for k, v in given.get(x['id'], {}).items() if v not in (None, '')}} for x in found
    ]
    try:
        r = model({**q, 'name': q.get('name') or 'Yours', 'params': params})
    except ValueError as e:
        return {'params': params, 'error': str(e)}
    out = {'params': params, 'error': None, 'text': character(r)}
    if r['channel'] != 'absorption':
        q0 = C.alpha * C.m_e
        x = np.geomspace(q0 / 100, q0 * 100, 121)
        V = np.abs(strength(r, {p['id']: p['default'] for p in r['params']})(x, 1e7))
        out['curve'] = {'q': x.tolist(), 'F': (V / V[60]).tolist()}
    return out
