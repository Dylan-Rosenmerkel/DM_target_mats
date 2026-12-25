"""Exchange-correlation functionals that a person makes: a sum of library parts, a hybrid with another share of exact exchange, or exchange
from a formula. The record is checked here; engines/gpaw_own.py turns it into code.

    {"name": "PBE with half the correlation", "kind": "sum", "parts": [["GGA_X_PBE", 1], ["GGA_C_PBE", 0.5]]}
    {"name": "HSE for GaAs", "kind": "hybrid", "base": "HSE06", "fraction": 0.29}
    {"name": "My exchange", "kind": "formula", "formula": "1 + kappa - kappa/(1 + mu*s^2/kappa)",
     "params": [{"id": "kappa", "default": 0.804}, {"id": "mu", "default": 0.2195}], "correlation": "GGA_C_PBE"}"""

import math
import re

import numpy as np

from . import own
from .formula import FUNCTIONS, Formula, FormulaError

GROUP = 'Yours'
HYBRIDS = {
    'HSE06': {'part': 'HYB_GGA_XC_HSE06', 'range': 'at short range'},
    'PBE0': {'part': 'HYB_GGA_XC_PBEH', 'range': 'at every range'},
}
KNOWN = {  # enhancement factors to compare with: formula in s
    'PBE': '1 + 0.804 - 0.804/(1 + 0.2195149727645171*s^2/0.804)',
    'PBEsol': '1 + 0.804 - 0.804/(1 + 10/81*s^2/0.804)',
}
BOUND = 1.804  # above this value the energy can break the Lieb-Oxford bound
SMOOTH = tuple(f for f in FUNCTIONS if f != 'abs')
AVOID = 'Nobody else has tested it. Compare a few known lattice constants and gaps before you trust it.'


def _text(q, key, n):
    return ' '.join(str(q.get(key) or '').split())[:n]


def _number(x, what):
    try:
        x = float(x)
    except (TypeError, ValueError):
        x = math.nan
    if not math.isfinite(x):
        raise ValueError(f'{what} needs a number.')
    return x


def _part(name, kinds):
    from . import methods as M

    r = M.libxc().get(name)
    if r is None:
        raise ValueError(f'{name} is not in the libxc library.')
    if not r['usable']:
        raise ValueError(f'{name} is {r["why"]}.')
    if r['only']:
        raise ValueError(f'{name} has exact exchange. Choose "Share of exact exchange" to make a hybrid.')
    if r['kind'] not in kinds:
        raise ValueError(f'{name} is not a correlation functional.')
    return r


def define(q):
    """Check what a person filled in and return the record to store. Raises ValueError with the reason."""
    name, kind = re.sub(r'["\\]', '', _text(q, 'name', 60)), q.get('kind')  # the name stands in the scripts
    if not name:
        raise ValueError('Give it a name.')
    r = {'name': name, 'short': _text(q, 'short', 300), 'kind': kind}
    if kind == 'sum':
        parts = [(str(a), _number(w, f'The weight of {a}')) for a, w in q.get('parts') or [] if a]
        if not 1 <= len(parts) <= 6:
            raise ValueError('Choose between one and six parts.')
        if len({a for a, _ in parts}) < len(parts):
            raise ValueError('Every part can appear once. Change its weight instead.')
        for a, _ in parts:
            _part(a, ('X', 'C', 'XC'))
        if not any(w for _, w in parts):
            raise ValueError('At least one weight must differ from zero.')
        r['parts'] = [list(x) for x in parts]
    elif kind == 'hybrid':
        if q.get('base') not in HYBRIDS:
            raise ValueError('Start from HSE06 or PBE0.')
        a = _number(q.get('fraction'), 'The share of exact exchange')
        if not 0 < a <= 1:
            raise ValueError('The share of exact exchange lies between 0 and 1. HSE06 and PBE0 have 0.25.')
        r.update(base=q['base'], fraction=a)
    elif kind == 'formula':
        given = {x['id']: x.get('default') for x in q.get('params') or []}
        f = Formula(q.get('formula'))
        r.update(
            formula=f.text,
            params=[
                {'id': n, 'default': _number(given.get(n), f'{n} in the formula')}
                for n in f.names
                if n != 's'
            ],
            correlation=_part(str(q.get('correlation') or 'GGA_C_PBE'), ('C',))['id'],
        )
        if _part(r['correlation'], ('C',))['family'] not in ('LDA', 'GGA'):
            raise ValueError(
                f'{r["correlation"]} needs the kinetic-energy density. Choose an LDA or GGA correlation.'
            )
        enhancement(r)
    else:
        raise ValueError('Choose how the functional is made.')
    return r


def _factor(formula, params, s):
    """Enhancement factor and its slope on an array of s."""
    f = Formula(formula)
    if 'abs(' in f.python('') or any(n.startswith('_') for n in f.names):
        raise FormulaError(f'Use {", ".join(SMOOTH)} only: the slope of abs jumps.')
    y = f.complex(s=s + 1e-30j, **{x['id']: x['default'] for x in params}) * np.ones_like(s)
    return y.real, y.imag / 1e-30


def enhancement(r):
    """The curve F(s) of a formula with those of PBE and PBEsol, and how it does on the exact limits.

    Returns {s, curves: {name: values}, checks: [{ok, text}]}. Raises FormulaError when the formula cannot be used at all."""
    s = np.linspace(0, 5, 126)
    y, slope = _factor(r['formula'], r['params'], np.maximum(s, 1e-7))
    fine = _factor(
        r['formula'], r['params'], np.linspace(1e-7, 5, 4999)
    )  # a pole shows as a huge slope next to it
    far = _factor(r['formula'], r['params'], np.geomspace(5, 1e5, 40))
    if not all(np.all(np.isfinite(v)) for v in (y, slope, *fine, *far)) or np.abs(fine[1]).max() > 1e3:
        raise FormulaError('The factor is not a finite number for every s from 0 to very large values.')
    if abs(slope[0]) > 1e-3:
        raise FormulaError(
            'The factor has a slope at s = 0. The potential would be infinite wherever the density is flat. Use s only as s^2.'
        )
    near = _factor(r['formula'], r['params'], np.array([1e-3]))[0][0]
    mu, top = (near - y[0]) / 1e-6, max(y.max(), far[0].max())
    checks = [
        {
            'ok': bool(abs(y[0] - 1) < 1e-6),
            'text': f'F(0) = {y[0]:.4g}. '
            + (
                'A uniform electron gas is exact.'
                if abs(y[0] - 1) < 1e-6
                else 'It should be 1, or even a uniform electron gas is wrong.'
            ),
        },
        {
            'ok': bool(top <= BOUND + 1e-6),
            'text': f'Largest value {top:.4g}. '
            + (
                'The Lieb-Oxford bound holds for every density.'
                if top <= BOUND + 1e-6
                else f'Above {BOUND} the exchange energy of some densities is lower than nature allows.'
            ),
        },
        {
            'ok': bool(y.min() > 0 and far[0].min() >= 0),
            'text': 'Exchange lowers the energy everywhere.'
            if y.min() > 0 and far[0].min() >= 0
            else 'The factor becomes negative.',
        },
        {
            'ok': None,
            'text': f'Starts as 1 + {mu:.4g} s². PBE has 0.2195, made for atoms; PBEsol has 0.1235, exact for slowly varying densities and better for lattice constants.',
        },
    ]
    curves = {
        r['name'] or 'Yours': y,
        **{k: _factor(v, [], np.maximum(s, 1e-7))[0] for k, v in KNOWN.items()},
    }
    return {'s': s.tolist(), 'curves': {k: v.tolist() for k, v in curves.items()}, 'checks': checks}


def balance(r):
    """What the weights of a sum add up to: [{ok, text}]."""
    out = []
    for what, letters in (('exchange', ('X', 'XC')), ('correlation', ('C', 'XC'))):
        w = sum(w for a, w in r['parts'] if _part(a, ('X', 'C', 'XC'))['kind'] in letters)
        ok = abs(w - 1) < 1e-9
        out.append(
            {
                'ok': ok,
                'text': f'The {what} parts add up to {w:g}.'
                + ('' if ok else ' With 1 a uniform electron gas comes out right.'),
            }
        )
    return out


def check(q):
    """Look at an entry without storing it: {checks, s, curves} for the page."""
    r = define({**q, 'name': q.get('name') or 'Yours'})
    if r['kind'] == 'formula':
        return enhancement(r)
    return {'checks': balance(r) if r['kind'] == 'sum' else []}


def row(r):
    """A stored record in the form of the catalogue (methods.FUNCTIONALS)."""
    from . import methods as M

    base = {
        'id': r['id'],
        'name': r['name'],
        'group': GROUP,
        'year': None,
        'own': True,
        'definition': r,
        'cost': 1.5,
        'gpaw': 'OWN',
        'datasets': 'PBE',  # PAW datasets of GPAW; None: its own choice
        'qe': None,
        'builtin': None,
        'abinit': None,
        'vasp': None,
        'use': [],
        'avoid': [AVOID],
        'gap': 'depends',
        'lattice': 'depends',
        'ref': None,
    }
    if r['kind'] == 'hybrid':
        like, percent = M.get(M.FUNCTIONALS, r['base']), f'{100 * r["fraction"]:g} %'
        return {
            **base,
            'short': r['short']
            or f'{r["base"]} with {percent} exact exchange {HYBRIDS[r["base"]]["range"]}.',
            'cost': like['cost'],
            'gpaw': r['base'],
            'datasets': None,
            'qe': like['qe'],
            'builtin': f'{HYBRIDS[r["base"]]["part"]}(_beta={r["fraction"]!r})',
            'hybrid': True,
            'use': [
                'Setting the share so that the gap of a known crystal comes out right, then using it for alloys, defects or interfaces'
            ],
        }
    if r['kind'] == 'formula':
        return {
            **base,
            'short': r['short'] or f'Exchange factor F(s) = {r["formula"]}, correlation {r["correlation"]}.',
        }
    families = [M.libxc()[a]['family'] for a, _ in r['parts']]
    text = ' + '.join((f'{w:g} × ' if w != 1 else '') + a for a, w in r['parts'])
    return {
        **base,
        'short': r['short'] or text + '.',
        'builtin': '+'.join(f'{w!r}*{a}' for a, w in r['parts']),
        'cost': 1 + 0.2 * len(families) if 'MGGA' not in families else M.get(M.FUNCTIONALS, 'r2SCAN')['cost'],
        'qe': 'libxc' if library_parts(r) else None,
        'meta': 'MGGA' in families,
        'datasets': 'LDA' if set(families) == {'LDA'} else 'PBE',
    }


def library_parts(r):
    """The names of the parts, when the functional is one that Quantum ESPRESSO can take from libxc: one exchange and one correlation, or both
    in one, with weight 1. Otherwise None."""
    from . import methods as M

    if r['kind'] != 'sum' or any(w != 1 for _, w in r['parts']):
        return None
    try:
        return M.custom_check([a for a, _ in r['parts']])
    except ValueError:
        return None


def rows():
    return [row(r) for r in own.records('functional')]


def sentence(r):
    """What a methods section has to say about it: '... were described by' this."""
    if r['kind'] == 'hybrid':
        return f'the hybrid functional {r["base"]} with a share of {100 * r["fraction"]:g} % exact exchange in place of 25 %'
    if r['kind'] == 'sum':
        parts = [(f'{w:g} times ' if w != 1 else '') + a for a, w in r['parts']]
        return f'a sum of functionals of the libxc library: {" + ".join(parts)}'
    values = ', '.join(f'{x["id"]} = {x["default"]:g}' for x in r['params'])
    return (
        f'a gradient-corrected functional with the exchange enhancement factor F(s) = {r["formula"]}'
        + (f' ({values})' if values else '')
        + f' and the correlation {r["correlation"]}'
    )
