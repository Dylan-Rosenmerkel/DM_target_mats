"""Structures for a compound of which only the formula is known.

Every structure type on the shelf with the same ratio of elements is a candidate. The elements are exchanged for the wanted ones, so that each
replaces the one it resembles most, and the cell is scaled to the volume the atoms need. These are starting points: relaxing them and comparing
the energies ranks them, but only among the types that were tried."""

import itertools
import json
import math
import re
from collections import Counter
from functools import lru_cache

from ase.data import atomic_numbers, covalent_radii
from ase.formula import Formula

from . import library
from . import structures as S
from .files import data

ELEMENTS = data('elements')  # symbol: [electronegativity, Mendeleev number]
LARGEST = 40  # atoms in the primitive cell of a candidate
SAME = 1e-2  # A: how exactly atoms must sit to count as a symmetric arrangement


def parse(text):
    """{element: number} of a formula, divided by the common factor. Raises ValueError with a sentence the user can act on."""
    text = (text or '').strip().replace(' ', '')
    for a, b in zip('₀₁₂₃₄₅₆₇₈₉', '0123456789'):
        text = text.replace(a, b)
    try:
        n = {e: k for e, k in Formula(text).count().items() if k}
    except (ValueError, KeyError) as e:
        raise ValueError(f'"{text}" is not a formula. Write it like SrSn2As2 or Ba2YCu3O7.') from e
    strange = [e for e in n if e not in ELEMENTS or e not in atomic_numbers]
    if not n or strange:
        raise ValueError(
            f'Unknown element {", ".join(strange)}.' if strange else 'Type a formula, like SrSn2As2.'
        )
    g = math.gcd(*n.values())
    return {e: k // g for e, k in n.items()}


def unlike(a, b):
    """How different two elements are as building blocks of a crystal: 0 for the same, about 1 for neighbours that rarely replace each other."""
    if a == b:
        return 0.0
    (xa, ma), (xb, mb) = ELEMENTS[a], ELEMENTS[b]
    dx = abs((xa or 2.0) - (xb or 2.0))
    dr = abs(math.log(covalent_radii[atomic_numbers[a]] / covalent_radii[atomic_numbers[b]]))
    return abs(ma - mb) / 20 + dx + 2 * dr


@lru_cache(maxsize=2048)
def _template(i):
    """What a shelf entry looks like as a structure type: (type, primitive cell, numbers per formula), or None if it cannot serve as one."""
    r = library.get(i)
    at = S.from_dict(r)
    if S.spglib is None or len(at) > 400:
        return None
    at = S.primitive(at)
    if len(at) > LARGEST:
        return None
    d = S.spglib.get_symmetry_dataset((at.cell[:], at.get_scaled_positions(), at.numbers), symprec=SAME)
    if d is None:
        return None
    sy = at.get_chemical_symbols()
    letters = {e: ''.join(sorted(w for w, x in zip(d.wyckoffs, sy) if x == e)) for e in set(sy)}
    return (d.number, tuple(sorted(letters.values()))), at, d.international


def _ratio(count):
    g = math.gcd(*count.values())
    return tuple(sorted(v // g for v in count.values()))


def _size(symbols):
    """Room the atoms need, up to a common factor."""
    return sum(covalent_radii[atomic_numbers[e]] ** 3 for e in symbols)


def templates(want):
    """Shelf entries with the same ratio of elements: [(record, type, structure, symbol of the space group)]."""
    out = []
    for r in library.everything():
        if r.get('source') in ('molecular', 'porous') or not r.get('formula'):
            continue
        try:
            if _ratio(Formula(r['formula']).count()) != _ratio(want):
                continue
            t = _template(r['id'])
        except (ValueError, KeyError, S.StructureError):
            continue
        if t:
            out.append((r, *t))
    return out


def label(formula, record, symbol):
    """What to call a candidate: after its type when that has a name of its own, else after the compound it is copied from."""
    kind = record.get('proto_name') or ''
    if kind and not kind.startswith(('AFLOW', 'Project')):
        kind = re.split(r' \(|[,;]| A\d* B| A\d* \(', kind)[0].removesuffix(f' {formula}')
        try:
            parse(kind)
        except ValueError:
            return f'{formula}, {re.sub("^[A-Z][a-z]+(?![A-Za-z0-9])", lambda m: m[0].lower(), kind)}'
        return f'{formula}, {kind} type'
    symbol = re.sub(r'_(\d)', lambda m: '₀₁₂₃₄₅₆₇₈₉'[int(m[1])], symbol)
    like = record['formula']
    return f'{formula}, {symbol}' if like == formula else f'{formula} like {like}, {symbol}'


def propose(text, most=8, hide=()):
    """The structure types that suit a formula best, most similar first.

    One entry for each type, with the elements placed in the most similar way: {label, name, like, id, type, spacegroup, sg_symbol, unlike, natoms,
    volume (A^3 per atom), structure}. hide: formulas that must not serve as a type, for testing."""
    want = parse(text)
    formula = S.write_formula([e for e, n in want.items() for _ in range(n)])
    best = {}
    for r, kind, at, symbol in templates(want):
        if S.write_formula(at.get_chemical_symbols(), True) in hide:
            continue
        n = Counter(at.get_chemical_symbols())
        g = math.gcd(*n.values())
        have = {e: k // g for e, k in n.items()}
        for p in itertools.permutations(want):
            if any(have[a] != want[b] for a, b in zip(have, p)):
                continue
            d = sum(have[a] * unlike(a, b) for a, b in zip(have, p)) / sum(want.values())
            if kind not in best or d < best[kind]['unlike']:
                best[kind] = {'unlike': d, 'record': r, 'at': at, 'map': dict(zip(have, p)), 'symbol': symbol}
    out = []
    for kind, c in sorted(best.items(), key=lambda x: x[1]['unlike'])[:most]:
        at = c['at'].copy()
        room = _size(at.get_chemical_symbols())
        at.set_chemical_symbols([c['map'][e] for e in at.get_chemical_symbols()])
        scale = (_size(at.get_chemical_symbols()) / room) ** (1 / 3)
        at.set_cell(at.cell[:] * scale, scale_atoms=True)
        r = c['record']
        out.append(
            {
                'label': label(formula, r, c['symbol']),
                'name': r.get('proto_name') or r['name'],
                'like': r['formula'],
                'id': r['id'],
                'type': kind,
                'spacegroup': kind[0],
                'sg_symbol': c['symbol'],
                'unlike': float(c['unlike']),
                'natoms': len(at),
                'volume': float(at.get_volume() / len(at)),
                'structure': S.to_dict(at),
            }
        )
    names = Counter(c['label'] for c in out)
    for c in out:
        if names[c['label']] > 1:
            c['label'] += f', {c["natoms"]} atoms'
    return out


# ---------------------------------------------------------------- which one has the lowest energy
def method(candidates, engine='gpaw'):
    """One functional for all, since energies of different functionals cannot be compared: with dispersion when a type has layers."""
    from . import advisor

    layered = any(
        advisor.character(S.from_dict(c['structure']))[0] in ('layered', 'molecular') for c in candidates
    )
    return {'functional': 'PBE+D3' if layered else 'PBE', 'engine': engine}


def request(q):
    """The question for workflow.screen: relax atoms and cell of every candidate with the same method."""
    found = q['candidates']
    return {
        'goal': 'relax',
        'quality': q.get('quality', 'quick'),
        'materials': [{'name': c.get('label') or c['name'], 'structure': c['structure']} for c in found],
        'fixed': method(found),
        'computed': True,
        'title': f'Structures of {q["formula"]}',
        'cores': q.get('cores'),
    }


def ranking(jobs):
    """Finished relaxations of one compound, lowest energy first, or None when there are fewer than two that can be compared.

    jobs: [(job, results)]. Energies count per atom, relative to the lowest."""
    rows = {}
    for j, r in jobs:
        if (
            j['goal'] != 'relax'
            or not r.get('converged')
            or r.get('energy_eV') is None
            or not (r.get('relax') or {}).get('frames')
        ):
            continue
        p = j['params']
        sy = [a[0] for a in j['structure']['atoms']]
        way = (
            S.write_formula(sorted(sy), True),
            j['engine'],
            p['functional'],
            p.get('xc'),
            p.get('ecut'),
            json.dumps(p.get('U') or {}),
        )
        rows.setdefault(way, []).append((j, r, len(sy)))
    rows = max(rows.values(), key=len, default=[])
    if len(rows) < 2:
        return None
    out = []
    for j, r, n in rows:
        f = r['relax']['frames'][-1]
        at = S.from_dict(
            {'cell': f['cell'], 'atoms': [[a[0], *x] for a, x in zip(j['structure']['atoms'], f['pos'])]}
        )
        d = S.spglib and S.spglib.get_symmetry_dataset(
            (at.cell[:], at.get_scaled_positions(), at.numbers), symprec=0.05
        )
        out.append(
            {
                'job': j['id'],
                'name': j.get('step_label') or j['name'],
                'energy': r['energy_eV'] / n,
                'volume': float(at.get_volume() / n),
                'sg_symbol': d.international if d else None,
            }
        )
    out.sort(key=lambda x: x['energy'])
    for k, x in enumerate(out):
        x['above'] = 1000 * (x['energy'] - out[0]['energy'])
        x['same_as'] = next(
            (
                y['name']
                for y in out[:k]
                if y['sg_symbol'] == x['sg_symbol']
                and abs(x['above'] - y['above']) < 3
                and abs(x['volume'] / y['volume'] - 1) < 0.02
            ),
            None,
        )
    return out
