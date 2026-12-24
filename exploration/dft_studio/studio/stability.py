"""Is a compound stable? Its energy against the elements and against every other compound of the same elements on the shelf.

With E(X) the energy per atom of a crystal X, the formation energy per atom of a compound with atom fractions c_i is

    e = E(compound) - sum_i c_i E(element i).

A compound survives if no mixture of other crystals with the same overall composition lies lower. The best mixture is a linear program,

    e_mix = min_x sum_j x_j e_j     with     sum_j x_j c_ij = c_i  for every element,     x_j >= 0,

where x_j is the share of the atoms that goes into crystal j. e - e_mix is the energy above the convex hull; if it is negative, its size is
what it costs to break the compound apart.

All energies come from one run with one functional, cutoff and distance between k-points: only then does their difference mean anything."""

import collections
import functools
import itertools
import json
import math
import re

import numpy as np
from ase import Atoms
from ase.data import reference_states

from . import library
from . import methods as M
from . import structures as S

KJ = 96.4853  # kJ/mol in one eV per formula unit
# elements that are gases of molecules, and the bond length where their relaxation starts (Angstrom)
GAS = {'H': 0.75, 'N': 1.10, 'O': 1.22, 'F': 1.42, 'Cl': 2.00}
# standard forms of elements that the shelf holds under more than one name, or only among the structure types
FORM = {
    'B': 'aflow-A_hR12_166_2h',
    'C': 'cur-C-graphite',
    'Ga': 'aflow-A_oC8_64_f',
    'Hg': 'aflow-A_hR1_166_a',
    'I': 'aflow-A_oC8_64_f-187',
    'In': 'aflow-A_tI2_139_a-287',
    'La': 'aflow-A_hP4_194_ac',
    'P': 'cur-P-blackp',
    'Sn': 'cur-Sn-diamond',
    'U': 'aflow-A_oC4_63_c',
}
SULFUR = 'aflow-A_oF128_70_4h'  # its unit cell holds sixteen rings of eight atoms
INSULATING = set('H He B N O F Ne Si P S Cl Ar Ge Se Br Kr Te I Xe'.split())
MOLECULES = (
    'h2o',
    'co2',
    'nh3',
    'ch4',
    'so2',
    'hcl',
    'hf',
    'sh2',
)  # gases that a compound may give off
BOX = 5.0  # Angstrom of empty space on every side of a molecule
# PBE binds the oxygen molecule too strongly, and gives electrons that move to oxygen too little energy. Raising the energy of O2 by this much
# brings the formation energies of oxides close to experiment (L. Wang, T. Maxisch, G. Ceder, Phys. Rev. B 73, 195107 (2006)).
O2_CORRECTION, CORRECTED = 1.36, ('PBE',)  # eV per molecule
CLOSE = 0.03  # eV per atom: PBE errs by about this much between solids of similar bonding
# Measured enthalpies of formation at room temperature, kJ/mol for one formula unit, and the space group of the form they belong to.
# III-V compounds: tin solution calorimetry, Mater. Trans. JIM 35, 596 (1994), phosphides against red phosphorus; the rest: tables after the CRC Handbook of Chemistry and Physics.
MEASURED = {
    ('MgO', 225): -601.6,
    ('CaO', 225): -635.1,
    ('Al2O3', 167): -1675.7,
    ('Fe2O3', 167): -824.2,
    ('LiF', 225): -616.0,
    ('NaCl', 225): -411.2,
    ('AgCl', 225): -127.0,
    ('ZnS', 216): -206.0,
    ('SiC', 216): -65.3,
    ('GaAs', 216): -87.7,
    ('GaP', 216): -103.2,
    ('GaSb', 216): -45.9,
    ('InP', 216): -70.2,
    ('InAs', 216): -60.0,
    ('InSb', 216): -34.1,
}
MOST, LARGEST = 8, 20  # competing compounds; atoms in the cell of each


def _crystal(at, metal):
    """metal: True, False, or None when nobody knows yet."""
    return {'structure': S.to_dict(S.primitive(at)), 'metal': metal, 'gas': False}


def _molecule(at, unpaired=0):
    at = Atoms(at.get_chemical_symbols(), positions=at.positions)
    at.center(vacuum=BOX)
    at.pbc = True
    # a box that is not a cube: orbitals of equal energy then fill one after the other
    at.set_cell(at.cell[:] + np.diag([0, 0.3, 0.6]))
    return {'structure': S.to_dict(at), 'metal': False, 'gas': True, 'unpaired': unpaired}


def _ring():
    """One ring of eight atoms out of the crystal of sulfur."""
    from ase.neighborlist import neighbor_list

    at = S.primitive(S.from_dict(library.get(SULFUR)))
    i, j, D = neighbor_list('ijD', at, 2.3)
    place, todo = {0: at.positions[0]}, [0]
    while todo:
        a = todo.pop()
        for b, d in zip(j[i == a], D[i == a]):
            if int(b) not in place:
                place[int(b)] = place[a] + d
                todo.append(int(b))
    return Atoms(f'S{len(place)}', positions=list(place.values()))


@functools.cache
def _element(e):
    if e in GAS:
        pair = Atoms(f'{e}2', positions=[[0, 0, 0], [0, 0, GAS[e]]])
        return dict(_molecule(pair, 2 if e == 'O' else 0), name=f'{e}2 molecule')
    if e == 'S':
        return dict(_molecule(_ring()), name='S8 ring', note='without the weak attraction between the rings')
    if e == 'Br':
        return dict(
            _molecule(Atoms('Br2', [[0, 0, 0], [0, 0, 2.281]])),
            name='Br2 molecule',
            note='without the heat that turns the liquid into gas',
        )
    if e == 'Mn':
        a = 3.63  # face-centred cubic manganese with moments that alternate from layer to layer
        at = Atoms('Mn2', cell=np.diag([a / 2**0.5, a / 2**0.5, a]), scaled_positions=[[0] * 3, [0.5] * 3])
        at.pbc = True
        at.set_initial_magnetic_moments([2.5, -2.5])
        return dict(
            _crystal(at, True) | {'structure': S.to_dict(at)},
            name='Mn (face-centred, antiferromagnetic)',
            note='the true ground state has 29 atoms in the cell and lies lower, so compounds look a little too stable',
        )
    r = library.get(FORM[e]) if e in FORM else library.elemental(e)
    if r:
        return dict(_crystal(S.from_dict(r), e not in INSULATING), name=r['name'])
    from ase.build import bulk
    from ase.data import atomic_numbers

    x = reference_states[atomic_numbers[e]]
    if x and x['symmetry'] in ('fcc', 'bcc', 'hcp'):
        return dict(_crystal(bulk(e), True), name=f'{e} ({x["symmetry"]})')
    return None


def element(e):
    """The form of an element that energies are counted from: {name, structure, metal, gas, ...}, or None if Studio has none."""
    x = _element(e)
    return x and json.loads(json.dumps(x))


def composition(symbols):
    """'Mg2Si' -> {'Mg': 2, 'Si': 1}, from the list of atoms, divided by the common factor."""
    n = collections.Counter(symbols)
    g = math.gcd(*n.values())
    return {e: n[e] // g for e in sorted(n)}


def _name(r, gas):
    """A name that tells the forms of one compound apart."""
    if gas or '(' in r['name']:
        return r['name'] + (' molecule' if gas else '')
    kind = (r.get('proto_name') or '').removeprefix('AFLOW ')
    kind = S.analyse(S.from_dict(r)).get('sg_symbol') if not kind or '_' in kind else kind
    return f'{r["name"]} ({kind})' if kind else r['name']


def competitors(at, most=MOST, largest=LARGEST, own=None):
    """Everything on the shelf that is made of the elements of `at`, except `at` itself (own: its id).

    -> (list as from element() with `formula` and `id`, names of what was left out). Other forms of the same compound come first, then what is
    closest in composition."""
    els, mine = set(at.get_chemical_symbols()), composition(at.get_chemical_symbols())
    share = {e: mine[e] / sum(mine.values()) for e in mine}
    found, left = [], []
    for r in library.everything():
        i = r['id']
        gas = i.startswith('mol-g2-') and i.removeprefix('mol-g2-') in MOLECULES
        if i == own or i.startswith(('por-', 'mol-')) and not gas:
            continue
        kinds = set(re.findall('[A-Z][a-z]?', r['formula']))
        if not kinds <= els or len(kinds) == 1 and len(els) > 1:
            continue
        b = S.from_dict(r)
        n = composition(b.get_chemical_symbols())
        far = sum(abs(share.get(e, 0) - n.get(e, 0) / sum(n.values())) for e in share)
        x = _molecule(b) if gas else _crystal(b, None if r.get('gap_exp') is None else r['gap_exp'] < 0.05)
        size = len(x['structure']['atoms'])
        if not gas:  # the material itself, or a crystal that two collections hold
            twins = [at] * (n == mine) + [
                S.from_dict(y['structure']) for y in found if y['n'] == n and not y['gas']
            ]
            if any(S.same(S.from_dict(x['structure']), y, 0.08) for y in twins):
                continue
        x.update(name=_name(r, gas), formula=r['formula'], id=i, n=n, far=(far, size))
        if size > largest:
            left.append(f'{r["name"]} ({size} atoms)')
        else:
            found.append(x)
    found.sort(key=lambda x: x['far'])
    left += [x['name'] for x in found[most:]]
    return [{k: v for k, v in x.items() if k not in ('n', 'far')} for x in found[:most]], left


def phases(s, p, own=None):
    """The crystals of one run: the material, its elements, its competitors. -> (list, names left out)."""
    from .advisor import kgrid, spacing
    from .engines.gpaw_magnetic import spacing as between

    o = p.get('options') or {}
    at = S.from_dict(s)
    metal = float(p['smearing']) > 0.05
    # the distance between k-points that was chosen for the material; metals need a denser grid than the rest
    dk = (
        between(s, p['kpts'])
        if max(p['kpts']) > 1
        else spacing(p.get('quality', 'standard'), None, metal, 'scf')
    )
    dk = {metal: dk, not metal: dk / 0.7 if metal else dk * 0.7}
    els = list(dict.fromkeys(re.findall('[A-Z][a-z]?', formula(composition(at.get_chemical_symbols())))))
    first = {
        'name': 'This material',
        'formula': S.formula(at),
        'role': 'material',
        'structure': s,
        'metal': metal,
    }
    out = [dict(first, kpts=[int(k) for k in p['kpts']], gas=False)]
    others, left = competitors(at, int(o.get('most', MOST)), int(o.get('atoms') or LARGEST), own)
    if len(els) > 1:
        out += [dict(element(e) or {}, role='element', formula=e) for e in els]
        if missing := [x['formula'] for x in out if 'structure' not in x]:
            raise ValueError(f'No reference crystal for {", ".join(missing)}: this goal cannot be used here.')
    out += [dict(x, role='competitor') for x in others]
    for x in out[1:]:
        crystal = S.from_dict(x['structure'])
        x['kpts'] = [1, 1, 1] if x['gas'] else kgrid(crystal, dk[bool(x['metal'])])
        if x['metal'] is None:  # to be repeated with this grid if it turns out to be a metal
            x['finer'] = kgrid(crystal, dk[True])
    for x in out:
        symbols = [a[0] for a in x['structure']['atoms']]
        given = x['structure'].get('moments')
        if x.get('unpaired'):
            x['moments'] = [x['unpaired'] / len(symbols)] * len(symbols)
        elif given and any(given):
            x['moments'] = [float(m) for m in given]
        elif not x['gas'] and any(e in M.MAGMOM for e in symbols):
            x['moments'] = [M.MAGMOM.get(e, 0.0) for e in symbols]
    return out, left


# ---------------------------------------------------------------- what follows from the energies
def mixture(target, others):
    """The cheapest mixture of other crystals with a given composition.

    target: {element: atoms}. others: [(composition, energy per atom)]. -> (energy per atom, [(index, share of the atoms)]) or None when they
    cannot make it."""
    from scipy.optimize import linprog

    els = sorted(target)
    use = [i for i, (n, _) in enumerate(others) if set(n) <= set(els)]
    if not use:
        return None
    N = sum(target.values())
    A = [[others[i][0].get(e, 0) / sum(others[i][0].values()) for i in use] for e in els]
    r = linprog([others[i][1] for i in use], A_eq=A, b_eq=[target[e] / N for e in els], bounds=(0, None))
    if not r.success:
        return None
    return float(r.fun), [(use[k], float(x)) for k, x in enumerate(r.x) if x > 1e-9]


def ties(phases):
    """The lines of the phase diagram: pairs of stable phases [i, j] that nothing lies below, not even halfway between them."""
    on = [i for i, x in enumerate(phases) if x['above'] is None or x['above'] < 1e-9]
    share = {i: {e: k / sum(phases[i]['n'].values()) for e, k in phases[i]['n'].items()} for i in on}
    points = [(share[i], phases[i]['formation']) for i in on]
    out = []
    for i, j in itertools.combinations(on, 2):
        half = {e: (share[i].get(e, 0) + share[j].get(e, 0)) / 2 for e in {*share[i], *share[j]}}
        best = mixture(half, points)
        mean = (phases[i]['formation'] + phases[j]['formation']) / 2
        if share[i] != share[j] and best and best[0] > mean - 1e-6:
            out.append([i, j])
    return out


def summary(R, functional='PBE'):
    """R: results.json['stability'] -> formation energies and the energy above the hull of everything that was computed, or None.

    `corrected`: the same with the usual correction for the oxygen molecule, where it applies."""
    L = [x for x in R['phases'] if x.get('energy') is not None]
    if not L or L[0]['role'] != 'material':
        return None
    kinds = [composition(x['symbols']) for x in L]
    each = [x['energy'] / len(x['symbols']) for x in L]
    alone = len(kinds[0]) == 1  # an element: its own forms compete
    mu, source = {}, {}
    for x, n, e in zip(L, kinds, each):
        if len(n) == 1 and (x['role'] == 'element' or alone):
            k = next(iter(n))
            if e < mu.get(k, np.inf):
                mu[k], source[k] = e, x
    if set(mu) != set(kinds[0]):
        return None

    def level(mu, each):
        f = [e - sum(k * mu[a] for a, k in n.items()) / sum(n.values()) for n, e in zip(kinds, each)]
        out = []
        for i, n in enumerate(kinds):
            rest = [j for j in range(len(L)) if j != i]
            best = mixture(n, [(kinds[j], f[j]) for j in rest])
            other = [j for j in rest if kinds[j] != n]
            apart = mixture(n, [(kinds[j], f[j]) for j in other])
            out.append(
                {
                    'formation': f[i],
                    'above': None if best is None else f[i] - best[0],
                    'apart': None if apart is None else f[i] - apart[0],
                    'into': None if best is None else [[rest[j], share] for j, share in best[1]],
                }
            )
        return out

    keep = ('name', 'role', 'formula', 'fmax', 'note', 'moment', 'id')
    raw = level(mu, each)
    out = {
        'phases': [
            {
                **{k: x[k] for k in keep if x.get(k) is not None},
                'n': n,
                'text': formula(n),
                'gas': bool(x.get('gas')),
                **r,
            }
            for x, n, r in zip(L, kinds, raw)
        ],
        'left': R.get('left') or [],
        'failed': [x['name'] for x in R['phases'] if x.get('failed')],
        'mu': mu,
        'corrected': None,
    }
    out['elements'] = re.findall('[A-Z][a-z]?', formula(kinds[0]))
    out['ties'] = ties(out['phases']) if len(kinds[0]) in (2, 3) else []
    if functional in CORRECTED and 'O' in mu and source['O'].get('gas') and not alone:
        up = O2_CORRECTION / 2  # the molecule itself moves, and with it every mixture that sets oxygen free
        gas = [e + up * (x['role'] == 'element' and set(n) == {'O'}) for x, n, e in zip(L, kinds, each)]
        out['corrected'] = level({**mu, 'O': mu['O'] + up}, gas)[0]
    return out


def reaction(x, phases):
    """'Mg2Si -> 2 Mg + Si' for the cheapest mixture that x can turn into."""
    from fractions import Fraction

    N = sum(x['n'].values())
    parts, scale = [], 1
    for j, share in x['into']:
        y = phases[j]
        k = Fraction(share * N / sum(y['n'].values())).limit_denominator(60)
        parts.append([k, y])
        scale = scale * k.denominator // math.gcd(scale, k.denominator)
    same = collections.Counter(y['formula'] for _, y in parts)

    def term(k, y):
        k = int(k * scale)
        gas = next(iter(y['n'])) if y['gas'] and len(y['n']) == 1 else None
        if gas in GAS or gas == 'Br':
            k, name = Fraction(k, 2), f'{gas}2'
        elif gas == 'S':
            name = 'S'
        else:
            name = formula(y['n'])
        if same[y['formula']] > 1 or y['n'] == x['n']:
            name = y['name']
        return (f'{k} ' if k != 1 else '') + name

    left = formula(x['n'])
    return f'{f"{scale} " if scale != 1 else ""}{left} \u2192 ' + ' + '.join(term(k, y) for k, y in parts)


def formula(n):
    """{'Mg': 2, 'Si': 1} -> 'Mg2Si', in the order chemists write."""
    from ase.formula import Formula

    text = ''.join(f'{e}{k if k > 1 else ""}' for e, k in n.items())
    return Formula(text).format('reduce') if len(n) == 1 else S.formula(Atoms(text))


def measured(structure):
    """Measured enthalpy of formation of a crystal in eV per atom, or None."""
    at = S.from_dict(structure)
    n = composition(at.get_chemical_symbols())
    kj = MEASURED.get((S.formula(at), S.analyse(at).get('spacegroup')))
    return kj and kj / KJ / sum(n.values())


# ---------------------------------------------------------------- what the page shows
def verdict(x):
    """'stable', 'unstable', 'close' (too close to tell) or None, from the energy above the best mixture."""
    if x['above'] is None:
        return None
    return 'close' if abs(x['above']) < CLOSE else 'stable' if x['above'] < 0 else 'unstable'


def rival(x):
    """The other form of the same compound that decides the verdict, or None when other compositions do."""
    into = [x['phases'][j] for j, _ in x['phases'][0]['into'] or []]
    return into[0] if len(into) == 1 and into[0]['n'] == x['phases'][0]['n'] else None


def words(x):
    """The verdict on the material and what it means."""
    v, other = verdict(x['phases'][0]), rival(x)
    if other and v == 'unstable':
        return 'Not the lowest form', f'{other["name"]} has the same composition and lies lower.' + EXISTS
    if other and v == 'close':
        return WORDS[v][0], f'{other["name"]} has the same composition and almost the same energy.'
    return WORDS[v]


def headline(x):
    me = x['phases'][0]
    v = verdict(me)
    word = {'stable': 'stable', 'unstable': 'unstable', 'close': 'at the edge of stability'}.get(v)
    size = '' if len(me['n']) == 1 else f'formation energy {me["formation"]:.2f} eV/atom'
    return ', '.join(w for w in (word, size) if w)


EXISTS = ' It can still exist if the way there is blocked, as diamond does.'
WORDS = {
    'stable': ('Stable', 'Nothing that was computed lies lower: breaking it apart costs energy.'),
    'unstable': (
        'Not stable',
        'Something else made of the same atoms lies lower.' + EXISTS,
    ),
    'close': ('Too close to tell', 'The difference is smaller than the error of the method.'),
}


def sections(job, r, extra):
    from .analysis import item

    x = r.get('stability') and summary(r['stability'], job['params']['functional'])
    if not x:
        return []
    extra['stability'] = x
    me, L = x['phases'][0], x['phases']
    v, N = verdict(me), sum(me['n'].values())
    alone = len(me['n']) == 1
    I = []
    if v:
        I.append(item('Is it stable?', words(x)[0], '', words(x)[1], 'stable'))
    if not alone:
        I.append(
            item(
                'Formation energy',
                me['formation'],
                'eV/atom',
                f'Against the elements. {me["formation"] * N * KJ:.0f} kJ/mol for {formula(me["n"])}',
                'formation',
            )
        )
        if x['corrected']:
            c = x['corrected']['formation']
            I.append(
                item(
                    'With the usual correction for O2',
                    c,
                    'eV/atom',
                    f'{c * N * KJ:.0f} kJ/mol. PBE describes the oxygen molecule poorly; for oxides this number is the better one',
                    'formation',
                )
            )
    if known := None if alone else measured(job['structure']):
        I.append(
            item(
                'Measured',
                known,
                'eV/atom',
                f'{known * N * KJ:.0f} kJ/mol at room temperature'
                + ('. Against red phosphorus; the black form used here lies lower' if 'P' in me['n'] else ''),
                'measured',
            )
        )
    if me['above'] is not None:
        up = me['above'] > 0
        way = reaction(me, L)
        x.update(reaction=way, rival=rival(x) and rival(x)['name'])
        I.append(
            item(
                'Gained by falling apart' if up else 'Cost of breaking it apart',
                1000 * abs(me['above']),
                'meV/atom',
                f'Cheapest way: {way}',
                'hull',
            )
        )
    if rival(x) and me['apart'] is not None:
        I.append(
            item(
                'Against other compositions',
                1000 * me['apart'],
                'meV/atom',
                'Below zero: the compound as such is stable, and only its forms compete',
                'apart',
            )
        )
    I.append(item('Compared with', len(L) - 1, 'crystals and gases', '', None))
    rows = []
    for y in sorted(L[1:], key=lambda y: (y['role'] != 'competitor', y['formation'])):
        rows.append(
            [
                y['name'],
                formula(y['n']) if not y['gas'] or len(y['n']) > 1 else y['formula'],
                '0' if y['role'] == 'element' else f'{y["formation"]:.3f}'.replace('-', '−'),
                ''
                if y['above'] is None or y['role'] == 'element'
                else f'{1000 * y["above"]:+.0f}'.replace('-', '−'),
            ]
        )
    return [
        {
            'id': 'stability',
            'title': 'Stability',
            'items': I,
            'table': {
                'cols': [
                    'Crystal or gas',
                    'Formula',
                    'Formation energy (eV/atom)',
                    'Above its best mixture (meV/atom)',
                ],
                'rows': rows,
            }
            if any(y['role'] == 'competitor' for y in L)
            else None,
            'note': 'Energies at zero temperature, without vibrations.'
            + (
                ' Below zero in the last column: that compound is stable too.'
                if len(rows) > len(me['n'])
                else ''
            ),
        }
    ]


def trust(extra, add):
    x = extra.get('stability')
    if not x:
        return
    me, L = x['phases'][0], x['phases']
    into = [L[j] for j, _ in me['into'] or []]
    if (me.get('fmax') or 0) > 0.1:
        add(
            'warn',
            'Atoms at rest',
            f'A force of {me["fmax"]:.2f} eV/Å is left on an atom of the material: it lies higher than it has to.',
            {'label': 'Let the atoms move', 'params': {'options': {'relax': True}}},
        )
    elif me.get('fmax') is not None:
        add('ok', 'Atoms at rest', f'The largest force on an atom of the material is {me["fmax"]:.2g} eV/Å.')
    rough = [y['name'] for y in L[1:] if (y.get('fmax') or 0) > 0.3]
    if rough:
        add(
            'warn',
            'Competitors at rest',
            f'Large forces are left in {", ".join(rough)}: they lie lower than computed here, so the material may look more stable than it is.',
        )
    if x['corrected'] and verdict(x['corrected']) != verdict(me):
        add(
            'warn',
            'Depends on the oxygen molecule',
            f'With the usual correction for O2 the verdict changes to "{WORDS[verdict(x["corrected"])][0].lower()}".',
        )
    if verdict(me) == 'close':
        add(
            'warn',
            'Close to the edge',
            'Compounds this close in energy change places from one functional to the next. A second functional tells how firm the order is; at room temperature the vibrations can decide.',
            {'label': 'Repeat with r2SCAN', 'params': {'functional': 'r2SCAN'}},
        )
    if any(len(y['n']) == 1 for y in into) and len(me['n']) > 1:
        text = 'Against the elements PBE finds compounds not stable enough: by 0.07 to 0.28 eV per atom in the tests of Studio, and by 0.4 for oxides without the correction. "Stable" is therefore safe here; a small distance on the other side is not.'
    else:
        text = 'Between compounds of similar bonding the errors largely cancel: a few hundredths of an eV per atom are typical.'
    add('info', 'Typical error', text)
    notes = [f'{y["name"]}: {y["note"]}.' for y in L if y.get('note')]
    if notes:
        add('info', 'Stand-ins for elements', ' '.join(notes))
    if x['failed']:
        add('warn', 'Missing competitors', f'Not converged and therefore left out: {", ".join(x["failed"])}.')
    left = f' Left out because of their size or number: {", ".join(x["left"])}.' if x['left'] else ''
    add(
        'info',
        'Only what Studio knows',
        'A compound that is not on the shelf cannot be compared. Look for other phases of these elements in the online databases and add them; they then take part.'
        + left,
    )
    if any(abs(y.get('moment') or 0) > 0.1 for y in L if not y['gas']):
        add(
            'info',
            'Magnetic crystals',
            'They were computed with all moments parallel, unless the structure carries its own order. An antiferromagnet can lie some 10 to 100 meV per atom lower.',
        )


def tables(row, T, extra):
    x = extra.get('stability')
    if x:
        T['stability'] = '\n'.join(
            ['name,formula,role,formation_eV_per_atom,above_best_mixture_eV_per_atom']
            + [row(y['name'], formula(y['n']), y['role'], y['formation'], y['above']) for y in x['phases']]
        )
