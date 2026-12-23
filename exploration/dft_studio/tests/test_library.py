"""The materials shelf: every crystal once, old names still work, and spins for molecules with unpaired electrons."""

import collections
import itertools

import numpy as np
import pytest
from ase.data import covalent_radii
from ase.neighborlist import neighbor_list

from studio import advisor, library
from studio import methods as M
from studio import structures as S


def shells(at, reach=6.0):
    """Distances from every atom to its neighbours: the same for two descriptions of one crystal, whatever cell they use."""
    i, d = neighbor_list('id', at, reach)
    kinds = collections.Counter()
    for e in set(at.symbols):
        own = np.flatnonzero(at.symbols == e)
        for x in d[np.isin(i, own)]:
            kinds[e, round(float(x) / 0.25)] += 1 / len(own)
    return kinds


def difference(a, b):
    """Share of the neighbours that two crystals do not have in common, with room for lattice constants that differ slightly."""
    left = {e: 0.0 for e, _ in a}
    for e in left:
        x, y = (np.array([k.get((e, n), 0.0) for n in range(30)]).cumsum() for k in (a, b))
        left[e] = np.abs(x - y).sum() / max(x.sum(), 1e-9)
    return max(left.values())


def doubles(records):
    groups = collections.defaultdict(list)
    for r in records:
        at = S.from_dict(r)
        if advisor.character(at)[0] == 'molecule':
            continue
        small = S.primitive(at)
        key = (S.analyse(small)['spacegroup'], small.get_chemical_formula())
        groups[key].append((r['id'], at.get_volume() / len(at), shells(at)))
    return [
        (a[0], b[0])
        for g in groups.values()
        for a, b in itertools.combinations(g, 2)
        if abs(a[1] / b[1] - 1) < 0.04 and difference(a[2], b[2]) < 0.05
    ]


def test_every_material_is_there_once():
    records = [r for r in library.everything() if r['source'] not in ('prototype', 'user')]
    assert len({r['id'] for r in library.everything()}) == len(library.everything())
    assert doubles(records) == []
    # the check itself: the same crystal in a doubled cell is found
    si = library.get('cur-Si-diamond')
    again = {**S.to_dict(S.from_dict(si).repeat((2, 1, 1))), 'id': 'again', 'source': 'curated'}
    assert doubles([si, again]) == [('cur-Si-diamond', 'again')]


def test_old_names_lead_to_the_one_that_stayed():
    for old, new in library.ALIAS.items():
        assert library.get(old)['id'] == new


def test_known_magnets():
    magnets = {r['id']: r['magnet'] for r in library.everything() if r.get('magnet')}
    assert len(magnets) > 30
    for i, m in magnets.items():
        assert m['order'].startswith(('ferromagnet', 'antiferromagnet')) and 1 < m['T'] < 1500, i
        assert set(S.from_dict(library.get(i)).symbols) & set(M.MAGMOM), i


@pytest.mark.parametrize(('name', 'n'), [('mol-g2-o2', 2), ('mol-g2-oh', 1), ('mol-g2-ch4', None)])
def test_unpaired_electrons(name, n):
    r = library.get(name)
    at = S.from_dict(r)
    p = advisor.advise(at, 'scf', unpaired=r.get('unpaired'))['params']
    assert p.get('unpaired') == n and p['spin'] == bool(n)
    if n:
        start = M.starting_moments(at.get_chemical_symbols(), p)
        assert sum(start.get(e, 0) for e in at.symbols) == pytest.approx(n)


def test_an_odd_number_of_electrons_is_noticed():
    """A molecule that somebody adds has no stored number of unpaired electrons."""
    at = S.from_dict(library.get('mol-g2-no'))
    assert advisor.advise(at, 'scf')['params']['unpaired'] == 1
    assert 'unpaired' not in advisor.advise(S.from_dict(library.get('cur-Al-fcc')), 'scf')['params']


ACTINIDES = {
    'U',
    'Np',
    'Pu',
    'Pa',
    'Am',
    'Cm',
    'Bk',
    'Cf',
    'Th',
}  # bonds much shorter than the radii in the tables
NOBLE = {'He', 'Ne', 'Ar', 'Kr', 'Xe'}


def test_no_atoms_are_impossibly_close_or_alone():
    """The collection of prototypes that part of the shelf comes from has slips in its numbers (see REPAIR and WRONG in make_library.py)."""
    bad = []
    for r in library.everything():
        at = S.from_dict(r)
        at = S.primitive(at) if at.pbc.all() else at
        i, j, d = neighbor_list('ijd', at, 5.5)
        if set(at.symbols) <= NOBLE:
            continue
        x = d / (covalent_radii[at.numbers[i]] + covalent_radii[at.numbers[j]])
        low = 0.63 if ACTINIDES & set(at.symbols) else 0.73
        if not len(d) or not low < x.min() < 1.35:
            bad.append((r['id'], round(float(x.min()), 2) if len(d) else None))
    assert not bad


@pytest.mark.parametrize(
    ('name', 'pair', 'shortest'),
    [  # measured, in Angstrom
        ('A2B_oP24_61_2c_c', 'OTi', 1.87),
        ('A_cI16_206_c', 'SiSi', 2.31),
        ('A_tI2_139_a-287', 'InIn', 3.25),
        ('AB_tP4_131_c_e', 'PtS', 2.31),
        ('ABC_oP6_59_a_a_a', 'CN', 1.16),
    ],
)
def test_repaired_structures_have_the_measured_bonds(name, pair, shortest):
    at = S.from_dict(library.get('aflow-' + name))
    i, j, d = neighbor_list('ijd', at, 3.6)
    s = at.get_chemical_symbols()
    mine = [x for a, b, x in zip(i, j, d) if ''.join(sorted((s[a], s[b]))) == pair]
    assert min(mine) == pytest.approx(shortest, abs=0.02)
