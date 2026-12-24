"""Structures for a compound of which only the formula is known."""

import pytest

from studio import propose, workflow
from studio import structures as S


@pytest.mark.parametrize('text', ['', 'qq', 'Si(', 'Xx2O3', 'Uue', 'H0'])
def test_nonsense_is_refused_with_a_sentence(text):
    with pytest.raises(ValueError, match=r'formula|element'):
        propose.parse(text)


def test_formulas_are_reduced():
    assert propose.parse('Sr2Sn4As4') == {'Sr': 1, 'Sn': 2, 'As': 2}
    assert propose.parse('H₂O') == {'H': 2, 'O': 1}
    assert propose.parse('Sr0Sn2') == {'Sn': 1}


@pytest.mark.parametrize(
    ('formula', 'group'), [('KBr', 225), ('InSb', 216), ('MoSe2', 194), ('CsPbI3', 221), ('SrSn2As2', 166)]
)
def test_known_crystals_are_found_without_knowing_them(formula, group):
    """The compound itself is hidden from the shelf; its true structure type must be among the first three."""
    found = propose.propose(formula, 3, hide={formula, ''.join(S.write_formula(list_of(formula), True))})
    assert group in [c['spacegroup'] for c in found]
    for c in found:
        assert propose.parse(S.write_formula([a[0] for a in c['structure']['atoms']])) == propose.parse(
            formula
        )


def list_of(formula):
    return [e for e, n in propose.parse(formula).items() for _ in range(n)]


def test_energies_of_one_method_only():
    """Every candidate is relaxed, atoms and cell, with the same functional, program and cutoff."""
    found = propose.propose('BN', 4)
    plan = workflow.screen(propose.request({'formula': 'BN', 'candidates': found}))
    way = {
        (s['params']['functional'], s['params']['engine'], s['params']['ecut']) for s in plan if not s['skip']
    }
    assert len(way) == 1 and way.pop()[0] == 'PBE+D3'  # one of them has layers
    assert all(s['params']['relax_cell'] for s in plan if not s['skip'])


def finished(jid, energy, at, **params):
    s = S.to_dict(at)
    frame = {'cell': s['cell'], 'pos': [a[1:4] for a in s['atoms']]}
    p = {'functional': 'PBE', 'ecut': 400, **params}
    job = {'id': jid, 'name': jid, 'goal': 'relax', 'engine': 'gpaw', 'structure': s, 'params': p}
    return job, {'converged': True, 'energy_eV': energy * len(at), 'relax': {'frames': [frame]}}


def test_names():
    """Candidates are called after their type, or after the compound they are copied from."""
    names = [c['label'] for f in ('BN', 'NiSe2', 'SrSn2As2', 'Bi2Te3') for c in propose.propose(f)]
    assert len(set(names)) == len(names) and 'Bi2Te3, CaAl2Si2-type Zintl' in names
    assert {'BN, zincblende', 'BN, wurtzite', 'BN, hexagonal', 'BN like SiC, R3m', 'BN, P6₃mc'} <= set(names)
    assert {'NiSe2, 1T', 'NiSe2, pyrite', 'SrSn2As2, ThCr2Si2 type', 'SrSn2As2 like SrSn2Sb2, R-3m'} <= set(
        names
    )
    assert not [n for n in names if 'AFLOW' in n or 'Project' in n]


def test_ranking(si, gaas):
    small = si.copy()
    small.set_cell(0.9 * si.cell[:], scale_atoms=True)
    jobs = [finished('a', -5.0, si), finished('b', -5.4, small), finished('c', -5.3995, small)]
    jobs += [finished('other cutoff', -9.0, si, ecut=600), finished('other compound', -9.0, gaas)]
    rows = propose.ranking(jobs)
    assert [r['job'] for r in rows] == ['b', 'c', 'a']
    assert rows[2]['above'] == pytest.approx(400) and rows[1]['same_as'] == 'b' and rows[2]['same_as'] is None
    assert propose.ranking(jobs[:1]) is None
