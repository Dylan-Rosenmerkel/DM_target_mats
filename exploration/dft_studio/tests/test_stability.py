"""The goal "Is it stable?": which crystals are compared, the best mixture, reactions, and what the page says."""

import itertools

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk

from studio import (
    advisor,
    estimates,
    items,
    library,
    methods,
    result_sections,
    result_tables,
    result_trust,
    stability,
    workflow,
)
from studio import structures as S
from studio.engines import gpaw


def job(material, quality='quick', **options):
    r = library.get(material)
    at = S.primitive(S.from_dict(r))
    p = advisor.advise(at, 'stability', quality, r.get('gap_exp'))['params']
    p['options'] = options
    return {
        'name': 'x',
        'goal': 'stability',
        'engine': 'gpaw',
        'structure': S.to_dict(at),
        'params': p,
        'material_id': material,
        'cores': 1,
    }


def phase(atoms, energy, role='competitor', name=None, **kw):
    """energy: per atom."""
    symbols = Atoms(atoms).get_chemical_symbols()
    return {
        'name': name or atoms,
        'formula': atoms,
        'role': role,
        'symbols': symbols,
        'energy': energy * len(symbols),
        'fmax': 0.0,
        **kw,
    }


# ---------------------------------------------------------------- the best mixture
def test_a_mixture_keeps_the_composition_and_is_the_cheapest():
    """Against a direct search over all pairs and triples of phases."""
    rng = np.random.default_rng(3)
    els = ('A', 'B', 'C')
    for _ in range(20):
        others = [({e: 1}, 0.0) for e in els]
        for _ in range(5):
            n = rng.integers(0, 4, 3)
            if (n > 0).sum() > 1:
                others.append(({e: int(k) for e, k in zip(els, n) if k}, float(rng.uniform(-1, 0.2))))
        target = {e: int(k) for e, k in zip(els, rng.integers(1, 5, 3))}
        energy, parts = stability.mixture(target, others)
        share = {
            e: sum(x * others[i][0].get(e, 0) / sum(others[i][0].values()) for i, x in parts) for e in els
        }
        assert share == pytest.approx({e: k / sum(target.values()) for e, k in target.items()})
        assert sum(x for _, x in parts) == pytest.approx(1)
        A = np.array([[n.get(e, 0) / sum(n.values()) for e in els] for n, _ in others]).T
        b = np.array([target[e] / sum(target.values()) for e in els])
        best = np.inf
        for three in itertools.combinations(range(len(others)), 3):
            M = A[:, three]
            if abs(np.linalg.det(M)) > 1e-9 and (x := np.linalg.solve(M, b)).min() > -1e-9:
                best = min(best, sum(x[k] * others[i][1] for k, i in enumerate(three)))
        assert energy == pytest.approx(best, abs=1e-7)


def test_no_mixture_without_all_elements():
    assert stability.mixture({'Mg': 1, 'O': 1}, [({'Mg': 1}, 0.0)]) is None


# ---------------------------------------------------------------- from energies to a verdict
def test_formation_energy_and_reaction():
    x = stability.summary(
        {
            'phases': [
                phase('MgO', -6.0, 'material'),
                phase('Mg', -1.0, 'element'),
                phase('O', -4.0, 'element', gas=True, name='O2 molecule', formula='O'),
            ]
        },
        'PBE',
    )
    me = x['phases'][0]
    assert me['formation'] == pytest.approx(-3.5) and me['above'] == pytest.approx(-3.5)
    assert stability.reaction(me, x['phases']) == 'MgO → Mg + 1/2 O2'
    # raising the energy of O2 by 1.36 eV: half of 0.68 eV for each of the two atoms
    assert x['corrected']['formation'] == pytest.approx(-3.5 - 0.34)
    assert stability.verdict(me) == 'stable' and x['ties'] == [[0, 1], [0, 2]]
    assert stability.summary({'phases': [phase('MgO', -6.0, 'material')]}) is None  # still running


def test_the_oxygen_correction_moves_the_distance_to_the_hull():
    """MgO2 -> MgO + 1/2 O2 sets half a molecule free per formula: the correction costs that side 0.68 eV, shared by three atoms."""
    x = stability.summary(
        {
            'phases': [
                phase('MgO2', -5.0, 'material'),
                phase('Mg', -1.0, 'element'),
                phase('O', -4.0, 'element', gas=True, name='O2 molecule', formula='O'),
                phase('MgO', -5.7),
            ]
        },
        'PBE',
    )
    me, new = x['phases'][0], x['corrected']
    assert me['above'] == pytest.approx(-5.0 + (2 * 5.7 + 4.0) / 3) and me['above'] > 0
    assert new['above'] == pytest.approx(me['above'] - 0.68 / 3)
    assert stability.verdict(me) != 'stable' and stability.verdict(new) == 'stable'


def test_what_falls_apart_into_other_compounds():
    """A2B between A and AB: above the line that joins them."""
    L = [
        phase('Mg2Si', -0.1, 'material'),
        phase('Mg', 0.0, 'element'),
        phase('Si', 0.0, 'element'),
        phase('MgSi', -0.3),
    ]
    x = stability.summary({'phases': L})
    me = x['phases'][0]
    assert me['above'] == pytest.approx(-0.1 + 0.2)  # two thirds of the atoms in MgSi
    assert stability.reaction(me, x['phases']) == 'Mg2Si → Mg + MgSi'
    assert stability.verdict(me) == 'unstable' and stability.rival(x) is None
    assert [0, 1] not in x['ties'] and [1, 3] in x['ties'] and [2, 3] in x['ties']


def test_other_forms_of_the_same_compound():
    L = [
        phase('ZnS', -1.0, 'material'),
        phase('Zn', 0.0, 'element'),
        phase('S', 0.0, 'element', gas=True, name='S8 ring'),
        phase('ZnS', -1.002, name='ZnS (Wurtzite)'),
    ]
    x = stability.summary({'phases': L})
    assert stability.verdict(x['phases'][0]) == 'close' and stability.rival(x)['name'] == 'ZnS (Wurtzite)'
    assert x['phases'][0]['apart'] == pytest.approx(-1.0)
    assert stability.reaction(x['phases'][0], x['phases']) == 'ZnS → ZnS (Wurtzite)'
    L[3]['energy'] = -1.1 * 2
    x = stability.summary({'phases': L})
    assert stability.words(x)[0] == 'Not the lowest form'


def test_an_element_is_compared_with_its_own_forms():
    x = stability.summary(
        {'phases': [phase('C2', -9.0, 'material'), phase('C4', -9.1, name='C (Graphite)', formula='C')]}
    )
    assert x['phases'][0]['above'] == pytest.approx(0.1) and x['elements'] == ['C'] and x['ties'] == []
    assert stability.headline(x) == 'unstable'


def test_lines_of_a_ternary_diagram_do_not_cross():
    L = [
        phase('SrTiO3', -3.4, 'material'),
        phase('Sr', 0, 'element'),
        phase('Ti', 0, 'element'),
        phase('O', 0, 'element', gas=True, formula='O'),
        phase('SrO', -2.9),
        phase('TiO2', -3.2),
        phase('Ti2O3', -3.1),
    ]
    x = stability.summary({'phases': L})
    names = [{x['phases'][i]['text'] for i in t} for t in x['ties']]
    assert {'SrTiO3', 'SrO'} in names and {'SrTiO3', 'TiO2'} in names and {'SrO', 'TiO2'} not in names

    def place(p):
        n = p['n']
        N = sum(n.values())
        return np.array([n.get('Sr', 0) / N, n.get('Ti', 0) / N])

    for (a, b), (c, d) in itertools.combinations(x['ties'], 2):
        p, q, r, s = (place(x['phases'][i]) for i in (a, b, c, d))
        M = np.array([q - p, r - s]).T
        if abs(np.linalg.det(M)) > 1e-9:
            u = np.linalg.solve(M, r - p)
            assert not (1e-6 < u[0] < 1 - 1e-6 and 1e-6 < u[1] < 1 - 1e-6), (a, b, c, d)


# ---------------------------------------------------------------- which crystals
def test_the_reference_of_every_element():
    have = 'H Li C N O F Na Mg Al Si P S Cl K Ca Ti Mn Fe Co Ni Cu Zn Ga Ge As Se Br Sr Ag Cd In Sn Sb Te I Ba W Au Hg Pb Bi'.split()
    for e in have:
        x = stability.element(e)
        assert x and {a[0] for a in x['structure']['atoms']} == {e}, e
    assert stability.element('O')['unpaired'] == 2 and stability.element('N')['gas']
    assert len(stability.element('S')['structure']['atoms']) == 8


def test_the_material_does_not_compete_with_itself():
    for material, own in (('cur-TiO2-rutile', 'cur-TiO2-rutile'), ('cur-TiO2-rutile', None)):
        j = job(material)
        L, left = stability.phases(j['structure'], j['params'], own)
        names = [x['name'] for x in L]
        assert [x['role'] for x in L].count('material') == 1
        assert not any('Rutile' in n for n in names) and any('Anatase' in n for n in names)
        assert len(names) == len(set(names)) and any('Brookite' in n for n in left)


def test_metals_get_finer_grids_and_molecules_one_point():
    L, _ = stability.phases(*(job('cur-MgO-rocksalt')[k] for k in ('structure', 'params')))
    d = {x['name']: x for x in L}
    assert d['O2 molecule']['kpts'] == [1, 1, 1] and d['O2 molecule']['moments'] == [1, 1]
    dk = {}
    for name in ('This material', 'Mg'):
        cell = S.from_dict(d[name]['structure']).cell
        dk[name] = max(2 * np.pi * np.linalg.norm(cell.reciprocal(), axis=1) / d[name]['kpts'])
    assert dk['Mg'] < 0.85 * dk['This material']


def test_input_files():
    for relax in (False, True):
        for m in ('cur-MgO-rocksalt', 'cur-SiC-zincblende', 'cur-MnO-rocksalt', 'cur-Sn-betaSn'):
            text = gpaw.script(job(m, relax=relax))[0]
            compile(text, 'calc.py', 'exec')
            assert ('downhill(atoms' in text) == (relax or 'O' in library.get(m)['formula'])
    assert "'finer': [" in gpaw.script(job('cur-SiC-zincblende'))[0]  # a form whose gap nobody knows


def test_advice_and_checks():
    at = bulk('MgO', 'rocksalt', a=4.212)
    a = advisor.advise(at, 'stability', 'quick', 7.8)
    p = a['params']
    assert p['functional'] == 'PBE' and p['ecut'] >= 450 and p['engine'] == 'gpaw'
    assert not [x for x in advisor.validate(at, p, 'stability') if x['level'] == 'error']
    bad = advisor.validate(at, {**p, 'U': {'Mg': 2}}, 'stability')
    assert any('Hubbard' in x['text'] for x in bad if x['level'] == 'error')
    assert all(a['functionals'][f['id']]['fit'] == 'no' for f in methods.FUNCTIONALS if f.get('needs_U'))


def test_time_grows_with_the_competitors():
    few, many = job('cur-SrTiO3-perovskite', most=0), job('cur-SrTiO3-perovskite')
    assert 0 < estimates.estimate(few)['seconds'] < estimates.estimate(many)['seconds']
    names = [o['name'] for o in workflow.orders(many)]
    assert names[0] == 'This material' and 'O2 molecule' in names


# ---------------------------------------------------------------- the page
def test_measured_values_belong_to_one_form():
    assert stability.measured(library.get('cur-NaCl-rocksalt')) == pytest.approx(-411.2 / 96.4853 / 2)
    assert stability.measured(library.get('cur-ZnS-wurtzite')) is None


def test_the_page_of_a_run():
    j = job('cur-MgO-rocksalt')
    r = {
        'energy_eV': -12.0,
        'stability': {
            'phases': [
                phase('MgO', -6.0, 'material'),
                phase('Mg', -1.0, 'element'),
                phase('O2', -4.0, 'element', gas=True, name='O2 molecule', formula='O', moment=2.0),
                phase('MgO2', -5.3, name='MgO2 (Pyrite)'),
            ],
            'left': [],
        },
    }
    s = result_sections.sections(j, r, '')
    page = next(q for q in s['sections'] if q['id'] == 'stability')
    values = {i['label']: i['value'] for i in page['items']}
    assert values['Is it stable?'] == 'Stable' and values['Measured'] == pytest.approx(-3.118, abs=1e-3)
    assert len(page['table']['rows']) == 3
    T = result_trust.trust(j, r, {'status': 'done'}, s['extra'])
    assert any(t['title'] == 'Typical error' for t in T)
    assert 'MgO2 (Pyrite)' in result_tables.tables(j, r, s['extra'])['stability']


def test_a_part_that_fails_does_not_take_the_page_with_it(monkeypatch):
    monkeypatch.setattr(items, 'STRICT', False)
    monkeypatch.setattr(stability, 'sections', lambda *a: 1 / 0)
    j = job('cur-MgO-rocksalt')
    r = {'energy_eV': -12.0, 'gap': {'gap': 4.5, 'metal': False, 'direct': True}}
    s = result_sections.sections(j, r, '')
    assert s['sections'] and 'ZeroDivisionError' in s['extra']['failed'][0]
    T = result_trust.trust(j, r, {'status': 'done'}, s['extra'])
    assert any('failed' in t['title'] for t in T)
