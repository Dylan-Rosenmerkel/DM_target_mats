"""Can it be made: free energies, gases, reactions between powders, the range of formation and the first small crystals."""

import json
import math
import os
import re

import numpy as np
import pytest

from studio import config, library, server_answers, stability
from studio import structures as S
from studio import synthesis as Y

KJ = 96.4853  # kJ / mol in 1 eV
# measured at 298 K: heat of formation (kJ/mol), entropy (J/(mol K)), volume per atom (A^3)
KNOWN = {
    'MgO': (-601.6, 26.95, 9.35),
    'Al2O3': (-1675.7, 50.92, 8.49),
    'Fe2O3': (-824.2, 87.40, 10.05),
    'Fe3O4': (-1118.4, 146.4, 10.56),
    'TiO2': (-944.0, 50.62, 10.40),
    'CaF2': (-1228.0, 68.5, 13.6),
    'NaCl': (-411.2, 72.1, 22.4),
    'ZnS': (-206.0, 57.7, 19.8),
}
ENTROPY = {
    'Mg': 32.67,
    'Al': 28.30,
    'Fe': 27.32,
    'Ti': 30.72,
    'Ca': 41.59,
    'Na': 51.3,
    'Zn': 41.63,
    'S': 32.05,
}
GAS = {'O': 205.15 / 2, 'F': 202.79 / 2, 'Cl': 223.08 / 2}


def counts(text):
    return {e: int(k or 1) for e, k in re.findall(r'([A-Z][a-z]?)(\d*)', text)}


def phases(*L, functional='r2SCAN'):
    """The phases of a run in which every crystal has its measured heat of formation; elements lie at zero."""
    raw = []
    for i, text in enumerate(L):
        n = counts(text)
        N = sum(n.values())
        raw.append(
            {
                'name': 'This material' if not i else text,
                'role': 'material' if not i else 'element' if len(n) == 1 else 'competitor',
                'formula': text,
                'symbols': [e for e, k in n.items() for _ in range(k)],
                'energy': KNOWN[text][0] / KJ if len(n) > 1 else 0.0,
                'volume': N * (KNOWN[text][2] if len(n) > 1 else 15.0),
                'gas': len(n) == 1 and text in GAS,
            }
        )
    x = stability.summary({'phases': raw}, functional)
    return Y.Phases(x, {'phases': raw}, functional)


@pytest.mark.parametrize('text', KNOWN)
def test_free_energies_at_room_temperature_are_the_measured_ones(text):
    """The descriptor and the tables together, against heat of formation and entropies measured one by one."""
    n = counts(text)
    P = phases(text, *n)
    H, s, _ = KNOWN[text]
    measured = H - 0.29815 * (s - sum(k * {**ENTROPY, **GAS}[e] for e, k in n.items()))
    assert P.G(300.0)[0, 0] * sum(n.values()) * KJ == pytest.approx(measured, abs=0.03 * KJ * sum(n.values()))


def test_vibrations_give_the_free_energy_of_an_oscillator():
    e = np.linspace(0, 60, 3001)
    dos = np.exp(-0.5 * ((e - 30) / 0.05) ** 2)
    T, w = np.array([300.0, 900.0]), 0.030

    def F(T):
        return 3 * (w / 2 + Y.KB * T * np.log(1 - np.exp(-w / (Y.KB * T))))

    U = 3 * w * (0.5 + 1 / (math.exp(w / (Y.KB * 298.15)) - 1))
    assert Y.from_vibrations(e, dos, 2, T) == pytest.approx(F(T) - U, abs=1e-5)


def test_mixtures_are_those_of_a_linear_programme():
    rng = np.random.default_rng(3)
    for _ in range(12):
        n = [dict(zip('ABC', map(int, k))) for k in rng.integers(0, 4, (9, 3)) if k.sum()]
        n = [{e: k for e, k in x.items() if k} for x in n] + [{'A': 1}, {'B': 1}, {'C': 1}]
        G = rng.normal(0, 1, len(n))
        share = np.array([[x.get(e, 0) / sum(x.values()) for e in 'ABC'] for x in n])
        goal = {'A': 2, 'B': 1, 'C': 3}
        E, _ = Y.lowest(Y.mixes(share, np.array([2, 1, 3]) / 6), G[:, None])
        assert E[0] == pytest.approx(stability.mixture(goal, list(zip(n, G)))[0], abs=1e-9)


def test_iron_oxides_give_up_oxygen_one_after_the_other():
    P = phases('Fe2O3', 'Fe', 'O', 'Fe3O4')
    m = Y.gas_map(P, 'O')
    assert m['names'][m['mine']] == 'Fe2O3' and set(m['names']) == {'Fe2O3', 'Fe3O4', 'Fe'}
    T = 1200.0
    column = [row[m['T'].index(T)] for row in m['which']]
    order = list(dict.fromkeys(m['names'][i] for i in column))
    assert order == ['Fe', 'Fe3O4', 'Fe2O3']  # with more and more oxygen
    # 4 Fe3O4 + O2 -> 6 Fe2O3 is in balance where the pressure is exp(dG / kT)
    G = P.G(T)[:, 0]
    edge = (6 * 5 * G[0] - 4 * 7 * G[3]) / (Y.KB * T * math.log(10))
    i = next(i for i, c in enumerate(column) if m['names'][c] == 'Fe2O3')
    assert m['p'][i - 1] <= edge <= m['p'][i]
    # and the crystal is counted as falling apart below that pressure
    for factor, holds in ((10, True), (0.1, False)):
        above = Y.against_heat(P, {'O': 10**edge * factor}, [T])['above'][0]
        assert (above < 0) == holds


def test_a_compound_without_the_gas_does_not_care_about_it():
    P = phases('ZnS', 'Zn', 'S')
    assert P.open == [] and P.G(900.0, {'O': 1e-9}) == pytest.approx(P.G(900.0))
    assert Y.gas_map(phases('NaCl', 'Na', 'Cl'), 'Cl')['names'][0] in ('Na', 'NaCl')


class Made:
    """Phases with free energies chosen by hand."""

    def __init__(self, target, **G):
        self.n = [counts(target), *(counts(k) for k in G if k != target)]
        self.elements = list(self.n[0])
        self.target, self.values = self.n[0], [G[target], *(v for k, v in G.items() if k != target)]
        self.share = np.array([[n.get(e, 0) / sum(n.values()) for e in self.elements] for n in self.n])
        self.L = [{'gas': False, 'name': stability.formula(n)} for n in self.n]

    def G(self, T, p=None):
        return np.array(self.values)[:, None] * np.ones(len(np.atleast_1d(T)))


def test_powders_react_in_pairs():
    P = Made('SrSn2As2', SrSn2As2=-0.60, Sr=0.0, Sn=0.0, As=0.0, SnAs=-0.10)
    x = Y.steps(P, 1000, [1, 2, 3])
    assert [s['into'] for s in x['steps']] == ['SnAs', 'SrSn2As2'] and x['ends'] == 'material'
    assert x['steps'][0]['drive'] == pytest.approx(100) and x['steps'][0]['left'] == {'Sr': 0.2, 'SnAs': 0.8}
    # what the second pair sets free, per atom: the crystal minus four fifths of SnAs
    assert x['steps'][1]['drive'] == pytest.approx(600 - 80)
    assert Y.steps(P, 1000, [1, 4])['ends'] == 'material'
    with pytest.raises(ValueError, match='do not add up'):
        Y.steps(P, 1000, [1, 2])
    routes = Y.ways(P, 1000)
    assert routes[0]['text'] == 'Sr + 2 SnAs → SrSn2As2' and routes[0]['direct']
    assert routes[1]['drive'] == pytest.approx(600) and not routes[1]['direct']
    assert P.n[routes[1]['first']['phase']] == {'Sn': 1, 'As': 1}


def test_a_powder_can_get_stuck():
    """KB takes all of B, and K2B does not form from K and KB."""
    P = Made('K2B', K2B=-0.30, K=0.0, B=0.0, KB=-0.60)
    assert Y.against_heat(P, T=[500])['above'][0] == pytest.approx(1000 * (-0.30 + 0.40))
    x = Y.steps(P, 500, [1, 2])
    assert [s['into'] for s in x['steps']] == ['KB'] and x['ends'] == 'stuck'
    assert all(r['drive'] < 0 for r in Y.ways(P, 500) if 'KB' in r['text'].split('→')[0])


def test_the_range_of_formation():
    P = Made('K2BC', K2BC=-1.0, K=0.0, B=0.0, C=0.0, KB=-0.5, KC=-0.3, K2C=-0.35)
    w = Y.window(P, 500)
    assert w['elements'] == ['K', 'B'] and w['last'] == 'C' and w['open']
    ring = np.array(w['corners'])
    # a point is inside when no other phase would gain by forming
    rng = np.random.default_rng(1)
    centre = ring.mean(0)
    for _ in range(300):
        a, b = rng.uniform([-2.2, -4.2], [0.1, 0.1])
        c = -4.0 - 2 * a - b
        level = {'K': a, 'B': b, 'C': c}
        good = all(
            sum(k * level[e] for e, k in n.items()) <= g * sum(n.values())
            for n, g in zip(P.n[1:], P.values[1:])
        )
        turned = np.roll(ring, -1, axis=0) - ring
        side = turned[:, 0] * (b - ring[:, 1]) - turned[:, 1] * (a - ring[:, 0])
        same = turned[:, 0] * (centre[1] - ring[:, 1]) - turned[:, 1] * (centre[0] - ring[:, 0])
        assert good == bool((side * same > 0).all())
    two = Y.window(phases('MgO', 'Mg', 'O'), 300)
    assert (
        two['high'] == 0
        and two['low'] == pytest.approx(-569 / KJ, abs=0.1)
        and two['ends'] == ['Mg', '1/2 O2']
    )


def test_the_first_small_crystals():
    gamma, drive, T = 0.05, 0.02, 1000  # eV/A^2, eV/A^3
    x = Y.nucleation(drive, T, Y.ball(gamma))
    assert x['barrier'] == pytest.approx(16 * math.pi * gamma**3 / (3 * drive**2))
    assert x['across'] == pytest.approx(2 * 2 * gamma / drive)  # twice the critical radius 2 gamma / g
    assert x['kT'] == pytest.approx(x['barrier'] / (Y.KB * T)) and Y.nucleation(-1, T, 1) is None
    # a cube, stored by facets.py in units of its own size: 32 gamma^3 / g^2
    from studio import facets

    six = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]
    b = facets.shape(
        S.from_dict(library.get('cur-MgO-rocksalt')), [{'hkl': [1, 0, 0], 'family': six, 'gamma': gamma}]
    )
    assert Y.nucleation(drive, T, Y.grown(b))['barrier'] == pytest.approx(32 * gamma**3 / drive**2, rel=1e-6)


def test_the_oxygen_correction_leaves_the_molecule_where_it_is():
    P = phases('MgO', 'Mg', 'O', functional='PBE')
    assert P.corrected and P.H[0] == pytest.approx(-601.6 / KJ / 2 - 0.34) and P.H[2] == 0
    assert not phases('MgO', 'Mg', 'O').corrected


def test_error_depends_on_what_is_compared():
    job = {'params': {'functional': 'PBE'}}
    c = Y.Case.__new__(Y.Case)
    c.job, c.P = job, phases('Fe2O3', 'Fe', 'O', 'Fe3O4')
    elements, alone = np.array([0, 0.4, 0.6, 0]), np.array([1.0, 0, 0, 0])
    high, low = c.error(0, elements)
    assert high < low  # PBE finds compounds too weakly bound, never the other way round
    assert c.error(1000, alone)[0] < c.error(1000, elements)[0]
    job['params']['functional'] = 'HSE06'
    assert c.error(0, elements)[0] == c.error(0, elements)[1]


def read(name):
    d = os.path.join(config.EXAMPLES, name)
    with open(os.path.join(d, 'job.json')) as f, open(os.path.join(d, 'results.json')) as g:
        return json.load(f), json.load(g)


def test_the_page_of_a_run():
    x = Y.report(*read('example-SrSn2As2-stability'), {'T': 1000})
    json.dumps(x, allow_nan=False)
    assert x['verdict']['word'] == 'Worth trying' and 'Sr and As' in x['verdict']['note']
    state = {e['key']: e['state'] for e in x['evidence']}
    assert state['hull'] == 'good' and state['heat'] == 'good'
    assert x['heat']['cold'] == pytest.approx(-0.503, abs=0.01) and x['maps'] == []
    assert x['routes'][0]['text'] == 'Sr + 2 SnAs → SrSn2As2'
    y = Y.path(*read('example-SrSn2As2-stability'), {'T': 1000, 'start': [1, 2, 3]})
    assert [s['into'] for s in y['steps']][0] == 'SnAs'
    with pytest.raises(ValueError, match='two to five'):
        Y.path(*read('example-SrSn2As2-stability'), {'start': [1]})
    assert any(r['id'] == 'example-TiCu-stability' for r in Y.runs())


def test_what_the_page_refuses():
    job, r = read('example-SrSn2As2-stability')
    with pytest.raises(ValueError, match='no energies'):
        Y.report(job, {})
    one = {'phases': [dict(r['stability']['phases'][1], role='material'), r['stability']['phases'][1]]}
    with pytest.raises(ValueError, match='not made from others'):
        Y.report(job, {'stability': one})


def test_verdicts():
    """Every answer that the page can give, from the state of its questions."""

    class C:
        P = phases('Fe2O3', 'Fe', 'O', 'Fe3O4')

    def word(cold=-0.1, **state):
        L = [
            {'key': k, 'state': v}
            for k, v in {'hull': 'good', 'heat': 'good', 'shape': 'good', **state}.items()
        ]
        return Y.verdict(C, L, cold)['word']

    assert word() == 'Worth trying' and word(shape='open') == 'Worth trying'
    assert word(shape='bad') == 'Not like this' and word(elastic='bad') == 'Not like this'
    assert word(0.12, hull='bad') == 'Unlikely' and word(0.02, hull='unsure') == 'Perhaps'
    assert word(heat='bad') == 'Perhaps'


def test_warmth():
    assert Y.warmth({'sure': None, 'maybe': None})[0] == 'bad'
    assert Y.warmth({'sure': [300, 2000], 'maybe': [300, 2000]})[0] == 'good'
    assert 'Heat helps' in Y.warmth({'sure': [900, 2000], 'maybe': [500, 2000]})[1]
    assert 'Above 1200 K' in Y.warmth({'sure': [300, 800], 'maybe': [300, 1200]})[1]


def test_plates_with_the_right_spacing():
    L = Y.plates(S.from_dict(library.get('cur-AlAs-zincblende')))
    # germanium and GaAs have nearly the same spacing as AlAs
    assert {x['on'] for x in L[:4]} == {'GaAs', 'Germanium'} and L[0]['strain'] < 0.3
    # one unit of the square face: a^2 / 2
    assert min(x['area'] for x in L if x['on'] == 'GaAs' and x['face'] == '(100)') == pytest.approx(
        5.65**2 / 2, rel=0.03
    )
    assert all(x['strain'] <= 4 for x in L)


def test_the_server_answers():
    q = {'id': 'example-TiCu-stability', 'T': 900}
    assert server_answers.POST['synthesis'](q)['formula'] == 'TiCu'
    assert server_answers.POST['synthesis_path']({**q, 'start': [1, 2]})['ends'] in (
        'material',
        'mixture',
        'stuck',
    )
    assert any(r['id'] == q['id'] for r in server_answers.GET['synthesis_runs']({})['runs'])
    assert server_answers.GET['synthesis_plates'](q)['plates']
