"""Electron-hole pairs: the numbers read from a run, and the estimate from masses against exact and published values."""

import json
import math

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk, mx2

from studio import excitons as X
from studio import structures as S
from studio.engines import gpaw

RY = 13.605693


# ---------------------------------------------------------------- from masses alone
def test_hydrogen_limits():
    assert X.bound(1, 1) == pytest.approx((RY, 0.529177))
    # a flat hydrogen atom without a layer to screen it: four times the binding, half the radius (exact)
    for m, eps in ((1, 1), (0.1, 5)):
        E, r = X.bound(m, eps, 0, flat=True)
        assert pytest.approx(4 * RY * m / eps**2, rel=1e-4) == E
        assert r == pytest.approx(0.529177 * eps / m / 2, rel=1e-4)


@pytest.mark.parametrize(
    ('mass', 'polarisability', 'published'),
    # MoS2, MoSe2, WS2, WSe2: diffusion Monte Carlo, Mayers et al. 2015 (arXiv:1508.01224), eV; masses and polarisabilities (A) as in
    # Berkelbach et al., Phys. Rev. B 88, 045318 (2013)
    [(0.25, 6.60, 0.5514), (0.27, 8.23, 0.4778), (0.16, 6.03, 0.5191), (0.17, 7.18, 0.4667)],
)
def test_single_layers_against_published_values(mass, polarisability, published):
    assert X.bound(mass, 1, 2 * math.pi * polarisability, flat=True)[0] == pytest.approx(published, abs=0.006)


def test_layer_against_a_second_method():
    """The same problem in a basis of Gaussians, which can only give too little binding."""
    from scipy.linalg import eigh
    from scipy.special import struve, y0

    m, r0 = 0.25, 41.47
    a = np.geomspace(1e-4, 3, 18)
    pair = a[:, None] + a
    r = np.geomspace(1e-6, 200, 6000)
    V = -X.COULOMB * math.pi / 2 / r0 * (struve(0, r / r0) - y0(r / r0))
    potential = np.trapezoid(2 * math.pi * r**2 * V * np.exp(-pair[..., None] * r**2), np.log(r), axis=-1)
    kinetic = X.KINETIC / m * 4 * math.pi * np.multiply.outer(a, a) / pair**2
    E = -eigh(kinetic + potential, math.pi / pair, eigvals_only=True)[0]
    assert 0 <= X.bound(m, 1, r0, flat=True)[0] - E < 5e-4


def test_estimate_for_the_toolbox():
    x = X.estimate(0.067, 0.5, 12.9)
    assert x['donor']['binding'] == pytest.approx(0.00548, abs=2e-5) and x['pair']['radius'] == pytest.approx(
        115.5, abs=0.5
    )
    layer = X.estimate(0.5, 0.5, 1, plane=15.5, thick=6.15, layer=True)
    assert layer['screening'] == pytest.approx(44.6, abs=0.1) and 0.5 < layer['pair']['binding'] < 0.55
    # surroundings that weaken the attraction, such as a substrate, lower the binding
    assert X.estimate(0.5, 0.5, 1, plane=15.5, thick=6.15, around=3.9, layer=True)['pair']['binding'] < 0.3


# ---------------------------------------------------------------- from a run
def cloud(cell, n, b, centres):
    """Shares of the k-points of a pair exp(-r / b) that lives in valleys around `centres` (fractions)."""
    d = sum(v > 1 for v in n)
    k = np.array([np.array(i) / n for i in np.ndindex(*n)])
    B = 2 * math.pi * np.linalg.inv(cell).T
    p = 0
    for c in centres:
        q = k - np.array(c)
        images = np.array(list(np.ndindex(3, 3, 3))) - 1
        distance = np.min([np.linalg.norm((q + i) @ B, axis=1) for i in images], axis=0)
        p = p + (1 + (b * distance) ** 2) ** (-4 if d == 3 else -3)
    return k, p / p.sum()


def valleys():
    """The function of the job script that counts them."""
    from studio.engines import gpaw_excited

    text = gpaw_excited.BSE.replace('{{', '{').replace('}}', '}')
    text = text[text.index('def valleys(') : text.index('def one_by_one(')]

    def count(share, k, n):
        scope = {'np': np, 'KPTS': n}
        exec(text, scope)
        return scope['valleys'](share, k)

    return count


@pytest.mark.parametrize('b', [4.0, 8.0])
def test_radius_of_a_pair(b):
    cell = 5.43 / 2 * (1 - np.eye(3))
    n = (24, 24, 24)
    k, p = cloud(cell, n, b, [(0, 0, 0)])
    assert valleys()(p, k, n) == 1
    assert X.radius(1 / (p**2).sum(), 1, np.array(n)[:, None] * cell) == pytest.approx(b, rel=0.05)


def test_radius_of_a_pair_in_two_valleys_of_a_layer():
    cell = np.array([[3.18, 0, 0], [-1.59, 1.59 * math.sqrt(3), 0], [0, 0, 20]])
    n = (36, 36, 1)
    k, p = cloud(cell, n, 9.0, [(1 / 3, 1 / 3, 0), (2 / 3, 2 / 3, 0)])
    assert valleys()(p, k, n) == 2
    assert X.radius(1 / (p**2).sum(), 2, 36 * cell[:2]) == pytest.approx(9.0, rel=0.03)


def test_a_state_with_a_node_is_one_valley():
    """Like 2p of hydrogen: nothing at the centre, the largest shares all around it."""
    n = (6, 6, 6)
    k = np.array([np.array(i) / n for i in np.ndindex(*n)])
    q = (k + 0.5) % 1 - 0.5
    r2 = (q**2).sum(axis=1)
    p = r2 * np.exp(-r2 / 0.02)
    assert valleys()(p / p.sum(), k, n) == 1


def lithium_fluoride():
    at = bulk('LiF', 'rocksalt', a=4.026)
    x = {
        'edge': 14.2,
        'layer': False,
        'list': [
            {
                'E': 11.98,
                'count': 3,
                'f': [0.46],
                'points': 23.1,
                'valleys': 1,
                'k': [0, 0, 0],
                'from': 0,
                'to': 0,
            },
            {
                'E': 13.62,
                'count': 3,
                'f': [1e-9],
                'points': 13.5,
                'valleys': 1,
                'k': [0, -1 / 6, 0],
                'from': -1,
                'to': 0,
            },
            {
                'E': 14.40,
                'count': 3,
                'f': [0.05],
                'points': 7.6,
                'valleys': 4,
                'k': [0.5, 0, 0],
                'from': -2,
                'to': 0,
            },
        ],
    }
    return at, x


def test_section_of_the_result_page():
    at, x = lithium_fluoride()
    job = {'params': {'kpts': [6, 6, 6]}, 'structure': S.to_dict(at)}
    extra = {}
    (section,) = X.sections(job, at, x, extra)
    json.dumps([section, extra['excitons']])
    assert [q['bright'] for q in extra['excitons']] == [True, False, True]
    rows = section['table']['rows']
    assert len(rows) == 2  # the third lies above the gap
    assert (
        rows[0][:4] == [11.98, 2.22, 'Bright', 3] and rows[0][5] == 'Γ, highest filled to lowest empty band'
    )
    assert rows[1][2] == 'Dark' and rows[1][5].startswith('k = 0 -0.167 0, second filled')
    assert X.namer(at)([0.5, 0, 0]) == 'L'  # not written like the L of the list, but the same by symmetry
    notes = []
    X.trust(job, at, extra['excitons'], lambda *a: notes.append(a))
    assert '6 × 6 × 6' in notes[0][2]


def test_a_grid_too_coarse_for_the_pair_says_so():
    """GaN on 4 x 4 x 3 points: everything on one of them. The binding is 0.02 eV in truth and comes out as 0.33."""
    at = bulk('GaN', 'wurtzite', a=3.19, c=5.189)
    pair = {
        'E': 3.17,
        'count': 2,
        'f': [0.5, 0.5, 0],
        'points': 1.0,
        'valleys': 1,
        'k': [0, 0, 0],
        'from': 0,
        'to': 0,
    }
    job, extra, notes = {'params': {'kpts': [4, 4, 3]}}, {}, []
    (section,) = X.sections(job, at, {'edge': 3.5, 'layer': False, 'list': [pair]}, extra)
    assert {i['label']: i['value'] for i in section['items']}['Its size'].startswith('over ')
    X.trust(job, at, extra['excitons'], lambda *a: notes.append(a))
    assert notes[0][0] == 'warn' and 'larger than this box' in notes[0][2]


def test_cutoff_of_the_attraction():
    from studio.engines.gpaw_excited import attraction_cutoff

    layer = Atoms('MoS2', cell=[[3.16, 0, 0], [-1.58, 2.7366, 0], [0, 0, 18]], pbc=True)
    assert attraction_cutoff(S.to_dict(bulk('LiF', 'rocksalt', a=4.026))) == 100
    assert 40 <= attraction_cutoff(S.to_dict(layer)) <= 60


def test_script_for_a_layer_and_a_crystal():
    def script(at, kpts):
        params = {
            'functional': 'PBE',
            'ecut': 400,
            'kpts': kpts,
            'smearing': 0.01,
            'conv': 1e-6,
            'fmax': 0.05,
            'options': {'kernels': ['RPA', 'BSE']},
        }
        text = gpaw.script({'goal': 'tddft', 'name': 'x', 'structure': S.to_dict(at), 'params': params})[0]
        compile(text, 'calc.py', 'exec')
        return text

    layer = mx2('MoS2', vacuum=8)
    layer.pbc = True
    text = script(layer, [6, 6, 1])
    assert "truncation='2D', q0_correction=True" in text and 'atoms.pbc = [True, True, False]' in text
    text = script(bulk('Si'), [4, 4, 4])
    assert "truncation='2D'" not in text and 'atoms.pbc = ' not in text


def test_the_pair_spectrum_does_not_stand_for_the_material():
    """Its few bands miss most of the strength: LiF with 6 x 6 x 6 k-points had a dielectric constant of 1.41 in it, against 1.68 in the RPA."""
    from studio import response

    one = {'x': {'eps1': [1.4], 'eps2': [0], 'elf': [0]}}
    r = {'tddft': {'w': [0], 'kernels': {'RPA': one, 'BSE': one}}}
    assert response.optics_of(r)['kernel'] == 'RPA'
    assert response.optics_of(r, 'BSE')['kernel'] == 'BSE'
