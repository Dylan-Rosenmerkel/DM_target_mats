"""What the interface offers against what was tried (data/functional_tests.json, data/goal_tests.json; written by run_functionals.py).

A run that ends is not yet a result: the numbers of different programs and functionals are compared here as well."""

import re

import pytest
from ase.build import molecule

from studio import advisor, library, support, tools
from studio import methods as M
from studio import structures as S
from studio.files import data

GAPS, GOALS = data('functional_tests'), data('goal_tests')
TRIED = [(f, 'scf', e, r) for f, v in GAPS.items() for e, r in v.items()] + [
    (f, g, e, r) for g, t in GOALS.items() for f, v in t.items() for e, r in v.items()
]


def number(text):
    return float(re.search(r'-?\d+(\.\d+)?', text)[0])


def test_nothing_is_offered_that_failed():
    failed = [x[:3] for x in TRIED if not x[3]['ok']]
    offered = [(f, g, e) for f, g, e in failed if e in support.possible(M.functional(f), g)]
    assert not offered


def crystals():
    """One of each kind that the advice tells apart: {name: (structure, what the page knows about its gap and unpaired electrons)}."""
    ids = (
        'cur-Si-diamond cur-GaAs-zincblende cur-NaCl-rocksalt cur-Al-fcc cur-Fe-bcc cur-NiO-rocksalt cur-Bi2Se3-tetradymite cur-Se-trigonalSe '
        'cur-SrTiO3-perovskite prj-SrSn2As2 cur-MoS2-2H'
    ).split()
    out = {}
    for i in ids:
        r = library.get(i)
        out[i] = S.primitive(S.from_dict(r)), {'gap': r.get('gap_exp'), 'unpaired': r.get('unpaired')}
    out['one layer of MoS2'] = tools.monolayer(out['cur-MoS2-2H'][0], 12.0), {}
    out['water'] = molecule('H2O', vacuum=5, pbc=True), {}
    return out


CRYSTALS = crystals()


@pytest.mark.parametrize('goal', [g['id'] for g in M.GOALS])
def test_all_that_is_recommended_was_tried(goal):
    """TB09, the advice for the optics of semiconductors, stopped with an error for two days: nobody had recorded that it was never tried."""
    never = {}
    for name, (at, known) in CRYSTALS.items():
        for quality in ('quick', 'standard', 'tight'):
            p = advisor.advise(at, goal, quality, **known)['params']
            if not any(x['ok'] for f, g, e, x in TRIED if (f, g, e) == (p['functional'], goal, p['engine'])):
                never.setdefault((p['functional'], p['engine']), name)
    assert not never


def test_tb09_is_not_recommended_for_empty_space_and_metals():
    layer, silicon, aluminium = (
        CRYSTALS[x][0] for x in ('one layer of MoS2', 'cur-Si-diamond', 'cur-Al-fcc')
    )

    def said(at, p):
        return [(x['level'], x['text']) for x in advisor.validate(at, p, 'optics')]

    p = advisor.advise(silicon, 'optics', gap=1.17)['params']
    assert p['functional'] == 'TB09' and not said(silicon, p)
    assert advisor.advise(aluminium, 'optics', gap=0.0)['params']['functional'] == 'PBE'
    for goal in ('optics', 'transport'):
        assert advisor.advise(layer, goal, gap=1.4)['params']['functional'] == 'PBE'
    assert advisor.advise(layer, 'scf')['functionals']['TB09']['fit'] == 'avoid'
    assert [level for level, text in said(layer, dict(p, kpts=[8, 8, 1])) if 'With empty space' in text] == [
        'warn'
    ]


def test_vasp_finds_bands_of_any_functional_in_one_run():
    """Its inputs have the path in KPOINTS_OPT for hybrids and meta-GGAs; only pw.x cannot do it."""
    for name in ('PBE', 'r2SCAN', 'HSE06', 'TB09'):
        for goal in ('bands', 'dos'):
            assert 'vasp' in support.possible(M.functional(name), goal), (name, goal)
    assert 'qe' not in support.possible(M.functional('HSE06'), 'bands')


def test_every_run_has_a_result():
    empty = [x[:3] for x in TRIED if x[3]['ok'] and not x[3].get('result') and x[3].get('gap') is None]
    assert not empty


def test_programs_agree_on_the_gap_of_silicon():
    """On the same grid, with different treatments of the inner electrons. Hybrids of Quantum ESPRESSO once were off by more than 1 eV.
    The built-in engine gives the smallest gap in the whole zone. It lies lower, and by more where the bands are wider: 0.13 eV with PBE and 0.35 with
    exact exchange alone, whose gap on the grid itself is 6.98 eV."""
    for f, v in GAPS.items():
        if M.functional(f).get('needs_U'):
            continue  # the same U acts on different shapes of the p orbital in GPAW and Quantum ESPRESSO
        same = {e: r['gap'] for e, r in v.items() if r['ok'] and e != 'builtin'}
        if len(same) < 2:
            continue
        spread, limit = max(same.values()) - min(same.values()), 0.1 + 0.05 * max(same.values())
        assert spread < limit, (f, same)
        whole = v.get('builtin')
        if whole:
            low = min(same.values())
            assert low - 0.2 - 0.05 * low < whole['gap'] < max(same.values()), (f, same, whole)


@pytest.mark.parametrize(
    ('goal', 'low', 'high'),
    [
        ('elastic', 85, 130),  # GPa; measured 98
        ('phonons', 62, 82),  # meV; measured 64, and exact exchange alone makes bonds too stiff
    ],
)
def test_silicon_is_silicon_with_every_functional(goal, low, high):
    """Coarse settings, so only the size: a number outside means that something is wrong and not merely imprecise."""
    odd = {
        (f, e): r['result']
        for f, v in GOALS.get(goal, {}).items()
        for e, r in v.items()
        if r['ok'] and not M.functional(f).get('needs_U') and not low < number(r['result']) < high
    }
    if (
        goal == 'elastic'
    ):  # exact exchange needs a finer grid: 152, 137 and 133 GPa on 2, 3 and 4 momenta along each direction
        assert 130 < number(odd.pop(('EXX', 'builtin'))) < 160
    assert not odd
