"""What the interface offers against what was tried (data/functional_tests.json, data/goal_tests.json; written by run_functionals.py).

A run that ends is not yet a result: the numbers of different programs and functionals are compared here as well."""

import re

import pytest

from studio import methods as M
from studio import support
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
    The built-in engine gives the smallest gap in the whole zone, which lies up to 0.25 eV lower."""
    for f, v in GAPS.items():
        same = {e: r['gap'] for e, r in v.items() if r['ok'] and e != 'builtin'}
        if len(same) < 2:
            continue
        spread, limit = max(same.values()) - min(same.values()), 0.1 + 0.05 * max(same.values())
        assert spread < limit, (f, same)
        whole = v.get('builtin')
        if whole:
            assert min(same.values()) - 0.25 < whole['gap'] < max(same.values()), (f, same, whole)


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
    assert not odd
