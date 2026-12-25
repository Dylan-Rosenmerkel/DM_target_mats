"""The work of Studio's own searches must not creep up. tests/speed.py measures more, and the time."""

import json

import pytest

import speed


@pytest.fixture(scope='module')
def reference():
    with open(speed.REFERENCE) as f:
        return json.load(f)


def test_every_case_has_a_reference(reference):
    assert set(reference) == set(speed.CASES)


@pytest.mark.parametrize('name', ['Si', 'MgO', 'Al vacancy', 'Cu-Au alloy'])
def test_no_more_work_than_before(name, reference, monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)  # the engine writes its results where it runs
    try:
        energy, work = speed.CASES[name]()
    except speed.Missing as e:
        pytest.skip(str(e))
    new = {'energy': energy, 'work': work, 'time': 0}
    assert speed.judge(name, new, reference[name]) == []


def test_worse_is_noticed():
    old = {'energy': -100.0, 'work': 2000, 'time': 10.0}
    assert speed.judge('Si', old, old) == []
    assert speed.judge('Si', {**old, 'work': 2200}, old) == ['more work']
    assert speed.judge('Si', {**old, 'time': 15.0}, old) == ['slower']
    assert speed.judge('Si', {**old, 'energy': -99.99}, old)[0].startswith('energy off by +10')
