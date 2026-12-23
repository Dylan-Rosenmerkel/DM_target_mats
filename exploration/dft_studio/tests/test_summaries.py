"""Lists of finished runs open at once, also right after the start and for many windows together."""

import json
import os
import threading
import time

import pytest

from studio import config, summaries, workflow


@pytest.fixture
def run(work):
    p = work / 'jobs' / 'a' / 'results.json'
    p.parent.mkdir(parents=True)
    p.write_text('{}')
    return str(p)


def together(f, n=6):
    out = []
    T = [threading.Thread(target=lambda: out.append(f())) for _ in range(n)]
    for t in T:
        t.start()
    for t in T:
        t.join()
    return out


def test_requests_that_arrive_together_share_the_work(run):
    calls = []

    def slow():
        calls.append(1)
        time.sleep(0.05)
        return {'headline': 'gap 1 eV'}

    assert together(lambda: summaries.get(run, slow)) == 6 * [{'headline': 'gap 1 eV'}]
    assert len(calls) == 1


def test_new_results_replace_the_summary(run):
    assert summaries.get(run, lambda: 1) == 1
    assert summaries.get(run, lambda: 2) == 1
    with open(run, 'w') as f:
        f.write('{"gap": 1}')
    assert summaries.get(run, lambda: 2) == 2
    assert summaries.get(run + 'x', lambda: 3) is None


def test_it_lasts_over_a_restart_but_not_over_an_update(run, work, monkeypatch):
    summaries.get(run, lambda: 1)
    summaries.save()
    path = str(work / 'summaries.json')
    assert summaries.Memory(path).runs[os.path.realpath(run)]['value'] == 1
    monkeypatch.setattr(summaries, 'program', lambda: -1.0)
    assert summaries.Memory(path).runs == {}
    monkeypatch.undo()
    with open(path, 'w') as f:
        f.write('{"program": ')  # half a file
    assert summaries.Memory(path).runs == {}


def test_runs_that_are_gone_are_forgotten(run, work):
    summaries.get(run, lambda: 1)
    os.remove(run)
    summaries.save()
    with open(work / 'summaries.json') as f:
        assert json.load(f)['runs'] == {}


def test_the_examples_keep_their_headlines(work):
    first = {j['id']: j['headline'] for j in workflow.listing(examples=True)}
    t = time.time()
    again = {j['id']: j['headline'] for j in workflow.listing(examples=True)}
    assert first == again and time.time() - t < 0.5
    assert first['example-Bi2Se3-topology'].startswith('strong topological insulator')


def test_nobody_sees_half_a_list_of_programs(monkeypatch):
    calls = []

    def ask():
        calls.append(1)
        time.sleep(0.05)
        return {k: {'ok': True} for k in ('gpaw', 'qe', 'abinit', 'vasp', '_mpi')}

    monkeypatch.setattr(config, '_ENG', None)
    monkeypatch.setattr(config, '_find_engines', ask)
    assert {len(x) for x in together(config.engines)} == {5} and len(calls) == 1


def test_a_list_does_not_wait_for_slow_headlines(run):
    go = threading.Event()

    def slow():
        go.wait(10)
        return 'gap 1 eV'

    t = time.monotonic()
    assert summaries.get(run, slow, t + 0.1) is summaries.PENDING and time.monotonic() - t < 1
    assert summaries.get(run, slow, 0) is summaries.PENDING  # still the same work, not a second one
    go.set()
    assert summaries.get(run, lambda: 1 / 0) == 'gap 1 eV'
    assert summaries.get(run, lambda: 1 / 0, 0) == 'gap 1 eV'


def test_an_error_reaches_whoever_asked_and_is_not_remembered(run):
    with pytest.raises(ZeroDivisionError):
        summaries.get(run, lambda: 1 / 0)
    assert summaries.get(run, lambda: 2) == 2


def test_the_page_opens_while_the_examples_are_worked_out(work, monkeypatch):
    monkeypatch.setattr(
        workflow, '_summary', lambda *a: time.sleep(0.15) or {'headline': 'x', 'picture': None}
    )
    t = time.monotonic()
    L = workflow.listing(True, 0.2)
    assert time.monotonic() - t < 1.5 and any(j.get('pending') for j in L)
    L = workflow.listing(True)
    assert all(j['headline'] == 'x' and 'pending' not in j for j in L)
