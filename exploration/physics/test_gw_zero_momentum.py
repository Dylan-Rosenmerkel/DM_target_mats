"""The integration rules and the stored result of gw_zero_momentum.py.   python -m pytest exploration/physics"""

import json

import gw_zero_momentum as S
import numpy as np
import pytest


@pytest.fixture(scope='module')
def data():
    return json.loads(S.INPUT.read_text())


@pytest.fixture(scope='module')
def out(data):
    return S.analyse(data)


def gauss(Q, width=0.35):
    return np.exp(-(Q**2).sum(1) / 2 / width**2)


EXACT = (
    S.E2 * 4 * np.pi / (2 * np.pi) ** 3 * 4 * np.pi * 0.35 * np.sqrt(np.pi / 2)
)  # the integral of gauss() times 4 pi e^2 / Q^2


def test_spherical_points_integrate_a_smooth_function():
    Q, w = S.ball()
    assert S.E2 / (2 * np.pi**2) * w @ gauss(Q) == pytest.approx(EXACT, rel=2e-3)


def test_consistent_weights_are_right_and_the_sphere_is_not(data):
    cell = np.array(data['cell'])
    Q = S.grid(cell, 6)[1]
    assert S.consistent(cell, 6, Q) @ gauss(Q) == pytest.approx(EXACT, rel=2e-3)
    assert S.sphere(cell, 6, Q) @ gauss(Q) > 1.04 * EXACT  # a sphere is a poor stand-in for a flat cell


def test_the_error_of_the_sphere_shrinks_as_one_over_K(data):
    cell = np.array(data['cell'])
    e4, e8 = (
        S.sphere(cell, K, np.zeros((1, 3)))[0] - S.consistent(cell, K, np.zeros((1, 3)))[0] for K in (4, 8)
    )
    assert e4 == pytest.approx(2 * e8, rel=1e-3)


def test_the_bands_start_pure_and_swap(data):
    for line in data['lines'].values():
        q, filled, empty = np.array(line).T
        assert (
            q[0] == 0 and filled[0] == pytest.approx(1, abs=1e-3) and empty[0] == pytest.approx(0, abs=1e-3)
        )
        assert (
            filled[1] > 0.98 and empty[1] < 0.02
        )  # no jump: a jump here means that the wrong bands were taken
    q, filled, empty = np.array(data['lines']['plane']).T
    assert 0.04 < q[np.argmax(empty > filled)] <= 0.05


def test_unknown_momenta_are_refused(data):
    find = S.Finder(data['overlaps'], data['rotations'])
    with pytest.raises(KeyError):
        find(np.array([[0.0123, 0.0456, 0.0789]]))


@pytest.mark.parametrize(('code', 'left'), [('GPAW', 0.08), ('Yambo', 0.03)])
def test_exchange_no_longer_depends_on_the_grid(out, code, left):
    for row in out['exchange'][code].values():
        raw, corrected = np.array([v for K, v in row.items() if K > 2]).T
        assert np.ptp(raw) > 0.9 and np.ptp(corrected) < left


def test_full_frequency_runs_agree_after_the_correction(out):
    runs = [x for x in out['shift'] if x['run'] == 'project, full frequency']
    assert np.ptp([x['raw'] for x in runs]) > 0.08
    assert np.ptp([x['corrected'] for x in runs]) < 0.015


def test_both_treatments_agree_after_the_correction(out):
    a, b = (
        next(x for x in out['shift'] if (x['treatment'], x['K'], x['cutoff']) == (how, 4, 100))
        for how in ('consistent', 'sphere')
    )
    assert abs(a['raw'] - b['raw']) > 0.1
    assert abs(a['corrected'] - b['corrected']) < 0.01


def test_the_two_codes_come_closer(out):
    pick = lambda name, key: np.array([x[key] for x in out['shift'] if x['run'] == name])  # noqa: E731
    fit = lambda y: np.polyfit([1 / 4, 1 / 6, 1 / 8], y, 1)[1]  # noqa: E731
    yambo, gpaw = 'project, Yambo, plasmon pole', 'project, plasmon pole'
    assert np.ptp(pick(yambo, 'corrected')) < np.ptp(pick(yambo, 'raw'))
    assert abs(fit(pick(yambo, 'raw')) - fit(pick(gpaw, 'raw'))) > 0.12
    assert abs(pick(yambo, 'corrected')[-1] - pick(gpaw, 'corrected')[-1]) < 0.09


def test_the_order_stays_undecided(out):
    r, critical = out['result'], out['critical_shift']
    assert abs(r['converged_grid_and_cutoff'] - critical) < r['uncertainty']
    assert r['old_fit_in_1_over_K'] < critical - 0.1
    assert r['same_from_a_normal_start'] < critical < r['converged_grid_and_cutoff']
