"""Migdal effect: the rate against the project's own code, the page of a run, and the job script with a real run."""

import importlib.util
import math
import os
import sys

import numpy as np
import pytest
from ase.build import bulk

from dmtargets import constants as C
from dmtargets.halo import eta
from studio import (
    REPO,
    advisor,
    dm,
    estimates,
    migdal,
    report,
    result_sections,
    result_tables,
    result_trust,
    runner,
)
from studio import structures as S

W = np.arange(0.25, 40, 0.25)


def finished(symbols='Si2', gap=1.2, **more):
    """A run as its job script leaves it, with a made-up S(w)."""
    at = bulk('Si', a=5.43) if symbols == 'Si2' else bulk('GaAs', 'zincblende', a=5.65)
    els = list(dict.fromkeys(at.get_chemical_symbols()))
    y = np.where(W > 3, 0.02 * (W - 3) * np.exp(-W / 9), 0)
    job = {
        'name': 'test',
        'goal': 'migdal',
        'engine': 'gpaw',
        'structure': S.to_dict(at),
        'params': {'functional': 'PBE', 'engine': 'gpaw', 'ecut': 350, 'kpts': [4, 4, 4], 'smearing': 0.02},
    }
    x = {
        'w': W.tolist(),
        'S': {e: (y * (i + 1)).tolist() for i, e in enumerate(els)},
        'usual': {e: (4 * y).tolist() for e in els},
        'charge': dict.fromkeys(els, 4),
        'bands': 38,
        'top': 41.0,
        'screen': 4.5,
        'momenta': 8,
        'scissor': 0.6,
        **more,
    }
    return job, {'energy_eV': -10.0, 'gap': {'gap': gap - 0.6, 'metal': False, 'direct': False}, 'migdal': x}


@pytest.mark.parametrize('mediator', [math.inf, 1e4])
@pytest.mark.parametrize('mass', [3e6, 3e7, 1e9])
def test_rate_against_the_project(mass, mediator, monkeypatch):
    """research/ldm_models integrates over speeds and recoils one after the other; here one closed formula does both. That module uses a
    faster halo by default and sets the mediator factor to 1 at q = 0 instead of q = m v0."""
    folder = os.path.join(REPO, 'research', 'ldm_models')
    if importlib.util.find_spec('ldm') is None:
        monkeypatch.syspath_prepend(folder)
    portal = pytest.importorskip('ldm.higgs_portal')
    s = migdal.source(*finished())
    w, mine = migdal.spectrum(s, mass, mediator, 1e-38)
    chance = migdal.speed2('Si', 1.0) * s['K']['Si']  # per eV, at a recoil of 1 eV
    monkeypatch.setattr(portal, 'migdal_I', lambda resp, omega, zion=None: np.interp(omega, w, chance))
    halo = {f'{k}_kms': getattr(C, k) * C.c_kms for k in ('v0', 'vE', 'vesc')}
    at = w[(w > 3) & (w < 0.8 * 0.5 * mass * (C.vE + C.vesc) ** 2)][::8]
    ref = portal.migdal_dRdomega(None, at, mass, 1e-38, mediator, E_th_N=0.0, nv=3000, halo=halo)
    if mediator < math.inf:
        ref = ref * (1 + (mass * C.v0 / mediator) ** 2) ** 2
    assert np.interp(at, w, mine) == pytest.approx(ref, rel=0.02)
    sys.modules.pop('ldm.higgs_portal', None)


def test_the_recoil_integral_far_above_threshold():
    """Without a mediator and with w -> 0 the integral of q^3 eta(q/2u) is (2u)^4 <v^3> / 4."""
    u = 1e8 * 26e9 / (1e8 + 26e9)
    v = np.linspace(0, C.vE + C.vesc, 4001)
    third = np.trapezoid(4 * v**3 * eta(v), v)  # <v^3>, since eta(v) is the mean of 1/v above v
    got = migdal.recoil_integral(1e8, 26e9, np.array([1e-6]))[0]
    assert got == pytest.approx((2 * u) ** 4 * third / 4, rel=2e-3)


def test_nothing_below_threshold():
    s = migdal.source(*finished())
    assert migdal.rate(s, 0.99 * 2 * s['gap'] / (C.vE + C.vesc) ** 2) == 0
    assert not s['K']['Si'][s['w'] < s['gap']].any()


def test_smoothing_keeps_the_strength():
    y = np.where((W > 10) & (W < 12), 1.0, 0)
    assert migdal.smooth(W, y, 1).sum() == pytest.approx(y.sum(), rel=1e-3)


def test_page_table_methods_and_name():
    for symbols, names in (('Si2', ['Si']), ('GaAs', ['Ga', 'As'])):
        j, r = finished(symbols)
        s = result_sections.sections(j, r, '')
        page = next(q for q in s['sections'] if q['id'] == 'migdal')
        assert len(page['items']) == 2 and list(s['extra']['migdal']['curves']) == names
        assert s['extra']['migdal']['factor'][names[0]] == pytest.approx(4)
        assert '4.0 times' in page['note']
        assert migdal.headline(s['extra']['migdal']).startswith('electron shaken loose 1 time in ')
        T = result_trust.trust(j, r, {'status': 'done'}, s['extra'])
        assert any('published formula' in t['title'] for t in T)
        table = result_tables.tables(j, r, s['extra'])['migdal'].split('\n')
        assert table[0].count(',') == 2 * len(names) and len(table) > 100
    assert report._migdal(j['params'], {}, r, s['extra'], j).endswith('0.60 eV.')


def test_rate_lab(monkeypatch, tmp_path):
    j, r = finished()
    monkeypatch.setattr(dm, 'read_json', lambda p, *a: j if p.endswith('job.json') else r)
    monkeypatch.setattr(runner, 'folder', lambda i: str(tmp_path))
    req = {'model': 'migdal', 'source': 'job:x', 'mass': 1e8, 'params': {'sigma_n': 1e-38}}
    d = dm.run(req)
    assert d['published'] == pytest.approx(4 * d['rate_at_mass'], rel=1e-6)
    assert sum(p['rate'] for p in d['pairs']) == pytest.approx(d['rate_at_mass'], rel=0.05)
    seen = [(m, x) for m, x in zip(d['masses'], d['rate']) if x > 0]
    i = int(np.argmin([abs(m - 1e8) for m, _ in seen]))
    assert dm.run({**req, 'mass': seen[i][0]})['rate_at_mass'] == pytest.approx(seen[i][1], rel=1e-6)
    twice = dm.run({**req, 'params': {'sigma_n': 2e-38}})
    assert twice['rate_at_mass'] == pytest.approx(2 * d['rate_at_mass']) and twice['reach'] == d['reach']
    with pytest.raises(ValueError, match='Migdal effect only'):
        dm.run({**req, 'model': 'dark_photon'})
    monkeypatch.setattr(dm, 'load', lambda s: {'gap': 1.0, 'density': 2.0, 'name': '', 'quality': ''})
    with pytest.raises(ValueError, match='needs the run'):
        dm.run(req)


def test_suggestions_and_checks():
    at = bulk('Si', a=5.43)
    a = advisor.advise(at, 'migdal', 'quick', 1.17)
    assert a['params']['options']['gap_target'] == 1.17
    assert not [x for x in advisor.validate(at, a['params'], 'migdal') if x['level'] == 'error']
    for bad in ({**a['params'], 'spin': True}, {**a['params'], 'functional': 'GLLB-SC'}):
        assert [x for x in advisor.validate(at, bad, 'migdal') if x['level'] == 'error']
    metal = bulk('Al', a=4.05)
    p = advisor.advise(metal, 'migdal', 'quick', 0.0)['params']
    assert [x for x in advisor.validate(metal, p, 'migdal') if x['level'] == 'error']
    job = {'goal': 'migdal', 'structure': S.to_dict(at), 'params': a['params']}
    assert 10 < estimates.estimate(job, 4)['seconds'] < 600
