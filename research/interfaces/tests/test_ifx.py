"""Tests for the interface toolkit: run with  cd research/interfaces && python -m pytest tests -q"""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ifx.materials import load, by_name, calibrate_butler_ginley          # noqa: E402
from ifx.align import offset                                               # noqa: E402
from ifx.lattice import match                                              # noqa: E402
from ifx.device1d import Layer, solve                                      # noqa: E402
from ifx.stack import search                                               # noqa: E402

M = load()
B = by_name(M)


def test_ea_rule_si_ge():
    o = offset(B['Si'], B['Ge'])
    assert o.dEv == pytest.approx(0.51, abs=1e-6)      # chi + Eg: (4.05 + 1.12) - (4.00 + 0.66)
    assert o.kind == 'II'


def test_alignment_types():
    assert offset(B['Si'], B['SiO2']).kind == 'I'
    assert offset(B['GaSb'], B['InAs']).kind == 'III'   # the textbook broken-gap pair


def test_butler_ginley_calibration_reasonable():
    off, rms, rows = calibrate_butler_ginley(M)
    assert len(rows) >= 15 and rms < 0.8


def test_lattice_gap_si():
    assert match(B['GaP'], B['Si'])['strain'] < 0.005
    assert match(B['CaF2'], B['Si'])['strain'] < 0.01
    assert match(B['SiO2'], B['Si']) is None


def test_alloy_endpoints_continuous():
    s1 = B['Si0.9Ge0.1']
    assert 5.431 < s1.a < 5.46 and 1.0 < s1.Eg < 1.12


def _single(L_um, Ld_um, n=400):
    D = 1000 * 8.617333e-5 * 135       # mu = 1000
    tau = (Ld_um * 1e-4) ** 2 / D
    return Layer('X', L_um, -4.0, -5.0, 1000.0, tau, 1.0, n=n)


def test_diffusion_analytic():
    L, Ld = 10.0, 4.0
    r = solve([_single(L, Ld)], V_drive=0.0, S_back=0.0)
    exact = np.cosh(r.x / Ld) / np.cosh(L / Ld)
    assert np.max(np.abs(r.phi - exact)) < 2e-3


def test_no_recombination_collects_everything():
    a = Layer('A', 2.0, -4.0, -5.0, 1000.0, 1e9, 1.0)
    b = Layer('B', 2.0, -3.9, -5.1, 1000.0, 1e9, 1.0)      # 0.1 eV electron barrier
    r = solve([a, b], V_drive=0.0, S_int=0.0, S_back=0.0)
    assert r.cce_min > 0.999


def test_grading_beats_abrupt_step():
    tau = 1e-8
    a = Layer('A', 2.0, -4.3, -4.4, 1000.0, tau, 0.1)
    b_abrupt = Layer('B', 0.2, -4.1, -5.1, 1000.0, tau, 0.3)
    b_grade = Layer('B', 0.2, -4.3, -4.4, 1000.0, tau, 0.3, Ec_right=-4.1, Ev_right=-5.1)
    si = Layer('Si', 1.0, -4.1, -5.2, 1400.0, tau, 0.26)
    r1 = solve([a, b_abrupt, si], V_drive=0.5)
    r2 = solve([a, b_grade, si], V_drive=0.5)
    assert r2.cce_absorber > r1.cce_absorber


def test_stack_search_runs():
    st, cands = search(M, target='SrSn2As2', end='Si', carrier='e', max_layers=2, max_strain=0.04, top=3)
    assert st and st[0].layers[0] == 'SrSn2As2' and st[0].layers[-1] == 'Si'
