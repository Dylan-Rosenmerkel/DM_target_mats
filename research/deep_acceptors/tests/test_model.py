import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import model as M                                        # noqa: E402


def test_completeness_sum_rule():
    """Only one bound state: continuum weight + elastic |<0|e^{iqr}|0>|^2 = 1 at every q."""
    E = 0.156
    kap = M.kappa_eV(E)
    for x in (0.3, 1.0, 3.0):
        q = x * kap
        k = np.concatenate([np.linspace(1e-4, 12, 6000), np.geomspace(12, 4000, 3000)[1:]]) * kap
        w = E + k**2 / (2 * M.M_H * M.C.m_e)
        cont = np.trapezoid(M.structure_factor(q, w, E, n_ang=400), w)
        elastic = (2 * kap / q * np.arctan(q / (2 * kap))) ** 2
        assert abs(cont + elastic - 1) < 5e-3, (x, cont, elastic)


def test_lucovsky_limit():
    """q -> 0: sigma ~ sqrt(E)(w-E)^1.5/w^3, peak at 2 E_A, closed-form height."""
    E = 0.156
    w = np.linspace(1.01, 6, 4000) * E
    s = M.sigma_photo(w, E)
    assert abs(w[s.argmax()] / E - 2) < 0.01
    hb2_m = 7.6199682e-16 / M.M_H                                                   # hbar^2/m* (eV cm2)
    exact = 16 * np.pi / 3 * M.C.alpha * hb2_m * np.sqrt(E) * (w - E) ** 1.5 / w**3 / np.sqrt(M.EPS_SI)
    assert np.allclose(s, exact, rtol=2e-3)


def test_measured_cross_sections():
    """In peak seen at 0.30 eV; the parameter-free model lies within the spread of the measured heights."""
    lo, mid, hi = M.f_osc('In')
    assert lo < 1 < hi
    assert 0.5 < M.f_osc('Tl')[1] < 2


def test_temperature():
    assert 20 < M.T_max(0.156, 1e17) < 30
    T = 45.0
    assert abs(M.T_max(M.E_min(T, 1e17), 1e17) - T) < 1e-3
    assert M.collection(1e11, 25) > 0.95 > M.collection(1e15, 25)


def test_quantum_defect_limits():
    """Coulomb + central cell reproduces the hydrogenic closed form at E_A = R*, and the zero-range model without Coulomb."""
    import boundstate as B
    R = B.RY * B.M_STAR / B.EPS**2
    h = B.QuantumDefect(R)
    for q in (0.2, 1.0, 2.5):
        for e in (0.05, 0.5, 3.0):
            ex = B.hydrogenic_S(q, e) / R
            assert abs(h(q * B.HBARC_A / h.a, R * (1 + e)) / ex - 1) < 0.05, (q, e)
    z = B.QuantumDefect(0.156, coulomb=False, r_c=0.002, h=0.004)
    kap = M.kappa_eV(0.156, B.M_STAR)
    for q in (0.2, 1.0, 2.5):
        for w in (0.2, 0.312, 0.8):
            ex = M.structure_factor(q * kap, w, 0.156, B.M_STAR)
            assert abs(z(q * kap, w) / ex - 1) < 0.07, (q, w, float(z(q * kap, w) / ex))
