"""Eliashberg theory against limits that are known exactly, and the response of a polarisable neighbour against a solvable model."""

import numpy as np
import pytest

from studio import eliashberg as E
from studio import superconductivity as SC


def one_mode(energy, coupling):
    """A narrow peak: the spectrum of a crystal with a single vibration."""
    w = np.linspace(0.8 * energy, 1.2 * energy, 401)
    a = np.exp(-(((w - energy) / (0.01 * energy)) ** 2) / 2)
    return w, a * coupling / (2 * np.trapezoid(a / w, w))


def test_moments_of_one_mode():
    m = E.moments(*one_mode(20, 0.8))
    assert m['lam'] == pytest.approx(0.8)
    assert m['w_log'] == pytest.approx(20, rel=1e-3) and m['w_2'] == pytest.approx(20, rel=1e-3)
    assert E.cumulative(*one_mode(20, 0.8))[-1] == pytest.approx(0.8)


def test_strong_coupling_limit():
    """kTc -> 0.1827 w sqrt(lambda), derived by Allen and Dynes."""
    w, a = one_mode(20, 200)
    t = E.critical_temperature(E.attraction(w, a), 20.8, 0.0)
    assert E.KB * t / (20 * np.sqrt(200)) == pytest.approx(0.1827, rel=5e-3)


@pytest.mark.parametrize(('lam', 'mu'), [(0.6, 0.0), (1.0, 0.1), (1.5, 0.13), (3.0, 0.1)])
def test_equations_agree_with_the_fitted_formula(lam, mu):
    t = E.tc(*one_mode(20, lam), mu)
    assert t['eliashberg'] == pytest.approx(t['allen_dynes'], rel=0.06)


def test_without_enough_attraction_there_is_no_pairing():
    t = E.tc(*one_mode(20, 0.1), 0.15)
    assert t['allen_dynes'] == 0 and t['eliashberg'] is None
    assert E.gap(0, 20)[0] == 0


def test_a_passive_neighbour_only_weakens_the_attraction():
    """At every imaginary frequency, however sharp its resonance is; the formula with |eps|^2 grows without limit instead."""
    w, a = one_mode(20, 0.7)
    nu = np.linspace(0, 200, 50)
    bare, gain = E.attraction(w, a)(nu), []
    for damping in (5, 0.5, 0.05):
        near = E.Neighbour(16, 1.0, damping)
        assert (E.by_response(w, a, near)(nu) <= bare).all()
        assert E.by_response(w, a, near)(np.array([0.0]))[0] == pytest.approx(0.7 / near.static**2)
        gain.append(E.moments(*E.by_modulus(w, a, near))['lam'])
    assert gain[-1] > gain[0]


def test_both_forms_of_the_causal_response_agree():
    """The spectrum at real energies carries the same coupling as the interaction at imaginary ones (Kramers and Kronig)."""
    w = np.linspace(0.05, 200, 8000)
    a = np.interp(w, *one_mode(20, 0.7), left=0, right=0)
    near = E.Neighbour(30, 0.8, 6.0)
    x, s = E.spectrum_by_response(w, a, near, blur=0.05)
    assert s.min() < 0
    assert 2 * np.trapezoid(s / x, x) == pytest.approx(0.7 / 1.8**2, rel=0.03)


def test_a_neighbour_can_pair_electrons_by_its_own_vibration():
    w, a = one_mode(20, 0.7)
    q = {'w': w, 'a2f': a, 'energy': 30, 'strength': 1.0, 'damping': 3, 'mu': 0.1}
    without, coupled = SC.neighbour(q), SC.neighbour({**q, 'coulomb': 1.5})
    assert coupled['causal']['lam'] == pytest.approx(without['causal']['lam'] + 0.75)
    assert coupled['causal']['eliashberg'] > without['before']['eliashberg']
    with pytest.raises(ValueError, match='positive energy'):
        SC.neighbour({**q, 'damping': 0})


def test_the_width_is_taken_from_the_plateau():
    lam = [0.1, 0.3, 0.45, 0.41, 0.40, 0.40, 0.39, 0.33, 0.30, 0.2]
    c = {'direct': [{'lam': v} for v in lam], 'width_eV': [0.068 * (i + 1) for i in range(10)]}
    assert SC.choose(c) == 4
    assert SC.spread(c, 4) == pytest.approx(0.07)  # at 0.54 eV
