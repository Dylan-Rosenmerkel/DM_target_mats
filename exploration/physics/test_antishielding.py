"""The solvable model of antishielding.py.   python -m pytest exploration/physics"""

import antishielding as A
import pytest


@pytest.mark.parametrize('damping', [3.0, 1.0, 0.1])
def test_exact_model_follows_the_causal_form(damping):
    r = A.two_oscillators(near=A.E.Neighbour(25.5, 1.0, damping))
    assert r['exact_from_spectrum'] == pytest.approx(r['exact'], rel=5e-3)  # Kramers-Kronig
    assert r['exact'] == pytest.approx(r['causal'], rel=0.03)  # first order in the lattice
    assert r['exact'] < r['alone'] and r['largest_ratio_at_imaginary_frequency'] < 1


def test_the_formula_grows_as_the_damping_shrinks():
    broad, sharp = (A.two_oscillators(near=A.E.Neighbour(25.5, 1.0, g))['formula'] for g in (3.0, 0.1))
    assert sharp > 5 * broad
