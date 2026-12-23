"""The plane-wave program and the stored result of migdal_coherence.py.   python -m pytest exploration/physics"""

import migdal_coherence as M
import numpy as np
import pytest


@pytest.fixture(scope='module')
def stored():
    return M.load()


def gaussian_ion(charge=4.0, width=0.6):
    """A made-up pseudopotential whose transform is known: a Gaussian charge, no projectors."""
    from scipy.special import erf

    r = np.linspace(0, 20, 20001)
    with np.errstate(invalid='ignore', divide='ignore'):
        v = -charge * erf(r / width) / r
    v[0] = -charge * 2 / np.sqrt(np.pi) / width
    return {
        'charge': charge,
        'r': r,
        'dr': np.full_like(r, r[1]),
        'local': v,
        'l': [],
        'beta': [],
        'D': np.zeros((0, 0)),
    }


def test_transform_of_a_gaussian_charge():
    q = np.array([0.3, 1.0, 2.5, 5.0])
    exact = -4 * np.pi * 4 / q**2 * np.exp(-((q * 0.6) ** 2) / 4)
    assert M.local_transform(gaussian_ion(), q) == pytest.approx(exact, rel=1e-3, abs=1e-3)


def test_harmonics_are_orthonormal():
    x, w = np.polynomial.legendre.leggauss(8)
    phi = 2 * np.pi * np.arange(16) / 16
    v = np.array(
        [[np.sqrt(1 - c * c) * np.cos(p), np.sqrt(1 - c * c) * np.sin(p), c] for c in x for p in phi]
    )
    weight = np.repeat(w, 16) * 2 * np.pi / 16
    y = np.concatenate([M.harmonics(l, v) for l in range(3)])
    assert (y * weight) @ y.T == pytest.approx(np.eye(9), abs=1e-12)


def energy(n):
    """Exchange and correlation energy per volume, Perdew and Zunger 1981."""
    r = (3 / 4 / np.pi / n) ** (1 / 3)
    low = -0.1423 / (1 + 1.0529 * np.sqrt(r) + 0.3334 * r)
    high = 0.0311 * np.log(r) - 0.048 + 0.002 * r * np.log(r) - 0.0116 * r
    return n * (-0.75 * (3 * n / np.pi) ** (1 / 3) + np.where(r > 1, low, high))


def test_potential_is_the_derivative_of_the_energy():
    n = np.array([1e-3, 0.02, 0.1, 0.5, 3.0])
    slope = (energy(n * 1.0001) - energy(n * 0.9999)) / (2e-4 * n)
    assert M.lda(n) == pytest.approx(slope, rel=1e-5)


def test_the_programs_agree(stored):
    for e, limit in (('Si', 0.12), ('C', 0.18)):
        ours, studio = stored['independent'][e], stored['studio'][f'{e} LDA']['elements'][e]
        assert M.ratio(ours) == pytest.approx(M.ratio(studio), rel=limit)
        assert ours['whole'] == pytest.approx(studio['whole'], rel=0.25)


def test_what_the_text_says(stored):
    r = {e: M.ratio(stored['studio'][e]['elements'][e]) for e in ('Si', 'Ge', 'C')}
    assert 0.2 < r['Si'][:5].mean() < 0.3 and r['Si'].max() < 0.45
    assert r['Ge'].min() > 0.5 and r['Ge'].max() < 0.75
    assert r['C'].min() > 0.45 and r['C'].max() < 0.75
