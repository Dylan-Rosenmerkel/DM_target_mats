"""Eliashberg theory against limits that are known exactly, and the response of a polarisable neighbour against a solvable model."""

import json
import os

import numpy as np
import pytest

from studio import config
from studio import eliashberg as E
from studio import phase_space as P
from studio import superconductivity as SC
from studio.engines import qe_coupling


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
    lam = [0.1, 0.3, 0.45, 0.41, 0.402, 0.40, 0.399, 0.33, 0.30, 0.2]
    width = [0.068 * (i + 1) for i in range(10)]
    assert SC.choose(lam) == 5
    assert SC.choose([0.9, 0.5, 0.4, 0.4, 0.4, 0.4, 0.4, 0.4]) == 3  # the narrowest one of a long plateau
    assert SC.spread(width, lam, 5) == pytest.approx(0.10)  # at 0.61 eV


def cosine_band(n, t=2.0):
    """A simple cubic metal with one band, e = -t (cos x + cos y + cos z)."""
    x = 2 * np.pi * np.arange(n) / n
    X, Y, Z = np.meshgrid(x, x, x, indexing='ij')
    return -t * (np.cos(X) + np.cos(Y) + np.cos(Z))[..., None]


def test_electron_pairs_of_a_model_metal():
    """With the same matrix element g2 everywhere, the coupling is g2 N(E_F) for every width and every momentum grid: the sum over all
    momenta of the electron pairs is N^2."""
    n, ef, widths = 24, -1.0, [0.2, 0.3, 0.5, 0.7]
    e = cosine_band(n)
    steps = np.array([[a, b, c] for a in range(0, 24, 6) for b in range(0, 24, 6) for c in range(0, 24, 6)])
    f = P.correction(np.eye(3) * 3.0, e, ef, widths, steps, [4, 4, 4])
    fine = P.densify(e, [5, 5, 5])
    n_true = P.pairs(fine, ef, 0.08)[1]
    assert f['dos'] == pytest.approx(n_true, rel=0.02)
    raw = []
    for w in widths:
        x, states = P.pairs(e, ef, w)
        raw.append(x[tuple(steps.T)] / states)
    raw = np.array(raw).T
    before = raw.mean(0)
    after = (raw * np.array(f['cell'])).mean(0)
    assert after == pytest.approx(np.full(4, n_true), rel=0.03)
    assert np.ptp(before) > 5 * np.ptp(after)
    point = (raw * np.array(f['point'])).mean(0)
    assert np.ptp(point) < 1e-3 and point[0] == pytest.approx(n_true, rel=0.15)


def test_bands_are_unfolded_and_interpolated():
    e = cosine_band(6)
    cell, atoms = np.eye(3) * 3.0, [['Po', 0, 0, 0]]
    keep = [
        (i, j, k) for i in range(4) for j in range(i + 1) for k in range(j + 1)
    ]  # the symmetry-distinct corner
    k = np.array(keep) / 6
    got = P.unfold(cell, atoms, k, np.array([e[i] for i in keep]), [6, 6, 6])
    assert got == pytest.approx(e)
    assert P.unfold(cell, atoms, k[1:], np.array([e[i] for i in keep[1:]]), [6, 6, 6]) is None
    assert np.abs(P.densify(cosine_band(12), [2, 2, 2]) - cosine_band(24)).max() < 0.02
    flat = P.densify(cosine_band(12)[:, :, :1], [2, 2, 1])
    assert flat.shape == (24, 24, 1, 1) and np.abs(flat - cosine_band(24)[:, :, :1]).max() < 0.02


def test_the_correction_reaches_the_spectrum():
    """Two vibrations, of which the correction halves the soft one."""
    w = np.linspace(0, 40, 801)
    line = lambda at, lam: lam * at / 2 * np.exp(-(((w - at) / 0.5) ** 2) / 2) / (0.5 * (2 * np.pi) ** 0.5)  # noqa: E731
    c = {
        'direct': [{'lam': 0.6, 'w_log': 15.0}] * 3,
        'modes': [
            {'q': [0.5, 0, 0], 'weight': 1, 'w': [10.0], 'lam': [[0.8]] * 3},
            {'q': [1, 0, 0], 'weight': 1, 'w': [30.0], 'lam': [[0.4]] * 3},
        ],
        'spectra': [{'w': w.tolist(), 'a2f': (line(10, 0.4) + line(30, 0.2)).tolist()}] * 3,
        'qgrid': [2, 2, 2],
    }
    same = SC.corrected(c)
    assert same['lam'] == [0.6] * 3 and same['cells'] is None
    half = [[0.5] * 3, [1.0] * 3]
    new = SC.corrected({**c, 'phase': {'dos': 1.0, 'point': half, 'cell': half}})
    assert new['lam'] == pytest.approx([0.4] * 3)
    a = np.array(new['spectra'][0]['a2f'])
    assert E.moments(w, a)['lam'] == pytest.approx(0.4, rel=0.01)
    assert E.moments(w[w < 20], a[w < 20])['lam'] == pytest.approx(0.2, rel=0.03)
    for m in c['modes']:  # no coupling at all, as on a grid that holds only the momentum zero
        m['lam'] = [[0.0]] * 3
    c['spectra'] = [{'w': w.tolist(), 'a2f': (0 * w).tolist()}] * 3
    with np.errstate(all='raise'):
        none = SC.corrected({**c, 'phase': {'dos': 1.0, 'point': half, 'cell': half}})
    assert none['lam'] == [0.0] * 3 and not np.any(none['spectra'][0]['a2f'])


def test_the_error_of_the_coupling_reaches_the_temperature():
    """Lead with spin-orbit coupling, an example with a coarse grid of momenta."""
    with open(os.path.join(config.EXAMPLES, 'example-Pb-tc-soc', 'results.json')) as f:
        s = SC.summary(json.load(f)['coupling'])
    assert s['error'] >= abs(s['lam'] - s['direct']) > 0.1
    assert s['tc_error'] > 0.5  # K
    assert abs(s['best'] - 7.2) < 2 * s['tc_error']  # measured: 7.2 K
    assert s['dos'] == pytest.approx(0.26, abs=0.02)  # per eV, spin and cell, as without spin-orbit coupling


def test_sound_waves_keep_their_law_at_low_energy():
    """alpha2F = w^2 / 100 up to 10 meV gives lambda = 1. Soft vibrations near q = 0, an artefact of interpolation, must not add to it."""
    w = np.linspace(0, 12, 1201)
    good = np.where(w <= 10, w**2 / 100, 0)
    bad = good + 0.05 * np.exp(-(((w - 0.6) / 0.2) ** 2))
    modes = [{'q': [0, 0, 0], 'w': [0.1, 0.1, 0.1]}, {'q': [0.5, 0, 0], 'w': [4.0, 4.0, 9.0]}]
    assert E.moments(w, bad)['lam'] > 1.05
    assert E.moments(w, SC.grounded(w, bad, modes, [2, 2, 2]))['lam'] == pytest.approx(1, abs=0.01)
    assert (SC.grounded(w, good, modes, [2, 2, 2]) <= good + 1e-12).all()
    assert (
        SC.grounded(w, bad, modes, [4, 4, 1]) == bad
    ).all()  # a single layer has bending waves with another law


def written(rows):
    """Numbers per momentum in the way of matdyn.x: a line for the momentum, then six numbers in a line, ten characters each."""
    out = [f' &plot nbnd={len(rows[0]):4d}, nks={len(rows):4d} /']
    for r in rows:
        out.append(' ' * 10 + '  0.000000' * 3)
        out += [''.join(f'{v:10.4f}' for v in r[i : i + 6]) for i in range(0, len(r), 6)]
    return '\n'.join(out) + '\n'


@pytest.mark.parametrize('qgrid', [[4, 4, 3], [2, 1, 3], [6, 6, 1]])
def test_spectrum_from_the_files_of_matdyn(qgrid, tmp_path):
    """Eight modes with known frequencies and widths. The coupling is the sum of gamma / (pi N w^2) over all momenta."""
    mesh = qe_coupling.interpolated(qgrid)
    points = qe_coupling.half(mesh)
    assert 2 * len(points) == np.prod(mesh) and all(n % q == 0 for n, q in zip(mesh, qgrid))
    # every momentum or its opposite is there once, and none is zero
    whole = np.concatenate([points, 1 - points])[:, np.array(mesh) > 1]
    assert len(np.unique(whole.round(6), axis=0)) == len(whole) and np.linalg.norm(whole, axis=1).min() > 0.01

    def model(q):  # the same at q and -q, but not at any other pair of momenta
        x = 2 * np.pi * (q @ [1, 2, 3])[..., None]
        band = np.arange(8)
        return 100 + 20 * band + 5 * np.cos(x), 30 + band + 4 * np.cos(x) * (
            1 + np.cos(2 * np.pi * q[..., :1])
        )

    w, g = model(points)
    (tmp_path / 'studio.freq').write_text(written(w))
    for i in range(2):
        (tmp_path / f'elph.gamma.{i + 1}').write_text(written(g * (i + 1)))
    axes = [(np.arange(n) + 0.5) / n if n > 1 else [0.0] for n in mesh]
    every = np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1)
    assert np.allclose(qe_coupling.read_grid(tmp_path / 'studio.freq', mesh), model(every)[0], atol=1e-3)

    dos = [2.5, 4.0]  # states per Ry and spin
    found = qe_coupling.spectra(tmp_path, mesh, dos)
    w, g = model(every)
    for i, n in enumerate(dos):
        rydberg = 13.605693 * 8065.544, 13.605693 / 4.135667696e-6  # in 1/cm and GHz
        want = ((i + 1) * g / rydberg[1] / (np.pi * n * (w / rydberg[0]) ** 2)).sum(-1).mean()
        assert E.moments(np.array(found[i]['w']), np.array(found[i]['a2f']))['lam'] == pytest.approx(
            want, rel=0.01
        )
    # a file that is still being written gives no spectrum instead of a wrong one
    text = (tmp_path / 'elph.gamma.2').read_text()
    (tmp_path / 'elph.gamma.2').write_text(text[: len(text) // 2])
    assert qe_coupling.spectra(tmp_path, mesh, dos) is None
