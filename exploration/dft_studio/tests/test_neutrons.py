"""Neutrons against what is known without a computer: sum rules, textbook spin waves, detailed balance, and that the choice of the cell changes nothing."""

import json
import math
import os

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk

from studio import magnetism as M
from studio import neutrons as N
from studio.config import EXAMPLES

phonopy = pytest.importorskip('phonopy')

SILICON, FLUORIDE = 'example-Si-phonons', 'example-MnF2-magnetic'


def example(name):
    d = os.path.join(EXAMPLES, name)
    with open(os.path.join(d, 'job.json')) as a, open(os.path.join(d, 'results.json')) as b:
        return json.load(a), json.load(b), d


def springs(n, reps, a=3.0, k=(6.0, 1.5)):
    """A simple cubic lattice of aluminium with springs to the six neighbours, written with a cell of n atoms along x."""
    from phonopy.structure.atoms import PhonopyAtoms

    cell = PhonopyAtoms(
        symbols=['Al'] * n, cell=np.diag([a * n, a, a]), scaled_positions=[[i / n, 0, 0] for i in range(n)]
    )
    ph = phonopy.Phonopy(cell, np.diag(reps), primitive_matrix=np.eye(3), log_level=0)
    L, x = np.diag(ph.supercell.cell), ph.supercell.positions
    F = np.zeros((len(x), len(x), 3, 3))
    for i, p in enumerate(x):
        for d in range(3):
            K = np.diag([k[1]] * 3)
            K[d, d] = k[0]
            for sign in (1, -1):
                j = np.linalg.norm((x - p - sign * a * np.eye(3)[d] + L / 2) % L - L / 2, axis=1).argmin()
                F[i, j] -= K
                F[i, i] += K
    ph.force_constants = F
    return ph


@pytest.fixture(scope='module')
def silicon():
    return N.subject(*example(SILICON))[0]


@pytest.fixture(scope='module')
def lattice():
    return N.Vibrations(springs(1, (4, 4, 4)), 300)


# ---------------------------------------------------------------- numbers of the nuclei
def test_scattering_lengths_are_those_of_the_tables():
    b, inc, total, mass = N.nuclei(['Si', 'H', 'V'])
    assert b.real == pytest.approx([4.15, -3.739, -0.443], abs=0.02)
    assert inc[1] == pytest.approx(80.3, abs=0.1) and inc[2] == pytest.approx(5.08, abs=0.02)
    heavy = N.nuclei(['H'], {'H': 2})
    assert heavy[0][0].real == pytest.approx(6.67, abs=0.01) and heavy[3][0] == pytest.approx(
        2.014, abs=0.001
    )
    with pytest.raises(ValueError):
        N.nuclei(['At'])


def test_the_magnetic_form_factor_is_that_of_the_tables():
    Q = np.array([0.0, 2.0, 4.0, 8.0])
    s2 = (Q / (4 * np.pi)) ** 2
    table = (
        0.4220 * np.exp(-17.684 * s2) + 0.5948 * np.exp(-6.005 * s2) + 0.0043 * np.exp(0.609 * s2) - 0.0219
    )
    assert N.form_factor('Mn', 2, Q)[0] == pytest.approx(table, abs=1e-3)


# ---------------------------------------------------------------- vibrations
def test_the_first_moment_is_the_recoil_energy(silicon):
    """Sum over the modes of energy x strength = sum over atoms b^2 exp(-2W) hbar^2 Q^2 / 2M, at every momentum (Placzek)."""
    v = silicon
    Q = np.random.default_rng(1).uniform(-3, 3, (6, 3)) @ v.rec
    e, s = v.one(Q)
    damp = np.exp(-np.einsum('qi,aij,qj->qa', Q, v.swing, Q))
    want = N.BARN * N.RECOIL * (damp * np.abs(v.b) ** 2 / v.mass).sum(axis=1) * (Q**2).sum(axis=1)
    assert (e * s).sum(axis=1) == pytest.approx(want, rel=1e-5)


def test_the_swing_has_the_symmetry_of_the_crystal(silicon):
    assert silicon.swing[0] == pytest.approx(silicon.swing[0, 0, 0] * np.eye(3), abs=1e-9)
    assert silicon.swing[0] == pytest.approx(silicon.swing[1], abs=1e-9)


def test_a_larger_cell_of_the_same_crystal_gives_the_same_lines(lattice):
    three = N.Vibrations(springs(3, (2, 4, 4)), 300)
    three.swing[:] = lattice.swing[0]  # another grid of momenta otherwise
    Q = np.random.default_rng(3).uniform(-4, 4, (5, 3))
    E = np.linspace(0, 60, 601)
    a, b = (N.spectrum(*v.one(Q), 300, E, 1.0) / len(v.at) for v in (lattice, three))
    assert a.max() > 0 and np.abs(a - b).max() < 1e-4 * a.max()


def test_the_lines_agree_with_phonopy(lattice):
    Q = np.array([0.7, 1.3, 3.1])
    ph = lattice.phonon
    ph.run_mesh([7, 7, 7], with_eigenvectors=True, is_mesh_symmetry=False)
    f = Q @ np.linalg.inv(lattice.rec)
    ph.run_dynamic_structure_factor(np.array([f]), 300, scattering_lengths={'Al': 1.0}, freq_min=1e-3)
    theirs = np.array(ph.dynamic_structure_factor.dynamic_structure_factors)[0]
    e, s = lattice.one(Q[None])
    mine = s[0] * N.quanta(e[0], 300)
    ratio = mine[theirs > 1e-9] / theirs[theirs > 1e-9]
    assert len(ratio) == 3 and np.ptp(ratio) < 0.02 * ratio.mean()  # they differ by the unit alone


def test_every_nucleus_alone_keeps_its_weight_and_recoil(lattice):
    """One atom at a time, any number of vibrations: the weight is what the elastic line lacks, the first moment is the recoil energy, and
    losing energy is exp(E / kT) times more likely than gaining it."""
    v, E, Q = lattice, np.linspace(-150, 400, 1101), np.array([1.0, 4.0, 8.0])
    one, more = N.own_scattering(v, Q, E, 0.0)
    all_, inc = v.total[0] / (4 * np.pi), v.inc[0] / (4 * np.pi)
    S = (one * all_ / inc + more) * (E[1] - E[0]) / all_
    assert S.sum(axis=1) == pytest.approx(1 - np.exp(-(Q**2) * v.swing[0, 0, 0]), rel=2e-3)
    assert (S * E).sum(axis=1) == pytest.approx(N.RECOIL * Q**2 / v.mass[0], rel=2e-3)
    for x in (20, 40, 90):
        up, down = (S[1][np.abs(E - y).argmin()] for y in (x, -x))
        assert down / up == pytest.approx(math.exp(-x / (N.KB * 300)), rel=0.01)


def test_a_powder_keeps_the_first_moment(lattice):
    v, E, Q = lattice, np.linspace(-150, 200, 701), np.array([1.0, 3.0])
    S = N.powder(v, Q, E, 0.0, 4000)
    want = N.BARN * abs(v.b[0]) ** 2 * np.exp(-(Q**2) * v.swing[0, 0, 0]) * N.RECOIL * Q**2 / v.mass[0]
    assert (S * E).sum(axis=1) * (E[1] - E[0]) == pytest.approx(want, rel=2e-3)


def test_directions_have_no_preference():
    n = N.directions(500, 3)
    assert np.linalg.norm(n, axis=1) == pytest.approx(np.ones(500))
    assert n.T @ n / 500 == pytest.approx(np.eye(3) / 3, abs=2e-3)


# ---------------------------------------------------------------- spin waves
J, SIDE = 0.02, 3.0  # eV, A
FRAME = np.eye(3)[[2, 0, 1]]  # moments along z
PAIR = {'pair': ['Fe', 'Fe'], 'd': SIDE}
ONE = Atoms('Fe', cell=[SIDE] * 3, pbc=True)
TWO = Atoms(
    'Fe2',
    positions=[[0, 0, 0], [SIDE, 0, 0]],
    cell=SIDE * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]),
    pbc=True,
)


def places():
    Q = np.random.default_rng(5).uniform(-2, 2, (5, 3))
    across = 1 + Q[:, 2] ** 2 / (Q**2).sum(axis=1)
    f = N.form_factor('Fe', 2, np.linalg.norm(Q, axis=1))[0]
    return Q, np.cos(Q * SIDE).sum(axis=1) / 3, N.BARN * N.MAGNETIC**2 * 4 * f**2 * across


def test_the_ferromagnet_of_the_textbook():
    """Energy 6 J (1 - c) / S per spin S = 2, strength S/2 (1 + z^2) g^2 f^2, the same at every momentum."""
    Q, c, unit = places()
    e, s = N.SpinWaves(M.Heisenberg(ONE, [4.0], [{**PAIR, 'value': J}]), 10, FRAME).one(Q)
    assert e[:, 0] == pytest.approx(1000 * 6 * J * (1 - c) / 2, rel=1e-6)
    assert s[:, 0] == pytest.approx(unit * 2 / 2, rel=1e-6)


def test_the_antiferromagnet_of_the_textbook():
    """Energy 6 J sqrt(1 - c^2) / S; the strength vanishes at the nuclear peaks and diverges at the magnetic ones."""
    Q, c, unit = places()
    e, s = N.SpinWaves(M.Heisenberg(TWO, [4.0, -4.0], [{**PAIR, 'value': -J}]), 10, FRAME).one(Q)
    assert e == pytest.approx(np.tile(1000 * 6 * J / 2 * np.sqrt(1 - c**2), (2, 1)).T, rel=1e-4)
    assert s.sum(axis=1) == pytest.approx(2 * unit * 2 / 2 * np.sqrt((1 - c) / (1 + c)), rel=1e-4)


def test_a_folded_branch_stays_dark():
    Q, _, _ = places()
    e, s = N.SpinWaves(M.Heisenberg(TWO, [4.0, 4.0], [{**PAIR, 'value': J}]), 10, FRAME).one(Q)
    a, b = N.SpinWaves(M.Heisenberg(ONE, [4.0], [{**PAIR, 'value': J}]), 10, FRAME).one(Q)
    bright = s.argmax(axis=1)
    i = np.arange(len(Q))
    assert e[i, bright] == pytest.approx(a[:, 0], rel=1e-5)
    assert s[i, bright] == pytest.approx(2 * b[:, 0], rel=1e-5) and np.all(s[i, 1 - bright] < 1e-6)


# ---------------------------------------------------------------- diffraction
def test_silicon_has_the_peaks_of_diamond():
    L = {p['hkl']: p for p in N.pattern(bulk('Si'))}
    assert L['1 1 1']['tt'] == pytest.approx(28.44, abs=0.02) and L['1 1 1']['mult'] == 8
    assert '2 0 0' not in L and '2 2 2' not in L and {'2 2 0', '3 1 1', '4 0 0'} <= set(L)
    # nuclei are points: apart from the angles only the number of planes and 32 or 64 b^2 count
    a, b = L['1 1 1'], L['2 2 0']
    lorentz = [1 / (math.sin(x) ** 2 * math.cos(x)) for x in (math.radians(p['tt'] / 2) for p in (a, b))]
    assert a['nuclear'] / b['nuclear'] == pytest.approx(
        8 * 32 * lorentz[0] / (12 * 64 * lorentz[1]), rel=1e-6
    )


def test_the_choice_of_the_cell_does_not_change_the_pattern():
    a, b = (
        N.pattern(x) for x in (bulk('NaCl', 'rocksalt', a=5.64), bulk('NaCl', 'rocksalt', a=5.64, cubic=True))
    )
    assert [p['hkl'] for p in a] == [p['hkl'] for p in b]
    assert [p['nuclear'] for p in a] == pytest.approx([p['nuclear'] for p in b], rel=1e-6)


def test_magnetic_peaks_of_an_antiferromagnet():
    """G type order: magnetic peaks only at half-odd momenta of the chemical cell; a moment along Q does not scatter."""
    L = N.peaks(TWO, 4.5, np.zeros(2), None, [4.0, -4.0], [0, 0, 1])
    bright = [p for p in L if p['magnetic'] > 1e-9]
    assert bright[0]['Q'] == pytest.approx(math.pi / SIDE * math.sqrt(3))
    first = np.pi / SIDE * np.array(np.meshgrid(*[[-1, 1]] * 3)).reshape(3, -1).T
    f = N.form_factor('Fe', 2, np.array([bright[0]['Q']]))[0][0]
    assert bright[0]['magnetic'] == pytest.approx(
        len(first) * N.BARN * N.MAGNETIC**2 * (8 * f) ** 2 * (1 - 1 / 3), rel=1e-6
    )
    chain = Atoms('Fe', cell=[SIDE, SIDE, 2.0], pbc=True)
    L = N.peaks(chain, 3.2, np.zeros(1), None, [2.0], [0, 0, 1])
    assert next(p for p in L if np.allclose(p['Q'], np.pi))['magnetic'] == pytest.approx(
        0, abs=1e-12
    )  # 0 0 1


# ---------------------------------------------------------------- finished runs
def test_what_a_run_of_vibrations_offers():
    x = N.offer(*example(SILICON))
    assert x['waves'] and not x['magnetic'] and x['zones'][0]['hkl'] == '4 2 2' and 60 < x['top'] < 68
    assert {z['hkl'] for z in x['zones']}.isdisjoint({'2 0 0', '2 2 2'})
    assert [n['symbol'] for n in x['nuclei']] == ['Si']


def test_a_magnet_shows_which_peaks_decide():
    run = example(FLUORIDE)
    x = N.offer(*run)
    assert x['magnetic'] and x['axis'] and 2 in x['ions']['Mn'] and x['zones'][0]['hkl'] == '1 0 0'
    d = N.ask(*run, {'kind': 'diffraction'})
    first = next(
        p for p in d['peaks'] if p['hkl'] == '1 0 0'
    )  # forbidden for the nuclei: how the order was found
    assert first['nuclear'] < 1e-6 < 50 < first['magnetic']
    seen = {o['name']: {p['hkl'] for p in o['peaks'] if p['magnetic'] > 1} for o in d['others']}
    assert '1 0 0' not in seen['Ferromagnetic'] and any('1 0 0' in s for s in seen.values())


def unpack(d):
    import base64

    z = np.frombuffer(base64.b64decode(d['z']['data']), '<u2').reshape(d['z']['shape']).astype(float)
    return np.where(z == 65535, np.nan, d['z']['max'] * (z / 65534) ** 2)


def test_a_map_along_a_path():
    run = example(SILICON)
    d = N.ask(*run, {'kind': 'crystal', 'path': '4 0 0, 5 0 0; 5 1 1', 'width': 2})
    assert [t for _, t in d['ticks']] == ['4 0 0', '5 0 0', '5 1 1']
    assert d['hkl'][0] == pytest.approx([4, 0, 0]) and d['hkl'][-1] == pytest.approx([5, 1, 1])
    z = unpack(d)
    E = d['E']['from'] + d['E']['step'] * np.arange(d['E']['n'])
    v, Q = N.subject(*run)[0], np.array(d['hkl'])[100] @ N.reciprocal(N.usual_cell(N.subject(*run)[1]))
    e, s = v.one(Q[None])
    assert E[z[100].argmax()] == pytest.approx(e[0][(s[0] * N.quanta(e[0], 300)).argmax()], abs=0.6)
    for bad in ('4 0 0', '4 0, 5 0 0', '4 0 0, 4 0 0'):
        with pytest.raises(ValueError):
            N.ask(*run, {'kind': 'crystal', 'path': bad})


def test_what_no_detector_sees_is_left_out():
    d = N.ask(*example(SILICON), {'kind': 'powder', 'incoming': 80, 'angles': [5, 120], 'gain': True})
    z, E = unpack(d), d['E']['from'] + d['E']['step'] * np.arange(d['E']['n'])
    k, Q = math.sqrt(80 / N.NEUTRON), np.array(d['x'])
    at0 = np.isfinite(z[:, np.abs(E).argmin()])  # elastic: from 2 k sin(2.5 degrees) to 2 k sin(60 degrees)
    step = Q[1] - Q[0]
    assert Q[at0].min() == pytest.approx(2 * k * math.sin(math.radians(2.5)), abs=step)
    assert Q[at0].max() == pytest.approx(2 * k * math.sin(math.radians(60)), abs=step)
    assert E[0] < -50 and not np.isfinite(z[:, E > 80]).any()


def test_heavier_isotopes_move_more_slowly():
    run = example(SILICON)
    a, b = (N.subject(*run, {'isotopes': i})[0] for i in ({'Si': 28}, {'Si': 30}))
    q = np.array([[0.1, 0.2, 0.3]])
    assert a.one(q)[0] / b.one(q)[0] == pytest.approx(math.sqrt(29.97377 / 27.97693), rel=1e-4)


def test_runs_without_anything_to_see_say_so():
    with pytest.raises(ValueError, match='no vibrations'):
        N.offer(*example('example-Si-bands'))
    assert {SILICON, FLUORIDE} <= {r['id'] for r in N.runs()}
