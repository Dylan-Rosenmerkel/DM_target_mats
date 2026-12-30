"""The goal `berry`, from the files of a Wannier run to the numbers and pictures of its page."""

import base64
import json
import shutil

import numpy as np
import pytest
from test_curvature import SIGMA, honeycomb, kane_mele, rashba

from studio import advisor, config, pictures, report, run_pages, tools
from studio import berry as B
from studio import curvature as C
from studio import methods as M
from studio import structures as S


def write(folder, m, whole=True):
    """The model as wannier90 and spin.py leave it."""
    n, T = m.n, m.T
    H, r = m.H.reshape(-1, n, n), m.r.reshape(-1, 3, n, n)
    line = lambda h, t: ''.join(  # noqa: E731
        f'{t}{a + 1} {b + 1} '
        + ' '.join(f'{v:.14f}' for z in h[..., a, b].ravel() for v in (z.real, z.imag))
        + '\n'
        for b in range(n)
        for a in range(n)
    )
    ones = [' '.join(['1'] * len(T[i : i + 15])) + '\n' for i in range(0, len(T), 15)]
    with open(folder / 'wannier_hr.dat', 'w') as f:
        f.write(f'test\n{n}\n{len(T)}\n' + ''.join(ones))
        f.writelines(line(h, f'{R[0]} {R[1]} {R[2]} ') for R, h in zip(T, H))
    if whole:
        with open(folder / 'wannier_tb.dat', 'w') as f:
            f.write(
                'test\n'
                + ''.join(' '.join(map(str, a)) + '\n' for a in m.cell)
                + f'{n}\n{len(T)}\n'
                + ''.join(ones)
            )
            for x in (H, r):
                f.writelines(f'\n{R[0]} {R[1]} {R[2]}\n' + line(h, '') for R, h in zip(T, x))
    with open(folder / 'wannier.wout', 'w') as f:
        f.write(' Final State\n')
        for i, x in enumerate(np.diagonal(r[(T == 0).all(1).argmax()], axis1=1, axis2=2).real.T):
            f.write(
                f'  WF centre and spread {i + 1:4d}  ( {x[0]:.8f}, {x[1]:.8f}, {x[2]:.8f} )     1.00000000\n'
            )
    if m.S is not None:
        grid = [2 * np.abs(T[:, i]).max() + 1 for i in range(3)]
        k = np.array(list(np.ndindex(*grid))) / grid
        spin = (np.exp(2j * np.pi * (k @ T.T)) @ m.S).reshape(-1, 3, n, n)
        np.savez(folder / 'spin.npz', k=k, S=spin)


@pytest.fixture
def run(tmp_path, monkeypatch):
    monkeypatch.setattr(B, 'BUDGET', 0.3)

    def make(m, filled, symbols, at, whole=True):
        write(tmp_path, m, whole)
        s = {'cell': m.cell.tolist(), 'atoms': [[e, *x] for e, x in zip(symbols, at)], 'pbc': [True] * 3}
        corner = tools.bz(S.from_dict(s))['frac'].get('K', [0.5, 0, 0])
        k = np.linspace([0, 0, 0], corner, 21)
        job = {
            'id': 'test',
            'goal': 'berry',
            'engine': 'qe',
            'name': 'test',
            'structure': s,
            'params': advisor.advise(S.from_dict(s), 'berry', 'quick', 1.0)['params']
            | {'soc': m.S is not None},
            'meta': {'plan': {'nocc': filled, 'first': 0}, 'kpts': k.tolist()},
        }
        r = {
            'wannier': {
                'window': None,
                'num_wann': m.n,
                'bands': {'x': list(range(21)), 'ticks': [[0, 'G'], [20, 'K']]},
            }
        }
        r['berry'] = B.first(job, r, str(tmp_path))
        for name, x in (('job', job), ('results', r)):
            with open(tmp_path / f'{name}.json', 'w') as f:
                json.dump(x, f)
        return job, r, str(tmp_path)

    return make


CORNERS = [[0, 0, 0.5], [1 / 3, 1 / 3, 0.5]]


def told(job, r, folder):
    extra = {}
    [s] = B.sections(job, r, folder, extra)
    return {i['label']: i for i in s['items']}, s, extra


def test_a_model_survives_its_files(tmp_path):
    """Energies, curvature and spin from the files equal those of the model that was written."""
    m = kane_mele()
    write(tmp_path, m)
    n, whole = C.from_run(str(tmp_path), {'cell': m.cell})
    assert whole
    k = np.random.default_rng(0).random((5, 3)) * [1, 1, 0]
    a, b = m.states(k, 2), n.states(k, 2)
    for x in ('e', 'v', 'W', 's', 'sea'):
        assert b[x] == pytest.approx(a[x], abs=2e-3), x


def test_a_layer_with_two_valleys(run):
    job, r, folder = run(honeycomb(1.0), 1, ['B', 'N'], CORNERS)
    x = r['berry']
    assert x['layer'] and not x['none'] and not x['metal'] and x['whole'] and not x['spin']
    assert x['gap'] == pytest.approx(1.0, abs=1e-4)
    v = 3**0.5 / 2 * 2.5
    assert abs(x['largest']['W']) == pytest.approx(2 * v**2, rel=1e-3) and x['largest']['name'] == 'K'
    corner = next(p for p in x['points'] if p['name'] == 'K')
    assert corner['W'][2] == pytest.approx(x['largest']['W'], rel=1e-3)  # the same of the two corners
    assert corner['light'] == pytest.approx(np.sign(corner['W'][2]), abs=1e-3)
    said, s, extra = told(job, r, folder)
    assert set(said) == {'Largest curvature of the filled states'}
    # 15.2 for each square Angstrom
    assert '142 m/s' in said['Largest curvature of the filled states']['note']
    assert [s['table']['rows'][-1][0], s['table']['rows'][-1][-1][:13]] == ['K', '100 % turning']
    assert x['path']['W'][-1] == pytest.approx(corner['W'][2], abs=1e-2) and x['path']['W'][0] == 0
    T = {}
    B.tables(lambda *a: ','.join(map(str, a)), T, extra)
    assert set(T) == {'curvature_along_path'} and len(T['curvature_along_path'].splitlines()) == 22
    assert pictures.run(r, extra) == pictures._curve(
        x['path']['x'], np.array(x['path']['W']), area=True, zero=True
    )
    assert B.headline(r).startswith('curvature up to')


def test_light_at_a_level_of_two_states():
    """Where k and -k are the same momentum the two spins share an energy, and what one of them prefers the other one does not. One of two such states alone would
    show a preference that time reversal forbids."""
    p = np.array(
        [[[9, 9], [3, 1], [1, 3]], [[9, 9], [2, 4], [4, 2]], [[9, 9], [5, 1], [1, 5]]], float
    )  # empty, filled, sense
    same, split = np.array([-3, 0, 0, 1, 1, 2]), np.array([-3, -0.1, 0, 1, 1, 2])
    assert B._turning(p, same, 1) == pytest.approx(0)
    assert B._turning(p, split, 1) == pytest.approx((5 - 5) / 10)
    assert B._turning(p, np.array([-3, -0.1, 0, 1, 1.1, 2]), 2) == pytest.approx((1 - 3) / 4)
    joined = np.array([-3, -0.1, 0, 1, 1.2, 1.2])  # the second empty state shares its energy with the third
    assert B._turning(p, joined, 1) == pytest.approx((6 - 10) / 16)


def test_two_spins(run):
    """Each valley of the layer has its own spin on top; the field drives a current of spin, not of charge."""
    job, r, folder = run(kane_mele(0.05, 0.6), 2, ['Mo', 'S'], CORNERS)
    x = r['berry']
    top = x['edges']['top']
    assert top['name'] == 'K' and top['split'] == pytest.approx(2 * 3 * 3**0.5 * 0.05, abs=1e-3)
    assert abs(top['s'][2]) == pytest.approx(1, abs=1e-3) and 'rashba' not in top
    said, s, extra = told(job, r, folder)
    assert said['Highest filled band, split by spin']['value'] == pytest.approx(519.6, abs=1)
    way = '+z' if top['s'][2] > 0 else '-z'
    assert f'the spin points along {way} there' in said['Highest filled band, split by spin']['note']
    h = x['spin_hall']
    assert (
        h['unit'] == 'e²/h'
        and len(h['E']) == len(h['y']) == 81
        and np.abs(np.array(h['y'])[:, :2]).max() < 1e-3
    )
    exact = (
        C.hall(kane_mele(0.05, 0.6), 0.0, (90, 90, 1), spin=True)[0][0, 2]
        * 20e-8
        / (C.CONDUCTANCE / (2 * np.pi))
    )
    assert h['at'][2] == pytest.approx(exact, abs=0.01) and abs(exact) < 1e-6
    assert said['Spin Hall conductivity']['value'] == 'below 0.004'
    assert said['Spin Hall conductivity']['unit'] == '(hbar/e) e²/h'


def test_a_topological_layer_with_inversion(run):
    """No curvature and no splitting, but a whole quantum of spin current."""
    job, r, folder = run(kane_mele(0.2, 0.0), 2, ['C', 'C'], CORNERS)
    assert r['berry']['none'] and 'largest' not in r['berry'] and 'path' not in r['berry']
    said, s, _ = told(job, r, folder)
    assert said['Berry curvature']['value'] == 'none' and 'table' not in s
    assert abs(said['Spin Hall conductivity']['value']) == pytest.approx(1, abs=5e-3)
    assert B.headline(r) == 'no curvature, by symmetry'


def test_a_ring_of_lowest_energy(run):
    """The strength of a Rashba splitting is read off the place where the band has its bottom."""
    m = rashba(0.5)
    # two filled levels far below, so that the two bands are the empty ones
    H = np.zeros((len(m.T), 4, 4), complex)
    H[:, 2:, 2:] = m.H.reshape(-1, 2, 2)
    H[(m.T == 0).all(1).argmax(), :2, :2] = -8 * np.eye(2)
    at = (m.T == 0).all(1)[:, None, None, None]
    m = C.Bloch(
        m.cell, m.T, H, np.zeros((len(m.T), 3, 4, 4)), at * np.kron(np.eye(2), SIGMA).reshape(3, 4, 4)
    )
    job, r, folder = run(m, 2, ['Bi', 'Te'], [[0, 0, 0.45], [0.5, 0.5, 0.55]])
    a = r['berry']['edges']['bottom']['rashba']
    assert a['from'] == 'Gamma' and a['alpha'] == pytest.approx(0.5, rel=0.03)
    said, *_ = told(job, r, folder)
    assert said['Rashba strength, electrons']['value'] == pytest.approx(0.5, rel=0.03)


def test_the_bands_above_the_plane(run):
    """What the 3D picture gets: each point of the plane once, and the same values as from the model."""
    m = kane_mele(0.05, 0.6)
    _, r, folder = run(m, 2, ['Mo', 'S'], CORNERS)
    x = B.landscape(folder)
    get = lambda q: np.frombuffer(base64.b64decode(q['data']), '<i2') * q['top'] / 32767  # noqa: E731
    K = get(x['k']).reshape(-1, 3)
    assert x['axis'] == 'z' and len(K) == max(x['corners']) + 1 and len(x['corners']) % 3 == 0
    assert [b['filled'] for b in x['bands']] == [True, True, False, False]
    some = slice(0, None, 97)
    q = m.states(K[some] @ m.cell.T / (2 * np.pi))
    zero = r['berry']['zero']
    for b in x['bands']:
        e, W, s = get(b['e']), get(b['W']).reshape(-1, 3), get(b['s']).reshape(-1, 3)
        assert e[some] == pytest.approx(q['e'][:, b['band']] - zero, abs=2e-3)
        assert W[some, 2] == pytest.approx(
            C.levels(q['e'], q['W'])[:, b['band'], 2], abs=0.02 * np.abs(W).max()
        )
        assert np.abs(s[:, 2]).max() < 1.001
    # the plane is the whole zone of the layer
    area = (
        np.linalg.norm(
            np.cross(
                *(
                    K[x['corners']].reshape(-1, 3, 3)[:, i] - K[x['corners']].reshape(-1, 3, 3)[:, 0]
                    for i in (1, 2)
                )
            ),
            axis=1,
        ).sum()
        / 2
    )
    assert area == pytest.approx((2 * np.pi) ** 2 * 20 / abs(np.linalg.det(m.cell)), rel=1e-3)


def test_older_runs_are_told_apart(run):
    job, r, folder = run(honeycomb(1.0), 1, ['B', 'N'], CORNERS, whole=False)
    assert not r['berry']['whole']
    said = []
    B.trust(job, r, {}, lambda level, title, text, *a: said.append(title))
    assert said[0] == 'Positions between orbitals missing' and 'Without spin-orbit coupling' in said


def test_an_older_evaluation_is_worked_out_again(tmp_path, monkeypatch):
    """Runs from the time when the spin Hall conductivity had the wrong sign show the right one, and their files hold it from then on."""
    monkeypatch.setattr(config, 'JOBS', str(tmp_path))
    folder = tmp_path / 'before'
    shutil.copytree(f'{config.EXAMPLES}/example-honeycomb', folder)
    (folder / 'berry.json').unlink()
    right = json.loads((folder / 'results.json').read_text())
    old = json.loads((folder / 'results.json').read_text())
    old['berry']['version'][0] = 3
    old['berry']['spin_hall']['at'] = [-x for x in right['berry']['spin_hall']['at']]
    (folder / 'results.json').write_text(json.dumps(old))
    assert (
        B.outdated(old) and not B.outdated(right) and max(map(abs, right['berry']['spin_hall']['at'])) > 0.9
    )
    shown = run_pages.results('before')
    kept = json.loads((folder / 'results.json').read_text())
    for r in (shown['results'], kept):
        assert r['berry']['spin_hall']['at'] == pytest.approx(right['berry']['spin_hall']['at'], abs=1e-3)
    assert not B.outdated(kept) and kept.keys() == right.keys()


def test_how_the_run_is_set_up():
    at = S.from_dict(
        {
            'cell': honeycomb(1.0).cell.tolist(),
            'atoms': [['B', *CORNERS[0]], ['N', *CORNERS[1]]],
            'pbc': [True] * 3,
        }
    )
    a = advisor.advise(at, 'berry', 'quick', None)
    assert a['params']['engine'] == 'builtin' and a['params']['soc'] and not a['params']['spin']
    assert 'berry' in M.WANNIER and {'qe', 'builtin'} <= {
        e for e, goals in M.SPIN_ORBIT.items() if 'berry' in goals
    }


def test_every_field_of_the_report(run):
    job, r, folder = run(kane_mele(0.05, 0.6), 2, ['Mo', 'S'], CORNERS)
    text = report._berry(job['params'], {}, r, {}, job)
    assert '[@wannierhall]' in text and '[@spinhall]' in text
    assert {'wannierhall', 'spinhall'} <= set(report.WORKS)


def test_speeds_are_written_out():
    assert [B._speed(v) for v in (11043.0, 1500.4, 14.27, 0.0)] == [
        '11,000 m/s',
        '1,500 m/s',
        '14.3 m/s',
        '0 m/s',
    ]
